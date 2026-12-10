"""The GNPS2 dataset cache's file table (https://datasetcache.gnps2.org/dataset/uniquemri, a ~1 GB export) for
fetchDatasetCache, downloaded with requests. The workflow's conda environment has no curl, and on the production
server (ubuntu:22.04 image) the only curl is in the environment Nextflow runs from, which a task leaves when it
activates this one: a curl download failed there on every run ('command not found'), while it worked on hosts with
a system curl.

Checked as before: the whole length (Content-Length), the export's header and a complete last line. An attempt
fails when the download is slower than MIN_SPEED bytes/s over SPEED_WINDOW s, gets no data for SPEED_WINDOW s or
takes longer than MAX_TIME s. ATTEMPTS attempts, PAUSE s apart. Exit 0: the table is written. Exit 1: the output
is left empty and the problem goes to stderr and to --problem.

    python fetch_dataset_cache.py uniquemri.csv --problem fetchDatasetCache_problem.txt
"""
import argparse
import sys
import time

import requests

URL = 'https://datasetcache.gnps2.org/dataset/uniquemri'
HEADER = b'usi,filepath,dataset,'
ATTEMPTS = 3
PAUSE = 60
# (curl --speed-limit 50000 --speed-time 300 --max-time 5400 before)
MIN_SPEED = 50000
SPEED_WINDOW = 300
MAX_TIME = 5400
CHUNK = 1 << 16


def download(url, path):
    """None if the table at url was written to path completely, else the problem."""
    started = time.monotonic()
    size = 0
    try:
        with requests.get(url, stream=True, timeout=(60, SPEED_WINDOW)) as response:
            response.raise_for_status()
            # (with a Content-Encoding the length is that of the encoded body)
            expected = None if response.headers.get('Content-Encoding') else response.headers.get('Content-Length')
            window_start, window_size = started, 0
            with open(path, 'wb') as handle:
                for chunk in response.iter_content(chunk_size=CHUNK):
                    handle.write(chunk)
                    size += len(chunk)
                    now = time.monotonic()
                    if now - started > MAX_TIME:
                        return f"download took longer than {MAX_TIME} s ({size} bytes)"
                    if now - window_start >= SPEED_WINDOW:
                        if size - window_size < MIN_SPEED * (now - window_start):
                            return f"download slower than {MIN_SPEED} bytes/s for {SPEED_WINDOW} s ({size} bytes)"
                        window_start, window_size = now, size
    except (requests.RequestException, OSError) as e:
        return f"download failed ({type(e).__name__}: {e})"
    if expected and int(expected) != size:
        return f"incomplete download: {size} of {expected} bytes"
    with open(path, 'rb') as handle:
        head = handle.read(len(HEADER))
        if head != HEADER:
            return "unexpected format"
        handle.seek(-1, 2)
        if handle.read(1) != b'\n':
            return "the file does not end with a complete line"
    return None


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description="Downloads the dataset cache's file table (uniquemri export)")
    parser.add_argument('output_csv')
    parser.add_argument('--problem', default=None, help='file to write the problem to if the table is not available')
    parser.add_argument('--url', default=URL)
    args = parser.parse_args()

    problem = None
    for attempt in range(1, ATTEMPTS + 1):
        problem = download(args.url, args.output_csv)
        if problem is None:
            break
        print(f"dataset cache table, attempt {attempt}: {problem}", file=sys.stderr, flush=True)
        if attempt < ATTEMPTS:
            time.sleep(PAUSE)
    if problem is not None:
        print(f"WARNING: dataset cache table not available ({problem}); the name matching queries the dataset cache "
              f"per dataset", file=sys.stderr, flush=True)
        open(args.output_csv, 'wb').close()
        if args.problem:
            with open(args.problem, 'w') as handle:
                handle.write(problem + '\n')
        sys.exit(1)
