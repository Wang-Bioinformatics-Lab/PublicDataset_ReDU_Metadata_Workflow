"""List of the MS data files GNPS2 holds, read over HTTP from the Wang Lab fileserver
(https://fileserver.wanglab.science/datasets/, the same tree GNPS2's machines mount at /data/datasets/server),
in the format gnps2_availability.py --gnps2_files takes: one absolute path per line, as on GNPS2 (--root,
default /data/datasets/server). Not run by the workflow: on GNPS2 the workflow walks the mounted store
itself. This makes the stand-in list for runs elsewhere (development, tests).

Read-only; HTTP basic auth (user 'datasets', password in the environment variable FILESERVER_PW, sent to no
other host). Resumable: one shard per dataset in <output>.shards/, written when the dataset is complete; the
listing is joined from them at the end. A listing that fails (not a 404) is retried, then reported, and the
dataset's shard is not written (so the joined listing is not written either; run again to retry).

    FILESERVER_PW=... python list_gnps2_fileserver.py gnps2_files.txt [--root /data/datasets/server]
        [--workers 4] [--datasets MSV000084951 ...]
"""
import argparse
import html
import os
import re
import sys
import threading
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from urllib.parse import quote, unquote

import requests

from gnps2_availability import (DATA_FILE_EXTENSIONS, DATA_FOLDER_EXTENSIONS, DEFAULT_ROOT, MAX_DEPTH,
                                REPOSITORY_FOLDERS, data_extension)

BASE = 'https://fileserver.wanglab.science/datasets'
# Cloudflare answers python-requests' user agent with 403; brotli responses break older urllib3
HEADERS = {'User-Agent': 'Mozilla/5.0 (X11; Linux x86_64) AppleWebKit/537.36 (KHTML, like Gecko) '
                         'Chrome/124.0 Safari/537.36', 'Accept-Encoding': 'gzip, deflate'}
_local = threading.local()


def session():
    if not hasattr(_local, 'session'):
        _local.session = requests.Session()
        _local.session.headers.update(HEADERS)
    return _local.session


def entries(url, auth, tries=6):
    """Hrefs of one folder listing (HTML-unescaped, still percent-encoded); None on 404."""
    last = None
    for attempt in range(tries):
        try:
            response = session().get(url, auth=auth, timeout=300)
        except requests.RequestException as e:
            last = repr(e)
        else:
            if response.status_code == 404:
                return None
            if response.status_code == 401:
                sys.exit('401 from the fileserver: FILESERVER_PW is missing or wrong')
            if response.status_code == 200:
                hrefs = (html.unescape(h) for h in re.findall(r'href="([^"]+)"', response.text))
                return [h for h in hrefs if h != '../' and not h.startswith(('/', '?'))]
            last = f'HTTP {response.status_code}'
        time.sleep(2 ** attempt)
    raise RuntimeError(f'listing failed ({last}): {url}')


def crawl(repository, dataset, auth):
    root = f'{BASE}/{repository}/{dataset}/'
    rows = []

    def walk(rel, depth):
        listing = entries(root + ''.join(quote(p) + '/' for p in rel.split('/') if p), auth)
        for href in listing or []:
            # (re-quoted for the next URL: keeping the encoded href would encode it twice)
            name = unquote(href.rstrip('/'))
            path = f'{rel}/{name}' if rel else name
            extension = data_extension(name)
            if href.endswith('/'):
                if extension in DATA_FOLDER_EXTENSIONS:
                    rows.append((repository, dataset, path + '/', extension + '/'))
                elif depth < MAX_DEPTH:
                    walk(path, depth + 1)
            elif extension in DATA_FILE_EXTENSIONS:
                rows.append((repository, dataset, path, extension))

    walk('', 0)
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('output')
    parser.add_argument('--root', default=DEFAULT_ROOT, help='the store\'s folder on GNPS2 the paths start with')
    parser.add_argument('--workers', type=int, default=4, help='parallel listings (a shared server: keep it low)')
    parser.add_argument('--datasets', nargs='*', help='only these accessions (default: all)')
    args = parser.parse_args()
    if not os.environ.get('FILESERVER_PW'):
        sys.exit('set FILESERVER_PW')
    auth = ('datasets', os.environ['FILESERVER_PW'])
    root = args.root.rstrip('/')
    shards = args.output + '.shards'
    os.makedirs(shards, exist_ok=True)

    folders = sorted(set(REPOSITORY_FOLDERS.values()))
    jobs = []
    for repository in folders:
        for href in entries(f'{BASE}/{repository}/', auth) or []:
            dataset = unquote(href.rstrip('/'))
            if href.endswith('/') and (not args.datasets or dataset in args.datasets):
                jobs.append((repository, dataset))
    todo = [j for j in jobs if not os.path.exists(f'{shards}/{j[0]}__{j[1]}.txt')]
    print(f'{len(jobs)} datasets, {len(todo)} to list', flush=True)

    failed = 0
    with ThreadPoolExecutor(args.workers) as pool:
        futures = {pool.submit(crawl, r, d, auth): (r, d) for r, d in todo}
        for n, future in enumerate(as_completed(futures), 1):
            repository, dataset = futures[future]
            try:
                rows = future.result()
            except Exception as e:
                failed += 1
                print(f'[{n}/{len(todo)}] {repository}/{dataset} FAILED: {e}', flush=True)
                continue
            shard = f'{shards}/{repository}__{dataset}.txt'
            with open(shard + '.part', 'w', encoding='utf-8') as handle:
                handle.writelines(f'{root}/{r}/{d}/{p}\n' for r, d, p, _ in rows)
            os.replace(shard + '.part', shard)
            print(f'[{n}/{len(todo)}] {repository}/{dataset}: {len(rows)} MS data files', flush=True)
    if failed:
        sys.exit(f'{failed} datasets could not be listed; run again to retry them (the listing is not written)')

    with open(args.output + '.part', 'w', encoding='utf-8') as out:
        for repository, dataset in sorted(jobs):
            with open(f'{shards}/{repository}__{dataset}.txt', encoding='utf-8') as handle:
                out.write(handle.read())
    os.replace(args.output + '.part', args.output)
    print(f'wrote {args.output}')


if __name__ == '__main__':
    main()
