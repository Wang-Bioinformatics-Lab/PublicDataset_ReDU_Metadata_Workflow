"""Which files of the ReDU table GNPS2 holds: the columns GNPS2FileStatus and GNPS2FilePath.

GNPS2's tools read dataset files from one file store, mounted on GNPS2's machines at /data/datasets/server
(the fileserver https://fileserver.wanglab.science/datasets/ serves the same tree), laid out as
<FOLDER>/<ACCESSION>/<dataset-relative path>, e.g. MassIVE/MSV000084951/ccms_peak/a.mzML. Its copy of a
dataset mixes the repository's files, GNPS2's own conversions (ccms_peak/ of MassIVE) and centroid mzML
from the GNPS2 conversion pipeline (gnps2_converted/<path of the vendor file with .mzML>).

The files GNPS2 holds come from --gnps2_files:
  - a directory: the file store, walked here (in production the workflow runs on GNPS2 with the store at
    /data/datasets/server); --listing_output writes what was found as a list of absolute paths;
  - a file: such a list, one absolute path per line (vendor folders such as .d with a trailing '/'), e.g. made
    on GNPS2 with --list, or over HTTP by list_gnps2_fileserver.py, for runs elsewhere (development, tests).
    Repository, dataset and path are read from the <FOLDER>/<ACCESSION>/ part of each path, whatever the root.

Each row keeps the file the repository lists (filename / USI are not changed). It gets
  GNPS2FileStatus  'same file on GNPS2'      the file at the repository's path
                   'converted copy on GNPS2' a conversion of it (see converted_candidates)
                   'not on GNPS2'            neither (also: GNPS2 holds nothing of the dataset)
                   'not checked'             no --gnps2_files given (rows that carry a status from an earlier
                                             run keep it)
  GNPS2FilePath    the dataset-relative path of that GNPS2 file ('missing value' if none)
A file of the same name elsewhere in the dataset is not taken for the row's file (it is often the other
polarity, tissue or batch); --summary_output counts such files per dataset as GNPS2 files not in ReDU.

Usage:
  gnps2_availability.py table.tsv output.tsv --gnps2_files </data/datasets/server or a list of paths>
      [--listing_output gnps2_files.txt] [--summary_output gnps2_availability_by_dataset.tsv]
  gnps2_availability.py --list /data/datasets/server gnps2_files.txt   (only the list of a mounted store)
"""
import argparse
import os
import sys
from collections import Counter, defaultdict
from urllib.parse import unquote

import pandas as pd

# fileserver folder of each repository, by accession prefix (MSV..., MTBLS..., ST..., MPST..., KAP..., NORMAN-...)
REPOSITORY_FOLDERS = {'MSV': 'MassIVE', 'MTBLS': 'MTBLS', 'ST': 'ST', 'MPST': 'MBPOST', 'KAP': 'KMAP',
                      'NORMAN': 'NORMAN'}
LISTING_COLUMNS = ['repository', 'dataset', 'path', 'extension']
# where GNPS2's machines mount the file store
DEFAULT_ROOT = '/data/datasets/server'

# MS data: vendor folders (one entry each, not walked into) and files; open formats and archives of them.
# Unfinished copies (.partial), peak lists (.mgf) and other files are not listed.
DATA_FOLDER_EXTENSIONS = ('.d', '.raw', '.wiff', '.m')
DATA_FILE_EXTENSIONS = ('.raw', '.wiff', '.wiff2', '.wiff.scan', '.mzml', '.mzxml', '.mzdata', '.mzml.gz',
                        '.mzxml.gz', '.mzdata.xml', '.cdf', '.netcdf', '.lcd', '.qgd', '.baf', '.yep', '.tdf',
                        '.imzml', '.ibd', '.d.zip', '.raw.zip', '.d.tar', '.d.tar.gz', '.raw.tar.gz', '.mzml.zip',
                        '.mzxml.zip', '.mzml.bz2', '.mzxml.bz2')
_BY_LENGTH = sorted(set(DATA_FILE_EXTENSIONS) | set(DATA_FOLDER_EXTENSIONS), key=len, reverse=True)
MAX_DEPTH = 15

STATUS_COLUMN, PATH_COLUMN = 'GNPS2FileStatus', 'GNPS2FilePath'
SAME, CONVERTED, ABSENT, NOT_CHECKED = ('same file on GNPS2', 'converted copy on GNPS2', 'not on GNPS2',
                                        'not checked')
MISSING = 'missing value'


def data_extension(name):
    """The MS data extension a file or folder name ends with (lower case, longest first), or None."""
    low = name.lower()
    return next((e for e in _BY_LENGTH if low.endswith(e)), None)


# --- the files GNPS2 holds -------------------------------------------------------------------------------

def walk_file_store(root):
    """(repository, dataset, path, extension) of every MS data file under root/<FOLDER>/<ACCESSION>/.
    A vendor folder (.d, .raw, ...) is one entry, with a trailing '/'. A folder that cannot be read stops the
    walk (raises): a partial listing would mark the files it misses as not on GNPS2."""
    rows = []
    for repository in sorted(set(REPOSITORY_FOLDERS.values())):
        repo_dir = os.path.join(root, repository)
        if not os.path.isdir(repo_dir):
            print(f"WARNING: {repo_dir} not found; none of the {repository} files count as on GNPS2", file=sys.stderr)
            continue
        with os.scandir(repo_dir) as it:
            datasets = sorted(e.name for e in it if e.is_dir())
        for dataset in datasets:
            stack = [('', 0)]
            while stack:
                rel, depth = stack.pop()
                with os.scandir(os.path.join(repo_dir, dataset, rel)) as it:
                    entries = sorted(it, key=lambda e: e.name)
                for entry in entries:
                    path = f"{rel}/{entry.name}" if rel else entry.name
                    if entry.is_dir():
                        extension = data_extension(entry.name)
                        if extension in DATA_FOLDER_EXTENSIONS:
                            rows.append((repository, dataset, path + '/', extension + '/'))
                        elif depth < MAX_DEPTH:
                            stack.append((path, depth + 1))
                    else:
                        extension = data_extension(entry.name)
                        if extension in DATA_FILE_EXTENSIONS:
                            rows.append((repository, dataset, path, extension))
    return pd.DataFrame(rows, columns=LISTING_COLUMNS)


def parse_path(line):
    """(repository, dataset, dataset-relative path, extension) of one absolute path of the file store, or
    None: the first segment that is a repository folder is followed by the accession and the path."""
    is_folder = line.endswith('/')
    parts = [p for p in line.strip().split('/') if p]
    folders = set(REPOSITORY_FOLDERS.values())
    for i, part in enumerate(parts[:-2]):
        if part in folders:
            name = parts[-1]
            extension = data_extension(name)
            path = '/'.join(parts[i + 2:]) + ('/' if is_folder else '')
            return part, parts[i + 1], path, (extension + '/' if is_folder and extension else extension)
    return None


def read_listing(path):
    """The list of absolute paths of the file store (one per line) as (repository, dataset, path, extension)."""
    rows, unreadable = [], []
    with open(path, encoding='utf-8') as handle:
        for line in handle:
            line = line.rstrip('\r\n')
            if not line.strip():
                continue
            parsed = parse_path(line)
            if parsed is None:
                unreadable.append(line)
            else:
                rows.append(parsed)
    if not rows:
        raise ValueError(f"{path}: no path of the form <root>/<{'|'.join(sorted(set(REPOSITORY_FOLDERS.values())))}>"
                         f"/<accession>/<file> (a list of the file store's absolute paths, one per line)")
    if unreadable:
        print(f"WARNING: {len(unreadable)} lines of {path} are no path of a dataset file and are not used, "
              f"e.g. {unreadable[0]!r}", file=sys.stderr)
    return pd.DataFrame(rows, columns=LISTING_COLUMNS)


def write_listing(listing, root, path):
    """The listing as absolute paths under root, one per line (the format read_listing reads)."""
    root = os.path.abspath(root).rstrip('/')
    with open(path, 'w', encoding='utf-8') as handle:
        handle.writelines(f"{root}/{r}/{d}/{p}\n" for r, d, p in
                          zip(listing['repository'], listing['dataset'], listing['path']))


def load_gnps2_files(source):
    """The listing of the files GNPS2 holds, from a mounted file store (a directory) or a list of its paths."""
    if os.path.isdir(source):
        listing = walk_file_store(source)
        if listing.empty:
            raise ValueError(f"no MS data files found under {source} (is the file store mounted?)")
        return listing, True
    return read_listing(source), False


class Gnps2Files:
    """Lookup of GNPS2's files by dataset and path, case-insensitive (repositories and GNPS2's copies do not
    always agree on the case of extensions, e.g. .RAW / .raw)."""

    def __init__(self, listing):
        self.datasets = set(listing['dataset'])
        self.by_key = {}
        self.count = Counter(listing['dataset'])
        for dataset, path in zip(listing['dataset'], listing['path']):
            path = path.rstrip('/')
            self.by_key.setdefault((dataset, path.lower()), path)

    def get(self, dataset, path):
        return self.by_key.get((dataset, path.lower()))


# --- matching ReDU rows ------------------------------------------------------------------------------------

def repository_path(usi, dataset):
    """The dataset-relative path the repository lists for a row (from its USI mzspec:<dataset>:<path>).
    NORMAN's USIs hold the download URL (...file_download?file=sample/<n>/<name>); GNPS2 keeps that file
    under webform/sample/<n>/<name>."""
    prefix = f"mzspec:{dataset}:"
    if not isinstance(usi, str) or not usi.startswith(prefix):
        return None
    path = usi[len(prefix):]
    if path.startswith(('http://', 'https://')):
        if 'file=' not in path:
            return None
        path = 'webform/' + unquote(path.split('file=', 1)[1])
    return path.strip('/')


def converted_candidates(dataset, path):
    """Paths GNPS2 keeps a conversion of the file under, most preferred first: the GNPS2 conversion
    pipeline's centroid mzML (gnps2_converted/<path>.mzML; for Workbench datasets also
    gnps2_converted/<dataset>/<path>.mzML), MassIVE/GNPS's ccms_peak/ conversions (ccms_peak/<path>.mzML,
    or with the path's top folder, e.g. peak/ or raw/, replaced by ccms_peak/), and an mzML/mzXML next to
    the file. Each has the file's path with its MS data extension (also .d.zip, .raw.zip, ...) replaced."""
    extension = data_extension(path)
    stem = path[:-len(extension)] if extension else path
    out = [f"gnps2_converted/{stem}.mzML", f"gnps2_converted/{dataset}/{stem}.mzML", f"ccms_peak/{stem}.mzML"]
    if '/' in stem:
        out.append(f"ccms_peak/{stem.split('/', 1)[1]}.mzML")
    out += [f"{stem}.mzML", f"{stem}.mzXML"]
    seen = {path.lower()}
    return [c for c in out if not (c.lower() in seen or seen.add(c.lower()))]


def match(files, dataset, path):
    """(status, GNPS2 path) of one row."""
    if path is None or dataset not in files.datasets:
        return ABSENT, MISSING
    same = files.get(dataset, path)
    if same is not None:
        return SAME, same
    for candidate in converted_candidates(dataset, path):
        found = files.get(dataset, candidate)
        if found is not None:
            return CONVERTED, found
    return ABSENT, MISSING


def add_columns(table, files):
    """GNPS2FileStatus and GNPS2FilePath of every row (recomputed with a listing; without one, rows keep the
    values they have and the others are 'not checked')."""
    if files is None:
        for column, default in ((STATUS_COLUMN, NOT_CHECKED), (PATH_COLUMN, MISSING)):
            if column not in table.columns:
                table[column] = default
            table[column] = table[column].replace('', default).fillna(default)
        return table
    results = [match(files, dataset, repository_path(usi, dataset))
               for dataset, usi in zip(table['ATTRIBUTE_DatasetAccession'], table['USI'])]
    table[STATUS_COLUMN] = [r[0] for r in results]
    table[PATH_COLUMN] = [r[1] for r in results]
    return table


def summary(table, listing):
    """Per dataset: ReDU files by status, GNPS2's MS data files, and how many of these no ReDU row uses."""
    used = defaultdict(set)
    for dataset, path in zip(table['ATTRIBUTE_DatasetAccession'], table[PATH_COLUMN]):
        if path != MISSING:
            used[dataset].add(path.lower())
    gnps2_count, unused = Counter(), Counter()
    for dataset, path in zip(listing['dataset'], listing['path']):
        gnps2_count[dataset] += 1
        if path.rstrip('/').lower() not in used[dataset]:
            unused[dataset] += 1
    counts = (table.groupby(['ATTRIBUTE_DatasetAccession', 'DataSource'])[STATUS_COLUMN]
              .value_counts().unstack(fill_value=0))
    for status in (SAME, CONVERTED, ABSENT):
        if status not in counts.columns:
            counts[status] = 0
    counts = counts[[SAME, CONVERTED, ABSENT]].reset_index()
    counts.columns = ['dataset', 'DataSource', 'redu_files_same_on_gnps2', 'redu_files_converted_on_gnps2',
                      'redu_files_not_on_gnps2']
    counts['gnps2_data_files'] = counts['dataset'].map(gnps2_count).fillna(0).astype(int)
    counts['gnps2_files_not_in_redu'] = counts['dataset'].map(unused).fillna(0).astype(int)
    # datasets GNPS2 holds that have no row in ReDU
    others = sorted(set(gnps2_count) - set(counts['dataset']))
    extra = pd.DataFrame({'dataset': others, 'DataSource': 'not in ReDU', 'redu_files_same_on_gnps2': 0,
                          'redu_files_converted_on_gnps2': 0, 'redu_files_not_on_gnps2': 0,
                          'gnps2_data_files': [gnps2_count[d] for d in others],
                          'gnps2_files_not_in_redu': [gnps2_count[d] for d in others]})
    out = pd.concat([counts, extra], ignore_index=True).sort_values('dataset', kind='stable')
    number_columns = [c for c in out.columns if c not in ('dataset', 'DataSource')]
    out[number_columns] = out[number_columns].astype(int)
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('input', help='ReDU table (TSV); with --list: the mounted file store')
    parser.add_argument('output', help='the table with GNPS2FileStatus / GNPS2FilePath; with --list: the listing')
    parser.add_argument('--list', action='store_true', help='only write the listing of a mounted file store')
    parser.add_argument('--gnps2_files', default='',
                        help=f'the mounted file store (directory, on GNPS2 {DEFAULT_ROOT}) or a list of its absolute '
                             'paths (file); none: not checked')
    parser.add_argument('--listing_output', help='write the files found as a list of absolute paths (when walked from a directory)')
    parser.add_argument('--summary_output', help='per-dataset counts (TSV)')
    args = parser.parse_args()

    if args.list:
        listing = walk_file_store(args.input)
        write_listing(listing, args.input, args.output)
        print(f"{len(listing)} MS data files in {listing['dataset'].nunique()} datasets")
        return

    table = pd.read_csv(args.input, sep='\t', dtype=str, keep_default_na=False)
    listing = None
    if args.gnps2_files:
        listing, walked = load_gnps2_files(args.gnps2_files)
        print(f"GNPS2 files: {len(listing)} MS data files in {listing['dataset'].nunique()} datasets "
              f"({'walked from ' if walked else 'list of paths '}{args.gnps2_files})")
        if args.listing_output and walked:
            write_listing(listing, args.gnps2_files, args.listing_output)
    else:
        print("No GNPS2 file store or listing given (--gnps2_files): GNPS2FileStatus is 'not checked' "
              "on rows without a status from an earlier run")
    files = Gnps2Files(listing) if listing is not None else None
    table = add_columns(table, files)
    for status, n in table[STATUS_COLUMN].value_counts().items():
        print(f"  {status}: {n} rows")
    table.to_csv(args.output, sep='\t', index=False)
    if args.summary_output:
        if listing is not None:
            summary(table, listing).to_csv(args.summary_output, sep='\t', index=False)
        else:
            pd.DataFrame(columns=['dataset']).to_csv(args.summary_output, sep='\t', index=False)


if __name__ == '__main__':
    main()
