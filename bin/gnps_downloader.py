# Import necessary libraries
import os
import pandas as pd
import urllib
import requests
import io 
import sys
import collections
import argparse
import time
import re
import json
from ftplib import FTP_TLS, error_perm, all_errors as ftp_errors

from ncbi_database import MULTI_SEP, submitted_taxonomy_parts
import dataset_factors


CACHE_FILENAME_URL = "https://datasetcache.gnps2.org/datasette/database/filename.json"
CACHE_SQL_URL = "https://datasetcache.gnps2.org/datasette/database.json"
# columns of the dataset cache's filename table, in table order
CACHE_COLUMNS = ["usi", "filepath", "dataset", "collection", "is_update", "update_name", "create_time", "size",
                 "size_mb", "sample_type", "spectra_ms1", "spectra_ms2", "instrument_vendor", "instrument_model",
                 "file_processed"]
# The cache answers each SQL query within 60 s (datasette sql_time_limit_ms) or not at all, and
# a 'filepath like ...' condition has to look at every one of its ~17 million rows; one query
# over the whole table took 3 s to over 60 s depending on the load of the cache (it failed on
# most attempts on 2026-10-14). Listings are therefore made of queries over rowid ranges of
# this many rows (~0.3 s each when idle); a range that still takes too long is split in two.
ROWID_CHUNK = 1000000
MIN_ROWID_CHUNK = 10000


class CacheQueryTooSlow(Exception):
    """The dataset cache stopped the query at its SQL time limit."""


def _cache_sql(sql, params, max_retries=6, timeout=(30, 180)):
    """Result rows of one read-only SQL query of the dataset cache (datasette JSON API)."""
    for attempt in range(1, max_retries + 1):
        try:
            r = requests.get(CACHE_SQL_URL, params={"sql": sql, "_shape": "objects", **params}, timeout=timeout)
            if r.status_code == 200:
                payload = r.json()
                if payload.get("ok", True) is not False:
                    return payload
                error = str(payload.get("error"))[:200]
            else:
                error = f"bad status {r.status_code}"
                if r.status_code == 400 and "too long" in r.text:
                    raise CacheQueryTooSlow(f"{params}")
                if 400 <= r.status_code < 500 and r.status_code not in (408, 429):
                    # a request error (e.g. invalid SQL) does not go away on retry
                    raise RuntimeError(f"Dataset cache query {params}: {error}: {r.text[:300]}")
        except (requests.RequestException, ValueError) as e:
            error = f"{type(e).__name__}: {e}"
        print(f"Dataset cache query {params}: attempt {attempt} failed ({error})", file=sys.stderr)
        if attempt < max_retries:
            time.sleep(min(10 * 2 ** (attempt - 1), 120))
    raise RuntimeError(f"Dataset cache query {params} failed {max_retries} times")


def list_cache_files(where, columns=("dataset", "filepath", "create_time", "size"), max_retries=6):
    """Files of the dataset cache's filename table matching an SQL condition, with their rowid
    (all of them, or an exception: a partial listing would silently drop the datasets it misses). The table is
    read in rowid ranges, in increasing order, the last range open-ended, so rows added while
    the listing is made are included; a row seen twice (re-inserted) is kept once."""
    max_rowid = _cache_sql("select max(rowid) as max_rowid from filename", {}, max_retries)["rows"][0]["max_rowid"] or 0
    ranges = collections.deque((lo, lo + ROWID_CHUNK if lo + ROWID_CHUNK <= max_rowid else None)
                               for lo in range(0, max_rowid + 1, ROWID_CHUNK))
    query_columns = ["rowid as _rowid", "usi"] + [c for c in columns if c != "usi"]
    sql = "select {} from filename where rowid >= :lo{} and ({})"
    rows = {}
    n_queries = n_split = 0
    while ranges:
        lo, hi = ranges.popleft()
        params = {"lo": lo} if hi is None else {"lo": lo, "hi": hi}
        size = ROWID_CHUNK if hi is None else hi - lo
        try:
            n_queries += 1
            payload = _cache_sql(sql.format(", ".join(query_columns), "" if hi is None else " and rowid < :hi", where),
                                 params, max_retries)
        except CacheQueryTooSlow:
            payload = None
        # too slow, or more rows than one answer can carry (max_returned_rows): split the range
        if payload is None or payload.get("truncated"):
            if size < 2 * MIN_ROWID_CHUNK:
                raise RuntimeError(f"Dataset cache: no complete answer for rowid range {params}")
            mid = lo + size // 2
            ranges.appendleft((mid, hi))
            ranges.appendleft((lo, mid))
            n_split += 1
            continue
        for row in payload.get("rows", []):
            rows[row["usi"]] = row
    print(f"Dataset cache listing ({where}): {len(rows)} files from {n_queries} queries "
          f"({n_split} ranges split)", file=sys.stderr)
    return pd.DataFrame.from_records(list(rows.values()), columns=list(columns) + ["_rowid"])


def download_gnps_metadata(out_path="gnps_metadata.tsv"):
    """All files named *gnps_metadata.tsv in the dataset cache (all columns), sorted by
    filepath, also written to out_path as TSV. Raises if the listing could not be completed."""
    df = list_cache_files("filepath like '%gnps_metadata.tsv'", CACHE_COLUMNS)
    if not len(df):
        raise RuntimeError("the dataset cache lists no *gnps_metadata.tsv files")
    # (the order of the former single query: by filepath, then rowid)
    df = df.sort_values(["filepath", "_rowid"], kind="stable").drop(columns="_rowid").reset_index(drop=True)
    df.to_csv(out_path, sep="\t", index=False)
    print(f"Saved {len(df)} rows to {out_path}", file=sys.stderr)
    return df


PROXI_URL = "https://massive.ucsd.edu/ProteoSAFe/proxi/v0.1/datasets/{}"

# ReDU-format sheets that are not named *gnps_metadata.tsv (other names, .txt, .csv,
# .xlsx, .xls, .tsv.tsv): tabular files with 'metadata' in their path (name or folder), outside
# ccms_metadata/. Only those whose header is the ReDU template are used. Only files under the
# top-level folders metadata/ and updates/ are candidates: all 131 ReDU-format sheets found on
# 2026-10-14 were there (69 under metadata/, 62 under updates/), while the 1,561 candidates in
# other folders (peak/, raw/, other/, ...; 34% of all) held none and cost ~35 min of
# sequential downloads.
TEMPLATE_SHEET_EXTENSIONS = ('.tsv', '.txt', '.csv', '.xlsx', '.xls')
OTHER_SHEETS_TOP_FOLDERS = ('metadata/', 'updates/')
OTHER_SHEETS_WHERE = (
    "(" + " or ".join(f"filepath like '{top}%'" for top in OTHER_SHEETS_TOP_FOLDERS) + ") "
    "and filepath like '%metadata%' "
    "and filepath not like '%ccms_metadata/%' and filepath not like '%gnps_metadata.tsv' and ("
    + " or ".join(f"filepath like '%{ext}'" for ext in TEMPLATE_SHEET_EXTENSIONS) + ")")
MAX_SHEET_BYTES = 50 * 1024 * 1024
# a sheet counts as ReDU-format when it has a filename column and at least this many
# ReDU template columns (current names or first-generation names)
MIN_TEMPLATE_COLUMNS = 4

# first-generation template column names (prefixes in front of current names, and names
# that differ) -> current names
LEGACY_PREFIXES = ('ATTRIBUTE_Curated_', 'ATTRIBUTE_', 'Subject_', 'Analysis_', 'Study_', 'Curated_')
LEGACY_ALIASES = {
    'sex': 'BiologicalSex', 'health': 'HealthStatus', 'bodypartontologyname': 'UBERONBodyPartName',
    'bmi': 'BodyMassIndex', 'diseasecommonname': 'DOIDCommonName', 'smoking': 'SmokingStatus',
    'sampletype_sub1': 'SampleTypeSub1', 'comorbidity_listdoids': 'ComorbidityListDOIDIndex',
    'massiveid': 'MassiveID', 'datasetaccession': 'MassiveID',
}


# The other metadata files of the MassIVE datasets (dataset_factors.py): tabular files with 'metadata' in their path,
# outside MassIVE's own ccms_* folders, in any folder (e.g. other/, methods/: 131 of the 292 such files of the 126
# datasets of the run15b missing-metadata report were outside metadata/ and updates/). Datasets with a sheet use
# them up to MAX_SHEET_BYTES; datasets without one (their rows come from MASST: 626 MassIVE datasets in run 18,
# 108 of them with such files) up to NO_SHEET_MAX_BYTES (2026-11-10: 4,017 files of 1,402 datasets, 240 MB;
# with 50 MB 4,062 files, 1 GB), into a factor sheet of their own (FACTOR_SHEET_MARK).
FACTOR_SHEETS_WHERE = (
    "filepath like '%metadata%' and filepath not like '%ccms_%' and ("
    + " or ".join(f"filepath like '%{ext}'" for ext in TEMPLATE_SHEET_EXTENSIONS) + ")")
NO_SHEET_MAX_BYTES = 5 * 1024 * 1024
# a factor sheet: file names and SampleGroupFreeText only, for the MASST rows of the same files (merge_metadata.py)
FACTOR_SHEET_MARK = '_factors'
# MS data file names as values (the file-name column of a table without a sheet to match)
_MS_FILE_VALUE = re.compile(r'(?i)\.(mzml|mzxml|mzdata|raw|d|wiff2?|cdf|mgf|lcd|qgd)$')


def template_column(column, template_keys):
    """The current ReDU template column a sheet column stands for, or None.
    Same rules as normalize_gnps_metadata in read_and_validate_redu_from_github.py."""
    by_lower = {k.lower(): k for k in template_keys}
    name = str(column).strip()
    while True:
        if name in template_keys:
            return name
        if name.lower() in by_lower:
            return by_lower[name.lower()]
        if name.lower() in LEGACY_ALIASES:
            return LEGACY_ALIASES[name.lower()]
        for prefix in LEGACY_PREFIXES:
            if name.lower().startswith(prefix.lower()) and len(name) > len(prefix):
                name = name[len(prefix):]
                break
        else:
            return None


def is_template_sheet(df, template_keys):
    targets = {template_column(c, template_keys) for c in df.columns} - {None}
    return 'filename' in targets and len(targets) >= MIN_TEMPLATE_COLUMNS


def _excel_sheet(content, template_keys=None):
    """The worksheet of an Excel file to use: the first one, unless only another sheet has
    the ReDU template columns (e.g. instructions on sheet 1, the table on sheet 2)."""
    sheets = pd.read_excel(io.BytesIO(content), dtype=str, sheet_name=None)
    if not sheets:
        return None
    for df in sheets.values():
        df.columns = [str(c).strip() for c in df.columns]
    frames = list(sheets.values())
    if template_keys is None or is_template_sheet(frames[0], template_keys):
        return frames[0]
    redu = [df for df in frames[1:] if is_template_sheet(df, template_keys)]
    return redu[0] if len(redu) == 1 else frames[0]


def read_sheet(content, name, template_keys=None):
    """Reads a tabular metadata file (tsv/txt/csv/xlsx/xls) as strings, or returns None."""
    lower = name.lower()
    try:
        if lower.endswith(('.xlsx', '.xls')):
            # needs openpyxl (.xlsx) / xlrd (.xls); without them the file is skipped
            try:
                return _excel_sheet(content, template_keys)
            except ValueError as e:
                # no Excel file at all (no .xls/.xlsx signature): read as text below; 26 of the 28
                # .xls candidates of the 2026-10-15 run were tab-separated text (Spectronaut exports, ...)
                if not str(e).startswith('Excel file format cannot be determined'):
                    raise
        for encoding in ('utf-8', 'latin-1'):
            try:
                text = content.decode(encoding)
                break
            except UnicodeDecodeError:
                continue
        text = text.lstrip('\ufeff')
        separators = [',', '\t', ';'] if lower.endswith('.csv') else ['\t', ',']
        for sep in separators:
            df = pd.read_csv(io.StringIO(text), sep=sep, dtype=str)
            if df.shape[1] > 1:
                df.columns = [str(c).strip() for c in df.columns]
                return df
    except Exception as e:
        print(f"Could not read {name}: {type(e).__name__}: {e}")
    return None


def _canonical_column(df, target, template_keys):
    """Renames the column standing for target (e.g. 'ATTRIBUTE_filename') to target."""
    if target in df.columns:
        return df
    for column in df.columns:
        if template_column(column, template_keys) == target:
            return df.rename(columns={column: target})
    return df


def _sample_key(filename):
    """File name without folders, upper/lower case and data-file extension, so a newer
    version listing x.mzML also describes the x.mzXML of an older version."""
    base = os.path.basename(str(filename).strip().replace('\\', '/')).lower()
    return re.sub(r'\.(mzml|mzxml|raw|d|wiff|cdf|mzdata|mgf)$', '', base)


# Rows that an older version (or the MassIVE sheet of a dataset with a GitHub sheet) has for
# ANOTHER dataset only fill fields of that dataset's own rows for the same file, and never add
# a row (a dataset's own sheet wins): once all sheets are downloaded they lose every field the
# dataset's own sheets have an entry for, and rows that describe another sample or have nothing
# left to fill are dropped (keep_fields_own_sheets_leave_empty); the rest is saved in a separate
# file with this mark in its name. The name matching step keeps a row of such a file only if a
# row from the dataset's own metadata names the same file, and the merge step fills only fields
# the own rows leave missing. E.g. MSV000083559's full sheet, uploaded by mistake as a version of
# MSV000081571's, fills 11-14 fields of 454 files that MSV000083559's own GitHub sheet leaves out.
FILL_ONLY_MARK = '_fill_only'


def _filled_down_accessions(accession, dataset, source=''):
    """A dataset's sheet whose MassiveID column counts up row by row from the dataset (MSV000100809, MSV000100810,
    ..., MSV000100844: a spreadsheet cell dragged down) describes the dataset's own files: all its rows are the
    dataset's. Any other column of accessions is kept."""
    m = re.fullmatch(r'(R?MSV)(\d+)', str(dataset))
    if m is None or len(accession) < 3:
        return accession
    parts = accession.str.extract(r'^(R?MSV)(\d+)$')
    if parts[1].isna().any() or (parts[0] != m.group(1)).any():
        return accession
    numbers = parts[1].astype(int).tolist()
    if numbers[0] != int(m.group(2)) or any(b - a != 1 for a, b in zip(numbers, numbers[1:])):
        return accession
    print(f"  {source}: MassiveID {accession.iloc[0]} .. {accession.iloc[-1]} counts up row by row (filled down): "
          f"all {len(accession)} rows are {dataset}'s")
    return pd.Series(dataset, index=accession.index)


def combine_versions(sheets, dataset, template_keys, skip_first=0):
    """Rows from several metadata files of a dataset, given newest first, as (rows, fill-only
    rows), each None if empty. Rows of the newest file are all kept; an older file only adds
    rows for files (same dataset, same file name ignoring folders, case and .mzML/.mzXML) that
    no newer file describes: rows for this dataset to the first table, rows for other datasets
    to the second (see FILL_ONLY_MARK). The first skip_first files (GitHub sheets, kept as their
    own files) only mark the files they describe; their rows are in neither table."""
    described = set()
    parts, fill_only = [], []
    for rank, (df, source) in enumerate(sheets):
        df = _canonical_column(df, 'filename', template_keys)
        df = _canonical_column(df, 'MassiveID', template_keys)
        if 'filename' not in df.columns:
            continue
        if 'MassiveID' not in df.columns:
            df = df.assign(MassiveID=dataset)
        df = df.copy()
        accession = df['MassiveID'].fillna('').astype(str).str.strip()
        accession = accession.where(accession.str.match(r'^R?MSV\d+$'), dataset)
        filled_down = _filled_down_accessions(accession, dataset, source)
        if rank > 0 or not filled_down.equals(accession):
            accession = filled_down
            df['MassiveID'] = accession
        keys = list(zip(accession, df['filename'].map(_sample_key)))
        # rows without a file name (empty template rows) describe nothing
        has_name = ~df['filename'].fillna('').astype(str).str.strip().str.lower().isin(['', 'nan'])
        new = [rank == 0 or (named and k not in described) for k, named in zip(keys, has_name)]
        described.update(k for k, named in zip(keys, has_name) if named)
        if rank < skip_first:
            continue
        kept = df[new]
        if rank == 0:
            parts.append(kept)
            continue
        own = (accession == dataset)[new]
        print(f"  {source}: {int(sum(new))} of {len(df)} rows describe files no newer version describes"
              + (f" ({int((~own).sum())} of them for other datasets: fill only)" if (~own).any() else ""))
        parts.append(kept[own])
        fill_only.append(kept[~own])
    parts = [p for p in parts if len(p)]
    fill_only = [p for p in fill_only if len(p)]
    return (pd.concat(parts, ignore_index=True, sort=False) if parts else None,
            pd.concat(fill_only, ignore_index=True, sort=False) if fill_only else None)


def _blank(value):
    return pd.isna(value) or str(value).strip().lower() in ('', 'nan', 'missing value')


# what a sample is: a fill-only row that gives another organism (taxonomy ID) than the dataset's
# own sheet describes another sample (e.g. Mus musculus for MSV000085862's Nepenthes files) and
# fills nothing. (SampleType and body part are not compared here: the raw sheets of different
# template generations name the same sample differently, e.g. 'biofluid' / 'animal'.)
IDENTITY_COLUMNS = ('NCBITaxonomy',)
_PLACEHOLDERS = {'not applicable', 'not collected', 'not specified', 'not available', 'ml import: not available',
                 'na', 'n/a', 'none', 'unknown'}


# values that carry no information to fill an own row with (free-text placeholders)
_NO_INFORMATION = {'na', 'n/a', 'nan', 'not available', 'ml import: not available', 'unknown', 'not specified'}


def _identity_value(value):
    """Comparable form of a real value ('9606|Homo sapiens' -> '9606'; several organisms, 'ID|Name||ID|Name' or
    'ID|Name, ID|Name': their distinct IDs, sorted, joined by '||'), or None for placeholders."""
    value = str(value).strip().lower()
    if value in _PLACEHOLDERS:
        return None
    parts = submitted_taxonomy_parts(value)
    if len(parts) > 1:
        return MULTI_SEP.join(sorted({p.split('|')[0].strip() for p in parts}))
    return value.split('|')[0].strip() if '|' in value else value


def keep_fields_own_sheets_leave_empty(fill_only, own_sheets, template_keys):
    """fill_only: rows for other datasets (see FILL_ONLY_MARK); own_sheets: [(table, dataset of
    the file)] of all metadata files saved for the datasets themselves (MassIVE and GitHub); only
    their rows for that dataset count. A fill-only row of a file (dataset, file name as in
    combine_versions) that an own row describes as another sample (IDENTITY_COLUMNS) is dropped.
    Otherwise a field of it is kept only where no own row of the file has any entry in that
    column, not even 'not applicable' or 'not collected': an older copy must not bring back what
    the dataset's own, newer sheet replaced (e.g. 'male' on MSV000083463's breast milk samples,
    now 'not applicable'). Rows left with no field to fill are dropped. Returns (rows, counts)."""
    fill_only = _canonical_column(_canonical_column(fill_only, 'filename', template_keys), 'MassiveID', template_keys)
    keys = list(zip(fill_only['MassiveID'].astype(str).str.strip(), fill_only['filename'].map(_sample_key)))
    wanted = set(keys)
    # (dataset, file) -> template column -> comparable entries of the own rows
    present = collections.defaultdict(lambda: collections.defaultdict(set))
    for df, dataset in own_sheets:
        df = _canonical_column(_canonical_column(df, 'filename', template_keys), 'MassiveID', template_keys)
        if 'filename' not in df.columns:
            continue
        accession = df['MassiveID'].fillna('').astype(str).str.strip() if 'MassiveID' in df.columns \
            else pd.Series(dataset, index=df.index)
        accession = accession.where(accession.str.match(r'^R?MSV\d+$'), dataset)
        columns = [(j, template_column(c, template_keys)) for j, c in enumerate(df.columns)]
        columns = [(j, t) for j, t in columns if t not in (None, 'filename', 'MassiveID')]
        for i, key in enumerate(zip(accession, df['filename'].map(_sample_key))):
            if key in wanted and key[0] == dataset:
                for j, t in columns:
                    value = df.iat[i, j]
                    if not _blank(value):
                        present[key][t].add(_identity_value(value))
    columns = [(j, template_column(c, template_keys)) for j, c in enumerate(fill_only.columns)]
    columns = [(j, t) for j, t in columns if t not in (None, 'filename', 'MassiveID')]
    fill_only = fill_only.copy()
    keep = []
    counts = collections.Counter()
    for i, key in enumerate(keys):
        own = present.get(key, {})
        conflict = False
        for j, t in columns:
            value = fill_only.iat[i, j]
            if t in IDENTITY_COLUMNS and not _blank(value) and _identity_value(value) is not None:
                real = own.get(t, set()) - {None}
                if real and _identity_value(value) not in real:
                    conflict = True
        if conflict:
            counts['dropped_other_sample'] += 1
            keep.append(False)
            continue
        filled = 0
        for j, t in columns:
            if t in own:
                fill_only.iat[i, j] = ''
            elif _blank(fill_only.iat[i, j]):
                pass
            elif str(fill_only.iat[i, j]).strip().lower() in _NO_INFORMATION:
                fill_only.iat[i, j] = ''   # a placeholder is nothing to fill with
            else:
                filled += 1
        counts['kept' if filled else 'dropped_nothing_to_fill'] += 1
        keep.append(filled > 0)
    return fill_only[keep], counts


# Proteomics datasets are not taken in through other-named sheets. Same signals and
# order as the survey's dataset classification, from the PROXI record and the cache.
_METABOLOMICS_TERMS = re.compile(r'(?i)metabolom|metabolite|lipidom|\blipid|natural product|small[- ]molecule|exposom|molecular network|\bFBMN\b|feature[- ]based|mzmine|spectral librar|secondary metabol|untargeted|\bLC-?MS/?MS\b.*extract|\bmetabolic profil|volatil|\bDOM\b|dissolved organic|xenobiotic|drug metabol|bile acid|glycan|oligosacchar|polyketide|alkaloid|terpen|flavon|phenolic|peptidic natural|siderophore|lipopeptide|\bMASST\b|chemical standard|reference standard|food|\bdiet\b|plant extract|fecal|stool')
_PROTEOMICS_TERMS = re.compile(r'(?i)proteom|peptid(?!ic natural)|phospho|\bTMT\b|iTRAQ|SILAC|ubiquit|\bSUMO|glycoproteo|cross-?link|interactom|immunopeptid|top-?down|\bPTM|tryp(sin|tic)|\bdigest|histone|acetylom|proteoform|\bDIA\b|SWATH|immunoprecipitation|\bIP-MS|\bAP-MS|BioID|kinase|protein|\bHLA\b|\bMHC\b|antibod|\bPRM\b|\bSRM\b|MS/MS of proteins|deep learning.*spectra|PXD\d+')
_PROTEOMICS_MODIFICATIONS = re.compile(r'(?i)UNIMOD|\bMOD:|oxidation|carbamidomethyl|phospho|acetyl|TMT|iTRAQ|deamid|methyl')
PROTEOMICS_FILE_EXTENSIONS = ('.fasta', '.mzid', '.mzidentml', '.pepxml', '.protxml', '.msf', '.pdresult', '.dat', '.blib')


def fetch_proxi(session, accession, retries=3):
    for attempt in range(1, retries + 1):
        try:
            r = session.get(PROXI_URL.format(accession), timeout=(10, 60))
            if r.status_code == 200:
                return json.loads(r.content.decode("utf-8", errors="replace"))
            if r.status_code < 500 and r.status_code != 429:
                return None
        except (requests.RequestException, ValueError) as e:
            print(f"PROXI attempt {attempt} failed for {accession}: {e}")
        time.sleep(min(2 ** attempt, 30))
    return None


def cache_dataset_signals(accession):
    """(number of proteomics identification files, set of cache sample types) of a dataset."""
    def query(extra):
        r = requests.get(CACHE_FILENAME_URL, params={"dataset": accession, "_size": 0, **extra}, timeout=300)
        r.raise_for_status()
        return r.json()
    ext_where = " or ".join(f"filepath like '%{ext}'" for ext in PROTEOMICS_FILE_EXTENSIONS)
    n_proteomics_files = int(query({"_where": f"({ext_where})"}).get("filtered_table_rows_count") or 0)
    facet = query({"_facet": "sample_type"}).get("facet_results", {}).get("sample_type", {})
    sample_types = {str(f.get("value")) for f in facet.get("results", []) if f.get("count")}
    return n_proteomics_files, sample_types


def dataset_class(proxi, n_proteomics_files, sample_types):
    """'metabolomics', 'proteomics' or 'unclear' for a dataset without GNPS/ReDU metadata."""
    if not proxi:
        return 'unclear'
    def text(entries):
        return '; '.join(str(e.get('value') or '') for e in entries or [] if isinstance(e, dict))
    title = str(proxi.get('title') or '')
    keywords = text(proxi.get('keywords'))
    summary = str(proxi.get('summary') or '')[:600]
    modifications = '; '.join(str(m.get('name') or '') + ' ' + str(m.get('value') or '')
                              for m in proxi.get('modifications') or [] if isinstance(m, dict)
                              and m.get('accession') != 'MS:1002864')
    title_keywords = title + ' ; ' + keywords
    dataset_type = re.search(r'DatasetType:\s*([^;]*)', keywords)
    dataset_type = dataset_type.group(1).strip() if dataset_type else ''
    if re.match(r'(?i)metabolomics|other \((.*lipidom|.*metabolom|exposom|xenobiot|pfas|glycomics|np|natural)', dataset_type):
        return 'metabolomics'
    if re.match(r'(?i)proteomics|other \((.*prote|.*peptid|hdx|native|intact|.*protein|msp-ms)', dataset_type):
        return 'proteomics'
    metabolomics_kw = bool(_METABOLOMICS_TERMS.search(title_keywords))
    proteomics = n_proteomics_files > 0 or bool(_PROTEOMICS_MODIFICATIONS.search(modifications)) \
        or bool(_PROTEOMICS_TERMS.search(title_keywords))
    gnps = 'GNPS' in sample_types or bool(re.search(r'(?i)(^|[^a-z])GNPS', title)) \
        or bool(re.search(r'(?i)^(MetaboLights|Metabolomics Workbench) (MTBLS|ST)\d+', title))
    if gnps and not proteomics:
        return 'metabolomics'
    if gnps and proteomics:
        return 'metabolomics' if metabolomics_kw and not (n_proteomics_files or _PROTEOMICS_MODIFICATIONS.search(modifications)) else 'unclear'
    if metabolomics_kw and not proteomics:
        return 'metabolomics'
    if proteomics:
        return 'proteomics' if not metabolomics_kw else 'unclear'
    if _PROTEOMICS_TERMS.search(summary) and not _METABOLOMICS_TERMS.search(summary):
        return 'proteomics'
    if 'MASSIVE' in sample_types and 'GNPS' not in sample_types and not _METABOLOMICS_TERMS.search(summary):
        return 'proteomics'
    if _METABOLOMICS_TERMS.search(summary) and not _PROTEOMICS_TERMS.search(summary) and 'MASSIVE' not in sample_types:
        return 'metabolomics'
    return 'unclear'


def _dataset_path(dataset, filepath):
    """Returns <dataset>/<filepath>, without doubling the prefix if filepath already has it."""
    if filepath.startswith(dataset + "/"):
        return filepath
    return dataset + "/" + filepath


def _update_date(link):
    """Date of the MassIVE update a file <dataset>/<path> came with (updates/<YYYY-MM-DD>_<user>_<id>/),
    or '' for a file of the original submission, which is older than every update."""
    match = re.match(r'updates/(\d{4}-\d{2}-\d{2})_', link.partition('/')[2])
    return match.group(1) if match else ''


def order_versions(links, modify_time):
    """Metadata files <dataset>/<path> of one dataset, given in dataset cache create_time order
    (newest first), ordered newest first by when they were put on MassIVE. create_time is when
    the cache first saw a file: re-indexing in 2024 gave old files new times, which put an older
    version first (e.g. MSV000090940: its 2023-01-11 update before the 2023-06-09 one). The date
    of the update a file came with decides; files of the same date (or all of the original
    submission) are ordered by their modification time on MassIVE (modify_time(link), asked only
    for them), and keep the create_time order if that is not known for all of them."""
    dates = [_update_date(link) for link in links]
    tied = [link for link, date in zip(links, dates) if dates.count(date) > 1]
    times = {link: modify_time(link) for link in tied}
    if not all(times.values()):
        print(f"WARNING: no MassIVE modification time for {[l for l, t in times.items() if not t]}; "
              f"versions of the same date keep the dataset cache order: {tied}")
        times = {}
    # (sorted keeps the given order of equal keys, also with reverse=True)
    return sorted(links, key=lambda link: (_update_date(link), times.get(link) or ''), reverse=True)


def _retry_after(response):
    """Seconds a 429/503 answer asks to wait (Retry-After: seconds or an HTTP date), or None."""
    value = (response.headers.get('Retry-After') or '').strip()
    if not value:
        return None
    if value.isdigit():
        return int(value)
    try:
        from email.utils import parsedate_to_datetime
        import datetime
        return max(0, int((parsedate_to_datetime(value) - datetime.datetime.now(datetime.timezone.utc)).total_seconds()))
    except (TypeError, ValueError, OverflowError):
        return None


# MassIVE's HTTP endpoint throttles (HTTP 429, without Retry-After) for minutes at a time: a
# request answered 200 and the next ones, 10 s to 4 min later, 429 (2026-10-14). A throttled
# request is retried, one at a time, after growing pauses (or the pause Retry-After asks for),
# within a budget for the whole run: the endpoint is only the fallback for files FTPS does not
# deliver (1 of 903 files on 2026-10-14), so if FTPS fails altogether the run is not held up
# for hours. Past the budget, and for other errors, the short retries of before apply.
HTTP_THROTTLE_WAITS = (30, 60, 120, 240, 480, 600, 600)
HTTP_THROTTLE_BUDGET = 2400
HTTP_THROTTLE_WAITED = [0]


def _download_metadata_file(session, url, max_retries=5, timeout=120):
    """Downloads one file from MassIVE, retrying on throttling (429) and server errors.

    Returns the content, or None if the file could not be downloaded. Error pages are
    never returned, so they cannot end up saved as metadata.
    """
    attempt = 0
    while True:
        attempt += 1
        wait = None
        try:
            r = session.get(url, verify=False, timeout=timeout)
        except requests.RequestException as e:
            print(f"Attempt {attempt} failed for {url}: {e}")
        else:
            if r.status_code == 200:
                if r.content.lstrip()[:15].lower().startswith((b'<!doctype html', b'<html')):
                    print(f"Attempt {attempt}: an HTML page instead of a metadata file for {url}")
                    return None
                return r.content
            print(f"Attempt {attempt} bad status {r.status_code} for {url}")
            # 4xx other than throttling will not succeed on retry
            if r.status_code < 500 and r.status_code != 429:
                return None
            if r.status_code in (429, 503) and attempt <= len(HTTP_THROTTLE_WAITS):
                asked = _retry_after(r)
                planned = min(asked if asked is not None else HTTP_THROTTLE_WAITS[attempt - 1], 900)
                if HTTP_THROTTLE_WAITED[0] + planned <= HTTP_THROTTLE_BUDGET:
                    wait = planned
                    HTTP_THROTTLE_WAITED[0] += wait
        if wait is None:
            if attempt >= max_retries:
                return None
            wait = min(2 ** attempt, 60)
        print(f"Waiting {wait} s before attempt {attempt + 1} for {url}")
        time.sleep(wait)


class MassiveFTPS:
    """Anonymous explicit-FTPS access to MassIVE (massive-ftp.ucsd.edu).

    Files live under version roots (v01.., x01, z01, ..) and one dataset can be split
    across several of them, so an accession -> roots index is built once.
    Recommended over the throttled ProteoSAFe/DownloadResultFile HTTP endpoint.
    """

    def __init__(self, host="massive-ftp.ucsd.edu", timeout=120):
        self.host = host
        self.timeout = timeout
        self.ftp = None
        self.index = None
        self.index_complete = False
        # set by download(): MassIVE does not have the file (see there)
        self.missing = False

    def _connect(self):
        ftp = FTP_TLS(self.host, timeout=self.timeout)
        ftp.login("anonymous", "")
        ftp.prot_p()
        ftp.encoding = "utf-8"
        self.ftp = ftp

    def _build_index(self):
        index = collections.defaultdict(list)
        complete = True
        for root in sorted(self.ftp.nlst()):
            try:
                for entry in self.ftp.nlst(root):
                    index[entry.split('/')[-1]].append(root)
            except ftp_errors as e:
                print(f"Could not list FTPS root {root}: {e}")
                complete = False
        self.index = index
        self.index_complete = complete
        print(f"FTPS index built for {len(index)} accessions")

    def _ready(self):
        if self.ftp is None:
            self._connect()
        if self.index is None:
            self._build_index()

    def download(self, dataset_path, retries=3):
        """Returns the content of <dataset>/<path>, or None if it could not be fetched.
        Afterwards self.missing is True if MassIVE does not have the file: every FTPS version
        root of the dataset answered that it does not exist there (550). Such a file is only
        listed by the dataset cache (e.g. MSV000086415/updates/2021-04-01_jzemlin_2ca71553/,
        whose dataset holds only ccms_peak/ on MassIVE), so asking again elsewhere is futile."""
        self.missing = False
        dataset, _, file_path = dataset_path.partition('/')
        for attempt in range(1, retries + 1):
            try:
                self._ready()
                self.ftp.voidcmd("TYPE I")
                roots = self.index.get(dataset, [])
                for root in roots:
                    remote = f"{root}/{dataset}/{file_path}"
                    try:
                        self.ftp.size(remote)
                    except error_perm:
                        continue  # not in this root
                    buffer = io.BytesIO()
                    self.ftp.retrbinary(f"RETR {remote}", buffer.write, blocksize=1 << 20)
                    return buffer.getvalue()
                self.missing = bool(roots) and self.index_complete
                return None
            except (OSError, EOFError) + ftp_errors as e:
                print(f"FTPS attempt {attempt} failed for {dataset_path}: {e}")
                self.close()
                time.sleep(min(2 ** attempt, 30))
        return None

    def modify_time(self, dataset_path, retries=3):
        """Modification time of <dataset>/<path> on MassIVE (MDTM, 'YYYYMMDDHHMMSS' UTC), or None."""
        dataset, _, file_path = dataset_path.partition('/')
        for attempt in range(1, retries + 1):
            try:
                self._ready()
                for root in self.index.get(dataset, []):
                    try:
                        reply = self.ftp.sendcmd(f"MDTM {root}/{dataset}/{file_path}")
                    except error_perm:
                        continue  # not in this root
                    value = reply[4:].strip() if reply.startswith('213') else ''
                    return value if re.fullmatch(r'\d{14}(\.\d+)?', value) else None
                return None
            except (OSError, EOFError) + ftp_errors as e:
                print(f"FTPS attempt {attempt} (MDTM) failed for {dataset_path}: {e}")
                self.close()
                time.sleep(min(2 ** attempt, 30))
        return None

    def close(self):
        if self.ftp is not None:
            try:
                self.ftp.close()
            except Exception:
                pass
        self.ftp = None


def _factor_file_column(table, template_keys):
    """the column of a table (without a sheet to match) that names MS data files: the one with most such names
    (at least half of its values), else the template's filename column, else None"""
    best, n = None, 0
    for c in table.columns:
        values = table[c].dropna().astype(str).str.strip()
        values = values[values != '']
        hits = int(values.str.contains(_MS_FILE_VALUE).sum())
        if hits > n and hits >= 0.5 * len(values):
            best, n = c, hits
    if best is None:
        best = next((c for c in table.columns if template_column(c, template_keys) == 'filename'), None)
    return best


def factor_sheet(dataset, tables, template_keys, allowed_terms):
    """For a dataset without a sheet: its files ([(path, table)]) as a ReDU-format table of MassiveID, filename
    and SampleGroupFreeText (dataset_factors.add_factors over the files the tables name; only rows with a group
    text), and the factors added; (None, []) if none"""
    names = collections.OrderedDict()
    for _, table in dataset_factors.same_column_tables(tables):
        column = _factor_file_column(table, template_keys)
        if column is None:
            continue
        for value in table[column].dropna().astype(str).str.strip():
            key = _sample_key(value)
            if key and key not in names:
                names[key] = os.path.basename(value.replace('\\', '/'))
    if len(names) < 2:
        return None, []
    sheet = pd.DataFrame({'MassiveID': dataset, 'filename': list(names.values())})
    sheet, added = dataset_factors.add_factors(sheet, tables, lambda c: template_column(c, template_keys), _sample_key,
                                               allowed_terms)
    if not added:
        return None, []
    sheet = sheet[sheet['SampleGroupFreeText'] != dataset_factors.MISSING]
    return (sheet, added) if len(sheet) else (None, [])


def add_dataset_factors(folder, saved, github_files, fetch, template_keys, allowed_terms=None):
    """SampleGroupFreeText of each MassIVE dataset's sheets in the folder (the saved MassIVE sheets, not the
    fill-only ones, and the GitHub sheets) from their extra columns and the dataset's other metadata files
    (FACTOR_SHEETS_WHERE, up to MAX_SHEET_BYTES); a sheet is rewritten only when a factor is added. MassIVE
    datasets without a sheet get a factor sheet of their own from their metadata files (up to
    NO_SHEET_MAX_BYTES; factor_sheet, <MSV>_factors_gnps_metadata.tsv)."""
    sheets = collections.defaultdict(list)
    for path in list(saved) + [p for paths in github_files.values() for p in paths]:
        name = os.path.basename(path)
        dataset = name.split('_')[0].split('.')[0]
        if FILL_ONLY_MARK not in name and re.match(r'^R?MSV\d+$', dataset):
            sheets[dataset].append(path)
    # every dataset of the folder (also one whose sheets are all fill-only) counts as one with a sheet
    with_sheet = {os.path.basename(p).split('_')[0].split('.')[0] for p in list(saved) + [p for ps in github_files.values() for p in ps]}
    listing = list_cache_files(FACTOR_SHEETS_WHERE)
    listing = listing[listing['dataset'].astype(str).str.match(r'^R?MSV\d+$')]
    size = pd.to_numeric(listing['size'], errors='coerce').fillna(0)
    no_sheet = ~listing['dataset'].isin(with_sheet)
    listing = listing[(listing['dataset'].isin(set(sheets)) & (size <= MAX_SHEET_BYTES)) | (no_sheet & (size <= NO_SHEET_MAX_BYTES))]
    tables = collections.defaultdict(list)
    for dataset, filepath in sorted(zip(listing['dataset'], listing['filepath'])):
        link = _dataset_path(dataset, filepath)
        content = fetch(link)
        table = read_sheet(content, link, template_keys) if content is not None else None
        if table is not None:
            tables[dataset].append((filepath, table))
    print(f"Other metadata files of the MassIVE datasets: {len(listing)} listed "
          f"({int(no_sheet[listing.index].sum())} of datasets without a sheet), "
          f"{sum(map(len, tables.values()))} read, of {len(tables)} datasets")
    column = lambda c: template_column(c, template_keys)
    counts = collections.Counter()
    for dataset, paths in sorted(sheets.items()):
        for path in paths:
            with open(path, 'rb') as handle:
                sheet = read_sheet(handle.read(), path)
            if sheet is None:
                continue
            sheet = _canonical_column(_canonical_column(sheet, 'filename', template_keys), 'SampleGroupFreeText', template_keys)
            if 'filename' not in sheet.columns:
                continue
            sheet, added = dataset_factors.add_factors(sheet, tables.get(dataset, []), column, _sample_key, allowed_terms)
            # BioSampleAccession from accession cells of the sheet's other columns and of the dataset's files
            sheet = _canonical_column(sheet, 'BioSampleAccession', template_keys)
            sheet, biosamples = dataset_factors.add_biosamples(sheet, tables.get(dataset, []), _sample_key)
            if added or biosamples:
                sheet.to_csv(path, sep='\t', index=False)
            if biosamples:
                counts['sheets with BioSampleAccession'] += 1
                counts['rows with BioSampleAccession'] += biosamples
                print(f"{dataset}: BioSampleAccession on {biosamples} rows")
            if added:
                counts['sheets'] += 1
                counts['factors'] += len(added)
                print(f"{dataset}: sample groups from {', '.join(f'{f} ({s})' for s, f, _, _ in added)}")
    for dataset in sorted(set(tables) - with_sheet):
        try:
            sheet, added = factor_sheet(dataset, tables[dataset], template_keys, allowed_terms)
        except Exception as e:
            print(f"{dataset}: no factor sheet ({type(e).__name__}: {e})")
            continue
        if sheet is None:
            continue
        sheet.to_csv(os.path.join(folder, f"{dataset}{FACTOR_SHEET_MARK}_gnps_metadata.tsv"), sep='\t', index=False)
        counts['factor_sheets (datasets without a sheet)'] += 1
        counts['factor_sheet_rows'] += len(sheet)
        print(f"{dataset} (no sheet): {len(sheet)} rows, sample groups from {', '.join(f'{f} ({s})' for s, f, _, _ in added)}")
    print(f"Sample groups from the datasets' metadata: {dict(counts)}")


def main():
    # Args parse
    parser = argparse.ArgumentParser(description='Download GNPS files')
    parser.add_argument('output_metadata_folder')
    parser.add_argument('--allowed_terms', default=os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'data', 'allowed_terms.json'),
                        help='allowed terms json (its column names recognise ReDU-format sheets; its allowed terms are used for the sample groups, dataset_factors.py)')
    parser.add_argument('--no_other_sheets', action='store_true', help='only read files named *gnps_metadata.tsv')
    parser.add_argument('--no_dataset_factors', action='store_true',
                        help="no SampleGroupFreeText from the sheets' extra columns and the datasets' other metadata files")
    args = parser.parse_args()

    with open(args.allowed_terms) as f:
        allowed_terms = json.load(f)
    template_keys = set(allowed_terms.keys())

    # Print message to indicate importing is done
    print("echo Importing Done!")


    # If the MassIVE metadata files cannot be listed completely, none are read (an incomplete
    # listing would silently drop datasets) and the script exits with an error after the
    # GitHub metadata is passed on; the MassIVE rows of earlier runs are carried forward by
    # saveOlderData
    listing_errors = []
    try:
        gnps_df = download_gnps_metadata()
    except Exception as e:
        listing_errors.append(f"could not list the MassIVE *gnps_metadata.tsv files ({type(e).__name__}: {e})")
        print(f"ERROR: {listing_errors[-1]}; no MassIVE metadata is read this run, only the GitHub metadata", file=sys.stderr)
        gnps_df = pd.DataFrame(columns=['dataset', 'filepath', 'create_time'])

    # Print message to indicate that the CSV file has been read
    print("echo GNPS CSV Read Done!")

    # Convert the create time column to a datetime format (ISO8601: the cache writes times with
    # and without fractional seconds, and an inferred format would turn the others into NaT)
    gnps_df['create_time'] = pd.to_datetime(gnps_df['create_time'], errors='coerce', format='ISO8601')


    # All *gnps_metadata.tsv files of a dataset, by create time (missing times count as
    # oldest); ordered newest first by order_versions() before they are downloaded: the
    # newest version is read in full, older versions only add files the newer ones do not
    # describe
    versions = collections.OrderedDict()
    for name, group in gnps_df.groupby('dataset'):
        group = group.sort_values(['create_time', 'filepath'], na_position='first')
        versions[name] = [_dataset_path(name, fp) for fp in reversed(group['filepath'].tolist())]

    # Names of GNPS Files, as dataset-relative paths prefixed with the dataset accession
    # (the cache's filepath column no longer carries the MSV prefix, but the MassIVE
    # download URL needs f.<MSV>/<path>)
    gnps_list = [paths[0] for paths in versions.values()]
    print("Total gnps file are ", len(gnps_list), f"({sum(len(v) for v in versions.values())} versions)")
    os.system("echo Filepath list generated ... ")

    # Get already present github files by listing file paths in the output_metadata_folder
    github_files = collections.defaultdict(list)
    for file in sorted(os.listdir(args.output_metadata_folder)):
        github_files[os.path.basename(file).split(".")[0]].append(os.path.join(args.output_metadata_folder, file))

    # Get list of basenames of existing files without file extension
    existing_files = list(github_files)

    # Files are fetched over FTPS; the (throttled) HTTP endpoint is only a fallback
    download_link = "https://massive.ucsd.edu/ProteoSAFe/DownloadResultFile?forceDownload=true&file=f."
    ftps = MassiveFTPS()
    downloaded_via = collections.Counter()
    print("echo We are downloading now ...")

    # Create a defaultdict to store file paths
    file_paths = collections.defaultdict(list)
    failed_downloads = []
    missing_on_massive = []
    session = requests.Session()

    def fetch(link, http_if_missing=False):
        content = ftps.download(link)
        if content is not None:
            downloaded_via["FTPS"] += 1
            return content
        if ftps.missing:
            # the dataset cache lists a file that no FTPS version root of the dataset has
            # (e.g. MSV000086415's only sheet: FTPS has just its ccms_peak/ folder). The HTTP
            # endpoint served such files to earlier ReDU runs, so a *gnps_metadata.tsv is
            # asked there; ftps.missing stays set, so if HTTP fails too the next version counts
            if not http_if_missing:
                print(f"Not on MassIVE (no FTPS version root of the dataset has it; listed only by the dataset cache): {link}")
                missing_on_massive.append(link)
                return None
            print(f"Not on MassIVE's FTPS (no version root of the dataset has it); asking the HTTP endpoint: {link}")
            content = _download_metadata_file(session, download_link + link)
            if content is not None:
                downloaded_via["HTTP (not on FTPS)"] += 1
            else:
                print(f"Not on MassIVE (not on FTPS, and the HTTP endpoint did not deliver it): {link}")
                missing_on_massive.append(link)
            return content
        content = _download_metadata_file(session, download_link + link)
        if content is not None:
            downloaded_via["HTTP"] += 1
        else:
            failed_downloads.append(link)
        return content

    def save(msv_id, index, content, links, mark=''):
        # The dataset accession leads the name so the harmonization step can recover it
        # for files that lack a MassiveID column
        file_name = os.path.join(args.output_metadata_folder, f"{msv_id}_{index}{mark}_gnps_metadata.tsv")
        file_paths["sys_name"].append(file_name)
        file_paths["svr_name"].append(';'.join(links))
        with open(file_name, 'wb') as f:
            f.write(content)

    # fill-only rows are written once all sheets are downloaded (keep_fields_own_sheets_leave_empty)
    pending_fill_only = []

    def save_fill_only(msv_id, index, fill_only, links):
        if fill_only is not None:
            print(f"{msv_id}: {len(fill_only)} rows for other datasets, only to fill their own rows")
            pending_fill_only.append((msv_id, index, fill_only, links))

    def write_fill_only():
        if not pending_fill_only:
            return
        own_sheets = []
        for path in file_paths["sys_name"] + [p for paths in github_files.values() for p in paths]:
            with open(path, 'rb') as handle:
                df = read_sheet(handle.read(), path)
            if df is not None:
                own_sheets.append((df, os.path.basename(path).split('_')[0].split('.')[0]))
        counts = collections.Counter()
        for msv_id, index, fill_only, links in pending_fill_only:
            fill_only, n = keep_fields_own_sheets_leave_empty(fill_only, own_sheets, template_keys)
            counts.update(n)
            if len(fill_only):
                save(msv_id, index, fill_only.to_csv(sep='\t', index=False).encode('utf-8'), links, mark=FILL_ONLY_MARK)
        print(f"Fill-only rows for other datasets: {dict(counts)}")

    def github_sheets(msv_id):
        """The GitHub sheets of a dataset as [(table, name)], or None if one cannot be read."""
        sheets = []
        for path in github_files[msv_id]:
            with open(path, 'rb') as handle:
                df = read_sheet(handle.read(), path)
            if df is None:
                return None
            sheets.append((df, 'GitHub ' + os.path.basename(path)))
        return sheets

    # Download files from the links in the gnps_list and store them locally
    for index, (msv_id, links) in enumerate(versions.items()):

        # A GitHub sheet describes the dataset: its *gnps_metadata.tsv files on MassIVE only
        # add rows for files the GitHub sheet does not describe (same rule as for an older
        # version; e.g. MSV000083772, 43 files listed only in the MassIVE sheet)
        github = None
        if msv_id in existing_files:
            github = github_sheets(msv_id)
            if github is None:
                print(f"File {msv_id} already present in the folder from github (unreadable here, so its MassIVE sheets are not used)!")
                continue
            print(f"File {msv_id} already present in the folder from github; its MassIVE sheets only add files it does not describe")

        if len(links) > 1:
            links = order_versions(links, ftps.modify_time)
        print(f"Downloading {links[0]}")
        content = fetch(links[0], http_if_missing=True)
        # a newest file MassIVE does not have is no version: the next one is the newest
        while content is None and ftps.missing and len(links) > 1:
            links = links[1:]
            print(f"Downloading {links[0]}")
            content = fetch(links[0], http_if_missing=True)
        if content is None:
            continue
        if len(links) == 1 and github is None:
            save(msv_id, index, content, links)
            continue

        # older versions: the newest file is kept as downloaded when they add nothing
        sheets = []
        newest = read_sheet(content, links[0])
        if newest is None:
            if github is not None:
                print(f"WARNING: could not parse {links[0]}; the MassIVE sheets of {msv_id} are not used")
                continue
            print(f"WARNING: could not parse {links[0]}; older versions are not combined with it")
            save(msv_id, index, content, links[:1])
            continue
        sheets.append((newest, links[0]))
        for link in links[1:]:
            print(f"Downloading older version {link}")
            older = fetch(link)
            older = read_sheet(older, link) if older is not None else None
            if older is not None:
                sheets.append((older, link))
        if github is not None:
            combined, fill_only = combine_versions(github + sheets, msv_id, template_keys, skip_first=len(github))
            save_fill_only(msv_id, index, fill_only, [l for _, l in sheets])
            if combined is None:
                print(f"{msv_id}: the MassIVE sheets describe no file of {msv_id} the GitHub sheet does not describe")
                continue
            print(f"{msv_id}: {len(combined)} rows of the MassIVE sheets for files the GitHub sheet does not describe")
            save(msv_id, index, combined.to_csv(sep='\t', index=False).encode('utf-8'), [l for _, l in sheets])
            continue
        combined, fill_only = combine_versions(sheets, msv_id, template_keys)
        if combined is None or len(combined) <= len(newest):
            save(msv_id, index, content, links[:1])
        else:
            print(f"{msv_id}: {len(combined) - len(newest)} rows from older versions added to {len(newest)}")
            save(msv_id, index, combined.to_csv(sep='\t', index=False).encode('utf-8'), [l for _, l in sheets])
        save_fill_only(msv_id, index, fill_only, [l for _, l in sheets[1:]])

    # ReDU-format sheets with other names, in datasets that have no *gnps_metadata.tsv
    # and no GitHub file
    if not args.no_other_sheets and not listing_errors:
        try:
            other = list_cache_files(OTHER_SHEETS_WHERE)
        except Exception as e:
            listing_errors.append(f"could not list the other metadata sheets ({type(e).__name__}: {e})")
            print(f"ERROR: {listing_errors[-1]}; continuing without them", file=sys.stderr)
            other = pd.DataFrame(columns=["dataset", "filepath", "create_time", "size"])
        # MassIVE datasets only: the cache also lists Workbench (ST...) and MetaboLights
        # (MTBLS...) files, which MassIVE does not serve (each would only cost futile requests)
        other = other[other['dataset'].astype(str).str.match(r'^R?MSV\d+$')]
        # (also checked here: the listing query already asks only for these folders)
        other = other[other['filepath'].astype(str).str.lower().str.startswith(OTHER_SHEETS_TOP_FOLDERS)]
        other = other[~other['dataset'].isin(set(versions) | set(existing_files))]
        extensions = TEMPLATE_SHEET_EXTENSIONS
        for extension, module in (('.xlsx', 'openpyxl'), ('.xls', 'xlrd')):
            try:
                __import__(module)  # pandas needs it to read this Excel format
            except ImportError:
                print(f"WARNING: {module} is not installed; {extension} sheets are not checked")
                extensions = tuple(e for e in extensions if e != extension)
        other = other[other['filepath'].str.lower().str.endswith(extensions)]
        other = other[pd.to_numeric(other['size'], errors='coerce').fillna(0) <= MAX_SHEET_BYTES]
        other['create_time'] = pd.to_datetime(other['create_time'], errors='coerce', format='ISO8601')
        print(f"Checking {len(other)} other metadata sheets in {other['dataset'].nunique()} datasets")
        index = len(versions)
        n_sheets = collections.Counter()
        for msv_id, group in other.groupby('dataset'):
            group = group.sort_values(['create_time', 'filepath'], na_position='first')
            sheets = []
            for filepath in reversed(group['filepath'].tolist()):
                link = _dataset_path(msv_id, filepath)
                content = fetch(link)
                df = read_sheet(content, link, template_keys) if content is not None else None
                if df is None:
                    n_sheets['unreadable'] += 1
                elif not is_template_sheet(df, template_keys):
                    n_sheets['not_redu_format'] += 1
                else:
                    sheets.append((df, link))
            if not sheets:
                continue
            if len(sheets) > 1:
                by_link = {link: (df, link) for df, link in sheets}
                sheets = [by_link[link] for link in order_versions([link for _, link in sheets], ftps.modify_time)]
            try:
                proxi = fetch_proxi(session, msv_id)
                n_proteomics_files, sample_types = cache_dataset_signals(msv_id)
                kind = dataset_class(proxi, n_proteomics_files, sample_types)
            except Exception as e:
                print(f"Could not classify {msv_id} ({e}); its sheets are not used")
                kind = 'unclear'
            if kind != 'metabolomics':
                print(f"Skipping ReDU-format sheets of {msv_id}: dataset classified as {kind}")
                n_sheets[f'redu_format_{kind}_dataset'] += len(sheets)
                continue
            combined, fill_only = combine_versions(sheets, msv_id, template_keys)
            if combined is None:
                continue
            n_sheets['redu_format_used'] += len(sheets)
            print(f"{msv_id}: {len(combined)} rows from ReDU-format sheets {[l for _, l in sheets]}")
            save(msv_id, index, combined.to_csv(sep='\t', index=False).encode('utf-8'), [l for _, l in sheets])
            save_fill_only(msv_id, index, fill_only, [l for _, l in sheets[1:]])
            index += 1
        print(f"Other metadata sheets: {dict(n_sheets)}")

    # (an unexpected sheet must not cost the summary and file_paths.tsv: only the fill-only rows are lost)
    try:
        write_fill_only()
    except Exception as e:
        print(f"ERROR: writing the fill-only rows failed ({type(e).__name__}: {e}); they are left out this run")

    # sample groups from the sheets' extra columns and the datasets' other metadata files (dataset_factors.py);
    # on any error the sheets stay as they are
    if not args.no_dataset_factors:
        try:
            add_dataset_factors(args.output_metadata_folder, file_paths["sys_name"], github_files, fetch, template_keys,
                                allowed_terms)
        except Exception as e:
            print(f"ERROR: sample groups from the datasets' metadata files failed ({type(e).__name__}: {e}); "
                  f"the sheets are used as they are")
    ftps.close()
    print(f"Downloaded metadata files: {dict(downloaded_via)}")
    if missing_on_massive:
        print(f"{len(missing_on_massive)} metadata files listed by the dataset cache are not on MassIVE:")
        for link in missing_on_massive:
            print(f"  {link}")
    if failed_downloads:
        print(f"WARNING: failed to download {len(failed_downloads)} of {len(failed_downloads) + sum(downloaded_via.values())} metadata files:")
        for link in failed_downloads:
            print(f"  {link}")

    # Print message to indicate that downloading has been completed successfully
    print("echo Download has been completed successfully!")

    # Print message to indicate that a TSV file for file paths is being created
    print("echo Creating tsv for file paths ...")

    # Write file paths to a TSV file
    # TODO: Use pandas to write the TSV file    
    with open("file_paths.tsv", "w") as f:
        f.write("LocalName\tServerName\n")
        for i in range(len(file_paths["sys_name"])):
            local = file_paths["sys_name"][i]
            server = file_paths["svr_name"][i]
            f.write(f"{local}\t{server}\n")
        f.close()
    
    # Print message to indicate that the TSV file for file paths has been created
    print("echo Tsv file created for path names!!")
    
    if listing_errors:
        for error in listing_errors:
            print(f"ERROR: {error}", file=sys.stderr)
        sys.exit(2)

    # Print message to indicate that the execution of the code is complete
    print("echo EXECUTION COMPLETE ! HAVE A GOOD DAY ")

    
    

if __name__ == "__main__":
  main()