"""BioSampleSequencing of the final table (and BioSampleAccession from Qiita sample names): which sequencing
data the ENA archive (it mirrors NCBI SRA and DDBJ) has for each row's BioSampleAccession, from ENA's public runs
(portal API, result=read_run) of the accessions (sample_accession SAMN / SAMEA / SAMD, or secondary_sample_accession
ERS / SRS / DRS). The last edit of finalizeTextColumns, on every row (also the rows saveOlderData kept from earlier
runs).

The runs' library strategy and source give one or more of (KIND, in that order):
  amplicon                  strategy AMPLICON (16S / ITS / 18S rRNA, ...), any source
  metatranscriptome         source METATRANSCRIPTOMIC, or RNA strategies (RNA-Seq, ...) on METAGENOMIC material
  shotgun metagenome        source METAGENOMIC, other strategies (WGS, ...)
  transcriptome             source TRANSCRIPTOMIC (also single cell)
  exome                     source GENOMIC, strategy WXS
  targeted capture          source GENOMIC, strategy Targeted-Capture
  chromatin or methylation  source GENOMIC, strategies ChIP-Seq, Bisulfite-Seq, ATAC-seq, MNase-Seq, Hi-C, ...
  genome                    source GENOMIC (also single cell), other strategies (WGS, WGA, ...)
  viral RNA                 source VIRAL RNA
  other                     anything else (SYNTHETIC, OTHER)
Several are joined by '||' (biosample_ids.SEP), as the accessions.
'no public runs': ENA answered and has no run of any of the row's accessions (a sample registered for its
metabolomics data only, runs not released yet, or data in a controlled-access archive such as EGA). Missing
without a BioSampleAccession.

Measured 2026-11-20 on the 2026-10-12 metadata mirror (tmp_redu_run15/diag24): of the BioSamples in MetaboLights
sample sheets, 20 studies' samples have runs (amplicon 1,292 runs, RNA-Seq 753, WGS 318, WXS 76).

Qiita: a row without a BioSampleAccession but with a qiita_sample_name ('<Qiita study ID>.<sample>') gets the
BioSample ENA has under the alias Qiita submits its samples with, 'qiita_sid_<study ID>:<sample name>' (result=sample;
e.g. 13114.palenik.42.s014 of EMP500, MSV000083475: SAMEA7723939, amplicon and shotgun metagenome runs). A Qiita
sample that is not in ENA (not deposited, or the name is not Qiita's) gets no accession; names that are only a study
ID ('11635') or placeholders ('TBD.1') are not looked up.

If ENA does not answer for some accessions or Qiita names (after retries), their rows keep the BioSampleAccession /
BioSampleSequencing of the --old_redu table for the same USI (and, for BioSampleSequencing, the same
BioSampleAccession), else missing value; the run goes on.
"""
import argparse
import io
import re
import sys
import time

import pandas as pd
import requests

from biosample_ids import SEP
from ncbi_database import write_tsv_atomic

MISSING = 'missing value'
COLUMN = 'BioSampleSequencing'
ACCESSION_COLUMN = 'BioSampleAccession'
QIITA_COLUMN = 'qiita_sample_name'
NO_RUNS = 'no public runs'
ENA_SEARCH = 'https://www.ebi.ac.uk/ena/portal/api/search'
FIELDS = 'run_accession,sample_accession,secondary_sample_accession,library_strategy,library_source'
BATCH = 100
RETRIES = 4
TIMEOUT = 300
KIND = ['amplicon', 'metatranscriptome', 'shotgun metagenome', 'transcriptome', 'exome', 'targeted capture',
        'chromatin or methylation', 'genome', 'viral RNA', 'other']
_RNA = {'rna-seq', 'ssrna-seq', 'mirna-seq', 'ncrna-seq', 'fl-cdna', 'est', 'rip-seq', 'mre-seq'}
_CHROMATIN = {'chip-seq', 'chip', 'bisulfite-seq', 'atac-seq', 'mnase-seq', 'dnase-hypersensitivity', 'hi-c',
              'medip-seq', 'mbd-seq', 'faire-seq', 'selex', 'chia-pet', 'tethered chromatin conformation capture'}


def kind(strategy, source):
    """the KIND of a run of this library strategy and source"""
    strategy = str(strategy or '').strip().lower()
    source = str(source or '').strip().upper()
    if strategy == 'amplicon':
        return 'amplicon'
    if source == 'METATRANSCRIPTOMIC' or (source == 'METAGENOMIC' and strategy in _RNA):
        return 'metatranscriptome'
    if source == 'METAGENOMIC':
        return 'shotgun metagenome'
    if source.startswith('TRANSCRIPTOMIC'):
        return 'transcriptome'
    if source.startswith('GENOMIC'):
        if strategy == 'wxs':
            return 'exome'
        if strategy == 'targeted-capture':
            return 'targeted capture'
        if strategy in _CHROMATIN:
            return 'chromatin or methylation'
        return 'genome'
    if source == 'VIRAL RNA':
        return 'viral RNA'
    return 'other'


def _post(session, result, query, fields):
    """ENA portal search: the rows (DataFrame, empty if none), or None if ENA did not answer"""
    for attempt in range(RETRIES):
        try:
            r = session.post(ENA_SEARCH, data={'result': result, 'query': query, 'fields': fields,
                                               'format': 'tsv', 'limit': 0}, timeout=TIMEOUT)
            if r.status_code == 204 or (r.status_code == 200 and not r.text.strip()):
                return pd.DataFrame(columns=fields.split(','))
            if r.status_code == 200:
                return pd.read_csv(io.StringIO(r.text), sep='\t', dtype=str, keep_default_na=False)
            print(f"[{COLUMN}] ENA answered {r.status_code}: {r.text[:200]}", file=sys.stderr)
        except Exception as e:
            print(f"[{COLUMN}] ENA request failed: {type(e).__name__}: {e}", file=sys.stderr)
        time.sleep(10 * (attempt + 1))
    return None


def _query(accessions, session):
    """ENA's runs of the accessions (DataFrame, empty if none), or None if ENA did not answer"""
    query = ' OR '.join(f'secondary_sample_accession="{a}"' if a[1:3] == 'RS' else f'sample_accession="{a}"'
                        for a in accessions)
    return _post(session, 'read_run', query, FIELDS)


_QIITA_NAME = re.compile(r'(\d+)\.(\S.*)')
_QIITA_PLACEHOLDER = re.compile(r'(?i)tbd|na|n/a|none|nan|missing value|not applicable|blank')


def qiita_alias(name):
    """the ENA sample alias of a Qiita sample name ('qiita_sid_13114:13114.palenik.42.s014'), or None"""
    name = str(name or '').strip()
    m = _QIITA_NAME.fullmatch(name)
    if not m or _QIITA_PLACEHOLDER.fullmatch(m.group(2)):
        return None
    return f'qiita_sid_{m.group(1)}:{name}'


def qiita_accessions(names, query=None):
    """{Qiita sample name: its BioSample accession in ENA, '' if ENA has none} for the names ENA answered for"""
    session = requests.Session()
    query = query or (lambda batch: _post(session, 'sample', ' OR '.join(f'sample_alias="{a}"' for a in batch),
                                          'sample_accession,sample_alias'))
    by_alias = {qiita_alias(n): n for n in names if qiita_alias(n)}
    out = {}
    aliases = sorted(by_alias)
    for i in range(0, len(aliases), BATCH):
        batch = aliases[i:i + BATCH]
        rows = query(batch)
        if rows is None:
            continue
        for a in batch:
            out[by_alias[a]] = ''
        for row in rows.to_dict('records'):
            if row.get('sample_alias') in by_alias and row.get('sample_accession'):
                out[by_alias[row['sample_alias']]] = row['sample_accession']
    return out


def fill_from_qiita(df, found, old=None):
    """(df with BioSampleAccession filled from the Qiita names where it is missing, stats). found: qiita_accessions;
    names ENA did not answer for take the --old_redu table's BioSampleAccession of the same USI"""
    df = df.copy()
    if ACCESSION_COLUMN not in df.columns:
        df[ACCESSION_COLUMN] = MISSING
    if QIITA_COLUMN not in df.columns:
        return df, {}
    need = df[ACCESSION_COLUMN].map(lambda v: not _accessions(v)) & df[QIITA_COLUMN].map(lambda n: qiita_alias(n) is not None)
    names = df.loc[need, QIITA_COLUMN].str.strip()
    filled = names.map(lambda n: found.get(n))
    unanswered = filled.isna()
    if unanswered.any() and old is not None and ACCESSION_COLUMN in old.columns and 'USI' in df.columns:
        earlier = dict(zip(old['USI'], old[ACCESSION_COLUMN]))
        filled[unanswered] = df.loc[filled[unanswered].index, 'USI'].map(earlier)
    filled = filled.fillna('').map(lambda v: v if _accessions(v) else '')
    hit = filled != ''
    df.loc[hit[hit].index, ACCESSION_COLUMN] = filled[hit]
    return df, {'rows_with_qiita_name_to_look_up': int(need.sum()), 'rows_given_an_accession_from_qiita': int(hit.sum()),
                'rows_qiita_unanswered': int(unanswered.sum())}


def ena_kinds(accessions, query=None):
    """{accession: set of KIND} for the accessions ENA answered for (an empty set: no runs); the accessions of
    batches ENA did not answer for are left out"""
    session = requests.Session()
    query = query or (lambda batch: _query(batch, session))
    out = {}
    accessions = sorted(set(accessions))
    for i in range(0, len(accessions), BATCH):
        batch = accessions[i:i + BATCH]
        runs = query(batch)
        if runs is None:
            continue
        for a in batch:
            out[a] = set()
        for row in runs.to_dict('records'):
            k = kind(row.get('library_strategy'), row.get('library_source'))
            for a in (row.get('sample_accession'), row.get('secondary_sample_accession')):
                if a in out:
                    out[a].add(k)
    return out


def _accessions(value):
    v = str(value or '').strip()
    return [] if v.lower() in ('', 'nan', MISSING) else [a for a in v.split('|') if a]


def value_of(accessions, kinds):
    """the BioSampleSequencing of a row's accessions, or None if ENA did not answer for one of them"""
    if not accessions:
        return MISSING
    if any(a not in kinds for a in accessions):
        return None
    found = set().union(*(kinds[a] for a in accessions))
    return SEP.join(k for k in KIND if k in found) or NO_RUNS


def derive(df, kinds, old=None):
    """(df with BioSampleSequencing, stats). kinds: ena_kinds of the table's accessions; old: the earlier table's
    USI, BioSampleAccession and BioSampleSequencing (for the accessions ENA did not answer for)"""
    df = df.copy()
    acc = df[ACCESSION_COLUMN] if ACCESSION_COLUMN in df.columns else pd.Series(MISSING, index=df.index)
    by_value = {v: value_of(_accessions(v), kinds) for v in acc.unique()}
    out = acc.map(by_value)
    unanswered = out.isna()
    kept = 0
    if unanswered.any() and old is not None and COLUMN in old.columns and 'USI' in df.columns:
        old_acc = old[ACCESSION_COLUMN] if ACCESSION_COLUMN in old.columns else [MISSING] * len(old)
        earlier = {(u, a): s for u, a, s in zip(old['USI'], old_acc, old[COLUMN])}
        fill = [earlier.get((u, a)) for u, a in zip(df.loc[unanswered, 'USI'], acc[unanswered])]
        out[unanswered] = fill
        kept = sum(1 for f in fill if f is not None)
    out = out.fillna(MISSING).replace('', MISSING)
    if COLUMN in df.columns:
        df[COLUMN] = out
    else:   # next to BioSampleAccession (the order of allowed_terms.json)
        at = df.columns.get_loc(ACCESSION_COLUMN) + 1 if ACCESSION_COLUMN in df.columns else len(df.columns)
        df.insert(at, COLUMN, out)
    stats = {'rows_with_accession': int((acc.map(lambda v: bool(_accessions(v)))).sum()),
             'rows_with_runs': int((~out.isin([MISSING, NO_RUNS])).sum()),
             'rows_no_public_runs': int((out == NO_RUNS).sum()),
             'rows_ena_unanswered': int(unanswered.sum()), 'of_them_kept_from_old_redu': kept}
    return df, stats


def main():
    parser = argparse.ArgumentParser(description='BioSampleSequencing of the final table from ENA (in place)')
    parser.add_argument('table_tsv')
    parser.add_argument('--old_redu', default=None, help='the earlier published table (for what ENA does not answer for)')
    args = parser.parse_args()
    df = pd.read_csv(args.table_tsv, sep='\t', dtype=str, keep_default_na=False)
    old = []

    def earlier():
        """the --old_redu table's USI, BioSampleAccession and BioSampleSequencing (read once), or None"""
        if not old:
            table = None
            if args.old_redu:
                try:
                    wanted = {'USI', ACCESSION_COLUMN, COLUMN}
                    table = pd.read_csv(args.old_redu, sep='\t', dtype=str, keep_default_na=False,
                                        usecols=lambda c: c in wanted)
                except Exception as e:
                    print(f"[{COLUMN}] --old_redu not read ({type(e).__name__}: {e})", file=sys.stderr)
            old.append(table)
        return old[0]

    names = set(df[QIITA_COLUMN].str.strip()) if QIITA_COLUMN in df.columns else set()
    names = {n for n in names if qiita_alias(n)}
    found = qiita_accessions(names) if names else {}
    print(f"[{COLUMN}] {len(names)} Qiita sample names, ENA answered for {len(found)}, "
          f"{sum(1 for a in found.values() if a)} with a BioSample", flush=True)
    df, stats = fill_from_qiita(df, found, earlier() if len(found) < len(names) else None)
    print(f"[{COLUMN}] Qiita: {stats}", flush=True)

    accessions = {a for v in df[ACCESSION_COLUMN].unique() for a in _accessions(v)}
    kinds = ena_kinds(accessions) if accessions else {}
    print(f"[{COLUMN}] {len(accessions)} accessions, ENA answered for {len(kinds)}, "
          f"{sum(1 for k in kinds.values() if k)} with runs", flush=True)
    df, stats = derive(df, kinds, earlier() if len(kinds) < len(accessions) else None)
    print(f"[{COLUMN}] {stats}", flush=True)
    write_tsv_atomic(df, args.table_tsv)


if __name__ == '__main__':
    main()
