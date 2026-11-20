"""BioSampleAccession: the INSDC BioSample of a sample (NCBI SAMN, EBI SAMEA, DDBJ SAMD) or its SRA sample
accession (ERS / SRS / DRS), as the metadata gives it; several are joined by '||' (as the organisms of
NCBITaxonomy): a sample and the source it was taken from (MTBLS3091's Sample Name and Source Name).

Only cells that are an accession, or a BioSamples / NCBI BioSample link to one, count: not accessions inside names
('MALLMB02B1_SAMEA7896488_R01_R1', 'SAMN05340949_N', 'FILES/SAMN07448968.CDF') and not lists in one cell (a pool's
samples: MTBLS14508 'Pool composition'), except in the BioSampleAccession column of a ReDU sheet, where the
submitter lists the sample's accessions. A column whose one accession is on every row of 3 or more samples names
no sample of its own (a cell line's or a strain's BioSample: ST003603 SAMN00155972) and is left out
(sample_level_columns).

Measured on the 2026-10-12 metadata mirror (tmp_redu_run15/diag24, 2026-11-20): MetaboLights sheets give them
in Comment[BioSamples accession], Factor Value[BioSamples accession], Sample Name, Source Name, Comment[Derived
from], Factor Value[Animal ID] and Factor Value[BioSamples URL] (32 studies); MassIVE metadata files in
sampleAccession (SDRF) and ATTRIBUTE_biosample.
"""
import re

# several values of one sample, as in the dashboard's multi-value columns (dash_selection.MULTI_SEP)
SEP = '||'
ACCESSION = r'(?:SAM(?:N|EA|D)\d{6,}|[SED]RS\d{6,})'
_ONE = re.compile(r'(?:https?://(?:www\.)?(?:ebi\.ac\.uk/biosamples/samples/|ncbi\.nlm\.nih\.gov/biosample/))?'
                  r'(' + ACCESSION + r')/?', re.I)
_SPLIT = re.compile(r'\s*[|;,]\s*|\s+')


def accession(value):
    """the accession a cell is (or links to), upper case, or None"""
    if value is None:
        return None
    m = _ONE.fullmatch(str(value).strip())
    return m.group(1).upper() if m else None


def accessions(value):
    """the accessions of a cell that lists only accessions ('SAMEA1||SAMEA2', 'SAMN1; SAMN2'), '||'-joined in their
    order, or None (a ReDU sheet's BioSampleAccession column)"""
    if value is None:
        return None
    parts = [p for p in _SPLIT.split(str(value).strip()) if p]
    found = [accession(p) for p in parts]
    if not found or any(a is None for a in found):
        return None
    return SEP.join(dict.fromkeys(found))


def join(values):
    """'||'-joined distinct accessions of several values (each an accession, '||'-joined ones or None)"""
    out = []
    for v in values:
        if v:
            out.extend(p for p in str(v).split('|') if p)
    return SEP.join(dict.fromkeys(out)) or None


def sample_level_columns(table, columns, min_rows=3):
    """{column: per-row accessions (list, None where none)} of the columns whose cells are accessions, without a
    column whose one accession is on every row of min_rows or more rows (it names no sample of its own)"""
    out = {}
    for c in columns:
        values = [accession(v) for v in table[c]]
        given = [v for v in values if v]
        if not given:
            continue
        if len(set(given)) == 1 and len(values) >= min_rows and len(given) == len(values):
            continue
        out[c] = values
    return out
