"""SampleGroupFreeText of the final table: the text helpers shared by the passes that move parts
of the text into columns of their own (diet_columns.py: Diet / FastingStatus,
istd_exposure_columns.py: InternalStandardsUsed, and the check against Exposure), the removal of
the factors those columns hold, and the group-consistency rule (the last edit of the text,
final_text_columns.py).

A text is 'Factor: value' parts joined by '; '. On GNPS rows the texts come from microbiomeMASST
('Intervention: <type>: <value>'); there each intervention type is a factor of its own. A factor name that
is a template placeholder ('<enter factor name>') is no name: strip_placeholder_factor_names (called by
final_table_rules.py, before the passes of final_text_columns.py) writes such a part as its value alone.

Removal of moved factors (remove_held_factors), per dataset (ATTRIBUTE_DatasetAccession) and
factor: a factor is removed from all rows of the dataset only if on every real sample carrying it
its value is held by the column it was moved to (an explicit control / none value: the column has a
value on that row, e.g. 'control diet'), and at least one of its values is held; otherwise it stays
on all rows (values the column cannot hold are not lost, and the groups stay comparable).

Group consistency (consistent_sample_groups), per dataset, over its real samples (is_real_sample).
A sample's label is its text parts only (part identities, part_identity); values of the columns
parts were moved into (Diet, FastingStatus, Exposure, InternalStandardsUsed) do not count. The
groups are the texts shown: one text next to samples whose groups now sit only in Diet is a single
label and goes (MSV000080918: an antibiotic arm of 27 files next to diet arms held in Diet).
- blanks, QCs, standards, reference material and personal care products get 'missing value': their
  SampleType says what they are. Except in a dataset without real samples: there its reference material
  and personal care product rows (OBJECT_TYPES) are the samples whose groups count (MSV000086988: NIST
  human fecal material of omnivore and vegetarian donors; MSV000083605: tablets of 6 drugs). Not standards
  (their factors are amounts, concentrations, adducts, collision energies), and not reference materials next
  to real samples (there they are QCs of the study);
- a part that every real sample of the dataset has, with or without other parts, is the same
  across all samples: a property of the study, not a group (MTBLS2776 'Treatment: caffeine', the
  antibiotics of MSV000083777): removed from all rows of the dataset. A part some real sample lacks
  (also one without any text) tells samples apart and stays (MTBLS78: 'Cell culture: Hepa RG cell'
  on the cell-culture files, none on the mouse files). But a removal that would leave fewer than 2
  different labels where there were more is not made, it would wipe the design (ST001714:
  'Parasite Stage' on every sample, 'Concentration: 10X IC50' on the treated ones only: both stay);
- the texts are kept where the real samples carry at least 2 different labels and the texts on
  average at least 2 samples per text (as in the converters). Where there are more texts than that
  (one combination of factors per sample, MSV000089070: phylum, class, family, site and season next to
  LC50 values), only the factors that group samples stay (drop_ungrouping_factors). Where fewer than 2
  labels are left, every row of the dataset gets 'missing value' (also a single label next to real
  samples without text). Real samples the source gives no group for keep 'missing value'.
"""
import collections
import re

import pandas as pd

MISSING = 'missing value'
_NA_TEXT = {'', 'nan', 'none', 'missing value', 'not applicable', 'not specified'}
_NOT_REAL_TYPES = {'pool_QC', 'reference material', 'personal care product', 'molecular_standards'}
# rows that are the samples of a dataset without real samples (consistent_sample_groups, dataset_factors.py)
OBJECT_TYPES = {'reference material', 'personal care product'}


# fields that do not describe the sample: the file, the dataset, the group text (it is no field ReDU fills), subject
# identifiers, and the instrument, chromatography and internal standards of the analysis. A row needs a value of
# another field (sample_metadata_columns; read_and_validate_redu_from_github.complete_and_fill_REDU_table, and
# merge_metadata.py for the GNPS rows kept only for their group text). (Before 2026-11-10 the rule counted 23 named fields; the fields it now
# also counts: ProductCategory, FoodOntologyTerm, MetabolicLabelingTracer, TermsofPosition, SmokingStatus,
# SmokingPackYears, BodyMassIndex, Diet, TimePointHoursRelativeToEvent, FastingStatus, ColonizationStatus,
# CellLine, SampleCollectionDateandTime, ENVOBroadScale, ENVOLocalScale, ENVOMediumScale.)
NOT_SAMPLE_METADATA = {'MassiveID', 'filename', 'USI', 'DataSource', 'SampleGroupFreeText', 'SubjectIdentifierAsRecorded',
                       'UniqueSubjectID', 'qiita_sample_name', 'BioSampleAccession', 'YearOfAnalysis', 'MassSpectrometer',
                       'IonizationSourceAndPolarity', 'ChromatographyAndPhase', 'InternalStandardsUsed'}


def sample_metadata_columns(allowedTerm_dict):
    """The ReDU fields a row needs one value of (complete_and_fill_REDU_table): all template fields but
    NOT_SAMPLE_METADATA and the generated ones (indices, ranks, derived fields: they follow from another
    field), LifeStage (generated from the age, or the submitter's) included"""
    return [k for k, v in allowedTerm_dict.items()
            if k not in NOT_SAMPLE_METADATA and (v.get('generate') != 'True' or k == 'LifeStage')]


def norm(text):
    """lower case, every non-alphanumeric run -> one space"""
    return ' '.join(re.sub(r'[^a-z0-9]+', ' ', str(text).lower()).split())


def is_real_sample(sample_type):
    """not a blank, QC, standard, reference material or personal care product (a missing SampleType
    counts as a sample)"""
    t = '' if pd.isna(sample_type) else str(sample_type).strip()
    return 'blank' not in t.lower() and t not in _NOT_REAL_TYPES


def masst_rows(df):
    """rows whose texts are microbiomeMASST interventions (GNPS rows)"""
    if 'DataSource' not in df.columns:
        return pd.Series(False, index=df.index)
    return df['DataSource'].astype(str).eq('GNPS')


def parts_of(text, masst=False):
    """[(factor, value, intervention type or None, part)] of a SampleGroupFreeText; on microbiomeMASST
    rows (masst) the factor of 'Intervention: <type>: <value>' is 'Intervention: <type>'"""
    out = []
    if not isinstance(text, str) or text in ('', MISSING):
        return out
    for part in text.split('; '):
        name, _, value = part.partition(': ')
        if masst and name == 'Intervention':
            itype, _, ivalue = value.partition(': ')
            out.append((f'Intervention: {itype}', ivalue, itype, part))
        else:
            out.append((name, value, None, part))
    return out


# A factor name that is a template placeholder or a missing name ('<enter factor name>', with the
# numbering the converters add to repeated names, '<enter factor name>_1'; 'enter ...'; the MetaboLights
# column 'Factor name'; 'NA'): the part has no factor name. Generic names ('Factor', 'Factor 1') are names.
# ('NA' / 'N/A' in capitals only: 'Na' is sodium; not 'none', 'nan', 'null', which are no template words)
_PLACEHOLDER_FACTOR_NAME = re.compile(
    r'^\s*(?:<[^<>]*>|(?i:(?:please\s+)?enter)\b[^:]*|(?i:factor\s*name)|NA|N/A|n/a|-+)(?:[\s_-]*\d+)?\s*$')
# a value that is only a number (with no name it says nothing)
_NUMBER_ONLY = re.compile(r'^[\d\s.,+-]*$')


def strip_placeholder_factor_names(texts):
    """SampleGroupFreeText texts ('Factor: value; Factor: value') with the parts whose factor name is a
    placeholder (_PLACEHOLDER_FACTOR_NAME) written as their value alone ('<enter factor name>: no drug' ->
    'no drug'); such a part whose value is only a number is left out ('<enter factor name>_1: 1': the
    number of an unnamed factor); a text left empty becomes 'missing value'. Other texts are returned as
    they are (a second pass changes nothing)."""
    def fix(text):
        if not isinstance(text, str) or ': ' not in text:
            return text
        parts, changed = [], False
        for part in text.split('; '):
            name, sep, value = part.partition(': ')
            if sep and _PLACEHOLDER_FACTOR_NAME.match(name):
                changed = True
                if value.strip() and not _NUMBER_ONLY.match(value):
                    parts.append(value.strip())
            else:
                parts.append(part)
        if not changed:
            return text
        return '; '.join(parts) if parts else MISSING
    values = pd.Series(texts)
    return values.map({v: fix(v) for v in pd.unique(values)})


def remove_held_factors(texts, fac):
    """The removal rule. fac: one row per factor part of a row's text, with the columns row (index
    of texts), dataset, key (the factor), part, real, held (the column holds the value, or it is a
    control / none value on a row whose column has a value) and captured (held by the column, not only
    a control / none value).
    Returns (texts without the removed factors, set of removed (dataset, key))."""
    if not len(fac):
        return texts, set()
    real = fac[fac['real']].groupby(['dataset', 'key'], sort=True)['held'].all()
    captured = fac.groupby(['dataset', 'key'], sort=True)['captured'].any()
    # (a factor only blanks / QCs carry is left to consistent_sample_groups, which clears their texts)
    remove = {k for k, ok in real.items() if ok and captured.get(k, False)}
    drop = fac[[(d, k) in remove for d, k in zip(fac['dataset'], fac['key'])]].groupby('row', sort=True)['part'].agg(set)
    texts = texts.astype(object).copy()
    for i, ps in drop.items():
        kept = [p for p in str(texts[i]).split('; ') if p not in ps]
        texts[i] = '; '.join(kept) if kept else MISSING
    return texts, remove


def part_identity(part, masst=False):
    """What a 'Factor: value' part says, case and spacing aside. microbiomeMASST parts (masst:
    GNPS rows) by their value under any type (the type where there is none): MSV000083777 lists
    its antibiotic cocktail under 'mice bile acids' for 120 files and under 'mice drug' for one."""
    p = ' '.join(part.lower().split())
    if masst and p.startswith('intervention: '):
        return 'intervention: ' + p[len('intervention: '):].split(': ', 1)[-1]
    return p


def study_level_parts(labels):
    """(study, kept): the part identities that every real sample has (labels: one set of text part
    identities per real sample, empty for a sample without text); kept instead of study where their
    removal would leave fewer than 2 different labels where there were more"""
    common = set.intersection(*labels) if labels else set()
    if not common:
        return set(), set()
    if len({frozenset(s - common) for s in labels if s - common}) < 2 <= len({frozenset(s) for s in labels}):
        return set(), common
    return common, set()


def _factor_key(part, masst):
    name, sep, value = part.partition(': ')
    if not sep:
        return '', part
    if masst and name == 'Intervention':
        itype, _, ivalue = value.partition(': ')
        return f'Intervention: {itype}', ivalue
    return name, value


def drop_ungrouping_factors(texts, masst):
    """texts (one per real sample of a dataset, '' for none) without the factors that do not group
    samples: more different values than half of the samples carrying the factor (at least 1: per-sample
    IDs, notes and measurements); and a Counter of the reasons"""
    dropped = collections.Counter()
    values = collections.defaultdict(list)
    for t, m in zip(texts, masst):
        for p in (t.split('; ') if t else []):
            k, v = _factor_key(p, m)
            values[k.lower().strip()].append(' '.join(v.lower().split()))
    drop = set()
    for k, vs in values.items():
        levels = len(set(vs))
        if levels > max(1, len(vs) / 2):
            drop.add(k)
            dropped['more values than half of its samples'] += 1
    if not drop:
        return texts, dropped
    out = [('; '.join(p for p in t.split('; ') if _factor_key(p, m)[0].lower().strip() not in drop) if t else t)
           for t, m in zip(texts, masst)]
    return pd.Series(out, index=texts.index), dropped


def consistent_sample_groups(df, column='SampleGroupFreeText', dataset_column='ATTRIBUTE_DatasetAccession'):
    """See the module docstring. Never removes rows; a second pass changes nothing."""
    if column not in df.columns or len(df) == 0:
        return df
    stats = collections.Counter()
    guarded = []
    text = df[column].fillna('').astype(str).str.strip()
    text = text.where(~text.str.lower().isin(_NA_TEXT), '')
    real = df['SampleType'].map(is_real_sample)
    # a dataset without real samples: its reference material / personal care product rows are its samples
    objects = df['SampleType'].fillna('').astype(str).str.strip().isin(OBJECT_TYPES)
    without_real = ~df[dataset_column].isin(df.loc[real, dataset_column].unique())
    stats['datasets_without_real_samples_objects_as_samples'] = int(df.loc[objects & without_real, dataset_column].nunique())
    real = real | (objects & without_real)
    masst = masst_rows(df)
    stats['non_real_rows_cleared'] = int(((~real) & (text != '')).sum())
    out = text.where(real, '')
    in_scope = real & df[dataset_column].isin(df.loc[real & (text != ''), dataset_column].unique())
    for dataset, idx in text[in_scope].groupby(df.loc[in_scope, dataset_column], sort=True).groups.items():
        parts = text.loc[idx].map(lambda s: s.split('; ') if s else [])
        ids = [[part_identity(p, m) for p in ps] for ps, m in zip(parts, masst.loc[idx])]
        labels = [set(i) for i in ids]
        study, not_removed = study_level_parts(labels)
        kept = pd.Series(['; '.join(p for p, i in zip(ps, pi) if i not in study) for ps, pi in zip(parts, ids)],
                         index=idx) if study else text.loc[idx]
        stats['study_level_parts_removed'] += len(study)
        if not_removed:
            stats['datasets_study_level_parts_kept (else fewer than 2 groups)'] += 1
            guarded.append(dataset)
        n_groups = len({frozenset(s - study) for s in labels if s - study})
        texts = kept[kept != '']
        if n_groups >= 2 and texts.nunique() > len(texts) / 2:
            # more texts than half of the samples: the factors that group samples (drop_ungrouping_factors)
            kept, dropped = drop_ungrouping_factors(kept, masst.loc[idx])
            stats['datasets_only_factors_that_group (texts > half of the samples)'] += 1
            for reason, n in dropped.items():
                stats[f'factors_removed ({reason})'] += n
            n_groups = len({frozenset(part_identity(p, m) for p in t.split('; ')) for t, m in zip(kept, masst.loc[idx]) if t})
        if n_groups < 2:
            stats['datasets_cleared (fewer than 2 groups)'] += 1
            stats['real_rows_cleared'] += int((kept != '').sum())
            out.loc[idx] = ''
        else:
            stats['datasets_kept'] += 1
            stats['real_rows_without_group_text_kept'] += int((kept == '').sum())
            out.loc[idx] = kept
    print(f"[SampleGroupFreeText] group consistency: {dict(sorted(stats.items()))}; study-level parts kept in: {guarded}")
    df = df.copy()
    df[column] = out.where(out != '', MISSING)
    return df
