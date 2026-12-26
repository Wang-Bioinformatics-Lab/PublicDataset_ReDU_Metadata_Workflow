"""Manual corrections of single files or whole datasets, kept apart from the submitters' metadata: the overrides/
folder of the ReDU_metadata repository on GitHub (fetched with its sheets by downloadMetadata_massive_and_github).
They apply to the rows of every repository (GNPS/MassIVE, MetaboLights, Workbench, NORMAN, MASST ...), also the
rows kept from earlier runs, after saveOlderData and before the NCBI lineage, the final rules and the text
columns, so these see the corrected values.

overrides/<dataset>.tsv (e.g. overrides/MTBLS14508.tsv): tab-separated, a header line, then one correction per
line; lines starting with # are comments.
  filename   the file(s): a file name (every copy of the file in the dataset: Holl_1.mzML), a path in the dataset
             (ccms_peak/raw/Holl_1.mzML), or a pattern of either with * ? [ ] (* alone: every file of the dataset)
  where      optional: only the files whose other columns have these values ('LatitudeandLongitude=0.3994|-50.4888';
             several joined by ' && ')
  column     the ReDU column to set. Not the columns that identify the file (filename, USI, the dataset,
             DataSource) or are set from others (Index columns, NCBIRank / NCBIDivision, the lineage,
             UniqueSubjectID, the exposure agent); an ontology term (ENVO, UBERON, DOID, HPO) also sets its Index
             column, NCBITaxonomy also NCBIRank / NCBIDivision, Exposure (an ECTO / PECO term) also ExposureIndex and
             OrganismExposureAgent(Index), FoodOntologyTerm (GFOP) also FoodOntologyIndex,
             SubjectIdentifierAsRecorded also UniqueSubjectID (<dataset>_<subject>), AgeInYears also LifeStage (the
             age bracket, human rows only). ComorbidityListDOIDIndex takes current DOID IDs joined by |. AgeInYears, BodyMassIndex and TimePointHoursRelativeToEvent take numbers
  old_value  optional: the value the file must still have; once the source changes it, the line no longer
             applies and the report shows it as stale. Empty: whatever value the file has
  new_value  the value; 'missing value' clears the field. Columns with a vocabulary take only its terms
  reason     why: the evidence, who and when
Later lines win over earlier ones for the same file and column.

Writes the table, overrides_report.tsv (per line: files matched, changed, already right, with another value than
old_value; 'not applied: stale' if no file has old_value any more, or why the line was not used) and
overrides_used.tsv (all lines read, with their file and line number). If the GitHub download failed (marker file
GITHUB_FETCH_FAILED in the folder), the overrides_used.tsv of the previous run (--previous) is used instead.

    python apply_overrides.py merged_with_old.tsv merged_with_overrides.tsv --overrides_folder overrides_folder \\
        --previous previous_overrides_used.tsv --path_to_allowed_term_json allowed_terms.json \\
        --path_to_envo_biome_csv ENVO_biome_ontology.csv --path_to_envo_material_csv ENVO_material_ontology.csv \\
        --path_to_uberon_cl_po_csv UBERON_CL_PO_ontology.csv --path_to_doid_csv DOID_ontology.csv \\
        --path_to_hpo_csv HPO_ontology.csv --path_ncbi_rank_division NCBI_Rank_Division.csv \\
        --path_to_exposure_csv Exposure_ontology.csv --path_to_gfop_csv translation_sheets/GFOP_food_ontology.csv \\
        --report overrides_report.tsv --used overrides_used.tsv
"""
import argparse
import collections
import csv
import fnmatch
import glob
import json
import os
import re

import pandas as pd

from ncbi_database import single_taxid_series, write_tsv_atomic
from REDU_conversion_functions import age_category

MISSING = 'missing value'
FIELDS = ['filename', 'where', 'column', 'old_value', 'new_value', 'reason']
FAILED_MARKER = 'GITHUB_FETCH_FAILED'
# columns that identify the file
IDENTITY = {'ATTRIBUTE_DatasetAccession', 'filename', 'USI', 'DataSource', 'MassiveID'}
# ontology term column -> (its Index column, ontology table, Index column of that table)
ONTOLOGY_TERMS = {
    'ENVOEnvironmentBiome': ('ENVOEnvironmentBiomeIndex', 'envo_biome', 'ENVOEnvironmentBiomeIndex'),
    'ENVOBroadScale': ('ENVOBroadScaleIndex', 'envo_biome', 'ENVOEnvironmentBiomeIndex'),
    'ENVOLocalScale': ('ENVOLocalScaleIndex', 'envo_biome', 'ENVOEnvironmentBiomeIndex'),
    'ENVOEnvironmentMaterial': ('ENVOEnvironmentMaterialIndex', 'envo_material', 'ENVOEnvironmentMaterialIndex'),
    'ENVOMediumScale': ('ENVOMediumScaleIndex', 'envo_material', 'ENVOEnvironmentMaterialIndex'),
    'IsolationSourceENVOEnvironmentMaterial': ('IsolationSourceENVOEnvironmentMaterialIndex', 'envo_material',
                                               'ENVOEnvironmentMaterialIndex'),
    'UBERONBodyPartName': ('UBERONOntologyIndex', 'uberon', 'UBERONOntologyIndex'),
    'IsolationSourceUBERONBodyPartName': ('IsolationSourceUBERONOntologyIndex', 'uberon', 'UBERONOntologyIndex'),
    'DOIDCommonName': ('DOIDOntologyIndex', 'doid', 'DOIDOntologyIndex'),
    'HPOCommonName': ('HPOOntologyIndex', 'hpo', 'HPOOntologyIndex'),
}
# columns other steps set from other columns
DERIVED = {index for index, _, _ in ONTOLOGY_TERMS.values()} | {
    'NCBIRank', 'NCBIDivision', 'NCBISuperkingdom', 'NCBIKingdom', 'NCBIPhylum', 'NCBIClass', 'NCBIOrder', 'NCBIFamily',
    'NCBIGenus', 'NCBISpecies', 'IsolationSourceNCBIKingdom', 'IsolationSourceNCBIPhylum', 'OpenTreeOfLifeTaxonomyID',
    'UniqueSubjectID', 'HealthStatusDerived', 'BioSampleSequencing', 'classification', 'MS2spectra_count',
    'ExposureIndex', 'OrganismExposureAgent', 'OrganismExposureAgentIndex', 'FoodOntologyIndex'}
# term columns whose other columns this step does not set (yet)
NOT_SUPPORTED = {'CellLine', 'CellLineIndex'}
# columns set with others: Exposure -> (ExposureIndex, OrganismExposureAgentIndex, OrganismExposureAgent) of the
# ECTO / PECO table; FoodOntologyTerm -> FoodOntologyIndex of the GFOP sheet
EXPOSURE_COLUMNS = ('ExposureIndex', 'OrganismExposureAgentIndex', 'OrganismExposureAgent')
NUMERIC = ('DepthorAltitudeMeters', 'YearOfAnalysis', 'AgeInYears', 'BodyMassIndex', 'TimePointHoursRelativeToEvent')
HUMAN_TAXON_ID = '9606'
# columns with a vocabulary (allowed_terms.json) that a new value must be a term of
VOCABULARY = ['SampleType', 'SampleTypeSub1', 'SampleCollectionMethod', 'SampleExtractionMethod', 'InternalStandardsUsed',
              'MassSpectrometer', 'IonizationSourceAndPolarity', 'ChromatographyAndPhase', 'BiologicalSex', 'TermsofPosition',
              'HealthStatus', 'SmokingStatus', 'Diet', 'FastingStatus', 'ColonizationStatus', 'Country',
              'HumanPopulationDensity', 'LifeStage']
TAXONOMY = {'NCBITaxonomy', 'IsolationSourceNCBITaxonomy'}
_LATLON = re.compile(r'^(-?\d{1,2}(?:\.\d+)?)\|(-?\d{1,3}(?:\.\d+)?)$')
_NUMBER = re.compile(r'^-?\d+(?:\.\d+)?$')
_TAXON = re.compile(r'^(\d+)\|\S.*$')


def read_folder(folder):
    """The lines of the override files: dicts with source_file, line, dataset and FIELDS."""
    out = []
    for path in sorted(glob.glob(os.path.join(folder, '*.tsv'))):
        name = os.path.basename(path)
        with open(path, newline='', encoding='utf-8-sig') as handle:
            rows = [r for r in csv.reader(handle, delimiter='\t')]
        header, number = None, 0
        for number, row in enumerate(rows, start=1):
            if not row or not ''.join(row).strip() or row[0].lstrip().startswith('#'):
                continue
            if header is None:
                header = [c.strip() for c in row]
                continue
            line = {'source_file': name, 'line': number, 'dataset': name[:-len('.tsv')]}
            for field in FIELDS:
                line[field] = row[header.index(field)].strip() if field in header and header.index(field) < len(row) else ''
            line['header_error'] = ', '.join(f for f in ('filename', 'column', 'new_value', 'reason') if f not in header)
            out.append(line)
    return out


def read_previous(path):
    """The lines of an overrides_used.tsv of an earlier run ([] if the file is none)."""
    if not path or not os.path.exists(path) or os.path.getsize(path) == 0:
        return []
    table = pd.read_csv(path, sep='\t', dtype=str, keep_default_na=False, na_filter=False)
    if any(c not in table.columns for c in ['source_file', 'line', 'dataset'] + FIELDS):
        return []
    lines = table.to_dict('records')
    for line in lines:
        line['line'] = int(line['line'])
        line['header_error'] = line.get('header_error', '')
    return lines


class Values:
    """Checks a new value of a column and gives the columns set with it."""

    def __init__(self, allowed_terms, ontologies, ncbi_rank_division, exposure=None, gfop=None):
        self.vocabulary = {c: set(allowed_terms[c]['allowed_values']) for c in VOCABULARY
                           if c in allowed_terms and allowed_terms[c].get('allowed_values')}
        # Exposure: allowed terms of the ECTO / PECO table, with their index and agent (missing value without one)
        self.exposure = None
        if exposure is not None:
            allowed = set(allowed_terms.get('Exposure', {}).get('allowed_values') or [])
            t = exposure.drop_duplicates('Label')
            t = t[t['Label'].isin(allowed)] if allowed else t
            self.exposure = {label: tuple((str(r.get(c, '')) or MISSING) for c in EXPOSURE_COLUMNS)
                             for label, r in zip(t['Label'].astype(str), t.to_dict('records'))}
        self.food = None
        if gfop is not None:
            allowed = set(allowed_terms.get('FoodOntologyTerm', {}).get('allowed_values') or [])
            t = gfop.drop_duplicates('Label')
            self.food = {label: index for label, index in zip(t['Label'].astype(str), t['FoodOntologyIndex'].astype(str))
                         if not allowed or label in allowed}
        self.index_of = {}
        for column, (_, table, index_column) in ONTOLOGY_TERMS.items():
            frame = ontologies.get(table)
            if frame is not None:
                labels = frame[['Label', index_column]].dropna().drop_duplicates('Label')
                self.index_of[column] = dict(zip(labels['Label'].astype(str), labels[index_column].astype(str)))
        # ComorbidityListDOIDIndex: current DOID classes
        doid = ontologies.get('doid')
        self.doid_ids = set(doid['DOIDOntologyIndex'].dropna().astype(str).str.strip()) \
            if doid is not None and 'DOIDOntologyIndex' in doid.columns else None
        self.rank_division = None
        if ncbi_rank_division is not None:
            t = ncbi_rank_division.drop_duplicates('TaxonID')
            self.rank_division = dict(zip(t['TaxonID'].astype(str), zip(t['NCBIRank'].astype(str), t['NCBIDivision'].astype(str))))

    def settings(self, column, value):
        """{column: value} to set for this column's new value, or a string saying why the value cannot be used."""
        if value == MISSING:
            out = {column: MISSING}
            if column in ONTOLOGY_TERMS:
                out[ONTOLOGY_TERMS[column][0]] = MISSING
            if column == 'NCBITaxonomy':
                out.update({'NCBIRank': MISSING, 'NCBIDivision': MISSING})
            if column == 'Exposure':
                out.update({c: MISSING for c in EXPOSURE_COLUMNS})
            if column == 'FoodOntologyTerm':
                out['FoodOntologyIndex'] = MISSING
            return out
        if column == 'ComorbidityListDOIDIndex':
            ids = value.split('|')
            if not all(re.fullmatch(r'DOID:\d+', i) for i in ids) or len(set(ids)) != len(ids):
                return f"'{value}' is not DOID IDs joined by |"
            if self.doid_ids is None:
                return 'no DOID table to check the IDs'
            unknown = [i for i in ids if i not in self.doid_ids]
            if unknown:
                return f"{', '.join(unknown)} is no current DOID class"
            return {column: value}
        if column == 'Exposure':
            if self.exposure is None:
                return 'no exposure ontology table to check the term'
            if value not in self.exposure:
                return f"'{value}' is no allowed ECTO / PECO term of Exposure"
            return {column: value, **dict(zip(EXPOSURE_COLUMNS, self.exposure[value]))}
        if column == 'FoodOntologyTerm':
            if self.food is None:
                return 'no GFOP sheet to check the term'
            if value not in self.food:
                return f"'{value}' is no allowed GFOP term of FoodOntologyTerm"
            return {column: value, 'FoodOntologyIndex': self.food[value]}
        if column in ONTOLOGY_TERMS:
            index = self.index_of.get(column, {}).get(value)
            if index is None:
                return f"'{value}' is no term of the ontology of {column}"
            return {column: value, ONTOLOGY_TERMS[column][0]: index}
        if column in TAXONOMY:
            parts = value.split('||')
            if not all(_TAXON.match(p) for p in parts):
                return f"'{value}' is not '<NCBI taxon ID>|<name>' (several organisms joined by ||)"
            if self.rank_division is None:
                return 'no NCBI table to check the taxon'
            ids = [p.split('|', 1)[0] for p in parts]
            unknown = [i for i in ids if i not in self.rank_division]
            if unknown:
                return f"NCBI taxon ID {', '.join(unknown)} is not in the NCBI taxonomy"
            out = {column: value}
            if column == 'NCBITaxonomy':
                out['NCBIRank'] = '||'.join(self.rank_division[i][0] for i in ids)
                out['NCBIDivision'] = '||'.join(self.rank_division[i][1] for i in ids)
            return out
        if column in self.vocabulary and value not in self.vocabulary[column]:
            return f"'{value}' is no allowed value of {column}"
        if column == 'LatitudeandLongitude':
            m = _LATLON.match(value)
            if not m or abs(float(m.group(1))) > 90 or abs(float(m.group(2))) > 180:
                return f"'{value}' is not 'latitude|longitude' in decimal degrees"
        if column in NUMERIC and not _NUMBER.match(value):
            return f"'{value}' is not a number"
        return {column: value}


def file_names(filenames):
    """(path in the dataset, file name) of the table's filename values ('f.<path>')."""
    paths = filenames.str.replace(r'^f\.', '', regex=True)
    return paths, paths.str.rsplit('/', n=1).str[-1]


def apply(df, lines, values):
    """Applies the lines in order. Returns the frame and one report record per line."""
    report = []
    columns = set(df.columns)
    rows_of = df.groupby('ATTRIBUTE_DatasetAccession', sort=False).indices if len(df) else {}
    names = {}
    for line in lines:
        record = {k: line[k] for k in ['source_file', 'line', 'dataset'] + FIELDS}
        record.update(status='', files_matched=0, files_changed=0, files_already_set=0, files_other_value=0, note='')
        report.append(record)
        column, pattern, new_value, old_value = line['column'], line['filename'], line['new_value'], line['old_value']
        problem = None
        if line.get('header_error'):
            problem = f"the file has no column {line['header_error']}"
        elif not pattern or not column or not new_value:
            problem = 'filename, column and new_value are needed'
        elif not line['reason']:
            problem = 'no reason given'
        elif column in IDENTITY:
            problem = f'{column} identifies the file'
        elif column in DERIVED:
            problem = f'{column} is set from another column'
        elif column in NOT_SUPPORTED:
            problem = f'{column} cannot be corrected here yet'
        elif column not in columns:
            problem = f'no column {column} in the table'
        conditions = []
        if problem is None and line['where']:
            for condition in line['where'].split(' && '):
                name, equals, value = condition.partition('=')
                if not equals or name.strip() not in columns:
                    problem = f"where: '{condition}' is not '<column>=<value>' of a column of the table"
                    break
                conditions.append((name.strip(), value.strip()))
        if problem is None:
            settings = values.settings(column, new_value)
            if isinstance(settings, str):
                problem = settings
        if problem is None and line['dataset'] not in rows_of:
            record['status'] = 'not applied: dataset not in the table'
            continue
        if problem is not None:
            record['status'] = f'not applied: {problem}'
            continue
        rows = rows_of[line['dataset']]
        if line['dataset'] not in names:
            names[line['dataset']] = file_names(df['filename'].iloc[rows])
        paths, bases = names[line['dataset']]
        candidates = paths if '/' in pattern else bases
        regex = re.compile(fnmatch.translate(pattern))
        matched = candidates.map(lambda v: bool(regex.match(v))).values
        for name, value in conditions:
            matched &= (df[name].iloc[rows].astype(str).str.strip() == value).values
        index = df.index[rows[matched]]
        record['files_matched'] = len(index)
        if not len(index):
            record['status'] = 'not applied: no file of the dataset matches'
            continue
        current = df.loc[index, column].astype(str).str.strip()
        already = current == new_value
        change = ~already if not old_value else (current == old_value) & ~already
        # (only with old_value: files whose value is neither old_value nor new_value)
        other = ~already & ~change
        for target, value in settings.items():
            if target not in columns:
                df[target] = MISSING
                columns.add(target)
            df.loc[index[change.values], target] = value
        changed = index[change.values]
        if column == 'SubjectIdentifierAsRecorded' and len(changed):
            # (as the converters build it: <dataset>_<subject>)
            if 'UniqueSubjectID' not in columns:
                df['UniqueSubjectID'] = MISSING
                columns.add('UniqueSubjectID')
            df.loc[changed, 'UniqueSubjectID'] = MISSING if new_value == MISSING else f"{line['dataset']}_{new_value}"
        if column == 'AgeInYears' and len(changed) and 'NCBITaxonomy' in columns:
            # the age bracket, on human rows only (final_table_rules.life_stage_humans_only)
            human = changed[(single_taxid_series(df.loc[changed, 'NCBITaxonomy'].astype(str)) == HUMAN_TAXON_ID).values]
            if len(human):
                if 'LifeStage' not in columns:
                    df['LifeStage'] = MISSING
                    columns.add('LifeStage')
                df.loc[human, 'LifeStage'] = (age_category(new_value) or MISSING) if new_value != MISSING else MISSING
        record['files_changed'], record['files_already_set'], record['files_other_value'] = int(change.sum()), int(already.sum()), int(other.sum())
        if other.any():
            record['note'] = 'other values: ' + '; '.join(f'{v} ({n})' for v, n in current[other].value_counts().head(3).items())
        if change.any():
            record['status'] = 'applied'
        elif already.any():
            record['status'] = 'already set'
        else:
            record['status'] = 'not applied: stale (no file has old_value any more)'
    return df, report


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description='Manual corrections from the overrides/ folder of ReDU_metadata')
    parser.add_argument('input_tsv')
    parser.add_argument('output_tsv')
    parser.add_argument('--overrides_folder', required=True)
    parser.add_argument('--previous', default=None, help="overrides_used.tsv of the previous run (used if the GitHub download failed)")
    parser.add_argument('--path_to_allowed_term_json', required=True)
    parser.add_argument('--path_to_envo_biome_csv', default=None)
    parser.add_argument('--path_to_envo_material_csv', default=None)
    parser.add_argument('--path_to_uberon_cl_po_csv', default=None)
    parser.add_argument('--path_to_doid_csv', default=None)
    parser.add_argument('--path_to_hpo_csv', default=None)
    parser.add_argument('--path_ncbi_rank_division', default=None)
    parser.add_argument('--path_to_exposure_csv', default=None, help='Exposure_ontology.csv of prepare_ontologies.py')
    parser.add_argument('--path_to_gfop_csv', default=None, help='translation_sheets/GFOP_food_ontology.csv')
    parser.add_argument('--report', default='overrides_report.tsv')
    parser.add_argument('--used', default='overrides_used.tsv')
    args = parser.parse_args()

    if os.path.exists(os.path.join(args.overrides_folder, FAILED_MARKER)):
        lines = read_previous(args.previous)
        print(f"WARNING: ReDU_metadata could not be fetched; using the {len(lines)} corrections of the previous run", flush=True)
    else:
        lines = read_folder(args.overrides_folder)
    print(f"{len(lines)} corrections in {len(set(l['source_file'] for l in lines))} files", flush=True)

    with open(args.path_to_allowed_term_json) as handle:
        allowed_terms = json.load(handle)

    def table(path):
        return pd.read_csv(path, dtype=str, keep_default_na=False) if path and os.path.exists(path) and os.path.getsize(path) else None
    ontologies = {'envo_biome': table(args.path_to_envo_biome_csv), 'envo_material': table(args.path_to_envo_material_csv),
                  'uberon': table(args.path_to_uberon_cl_po_csv), 'doid': table(args.path_to_doid_csv),
                  'hpo': table(args.path_to_hpo_csv)}
    values = Values(allowed_terms, ontologies, table(args.path_ncbi_rank_division),
                    exposure=table(args.path_to_exposure_csv), gfop=table(args.path_to_gfop_csv))

    # all cells as the previous step wrote them (no NA parsing)
    df = pd.read_csv(args.input_tsv, sep='\t', dtype=str, keep_default_na=False, na_filter=False, low_memory=False)
    df, report = apply(df, lines, values)
    report = pd.DataFrame(report, columns=['source_file', 'line', 'dataset'] + FIELDS + [
        'status', 'files_matched', 'files_changed', 'files_already_set', 'files_other_value', 'note'])
    report.to_csv(args.report, sep='\t', index=False)
    used = pd.DataFrame(lines, columns=['source_file', 'line', 'dataset'] + FIELDS)
    used.to_csv(args.used, sep='\t', index=False)
    counts = collections.Counter(s.split(':')[0] for s in report['status'])
    print(f"  lines: {dict(counts)}; files changed: {int(report['files_changed'].sum())}", flush=True)
    for r in report.itertuples():
        if r.status.startswith('not applied'):
            print(f"  WARNING {r.source_file} line {r.line} ({r.column}): {r.status} {r.note}".rstrip(), flush=True)
    write_tsv_atomic(df, args.output_tsv)
