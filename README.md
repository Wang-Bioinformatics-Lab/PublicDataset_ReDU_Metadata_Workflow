**GNPS Metadata Tools** <br>
This repository contains three Python scripts for working with GNPS metadata files: _gnps_downloader.py_, _gnps_validator.py_, and _gnps_name_matcher.py_. These scripts allow you to aggregate lists of GNPS metadata files, validate the files using the GNPS metadata validator, and match the files to their respective CCMS peak dataset names.<br>

**Installation**<br>
To use these scripts, you'll need to have Python 3 installed on your system. <br>
You can download Python from the official Python website: https://www.python.org/downloads/<br>

-> You can install dependencies using pip:<br>
_pip install pandas urllib requests_<br>
<br>
**Usage**<br>
_**gnps_downloader.py**_<br>
This script aggregates a list of GNPS metadata files, sorts the files by their creation time, and downloads the latest GNPS metadata file. The script then appends the file path and file name into a TSV file.<br>

To run the script, use the following command: <br>
_python3 gnps_downloader.py_

_**gnps_validator.py**_<br>
This script runs the downloaded GNPS metadata files against the metadata validator and stores the list of file names that have passed through the validator. The script also rejects files that haven't passed and appends the passed file names into a TSV file.

To run the script, use the following command:<br>
_python3 gnps_validator.py_

_**gnps_name_matcher.py**_<br>
This script matches the GNPS metadata files to their respective CCMS peak dataset names and gives out a TSV file that contains all the names that match unambiguously.

To run the script, use the following command:<br>
_python3 gnps_name_matcher.py_


_**data/allowed_terms.json**_<br>
The terms allowed in REDU are pulled from this json. Terms from controlled ontologies for variables MassSpectrometer, NCBITaxonomy, UBERONBodyPartName, DOIDCommonName, HPOCommonName (HPO) and Exposure (ECTO, PECO) are added to json within the workflow. The reference data (ontologies, NCBI taxonomy, MASST tables) is set up automatically by the first workflow step from data/reference_data.json: each file is pinned to the version the workflow was tested with (url + sha256); files already present in that version are kept, others are downloaded (data/get_data.sh does the same by hand). The owl:imports of the ontologies (PO, DOID) are pinned the same way, at the release of the ontology that imports them (data/po_imports/, data/doid_imports/); they are read only from there, never downloaded while an ontology is loaded. The NCBI lineage columns (NCBISuperkingdom ... NCBISpecies) are computed from the same pinned NCBI taxonomy. Natural Earth's Admin-0 country outlines (1:10m, release v5.1.2, public domain) are pinned the same way; finalTableRules uses them for coordinates that lost a minus sign: a point more than 370 km from its row's Country, of which exactly one sign variant (latitude, longitude or both negated) lies within 50 km of that Country, takes that variant, if all far-off points of the dataset take the same one (a marine sample's variant must not lie inland). The run log lists the datasets with points far from their Country that no sign fixes. OpenTreeOfLifeTaxonomyID comes from Wikidata's NCBI -> Open Tree of Life mapping, pinned too: a copy of the query's answer is shipped as data/wikidata_ncbi_ott_<date>.tsv.gz (Wikidata is edited every day, a live query changed the OTT IDs of unchanged samples); data/wikidata_ncbi_ott_<date>.json records the query, the endpoint, the fetch date and the sha256 of the answer and of the file. To move to a newer copy, run `python bin/fetch_wikidata_ott_table.py data/` (it fetches the same query), test, change WIKIDATA_OTT_TABLE in nf_workflow.nf and remove the old pair of files. Wikidata is CC0 1.0 (public domain dedication). A sample of several organisms (a co-culture, a host with its symbiont or parasite, a mixture, a pool of several species) has one ID|Name term per organism in NCBITaxonomy, joined by || as the template describes (e.g. 6613|Euprymna scolopes||312309|Aliivibrio fischeri ES114); NCBIRank, NCBIDivision, the lineage columns and OpenTreeOfLifeTaxonomyID then hold one value per organism, in the same order, joined by || (a column that has a value for none of the organisms holds a single missing value). Newer ontology or NCBI releases are not used automatically: to move to one, test the workflow with it, then change its url and sha256 in reference_data.json. Additional terms can be added to the json, but dont forget to update also in the the google sheet (https://docs.google.com/spreadsheets/d/1v71bnUd8fiXX51zuZIUAvYETWmpwFQj-M3mu4CNsHBU/edit#gid=791995663). 

_**data/cellosaurus_56.0_cell_lines.tsv.gz**_<br>
Cell lines for CellLine / CellLineIndex: a compact table (accession, recommended name, names and synonyms, species of origin, category, BTO cross-references, problematic-cell-line note) built from Cellosaurus release 56.0 (25 June 2026) with bin/build_cellosaurus_table.py. Expasy only serves the current Cellosaurus release, so the table is pinned and shipped in data/ rather than downloaded; data/cellosaurus_56.0.json records the release, the sha256 of the source cellosaurus.txt and of the table. To move to a newer release, download https://ftp.expasy.org/databases/cellosaurus/cellosaurus.txt, run `python bin/build_cellosaurus_table.py cellosaurus.txt data/ --ncbi_nodes_dmp nodes.dmp`, test, and change CELLOSAURUS_TABLE in nf_workflow.nf.
Cellosaurus is made available by the SIB Swiss Institute of Bioinformatics under the Creative Commons Attribution 4.0 International license (CC BY 4.0, https://creativecommons.org/licenses/by/4.0/); https://www.cellosaurus.org/. Bairoch A. The Cellosaurus, a cell-line knowledge resource. J Biomol Tech. 2018;29(2):25-38. The shipped table is a reduced subset of the release (changes listed in data/cellosaurus_56.0.json).

_**Isolation source (IsolationSource columns)**_<br>
For a cultured organism (an isolate), where it was isolated from is recorded in IsolationSourceNCBITaxonomy, IsolationSourceUBERONBodyPartName and IsolationSourceENVOEnvironmentMaterial (e.g. 29655|Zostera marina and leaf for a bacterium from seagrass leaves, or marine sediment). They have the allowed terms of NCBITaxonomy (also || for several organisms), UBERONBodyPartName and ENVOEnvironmentMaterial ('allowed_values_from' in data/allowed_terms.json) and are validated the same way; IsolationSourceUBERONOntologyIndex, IsolationSourceENVOEnvironmentMaterialIndex and IsolationSourceNCBIKingdom / IsolationSourceNCBIPhylum (from the pinned NCBI taxonomy) are computed. An organism that is also in NCBITaxonomy is left out. The body part of a plant takes the Plant Ontology term of its name, as UBERONBodyPartName does (bin/final_table_rules.py plant_body_parts, by IsolationSourceNCBIKingdom). NCBITaxonomy and the other columns keep describing the sample analyzed (for an isolate: where and when it was collected).

_**Manual corrections (overrides/ of ReDU_metadata)**_<br>
Corrections by the ReDU team are kept apart from the submitters' sheets, in the overrides/ folder of the ReDU_metadata repository (https://github.com/Wang-Bioinformatics-Lab/ReDU_metadata), one file per dataset of any repository (overrides/MTBLS14508.tsv, overrides/NORMAN-....tsv): tab-separated lines of filename (a file name, a path in the dataset, or a pattern; * for all files), an optional where (other columns' values, e.g. LatitudeandLongitude=0.3994|-50.4888), column, an optional old_value (the line only applies while the file still has it), new_value and reason. The folder's README describes the format. The step applyOverrides (bin/apply_overrides.py) applies them to every row after saveOlderData, before the lineage, the final rules and the text columns: values must be allowed terms of the column, an ontology term also sets its Index column and NCBITaxonomy its NCBIRank / NCBIDivision; identifying and derived columns are not corrected. nf_output/overrides_report.tsv lists per line the files matched, changed and already right, or why it was not applied (invalid, no matching file, dataset not in ReDU, stale once the source changed); nf_output/overrides_used.tsv keeps the lines for the next run, which uses them if it cannot fetch ReDU_metadata.
