#!/usr/bin/env nextflow
nextflow.enable.dsl=2

TOOL_FOLDER = "$baseDir/bin"
DATA_FOLDER = "$baseDir/data"


//This is default empty file, we will overwrite this in web application
params.old_redu = './data/empty_redu.tsv'

// Each source (MassIVE/GitHub, Workbench, MetaboLights, NORMAN, MASST) is retrieved
// independently. If one fails or exceeds this limit, its step emits an empty result and
// saveOlderData keeps that source's rows from earlier runs, so a problem with one
// repository or dataset never blocks the update of the others. The limit stays below
// the 23.5 h celery time limit so the merge steps still run.
// Each step with a fallback also writes a status file (status_<step>.tsv: step, DataSource of
// the rows it feeds, ok / failed / degraded, and when the step started, UTC); sourceStatus gives
// each repository its last update from them (source_summary.tsv) and the run's output names the
// steps that fell back. The status files are not published to nf_output.
params.source_timeout = '20h'

// Cellosaurus cell lines (CellLine / CellLineIndex): a pinned table shipped in data/
// (built by bin/build_cellosaurus_table.py; Expasy only serves the current release).
// Release, sha256 and the CC BY 4.0 attribution are in data/cellosaurus_<version>.json.
CELLOSAURUS_TABLE = 'cellosaurus_56.0_cell_lines.tsv.gz'

// Wikidata's NCBI -> Open Tree of Life mapping (OpenTreeOfLifeTaxonomyID): a pinned copy shipped in data/
// (bin/fetch_wikidata_ott_table.py, not run by the workflow; Wikidata is edited every day). Query, endpoint,
// fetch date, sha256 and the CC0 license are in data/wikidata_ncbi_ott_<date>.json.
WIKIDATA_OTT_TABLE = 'wikidata_ncbi_ott_2026-10-21.tsv.gz'

// Which files GNPS2 holds (GNPS2FileStatus / GNPS2FilePath of each row; gnps2_availability.py): the GNPS2 file
// store as mounted on GNPS2's machines (MassIVE/, MTBLS/, ST/, ... under /data/datasets/server; the workflow
// runs there in production), or for development elsewhere a list of the store's absolute paths, one per line
// (made by bin/list_gnps2_fileserver.py, or on GNPS2 by gnps2_availability.py --list). Empty, or the default
// folder missing (not on GNPS2): not checked, rows keep the status of earlier runs. Rows stay those of the
// repositories' file lists either way.
GNPS2_FILE_STORE = '/data/datasets/server'
params.gnps2_files = GNPS2_FILE_STORE

// Development: with -resume, also reuse the reference data and the GNPS2 dataset cache table of the earlier run
// (fetchReferenceData, fetchDatasetCache; otherwise fetched on every run, which reruns every step after them), so
// a rerun after a code change only redoes the steps that changed. The repository downloads are reused by -resume
// anyway. Leave false in production.
params.reuse_downloads = false


// First step: sets up all reference data in data/ (ontologies, NCBI taxonomy, MASST
// tables) in the versions pinned in data/reference_data.json (url + sha256), i.e. the
// versions the workflow was tested with. Files already present in the pinned version are
// kept; missing, different or unrecorded files (e.g. from an earlier manual get_data.sh
// run) are replaced by the pinned version. Newer upstream releases are only used after
// their pin is changed. The owl:imports of PO and DOID are pinned too (po_imports/,
// doid_imports/): owlready2 would download them on every load. Outputs are links to the
// files in data/.
process fetchReferenceData {
    conda "$TOOL_FOLDER/conda_env.yml"

    // always check the sources, also with -resume (unless --reuse_downloads, for development)
    cache params.reuse_downloads

    output:
    path 'uberon.owl', emit: uberon
    path 'po.owl', emit: po
    path 'po_imports', emit: po_imports
    path 'cl.owl', emit: cl
    path 'doid.owl', emit: doid
    path 'doid_imports', emit: doid_imports
    path 'ms.owl', emit: ms
    path 'biome-hierarchy.owl', emit: biome
    path 'material-hierarchy.owl', emit: material
    path 'microbe_masst_table.csv', emit: microbe_masst
    path 'plant_masst_table.csv', emit: plant_masst
    path 'food_masst_table.csv', emit: food_masst
    path 'food_masst_table_full.tsv', emit: food_masst_full
    path 'personalCareProduct_masst_table.csv', emit: personal_care_masst
    path 'microbiome_masst_table.tsv', emit: microbiome_masst
    path 'names.dmp', emit: names
    path 'nodes.dmp', emit: nodes
    path 'division.dmp', emit: division
    path 'merged.dmp', emit: merged
    path 'hp.obo', emit: hp
    path 'ecto.obo', emit: ecto
    path 'peco.obo', emit: peco
    path 'ne_10m_admin_0_countries.geojson', emit: countries

    """
    python $TOOL_FOLDER/fetch_reference_data.py $DATA_FOLDER/reference_data.json $DATA_FOLDER --link_dir .
    """
}


// One copy of the GNPS2 dataset cache's file table (https://datasetcache.gnps2.org/dataset/uniquemri,
// a ~1 GB export the cache regenerates about every 3 h; ~3 min). The name matching steps take each
// dataset's mz(X)ML files from it instead of one dataset cache query per dataset (~1700 queries,
// 20-90 min per run; a query that timed out dropped all rows of its dataset). It is fetched once the
// MassIVE listing is done (so the dataset cache is asked one request at a time), while gnpsHarmonize
// runs. If the download fails or is incomplete the file is left empty and the name matching steps
// query the cache per dataset, as before. add_cache_columns uses it if its own download fails.
// Downloaded in Python (fetch_dataset_cache.py): the conda environment has no curl, and the production
// image has none a task can reach once the environment is active.
process fetchDatasetCache {
    conda "$TOOL_FOLDER/conda_env.yml"

    // the table changes every few hours; never reuse one from an earlier run (-resume), unless --reuse_downloads
    cache params.reuse_downloads

    input:
    val after_massive_download

    output:
    path 'uniquemri.csv', emit: table
    // without the table the name matching is slower but still delivers this run's rows: degraded
    path 'status_fetchDatasetCache.tsv', emit: status
    // why the table is not available (shown in the run's log)
    path 'fetchDatasetCache_problem.txt', optional: true, emit: problem

    """
    started=\$(date -u +%Y-%m-%dT%H:%M:%SZ)
    status=ok
    python $TOOL_FOLDER/fetch_dataset_cache.py uniquemri.csv --problem fetchDatasetCache_problem.txt \
    || { status=degraded; : > uniquemri.csv; [ -s fetchDatasetCache_problem.txt ] || echo "fetch_dataset_cache.py failed" > fetchDatasetCache_problem.txt; }
    printf 'fetchDatasetCache\\tGNPS\\t%s\\t%s\\n' \$status \$started > status_fetchDatasetCache.tsv
    """
}


process updateAllowedTerms {
    publishDir "./nf_output", mode: 'copy'

    conda "$TOOL_FOLDER/conda_env.yml"

    // Declared as inputs (not plain strings) so that updating them invalidates the cache
    input:
    path allowed_terms_seed, stageAs: 'allowed_terms_seed.json'
    path names_dmp
    path uberon_owl
    path po_owl
    path po_imports
    path cl_owl
    path doid_owl
    path doid_imports
    path ms_owl
    path material_owl
    path biome_owl
    path hp_obo
    path ecto_obo
    path peco_obo
    path cellosaurus_tsv

    output:
    file 'allowed_terms.json'

    """
    python $TOOL_FOLDER/update_allowed_terms_from_ontologies.py  \
    ${allowed_terms_seed} \
    --path_to_ncbi_dump ${names_dmp} \
    --path_to_uberon_owl ${uberon_owl} \
    --path_to_po_owl ${po_owl} \
    --path_to_po_imports ${po_imports} \
    --path_to_cl_owl ${cl_owl} \
    --path_to_doid_owl ${doid_owl} \
    --path_to_doid_imports ${doid_imports} \
    --path_to_ms_owl ${ms_owl} \
    --path_to_material_envs_owl ${material_owl} \
    --path_to_biome_envs_owl ${biome_owl} \
    --path_to_hp_obo ${hp_obo} \
    --path_to_ecto_obo ${ecto_obo} \
    --path_to_peco_obo ${peco_obo} \
    --path_to_cellosaurus_tsv ${cellosaurus_tsv}
    """
}



process downloadMetadata_massive_and_github {
    publishDir "./nf_output", mode: 'copy', saveAs: { name -> name.startsWith('status_') || name == 'overrides_folder' ? null : name }

    conda "$TOOL_FOLDER/conda_env.yml"

    input:
    val x

    output:
    file 'file_paths.tsv'
    file 'metadata_folder'
    // one line each for the ReDU_metadata sheets from GitHub and the MassIVE metadata
    path 'status_downloadMetadata_massive_and_github.tsv'
    // the manual corrections of ReDU_metadata (overrides/*.tsv) for applyOverrides; GITHUB_FETCH_FAILED in it if
    // the repository could not be fetched
    path 'overrides_folder'

    """
    started=\$(date -u +%Y-%m-%dT%H:%M:%SZ)
    mkdir metadata_folder overrides_folder
    github=ok
    massive=ok
    if wget -q --tries=3 --timeout=120 https://github.com/Wang-Bioinformatics-Lab/ReDU_metadata/archive/refs/heads/main.zip && unzip -q main.zip; then
        mv ReDU_metadata-main/metadata/*.tsv metadata_folder/
        if [ -d ReDU_metadata-main/overrides ]; then
            find ReDU_metadata-main/overrides -maxdepth 1 -name '*.tsv' -exec mv {} overrides_folder/ \\;
        fi
    else
        echo "WARNING: could not fetch ReDU_metadata from GitHub; its rows from earlier runs are kept" >&2
        github=failed
        touch overrides_folder/GITHUB_FETCH_FAILED
    fi
    timeout ${params.source_timeout} python $TOOL_FOLDER/gnps_downloader.py metadata_folder \
    || { echo "WARNING: MassIVE metadata download failed; MassIVE rows from earlier runs are kept" >&2; massive=failed; }
    [ -f file_paths.tsv ] || printf 'LocalName\tServerName\n' > file_paths.tsv
    printf 'ReDU_metadata from GitHub\\tGNPS\\t%s\\t%s\\nMassIVE metadata download\\tGNPS\\t%s\\t%s\\n' \$github \$started \$massive \$started > status_downloadMetadata_massive_and_github.tsv
    """
}


process mwbRun {
    conda "$TOOL_FOLDER/conda_env.yml"

    publishDir "./nf_output", mode: 'copy', saveAs: { name -> name.startsWith('status_') ? null : name }

    input:
    path uberon_po_cl_csv_path
    path ENVO_bio_csv
    path ENVO_material_csv
    path ncbi_rank_division
    path allowed_terms
    path doid_csv
    path doid_parents_csv
    path hpo_csv
    path exposure_csv
    path cellosaurus_tsv
    path nodes_dmp
    path names_dmp
    path merged_dmp
    val after_listing

    output:
    path 'REDU_from_MWB_all.tsv', emit: metadata
    // files whose sample the name matching withheld (no row on purpose): saveOlderData --withheld_files
    path 'withheld_files_workbench.tsv', emit: withheld
    path 'status_mwbRun.tsv', emit: status

    """
    started=\$(date -u +%Y-%m-%dT%H:%M:%SZ)
    status=ok
    timeout ${params.source_timeout} python $TOOL_FOLDER/MWB_to_REDU.py \
    --study_id ALL \
    --withheld_output withheld_files_workbench.tsv \
    --path_to_csvs $TOOL_FOLDER/translation_sheets \
    --path_to_allowed_term_json ${allowed_terms} \
    --duplicate_raw_file_handling keep_all \
    --path_to_uberon_cl_po_csv ${uberon_po_cl_csv_path} \
    --path_to_envo_biome_csv ${ENVO_bio_csv} \
    --path_to_envo_material_csv ${ENVO_material_csv} \
    --path_ncbi_rank_division ${ncbi_rank_division} \
    --path_to_polarity_info $DATA_FOLDER/MWB_polarity_table.csv \
    --path_to_doid_csv ${doid_csv} \
    --path_to_doid_parents_csv ${doid_parents_csv} \
    --path_to_hpo_csv ${hpo_csv} \
    --path_to_exposure_csv ${exposure_csv} \
    --path_to_cellosaurus_tsv ${cellosaurus_tsv} \
    --path_to_ncbi_nodes_dmp ${nodes_dmp} \
    --path_to_ncbi_names_dmp ${names_dmp} \
    --path_to_ncbi_merged_dmp ${merged_dmp} \
    || { echo "WARNING: mwbRun failed or timed out; Workbench rows from earlier runs are kept" >&2; status=failed; : > REDU_from_MWB_all.tsv; printf 'USI\tdataset\treason\n' > withheld_files_workbench.tsv; }
    printf 'mwbRun\\tWorkbench\\t%s\\t%s\\n' \$status \$started > status_mwbRun.tsv
    """
}


process mwbFiles {
    publishDir "./nf_output", mode: 'copy', saveAs: { name -> name.startsWith('status_') ? null : name }

    conda "$TOOL_FOLDER/conda_env.yml"

    input:
    val x

    output:
    file 'mwb_files_all.tsv'
    path 'status_mwbFiles.tsv'

    """
    started=\$(date -u +%Y-%m-%dT%H:%M:%SZ)
    status=ok
    timeout ${params.source_timeout} python $TOOL_FOLDER/getAllWorkbench_file_paths.py \
    --study_id ALL \
    --output_path mwb_files_all.tsv \
    --filter_extensions True \
    || { echo "WARNING: mwbFiles failed or timed out; Workbench rows from earlier runs are kept" >&2; status=failed; : > mwb_files_all.tsv; }
    printf 'mwbFiles\\tWorkbench\\t%s\\t%s\\n' \$status \$started > status_mwbFiles.tsv
    """
}

process formatmwb {
    publishDir "./nf_output", mode: 'copy', saveAs: { name -> name.startsWith('status_') ? null : name }

    conda "$TOOL_FOLDER/conda_env.yml"

    input:
    file mwb_metadata
    file mwb_files

    output:
    file 'mwb_redu.tsv'
    path 'status_formatmwb.tsv'

    """
    started=\$(date -u +%Y-%m-%dT%H:%M:%SZ)
    status=ok
    timeout ${params.source_timeout} python $TOOL_FOLDER/MWB_merge.py  \
    $mwb_metadata \
    $mwb_files \
    mwb_redu.tsv \
    || { echo "WARNING: formatmwb failed or timed out; Workbench rows from earlier runs are kept" >&2; status=failed; : > mwb_redu.tsv; }
    printf 'formatmwb\\tWorkbench\\t%s\\t%s\\n' \$status \$started > status_formatmwb.tsv
    """
}


process mlRun {

    conda "$TOOL_FOLDER/conda_env.yml"

    publishDir "./nf_output", mode: 'copy', saveAs: { name -> name.startsWith('status_') ? null : name }

    input:
    path uberon_po_cl_csv_path
    path ENVO_bio_csv
    path ENVO_material_csv
    path ncbi_rank_division
    path allowed_terms
    path doid_csv
    path doid_parents_csv
    path hpo_csv
    path exposure_csv
    // staged for the MetaboLights cell lines; Metabolights2REDU.py does not take
    // --path_to_cellosaurus_tsv yet (its CellLine / CellLineIndex are 'missing value')
    path cellosaurus_tsv
    // pinned NCBI taxdump (fetchReferenceData): lineages for SampleType without E-utilities
    path nodes_dmp
    path names_dmp
    path merged_dmp
    val after_listing

    output:
    path 'Metabolights2REDU_ALL.tsv', emit: metadata
    // files the converter gives no row on purpose (sample pairing withheld): saveOlderData --withheld_files
    path 'withheld_files_metabolights.tsv', emit: withheld
    path 'status_mlRun.tsv', emit: status


    """
    started=\$(date -u +%Y-%m-%dT%H:%M:%SZ)
    status=ok
    timeout ${params.source_timeout} python $TOOL_FOLDER/Metabolights2REDU.py \
    --study_id ALL  \
    --withheld_output withheld_files_metabolights.tsv \
    --path_to_translation_sheet_csvs $TOOL_FOLDER/translation_sheets_metabolights \
    --path_to_allowed_term_json ${allowed_terms} \
    --path_to_uberon_cl_po_csv ${uberon_po_cl_csv_path} \
    --path_to_envo_biome_csv ${ENVO_bio_csv} \
    --path_to_envo_material_csv ${ENVO_material_csv} \
    --path_ncbi_rank_division ${ncbi_rank_division} \
    --path_to_doid_csv ${doid_csv} \
    --path_to_doid_parents_csv ${doid_parents_csv} \
    --path_to_hpo_csv ${hpo_csv} \
    --path_to_exposure_csv ${exposure_csv} \
    --path_to_ncbi_nodes_dmp ${nodes_dmp} \
    --path_to_ncbi_names_dmp ${names_dmp} \
    --path_to_ncbi_merged_dmp ${merged_dmp} \
    || { echo "WARNING: mlRun failed or timed out; MetaboLights rows from earlier runs are kept" >&2; status=failed; : > Metabolights2REDU_ALL.tsv; printf 'USI\tdataset\treason\n' > withheld_files_metabolights.tsv; }
    printf 'mlRun\\tMetaboLights\\t%s\\t%s\\n' \$status \$started > status_mlRun.tsv
    """
}

process mlFiles {
    publishDir "./nf_output", mode: 'copy', saveAs: { name -> name.startsWith('status_') ? null : name }

    conda "$TOOL_FOLDER/conda_env.yml"

    input:
    val x

    output:
    file 'MetabolightsFilePaths_ALL.tsv'
    path 'status_mlFiles.tsv'

    """
    started=\$(date -u +%Y-%m-%dT%H:%M:%SZ)
    status=ok
    timeout ${params.source_timeout} python $TOOL_FOLDER/getAllMetabolights_file_paths.py \
    --output_filename MetabolightsFilePaths_ALL.tsv \
    --include_compressed \
    || { echo "WARNING: mlFiles failed or timed out; MetaboLights rows from earlier runs are kept" >&2; status=failed; : > MetabolightsFilePaths_ALL.tsv; }
    printf 'mlFiles\\tMetaboLights\\t%s\\t%s\\n' \$status \$started > status_mlFiles.tsv
    """
}

process formatml {
    publishDir "./nf_output", mode: 'copy', saveAs: { name -> name.startsWith('status_') ? null : name }

    conda "$TOOL_FOLDER/conda_env.yml"


    input:
    file ml_metadata
    file ml_files

    output:
    file 'ml_redu.tsv'
    path 'status_formatml.tsv'

    """
    started=\$(date -u +%Y-%m-%dT%H:%M:%SZ)
    status=ok
    timeout ${params.source_timeout} python $TOOL_FOLDER/ML_merge.py \
    $ml_metadata \
    $ml_files \
    ml_redu.tsv \
    || { echo "WARNING: formatml failed or timed out; MetaboLights rows from earlier runs are kept" >&2; status=failed; : > ml_redu.tsv; }
    printf 'formatml\\tMetaboLights\\t%s\\t%s\\n' \$status \$started > status_formatml.tsv
    """
}

process normanRun {

    conda "$TOOL_FOLDER/conda_env.yml"

    publishDir "./nf_output", mode: 'copy', saveAs: { name -> name.startsWith('status_') ? null : name }

    input:
    path uberon_po_cl_csv_path
    path ENVO_bio_csv
    path ENVO_material_csv
    path ncbi_rank_division
    path allowed_terms

    output:
    file 'NORMAN2REDU_ALL.tsv'
    path 'status_normanRun.tsv'


    """
    started=\$(date -u +%Y-%m-%dT%H:%M:%SZ)
    status=ok
    timeout ${params.source_timeout} python $TOOL_FOLDER/NORMAN_to_REDU.py \
    --study_id ALL  \
    --path_to_allowed_term_json ${allowed_terms} \
    --path_to_uberon_cl_po_csv ${uberon_po_cl_csv_path} \
    --path_to_envo_biome_csv ${ENVO_bio_csv} \
    --path_to_envo_material_csv ${ENVO_material_csv} \
    --path_ncbi_rank_division ${ncbi_rank_division} \
    --output NORMAN2REDU_ALL.tsv \
    || { echo "WARNING: normanRun failed or timed out; NORMAN rows from earlier runs are kept" >&2; status=failed; : > NORMAN2REDU_ALL.tsv; }
    printf 'normanRun\\tNORMAN\\t%s\\t%s\\n' \$status \$started > status_normanRun.tsv
    """
}

process mergeAllMetadata {
    publishDir "./nf_output", mode: 'copy'

    conda "$TOOL_FOLDER/conda_env.yml"

    input:
    path allowed_terms
    path gnps_metadata
    path mwb_redu
    path metabolights_redu
    path norman_redu
    path masst_metadata
    path masst_supplement

    output:
    path 'merged_metadata_wo_cache_columns.tsv'

    """
    python $TOOL_FOLDER/merge_metadata.py \
    --path_to_allowed_term_json ${allowed_terms} \
    --gnps_metadata $gnps_metadata \
    --mwb_metadata $mwb_redu \
    --metabolights_metadata $metabolights_redu \
    --norman_metadata $norman_redu \
    --masst_metadata $masst_metadata \
    --masst_supplement $masst_supplement \
    --output_metadata merged_metadata_wo_cache_columns.tsv
    """
}

process prepare_ontologies {
    publishDir "./nf_output", mode: 'copy'

    conda "$TOOL_FOLDER/conda_env.yml"

    input:
    path uberon_owl
    path cl_owl
    path po_owl
    path po_imports
    path doid_owl
    path doid_imports
    path biome_owl
    path material_owl
    path nodes_dmp
    path division_dmp
    path hp_obo
    path ecto_obo
    path peco_obo

    output:
    path 'UBERON_CL_PO_ontology.csv'
    path 'DOID_ontology.csv'
    path 'ENVO_biome_ontology.csv'
    path 'ENVO_material_ontology.csv'
    path 'NCBI_Rank_Division.csv'
    path 'HPO_ontology.csv'
    path 'Exposure_ontology.csv'
    path 'DOID_parents.csv'
    path 'UBERON_sex_specific_parts.csv'

    """
    python $TOOL_FOLDER/prepare_ontologies.py \
    --path_to_uberon_owl ${uberon_owl} \
    --path_to_cl_owl ${cl_owl} \
    --path_to_po_owl ${po_owl} \
    --path_to_po_imports ${po_imports} \
    --path_to_doid_owl ${doid_owl} \
    --path_to_doid_imports ${doid_imports} \
    --path_to_biome_envs_owl ${biome_owl} \
    --path_to_material_envs_owl ${material_owl} \
    --path_to_ncbi_nodes_dmp ${nodes_dmp} \
    --path_to_ncbi_division_dmp ${division_dmp} \
    --path_to_hp_obo ${hp_obo} \
    --path_to_ecto_obo ${ecto_obo} \
    --path_to_peco_obo ${peco_obo}
    """
}


// This cleans up the metadata from MassIVE into the appropriate CV terms
process gnpsHarmonize {
    publishDir "./nf_output", mode: 'copy', saveAs: { name -> name.startsWith('status_') ? null : name }

    conda "$TOOL_FOLDER/conda_env.yml"

    input:
    path metadata_ch
    path UBERON_CL_PO_ontology_csv
    path DOID_ontology_csv
    path ENVO_bio_csv
    path ENVO_material_csv
    path ncbi_rank_division
    path allowed_terms
    path hpo_csv
    path exposure_csv
    path names_dmp
    path cellosaurus_tsv
    path nodes_dmp
    path merged_dmp

    output:
    file 'adjusted_metadata_folder'
    path 'status_gnpsHarmonize.tsv'

    """
    started=\$(date -u +%Y-%m-%dT%H:%M:%SZ)
    mkdir adjusted_metadata_folder
    status=ok
    timeout ${params.source_timeout} python $TOOL_FOLDER/read_and_validate_redu_from_github.py \
    ${metadata_ch} \
    adjusted_metadata_folder \
    --AllowedTermJson_path ${allowed_terms} \
    --path_ncbi_rank_division ${ncbi_rank_division} \
    --path_to_uberon_cl_po_csv ${UBERON_CL_PO_ontology_csv} \
    --path_to_doid_csv ${DOID_ontology_csv} \
    --path_to_envo_biome_csv ${ENVO_bio_csv} \
    --path_to_envo_material_csv ${ENVO_material_csv} \
    --path_to_hpo_csv ${hpo_csv} \
    --path_to_exposure_csv ${exposure_csv} \
    --path_to_ncbi_names_dmp ${names_dmp} \
    --path_to_ncbi_nodes_dmp ${nodes_dmp} \
    --path_to_ncbi_merged_dmp ${merged_dmp} \
    --path_to_cellosaurus_tsv ${cellosaurus_tsv} \
    || { echo "WARNING: gnpsHarmonize failed or timed out; GNPS rows from earlier runs are kept" >&2; status=failed; }
    printf 'gnpsHarmonize\\tGNPS\\t%s\\t%s\\n' \$status \$started > status_gnpsHarmonize.tsv
    """
}


process gnpsmatchName {
    publishDir "./nf_output", mode: 'copy', saveAs: { name -> name.startsWith('status_') ? null : name }

    conda "$TOOL_FOLDER/conda_env.yml"

    input:
    // file 'passed_file_names.tsv'
    file 'adjusted_metadata_folder'
    path allowed_terms
    path files_table

    output:
    file 'gnps_metadata_all.tsv'
    path 'status_gnpsmatchName.tsv'

    """
    started=\$(date -u +%Y-%m-%dT%H:%M:%SZ)
    status=ok
    timeout ${params.source_timeout} python $TOOL_FOLDER/gnps_name_matcher.py \
    all \
    adjusted_metadata_folder \
    gnps_metadata_all.tsv \
    ${allowed_terms} \
    --files_table ${files_table} \
    || { echo "WARNING: gnpsmatchName failed or timed out; GNPS rows from earlier runs are kept" >&2; status=failed; : > gnps_metadata_all.tsv; }
    printf 'gnpsmatchName\\tGNPS\\t%s\\t%s\\n' \$status \$started > status_gnpsmatchName.tsv
    """
}


// Fills missing MassSpectrometer values from the MassIVE dataset description (only when
// it lists exactly one instrument that maps unambiguously). Optional enrichment: on any
// failure the rows are passed through unchanged.
process gnpsInstruments {
    publishDir "./nf_output", mode: 'copy', saveAs: { name -> name.startsWith('status_') ? null : name }

    conda "$TOOL_FOLDER/conda_env.yml"

    input:
    path gnps_metadata
    path allowed_terms

    output:
    file 'gnps_metadata_instruments.tsv'
    // rows passed through: degraded, they are still this run's
    path 'status_gnpsInstruments.tsv'

    """
    started=\$(date -u +%Y-%m-%dT%H:%M:%SZ)
    status=ok
    timeout 2h python $TOOL_FOLDER/massive_dataset_instruments.py \
    ${gnps_metadata} \
    gnps_metadata_instruments.tsv \
    --path_to_allowed_term_json ${allowed_terms} \
    || { echo "WARNING: gnpsInstruments failed or timed out; passing rows through" >&2; status=degraded; cp ${gnps_metadata} gnps_metadata_instruments.tsv; }
    printf 'gnpsInstruments\\tGNPS\\t%s\\t%s\\n' \$status \$started > status_gnpsInstruments.tsv
    """
}


// MASST tables (microbe, plant, food, personal care products, microbiome) in ReDU format, for
// files no GNPS metadata file describes; a missing or empty table is skipped with a warning
process MASST_to_REDU {
    publishDir "./nf_output", mode: 'copy', saveAs: { name -> name.startsWith('status_') ? null : name }

    conda "$TOOL_FOLDER/conda_env.yml"

    input:
    path redu_table
    path ncbi_rank_division
    path allowed_terms
    path microbe_masst_table
    path plant_masst_table
    path food_masst_table
    path food_masst_table_full
    path personal_care_masst_table
    path microbiome_masst_table
    path nodes_dmp
    path names_dmp
    path merged_dmp
    path uberon_cl_po_csv
    path doid_csv
    path exposure_csv
    path files_table

    output:
    path 'adjusted_metadata_folder', emit: folder
    // MASST rows of files GNPS metadata describes: they only fill missing fields in the merge
    path 'masst_supplement.tsv', emit: supplement
    // reference materials MASST names for GNPS-described files (USI, evidence), for finalTableRules
    path 'masst_refmat_evidence.tsv', emit: refmat_evidence
    path 'status_MASST_to_REDU.tsv', emit: status

    """
    started=\$(date -u +%Y-%m-%dT%H:%M:%SZ)
    mkdir adjusted_metadata_folder
    : > masst_supplement.tsv
    printf 'USI\\tevidence\\n' > masst_refmat_evidence.tsv
    status=ok
    timeout ${params.source_timeout} python $TOOL_FOLDER/MASST_to_REDU.py \
    ${redu_table} \
    adjusted_metadata_folder \
    --path_microbeMASST ${microbe_masst_table} \
    --path_plantMASST ${plant_masst_table} \
    --path_foodMASST ${food_masst_table} \
    --path_foodMASST_full ${food_masst_table_full} \
    --path_personalCareProductMASST ${personal_care_masst_table} \
    --path_microbiomeMASST ${microbiome_masst_table} \
    --path_ncbiRanksDivisions ${ncbi_rank_division} \
    --AllowedTermJson_path ${allowed_terms} \
    --path_ncbi_nodes ${nodes_dmp} \
    --path_ncbi_names ${names_dmp} \
    --path_ncbi_merged ${merged_dmp} \
    --path_to_uberon_cl_po_csv ${uberon_cl_po_csv} \
    --path_to_doid_csv ${doid_csv} \
    --path_to_exposure_csv ${exposure_csv} \
    --files_table ${files_table} \
    --supplement_output masst_supplement.tsv \
    --refmat_evidence_output masst_refmat_evidence.tsv \
    || { echo "WARNING: MASST_to_REDU failed or timed out; MASST rows and fields from earlier runs are kept" >&2; status=failed; : > masst_supplement.tsv; printf 'USI\\tevidence\\n' > masst_refmat_evidence.tsv; }
    printf 'MASST_to_REDU\\tGNPS\\t%s\\t%s\\n' \$status \$started > status_MASST_to_REDU.tsv
    """
}

// This is taking metadata from microbeMASST and PlatnMASST and modifying it
process gnpsmatchName_masst {
    publishDir "./nf_output", mode: 'copy', saveAs: { name -> name.startsWith('status_') ? null : name }

    conda "$TOOL_FOLDER/conda_env.yml"


    input:
    file 'adjusted_metadata_folder' 
    path allowed_terms
    path files_table

    output:
    file 'masst_metadata_all.tsv'
    path 'status_gnpsmatchName_masst.tsv'

    """
    started=\$(date -u +%Y-%m-%dT%H:%M:%SZ)
    status=ok
    timeout ${params.source_timeout} python $TOOL_FOLDER/gnps_name_matcher.py \
    all \
    adjusted_metadata_folder \
    masst_metadata_all.tsv \
    ${allowed_terms} \
    --files_table ${files_table} \
    || { echo "WARNING: gnpsmatchName_masst failed or timed out; MASST rows and fields from earlier runs are kept" >&2; status=failed; : > masst_metadata_all.tsv; }
    printf 'gnpsmatchName_masst\\tGNPS\\t%s\\t%s\\n' \$status \$started > status_gnpsmatchName_masst.tsv
    """
}

process add_cache_columns {
    // move (a rename within this filesystem) so the web app never reads a half-copied file
    publishDir "./nf_output", mode: 'move'

    cache false

    conda "$TOOL_FOLDER/conda_env.yml"

    input:
    file merged_ch
    // the dataset cache's file table fetched earlier in this run (empty if that download failed),
    // used if the dataset cache cannot be fetched now
    path files_table

    output:
    file 'merged_metadata.tsv'
    // the same table as Parquet for the web app (required: if it cannot be written the task fails and
    // neither file is published)
    path 'merged_metadata.parquet'

    """
    python $TOOL_FOLDER/add_cache_columns.py \
    --parquet_output merged_metadata.parquet \
    ${merged_ch} \
    merged_metadata.tsv \
    --files_table ${files_table}
    """
}


process saveOlderData {
    // (the rows per source go to sourceStatus, which publishes them with each repository's last update)
    publishDir "./nf_output", mode: 'copy', saveAs: { name -> name == 'source_counts.tsv' ? null : name }

    conda "$TOOL_FOLDER/conda_env.yml"

    input:
    path merged_ch
    path old_redu
    path ml_files
    path files_table
    // side tables of the files the converters withheld this run (one per source, header only when none)
    path withheld_files, stageAs: 'withheld_files_*.tsv'
    // status files of MASST_to_REDU and gnpsmatchName_masst: if one fell back, the earlier MASST rows are kept
    path masst_status

    output:
    path 'merged_with_old.tsv', emit: merged
    path 'source_counts.tsv', emit: counts
    path 'saveolder_dropped.tsv'

    """
    python $TOOL_FOLDER/save_older_data.py \
    ${merged_ch} \
    ${old_redu} \
    merged_with_old.tsv \
    --metabolights_files ${ml_files} \
    --files_table ${files_table} \
    --withheld_files ${withheld_files} \
    --summary_output source_counts.tsv \
    --dropped_output saveolder_dropped.tsv \
    --masst_status ${masst_status}
    """
}


// Manual corrections of single files or whole datasets of any repository: the overrides/ folder of ReDU_metadata
// (overrides/<dataset>.tsv: filename or pattern, column, old_value, new_value, reason; apply_overrides.py), on every
// row (also those kept from earlier runs), before the lineage, the final rules and the text columns, so these see
// the corrected values. overrides_report.tsv says what each line did (files changed, already set, stale once the
// source changed, or why it was not used); overrides_used.tsv keeps the lines, for the next run if it cannot fetch
// ReDU_metadata (then GITHUB_FETCH_FAILED is in overrides_folder and the --old_redu run's copy is used).
process applyOverrides {
    publishDir "./nf_output", mode: 'copy'

    conda "$TOOL_FOLDER/conda_env.yml"

    input:
    path merged_ch
    path overrides_folder
    path previous_overrides, stageAs: 'previous_overrides_used.tsv'
    path allowed_terms
    path envo_biome_csv
    path envo_material_csv
    path uberon_cl_po_csv
    path doid_csv
    path hpo_csv
    path ncbi_rank_division

    output:
    path 'merged_with_overrides.tsv', emit: merged
    path 'overrides_report.tsv'
    path 'overrides_used.tsv'

    """
    python $TOOL_FOLDER/apply_overrides.py \
    ${merged_ch} \
    merged_with_overrides.tsv \
    --overrides_folder ${overrides_folder} \
    --previous previous_overrides_used.tsv \
    --path_to_allowed_term_json ${allowed_terms} \
    --path_to_envo_biome_csv ${envo_biome_csv} \
    --path_to_envo_material_csv ${envo_material_csv} \
    --path_to_uberon_cl_po_csv ${uberon_cl_po_csv} \
    --path_to_doid_csv ${doid_csv} \
    --path_to_hpo_csv ${hpo_csv} \
    --path_ncbi_rank_division ${ncbi_rank_division} \
    --report overrides_report.tsv \
    --used overrides_used.tsv
    """
}


// source_summary.tsv: saveOlderData's rows per source and each repository's last_update (the start of this run,
// UTC, if none of its steps fell back and it delivered rows of its own; with -resume the start of the earliest of
// its steps whose result is from an earlier session; otherwise the date of the summary next to --old_redu, empty
// without one) and last_run_status (source_status.py). After add_cache_columns: published only
// with the table it describes, so a run that fails later does not record updates the table does not have.
process sourceStatus {
    publishDir "./nf_output", mode: 'copy'

    conda "$TOOL_FOLDER/conda_env.yml"

    input:
    path source_counts
    path previous_summary, stageAs: 'previous_source_summary.tsv'
    path step_status
    val run_start
    val after_table

    output:
    path 'source_summary.tsv'

    """
    python $TOOL_FOLDER/source_status.py \
    ${source_counts} \
    ${previous_summary} \
    source_summary.tsv \
    --step_status ${step_status} \
    --run_start ${run_start}
    """
}



// Lineage columns (NCBISuperkingdom ... NCBISpecies; IsolationSourceNCBIKingdom / IsolationSourceNCBIPhylum of the
// organism an isolate was isolated from) from the pinned NCBI taxonomy (nodes/names/merged.dmp of
// reference_data.json), the release all other steps use; OpenTreeOfLifeTaxonomyID from the pinned Wikidata
// table (WIKIDATA_OTT_TABLE). No network access.
process enrich_ncbi_information {
    publishDir "./nf_output", mode: 'copy'

    conda "$TOOL_FOLDER/conda_env.yml"

    input:
    path merged_ch
    path nodes_dmp
    path names_dmp
    path merged_dmp
    path ncbi_ott_table

    output:
    path 'merged_with_ncbi.tsv'

    """
    python $TOOL_FOLDER/ncbi_database.py \
    ${merged_ch}  \
    merged_with_ncbi.tsv \
    --path_to_ncbi_nodes_dmp ${nodes_dmp} \
    --path_to_ncbi_names_dmp ${names_dmp} \
    --path_to_ncbi_merged_dmp ${merged_dmp} \
    --path_to_ncbi_ott_table ${ncbi_ott_table}
    """
}


// Rules for every row of the final table, also the rows kept from earlier runs (final_table_rules.py):
// personal care products, reference materials and pooled QCs, BiologicalSex of mammal samples from a body
// part only one sex has, Plant Ontology body parts of plants and exudates (UBERON_CL_PO_ontology.csv),
// coordinates that lost a minus sign (from the Country, with Natural Earth's country outlines), placeholder
// factor names
process finalTableRules {
    publishDir "./nf_output", mode: 'copy'

    conda "$TOOL_FOLDER/conda_env.yml"

    input:
    path merged_ch
    path sex_specific_parts
    path masst_refmat_evidence
    path uberon_cl_po_csv
    path countries_geojson

    output:
    path 'merged_with_rules.tsv'

    """
    python $TOOL_FOLDER/final_table_rules.py \
    ${merged_ch} \
    merged_with_rules.tsv \
    --path_to_sex_specific_parts ${sex_specific_parts} \
    --masst_refmat_evidence ${masst_refmat_evidence} \
    --path_to_uberon_cl_po_csv ${uberon_cl_po_csv} \
    --path_to_countries_geojson ${countries_geojson}
    """
}


// Last edits of SampleGroupFreeText and of the columns its factors are moved into, on every row (also the
// rows saveOlderData keeps from earlier runs), after finalTableRules: Diet / FastingStatus /
// InternalStandardsUsed from the texts, removal of the factors these columns hold, the group-consistency rule.
// If a MASST step fell back, the fields MASST filled into other sources' rows are taken from the --old_redu table
// for the datasets whose rows differ from it only by cells left missing (masst_fallback.py; otherwise a no-op).
// Then HealthStatusDerived (healthy / health condition) from the health columns (health_status_derived.py), and
// last BioSampleSequencing from ENA's runs of the BioSampleAccessions (biosample_sequencing.py; needs the ENA portal API)
process finalizeTextColumns {
    publishDir "./nf_output", mode: 'copy'

    conda "$TOOL_FOLDER/conda_env.yml"

    input:
    path merged_ch
    path allowed_terms
    path exposure_csv
    path old_redu, stageAs: 'old_redu/*'
    path masst_status

    output:
    path 'merged_with_text_columns.tsv'

    """
    python $TOOL_FOLDER/final_text_columns.py \
    ${merged_ch} \
    merged_with_text_columns.tsv \
    --path_to_allowed_term_json ${allowed_terms} \
    --path_to_exposure_csv ${exposure_csv}

    # (the table is only replaced once complete: if this fails, it stays as final_text_columns.py wrote it)
    python $TOOL_FOLDER/masst_fallback.py \
    merged_with_text_columns.tsv \
    ${old_redu} \
    --masst_status ${masst_status} \
    || echo "WARNING: masst_fallback.py failed; the fields MASST filled in earlier runs are not kept" >&2

    # HealthStatusDerived from the health columns as they now are (after the MASST fallback)
    python $TOOL_FOLDER/health_status_derived.py merged_with_text_columns.tsv

    # BioSampleSequencing: ENA's runs of the BioSampleAccessions (rows ENA does not answer for keep the --old_redu value)
    python $TOOL_FOLDER/biosample_sequencing.py merged_with_text_columns.tsv --old_redu ${old_redu} \
    || echo "WARNING: biosample_sequencing.py failed; BioSampleSequencing is left as it was" >&2
    """
}


// GNPS2FileStatus / GNPS2FilePath of every row from the GNPS2 file store or its listing (params.gnps2_files),
// and per dataset how many of its files GNPS2 holds (gnps2_availability_by_dataset.tsv). Not cached: the
// store changes between runs. Walked from a mounted store, the files found are published too (gnps2_files.txt,
// absolute paths: the format --gnps2_files takes as a file).
process gnps2Availability {
    publishDir "./nf_output", mode: 'copy', saveAs: { name -> name == 'merged_with_gnps2_files.tsv' ? null : name }

    cache false

    conda "$TOOL_FOLDER/conda_env.yml"

    input:
    path merged_ch
    // (a string, not a path: a mounted store is read in place, not staged)
    val gnps2_files

    output:
    path 'merged_with_gnps2_files.tsv', emit: merged
    path 'gnps2_availability_by_dataset.tsv'
    path 'gnps2_files.txt', optional: true

    script:
    def source = gnps2_files ? "--gnps2_files '${file(gnps2_files).toAbsolutePath()}'" : ''
    """
    python $TOOL_FOLDER/gnps2_availability.py \
    ${merged_ch} \
    merged_with_gnps2_files.tsv \
    ${source} \
    --listing_output gnps2_files.txt \
    --summary_output gnps2_availability_by_dataset.tsv
    """
}


// Files tracked in data/ (allowed terms seed, Cellosaurus table, Wikidata OTT table); fail early with a clear message if one is missing
def dataFile(name) {
    file("$DATA_FOLDER/$name", checkIfExists: true)
}

workflow {

    //  Reference data, then ontologies
    ref = fetchReferenceData()
    (uberon_cl_co_onto, doid_onto, envo_bio, envo_material, ncbi_rank_division, hpo_onto, exposure_onto, doid_parents, sex_specific_parts) = prepare_ontologies(
        ref.uberon, ref.cl, ref.po, ref.po_imports, ref.doid, ref.doid_imports, ref.biome, ref.material,
        ref.nodes, ref.division, ref.hp, ref.ecto, ref.peco)
    cellosaurus = dataFile(CELLOSAURUS_TABLE)
    allowed_terms = updateAllowedTerms(
        dataFile('allowed_terms.json'), ref.names, ref.uberon, ref.po, ref.po_imports, ref.cl, ref.doid, ref.doid_imports,
        ref.ms, ref.material, ref.biome, ref.hp, ref.ecto, ref.peco, cellosaurus)

    // Massive REDU data, called before GitHub because taking it from MassIVE as the place to keep metadata and not github
    (file_paths_ch, metadata_ch, download_status, overrides_ch) = downloadMetadata_massive_and_github(1)
    // the dataset cache's file table for the name matching steps, after the MassIVE listing
    dataset_cache = fetchDatasetCache(file_paths_ch)
    dataset_cache.problem.subscribe { log.warn("GNPS: dataset cache table not available (${it.text.trim()}); the name matching queries the dataset cache per dataset") }
    (msv_metadata_ch, harmonize_status) = gnpsHarmonize(metadata_ch, uberon_cl_co_onto, doid_onto, envo_bio, envo_material, ncbi_rank_division, allowed_terms, hpo_onto, exposure_onto, ref.names, cellosaurus, ref.nodes, ref.merged)
    (gnps_metadata_ch, matchname_status) = gnpsmatchName(msv_metadata_ch, allowed_terms, dataset_cache.table)
    (gnps_metadata_instruments_ch, instruments_status) = gnpsInstruments(gnps_metadata_ch, allowed_terms)

    // MASST tables: microbeMASST, plantMASST, foodMASST, personalCareProductMASST, microbiomeMASST
    masst_metadata_ch = MASST_to_REDU(gnps_metadata_ch, ncbi_rank_division, allowed_terms,
        ref.microbe_masst, ref.plant_masst, ref.food_masst, ref.food_masst_full, ref.personal_care_masst,
        ref.microbiome_masst, ref.nodes, ref.names, ref.merged, uberon_cl_co_onto, doid_onto, exposure_onto, dataset_cache.table)
    (masst_metadata_wFiles_ch, matchname_masst_status) = gnpsmatchName_masst(masst_metadata_ch.folder, allowed_terms, dataset_cache.table)

    // Metabolomics Workbench
    // one request stream per repository: the file listing first, then the converter
    (mwb_files_ch, mwb_files_status) = mwbFiles(1)
    mwb_run = mwbRun(uberon_cl_co_onto, envo_bio, envo_material, ncbi_rank_division, allowed_terms, doid_onto, doid_parents, hpo_onto, exposure_onto, cellosaurus,
        ref.nodes, ref.names, ref.merged, mwb_files_ch)
    (mwb_redu_ch, formatmwb_status) = formatmwb(mwb_run.metadata, mwb_files_ch)

    // Metabolights
    // one request stream per repository: the file listing first, then the converter
    (ml_files_ch, ml_files_status) = mlFiles(1)
    ml_run = mlRun(uberon_cl_co_onto, envo_bio, envo_material, ncbi_rank_division, allowed_terms, doid_onto, doid_parents, hpo_onto, exposure_onto, cellosaurus,
        ref.nodes, ref.names, ref.merged, ml_files_ch)
    (ml_redu_ch, formatml_status) = formatml(ml_run.metadata, ml_files_ch)

    // NORMAN
    (norman_metadata_ch, norman_status) = normanRun(uberon_cl_co_onto, envo_bio, envo_material, ncbi_rank_division, allowed_terms)

    // Combine everything
    merged_ch = mergeAllMetadata(allowed_terms, gnps_metadata_instruments_ch, mwb_redu_ch, ml_redu_ch, norman_metadata_ch, masst_metadata_wFiles_ch, masst_metadata_ch.supplement)

    // whether each step with a fallback succeeded (status_<step>.tsv); a step that fell back shows in the run's output
    step_status = download_status.mix(dataset_cache.status, harmonize_status, matchname_status, instruments_status,
        masst_metadata_ch.status, matchname_masst_status, mwb_files_status, mwb_run.status, formatmwb_status,
        ml_files_status, ml_run.status, formatml_status, norman_status)
    step_status.splitCsv(sep: '\t').subscribe { row ->
        def (step, source, status) = row
        if (status == 'degraded') log.warn("${source}: ${step} fell back to a slower or less complete mode; its rows are still this run's")
        else if (status != 'ok') log.warn("${source}: ${step} fell back; its rows from earlier runs are kept")
    }


    // Make sure we dont loose older data
    old_redu_path_ch = Channel.fromPath(params.old_redu)
    // files the converters withheld on purpose this run (their earlier rows are not kept); further sources: .mix(...)
    withheld_ch = ml_run.withheld.mix(mwb_run.withheld).collect()
    // whether the MASST steps fell back (their status files, not their number of rows); saveOlderData and
    // finalizeTextColumns then keep MASST's contributions of earlier runs
    masst_status = masst_metadata_ch.status.mix(matchname_masst_status).collect()
    save_older = saveOlderData(merged_ch, old_redu_path_ch, ml_files_ch, dataset_cache.table, withheld_ch, masst_status)

    // Manual corrections (overrides/ of ReDU_metadata); the previous run's copy if ReDU_metadata cannot be fetched
    previous_overrides = file(params.old_redu).resolveSibling('overrides_used.tsv')
    overrides = applyOverrides(save_older.merged, overrides_ch,
        previous_overrides.exists() ? previous_overrides : dataFile('empty_redu.tsv'), allowed_terms,
        envo_bio, envo_material, uberon_cl_co_onto, doid_onto, hpo_onto, ncbi_rank_division)
    merged_with_old_ch = overrides.merged

    // Enrich NCBI information
    merged_with_ncbi_ch = enrich_ncbi_information(merged_with_old_ch, ref.nodes, ref.names, ref.merged, dataFile(WIKIDATA_OTT_TABLE))

    // Rules for every row (needs the lineage)
    merged_with_rules_ch = finalTableRules(merged_with_ncbi_ch, sex_specific_parts, masst_metadata_ch.refmat_evidence, uberon_cl_co_onto, ref.countries)

    // Diet / FastingStatus / InternalStandardsUsed from the sample group texts; SampleGroupFreeText rules
    merged_with_text_ch = finalizeTextColumns(merged_with_rules_ch, allowed_terms, exposure_onto, old_redu_path_ch, masst_status)

    // Which files GNPS2 holds (the mounted store, or a list of its paths: params.gnps2_files)
    def gnps2_files = params.gnps2_files ?: ''
    if (gnps2_files && !file(gnps2_files).exists()) {
        if (gnps2_files != GNPS2_FILE_STORE)
            error("--gnps2_files ${gnps2_files}: no such directory or file")
        log.warn("GNPS2 file store ${GNPS2_FILE_STORE} not found (not on GNPS2?): GNPS2FileStatus not checked; " +
                 "elsewhere pass a list of its paths with --gnps2_files")
        gnps2_files = ''
    }
    merged_with_gnps2_ch = gnps2Availability(merged_with_text_ch, gnps2_files).merged

    // Add Cache columns
    (cache_enriched_metadata, cache_enriched_parquet) = add_cache_columns(merged_with_gnps2_ch, dataset_cache.table)

    // Each repository's last update (source_summary.tsv), from the summary written with the --old_redu table (none,
    // e.g. without --old_redu: data/empty_redu.tsv stands in, it has no last_update); one line per repository at the end
    previous_summary = file(params.old_redu).resolveSibling('source_summary.tsv')
    run_start = workflow.start.toInstant().truncatedTo(java.time.temporal.ChronoUnit.SECONDS).toString()
    // (after_table: the table's name, not the file, which add_cache_columns moves to nf_output)
    source_summary = sourceStatus(save_older.counts, previous_summary.exists() ? previous_summary : dataFile('empty_redu.tsv'),
        step_status.collect(), run_start, cache_enriched_metadata.map { it.name })
    source_summary.splitCsv(header: true, sep: '\t').subscribe { row ->
        if (!row.last_run_status) return
        def line = "${row.DataSource}: ${row.last_run_status}; last update ${row.last_update ?: 'unknown'}"
        if (row.last_run_status.startsWith('updated')) log.info(line) else log.warn(line)
    }

}
