nextflow.enable.dsl=2

params.fasta = null
params.metadata = null
params.virus = 'sars-cov-2'
params.outdir = 'nf_run'
params.dataset_path = null
params.dataset_name = null
params.dataset_tag = null
params.dataset_version = null
params.group_by = null
params.nextclade_version = 'nextclade3'
params.chunk_size = 5000
params.insertion_support_cutoff = 10
params.pipeline_cmd = "PYTHONPATH=${projectDir}/src python -m covid_pipeline.cli"
params.nextclade_bin = 'nextclade3'

if( !params.fasta ) error "Missing required parameter: --fasta"
if( !params.metadata ) error "Missing required parameter: --metadata"

def runOutdir = file(params.outdir)
def chunksDir = "${params.outdir}/chunks"
def nextcladeDir = "${params.outdir}/nextclade"
def parsedDir = "${params.outdir}/parsed"
def datasetDir = params.dataset_path ?: "${params.outdir}/dataset"

process DOWNLOAD_DATASET {
    tag "latest_dataset"
    publishDir params.outdir, mode: 'copy'

    input:
    val trigger

    output:
    path 'dataset'

    when:
    !params.dataset_path

    script:
    def tagArg = params.dataset_tag ? "--tag '${params.dataset_tag}'" : ''
    def datasetArg = params.dataset_name ? "--dataset-name '${params.dataset_name}'" : ''
    """
    mkdir -p dataset
    ${params.pipeline_cmd} download-dataset \
      --virus '${params.virus}' \
      --output-dir dataset \
      ${datasetArg} \
      ${tagArg} \
      --nextclade-bin '${params.nextclade_bin}'
    """
}

process PREPARE_INPUTS {
    tag "prepare"
    publishDir params.outdir, mode: 'copy', pattern: 'manifest.parquet'
    publishDir params.outdir, mode: 'copy', pattern: 'run_config.json'
    publishDir chunksDir, mode: 'copy', pattern: 'chunks/*'
    publishDir params.outdir, mode: 'copy', pattern: 'cleaned_metadata.tsv'
    publishDir params.outdir, mode: 'copy', pattern: 'excluded_metadata.tsv'
    publishDir params.outdir, mode: 'copy', pattern: 'unmatched_sequences.fasta'

    input:
    path fasta
    path metadata

    output:
    path 'manifest.parquet'
    path 'run_config.json'
    path 'cleaned_metadata.tsv'
    path 'excluded_metadata.tsv'
    path 'unmatched_sequences.fasta'
    path 'chunks/*.fasta'

    script:
    def datasetNameArg = params.dataset_name ? "--dataset-name '${params.dataset_name}'" : ''
    def datasetVersionArg = params.dataset_version ? "--dataset-version '${params.dataset_version}'" : ''
    def groupByArg = params.group_by ? "--group-by '${params.group_by}'" : ''
    """
    mkdir -p chunks
    ${params.pipeline_cmd} prepare-inputs \
      --virus '${params.virus}' \
      --fasta '${fasta}' \
      --metadata '${metadata}' \
      --output-root . \
      ${datasetNameArg} \
      ${datasetVersionArg} \
      ${groupByArg} \
      --nextclade-version '${params.nextclade_version}' \
      --chunk-size ${params.chunk_size}
    """
}

process RUN_NEXTCLADE {
    tag { chunk_fasta.baseName }
    publishDir nextcladeDir, mode: 'copy'

    input:
    tuple val(chunk_id), path(chunk_fasta), path(dataset)

    output:
    tuple val(chunk_id), path("${chunk_id}")

    script:
    """
    ${params.pipeline_cmd} run-nextclade \
      --chunk-fasta '${chunk_fasta}' \
      --dataset-path '${dataset}' \
      --output-root . \
      --chunk-id '${chunk_id}'
    mv nextclade/${chunk_id} ${chunk_id}
    """
}

process PARSE_CHUNK {
    tag { chunk_id }
    publishDir parsedDir, mode: 'copy', pattern: '*'

    input:
    tuple val(chunk_id), path(chunk_dir), path(raw_fasta)
    path metadata
    path run_config
    path dataset

    output:
    path "${chunk_id}.parquet"
    path "${chunk_id}.insertions.tsv"

    script:
    """
    ${params.pipeline_cmd} parse-chunk \
      --virus '${params.virus}' \
      --aligned-fasta '${chunk_dir}/aligned.fasta' \
      --raw-fasta '${raw_fasta}' \
      --ndjson '${chunk_dir}/results.ndjson' \
      --translations-dir '${chunk_dir}/translations' \
      --metadata '${metadata}' \
      --dataset-path '${dataset}' \
      --run-config-path '${run_config}' \
      --output-parquet '${chunk_id}.parquet' \
      --output-insertions '${chunk_id}.insertions.tsv' \
      --chunk-id '${chunk_id}'
    """
}

process AGGREGATE_USAGE {
    tag "aggregate"
    publishDir params.outdir, mode: 'copy', pattern: 'output_tables/*.tsv'
    publishDir params.outdir, mode: 'copy', pattern: '*.csv'
    publishDir params.outdir, mode: 'copy', pattern: 'sequences_with_insertions.tsv'

    input:
    path parsed_files
    path insertion_files
    path run_config

    output:
    path 'output_tables/*.tsv'
    path '*.csv'
    path 'sequences_with_insertions.tsv'

    script:
    """
    mkdir -p parsed
    cp ${parsed_files} parsed/
    cp ${insertion_files} parsed/
    ${params.pipeline_cmd} aggregate \
      --virus '${params.virus}' \
      --parsed-root parsed \
      --run-config-path '${run_config}' \
      --output output_tables \
      ${params.group_by ? "--group-by '${params.group_by}'" : ''} \
      --insertion-support-cutoff ${params.insertion_support_cutoff} \
      --codon-validation-report codon_validation_report.csv \
      --codon-validation-summary codon_validation_report_summary.csv \
      --insertions-output sequences_with_insertions.tsv
    """
}

workflow {
    fasta_ch = Channel.fromPath(params.fasta, checkIfExists: true)
    metadata_ch = Channel.value(file(params.metadata))
    download_trigger_ch = Channel.value(true)

    dataset_ch = params.dataset_path \
        ? Channel.value(file(params.dataset_path))
        : DOWNLOAD_DATASET(download_trigger_ch)

    prepared = PREPARE_INPUTS(fasta_ch, metadata_ch)
    run_config_ch = prepared[1].first()
    cleaned_metadata_ch = prepared[2].first()
    chunks_ch = prepared[5]

    raw_chunks_ch = chunks_ch
        .flatten()

    chunk_pairs = raw_chunks_ch
        .map { chunk_fasta -> tuple(chunk_fasta.baseName, chunk_fasta) }
        .combine(dataset_ch)

    nextclade_runs = RUN_NEXTCLADE(chunk_pairs)
    parse_inputs = nextclade_runs.join(
        raw_chunks_ch.map { chunk_fasta -> tuple(chunk_fasta.baseName, chunk_fasta) }
    )

    parsed = PARSE_CHUNK(
        parse_inputs,
        cleaned_metadata_ch,
        run_config_ch,
        dataset_ch
    )

    parsed_parquet_ch = parsed[0]
    parsed_insertions_ch = parsed[1]

    AGGREGATE_USAGE(parsed_parquet_ch.collect(), parsed_insertions_ch.collect(), run_config_ch)
}
