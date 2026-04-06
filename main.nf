nextflow.enable.dsl=2

params.fasta = null
params.metadata = null
params.virus = 'sars-cov-2'
params.outdir = 'nf_run'
params.dataset_path = null
params.dataset_name = null
params.dataset_tag = null
params.dataset_version = null
params.nextclade_version = 'nextclade3'
params.chunk_size = 5000
params.pipeline_cmd = 'nextclade-usage-pipeline'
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
    val dataset_name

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
    """
    mkdir -p chunks
    ${params.pipeline_cmd} prepare-inputs \
      --virus '${params.virus}' \
      --fasta '${fasta}' \
      --metadata '${metadata}' \
      --output-root . \
      ${datasetNameArg} \
      ${datasetVersionArg} \
      --nextclade-version '${params.nextclade_version}' \
      --chunk-size ${params.chunk_size}
    """
}

process RUN_NEXTCLADE {
    tag { chunk_fasta.baseName }
    publishDir nextcladeDir, mode: 'copy'

    input:
    tuple path(chunk_fasta), path(dataset)

    output:
    tuple val(chunk_fasta.baseName), path("${chunk_fasta.baseName}")

    script:
    def chunkId = chunk_fasta.baseName
    """
    ${params.pipeline_cmd} run-nextclade \
      --chunk-fasta '${chunk_fasta}' \
      --dataset-path '${dataset}' \
      --output-root . \
      --chunk-id '${chunkId}'
    mv nextclade/${chunkId} ${chunkId}
    """
}

process PARSE_CHUNK {
    tag { chunk_id }
    publishDir parsedDir, mode: 'copy', pattern: '*.parquet'

    input:
    tuple val(chunk_id), path(chunk_dir)
    path metadata
    path run_config
    path dataset

    output:
    path "${chunk_id}.parquet"

    script:
    """
    ${params.pipeline_cmd} parse-chunk \
      --virus '${params.virus}' \
      --aligned-fasta '${chunk_dir}/aligned.fasta' \
      --ndjson '${chunk_dir}/results.ndjson' \
      --translations-dir '${chunk_dir}/translations' \
      --metadata '${metadata}' \
      --dataset-path '${dataset}' \
      --run-config-path '${run_config}' \
      --output-parquet '${chunk_id}.parquet' \
      --chunk-id '${chunk_id}'
    """
}

process AGGREGATE_USAGE {
    tag "aggregate"
    publishDir params.outdir, mode: 'copy', pattern: 'output_tables/*.tsv'

    input:
    path parsed_files
    path run_config

    output:
    path 'output_tables/*.tsv'

    script:
    """
    mkdir -p parsed
    cp ${parsed_files} parsed/
    ${params.pipeline_cmd} aggregate \
      --virus '${params.virus}' \
      --parsed-root parsed \
      --run-config-path '${run_config}' \
      --output output_tables
    """
}

workflow {
    fasta_ch = Channel.fromPath(params.fasta, checkIfExists: true)
    metadata_ch = Channel.value(file(params.metadata))

    dataset_ch = params.dataset_path \
        ? Channel.value(file(params.dataset_path))
        : DOWNLOAD_DATASET(Channel.value(params.dataset_name))

    prepared = PREPARE_INPUTS(fasta_ch, metadata_ch)
    run_config_ch = prepared[1].first()
    cleaned_metadata_ch = prepared[2].first()
    chunks_ch = prepared[5]

    chunk_pairs = chunks_ch
        .flatten()
        .combine(dataset_ch)

    nextclade_runs = RUN_NEXTCLADE(chunk_pairs)

    parsed = PARSE_CHUNK(
        nextclade_runs,
        cleaned_metadata_ch,
        run_config_ch,
        dataset_ch
    )

    AGGREGATE_USAGE(parsed.collect(), run_config_ch)
}
