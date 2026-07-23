#!/usr/bin/env nextflow

// NextAA -- unified entrypoint.
//
// One pathogen registry (nextflow.config) selects one sub-workflow:
//   non_segmented -> SARS-CoV-2, RSV-A/B and other single-genome Nextclade datasets
//   segmented     -> influenza (HA, NA, MP, NP, NS, PA, PB1, PB2), implemented in flu/
//
// This file only validates input and dispatches. All pathogen-specific configuration
// is registry DATA, never a conditional in a workflow, so pathogens stay independent.
//
//   nextflow run main.nf --pathogen rsv-a --fasta seqs.fasta --metadata meta.tsv
//   nextflow run main.nf --pathogen h1n1  --input_dir /path/to/H1N1

nextflow.enable.dsl = 2

include { NON_SEGMENTED } from './workflows/non_segmented.nf'
include { SEGMENTED }     from './workflows/segmented.nf'

def knownPathogens = params.pathogens.keySet().sort().join(', ')

if (!params.pathogen) {
  error """Missing required parameter: --pathogen
  Known pathogens: ${knownPathogens}

  Examples:
    nextflow run main.nf --pathogen rsv-a --fasta seqs.fasta --metadata meta.tsv
    nextflow run main.nf --pathogen h1n1  --input_dir /path/to/H1N1"""
}

if (!params.pathogens.containsKey(params.pathogen)) {
  error "Unknown --pathogen '${params.pathogen}'. Known pathogens: ${knownPathogens}"
}

// Each pipeline class validates only its own required inputs, so a missing flu input
// can never produce an error about a non-segmented one (or vice versa).
switch (params.pipeline_class) {
  case 'non_segmented':
    if (!params.fasta)    error "--pathogen ${params.pathogen} requires --fasta"
    if (!params.metadata) error "--pathogen ${params.pathogen} requires --metadata"
    break
  case 'segmented':
    if (!params.input_dir) error "--pathogen ${params.pathogen} requires --input_dir"
    if (!params.datasets)  error "Registry entry for '${params.pathogen}' defines no datasets"
    break
  default:
    error "Registry entry for '${params.pathogen}' has no valid 'pipeline' (expected non_segmented or segmented)"
}

workflow {
  if (params.pipeline_class == 'segmented') {
    SEGMENTED()
  }
  else {
    NON_SEGMENTED()
  }
}
