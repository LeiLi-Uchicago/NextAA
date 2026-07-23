#!/usr/bin/env bash
# Run every species through the unified NextAA entrypoint.
#
#   ./run_all.sh              # run everything
#   ./run_all.sh rsv-a h1n1   # run just these
#
# One entrypoint, one flag: --pathogen selects datasets, subtype, clade columns and
# any pathogen-specific behaviour from the registry in nextflow.config.
# Outputs land in results/<pathogen>/ unless you pass --outdir.

set -euo pipefail

export NXF_HOME="${NXF_HOME:-.nxf-home}"

# --- where your inputs live (override via environment) ----------------------
RSV_DIR="${RSV_DIR:-/Volumes/Lei_work/TestNextAA/raw/RSV}"
CHIKV_DIR="${CHIKV_DIR:-/Volumes/Lei_work/TestNextAA/raw/CHIKV}"
SARS_DIR="${SARS_DIR:-/Volumes/Lei_work/TestNextAA/raw/COVID}"
FLU_DIR="${FLU_DIR:-/Volumes/Lei_work/TestNextAA/raw}"
OUT_ROOT="${OUT_ROOT:-/Volumes/Lei_work/TestNextAA/results}"

# --- non-segmented: FASTA + metadata ----------------------------------------
run_rsv_a() {
  nextflow run main.nf --pathogen rsv-a \
    --fasta    "${RSV_DIR}/RSVA.fasta" \
    --metadata "${RSV_DIR}/RSVA.tsv" \
    --group_by clade \
    --chunk_size 1000 \
    --outdir "${OUT_ROOT}/RSVA"
}

run_rsv_b() {
  nextflow run main.nf --pathogen rsv-b \
    --fasta    "${RSV_DIR}/RSVB.fasta" \
    --metadata "${RSV_DIR}/RSVB.tsv" \
    --group_by clade \
    --chunk_size 1000 \
    --outdir "${OUT_ROOT}/RSVB"
}

run_chikv() {
  # dataset name and pinned version come from the chikv registry entry
  nextflow run main.nf --pathogen chikv \
    --fasta    "${CHIKV_DIR}/sequences.fasta" \
    --metadata "${CHIKV_DIR}/metadata.tsv" \
    --group_by clade \
    --outdir "${OUT_ROOT}/CHIKV"
}

run_sars_cov_2() {
  nextflow run main.nf --pathogen sars-cov-2 \
    --fasta    "${SARS_DIR}/sequences.fasta" \
    --metadata "${SARS_DIR}/metadata.tsv" \
    --outdir "${OUT_ROOT}/COVID"
}

# --- segmented influenza: one GISAID-format input directory per subtype ------
# (<subtype>/*-NT.fasta plus the .xls/.xlsx metadata)
run_flu() {                       # $1 = pathogen key, $2 = input subdirectory
  nextflow run main.nf --pathogen "$1" \
    --input_dir "${FLU_DIR}/$2" \
    --outdir "${OUT_ROOT}/$2"
}

ALL=(rsv-a rsv-b chikv h1n1 h3n2 b-vic b-yam h5nx)

main() {
  local targets=("$@")
  if [ ${#targets[@]} -eq 0 ]; then targets=("${ALL[@]}"); fi
  for pathogen in "${targets[@]}"; do
    echo "=== ${pathogen} ==="
    case "${pathogen}" in
      rsv-a)      run_rsv_a ;;
      rsv-b)      run_rsv_b ;;
      chikv)      run_chikv ;;
      sars-cov-2) run_sars_cov_2 ;;
      h1n1)       run_flu h1n1  H1N1  ;;
      h3n2)       run_flu h3n2  H3N2  ;;
      b-vic)      run_flu b-vic B_VIC ;;
      b-yam)      run_flu b-yam B_YAM ;;
      h5nx)       run_flu h5nx  H5NX  ;;
      *) echo "unknown pathogen: ${pathogen}" >&2; exit 1 ;;
    esac
  done
}

main "$@"
