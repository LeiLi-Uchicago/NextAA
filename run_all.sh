#!/usr/bin/env bash
# Batch launcher for NextAA. With no arguments, run all five influenza subtypes.

set -euo pipefail

repo_dir="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
export NXF_HOME="${NXF_HOME:-$repo_dir/.nxf-home}"

RSV_DIR="${RSV_DIR:-$repo_dir/raw/RSV}"
CHIKV_DIR="${CHIKV_DIR:-$repo_dir/raw/CHIKV}"
SARS_DIR="${SARS_DIR:-$repo_dir/raw/COVID}"
FLU_DIR="${FLU_DIR:-$repo_dir/raw}"
OUT_ROOT="${OUT_ROOT:-$repo_dir/results}"

# --- non-segmented: FASTA + metadata ----------------------------------------
run_rsv_a() {
  nextflow run "$repo_dir/main.nf" --pathogen rsv-a \
    --fasta    "${RSV_DIR}/RSVA.fasta" \
    --metadata "${RSV_DIR}/RSVA.tsv" \
    --group_by clade \
    --chunk_size 1000 \
    --outdir "${OUT_ROOT}/RSVA"
}

run_rsv_b() {
  nextflow run "$repo_dir/main.nf" --pathogen rsv-b \
    --fasta    "${RSV_DIR}/RSVB.fasta" \
    --metadata "${RSV_DIR}/RSVB.tsv" \
    --group_by clade \
    --chunk_size 1000 \
    --outdir "${OUT_ROOT}/RSVB"
}

run_chikv() {
  # dataset name and pinned version come from the chikv registry entry
  nextflow run "$repo_dir/main.nf" --pathogen chikv \
    --fasta    "${CHIKV_DIR}/sequences.fasta" \
    --metadata "${CHIKV_DIR}/metadata.tsv" \
    --group_by clade \
    --outdir "${OUT_ROOT}/CHIKV"
}

run_sars_cov_2() {
  nextflow run "$repo_dir/main.nf" --pathogen sars-cov-2 \
    --fasta    "${SARS_DIR}/sequences.fasta" \
    --metadata "${SARS_DIR}/metadata.tsv" \
    --outdir "${OUT_ROOT}/COVID"
}

# --- segmented influenza: one GISAID-format input directory per subtype ------
# (<subtype>/*-NT.fasta plus the .xls/.xlsx metadata)
run_flu() {                       # $1 = pathogen key, $2 = input subdirectory
  nextflow run "$repo_dir/main.nf" --pathogen "$1" \
    --input_dir "${FLU_DIR}/$2" \
    --outdir "${OUT_ROOT}/$2"
}

DEFAULT_TARGETS=(h1n1 h3n2 b-vic b-yam h5nx)

main() {
  local targets=("$@")
  if [ ${#targets[@]} -eq 0 ]; then targets=("${DEFAULT_TARGETS[@]}"); fi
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
