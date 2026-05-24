# NextAA Pipeline (Designed for data downloaded from NextStrain)

Python pipeline for chunking large FASTA inputs, running Nextclade, parsing chunk outputs, and aggregating amino-acid and codon usage summaries for SARS-CoV-2, RSV-A, and RSV-B.


## Nextflow

The repository includes a Nextflow workflow that automates dataset download, chunk preparation, per-chunk Nextclade runs, parsing, and final aggregation.

By default, the workflow runs the pipeline directly from source with `PYTHONPATH=${projectDir}/src python -m covid_pipeline.cli`; the Python runner still invokes the configured `nextclade3` binary for Nextclade itself.

Local run with SARS-CoV-2 defaults:

```bash
NXF_HOME=.nxf-home nextflow run main.nf \
  --virus sars-cov-2 \
  --fasta test_data/sequences.fasta \
  --metadata test_data/metadata.tsv \
  --outdir nf_run
```

Local run with RSV-B defaults:

```bash
NXF_HOME=.nxf-home nextflow run main.nf \
  --virus rsv-b \
  --fasta test_data/sequences.fasta \
  --metadata test_data/metadata.tsv \
  --insertion_support_cutoff 10 \
  --outdir nf_run
```

Local run with a custom Nextclade-supported species (Chikungunya):

```bash
NXF_HOME=.nxf-home nextflow run main.nf \
  --virus chikv \
  --dataset_name community/v-gen-lab/chikV/genotypes \
  --dataset_version 2026-04-14 \
  --fasta Chikv_data/sequences.fasta \
  --metadata Chikv_data/metadata.tsv \
  --group_by clade \
  --outdir nf_chikv
```

Use an existing nextclade reference dataset instead of downloading:

```bash
NXF_HOME=.nxf-home nextflow run main.nf \
  --virus rsv-a \
  --fasta test_data/sequences.fasta \
  --metadata test_data/metadata.tsv \
  --dataset_path run_output/dataset \
  --outdir nf_run
```


Main outputs:

- `nf_run/dataset/`
- `nf_run/manifest.parquet`
- `nf_run/run_config.json`
- `nf_run/chunks/`
- `nf_run/nextclade/`
- `nf_run/parsed/`
- `nf_run/usage_*_by_*.tsv`
- `nf_run/sequences_with_insertions.tsv`
- `nf_run/codon_validation_report.csv`
- `nf_run/codon_validation_report_summary.csv`
