# Nextclade Usage Pipeline

Python pipeline for chunking large FASTA inputs, running Nextclade, parsing chunk outputs, and aggregating amino-acid and codon usage summaries for SARS-CoV-2, RSV-A, and RSV-B.

## CLI

Install locally:

```bash
python3 -m pip install -e .
```

Prepare and run a SARS-CoV-2 dataset with defaults:

```bash
nextclade-usage-pipeline prepare-inputs \
  --virus sars-cov-2 \
  --fasta test_data/sequences.fasta \
  --metadata test_data/metadata.tsv \
  --output-root run_output
```

Prepare and run an RSV-A dataset with RSV defaults:

```bash
nextclade-usage-pipeline download-dataset \
  --virus rsv-a \
  --output-dir run_output/dataset

nextclade-usage-pipeline prepare-inputs \
  --virus rsv-a \
  --fasta test_data/sequences.fasta \
  --metadata test_data/metadata.tsv \
  --group-by subclade \
  --output-root run_output
```

Prepare and run a custom Nextclade-supported species with explicit dataset settings:

```bash
nextclade-usage-pipeline download-dataset \
  --virus avian-flu \
  --dataset-name community/avian-flu/example \
  --output-dir run_output/dataset

nextclade-usage-pipeline prepare-inputs \
  --virus avian-flu \
  --dataset-name community/avian-flu/example \
  --dataset-version 2026-05-05 \
  --fasta test_data/sequences.fasta \
  --metadata test_data/metadata.tsv \
  --group-by clade \
  --output-root run_output
```

Then run `nextclade-usage-pipeline run-nextclade` and `nextclade-usage-pipeline parse-chunk` for each chunk, followed by:

```bash
nextclade-usage-pipeline aggregate \
  --virus rsv-a \
  --parsed-root run_output/parsed \
  --run-config-path run_output/run_config.json \
  --group-by subclade \
  --output run_output/final_tables
```

Outputs are written per CDS and per grouping that exists in the metadata for the selected virus. Example outputs:

- `run_output/final_tables/usage_S_by_Nextstrain_clade.tsv`
- `run_output/final_tables/usage_G_by_subclade.tsv`
- `run_output/final_tables/usage_F_by_Year_month.tsv`
- `run_output/final_tables/sequences_with_insertions.tsv`
- `run_output/codon_validation_report.csv`
- `run_output/codon_validation_report_summary.csv`

Grouping-specific TSVs now also include `Year` and `Month`, so you can filter clade/genotype outputs by time later without rebuilding the tables.

Low-support insertions are filtered from the usage tables by default using `--insertion-support-cutoff 10`. This does not change the raw `sequences_with_insertions.tsv` output, which still contains all detected insertions.

`sequences_with_insertions.tsv` includes `supporting_strains` and `in_usage_tables` columns so you can see whether each insertion passed the usage-table cutoff.

Codons in usage tables are recovered from each strain's original nucleotide sequence and Nextclade translation, not from aligned FASTA coordinates. The aggregation step also writes codon validation CSV reports for `usage_*_by_Year_month.tsv` tables.

For long chunk parses, enable progress logging:

```bash
nextclade-usage-pipeline parse-chunk \
  --virus sars-cov-2 \
  --aligned-fasta run_output/nextclade/chunk_000001/aligned.fasta \
  --raw-fasta run_output/chunks/chunk_000001.fasta \
  --ndjson run_output/nextclade/chunk_000001/results.ndjson \
  --translations-dir run_output/nextclade/chunk_000001/translations \
  --metadata test_data/metadata.tsv \
  --dataset-path run_output/dataset \
  --run-config-path run_output/run_config.json \
  --output-parquet run_output/parsed/chunk_000001.parquet \
  --chunk-id chunk_000001 \
  --verbose \
  --progress-every 50
```

`prepare-inputs` writes `run_config.json`, which records the resolved grouping columns for the run. `parse-chunk` and `aggregate` should use that file when available.
You can override the default grouping columns with `--group-by col1,col2`.

## Nextflow

The repository also includes a Nextflow workflow that automates dataset download, chunk preparation, per-chunk Nextclade runs, parsing, and final aggregation.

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

Local run with a custom Nextclade-supported species:

```bash
NXF_HOME=.nxf-home nextflow run main.nf \
  --virus avian-flu \
  --dataset_name community/avian-flu/example \
  --dataset_version 2026-05-05 \
  --fasta test_data/sequences.fasta \
  --metadata test_data/metadata.tsv \
  --group_by clade \
  --outdir nf_run
```

Use an existing dataset instead of downloading:

```bash
NXF_HOME=.nxf-home nextflow run main.nf \
  --virus rsv-a \
  --fasta test_data/sequences.fasta \
  --metadata test_data/metadata.tsv \
  --dataset_path run_output/dataset \
  --outdir nf_run
```

LSF profile:

```bash
NXF_HOME=.nxf-home nextflow run main.nf -profile lsf \
  --virus sars-cov-2 \
  --fasta /path/to/sequences.fasta \
  --metadata /path/to/metadata.tsv \
  --outdir /path/to/output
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
