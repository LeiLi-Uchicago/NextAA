# NextAA Pipeline (Designed for data downloaded from NextStrain)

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

Codons in usage tables are inferred from Nextclade's aligned nucleotide FASTA and Nextclade translation outputs. The aggregation step also writes codon validation CSV reports for `usage_*_by_Year_month.tsv` tables so gapped, unavailable, ambiguous, or mismatched codons can be quantified.

### RSV G duplication normalization

RSV G carries an in-frame tandem duplication (RSV-A `ON1`: 72 nt; RSV-B `BA`: 60 nt). Strains predating the duplication align to the modern Nextclade reference with a ~72/60 nt deletion, but because the two reference copies have diverged and each strain carries its own substitutions, Nextclade places that deletion in a different column per strain — which smears the "deletion" across positions and breaks per-position analysis of G.

During `parse-chunk`, the pipeline detects the duplicated region in the dataset reference (from `DUPLICATION_SPECS` in `virus_config.py`, currently RSV-A/RSV-B G) and canonicalizes the gap: real bases are packed to the ancestral 5′ copy and the deletion is forced onto the 3′ (inserted) copy. Every pre-duplication strain then deletes the **same** columns, so codon/usage tables for G are positionally consistent. This only touches sequences with a duplication-scale deletion in that window; all other sequences and CDSes are unchanged. The window is detected from the reference at run time, so it stays correct across Nextclade dataset/reference updates.

### Terminal incompleteness filtering

Because internal deletions are meaningful (e.g. the in-frame G duplication above), the pipeline does **not** blanket-drop gaps/deletions. Instead, for each sequence × CDS it keeps only the **observed core** — the span between the first and last genuinely-observed residue — and drops any leading/trailing run of gap / `DEL` / `MISSING` / `X` positions. These terminal runs come from incomplete (5′/3′-truncated) sequences, so this removes them from the usage tables while preserving internal deletions. Usage counts are per-position, so the strain count naturally shrinks toward gene ends where fewer sequences have coverage.

Optionally, `--min-cds-coverage <fraction>` (off by default) drops an entire CDS for a strain when Nextclade's `cdsCoverage` for that CDS is below the threshold — useful for excluding barely-covered genes that would otherwise contribute a sliver of low-confidence positions. In Nextflow, set `--min_cds_coverage`.

For long chunk parses, enable progress logging:

```bash
nextclade-usage-pipeline parse-chunk \
  --virus sars-cov-2 \
  --aligned-fasta run_output/nextclade/chunk_000001/aligned.fasta \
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

## Influenza (FLUAA) — `flu/`

The FLUAA influenza pipeline lives under `flu/` (merged with its history preserved).
During this phase of the merge the two pipelines share **no code**: NextAA handles
non-segmented viruses (SARS-CoV-2, RSV-A/B), `flu/` handles segmented influenza
(H1N1, H3N2, B_VIC, B_YAM, H5NX). See `MERGE_PLAN.md`.

Run a flu subtype with **`-C flu/nextflow.config`**:

```bash
nextflow -C flu/nextflow.config run flu/main.nf -profile H1N1
```

The `-C` is required, not cosmetic. Nextflow loads the config in the launch directory
as well as the project one, so launching `flu/main.nf` from the repo root without it
lets NextAA's params override FLUAA's — `outdir` becomes `nf_run` instead of
`results/H1N1`, and `pipeline_cmd` points at a path that does not exist. `-C` loads
only the named config. `tests/test_config_isolation.py` guards against new param
collisions between the two pipelines. The unified `--pathogen` entrypoint in the next
phase removes this footgun.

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
