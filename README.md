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

### Duplicate sequence names

A FASTA that repeats a sequence name is rejected by default, because a duplicated
name makes per-strain counts ambiguous. The error separates the two cases it finds,
since they need different responses:

```
RSVA.fasta contains repeated sequence names: 25669 records, 12835 unique.
  12833 name(s) repeat with identical sequence (safe to collapse): PP_0015Q0Z, ...
  1 name(s) carry DIFFERENT sequences (needs a decision): PP_001JBJG
    PP_001JBJG: lengths [1247, 966]
```

Resolve it with `--on-duplicate` (Nextflow: `--on_duplicate`):

| Policy | Behaviour |
|---|---|
| `error` (default) | report and stop |
| `best_sequence` | keep the longest ungapped record, tie-broken by fewest ambiguities |
| `first` | keep the first occurrence |

`best_sequence` matches the influenza pipeline's `dedupe_mode`, so both sides of the
repository resolve duplicates identically. Whenever duplicates are collapsed, a
`fasta_duplicates.tsv` report lists every affected name, its record lengths and which
occurrence was kept, so the choice is never silent. `scripts/dedupe_fasta.py` applies
the same logic standalone if you would rather clean the input first.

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

## Nextflow — unified entrypoint

One pipeline, one entrypoint, one registry. `--pathogen` selects everything:

```bash
# Non-segmented (SARS-CoV-2, RSV-A/B): FASTA + metadata
nextflow run main.nf --pathogen rsv-a \
  --fasta seqs.fasta --metadata meta.tsv --group_by clade

# Segmented (influenza): a GISAID-format input directory
nextflow run main.nf --pathogen h1n1 --input_dir /path/to/H1N1
```

| Pathogen | Pipeline | Required input |
|---|---|---|
| `sars-cov-2`, `rsv-a`, `rsv-b`, `chikv` | non-segmented | `--fasta`, `--metadata` |
| `h1n1`, `h3n2`, `b-vic`, `b-yam`, `h5nx` | segmented (influenza) | `--input_dir` |

Influenza `--input_dir` is a GISAID download directory holding `*-NT.fasta` (headers
`Isolate_Name|Isolate_Id|gene`) and the `.xls`/`.xlsx` metadata.

Outputs are namespaced per pathogen under `results/<pathogen>/`, so runs can never
collide. Override with `--outdir`.

### How pathogens stay independent

`main.nf` only validates input and dispatches to one of two sub-workflows
(`workflows/non_segmented.nf`, `workflows/segmented.nf`). Everything pathogen-specific
is **data** in the `pathogens` registry in `nextflow.config` — datasets, subtype, clade
columns, and per-pathogen switches such as H1N1's pdm09/seasonal lineage split. There
are no pathogen conditionals in the workflows, and the two sub-workflows read disjoint
parameter sets. `tests/test_config_isolation.py` enforces both properties, and the
golden tests (`tests/test_goldens.py`) fail if any pathogen's output changes.

To add a pathogen, add a registry entry. To change what a pathogen is, edit its entry.

The influenza implementation (scripts, references, conda envs) lives under `flu/`,
merged from FLUAA with its history preserved. See `MERGE_PLAN.md`.

Back-compat: the old FLUAA profiles still work and simply select the pathogen —
`nextflow run main.nf -profile H1N1 --input_dir ...`.

### Other options

Use an existing Nextclade dataset instead of downloading:

```bash
nextflow run main.nf --pathogen rsv-a \
  --fasta seqs.fasta --metadata meta.tsv --dataset_path run_output/dataset
```

Run every species at once with `./run_all.sh` (or `./run_all.sh rsv-a h1n1` for a
subset); it documents the input layout each pathogen expects.

Precedence is **params default < registry entry < CLI flag**, so a one-off override
works without editing the registry:

```bash
nextflow run main.nf --pathogen chikv --dataset_version 2026-05-01 \
  --fasta Chikv_data/sequences.fasta --metadata Chikv_data/metadata.tsv
```

LSF: add `-profile lsf`.

Main outputs (non-segmented), under `results/<pathogen>/`:

- `output_tables/usage_*_by_*.tsv`
- `sequences_with_insertions.tsv`
- `codon_validation_report.csv`, `codon_validation_report_summary.csv`
- `manifest.parquet`, `run_config.json`, `nextclade/`, `parsed/`

Main outputs (influenza), under `results/<pathogen>/`:

- `count/<protein>/aa_usage_by_*.csv`
- `count/insertions/*.csv`
- `metadata_merged_annotated.csv`, `codon_validation_report*.csv`
