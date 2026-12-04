<img width="2816" height="1536" alt="nextaa" src="https://github.com/user-attachments/assets/b405deed-1746-45af-8f35-31eed2a04d08" />

# NextAA

NextAA runs [Nextclade](https://clades.nextstrain.org/) on large sets of viral
sequences and produces per-position amino-acid and codon **usage tables** for
downstream analysis.

One command handles every pathogen:

- **Non-segmented viruses** — SARS-CoV-2, RSV-A, RSV-B, Chikungunya
- **Influenza** (segmented) — H1N1, H3N2, B/Victoria, B/Yamagata, H5Nx

## Installation

Install [Nextflow](https://www.nextflow.io/) separately and make sure it is on your
`PATH`. From the repository root, create and activate the Conda environment for
both workflows:

```bash
conda env create -f environment.yml
conda activate nextaa
nextflow -version
nextclade3 --version
```

The activated environment provides Python, the runtime libraries, and Nextclade
v3. For influenza runs that use Nextflow-managed Conda environments, add
`-with-conda`. The influenza processes use the same root `environment.yml` by
default.

To install the Python CLI and run the full test suite from the repository root:

```bash
python -m pip install -e '.[dev]'
python -m pytest
```

## Quick start

Pick a pathogen with `--pathogen` and point it at your input.

**Non-segmented** — a nucleotide FASTA plus a metadata table:

```bash
nextflow run main.nf --pathogen rsv-a \
  --fasta   sequences.fasta \
  --metadata metadata.tsv \
  --group_by clade
```

**Influenza** — one folder of GISAID downloads:

```bash
nextflow run main.nf --pathogen h1n1 --input_dir /path/to/H1N1
```

Results are written to `results/<pathogen>/`. Add `--outdir <dir>` to change that.

## Pathogens and inputs

| `--pathogen` | Type | You provide |
|---|---|---|
| `sars-cov-2`, `rsv-a`, `rsv-b`, `chikv` | non-segmented | `--fasta` + `--metadata` |
| `h1n1`, `h3n2`, `b-vic`, `b-yam`, `h5nx` | influenza | `--input_dir` |

**Non-segmented inputs**

- `--fasta`: nucleotide FASTA. Each sequence name must be unique and must match an
  identifier in the metadata.
- `--metadata`: a **tab-separated** file with an identifier column (`accession` or
  `strain`), a `date` column, and any grouping columns you want to summarise by
  (e.g. `clade`). Partial or unknown dates are kept, not dropped.
- `--group_by clade` (optional): also break the tables down by this column. Pass a
  comma-separated list for several (e.g. `--group_by clade,Country`).

**Influenza inputs**

`--input_dir` is a GISAID download folder containing the nucleotide FASTA files
(headers `Isolate_Name|Isolate_Id|gene`) and the `.xls`/`.xlsx` metadata. Datasets,
clade columns and subtype handling are built in — you only supply the folder.

## Running a batch

`run_all.sh` runs all five influenza subtypes by default. Pass pathogen keys to
select a different batch.

```bash
./run_all.sh                 # H1N1, H3N2, B/Victoria, B/Yamagata, H5Nx
./run_all.sh rsv-a h1n1       # RSV-A and H1N1
```

The script defaults to `raw/` for inputs and `results/` for outputs, relative to
the repository. Use environment variables to choose other directories.

| Variable | Default |
|---|---|
| `FLU_DIR` | `raw/` (one subdirectory per subtype) |
| `RSV_DIR` | `raw/RSV/` |
| `CHIKV_DIR` | `raw/CHIKV/` |
| `SARS_DIR` | `raw/COVID/` |
| `OUT_ROOT` | `results/` |

```bash
RSV_DIR=/data/rsv OUT_ROOT=/data/results ./run_all.sh rsv-a rsv-b
```

## Outputs

Everything for a run lands under `results/<pathogen>/`.

**Non-segmented**

- `output_tables/usage_<gene>_by_<group>.tsv` — the usage tables (also split by
  `Year`/`Month`)
- `sequences_with_insertions.tsv` — detected insertions
- `codon_validation_report.csv` (+ summary) — quality report for the codon calls

**Influenza**

- `count/<protein>/aa_usage_by_*.csv` — the usage tables
- `count/insertions/*.csv` — insertions
- `metadata_merged_annotated.csv` — metadata with clade calls added
- `codon_validation_report*.csv`

## Handling duplicate sequences

If a FASTA repeats a sequence name the run stops and tells you whether the copies
are identical (safe to merge) or actually different (a real conflict), for example:

```
RSVA.fasta contains repeated sequence names: 25669 records, 12835 unique.
  12833 name(s) repeat with identical sequence (safe to collapse)
  1 name(s) carry DIFFERENT sequences (needs a decision): PP_001JBJG
```

Choose how to resolve it with `--on_duplicate`:

| Value | What it does |
|---|---|
| `error` (default) | stop and report |
| `best_sequence` | keep the longest, least ambiguous copy of each name |
| `first` | keep the first copy of each name |

When copies are merged, `fasta_duplicates.tsv` records exactly what was kept.

## Useful options

| Option | Purpose |
|---|---|
| `--outdir <dir>` | change where results go |
| `--group_by <cols>` | summarise usage by one or more metadata columns |
| `--dataset_path <dir>` | use a Nextclade dataset you already downloaded |
| `--on_duplicate <policy>` | see above |
| `-profile lsf` | run on an LSF cluster |

## Adding another virus

Pathogens are defined in one place — the `pathogens` registry in
`nextflow.config`. Copy an existing entry, give it a name, dataset and grouping
columns, and it becomes available as `--pathogen <name>`. No other files change.

For a one-off virus you don't want to add permanently, reuse a non-segmented entry
and override the dataset on the command line:

```bash
nextflow run main.nf --pathogen sars-cov-2 \
  --virus my-virus --dataset_name community/example/dataset \
  --fasta seqs.fasta --metadata meta.tsv --outdir results/my-virus
```

## More detail

- The influenza pipeline lives under `flu/` (merged from FLUAA).
- The [FLUAA merge plan](docs/MERGE_PLAN.md) records how the two pipelines were
  integrated.
- A lower-level Python CLI (`prepare-inputs`, `run-nextclade`, `parse-chunk`,
  `aggregate`) exists for running individual steps by hand; the Nextflow entrypoint
  above wraps all of it.
