# SARS-CoV-2 AA/Codon Usage Pipeline (Nextclade-based)

## Project Overview

I want to build a scalable bioinformatics pipeline to process large-scale SARS-CoV-2 nucleotide sequences (~1M sequences, FASTA format) using Nextclade and compute:

1. Amino acid (AA) usage at each protein position  
2. Codon usage at each protein position  
3. Explicit handling of:
   - substitutions
   - deletions
   - insertions (relative to reference)
   - frameshifts / missing data  

The pipeline must run efficiently on HPC (LSF cluster) and support **incremental updates** (process only new sequences).

---

## Key Constraints and Facts

- Nextclade performs:
  - alignment
  - translation
  - mutation calling
- It outputs:
  - aligned nucleotide FASTA
  - translated peptide FASTA (per CDS)
  - TSV / NDJSON results with mutations  

Important limitation:
- aligned FASTA outputs remove insertions relative to reference  
- insertions must be recovered from result files (TSV/NDJSON)

---

## Expected Outputs

### AA Usage Table

for each cds (e.g., S, N, ORF1a):

Columns:
- position (reference-based + insertion positions)
- aa (A, T, ..., DEL, X, etc.)
- count
- codon (10GAT;5GGT)
- group factor
- Year
- Month

group factors are: Nextstrain_clade and pango_lineage, both available in meta data

also a AA Usage Table grouped by Year and Month

### Optional Intermediate Outputs

- per-sequence parsed mutation table (Parquet)
- per-chunk summaries
- QC summaries

---

## Coordinate System

Reference positions:
S:1, S:2, ..., S:1273

Insertions:
S:214+1, S:214+2, ...

Deletions:
S:69 = DEL

---

## Pipeline Design

### Step 1: Input Handling

- Input: large FASTA file
- Split into chunks (5k–20k sequences per file)
- Maintain a sequence manifest:
  - sequence_name
  - sequence_hash
  - length
  - processed status

---

### Step 2: Nextclade Execution

Example command:

nextclade run \
  --input-dataset <dataset_dir> \
  --output-tsv results.tsv \
  --output-ndjson results.ndjson \
  --output-translations translations/ \
  --output-fasta aligned.fasta \
  input_chunk.fasta

---

### Step 3: Parsing Logic

For each sequence:

- Read peptide FASTA (aligned, no insertions)
- Extract mutations:
  - aaSubstitutions
  - aaDeletions
  - aaInsertions
  - frameShifts
  - unknown ranges

Reconstruct AA representation with insertion-aware coordinates.

---

### Step 4: Codon Reconstruction

- Extract CDS nucleotide sequences
- Map codons to AA positions
- Handle:
  - insertions → pos+1, pos+2
  - deletions → codon = DEL
  - ambiguous bases → codon = NA

---

### Step 5: Aggregation

- Per chunk:
  - AA counts
  - codon counts
- Global merge across chunks

---

## HPC Execution Strategy

- Use LSF job arrays
- One chunk per job

Example:

bsub -J "nextclade[1-N]" -n 4 -R "span[hosts=1]" ...

---

## Incremental Update Design

Primary key:

hash(sequence) + dataset_version + nextclade_version

Workflow:

1. Hash sequences
2. Compare with manifest
3. Process only new sequences
4. Append results
5. Update global counts

---

## Data Storage

- Parquet for intermediate data
- DuckDB / Polars for aggregation
- Avoid large TSV files

---

## Edge Cases

- failed sequences
- frameshifts
- partial genomes
- ambiguous bases
- missing CDS regions

---

## Deliverables (v1)

1. FASTA chunking module  
2. Nextclade runner  
3. Parser (AA + codon reconstruction)  
4. Aggregation module  
5. Incremental update system  

---

## Coding Requirements

- Python
- Polars or Pandas
- Biopython (optional)
- Modular structure:
  - runner.py
  - parser.py
  - aggregator.py
  - manifest.py

---

## Future Extensions

- clade-specific analysis
- time-stratified analysis
- database backend
- visualization
