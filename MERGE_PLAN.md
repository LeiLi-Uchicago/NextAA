# Merging FLUAA into NextAA

Plan for folding the FLUAA influenza pipeline into NextAA as a single Nextflow
pipeline, while keeping each pathogen's behaviour independent.

## Decisions

| Question | Decision |
|---|---|
| Merge depth | **Phased** — merge side-by-side first, converge shared code later under test |
| FLUAA git history | **Preserve** via `git subtree` / `merge --allow-unrelated-histories` |
| Entrypoint | **Unified `--pathogen` registry** |
| Dataframes | **polars core**; pandas/openpyxl/xlrd confined to the GISAID input adapter |

## Why this shape

The two pipelines differ upstream and duplicate each other downstream.

Upstream (genuinely different, stays pathogen-specific):

- Genome layout: NextAA is single-genome/many-CDS; FLUAA is segmented (8 segments,
  one Nextclade dataset per segment).
- Input: Nextstrain FASTA+TSV vs GISAID `Isolate_Name|Isolate_Id|gene` FASTA + Excel.
- Dataset resolution: one dataset per virus vs a gene->dataset map per subtype, plus
  dynamic resolution for H1N1 (pdm09 vs seasonal) and H5 (NA subtype).

Downstream (independently written, same problem — the merge payoff):

| Concern | NextAA | FLUAA |
|---|---|---|
| Trim ragged ends | `parser._observed_core_range` | `generate_counts.observed_span` |
| Canonicalize an indel | `duplication_norm` (reference-detected window) | `standardize_gap_position` (fixed pos 147 + window) |
| Codon inference | `codon_recovery` / `codon_validator` | codon engine inside `generate_counts.py` |
| Insertion support cutoff | `--insertion-support-cutoff` | `--insertion-min-support` |
| Usage tables | `usage_<CDS>_by_<group>.tsv` | `count/<gene>/aa_usage_by_*.csv` |

Critically, **NextAA's `parse-chunk` already consumes exactly what FLUAA's
`RUN_NEXTCLADE` emits** (aligned.fasta + `translations/` + ndjson). That triple is the
contract the shared core is built on.

## Target architecture

Pathogen-specific code lives only in the registry and its hooks. The core contains
**no pathogen conditionals** — that is the isolation rule.

```
Pathogen registry (isolated, per pathogen)
  input adapter       nextstrain_tsv | gisaid_flu_excel
  genome layout       single_genome | segmented(units=[HA,NA,MP,...])
  dataset resolution  name | gene->map | dynamic hook
  pre-align hook      H1N1 lineage classification
  post-align hook     RSV G duplication norm | seasonal HA gap@147
  post-count hook     H1N1 pdm09/seasonal reorg
        |
        v  normalized (metadata, per-unit FASTAs, dataset assignments)
Shared core
  run Nextclade -> parse aligned+translations -> codons -> observed-core trim
  -> indel canonicalization -> insertion handling -> usage aggregation -> validation
        |
        v
Output layer   results/<pathogen>/...   (namespaced, cannot collide)
```

Today's pathogen conditionals to be moved into registry data:
`main.nf`'s `if (params.subtype == 'H1N1')` in FLUAA, and NextAA's `virus_config.py`
virus keys / `DUPLICATION_SPECS`.

## Phases

### Phase 0 — Safety net — **DONE (NextAA side)**

1. **`.gitignore` fixed.** It ignored `/src/covid_pipeline` and `/tests`, so *new*
   source modules and *all* tests were silently untracked while `.pyc` files were
   tracked. Rules removed, `__pycache__/` + `*.pyc` ignored, 22 `.pyc` and the
   `egg-info` dirs untracked, and the test suite committed for the first time.
2. **Golden/characterization tests added.** `tests/test_goldens.py` replays frozen
   Nextclade fixtures through parse + aggregate and compares every table against
   `tests/goldens/`. Verified non-vacuous: disabling the RSV G duplication norm makes
   both pathogens fail; restoring it passes.
   - `tests/build_fixtures.py` — regenerates frozen fixtures (needs nextclade + network)
   - `tests/golden_runner.py` — shared driver, so recorded == checked
   - `tests/regenerate_goldens.py` — rerun when an output change is intended
   - Nextclade is deliberately *not* run in the tests: fixtures are frozen Nextclade
     output, so goldens are deterministic and immune to Nextclade version drift.
3. **Suite green: 26 passed.** The 3 pre-existing failures were fixed, and two were
   real bugs rather than stale tests:
   - `chunking._date_invalid_expr` raised `ComputeError` on numeric `Year`/`Month`
     columns (string sentinel compared against an integer column). Now dtype-agnostic.
   - `aggregate_insertions` counted *rows* rather than distinct strains for
     `supporting_strains`, and emitted a duplicate row per chunk if a strain appeared
     in more than one. Now deduplicated globally.

**Still open:** flu goldens. FLUAA's `tests/H1N1` is a run *output* dir (850 MB CSV),
not an input fixture, and its only small frozen Nextclade fixture is HA-only, so flu
goldens are captured in Phase 1 when FLUAA lands. The harness is pathogen-agnostic —
a flu fixture drops into `tests/fixtures/<pathogen>/` and is picked up automatically.

### Phase 1 — Mechanical merge (shares nothing) — **DONE**

- FLUAA merged via `git subtree add --prefix=flu`, **history preserved** (33 commits;
  per-file history reachable from the FLUAA-side commits, e.g.
  `git log f1cafb7 -- scripts/generate_counts.py`). Blame across the boundary uses the
  old root-relative path, which is normal for a subtree merge.
- FLUAA left **in place at `flu/`**, deliberately not reorganized. Its Nextflow
  references `${projectDir}/scripts/...`, so relocating files is the risky part and is
  deferred to Phase 2, where the goldens now cover both pipelines.
- FLUAA's `tests/test_terminal_gap.py` was untracked in FLUAA (same `/tests` ignore bug
  as NextAA had) and is now committed at `flu/tests/`.
- Combined suite runs both pipelines: `pythonpath = ["src", "flu"]`,
  `testpaths = ["tests", "flu/tests"]`. **38 passed.**
- **Flu goldens added** (`tests/fixtures/flu-h1n1`, 24 KB): a frozen segmented Nextclade
  result dir (`all_HA/`) replayed through FLUAA's `generate_counts.py`. Fixtures now
  declare their pipeline in `fixture.json` (`kind: flu | nextaa`), mirroring the
  pathogen registry Phase 2 introduces.

**Isolation verified, not assumed:** sabotaging FLUAA's `observed_span` fails only the
`flu-h1n1` golden and leaves both RSV goldens green; sabotaging NextAA's
`duplication_norm` fails only the RSV goldens. Regressions are caught *and* attributed
to the right pathogen.

**Isolation bug found and contained:** Nextflow loads the launch-directory config as
well as the project one, so `nextflow run flu/main.nf` from the repo root let NextAA's
params override FLUAA's — `outdir` became `nf_run` instead of `results/H1N1` and
`pipeline_cmd` pointed at a nonexistent `flu/src`. Flu must be run as
`nextflow -C flu/nextflow.config run flu/main.nf -profile H1N1`; `-C` loads only that
config. `tests/test_config_isolation.py` fails if a new param name is declared in both
configs. Phase 2's unified entrypoint removes the footgun structurally.

**Acceptance met:** both pipelines reproduce their goldens from the merged repo.

### Phase 2 — Single entrypoint — **DONE**

- One `main.nf` that only validates and dispatches, plus
  `workflows/non_segmented.nf` and `workflows/segmented.nf` (moved with `git mv`).
- `--pathogen sars-cov-2 | rsv-a | rsv-b | h1n1 | h3n2 | b-vic | b-yam | h5nx`.
- **Pathogen registry** in `nextflow.config` (`params.pathogens`) is the single source
  of truth: datasets, subtype, clade columns, and per-pathogen switches like H1N1's
  pdm09/seasonal split are *data*, not workflow conditionals.
- Outputs namespaced under `results/<pathogen>/`.
- One `nextflow.config`: `flu/nextflow.config` was absorbed, which **removes the
  Phase-1 `-C` footgun structurally** — there is no second config left to shadow.
- Flu re-rooted: `workflows/segmented.nf` resolves `${projectDir}/flu/...` for all 19
  script/asset/PYTHONPATH references, so the implementation stays in `flu/`.
- Old FLUAA profiles kept as back-compat aliases that only select the pathogen.

**Verified at runtime, not just compiled:**
- `-stub-run` exercises the whole flu workflow for all five subtypes.
- H1N1-only artifacts (`h1n1_lineage.csv`, `H1N1pdm09/`, `H1N1seasonal/`) appear for
  `h1n1` and for **no other subtype** — pathogen isolation demonstrated at runtime.
- A real `--pathogen rsv-a` run reproduces the RSV G duplication result exactly
  (25 DEL positions starting at `G:284`).
- Validation is pathogen-scoped: `--pathogen rsv-a` alone reports `requires --fasta`,
  never a flu input.
- Both selection paths work: `--pathogen h1n1` and `-profile H1N1`.

**Gotcha found and fixed:** the registry-resolution block must sit *after* the
`profiles` block in `nextflow.config`. Placed before it, a pathogen selected via
`-profile H1N1` was invisible to the resolver and the run died with "no valid
'pipeline'". A comment in the config keeps it there.

`tests/test_config_isolation.py` was rewritten for the new structure: exactly one
`nextflow.config`, every registry entry declares a valid pipeline class, both classes
stay covered and dispatched, and **the two sub-workflows read disjoint parameter sets**
(only `outdir` is shared).

**Acceptance met:** 41 tests pass; goldens reproduce for all three pathogens.

### Phase 3 — Extract shared core (incremental, test-guarded)

One piece at a time, goldens green after each. Ordered by ascending risk:

1. Observed-core trim (`observed_span` == `_observed_core_range`) — near-identical.
2. Indel canonicalization — generalize `duplication_norm` so a window can be either
   reference-detected (RSV) or fixed-position (HA@147). One implementation, two configs.
3. Insertion handling + support cutoff (unify the two flag names).
4. Usage aggregation + output schema.
5. **Codon engine last** — highest risk. FLUAA's frame-recovery logic
   (`best_orf_codons`, `translated_frame_candidates`) is more elaborate than NextAA's;
   confirm equivalence by reading `generate_counts.py` in full before unifying.

**Acceptance:** each step is its own commit with goldens green; revertable in isolation.

### Phase 4 — Converge

Single env/deps (polars core, pandas at the flu edge), unified docs, chunking extended
to flu if useful, archive FLUAA repo with a pointer to NextAA.

## Isolation guarantees

1. No pathogen conditionals in core code — registry entries and hooks only.
2. Outputs namespaced per pathogen; no shared output paths.
3. Golden tests per pathogen; any cross-pathogen regression fails CI.
4. Phase 3 extractions are individually revertable.

## Risks / open questions

- **Codon engines may not be equivalent.** Needs a full read of `generate_counts.py`
  (974 lines) before step 3.5. If they diverge materially, keep two codon strategies
  selected by registry rather than forcing one.
- **Scale.** FLUAA has no chunking; large flu datasets may need NextAA's chunking.
  Deferred to Phase 4.
- **Execution env.** FLUAA uses per-process conda; NextAA does not. Unify in Phase 2.
- **Output format.** FLUAA CSV `count/<gene>/` vs NextAA TSV `usage_*`. Changing either
  breaks downstream consumers — decide whether to keep both or migrate deliberately.
