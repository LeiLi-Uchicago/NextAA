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

### Phase 1 — Mechanical merge (shares nothing)

- `git subtree add --prefix=flu https://github.com/LeiLi-Uchicago/FLUAA.git main`
  (or add FLUAA as a remote and `merge --allow-unrelated-histories`), preserving history.
- Land FLUAA as `src/flu_pipeline/`, `workflows/flu/`, `refs/`, `envs/`, `assets/`.
- Both pipelines still runnable exactly as before, zero shared code.

**Acceptance:** both pipelines reproduce their Phase-0 goldens from the merged repo.

### Phase 2 — Single entrypoint

- `main.nf` dispatches on the registry to a `segmented` or `non_segmented` sub-workflow.
- `--pathogen rsv-a | sars-cov-2 | h1n1 | h3n2 | b-vic | b-yam | h5nx`.
- Namespace all outputs under `results/<pathogen>/`.
- Merge `nextflow.config` params; keep flu profiles as thin aliases for back-compat.

**Acceptance:** goldens still reproduce, now via the unified entrypoint.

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
