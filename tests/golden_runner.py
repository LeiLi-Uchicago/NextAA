"""Shared driver for the golden (characterization) tests.

Replays a frozen Nextclade fixture through the downstream parse + aggregate code and
writes the resulting tables into a directory. Both the golden regeneration script and
the golden test use this, so what is recorded and what is checked cannot drift apart.

The Nextclade run itself is *not* exercised here on purpose -- fixtures are frozen
Nextclade output (see build_fixtures.py), which keeps these tests deterministic and
independent of the installed Nextclade version.
"""
from __future__ import annotations

import json
import os
import subprocess
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent
FIXTURES_ROOT = Path(__file__).resolve().parent / "fixtures"
GOLDENS_ROOT = Path(__file__).resolve().parent / "goldens"

# Pinned so goldens do not move when a config default changes.
INSERTION_SUPPORT_CUTOFF = 2
MIN_CDS_COVERAGE = 0.3
GROUP_BY = ("clade",)


def available_pathogens() -> list[str]:
    if not FIXTURES_ROOT.exists():
        return []
    return sorted(p.name for p in FIXTURES_ROOT.iterdir() if (p / "nextclade").is_dir())


def fixture_kind(fixture: Path) -> str:
    """Which pipeline a fixture belongs to.

    Declared explicitly in fixture.json rather than sniffed, mirroring the pathogen
    registry the merge is heading toward. Defaults to the non-segmented (NextAA)
    pipeline for fixtures predating the marker.
    """
    marker = fixture / "fixture.json"
    if marker.exists():
        return json.loads(marker.read_text(encoding="utf-8")).get("kind", "nextaa")
    return "nextaa"


def run_pipeline(pathogen: str, out_dir: Path) -> None:
    """Run the appropriate pipeline for one fixture, writing all tables into out_dir."""
    fixture = FIXTURES_ROOT / pathogen
    if fixture_kind(fixture) == "flu":
        _run_flu(fixture, out_dir)
    else:
        _run_nextaa(pathogen, fixture, out_dir)


def _run_flu(fixture: Path, out_dir: Path) -> None:
    """Drive FLUAA's generate_counts.py over a frozen segmented Nextclade fixture."""
    result_dirs = sorted(p for p in (fixture / "nextclade").iterdir() if p.is_dir())
    command = [
        sys.executable,
        str(REPO_ROOT / "flu" / "scripts" / "generate_counts.py"),
        "--metadata", str(fixture / "metadata.csv"),
        "--nextclade-dirs", *[str(p) for p in result_dirs],
        "--outdir", str(out_dir / "count"),
        "--insertion-min-support", str(INSERTION_SUPPORT_CUTOFF),
        "--clade-columns", "HA_clade",
    ]
    env = {**os.environ, "PYTHONPATH": str(REPO_ROOT / "flu")}
    subprocess.run(command, check=True, capture_output=True, env=env)


def _run_nextaa(pathogen: str, fixture: Path, out_dir: Path) -> None:
    """Run parse + aggregate for one non-segmented fixture."""
    from covid_pipeline.aggregation import aggregate_insertions, aggregate_usage
    from covid_pipeline.parser import parse_chunk_outputs

    work = out_dir / "_work"
    parsed = work / "parsed"
    parsed.mkdir(parents=True, exist_ok=True)

    parse_chunk_outputs(
        aligned_fasta_path=fixture / "nextclade" / "aligned.fasta",
        ndjson_path=fixture / "nextclade" / "results.ndjson",
        translations_dir=fixture / "nextclade" / "translations",
        metadata_path=fixture / "metadata.tsv",
        dataset_path=fixture / "dataset",
        output_parquet_path=parsed / "chunk_000001.parquet",
        output_insertions_path=parsed / "chunk_000001.insertions.tsv",
        virus=pathogen,
        chunk_id="chunk_000001",
        min_cds_coverage=MIN_CDS_COVERAGE,
    )

    aggregate_usage(
        parsed_root=parsed,
        output_path=out_dir / "tables",
        validation_report_path=out_dir / "codon_validation_report.csv",
        validation_summary_path=out_dir / "codon_validation_report_summary.csv",
        virus=pathogen,
        metadata_path=fixture / "metadata.tsv",
        insertion_support_cutoff=INSERTION_SUPPORT_CUTOFF,
        group_by=GROUP_BY,
    )
    aggregate_insertions(
        parsed_root=parsed,
        output_path=out_dir / "sequences_with_insertions.tsv",
        insertion_support_cutoff=INSERTION_SUPPORT_CUTOFF,
    )


def collect_outputs(root: Path) -> dict[str, list[str]]:
    """Map relative path -> sorted lines, for every generated table under root.

    Lines are sorted so the comparison is insensitive to incidental row ordering while
    still catching any change in content.
    """
    outputs: dict[str, list[str]] = {}
    for path in sorted(root.rglob("*")):
        if not path.is_file() or "_work" in path.parts:
            continue
        if path.suffix not in {".tsv", ".csv"}:
            continue
        rel = path.relative_to(root).as_posix()
        outputs[rel] = sorted(path.read_text(encoding="utf-8").splitlines())
    return outputs
