"""Shared driver for the golden (characterization) tests.

Replays a frozen Nextclade fixture through the downstream parse + aggregate code and
writes the resulting tables into a directory. Both the golden regeneration script and
the golden test use this, so what is recorded and what is checked cannot drift apart.

The Nextclade run itself is *not* exercised here on purpose -- fixtures are frozen
Nextclade output (see build_fixtures.py), which keeps these tests deterministic and
independent of the installed Nextclade version.
"""
from __future__ import annotations

from pathlib import Path

from covid_pipeline.aggregation import aggregate_insertions, aggregate_usage
from covid_pipeline.parser import parse_chunk_outputs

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


def run_pipeline(pathogen: str, out_dir: Path) -> None:
    """Run parse + aggregate for one fixture, writing all tables into out_dir."""
    fixture = FIXTURES_ROOT / pathogen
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
