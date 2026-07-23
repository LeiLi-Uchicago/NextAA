from __future__ import annotations

from pathlib import Path

import pytest

from covid_pipeline.chunking import (
    ambiguous_fraction,
    scan_fasta_strains,
    sequence_score,
    ungapped_len,
)


def write_fasta(path: Path, records: list[tuple[str, str]]) -> Path:
    path.write_text("".join(f">{n}\n{s}\n" for n, s in records), encoding="utf-8")
    return path


def test_clean_fasta_reports_no_duplicates(tmp_path: Path) -> None:
    fasta = write_fasta(tmp_path / "clean.fasta", [("a", "ACGT"), ("b", "TTTT")])
    scan = scan_fasta_strains(fasta)
    assert scan.strains == ["a", "b"]
    assert scan.total == 2
    assert scan.duplicate_count == 0
    assert scan.keep_index == {}


def test_identical_duplicates_are_distinguished_from_conflicting(tmp_path: Path) -> None:
    fasta = write_fasta(
        tmp_path / "dups.fasta",
        [("same", "ACGT"), ("same", "ACGT"), ("diff", "ACGT"), ("diff", "ACGTACGT")],
    )
    scan = scan_fasta_strains(fasta, on_duplicate="best_sequence")
    assert list(scan.identical_duplicates) == ["same"]
    assert list(scan.conflicting_duplicates) == ["diff"]
    assert scan.total == 4
    # Each name appears once in the retained order.
    assert scan.strains == ["same", "diff"]


def test_error_policy_message_separates_the_two_kinds(tmp_path: Path) -> None:
    fasta = write_fasta(
        tmp_path / "dups.fasta",
        [("same", "ACGT"), ("same", "ACGT"), ("diff", "ACGT"), ("diff", "ACGTACGT")],
    )
    with pytest.raises(ValueError) as excinfo:
        scan_fasta_strains(fasta)
    message = str(excinfo.value)
    assert "4 records, 2 unique" in message
    assert "identical sequence (safe to collapse)" in message
    assert "DIFFERENT sequences (needs a decision)" in message
    # The remedy is stated, not just the problem.
    assert "--on-duplicate best_sequence" in message


def test_best_sequence_keeps_longest_then_least_ambiguous(tmp_path: Path) -> None:
    # occurrence 1 is short, 2 is long but ambiguous, 3 is long and clean
    fasta = write_fasta(
        tmp_path / "best.fasta",
        [("s", "ACGT"), ("s", "ACGTNNNN"), ("s", "ACGTACGT")],
    )
    scan = scan_fasta_strains(fasta, on_duplicate="best_sequence")
    assert scan.keep_index["s"] == 2


def test_first_policy_keeps_the_first_occurrence(tmp_path: Path) -> None:
    fasta = write_fasta(
        tmp_path / "first.fasta", [("s", "ACGT"), ("s", "ACGTACGTACGT")]
    )
    scan = scan_fasta_strains(fasta, on_duplicate="first")
    assert scan.keep_index["s"] == 0


def test_unknown_policy_is_rejected(tmp_path: Path) -> None:
    fasta = write_fasta(tmp_path / "x.fasta", [("a", "ACGT")])
    with pytest.raises(ValueError, match="Unknown duplicate policy"):
        scan_fasta_strains(fasta, on_duplicate="whatever")


def test_scoring_helpers_match_the_influenza_rule() -> None:
    assert ungapped_len("AC-GT.") == 4
    assert ambiguous_fraction("ACGT") == 0.0
    assert ambiguous_fraction("ACGN") == 0.25
    # Longer wins; at equal length, fewer ambiguities wins.
    assert sequence_score("ACGTACGT") > sequence_score("ACGT")
    assert sequence_score("ACGTACGT") > sequence_score("ACGTNNNN")


def test_gap_only_sequence_is_fully_ambiguous() -> None:
    assert ambiguous_fraction("----") == 1.0
    assert ungapped_len("----") == 0
