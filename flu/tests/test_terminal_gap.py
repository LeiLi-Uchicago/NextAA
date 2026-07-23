"""Tests for terminal-gap trimming in generate_counts.

Leading/trailing gaps and ambiguous 'X' in an aligned peptide come from
incomplete sequence coverage and are dropped, while gaps and 'X' *between* real
residues are kept (internal deletions as DEL, internal X as ambiguous).
"""

from __future__ import annotations

from scripts.generate_counts import aggregate_translation, observed_span


def positions_from_counts(aa_sequence: str) -> dict[int, tuple[str, str, str]]:
    """Run aggregate_translation on one peptide and return {position: (aa, codon, status)}."""
    seq_name = "Strain|EPI_ISL_1|HA"
    records = [(seq_name, aa_sequence)]
    # Give every position a placeholder codon so mapping never short-circuits.
    codon_lookup = {seq_name: [("NA", "unmapped")] * len(aa_sequence)}
    counts = aggregate_translation("HA", records, codon_lookup, {}, [])
    result: dict[int, tuple[str, str, str]] = {}
    for key in counts:
        _protein, position, amino_acid, codon, codon_status, _source, _year, _month, group_column, _group_value = key
        if group_column == "":
            result[int(position)] = (amino_acid, codon, codon_status)
    return result


def test_observed_span_basic() -> None:
    assert observed_span("--MK-D--") == (2, 5)


def test_observed_span_all_gaps() -> None:
    assert observed_span("----") == (0, -1)


def test_observed_span_excludes_terminal_ambiguous() -> None:
    # Leading/trailing X does NOT count as coverage: the span is bounded by the
    # first/last real residue, so terminal X is trimmed with the gaps.
    assert observed_span("X-M-X") == (2, 2)


def test_internal_ambiguous_is_kept() -> None:
    # An X between two real residues is inside the span and stays as ambiguous.
    positions = positions_from_counts("MXK")
    assert positions[2][0] == "X"


def test_leading_and_trailing_gaps_are_dropped() -> None:
    positions = positions_from_counts("--MK-D--")
    # Leading gaps (1, 2) and trailing gaps (7, 8) are ignored entirely.
    for pos in (1, 2, 7, 8):
        assert pos not in positions, pos


def test_internal_gap_stays_a_deletion() -> None:
    positions = positions_from_counts("--MK-D--")
    # Position 5 sits between K and D, so it is a real in-frame deletion.
    assert positions[5] == ("-", "DEL", "deletion")


def test_terminal_ambiguous_run_is_dropped() -> None:
    # Leading X/gap and trailing gap/X are all outside the real-residue span.
    positions = positions_from_counts("X-MK-D-X")
    for pos in (1, 2, 7, 8):
        assert pos not in positions, pos
    # The gap between K and D is still an internal deletion.
    assert positions[5] == ("-", "DEL", "deletion")


def test_all_gap_record_produces_no_observations() -> None:
    positions = positions_from_counts("----")
    assert positions == {}


def test_ha_padding_tail_is_dropped() -> None:
    # A joined HA record missing its HA2 component is padded with a trailing
    # run of gaps; those fall outside the observed span and are ignored.
    positions = positions_from_counts("MK" + "----")
    assert positions[1][0] == "M"
    for pos in (3, 4, 5, 6):
        assert pos not in positions, pos
