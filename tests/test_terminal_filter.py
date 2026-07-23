from __future__ import annotations

from covid_pipeline.constants import STATE_DELETION, STATE_OBSERVED
from covid_pipeline.gff import CDSAnnotation
from covid_pipeline.parser import _build_counts_for_sequence, _observed_core_range


METADATA = {
    "group_1": "A.D.1",
    "group_2": "A",
    "group_3": None,
    "group_4": None,
    "Year": "2024",
    "Month": "01",
}
# F CDS: 5 codons. Aligned nt translates to M K P L A.
ANNOTATION = CDSAnnotation(name="F", strand="+", segments=((1, 15),))
ANNOTATIONS = {"F": ANNOTATION}
ALIGNED_NT = "ATGAAACCCCTGGCA"


def _positions(counts) -> dict[int, tuple[str, str]]:
    result: dict[int, tuple[str, str]] = {}
    for key in counts:
        cds, position, aa, codon, state = key[0], key[1], key[2], key[3], key[4]
        result[int(position.split(":")[1])] = (state, aa)
    return result


def test_observed_core_range_spans_first_to_last_amino_acid() -> None:
    # Leading/trailing gap-or-X and a terminal missing flag are excluded; the internal
    # deletion (pos 4) sits inside the observed core and does not shrink it.
    lo, hi = _observed_core_range(
        "-XMK-LA-",
        rederived=set(),
        frameshifts=set(),
        unknown=set(),
        unsequenced={8},
    )
    assert (lo, hi) == (3, 7)


def test_terminal_gaps_dropped_internal_deletion_kept() -> None:
    # Translation: gap, K, deletion, L, gap  -> only the observed core (2..4) is kept.
    counts, _ = _build_counts_for_sequence(
        aligned_nt=ALIGNED_NT,
        strain="s1",
        metadata=METADATA,
        record={"seqName": "s1", "aaDeletions": ["F:3"]},
        annotations=ANNOTATIONS,
        translations={"F": {"s1": "-K-LA"[:4] + "-"}},  # "-K-L-"
    )
    positions = _positions(counts)
    assert set(positions) == {2, 3, 4}  # terminal positions 1 and 5 dropped
    assert positions[3][0] == STATE_DELETION  # internal deletion retained
    assert positions[2][0] == STATE_OBSERVED and positions[4][0] == STATE_OBSERVED


def test_min_cds_coverage_drops_low_coverage_cds() -> None:
    kwargs = dict(
        aligned_nt=ALIGNED_NT,
        strain="s1",
        metadata=METADATA,
        annotations=ANNOTATIONS,
        translations={"F": {"s1": "MKPLA"}},
    )

    # Below the cutoff: the whole CDS is dropped for this strain.
    counts_low, _ = _build_counts_for_sequence(
        record={"seqName": "s1", "cdsCoverage": {"F": 0.2}},
        min_cds_coverage=0.5,
        **kwargs,
    )
    assert len(counts_low) == 0

    # Above the cutoff: all five positions are emitted.
    counts_high, _ = _build_counts_for_sequence(
        record={"seqName": "s1", "cdsCoverage": {"F": 0.9}},
        min_cds_coverage=0.5,
        **kwargs,
    )
    assert set(_positions(counts_high)) == {1, 2, 3, 4, 5}

    # No cutoff configured: coverage is ignored entirely.
    counts_off, _ = _build_counts_for_sequence(
        record={"seqName": "s1", "cdsCoverage": {"F": 0.01}},
        **kwargs,
    )
    assert set(_positions(counts_off)) == {1, 2, 3, 4, 5}
