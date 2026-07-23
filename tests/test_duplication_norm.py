from __future__ import annotations

from covid_pipeline.duplication_norm import (
    canonicalize_sequence,
    detect_windows,
)
from covid_pipeline.gff import CDSAnnotation
from covid_pipeline.virus_config import DuplicationSpec, duplication_specs


# A CDS carrying a 12 nt tandem duplication. copy1 and copy2 differ by a single base
# (ref positions 13-24 vs 25-36), mirroring the diverged RSV G duplication copies.
# The flanks are non-repetitive so the duplication is the unambiguous top repeat.
PREFIX = "ATGCAGTTAACG"         # ref positions 1-12
COPY1 = "GGATCCTACAGA"          # ref positions 13-24
COPY2 = "GGATCCTAAAGA"          # ref positions 25-36 (1 mismatch vs COPY1)
SUFFIX = "TTGACCAATTGC"         # ref positions 37-48
REFERENCE = PREFIX + COPY1 + COPY2 + SUFFIX
G_ANNOTATION = CDSAnnotation(name="G", strand=".", segments=((1, len(REFERENCE)),))
SPECS = (DuplicationSpec(cds="G", unit=12),)


def test_rsv_specs_are_registered() -> None:
    assert duplication_specs("rsv-a") == (DuplicationSpec(cds="G", unit=72),)
    assert duplication_specs("rsv-b") == (DuplicationSpec(cds="G", unit=60),)
    assert duplication_specs("sars-cov-2") == ()


def test_detect_windows_locates_tandem_repeat() -> None:
    windows = detect_windows(REFERENCE, {"G": G_ANNOTATION}, SPECS)
    assert len(windows) == 1
    window = windows[0]
    assert window.cds == "G"
    assert window.unit == 12
    # Window spans both copies: ref positions 13-36.
    assert (window.ref_start, window.ref_end) == (13, 36)


def test_canonicalize_forces_gap_onto_3prime_copy() -> None:
    windows = detect_windows(REFERENCE, {"G": G_ANNOTATION}, SPECS)

    # A pre-duplication strain keeps one copy but Nextclade placed the 12 nt deletion
    # over the 5' copy (positions 13-24).
    aligned_5prime = PREFIX + "-" * 12 + COPY2 + SUFFIX
    # A second strain with the same biology but the gap placed over the 3' copy.
    aligned_3prime = PREFIX + COPY1 + "-" * 12 + SUFFIX

    norm_a, changed_a = canonicalize_sequence(aligned_5prime, windows)
    norm_b, changed_b = canonicalize_sequence(aligned_3prime, windows)

    # The contract is column-convergence: the deletion lands in the same columns for
    # both strains (real bases packed to the 5' copy, gap on the 3' copy). The exact
    # retained base at a copy-divergent site still reflects which copy Nextclade kept.
    gaps_a = [i for i, c in enumerate(norm_a) if c == "-"]
    gaps_b = [i for i, c in enumerate(norm_b) if c == "-"]
    assert gaps_a == gaps_b == list(range(24, 36))
    # Real bases are packed into the 5' copy columns; the 3' copy columns are the gap.
    assert changed_a and "-" not in norm_a[12:24] and norm_a[24:36] == "-" * 12
    # The 3'-placed strain was already canonical, so it is left untouched.
    assert not changed_b
    # Everything outside the window is preserved.
    assert norm_a[:12] == PREFIX and norm_a[36:] == SUFFIX


def test_small_indels_in_window_are_left_alone() -> None:
    windows = detect_windows(REFERENCE, {"G": G_ANNOTATION}, SPECS)
    # A 3 nt gap is below the duplication-scale threshold (unit // 2 = 6) and must not
    # be repacked as if it were the missing duplication.
    aligned = PREFIX + COPY1[:9] + "---" + COPY2 + SUFFIX
    normalized, changed = canonicalize_sequence(aligned, windows)
    assert not changed
    assert normalized == aligned


def test_reverse_strand_and_multisegment_cds_are_skipped() -> None:
    reverse = CDSAnnotation(name="G", strand="-", segments=((1, len(REFERENCE)),))
    multi = CDSAnnotation(name="G", strand=".", segments=((1, 12), (13, len(REFERENCE))))
    assert detect_windows(REFERENCE, {"G": reverse}, SPECS) == []
    assert detect_windows(REFERENCE, {"G": multi}, SPECS) == []
