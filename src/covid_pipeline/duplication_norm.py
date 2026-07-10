"""Canonicalise floating deletion gaps inside known tandem duplications.

RSV G carries an in-frame tandem duplication (RSV-A ``ON1``: 72 nt, from ~2010;
RSV-B ``BA``: 60 nt, from ~1999). Nextclade aligns every sequence independently to
a modern reference that *contains* the duplication, so a pre-duplication strain is
represented with a ~72/60 nt deletion. Because the two reference copies have
diverged and each strain carries its own substitutions, the deletion can be placed
at several near-equal-scoring columns inside the repeat, and Nextclade picks a
different column per strain. That makes per-position (codon/amino-acid) analysis of
G inconsistent across strains.

This module detects the duplicated region in the dataset reference and rewrites the
aligned nucleotide sequence so the deletion always occupies the same columns: real
bases are packed to the 5' (ancestral) copy and the gap is forced onto the 3'
(inserted) copy. The window is detected from the reference rather than hard-coded so
it survives Nextclade dataset/reference updates.
"""

from __future__ import annotations

from dataclasses import dataclass

from .gff import CDSAnnotation
from .virus_config import DuplicationSpec

# Only canonicalise deletions that are duplication-scale. Smaller gaps in the window
# are treated as genuine local indels and left untouched.
MIN_GAP_FRACTION = 0.5
# Minimum copy-vs-copy identity required to accept a detected tandem repeat.
MIN_REPEAT_IDENTITY = 0.7


@dataclass(frozen=True)
class DuplicationWindow:
    """Concrete duplication region resolved against a specific reference.

    ``ref_start``/``ref_end`` are 1-based inclusive reference (genome) coordinates
    spanning both copies (``2 * unit`` nt). ``aa_lo``/``aa_hi`` are the 1-based codon
    indices within the CDS whose codons overlap the window.
    """

    cds: str
    unit: int
    ref_start: int
    ref_end: int
    aa_lo: int
    aa_hi: int


def _detect_window(
    reference: str, annotation: CDSAnnotation, spec: DuplicationSpec
) -> DuplicationWindow | None:
    # Only well-behaved single-segment forward-strand CDSes are supported; RSV G is
    # one such CDS (its GFF strand is "." meaning unspecified/forward). Anything on
    # the reverse strand or with multiple segments is skipped rather than mis-handled.
    if annotation.strand not in ("+", ".") or len(annotation.segments) != 1:
        return None
    cds_start, cds_end = annotation.segments[0]
    seg = reference[cds_start - 1 : cds_end]
    unit = spec.unit
    if len(seg) < 2 * unit:
        return None

    best_ident, best_offset = -1, None
    for offset in range(0, len(seg) - 2 * unit + 1):
        copy1 = seg[offset : offset + unit]
        copy2 = seg[offset + unit : offset + 2 * unit]
        ident = sum(a == b for a, b in zip(copy1, copy2))
        if ident > best_ident:
            best_ident, best_offset = ident, offset

    if best_offset is None or best_ident < unit * MIN_REPEAT_IDENTITY:
        return None

    ref_start = cds_start + best_offset
    ref_end = ref_start + 2 * unit - 1
    # Codon (1-based aa) indices covering the window within the CDS.
    aa_lo = best_offset // 3 + 1
    aa_hi = (best_offset + 2 * unit - 1) // 3 + 1
    return DuplicationWindow(
        cds=spec.cds,
        unit=unit,
        ref_start=ref_start,
        ref_end=ref_end,
        aa_lo=aa_lo,
        aa_hi=aa_hi,
    )


def detect_windows(
    reference: str,
    annotations: dict[str, CDSAnnotation],
    specs: tuple[DuplicationSpec, ...],
) -> list[DuplicationWindow]:
    """Resolve each duplication spec against the dataset reference."""
    windows: list[DuplicationWindow] = []
    for spec in specs:
        annotation = annotations.get(spec.cds)
        if annotation is None:
            continue
        window = _detect_window(reference, annotation, spec)
        if window is not None:
            windows.append(window)
    return windows


def canonicalize_sequence(
    aligned_nt: str, windows: list[DuplicationWindow]
) -> tuple[str, list[DuplicationWindow]]:
    """Force duplication-region deletions into a canonical set of columns.

    Returns the (possibly rewritten) aligned nucleotide sequence and the list of
    windows that were actually modified. For each window containing a
    duplication-scale gap, the real bases are packed to the 5' copy and the gap is
    moved to the 3' copy, so the deletion lands in identical columns for every
    pre-duplication strain.
    """
    if not windows:
        return aligned_nt, []
    seq = aligned_nt
    changed: list[DuplicationWindow] = []
    for window in windows:
        start = window.ref_start - 1
        end = window.ref_end
        segment = seq[start:end]
        gap_count = segment.count("-")
        if gap_count == 0 or gap_count < window.unit * MIN_GAP_FRACTION:
            continue
        real = segment.replace("-", "")
        rebuilt = real + "-" * gap_count
        if rebuilt == segment:
            continue
        seq = seq[:start] + rebuilt + seq[end:]
        changed.append(window)
    return seq, changed
