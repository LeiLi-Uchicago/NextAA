from __future__ import annotations

from dataclasses import dataclass
from itertools import product

from .constants import STATE_DELETION, STATE_MISSING

STANDARD_GENETIC_CODE = {
    "TTT": "F",
    "TTC": "F",
    "TTA": "L",
    "TTG": "L",
    "TCT": "S",
    "TCC": "S",
    "TCA": "S",
    "TCG": "S",
    "TAT": "Y",
    "TAC": "Y",
    "TAA": "*",
    "TAG": "*",
    "TGT": "C",
    "TGC": "C",
    "TGA": "*",
    "TGG": "W",
    "CTT": "L",
    "CTC": "L",
    "CTA": "L",
    "CTG": "L",
    "CCT": "P",
    "CCC": "P",
    "CCA": "P",
    "CCG": "P",
    "CAT": "H",
    "CAC": "H",
    "CAA": "Q",
    "CAG": "Q",
    "CGT": "R",
    "CGC": "R",
    "CGA": "R",
    "CGG": "R",
    "ATT": "I",
    "ATC": "I",
    "ATA": "I",
    "ATG": "M",
    "ACT": "T",
    "ACC": "T",
    "ACA": "T",
    "ACG": "T",
    "AAT": "N",
    "AAC": "N",
    "AAA": "K",
    "AAG": "K",
    "AGT": "S",
    "AGC": "S",
    "AGA": "R",
    "AGG": "R",
    "GTT": "V",
    "GTC": "V",
    "GTA": "V",
    "GTG": "V",
    "GCT": "A",
    "GCC": "A",
    "GCA": "A",
    "GCG": "A",
    "GAT": "D",
    "GAC": "D",
    "GAA": "E",
    "GAG": "E",
    "GGT": "G",
    "GGC": "G",
    "GGA": "G",
    "GGG": "G",
}

IUPAC_BASES = {
    "A": ("A",),
    "C": ("C",),
    "G": ("G",),
    "T": ("T",),
    "U": ("T",),
    "R": ("A", "G"),
    "Y": ("C", "T"),
    "S": ("G", "C"),
    "W": ("A", "T"),
    "K": ("G", "T"),
    "M": ("A", "C"),
    "B": ("C", "G", "T"),
    "D": ("A", "G", "T"),
    "H": ("A", "C", "T"),
    "V": ("A", "C", "G"),
    "N": ("A", "C", "G", "T"),
}


@dataclass(frozen=True)
class CodonMapping:
    aa_position: int
    aa: str
    codon: str
    codon_status: str
    validation_category: str
    nt_start: int | None = None
    nt_end: int | None = None


@dataclass(frozen=True)
class CodonRecoveryResult:
    codons: list[CodonMapping]
    orientation: str
    frame: int | None
    method: str


def clean_nt_sequence(sequence: str) -> str:
    return "".join(base for base in sequence.upper().replace("U", "T") if not base.isspace() and base != "-")


def reverse_complement(sequence: str) -> str:
    complement = str.maketrans("ACGTRYKMSWBDHVN", "TGCAYRMKSWVHDBN")
    return sequence.translate(complement)[::-1]


def translate_codon(codon: str) -> str | None:
    normalized = codon.upper().replace("U", "T")
    if normalized == STATE_DELETION:
        return STATE_DELETION
    if len(normalized) != 3:
        return None
    return STANDARD_GENETIC_CODE.get(normalized)


def possible_translations(codon: str) -> set[str]:
    normalized = codon.upper().replace("U", "T")
    if len(normalized) != 3:
        return set()
    if any(base not in IUPAC_BASES for base in normalized):
        return set()
    amino_acids: set[str] = set()
    for expanded in product(*(IUPAC_BASES[base] for base in normalized)):
        amino_acid = STANDARD_GENETIC_CODE.get("".join(expanded))
        if amino_acid:
            amino_acids.add(amino_acid)
    return amino_acids


def validation_category_for(aa: str, codon: str) -> tuple[str, str]:
    aa = aa.upper()
    codon = codon.upper().replace("U", "T")
    if aa in {"-", STATE_DELETION}:
        if codon == STATE_DELETION:
            return "deletion", "valid_deletion"
        return "codon_unavailable" if codon == "NA" else "observed_exact", "deletion_aa_codon_not_DEL"
    if aa in {STATE_MISSING, "UNKNOWN", "?", ""}:
        if codon == "NA":
            return "codon_unavailable", "valid_missing_aa"
        return "observed_exact", "missing_aa_codon_not_NA"
    if aa == "X":
        if codon == "NA":
            return "codon_unavailable", "valid_ambiguous_aa"
        if codon == STATE_DELETION:
            return "deletion", "DEL_codon_for_observed_aa"
        if len(codon) != 3 or any(base not in IUPAC_BASES for base in codon):
            return "codon_invalid", "invalid_codon"
        if translate_codon(codon) is None:
            return "codon_ambiguous", "valid_ambiguous_aa"
        return "ambiguous_aa", "valid_ambiguous_aa"
    if codon == "NA":
        return "codon_unavailable", "codon_unavailable_for_observed_aa"
    if codon == STATE_DELETION:
        return "deletion", "DEL_codon_for_observed_aa"
    if len(codon) != 3 or any(base not in IUPAC_BASES for base in codon):
        return "codon_invalid", "invalid_codon"
    translated = translate_codon(codon)
    if translated is not None:
        if translated == aa:
            return "observed_exact", "valid_observed_codon"
        return "observed_exact", "codon_aa_mismatch"
    possible = possible_translations(codon)
    if aa in possible:
        return "codon_ambiguous", "ambiguous_codon_for_observed_aa"
    return "codon_ambiguous", "ambiguous_codon_for_observed_aa"


def _target_residues(aa_sequence: str) -> list[tuple[int, str]]:
    return [
        (position, residue.upper())
        for position, residue in enumerate(aa_sequence, start=1)
        if residue != "-"
    ]


def _codon_matches_aa(codon: str, aa: str) -> bool:
    if aa == "X":
        return True
    translated = translate_codon(codon)
    if translated is not None:
        return translated == aa
    return aa in possible_translations(codon)


def _codons_for_frame(sequence: str, frame: int) -> list[tuple[str, int, int]]:
    return [
        (sequence[index : index + 3], index + 1, index + 3)
        for index in range(frame, len(sequence) - 2, 3)
    ]


def _build_mappings(
    aa_sequence: str,
    matched_codons: list[tuple[str, int, int]] | None,
) -> list[CodonMapping]:
    mappings: list[CodonMapping] = []
    codon_index = 0
    for aa_position, residue in enumerate(aa_sequence, start=1):
        residue = residue.upper()
        if residue == "-":
            codon = STATE_DELETION
            nt_start = None
            nt_end = None
        elif matched_codons is None or codon_index >= len(matched_codons):
            codon = "NA"
            nt_start = None
            nt_end = None
            codon_index += 1
        else:
            codon, nt_start, nt_end = matched_codons[codon_index]
            codon_index += 1
        status, category = validation_category_for(residue, codon)
        mappings.append(
            CodonMapping(
                aa_position=aa_position,
                aa=residue,
                codon=codon,
                codon_status=status,
                validation_category=category,
                nt_start=nt_start,
                nt_end=nt_end,
            )
        )
    return mappings


def _find_contiguous_match(
    codons: list[tuple[str, int, int]], residues: list[tuple[int, str]]
) -> list[tuple[str, int, int]] | None:
    if not residues:
        return []
    needed = len(residues)
    for start in range(0, len(codons) - needed + 1):
        candidate = codons[start : start + needed]
        if all(_codon_matches_aa(codon, aa) for (codon, _, _), (_, aa) in zip(candidate, residues)):
            return candidate
    return None


def _find_subsequence_match(
    codons: list[tuple[str, int, int]], residues: list[tuple[int, str]]
) -> list[tuple[str, int, int]] | None:
    matched: list[tuple[str, int, int]] = []
    cursor = 0
    for _, aa in residues:
        while cursor < len(codons) and not _codon_matches_aa(codons[cursor][0], aa):
            cursor += 1
        if cursor >= len(codons):
            return None
        matched.append(codons[cursor])
        cursor += 1
    return matched


def recover_codons_for_aa_sequence(raw_nt: str, aa_sequence: str) -> CodonRecoveryResult:
    sequence = clean_nt_sequence(raw_nt)
    residues = _target_residues(aa_sequence)
    orientations = [("forward", sequence), ("reverse", reverse_complement(sequence))]

    for orientation, oriented_sequence in orientations:
        for frame in range(3):
            codons = _codons_for_frame(oriented_sequence, frame)
            matched = _find_contiguous_match(codons, residues)
            if matched is not None:
                return CodonRecoveryResult(
                    codons=_build_mappings(aa_sequence, matched),
                    orientation=orientation,
                    frame=frame,
                    method="substring",
                )

    for orientation, oriented_sequence in orientations:
        for frame in range(3):
            codons = _codons_for_frame(oriented_sequence, frame)
            matched = _find_subsequence_match(codons, residues)
            if matched is not None:
                return CodonRecoveryResult(
                    codons=_build_mappings(aa_sequence, matched),
                    orientation=orientation,
                    frame=frame,
                    method="alignment",
                )

    return CodonRecoveryResult(
        codons=_build_mappings(aa_sequence, None),
        orientation="unresolved",
        frame=None,
        method="unresolved",
    )
