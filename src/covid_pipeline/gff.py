from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path


@dataclass(frozen=True)
class CDSAnnotation:
    name: str
    strand: str
    segments: tuple[tuple[int, int], ...]

    @property
    def positions(self) -> list[int]:
        ordered: list[int] = []
        for start, end in self.segments:
            ordered.extend(range(start, end + 1))
        if self.strand == "-":
            ordered.reverse()
        return ordered


def _parse_attributes(raw: str) -> dict[str, str]:
    values: dict[str, str] = {}
    for item in raw.split(";"):
        if not item or "=" not in item:
            continue
        key, value = item.split("=", 1)
        values[key] = value
    return values


def load_cds_annotations(dataset_path: Path) -> dict[str, CDSAnnotation]:
    if dataset_path.is_file():
        gff_path = dataset_path
    else:
        candidates = sorted(
            list(dataset_path.glob("*.gff")) + list(dataset_path.glob("*.gff3")) + list(dataset_path.rglob("*.gff3"))
        )
        if not candidates:
            raise FileNotFoundError(f"No GFF/GFF3 annotation found under {dataset_path}")
        gff_path = candidates[0]

    features: dict[str, list[tuple[int, int, str]]] = {}
    with gff_path.open("r", encoding="utf-8") as handle:
        for raw_line in handle:
            line = raw_line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split("\t")
            if len(parts) != 9 or parts[2] not in {"CDS", "gene"}:
                continue
            start, end, strand = int(parts[3]), int(parts[4]), parts[6]
            attrs = _parse_attributes(parts[8])
            # Prefer the most specific CDS label. RSV-A annotates both M2 ORFs with
            # gene=M2 but distinguishes them via gene_name/Name as M2-1 and M2-2.
            name = (
                attrs.get("gene_name")
                or attrs.get("Name")
                or attrs.get("gene")
                or attrs.get("product")
                or attrs.get("ID")
            )
            if not name:
                continue
            features.setdefault(name, []).append((start, end, strand))

    annotations: dict[str, CDSAnnotation] = {}
    for name, segments in features.items():
        ordered = sorted(segments, key=lambda segment: segment[0])
        strands = {strand for _, _, strand in ordered}
        if len(strands) != 1:
            raise ValueError(f"CDS {name} has inconsistent strands in GFF")
        strand = ordered[0][2]
        annotations[name] = CDSAnnotation(
            name=name,
            strand=strand,
            segments=tuple((start, end) for start, end, _ in ordered),
        )
    if not annotations:
        raise ValueError(f"No CDS annotations found in {gff_path}")
    return annotations
