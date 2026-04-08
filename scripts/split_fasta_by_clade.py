from __future__ import annotations

import argparse
import csv
import re
from pathlib import Path
from typing import Iterator


DEFAULT_ID_COLUMNS = ("accession", "strain")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Split a FASTA into one FASTA per clade using a metadata TSV."
    )
    parser.add_argument("input_fasta", type=Path, help="Input FASTA file")
    parser.add_argument("metadata_tsv", type=Path, help="Metadata TSV with clade assignments")
    parser.add_argument("output_dir", type=Path, help="Directory for per-clade FASTA files")
    parser.add_argument(
        "--clade-column",
        default="clade",
        help="Metadata column containing the clade label (default: clade)",
    )
    parser.add_argument(
        "--id-columns",
        nargs="+",
        default=list(DEFAULT_ID_COLUMNS),
        help="Metadata columns to try when matching FASTA headers (default: accession strain)",
    )
    parser.add_argument(
        "--unknown-label",
        default="Unknown",
        help="Label to use when the clade value is missing (default: Unknown)",
    )
    return parser.parse_args()


def iter_fasta(path: Path) -> Iterator[tuple[str, str]]:
    header: str | None = None
    chunks: list[str] = []
    with path.open("r", encoding="utf-8") as handle:
        for raw_line in handle:
            line = raw_line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    yield header, "".join(chunks)
                header = line[1:].strip()
                chunks = []
                continue
            chunks.append(line)
    if header is not None:
        yield header, "".join(chunks)


def write_fasta_record(handle, header: str, sequence: str, width: int = 80) -> None:
    handle.write(f">{header}\n")
    for start in range(0, len(sequence), width):
        handle.write(sequence[start : start + width] + "\n")


def identifier_aliases(value: object) -> tuple[str, ...]:
    if value is None:
        return ()
    text = str(value).strip()
    if not text or text == "?":
        return ()

    aliases: list[str] = []

    def add(candidate: str) -> None:
        candidate = candidate.strip()
        if candidate and candidate not in aliases:
            aliases.append(candidate)

    add(text)
    add(text.split()[0])
    for candidate in list(aliases):
        if "." in candidate:
            prefix, suffix = candidate.rsplit(".", 1)
            if suffix.isdigit():
                add(prefix)
    return tuple(aliases)


def sanitize_filename(value: str) -> str:
    cleaned = re.sub(r"[^A-Za-z0-9._-]+", "_", value).strip("._")
    return cleaned or "Unknown"


def build_clade_lookup(
    metadata_tsv: Path,
    *,
    clade_column: str,
    id_columns: list[str],
    unknown_label: str,
) -> dict[str, str]:
    with metadata_tsv.open("r", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        fieldnames = reader.fieldnames or []
        if clade_column not in fieldnames:
            raise ValueError(f"Missing clade column '{clade_column}' in metadata TSV")

        missing_id_columns = [column for column in id_columns if column not in fieldnames]
        if len(missing_id_columns) == len(id_columns):
            raise ValueError(
                f"None of the ID columns were found in metadata TSV: {', '.join(id_columns)}"
            )

        lookup: dict[str, str] = {}
        for row in reader:
            clade = (row.get(clade_column) or "").strip() or unknown_label
            for column in id_columns:
                for alias in identifier_aliases(row.get(column)):
                    existing = lookup.get(alias)
                    if existing is not None and existing != clade:
                        raise ValueError(
                            f"Identifier '{alias}' maps to multiple clades: '{existing}' and '{clade}'"
                        )
                    lookup[alias] = clade
    return lookup


def main() -> None:
    args = parse_args()
    clade_lookup = build_clade_lookup(
        args.metadata_tsv,
        clade_column=args.clade_column,
        id_columns=args.id_columns,
        unknown_label=args.unknown_label,
    )

    args.output_dir.mkdir(parents=True, exist_ok=True)
    handles: dict[str, object] = {}
    counts: dict[str, int] = {}
    unmatched = 0

    try:
        for header, sequence in iter_fasta(args.input_fasta):
            matched_clade = None
            for alias in identifier_aliases(header):
                matched_clade = clade_lookup.get(alias)
                if matched_clade is not None:
                    break
            if matched_clade is None:
                matched_clade = args.unknown_label
                unmatched += 1

            file_key = sanitize_filename(matched_clade)
            output_path = args.output_dir / f"{file_key}.fasta"
            if file_key not in handles:
                handles[file_key] = output_path.open("w", encoding="utf-8")
                counts[file_key] = 0

            write_fasta_record(handles[file_key], header, sequence)
            counts[file_key] += 1
    finally:
        for handle in handles.values():
            handle.close()

    total = sum(counts.values())
    print(f"Wrote {total} sequences into {len(counts)} clade FASTA files under {args.output_dir}")
    if unmatched:
        print(f"{unmatched} sequences had no metadata match and were written to '{args.unknown_label}'")


if __name__ == "__main__":
    main()
