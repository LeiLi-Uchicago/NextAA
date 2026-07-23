#!/usr/bin/env python3
"""Build a frozen Nextclade fixture for the FLUAA (influenza) side of the goldens.

Influenza is segmented, so a fixture is one Nextclade result directory per
(group, gene) -- e.g. ``all_HA/`` -- holding aligned.fasta, translations/<CDS>.fasta
and nextclade.ndjson, exactly as FLUAA's RUN_NEXTCLADE emits them.

Source is an existing FLUAA Nextclade output directory (the full one is far too large
to commit, so this subsets it deterministically and prunes the ndjson).

Usage:
  python tests/build_flu_fixture.py \\
      --nextclade-out /path/to/FLUAA/tests/test --gene HA --group all \\
      --pathogen flu-h1n1 --n 6
"""
from __future__ import annotations

import argparse
import csv
import json
import re
import shutil
from pathlib import Path

FIXTURES_ROOT = Path(__file__).resolve().parent / "fixtures"

# generate_counts only reads insertion data and the sequence name out of the ndjson.
KEEP_NDJSON_FIELDS = ("seqName", "name", "seq_name", "aaInsertions", "insertions")


def read_fasta(path: Path) -> dict[str, str]:
    records: dict[str, list[str]] = {}
    name = None
    for line in path.read_text().splitlines():
        if line.startswith(">"):
            name = line[1:].strip()
            records[name] = []
        elif name is not None:
            records[name].append(line.strip())
    return {key: "".join(value) for key, value in records.items()}


def write_fasta(path: Path, records: dict[str, str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8") as handle:
        for name, seq in records.items():
            handle.write(f">{name}\n")
            for start in range(0, len(seq), 60):
                handle.write(seq[start : start + 60] + "\n")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--nextclade-out", required=True, type=Path)
    parser.add_argument("--gene", default="HA")
    parser.add_argument("--group", default="all")
    parser.add_argument("--pathogen", required=True)
    parser.add_argument("--n", type=int, default=6)
    args = parser.parse_args()

    src = args.nextclade_out
    out_root = FIXTURES_ROOT / args.pathogen
    if out_root.exists():
        shutil.rmtree(out_root)
    result_dir = out_root / "nextclade" / f"{args.group}_{args.gene}"
    (result_dir / "translations").mkdir(parents=True)

    aligned = read_fasta(src / "nextclade.aligned.fasta")
    translation = read_fasta(src / f"nextclade.cds_translation.{args.gene}.fasta")

    # Deterministic pick: sorted by sequence name, restricted to names present in both.
    names = sorted(set(aligned) & set(translation))[: args.n]
    if not names:
        raise SystemExit("no sequences common to aligned.fasta and the translation")

    write_fasta(result_dir / "aligned.fasta", {n: aligned[n] for n in names})
    write_fasta(result_dir / "translations" / f"{args.gene}.fasta", {n: translation[n] for n in names})

    # Stream the (very large) ndjson, keeping only the chosen sequences and the fields
    # generate_counts reads.
    wanted = set(names)
    ndjson_src = src / "nextclade.ndjson"
    with (result_dir / "nextclade.ndjson").open("w", encoding="utf-8") as out:
        if ndjson_src.exists():
            with ndjson_src.open(encoding="utf-8") as handle:
                for line in handle:
                    line = line.strip()
                    if not line:
                        continue
                    record = json.loads(line)
                    seq_name = record.get("seqName") or record.get("name") or record.get("seq_name")
                    if seq_name not in wanted:
                        continue
                    slim = {k: record[k] for k in KEEP_NDJSON_FIELDS if k in record}
                    out.write(json.dumps(slim, sort_keys=True) + "\n")

    # Clade per isolate from nextclade.tsv when available, so clade grouping is exercised.
    clades: dict[str, str] = {}
    tsv = src / "nextclade.tsv"
    if tsv.exists():
        with tsv.open(encoding="utf-8") as handle:
            for row in csv.DictReader(handle, delimiter="\t"):
                if row.get("seqName") in wanted:
                    clades[row["seqName"]] = row.get("clade", "") or ""

    with (out_root / "metadata.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(["Isolate_Id", "Isolate_Name", "Year", "Month", "HA_clade"])
        for name in names:
            parts = name.split("|")
            isolate_name = parts[0]
            isolate_id = parts[1] if len(parts) > 1 else name
            year = re.search(r"/((?:19|20)\d{2})", isolate_name)
            writer.writerow(
                [isolate_id, isolate_name, year.group(1) if year else "Unknown", "Unknown", clades.get(name, "")]
            )

    print(f"flu fixture written: {out_root} ({len(names)} sequences, gene {args.gene})")


if __name__ == "__main__":
    main()
