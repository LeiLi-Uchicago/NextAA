#!/usr/bin/env python3
"""Build frozen Nextclade fixtures used by the golden tests.

The golden tests deliberately do **not** run Nextclade. They replay frozen Nextclade
output (aligned FASTA + translations + ndjson) through the downstream parsing and
aggregation code, which is the code the FLUAA merge will refactor. Freezing the
Nextclade layer keeps the goldens deterministic and immune to Nextclade version drift.

This script regenerates those fixtures and needs `nextclade3` plus network access. It
is a maintenance tool, not part of the test run.

Usage:
  python tests/build_fixtures.py --sequences rsv_test_data/representative_ref_A.fasta \\
      --dataset /path/to/rsv_a_dataset --pathogen rsv-a --n 6
"""
from __future__ import annotations

import argparse
import csv
import json
import re
import shutil
import subprocess
import tempfile
from pathlib import Path

# Keep fixtures small: only these CDSes are carried into the fixture translations.
KEEP_CDS = ("G", "F")
FIXTURES_ROOT = Path(__file__).resolve().parent / "fixtures"

# Only the ndjson fields the parser actually reads are kept. Nextclade emits large
# unused blocks (nucToAaMuts, aaChangesGroups, private mutations, ...) that would
# otherwise dominate the fixture size and obscure what the fixture is exercising.
KEEP_NDJSON_FIELDS = (
    "seqName",
    "name",
    "seq_name",
    "aaDeletions",
    "aaInsertions",
    "aaUnsequencedRanges",
    "aaUnknownRanges",
    "unknownAaRanges",
    "unknown_ranges",
    "aaFrameShifts",
    "frameShifts",
    "insertions",
    "cdsCoverage",
)


def prune_ndjson(src: Path, dest: Path) -> None:
    with src.open(encoding="utf-8") as handle_in, dest.open("w", encoding="utf-8") as handle_out:
        for line in handle_in:
            line = line.strip()
            if not line:
                continue
            record = json.loads(line)
            slim = {key: record[key] for key in KEEP_NDJSON_FIELDS if key in record}
            handle_out.write(json.dumps(slim, sort_keys=True) + "\n")


def read_fasta(path: Path) -> dict[str, str]:
    records: dict[str, str] = {}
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


def pick_sequences(records: dict[str, str], count: int) -> dict[str, str]:
    """Pick a deterministic spread of strains (sorted by name) for reproducibility."""
    names = sorted(records)[:count]
    return {name: records[name] for name in names}


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--sequences", required=True, type=Path)
    parser.add_argument("--dataset", required=True, type=Path)
    parser.add_argument("--pathogen", required=True)
    parser.add_argument("--n", type=int, default=6)
    parser.add_argument("--nextclade-bin", default="nextclade3")
    args = parser.parse_args()

    out_root = FIXTURES_ROOT / args.pathogen
    if out_root.exists():
        shutil.rmtree(out_root)
    (out_root / "dataset").mkdir(parents=True)
    (out_root / "nextclade" / "translations").mkdir(parents=True)

    subset = pick_sequences(read_fasta(args.sequences), args.n)

    with tempfile.TemporaryDirectory() as tmp:
        tmp_path = Path(tmp)
        subset_fasta = tmp_path / "subset.fasta"
        write_fasta(subset_fasta, subset)
        nc_out = tmp_path / "nc"
        subprocess.run(
            [
                args.nextclade_bin, "run",
                "--input-dataset", str(args.dataset),
                "--output-all", str(nc_out),
                str(subset_fasta),
            ],
            check=True,
            capture_output=True,
        )

        shutil.copy(nc_out / "nextclade.aligned.fasta", out_root / "nextclade" / "aligned.fasta")
        prune_ndjson(nc_out / "nextclade.ndjson", out_root / "nextclade" / "results.ndjson")
        for cds in KEEP_CDS:
            src = nc_out / f"nextclade.cds_translation.{cds}.fasta"
            if src.exists():
                shutil.copy(src, out_root / "nextclade" / "translations" / f"{cds}.fasta")

    # Minimal dataset: only what the parser reads (reference + annotation).
    shutil.copy(args.dataset / "reference.fasta", out_root / "dataset" / "reference.fasta")
    shutil.copy(
        args.dataset / "genome_annotation.gff3", out_root / "dataset" / "genome_annotation.gff3"
    )

    # Metadata derived from the strain headers so the fixture is self-contained.
    with (out_root / "metadata.tsv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["accession", "date", "clade"])
        for name in subset:
            year = re.search(r"(19|20)\d{2}", name)
            clade = name.split("|")[-1] if "|" in name else ""
            writer.writerow([name, f"{year.group(0) if year else '2015'}-06-15", clade])

    print(f"fixture written: {out_root} ({len(subset)} sequences)")


if __name__ == "__main__":
    main()
