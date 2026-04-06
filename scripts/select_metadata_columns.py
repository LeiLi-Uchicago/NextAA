from __future__ import annotations

import argparse
import csv
from pathlib import Path


DEFAULT_COLUMNS = [
    "Nextstrain_clade",
    "pango_lineage",
    "GISAID_clade",
    "clade_nextstrain",
    "clade_who",
    "Nextclade_pango",
]


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Select a subset of columns from a TSV file.")
    parser.add_argument("input_tsv", type=Path)
    parser.add_argument("output_tsv", type=Path)
    parser.add_argument("--columns", nargs="+", default=DEFAULT_COLUMNS)
    return parser.parse_args()


def main() -> None:
    args = parse_args()

    with args.input_tsv.open("r", encoding="utf-8", newline="") as input_handle:
        reader = csv.DictReader(input_handle, delimiter="\t")
        missing = [column for column in args.columns if column not in (reader.fieldnames or [])]
        if missing:
            raise ValueError(f"Missing columns in input TSV: {', '.join(missing)}")

        args.output_tsv.parent.mkdir(parents=True, exist_ok=True)
        with args.output_tsv.open("w", encoding="utf-8", newline="") as output_handle:
            writer = csv.DictWriter(output_handle, fieldnames=args.columns, delimiter="\t")
            writer.writeheader()
            for row in reader:
                writer.writerow({column: row.get(column, "") for column in args.columns})


if __name__ == "__main__":
    main()
