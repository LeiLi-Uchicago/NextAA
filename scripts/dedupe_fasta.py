#!/usr/bin/env python3
"""Collapse duplicate FASTA records before running the pipeline.

`prepare-inputs` rejects a FASTA containing the same sequence name twice, because a
duplicated name makes the per-strain counts ambiguous. Exports sometimes contain the
same record twice, which is harmless once collapsed -- but the same name can also
carry two *different* sequences, which is a real conflict that a silent dedupe would
hide.

This script separates those two cases:

  * identical duplicates  -> collapsed, reported as a count
  * conflicting duplicates -> resolved by an explicit --on-conflict policy, and always
                              listed in the report so the choice is visible

Usage:
  python scripts/dedupe_fasta.py --input RSVA.fasta --output RSVA.dedup.fasta
  python scripts/dedupe_fasta.py --input RSVA.fasta --output out.fasta \\
      --on-conflict longest --report conflicts.tsv
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path


def iter_fasta(path: Path):
    name, buf = None, []
    with path.open(encoding="utf-8") as handle:
        for line in handle:
            line = line.strip()
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(buf)
                name, buf = line[1:].strip(), []
            elif line:
                buf.append(line)
    if name is not None:
        yield name, "".join(buf)


def choose(sequences: list[str], policy: str) -> str:
    if policy == "first":
        return sequences[0]
    if policy == "longest":
        return max(sequences, key=len)
    if policy == "least-ambiguous":
        # Fewest N/ambiguity characters, ties broken by length.
        return min(sequences, key=lambda s: (sum(s.upper().count(c) for c in "N-?"), -len(s)))
    raise ValueError(f"unknown policy: {policy}")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--input", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument(
        "--on-conflict",
        choices=("error", "first", "longest", "least-ambiguous"),
        default="error",
        help="what to do when one name carries two different sequences (default: error)",
    )
    parser.add_argument("--report", type=Path, help="write conflicting names to this TSV")
    parser.add_argument("--width", type=int, default=60)
    args = parser.parse_args()

    order: list[str] = []
    records: dict[str, list[str]] = {}
    total = 0
    for name, seq in iter_fasta(args.input):
        total += 1
        if name not in records:
            records[name] = []
            order.append(name)
        records[name].append(seq)

    identical = [n for n, v in records.items() if len(v) > 1 and len(set(v)) == 1]
    conflicting = [n for n, v in records.items() if len(set(v)) > 1]

    if conflicting and args.on_conflict == "error":
        preview = ", ".join(conflicting[:5])
        more = f" (and {len(conflicting) - 5} more)" if len(conflicting) > 5 else ""
        sys.exit(
            f"{len(conflicting)} name(s) carry different sequences: {preview}{more}\n"
            "Re-run with --on-conflict longest|least-ambiguous|first to choose, "
            "or fix the input."
        )

    if args.report and conflicting:
        with args.report.open("w", encoding="utf-8") as handle:
            handle.write("name\tn_variants\tlengths\tchosen_length\n")
            for name in conflicting:
                variants = records[name]
                chosen = choose(variants, args.on_conflict)
                lengths = ",".join(str(len(s)) for s in variants)
                handle.write(f"{name}\t{len(set(variants))}\t{lengths}\t{len(chosen)}\n")

    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("w", encoding="utf-8") as handle:
        for name in order:
            variants = records[name]
            seq = variants[0] if len(set(variants)) == 1 else choose(variants, args.on_conflict)
            handle.write(f">{name}\n")
            for start in range(0, len(seq), args.width):
                handle.write(seq[start : start + args.width] + "\n")

    print(
        f"read {total} records, wrote {len(order)} unique\n"
        f"  identical duplicates collapsed : {len(identical)}\n"
        f"  conflicting names resolved     : {len(conflicting)}"
        + (f" (policy: {args.on_conflict})" if conflicting else ""),
        file=sys.stderr,
    )


if __name__ == "__main__":
    main()
