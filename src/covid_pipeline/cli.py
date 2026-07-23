from __future__ import annotations

import argparse
import json
from pathlib import Path

from .aggregation import aggregate_insertions, aggregate_usage
from .chunking import prepare_inputs
from .nextclade_runner import download_dataset, run_nextclade_chunk
from .parser import parse_chunk_outputs
from .virus_config import default_dataset_name, default_dataset_version, parse_group_by


def _build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(prog="nextclade-usage-pipeline")
    subparsers = parser.add_subparsers(dest="command", required=True)

    download = subparsers.add_parser("download-dataset")
    download.add_argument("--virus", default="sars-cov-2")
    download.add_argument("--output-dir", required=True, type=Path)
    download.add_argument("--dataset-name")
    download.add_argument("--tag")
    download.add_argument("--nextclade-bin", default="nextclade3")

    prepare = subparsers.add_parser("prepare-inputs")
    prepare.add_argument("--virus", default="sars-cov-2")
    prepare.add_argument("--fasta", required=True, type=Path)
    prepare.add_argument("--metadata", required=True, type=Path)
    prepare.add_argument("--output-root", required=True, type=Path)
    prepare.add_argument("--dataset-name")
    prepare.add_argument("--dataset-version")
    prepare.add_argument("--group-by")
    prepare.add_argument("--nextclade-version", default="nextclade3")
    prepare.add_argument("--chunk-size", type=int, default=5000)
    prepare.add_argument("--manifest-path", type=Path)
    prepare.add_argument(
        "--on-duplicate",
        choices=["error", "best_sequence", "first"],
        default="error",
        help=(
            "How to handle a sequence name that appears more than once. "
            "'error' (default) reports how many repeats are identical vs conflicting; "
            "'best_sequence' keeps the longest, least ambiguous record; "
            "'first' keeps the first occurrence."
        ),
    )

    runner = subparsers.add_parser("run-nextclade")
    runner.add_argument("--chunk-fasta", required=True, type=Path)
    runner.add_argument("--dataset-path", required=True, type=Path)
    runner.add_argument("--output-root", required=True, type=Path)
    runner.add_argument("--chunk-id", required=True)
    runner.add_argument("--nextclade-bin", default="nextclade3")

    parse = subparsers.add_parser("parse-chunk")
    parse.add_argument("--virus", default="sars-cov-2")
    parse.add_argument("--aligned-fasta", required=True, type=Path)
    parse.add_argument("--ndjson", required=True, type=Path)
    parse.add_argument("--translations-dir", required=True, type=Path)
    parse.add_argument("--metadata", required=True, type=Path)
    parse.add_argument("--dataset-path", required=True, type=Path)
    parse.add_argument("--output-parquet", required=True, type=Path)
    parse.add_argument("--output-insertions", type=Path)
    parse.add_argument("--run-config-path", type=Path)
    parse.add_argument("--manifest-path", type=Path)
    parse.add_argument("--chunk-id")
    parse.add_argument("--verbose", action="store_true")
    parse.add_argument("--progress-every", type=int, default=100)
    parse.add_argument(
        "--min-cds-coverage",
        type=float,
        default=None,
        help=(
            "Drop a CDS for a strain when its Nextclade cdsCoverage is below this "
            "fraction (0-1). Off by default."
        ),
    )

    aggregate = subparsers.add_parser("aggregate")
    aggregate.add_argument("--virus", default="sars-cov-2")
    aggregate.add_argument("--parsed-root", required=True, type=Path)
    aggregate.add_argument("--output", required=True, type=Path)
    aggregate.add_argument("--metadata", type=Path)
    aggregate.add_argument("--run-config-path", type=Path)
    aggregate.add_argument("--insertions-output", type=Path)
    aggregate.add_argument("--codon-validation-report", type=Path)
    aggregate.add_argument("--codon-validation-summary", type=Path)
    aggregate.add_argument("--insertion-support-cutoff", type=int, default=10)
    aggregate.add_argument("--group-by")

    return parser


def main() -> None:
    parser = _build_parser()
    args = parser.parse_args()

    if args.command == "download-dataset":
        result = download_dataset(
            virus=args.virus,
            output_dir=args.output_dir,
            dataset_name=args.dataset_name,
            tag=args.tag,
            nextclade_bin=args.nextclade_bin,
        )
    elif args.command == "prepare-inputs":
        result = prepare_inputs(
            fasta_path=args.fasta,
            metadata_path=args.metadata,
            output_root=args.output_root,
            virus=args.virus,
            dataset_name=args.dataset_name or default_dataset_name(args.virus),
            dataset_version=args.dataset_version or default_dataset_version(args.virus),
            group_by=parse_group_by(args.group_by),
            nextclade_version=args.nextclade_version,
            chunk_size=args.chunk_size,
            on_duplicate=args.on_duplicate,
            manifest_path=args.manifest_path,
        )
    elif args.command == "run-nextclade":
        result = run_nextclade_chunk(
            chunk_fasta=args.chunk_fasta,
            dataset_path=args.dataset_path,
            output_root=args.output_root,
            chunk_id=args.chunk_id,
            nextclade_bin=args.nextclade_bin,
        )
    elif args.command == "parse-chunk":
        result = parse_chunk_outputs(
            aligned_fasta_path=args.aligned_fasta,
            ndjson_path=args.ndjson,
            translations_dir=args.translations_dir,
            metadata_path=args.metadata,
            dataset_path=args.dataset_path,
            output_parquet_path=args.output_parquet,
            output_insertions_path=args.output_insertions,
            virus=args.virus,
            run_config_path=args.run_config_path,
            manifest_path=args.manifest_path,
            chunk_id=args.chunk_id,
            verbose=args.verbose,
            progress_every=args.progress_every,
            min_cds_coverage=args.min_cds_coverage,
        )
    else:
        usage_result = aggregate_usage(
            parsed_root=args.parsed_root,
            output_path=args.output,
            validation_report_path=args.codon_validation_report,
            validation_summary_path=args.codon_validation_summary,
            virus=args.virus,
            metadata_path=args.metadata,
            run_config_path=args.run_config_path,
            insertion_support_cutoff=args.insertion_support_cutoff,
            group_by=parse_group_by(args.group_by),
        )
        insertions_output = args.insertions_output or (
            args.output.parent / "sequences_with_insertions.tsv"
            if args.output.suffix
            else args.output / "sequences_with_insertions.tsv"
        )
        insertions_result = aggregate_insertions(
            parsed_root=args.parsed_root,
            output_path=insertions_output,
            insertion_support_cutoff=args.insertion_support_cutoff,
        )
        result = {
            **usage_result,
            "insertions_output_path": insertions_result["output_path"],
            "insertion_rows_written": insertions_result["rows_written"],
        }

    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
