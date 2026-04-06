from __future__ import annotations

import argparse
import json
from pathlib import Path

from .aggregation import aggregate_usage
from .chunking import prepare_inputs
from .nextclade_runner import download_dataset, run_nextclade_chunk
from .parser import parse_chunk_outputs
from .virus_config import SUPPORTED_VIRUSES, default_dataset_name, default_dataset_version


def _build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(prog="nextclade-usage-pipeline")
    subparsers = parser.add_subparsers(dest="command", required=True)

    download = subparsers.add_parser("download-dataset")
    download.add_argument("--virus", choices=SUPPORTED_VIRUSES, default="sars-cov-2")
    download.add_argument("--output-dir", required=True, type=Path)
    download.add_argument("--dataset-name")
    download.add_argument("--tag")
    download.add_argument("--nextclade-bin", default="nextclade3")

    prepare = subparsers.add_parser("prepare-inputs")
    prepare.add_argument("--virus", choices=SUPPORTED_VIRUSES, default="sars-cov-2")
    prepare.add_argument("--fasta", required=True, type=Path)
    prepare.add_argument("--metadata", required=True, type=Path)
    prepare.add_argument("--output-root", required=True, type=Path)
    prepare.add_argument("--dataset-name")
    prepare.add_argument("--dataset-version")
    prepare.add_argument("--nextclade-version", default="nextclade3")
    prepare.add_argument("--chunk-size", type=int, default=5000)
    prepare.add_argument("--manifest-path", type=Path)

    runner = subparsers.add_parser("run-nextclade")
    runner.add_argument("--chunk-fasta", required=True, type=Path)
    runner.add_argument("--dataset-path", required=True, type=Path)
    runner.add_argument("--output-root", required=True, type=Path)
    runner.add_argument("--chunk-id", required=True)
    runner.add_argument("--nextclade-bin", default="nextclade3")

    parse = subparsers.add_parser("parse-chunk")
    parse.add_argument("--virus", choices=SUPPORTED_VIRUSES, default="sars-cov-2")
    parse.add_argument("--aligned-fasta", required=True, type=Path)
    parse.add_argument("--ndjson", required=True, type=Path)
    parse.add_argument("--translations-dir", required=True, type=Path)
    parse.add_argument("--metadata", required=True, type=Path)
    parse.add_argument("--dataset-path", required=True, type=Path)
    parse.add_argument("--output-parquet", required=True, type=Path)
    parse.add_argument("--run-config-path", type=Path)
    parse.add_argument("--manifest-path", type=Path)
    parse.add_argument("--chunk-id")
    parse.add_argument("--verbose", action="store_true")
    parse.add_argument("--progress-every", type=int, default=100)

    aggregate = subparsers.add_parser("aggregate")
    aggregate.add_argument("--virus", choices=SUPPORTED_VIRUSES, default="sars-cov-2")
    aggregate.add_argument("--parsed-root", required=True, type=Path)
    aggregate.add_argument("--output", required=True, type=Path)
    aggregate.add_argument("--metadata", type=Path)
    aggregate.add_argument("--run-config-path", type=Path)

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
            nextclade_version=args.nextclade_version,
            chunk_size=args.chunk_size,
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
            virus=args.virus,
            run_config_path=args.run_config_path,
            manifest_path=args.manifest_path,
            chunk_id=args.chunk_id,
            verbose=args.verbose,
            progress_every=args.progress_every,
        )
    else:
        result = aggregate_usage(
            parsed_root=args.parsed_root,
            output_path=args.output,
            virus=args.virus,
            metadata_path=args.metadata,
            run_config_path=args.run_config_path,
        )

    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
