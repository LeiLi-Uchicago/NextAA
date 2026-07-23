from __future__ import annotations

import json
from pathlib import Path

import polars as pl

from .io_utils import iter_fasta, sha256_text
from .manifest import current_timestamp, load_manifest, save_manifest
from .virus_config import (
    RunConfig,
    normalize_metadata,
    resolve_run_config,
    run_config_output_path,
    save_run_config,
    UNKNOWN_DATE_PATTERNS,
    UNKNOWN_MONTH_LABEL,
    UNKNOWN_YEAR_LABEL,
)


def _identifier_aliases(value: object) -> tuple[str, ...]:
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


def _build_fasta_alias_lookup(strains: list[str]) -> dict[str, str]:
    alias_lookup: dict[str, str] = {}
    for strain in strains:
        for alias in _identifier_aliases(strain):
            existing = alias_lookup.get(alias)
            if existing is not None and existing != strain:
                raise ValueError(
                    f"Identifier alias '{alias}' is ambiguous between FASTA headers '{existing}' and '{strain}'"
                )
            alias_lookup[alias] = strain
    return alias_lookup


def read_metadata_tsv(metadata_path: Path, *, n_rows: int | None = None) -> pl.DataFrame:
    header = metadata_path.open("r", encoding="utf-8").readline().rstrip("\n").rstrip("\r")
    columns = header.split("\t") if header else []
    schema_overrides = {column: pl.Utf8 for column in columns if column}
    return pl.read_csv(
        metadata_path,
        separator="\t",
        try_parse_dates=False,
        null_values=["?", ""],
        infer_schema_length=0,
        schema_overrides=schema_overrides,
        n_rows=n_rows,
    )


def load_and_validate_metadata(metadata_path: Path, run_config: RunConfig) -> pl.DataFrame:
    metadata = read_metadata_tsv(metadata_path)
    return normalize_metadata(metadata, run_config)


def parse_fasta_records(fasta_path: Path) -> list[dict[str, object]]:
    records: list[dict[str, object]] = []
    seen: set[str] = set()
    for strain, sequence in iter_fasta(fasta_path):
        if strain in seen:
            raise ValueError(f"FASTA contains duplicate strain value: {strain}")
        seen.add(strain)
        records.append(
            {
                "strain": strain,
                "sequence": sequence,
                "sequence_hash": sha256_text(sequence),
                "length": len(sequence),
            }
        )
    return records


def scan_fasta_strains(fasta_path: Path) -> tuple[list[str], int]:
    strains: list[str] = []
    seen: set[str] = set()
    total = 0
    for strain, _sequence in iter_fasta(fasta_path):
        total += 1
        if strain in seen:
            raise ValueError(f"FASTA contains duplicate strain value: {strain}")
        seen.add(strain)
        strains.append(strain)
    return strains, total


def _date_invalid_expr() -> pl.Expr:
    # Year/Month are normally Utf8 (see normalize_metadata), but callers may hand us a
    # frame where they are numeric. Compare the label sentinels against a Utf8 cast so
    # the expression is dtype-agnostic instead of raising on numeric columns.
    year_text = pl.col("Year").cast(pl.Utf8, strict=False)
    month_text = pl.col("Month").cast(pl.Utf8, strict=False)
    return (
        (
            ~pl.col("date").is_in(UNKNOWN_DATE_PATTERNS)
            & (pl.col("Year").is_null() | (year_text == UNKNOWN_YEAR_LABEL))
        )
        | (
            ~pl.col("date").is_in(UNKNOWN_DATE_PATTERNS)
            & ~pl.col("date").str.contains(r"^\d{4}(-(\d{2}|XX|xx)(-(\d{2}|XX|xx))?)?$")
        )
        | (
            pl.col("Month").is_not_null()
            & (month_text != UNKNOWN_MONTH_LABEL)
            & (
                month_text.cast(pl.Int64, strict=False).is_null()
                | (month_text.cast(pl.Int64, strict=False) < 1)
                | (month_text.cast(pl.Int64, strict=False) > 12)
            )
        )
    )


def _build_exclusion_reason(frame: pl.DataFrame) -> pl.DataFrame:
    return frame.with_columns(
        pl.concat_str(
            [
                pl.when(pl.col("_missing_strain")).then(pl.lit("missing_strain")).otherwise(pl.lit(None, dtype=pl.Utf8)),
                pl.when(pl.col("_duplicate_strain")).then(pl.lit("duplicate_strain")).otherwise(pl.lit(None, dtype=pl.Utf8)),
                pl.when(pl.col("_invalid_date")).then(pl.lit("invalid_date")).otherwise(pl.lit(None, dtype=pl.Utf8)),
                pl.when(pl.col("_no_matching_sequence")).then(pl.lit("no_matching_sequence")).otherwise(pl.lit(None, dtype=pl.Utf8)),
            ],
            separator=";",
            ignore_nulls=True,
        ).alias("exclusion_reason")
    )


def partition_inputs(
    records: list[dict[str, object]],
    metadata: pl.DataFrame,
) -> tuple[list[dict[str, object]], pl.DataFrame, list[dict[str, object]], pl.DataFrame]:
    fasta_headers = [str(record["strain"]) for record in records]
    fasta_strains = set(fasta_headers)
    fasta_alias_lookup = _build_fasta_alias_lookup(fasta_headers)
    metadata_with_matches = metadata.with_columns(
        pl.col("strain")
        .map_elements(
            lambda value: next(
                (fasta_alias_lookup[alias] for alias in _identifier_aliases(value) if alias in fasta_alias_lookup),
                None,
            ),
            return_dtype=pl.Utf8,
        )
        .alias("_matched_strain")
    )
    metadata_flagged = (
        metadata_with_matches.with_row_index("row_number", offset=2)
        .with_columns(
            pl.col("strain").is_null().alias("_missing_strain"),
            pl.col("strain").is_not_null().and_(pl.col("strain").is_duplicated()).alias("_duplicate_strain"),
            _date_invalid_expr().alias("_invalid_date"),
        )
        .with_columns(
            pl.when(
                pl.col("_missing_strain") | pl.col("_duplicate_strain") | pl.col("_invalid_date")
            )
            .then(pl.lit(False))
            .otherwise(pl.col("_matched_strain").is_null())
            .alias("_no_matching_sequence")
        )
    )

    excluded_metadata = _build_exclusion_reason(
        metadata_flagged.filter(
            pl.col("_missing_strain")
            | pl.col("_duplicate_strain")
            | pl.col("_invalid_date")
            | pl.col("_no_matching_sequence")
        )
    )

    cleaned_metadata = (
        metadata_flagged.filter(
            ~(
                pl.col("_missing_strain")
                | pl.col("_duplicate_strain")
                | pl.col("_invalid_date")
                | pl.col("_no_matching_sequence")
            )
        )
        .with_columns(pl.col("_matched_strain").alias("strain"))
        .drop(["row_number", "_missing_strain", "_duplicate_strain", "_invalid_date", "_no_matching_sequence"])
    )

    cleaned_strains = set(cleaned_metadata["strain"].to_list())
    unmatched_records = [record for record in records if str(record["strain"]) not in cleaned_strains]
    matched_records = [record for record in records if str(record["strain"]) in cleaned_strains]

    excluded_metadata = excluded_metadata.drop(
        ["_missing_strain", "_duplicate_strain", "_invalid_date", "_no_matching_sequence", "_matched_strain"]
    )
    return matched_records, cleaned_metadata, unmatched_records, excluded_metadata


def _chunk_id(start_index: int) -> str:
    return f"chunk_{start_index:06d}"


def prepare_inputs(
    *,
    fasta_path: Path,
    metadata_path: Path,
    output_root: Path,
    virus: str,
    dataset_version: str,
    dataset_name: str | None = None,
    group_by: tuple[str, ...] = (),
    nextclade_version: str,
    chunk_size: int = 5000,
    manifest_path: Path | None = None,
) -> dict[str, object]:
    if chunk_size <= 0:
        raise ValueError("chunk_size must be greater than 0")

    metadata_probe = read_metadata_tsv(metadata_path, n_rows=10)
    run_config = resolve_run_config(
        virus=virus,
        metadata_columns=metadata_probe.columns,
        dataset_name=dataset_name,
        dataset_version=dataset_version,
        group_by=group_by,
    )
    metadata = load_and_validate_metadata(metadata_path, run_config)
    fasta_strains, total_sequences = scan_fasta_strains(fasta_path)
    matched_records, cleaned_metadata, unmatched_records, excluded_metadata = partition_inputs(
        [{"strain": strain} for strain in fasta_strains],
        metadata,
    )
    cleaned_strains = set(cleaned_metadata["strain"].to_list())
    unmatched_strains = {str(record["strain"]) for record in unmatched_records}

    metadata_output_path = output_root / "cleaned_metadata.tsv"
    excluded_metadata_path = output_root / "excluded_metadata.tsv"
    unmatched_fasta_path = output_root / "unmatched_sequences.fasta"
    summary_path = output_root / "prepare_inputs_summary.json"
    run_config_path = run_config_output_path(output_root)

    metadata_output_path.parent.mkdir(parents=True, exist_ok=True)
    cleaned_metadata.write_csv(metadata_output_path, separator="\t")
    excluded_metadata.write_csv(excluded_metadata_path, separator="\t")
    save_run_config(run_config_path, run_config)

    manifest_path = manifest_path or output_root / "manifest.parquet"
    manifest = load_manifest(manifest_path)
    manifest_lookup = {
        row["processing_key"]: (row["status"], row["chunk_id"])
        for row in manifest.iter_rows(named=True)
    }

    unmatched_fasta_path.parent.mkdir(parents=True, exist_ok=True)
    unmatched_handle = unmatched_fasta_path.open("w", encoding="utf-8")
    chunk_handles: dict[str, object] = {}
    new_manifest_rows: list[dict[str, object]] = []
    matched_sequences = 0
    new_sequences = 0
    existing_chunk_ids = manifest["chunk_id"].drop_nulls().to_list()
    next_chunk_index = len(existing_chunk_ids) + 1
    current_new_chunk_id: str | None = None
    current_new_chunk_count = 0
    created_chunk_ids: list[str] = []

    try:
        for strain, sequence in iter_fasta(fasta_path):
            if strain in unmatched_strains or strain not in cleaned_strains:
                unmatched_handle.write(f">{strain}\n")
                for start in range(0, len(sequence), 80):
                    unmatched_handle.write(sequence[start : start + 80] + "\n")
                continue

            matched_sequences += 1
            sequence_hash = sha256_text(sequence)
            processing_key = sha256_text(f"{sequence_hash}|{dataset_version}|{nextclade_version}")
            existing = manifest_lookup.get(processing_key)
            if existing is not None:
                continue

            if current_new_chunk_id is None or current_new_chunk_count >= chunk_size:
                current_new_chunk_id = _chunk_id(next_chunk_index)
                next_chunk_index += 1
                current_new_chunk_count = 0
                created_chunk_ids.append(current_new_chunk_id)
            chunk_file = output_root / "chunks" / f"{current_new_chunk_id}.fasta"
            if current_new_chunk_id not in chunk_handles:
                chunk_file.parent.mkdir(parents=True, exist_ok=True)
                chunk_handles[current_new_chunk_id] = chunk_file.open("w", encoding="utf-8")
            handle = chunk_handles[current_new_chunk_id]
            handle.write(f">{strain}\n")
            for start in range(0, len(sequence), 80):
                handle.write(sequence[start : start + 80] + "\n")

            current_new_chunk_count += 1
            new_sequences += 1
            new_manifest_rows.append(
                {
                    "strain": strain,
                    "sequence_hash": sequence_hash,
                    "length": len(sequence),
                    "dataset_version": dataset_version,
                    "nextclade_version": nextclade_version,
                    "processing_key": processing_key,
                    "processed_at": None,
                    "status": "pending",
                    "chunk_id": current_new_chunk_id,
                }
            )
    finally:
        unmatched_handle.close()
        for handle in chunk_handles.values():
            handle.close()

    if new_manifest_rows:
        manifest = pl.concat(
            [
                manifest,
                pl.DataFrame(new_manifest_rows).select(manifest.columns),
            ],
            how="vertical",
        )
        save_manifest(manifest_path, manifest)

    pending = manifest.filter(
        (pl.col("dataset_version") == dataset_version)
        & (pl.col("nextclade_version") == nextclade_version)
        & (pl.col("status") != "parsed")
    )
    summary = {
        "metadata_input_rows": int(metadata.height),
        "metadata_cleaned_rows": int(cleaned_metadata.height),
        "metadata_excluded_rows": int(excluded_metadata.height),
        "fasta_input_sequences": int(total_sequences),
        "fasta_cleaned_sequences": int(matched_sequences),
        "fasta_unmatched_sequences": int(len(unmatched_strains)),
        "new_sequences_added": int(new_sequences),
        "new_chunks_created": int(len(created_chunk_ids)),
        "virus": virus,
        "dataset_version": dataset_version,
        "dataset_name": run_config.dataset_name,
        "nextclade_version": nextclade_version,
        "created_at": current_timestamp(),
    }
    summary_path.write_text(json.dumps(summary, indent=2), encoding="utf-8")

    return {
        "manifest_path": str(manifest_path),
        "cleaned_metadata_path": str(metadata_output_path),
        "excluded_metadata_path": str(excluded_metadata_path),
        "unmatched_fasta_path": str(unmatched_fasta_path),
        "summary_path": str(summary_path),
        "run_config_path": str(run_config_path),
        "pending_sequences": pending.height,
        "pending_chunks": pending["chunk_id"].drop_nulls().n_unique(),
        "total_sequences": total_sequences,
        "matched_sequences": matched_sequences,
        "unmatched_sequences": len(unmatched_strains),
        "excluded_metadata_rows": excluded_metadata.height,
        "virus": virus,
        "created_at": current_timestamp(),
        "chunk_size": chunk_size,
        "new_chunks_created": len(created_chunk_ids),
    }
