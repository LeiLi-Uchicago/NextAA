from __future__ import annotations

import json
from dataclasses import dataclass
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


AMBIGUOUS_NT = frozenset("NRYKMSWBDHVU")
GAP_CHARS = frozenset("-.")
DUPLICATE_POLICIES = ("error", "best_sequence", "first")


def ungapped_len(sequence: str) -> int:
    return sum(1 for base in sequence.upper() if base not in GAP_CHARS)


def ambiguous_fraction(sequence: str) -> float:
    observed = [base for base in sequence.upper() if base not in GAP_CHARS]
    if not observed:
        return 1.0
    return sum(1 for base in observed if base in AMBIGUOUS_NT) / len(observed)


def sequence_score(sequence: str) -> tuple[int, float]:
    """Rank competing records for one strain: longest first, then least ambiguous.

    Matches the influenza pipeline's `best_sequence` rule so both sides of the
    repository resolve duplicates the same way.
    """
    return (ungapped_len(sequence), -ambiguous_fraction(sequence))


@dataclass
class _StrainRecord:
    count: int
    first_hash: str
    conflicting: bool
    best_index: int
    best_score: tuple[int, float]
    lengths: list[int]


@dataclass(frozen=True)
class FastaScan:
    """Result of scanning a FASTA, including how duplicate names were resolved."""

    strains: list[str]
    total: int
    #: strain -> 0-based occurrence index to keep (only for duplicated names)
    keep_index: dict[str, int]
    #: strain -> observed sequence lengths, for names appearing more than once
    identical_duplicates: dict[str, list[int]]
    conflicting_duplicates: dict[str, list[int]]

    @property
    def duplicate_count(self) -> int:
        return len(self.identical_duplicates) + len(self.conflicting_duplicates)


def scan_fasta_strains(fasta_path: Path, on_duplicate: str = "error") -> FastaScan:
    """Scan a FASTA, classifying any repeated sequence name.

    A repeated name is either an *identical* duplicate (the same record written
    twice, harmless once collapsed) or a *conflicting* one (the same name carrying
    different sequences, which no policy can resolve silently). Only hashes and
    scores are retained, so memory stays flat regardless of input size.
    """
    if on_duplicate not in DUPLICATE_POLICIES:
        raise ValueError(
            f"Unknown duplicate policy '{on_duplicate}'. Expected one of: {', '.join(DUPLICATE_POLICIES)}"
        )

    records: dict[str, _StrainRecord] = {}
    order: list[str] = []
    total = 0
    for strain, sequence in iter_fasta(fasta_path):
        digest = sha256_text(sequence)
        score = sequence_score(sequence)
        existing = records.get(strain)
        if existing is None:
            records[strain] = _StrainRecord(
                count=1,
                first_hash=digest,
                conflicting=False,
                best_index=0,
                best_score=score,
                lengths=[len(sequence)],
            )
            order.append(strain)
        else:
            if digest != existing.first_hash:
                existing.conflicting = True
            if score > existing.best_score:
                existing.best_score = score
                existing.best_index = existing.count
            existing.lengths.append(len(sequence))
            existing.count += 1
        total += 1

    identical = {s: r.lengths for s, r in records.items() if r.count > 1 and not r.conflicting}
    conflicting = {s: r.lengths for s, r in records.items() if r.conflicting}

    if (identical or conflicting) and on_duplicate == "error":
        raise ValueError(_duplicate_error_message(fasta_path, total, len(order), identical, conflicting))

    keep_index = {
        strain: (0 if on_duplicate == "first" else record.best_index)
        for strain, record in records.items()
        if record.count > 1
    }
    return FastaScan(
        strains=order,
        total=total,
        keep_index=keep_index,
        identical_duplicates=identical,
        conflicting_duplicates=conflicting,
    )


def _duplicate_error_message(
    fasta_path: Path,
    total: int,
    unique: int,
    identical: dict[str, list[int]],
    conflicting: dict[str, list[int]],
) -> str:
    def sample(names: dict[str, list[int]]) -> str:
        shown = list(names)[:5]
        more = f", and {len(names) - len(shown)} more" if len(names) > len(shown) else ""
        return ", ".join(shown) + more

    lines = [
        f"{fasta_path} contains repeated sequence names: {total} records, {unique} unique.",
    ]
    if identical:
        lines.append(
            f"  {len(identical)} name(s) repeat with identical sequence (safe to collapse): {sample(identical)}"
        )
    if conflicting:
        lines.append(
            f"  {len(conflicting)} name(s) carry DIFFERENT sequences (needs a decision): {sample(conflicting)}"
        )
        for name in list(conflicting)[:3]:
            lines.append(f"    {name}: lengths {conflicting[name]}")
    lines.append(
        "Re-run with --on-duplicate best_sequence (keep the longest, least ambiguous "
        "record) or --on-duplicate first, or clean the input with "
        "scripts/dedupe_fasta.py."
    )
    return "\n".join(lines)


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
    on_duplicate: str = "error",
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
    scan = scan_fasta_strains(fasta_path, on_duplicate=on_duplicate)
    fasta_strains, total_sequences = scan.strains, scan.total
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

    occurrence_seen: dict[str, int] = {}

    try:
        for strain, sequence in iter_fasta(fasta_path):
            # For a repeated name, keep only the occurrence the scan selected. Skipped
            # copies are dropped outright rather than written to unmatched, which is
            # reserved for sequences with no metadata.
            keep = scan.keep_index.get(strain)
            if keep is not None:
                index = occurrence_seen.get(strain, 0)
                occurrence_seen[strain] = index + 1
                if index != keep:
                    continue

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
    duplicates_report_path = output_root / "fasta_duplicates.tsv"
    if scan.duplicate_count:
        with duplicates_report_path.open("w", encoding="utf-8", newline="") as handle:
            handle.write("strain\tkind\tn_records\tlengths\tkept_occurrence\n")
            for kind, group in (("identical", scan.identical_duplicates), ("conflicting", scan.conflicting_duplicates)):
                for name, lengths in group.items():
                    kept = scan.keep_index.get(name, 0)
                    handle.write(f"{name}\t{kind}\t{len(lengths)}\t{','.join(str(v) for v in lengths)}\t{kept}\n")

    summary["duplicate_names_identical"] = int(len(scan.identical_duplicates))
    summary["duplicate_names_conflicting"] = int(len(scan.conflicting_duplicates))
    summary["on_duplicate"] = on_duplicate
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
        "duplicate_names_identical": len(scan.identical_duplicates),
        "duplicate_names_conflicting": len(scan.conflicting_duplicates),
        "duplicates_report_path": str(duplicates_report_path) if scan.duplicate_count else None,
    }
