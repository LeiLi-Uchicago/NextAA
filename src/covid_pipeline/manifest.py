from __future__ import annotations

from datetime import datetime, timezone
from pathlib import Path

import polars as pl

MANIFEST_COLUMNS = [
    "strain",
    "sequence_hash",
    "length",
    "dataset_version",
    "nextclade_version",
    "processing_key",
    "processed_at",
    "status",
    "chunk_id",
]


def empty_manifest() -> pl.DataFrame:
    return pl.DataFrame(
        schema={
            "strain": pl.Utf8,
            "sequence_hash": pl.Utf8,
            "length": pl.Int64,
            "dataset_version": pl.Utf8,
            "nextclade_version": pl.Utf8,
            "processing_key": pl.Utf8,
            "processed_at": pl.Utf8,
            "status": pl.Utf8,
            "chunk_id": pl.Utf8,
        }
    )


def load_manifest(path: Path) -> pl.DataFrame:
    if not path.exists():
        return empty_manifest()
    frame = pl.read_parquet(path)
    missing = [column for column in MANIFEST_COLUMNS if column not in frame.columns]
    if missing:
        raise ValueError(f"Manifest is missing required columns: {', '.join(missing)}")
    return frame.select(MANIFEST_COLUMNS)


def save_manifest(path: Path, manifest: pl.DataFrame) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    manifest.select(MANIFEST_COLUMNS).write_parquet(path)


def current_timestamp() -> str:
    return datetime.now(timezone.utc).replace(microsecond=0).isoformat()
