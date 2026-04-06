from __future__ import annotations

from dataclasses import asdict, dataclass
from pathlib import Path
import json
import re

import polars as pl

REQUIRED_METADATA_COLUMNS = ("strain", "date")
NORMALIZED_GROUP_COLUMNS = ("group_1", "group_2")
SUPPORTED_VIRUSES = ("sars-cov-2", "rsv-a", "rsv-b")


@dataclass(frozen=True)
class GroupingSpec:
    label: str
    aliases: tuple[str, ...]


@dataclass(frozen=True)
class VirusConfig:
    virus: str
    dataset_name: str
    dataset_version: str
    grouping_specs: tuple[GroupingSpec, ...]


@dataclass(frozen=True)
class ResolvedGrouping:
    normalized_column: str
    label: str
    metadata_column: str | None


@dataclass(frozen=True)
class RunConfig:
    virus: str
    dataset_name: str
    dataset_version: str
    groupings: tuple[ResolvedGrouping, ...]

    def to_dict(self) -> dict[str, object]:
        return {
            "virus": self.virus,
            "dataset_name": self.dataset_name,
            "dataset_version": self.dataset_version,
            "groupings": [asdict(grouping) for grouping in self.groupings],
        }


VIRUS_CONFIGS: dict[str, VirusConfig] = {
    "sars-cov-2": VirusConfig(
        virus="sars-cov-2",
        dataset_name="nextstrain/sars-cov-2/wuhan-hu-1/orfs",
        dataset_version="latest-sars-cov-2",
        grouping_specs=(
            GroupingSpec("Nextstrain_clade", ("Nextstrain_clade",)),
            GroupingSpec("pango_lineage", ("pango_lineage",)),
        ),
    ),
    "rsv-a": VirusConfig(
        virus="rsv-a",
        dataset_name="nextstrain/rsv/a/EPI_ISL_412866",
        dataset_version="latest-rsv-a",
        grouping_specs=(
            GroupingSpec("subclade", ("subclade", "clade", "legacy-clade")),
            GroupingSpec("genotype", ("genotype", "legacy-clade", "clade")),
        ),
    ),
    "rsv-b": VirusConfig(
        virus="rsv-b",
        dataset_name="nextstrain/rsv/b/EPI_ISL_1653999",
        dataset_version="latest-rsv-b",
        grouping_specs=(
            GroupingSpec("subclade", ("subclade", "clade", "legacy-clade")),
            GroupingSpec("genotype", ("genotype", "legacy-clade", "clade")),
        ),
    ),
}


def get_virus_config(virus: str) -> VirusConfig:
    try:
        return VIRUS_CONFIGS[virus]
    except KeyError as exc:
        supported = ", ".join(SUPPORTED_VIRUSES)
        raise ValueError(f"Unsupported virus '{virus}'. Expected one of: {supported}") from exc


def default_dataset_name(virus: str) -> str:
    return get_virus_config(virus).dataset_name


def default_dataset_version(virus: str) -> str:
    return get_virus_config(virus).dataset_version


def resolve_run_config(
    *,
    virus: str,
    metadata_columns: list[str],
    dataset_name: str | None = None,
    dataset_version: str | None = None,
) -> RunConfig:
    config = get_virus_config(virus)
    remaining = set(metadata_columns)
    groupings: list[ResolvedGrouping] = []
    for index, spec in enumerate(config.grouping_specs, start=1):
        normalized_column = f"group_{index}"
        selected = next((alias for alias in spec.aliases if alias in remaining), None)
        if selected is not None:
            remaining.remove(selected)
        groupings.append(
            ResolvedGrouping(
                normalized_column=normalized_column,
                label=selected or spec.label,
                metadata_column=selected,
            )
        )
    return RunConfig(
        virus=virus,
        dataset_name=dataset_name or config.dataset_name,
        dataset_version=dataset_version or config.dataset_version,
        groupings=tuple(groupings),
    )


def normalize_metadata(frame: pl.DataFrame, run_config: RunConfig) -> pl.DataFrame:
    missing = [column for column in REQUIRED_METADATA_COLUMNS if column not in frame.columns]
    if missing:
        raise ValueError(f"Metadata is missing required columns: {', '.join(missing)}")

    expressions: list[pl.Expr] = [
        pl.col("strain").cast(pl.Utf8),
        pl.col("date").cast(pl.Utf8),
        pl.col("date").str.extract(r"^(\d{4})", 1).cast(pl.Int64, strict=False).alias("Year"),
        pl.col("date").str.extract(r"^\d{4}-(\d{2})", 1).cast(pl.Int64, strict=False).alias("Month"),
    ]
    for grouping in run_config.groupings:
        if grouping.metadata_column:
            expressions.append(
                pl.col(grouping.metadata_column).cast(pl.Utf8).alias(grouping.normalized_column)
            )
        else:
            expressions.append(pl.lit(None, dtype=pl.Utf8).alias(grouping.normalized_column))
    return frame.with_columns(expressions)


def run_config_output_path(output_root: Path) -> Path:
    return output_root / "run_config.json"


def save_run_config(path: Path, run_config: RunConfig) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(run_config.to_dict(), indent=2), encoding="utf-8")


def load_run_config(path: Path) -> RunConfig:
    payload = json.loads(path.read_text(encoding="utf-8"))
    return RunConfig(
        virus=payload["virus"],
        dataset_name=payload["dataset_name"],
        dataset_version=payload["dataset_version"],
        groupings=tuple(
            ResolvedGrouping(
                normalized_column=item["normalized_column"],
                label=item["label"],
                metadata_column=item.get("metadata_column"),
            )
            for item in payload["groupings"]
        ),
    )


def output_suffix(label: str) -> str:
    return re.sub(r"[^A-Za-z0-9]+", "_", label).strip("_") or "group"
