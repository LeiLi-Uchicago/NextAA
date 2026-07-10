from __future__ import annotations

from dataclasses import asdict, dataclass
from pathlib import Path
import json
import re

import polars as pl

REQUIRED_METADATA_COLUMNS = ("date",)
STRAIN_COLUMN_CANDIDATES = ("accession", "strain")
UNKNOWN_DATE_PATTERNS = (
    "",
    "XXXX",
    "XXXX-XX",
    "XXXX-XX-XX",
    "unknown",
    "Unknown",
)
UNKNOWN_MONTH_PATTERNS = (
    "XX",
    "xx",
    "Unknown",
    "unknown",
)
UNKNOWN_MONTH_LABEL = "Unknown"
UNKNOWN_YEAR_LABEL = "Unknown"
MAX_GROUP_FACTORS = 4
NORMALIZED_GROUP_COLUMNS = tuple(f"group_{index}" for index in range(1, MAX_GROUP_FACTORS + 1))
SUPPORTED_VIRUSES = ("sars-cov-2", "rsv-a", "rsv-b")


@dataclass(frozen=True)
class DuplicationSpec:
    """A known in-frame tandem duplication in a CDS.

    RSV G carries a tandem duplication (RSV-A ON1: 72 nt; RSV-B BA: 60 nt). Strains
    predating the duplication align to the modern (post-duplication) Nextclade
    reference with a floating gap, because the duplicated copy can be deleted from
    several near-equal-scoring columns inside the repeat. ``cds`` and ``unit`` let the
    pipeline locate the repeat in the dataset reference and canonicalise that gap so
    the deletion lands in the same columns for every strain.
    """

    cds: str
    unit: int


# Per-virus known duplications used to canonicalise gap placement after Nextclade
# alignment. Coordinates are not hard-coded: the repeat is detected in the dataset
# reference at parse time (see ``duplication_norm``), so this stays correct across
# Nextclade dataset/reference updates.
DUPLICATION_SPECS: dict[str, tuple[DuplicationSpec, ...]] = {
    "rsv-a": (DuplicationSpec(cds="G", unit=72),),
    "rsv-b": (DuplicationSpec(cds="G", unit=60),),
}


def duplication_specs(virus: str) -> tuple[DuplicationSpec, ...]:
    return DUPLICATION_SPECS.get(virus, ())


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
        dataset_name="rsv_a",
        dataset_version="latest-rsv-a",
        grouping_specs=(
            GroupingSpec("subclade", ("subclade", "clade", "legacy-clade")),
            GroupingSpec("genotype", ("genotype", "legacy-clade", "clade")),
        ),
    ),
    "rsv-b": VirusConfig(
        virus="rsv-b",
        dataset_name="rsv_b",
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


def parse_group_by(raw: str | None) -> tuple[str, ...]:
    if not raw:
        return ()
    values = tuple(item.strip() for item in raw.split(",") if item.strip())
    if len(values) > MAX_GROUP_FACTORS:
        raise ValueError(f"At most {MAX_GROUP_FACTORS} grouping columns are supported")
    return values


def resolve_run_config(
    *,
    virus: str,
    metadata_columns: list[str],
    dataset_name: str | None = None,
    dataset_version: str | None = None,
    group_by: tuple[str, ...] = (),
) -> RunConfig:
    if virus in VIRUS_CONFIGS:
        config = get_virus_config(virus)
    else:
        if not dataset_name:
            raise ValueError(f"Custom virus '{virus}' requires --dataset-name")
        if not dataset_version:
            raise ValueError(f"Custom virus '{virus}' requires --dataset-version")
        inferred_groupings = group_by or tuple(
            column
            for column in metadata_columns
            if column not in {*REQUIRED_METADATA_COLUMNS, *STRAIN_COLUMN_CANDIDATES}
        )[:MAX_GROUP_FACTORS]
        config = VirusConfig(
            virus=virus,
            dataset_name=dataset_name,
            dataset_version=dataset_version,
            grouping_specs=tuple(GroupingSpec(column, (column,)) for column in inferred_groupings),
        )
    remaining = set(metadata_columns)
    specs = (
        tuple(
            GroupingSpec(
                label=value,
                aliases=(value,) + next(
                    (default_spec.aliases for default_spec in config.grouping_specs if value in {default_spec.label, *default_spec.aliases}),
                    (),
                ),
            )
            for value in group_by
        )
        if group_by
        else config.grouping_specs
    )
    groupings: list[ResolvedGrouping] = []
    for index, spec in enumerate(specs, start=1):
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
    for index in range(len(groupings) + 1, MAX_GROUP_FACTORS + 1):
        groupings.append(
            ResolvedGrouping(
                normalized_column=f"group_{index}",
                label=f"group_{index}",
                metadata_column=None,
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
    strain_column = next((column for column in STRAIN_COLUMN_CANDIDATES if column in frame.columns), None)
    if strain_column is None:
        expected = ", ".join(STRAIN_COLUMN_CANDIDATES)
        raise ValueError(f"Metadata is missing a sequence identifier column. Expected one of: {expected}")

    expressions: list[pl.Expr] = [
        pl.col(strain_column).cast(pl.Utf8).alias("strain"),
        pl.col("date").cast(pl.Utf8),
        pl.when(pl.col("date").is_in(UNKNOWN_DATE_PATTERNS))
        .then(pl.lit(UNKNOWN_YEAR_LABEL, dtype=pl.Utf8))
        .otherwise(pl.col("date").str.extract(r"^(\d{4})", 1).cast(pl.Utf8))
        .alias("Year"),
        pl.when(pl.col("date").is_in(UNKNOWN_DATE_PATTERNS))
        .then(pl.lit(UNKNOWN_MONTH_LABEL, dtype=pl.Utf8))
        .when(pl.col("date").str.contains(r"^\d{4}$"))
        .then(pl.lit(UNKNOWN_MONTH_LABEL, dtype=pl.Utf8))
        .when(pl.col("date").str.extract(r"^\d{4}-(\w{2})", 1).is_in(UNKNOWN_MONTH_PATTERNS))
        .then(pl.lit(UNKNOWN_MONTH_LABEL, dtype=pl.Utf8))
        .otherwise(pl.col("date").str.extract(r"^\d{4}-(\d{2})", 1).cast(pl.Utf8))
        .alias("Month"),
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
