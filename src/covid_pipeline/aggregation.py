from __future__ import annotations

from pathlib import Path

import polars as pl

from .io_utils import should_ignore_path
from .virus_config import (
    RunConfig,
    load_run_config,
    output_suffix,
    resolve_run_config,
)

BASE_DIMS = ["cds", "position", "aa", "codon", "state"]
GROUP_COLUMNS = ["group_1", "group_2", "Year", "Month"]
FINAL_BASE_DIMS = ["cds", "position", "aa", "codon"]


def _collect_parquet_files(parsed_root: Path) -> list[Path]:
    if parsed_root.is_file():
        return [parsed_root]
    return [
        path
        for path in sorted(parsed_root.rglob("*.parquet"))
        if not should_ignore_path(path) and path.name != "manifest.parquet"
    ]


def _aggregate_slice(frame: pl.DataFrame, group_columns: list[str]) -> pl.DataFrame:
    aggregated = (
        frame.group_by(BASE_DIMS + group_columns)
        .agg(pl.sum("count").alias("count"))
    )
    for column in GROUP_COLUMNS:
        if column not in aggregated.columns:
            dtype = pl.Int64 if column in {"Year", "Month"} else pl.Utf8
            aggregated = aggregated.with_columns(pl.lit(None, dtype=dtype).alias(column))
    return aggregated.select(BASE_DIMS + GROUP_COLUMNS + ["count"])


def _collapse_for_output(frame: pl.DataFrame) -> pl.DataFrame:
    return (
        frame.group_by(FINAL_BASE_DIMS + GROUP_COLUMNS)
        .agg(pl.sum("count").alias("count"))
        .sort(FINAL_BASE_DIMS + GROUP_COLUMNS)
    )


def _write_grouped_tsvs(result: pl.DataFrame, output_dir: Path, run_config: RunConfig) -> list[str]:
    output_dir.mkdir(parents=True, exist_ok=True)
    written_files: list[str] = []

    specs: list[tuple[str, list[pl.Expr], pl.Expr]] = []
    for grouping in run_config.groupings:
        normalized = grouping.normalized_column
        if result[normalized].null_count() == result.height:
            continue
        other_group_columns = [
            pl.col(column).is_null()
            for column in GROUP_COLUMNS
            if column not in {normalized, "Year", "Month"}
        ]
        condition = pl.col(normalized).is_not_null() & pl.col("Year").is_null() & pl.col("Month").is_null()
        for expr in other_group_columns:
            condition = condition & expr
        specs.append(
            (
                f"by_{output_suffix(grouping.label)}",
                [
                    pl.col("position"),
                    pl.col("aa"),
                    pl.col("codon"),
                    pl.col("count"),
                    pl.col(normalized).alias(grouping.label),
                ],
                condition,
            )
        )
    specs.append(
        (
            "by_Year_month",
            [
                pl.col("position"),
                pl.col("aa"),
                pl.col("codon"),
                pl.col("count"),
                pl.col("Year"),
                pl.col("Month"),
            ],
            pl.col("Year").is_not_null()
            & pl.col("Month").is_not_null()
            & pl.col("group_1").is_null()
            & pl.col("group_2").is_null(),
        )
    )

    for cds in result["cds"].unique().sort().to_list():
        protein_frame = result.filter(pl.col("cds") == cds)
        for suffix, columns, condition in specs:
            sort_columns = [expr.meta.output_name() for expr in columns]
            subset = protein_frame.filter(condition).select(columns).sort(sort_columns)
            if subset.height == 0:
                continue
            file_path = output_dir / f"usage_{cds}_{suffix}.tsv"
            subset.write_csv(file_path, separator="\t")
            written_files.append(str(file_path))

    return written_files


def aggregate_usage(
    *,
    parsed_root: Path,
    output_path: Path,
    virus: str = "sars-cov-2",
    metadata_path: Path | None = None,
    run_config_path: Path | None = None,
) -> dict[str, object]:
    files = _collect_parquet_files(parsed_root)
    if not files:
        raise FileNotFoundError(f"No parsed Parquet files found under {parsed_root}")
    if run_config_path and run_config_path.exists():
        run_config = load_run_config(run_config_path)
    elif metadata_path is not None:
        probe = pl.read_csv(metadata_path, separator="\t", n_rows=10)
        run_config = resolve_run_config(virus=virus, metadata_columns=probe.columns)
    else:
        run_config = resolve_run_config(virus=virus, metadata_columns=[])

    frame = pl.concat([pl.read_parquet(path) for path in files], how="vertical")
    slices = [
        _aggregate_slice(frame, []),
        _aggregate_slice(frame, ["group_1"]),
        _aggregate_slice(frame, ["group_2"]),
        _aggregate_slice(frame, ["Year", "Month"]),
    ]
    result = (
        pl.concat(slices, how="vertical")
        .group_by(BASE_DIMS + GROUP_COLUMNS)
        .agg(pl.sum("count").alias("count"))
    )
    collapsed = _collapse_for_output(result)

    if output_path.suffix == ".parquet":
        output_path.parent.mkdir(parents=True, exist_ok=True)
        collapsed.write_parquet(output_path)
        written_files = [str(output_path)]
        resolved_output = str(output_path)
    else:
        written_files = _write_grouped_tsvs(collapsed, output_path, run_config)
        resolved_output = str(output_path)
    return {
        "rows_written": collapsed.height,
        "output_path": resolved_output,
        "input_files": len(files),
        "virus": run_config.virus,
        "written_files": written_files,
    }
