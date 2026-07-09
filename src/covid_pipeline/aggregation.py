from __future__ import annotations

from pathlib import Path
import csv

import polars as pl

from .io_utils import should_ignore_path
from .codon_validator import validate_codon_tables
from .chunking import read_metadata_tsv
from .virus_config import (
    NORMALIZED_GROUP_COLUMNS,
    RunConfig,
    load_run_config,
    parse_group_by,
    output_suffix,
    resolve_run_config,
)
from .constants import STATE_INSERTION

BASE_DIMS = ["cds", "position", "aa", "codon", "state"]
GROUP_COLUMNS = [*NORMALIZED_GROUP_COLUMNS, "Year", "Month"]
FINAL_BASE_DIMS = ["cds", "position", "aa", "codon"]
PARSED_AGG_SCHEMA = {
    "cds": pl.Utf8,
    "position": pl.Utf8,
    "aa": pl.Utf8,
    "codon": pl.Utf8,
    "state": pl.Utf8,
    "count": pl.Int64,
    "Year": pl.Utf8,
    "Month": pl.Utf8,
}
for column in NORMALIZED_GROUP_COLUMNS:
    PARSED_AGG_SCHEMA[column] = pl.Utf8


def _collect_parquet_files(parsed_root: Path) -> list[Path]:
    if parsed_root.is_file():
        return [parsed_root]
    return [
        path
        for path in sorted(parsed_root.rglob("*.parquet"))
        if not should_ignore_path(path) and path.name != "manifest.parquet"
    ]


def _collect_insertion_files(parsed_root: Path) -> list[Path]:
    if parsed_root.is_file():
        return [parsed_root]
    return [
        path
        for path in sorted(parsed_root.rglob("*.insertions.tsv"))
        if not should_ignore_path(path)
    ]


def _read_parsed_file(path: Path) -> pl.DataFrame:
    frame = pl.read_parquet(path)
    expressions: list[pl.Expr] = []
    for column, dtype in PARSED_AGG_SCHEMA.items():
        if column in frame.columns:
            expressions.append(pl.col(column).cast(dtype, strict=False).alias(column))
        else:
            expressions.append(pl.lit(None, dtype=dtype).alias(column))
    return frame.select(expressions)


def _aggregate_slice(frame: pl.DataFrame, group_columns: list[str]) -> pl.DataFrame:
    aggregated = (
        frame.group_by(BASE_DIMS + group_columns)
        .agg(pl.sum("count").alias("count"))
    )
    for column in GROUP_COLUMNS:
        if column not in aggregated.columns:
            dtype = pl.Utf8
            aggregated = aggregated.with_columns(pl.lit(None, dtype=dtype).alias(column))
    return aggregated.select(BASE_DIMS + GROUP_COLUMNS + ["count"])


def _sum_counts(frame: pl.DataFrame, key_columns: list[str], *, count_column: str = "count") -> pl.DataFrame:
    if frame.height == 0:
        schema = {column: frame.schema[column] for column in key_columns if column in frame.schema}
        schema[count_column] = pl.Int64
        return pl.DataFrame(schema=schema)
    return frame.group_by(key_columns).agg(pl.sum(count_column).alias(count_column))


def _accumulate_counts(
    accumulator: pl.DataFrame | None,
    frame: pl.DataFrame,
    key_columns: list[str],
    *,
    count_column: str = "count",
) -> pl.DataFrame:
    if frame.height == 0:
        if accumulator is None:
            schema = {column: frame.schema[column] for column in key_columns if column in frame.schema}
            schema[count_column] = pl.Int64
            return pl.DataFrame(schema=schema)
        return accumulator
    grouped = _sum_counts(frame, key_columns, count_column=count_column)
    if accumulator is None or accumulator.height == 0:
        return grouped
    return _sum_counts(pl.concat([accumulator, grouped], how="vertical"), key_columns, count_column=count_column)


def _supported_insertions(frame: pl.DataFrame, insertion_support_cutoff: int) -> pl.DataFrame:
    if insertion_support_cutoff <= 1:
        return frame.filter(pl.col("state") == STATE_INSERTION).select(BASE_DIMS).unique()

    return (
        frame.filter(pl.col("state") == STATE_INSERTION)
        .group_by(BASE_DIMS)
        .agg(pl.sum("count").alias("total_count"))
        .filter(pl.col("total_count") >= insertion_support_cutoff)
        .select(BASE_DIMS)
    )


def _collapse_for_output(frame: pl.DataFrame) -> pl.DataFrame:
    return (
        frame.group_by(FINAL_BASE_DIMS + GROUP_COLUMNS)
        .agg(pl.sum("count").alias("count"))
        .sort(FINAL_BASE_DIMS + GROUP_COLUMNS)
    )


def _filter_low_support_insertions(frame: pl.DataFrame, insertion_support_cutoff: int) -> pl.DataFrame:
    if insertion_support_cutoff <= 1:
        return frame

    supported = _supported_insertions(frame, insertion_support_cutoff)
    if supported.height == 0:
        return frame.filter(pl.col("state") != STATE_INSERTION)

    return frame.join(supported.with_columns(pl.lit(True).alias("_keep")), on=BASE_DIMS, how="left").filter(
        (pl.col("state") != STATE_INSERTION) | pl.col("_keep").fill_null(False)
    ).drop("_keep")


def _insertion_support_table(frame: pl.DataFrame, insertion_support_cutoff: int) -> pl.DataFrame:
    schema = {
        "cds": pl.Utf8,
        "position": pl.Int64,
        "inserted_aa": pl.Utf8,
        "supporting_strains": pl.Int64,
        "in_usage_tables": pl.Utf8,
    }
    if frame.height == 0:
        return pl.DataFrame(schema=schema)

    return (
        frame.group_by(["cds", "position", "inserted_aa"])
        .agg(pl.len().alias("supporting_strains"))
        .with_columns(
            pl.when(pl.col("supporting_strains") >= insertion_support_cutoff)
            .then(pl.lit("included"))
            .otherwise(pl.lit("ignored"))
            .alias("in_usage_tables")
        )
        .select(["cds", "position", "inserted_aa", "supporting_strains", "in_usage_tables"])
    )


def _write_grouped_tsvs(result: pl.DataFrame, output_dir: Path, run_config: RunConfig) -> list[str]:
    output_dir.mkdir(parents=True, exist_ok=True)
    written_files: list[str] = []

    specs: list[tuple[str, list[pl.Expr], pl.Expr]] = []
    active_groupings = [grouping for grouping in run_config.groupings if grouping.metadata_column]
    for grouping in active_groupings:
        normalized = grouping.normalized_column
        if result[normalized].null_count() == result.height:
            continue
        other_group_columns = [
            pl.col(column).is_null()
            for column in GROUP_COLUMNS
            if column not in {normalized, "Year", "Month"}
        ]
        condition = pl.col(normalized).is_not_null()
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
                    pl.col("Year"),
                    pl.col("Month"),
                ],
                condition,
            )
        )
    year_month_condition = pl.col("Year").is_not_null() & pl.col("Month").is_not_null()
    for column in NORMALIZED_GROUP_COLUMNS:
        year_month_condition = year_month_condition & pl.col(column).is_null()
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
            year_month_condition,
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
    validation_report_path: Path | None = None,
    validation_summary_path: Path | None = None,
    virus: str = "sars-cov-2",
    metadata_path: Path | None = None,
    run_config_path: Path | None = None,
    insertion_support_cutoff: int = 10,
    group_by: tuple[str, ...] = (),
) -> dict[str, object]:
    files = _collect_parquet_files(parsed_root)
    if not files:
        raise FileNotFoundError(f"No parsed Parquet files found under {parsed_root}")
    if run_config_path and run_config_path.exists():
        run_config = load_run_config(run_config_path)
    elif metadata_path is not None:
        probe = read_metadata_tsv(metadata_path, n_rows=10)
        run_config = resolve_run_config(virus=virus, metadata_columns=probe.columns, group_by=group_by)
    else:
        run_config = resolve_run_config(virus=virus, metadata_columns=[], group_by=group_by)

    group_columns = [grouping.normalized_column for grouping in run_config.groupings if grouping.metadata_column]
    result: pl.DataFrame | None = None
    insertion_support_counts: pl.DataFrame | None = None
    result_keys = BASE_DIMS + GROUP_COLUMNS
    insertion_keys = BASE_DIMS

    for path in files:
        frame = _read_parsed_file(path)
        insertion_support_counts = _accumulate_counts(
            insertion_support_counts,
            frame.filter(pl.col("state") == STATE_INSERTION).select(BASE_DIMS + ["count"]),
            insertion_keys,
        )

        chunk_slices = [
            _aggregate_slice(frame, []),
            _aggregate_slice(frame, ["Year", "Month"]),
        ]
        for column in group_columns:
            # Drop rows where the grouping value is null: otherwise those rows
            # (group value null, Year/Month set) are indistinguishable from the
            # plain Year/Month totals slice above and would be double-counted in
            # the by_Year_month output.
            chunk_slices.append(
                _aggregate_slice(frame.filter(pl.col(column).is_not_null()), [column, "Year", "Month"])
            )
        chunk_result = _sum_counts(pl.concat(chunk_slices, how="vertical"), result_keys)
        result = _accumulate_counts(result, chunk_result, result_keys)

    if result is None:
        result = pl.DataFrame(schema={**PARSED_AGG_SCHEMA, "count": pl.Int64})

    supported_insertions = (
        pl.DataFrame(schema={column: PARSED_AGG_SCHEMA[column] for column in BASE_DIMS})
        if insertion_support_counts is None or insertion_support_counts.height == 0
        else insertion_support_counts.filter(pl.col("count") >= insertion_support_cutoff).select(BASE_DIMS)
    )
    if insertion_support_cutoff > 1:
        if supported_insertions.height == 0:
            result = result.filter(pl.col("state") != STATE_INSERTION)
        else:
            result = result.join(
                supported_insertions.with_columns(pl.lit(True).alias("_keep")),
                on=BASE_DIMS,
                how="left",
            ).filter(
                (pl.col("state") != STATE_INSERTION) | pl.col("_keep").fill_null(False)
            ).drop("_keep")
    collapsed = _collapse_for_output(result)

    if output_path.suffix == ".parquet":
        output_path.parent.mkdir(parents=True, exist_ok=True)
        collapsed.write_parquet(output_path)
        written_files = [str(output_path)]
        resolved_output = str(output_path)
        validation_result: dict[str, object] = {}
    else:
        written_files = _write_grouped_tsvs(collapsed, output_path, run_config)
        resolved_output = str(output_path)
        default_validation_root = output_path.parent
        validation_report_path = validation_report_path or default_validation_root / "codon_validation_report.csv"
        validation_summary_path = validation_summary_path or default_validation_root / "codon_validation_report_summary.csv"
        validation_result = validate_codon_tables(
            count_root=output_path,
            output_report_path=validation_report_path,
            output_summary_path=validation_summary_path,
            year_month_only=True,
        )
        written_files.extend([str(validation_report_path), str(validation_summary_path)])
    return {
        "rows_written": collapsed.height,
        "output_path": resolved_output,
        "input_files": len(files),
        "virus": run_config.virus,
        "insertion_support_cutoff": insertion_support_cutoff,
        "written_files": written_files,
        **validation_result,
    }


def aggregate_insertions(
    *,
    parsed_root: Path,
    output_path: Path,
    insertion_support_cutoff: int = 10,
) -> dict[str, object]:
    files = _collect_insertion_files(parsed_root)
    schema = {
        "strain": pl.Utf8,
        "cds": pl.Utf8,
        "position": pl.Int64,
        "inserted_aa": pl.Utf8,
        "inserted_nt": pl.Utf8,
    }
    if files:
        support_counts: pl.DataFrame | None = None
        total_rows = 0
        for path in files:
            frame = pl.read_csv(path, separator="\t", schema_overrides=schema).unique()
            total_rows += frame.height
            support_counts = _accumulate_counts(
                support_counts,
                frame.group_by(["cds", "position", "inserted_aa"]).agg(pl.len().alias("count")),
                ["cds", "position", "inserted_aa"],
            )
        support = (
            pl.DataFrame(
                schema={
                    "cds": pl.Utf8,
                    "position": pl.Int64,
                    "inserted_aa": pl.Utf8,
                    "supporting_strains": pl.Int64,
                    "in_usage_tables": pl.Utf8,
                }
            )
            if support_counts is None
            else support_counts.rename({"count": "supporting_strains"}).with_columns(
                pl.when(pl.col("supporting_strains") >= insertion_support_cutoff)
                .then(pl.lit("included"))
                .otherwise(pl.lit("ignored"))
                .alias("in_usage_tables")
            )
        )
    else:
        total_rows = 0
        support = pl.DataFrame(
            schema={
                "cds": pl.Utf8,
                "position": pl.Int64,
                "inserted_aa": pl.Utf8,
                "supporting_strains": pl.Int64,
                "in_usage_tables": pl.Utf8,
            }
        )

    output_path.parent.mkdir(parents=True, exist_ok=True)
    with output_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(
            [
                "strain",
                "cds",
                "position",
                "inserted_aa",
                "inserted_nt",
                "supporting_strains",
                "in_usage_tables",
            ]
        )
        if files:
            for path in files:
                frame = (
                    pl.read_csv(path, separator="\t", schema_overrides=schema)
                    .unique()
                    .join(support, on=["cds", "position", "inserted_aa"], how="left")
                    .sort(["strain", "cds", "position", "inserted_aa"])
                )
                for row in frame.iter_rows():
                    writer.writerow(row)
    return {
        "rows_written": total_rows,
        "output_path": str(output_path),
        "input_files": len(files),
        "insertion_support_cutoff": insertion_support_cutoff,
    }
