from __future__ import annotations

from pathlib import Path

import polars as pl

from covid_pipeline.aggregation import aggregate_insertions, aggregate_usage
from covid_pipeline.chunking import load_and_validate_metadata, partition_inputs
from covid_pipeline.gff import CDSAnnotation
from covid_pipeline.parser import _build_counts_for_sequence
from covid_pipeline.virus_config import parse_group_by, resolve_run_config, save_run_config


def test_sars_metadata_normalizes_default_group_columns(tmp_path: Path) -> None:
    metadata_path = tmp_path / "metadata.tsv"
    metadata_path.write_text(
        "\n".join(
            [
                "strain\tdate\tNextstrain_clade\tpango_lineage",
                "strain-1\t2024-01-15\t24A\tJN.1",
            ]
        ),
        encoding="utf-8",
    )

    run_config = resolve_run_config(
        virus="sars-cov-2",
        metadata_columns=["strain", "date", "Nextstrain_clade", "pango_lineage"],
    )
    frame = load_and_validate_metadata(metadata_path, run_config)

    row = frame.row(0, named=True)
    assert row["group_1"] == "24A"
    assert row["group_2"] == "JN.1"
    assert row["Year"] == "2024"
    assert row["Month"] == "01"


def test_rsv_metadata_resolves_subclade_and_genotype(tmp_path: Path) -> None:
    metadata_path = tmp_path / "metadata.tsv"
    metadata_path.write_text(
        "\n".join(
            [
                "strain\tdate\tsubclade\tgenotype",
                "strain-1\t2024-02\tA.D.1.1\tA",
            ]
        ),
        encoding="utf-8",
    )

    run_config = resolve_run_config(
        virus="rsv-a",
        metadata_columns=["strain", "date", "subclade", "genotype"],
    )
    frame = load_and_validate_metadata(metadata_path, run_config)

    row = frame.row(0, named=True)
    assert row["group_1"] == "A.D.1.1"
    assert row["group_2"] == "A"


def test_custom_group_by_uses_requested_metadata_columns() -> None:
    run_config = resolve_run_config(
        virus="rsv-a",
        metadata_columns=["accession", "date", "clade"],
        group_by=parse_group_by("clade"),
    )

    assert run_config.groupings[0].metadata_column == "clade"
    assert run_config.groupings[1].metadata_column is None


def test_missing_optional_group_columns_still_validates(tmp_path: Path) -> None:
    metadata_path = tmp_path / "metadata.tsv"
    metadata_path.write_text(
        "\n".join(
            [
                "strain\tdate",
                "strain-1\t2024-03-05",
            ]
        ),
        encoding="utf-8",
    )

    run_config = resolve_run_config(
        virus="rsv-b",
        metadata_columns=["strain", "date"],
    )
    frame = load_and_validate_metadata(metadata_path, run_config)

    row = frame.row(0, named=True)
    assert row["group_1"] is None
    assert row["group_2"] is None
    assert row["Year"] == "2024"
    assert row["Month"] == "03"


def test_accession_column_is_accepted_as_sequence_identifier(tmp_path: Path) -> None:
    metadata_path = tmp_path / "metadata.tsv"
    metadata_path.write_text(
        "\n".join(
            [
                "accession\tdate\tsubclade\tgenotype",
                "EPI_ISL_123\t2024-03-05\tA.D.1.1\tA",
            ]
        ),
        encoding="utf-8",
    )

    run_config = resolve_run_config(
        virus="rsv-a",
        metadata_columns=["accession", "date", "subclade", "genotype"],
    )
    frame = load_and_validate_metadata(metadata_path, run_config)

    row = frame.row(0, named=True)
    assert row["strain"] == "EPI_ISL_123"
    assert row["group_1"] == "A.D.1.1"
    assert row["group_2"] == "A"


def test_unknown_placeholder_date_is_retained_with_null_time_fields(tmp_path: Path) -> None:
    metadata_path = tmp_path / "metadata.tsv"
    metadata_path.write_text(
        "\n".join(
            [
                "accession\tdate\tsubclade\tgenotype",
                "PP_0018Y0K\tXXXX-XX-XX\tA.D.1.1\tA",
            ]
        ),
        encoding="utf-8",
    )

    run_config = resolve_run_config(
        virus="rsv-a",
        metadata_columns=["accession", "date", "subclade", "genotype"],
    )
    frame = load_and_validate_metadata(metadata_path, run_config)

    row = frame.row(0, named=True)
    assert row["strain"] == "PP_0018Y0K"
    assert row["Year"] == "Unknown"
    assert row["Month"] == "Unknown"


def test_year_only_and_unknown_month_dates_are_retained(tmp_path: Path) -> None:
    metadata_path = tmp_path / "metadata.tsv"
    metadata_path.write_text(
        "\n".join(
            [
                "accession\tdate\tsubclade\tgenotype",
                "PP_0018Y0K\t2000\tA.D.1.1\tA",
                "PP_0018Y0K2\t2000-XX-XX\tA.D.1.1\tA",
            ]
        ),
        encoding="utf-8",
    )

    run_config = resolve_run_config(
        virus="rsv-a",
        metadata_columns=["accession", "date", "subclade", "genotype"],
    )
    frame = load_and_validate_metadata(metadata_path, run_config)

    row1 = frame.row(0, named=True)
    row2 = frame.row(1, named=True)
    assert row1["Year"] == "2000"
    assert row1["Month"] == "Unknown"
    assert row2["Year"] == "2000"
    assert row2["Month"] == "Unknown"


def test_fully_unknown_date_is_retained_as_unknown_year_and_month(tmp_path: Path) -> None:
    metadata_path = tmp_path / "metadata.tsv"
    metadata_path.write_text(
        "\n".join(
            [
                "accession\tdate\tsubclade\tgenotype",
                "PP_0018Y0K\tXXXX-XX-XX\tA.D.1.1\tA",
            ]
        ),
        encoding="utf-8",
    )

    run_config = resolve_run_config(
        virus="rsv-a",
        metadata_columns=["accession", "date", "subclade", "genotype"],
    )
    frame = load_and_validate_metadata(metadata_path, run_config)

    row = frame.row(0, named=True)
    assert row["Year"] == "Unknown"
    assert row["Month"] == "Unknown"


def test_aggregate_usage_writes_available_group_outputs(tmp_path: Path) -> None:
    parsed_root = tmp_path / "parsed"
    parsed_root.mkdir()
    output_root = tmp_path / "out"
    run_config_path = tmp_path / "run_config.json"

    run_config = resolve_run_config(
        virus="rsv-a",
        metadata_columns=["strain", "date", "subclade"],
    )
    save_run_config(run_config_path, run_config)

    frame = pl.DataFrame(
        [
            {
                "cds": "F",
                "position": "F:1",
                "aa": "A",
                "codon": "GCT",
                "state": "OBSERVED",
                "group_1": "A.D.1.1",
                "group_2": None,
                "Year": "2024",
                "Month": "01",
                "count": 2,
            },
            {
                "cds": "F",
                "position": "F:1",
                "aa": "A",
                "codon": "GCT",
                "state": "OBSERVED",
                "group_1": None,
                "group_2": None,
                "Year": "2024",
                "Month": "01",
                "count": 2,
            },
        ]
    )
    frame.write_parquet(parsed_root / "chunk_000001.parquet")

    result = aggregate_usage(
        parsed_root=parsed_root,
        output_path=output_root,
        run_config_path=run_config_path,
    )

    written = {Path(path).name for path in result["written_files"]}
    assert "usage_F_by_subclade.tsv" in written
    assert "usage_F_by_Year_month.tsv" in written
    assert "usage_F_by_genotype.tsv" not in written
    subclade_output = (output_root / "usage_F_by_subclade.tsv").read_text(encoding="utf-8")
    assert "subclade\tYear\tMonth" in subclade_output
    assert "A.D.1.1\t2024\t01" in subclade_output


def test_aggregate_usage_handles_single_group_factor_with_null_trailing_groups(tmp_path: Path) -> None:
    parsed_root = tmp_path / "parsed"
    parsed_root.mkdir()
    output_root = tmp_path / "out"
    run_config_path = tmp_path / "run_config.json"

    run_config = resolve_run_config(
        virus="rsv-a",
        metadata_columns=["strain", "date", "subclade"],
        group_by=parse_group_by("subclade"),
    )
    save_run_config(run_config_path, run_config)

    pl.DataFrame(
        [
            {
                "cds": "G",
                "position": "G:5",
                "aa": "A",
                "codon": "GCT",
                "state": "OBSERVED",
                "group_1": "A.3.1",
                "group_2": None,
                "group_3": None,
                "group_4": None,
                "Year": "2024",
                "Month": "01",
                "count": 5,
            }
        ]
    ).write_parquet(parsed_root / "chunk_000001.parquet")

    result = aggregate_usage(
        parsed_root=parsed_root,
        output_path=output_root,
        run_config_path=run_config_path,
    )

    assert "usage_G_by_subclade.tsv" in {Path(path).name for path in result["written_files"]}


def test_low_support_insertions_are_filtered_from_usage_outputs(tmp_path: Path) -> None:
    parsed_root = tmp_path / "parsed"
    parsed_root.mkdir()
    output_root = tmp_path / "out"
    run_config_path = tmp_path / "run_config.json"

    run_config = resolve_run_config(
        virus="rsv-a",
        metadata_columns=["strain", "date", "subclade"],
    )
    save_run_config(run_config_path, run_config)

    frame = pl.DataFrame(
        [
            {
                "cds": "G",
                "position": "G:239+1",
                "aa": "R",
                "codon": "NA",
                "state": "INSERTION",
                "group_1": "A.3.1",
                "group_2": None,
                "Year": "2024",
                "Month": "01",
                "count": 2,
            },
            {
                "cds": "G",
                "position": "G:5",
                "aa": "A",
                "codon": "GCT",
                "state": "OBSERVED",
                "group_1": "A.3.1",
                "group_2": None,
                "Year": "2024",
                "Month": "01",
                "count": 20,
            },
        ]
    )
    frame.write_parquet(parsed_root / "chunk_000001.parquet")

    result = aggregate_usage(
        parsed_root=parsed_root,
        output_path=output_root,
        run_config_path=run_config_path,
        insertion_support_cutoff=10,
    )

    subclade_output = (output_root / "usage_G_by_subclade.tsv").read_text(encoding="utf-8")
    assert "G:239+1" not in subclade_output
    assert "G:5" in subclade_output
    assert result["insertion_support_cutoff"] == 10


def test_partition_inputs_matches_accession_to_descriptive_fasta_header() -> None:
    metadata = pl.DataFrame(
        [
            {
                "strain": "EPI_ISL_123456",
                "date": "2024-03-05",
                "Year": 2024,
                "Month": 3,
                "group_1": "A.D.1.1",
                "group_2": "A",
            }
        ]
    )
    records = [
        {
            "strain": "EPI_ISL_123456 RSV-A isolate something descriptive",
        }
    ]

    _matched_records, cleaned_metadata, unmatched_records, excluded_metadata = partition_inputs(records, metadata)

    assert unmatched_records == []
    assert excluded_metadata.height == 0
    assert (
        cleaned_metadata.row(0, named=True)["strain"]
        == "EPI_ISL_123456 RSV-A isolate something descriptive"
    )


def test_aggregate_insertions_writes_merged_sequence_table(tmp_path: Path) -> None:
    parsed_root = tmp_path / "parsed"
    parsed_root.mkdir()
    output_path = tmp_path / "sequences_with_insertions.tsv"

    (parsed_root / "chunk_000001.insertions.tsv").write_text(
        "\n".join(
            [
                "strain\tcds\tposition\tinserted_aa\tinserted_nt",
                "seq1\tF\t10\tA\tGCT",
                "seq2\tG\t20\tPQ\tCCACAA",
            ]
        ),
        encoding="utf-8",
    )
    # A different strain in another chunk carrying the same insertion: support is a
    # count of distinct supporting strains, so F:10 reaches the cutoff of 2.
    (parsed_root / "chunk_000002.insertions.tsv").write_text(
        "\n".join(
            [
                "strain\tcds\tposition\tinserted_aa\tinserted_nt",
                "seq3\tF\t10\tA\tGCT",
            ]
        ),
        encoding="utf-8",
    )

    result = aggregate_insertions(
        parsed_root=parsed_root,
        output_path=output_path,
        insertion_support_cutoff=2,
    )

    assert result["rows_written"] == 3
    written = output_path.read_text(encoding="utf-8")
    assert "seq1\tF\t10\tA\tGCT\t2\tincluded" in written
    assert "seq3\tF\t10\tA\tGCT\t2\tincluded" in written
    assert "seq2\tG\t20\tPQ\tCCACAA\t1\tignored" in written
    assert result["insertion_support_cutoff"] == 2


def test_aggregate_insertions_deduplicates_repeated_strain_rows(tmp_path: Path) -> None:
    """The same strain seen in two chunks is one supporting strain, not two."""
    parsed_root = tmp_path / "parsed"
    parsed_root.mkdir()
    output_path = tmp_path / "sequences_with_insertions.tsv"
    row = "strain\tcds\tposition\tinserted_aa\tinserted_nt\nseq1\tF\t10\tA\tGCT"
    (parsed_root / "chunk_000001.insertions.tsv").write_text(row, encoding="utf-8")
    (parsed_root / "chunk_000002.insertions.tsv").write_text(row, encoding="utf-8")

    result = aggregate_insertions(
        parsed_root=parsed_root,
        output_path=output_path,
        insertion_support_cutoff=2,
    )

    assert result["rows_written"] == 1
    assert "seq1\tF\t10\tA\tGCT\t1\tignored" in output_path.read_text(encoding="utf-8")


def test_terminal_gap_positions_are_ignored_but_internal_deletions_are_counted() -> None:
    metadata = {
        "group_1": "A.D.1.1",
        "group_2": "A",
        "group_3": None,
        "group_4": None,
        "Year": "2024",
        "Month": "01",
    }
    annotation = CDSAnnotation(name="F", strand="+", segments=((1, 12),))
    annotations = {"F": annotation}

    # Only the single real residue is inside the observed core; the flanking gaps are
    # terminal incompleteness and are dropped.
    counts, _ = _build_counts_for_sequence(
        aligned_nt="GCTGCTGCTGCT",
        strain="seq1",
        metadata=metadata,
        record={"seqName": "seq1"},
        annotations=annotations,
        translations={"F": {"seq1": "--A-"}},
    )

    assert counts.total() == 1
    observed_row = next(iter(counts))
    assert observed_row[1] == "F:3"
    assert observed_row[2] == "A"

    # A gap flanked by real residues is an internal deletion and is retained.
    internal_del_counts, _ = _build_counts_for_sequence(
        aligned_nt="GCTGCTGCT",
        strain="seq1",
        metadata=metadata,
        record={"seqName": "seq1"},
        annotations={"F": CDSAnnotation(name="F", strand="+", segments=((1, 9),))},
        translations={"F": {"seq1": "A-A"}},
    )

    assert any(row[1] == "F:2" and row[2] == "DEL" for row in internal_del_counts)
