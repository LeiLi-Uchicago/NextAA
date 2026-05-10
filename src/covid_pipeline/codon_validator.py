from __future__ import annotations

import csv
import re
from collections import Counter
from pathlib import Path

from .codon_recovery import validation_category_for

REPORT_COLUMNS = [
    "SourceTable",
    "Protein",
    "Position",
    "AA",
    "Codon",
    "Count",
    "Year",
    "Month",
    "Grouping",
    "GroupingValue",
    "issue",
]
SUMMARY_COLUMNS = ["Protein", "issue", "Count"]
VALID_PREFIXES = ("valid_",)
YEAR_MONTH_RE = re.compile(r"^usage_(?P<protein>.+)_by_Year_month\.tsv$")
LEGACY_YEAR_MONTH_RE = re.compile(r"^aa_usage_by_Year_Month\.csv$")


def _read_table(path: Path) -> list[dict[str, str]]:
    delimiter = "\t" if path.suffix.lower() == ".tsv" else ","
    with path.open("r", encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter=delimiter))


def _protein_from_path(path: Path, row: dict[str, str]) -> str:
    if row.get("Protein"):
        return row["Protein"]
    match = YEAR_MONTH_RE.match(path.name)
    if match:
        return match.group("protein")
    position = row.get("position") or row.get("Position") or ""
    if ":" in position:
        return position.split(":", 1)[0]
    return path.parent.name


def _find_year_month_tables(count_root: Path) -> list[Path]:
    flat = sorted(path for path in count_root.glob("usage_*_by_Year_month.tsv") if path.is_file())
    if flat:
        return flat
    return sorted(
        path
        for path in count_root.rglob("aa_usage_by_Year_Month.csv")
        if path.is_file()
    )


def _find_legacy_preferred_tables(count_root: Path) -> list[Path]:
    flat = sorted(path for path in count_root.glob("usage_*_by_*.tsv") if path.is_file())
    if flat:
        by_protein: dict[str, list[Path]] = {}
        for path in flat:
            match = re.match(r"^usage_(?P<protein>.+)_by_.+\.tsv$", path.name)
            protein = match.group("protein") if match else path.name
            by_protein.setdefault(protein, []).append(path)
        tables: list[Path] = []
        for paths in by_protein.values():
            preferred = [path for path in paths if not YEAR_MONTH_RE.match(path.name)]
            tables.append((preferred or paths)[0])
        return sorted(tables)

    tables: list[Path] = []
    for protein_dir in sorted(path for path in count_root.iterdir() if path.is_dir()):
        candidates = sorted(path for path in protein_dir.glob("aa_usage_by_*.csv") if path.is_file())
        preferred = [path for path in candidates if not LEGACY_YEAR_MONTH_RE.match(path.name)]
        if preferred:
            tables.append(preferred[0])
        elif candidates:
            tables.append(candidates[0])
    if tables:
        return tables
    return sorted(path for path in count_root.rglob("aa_usage_by_*.csv") if path.is_file())


def _row_value(row: dict[str, str], *names: str, default: str = "") -> str:
    for name in names:
        if name in row and row[name] is not None:
            return row[name]
    return default


def _grouping_for_row(row: dict[str, str]) -> tuple[str, str]:
    reserved = {
        "Protein",
        "Position",
        "position",
        "AminoAcid",
        "aa",
        "Codon",
        "codon",
        "CodonStatus",
        "Count",
        "count",
        "Year",
        "Month",
    }
    for key, value in row.items():
        if key not in reserved:
            return key, value
    return "", ""


def _issue_for_row(aa: str, codon: str, codon_status: str) -> str:
    expected_status, issue = validation_category_for(aa, codon)
    if codon_status and codon_status == "codon_unavailable" and codon.upper() not in {"NA", ""}:
        return "status_conflict_codon_unavailable"
    if codon_status and codon_status == "deletion" and codon.upper() != "DEL":
        return "status_conflict_deletion"
    return issue


def validate_codon_tables(
    *,
    count_root: Path,
    output_report_path: Path,
    output_summary_path: Path,
    year_month_only: bool = False,
) -> dict[str, object]:
    tables = _find_year_month_tables(count_root) if year_month_only else _find_legacy_preferred_tables(count_root)
    report_rows: list[dict[str, str]] = []
    summary_counts: Counter[tuple[str, str]] = Counter()
    proteins: set[str] = set()
    rows_validated = 0

    for table in tables:
        grouping = ""
        grouping_value = ""
        for row in _read_table(table):
            protein = _protein_from_path(table, row)
            proteins.add(protein)
            position = _row_value(row, "position", "Position")
            aa = _row_value(row, "aa", "AminoAcid").upper()
            codon = _row_value(row, "codon", "Codon", default="NA").upper()
            count_text = _row_value(row, "count", "Count", default="1")
            codon_status = _row_value(row, "CodonStatus")
            grouping, grouping_value = _grouping_for_row(row)
            try:
                count = int(count_text)
            except ValueError:
                count = 1
                count_text = "1"
            issue = _issue_for_row(aa, codon, codon_status)
            rows_validated += 1
            summary_counts[(protein, issue)] += count
            if not issue.startswith(VALID_PREFIXES):
                report_rows.append(
                    {
                        "SourceTable": table.name,
                        "Protein": protein,
                        "Position": position,
                        "AA": aa,
                        "Codon": codon,
                        "Count": count_text,
                        "Year": _row_value(row, "Year"),
                        "Month": _row_value(row, "Month"),
                        "Grouping": grouping,
                        "GroupingValue": grouping_value,
                        "issue": issue,
                    }
                )

    output_report_path.parent.mkdir(parents=True, exist_ok=True)
    with output_report_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=REPORT_COLUMNS)
        writer.writeheader()
        writer.writerows(report_rows)

    output_summary_path.parent.mkdir(parents=True, exist_ok=True)
    with output_summary_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=SUMMARY_COLUMNS)
        writer.writeheader()
        for (protein, issue), count in sorted(summary_counts.items()):
            writer.writerow({"Protein": protein, "issue": issue, "Count": count})

    return {
        "proteins_processed": len(proteins),
        "rows_validated": rows_validated,
        "report_rows_written": len(report_rows),
        "output_report_path": str(output_report_path),
        "output_summary_path": str(output_summary_path),
    }
