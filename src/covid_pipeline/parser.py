from __future__ import annotations

import json
import re
import sys
import time
from collections import Counter, defaultdict
from dataclasses import dataclass
from pathlib import Path

import polars as pl

from .chunking import load_and_validate_metadata, read_metadata_tsv
from .constants import (
    STATE_AMBIGUOUS,
    STATE_DELETION,
    STATE_FRAMESHIFT,
    STATE_INSERTION,
    STATE_MISSING,
    STATE_OBSERVED,
)
from .codon_recovery import CodonMapping, recover_codons_for_aa_sequence
from .gff import CDSAnnotation, load_cds_annotations
from .io_utils import read_fasta_map, should_ignore_path
from .manifest import current_timestamp, load_manifest, save_manifest
from .virus_config import NORMALIZED_GROUP_COLUMNS, load_run_config, resolve_run_config

AA_SUB_RE = re.compile(r"^(?P<cds>[^:]+):(?P<ref>[A-Z*])(?P<pos>\d+)(?P<alt>[A-Z*])$")
AA_DEL_RE = re.compile(r"^(?P<cds>[^:]+):(?P<start>\d+)(?:-(?P<end>\d+))?$")
AA_INS_RE = re.compile(r"^(?P<cds>[^:]+):(?P<pos>\d+):(?P<ins>[A-Z*]+)$")
AA_RANGE_RE = re.compile(r"^(?P<cds>[^:]+):(?P<start>\d+)(?:-(?P<end>\d+))?$")
NUC_INS_RE = re.compile(r"^(?P<pos>\d+):(?P<ins>[A-Z-]+)$")
PARSED_CHUNK_SCHEMA = {
    "cds": pl.Utf8,
    "position": pl.Utf8,
    "aa": pl.Utf8,
    "codon": pl.Utf8,
    "state": pl.Utf8,
    "Year": pl.Utf8,
    "Month": pl.Utf8,
    "count": pl.Int64,
}
for column in NORMALIZED_GROUP_COLUMNS:
    PARSED_CHUNK_SCHEMA[column] = pl.Utf8


@dataclass(frozen=True)
class InsertionEvent:
    cds: str
    pos: int
    sequence: str


def _load_ndjson(path: Path) -> dict[str, dict]:
    records: dict[str, dict] = {}
    with path.open("r", encoding="utf-8") as handle:
        for raw_line in handle:
            line = raw_line.strip()
            if not line:
                continue
            record = json.loads(line)
            key = record.get("seqName") or record.get("name") or record.get("seq_name")
            if not key:
                raise ValueError(f"Unable to determine sequence name from NDJSON record: {record}")
            records[key] = record
    return records


def _load_translations(translations_dir: Path) -> dict[str, dict[str, str]]:
    translations: dict[str, dict[str, str]] = {}
    for path in sorted(translations_dir.iterdir()):
        if path.is_dir() or should_ignore_path(path):
            continue
        cds_name = path.stem
        translations[cds_name] = read_fasta_map(path)
    if not translations:
        raise ValueError(f"No translation FASTA files found in {translations_dir}")
    return translations


def _parse_position_strings(values: object) -> set[int]:
    positions: set[int] = set()
    if not values:
        return positions
    if isinstance(values, str):
        values = [values]
    for value in values:
        if isinstance(value, dict):
            start = value.get("begin") or value.get("start") or value.get("pos")
            end = value.get("end") or start
            if start is None:
                continue
            positions.update(range(int(start), int(end) + 1))
            continue
        match = AA_DEL_RE.match(str(value))
        if match:
            start = int(match.group("start"))
            end = int(match.group("end") or start)
            positions.update(range(start, end + 1))
    return positions


def _parse_unknown_ranges(values: object) -> dict[str, set[int]]:
    result: dict[str, set[int]] = defaultdict(set)
    if not values:
        return result
    if isinstance(values, str):
        values = [values]
    for value in values:
        if isinstance(value, dict):
            cds = value.get("gene") or value.get("cdsName") or value.get("name")
            start = value.get("begin") or value.get("start") or value.get("pos")
            end = value.get("end") or start
            if cds and start is not None:
                result[str(cds)].update(range(int(start), int(end) + 1))
            continue
        match = AA_RANGE_RE.match(str(value))
        if match:
            start = int(match.group("start"))
            end = int(match.group("end") or start)
            result[match.group("cds")].update(range(start, end + 1))
    return result


def _parse_named_half_open_ranges(values: object) -> dict[str, set[int]]:
    result: dict[str, set[int]] = defaultdict(set)
    if not isinstance(values, dict):
        return result
    for cds, ranges in values.items():
        if not cds or not ranges:
            continue
        items = ranges if isinstance(ranges, list) else [ranges]
        for value in items:
            if not isinstance(value, dict):
                continue
            begin = value.get("begin")
            end = value.get("end")
            if begin is None or end is None:
                continue
            start_pos = int(begin) + 1
            end_pos = int(end)
            if end_pos >= start_pos:
                result[str(cds)].update(range(start_pos, end_pos + 1))
    return result


def _parse_aa_insertions(values: object) -> list[InsertionEvent]:
    result: list[InsertionEvent] = []
    if not values:
        return result
    if isinstance(values, str):
        values = [values]
    for value in values:
        if isinstance(value, dict):
            cds = value.get("cds") or value.get("gene") or value.get("cdsName") or value.get("name")
            pos = value.get("pos") or value.get("position")
            ins = value.get("ins") or value.get("query") or value.get("value")
            if cds and pos is not None and ins:
                result.append(InsertionEvent(str(cds), int(pos), str(ins)))
            continue
        match = AA_INS_RE.match(str(value))
        if match:
            result.append(
                InsertionEvent(
                    cds=match.group("cds"),
                    pos=int(match.group("pos")),
                    sequence=match.group("ins"),
                )
            )
    return result


def _parse_frameshifts(values: object) -> dict[str, set[int]]:
    result: dict[str, set[int]] = defaultdict(set)
    if not values:
        return result
    if isinstance(values, str):
        values = [values]
    for value in values:
        if isinstance(value, dict):
            cds = value.get("gene") or value.get("cdsName") or value.get("name")
            codon_range = value.get("codonRange") or {}
            start = codon_range.get("begin") or value.get("begin") or value.get("start")
            end = codon_range.get("end") or value.get("end") or start
            if cds and start is not None:
                result[str(cds)].update(range(int(start), int(end) + 1))
            continue
        match = AA_RANGE_RE.match(str(value))
        if match:
            start = int(match.group("start"))
            end = int(match.group("end") or start)
            result[match.group("cds")].update(range(start, end + 1))
    return result


def _parse_nuc_insertions(values: object) -> list[tuple[int, str]]:
    result: list[tuple[int, str]] = []
    if not values:
        return result
    if isinstance(values, str):
        values = [values]
    for value in values:
        if isinstance(value, dict):
            pos = value.get("pos") or value.get("position")
            ins = value.get("ins") or value.get("value")
            if pos is not None and ins:
                result.append((int(pos), str(ins)))
            continue
        match = NUC_INS_RE.match(str(value))
        if match:
            result.append((int(match.group("pos")), match.group("ins")))
    return result


def _position_label(cds: str, position: int) -> str:
    return f"{cds}:{position}"


def _insertion_label(cds: str, position: int, offset: int) -> str:
    return f"{cds}:{position}+{offset}"


def _terminal_gap_positions(sequence: str) -> set[int]:
    positions: set[int] = set()

    left = 0
    while left < len(sequence) and sequence[left] == "-":
        positions.add(left + 1)
        left += 1

    right = len(sequence) - 1
    while right >= left and sequence[right] == "-":
        positions.add(right + 1)
        right -= 1

    return positions


def _extract_codon(aligned_nt: str, annotation: CDSAnnotation, aa_position: int) -> str:
    cds_positions = annotation.positions
    start = (aa_position - 1) * 3
    codon_positions = cds_positions[start : start + 3]
    if len(codon_positions) < 3:
        return "NA"
    bases = []
    for position in codon_positions:
        base = aligned_nt[position - 1]
        bases.append(base)
    codon = "".join(bases)
    if "-" in codon:
        return STATE_DELETION
    if any(base.upper() not in {"A", "C", "G", "T"} for base in codon):
        return "NA"
    return codon.upper()


def _nuc_insertions_by_cds(
    nuc_insertions: list[tuple[int, str]], annotations: dict[str, CDSAnnotation]
) -> dict[tuple[str, int], str]:
    by_site: dict[tuple[str, int], str] = {}
    for genome_position, inserted_nt in nuc_insertions:
        for cds_name, annotation in annotations.items():
            cds_positions = annotation.positions
            if genome_position not in cds_positions:
                continue
            bases_before = sum(1 for value in cds_positions if value <= genome_position)
            aa_position = bases_before // 3
            if aa_position <= 0:
                continue
            by_site[(cds_name, aa_position)] = inserted_nt.upper()
    return by_site


def _row(
    *,
    cds: str,
    position: str,
    aa: str,
    codon: str,
    state: str,
    metadata: dict[str, object],
) -> tuple[object, ...]:
    values: list[object] = [
        cds,
        position,
        aa,
        codon,
        state,
    ]
    values.extend(metadata[column] for column in NORMALIZED_GROUP_COLUMNS)
    values.extend([metadata["Year"], metadata["Month"]])
    return tuple(values)


def _build_counts_for_sequence(
    *,
    raw_nt: str,
    strain: str,
    metadata: dict[str, object],
    record: dict,
    annotations: dict[str, CDSAnnotation],
    translations: dict[str, dict[str, str]],
) -> tuple[Counter[tuple[object, ...]], list[dict[str, object]]]:
    aa_deletions = {
        cds: positions
        for cds, positions in _parse_unknown_ranges(record.get("aaDeletions")).items()
    }
    aa_unknown = _parse_unknown_ranges(
        record.get("unknownAaRanges") or record.get("aaUnknownRanges") or record.get("unknown_ranges")
    )
    aa_unsequenced = _parse_named_half_open_ranges(record.get("aaUnsequencedRanges"))
    aa_frameshifts = _parse_frameshifts(record.get("frameShifts") or record.get("aaFrameShifts"))
    aa_insertions = _parse_aa_insertions(record.get("aaInsertions"))
    nuc_insertions = _nuc_insertions_by_cds(_parse_nuc_insertions(record.get("insertions")), annotations)

    counts: Counter[tuple[object, ...]] = Counter()
    validation_rows: list[dict[str, object]] = []
    for cds, sequence_map in translations.items():
        seq_name = record.get("seqName") or record.get("name") or record.get("seq_name")
        if seq_name not in sequence_map or cds not in annotations:
            continue
        aa_sequence = sequence_map[seq_name]
        codon_recovery = recover_codons_for_aa_sequence(raw_nt, aa_sequence)
        recovered_by_position: dict[int, CodonMapping] = {
            mapping.aa_position: mapping for mapping in codon_recovery.codons
        }
        for mapping in codon_recovery.codons:
            validation_rows.append(
                {
                    "strain": strain,
                    "cds": cds,
                    "position": _position_label(cds, mapping.aa_position),
                    "aa": mapping.aa,
                    "codon": mapping.codon,
                    "codon_status": mapping.codon_status,
                    "validation_category": mapping.validation_category,
                    "recovery_method": codon_recovery.method,
                    "orientation": codon_recovery.orientation,
                    "frame": codon_recovery.frame,
                }
            )
        terminal_gap_positions = _terminal_gap_positions(aa_sequence)
        for index, residue in enumerate(aa_sequence, start=1):
            if index in terminal_gap_positions:
                continue
            position = _position_label(cds, index)
            if index in aa_frameshifts.get(cds, set()):
                counts.update(
                    [
                        _row(
                            cds=cds,
                            position=position,
                            aa=STATE_FRAMESHIFT,
                            codon="NA",
                            state=STATE_FRAMESHIFT,
                            metadata=metadata,
                        )
                    ]
                )
                continue
            if index in aa_unknown.get(cds, set()):
                counts.update(
                    [
                        _row(
                            cds=cds,
                            position=position,
                            aa=STATE_MISSING,
                            codon="NA",
                            state=STATE_MISSING,
                            metadata=metadata,
                        )
                    ]
                )
                continue
            if index in aa_unsequenced.get(cds, set()):
                counts.update(
                    [
                        _row(
                            cds=cds,
                            position=position,
                            aa=STATE_MISSING,
                            codon="NA",
                            state=STATE_MISSING,
                            metadata=metadata,
                        )
                    ]
                )
                continue
            if index in aa_deletions.get(cds, set()) or residue == "-":
                counts.update(
                    [
                        _row(
                            cds=cds,
                            position=position,
                            aa=STATE_DELETION,
                            codon=STATE_DELETION,
                            state=STATE_DELETION,
                            metadata=metadata,
                        )
                    ]
                )
                continue
            codon = recovered_by_position.get(index).codon if index in recovered_by_position else "NA"
            if residue == "X" or codon == "NA":
                counts.update(
                    [
                        _row(
                            cds=cds,
                            position=position,
                            aa=STATE_AMBIGUOUS if residue == "X" else residue,
                            codon=codon,
                            state=STATE_AMBIGUOUS if residue == "X" else STATE_OBSERVED,
                            metadata=metadata,
                        )
                    ]
                )
                continue
            counts.update(
                [
                    _row(
                        cds=cds,
                        position=position,
                        aa=residue,
                        codon=codon,
                        state=STATE_OBSERVED,
                        metadata=metadata,
                    )
                ]
            )

    for insertion in aa_insertions:
        inserted_nt = nuc_insertions.get((insertion.cds, insertion.pos), "")
        codons = [
            inserted_nt[index : index + 3]
            for index in range(0, len(inserted_nt), 3)
            if len(inserted_nt[index : index + 3]) == 3
        ]
        for offset, residue in enumerate(insertion.sequence, start=1):
            codon = codons[offset - 1] if offset <= len(codons) else "NA"
            counts.update(
                [
                    _row(
                        cds=insertion.cds,
                        position=_insertion_label(insertion.cds, insertion.pos, offset),
                        aa=residue,
                        codon=codon,
                        state=STATE_INSERTION,
                        metadata=metadata,
                    )
                ]
            )
    return counts, validation_rows


def _build_insertions_for_sequence(
    *,
    strain: str,
    record: dict,
    annotations: dict[str, CDSAnnotation],
) -> list[dict[str, object]]:
    aa_insertions = _parse_aa_insertions(record.get("aaInsertions"))
    nuc_insertions = _nuc_insertions_by_cds(_parse_nuc_insertions(record.get("insertions")), annotations)

    rows: list[dict[str, object]] = []
    for insertion in aa_insertions:
        rows.append(
            {
                "strain": strain,
                "cds": insertion.cds,
                "position": insertion.pos,
                "inserted_aa": insertion.sequence,
                "inserted_nt": nuc_insertions.get((insertion.cds, insertion.pos)),
            }
        )
    return rows


def parse_chunk_outputs(
    *,
    aligned_fasta_path: Path,
    raw_fasta_path: Path | None = None,
    ndjson_path: Path,
    translations_dir: Path,
    metadata_path: Path,
    dataset_path: Path,
    output_parquet_path: Path,
    output_insertions_path: Path | None = None,
    virus: str = "sars-cov-2",
    run_config_path: Path | None = None,
    manifest_path: Path | None = None,
    chunk_id: str | None = None,
    verbose: bool = False,
    progress_every: int = 100,
) -> dict[str, object]:
    run_config = (
        load_run_config(run_config_path)
        if run_config_path and run_config_path.exists()
        else resolve_run_config(virus=virus, metadata_columns=read_metadata_tsv(metadata_path, n_rows=10).columns)
    )
    metadata = load_and_validate_metadata(metadata_path, run_config)
    metadata_map = {row["strain"]: row for row in metadata.iter_rows(named=True)}
    annotations = load_cds_annotations(dataset_path)
    aligned_nt = read_fasta_map(aligned_fasta_path)
    raw_nt = read_fasta_map(raw_fasta_path) if raw_fasta_path else aligned_nt
    records = _load_ndjson(ndjson_path)
    translations = _load_translations(translations_dir)

    counts: Counter[tuple[object, ...]] = Counter()
    validation_rows: list[dict[str, object]] = []
    insertion_rows: list[dict[str, object]] = []
    total = len(aligned_nt)
    start_time = time.time()
    for index, (strain, sequence) in enumerate(aligned_nt.items(), start=1):
        if strain not in metadata_map:
            raise ValueError(f"Aligned FASTA strain {strain} missing from metadata")
        if strain not in raw_nt:
            raise ValueError(f"Aligned FASTA strain {strain} missing from raw FASTA")
        record = records.get(strain, {})
        record.setdefault("seqName", strain)
        sequence_counts, sequence_validation_rows = _build_counts_for_sequence(
            raw_nt=raw_nt[strain],
            strain=strain,
            metadata=metadata_map[strain],
            record=record,
            annotations=annotations,
            translations=translations,
        )
        counts.update(sequence_counts)
        validation_rows.extend(sequence_validation_rows)
        insertion_rows.extend(
            _build_insertions_for_sequence(
                strain=strain,
                record=record,
                annotations=annotations,
            )
        )
        if verbose and (index == 1 or index % progress_every == 0 or index == total):
            elapsed = time.time() - start_time
            rate = index / elapsed if elapsed > 0 else 0.0
            sys.stderr.write(
                f"[parse-chunk] processed {index}/{total} sequences "
                f"({index / total:.1%}) in {elapsed:.1f}s, "
                f"{rate:.1f} seq/s, unique rows={len(counts)}\n"
            )
            sys.stderr.flush()

    rows = [
        {
            "cds": key[0],
            "position": key[1],
            "aa": key[2],
            "codon": key[3],
            "state": key[4],
            **{column: key[5 + index] for index, column in enumerate(NORMALIZED_GROUP_COLUMNS)},
            "Year": key[5 + len(NORMALIZED_GROUP_COLUMNS)],
            "Month": key[6 + len(NORMALIZED_GROUP_COLUMNS)],
            "count": value,
        }
        for key, value in counts.items()
    ]
    frame = pl.DataFrame(rows, schema=PARSED_CHUNK_SCHEMA)
    output_parquet_path.parent.mkdir(parents=True, exist_ok=True)
    frame.write_parquet(output_parquet_path)
    output_insertions_path = output_insertions_path or output_parquet_path.with_suffix(".insertions.tsv")
    insertions_frame = pl.DataFrame(
        insertion_rows,
        schema={
            "strain": pl.Utf8,
            "cds": pl.Utf8,
            "position": pl.Int64,
            "inserted_aa": pl.Utf8,
            "inserted_nt": pl.Utf8,
        },
    )
    insertions_frame.write_csv(output_insertions_path, separator="\t")
    elapsed = time.time() - start_time
    if verbose:
        sys.stderr.write(
            f"[parse-chunk] wrote {frame.height} aggregated rows for {total} sequences "
            f"to {output_parquet_path} and {insertions_frame.height} insertion rows "
            f"to {output_insertions_path} in {elapsed:.1f}s\n"
        )
        sys.stderr.flush()

    if manifest_path and manifest_path.exists():
        manifest = load_manifest(manifest_path)
        processed = list(aligned_nt.keys())
        condition = pl.col("strain").is_in(processed)
        if chunk_id:
            condition = condition & (pl.col("chunk_id") == chunk_id)
        updates = manifest.with_columns(
            pl.when(condition)
            .then(pl.lit("parsed"))
            .otherwise(pl.col("status"))
            .alias("status"),
            pl.when(condition)
            .then(pl.lit(current_timestamp()))
            .otherwise(pl.col("processed_at"))
            .alias("processed_at"),
        )
        if chunk_id:
            updates = updates.with_columns(
                pl.when(condition)
                .then(pl.lit(chunk_id))
                .otherwise(pl.col("chunk_id"))
                .alias("chunk_id")
            )
        save_manifest(manifest_path, updates)

    return {
        "rows_written": frame.height,
        "strains_processed": len(aligned_nt),
        "output_parquet_path": str(output_parquet_path),
        "output_insertions_path": str(output_insertions_path),
        "insertion_rows_written": insertions_frame.height,
    }
