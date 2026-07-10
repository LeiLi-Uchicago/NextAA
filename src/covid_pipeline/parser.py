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
from .codon_recovery import translate_codon, validation_category_for
from .duplication_norm import DuplicationWindow, canonicalize_sequence, detect_windows
from .gff import CDSAnnotation, load_cds_annotations
from .io_utils import read_fasta_map, should_ignore_path
from .manifest import current_timestamp, load_manifest, save_manifest
from .virus_config import (
    NORMALIZED_GROUP_COLUMNS,
    duplication_specs,
    load_run_config,
    resolve_run_config,
)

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


def _observed_core_range(
    aa_sequence: str,
    *,
    rederived: set[int],
    frameshifts: set[int],
    unknown: set[int],
    unsequenced: set[int],
) -> tuple[int | None, int | None]:
    """1-based span between the first and last genuinely-observed residue.

    A position is "observed" when it carries a concrete amino acid (not a gap "-" or
    ambiguous "X") and is not flagged missing/unsequenced/frameshift by Nextclade
    (unless it was re-derived from the canonicalised duplication alignment, in which
    case the residue itself is authoritative). Positions outside this span are
    leading/trailing incompleteness from truncated sequences and are dropped;
    everything inside is kept, so internal deletions (including the RSV G duplication
    block) are preserved. Returns ``(None, None)`` when nothing is observed.
    """
    lo: int | None = None
    hi: int | None = None
    for index, residue in enumerate(aa_sequence, start=1):
        if residue == "-" or residue == "X":
            continue
        if index not in rederived and (
            index in frameshifts or index in unknown or index in unsequenced
        ):
            continue
        if lo is None:
            lo = index
        hi = index
    return lo, hi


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
    return codon.upper()


def _residue_from_codon(codon: str) -> str:
    if codon == STATE_DELETION:
        return "-"
    if len(codon) != 3:
        return "X"
    residue = translate_codon(codon)
    return residue if residue is not None else "X"


def _apply_duplication_norm(
    aligned_nt: str,
    seq_name: str,
    translations: dict[str, dict[str, str]],
    annotations: dict[str, CDSAnnotation],
    windows: list[DuplicationWindow],
) -> tuple[str, dict[str, set[int]]]:
    """Canonicalise duplication-region gaps for a single strain.

    Rewrites the aligned nucleotide sequence so any duplication-scale deletion lands
    in a fixed set of columns, then re-derives the affected residues in the CDS
    translation so codons and amino acids stay in sync. Returns the (possibly
    rewritten) sequence and, per CDS, the aa positions that were re-derived from the
    canonical alignment -- callers skip stale Nextclade range annotations there.
    """
    normalized, changed = canonicalize_sequence(aligned_nt, windows)
    if not changed:
        return aligned_nt, {}
    rederived: dict[str, set[int]] = {}
    for window in changed:
        annotation = annotations.get(window.cds)
        sequence_map = translations.get(window.cds)
        if annotation is None or sequence_map is None or seq_name not in sequence_map:
            continue
        aa_sequence = list(sequence_map[seq_name])
        positions = rederived.setdefault(window.cds, set())
        for aa_position in range(window.aa_lo, min(window.aa_hi, len(aa_sequence)) + 1):
            codon = _extract_codon(normalized, annotation, aa_position)
            aa_sequence[aa_position - 1] = _residue_from_codon(codon)
            positions.add(aa_position)
        sequence_map[seq_name] = "".join(aa_sequence)
    return normalized, rederived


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
    aligned_nt: str,
    strain: str,
    metadata: dict[str, object],
    record: dict,
    annotations: dict[str, CDSAnnotation],
    translations: dict[str, dict[str, str]],
    rederived_positions: dict[str, set[int]] | None = None,
    min_cds_coverage: float | None = None,
) -> tuple[Counter[tuple[object, ...]], list[dict[str, object]]]:
    rederived_positions = rederived_positions or {}
    cds_coverage = record.get("cdsCoverage") if isinstance(record.get("cdsCoverage"), dict) else {}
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
        if min_cds_coverage is not None:
            coverage = cds_coverage.get(cds)
            if coverage is not None and coverage < min_cds_coverage:
                # Too little of this CDS was sequenced; drop it for this strain
                # rather than emit a gene made mostly of missing/deletion calls.
                continue
        aa_sequence = sequence_map[seq_name]
        annotation = annotations[cds]
        for aa_position, residue in enumerate(aa_sequence, start=1):
            codon = _extract_codon(aligned_nt, annotation, aa_position)
            codon_status, validation_category = validation_category_for(residue, codon)
            validation_rows.append(
                {
                    "strain": strain,
                    "cds": cds,
                    "position": _position_label(cds, aa_position),
                    "aa": residue,
                    "codon": codon,
                    "codon_status": codon_status,
                    "validation_category": validation_category,
                    "recovery_method": "nextclade_aligned_nt",
                    "orientation": "aligned",
                    "frame": None,
                }
            )
        cds_rederived = rederived_positions.get(cds, set())
        core_lo, core_hi = _observed_core_range(
            aa_sequence,
            rederived=cds_rederived,
            frameshifts=aa_frameshifts.get(cds, set()),
            unknown=aa_unknown.get(cds, set()),
            unsequenced=aa_unsequenced.get(cds, set()),
        )
        for index, residue in enumerate(aa_sequence, start=1):
            # Drop leading/trailing incompleteness (gap/DEL/MISSING/X from truncated
            # sequences); keep only the observed core, internal deletions included.
            if core_lo is None or index < core_lo or index > core_hi:
                continue
            position = _position_label(cds, index)
            # Positions re-derived from the canonicalised duplication alignment carry
            # authoritative residue/codon; skip stale Nextclade range annotations
            # there and rely on the residue itself (e.g. "-" for the deletion).
            record_override = index not in cds_rederived
            if record_override and index in aa_frameshifts.get(cds, set()):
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
            if record_override and index in aa_unknown.get(cds, set()):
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
            if record_override and index in aa_unsequenced.get(cds, set()):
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
            if (record_override and index in aa_deletions.get(cds, set())) or residue == "-":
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
            codon = _extract_codon(aligned_nt, annotation, index)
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


def _resolve_duplication_windows(
    dataset_path: Path,
    annotations: dict[str, CDSAnnotation],
    virus: str,
) -> list[DuplicationWindow]:
    specs = duplication_specs(virus)
    if not specs:
        return []
    reference_path = dataset_path if dataset_path.is_file() else dataset_path / "reference.fasta"
    if not reference_path.exists():
        return []
    reference_map = read_fasta_map(reference_path)
    if not reference_map:
        return []
    reference = next(iter(reference_map.values()))
    return detect_windows(reference, annotations, specs)


def parse_chunk_outputs(
    *,
    aligned_fasta_path: Path,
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
    min_cds_coverage: float | None = None,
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
    records = _load_ndjson(ndjson_path)
    translations = _load_translations(translations_dir)
    duplication_windows = _resolve_duplication_windows(dataset_path, annotations, run_config.virus)

    counts: Counter[tuple[object, ...]] = Counter()
    validation_rows: list[dict[str, object]] = []
    insertion_rows: list[dict[str, object]] = []
    total = len(aligned_nt)
    start_time = time.time()
    for index, (strain, sequence) in enumerate(aligned_nt.items(), start=1):
        if strain not in metadata_map:
            raise ValueError(f"Aligned FASTA strain {strain} missing from metadata")
        record = records.get(strain, {})
        record.setdefault("seqName", strain)
        seq_name = record.get("seqName") or strain
        sequence, rederived_positions = _apply_duplication_norm(
            sequence,
            seq_name,
            translations,
            annotations,
            duplication_windows,
        )
        sequence_counts, sequence_validation_rows = _build_counts_for_sequence(
            aligned_nt=sequence,
            strain=strain,
            metadata=metadata_map[strain],
            record=record,
            annotations=annotations,
            translations=translations,
            rederived_positions=rederived_positions,
            min_cds_coverage=min_cds_coverage,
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
