from __future__ import annotations

import json
import subprocess
from pathlib import Path

from .virus_config import default_dataset_name


def download_dataset(
    *,
    output_dir: Path,
    virus: str = "sars-cov-2",
    dataset_name: str | None = None,
    tag: str | None = None,
    nextclade_bin: str = "nextclade3",
) -> dict[str, object]:
    dataset_name = dataset_name or default_dataset_name(virus)
    output_dir.mkdir(parents=True, exist_ok=True)
    command = [
        nextclade_bin,
        "dataset",
        "get",
        "--name",
        dataset_name,
    ]
    if tag:
        command.extend(["--tag", tag])
    command.extend(["--output-dir", str(output_dir)])

    completed = subprocess.run(command, capture_output=True, text=True, check=False)
    status_path = output_dir / "download_status.json"
    payload = {
        "virus": virus,
        "dataset_name": dataset_name,
        "tag": tag,
        "output_dir": str(output_dir),
        "command": command,
        "returncode": completed.returncode,
        "stdout": completed.stdout,
        "stderr": completed.stderr,
        "status": "completed" if completed.returncode == 0 else "failed",
    }
    status_path.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    if completed.returncode != 0:
        raise RuntimeError(
            f"Dataset download failed with exit code {completed.returncode}. See {status_path}"
        )
    return payload


def run_nextclade_chunk(
    *,
    chunk_fasta: Path,
    dataset_path: Path,
    output_root: Path,
    chunk_id: str,
    nextclade_bin: str = "nextclade3",
) -> dict[str, object]:
    chunk_dir = output_root / "nextclade" / chunk_id
    translations_dir = chunk_dir / "translations"
    translations_template = translations_dir / "{cds}.fasta"
    chunk_dir.mkdir(parents=True, exist_ok=True)
    translations_dir.mkdir(parents=True, exist_ok=True)

    tsv_path = chunk_dir / "results.tsv"
    ndjson_path = chunk_dir / "results.ndjson"
    fasta_path = chunk_dir / "aligned.fasta"
    stdout_path = chunk_dir / "stdout.log"
    stderr_path = chunk_dir / "stderr.log"
    status_path = chunk_dir / "status.json"

    command = [
        nextclade_bin,
        "run",
        "--input-dataset",
        str(dataset_path),
        "--output-tsv",
        str(tsv_path),
        "--output-ndjson",
        str(ndjson_path),
        "--output-translations",
        str(translations_template),
        "--output-fasta",
        str(fasta_path),
        str(chunk_fasta),
    ]

    completed = subprocess.run(command, capture_output=True, text=True, check=False)
    stdout_path.write_text(completed.stdout, encoding="utf-8")
    stderr_path.write_text(completed.stderr, encoding="utf-8")

    payload = {
        "chunk_id": chunk_id,
        "chunk_fasta": str(chunk_fasta),
        "dataset_path": str(dataset_path),
        "command": command,
        "returncode": completed.returncode,
        "stdout_path": str(stdout_path),
        "stderr_path": str(stderr_path),
        "results_tsv": str(tsv_path),
        "results_ndjson": str(ndjson_path),
        "aligned_fasta": str(fasta_path),
        "translations_dir": str(translations_dir),
        "status": "completed" if completed.returncode == 0 else "failed",
    }
    status_path.write_text(json.dumps(payload, indent=2), encoding="utf-8")

    if completed.returncode != 0:
        raise RuntimeError(
            f"Nextclade failed for {chunk_id} with exit code {completed.returncode}. "
            f"See {stderr_path}"
        )
    return payload
