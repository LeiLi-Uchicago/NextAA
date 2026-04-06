from __future__ import annotations

import hashlib
from pathlib import Path
from typing import Iterable, Iterator

from .constants import IGNORED_PREFIXES


def should_ignore_path(path: Path) -> bool:
    return path.name.startswith(IGNORED_PREFIXES)


def iter_fasta(path: Path) -> Iterator[tuple[str, str]]:
    header: str | None = None
    chunks: list[str] = []
    with path.open("r", encoding="utf-8") as handle:
        for raw_line in handle:
            line = raw_line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    yield header, "".join(chunks)
                header = line[1:].strip()
                chunks = []
                continue
            chunks.append(line)
    if header is not None:
        yield header, "".join(chunks)


def read_fasta_map(path: Path) -> dict[str, str]:
    return dict(iter_fasta(path))


def write_fasta(path: Path, records: Iterable[tuple[str, str]], width: int = 80) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8") as handle:
        for header, sequence in records:
            handle.write(f">{header}\n")
            for start in range(0, len(sequence), width):
                handle.write(sequence[start : start + width] + "\n")


def sha256_text(text: str) -> str:
    return hashlib.sha256(text.encode("utf-8")).hexdigest()
