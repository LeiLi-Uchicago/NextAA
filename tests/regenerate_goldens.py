#!/usr/bin/env python3
"""Regenerate the golden tables from the frozen fixtures.

Run this ONLY when a change to the pipeline output is intended. The resulting diff in
tests/goldens/ is the reviewable record of exactly what that change did to every
pathogen's output -- which is the point of the goldens during the FLUAA merge.

Usage:
  python tests/regenerate_goldens.py            # all pathogens
  python tests/regenerate_goldens.py rsv-a      # one pathogen
"""
from __future__ import annotations

import shutil
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

from golden_runner import GOLDENS_ROOT, available_pathogens, run_pipeline  # noqa: E402


def regenerate(pathogen: str) -> None:
    dest = GOLDENS_ROOT / pathogen
    if dest.exists():
        shutil.rmtree(dest)
    dest.mkdir(parents=True)

    with tempfile.TemporaryDirectory() as tmp:
        out = Path(tmp) / "out"
        out.mkdir()
        run_pipeline(pathogen, out)
        for path in sorted(out.rglob("*")):
            if not path.is_file() or "_work" in path.parts:
                continue
            if path.suffix not in {".tsv", ".csv"}:
                continue
            target = dest / path.relative_to(out)
            target.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy(path, target)
    count = sum(1 for _ in dest.rglob("*") if _.is_file())
    print(f"regenerated goldens for {pathogen}: {count} files -> {dest}")


def main() -> None:
    targets = sys.argv[1:] or available_pathogens()
    if not targets:
        raise SystemExit("no fixtures found under tests/fixtures")
    for pathogen in targets:
        regenerate(pathogen)


if __name__ == "__main__":
    main()
