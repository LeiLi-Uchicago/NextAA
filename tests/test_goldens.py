"""Golden (characterization) tests -- the safety net for the FLUAA merge.

Each pathogen's frozen Nextclade fixture is replayed through parse + aggregate and the
resulting tables are compared byte-for-byte (line-set) against tests/goldens/.

Purpose: while the FLUAA merge extracts shared code, these tests prove that no
pathogen's output changed. A refactor that alters one pathogen's tables -- or that lets
one pathogen's behaviour leak into another -- fails here.

If a diff is intentional, regenerate with `python tests/regenerate_goldens.py` and
review the resulting diff in tests/goldens/.
"""
from __future__ import annotations

import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent))

from golden_runner import (  # noqa: E402
    GOLDENS_ROOT,
    available_pathogens,
    collect_outputs,
    run_pipeline,
)

PATHOGENS = available_pathogens()


@pytest.mark.skipif(not PATHOGENS, reason="no fixtures under tests/fixtures")
@pytest.mark.parametrize("pathogen", PATHOGENS)
def test_pipeline_output_matches_golden(pathogen: str, tmp_path: Path) -> None:
    golden_dir = GOLDENS_ROOT / pathogen
    if not golden_dir.exists():
        pytest.skip(f"no goldens recorded for {pathogen}; run tests/regenerate_goldens.py")

    out = tmp_path / "out"
    out.mkdir()
    run_pipeline(pathogen, out)

    actual = collect_outputs(out)
    expected = collect_outputs(golden_dir)

    assert set(actual) == set(expected), (
        f"{pathogen}: set of generated files changed.\n"
        f"  only now:    {sorted(set(actual) - set(expected))}\n"
        f"  only golden: {sorted(set(expected) - set(actual))}"
    )
    for name in sorted(expected):
        assert actual[name] == expected[name], (
            f"{pathogen}: contents of {name} changed vs golden. "
            "If intended, rerun tests/regenerate_goldens.py and review the diff."
        )


@pytest.mark.skipif(not PATHOGENS, reason="no fixtures under tests/fixtures")
def test_goldens_exist_for_every_fixture() -> None:
    """A fixture without goldens silently tests nothing -- catch that."""
    missing = [p for p in PATHOGENS if not (GOLDENS_ROOT / p).exists()]
    assert not missing, f"fixtures without recorded goldens: {missing}"
