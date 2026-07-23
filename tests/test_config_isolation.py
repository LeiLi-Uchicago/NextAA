"""Structural guarantees that one pathogen cannot affect another.

After the unified-entrypoint phase there is a single nextflow.config holding a
pathogen registry, and two sub-workflows. The isolation rule is that pathogen-specific
behaviour is registry *data*, and that the two pipeline classes do not share the
parameters they read. These tests fail if that erodes.

(The earlier version of this file guarded against NextAA's and FLUAA's separate
configs shadowing each other via the launch directory. That footgun is gone: there is
now only one config.)
"""
from __future__ import annotations

import re
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent
CONFIG = REPO_ROOT / "nextflow.config"
MAIN = REPO_ROOT / "main.nf"
NON_SEGMENTED = REPO_ROOT / "workflows" / "non_segmented.nf"
SEGMENTED = REPO_ROOT / "workflows" / "segmented.nf"

VALID_PIPELINE_CLASSES = {"non_segmented", "segmented"}
# Both pipelines legitimately write under one output root; it is namespaced per
# pathogen (results/<pathogen>) so runs still cannot collide.
SHARED_PARAMS = {"outdir"}


def _params_used(path: Path) -> set[str]:
    return set(re.findall(r"params\.([A-Za-z_][A-Za-z0-9_]*)", path.read_text(encoding="utf-8")))


def _registry_entries() -> dict[str, str]:
    """Map pathogen key -> declared pipeline class, parsed from the registry block."""
    text = CONFIG.read_text(encoding="utf-8")
    return dict(re.findall(r"'([A-Za-z0-9._-]+)'\s*:\s*\[\s*\n\s*pipeline:\s*'(\w+)'", text))


def test_single_nextflow_config() -> None:
    """A second config would be loaded from the launch dir and could shadow params."""
    configs = [
        p
        for p in REPO_ROOT.rglob("nextflow.config")
        if ".nxf-home" not in p.parts and not any(part.startswith("work") for part in p.parts)
    ]
    assert configs == [CONFIG], f"expected exactly one nextflow.config, found: {configs}"


def test_registry_declares_valid_pipeline_classes() -> None:
    entries = _registry_entries()
    assert entries, "failed to parse the pathogen registry"
    bad = {k: v for k, v in entries.items() if v not in VALID_PIPELINE_CLASSES}
    assert not bad, f"registry entries with an unknown pipeline class: {bad}"


def test_registry_covers_both_pipeline_classes() -> None:
    """Both dispatch branches stay exercised, so neither silently rots."""
    assert set(_registry_entries().values()) == VALID_PIPELINE_CLASSES


def test_main_dispatches_every_pipeline_class() -> None:
    main_text = MAIN.read_text(encoding="utf-8")
    for pipeline_class in VALID_PIPELINE_CLASSES:
        assert pipeline_class in main_text, f"main.nf does not handle '{pipeline_class}'"


def test_pipeline_classes_read_disjoint_params() -> None:
    """The core isolation property: neither workflow reads the other's parameters.

    If a flu param appears in the non-segmented workflow (or vice versa), changing it
    for one pathogen could change a run of another.
    """
    overlap = (_params_used(NON_SEGMENTED) & _params_used(SEGMENTED)) - SHARED_PARAMS
    assert not overlap, (
        f"the two pipeline workflows now both read: {sorted(overlap)}. "
        "Shared parameters couple the pathogens; give each its own or add a "
        "deliberate exception to SHARED_PARAMS."
    )
