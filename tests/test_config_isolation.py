"""Guard against the two pipelines' Nextflow params colliding.

Phase 1 of the FLUAA merge keeps NextAA and FLUAA side by side, each with its own
nextflow.config. Nextflow loads the config in the *launch directory* as well as the
one in the project directory, so launching a flu run from the repo root would let
NextAA's params override FLUAA's (outdir, pipeline_cmd, ...). The documented
invocation therefore uses `-C flu/nextflow.config`, which loads only that file.

These tests make the remaining risk visible: if someone adds a param to one config
whose name already exists in the other, the collision is flagged here rather than
silently changing a run.
"""
from __future__ import annotations

import re
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent

# `outdir` is the one known, intentional overlap: both pipelines have an output root.
# It is safe only because flu is launched with `-C flu/nextflow.config`.
KNOWN_OVERLAP = {"outdir"}


def _top_level_params(config_text: str) -> set[str]:
    """Param names declared in the top-level `params { ... }` block of a config."""
    match = re.search(r"\bparams\s*\{", config_text)
    if not match:
        return set()
    index = match.end()
    depth = 1
    start = index
    while index < len(config_text) and depth:
        if config_text[index] == "{":
            depth += 1
        elif config_text[index] == "}":
            depth -= 1
        index += 1
    body = config_text[start : index - 1]
    body = re.sub(r"//.*", "", body)
    return set(re.findall(r"^\s*([A-Za-z_][A-Za-z0-9_]*)\s*=", body, flags=re.MULTILINE))


def test_pipeline_param_namespaces_do_not_collide() -> None:
    nextaa = _top_level_params((REPO_ROOT / "nextflow.config").read_text(encoding="utf-8"))
    flu = _top_level_params((REPO_ROOT / "flu" / "nextflow.config").read_text(encoding="utf-8"))

    assert nextaa, "failed to parse NextAA params block"
    assert flu, "failed to parse FLUAA params block"

    collisions = (nextaa & flu) - KNOWN_OVERLAP
    assert not collisions, (
        f"new Nextflow param name(s) declared in both pipelines: {sorted(collisions)}. "
        "Rename one side or namespace it; colliding params let one pathogen's "
        "configuration change another's run."
    )


def test_flu_config_still_defines_its_own_outdir() -> None:
    """The -C invocation is only safe while flu owns its outdir default."""
    flu_config = (REPO_ROOT / "flu" / "nextflow.config").read_text(encoding="utf-8")
    assert re.search(r"^\s*outdir\s*=", flu_config, flags=re.MULTILINE), (
        "flu/nextflow.config no longer sets outdir; a flu run would inherit NextAA's"
    )
