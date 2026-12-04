from pathlib import Path

from prosapia.core import Tool

from .collect_hbgraft import collect_hbgraft
from .run_hbgraft import (
    NO_DEFAULT_COLUMN,
    add_run_hbgraft_args,
    build_hbgraft_manifest,
)

TOOL = Tool(
    name="hbgraft",
    action="create",
    description=(
        "Stack one hydrogen-bond network from each of two HBDesigner leaves, plus a "
        "fixed motif, onto the same reference backbone: every (A, B) pair becomes a "
        "child row carrying the three groups' separation and a grafted poly-glycine "
        "complex with all of them pinned."
    ),
    default_script=str(Path(__file__).parent / "hbgraft.sh"),
    # Sentinel: hbgraft iterates the WHOLE table (a row may hold only a B-side
    # network) and DERIVES the collect key from --a-leaf, so -i is refused outright
    # rather than silently honoured. See run_hbgraft.py's module docstring.
    default_input_column=NO_DEFAULT_COLUMN,
    build_manifest_fn=build_hbgraft_manifest,
    add_run_args_fn=add_run_hbgraft_args,
    collect_fn=collect_hbgraft,
)
