from pathlib import Path

from prosapia.core import Tool

from .collect_chainsel import collect_chainsel
from .run_chainsel import (
    NO_DEFAULT_COLUMN,
    add_run_chainsel_args,
    build_chainsel_manifest,
)

TOOL = Tool(
    name="chainsel",
    action="update",
    description=(
        "Write a structure holding a chosen set of chains: keep, rename, merge or "
        "cut by residue position."
    ),
    default_script=str(Path(__file__).parent / "chainsel.sh"),
    # No structure column is a defensible default: -i is required.
    default_input_column=NO_DEFAULT_COLUMN,
    build_manifest_fn=build_chainsel_manifest,
    add_run_args_fn=add_run_chainsel_args,
    collect_fn=collect_chainsel,
)
