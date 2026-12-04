from pathlib import Path

from prosapia.core import Tool

from .collect_atomprobe import collect_atomprobe
from .run_atomprobe import (
    NO_DEFAULT_COLUMN,
    add_run_atomprobe_args,
    build_atomprobe_manifest,
)

TOOL = Tool(
    name="atomprobe",
    action="update",
    description=(
        "Per-design measurements of named ATOM GROUPS of one predicted structure: mean B, RMSD "
        "against a reference structure of the same design after a CA superposition, and for "
        "contact groups the closest approach to a binder chain."
    ),
    default_script=str(Path(__file__).parent / "atomprobe.sh"),
    default_input_column=NO_DEFAULT_COLUMN,
    build_manifest_fn=build_atomprobe_manifest,
    add_run_args_fn=add_run_atomprobe_args,
    collect_fn=collect_atomprobe,
)
