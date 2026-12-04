from pathlib import Path

from prosapia.core import Tool

from .collect_pointmut import collect_pointmut
from .run_pointmut import NO_DEFAULT_COLUMN, add_run_pointmut_args, build_pointmut_manifest

TOOL = Tool(
    name="pointmut",
    action="create",
    description=(
        "Apply point mutations to a sequence column (one chain, or a '/'-joined complex): "
        "every repeatable --mut ([CHAINS:][WT]<POS><NEW>, comma-joined entries = several "
        "positions in one child) becomes a child row carrying the edited sequence. A "
        "wild-type letter, when given, is checked against the sequence. Not a region replacement "
        "(that is mutate)."
    ),
    default_script=str(Path(__file__).parent / "pointmut.sh"),
    # Sentinel, as in mutate; -i is required at parse time, so it is never used.
    default_input_column=NO_DEFAULT_COLUMN,
    build_manifest_fn=build_pointmut_manifest,
    add_run_args_fn=add_run_pointmut_args,
    collect_fn=collect_pointmut,
)
