from pathlib import Path

from prosapia.core import Tool

from .collect_outerpick import collect_outerpick
from .run_outerpick import (
    NO_DEFAULT_COLUMN,
    add_run_outerpick_args,
    build_outerpick_manifest,
)

TOOL = Tool(
    name="outerpick",
    action="update",
    description=(
        "Pick, per design, the residue of one protomer of a Cn-symmetric assembly that "
        "points most radially outward from the fitted symmetry axis inside a region, "
        "writing only the integer hotspot<k>_res_id (the assembly file's residue number) "
        "that a later {expr} can use as a hotspot, plus the status."
    ),
    default_script=str(Path(__file__).parent / "outerpick.sh"),
    # Sentinel, as in linkpath/hbcheck/hisbond: the column holding the FULL Cn assembly
    # differs per campaign and the monomer is a wrong answer that fails only as an error
    # row, so the manifest builder raises unless -i names a real column.
    default_input_column=NO_DEFAULT_COLUMN,
    build_manifest_fn=build_outerpick_manifest,
    add_run_args_fn=add_run_outerpick_args,
    collect_fn=collect_outerpick,
)
