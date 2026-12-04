from pathlib import Path

from prosapia.core import Tool

from .collect_loopscan import collect_loopscan
from .run_loopscan import (
    NO_DEFAULT_COLUMN,
    add_run_loopscan_args,
    build_loopscan_manifest,
)

TOOL = Tool(
    name="loopscan",
    action="update",
    description=(
        "Per design, scan which cut around the removed hairpins of a predicted ring chain "
        "(extra residues removed on the left and on the right of every span, one value for "
        "all repeats) and which loop length can plausibly bridge the gap, from the CA "
        "trace alone; writes only the integer trim_left, trim_right and loop_len of the "
        "chosen candidate plus the status, for a later {expr}."
    ),
    default_script=str(Path(__file__).parent / "loopscan.sh"),
    # Sentinel, as in outerpick: the column holding the FULL predicted ring differs per
    # campaign, so the manifest builder raises unless -i names a real column.
    default_input_column=NO_DEFAULT_COLUMN,
    build_manifest_fn=build_loopscan_manifest,
    add_run_args_fn=add_run_loopscan_args,
    collect_fn=collect_loopscan,
)
