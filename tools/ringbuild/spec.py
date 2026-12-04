from pathlib import Path

from prosapia.core import Tool

from .collect_ringbuild import collect_ringbuild
from .run_ringbuild import (
    NO_DEFAULT_COLUMN,
    add_run_ringbuild_args,
    build_ringbuild_manifest,
)

TOOL = Tool(
    name="ringbuild",
    action="update",
    description=(
        "Extend one chain 'repeat | linker | repeat' cut out of a Cn complex into a chain "
        "of q repeats (the linker copied by the reference complex's own exact rotation) and "
        "write the whole reduced ring of N/q such chains, in the reference's frame, one "
        "structure file per design; the table gets only the status and the file's path."
    ),
    default_script=str(Path(__file__).parent / "ringbuild.sh"),
    # Sentinel, as in outerpick: the column holding the cut-out chain differs per
    # campaign and a wrong one is only an error row, so the manifest builder raises
    # unless -i names a real column. --ref-col (the original complex) is required too.
    default_input_column=NO_DEFAULT_COLUMN,
    build_manifest_fn=build_ringbuild_manifest,
    add_run_args_fn=add_run_ringbuild_args,
    collect_fn=collect_ringbuild,
)
