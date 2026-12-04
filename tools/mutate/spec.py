from pathlib import Path

from prosapia.core import Tool

from .collect_mutate import collect_mutate
from .run_mutate import NO_DEFAULT_COLUMN, add_run_mutate_args, build_mutate_manifest

TOOL = Tool(
    name="mutate",
    action="update",
    description=(
        "Replace one contiguous region of chosen chains of a '/'-separated complex "
        "sequence with a given segment (the length can change; not a point-mutation "
        "tool) and write the edited complex as a new sequence column of the same row."
    ),
    default_script=str(Path(__file__).parent / "mutate.sh"),
    # Sentinel, as in propka/hisbond/alascan: the builder raises unless -i is given.
    default_input_column=NO_DEFAULT_COLUMN,
    build_manifest_fn=build_mutate_manifest,
    add_run_args_fn=add_run_mutate_args,
    collect_fn=collect_mutate,
)
