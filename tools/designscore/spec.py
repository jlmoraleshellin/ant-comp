from pathlib import Path

from prosapia.core import Tool

from .collect_designscore import collect_designscore
from .designscore_spec import NO_INPUT_COLUMN
from .run_designscore import add_run_designscore_args, build_designscore_manifest

TOOL = Tool(
    name="designscore",
    action="update",
    description=(
        "Turn a Python score module (apply_score(df) -> Series, run on the lineage-joined table "
        "frame) into per-row columns: a score and/or a rank of it over the rows run (after -f/-w) "
        "or within a group (--group-by COL, --group-up N for the parent, grandparent, ..., or --group-from TABLE), so "
        "'best design per grandparent' becomes a filter on a column. No structure, no GPU."
    ),
    default_script=str(Path(__file__).parent / "designscore.sh"),
    # Sentinel: no structure column is read.
    default_input_column=NO_INPUT_COLUMN,
    build_manifest_fn=build_designscore_manifest,
    add_run_args_fn=add_run_designscore_args,
    collect_fn=collect_designscore,
)
