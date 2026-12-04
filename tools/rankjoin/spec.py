from pathlib import Path

from prosapia.core import Tool

from .collect_rankjoin import collect_rankjoin
from .rankjoin_spec import NO_INPUT_COLUMN
from .run_rankjoin import add_run_rankjoin_args, build_rankjoin_manifest

TOOL = Tool(
    name="rankjoin",
    action="update",
    description=(
        "Attach columns of a tab-separated file to table rows by exact row name, so that a "
        "value made outside the table (a ranking) can be filtered with -f."
    ),
    default_script=str(Path(__file__).parent / "rankjoin.sh"),
    default_input_column=NO_INPUT_COLUMN,
    build_manifest_fn=build_rankjoin_manifest,
    add_run_args_fn=add_run_rankjoin_args,
    collect_fn=collect_rankjoin,
)
