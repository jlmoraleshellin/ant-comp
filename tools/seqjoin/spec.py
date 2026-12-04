from pathlib import Path

from prosapia.core import Tool

from .collect_seqjoin import collect_seqjoin
from .run_seqjoin import add_run_seqjoin_args, build_seqjoin_manifest

TOOL = Tool(
    name="seqjoin",
    action="update",
    description="Assemble a multi-chain complex sequence around each design's own chain.",
    default_script=str(Path(__file__).parent / "seqjoin.sh"),
    default_input_column="proteinmpnn_sequence",
    build_manifest_fn=build_seqjoin_manifest,
    add_run_args_fn=add_run_seqjoin_args,
    collect_fn=collect_seqjoin,
)
