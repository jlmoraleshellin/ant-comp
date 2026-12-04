from pathlib import Path

from prosapia.core import Tool

from .collect_hbcheck import collect_hbcheck
from .run_hbcheck import (
    NO_DEFAULT_COLUMN,
    add_run_hbcheck_args,
    build_hbcheck_manifest,
)

TOOL = Tool(
    name="hbcheck",
    action="update",
    description=(
        "Do the designed hydrogen-bond networks still form in a structure somebody "
        "else produced (a prediction from sequence alone)? Per named group of binder "
        "positions: which residues are there, whether their side chains bond EACH "
        "OTHER by a heavy-atom proxy, and how buried they are with the whole complex "
        "present."
    ),
    default_script=str(Path(__file__).parent / "hbcheck.sh"),
    # Sentinel, as in hisbond/epitope/cms/chainsel: alphafold3_path, boltz_path and a
    # designed complex are all normal inputs, and they answer different questions, so
    # the manifest builder raises unless -i/--input-column names one (resolved up the
    # lineage).
    default_input_column=NO_DEFAULT_COLUMN,
    build_manifest_fn=build_hbcheck_manifest,
    add_run_args_fn=add_run_hbcheck_args,
    collect_fn=collect_hbcheck,
)
