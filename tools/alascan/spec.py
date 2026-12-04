from pathlib import Path

from prosapia.core import Tool

from .collect_alascan import collect_alascan
from .run_alascan import (
    NO_DEFAULT_COLUMN,
    add_run_alascan_args,
    build_alascan_manifest,
)

TOOL = Tool(
    name="alascan",
    action="update",
    description=(
        "How much of a binder/target interface energy does each NAMED binder side "
        "chain carry? Mutates it to alanine (--mutate-to), repacks the SAME "
        "neighbourhood as the wild type and reports ddG = dG(mutant) - dG(wild type) "
        "in REU (POSITIVE = the residue contributes), plus its direct two-body "
        "interaction energy with the target. Same score function and InterfaceAnalyzer "
        "settings as the bundled pyrosetta tool, so input_dg reproduces "
        "pyrosetta_<label>_if_dG. It removes a NEUTRAL side chain; it does not "
        "protonate one."
    ),
    default_script=str(Path(__file__).parent / "alascan.sh"),
    # Sentinel, as in propka/hisbond/epitope/cms/chainsel: the honest input is a
    # RELAXED complex WITH HYDROGENS, so the builder raises unless -i is given.
    default_input_column=NO_DEFAULT_COLUMN,
    build_manifest_fn=build_alascan_manifest,
    add_run_args_fn=add_run_alascan_args,
    collect_fn=collect_alascan,
)
