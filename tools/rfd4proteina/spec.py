from pathlib import Path

from prosapia.core import Tool

from .collect_rfd4proteina import collect_rfd4proteina
from .run_rfd4proteina import (
    NO_INPUT_COLUMN,
    add_run_rfd4proteina_args,
    build_rfd4proteina_manifest,
)

TOOL = Tool(
    name="rfd4proteina",
    action="create",
    description=(
        "Co-design sequence and all-atom structure with RFD4-Proteina from a "
        "condition spec (--spec): binder, motif or any spec the caller writes. "
        "ROOT without -t (the spec carries its own CIF inputs, --num-replicates "
        "split over --num-jobs tasks), or CHILD with -t plus -i naming a CIF "
        "column (the spec is a one-key {expr} template instantiated per row, "
        "--shard-size rows per task). PDB input columns are not converted."
    ),
    default_script=str(Path(__file__).parent / "rfd4proteina.sh"),
    # Not a forgotten default: a root run reads no column. Must equal NO_INPUT_COLUMN in
    # run_rfd4proteina.py.
    default_input_column=NO_INPUT_COLUMN,
    build_manifest_fn=build_rfd4proteina_manifest,
    add_run_args_fn=add_run_rfd4proteina_args,
    collect_fn=collect_rfd4proteina,
)
