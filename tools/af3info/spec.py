from pathlib import Path

from prosapia.core import Tool

from .collect_af3info import collect_af3info
from .run_af3info import (
    NO_DEFAULT_COLUMN,
    add_run_af3info_args,
    build_af3info_manifest,
)

TOOL = Tool(
    name="af3info",
    action="update",
    description=(
        "Extra numbers from the files an alphafold3 leaf already wrote, for any AF3 run: "
        "pLDDT of the whole protein plus trust columns; optionally binder pLDDT, chain_ptm, "
        "symmetrised chain_pair_iptm and ipSAE per binder (boltzconf's column names), and "
        "the pLDDT of the region an rfd4proteina design generated, and of named residue "
        "regions given as spans (e.g. the residues ProteinMPNN designed). CPU only, no re-prediction."
    ),
    default_script=str(Path(__file__).parent / "af3info.sh"),
    # Sentinel: several alphafold3 leaves exist, none is a default.
    default_input_column=NO_DEFAULT_COLUMN,
    build_manifest_fn=build_af3info_manifest,
    add_run_args_fn=add_run_af3info_args,
    collect_fn=collect_af3info,
)
