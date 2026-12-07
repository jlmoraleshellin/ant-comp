#!/usr/bin/env python3
"""
Write a new structure file per design holding a chosen set of its chains.

Chains can be kept, renamed, merged (several source chains into one output chain) or
cut by residue position (one source chain into several). The new file's path is
collected as <prefix>_path, so a later step can consume it like any structure column.
A requested chain that is absent from a design is an error row and no file, never a
shorter file; a wrong chain or cut that does exist is not detected, so check n_res,
chain_n_res and chain_mean_b.

Chains are named by their auth ID (the PDB chain column, auth_asym_id), not the mmCIF
label ID, and chains not named are dropped. --split positions count the residues
chainsel keeps (polymer only unless --keep-het); its output chains are written in
ascending ID order, not the order listed. --renumber has no effect with --split, which
always renumbers 1..N. The protonation-state names HIP, HID, HIE, ASH, GLH, CYX, CYM and LYN
are kept as protein residues, with or without --keep-het; other names (for example the
CHARMM HSD, HSE, HSP, and TYM, ARN, HIN) are NOT recognised and are stripped by default,
which the task log reports for residues carrying N, CA and C (no line does not mean nothing was
stripped: residues lacking any of them go silently). The log also names kept protonation-named
residues that sit outside the polymer run or lack backbone atoms.

-i/--input-column is required (there is no default structure column).

Designs are packed into tasks (--designs-per-task): reading and writing one structure
is a fraction of a second, while a container cold start costs seconds.

Usage:
    sapia run chainsel outputs/RUN --table table -i boltz_path --chains E:A
    sapia run chainsel outputs/RUN --table table -i boltz_path \
        --chains 'A+C:A,B+D:B' --renumber-from 'A:19-59,C:107-155,B:19-59,D:107-155'
    sapia run chainsel outputs/RUN --table table -i rfdiffusion3_path \
        --split 'A:1-60>D+61-212>A,B:1-60>E+61-212>B'
"""

from argparse import ArgumentParser
from pathlib import Path
from typing import cast

from prosapia.core import CommonArgs, ManifestCtx
from prosapia.core.executors import volume_path
from prosapia.utils import resolve_template

from .chainsel_spec import Request, check_flags, parse_request

# Sentinel default_input_column: matches no column, so a missing -i is a submit error.
NO_DEFAULT_COLUMN = "not applicable"


class ChainselArgs(CommonArgs):
    chains: str
    split: str
    renumber: bool
    renumber_from: str
    out_format: str
    keep_het: bool
    designs_per_task: int


def add_run_chainsel_args(parser: ArgumentParser) -> None:
    parser.add_argument(
        "--chains",
        default="",
        help="Chains to write, comma-joined, in this order: 'E', 'A:X,B:Y' (rename; a "
        "bare id means id:id) or 'A+C:A,B+D:B' (merge sources into one chain, residues "
        "in the order listed, never re-sorted). IDs are auth IDs (PDB chain column), "
        "not mmCIF label IDs; chains not named are dropped. Exclusive with --split.",
    )
    parser.add_argument(
        "--split",
        default="",
        help="Cut source chains by 1-based residue POSITION, e.g. "
        "'A:1-60>D+61-212>A,B:1-60>E+61-212>B'. Segments must tile each chain "
        "exactly; positions count the residues kept (polymer only unless --keep-het). "
        "Output chains are written in ascending ID order, not the order listed, and "
        "always renumbered 1..N. {expr} islands are resolved per design.",
    )
    parser.add_argument(
        "--renumber",
        action="store_true",
        help="Renumber each output chain 1..N (continuous across a merge). Default "
        "keeps source numbers; merged chains with repeated numbers are an error. "
        "No effect with --split (always renumbers).",
    )
    parser.add_argument(
        "--renumber-from",
        default="",
        help="Number each source chain consecutively from <first>, e.g. "
        "'A:19-59,C:107-155'. The optional -<last> is checked against the residue "
        "count. Every kept chain must be listed. Exclusive with --renumber.",
    )
    parser.add_argument(
        "--out-format",
        choices=("pdb", "cif"),
        default="pdb",
        help="Output format (default pdb; pdb needs one-character chain IDs).",
    )
    parser.add_argument(
        "--keep-het",
        action="store_true",
        help="Keep HETATM residues (ligands, ions, waters). Default: keep only amino "
        "and nucleic acid residues, including HIP, HID, HIE, ASH, GLH, CYX, CYM and LYN. "
        "Other protonation names (HSD, HSE, HSP, TYM, ARN, HIN) are not recognised "
        "and are stripped.",
    )
    parser.add_argument(
        "--designs-per-task",
        type=int,
        default=100,
        help="Designs written per task (default 100). One structure takes a fraction "
        "of a second, so this exists to amortise the container cold start, not the "
        "computation. Lower it for more parallelism.",
    )


def _request(args: ChainselArgs, split: str) -> Request:
    return parse_request(
        args.chains, split, args.renumber, args.renumber_from, args.out_format
    )


def _check_input_column(ctx: ManifestCtx[ChainselArgs]) -> str:
    column = ctx.args.input_column
    if column == NO_DEFAULT_COLUMN or column not in ctx.source_df.columns:
        available = ", ".join(
            str(c) for c in ctx.source_df.columns if str(c).endswith("_path")
        )
        raise ValueError(
            f"chainsel has no default input column: pass -i with the structure "
            f"column to read (got {column!r}, which table '{ctx.args.table}' does "
            f"not have). Structure columns available: {available or '(none)'}."
        )
    return column


def build_chainsel_manifest(ctx: ManifestCtx[ChainselArgs]) -> list[tuple[str, ...]]:
    ctx.args.gpus_per_task = 0  # CPU-only tool
    args = ctx.args
    if args.designs_per_task < 1:
        raise ValueError("--designs-per-task must be >= 1.")
    raw_split = args.split.strip()
    # A split spec with {expr} islands is parsed per design; any other is checked once.
    templated = "{" in raw_split
    static = None
    if templated:
        check_flags(args.chains, raw_split, args.renumber, args.renumber_from)
    else:
        static = _request(args, raw_split)
    column = _check_input_column(ctx)

    members: list[tuple[str, ...]] = []
    for name in ctx.ready.index:
        name = cast(str, name)
        src = Path(str(ctx.ready.at[name, column]))
        if not src.exists():
            print(f"{name}: MISSING {src} (skipping)")
            continue
        req = static
        if req is None:
            # resolve_template errors already name the design; parse errors do not.
            text = resolve_template(raw_split, ctx.lookup, name)
            try:
                req = _request(args, text)
            except ValueError as e:
                raise ValueError(f"design {name!r}: {e}") from None
        # The three specs ride per DESIGN, because a {expr} island resolves per row.
        members.append(
            (
                name,
                str(volume_path(src)),
                req.chains_spec,
                req.split_spec,
                req.renumber_from_spec,
            )
        )

    # One sub-manifest per task; the flags below are constant for the run and ride in
    # the manifest row, --renumber last so no field there is ever empty.
    tasks_dir = ctx.submission_dir / "chainsel_tasks"
    tasks_dir.mkdir(parents=True, exist_ok=True)
    x = args.designs_per_task
    rows: list[tuple[str, ...]] = []
    for t, i in enumerate(range(0, len(members), x)):
        task_file = tasks_dir / f"task_{t}.tsv"
        with open(task_file, "w") as f:
            for member in members[i : i + x]:
                f.write("\t".join(member) + "\n")
        rows.append(
            (
                str(volume_path(task_file)),
                args.out_format,
                "1" if args.keep_het else "0",
                "1" if args.renumber else "0",
            )
        )
    return rows
