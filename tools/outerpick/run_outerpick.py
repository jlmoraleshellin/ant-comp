#!/usr/bin/env python3
"""
Submit an array (SLURM or Modal) picking, per design, the residue of one protomer of a
Cn-symmetric assembly that points most radially OUTWARD from the symmetry axis.

Premise, which is the tool's whole contract: *the design lives on a MONOMER cut out of
a Cn assembly, and a hotspot on an outward-facing residue steers a design model's
linker onto the outside of that assembly.* The tool picks that residue per design and
writes it as an integer column that rides lineage, so a later ``{expr}`` island can put
it in a condition spec (rfd4proteina ``C_HOT``, rfd3 ``select_hotspots``) exactly the
way hisbond's ``centre<k>_idx1`` is used.

"Outside" means ONLY this: radially outward from the Cn symmetry axis, measured at CA,
inside a region the caller supplies (``--region``). There is no reachability gate, no
exposure or clash calculation and no linker-length logic. That a hotspot on the picked
residue actually steers the linker is an empirical result of the user's own probe, not
something this tool establishes.

The symmetry axis is FITTED from each file (never assumed): n is the number of polymer
chains, every other chain is superposed on ``--chain``, and the fit is accepted only if
all axes agree, all angles are multiples of 360/n and the assembly sits close to the
ideal Cn. Anything else (one chain, a dihedral, an asymmetric arrangement) is an
``error:`` row. See ``outerpick_worker.py`` for the method.

``action: update`` -- a property of structures that already exist, so it annotates the
table in place; ``-t`` is required. ``outerpick_path`` is not written (no artifact).
CPU-only: the builder forces ``gpus_per_task = 0``.

``default_input_column`` is the ``"not applicable"`` sentinel (as in linkpath, hbcheck,
hisbond): the structure column holding the FULL Cn assembly differs per campaign and a
wrong one (the monomer, say) would be an error row at best, so the builder refuses the
run unless ``-i`` names a column the table has, and lists the ``_path`` columns.
``--chain`` has no default either: the default-chain-A trap exists elsewhere here.

``--region`` is comma-separated residue ranges in the chosen chain's own FILE numbering
(``22-47,60-80``; ``--region-frame pos1`` reads them as 1-based positions instead) and
may embed ``{expr}`` islands (integers only), resolved per design HERE, at submit time.
The islands do NOT use the ordinary lineage lookup (nearest non-null wins): they use a
column-aware walk that stops at the first table holding the column, so a blank own cell
is an ERROR ROW for that design and never another row's number; ``region_arg`` (the
template verbatim) and ``region_lineage_depth`` are written to the raw per-design TSVs
(the TABLE receives only the status and ``hotspot<k>_res_id``). A range
naming residues the chain lacks is an ``error:`` row too (decided in the worker, which
sees the file).

Several designs are packed into one task (``--designs-per-task``): the work is a CA fit
and a sort, tens of milliseconds per design, against a container cold start of seconds.

Usage:
    sapia run outerpick outputs/<run_dir> \\
        --table table1 \\
        --input-column assembly_path \\
        --chain A --region '22-47,60-{binder_end}' \\
        --n-hotspots 2 --min-sep 4
"""

from argparse import ArgumentParser
from pathlib import Path
from typing import cast

import pandas as pd
from prosapia.core import CommonArgs, DataManager, ManifestCtx
from prosapia.core.executors import volume_path
from prosapia.core.naming import PARENT_NAME, PARENT_TABLE, status_column
from prosapia.utils import resolve_template

from .outerpick_worker import (
    DEFAULT_MAX_ANGLE_DEV,
    DEFAULT_MAX_AXIS_DEV,
    DEFAULT_MAX_FIT_RMSD,
    DEFAULT_MIN_SEP,
    DEFAULT_N_HOTSPOTS,
    DEFAULT_REGION_FRAME,
    REGION_FRAMES,
    UNSET,
    format_region,
    parse_region,
)

# The sentinel default_input_column (see the module docstring): matches no column, so
# the builder's check below always fires unless -i was given.
NO_DEFAULT_COLUMN = "not applicable"


class OuterpickArgs(CommonArgs):
    chain: str
    region: str
    n_hotspots: int
    min_sep: int
    max_fit_rmsd: float
    max_axis_dev: float
    max_angle_dev: float
    region_frame: str
    designs_per_task: int


class _ColumnAwareLookup:
    """A ``resolve_template`` lookup that NEVER inherits a blank own cell (a copy of
    hisbond's, kept in sync by hand: tool run modules do not import each other).

    ``DataManager.lookup`` returns the FIRST NON-NULL value found anywhere up
    ``parent_table``/``parent_name``, so a design whose own cell is NA silently resolves
    to an ANCESTOR ROW'S number whenever the column exists at two levels, and its region
    would be another design's. This walk stops at the first frame whose COLUMNS contain
    the name and returns that frame's cell AS IS, NaN included, so ``expr.py`` raises and
    the design becomes an error row. ``max_depth`` (0 = the row's own table, 1 = its
    parent, ...) is the deepest island of the template just resolved; it is published as
    ``region_lineage_depth``. Frames are cached: one read per ancestor table.
    """

    def __init__(self, df: pd.DataFrame, run_dir: Path) -> None:
        self._df = df
        self._read_frame = DataManager(Path(run_dir)).read_frame
        self._frames: dict[str, pd.DataFrame] = {}
        self.max_depth = 0

    def _frame(self, table: str) -> pd.DataFrame:
        if table not in self._frames:
            self._frames[table] = self._read_frame(table)
        return self._frames[table]

    def reset(self) -> None:
        self.max_depth = 0

    def __call__(self, name: str, column: str):
        cur_df, cur_name, depth = self._df, name, 0
        seen: set[tuple[str, str]] = set()
        while True:
            if column in cur_df.columns:
                self.max_depth = max(self.max_depth, depth)
                if cur_name not in cur_df.index:
                    return pd.NA
                value = cur_df.at[cur_name, column]
                if isinstance(value, pd.Series):
                    value = value.iloc[0]
                return value
            if cur_name not in cur_df.index:
                return pd.NA
            row = cur_df.loc[cur_name]
            if isinstance(row, pd.DataFrame):
                row = row.iloc[0]
            parent_table = row.get(PARENT_TABLE) if PARENT_TABLE in row.index else None
            parent_name = row.get(PARENT_NAME) if PARENT_NAME in row.index else None
            if (
                parent_table is None
                or parent_name is None
                or pd.isna(parent_table)
                or pd.isna(parent_name)
            ):
                return pd.NA
            key = (str(parent_table), str(parent_name))
            if key in seen:  # cycle guard, as in DataManager.lookup
                return pd.NA
            seen.add(key)
            cur_df, cur_name, depth = self._frame(str(parent_table)), str(parent_name), depth + 1


def add_run_outerpick_args(parser: ArgumentParser) -> None:
    parser.add_argument(
        "--chain",
        type=str,
        required=True,
        help="REQUIRED, no default. The protomer chain of the assembly file whose "
        "residues are the candidates, as the file letters it. The symmetry fit "
        "superposes every OTHER chain on this one. A chain the file does not have is "
        "an error row.",
    )
    parser.add_argument(
        "--region",
        type=str,
        required=True,
        help="REQUIRED. Comma-separated residue ranges of --chain in that chain's own "
        "FILE numbering (PDB residue numbers / mmCIF auth_seq_id), e.g. '22-47,60-80' "
        "or '30'. May embed {expr} islands (integers only), resolved per design at "
        "submit up the lineage, e.g. '22-{linker_start}'. A range naming a residue the "
        "chain lacks (a numbering gap included) is an error row for that design, never "
        "a smaller region.",
    )
    parser.add_argument(
        "--region-frame",
        type=str,
        choices=REGION_FRAMES,
        default=DEFAULT_REGION_FRAME,
        help=f"The numbering --region is written in (default {DEFAULT_REGION_FRAME}). "
        f"'auth': the assembly file's own residue numbers (PDB residue numbers / mmCIF "
        f"auth_seq_id). 'pos1': 1-based POSITIONS along --chain in file order, the frame "
        f"of a position column from mutate or hisbond. Echoed as region_frame; a region "
        f"in the wrong frame is shifted silently, so compare chain_res_first / "
        f"chain_res_last with the region you wrote.",
    )
    parser.add_argument(
        "--n-hotspots",
        type=int,
        default=DEFAULT_N_HOTSPOTS,
        help=f"How many hotspots to pick, most outward first (default "
        f"{DEFAULT_N_HOTSPOTS}). Fewer valid candidates than this, under --min-sep, is "
        f"an error row, never a short list.",
    )
    parser.add_argument(
        "--min-sep",
        type=int,
        default=DEFAULT_MIN_SEP,
        help=f"Minimum separation, in residues ALONG THE CHAIN (difference of the "
        f"1-based positions in file order), between two chosen hotspots (default "
        f"{DEFAULT_MIN_SEP}). A convention, not a derived number: an alpha helix turns "
        f"every ~3.6 residues, so hotspots 4 apart sit about one turn apart. Only "
        f"matters when --n-hotspots > 1. 1 allows adjacent residues.",
    )
    parser.add_argument(
        "--max-fit-rmsd",
        type=float,
        default=DEFAULT_MAX_FIT_RMSD,
        help=f"Largest accepted RMSD (A) of the assembly's CA from the ideal Cn "
        f"generated from the fitted axis (default {DEFAULT_MAX_FIT_RMSD:g}). Exact "
        f"synthetic assemblies read 0.0007-0.0012 (real generator output is not yet "
        f"measured); a predicted oligomer is looser. Above this the row is an error.",
    )
    parser.add_argument(
        "--max-axis-dev",
        type=float,
        default=DEFAULT_MAX_AXIS_DEV,
        help=f"Largest accepted angle (deg) between any chain-to-chain rotation axis "
        f"and the common axis (default {DEFAULT_MAX_AXIS_DEV:g}). A dihedral or any "
        f"non-cyclic arrangement fails here by tens of degrees.",
    )
    parser.add_argument(
        "--max-angle-dev",
        type=float,
        default=DEFAULT_MAX_ANGLE_DEV,
        help=f"Largest accepted deviation (deg) of any rotation angle from the nearest "
        f"multiple of 360/n (default {DEFAULT_MAX_ANGLE_DEV:g}).",
    )
    parser.add_argument(
        "--designs-per-task",
        type=int,
        default=100,
        help="Designs per task (default 100): the per-design work is tens of "
        "milliseconds, so this amortises the container cold start.",
    )


def _one_line(text: object) -> str:
    return " ".join(str(text).split())


def build_outerpick_manifest(ctx: ManifestCtx[OuterpickArgs]) -> list[tuple[str, ...]]:
    ctx.args.gpus_per_task = 0  # CPU-only tool

    args = ctx.args
    if args.designs_per_task < 1:
        raise ValueError("--designs-per-task must be >= 1.")
    if args.n_hotspots < 1:
        raise ValueError(f"--n-hotspots must be >= 1 (got {args.n_hotspots}).")
    if args.min_sep < 1:
        raise ValueError(f"--min-sep must be >= 1 (got {args.min_sep}).")
    if args.region_frame not in REGION_FRAMES:
        raise ValueError(f"--region-frame must be one of {REGION_FRAMES}.")
    for flag, value in (
        ("--max-fit-rmsd", args.max_fit_rmsd),
        ("--max-axis-dev", args.max_axis_dev),
        ("--max-angle-dev", args.max_angle_dev),
    ):
        if value <= 0:
            raise ValueError(f"{flag} must be > 0 (got {value}).")
    chain = args.chain.strip()
    if not chain or any(ch.isspace() for ch in chain):
        raise ValueError(f"--chain must name one chain (got {args.chain!r}).")
    region_arg = args.region.strip()
    if not region_arg:
        raise ValueError("--region is empty.")
    if any(ch in region_arg for ch in "\t\n\r"):
        raise ValueError("--region contains a tab or newline; it rides a tab-separated file.")

    column = args.input_column
    if column == NO_DEFAULT_COLUMN or column not in ctx.source_df.columns:
        available = ", ".join(str(c) for c in ctx.source_df.columns if str(c).endswith("_path"))
        raise ValueError(
            f"outerpick has no default input column: pass -i/--input-column with the "
            f"column holding the FULL Cn ASSEMBLY (every protomer, one file; got "
            f"{column!r}, which table '{args.table}' does not have). Structure columns "
            f"available: {available or '(none)'}."
        )

    ready = ctx.ready
    n_blank = int(
        ctx.source_df[column].isna().sum()
        + (ctx.source_df[column].astype(str).str.strip() == "").sum()
    )
    if n_blank:
        print(
            f"outerpick: {n_blank} row(s) have no value in {column} and are not "
            f"submitted; they keep an EMPTY outerpick_status (compare non-empty "
            f"statuses with the row count)."
        )

    # Never ctx.lookup for --region: see _ColumnAwareLookup. A blank own cell is a
    # per-design error row, not an inherited number and not an abort of the run.
    lookup = _ColumnAwareLookup(ctx.source_df, args.run_dir)
    members: list[tuple[str, ...]] = []
    n_unresolved = n_inherited = n_missing = 0
    first_error = ""
    for name in ready.index:
        name = cast(str, name)
        src = Path(str(ready.at[name, column]))
        if not src.exists():
            # Submitted anyway: the worker writes 'error: structure missing', so the
            # row carries a status instead of silently keeping none.
            print(f"{name}: MISSING {src} (submitting so the task records an error)")
            n_missing += 1
        region, depth, error = UNSET, UNSET, UNSET
        lookup.reset()
        try:
            region = format_region(parse_region(resolve_template(region_arg, lookup, name)))
            depth = str(lookup.max_depth)
            if lookup.max_depth > 0:
                n_inherited += 1
        except Exception as exc:  # noqa: BLE001 - a per-design failure is an error row
            error = _one_line(exc) or "unresolved"
            first_error = first_error or error
            n_unresolved += 1
            print(f"{name}: could not resolve --region {region_arg!r}: {error}")
        fields = (name, str(volume_path(src)), region, region_arg, depth, error)
        for field_ in fields:
            if any(ch in field_ for ch in "\t\n\r"):
                raise ValueError(
                    f"design {name}: a task-file field contains a tab or newline "
                    f"({field_!r}); it would shift every later field."
                )
        members.append(fields)

    if not members:
        status_col = status_column(ctx.leaf)
        if (
            not args.force
            and status_col in ctx.source_df.columns
            and (ctx.source_df[status_col] == "OK").any()
        ):
            print(
                "outerpick: every row with an input is already OK in this leaf; nothing "
                "to submit (--force reruns them)."
            )
            return []
        raise ValueError(
            f"outerpick has nothing to submit: no row of table '{args.table}' has a "
            f"value in {column!r} (or the --filter/--where selected none). Check -i."
        )
    if n_unresolved == len(members):
        raise ValueError(
            f"--region {region_arg!r} resolved for NONE of the {len(members)} designs "
            f"(first error: {first_error}). Likely causes: a typo, a column absent from the "
            f"table and its ancestors, or a '{{table.column}}' island (NOT supported: "
            f"only bare column names resolve, a 'table.column' name is never found, so "
            f"every design errors). Not {len(members)} bad designs: nothing submitted."
        )
    if n_unresolved:
        print(
            f"outerpick: {n_unresolved}/{len(members)} design(s) could not resolve "
            f"--region {region_arg!r}; each collects as 'error: could not resolve ...'. "
            f"A blank own cell lands here BY DESIGN: a number is never inherited from an "
            f"ancestor row. First error: {first_error}"
        )
    if n_inherited:
        print(
            f"outerpick: {n_inherited}/{len(members)} design(s) resolved an island from "
            f"an ANCESTOR table (the column is absent from '{args.table}' itself). That "
            f"is legitimate lineage; outerpick_region_lineage_depth records how far up."
        )
    if n_missing:
        print(f"outerpick: {n_missing} structure file(s) missing; they collect as errors.")

    tasks_dir = ctx.submission_dir / "outerpick_tasks"
    tasks_dir.mkdir(parents=True, exist_ok=True)
    x = args.designs_per_task
    rows: list[tuple[str, ...]] = []
    for t, i in enumerate(range(0, len(members), x)):
        batch = members[i : i + x]
        task_file = tasks_dir / f"task_{t}.tsv"
        with open(task_file, "w") as f:
            for member in batch:
                f.write("\t".join(member) + "\n")
        rows.append(
            (
                str(volume_path(task_file)),
                str(len(batch)),
                chain,
                str(args.n_hotspots),
                str(args.min_sep),
                str(args.max_fit_rmsd),
                str(args.max_axis_dev),
                str(args.max_angle_dev),
                # Last, always non-empty: a manifest line never ends on an empty field.
                args.region_frame,
            )
        )
    return rows
