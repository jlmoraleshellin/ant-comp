#!/usr/bin/env python3
"""
Submit an array (SLURM or Modal) extending, per design, one chain "repeat | linker |
repeat" cut out of a cyclic ring into a chain of ``--repeats-per-chain`` repeats, and
writing the whole ring made of such chains (one structure file per design).

Premise, which is the tool's whole contract: *every design was cut from a proper Cn
complex (the reference, ``--ref-col``), as the chain R_a | linker | R_b where R_a and R_b
come from two NEIGHBOURING chains of it (``--ref-chains``, default A,B); the linker
between any two neighbours is the same linker rotated by one ring step.* The design is
placed on the reference by one joint rigid fit, the exact reference step builds the rest,
and the ring is written in the reference's frame. N is the number of reference chains.
Positions are 1-based positions along a chain in FILE ORDER (amino acids only): no auth or
label numbering is read anywhere. See ``ringbuild_worker.py`` for the method, the
conditions under which the numbers are meaningless and what each output is blind to.

``action: update`` -- the written file's path is annotated onto the row it came from; no
child table. ``-t`` is required. The table receives ONLY ``ringbuild_status`` and
``ringbuild_path`` (empty on every non-OK row); every diagnostic stays in the raw
per-design TSVs under ``.submissions/NN/`` and in the status text of an error row.
CPU-only: the builder forces ``gpus_per_task = 0``.

``default_input_column`` is the ``"not applicable"`` sentinel (as in outerpick): the
structure column of the cut-out chain differs per campaign, so the builder refuses the
run unless ``-i`` names a column the table has, and lists the ``_path`` columns.
``--ref-col``, ``--repeat-length``, ``--skip-first``, ``--repeats-per-chain`` and exactly
one of ``--tail-full`` / ``--tail-trim K`` / ``--no-tail`` are REQUIRED and have no
default: a forgotten ``--skip-first`` (d = 0) or a silent full tail would pass quietly.
``--chain`` defaults to A and ``--ref-chains`` to A,B (the user's convention: chains A+B
of the original complex merged into one chain A); a wrong chain is an error row.

``--ref-col`` is resolved PER DESIGN the way dockq resolves its reference (the hisbond
rule): if the design's table HAS the column, the row's own cell is used and a blank cell
is an unresolved reference (never an ancestor's value); if the table lacks it, the nearest
ancestor's value is used (``ctx.lookup``). An unresolved reference is an error row for that
design; if NO design resolves, the builder raises. It must differ from ``-i``. The trap
(from dockq's skill): a column the design table itself has is read from its own cell, so
the reference must live on an ancestor table or be an own column that really is the
original complex.

``--linker-length`` (optional; the generator's linker length) is the exact check of d: W
is already caught by the reference chain length. The linker length itself is always
derived per design as n - 2W + d, so it follows each design's own chain length; without
``--linker-length`` nothing compares it with an outside number and the raw TSV records
``linker_check=not_checked``.

``--repeat-length``, ``--skip-first`` and ``--linker-length`` may embed ``{expr}`` islands
(integers only), resolved per design HERE, at submit time, with a column-aware walk (a
copy of hisbond's, as in outerpick): it stops at the first table holding the column, so a
blank own cell is an ERROR ROW for that design and never another row's number.

Several designs are packed into one task (``--designs-per-task``).

Usage:
    sapia run ringbuild outputs/<run_dir> \\
        --table table1 \\
        --input-column rfd4proteina_path \\
        --ref-col complex_path --ref-chains A,B \\
        --repeat-length '{worms_total_length+8}' --skip-first 3 --linker-length 30 \\
        --repeats-per-chain 3 --tail-trim 3
"""

from argparse import ArgumentParser
from pathlib import Path
from typing import cast

import pandas as pd
from prosapia.core import CommonArgs, DataManager, ManifestCtx
from prosapia.core.executors import volume_path
from prosapia.core.naming import PARENT_NAME, PARENT_TABLE, status_column
from prosapia.utils import resolve_template

from .ringbuild_worker import (
    DEFAULT_CHAIN,
    DEFAULT_FORMAT,
    DEFAULT_MAX_ANGLE_DEV,
    DEFAULT_MAX_AXIS_DEV,
    DEFAULT_MAX_FIT_RMSD,
    DEFAULT_MAX_PAIR_DEV,
    DEFAULT_MAX_REF_RMSD,
    DEFAULT_REF_CHAINS,
    FORMATS,
    UNSET,
)

# The sentinel default_input_column (see the module docstring): matches no column, so
# the builder's check below always fires unless -i was given.
NO_DEFAULT_COLUMN = "not applicable"


class RingbuildArgs(CommonArgs):
    chain: str
    ref_col: str
    ref_chains: str
    repeat_length: str
    skip_first: str
    linker_length: str | None
    repeats_per_chain: int
    tail_full: bool
    tail_trim: int | None
    no_tail: bool
    asu_only: bool
    format: str
    max_fit_rmsd: float
    max_pair_dev: float
    max_ref_rmsd: float
    max_axis_dev: float
    max_angle_dev: float
    designs_per_task: int


class _ColumnAwareLookup:
    """A ``resolve_template`` lookup that NEVER inherits a blank own cell (a copy of
    hisbond's and outerpick's, kept in sync by hand: tool run modules do not import each
    other).

    ``DataManager.lookup`` returns the FIRST NON-NULL value found anywhere up
    ``parent_table``/``parent_name``, so a design whose own cell is NA silently resolves
    to an ANCESTOR ROW'S number whenever the column exists at two levels, and its repeat
    length would be another design's. This walk stops at the first frame whose COLUMNS
    contain the name and returns that frame's cell AS IS, NaN included, so ``expr.py``
    raises and the design becomes an error row. ``max_depth`` (0 = the row's own table,
    1 = its parent, ...) is the deepest island just resolved; it is published as
    ``lineage_depth``. Frames are cached: one read per ancestor table.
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

    def nearest_non_null(self, name: str, column: str):
        """``DataManager.lookup``'s rule (the nearest NON-NULL value up the lineage,
        df-first, cycle-guarded) on THIS object's cached frames. ``ctx.lookup`` re-reads
        and re-parses every ancestor TSV from disk on every call (``read_frame`` has no
        cache), so one call per design over a few thousand designs made the submission
        take minutes to hours. Same answer, one read per ancestor table. Does not touch
        ``max_depth`` (that is the ``{expr}`` islands' number). Pinned ``table.column``
        references are not handled here: the caller falls back to ``ctx.lookup`` for them."""
        cur_df, cur_name = self._df, name
        seen: set[tuple[str, str]] = set()
        while True:
            if cur_name in cur_df.index and column in cur_df.columns:
                value = cur_df.at[cur_name, column]
                if isinstance(value, pd.Series):
                    value = value.iloc[0]
                if pd.notna(value):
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
            if key in seen:
                return pd.NA
            seen.add(key)
            cur_df, cur_name = self._frame(key[0]), key[1]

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


def add_run_ringbuild_args(parser: ArgumentParser) -> None:
    parser.add_argument(
        "--chain",
        type=str,
        default=DEFAULT_CHAIN,
        help=f"The ONE polymer chain of the design file laid out as R_a | linker | R_b, as "
        f"the file letters it (default {DEFAULT_CHAIN}). A chain the file does not have is an "
        f"error row listing the polymer chains; a wrong chain that exists fails the "
        f"design-on-reference superposition. Every other chain, ligand and water is ignored "
        f"and is not written; a residue of this chain that is neither an amino acid nor "
        f"water is an error row.",
    )
    parser.add_argument(
        "--ref-col",
        type=str,
        required=True,
        help="REQUIRED, no default. Table column holding the ORIGINAL full Cn complex the "
        "design was cut from (every protomer, one file), resolved per design: the row's own "
        "cell if the table has the column (a blank cell is an error row, never an "
        "ancestor's value), else the nearest ancestor's. Must differ from -i. N is the "
        "number of its chains.",
    )
    parser.add_argument(
        "--ref-chains",
        type=str,
        default=DEFAULT_REF_CHAINS,
        help=f"The two reference chains R_a and R_b were cut from, in that order, "
        f"comma-separated (default {DEFAULT_REF_CHAINS}). They must be neighbours in the ring "
        f"and have length W. Reversing them (B,A) builds the ring the other way round.",
    )
    parser.add_argument(
        "--repeat-length",
        type=str,
        required=True,
        help="REQUIRED. W: the length of the FIRST repeat, in residues; positions 1..W "
        "of --chain are R_a. May embed {expr} islands (integers only), resolved per "
        "design at submit up the lineage, e.g. '{worms_total_length+8}'. A blank own "
        "cell or an unresolvable island is an error row for that design.",
    )
    parser.add_argument(
        "--skip-first",
        type=str,
        required=True,
        help="REQUIRED, no default. d: how many N-terminal residues of the first repeat "
        "the second repeat lacks (the generator's linker replaced them; 0 only if the "
        "second repeat is complete). The second repeat is the last W-d positions; the "
        "linker is positions W+1 .. n-(W-d). Same {expr} handling as --repeat-length. A "
        "wrong value mispairs only the residues it is off by: pass --linker-length to "
        "check it.",
    )
    parser.add_argument(
        "--linker-length",
        type=str,
        default=None,
        help="Optional: the generator's linker length, per design (an {expr} template). "
        "The linker length is always derived as n - 2W + d; given, it must equal this, "
        "else an error row naming both numbers. The exact check of d (W is caught by the "
        "reference chain length). Omitted, nothing compares it with an outside number "
        "(recorded in the raw TSV as linker_check=not_checked): a d too LARGE by k then "
        "passes silently (the ring is unchanged, the linker reads k too long, the tail "
        "carries k extra residues), and so does a d too small by k in a long or periodic "
        "repeat.",
    )
    parser.add_argument(
        "--repeats-per-chain",
        type=int,
        required=True,
        help="REQUIRED, no default, integer >= 2. Repeats in each OUTPUT chain; the ring "
        "has N/q chains, where N is the number of chains of the reference. q must divide "
        "N, else the design is an error row.",
    )
    tail = parser.add_mutually_exclusive_group(required=True)
    tail.add_argument(
        "--tail-full",
        action="store_true",
        help="REQUIRED: exactly one of --tail-full, --tail-trim K, --no-tail. The full "
        "final linker is appended after the last repeat.",
    )
    tail.add_argument(
        "--tail-trim",
        type=int,
        default=None,
        help="K >= 1: drop the LAST K residues of the final linker (the end that would "
        "join the next chain's first repeat). K must be smaller than the linker length "
        "(else use --no-tail).",
    )
    tail.add_argument(
        "--no-tail",
        action="store_true",
        help="No final linker: the chain ends on its last repeat (q = 3 gives "
        "repeat-linker-repeat-linker-repeat).",
    )
    parser.add_argument(
        "--asu-only",
        action="store_true",
        help="Write only the one chain (the asymmetric unit). Default: the whole reduced "
        "ring, N/q chains lettered A, B, C, ... in ring order.",
    )
    parser.add_argument(
        "--format",
        type=str,
        choices=FORMATS,
        default=DEFAULT_FORMAT,
        help=f"Output format (default {DEFAULT_FORMAT}). A pdb file names up to 62 "
        f"chains (A-Z, a-z, 0-9); more is an error row, use cif.",
    )
    parser.add_argument(
        "--max-fit-rmsd",
        type=float,
        default=DEFAULT_MAX_FIT_RMSD,
        help=f"Largest accepted CA rmsd (A) of the design (R_a on reference chain 1, R_b on "
        f"chain 2, one joint rigid fit) (default {DEFAULT_MAX_FIT_RMSD:g}). A mispairing of a "
        f"few residues in a long repeat does not move it much: see --max-pair-dev and "
        f"--linker-length.",
    )
    parser.add_argument(
        "--max-pair-dev",
        type=float,
        default=DEFAULT_MAX_PAIR_DEV,
        help=f"Largest accepted single paired-CA distance (A) after that fit (default "
        f"{DEFAULT_MAX_PAIR_DEV:g}). An rmsd hides a few badly mispaired residues; this "
        f"catches a locally wrong pairing. It does NOT catch a shifted register on "
        f"screw-invariant (helical or tandem) repeats.",
    )
    parser.add_argument(
        "--max-ref-rmsd",
        type=float,
        default=DEFAULT_MAX_REF_RMSD,
        help=f"Largest accepted RMSD (A) of the REFERENCE's CA from the ideal Cn generated "
        f"from its own fitted axis (default {DEFAULT_MAX_REF_RMSD:g}).",
    )
    parser.add_argument(
        "--max-axis-dev",
        type=float,
        default=DEFAULT_MAX_AXIS_DEV,
        help=f"Largest accepted angle (deg) between any reference chain-to-chain rotation "
        f"axis and the common axis (default {DEFAULT_MAX_AXIS_DEV:g}).",
    )
    parser.add_argument(
        "--max-angle-dev",
        type=float,
        default=DEFAULT_MAX_ANGLE_DEV,
        help=f"Largest accepted deviation (deg) of any REFERENCE rotation angle from the "
        f"nearest multiple of 360/N (default {DEFAULT_MAX_ANGLE_DEV:g}).",
    )
    parser.add_argument(
        "--designs-per-task",
        type=int,
        default=100,
        help="Designs per task (default 100): the per-design work is a fraction of a "
        "second, so this amortises the container cold start.",
    )


def _one_line(text: object) -> str:
    return " ".join(str(text).split())


def _clean(value: object) -> str | None:
    if value is None:
        return None
    try:
        if pd.isna(value):  # type: ignore
            return None
    except (TypeError, ValueError):
        return None
    return str(value).strip() or None


def _resolve_ref(
    ctx: ManifestCtx[RingbuildArgs],
    name: str,
    column: str,
    lookup: _ColumnAwareLookup | None = None,
) -> str | None:
    """dockq's rule (the hisbond rule): the row's own cell if this table HAS ``column``
    (blank -> None, never an ancestor's value); otherwise the nearest ancestor's. With a
    ``lookup`` (the builder always passes one) the ancestor walk uses its cached frames;
    without one, or for a pinned ``table.column`` reference, it is ``ctx.lookup``."""
    if column in ctx.source_df.columns:
        if name not in ctx.source_df.index:
            return None
        return _clean(ctx.source_df.at[name, column])
    if lookup is not None and "." not in column:
        return _clean(lookup.nearest_non_null(name, column))
    return _clean(ctx.lookup(name, column))


def _resolve_int(template: str, lookup: _ColumnAwareLookup, name: str, flag: str) -> int:
    text = str(resolve_template(template, lookup, name)).strip()
    try:
        return int(text)
    except ValueError:
        raise ValueError(f"{flag} {template!r} resolved to {text!r}, not an integer") from None


def build_ringbuild_manifest(ctx: ManifestCtx[RingbuildArgs]) -> list[tuple[str, ...]]:
    ctx.args.gpus_per_task = 0  # CPU-only tool

    args = ctx.args
    if args.designs_per_task < 1:
        raise ValueError("--designs-per-task must be >= 1.")
    if args.repeats_per_chain is None or int(args.repeats_per_chain) < 2:
        raise ValueError(
            f"--repeats-per-chain must be an integer >= 2 (got {args.repeats_per_chain!r})."
        )
    n_tail = int(bool(args.tail_full)) + int(args.tail_trim is not None) + int(bool(args.no_tail))
    if n_tail != 1:
        raise ValueError(
            "exactly one of --tail-full, --tail-trim K and --no-tail is required (got "
            f"{n_tail}): they are mutually exclusive and there is no default tail."
        )
    if args.tail_trim is not None and args.tail_trim < 1:
        raise ValueError(
            f"--tail-trim must be >= 1 (got {args.tail_trim}); omit it to keep the full tail."
        )
    if args.format not in FORMATS:
        raise ValueError(f"--format must be one of {FORMATS}.")
    for flag, value in (
        ("--max-fit-rmsd", args.max_fit_rmsd),
        ("--max-pair-dev", args.max_pair_dev),
        ("--max-ref-rmsd", args.max_ref_rmsd),
        ("--max-axis-dev", args.max_axis_dev),
        ("--max-angle-dev", args.max_angle_dev),
    ):
        if value <= 0:
            raise ValueError(f"{flag} must be > 0 (got {value}).")
    chain = args.chain.strip()
    if not chain or any(ch.isspace() for ch in chain):
        raise ValueError(f"--chain must name one chain (got {args.chain!r}).")
    ref_names = [c.strip() for c in str(args.ref_chains).split(",")]
    if len(ref_names) != 2 or not all(ref_names) or ref_names[0] == ref_names[1]:
        raise ValueError(
            f"--ref-chains must be two different chain names, comma-separated (got "
            f"{args.ref_chains!r}): the chains R_a and R_b were cut from, in that order."
        )
    ref_col = "" if args.ref_col is None else str(args.ref_col).strip()
    if not ref_col:
        raise ValueError("--ref-col must name a table column.")
    repeat_arg = "" if args.repeat_length is None else str(args.repeat_length).strip()
    skip_arg = "" if args.skip_first is None else str(args.skip_first).strip()
    if not repeat_arg:
        raise ValueError("--repeat-length is empty.")
    if not skip_arg:
        raise ValueError("--skip-first is empty: it is required (0 only if the second repeat is complete).")
    linker_arg = UNSET if args.linker_length is None else str(args.linker_length).strip()
    if not linker_arg:
        raise ValueError("--linker-length is empty (omit the flag to skip the check).")
    for flag, text in (
        ("--repeat-length", repeat_arg),
        ("--skip-first", skip_arg),
        ("--linker-length", linker_arg),
    ):
        if any(ch in text for ch in "\t\n\r"):
            raise ValueError(f"{flag} contains a tab or newline; it rides a tab-separated file.")
    if args.no_tail:
        tail_mode, tail_trim = "none", 0
    elif args.tail_trim is not None:
        tail_mode, tail_trim = "trim", int(args.tail_trim)
    else:
        tail_mode, tail_trim = "full", 0

    column = args.input_column
    if column == NO_DEFAULT_COLUMN or column not in ctx.source_df.columns:
        available = ", ".join(str(c) for c in ctx.source_df.columns if str(c).endswith("_path"))
        raise ValueError(
            f"ringbuild has no default input column: pass -i/--input-column with the "
            f"column holding the chain laid out as repeat | linker | repeat (got "
            f"{column!r}, which table '{args.table}' does not have). Structure columns "
            f"available: {available or '(none)'}."
        )

    if ref_col == column:
        raise ValueError(
            f"-i and --ref-col are both {column!r}: every design would be its own reference."
        )
    ready = ctx.ready
    n_blank = int(
        ctx.source_df[column].isna().sum()
        + (ctx.source_df[column].astype(str).str.strip() == "").sum()
    )
    if n_blank:
        print(
            f"ringbuild: {n_blank} row(s) have no value in {column} and are not "
            f"submitted; they keep an EMPTY ringbuild_status (compare non-empty "
            f"statuses with the row count)."
        )

    # Never ctx.lookup for the lengths: see _ColumnAwareLookup. A blank own cell is a
    # per-design error row, not an inherited number and not an abort of the run.
    lookup = _ColumnAwareLookup(ctx.source_df, args.run_dir)
    members: list[tuple[str, ...]] = []
    n_unresolved = n_inherited = n_missing = n_no_ref = 0
    refs: set[str] = set()
    first_error = ""
    for name in ready.index:
        name = cast(str, name)
        src = Path(str(ready.at[name, column]))
        if not src.exists():
            # Submitted anyway: the worker writes 'error: structure missing', so the
            # row carries a status instead of silently keeping none.
            print(f"{name}: MISSING {src} (submitting so the task records an error)")
            n_missing += 1
        width, skip, linker, depth, error = UNSET, UNSET, UNSET, UNSET, UNSET
        ref = _resolve_ref(ctx, name, ref_col, lookup)
        if ref is None:
            n_no_ref += 1
            print(f"{name}: could not resolve {ref_col} -- submitting so the task records an error")
        else:
            refs.add(ref)
        lookup.reset()
        try:
            width = str(_resolve_int(repeat_arg, lookup, name, "--repeat-length"))
            skip = str(_resolve_int(skip_arg, lookup, name, "--skip-first"))
            if linker_arg != UNSET:
                linker = str(_resolve_int(linker_arg, lookup, name, "--linker-length"))
            depth = str(lookup.max_depth)
            if lookup.max_depth > 0:
                n_inherited += 1
        except Exception as exc:  # noqa: BLE001 - a per-design failure is an error row
            width, skip, linker, depth = UNSET, UNSET, UNSET, UNSET
            error = _one_line(exc) or "unresolved"
            first_error = first_error or error
            n_unresolved += 1
            print(f"{name}: could not resolve --repeat-length / --skip-first / --linker-length: {error}")
        if ref is None and error == UNSET:
            error = (
                f"could not resolve --ref-col {ref_col!r} (the row's own cell is blank or "
                f"absent, and no ancestor value is used when the table has the column)"
            )
            width, skip, linker, depth = UNSET, UNSET, UNSET, UNSET
        fields = (
            name, str(volume_path(src)), UNSET if ref is None else str(volume_path(Path(ref))),
            width, skip, linker, repeat_arg, skip_arg, linker_arg, depth, error,
        )  # fmt: skip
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
                "ringbuild: every row with an input is already OK in this leaf; nothing "
                "to submit (--force reruns them; a changed flag needs a new -l)."
            )
            return []
        raise ValueError(
            f"ringbuild has nothing to submit: no row of table '{args.table}' has a "
            f"value in {column!r} (or the --filter/--where selected none). Check -i."
        )
    if n_no_ref == len(members):
        raise ValueError(
            f"--ref-col {ref_col!r} resolved for NONE of the {len(members)} designs. Likely "
            f"causes: a typo, a column that exists neither in table '{args.table}' nor in "
            f"its ancestors, or a column the table HAS whose own cells are blank (a blank "
            f"own cell never falls back to an ancestor). Not {len(members)} bad designs: "
            f"nothing submitted."
        )
    print(
        f"ringbuild: {len(members)} design(s) against {len(refs)} distinct reference "
        f"structure(s) from {ref_col!r} -- expect one per parent complex."
    )
    if n_unresolved == len(members):
        raise ValueError(
            f"--repeat-length {repeat_arg!r} / --skip-first {skip_arg!r} / --linker-length "
            f"{linker_arg!r} resolved for NONE of the {len(members)} designs (first error: {first_error}). Likely "
            f"causes: a typo, a column absent from the table and its ancestors, a "
            f"non-integer result, or a '{{table.column}}' island (NOT supported: only bare "
            f"column names resolve, a 'table.column' name is never found, so every design "
            f"errors). Not {len(members)} bad designs: nothing submitted."
        )
    if n_unresolved:
        print(
            f"ringbuild: {n_unresolved}/{len(members)} design(s) could not resolve "
            f"--repeat-length / --skip-first / --linker-length; each collects as 'error: "
            f"could not resolve ...'. A blank own cell lands here BY DESIGN: a number is never "
            f"inherited from an ancestor row. First error: {first_error}"
        )
    if n_inherited:
        print(
            f"ringbuild: {n_inherited}/{len(members)} design(s) resolved an island from "
            f"an ANCESTOR table (the column is absent from '{args.table}' itself). That "
            f"is legitimate lineage; the raw TSV's lineage_depth records how far up."
        )
    if n_missing:
        print(f"ringbuild: {n_missing} structure file(s) missing; they collect as errors.")

    tasks_dir = ctx.submission_dir / "ringbuild_tasks"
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
                ",".join(ref_names),
                str(int(args.repeats_per_chain)),
                tail_mode,
                str(tail_trim),
                "1" if args.asu_only else "0",
                args.format,
                str(args.max_fit_rmsd),
                str(args.max_pair_dev),
                str(args.max_ref_rmsd),
                str(args.max_axis_dev),
                # Last, always non-empty: a manifest line never ends on an empty field.
                str(args.max_angle_dev),
            )
        )
    return rows
