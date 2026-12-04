#!/usr/bin/env python3
"""
Submit an array (SLURM or Modal) scanning, per design, which cut around a removed hairpin
(how many extra residues to remove on the left and on the right) and which loop length
can plausibly bridge the gap that is left, from the CA trace of a predicted ring.

Premise, which is the tool's whole contract: *a chain of R fused repeats of a ring, each
repeat carrying a hairpin that a design model will replace by a short loop; the two loop
ends are the residues kept on either side of the removed span.* The tool tests, for every
(a, b) -- a extra residues removed on the left of each span, b on the right, the SAME
(a, b) for every repeat -- whether the two anchors can be bridged by a loop of a plausible
length without running through the rest of the ring, and writes the best cut as three
integer columns that ride lineage, so a later ``{expr}`` island can put them into an
rfd4proteina contig. The test is geometric only (CA distances, a straight-line clearance
and two turn angles) and is blind to sequence and side chains. See ``loopscan_worker.py``
for the exact method and ``.claude/skills/loopscan/SKILL.md`` for the traps.

Positions are 1-based along ``--chain`` in FILE ORDER counting amino acids only (the frame
of ringbuild, outerpick and hisbond); no auth or label numbering is read. The rfd4proteina
input is the same chain in the same order, so these positions are its contig numbers
(provided its label_seq_id runs 1..L on that chain, which the caller checks).

``action: update`` -- a property of structures that already exist, so it annotates the
table in place; ``-t`` is required. ``loopscan_path`` is not written (no artifact).
CPU-only: the builder forces ``gpus_per_task = 0``.

``default_input_column`` is the ``"not applicable"`` sentinel (as in outerpick): the
column holding the FULL predicted ring differs per campaign, so the builder refuses the
run unless ``-i`` names a column the table has. ``--chain``, ``--span``,
``--max-trim-left``, ``--max-trim-right``, ``--min-loop`` and ``--max-loop`` are required
with NO default: each is a property of the campaign and a wrong default is silent.

``--span START:END`` (repeatable, one per repeat) may embed ``{expr}`` islands (integers
only), resolved per design HERE, at submit time. The islands do NOT use the ordinary
lineage lookup (nearest non-null wins): they use a column-aware walk that stops at the
first table holding the column, so a blank own cell is an ERROR ROW for that design and
never another row's number; ``spans_arg`` (the templates verbatim) and
``span_lineage_depth`` are written to the raw per-design TSVs.

Several designs are packed into one task (``--designs-per-task``): the work is a CA scan
of a few hundred cuts, well under a second per design, against a container cold start of
seconds.

Usage:
    sapia run loopscan outputs/<run_dir> \\
        --table table1 \\
        --input-column ring_path \\
        --chain A \\
        --span '{hp1_start}:{hp1_end}' --span '{hp2_start}:{hp2_end}' \\
        --span '{hp3_start}:{hp3_end}' \\
        --max-trim-left 6 --max-trim-right 6 --min-loop 3 --max-loop 8
"""

import re
from argparse import ArgumentParser
from pathlib import Path
from typing import cast

import pandas as pd
from prosapia.core import CommonArgs, DataManager, ManifestCtx
from prosapia.core.executors import volume_path
from prosapia.core.naming import PARENT_NAME, PARENT_TABLE, status_column
from prosapia.utils import resolve_template

from .loopscan_worker import (
    DEFAULT_CANDIDATE,
    DEFAULT_FLANK_IGNORE,
    DEFAULT_MAX_TURN,
    DEFAULT_MIN_CLEARANCE,
    DEFAULT_REACH,
    MAX_REACH,
    MAX_SCAN_CUTS,
    UNSET,
    format_spans,
    parse_span,
)

# The sentinel default_input_column (see the module docstring): matches no column, so
# the builder's check below always fires unless -i was given.
NO_DEFAULT_COLUMN = "not applicable"


class LoopscanArgs(CommonArgs):
    chain: str
    span: list[str]
    max_trim_left: int
    max_trim_right: int
    min_loop: int
    max_loop: int
    candidate: int
    reach: float
    min_clearance: float
    max_turn: float
    flank_ignore: int
    designs_per_task: int


class _ColumnAwareLookup:
    """A ``resolve_template`` lookup that NEVER inherits a blank own cell (a copy of
    outerpick's, kept in sync by hand: tool run modules do not import each other).

    ``DataManager.lookup`` returns the FIRST NON-NULL value found anywhere up
    ``parent_table``/``parent_name``, so a design whose own cell is NA silently resolves
    to an ANCESTOR ROW'S number whenever the column exists at two levels, and its spans
    would be another design's. This walk stops at the first frame whose COLUMNS contain
    the name and returns that frame's cell AS IS, NaN included, so ``expr.py`` raises and
    the design becomes an error row. ``max_depth`` (0 = the row's own table, 1 = its
    parent, ...) is the deepest island of the templates just resolved; it is published as
    ``span_lineage_depth``. Frames are cached: one read per ancestor table.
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


def add_run_loopscan_args(parser: ArgumentParser) -> None:
    parser.add_argument(
        "--chain",
        type=str,
        required=True,
        help="REQUIRED, no default. The chain of the ring file to scan (the other chains "
        "are obstacles). Positions are 1-based along it in FILE ORDER, amino acids only. "
        "A chain the file does not have is an error row.",
    )
    parser.add_argument(
        "--span",
        action="append",
        required=True,
        metavar="START:END",
        help="REQUIRED, repeatable, exactly ONE per repeat of the chain (3 for a chain of "
        "3 fused repeats). 1-based chain positions (both inclusive) of the residues that "
        "are removed at zero extra trim in that repeat. May embed {expr} islands "
        "(integers only, + - * //), resolved per design at submit up the lineage, e.g. "
        "'{hp1_start}:{hp1_end}'. The same (a, b) trim is applied to every span. A span "
        "past the chain end, or two spans that overlap, is an error row.",
    )
    parser.add_argument(
        "--max-trim-left",
        type=int,
        required=True,
        help="REQUIRED, no default. Extra residues removable beyond START on the left, "
        "scanned 0..N.",
    )
    parser.add_argument(
        "--max-trim-right",
        type=int,
        required=True,
        help="REQUIRED, no default. Extra residues removable beyond END on the right, "
        "scanned 0..N.",
    )
    parser.add_argument(
        "--min-loop",
        type=int,
        required=True,
        help="REQUIRED, no default. Shortest loop (residues) the design may be given; the "
        "needed length is never below this.",
    )
    parser.add_argument(
        "--max-loop",
        type=int,
        required=True,
        help="REQUIRED, no default. Longest loop (residues) accepted; a cut that needs "
        "more is infeasible.",
    )
    parser.add_argument(
        "--candidate",
        type=int,
        default=DEFAULT_CANDIDATE,
        help=f"Take the K-th ranked feasible cut (default {DEFAULT_CANDIDATE}, the best). "
        f"Fewer than K feasible cuts is an error row. Alternative cuts go under another "
        f"-l label.",
    )
    parser.add_argument(
        "--reach",
        type=float,
        default=DEFAULT_REACH,
        help=f"Angstrom of CA-CA span credited per loop residue (default "
        f"{DEFAULT_REACH:g}). The hard physical bound is {MAX_REACH:g}; must be in "
        f"(0, {MAX_REACH:g}]. First guess, not tuned on real rings.",
    )
    parser.add_argument(
        "--min-clearance",
        type=float,
        default=DEFAULT_MIN_CLEARANCE,
        help=f"Smallest accepted distance (A) from the straight anchor-to-anchor segment "
        f"to any backbone atom of the ring (default {DEFAULT_MIN_CLEARANCE:g}). First guess.",
    )
    parser.add_argument(
        "--max-turn",
        type=float,
        default=DEFAULT_MAX_TURN,
        help=f"Largest accepted turn (deg, 0 = straight on) between the chain direction "
        f"at an anchor and the anchor-to-anchor direction (default {DEFAULT_MAX_TURN:g}). "
        f"First guess.",
    )
    parser.add_argument(
        "--flank-ignore",
        type=int,
        default=DEFAULT_FLANK_IGNORE,
        help=f"Residues of the scanned chain either side of the anchors excluded from the "
        f"clearance test (default {DEFAULT_FLANK_IGNORE}): they are bonded neighbours of "
        f"the anchors and always close to the segment's ends.",
    )
    parser.add_argument(
        "--designs-per-task",
        type=int,
        default=100,
        help="Designs per task (default 100): the per-design work is well under a second, "
        "so this amortises the container cold start.",
    )


def _one_line(text: object) -> str:
    return " ".join(str(text).split())


def build_loopscan_manifest(ctx: ManifestCtx[LoopscanArgs]) -> list[tuple[str, ...]]:
    ctx.args.gpus_per_task = 0  # CPU-only tool

    args = ctx.args
    if args.designs_per_task < 1:
        raise ValueError("--designs-per-task must be >= 1.")
    if args.max_trim_left < 0 or args.max_trim_right < 0:
        raise ValueError(
            f"--max-trim-left and --max-trim-right must be >= 0 (got {args.max_trim_left}, "
            f"{args.max_trim_right})."
        )
    if (args.max_trim_left + 1) * (args.max_trim_right + 1) > MAX_SCAN_CUTS:
        raise ValueError(f"the scan would exceed {MAX_SCAN_CUTS} cuts; lower the max trims.")
    if args.min_loop < 1:
        raise ValueError(f"--min-loop must be >= 1 (got {args.min_loop}).")
    if args.max_loop < args.min_loop:
        raise ValueError(f"--max-loop ({args.max_loop}) is below --min-loop ({args.min_loop}).")
    if args.candidate < 1:
        raise ValueError(f"--candidate must be >= 1 (got {args.candidate}).")
    if not 0 < args.reach <= MAX_REACH:
        raise ValueError(
            f"--reach must be in (0, {MAX_REACH:g}] (got {args.reach}): {MAX_REACH:g} A is "
            f"the CA-CA bound of one residue."
        )
    if args.min_clearance < 0:
        raise ValueError(f"--min-clearance must be >= 0 (got {args.min_clearance}).")
    if not 0 < args.max_turn <= 180:
        raise ValueError(f"--max-turn must be in (0, 180] degrees (got {args.max_turn}).")
    if args.flank_ignore < 0:
        raise ValueError(f"--flank-ignore must be >= 0 (got {args.flank_ignore}).")
    chain = args.chain.strip()
    if not chain or any(ch.isspace() for ch in chain):
        raise ValueError(f"--chain must name one chain (got {args.chain!r}).")
    span_args = [s.strip() for s in args.span]
    if not span_args or any(not s for s in span_args):
        raise ValueError("--span is empty; pass one START:END per repeat.")
    for s in span_args:
        if any(ch in s for ch in "\t\n\r,|"):
            raise ValueError(
                f"--span {s!r} contains a tab, newline, comma or '|'; spans ride "
                f"comma-separated task-file cells."
            )
        if ":" not in re.sub(r"\{[^}]*\}", "", s):
            raise ValueError(f"--span {s!r} is not START:END (no ':' outside the braces).")

    column = args.input_column
    if column == NO_DEFAULT_COLUMN or column not in ctx.source_df.columns:
        available = ", ".join(str(c) for c in ctx.source_df.columns if str(c).endswith("_path"))
        raise ValueError(
            f"loopscan has no default input column: pass -i/--input-column with the "
            f"column holding the FULL predicted RING (every ring chain, one file; got "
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
            f"loopscan: {n_blank} row(s) have no value in {column} and are not "
            f"submitted; they keep an EMPTY loopscan_status (compare non-empty "
            f"statuses with the row count)."
        )

    # Never ctx.lookup for --span: see _ColumnAwareLookup. A blank own cell is a
    # per-design error row, not an inherited number and not an abort of the run.
    lookup = _ColumnAwareLookup(ctx.source_df, args.run_dir)
    spans_arg_joined = "|".join(span_args)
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
        spans, depth, error = UNSET, UNSET, UNSET
        lookup.reset()
        try:
            resolved = [parse_span(resolve_template(s, lookup, name)) for s in span_args]
            spans = format_spans(resolved)
            depth = str(lookup.max_depth)
            if lookup.max_depth > 0:
                n_inherited += 1
        except Exception as exc:  # noqa: BLE001 - a per-design failure is an error row
            error = _one_line(exc) or "unresolved"
            first_error = first_error or error
            n_unresolved += 1
            print(f"{name}: could not resolve --span {spans_arg_joined!r}: {error}")
        fields = (name, str(volume_path(src)), spans, spans_arg_joined, depth, error)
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
                "loopscan: every row with an input is already OK in this leaf; nothing "
                "to submit (--force reruns them)."
            )
            return []
        raise ValueError(
            f"loopscan has nothing to submit: no row of table '{args.table}' has a "
            f"value in {column!r} (or the --filter/--where selected none). Check -i."
        )
    if n_unresolved == len(members):
        raise ValueError(
            f"--span {spans_arg_joined!r} resolved for NONE of the {len(members)} designs "
            f"(first error: {first_error}). Likely causes: a typo, a column absent from the "
            f"table and its ancestors, a negative or reversed span, or a '{{table.column}}' "
            f"island (NOT supported: only bare column names resolve). Not {len(members)} "
            f"bad designs: nothing submitted."
        )
    if n_unresolved:
        print(
            f"loopscan: {n_unresolved}/{len(members)} design(s) could not resolve "
            f"--span {spans_arg_joined!r}; each collects as 'error: could not resolve ...'. "
            f"A blank own cell lands here BY DESIGN: a number is never inherited from an "
            f"ancestor row. First error: {first_error}"
        )
    if n_inherited:
        print(
            f"loopscan: {n_inherited}/{len(members)} design(s) resolved an island from "
            f"an ANCESTOR table (the column is absent from '{args.table}' itself). That "
            f"is legitimate lineage; the raw TSV's span_lineage_depth records how far up."
        )
    if n_missing:
        print(f"loopscan: {n_missing} structure file(s) missing; they collect as errors.")

    tasks_dir = ctx.submission_dir / "loopscan_tasks"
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
                str(args.min_loop),
                str(args.max_loop),
                str(args.max_trim_left),
                str(args.max_trim_right),
                str(args.candidate),
                str(args.reach),
                str(args.min_clearance),
                str(args.max_turn),
                # Last, always non-empty: a manifest line never ends on an empty field.
                str(args.flank_ignore),
            )
        )
    return rows
