#!/usr/bin/env python3
"""
Submit an array (SLURM or Modal) asking, per design and per named binder position: how
much of the interface energy does that side chain carry?

Each scanned residue is mutated to alanine (``--mutate-to``) and the neighbourhood is
repacked with EXACTLY the protocol the wild type gets, so the difference of the two
InterfaceAnalyzer energies cancels what the protocol itself does. ``ddg = dG(mutant) -
dG(wild type)``, REU, **POSITIVE = removing the side chain weakened binding**. Flags,
scope limits, traps and how to read the columns:
``.claude/skills/alascan/SKILL.md``.

``action: update``: how much one of its residues contributes is a property of an
existing design, so the table is annotated in place and no child is minted. Run it twice
with different ``-l/--dir-label`` to scan two structure columns, two radii or two
mutation targets onto one table. CPU only (the builder forces ``gpus_per_task = 0``).

THE QUANTITY IS THE BUNDLED ``pyrosetta`` TOOL'S. The score function, the init flags and
the InterfaceAnalyzer settings are copied from
``prosapia/tools/pyrosetta/pyrosetta_worker.py`` (commit 08b84ba), so ``alascan_input_dg``
-- the input pose scored with no repack of ours -- must reproduce that row's stored
``pyrosetta_<label>_if_dG`` to within the analyzer's own packing noise. That is the
invariant a verifier checks, and it is the only thing tying this tool's REU to the
campaign's other REU. ``input_dg`` is a SINGLE analyzer draw, so the yardstick for
"within noise" is the row's own ``wt_dg_sd`` (an upper bound on that noise).

IT MEASURES THE NEUTRAL SIDE CHAIN'S CONTRIBUTION, NOT A PROTONATION PENALTY. Removing a
histidine is not protonating it. A large ddG is the necessary condition for protonation
to break the interface, never the sufficient one; the pKa is ``propka`` and the ring
nitrogen's donor/acceptor role is ``hisbond``.

``default_input_column`` is the ``"not applicable"`` sentinel (as in propka, hisbond,
epitope, cms, chainsel), so the builder raises unless ``-i/--input-column`` is given:
the honest input is a RELAXED complex WITH HYDROGENS, and no column name can be assumed.

CIF IN, PDB OUT, HERE: a CIF input is converted with ``ensure_pdb`` (gemmi, auth chain
letters and numbers kept, cached under ``run_dir/.cif_to_pdb``) at submit time, where
prosapia exists; the collected ``<leaf>_path`` is the file PyRosetta read.

THE POSITIONS COME IN AS PLAIN NUMBERS. ``--positions`` is a comma-separated list of
1-BASED positions along the binder chains' protein residues in pose (file) order, with
no default and no knowledge of any other tool's columns. Per-design values reach it
through prosapia's ``{expr}`` island layer, written by the caller::

    --positions '{atomiumph_centre1_idx1},{atomiumph_centre2_idx1}'

One island resolves to exactly one integer and the commas between them are literal
template text, so a comma-joined cell cannot ride through one island and the caller
names one column per centre. A row whose column is NA becomes an ERROR ROW rather than a
silently shorter scan.

THE POSITIONS ARE NEVER INHERITED FROM AN ANCESTOR ROW (the same rule as hisbond, and
the opposite of what ``{expr}`` does for every other flag in this workspace).
``ctx.lookup`` returns the first NON-NULL value found anywhere up the lineage, which on a
table carrying the column at two levels would hand a design ANOTHER ROW'S histidine and
collect ``OK``. ``_ColumnAwareLookup`` stops at the first frame whose COLUMNS hold the
name and returns that frame's cell as is, NaN included, so a blank own cell raises and
the design becomes a loud error row. Where the positions did come from is published as
``centres_lineage_depth`` (0 = the design's own table; with several islands, the DEEPEST
one).

A design that resolves nothing is SUBMITTED ANYWAY and lands as ``error: could not
resolve ...``, never dropped: silently submitting fewer designs than the table holds is
this workspace's most expensive quiet failure.
"""

import math
from argparse import ArgumentParser
from pathlib import Path
from typing import cast

import pandas as pd

from prosapia.core import CommonArgs, DataManager, ManifestCtx
from prosapia.core.executors import volume_path
from prosapia.core.naming import PARENT_NAME, PARENT_TABLE, status_column
from prosapia.utils import ensure_pdb, expand_chain_spec
from prosapia.utils.expr import resolve_template

# Every shared constant and parser comes from the worker, so a submit can never accept
# what the worker would refuse. The import runs on this side only: the worker imports
# nothing but the standard library at module level (it also runs in the tool image,
# which has no prosapia) and must stay that way, because a module-level failure there
# breaks tool DISCOVERY for every sapia command.
from .alascan_worker import (
    AMINO_ACIDS,
    DEFAULT_DESIGNS_PER_TASK,
    DEFAULT_MUTATE_TO,
    DEFAULT_NREPEATS,
    DEFAULT_REPACK_RADIUS,
    DEFAULT_SEED,
    EXPECT_RESNAME_NONE,
    MAX_CENTRE_COLUMNS,
    MINIMIZE_MODES,
    MINIMIZE_NONE,
    parse_expect_resname,
    parse_minimize,
    parse_mutate_to,
    parse_positions,
)

# The sentinel default_input_column (see the module docstring).
NO_DEFAULT_COLUMN = "not applicable"

# --expect-binder-len-col resolved nowhere: the worker must error, not skip the check.
UNRESOLVED_EXPECT = "__unresolved__"


class AlascanArgs(CommonArgs):
    binder_chains: str
    target_chains: str
    positions: str
    expect_resname: str
    expect_binder_len_col: str | None
    mutate_to: str
    repack_radius: float
    nrepeats: int
    seed: int
    minimize: str
    keep_poses: bool
    designs_per_task: int


def _clean(value: object) -> str | None:
    """A table cell as a non-empty string, or None for null/blank/absent."""
    if value is None:
        return None
    try:
        if pd.isna(value):  # type: ignore[arg-type]
            return None
    except (TypeError, ValueError):  # arrays and other non-scalars
        return None
    text = str(value).strip()
    return text or None


def _resolve(ctx: ManifestCtx[AlascanArgs], name: str, column: str) -> str | None:
    """The row's value for ``column``, or None when it cannot be resolved.

    If this table HAS ``column`` the row's own cell is the answer; a blank never falls
    back to an ancestor (that would describe another design). Only an ABSENT column
    walks the lineage, nearest ancestor first, as in hisbond and propka.
    """
    if column in ctx.source_df.columns:
        if name not in ctx.source_df.index:
            return None
        return _clean(ctx.source_df.at[name, column])
    return _clean(ctx.lookup(name, column))


class _ColumnAwareLookup:
    """A ``resolve_template`` lookup that NEVER inherits a blank own cell.

    ``DataManager.lookup`` returns the FIRST NON-NULL value found anywhere up
    ``parent_table``/``parent_name``, so a design whose own ``..._centre2_idx1`` is NA
    would silently resolve to an ANCESTOR ROW'S position whenever the column exists at
    two levels (a second upstream leaf, an unlabelled re-run, a merge that lifts the
    column onto more than one generation). The row would then collect ``OK`` while
    describing a histidine this design never had -- and the residue-name check only
    catches it when the borrowed position happens not to be a His.

    This walk stops at the first frame whose COLUMNS contain the name and returns that
    frame's cell AS IS, NaN included, so ``expr.py`` raises and the design becomes an
    error row. ``max_depth`` is the DEEPEST island's depth (0 = the design's own table)
    and is published as ``centres_lineage_depth`` so an already-collected table can
    still be audited. Frames are cached: one read per ancestor table, not per design.

    Copied deliberately rather than imported from hisbond: tools are independent, and a
    shared helper would make one tool's edit silently change another's positions.
    """

    def __init__(self, df: pd.DataFrame, run_dir: Path) -> None:
        self._df = df
        # Read-only: DataManager.__init__ only builds the backend closures, so a second
        # handle on the run_dir takes no lock.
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
                # Found the column: this frame's cell is the answer, NaN included.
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
            cur_df, cur_name, depth = (
                self._frame(str(parent_table)),
                str(parent_name),
                depth + 1,
            )


def add_run_alascan_args(parser: ArgumentParser) -> None:
    parser.add_argument(
        "--binder-chains",
        type=str,
        required=True,
        help="The BINDER chain(s), chain mini-language ('A', 'A,B', 'A:C'). NO "
        "DEFAULT: which letter the binder is depends on how the complex was built, and "
        "a defaulted letter would scan the WRONG MOLECULE with status OK. The scanned "
        "positions are counted along these chains' protein residues in pose (file) "
        "order. Must be disjoint from --target-chains, and together with it must cover "
        "EVERY chain of the structure (otherwise the interface spec would describe a "
        "separation you did not ask for, and the design errors).",
    )
    parser.add_argument(
        "--target-chains",
        type=str,
        required=True,
        help="The TARGET chain(s) the binder is scored against, same mini-language. NO "
        "DEFAULT. The InterfaceAnalyzer spec is derived as "
        "'<target chains>_<binder chains>' and echoed as alascan_if_partners: READ IT "
        "before comparing any dG across rows or runs, exactly as for "
        "pyrosetta_if_partners. dG_separated is symmetric in the two sides, so the "
        "order of the spec does not change the number -- the membership does.",
    )
    parser.add_argument(
        "--positions",
        type=str,
        required=True,
        help="The residues to scan: comma-separated 1-BASED POSITIONS ALONG THE BINDER "
        "CHAINS' PROTEIN RESIDUES IN POSE (FILE) ORDER (e.g. '12,45'), NOT residue "
        "numbers. NO DEFAULT. Per-design values come through prosapia's {expr} "
        "islands, which the CALLER writes: --positions "
        "'{atomiumph_centre1_idx1},{atomiumph_centre2_idx1}' resolves one integer per "
        "island per design (the commas are literal text), so one column is named per "
        "centre and this tool knows no other tool's column names. A design whose "
        "island resolves to nothing or to a non-integer is an ERROR ROW, never a "
        "shorter scan. A POSITION IS NEVER INHERITED FROM AN ANCESTOR ROW: the "
        "resolution stops at the first table that HAS the column, so a design whose "
        "own cell is blank errors instead of silently borrowing another design's "
        "residue; where the positions came from is published as "
        "alascan_centres_lineage_depth. Positions must be >= 1 and distinct. Echoed "
        f"verbatim as alascan_centres_source. The first {MAX_CENTRE_COLUMNS} get "
        "centre<k>_* columns; every row-level column covers all of them.",
    )
    parser.add_argument(
        "--expect-resname",
        type=str,
        default=EXPECT_RESNAME_NONE,
        help="Optional three-letter residue name every scanned position MUST hold "
        f"(default '{EXPECT_RESNAME_NONE}', i.e. the check is not made). Pass 'HIS' "
        "for a histidine scan: the variants HID/HIE/HIP/HSD/HSE/HSP are accepted (and "
        "'HIS' is what the centre<k>_resname echo shows, because PyRosetta "
        "canonicalises every histidine to that name3). A position holding another "
        "amino acid is an ERROR ROW for that design, every science column NA -- a "
        "plausible ddG on the wrong residue is the failure class this flag exists to "
        "prevent, so pass it whenever you know what should be there. WITHOUT IT "
        "alascan_centres_resname_ok is NA on every row: nothing was checked, and a "
        "count there would read as 'checked and matched'.",
    )
    parser.add_argument(
        "--expect-binder-len-col",
        type=str,
        default=None,
        help="Optional table column holding the EXPECTED total protein-residue count "
        "of the binder chains: an integer (e.g. 'atomiumph_seq_len') or a one-letter "
        "sequence, resolved up the lineage. When given, a different count is an ERROR "
        "for that design: that is the check that catches a chain letter which EXISTS "
        "but is the wrong molecule, which nothing else here can see. A check asked for "
        "and unresolvable is also an error row. Pass it whenever the column exists.",
    )
    parser.add_argument(
        "--mutate-to",
        type=str,
        default=DEFAULT_MUTATE_TO,
        help=f"The residue each scanned position is mutated to (default "
        f"{DEFAULT_MUTATE_TO}; validated against the 20 canonical amino acids). "
        f"Alanine is the convention: it truncates the side chain at CB without "
        f"changing the backbone propensity. GLY also removes CB (and the backbone "
        f"entropy with it, which this static protocol cannot see); any other target "
        f"makes the ddG a substitution, not a deletion. A scanned position whose "
        f"residue is ALREADY this one is an ERROR ROW: mutating X to X measures "
        f"nothing and its ddG would be packing noise reported as a bystander. Echoed "
        f"as alascan_mutate_to; two leaves with different targets must not be pooled.",
    )
    parser.add_argument(
        "--repack-radius",
        type=float,
        default=DEFAULT_REPACK_RADIUS,
        help=f"Radius (A) around the SIDE-CHAIN heavy atoms of the scanned residues "
        f"within which residues of BOTH chains are repacked (default "
        f"{DEFAULT_REPACK_RADIUS}). The scanned residues are always included, the set "
        f"is computed ONCE from the wild type and the SAME set is repacked in every "
        f"state, so the protocol cancels in the difference. Larger is more thorough, "
        f"noisier and slower (cost rises steeply); echoed as alascan_repack_radius and "
        f"recorded per design as alascan_n_repack_res. Must be > 0.",
    )
    parser.add_argument(
        "--nrepeats",
        type=int,
        default=DEFAULT_NREPEATS,
        help=f"Independent repeats of the whole protocol (default "
        f"{DEFAULT_NREPEATS}). The reported ddG is the mean over repeats of (mutant "
        f"of repeat r minus wild type of repeat r), and the _sd columns its sample "
        f"standard deviation. EVERY STATE OF EVERY REPEAT GETS ITS OWN DERIVED SEED, "
        f"so the two sides of that difference do NOT share a packing draw: the "
        f"pairing is bookkeeping, the difference carries var(mutant) + var(wild "
        f"type), and _sd is the SD of that sum. The ddG of a polar residue is noisy, "
        f"so READ THE SD: with --nrepeats 1 every _sd column is NA (not 0) and the "
        f"row carries no estimate of its own noise. Must be >= 1.",
    )
    parser.add_argument(
        "--seed",
        type=int,
        default=DEFAULT_SEED,
        help=f"Base RNG seed (default {DEFAULT_SEED}). Every packing operation is "
        f"preceded by a seed derived deterministically (sha256) from this value, the "
        f"design name, the state and the repeat index, so the result does NOT depend "
        f"on how designs were packed into tasks and a rerun with the same seed is "
        f"byte-identical. Echoed as alascan_seed.",
    )
    parser.add_argument(
        "--minimize",
        type=str,
        default=MINIMIZE_NONE,
        choices=list(MINIMIZE_MODES),
        help=f"Side-chain minimisation after the repack. Default "
        f"'{MINIMIZE_NONE}': repack only, BACKBONE AND CHI FIXED afterwards, which is "
        f"what makes the two states comparable at all. 'sc' adds a chi-only "
        f"minimisation of the repack set (lbfgs_armijo_nonmonotone, tol 0.01); it "
        f"relaxes the mutant's hole a little further and is slower. Echoed as "
        f"alascan_minimize; the two modes are not one population.",
    )
    parser.add_argument(
        "--keep-poses",
        action="store_true",
        help="Keep the FIRST repeat's repacked poses as <submission dir>/<name>_poses/"
        "{wt,centre<k>,all}.pdb (off by default). Turn it on for a verification leaf: "
        "they are what an independent script must reproduce the dG values from.",
    )
    parser.add_argument(
        "--designs-per-task",
        type=int,
        default=DEFAULT_DESIGNS_PER_TASK,
        help=f"Designs per task (default {DEFAULT_DESIGNS_PER_TASK}). ONE DESIGN IS "
        f"EXPENSIVE: (number of mutants + 1) x --nrepeats repacks, each followed by an "
        f"InterfaceAnalyzer run that repacks the separated partners and computes "
        f"packstat, on the whole complex. For 3 centres that is 5 states x 3 repeats = "
        f"15 of each. Time one design on a verification leaf before any fan-out, and "
        f"raise -T if the task walltime is short.",
    )


def build_alascan_manifest(ctx: ManifestCtx[AlascanArgs]) -> list[tuple[str, ...]]:
    ctx.args.gpus_per_task = 0  # CPU-only tool: callers never need -g 0

    binder_chains = expand_chain_spec(ctx.args.binder_chains)
    if not binder_chains:
        raise ValueError("--binder-chains must name at least one chain (e.g. 'A').")
    if len(set(binder_chains)) != len(binder_chains):
        raise ValueError(f"--binder-chains lists a chain twice: {binder_chains}.")
    target_chains = expand_chain_spec(ctx.args.target_chains)
    if not target_chains:
        raise ValueError("--target-chains must name at least one chain (e.g. 'B').")
    if len(set(target_chains)) != len(target_chains):
        raise ValueError(f"--target-chains lists a chain twice: {target_chains}.")
    overlap = sorted(set(binder_chains) & set(target_chains))
    if overlap:
        raise ValueError(
            f"chain {overlap[0]} is in both --binder-chains and --target-chains; the "
            f"binder cannot be its own binding partner."
        )
    for chains, flag in ((binder_chains, "--binder-chains"),
                         (target_chains, "--target-chains")):
        bad = [c for c in chains if len(c) != 1]
        if bad:
            raise ValueError(
                f"{flag} must name single-letter chain IDs; got {bad}. The "
                f"InterfaceAnalyzer dock-chains spec is a string of chain letters and "
                f"cannot express a two-character ID."
            )
    # Derived here, never guessed in the worker, and echoed as alascan_if_partners.
    if_partners = f"{''.join(target_chains)}_{''.join(binder_chains)}"

    repack_radius = float(ctx.args.repack_radius)
    if not math.isfinite(repack_radius) or repack_radius <= 0:
        raise ValueError(
            f"--repack-radius must be a positive number of angstroms, got "
            f"{repack_radius}. A non-positive radius would repack only the scanned "
            f"residues themselves, which is a different (and unstated) protocol."
        )
    if ctx.args.nrepeats < 1:
        raise ValueError("--nrepeats must be >= 1.")
    if ctx.args.designs_per_task < 1:
        raise ValueError("--designs-per-task must be >= 1.")
    # Refused HERE, before a single container starts: the worker re-validates the same
    # way, with the same functions.
    mutate_to = parse_mutate_to(ctx.args.mutate_to)
    expect_resname = parse_expect_resname(ctx.args.expect_resname)
    minimize = parse_minimize(ctx.args.minimize)
    if expect_resname != EXPECT_RESNAME_NONE and expect_resname not in AMINO_ACIDS:
        raise ValueError(f"--expect-resname {expect_resname!r} is not a canonical name.")

    positions_arg = ctx.args.positions.strip()
    if not positions_arg:
        raise ValueError(
            "--positions must list at least one 1-based binder position (e.g. '12,45' "
            "or '{some_position_column}')."
        )
    if any(ch in positions_arg for ch in "\t\n\r"):
        raise ValueError(
            f"--positions {positions_arg!r} contains a tab or newline; it rides the "
            f"tab-separated manifest and would split into two fields."
        )
    if "{" not in positions_arg:
        parse_positions(positions_arg)  # a literal list: syntax checked up front

    expect_col = (ctx.args.expect_binder_len_col or "").strip()

    column = ctx.args.input_column
    if column == NO_DEFAULT_COLUMN:
        available = ", ".join(
            str(c) for c in ctx.source_df.columns if str(c).endswith("_path")
        )
        raise ValueError(
            f"alascan has no default input column: pass -i/--input-column with the "
            f"structure column holding the RELAXED COMPLEX WITH HYDROGENS (binder + "
            f"target), normally a pyrosetta leaf's '<leaf>_path'. Structure columns in "
            f"table '{ctx.args.table}': {available or '(none)'} -- a PARENT table's "
            f"column is also valid and is resolved up the lineage. A structure without "
            f"hydrogens is an error row: PyRosetta would build them and choose each "
            f"histidine's tautomer itself."
        )

    # Not ctx.ready: it drops blank-input rows, which must become error rows.
    ready = ctx.source_df
    status_col = status_column(ctx.leaf)
    if not ctx.args.force and status_col in ready.columns:
        ready = ready[ready[status_col] != "OK"]

    members: list[tuple[str, str, str, str, str, str]] = []
    n_no_structure = 0
    n_no_positions = 0
    n_inherited = 0
    first_positions_error = ""
    # Never ctx.lookup for --positions: see _ColumnAwareLookup for why that is unsafe.
    positions_lookup = _ColumnAwareLookup(ctx.source_df, ctx.args.run_dir)
    for name in ready.index:
        name = cast(str, name)
        raw = _resolve(ctx, name, column)
        if raw is None:
            n_no_structure += 1
            print(
                f"{name}: could not resolve {column} (blank own cell, or absent from "
                f"this table and every ancestor) -- submitting anyway so the task "
                f"records an error"
            )

        positions = ""
        positions_error = ""
        positions_depth = ""
        positions_lookup.reset()
        try:
            positions = ",".join(
                str(p)
                for p in parse_positions(
                    resolve_template(positions_arg, positions_lookup, name)
                )
            )
            positions_depth = str(positions_lookup.max_depth)
            if positions_lookup.max_depth > 0:
                n_inherited += 1
        except Exception as e:  # noqa: BLE001 - a per-design failure is an error row
            positions_error = " ".join(str(e).split())  # one line: it lands in a cell
            first_positions_error = first_positions_error or positions_error
            n_no_positions += 1
            print(
                f"{name}: could not resolve --positions {positions_arg!r}: "
                f"{positions_error} -- submitting anyway so the task records an error"
            )

        expect_value = _resolve(ctx, name, expect_col) if expect_col else None
        if expect_col and expect_value is None:
            # Asked for but cannot be made: an error row, not a skipped check.
            print(
                f"{name}: --expect-binder-len-col {expect_col} resolves nowhere; the "
                f"binder-length check cannot be made and the design will error"
            )
            expect_value = UNRESOLVED_EXPECT

        src = ""
        if raw is not None:
            path = Path(raw)
            # PyRosetta reads PDB; convert here, where prosapia (and gemmi) exist. A
            # path that does not exist is passed raw: the worker records the error.
            if path.exists():
                path = ensure_pdb(path, ctx.args.run_dir)
            src = str(volume_path(path))
        expect_value = expect_value or ""
        for label, field in (("the structure path", src),
                             (expect_col or "the expected-length cell", expect_value)):
            if any(ch in field for ch in "\t\n\r"):
                raise ValueError(
                    f"design {name}: {label} contains a tab or newline ({field!r}); it "
                    f"rides a tab-separated task file and would shift every later field."
                )
        members.append((name, src, positions, positions_depth, expect_value,
                        positions_error))

    if n_no_structure:
        print(
            f"alascan: {n_no_structure}/{len(members)} design(s) could not resolve "
            f"{column}. Their tasks write 'error: could not resolve ...', but a row "
            f"whose OWN {column} cell is blank is skipped by collect (clean_ready) and "
            f"keeps an EMPTY alascan_status -- compare non-empty statuses with the row "
            f"count."
        )
    if n_no_positions:
        print(
            f"alascan: {n_no_positions}/{len(members)} design(s) could not resolve "
            f"--positions {positions_arg!r}; each will collect as 'error: ...'. A row "
            f"whose OWN table has the column but NOT a value for this design lands "
            f"here BY DESIGN: the position is never inherited from an ancestor row."
        )
    if n_inherited:
        print(
            f"alascan: {n_inherited}/{len(members)} design(s) resolved at least one "
            f"--positions island from an ANCESTOR table (the column is absent from "
            f"'{ctx.args.table}' itself). That is legitimate lineage, but check "
            f"alascan_centres_lineage_depth on the collected rows: it reports the "
            f"DEEPEST island, and a depth > 0 means the positions describe this design "
            f"only if the ancestor row is its own."
        )
    if members and n_no_structure == len(members):
        raise ValueError(
            f"alascan resolved no structure at all for any of the {len(members)} ready "
            f"designs via column {column!r} (searched table '{ctx.args.table}' and its "
            f"ancestors). Check -i/--input-column."
        )
    if members and n_no_positions == len(members):
        raise ValueError(
            f"alascan resolved --positions {positions_arg!r} for NONE of the "
            f"{len(members)} ready designs (searched table '{ctx.args.table}' and its "
            f"ancestors). First failure: {first_positions_error}. Without positions "
            f"there is nothing to scan, so this is a typo in --positions, not a "
            f"per-design gap."
        )

    tasks_dir = ctx.submission_dir / "alascan_tasks"
    tasks_dir.mkdir(parents=True, exist_ok=True)
    per_task = ctx.args.designs_per_task
    manifest_rows: list[tuple[str, ...]] = []
    for t, i in enumerate(range(0, len(members), per_task)):
        task_file = tasks_dir / f"task_{t}.tsv"
        with open(task_file, "w") as f:
            for name, src, positions, depth, expect_value, err in members[
                i : i + per_task
            ]:
                # Seven fields, always: the worker splits on tabs, it does not `cut`.
                f.write(
                    f"{name}\t{src}\t{positions}\t{depth}\t{expect_col}"
                    f"\t{expect_value}\t{err}\n"
                )
        manifest_rows.append(
            (
                # Every top-level field is non-empty, so `cut` never loses one.
                str(volume_path(task_file)),
                ",".join(binder_chains),
                ",".join(target_chains),
                if_partners,
                str(repack_radius),
                str(int(ctx.args.nrepeats)),
                str(int(ctx.args.seed)),
                mutate_to,
                minimize,
                "1" if ctx.args.keep_poses else "0",
                column,
                # The --positions template verbatim, echoed as alascan_centres_source.
                positions_arg,
                expect_resname,
            )
        )
    return manifest_rows
