#!/usr/bin/env python3
"""
Submit an array (SLURM or Modal) asking, per design: DO THE DESIGNED HYDROGEN-BOND
NETWORKS STILL EXIST IN THE PREDICTED STRUCTURE?

Flags, scope limits, traps and how to read the columns: the tool's skill,
.claude/skills/hbcheck/SKILL.md.

PREMISE. A design carries one or more NAMED GROUPS of binder positions that were put
there on purpose (an hbdesigner network grafted by hbgraft, a motif, a hand-picked
pair), and a structure that was produced INDEPENDENTLY of that intent -- typically an
AlphaFold3 or Boltz prediction made from sequence alone. The tool reads the predicted
structure at those positions and asks three things per group: are the intended
residues there, do their SIDE CHAINS hydrogen-bond EACH OTHER, and are they buried.
Nothing else.

``action: update`` -- "did this design's network survive its own prediction" is a
property of a design that already exists, so it annotates the table in place and mints
no child. Run it twice with different ``-l/--dir-label`` to score two structure
columns (the designed complex and its prediction) onto one table. CPU only: the
builder forces ``gpus_per_task = 0``.

WHEN THE NUMBERS ARE MEANINGLESS:

  * ``--binder-chain`` names a chain that exists but is not the designed binder. The
    positions then index another molecule and every number is plausible and wrong.
    ``binder_chain_n_res``, the per-group ``resnames`` and ``--expect-seq`` are what
    catch it; ``--expect-binder-len-col`` turns the length check into an error.
  * the positions are not 1-BASED POSITIONS ALONG THE BINDER CHAIN IN FILE ORDER. A
    PDB author-numbering column (an auth_seq_id) is a different namespace, and a
    binder chain that does not start at 1 makes the two disagree --
    ``<group>_pos_eq_resnum`` reports whether they coincide for this file.
  * the structure is not a complex (the tool never looks at the target, but burial is
    computed WITH EVERY CHAIN PRESENT, so a binder-only file reports a residue as more
    exposed than it is in the complex the design is for).

WHAT THIS TOOL IS NOT. It does not ask whether the network it finds is the network
HBDesigner designed: hbdesigner's own scores (``hb_score_hb``, ``saturation``,
``buried_heavy_unsats``) were computed by Rosetta on ITS OWN structure, with
hydrogens, and are not comparable with anything here. It says nothing about the
binder-target interface (epitope, ifacegeom, cms, dockq) or about the target.

THE INPUTS ARE RESOLVED UP THE LINEAGE, exactly as in hisbond: an update tool is
handed a plain ``read_frame(table)`` (no ``join_lineage``), so a column living on a
PARENT table is simply absent from the frame. If this table HAS the column, the row's
own cell is the answer and a blank cell never falls back to an ancestor (which would
measure another design's network); only when the column is ABSENT is the lineage
walked. A design that resolves nothing is SUBMITTED ANYWAY with a sentinel and lands
in the table as ``error: ...`` -- never dropped, because a run that silently submits
fewer designs than the table holds is this workspace's most expensive quiet failure.

``default_input_column`` is the ``"not applicable"`` sentinel (as in hisbond, epitope,
cms): ``alphafold3_path``, ``boltz_path`` and a designed complex are all normal
inputs, so the builder raises unless ``-i/--input-column`` is given.
"""

import math
import re
from argparse import ArgumentParser
from pathlib import Path
from typing import cast

import pandas as pd

from prosapia.core import CommonArgs, ManifestCtx
from prosapia.core.executors import volume_path
from prosapia.core.naming import status_column
from prosapia.utils import expand_chain_spec

# The sentinel default_input_column (see the module docstring).
NO_DEFAULT_COLUMN = "not applicable"

# Written into a design's payload when a position column, an expected-sequence column
# or --expect-binder-len-col was asked for and resolves nowhere for that design. The
# worker turns it into an error row: a check that was asked for and could not be made
# must never be silently skipped. Kept in sync BY HAND with hbcheck_worker.py -- the
# two modules do not import each other (the worker runs inside the tool image, with no
# prosapia installed).
UNRESOLVED = "?"

# A group name becomes part of every one of that group's column names, so it has to be
# a plain identifier: lower case, starting with a letter. Length-capped so a column
# name stays readable.
GROUP_NAME_RE = re.compile(r"^[a-z][a-z0-9_]{0,15}$")

# Whole-design column names the worker always writes (bare; the driver prefixes
# hbcheck_). A group whose name would make one of its own columns collide with one of
# these is refused at submit: a table cannot hold two meanings under one name, and a
# column name cannot be changed once a table exists.
FIXED_COLUMNS = frozenset(
    {
        "binder_chain",
        "binder_chain_n_res",
        "input_column",
        "groups",
        "n_groups",
        "chain_ids_found",
        "structure_has_hydrogens",
        "expect_binder_len",
        "n_positions_checked",
        "all_positions_in_range",
        "all_pos_eq_resnum",
        "excluded_resnames",
        "n_atoms_excluded",
        "n_occluder_atoms",
        "n_occluder_atoms_binder",
        "min_hb_dist",
        "max_hb_dist",
        "max_angle",
        "max_sc_relsasa",
        "n_groups_formed",
        "all_formed",
        # Stamped by the framework itself from every Collected.
        "status",
        "path",
    }
)

# The per-group suffixes, i.e. the second half of every <group>_<suffix> column. Kept
# here as the ONE list the collision check runs against; the worker owns the values.
GROUP_SUFFIXES = (
    "position_cols",
    "positions",
    "n_res",
    "resnames",
    "seq",
    "expect_col",
    "expect_seq",
    "seq_match",
    "resnums",
    "pos_eq_resnum",
    "n_hb_proxy",
    "n_contacts_geom",
    "n_res_pairs_hb_proxy",
    "n_too_close",
    "min_dist",
    "min_dist_pair",
    "hb_proxy",
    "sc_sasa_max",
    "sc_relsasa_mean",
    "sc_relsasa_max",
    "sc_relsasa_binder_only",
    "per_res_sasa",
    "n_res_no_sc",
    "buried",
    "formed",
)


class HbcheckArgs(CommonArgs):
    binder_chain: str
    network: list[str]
    expect_seq: list[str] | None
    expect_binder_len_col: str | None
    min_hb_dist: float
    max_hb_dist: float
    max_angle: float
    max_sc_relsasa: float
    exclude_resnames: str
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


def _resolve(ctx: ManifestCtx[HbcheckArgs], name: str, column: str) -> str | None:
    """The row's value for ``column``, or None when it cannot be resolved.

    If this table HAS ``column``, the row's own cell is the answer -- a blank cell is
    unresolvable (this design's own step failed) and NEVER falls back to an ancestor,
    which would describe a different design under this design's name. Only when the
    column is ABSENT from this table (the usual case here: the network positions were
    written by hbgraft two generations up) is the lineage walked, nearest ancestor
    first. Same rule as hisbond's and usalign's.
    """
    if column in ctx.df.columns:
        if name not in ctx.df.index:
            return None
        return _clean(ctx.df.at[name, column])
    return _clean(ctx.lookup(name, column))


def _as_position(raw: str) -> int | None:
    """A table cell as a 1-based position, or None when it is not a whole number.

    ``'18.0'`` is accepted: an integer column of a prosapia table round-trips as a
    float the moment any row of it is NA, because pandas makes the whole column
    float64. ``'18.5'`` is refused -- that is not a residue position.
    """
    text = raw.strip()
    try:
        return int(text)
    except ValueError:
        pass
    try:
        value = float(text)
    except ValueError:
        return None
    return int(value) if value.is_integer() else None


# The characters that structure a task file: ';' between groups, '|' between a group's
# positions and its expectation, and the tab/newline of the sub-manifest line itself.
FIELD_SEPARATORS = "|;\t\r\n"


def _sanitise(value: str, design: str, column: str, what: str) -> str:
    """A free-text table cell as a task-file field, or ``UNRESOLVED``.

    A cell carrying one of FIELD_SEPARATORS would silently move a field, so it cannot
    travel as it is. IT IS REFUSED, NOT REPAIRED: stripping the character turns one
    legitimate value into a DIFFERENT legitimate value -- 'H|H' would become the valid
    two-residue expectation 'HH' that nobody wrote, and 'MKV|AGH' a plausible length of
    6 made of two concatenated fields -- and those separators are exactly what this
    workspace uses for list-shaped cells. Everywhere else this tool treats "the check
    was asked for and the cell is unusable" as an ERROR ROW, and so does this: the
    design gets UNRESOLVED and the worker raises on it, naming the column.

    Returns the stripped cell otherwise. An empty result is the caller's business --
    both call sites map it to UNRESOLVED, because an empty expectation reads as "not
    asked for" and would skip the only check on the position mapping.
    """
    text = value.strip()
    bad = sorted({c for c in text if c in FIELD_SEPARATORS})
    if bad:
        print(
            f"{design}: {column} holds {value!r}, which contains "
            f"{', '.join(repr(c) for c in bad)} -- the characters that separate fields "
            f"in the task file. The cell is REFUSED rather than rewritten (stripping "
            f"would silently invent a different {what}), and the design will error."
        )
        return UNRESOLVED
    return text


def _parse_network(spec: str) -> tuple[str, list[str]]:
    """``'hh:hbgraft_fix18,hbgraft_fix19'`` -> ``('hh', [col, col])``."""
    if ":" not in spec:
        raise ValueError(
            f"--network {spec!r} is malformed: expected "
            f"'<name>:<column>,<column>[,...]', e.g. "
            f"'hh:hbgraft_fix18,hbgraft_fix19'"
        )
    name, columns_text = spec.split(":", 1)
    name = name.strip()
    columns = [c.strip() for c in columns_text.split(",") if c.strip()]
    if not GROUP_NAME_RE.match(name):
        raise ValueError(
            f"--network name {name!r} is not usable as a column name: it must match "
            f"{GROUP_NAME_RE.pattern} (lower case, starting with a letter, at most 16 "
            f"characters). The name becomes part of every column this group writes, "
            f"and a column name cannot be changed once a table exists."
        )
    if len(columns) < 2:
        raise ValueError(
            f"--network {name!r} lists {len(columns)} column(s); a group needs at "
            f"least two positions. This tool measures hydrogen bonds WITHIN a group, "
            f"and a one-residue group has no pair to bond, so its {name}_n_hb_proxy "
            f"would be 0 and its {name}_formed False by construction -- a gate that "
            f"cannot pass is worse than no gate."
        )
    if len(set(columns)) != len(columns):
        raise ValueError(
            f"--network {name!r} names a column twice: {columns}. Two positions of a "
            f"group cannot be the same residue."
        )
    return name, columns


def _parse_expect(spec: str) -> tuple[str, str]:
    """``'hh:hbgraft_hh_seq'`` -> ``('hh', 'hbgraft_hh_seq')``."""
    if ":" not in spec:
        raise ValueError(
            f"--expect-seq {spec!r} is malformed: expected '<group>:<column>', e.g. "
            f"'hh:hbgraft_hh_seq'"
        )
    name, column = spec.split(":", 1)
    name, column = name.strip(), column.strip()
    if not name or not column:
        raise ValueError(
            f"--expect-seq {spec!r} is malformed: expected '<group>:<column>'"
        )
    return name, column


def add_run_hbcheck_args(parser: ArgumentParser) -> None:
    parser.add_argument(
        "--binder-chain",
        type=str,
        required=True,
        help="The chain the group positions are counted along, exactly one chain ID "
        "(e.g. 'D'). NO DEFAULT: which letter the designed binder gets depends on "
        "the order the chains were handed to the predictor, so a defaulted letter "
        "would measure the wrong molecule with status OK. Positions are 1-BASED "
        "ORDINALS ALONG THIS CHAIN IN FILE ORDER, not author residue numbers. Check "
        "hbcheck_binder_chain_n_res against the binder length you expect, or pass "
        "--expect-binder-len-col to make that an error instead of a column.",
    )
    parser.add_argument(
        "--network",
        type=str,
        action="append",
        required=True,
        metavar="NAME:COL,COL[,...]",
        help="A named group of binder positions to check, as '<name>:<column>,"
        "<column>[,...]' -- REPEATABLE, once per group, e.g. '--network "
        "hh:hbgraft_fix18,hbgraft_fix19 --network hr:hbgraft_fix20,hbgraft_fix21'. "
        "Each column holds ONE INTEGER POSITION per design and is resolved up the "
        "lineage (the positions usually live on an hbgraft table two generations "
        "up). THE ORDER OF THE COLUMNS IS THE ORDER EVERY PER-GROUP CELL IS WRITTEN "
        "IN, and it is the order --expect-seq is compared against: hbgraft writes "
        "fix1..fixN as motif, then the --a-tag network, then the --b-tag one, each in "
        "its own <tag>_positions order, which is also its <tag>_seq order. The name "
        "becomes part of every column of that group (hbcheck_<name>_n_hb_proxy, ...); "
        "it must be lower case, start with a letter, and not collide with a fixed "
        "column name -- a collision is refused at submit. A NA or non-integer cell "
        "for any position is an ERROR ROW for that design, never a skipped position. "
        "At least two columns per group.",
    )
    parser.add_argument(
        "--expect-seq",
        type=str,
        action="append",
        default=None,
        metavar="NAME:COLUMN",
        help="Optional, repeatable: a table column holding the residues a group is "
        "EXPECTED to have, as '<group>:<column>' (e.g. 'hh:hbgraft_hh_seq'). The cell "
        "is a one-letter string in the group's own column order ('HH', 'RH') or a "
        "comma-joined three-letter list ('HIS,HIS'); its length must equal the number "
        "of positions. Resolved up the lineage. Default: NOT CHECKED -- pass it "
        "whenever the column exists. A MISMATCH IS AN ERROR ROW, not a flag: the "
        "predictor folded the sequence it was given, so a residue that is not the one "
        "the design pinned means the POSITION MAPPING is wrong, and every number for "
        "that design would be measured on the wrong residues. The group's resnames "
        "survive on the error row so the mismatch is readable. Naming a group that no "
        "--network declared is refused at submit.",
    )
    parser.add_argument(
        "--expect-binder-len-col",
        type=str,
        default=None,
        help="Optional table column holding the EXPECTED binder length -- an integer "
        "or a plain one-letter sequence (e.g. 'atomium_sequence'), resolved up the "
        "lineage. Default: none, i.e. the check is not made. When given, a binder "
        "chain whose residue count differs is an ERROR for that design: that is the "
        "check that catches a chain letter which EXISTS but is the wrong molecule, "
        "which nothing else here can see.",
    )
    parser.add_argument(
        "--min-hb-dist",
        type=float,
        default=2.4,
        help="MINIMUM side-chain heavy-atom distance (A) for a pair to count as a "
        "hydrogen bond. Default 2.4. A pair closer than this is a steric clash rather "
        "than a bond -- predictors do produce them -- so it counts in NEITHER "
        "<group>_n_hb_proxy nor <group>_n_contacts_geom and is reported separately as "
        "<group>_n_too_close. <group>_min_dist stays the UNCONDITIONAL minimum, so a "
        "clash is still readable there. Echoed as hbcheck_min_hb_dist: two counts are "
        "comparable only at the same cutoffs.",
    )
    parser.add_argument(
        "--max-hb-dist",
        type=float,
        default=3.5,
        help="Maximum donor-acceptor heavy-atom distance (A). Default 3.5, the usual "
        "N/O...N/O bar. Echoed as hbcheck_max_hb_dist.",
    )
    parser.add_argument(
        "--max-angle",
        type=float,
        default=90.0,
        help="Maximum angle (degrees), AT EACH OF THE TWO ATOMS, between the "
        "direction its substituent (hydrogen or lone pair) points and the vector to "
        "the partner atom; both ends must pass. Default 90, i.e. 'the partner is in "
        "the hemisphere the polar atom's free valences point into'. THE STRUCTURES "
        "CARRY NO HYDROGENS (an AF3/Boltz model never does), so no D-H...A angle and "
        "no H...A distance can be computed and NEITHER ATOM IS ASSIGNED AS THE DONOR: "
        "the test is symmetric and deliberately loose, a heavy-atom PROXY for a "
        "hydrogen bond and not a hydrogen bond. The direction at an atom is the "
        "negated sum of the unit vectors to its bonded heavy-atom antecedents (CB for "
        "SER OG; CG and CE1 for HIS ND1), so for a ring nitrogen it is the external "
        "ring bisector. 180 makes it a pure distance test. Echoed as "
        "hbcheck_max_angle.",
    )
    parser.add_argument(
        "--max-sc-relsasa",
        type=float,
        default=0.25,
        help="Burial threshold for the <group>_buried gate: every residue of the "
        "group must have a relative side-chain SASA AT OR BELOW this. Default 0.25. "
        "LOWER IS MORE BURIED. The quantity is <group>_sc_relsasa_max = (side-chain "
        "SASA of that residue with EVERY chain of the file present) / (side-chain "
        "SASA of the same residue, same coordinates, with only its own atoms "
        "present), so it is the fraction of the side chain's own accessible surface "
        "that is still accessible in the complex. THE SCALE IS NOT 0-1 IN PRACTICE: a "
        "side chain on the surface of a folded chain is already occluded by its "
        "neighbours, so a fully solvent-exposed one reads about 0.5-0.7 and only an "
        "isolated residue could reach 1.0. The two anchors measured so far, on a "
        "SYNTHETIC probe: 0.007 for a residue packed inside a shell, 0.63 for one "
        "sticking into solvent. THE DEFAULT IS A CONVENTION, NOT A CALIBRATION -- no "
        "burial bar has been measured against this implementation on real data; read "
        "the distribution of <group>_sc_relsasa_max on the first real leaf before "
        "trusting the gate. The companion column <group>_sc_relsasa_binder_only is "
        "the same ratio with ONLY THE BINDER CHAIN occluding, which is what separates "
        "a network buried in the binder's own fold from one buried by the target; it "
        "is reported, never gated on. "
        "Echoed as hbcheck_max_sc_relsasa, because a gate is only comparable against "
        "another gate at the same threshold.",
    )
    parser.add_argument(
        "--exclude-resnames",
        type=str,
        default="HOH,DOD,WAT",
        help="Comma-joined residue names whose atoms are REMOVED before the burial "
        "calculation, i.e. they do not occlude anything. Default 'HOH,DOD,WAT' "
        "(waters). Add a ligand or a lipid here when it should not count as burial "
        "('HOH,DOD,WAT,HEM'); pass 'none' to keep every atom in the file. Hydrogens "
        "are always dropped, from the burial AND from the contacts, whatever this "
        "says. Echoed as hbcheck_excluded_resnames, and the number of atoms it "
        "removed as hbcheck_n_atoms_excluded, so an ignored ligand is visible rather "
        "than silent. A group residue whose own name is in this list is an error row.",
    )
    parser.add_argument(
        "--designs-per-task",
        type=int,
        default=20,
        help="Designs measured per task (default 20). The work is a fraction of a "
        "second per design, so one task per design would be nearly all container "
        "start-up.",
    )


def build_hbcheck_manifest(ctx: ManifestCtx[HbcheckArgs]) -> list[tuple[str, ...]]:
    ctx.args.gpus_per_task = 0  # CPU-only tool: callers never need -g 0

    binder = expand_chain_spec(ctx.args.binder_chain)
    if len(binder) != 1:
        raise ValueError(
            f"--binder-chain must name exactly one chain (e.g. 'D'), got "
            f"{ctx.args.binder_chain!r} -> {binder}. The positions are counted along "
            f"one chain; two chains have no single residue order."
        )
    binder_chain = binder[0]

    groups: list[tuple[str, list[str]]] = [
        _parse_network(spec) for spec in ctx.args.network
    ]
    names = [name for name, _ in groups]
    if len(set(names)) != len(names):
        raise ValueError(
            f"--network declares the same group name twice: {names}. Each group owns "
            f"its own columns, so two groups cannot share a name."
        )

    # A group's columns must not collide with a fixed column of this tool, nor with
    # another group's. Checked by BUILDING the names rather than by comparing
    # prefixes, so a future suffix cannot slip past the guard.
    seen: dict[str, str] = {}
    for name, _columns in groups:
        for suffix in GROUP_SUFFIXES:
            column = f"{name}_{suffix}"
            if column in FIXED_COLUMNS:
                raise ValueError(
                    f"group name {name!r} would write the column {column!r}, which is "
                    f"one of hbcheck's own fixed columns. Rename the group."
                )
            if column in seen:
                raise ValueError(
                    f"groups {seen[column]!r} and {name!r} would both write the "
                    f"column {column!r}. Rename one of them."
                )
            seen[column] = name

    expect_cols: dict[str, str] = {}
    for spec in ctx.args.expect_seq or []:
        name, column = _parse_expect(spec)
        if name not in names:
            raise ValueError(
                f"--expect-seq names the group {name!r}, which no --network declares "
                f"(declared: {', '.join(names) or 'none'}). An expectation on a group "
                f"that is not measured would be silently ignored."
            )
        if name in expect_cols:
            raise ValueError(f"--expect-seq names the group {name!r} twice.")
        expect_cols[name] = column

    min_hb = float(ctx.args.min_hb_dist)
    max_hb = float(ctx.args.max_hb_dist)
    max_angle = float(ctx.args.max_angle)
    max_relsasa = float(ctx.args.max_sc_relsasa)
    if not math.isfinite(min_hb) or min_hb < 0:
        raise ValueError(f"--min-hb-dist must be a number >= 0, got {min_hb}.")
    if not math.isfinite(max_hb) or max_hb <= 0:
        raise ValueError(f"--max-hb-dist must be a positive number, got {max_hb}.")
    if min_hb >= max_hb:
        raise ValueError(
            f"--min-hb-dist ({min_hb}) must be below --max-hb-dist ({max_hb}); "
            f"otherwise the distance window is empty and no bond can ever qualify."
        )
    if not math.isfinite(max_angle) or not 0 < max_angle <= 180:
        raise ValueError(
            f"--max-angle must be in (0, 180] degrees, got {max_angle}. Use 180 for a "
            f"pure distance test."
        )
    if not math.isfinite(max_relsasa) or not 0 <= max_relsasa <= 1:
        raise ValueError(
            f"--max-sc-relsasa must be a fraction in [0, 1], got {max_relsasa}; it is "
            f"a RELATIVE side-chain SASA, not an area in A^2."
        )
    if ctx.args.designs_per_task < 1:
        raise ValueError("--designs-per-task must be >= 1.")

    excluded = [
        token.strip().upper()
        for token in str(ctx.args.exclude_resnames).split(",")
        if token.strip()
    ]
    if [token.lower() for token in excluded] == ["none"]:
        excluded = []

    column = ctx.args.input_column
    if column == NO_DEFAULT_COLUMN:
        available = ", ".join(str(c) for c in ctx.df.columns if str(c).endswith("_path"))
        raise ValueError(
            f"hbcheck has no default input column: pass -i/--input-column with the "
            f"structure column holding the PREDICTED structure to check. Structure "
            f"columns in table '{ctx.args.table}': {available or '(none)'} -- a PARENT "
            f"table's column is also valid and is resolved up the lineage. Scoring "
            f"the designed structure the networks were grafted onto is a different "
            f"question (it asks whether the graft was written correctly, not whether "
            f"the prediction kept it), so the column is never defaulted."
        )

    expect_len_col = (ctx.args.expect_binder_len_col or "").strip()

    # NOT ctx.ready: filter_ready DROPS rows whose input cell is null/blank, so a
    # design whose structure is missing would vanish from the manifest instead of
    # landing as an error row. The resume skip is the only filter, copied from
    # ManifestCtx.ready so --force behaves the same.
    ready = ctx.df
    status_col = status_column(ctx.out_dir.name)
    if not ctx.args.force and status_col in ready.columns:
        ready = ready[ready[status_col] != "OK"]

    # The default must announce itself: with NEITHER check the tool measures whatever
    # residue sits at the position it was given, and a mapping that is off by a
    # constant produces plausible numbers on wrong residues with status OK.
    if not expect_cols and not expect_len_col:
        missing_groups = ", ".join(names)
        print(
            f"hbcheck: *** POSITION MAPPING UNVERIFIED for all {len(ready)} design(s) "
            f"*** neither --expect-seq (group(s): {missing_groups}) nor "
            f"--expect-binder-len-col was given, so NOTHING checks that the positions "
            f"land on the residues the design pinned or that chain "
            f"{binder_chain} is the binder at all. Every row can come back OK with "
            f"every number measured on the wrong residues. Read "
            f"hbcheck_<group>_resnames and hbcheck_binder_chain_n_res by hand, or "
            f"rerun with both flags (recommended)."
        )
    elif not expect_cols:
        print(
            f"hbcheck: no --expect-seq given, so the residues at the positions are "
            f"reported ({', '.join(names)}) but never checked; only the binder length "
            f"({expect_len_col}) is."
        )
    elif not expect_len_col:
        unchecked = [name for name in names if name not in expect_cols]
        print(
            f"hbcheck: no --expect-binder-len-col given, so a binder chain of the "
            f"wrong length is not refused"
            + (
                f"; and group(s) {', '.join(unchecked)} have no --expect-seq either."
                if unchecked
                else "."
            )
        )

    members: list[tuple[str, str, str, str]] = []
    n_no_structure = 0
    n_unresolved_column = {
        (name, position_col): 0 for name, columns in groups for position_col in columns
    }
    for design in ready.index:
        design = cast(str, design)
        raw = _resolve(ctx, design, column)
        if raw is None:
            n_no_structure += 1
            print(
                f"{design}: could not resolve {column} (blank own cell, or absent "
                f"from this table and every ancestor) -- submitting anyway so the "
                f"task records an error"
            )

        payload_parts: list[str] = []
        for name, columns in groups:
            positions: list[str] = []
            for position_col in columns:
                value = _resolve(ctx, design, position_col)
                parsed = None if value is None else _as_position(value)
                if parsed is None:
                    n_unresolved_column[(name, position_col)] += 1
                    print(
                        f"{design}: {position_col} resolves to "
                        f"{'nothing' if value is None else repr(value)} -- not a "
                        f"position; the design will error"
                    )
                    positions.append(UNRESOLVED)
                else:
                    positions.append(str(parsed))
            expect_value = ""
            if name in expect_cols:
                resolved = _resolve(ctx, design, expect_cols[name])
                if resolved is None:
                    print(
                        f"{design}: --expect-seq column {expect_cols[name]} resolves "
                        f"nowhere; the identity check cannot be made and the design "
                        f"will error"
                    )
                    expect_value = UNRESOLVED
                else:
                    # `or UNRESOLVED` is NOT redundant with _sanitise's refusal: an
                    # EMPTY expectation is what the worker reads as "no --expect-seq
                    # for this group", so an empty cell would silently skip the only
                    # check on the position mapping while <g>_expect_col still claimed
                    # a column had been consulted. Set explicitly at BOTH call sites so
                    # neither depends on the other's behaviour.
                    expect_value = (
                        _sanitise(
                            resolved,
                            design,
                            expect_cols[name],
                            "expected residue string",
                        )
                        or UNRESOLVED
                    )
            payload_parts.append(f"{name}={','.join(positions)}|{expect_value}")

        expect_len_value = "-"
        if expect_len_col:
            resolved_len = _resolve(ctx, design, expect_len_col)
            if resolved_len is None:
                print(
                    f"{design}: --expect-binder-len-col {expect_len_col} resolves "
                    f"nowhere; the binder-length check cannot be made and the design "
                    f"will error"
                )
                expect_len_value = UNRESOLVED
            else:
                # Refused, not repaired, exactly like the --expect-seq cell: it rides
                # in the SAME tab-separated line, and an expected SEQUENCE is a
                # legitimate value here (the worker takes its length), so a stripped
                # separator would hand the worker a shorter sequence and therefore a
                # different expected length. `or UNRESOLVED` for the same reason as
                # above: an empty field here means "not asked for".
                expect_len_value = (
                    _sanitise(
                        resolved_len, design, expect_len_col, "expected binder length"
                    )
                    or UNRESOLVED
                )

        # Structures are passed through AS-IS, CIF included: ensure_pdb writes through
        # gemmi's structure reader, which merges residues repeating a number within a
        # chain and would scramble the file order the positions count along. A path
        # that does not exist is passed raw and the worker records
        # 'error: structure missing: ...'. '-' is the ABSENT marker, so no field of
        # the sub-manifest is ever empty and `cut`-style splitting cannot shift.
        src = "-" if raw is None else str(volume_path(Path(raw)))
        members.append((design, src, expect_len_value, ";".join(payload_parts)))

    total = len(members)
    if n_no_structure:
        print(
            f"hbcheck: {n_no_structure}/{total} design(s) could not resolve {column}. "
            f"Their tasks write 'error: could not resolve ...', but a row whose OWN "
            f"{column} cell is blank is skipped by collect (filter_ready) and keeps "
            f"an EMPTY hbcheck_status -- compare non-empty statuses with the row "
            f"count."
        )
    for (name, position_col), n_bad in n_unresolved_column.items():
        if n_bad:
            print(
                f"hbcheck: group {name!r} column {position_col!r} is unresolvable for "
                f"{n_bad}/{total} design(s); each affected design collects as "
                f"'error: ...' with every science column NA."
            )
    if total and n_no_structure == total:
        raise ValueError(
            f"hbcheck resolved no structure at all for any of the {total} ready "
            f"designs via column {column!r} (searched table '{ctx.args.table}' and "
            f"its ancestors). Check -i/--input-column."
        )
    # PER COLUMN, not per group: one mistyped column name among four is refused here
    # rather than producing a whole leaf of error rows that look like a data problem.
    for name, columns in groups:
        for position_col in columns:
            if total and n_unresolved_column[(name, position_col)] == total:
                raise ValueError(
                    f"hbcheck resolved no position at all from column "
                    f"{position_col!r} (group {name!r}) on any of the {total} ready "
                    f"designs (searched table '{ctx.args.table}' and its ancestors). "
                    f"Check the --network column names -- a column that resolves "
                    f"nowhere for every design is a typo, not a data gap."
                )

    # Only NOW are the stale per-design results deleted -- after every guard that can
    # refuse this submit. Deleting them during the resolve loop would destroy a
    # previous run's collectable output and then raise, leaving the leaf emptier than
    # before a submit that never happened. A design whose task is killed after this
    # point collects as 'missing', never as the previous run's OK.
    for design, _src, _expect_len, _payload in members:
        (ctx.out_dir / f"{design}.tsv").unlink(missing_ok=True)

    tasks_dir = ctx.out_dir / "hbcheck_tasks"
    tasks_dir.mkdir(parents=True, exist_ok=True)
    per_task = ctx.args.designs_per_task
    group_spec = ";".join(f"{name}:{','.join(columns)}" for name, columns in groups)
    expect_spec = (
        ";".join(f"{name}={expect_cols[name]}" for name in names if name in expect_cols)
        or "none"
    )
    manifest_rows: list[tuple[str, ...]] = []
    for t, i in enumerate(range(0, total, per_task)):
        task_file = tasks_dir / f"task_{t}.tsv"
        with open(task_file, "w") as f:
            for design, src, expect_len_value, payload in members[i : i + per_task]:
                f.write(f"{design}\t{src}\t{expect_len_value}\t{payload}\n")
        manifest_rows.append(
            (
                # Every field is non-empty, so none of them can vanish from `cut`;
                # '-'/'none' are the explicit absent markers.
                str(volume_path(task_file)),
                binder_chain,
                str(min_hb),
                str(max_hb),
                str(max_angle),
                str(max_relsasa),
                column,
                group_spec,
                expect_spec,
                ",".join(excluded) or "none",
                expect_len_col or "none",
            )
        )
    return manifest_rows
