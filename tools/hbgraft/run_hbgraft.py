#!/usr/bin/env python3
"""
Submit an array (SLURM or Modal) that STACKS two independently designed hydrogen-bond
networks plus a fixed motif onto one reference backbone, enumerating every (network A,
network B) pair, and writes the grafted complex for each.

Premise, which is the tool's whole contract: *two HBDesigner leaves designed networks
onto the SAME binder, in a frame that may differ from the reference complex's; take one
network from each leaf, re-express both in the reference complex's frame, add a fixed
motif position set, and ask whether the three groups are far enough apart to be designed
together.* The product is a poly-glycine chain carrying motif + network A + network B on
the reference backbone, plus the position list that pins all three groups for the next
sequence-design step.

Its numbers are MEANINGLESS if any of these do not hold, and each is CHECKED rather
than assumed:

  * the two leaves' networks were designed on the SAME binder as the reference complex's
    binder chain. What is ENFORCED is: the same residue count, the same residue numbers
    position for position, poly-glycine outside the network, the network's own residue
    identities at its own positions, and an all-CA superposition onto the reference
    binder chain no worse than ``--max-fit-rmsd`` (required, no default). A file that
    fails any of those is an error row, never a shifted graft. What is NOT enforced is
    sequence identity -- there is no alignment step, so two DIFFERENT designs of the
    same length and numbering are told apart only by that fit RMSD, which is why the
    flag has no default and must be set from what the campaign already knows about how
    far its predictions sit from its backbones;
  * the reference complex's binder chain is numbered 1..L. Positions in the
    mini-language are 1-based INDICES within a chain, and the motif / network position
    lists are only interchangeable with residue numbers when that holds. A chain
    numbered otherwise is an error for that backbone;
  * the ``--backbone-column`` file really is an extract of the reference complex's
    binder chain (``bb_vs_complex_maxdev`` ~ 0.000). This is what pins down WHICH of the
    ``--complex-columns`` candidates is the backbone the networks belong to;
  * the motif position list is a position list for the binder chain and nothing else.

What it does NOT do
-------------------
* It does **not** design or repack anything. Every sidechain it writes is a rigid copy
  from the file it came from: the motif's from the reference complex, each network's
  from its own HBDesigner output, re-anchored onto the reference backbone.
* It does **not** judge the pair. There is no separation threshold and no distance gate:
  every pair that has no POSITION overlap is grafted and measured, and the cut is a
  later ``-f`` filter on ``min_cb_*``. A silent default where a threshold belongs is
  exactly the failure this tool refuses.
* It does **not** check that the two networks are chemically compatible, that either is
  still satisfied on the reference backbone, or that the grafted sidechains do not
  clash with a sequence that has not been designed yet. ``min_heavy_*`` is a rigid
  distance between the sidechains AS PLACED, not an energy. pyrosetta/atomium come
  after this, not before.
* It does **not** rescue a network designed on a different backbone, and it does not
  compare SEQUENCES at all. What it enforces is the residue numbering (position for
  position) and ``--max-fit-rmsd`` on the all-CA superposition; sequence identity is
  never checked, so two different designs of the same length and numbering are told
  apart by that fit RMSD and by nothing else.

``action: create`` -- a pair is a NEW entity (one backbone + two networks + a motif),
not a property of either network's row, and its own downstream columns would collide
with the parent's. One child row per pair, named ``<backbone>_g<hash8>`` (the hash is
over the two source rows and leaves, so it is stable under a rerun); ``parent_name`` is
the A-side network's row, so the lineage edge is real, and the B-side row is carried in
a column (``<b_tag>_row``). A backbone that cannot be processed at all contributes a
single ``<backbone>_g0`` FAILURE RECORD with an ``error:`` status -- the ``_hb0``
convention from hbdesigner. It is not a design.

``default_input_column`` is the ``"not applicable"`` sentinel, and unlike every other
tool here ``-i`` is REFUSED: the column is derived from ``--a-leaf`` (``<a-leaf>_path``)
and written into the out_dir sidecar, because it is not what the run iterates (the run
iterates the whole table -- a row may hold only a B-side network) but what COLLECT keys
off. Letting a caller set it would silently drop child rows at collect time.

Usage:
    sapia run hbgraft outputs/20261009_130629_5M2J_vhh_redmotif_lowtemp_scaleup \\
        --table table2_red17 \\
        --a-leaf hbdesigner_hh_prod --a-tag hh \\
        --b-leaf hbdesigner_hr_prod --b-tag hr \\
        --backbone-column chainsel_design_binder_path \\
        --complex-columns rfdiffusion3_scaleup0_path rfdiffusion3_scaleup1_path ... \\
        --motif-positions-column atomium_fixed_positions \\
        --motif-chain-column motifrmsd_motif_full_fixed_positions_chain \\
        --binder-chain D
"""

import json
import re
from argparse import ArgumentParser
from pathlib import Path
from typing import Any, cast

import pandas as pd

from prosapia.core import CommonArgs, ManifestCtx
from prosapia.core.executors import volume_path
from prosapia.utils import parse_positions

# The sentinel default_input_column: hbgraft DERIVES its collect key from --a-leaf, so
# -i is refused outright rather than silently honoured (see the module docstring).
NO_DEFAULT_COLUMN = "not applicable"
# The manifest's field count, duplicated in hbgraft.sh's guard. Keep the two in step.
MANIFEST_FIELDS = 4
# Tags that are already fixed parts of a column name ('min_cb_<a>_motif',
# 'min_cb_all', 'min_cb_*' / 'min_heavy_*'), so a tag equal to one of them would
# produce two different columns with one name.
RESERVED_TAGS = frozenset({"motif", "all", "cb", "heavy"})
# The tool's own directory inside out_dir, next to the per-backbone results.
SPECS_DIRNAME = "hbgraft_specs"
# A backbone name becomes a directory, a file name and a row-name prefix, so it is
# validated before any of those are built from it (see _check_backbone_name).
NAME_RE = re.compile(r"^[A-Za-z0-9][A-Za-z0-9._-]*$")
# '.' and '..' are already refused by the pattern (they do not start with a letter or
# digit), and are listed anyway so the refusal does not rest on that detail; the specs
# dir is listed because it is a legal name that would collide with the tool's own.
RESERVED_NAMES = frozenset({".", "..", SPECS_DIRNAME})


class HbgraftArgs(CommonArgs):
    a_leaf: str
    b_leaf: str
    a_tag: str
    b_tag: str
    backbone_column: str
    backbone_chain: str
    complex_columns: list[str]
    motif_positions_column: str
    motif_chain_column: str
    binder_chain: str
    network_chain: str
    backbone_name_column: str
    max_fit_rmsd: float
    max_backbone_dev: float
    max_copy_dev: float


def add_run_hbgraft_args(parser: ArgumentParser) -> None:
    parser.add_argument(
        "--a-leaf",
        type=str,
        required=True,
        help="Tool leaf of the FIRST network source, e.g. 'hbdesigner_hh_prod'. Every "
        "row of --table whose '<leaf>_status' is exactly 'OK' contributes one network "
        "to group A. A network is a (row, leaf) pair, not a row: one row can hold an "
        "OK network under several leaves at once. The A-side row becomes each child "
        "row's parent_name, so this is also the lineage edge -- and the column "
        "'<a-leaf>_path' becomes the collect key (see the module docstring).",
    )
    parser.add_argument(
        "--b-leaf",
        type=str,
        required=True,
        help="Tool leaf of the SECOND network source, e.g. 'hbdesigner_hr_prod'. Same "
        "rule. Must differ from --a-leaf: pairing a leaf with itself would stack a "
        "network on itself.",
    )
    parser.add_argument(
        "--a-tag",
        type=str,
        default="a",
        help="Short name for group A in the COLUMN NAMES this tool writes (default "
        "'a', giving a_row, a_fit_rmsd, min_cb_a_b, min_cb_a_motif, ...). Pass the "
        "chemistry, not the leaf path -- '--a-tag hh' for a His/His leaf -- so the "
        "columns say what they hold. LOWERCASE LETTERS AND DIGITS ONLY (no underscore: "
        "it is the column-name separator, so 'min_cb_a_b_motif' would be ambiguous), "
        "not one of the reserved words 'motif'/'all'/'cb'/'heavy', and it "
        "must differ from --b-tag. CHANGING IT RENAMES COLUMNS: a filter written "
        "against one run's tags will KeyError on another's, which is the intended "
        "loud failure.",
    )
    parser.add_argument(
        "--b-tag",
        type=str,
        default="b",
        help="Short name for group B in the column names (default 'b'). See --a-tag.",
    )
    parser.add_argument(
        "--backbone-column",
        type=str,
        required=True,
        help="Column holding the BINDER ALONE, extracted from the reference complex "
        "(e.g. 'chainsel_design_binder_path'), resolved up the lineage. Two jobs: it "
        "groups the table's rows into backbones (rows sharing this path are one "
        "backbone), and it is the evidence that --complex-columns picked the right "
        "reference complex -- the worker superposes nothing, it compares the two chains "
        "atom for atom and records bb_vs_complex_maxdev. Its FILE STEM is also the "
        "backbone's name unless --backbone-name-column says otherwise.",
    )
    parser.add_argument(
        "--backbone-chain",
        type=str,
        default="A",
        help="Chain ID of the binder inside the --backbone-column file (default 'A'). "
        "An extracted binder is usually renamed, so this is NOT --binder-chain.",
    )
    parser.add_argument(
        "--complex-columns",
        type=str,
        nargs="+",
        required=True,
        help="Candidate columns for the REFERENCE COMPLEX (the full multi-chain "
        "structure the graft is written into), resolved up the lineage. EXACTLY ONE "
        "must be non-null per backbone: zero or two is an error naming the backbone, "
        "never a guess. Several columns exist because a sharded generator writes each "
        "shard into its own column (rfdiffusion3_scaleup0_path .. _scaleup9_path), and "
        "which one holds a given design is not knowable from the flag. The column that "
        "won is recorded as 'complex_column'.",
    )
    parser.add_argument(
        "--motif-positions-column",
        type=str,
        required=True,
        help="Column holding the MOTIF position list for the binder chain, in the "
        "prosapia position mini-language ('22,24:27,29,...', 1-based within the chain, "
        "'/' never expected here), resolved up the lineage. These positions keep their "
        "reference-complex residue names and all their atoms in the graft, and they are "
        "the first block of fixed_positions. A null value is an error for that "
        "backbone, never an empty motif.",
    )
    parser.add_argument(
        "--motif-chain-column",
        type=str,
        required=True,
        help="Column naming the chain the motif positions refer to, resolved up the "
        "lineage. REQUIRED: its value must equal --binder-chain, and that is the only "
        "available guard against a motif list written for a different chain, which "
        "would otherwise graft plausible-looking residues at the wrong positions. "
        "There is no 'off' -- a motif list whose chain nobody recorded is not a motif "
        "list this tool can use.",
    )
    parser.add_argument(
        "--binder-chain",
        type=str,
        default="D",
        help="Chain ID of the binder in the REFERENCE COMPLEX (default 'D'). It must be "
        "numbered 1..L, which is checked: positions in the mini-language are 1-based "
        "indices within the chain, and only on 1..L numbering are they interchangeable "
        "with residue numbers. Every other chain of the complex is copied through "
        "unchanged.",
    )
    parser.add_argument(
        "--network-chain",
        type=str,
        default="",
        help="Chain ID of the binder inside each HBDesigner network file (default: "
        "empty = same as --binder-chain). HBDesigner keeps its input's chain IDs, so "
        "this differs from --binder-chain only if a graft-back or a chain selection "
        "renamed it.",
    )
    parser.add_argument(
        "--backbone-name-column",
        type=str,
        default="",
        help="Optional column holding the backbone's NAME, resolved up the lineage "
        "(default: unset -- the name is the stem of --backbone-column's file, which is "
        "how every per-design tool here names its output). The child rows are called "
        "'<that name>_g<hash8>', so a stem that is not the ancestor design's name makes the "
        "row names misleading without making them wrong. Two backbones resolving to one "
        "name is a submit-time error.",
    )
    parser.add_argument(
        "--max-fit-rmsd",
        type=float,
        required=True,
        help="Largest all-CA RMSD in A, after superposition, between a NETWORK FILE "
        "and the reference binder chain. REQUIRED and deliberately without a default: "
        "it is the only thing standing between a network and the wrong backbone of the "
        "same length and numbering, and the right value is a property of the campaign "
        "(how far its predictions sit from its design backbones -- e.g. 3.0 when the "
        "networks were designed on predictions that already passed a 2 A binder-fold "
        "gate), not of the tool. A network above it becomes an error row with its "
        "fit_rmsd still recorded, so the distribution stays readable.",
    )
    parser.add_argument(
        "--max-backbone-dev",
        type=float,
        default=0.01,
        help="Largest CA deviation in A tolerated between the --backbone-column binder "
        "and the reference complex's binder chain (default 0.01, i.e. 'the same "
        "coordinates'). They are meant to be an exact extract of one another; above "
        "this the complex column is the wrong structure and the backbone is an error "
        "row. Do NOT raise it to make a mismatch pass.",
    )
    parser.add_argument(
        "--max-copy-dev",
        type=float,
        default=0.001,
        help="Largest coordinate deviation in A tolerated when the written graft is "
        "RE-READ and compared back to its sources (default 0.001). Exactly 0.000 for a "
        "PDB reference complex; a mmCIF one carries more decimals than the PDB writer "
        "keeps, so its round-trip residual is up to 5e-4. A failure here means the file "
        "on disk is not what was measured, and the row becomes an error with no path.",
    )


def _tag(value: str, flag: str) -> str:
    """A column-name fragment: lowercase, no separators, nothing that would make
    'min_cb_<a>_<b>' ambiguous to a reader."""
    tag = value.strip()
    if not tag or not all(ch.islower() or ch.isdigit() for ch in tag):
        raise ValueError(
            f"{flag} must be a short lowercase tag of letters and digits (got "
            f"{value!r}); it is pasted straight into column names such as "
            f"'min_cb_<a>_<b>', and '_' is the separator those names are read by."
        )
    if tag in RESERVED_TAGS:
        raise ValueError(
            f"{flag} cannot be {tag!r}: it is already a fixed part of this tool's "
            f"column names ({', '.join(sorted(RESERVED_TAGS))}), so the tagged and the "
            f"fixed columns would collide -- 'min_cb_<a>_motif' with --a-tag motif is "
            f"'min_cb_motif_motif', and 'min_cb_all' with --b-tag all is unreadable."
        )
    return tag


def _cell(df: pd.DataFrame, row: str, column: str) -> str | None:
    """A row's own cell as text, or None when the column is absent / null / blank."""
    if column not in df.columns:
        return None
    value = df.at[row, column]
    if isinstance(value, pd.Series):
        value = value.iloc[0]
    if value is None or pd.isna(value):
        return None
    text = str(value).strip()
    return text or None


def _looked_up(ctx: ManifestCtx[HbgraftArgs], row: str, column: str) -> str | None:
    """A value resolved up the lineage as text, or None when absent / null / blank."""
    value = ctx.lookup(row, column)
    if value is None or pd.isna(value):
        return None
    text = str(value).strip()
    return text or None


def _int_cell(df: pd.DataFrame, row: str, column: str, what: str) -> int:
    """A row's own integer cell. A missing key raises; it never defaults."""
    text = _cell(df, row, column)
    if text is None:
        raise ValueError(
            f"row {row!r}: {what} column {column!r} is missing or empty. hbgraft "
            f"refuses to guess it -- an OK network must carry it."
        )
    return int(float(text))


def _network_positions(
    df: pd.DataFrame, row: str, leaf: str, lookup, n_res: int
) -> list[int]:
    """The network's positions, in the order its ``network_seq`` is written.

    Parsed from ``<leaf>_fixed_positions`` with the shared position grammar (so the
    chain-group and range syntax is the same language the rest of prosapia speaks) and
    CROSS-CHECKED against the ``<leaf>_fix<i>`` integer columns when they exist: those
    two are written by the same collector and disagreeing means the table was built by
    two different versions of it.
    """
    spec = _cell(df, row, f"{leaf}_fixed_positions")
    if spec is None:
        raise ValueError(
            f"row {row!r}: {leaf}_fixed_positions is empty on a network whose "
            f"{leaf}_status is OK. Refusing to submit."
        )
    groups = parse_positions(spec, lookup, row)
    if len(groups) != 1:
        raise ValueError(
            f"row {row!r}: {leaf}_fixed_positions {spec!r} names {len(groups)} chains. "
            f"hbgraft grafts onto ONE binder chain, so a network spanning several "
            f"chains (an interface network) is out of its premise."
        )
    positions = groups[0]
    if not positions:
        raise ValueError(f"row {row!r}: {leaf}_fixed_positions {spec!r} is empty.")
    if len(set(positions)) != len(positions):
        raise ValueError(
            f"row {row!r}: {leaf}_fixed_positions {spec!r} repeats a position. The "
            f"position mini-language does not de-duplicate, and a repeated position "
            f"would make n_fixed and the fix<i> hand-off wrong."
        )
    fix = [
        _cell(df, row, f"{leaf}_fix{i}") for i in range(1, len(positions) + 1)
    ]
    if all(value is not None for value in fix):
        as_int = [int(float(cast(str, value))) for value in fix]
        if as_int != positions:
            raise ValueError(
                f"row {row!r}: {leaf}_fixed_positions {spec!r} parses to {positions} "
                f"but {leaf}_fix1..fix{len(positions)} say {as_int}. The two disagree, "
                f"so the mapping from position to residue identity is not trustworthy."
            )
    if n_res and any(p < 1 or p > n_res for p in positions):
        raise ValueError(
            f"row {row!r}: {leaf}_fixed_positions {spec!r} has a position outside "
            f"1..{n_res} ({leaf}_n_res_total)."
        )
    return positions


def _collect_network(
    ctx: ManifestCtx[HbgraftArgs], df: pd.DataFrame, row: str, leaf: str
) -> dict[str, Any]:
    """One OK network as the worker's JSON record, with every submit-time check done.

    Everything checkable from the TABLE is checked here, before a single task is
    queued: the structure-level checks (does this file really match the reference
    backbone) belong to the worker, which has both files open.
    """
    path = _cell(df, row, f"{leaf}_path")
    if path is None:
        raise ValueError(
            f"row {row!r}: {leaf}_status is OK but {leaf}_path is empty. Refusing to "
            f"submit."
        )
    src = Path(path)
    if not src.exists():
        raise ValueError(
            f"row {row!r}: {leaf}_path {src} does not exist. Every OK network must be "
            f"readable at submit time -- refusing to submit a run that would silently "
            f"enumerate fewer pairs than the table implies. Use -f to drop the row if "
            f"the file is genuinely gone."
        )
    shift = _int_cell(df, row, f"{leaf}_resnum_shift_max", "the residue-shift trust")
    if shift != 0:
        raise ValueError(
            f"row {row!r}: {leaf}_resnum_shift_max is {shift}, not 0. The network's "
            f"positions and its file's residue numbers disagree, so grafting it onto "
            f"another backbone by position would place the sidechains somewhere else "
            f"entirely. Refusing to submit."
        )
    n_res_total = _int_cell(df, row, f"{leaf}_n_res_total", "the residue count")
    positions = _network_positions(df, row, leaf, ctx.lookup, n_res_total)
    seq = _cell(df, row, f"{leaf}_network_seq")
    if seq is None:
        raise ValueError(f"row {row!r}: {leaf}_network_seq is empty on an OK network.")
    if len(seq) != len(positions):
        raise ValueError(
            f"row {row!r}: {leaf}_network_seq {seq!r} has {len(seq)} residues but "
            f"{leaf}_fixed_positions has {len(positions)} positions."
        )
    n_network_res = _int_cell(df, row, f"{leaf}_n_network_res", "the network size")
    if n_network_res != len(positions):
        raise ValueError(
            f"row {row!r}: {leaf}_n_network_res is {n_network_res} but "
            f"{leaf}_fixed_positions holds {len(positions)} positions."
        )
    rank = _cell(df, row, f"{leaf}_rank")
    return {
        "row": row,
        "leaf": leaf,
        "path": str(volume_path(src)),
        "positions": positions,
        "seq": seq.upper(),
        "network": _cell(df, row, f"{leaf}_network") or "",
        "rank": int(float(rank)) if rank is not None else None,
        "n_res_total": n_res_total,
    }


def _backbone_key(ctx: ManifestCtx[HbgraftArgs], row: str) -> dict[str, Any]:
    """Everything about a row that must be IDENTICAL for two rows to be one backbone.

    Resolved up the lineage, because all of it lives in the root table. Two rows that
    share a binder file but disagree on any of this did not come from the same
    ancestor, and silently merging them would graft onto the wrong complex.

    The motif enters the key as its RESOLVED position tuple, not as its spec string:
    the spec can carry ``{expr}`` islands that resolve differently per row, and the
    backbone is only grafted once, from the first row's resolution. Keying on the
    resolved positions is what makes that single resolution a checked fact rather than
    an assumption.
    """
    args = ctx.args
    backbone_path = _looked_up(ctx, row, args.backbone_column)
    if backbone_path is None:
        raise ValueError(
            f"row {row!r}: --backbone-column {args.backbone_column!r} is null "
            f"everywhere up the lineage. hbgraft cannot tell which backbone this "
            f"network belongs to."
        )
    found = {
        column: value
        for column in args.complex_columns
        if (value := _looked_up(ctx, row, column)) is not None
    }
    if len(found) != 1:
        raise ValueError(
            f"row {row!r}: exactly one of --complex-columns must be non-null, but "
            f"{len(found)} are: {sorted(found) or 'none'}. The reference complex is "
            f"not guessable -- fix the column list, or the table."
        )
    complex_column, complex_path = next(iter(found.items()))
    motif = _looked_up(ctx, row, args.motif_positions_column)
    if motif is None:
        raise ValueError(
            f"row {row!r}: --motif-positions-column "
            f"{args.motif_positions_column!r} is null everywhere up the lineage. An "
            f"empty motif is never assumed."
        )
    chain = _looked_up(ctx, row, args.motif_chain_column)
    if chain is None:
        raise ValueError(
            f"row {row!r}: --motif-chain-column {args.motif_chain_column!r} is "
            f"null everywhere up the lineage. hbgraft will not graft a motif whose "
            f"chain nobody recorded."
        )
    if chain != args.binder_chain:
        raise ValueError(
            f"row {row!r}: the motif positions are declared for chain {chain!r} "
            f"but --binder-chain is {args.binder_chain!r}. Grafting them onto a "
            f"different chain would pin plausible-looking residues at the wrong "
            f"places."
        )
    return {
        "backbone_path": backbone_path,
        "complex_column": complex_column,
        "complex_path": complex_path,
        "motif_chain": chain,
        "motif_spec": motif,
        # Resolved here, per row, so that two rows whose spec resolves differently
        # cannot be merged into one backbone and grafted from one of the two.
        "motif_positions": tuple(_motif_positions(ctx, row, motif)),
    }


def _check_backbone_name(name: str, backbone_path: str, name_column: str) -> None:
    """Refuse a backbone name that is not safe to use as a path component.

    The name reaches the filesystem three times -- ``hbgraft_specs/<name>.json``,
    ``<out_dir>/<name>.tsv`` and the per-backbone graft directory ``<out_dir>/<name>``,
    which the task script DELETES before each run -- and it also prefixes every child
    row name. It comes from a table column or from a file stem, i.e. from data, so it
    is validated here rather than trusted: one letter or digit followed by letters,
    digits, dot, dash or underscore, and never a path element with a meaning of its
    own. A separator or '..' would make the task script's cleanup remove a directory
    that is not this backbone's.
    """
    source = (
        f"--backbone-name-column {name_column!r}"
        if name_column
        else f"the file stem of {backbone_path}"
    )
    if not NAME_RE.match(name):
        raise ValueError(
            f"backbone name {name!r} (from {source}) is not usable: a name must start "
            f"with a letter or digit and hold only letters, digits, '.', '-' and '_'. "
            f"It becomes a directory name, a file name and the prefix of every child "
            f"row, so a '/' or a space in it would write outside the output dir."
        )
    if name in RESERVED_NAMES:
        raise ValueError(
            f"backbone name {name!r} (from {source}) is reserved: hbgraft itself uses "
            f"it inside the output dir ({', '.join(sorted(RESERVED_NAMES))}), so this "
            f"backbone's files would collide with the tool's own."
        )


def _motif_positions(ctx: ManifestCtx[HbgraftArgs], row: str, spec: str) -> list[int]:
    """The motif position list for the binder chain, 1-based, in the order given."""
    groups = parse_positions(spec, ctx.lookup, row)
    if len(groups) != 1:
        raise ValueError(
            f"row {row!r}: the motif spec {spec!r} names {len(groups)} chains. hbgraft "
            f"grafts onto one binder chain; a multi-chain motif is out of its premise."
        )
    positions = groups[0]
    if not positions:
        raise ValueError(f"row {row!r}: the motif spec {spec!r} is empty.")
    if len(set(positions)) != len(positions):
        raise ValueError(
            f"row {row!r}: the motif spec {spec!r} repeats a position; n_fixed and the "
            f"fix<i> hand-off would be wrong."
        )
    return positions


def build_hbgraft_manifest(ctx: ManifestCtx[HbgraftArgs]) -> list[tuple[str, ...]]:
    args = ctx.args
    ctx.args.gpus_per_task = 0  # CPU-only tool

    if args.input_column != NO_DEFAULT_COLUMN:
        raise ValueError(
            f"hbgraft does not take -i/--input-column (got "
            f"{args.input_column!r}). It iterates the WHOLE table -- a row may hold "
            f"only a B-side network -- and derives the collect key from --a-leaf. "
            f"Setting it by hand would silently drop child rows at collect time."
        )
    a_leaf, b_leaf = args.a_leaf.strip(), args.b_leaf.strip()
    if not a_leaf or not b_leaf:
        raise ValueError("--a-leaf and --b-leaf must each name a tool leaf.")
    if a_leaf == b_leaf:
        raise ValueError(
            f"--a-leaf and --b-leaf are both {a_leaf!r}: hbgraft stacks a network from "
            f"one leaf on a network from ANOTHER. Pairing a leaf with itself would "
            f"pair every network with itself and with its own siblings."
        )
    a_tag, b_tag = _tag(args.a_tag, "--a-tag"), _tag(args.b_tag, "--b-tag")
    if a_tag == b_tag:
        raise ValueError(f"--a-tag and --b-tag are both {a_tag!r}; they name columns.")
    if args.max_backbone_dev <= 0 or args.max_copy_dev <= 0:
        raise ValueError("--max-backbone-dev and --max-copy-dev must be > 0.")
    if args.max_fit_rmsd <= 0:
        raise ValueError(
            f"--max-fit-rmsd must be > 0 (got {args.max_fit_rmsd}). It is the gate on "
            f"how far a network file may sit from the reference binder chain after "
            f"superposition; 0 would refuse every real network."
        )
    binder_chain = args.binder_chain.strip()
    backbone_chain = args.backbone_chain.strip()
    if not binder_chain or not backbone_chain:
        raise ValueError("--binder-chain and --backbone-chain must each name a chain.")
    network_chain = args.network_chain.strip() or binder_chain

    df = ctx.df
    if df.empty:
        raise ValueError(
            "hbgraft needs a --table holding the networks; the source frame is empty."
        )
    missing = [
        f"{leaf}_status" for leaf in (a_leaf, b_leaf) if f"{leaf}_status" not in df.columns
    ]
    if missing:
        leaves = sorted(
            str(c)[: -len("_status")] for c in df.columns if str(c).endswith("_status")
        )
        raise ValueError(
            f"table {args.table!r} has no {', '.join(missing)}. Leaves present: "
            f"{', '.join(leaves) or '(none)'}."
        )

    # The collect key: the A-side path column, forced and recorded in the sidecar. The
    # RUN does not iterate it (see above); COLLECT keys off it, so every row that will
    # be a parent_name must carry it. That is checked per network below.
    ctx.args.input_column = f"{a_leaf}_path"
    ctx.write_meta(input_column=f"{a_leaf}_path", hbgraft_tags=[a_tag, b_tag])

    # Group the table's networks by backbone. A network is a (row, leaf) pair, so one
    # row can contribute to both groups at once.
    groups: dict[str, dict[str, Any]] = {}
    n_rows_with_network = 0
    for raw_name in df.index:
        row = cast(str, raw_name)
        a_ok = _cell(df, row, f"{a_leaf}_status") == "OK"
        b_ok = _cell(df, row, f"{b_leaf}_status") == "OK"
        if not a_ok and not b_ok:
            continue
        n_rows_with_network += 1
        key = _backbone_key(ctx, row)
        group = groups.setdefault(
            key["backbone_path"], {"key": key, "rows": [], "a": [], "b": []}
        )
        if group["key"] != key:
            differ = sorted(k for k in key if group["key"].get(k) != key[k])
            raise ValueError(
                f"rows {group['rows'][0]!r} and {row!r} share the backbone file "
                f"{key['backbone_path']} but resolve to a different {', '.join(differ)} "
                f"up the lineage. They are not the same backbone; hbgraft refuses to "
                f"merge them."
            )
        group["rows"].append(row)
        if a_ok:
            group["a"].append(_collect_network(ctx, df, row, a_leaf))
        if b_ok:
            group["b"].append(_collect_network(ctx, df, row, b_leaf))

    # Pair order: by (rank, row) on each side. It fixes the ORDER rows are written and
    # reported in, nothing more -- a row's NAME is a hash of its two source rows (see
    # hbgraft_worker.pair_name), so adding or removing a network never renames an
    # existing pair.
    def order(network: dict[str, Any]) -> tuple[int, str]:
        rank = network["rank"]
        return (rank if rank is not None else 0, network["row"])

    specs_dir = ctx.out_dir / SPECS_DIRNAME
    specs_dir.mkdir(parents=True, exist_ok=True)

    names: dict[str, str] = {}
    manifest_rows: list[tuple[str, ...]] = []
    n_with_a = n_with_b = n_pairs = 0
    for backbone_path, group in sorted(groups.items()):
        a_networks = sorted(group["a"], key=order)
        b_networks = sorted(group["b"], key=order)
        n_with_a += bool(a_networks)
        n_with_b += bool(b_networks)
        if not a_networks or not b_networks:
            continue
        key = group["key"]
        src = Path(backbone_path)
        name_column = args.backbone_name_column
        if name_column:
            name = _looked_up(ctx, group["rows"][0], name_column)
            if name is None:
                raise ValueError(
                    f"row {group['rows'][0]!r}: --backbone-name-column "
                    f"{name_column!r} is null everywhere up the lineage."
                )
        else:
            name = src.stem
        _check_backbone_name(name, backbone_path, name_column)
        if name in names:
            raise ValueError(
                f"two backbones resolve to the name {name!r} ({names[name]} and "
                f"{backbone_path}). Child rows are '<name>_g<hash8>', so they would "
                f"collide; pass --backbone-name-column with a column that is unique."
            )
        names[name] = backbone_path
        spec = {
            "backbone": name,
            "backbone_path": str(volume_path(src)),
            "backbone_chain": backbone_chain,
            "complex_column": key["complex_column"],
            "complex_path": str(volume_path(Path(key["complex_path"]))),
            "binder_chain": binder_chain,
            "network_chain": network_chain,
            "motif_spec": key["motif_spec"],
            # Resolved at submit time with the shared grammar (so a bad spec fails for
            # the design it belongs to, not inside a task) and part of the backbone
            # key, so every row of this backbone resolved it to exactly this list.
            "motif_positions": list(key["motif_positions"]),
            "a_tag": a_tag,
            "b_tag": b_tag,
            "a_leaf": a_leaf,
            "b_leaf": b_leaf,
            "a_networks": a_networks,
            "b_networks": b_networks,
            "max_fit_rmsd": args.max_fit_rmsd,
            "max_backbone_dev": args.max_backbone_dev,
            "max_copy_dev": args.max_copy_dev,
        }
        spec_path = specs_dir / f"{name}.json"
        spec_path.write_text(json.dumps(spec, indent=2))
        n_pairs += len(a_networks) * len(b_networks)
        fields = (
            name,
            str(volume_path(spec_path)),
            # The parent row a <backbone>_g0 failure record hangs off: the first
            # A-side network's row, which is exactly the parent every real pair row of
            # this backbone would have had. Never empty.
            a_networks[0]["row"],
            str(len(a_networks) * len(b_networks)),
        )
        if len(fields) != MANIFEST_FIELDS:
            raise AssertionError(
                f"manifest row has {len(fields)} fields, hbgraft.sh expects "
                f"{MANIFEST_FIELDS}"
            )
        manifest_rows.append(fields)

    print(
        f"hbgraft: {len(df)} table row(s), {n_rows_with_network} holding an OK network; "
        f"{len(groups)} backbone(s) seen, {n_with_a} with a {a_leaf} network, "
        f"{n_with_b} with a {b_leaf} network, {len(manifest_rows)} with BOTH "
        f"(one task each), {n_pairs} pair(s) in all."
    )
    if len(groups) != len(manifest_rows):
        print(
            f"hbgraft: {len(groups) - len(manifest_rows)} backbone(s) lack one of the "
            f"two network kinds and produce NO row at all -- absent is not 'no pair "
            f"works'."
        )
    return manifest_rows

