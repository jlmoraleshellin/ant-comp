#!/usr/bin/env python3
"""
Submit an array (SLURM or Modal) measuring, per design, NAMED ATOM GROUPS of one predicted
structure against one reference structure of the same design.

Per atom group (``--group``): atom count, mean B-factor, and the RMSD of its atoms against the
same atoms of the reference after superposing the two structures on CA atoms (``--fit-chains``),
without refitting on the group. Per contact group (``--contact-group``, also a ``--group``):
the closest heavy-atom approach to ``--binder-chain`` and counts of binder atoms near it.

PREMISE. Both files hold the same design, chains carry the same letters, and residues are
numbered the same way for every position the tool reads. Pairing is by chain letter and residue
number, and the residue NAMES must agree at every fitted and grouped position: a numbering shift
is an error row, never a plausible RMSD. Equivalent atoms (ASP OD1/OD2, GLU OE1/OE2, ARG NH1/NH2,
VAL CG1/CG2, LEU CD1/CD2, PHE/TYR ring flips) are labelled arbitrarily by predictors, so per residue
the better of the two assignments is used and counted in <g>_n_swapped. Every refusal gives status 'error: ...' and NA in every
number (NA is never 0).

THE NUMBERS ARE MEANINGLESS when the reference is not the same design's model (a different
backbone gives a clean fit and an RMSD about nothing), when the superposition chains move relative
to the group (a flexible peptide is judged in the frame of the fit chains only), and for mean B
when the input is not a predictor output that stores confidence in B (mean B of an RFD4 file is
whatever constant the generator wrote).

BLIND TO: energies and hydrogen-bond geometry (the polar and basic counts are distance proxies
with no angles, no protonation state, no hydrogens), buried area (cms, pyrosetta), residue-level
contact (epitope), and whole-pose correctness (dockq, usalign).

Structure columns resolve row first, then up the lineage; ``{expr}`` is not supported in any flag.
Residue numbers are those gemmi reads (auth numbering for mmCIF), chains one letter or digit.

Usage:
    sapia run atomprobe outputs/run -t table1 -i alphafold3_fold1_path --ref-col rfd4proteina_path \\
        --fit-chains A:1-180,B \\
        --group asp6sc:C:6:CB,CG,OD1,OD2 --group asp6co:C:6:OD1,OD2 \\
        --group mid:C:4-8:backbone --group pep:C:1-10:backbone \\
        --contact-group asp6co --binder-chain D -l fold1
"""

import math
from argparse import ArgumentParser
from pathlib import Path
from typing import cast

import pandas as pd
from prosapia.core import CommonArgs, ManifestCtx
from prosapia.core.base_run import read_run_meta
from prosapia.core.executors import volume_path
from prosapia.core.naming import status_column
from prosapia.utils import ensure_pdb

from . import atomprobe_spec as spec

NO_DEFAULT_COLUMN = "not applicable"
TASKS_DIRNAME = "atomprobe_tasks"
SIGNATURE_KEY = "atomprobe_signature"
GROUPS_KEY = "atomprobe_group_names"
CONTACT_KEY = "atomprobe_contact_names"


class AtomprobeArgs(CommonArgs):
    ref_col: str
    fit_chains: str
    group: list[str]
    contact_group: list[str] | None
    binder_chain: str | None
    contact_cutoff: float
    polar_cutoff: float
    min_fit_ca: int
    designs_per_task: int


def _clean(value: object) -> str | None:
    if value is None:
        return None
    try:
        if pd.isna(value):  # type: ignore
            return None
    except (TypeError, ValueError):
        return None
    return str(value).strip() or None


def _resolve(ctx: ManifestCtx[AtomprobeArgs], name: str, column: str) -> str | None:
    """The row's own value, else the nearest ancestor's: the frame an update tool gets is the
    plain table, so a column living on the parent is only reachable through the lineage."""
    if column in ctx.source_df.columns and name in ctx.source_df.index:
        if (own := _clean(ctx.source_df.at[name, column])) is not None:
            return own
    return _clean(ctx.lookup(name, column))


def add_run_atomprobe_args(parser: ArgumentParser) -> None:
    parser.add_argument(
        "--ref-col",
        type=str,
        required=True,
        help="Table column holding the REFERENCE structure of the same design, resolved up the "
        "lineage. No default. Must differ from -i and must resolve to a different file than "
        "-i for every design (a design whose two files are the same path is an error row).",
    )
    parser.add_argument(
        "--fit-chains",
        type=str,
        required=True,
        help="CA superposition set, comma-separated: 'A' (every residue of chain A with a CA, "
        "which must be the same residue numbers in both files) or 'A:1-180' (a residue range, "
        "every position must exist in both files). One entry per chain. Example 'A:1-180,B'. "
        "No default.",
    )
    parser.add_argument(
        "--group",
        action="append",
        required=True,
        metavar="NAME:CHAIN:RESIDUES:ATOMS",
        help="An atom group, repeatable. NAME is lowercase letters and digits (it becomes part "
        "of the column names; 'fit', 'groups', 'binder' are reserved); CHAIN one letter or "
        "digit; RESIDUES '6' or '4-8'; ATOMS comma-separated atom names ('CB,CG,OD1,OD2') or "
        "'backbone' for N,CA,C,O. Every atom of every residue must exist in both files. "
        "Example 'asp6co:C:6:OD1,OD2'.",
    )
    parser.add_argument(
        "--contact-group",
        action="append",
        default=None,
        metavar="NAME",
        help="A --group NAME that also gets the closest-approach columns against "
        "--binder-chain. Repeatable. Default none.",
    )
    parser.add_argument(
        "--binder-chain",
        type=str,
        default=None,
        help="The binder chain letter in the INPUT structure (chain C in a peptide-free "
        "complex, D with a peptide). Required with --contact-group, must not be a fit or "
        "group chain. No default.",
    )
    parser.add_argument(
        "--contact-cutoff",
        type=float,
        default=4.0,
        help="Heavy-atom distance (A) within which a binder atom counts as near the group "
        "(n_within, n_basic). Default 4.0, inclusive. Distances are rounded to 0.001 A "
        "first, so n_within >= 1 exactly when min_dist <= cutoff.",
    )
    parser.add_argument(
        "--polar-cutoff",
        type=float,
        default=3.5,
        help="Distance (A) within which a binder N or O atom counts as polar-near a group "
        "OXYGEN atom (n_polar). Default 3.5, inclusive.",
    )
    parser.add_argument(
        "--min-fit-ca",
        type=int,
        default=10,
        help="Fewest CA atoms the superposition may use; fewer is an error row stating the "
        "number. Default 10.",
    )
    parser.add_argument(
        "--designs-per-task",
        type=int,
        default=20,
        help="Designs measured per task (default 20): the work is milliseconds per design, "
        "so a task per design would be nearly all container start-up.",
    )


def build_atomprobe_manifest(ctx: ManifestCtx[AtomprobeArgs]) -> list[tuple[str, ...]]:
    args = ctx.args
    args.gpus_per_task = 0

    fits = spec.parse_fit(args.fit_chains)
    groups = [spec.parse_group(t) for t in args.group]
    contact_names = [n.strip() for n in (args.contact_group or [])]
    binder_chain = args.binder_chain.strip() if args.binder_chain else None
    spec.check_flags(fits, groups, contact_names, binder_chain)
    for flag, value in (("--contact-cutoff", args.contact_cutoff), ("--polar-cutoff", args.polar_cutoff)):
        if not math.isfinite(value) or value <= 0:
            raise ValueError(f"{flag} must be a positive number, got {value}.")
    if args.min_fit_ca < 3:
        raise ValueError(f"--min-fit-ca must be >= 3 (a rigid fit needs 3 points), got {args.min_fit_ca}.")
    if args.designs_per_task < 1:
        raise ValueError("--designs-per-task must be >= 1.")

    column = args.input_column
    if column == NO_DEFAULT_COLUMN:
        available = ", ".join(str(c) for c in ctx.source_df.columns if str(c).endswith("_path"))
        raise ValueError(
            f"atomprobe has no default input column: pass -i/--input-column with the predicted "
            f"structure column. Structure columns in table '{args.table}': "
            f"{available or '(none)'}; a parent table's column is also valid."
        )
    ref_col = args.ref_col.strip()
    if not ref_col:
        raise ValueError("--ref-col must name a table column.")
    if ref_col == column:
        raise ValueError(f"-i and --ref-col are both {column!r}: every design would be its own reference.")

    # Canonical forms, so spellings of the same flags ('A:1-180, B') do not refuse each other.
    group_texts = [spec.format_group(g) for g in groups]
    fit_text = spec.format_fits(fits)
    signature = {
        "ref_col": ref_col,
        "fit_chains": fit_text,
        "groups": group_texts,
        "contact_groups": contact_names,
        "binder_chain": binder_chain,
        "contact_cutoff": args.contact_cutoff,
        "polar_cutoff": args.polar_cutoff,
        "min_fit_ca": args.min_fit_ca,
    }
    leaf_dir = ctx.submission_dir.parent.parent
    recorded = read_run_meta(leaf_dir).get(SIGNATURE_KEY)
    if recorded is not None and recorded != signature:
        changed = {
            k: f"{recorded.get(k)!r} -> {signature[k]!r}"
            for k in signature
            if recorded.get(k) != signature[k]
        }
        raise ValueError(
            f"{leaf_dir.name} already holds atomprobe rows measured with different flags "
            f"({changed}). Collect reads one set of column names per leaf and the rows would "
            f"not be comparable: use a new -l/--dir-label."
        )

    # Not ctx.ready: it drops rows whose input cell is blank on their own row, and a column
    # living on the parent is absent from the frame. Every row is submitted, an unresolvable one
    # becomes an error row instead of a silently smaller run.
    ready = ctx.source_df
    status_col = status_column(ctx.leaf)
    if not args.force and status_col in ready.columns:
        ready = ready[ready[status_col] != "OK"]

    members: list[tuple[str, str, str]] = []
    n_unresolved = 0
    for name in ready.index:
        name = cast(str, name)
        paths: list[str] = []
        unresolved: list[str] = []
        for col in (column, ref_col):
            raw = _resolve(ctx, name, col)
            if raw is None:
                paths.append("")
                unresolved.append(col)
                continue
            src = Path(raw)
            staged = ensure_pdb(src, args.run_dir) if src.exists() else src
            paths.append(str(volume_path(staged)))
        if unresolved:
            n_unresolved += 1
            print(
                f"{name}: could not resolve {', '.join(unresolved)} (row or lineage); "
                f"submitting so it lands as an error"
            )
        members.append((name, paths[0], paths[1]))

    if n_unresolved:
        print(
            f"atomprobe: {n_unresolved}/{len(members)} design(s) had no {column} or no "
            f"{ref_col}; each collects as 'error: could not resolve ...'."
        )
    if members and n_unresolved == len(members):
        raise ValueError(
            f"atomprobe resolved no {column!r} or {ref_col!r} for any of the {len(members)} "
            f"designs (searched table '{args.table}' and its ancestors). Check -i and --ref-col."
        )

    if not members:
        return []

    tasks_dir = ctx.submission_dir / TASKS_DIRNAME
    tasks_dir.mkdir(parents=True, exist_ok=True)
    manifest_rows: list[tuple[str, ...]] = []
    for t, i in enumerate(range(0, len(members), args.designs_per_task)):
        task_file = tasks_dir / f"task_{t}.tsv"
        task_file.write_text(
            "".join("\t".join(m) + "\n" for m in members[i : i + args.designs_per_task])
        )
        # Every field non-empty (sentinel spec.NONE) so none can vanish from `cut`.
        manifest_rows.append(
            (
                str(volume_path(task_file)),
                fit_text,
                spec.LIST_SEP.join(group_texts),
                ",".join(contact_names) or spec.NONE,
                binder_chain or spec.NONE,
                str(args.contact_cutoff),
                str(args.polar_cutoff),
                str(args.min_fit_ca),
                column,
                ref_col,
            )
        )

    # Last: a refused submit must not rewrite what collect reads.
    ctx.write_meta(
        **{
            SIGNATURE_KEY: signature,
            GROUPS_KEY: [g.name for g in groups],
            CONTACT_KEY: contact_names,
        }
    )
    return manifest_rows
