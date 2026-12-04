#!/usr/bin/env python3
"""
Collect atomprobe results into the table.

Reads <name>.tsv per design from the submission dir. Columns are written as
atomprobe_<label>_<column>; the group names come from the leaf's run sidecar, which the run
recorded, so run and collect cannot disagree. 'NA' (empty) never means 0: every error row has
every number NA.

  TRUST (read first)
    fit_n_ca       CA atoms in the superposition (count; 279 for A:1-180 + B of 99)
    fit_rmsd       RMSD of those CA atoms after the fit, A; lower = the two structures agree on
                   the fitted chains. A large value means the group RMSDs are measured in a
                   poor frame.
    input_b_min    smallest B over all non-water heavy atoms of the first model of the INPUT (float, NA on error rows)
    input_b_max    largest B over the same atoms: an AF3 file shows a wide span, a generator file
                   min == max
    groups_found   the groups as resolved in the input: 'asp6co=C6[ASP]:OD1,OD2;mid=C4-8[...]:N,CA,C,O'
                   (residue names found, in residue order)
    binder_chain   the binder chain used, NA when no contact group was requested
    binder_n_res   residues of that chain in the input (count), NA without a contact group; a
                   swapped binder letter shows here and in <g>_closest

  PER GROUP (every --group)
    <g>_n_atoms    atoms measured (count)
    <g>_mean_b     mean B-factor of the group atoms in the INPUT; higher = more confident only
                   when the input stores pLDDT in B (AlphaFold3 style files)
    <g>_rmsd_fitframe
                   A, over the group atoms, input vs reference after the CA fit, no refit on the
                   group; LOWER = closer to the reference. Equivalent atoms (ASP OD1/OD2, GLU
                   OE1/OE2, ARG NH1/NH2, VAL CG1/CG2, LEU CD1/CD2, PHE/TYR ring flip) take per
                   residue the lower-error assignment. Not comparable with usalign rmsd, DockQ
                   LRMSD or fit_rmsd.
    <g>_n_swapped  residues of the group where the swapped assignment was used (count; a real 0
                   when none needed it)

  PER CONTACT GROUP (every --contact-group), against --binder-chain in the input
    <g>_min_dist   smallest heavy-atom distance from any group atom to any binder atom, A;
                   smaller = closer
    <g>_closest    that pair (either member of an equivalent pair may be named), '<binder res>:<resname>:<atom>~<group chain+res>:<atom>', e.g. D45:LYS:NZ~C6:OD1
    <g>_n_within   binder heavy ATOMS within --contact-cutoff of any group atom (a bidentate ARG
                   reads 2; atoms, not pairs, not residues)
    <g>_n_polar    binder N or O atoms within --polar-cutoff of a group OXYGEN (count); NA when
                   the group has no oxygen atom
    <g>_n_basic    binder basic nitrogen ATOMS (LYS NZ, ARG NE/NH1/NH2; HIS not counted) within
                   --contact-cutoff of any group atom (count of atoms)

Statuses: 'OK'; 'error: ...' (absent chain, residue or atom, residue-name mismatch, too few
CA atoms, circular reference, unresolved path, crashed worker); 'missing' when the design has
no TSV. path = the per-design atoms TSV (group atom: B, displacement to the reference, nearest
binder atom and distance).

Usage:
    sapia collect atomprobe outputs/run -t table1 -l fold1
"""

from collections.abc import Iterable
from pathlib import Path
from typing import Any

import pandas as pd
from prosapia.core import CollectCtx, CollectEach, Collected, DesignCtx
from prosapia.core.base_run import read_run_meta

from . import atomprobe_spec as spec
from .run_atomprobe import CONTACT_KEY, GROUPS_KEY, TASKS_DIRNAME


def _submitted(out_dir: Path) -> set[str]:
    tasks_dir = out_dir / TASKS_DIRNAME
    names: set[str] = set()
    if tasks_dir.is_dir():
        for task_file in tasks_dir.glob("task_*.tsv"):
            for line in task_file.read_text().splitlines():
                if line.strip():
                    names.add(line.split("\t", 1)[0])
    return names


def collect_atomprobe(ctx: CollectCtx) -> CollectEach:
    meta = read_run_meta(ctx.leaf_dir)
    if GROUPS_KEY not in meta or CONTACT_KEY not in meta:
        raise RuntimeError(
            f"{ctx.leaf_dir / '.meta.json'} does not record the atomprobe groups ({GROUPS_KEY}, "
            f"{CONTACT_KEY}); collect cannot know which columns to read. Re-run the leaf."
        )
    types = spec.columns(meta[GROUPS_KEY], meta[CONTACT_KEY])
    submitted = _submitted(ctx.out_dir)

    def empty() -> dict[str, Any]:
        return {c: None for c in types}

    def one(d: DesignCtx) -> Iterable[Collected]:
        tsv = ctx.out_dir / f"{d.name}.tsv"
        if not tsv.is_file():
            if d.name in submitted:
                yield Collected(status="missing", path="", data=empty())
            return

        frame = pd.read_csv(tsv, sep="\t", dtype=str, keep_default_na=False)
        if frame.empty:
            yield Collected(status="error: empty tsv", path="", data=empty())
            return
        row = frame.iloc[0]
        status = str(row["status"])
        if status != "OK":
            yield Collected(status=status, path="", data=empty())
            return

        absent = [c for c in types if c not in frame.columns]
        if absent:
            raise RuntimeError(
                f"{tsv} is an OK row but lacks columns {absent}: the worker and the recorded "
                f"groups disagree. Re-run the leaf with --force."
            )
        data: dict[str, Any] = {}
        for column, kind in types.items():
            text = str(row[column]).strip()
            data[column] = None if text == "" else kind(float(text)) if kind is int else kind(text)
        yield Collected(status=status, path=str(row["path"]), data=data)

    return one
