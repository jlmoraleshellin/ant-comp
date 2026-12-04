#!/usr/bin/env python3
"""
Collect hbgraft outputs into the child table it reserved.

hbgraft is a ``create`` tool: a PAIR (one backbone + an A-side network + a B-side
network + the motif) is a new entity, not a property of either network's row. Reads the
per-backbone ``<backbone>.tsv`` written by hbgraft_worker.py -- ONE ROW PER PAIR -- and
mints one child row per pair, named ``<backbone>_g<hash8>`` and carrying ``parent_name`` =
the A-side network's row. Nothing from the ancestors is copied; resolve it with
``lookup``.

Because a task is a BACKBONE but the framework iterates the PARENT TABLE's rows, this
collector indexes every result TSV by the parent row the worker recorded, then hands
each ready parent whatever rows name it. A parent row that is in the table but names no
pair simply yields nothing.

Three ways a pair can be absent from the child table, none of them "no pair works":

  * its backbone had no network on one of the two leaves, so it was never a task (the
    submit output says how many backbones that was);
  * its task was killed or is still queued, so no TSV exists -- collect prints a skip
    line and mints nothing. Re-collect after a rerun;
  * the run never saw the parent row (a ``-f`` filter).

A ``<backbone>_g0`` row is a FAILURE RECORD for the whole backbone (the ``_hb0``
convention), not a design: the reference complex could not be read, its binder chain
did not match the extracted backbone, or the worker crashed. It carries an ``error:``
status, an empty path and NA everywhere. Gate on ``<leaf>_status == 'OK'``, always.

Two columns of the raw per-backbone TSV never reach the table, because this collector
consumes them: ``parent_row`` (stamped as the row's ``parent_name``) and ``fixed_idx``
(exploded into ``fix1 .. fixN``). ``name``/``status``/``path`` are likewise re-stamped
by the framework under the leaf prefix. Read the raw TSV by those names; read the table
by the ones below.

Columns (leaf-prefixed ``hbgraft_``). ``<a>`` and ``<b>`` are the run's ``--a-tag`` /
``--b-tag``, so the names below are the general form; with ``--a-tag hh --b-tag hr``
they read ``hh_row``, ``min_cb_hh_hr`` and so on. READ THE TRUST COLUMNS FIRST: every
distance here is measured after a superposition and a re-anchoring, and a wrong residue
mapping produces perfectly plausible numbers.

  trust -- did the mapping and the file writing actually work?
    bb_vs_complex_maxdev    largest CA deviation between the --backbone-column binder
                            and the chosen complex's binder chain, WITHOUT any
                            superposition. ~0.000 required (--max-backbone-dev, 0.01);
                            it is the evidence that --complex-columns picked the
                            complex these networks belong to
    <a>_fit_rmsd            all-CA RMSD of the network file onto the reference binder
    <b>_fit_rmsd            chain. This is the IDENTITY check -- same length and same
                            numbering is not the same backbone -- and it is GATED by
                            --max-fit-rmsd (required, no default): above it the network
                            is an error row with this column still filled. A few A is
                            normal when the network was designed on a prediction of
                            this backbone; it says nothing about the local site
    <a>_local_bb_rmsd       does the backbone a grafted sidechain hangs off have the
    <b>_local_bb_rmsd       same shape in both files? N/CA/C RMSD over a +-3-residue
                            window around each network residue, each window superposed
                            ON ITS OWN, worst of the network's residues.
                            Frame-independent, and blind to a hinge elsewhere in the
                            chain. It is an RMSD over ~21 atoms, so ONE twisted central
                            residue is diluted by its six neighbours -- which is why
                            internal_dd and sc_dd, not this, are the gates on whether
                            the network survived. The window is sequence-contiguous and
                            may happen to contain the partner network residue or motif
                            residues; harmless, since only N/CA/C enter it
    <a>_local_window        residues in the window that produced that worst value
    <b>_local_window        (7 away from a terminus, fewer when clamped at one)
    <a>_site_disp_global    how far the network site sits from its reference position
    <b>_site_disp_global    after the GLOBAL all-CA fit, before re-anchoring.
                            PROVENANCE, NOT A GATE: it does not affect a single grafted
                            coordinate, because each sidechain is placed by its own
                            residue's N/CA/C fit. A hinge between two rigid halves
                            inflates it while the graft is unchanged. Do not filter on
                            it -- use local_bb_rmsd
    <a>_anchor_fit_max      a MAX OF RMS VALUES, not a max atom residual: the N/CA/C
    <b>_anchor_fit_max      fit that places each network residue's sidechain leaves a
                            residual, that residual is taken as an RMS over the
                            residue's 3 atoms, and this column is the MAXIMUM over the
                            network's residues of those RMS values. The worst single
                            atom can therefore exceed it (measured 0.0241 A on a
                            residue whose column read 0.0204). ~0.0-0.05 A: two real
                            residues' backbone triangles are near-congruent, and a
                            large value means the two files disagree about the residue
                            itself. It is also the source of the ~1 deg chi1/chi2 shift
                            between the graft and the design file -- the sidechain is
                            rigid, but it is fitted through this triangle
    <a>_internal_dd         (reference virtual CB-CB separation) - (the network file's
    <b>_internal_dd         OWN virtual CB-CB separation), signed, for the network's
                            residue pair that changes most (every pair is examined, not
                            just one; NA for a one-residue network). Virtual CB on both sides,
                            each from that file's own N/CA/C, so an unchanged backbone
                            reads EXACTLY 0.0. A large magnitude means the two residues
                            no longer sit the distance apart the network was designed
                            at -- the gate on whether the H-bond geometry survives
    <a>_sc_dd               the same comparison one level closer to the chemistry:
    <b>_sc_dd               change in the closest SIDECHAIN heavy-atom approach between
                            two of the network's residues, (as grafted) - (in its own
                            file), signed, again the pair that changes most over ALL
                            residue pairs (two residues is the usual network, but a
                            larger one is not reduced to its first two). That approach
                            IS the designed hydrogen-bond separation, so this says by
                            how many angstroms the transfer moved it. NA for a
                            one-residue network
    graft_abc_maxdev        largest coordinate deviation of the NON-binder chains, and
    graft_chaind_ca_maxdev  of the binder chain's CA, between the written file RE-READ
                            from disk and its sources. 0.0000 for a PDB reference
                            complex. They are never silently large: anything above
                            --max-copy-dev makes the row an error with no path
    n_pos_overlap           positions shared by any two of the three groups. 0 on
    overlap_positions       every grafted row by construction -- a pair with an
                            overlap is a 'skip:' row with no file, and this column
                            and the status say which positions collided
    motif_seq               the motif residues as the REFERENCE COMPLEX holds them, in
    n_motif_sc_atoms        motif order, and how many sidechain atoms they carry. All
                            'G' and 0 mean the complex has no motif sidechains to
                            graft: min_heavy_*_motif is then NA and a `note` says so.
                            The min_cb_* columns are unaffected
    <a>_n_sc_atoms          sidechain atoms (CB and beyond) each network contributes.
    <b>_n_sc_atoms          NA on a row whose network file was refused

  the measurement -- what the pair looks like on the reference backbone
    min_cb_<a>_<b>          closest virtual-CB approach between the two networks'
    min_cb_<a>_motif        positions, each network and the motif, and the minimum of
    min_cb_<b>_motif        the three. VIRTUAL CB from the reference backbone at every
    min_cb_all              position, so these are properties of the BACKBONE and the
                            position sets -- independent of rotamer and defined on
                            glycine. This is the column the separation threshold goes
                            on, and the threshold is the campaign's, not the tool's
    min_heavy_<a>_<b>       the same three pairs, but between SIDECHAIN heavy atoms
    min_heavy_<a>_motif     (CB inclusive) as actually placed: each network's
    min_heavy_<b>_motif     re-anchored sidechain, the motif's as the reference
    min_heavy_all           complex holds it. NA when one side has no sidechain atom
                            at all. A small value is a warning about the placement,
                            not an energy -- nothing was repacked

  the hand-off -- what to pin in the next design step
    fixed_positions         all 3 groups as ONE position list for the binder chain in
                            the prosapia mini-language, 1-based: motif in its own
                            order, then <a>'s positions, then <b>'s. NA on a skip row
                            (a union with a repeated position is not a fixed-position
                            set)
    fixed_residues          the residue identities at those positions, one letter
                            each, in the SAME order
    n_fixed                 how many positions that is. Check it against your motif
                            size plus the two network sizes before trusting a
                            downstream --fixed-positions
    fix1 .. fixN            the same positions, one INTEGER per column, because
                            prosapia's {expr} islands resolve integers only and a
                            whole string column cannot be used

  provenance -- what was measured
    backbone, chain, n_res, complex_column, complex_path, backbone_path,
    a_tag, b_tag, a_leaf, b_leaf, motif_positions, n_motif,
    <a>_row, <b>_row, <a>_network, <b>_network, <a>_seq, <b>_seq, <a>_rank, <b>_rank,
    <a>_positions, <b>_positions, <a>_n_res, <b>_n_res, note

Usage:
    sapia collect hbgraft outputs/<run> --table <the table the run reserved>
"""

import csv
from collections.abc import Iterable
from typing import Any

from prosapia.core import CollectCtx, CollectEach, Collected, DesignCtx

# Written by the worker, consumed here: they become the framework's own columns
# (name/status/path/parent_name) or are exploded (fixed_idx -> fix1..fixN).
BOOKKEEPING = ("name", "parent_row", "status", "path", "fixed_idx")

# Columns whose names do not depend on the tags.
FLOAT_COLUMNS = [
    "bb_vs_complex_maxdev",
    "graft_abc_maxdev",
    "graft_chaind_ca_maxdev",
    "min_cb_all",
    "min_heavy_all",
]
INT_COLUMNS = [
    "n_res",
    "n_motif",
    "n_motif_sc_atoms",
    "n_pos_overlap",
    "n_fixed",
]
STR_COLUMNS = [
    "a_tag",
    "b_tag",
    "a_leaf",
    "b_leaf",
    "backbone",
    "chain",
    "complex_column",
    "complex_path",
    "backbone_path",
    "motif_positions",
    "motif_seq",
    "overlap_positions",
    "fixed_positions",
    "fixed_residues",
    "note",
]
# Per-side suffixes, prefixed with the run's --a-tag / --b-tag.
SIDE_FLOATS = [
    "fit_rmsd",
    "local_bb_rmsd",
    "site_disp_global",
    "anchor_fit_max",
    "internal_dd",
    "sc_dd",
]
SIDE_INTS = ["rank", "n_res", "n_sc_atoms", "local_window"]
SIDE_STRS = ["row", "network", "seq", "positions"]


def _typed(a_tag: str, b_tag: str) -> tuple[list[str], list[str], list[str]]:
    """(floats, ints, strings) for one run's tags."""
    floats = list(FLOAT_COLUMNS)
    ints = list(INT_COLUMNS)
    strings = list(STR_COLUMNS)
    for pair in (f"{a_tag}_{b_tag}", f"{a_tag}_motif", f"{b_tag}_motif"):
        floats += [f"min_cb_{pair}", f"min_heavy_{pair}"]
    for tag in (a_tag, b_tag):
        floats += [f"{tag}_{suffix}" for suffix in SIDE_FLOATS]
        ints += [f"{tag}_{suffix}" for suffix in SIDE_INTS]
        strings += [f"{tag}_{suffix}" for suffix in SIDE_STRS]
    return floats, ints, strings


def _value(row: dict[str, str], key: str) -> str | None:
    """The cell, or None when absent or blank (NA, never a silent zero)."""
    value = row.get(key)
    if value is None or str(value).strip() == "":
        return None
    return str(value).strip()


def _fields(row: dict[str, str]) -> dict[str, Any]:
    """One TSV row -> collected columns. A blank stays NA rather than becoming 0.

    The tags are read from the row itself (the worker writes them on every row), so the
    collector never has to guess which run wrote the file. A crash-fallback row carries
    no tags and no data: it collects as a status and nothing else, which is honest.
    """
    a_tag, b_tag = _value(row, "a_tag"), _value(row, "b_tag")
    if a_tag is None or b_tag is None:
        return {}
    floats, ints, strings = _typed(a_tag, b_tag)
    data: dict[str, Any] = {c: None for c in floats + ints + strings}
    for col in floats:
        if (value := _value(row, col)) is not None:
            data[col] = float(value)
    for col in ints:
        if (value := _value(row, col)) is not None:
            data[col] = int(float(value))
    for col in strings:
        if (value := _value(row, col)) is not None:
            data[col] = value
    unknown = sorted(set(row) - set(data) - set(BOOKKEEPING))
    if unknown:
        raise ValueError(
            f"hbgraft collect: the result TSV carries column(s) {unknown} that this "
            f"collector does not know. The worker and the collector disagree about the "
            f"TSV format -- collecting would silently drop them."
        )
    if (idx := _value(row, "fixed_idx")) is not None:
        for i, position in enumerate(idx.split(","), start=1):
            data[f"fix{i}"] = int(position)
    return data


def collect_hbgraft(ctx: CollectCtx) -> CollectEach:
    """Per-parent hbgraft collector. hbgraft is a create tool, but its TASKS are
    backbones while the framework iterates the PARENT TABLE's rows -- so the setup pass
    indexes every ``<backbone>.tsv`` by the parent row the worker recorded, and each
    ready parent is handed the pairs that name it. The framework stamps
    status/path/parent_name from each Collected. Rows are rebuilt from disk on every
    collect, so re-collecting is idempotent."""

    by_parent: dict[str, list[dict[str, str]]] = {}
    tsv_paths = sorted(p for p in ctx.out_dir.glob("*.tsv") if p.is_file())
    for tsv_path in tsv_paths:
        with open(tsv_path, newline="") as handle:
            rows = list(csv.DictReader(handle, delimiter="\t"))
        if not rows:
            print(f"hbgraft collect: {tsv_path.name} has a header and no rows")
            continue
        for row in rows:
            parent = _value(row, "parent_row")
            name = _value(row, "name")
            if parent is None or name is None:
                raise ValueError(
                    f"{tsv_path} has a row with no name/parent_row: the worker and "
                    f"this collector disagree about the TSV format."
                )
            by_parent.setdefault(parent, []).append(row)

    found = sum(len(rows) for rows in by_parent.values())
    print(
        f"hbgraft collect: {len(tsv_paths)} backbone result file(s), {found} pair "
        f"row(s) across {len(by_parent)} parent row(s)."
    )
    unseen = sorted(set(by_parent) - set(map(str, ctx.ready.index)))
    if unseen:
        # The parent rows a pair hangs off must be in the collect's ready set, or those
        # pairs are never written. That can only happen if the sidecar's input_column
        # was changed between run and collect.
        preview = ", ".join(unseen[:5]) + (" ..." if len(unseen) > 5 else "")
        raise ValueError(
            f"hbgraft collect: {len(unseen)} parent row(s) named by a result TSV are "
            f"not in the ready set and would be silently dropped: {preview}. The run's "
            f"recorded input column no longer selects them."
        )

    def one(d: DesignCtx) -> Iterable[Collected]:
        for row in by_parent.get(d.name, []):
            status = _value(row, "status") or "error: no status recorded"
            yield Collected(
                # <backbone>_g<hash8>; _g0 is the backbone's failure record, not a pair.
                name=str(_value(row, "name")),
                parent=d.name,
                path=_value(row, "path") or "",
                status=status,
                # Whatever the worker measured is kept even on a skip or error row
                # (blanks collect as NA); the status is the gate, not the data.
                data=_fields(row),
            )

    return one
