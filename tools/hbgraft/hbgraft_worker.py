#!/usr/bin/env python3
"""
One backbone per invocation: re-express every A-side and B-side hydrogen-bond network
in the reference complex's frame, enumerate the pairs, measure the separation of the
three position groups (motif, A, B) and write the grafted complex for each pair.

Reads the JSON spec written by run_hbgraft.py, writes ``<out_dir>/<backbone>.tsv`` (one
row per pair, in the spec's order) and ``<out_dir>/<backbone>/<backbone>_g<hash8>.pdb`` for
every pair that is grafted. Errors are recorded as data: a backbone that cannot be
processed at all yields a single ``<backbone>_g0`` row with an ``error:`` status, and a
network that fails its own checks turns every pair it is in into an error row while the
other pairs still run.

Geometry, in the order it happens (there is no step that moves the reference complex):

  1. the reference complex's binder chain is the FRAME. It must be numbered 1..L, and
     every residue must carry N, CA, C and O -- positions in the mini-language are
     indices, and the graft writes a real backbone at every position;
  2. the ``--backbone-column`` extract is compared to it atom for atom
     (``bb_vs_complex_maxdev``). Nothing is superposed here: the two are meant to be the
     same coordinates, and that is the evidence the right complex column was chosen;
  3. each network file is superposed onto the binder chain on ALL CA (Kabsch,
     ``fit_rmsd``) -- HBDesigner keeps its input's frame, and that input was a
     prediction, so the network arrives tens of angstroms away from the reference. This
     fit is the network's IDENTITY check and is gated by ``--max-fit-rmsd``; it is NOT
     how any sidechain is placed, and ``site_disp_global`` (the network site's residual
     under it) is recorded as provenance only;
  4. the backbone AROUND each network residue is compared locally -- a +-3-residue
     window superposed on its own (``local_bb_rmsd``). This is the number that decides
     whether transplanting the sidechain means anything, because a sidechain hangs off
     its own residue and not off the chain's global shape;
  5. each network residue is RE-ANCHORED: a rigid fit of its own (N, CA, C) onto the
     reference residue's (N, CA, C), applied to its sidechain, so the grafted
     coordinates depend on the local fit alone;
  6. ``internal_dd`` and ``sc_dd`` then say how much the transfer moved the network's
     own geometry -- its two residues' virtual-CB separation, and the closest approach
     of their sidechains, graft minus design file;
  7. Cbeta separations BETWEEN groups are computed from VIRTUAL CB built on the
     reference backbone for every position, so they are a property of the backbone and
     of the position sets, never of a sidechain rotamer and never undefined on glycine.

What the written graft contains, and what the transfer costs: HEAVY ATOMS ONLY -- the
HBDesigner files carry hydrogens and they are dropped, so anything downstream that
needs protons must add them back. Each grafted sidechain is moved as a RIGID body, so
its internal geometry is exact (a sidechain-only torsion such as His CB-CG-ND1-CE1 or
Arg CB-CG-CD-NE matches the design file to 0.01-0.06 deg, i.e. PDB rounding), but
chi1/chi2 are defined through the backbone and the graft takes its backbone from the
reference: the two files' N/CA/C triangles differ by 0.005-0.024 A (that is what
``anchor_fit_max`` reports) and the least-squares fit turns that into 0.07-1.7 deg of
chi, about 1 deg per 0.02 A. That is the price of putting the designed rotamer on the
reference backbone, not a defect.

Chemistry is NOT done here: nothing is repacked, no energy is evaluated, and two
sidechains placed 3 A apart are reported as 3 A apart, not as a clash.
"""

import argparse
import csv
import hashlib
import json
import math
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Iterable, Sequence

import gemmi
import numpy as np

# Backbone atoms, which the graft always takes from the REFERENCE complex. Everything
# else of a residue is "sidechain" and travels with the re-anchoring fit; CB is the
# first sidechain atom, so sidechain-sidechain distances start at CB.
BACKBONE_ATOMS = ("N", "CA", "C", "O", "OXT")
# Virtual-CB construction from N, CA, C (the standard ideal-geometry coefficients).
_CB_A, _CB_B, _CB_C = -0.58273431, 0.56802827, -0.54067466
# Half-width, in residues, of the window used for the LOCAL backbone comparison around
# each network residue: +-3 is two turns of helix, enough to see the local fold and
# short enough that a hinge elsewhere in the chain cannot enter it.
LOCAL_HALF_WINDOW = 3

# Protonation variants a Rosetta-derived output can carry; all of them are histidine.
CODE_ALIASES = {
    "HID": "H", "HIE": "H", "HIP": "H", "HSD": "H", "HSE": "H", "HSP": "H",
    "MSE": "M",
}
# Variants written back to the standard name in the graft, because their atom names
# are HIS's and a downstream tool reading residue names should not have to know them.
# MSE is deliberately NOT here: it carries a selenium atom, so renaming it to MET
# would make the file lie about its chemistry.
HIS_VARIANTS = ("HID", "HIE", "HIP", "HSD", "HSE", "HSP")


class BackboneError(Exception):
    """The whole backbone cannot be processed -- one ``_g0`` failure record.

    ``fields`` carries whatever was already measured when the failure was raised, so
    the failure record can show it instead of being NA everywhere: the value that
    FAILED a threshold is the most useful number on the row.
    """

    def __init__(self, message: str, fields: dict[str, Any] | None = None):
        super().__init__(message)
        self.fields = fields or {}


class NetworkError(Exception):
    """One network cannot be used -- every pair it is in becomes an error row."""


class GraftError(Exception):
    """One pair's graft could not be written or could not be proved correct -- an
    error row for that pair, and the half-written file is deleted."""


# ---------------------------------------------------------------------------
# Structure helpers
# ---------------------------------------------------------------------------


def _is_heavy(atom: gemmi.Atom) -> bool:
    """Non-hydrogen. Tested on the element name rather than ``Element.is_hydrogen``,
    which is a method in some gemmi versions and a property in others (0.7.x)."""
    return atom.element.name.upper() not in ("H", "D")


def one_letter(res: gemmi.Residue) -> str:
    """One-letter code, with the histidine protonation variants mapped explicitly."""
    if (alias := CODE_ALIASES.get(res.name.upper())) is not None:
        return alias
    info = gemmi.find_tabulated_residue(res.name)
    code = (info.one_letter_code if info else "").upper()
    return code if code.isalpha() else "X"


def canonical_resname(res: gemmi.Residue) -> str:
    """The residue name the graft writes: the file's own, with the histidine
    protonation variants folded back onto HIS."""
    name = res.name.upper()
    return "HIS" if name in HIS_VARIANTS else name


def read_structure(
    path: Path, what: str, exc: type[Exception] = BackboneError
) -> gemmi.Structure:
    """Read a structure, raising ``exc`` so the caller decides how far the failure
    reaches (the whole backbone, one network, or one graft)."""
    if not path.is_file():
        raise exc(f"{what} missing: {path}")
    st = gemmi.read_structure(str(path))
    st.merge_chain_parts()
    if len(st) == 0:
        raise exc(f"{what} {path.name} holds no model")
    return st


def chain_of(
    st: gemmi.Structure, chain_id: str, what: str, exc: type[Exception] = BackboneError
) -> gemmi.Chain:
    for chain in st[0]:
        if chain.name == chain_id:
            return chain
    present = ",".join(c.name for c in st[0]) or "(none)"
    raise exc(f"{what} has no chain {chain_id!r}; chains present: {present}")


def heavy_atoms(
    res: gemmi.Residue, what: str = "", exc: type[Exception] = BackboneError
) -> dict[str, np.ndarray]:
    """Heavy atoms by name.

    A repeated heavy-atom name means alternative conformers, and there is no honest
    way to pick one: the measurement would use conformer A while the graft copies
    every conformer into the file. So it RAISES rather than silently taking the first.
    """
    named: dict[str, np.ndarray] = {}
    for atom in res:
        if not _is_heavy(atom):
            continue
        if atom.name in named:
            raise exc(
                f"{what or 'residue'} {res.name} {res.seqid.num} carries atom "
                f"{atom.name} more than once (alternative conformers). hbgraft would "
                f"measure one conformer and graft all of them -- strip the altlocs "
                f"first (chainsel reads a structure and writes it back without them)"
            )
        named[atom.name] = np.array([atom.pos.x, atom.pos.y, atom.pos.z], dtype=float)
    return named


def virtual_cb(named: dict[str, np.ndarray]) -> np.ndarray | None:
    """CB built from N, CA, C -- defined for every residue including glycine."""
    n, ca, c = named.get("N"), named.get("CA"), named.get("C")
    if n is None or ca is None or c is None:
        return None
    b, cc = ca - n, c - ca
    return _CB_A * np.cross(b, cc) + _CB_B * b + _CB_C * cc + ca


def kabsch(p: np.ndarray, q: np.ndarray) -> tuple[np.ndarray, np.ndarray, float]:
    """Optimal rigid superposition of ``p`` onto ``q`` (both (N, 3), paired).

    Returns ``(rot, trans, rmsd)`` with ``p @ rot.T + trans`` the moved ``p``.
    Reflections are excluded the usual way (flip the last singular vector when the
    naive rotation has determinant -1).
    """
    if p.shape != q.shape or p.shape[0] < 3:
        raise NetworkError(
            f"need >=3 paired points for a superposition, got {p.shape[0]}"
        )
    p_mean, q_mean = p.mean(axis=0), q.mean(axis=0)
    pc, qc = p - p_mean, q - q_mean
    u, _, vt = np.linalg.svd(pc.T @ qc)
    # Only the SIGN matters, and a determinant of exactly 0 (degenerate, e.g. collinear
    # points) must not collapse the last singular vector to zero and return a singular
    # "rotation": treat it as the no-reflection case.
    d = -1.0 if np.linalg.det(vt.T @ u.T) < 0 else 1.0
    rot = vt.T @ np.diag([1.0, 1.0, d]) @ u.T
    trans = q_mean - rot @ p_mean
    rmsd = float(np.sqrt((((pc @ rot.T) - qc) ** 2).sum(axis=1).mean()))
    return rot, trans, rmsd


def rmsd(a: np.ndarray, b: np.ndarray) -> float:
    return float(np.sqrt(((a - b) ** 2).sum(axis=1).mean()))


def min_distance(a: np.ndarray, b: np.ndarray) -> float | None:
    """Smallest distance between two point sets; None when either is empty."""
    if a.size == 0 or b.size == 0:
        return None
    delta = a[:, None, :] - b[None, :, :]
    return float(np.sqrt(np.einsum("ijk,ijk->ij", delta, delta)).min())


# ---------------------------------------------------------------------------
# The reference backbone and the networks
# ---------------------------------------------------------------------------


@dataclass
class Reference:
    """The reference complex's binder chain, as the frame everything lands in."""

    structure: gemmi.Structure
    chain: gemmi.Chain
    residues: list[gemmi.Residue]
    named: list[dict[str, np.ndarray]]
    ca: np.ndarray  # (L, 3)
    cb: np.ndarray  # (L, 3), virtual CB at every position
    n_res: int


def load_reference(spec: dict[str, Any]) -> Reference:
    st = read_structure(Path(spec["complex_path"]), "the reference complex")
    chain = chain_of(
        st, spec["binder_chain"], f"the reference complex {Path(spec['complex_path']).name}"
    )
    residues = list(chain)
    n_res = len(residues)
    if n_res == 0:
        raise BackboneError(f"binder chain {spec['binder_chain']!r} is empty")
    non_aa = [r.name for r in residues if not _is_amino_acid(r)]
    if non_aa:
        raise BackboneError(
            f"binder chain {spec['binder_chain']!r} holds {len(non_aa)} non-amino-acid "
            f"residue(s) ({','.join(sorted(set(non_aa))[:5])}); hbgraft rewrites that "
            f"chain residue by residue and will not guess what to do with them"
        )
    numbering = [r.seqid.num for r in residues]
    icodes = {r.seqid.icode.strip() for r in residues}
    if numbering != list(range(1, n_res + 1)) or icodes != {""}:
        raise BackboneError(
            f"binder chain {spec['binder_chain']!r} is numbered "
            f"{numbering[0]}..{numbering[-1]} ({n_res} residues"
            f"{', with insertion codes' if icodes != {''} else ''}), not 1..{n_res}. "
            f"Every position list here is a 1-based INDEX, so hbgraft only accepts a "
            f"binder chain whose numbering and indices are the same thing"
        )
    named = [
        heavy_atoms(r, f"the reference complex's chain {spec['binder_chain']}")
        for r in residues
    ]
    incomplete = [
        i + 1
        for i, atoms in enumerate(named)
        if any(a not in atoms for a in ("N", "CA", "C", "O"))
    ]
    if incomplete:
        raise BackboneError(
            f"binder chain {spec['binder_chain']!r} has {len(incomplete)} residue(s) "
            f"without a complete N/CA/C/O backbone (first at position "
            f"{incomplete[0]}); the graft writes a backbone at every position"
        )
    ca = np.array([atoms["CA"] for atoms in named], dtype=float)
    cb = np.array([virtual_cb(atoms) for atoms in named], dtype=float)
    return Reference(st, chain, residues, named, ca, cb, n_res)


def _is_amino_acid(res: gemmi.Residue) -> bool:
    info = gemmi.find_tabulated_residue(res.name)
    return bool(info and info.is_amino_acid())


def check_backbone_file(spec: dict[str, Any], ref: Reference) -> float:
    """``bb_vs_complex_maxdev``: the extracted binder against the complex's binder.

    NOT a superposition -- the two are supposed to be the same coordinates, and this
    is the only evidence that --complex-columns picked the complex these networks were
    actually designed against.
    """
    path = Path(spec["backbone_path"])
    st = read_structure(path, "the --backbone-column binder")
    chain = chain_of(st, spec["backbone_chain"], f"the binder file {path.name}")
    residues = list(chain)
    if len(residues) != ref.n_res:
        raise BackboneError(
            f"the binder file {path.name} chain {spec['backbone_chain']!r} has "
            f"{len(residues)} residues but the reference complex's chain "
            f"{spec['binder_chain']!r} has {ref.n_res}: they are not the same binder"
        )
    numbering = [r.seqid.num for r in residues]
    if numbering != [r.seqid.num for r in ref.residues]:
        raise BackboneError(
            f"the binder file {path.name} and the reference complex's binder chain "
            f"disagree about residue numbering"
        )
    extract = [heavy_atoms(r, f"the binder file {path.name}") for r in residues]
    missing = [i + 1 for i, atoms in enumerate(extract) if "CA" not in atoms]
    if missing:
        raise BackboneError(
            f"the binder file {path.name} has no CA at position {missing[0]}"
        )
    ca = np.array([atoms["CA"] for atoms in extract], dtype=float)
    # Measured BEFORE the threshold test and handed to the exception, so a backbone
    # refused here still reports the number it was refused on.
    dev = float(np.sqrt(((ca - ref.ca) ** 2).sum(axis=1)).max())
    if dev > float(spec["max_backbone_dev"]):
        raise BackboneError(
            f"the --backbone-column binder and {spec['complex_column']}'s chain "
            f"{spec['binder_chain']!r} differ by up to {dev:.3f} A (max "
            f"{spec['max_backbone_dev']}): this complex is not the structure the "
            f"networks were designed on",
            {"bb_vs_complex_maxdev": dev, "n_res": ref.n_res},
        )
    return dev


def _sidechain(named: dict[str, np.ndarray]) -> np.ndarray:
    """A residue's sidechain heavy atoms (CB inclusive) as an (M, 3) array."""
    coords = [c for name, c in named.items() if name not in BACKBONE_ATOMS]
    return np.array(coords, dtype=float).reshape(-1, 3)


def _local_backbone_rmsd(
    named: list[dict[str, np.ndarray]],
    ref: "Reference",
    positions: list[int],
    half_window: int = LOCAL_HALF_WINDOW,
) -> tuple[float, int]:
    """Worst LOCAL backbone disagreement around the network residues.

    For each network residue, takes the window of +-``half_window`` residues around it
    (clamped at the chain termini), superposes the window's N/CA/C atoms from the
    network file onto the same window of the reference chain USING THAT WINDOW ONLY,
    and returns its RMSD. Reports the worst of the network's residues, with the number
    of residues in the window that produced it.

    This, and not the global fit, is the question the graft depends on: a sidechain is
    placed by its own residue's backbone, so what matters is whether the backbone
    AROUND that residue is the same shape in both files. A hinge elsewhere in the chain
    does not enter it, and a locally deformed site cannot hide behind a good global fit.
    """
    worst, worst_window = -1.0, 0
    for position in positions:
        lo = max(1, position - half_window)
        hi = min(ref.n_res, position + half_window)
        window = range(lo, hi + 1)
        p = np.array(
            [[named[i - 1][a] for a in ("N", "CA", "C")] for i in window], dtype=float
        ).reshape(-1, 3)
        q = np.array(
            [[ref.named[i - 1][a] for a in ("N", "CA", "C")] for i in window],
            dtype=float,
        ).reshape(-1, 3)
        _, _, local = kabsch(p, q)
        if local > worst:
            worst, worst_window = local, hi - lo + 1
    return worst, worst_window


@dataclass
class Network:
    """One (row, leaf) network, re-expressed in the reference frame."""

    row: str
    leaf: str
    positions: list[int]
    seq: str
    network: str
    rank: int | None
    error: str | None = None
    fit_rmsd: float | None = None
    site_disp_global: float | None = None
    local_bb_rmsd: float | None = None
    local_window: int | None = None
    anchor_fit_max: float | None = None
    internal_dd: float | None = None
    sc_dd: float | None = None
    # Re-anchored sidechain atoms per network position: name -> coordinate.
    sidechains: dict[int, dict[str, np.ndarray]] = field(default_factory=dict)
    elements: dict[int, dict[str, str]] = field(default_factory=dict)
    # The residue name the GRAFT writes, taken from the network file itself (never
    # rebuilt from a one-letter code, which cannot represent a modified residue).
    resnames: dict[int, str] = field(default_factory=dict)

    @property
    def n_sc_atoms(self) -> int | None:
        if self.error is not None:
            return None
        return sum(len(atoms) for atoms in self.sidechains.values())


def load_network(entry: dict[str, Any], spec: dict[str, Any], ref: Reference) -> Network:
    """Superpose one network onto the reference binder chain and re-anchor its
    sidechains. Every check that the file agrees with the reference is here."""
    net = Network(
        row=entry["row"],
        leaf=entry["leaf"],
        positions=list(entry["positions"]),
        seq=str(entry["seq"]),
        network=str(entry["network"]),
        rank=entry["rank"],
    )
    try:
        _load_network(net, entry, spec, ref)
    except NetworkError as exc:
        net.error = f"network {entry['row']}/{entry['leaf']}: {exc}"
    except BackboneError as exc:  # a missing/unreadable network file is its own problem
        net.error = f"network {entry['row']}/{entry['leaf']}: {exc}"
    return net


def _load_network(
    net: Network, entry: dict[str, Any], spec: dict[str, Any], ref: Reference
) -> None:
    path = Path(entry["path"])
    st = read_structure(path, f"the network file for {entry['row']}", NetworkError)
    chain = chain_of(
        st, spec["network_chain"], f"the network file {path.name}", NetworkError
    )
    residues = list(chain)
    if len(residues) != ref.n_res:
        raise NetworkError(
            f"{path.name} chain {spec['network_chain']!r} has {len(residues)} residues, "
            f"the reference binder chain has {ref.n_res}"
        )
    if int(entry["n_res_total"]) != ref.n_res:
        raise NetworkError(
            f"the table says n_res_total={entry['n_res_total']}, the reference binder "
            f"chain has {ref.n_res}"
        )
    if [r.seqid.num for r in residues] != [r.seqid.num for r in ref.residues]:
        raise NetworkError(
            f"{path.name} and the reference binder chain disagree about residue "
            f"numbering, so a position in one is not a position in the other"
        )
    named = [
        heavy_atoms(r, f"the network file {path.name}", NetworkError) for r in residues
    ]
    missing = [
        i + 1
        for i, atoms in enumerate(named)
        if any(a not in atoms for a in ("N", "CA", "C"))
    ]
    if missing:
        raise NetworkError(
            f"{path.name} has no complete N/CA/C backbone at position {missing[0]}"
        )

    # Identity check. This is what catches a wrong position<->identity mapping: for a
    # network whose residues differ (His/Arg) a swapped order fails here, loudly.
    network_positions = set(net.positions)
    for position, code in zip(net.positions, net.seq, strict=True):
        found = one_letter(residues[position - 1])
        if found != code:
            raise NetworkError(
                f"{path.name} has {residues[position - 1].name} ({found}) at position "
                f"{position}, but the table's network_seq says {code}"
            )
    stray = [
        i + 1
        for i, r in enumerate(residues)
        if i + 1 not in network_positions and r.name.upper() != "GLY"
    ]
    if stray:
        raise NetworkError(
            f"{path.name} is not poly-glycine outside its network: "
            f"{residues[stray[0] - 1].name} at position {stray[0]} "
            f"({len(stray)} such residues). hbgraft grafts the network and nothing else"
        )

    # 1. global superposition onto the reference binder chain, on all CA. This is the
    #    IDENTITY check (same length and numbering is not the same backbone), and it is
    #    gated: above --max-fit-rmsd the network belongs to a different structure.
    net_ca = np.array([atoms["CA"] for atoms in named], dtype=float)
    rot, trans, fit = kabsch(net_ca, ref.ca)
    net.fit_rmsd = fit  # set BEFORE the gate, so a refused network still reports it
    if fit > float(spec["max_fit_rmsd"]):
        raise NetworkError(
            f"{path.name} superposes onto the reference binder chain with an all-CA "
            f"RMSD of {fit:.3f} A, above --max-fit-rmsd {spec['max_fit_rmsd']}. Same "
            f"length and same numbering is NOT the same backbone: this network was "
            f"designed on a different structure, and grafting it by position would "
            f"produce a plausible file about the wrong design"
        )
    moved = [
        {name: coord @ rot.T + trans for name, coord in atoms.items()}
        for atoms in named
    ]

    # 2. where the network SITE ends up under that global fit. Recorded as provenance,
    #    NOT as a gate and NOT as an input to the graft: every grafted sidechain is
    #    placed by its own residue's N/CA/C fit in step 4, which the global fit cannot
    #    move. A hinge between two rigid halves inflates this number without changing
    #    a single grafted coordinate.
    before = np.array(
        [[moved[p - 1][a] for a in ("N", "CA", "C")] for p in net.positions],
        dtype=float,
    ).reshape(-1, 3)
    after = np.array(
        [[ref.named[p - 1][a] for a in ("N", "CA", "C")] for p in net.positions],
        dtype=float,
    ).reshape(-1, 3)
    net.site_disp_global = rmsd(before, after)

    # 3. the number that says whether the sidechain transplant means anything: how well
    #    the LOCAL backbone around each network residue agrees between the two files,
    #    each window superposed on its own. Frame-independent by construction.
    net.local_bb_rmsd, net.local_window = _local_backbone_rmsd(
        named, ref, net.positions
    )

    # 4. re-anchor each network residue's sidechain onto the reference backbone.
    anchor_fits: list[float] = []
    for position in net.positions:
        atoms = moved[position - 1]
        p = np.array([atoms[a] for a in ("N", "CA", "C")], dtype=float)
        q = np.array(
            [ref.named[position - 1][a] for a in ("N", "CA", "C")], dtype=float
        )
        local_rot, local_trans, local_rmsd = kabsch(p, q)
        anchor_fits.append(local_rmsd)
        sidechain = {
            name: coord @ local_rot.T + local_trans
            for name, coord in atoms.items()
            if name not in BACKBONE_ATOMS
        }
        if not sidechain:
            raise NetworkError(
                f"{path.name} has no sidechain atom at network position {position} "
                f"({residues[position - 1].name}); there is nothing to graft"
            )
        net.sidechains[position] = sidechain
        net.elements[position] = {
            atom.name: atom.element.name
            for atom in residues[position - 1]
            if _is_heavy(atom)
        }
        net.resnames[position] = canonical_resname(residues[position - 1])
    # Each entry is an RMS over that residue's 3 atoms (kabsch returns an RMSD), so
    # this is a MAX OF RMS VALUES and the worst single atom can exceed it.
    net.anchor_fit_max = max(anchor_fits)

    # 5. how much the transfer changes the network's OWN geometry -- the two numbers
    #    that say whether the designed hydrogen bond survived it. Both compare the
    #    network as grafted with the network in its own file, and both are signed
    #    (reference minus file / graft minus file), so the direction is readable.
    if len(net.positions) >= 2:
        # (a) CB-CB separation. VIRTUAL CB on BOTH sides, each built from that file's
        #     own N/CA/C, so an unchanged backbone gives exactly 0.0 -- comparing a
        #     virtual CB with a real one would carry a constant offset instead.
        worst_cb = 0.0
        worst_sc = 0.0
        for i, pi in enumerate(net.positions):
            for pj in net.positions[i + 1 :]:
                cb_i, cb_j = virtual_cb(named[pi - 1]), virtual_cb(named[pj - 1])
                if cb_i is None or cb_j is None:  # N/CA/C were checked above
                    raise NetworkError(
                        f"{path.name} has no N/CA/C to build a virtual CB at network "
                        f"position {pi if cb_i is None else pj}"
                    )
                in_file = float(np.linalg.norm(cb_i - cb_j))
                on_ref = float(np.linalg.norm(ref.cb[pi - 1] - ref.cb[pj - 1]))
                if abs(on_ref - in_file) > abs(worst_cb):
                    worst_cb = on_ref - in_file
                # (b) the SIDECHAIN separation: closest heavy-atom approach between the
                #     two residues' sidechains, as grafted minus as designed. This is
                #     the hydrogen-bond distance the network was built around.
                file_sc_i = _sidechain(named[pi - 1])
                file_sc_j = _sidechain(named[pj - 1])
                designed = min_distance(file_sc_i, file_sc_j)
                grafted = min_distance(
                    np.array(list(net.sidechains[pi].values()), dtype=float),
                    np.array(list(net.sidechains[pj].values()), dtype=float),
                )
                if designed is not None and grafted is not None:
                    if abs(grafted - designed) > abs(worst_sc):
                        worst_sc = grafted - designed
        net.internal_dd = worst_cb
        net.sc_dd = worst_sc


# ---------------------------------------------------------------------------
# Writing and verifying one graft
# ---------------------------------------------------------------------------


def build_graft(
    ref: Reference,
    spec: dict[str, Any],
    motif: Sequence[int],
    networks: Sequence[Network],
    name: str,
) -> tuple[gemmi.Structure, dict[int, str]]:
    """The whole complex with a rewritten binder chain.

    Every chain but the binder is cloned verbatim. The binder chain carries: the
    reference's own residue (all atoms, its own name) at a motif position; the
    reference's N/CA/C/O plus the re-anchored sidechain, under the network's residue
    name, at a network position; and N/CA/C/O only, as glycine, everywhere else.
    """
    binder_chain = spec["binder_chain"]
    motif_set = set(motif)
    placed: dict[int, tuple[str, Network]] = {}
    for net in networks:
        for position in net.positions:
            placed[position] = (net.resnames[position], net)

    out = gemmi.Structure()
    out.name = name
    out.spacegroup_hm = ref.structure.spacegroup_hm
    out.cell = ref.structure.cell
    model = gemmi.Model("1")
    for chain in ref.structure[0]:
        if chain.name == binder_chain:
            continue
        copy = gemmi.Chain(chain.name)
        for res in chain:
            copy.add_residue(res.clone())
        model.add_chain(copy)

    names: dict[int, str] = {}
    binder = gemmi.Chain(binder_chain)
    for index, res in enumerate(ref.residues):
        position = index + 1
        if position in motif_set:
            copy = res.clone()
            names[position] = copy.name.upper()
            binder.add_residue(copy)
            continue
        new = gemmi.Residue()
        new.seqid = res.seqid
        new.het_flag = "A"
        if position in placed:
            resname, net = placed[position]
            new.name = resname
            for atom in res:
                if atom.name in ("N", "CA", "C", "O") and _is_heavy(atom):
                    new.add_atom(atom.clone())
            for atom_name, coord in net.sidechains[position].items():
                atom = gemmi.Atom()
                atom.name = atom_name
                # Indexed, never defaulted: both dicts were built from the same
                # residue's heavy atoms, so a missing key is a bug here, not a carbon.
                atom.element = gemmi.Element(net.elements[position][atom_name])
                atom.pos = gemmi.Position(*(float(v) for v in coord))
                atom.occ = 1.0
                atom.b_iso = 0.0
                new.add_atom(atom)
        else:
            new.name = "GLY"
            for atom in res:
                if atom.name in ("N", "CA", "C", "O") and _is_heavy(atom):
                    new.add_atom(atom.clone())
        names[position] = new.name
        binder.add_residue(new)
    model.add_chain(binder)
    out.add_model(model)
    out.setup_entities()
    return out, names


def verify_graft(
    path: Path, ref: Reference, spec: dict[str, Any], names: dict[int, str]
) -> tuple[float, float]:
    """Re-read the written file and check it against its sources.

    Returns ``(abc_maxdev, chaind_ca_maxdev)``. Any disagreement raises: a graft that
    is not what was measured must not reach the table with a path.
    """
    binder_chain = spec["binder_chain"]
    tolerance = float(spec["max_copy_dev"])
    st = read_structure(path, f"the graft {path.name}", GraftError)
    written = {chain.name: list(chain) for chain in st[0]}
    expected_order = [c.name for c in ref.structure[0] if c.name != binder_chain]
    expected_order.append(binder_chain)
    if [c.name for c in st[0]] != expected_order:
        raise GraftError(
            f"{path.name} has chains {[c.name for c in st[0]]}, expected "
            f"{expected_order}"
        )

    worst_abc = 0.0
    for chain in ref.structure[0]:
        if chain.name == binder_chain:
            continue
        source, copy = list(chain), written[chain.name]
        if len(source) != len(copy):
            raise GraftError(
                f"{path.name} chain {chain.name} has {len(copy)} residues, the "
                f"reference complex has {len(source)}"
            )
        for a, b in zip(source, copy, strict=True):
            if (a.seqid.num, a.seqid.icode, a.name) != (
                b.seqid.num,
                b.seqid.icode,
                b.name,
            ):
                raise GraftError(
                    f"{path.name} chain {chain.name} residue {b.seqid.num}{b.name} does "
                    f"not match the reference complex's {a.seqid.num}{a.name}"
                )
            if len(a) != len(b):
                raise GraftError(
                    f"{path.name} chain {chain.name} residue {b.seqid.num} has "
                    f"{len(b)} atoms, the reference complex has {len(a)}"
                )
            for atom_a, atom_b in zip(a, b, strict=True):
                if atom_a.name != atom_b.name:
                    raise GraftError(
                        f"{path.name} chain {chain.name} residue {b.seqid.num}: atom "
                        f"{atom_b.name} where the reference has {atom_a.name}"
                    )
                worst_abc = max(worst_abc, atom_a.pos.dist(atom_b.pos))
    if worst_abc > tolerance:
        raise GraftError(
            f"{path.name} moved a non-binder chain by up to {worst_abc:.4f} A (max "
            f"{tolerance}); the copied chains must be identical"
        )

    copy = written[binder_chain]
    if len(copy) != ref.n_res:
        raise GraftError(
            f"{path.name} chain {binder_chain} has {len(copy)} residues, expected "
            f"{ref.n_res}"
        )
    worst_ca = 0.0
    for index, (res, source) in enumerate(zip(copy, ref.residues, strict=True)):
        position = index + 1
        if res.seqid.num != source.seqid.num:
            raise GraftError(
                f"{path.name} chain {binder_chain} is renumbered at position {position}"
            )
        if res.name.upper() != names[position]:
            raise GraftError(
                f"{path.name} chain {binder_chain} position {position} came back as "
                f"{res.name}, expected {names[position]}"
            )
        atoms = heavy_atoms(res, f"the graft {path.name}", GraftError)
        if "CA" not in atoms:
            raise GraftError(
                f"{path.name} chain {binder_chain} position {position} has no CA"
            )
        worst_ca = max(
            worst_ca, float(np.linalg.norm(atoms["CA"] - ref.named[position - 1]["CA"]))
        )
    if worst_ca > tolerance:
        raise GraftError(
            f"{path.name} chain {binder_chain} CA moved by up to {worst_ca:.4f} A (max "
            f"{tolerance})"
        )
    return worst_abc, worst_ca


# ---------------------------------------------------------------------------
# Columns
# ---------------------------------------------------------------------------


def columns(a_tag: str, b_tag: str) -> list[str]:
    """The TSV header, which is also the collected column set (minus the bookkeeping
    columns name/parent_row/status/path and fixed_idx, which the collector consumes)."""
    per_side = [
        "row", "network", "seq", "rank", "positions", "n_res", "fit_rmsd",
        "local_bb_rmsd", "local_window", "site_disp_global", "anchor_fit_max",
        "internal_dd", "sc_dd", "n_sc_atoms",
    ]
    header = ["name", "parent_row", "status", "path"]
    header += [
        "a_tag", "b_tag", "a_leaf", "b_leaf", "backbone", "chain", "complex_column",
        "complex_path", "backbone_path", "n_res", "bb_vs_complex_maxdev",
        "graft_abc_maxdev", "graft_chaind_ca_maxdev",
    ]
    header += [f"{a_tag}_{suffix}" for suffix in per_side]
    header += [f"{b_tag}_{suffix}" for suffix in per_side]
    header += [
        "motif_positions", "motif_seq", "n_motif", "n_motif_sc_atoms",
        "n_pos_overlap", "overlap_positions",
        f"min_cb_{a_tag}_{b_tag}", f"min_cb_{a_tag}_motif", f"min_cb_{b_tag}_motif",
        "min_cb_all",
        f"min_heavy_{a_tag}_{b_tag}", f"min_heavy_{a_tag}_motif",
        f"min_heavy_{b_tag}_motif", "min_heavy_all",
        "fixed_positions", "fixed_residues", "fixed_idx", "n_fixed", "note",
    ]
    if len(set(header)) != len(header):
        duplicated = sorted({c for c in header if header.count(c) > 1})
        raise ValueError(
            f"the tags {a_tag!r}/{b_tag!r} make the TSV header carry {duplicated} "
            f"twice; one column would silently overwrite the other."
        )
    return header


def fmt(value: Any) -> str:
    """A cell. None stays EMPTY -- NA, never a zero that would read as a measurement."""
    if value is None:
        return ""
    if isinstance(value, float):
        if math.isnan(value) or math.isinf(value):
            return ""
        return f"{value:.4f}"
    return str(value)


# ---------------------------------------------------------------------------
# The run
# ---------------------------------------------------------------------------


def pair_name(backbone: str, a: Network, b: Network) -> str:
    """A pair's child-row name: ``<backbone>_g<hash8>``, derived from its CONTENT.

    The hash is over ``<a row>|<a leaf>|<b row>|<b leaf>`` -- the four things that
    identify the pair -- and never over its position in the enumeration. That is the
    whole point: a positional ``_g<i>`` would be reassigned the moment the network set
    changes (one more ``sapia collect hbdesigner``, a different ``-f``), and an
    existing child row, with whatever atomium/boltz columns had been collected onto it,
    would silently come to mean a different pair. With a content hash a rerun
    reproduces exactly the rows it produced before, a pair that is gone leaves its old
    row untouched, and a new pair arrives as a new row.

    Eight hex characters keep the name readable; the full identity stays in the
    ``<a>_row`` / ``<b>_row`` / ``a_leaf`` / ``b_leaf`` columns, which is where a reader
    should look, never at the hash.
    """
    source = f"{a.row}|{a.leaf}|{b.row}|{b.leaf}"
    digest = hashlib.sha256(source.encode()).hexdigest()[:8]
    return f"{backbone}_g{digest}"


def process(spec: dict[str, Any], out_dir: Path) -> list[dict[str, Any]]:
    name = spec["backbone"]
    ref = load_reference(spec)
    bb_dev = check_backbone_file(spec, ref)

    motif = list(spec["motif_positions"])
    bad = [p for p in motif if p < 1 or p > ref.n_res]
    if bad:
        raise BackboneError(
            f"motif positions {bad[:5]} are outside 1..{ref.n_res} (the binder chain's "
            f"length); the motif spec {spec['motif_spec']!r} is not a position list "
            f"for chain {spec['binder_chain']!r}",
            {"bb_vs_complex_maxdev": bb_dev, "n_res": ref.n_res},
        )
    motif_set = set(motif)
    motif_seq = "".join(one_letter(ref.residues[p - 1]) for p in motif)
    motif_sc = {
        p: {
            atom_name: coord
            for atom_name, coord in ref.named[p - 1].items()
            if atom_name not in BACKBONE_ATOMS
        }
        for p in motif
    }
    motif_sc_atoms = np.array(
        [coord for atoms in motif_sc.values() for coord in atoms.values()], dtype=float
    ).reshape(-1, 3)

    a_networks = [load_network(e, spec, ref) for e in spec["a_networks"]]
    b_networks = [load_network(e, spec, ref) for e in spec["b_networks"]]

    graft_dir = out_dir / name
    rows: list[dict[str, Any]] = []
    for a in a_networks:
        for b in b_networks:
            rows.append(
                pair_row(spec, ref, motif, motif_set, motif_seq, motif_sc,
                         motif_sc_atoms, a, b, graft_dir, bb_dev)
            )
    # Row names are content hashes, so a collision is astronomically unlikely but would
    # silently merge two pairs into one table row. Check rather than trust.
    a_tag, b_tag = spec["a_tag"], spec["b_tag"]
    by_name: dict[str, str] = {}
    for row in rows:
        pair = f"{row[f'{a_tag}_row']} + {row[f'{b_tag}_row']}"
        clash = by_name.get(row["name"])
        if clash is not None:
            raise BackboneError(
                f"the pairs ({clash}) and ({pair}) hash to the same row name "
                f"{row['name']!r}; refusing to write one table row that would mean both",
                {"bb_vs_complex_maxdev": bb_dev, "n_res": ref.n_res},
            )
        by_name[row["name"]] = pair
    print(
        f"hbgraft {name}: {len(a_networks)} x {len(b_networks)} = {len(rows)} pair(s); "
        f"{sum(1 for r in rows if r['status'] == 'OK')} grafted, "
        f"{sum(1 for r in rows if str(r['status']).startswith('skip'))} skipped for "
        f"position overlap, "
        f"{sum(1 for r in rows if str(r['status']).startswith('error'))} error(s)"
    )
    return rows


def pair_row(
    spec: dict[str, Any],
    ref: Reference,
    motif: list[int],
    motif_set: set[int],
    motif_seq: str,
    motif_sc: dict[int, dict[str, np.ndarray]],
    motif_sc_atoms: np.ndarray,
    a: Network,
    b: Network,
    graft_dir: Path,
    bb_dev: float,
) -> dict[str, Any]:
    a_tag, b_tag = spec["a_tag"], spec["b_tag"]
    name = pair_name(spec["backbone"], a, b)
    row: dict[str, Any] = {key: None for key in columns(a_tag, b_tag)}
    row.update(
        {
            "name": name,
            "parent_row": a.row,
            "path": "",
            "a_tag": a_tag,
            "b_tag": b_tag,
            "a_leaf": spec["a_leaf"],
            "b_leaf": spec["b_leaf"],
            "backbone": spec["backbone"],
            "chain": spec["binder_chain"],
            "complex_column": spec["complex_column"],
            "complex_path": spec["complex_path"],
            "backbone_path": spec["backbone_path"],
            "n_res": ref.n_res,
            "bb_vs_complex_maxdev": bb_dev,
            "motif_positions": ",".join(str(p) for p in motif),
            "motif_seq": motif_seq,
            "n_motif": len(motif),
            "n_motif_sc_atoms": int(motif_sc_atoms.shape[0]),
        }
    )
    for tag, net in ((a_tag, a), (b_tag, b)):
        row.update(
            {
                f"{tag}_row": net.row,
                f"{tag}_network": net.network,
                f"{tag}_seq": net.seq,
                f"{tag}_rank": net.rank,
                f"{tag}_positions": ",".join(str(p) for p in net.positions),
                f"{tag}_n_res": len(net.positions),
                f"{tag}_fit_rmsd": net.fit_rmsd,
                f"{tag}_local_bb_rmsd": net.local_bb_rmsd,
                f"{tag}_local_window": net.local_window,
                f"{tag}_site_disp_global": net.site_disp_global,
                f"{tag}_anchor_fit_max": net.anchor_fit_max,
                f"{tag}_internal_dd": net.internal_dd,
                f"{tag}_sc_dd": net.sc_dd,
                f"{tag}_n_sc_atoms": net.n_sc_atoms,
            }
        )

    # The position-level answer needs no structure beyond the reference backbone, so it
    # is filled even on a row whose network file was refused.
    counts: dict[int, int] = {}
    for group in (motif_set, set(a.positions), set(b.positions)):
        for position in group:
            counts[position] = counts.get(position, 0) + 1
    overlap = sorted(p for p, n in counts.items() if n > 1)
    row["n_pos_overlap"] = len(overlap)
    row["overlap_positions"] = ",".join(str(p) for p in overlap)

    cb_a = ref.cb[[p - 1 for p in a.positions]]
    cb_b = ref.cb[[p - 1 for p in b.positions]]
    cb_motif = ref.cb[[p - 1 for p in motif]]
    pairs = {
        f"min_cb_{a_tag}_{b_tag}": min_distance(cb_a, cb_b),
        f"min_cb_{a_tag}_motif": min_distance(cb_a, cb_motif),
        f"min_cb_{b_tag}_motif": min_distance(cb_b, cb_motif),
    }
    row.update(pairs)
    present = [v for v in pairs.values() if v is not None]
    row["min_cb_all"] = min(present) if present else None

    if a.error or b.error:
        row["status"] = f"error: {a.error or b.error}"
        return row

    sc_a = np.array(
        [c for atoms in a.sidechains.values() for c in atoms.values()], dtype=float
    ).reshape(-1, 3)
    sc_b = np.array(
        [c for atoms in b.sidechains.values() for c in atoms.values()], dtype=float
    ).reshape(-1, 3)
    heavy = {
        f"min_heavy_{a_tag}_{b_tag}": min_distance(sc_a, sc_b),
        f"min_heavy_{a_tag}_motif": min_distance(sc_a, motif_sc_atoms),
        f"min_heavy_{b_tag}_motif": min_distance(sc_b, motif_sc_atoms),
    }
    row.update(heavy)
    present = [v for v in heavy.values() if v is not None]
    row["min_heavy_all"] = min(present) if present else None
    if motif_sc_atoms.shape[0] == 0:
        row["note"] = (
            "the motif residues carry no sidechain atom in the reference complex, so "
            "min_heavy_*_motif is NA (the min_cb_* columns are unaffected)"
        )

    if overlap:
        # Everything measurable is already in the row; the fixed_* columns are not,
        # because a union with a repeated position is not a valid fixed-position set.
        row["status"] = (
            f"skip: position overlap at {','.join(str(p) for p in overlap)}"
        )
        return row

    fixed = list(motif) + list(a.positions) + list(b.positions)
    residues = (
        motif_seq
        + "".join(a.seq[a.positions.index(p)] for p in a.positions)
        + "".join(b.seq[b.positions.index(p)] for p in b.positions)
    )
    row.update(
        {
            "fixed_positions": ",".join(str(p) for p in fixed),
            "fixed_residues": residues,
            "fixed_idx": ",".join(str(p) for p in fixed),
            "n_fixed": len(fixed),
        }
    )

    graft_dir.mkdir(parents=True, exist_ok=True)
    out_path = graft_dir / f"{name}.pdb"
    try:
        structure, names = build_graft(ref, spec, motif, (a, b), name)
        structure.write_pdb(str(out_path))
        abc_dev, ca_dev = verify_graft(out_path, ref, spec, names)
    except GraftError as exc:
        # A graft that cannot be proved correct must not reach the table with a path.
        out_path.unlink(missing_ok=True)
        row["status"] = f"error: graft verification failed: {exc}"
        return row
    row["graft_abc_maxdev"] = abc_dev
    row["graft_chaind_ca_maxdev"] = ca_dev
    row["path"] = str(out_path)
    row["status"] = "OK"
    return row


def write_tsv(path: Path, header: list[str], rows: Iterable[dict[str, Any]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        for row in rows:
            writer.writerow([fmt(row.get(key)) for key in header])


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--spec", required=True, type=Path)
    parser.add_argument("--out-dir", required=True, type=Path)
    args = parser.parse_args()

    spec = json.loads(args.spec.read_text())
    name = spec["backbone"]
    # Deliberately OUTSIDE the try: if the header itself cannot be built (duplicate
    # column names from the tags) there is no honest failure record to write -- every
    # row, including a _g0, would have to be written under that broken header. Let it
    # raise, so the task fails loudly and the .sh writes its own minimal crash record.
    header = columns(spec["a_tag"], spec["b_tag"])
    try:
        rows = process(spec, args.out_dir)
    except BackboneError as exc:
        # One failure record for the whole backbone, hung off the first A-side row so
        # it has a real parent. '_g0' is a failure record, never a design.
        print(f"hbgraft {name}: {exc}")
        rows = [
            {
                "name": f"{name}_g0",
                "parent_row": spec["a_networks"][0]["row"],
                "status": f"error: {exc}",
                "path": "",
                "backbone": name,
                "chain": spec["binder_chain"],
                "complex_column": spec["complex_column"],
                "complex_path": spec["complex_path"],
                "backbone_path": spec["backbone_path"],
                "a_tag": spec["a_tag"],
                "b_tag": spec["b_tag"],
                "a_leaf": spec["a_leaf"],
                "b_leaf": spec["b_leaf"],
                # Whatever had already been measured when the failure was raised --
                # above all the bb_vs_complex_maxdev the backbone was refused ON, which
                # is the one number a reader needs to see here.
                **exc.fields,
            }
        ]
    write_tsv(args.out_dir / f"{name}.tsv", header, rows)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
