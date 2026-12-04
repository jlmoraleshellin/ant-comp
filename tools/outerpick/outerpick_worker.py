#!/usr/bin/env python3
"""
Pick, per design, the residue of one protomer of a Cn-symmetric assembly that points
most radially OUTWARD from the symmetry axis, inside a region the caller supplies. The
per-array-task step of the outerpick tool; interpretation, traps and how to read the
columns: .claude/skills/outerpick/SKILL.md.

PREMISE. ONE structure per design holding the FULL cyclic assembly (every protomer,
one file), a protomer chain (``--chain``) whose residues are the candidates, and a
region of that chain (the per-design value arrives in the task file) to search. The
worker

  1. finds the polymer chains (chains holding at least one amino acid) and requires
     them to be the SAME molecule: equal length and equal sequence, or an error naming
     the offending chain;
  2. FITS the symmetry from the file alone. Each other chain is superposed on
     ``--chain`` (Kabsch on CA, paired by position in the chain); each superposition is
     a rotation whose axis, angle and fixed point are read off. Nothing is assumed: the
     order is the number of chains, the axis need not be z, need not pass through the
     origin, and the chain letters are whatever the file has. The fit is ACCEPTED only
     if (a) the axes of all operators agree, (b) every angle is a multiple of 360/n and
     the n-1 chains take n-1 DISTINCT multiples, and (c) ``fit_rmsd`` is within
     ``--max-fit-rmsd``. ``fit_rmsd`` is computed over the n-1 NON-reference chains, each
     compared with the image of ``--chain`` that the fitted axis and its own step
     generate; the reference chain is the image source and contributes nothing. On a
     failure of the step set (b) those images use the wrong steps, so ``fit_rmsd`` is
     not comparable on such a row. For n = 2 there is ONE operator, so ``axis_dev`` is 0
     by construction and acceptance rests on ``angle_dev`` and ``fit_rmsd``. Anything
     else, including one chain (n = 1) and a dihedral, is an ``error:`` row;
  3. ranks the region's residues by the PERPENDICULAR DISTANCE OF THEIR CA FROM THE
     FITTED AXIS, descending, and takes the top ``--n-hotspots`` subject to
     ``--min-sep`` (minimum separation, in residues along the chain, between two
     chosen hotspots; greedy in rank order).

"Outside" means ONLY this: radially outward from the Cn axis. There is no reachability
gate, no exposure or clash test and no linker-length logic. CA is the ranking atom.

Region frame. ``--region`` is in the assembly file's AUTH numbering by default
(``--region-frame auth``); ``--region-frame pos1`` reads it as 1-based positions along
the chain in file order (the frame of a mutate or hisbond position column). The frame is
echoed as ``region_frame``, and ``chain_n_res`` / ``chain_res_first`` / ``chain_res_last``
make a shifted region visible. ``region_arg`` is the template verbatim and
``region_lineage_depth`` says how far up the lineage its islands were found.

Positions. ``hotspot<k>_res_id`` is the residue number AS THE FILE WRITES IT (PDB
columns 23-26, or mmCIF ``auth_seq_id``); ``hotspot<k>_pos1`` is the 1-based position
along the chain in FILE ORDER counting amino acids only (hisbond / hbcheck's
convention); ``hotspot<k>_label_seq_id`` is the mmCIF ``label_seq_id`` (NA for a PDB
file). rfd4proteina condition specs use label_seq_id, not auth. A chain carrying an
insertion code is refused: an integer residue number would not identify a residue.

Handles on the monomer the design tool receives: ``hotspot<k>_flank`` is the one-letter
motif of the chain from the pick minus 2 to the pick plus 2 (the pick in the middle,
'-' past a terminus), compared with the monomer's own sequence; ``hotspot<k>_bfactor`` is
the CA B-factor (pLDDT only for AF3-style files) and ``hotspot<k>_is_terminal`` flags the first
and last residue of the chain, since the farthest CA is often a frayed end or a
low-confidence loop. ``hotspot1_radius_runner_up`` / ``_margin`` give the best region
residue that was not picked (ignoring --min-sep) and the gap to it.

Error rows. Every error is data (``status`` starting ``error:``), never a failed task.
The hotspot columns and ``sym_order`` are NA on EVERY error row. The trust columns that
were measured before the failure (n_chains, fit_rmsd, axis_dev, angle_dev) stay,
because they are what names the failure (a dihedral reads axis_dev of tens of degrees);
axis_dir / axis_point are kept only when the symmetry fit was accepted. NA is never 0.

WHAT THE TABLE GETS. This worker's per-design raw TSV keeps every diagnostic field
described here (fit numbers, axis, positions, flank, radius, ...): that is disk output
for a worker to read when verifying a leaf. collect_outerpick.py writes ONLY ``status``
and ``hotspot<k>_res_id`` into the table and trusts them; a failed gate's
measured numbers survive in the status text of the error row and in these TSVs.

Usage (standalone, one task file of ``name<TAB>structure<TAB>region`` lines):
    python outerpick_worker.py --task-file task_0.tsv --n-designs 3 \\
        --chain A --out-dir out/
"""

import argparse
import csv
import math
import re
import sys
import time
from dataclasses import dataclass, field
from pathlib import Path

import gemmi
import numpy as np

# Defaults, shared with run_outerpick.py (which imports them) so the two never drift.
DEFAULT_N_HOTSPOTS = 1
# Minimum separation between chosen hotspots, residues along the chain. 4 is a
# CONVENTION, not a derived number: an alpha helix turns every ~3.6 residues, so two
# hotspots 4 apart sit about one turn apart on the same face and 1-3 apart sit within
# a turn of each other and steer the same patch. Irrelevant for --n-hotspots 1.
DEFAULT_MIN_SEP = 4
# Symmetry-fit tolerances. Exact SYNTHETIC assemblies read 0.0007-0.0012 A (real output unmeasured); a
# prediction of an oligomer is looser. These are gates, not claims: the measured values
# are columns, so a looser run can be re-read afterwards.
DEFAULT_MAX_FIT_RMSD = 1.0  # A, CA of the whole assembly vs the ideal Cn
DEFAULT_MAX_AXIS_DEV = 2.0  # deg, worst operator axis vs the common axis
DEFAULT_MAX_ANGLE_DEV = 2.0  # deg, worst operator angle vs the nearest multiple of 360/n

# A superposition rotation below this is "the chain sits on --chain": its axis is
# undefined and a Cn assembly cannot contain two coincident protomers.
COINCIDENT_DEG = 1.0
# Refuse a region range wider than this before enumerating it.
MAX_RANGE_WIDTH = 1_000_000

NA = ""  # the TSV spelling of NA (empty cell)
TRUST_FIRST = [
    "input_format",
    "chain",
    "region",
    "region_arg",
    "region_frame",
    "region_lineage_depth",
    "n_hotspots",
    "min_sep",
    "chain_n_res",
    "chain_res_first",
    "chain_res_last",
    "n_chains",
    "sym_order",
    "axis_dir_x",
    "axis_dir_y",
    "axis_dir_z",
    "axis_point_x",
    "axis_point_y",
    "axis_point_z",
    "fit_rmsd",
    "axis_dev",
    "angle_dev",
    "region_n_res",
]
HOTSPOT_FIELDS = [
    "res_id",
    "pos1",
    "resname",
    "flank",
    "radius",
    "bfactor",
    "is_terminal",
    "label_seq_id",
]
# Only hotspot1 carries these: how close the best REGION residue that was not picked is,
# ignoring --min-sep (the sharpness of the crest at residue resolution).
HOTSPOT1_EXTRA = ["radius_runner_up", "radius_margin"]
FLANK_HALF = 2  # residues either side of the pick in hotspot<k>_flank
REGION_FRAMES = ("auth", "pos1")
DEFAULT_REGION_FRAME = "auth"
UNSET = "-"  # a task-file cell is never empty: this marks "none" / "unresolved"


def hotspot_columns(n_hotspots: int) -> list[str]:
    cols = [f"hotspot{k}_{f}" for k in range(1, n_hotspots + 1) for f in HOTSPOT_FIELDS]
    return cols + [f"hotspot1_{f}" for f in HOTSPOT1_EXTRA]


def result_columns(n_hotspots: int) -> list[str]:
    """Bare column names of the per-design TSV (after ``name``, ``status``), in the
    order the skill documents them: trust columns first, then the hotspots."""
    return TRUST_FIRST + hotspot_columns(n_hotspots) + ["seconds"]


class OuterpickError(Exception):
    """A premise failure of one design: becomes an ``error:`` row, never a crash."""


# ---------------------------------------------------------------------------
# Region language
# ---------------------------------------------------------------------------

_RANGE = re.compile(r"^(-?\d+)(?:-(-?\d+))?$")


def parse_region(text: str) -> list[tuple[int, int]]:
    """``'22-47,60-80,90'`` -> ``[(22, 47), (60, 80), (90, 90)]``, in FILE numbering.

    A bound may be negative (``-5-10``, ``-5--2``). Whitespace is tolerated; an empty
    region, an empty fragment, a reversed range or any other token is an error.
    """
    if text is None or not str(text).strip():
        raise ValueError("--region is empty")
    ranges: list[tuple[int, int]] = []
    for raw in str(text).split(","):
        token = raw.strip().replace(" ", "")
        match = _RANGE.match(token)
        if not match:
            raise ValueError(
                f"region fragment {raw.strip()!r} is not 'N' or 'LO-HI' (integers, "
                f"comma-separated; got region {text!r})"
            )
        lo = int(match.group(1))
        hi = int(match.group(2)) if match.group(2) is not None else lo
        if hi < lo:
            raise ValueError(f"region range {token!r} runs backwards ({lo} > {hi})")
        ranges.append((lo, hi))
    return ranges


def format_region(ranges: list[tuple[int, int]]) -> str:
    return ",".join(f"{lo}-{hi}" if hi != lo else f"{lo}" for lo, hi in ranges)


# ---------------------------------------------------------------------------
# Structure
# ---------------------------------------------------------------------------


@dataclass
class Protomer:
    """One polymer chain reduced to what the symmetry fit and the ranking need."""

    name: str
    resnums: list[int]  # file residue number, amino acids only, file order
    icodes: list[str]
    resnames: list[str]
    tokens: list[str]  # one-letter code, or the residue name when unknown
    label_seq: list[int | None]  # mmCIF label_seq_id (None in a PDB file)
    letters: list[str]  # always one character: one-letter code, 'X' when unknown
    bfac: list[float]  # B-factor of the CA (pLDDT only in AF3-style files)
    ca: np.ndarray = field(default_factory=lambda: np.zeros((0, 3)))  # (L, 3)

    @property
    def n_res(self) -> int:
        return len(self.resnums)


def _info(res: gemmi.Residue):
    return gemmi.find_tabulated_residue(res.name)


def _is_amino_acid(res: gemmi.Residue) -> bool:
    info = _info(res)
    return bool(info and info.is_amino_acid())


def _is_nucleic_acid(res: gemmi.Residue) -> bool:
    info = _info(res)
    return bool(info and info.is_nucleic_acid())


def _letter(res: gemmi.Residue) -> str:
    info = _info(res)
    code = (info.one_letter_code if info else "").upper()
    return code if len(code) == 1 and code.isalpha() else "X"


def _token(res: gemmi.Residue) -> str:
    info = _info(res)
    code = (info.one_letter_code if info else "").upper()
    return code if code.isalpha() else res.name


def is_cif_path(path: Path) -> bool:
    name = path.name.lower()
    for suffix in (".gz",):
        if name.endswith(suffix):
            name = name[: -len(suffix)]
    return name.endswith((".cif", ".mmcif"))


def refuse_repeated_residues(st: gemmi.Structure, src: str) -> None:
    """Refuse a chain that holds the same residue number twice. Must run BEFORE
    ``remove_alternative_conformations()``: gemmi merges two blocks that share a chain
    ID into one chain, and the altloc filter then silently DISCARDS the duplicates, so
    by the time anything is measured the chain looks clean (measured by trifuse, which
    carries the same guard, on gemmi 0.7.5)."""
    for model in st:
        for chain in model:
            # Amino acids only: a ligand or water chain may legitimately reuse numbers.
            keys = [(r.seqid.num, r.seqid.icode.strip()) for r in chain if _is_amino_acid(r)]
            repeated = sorted({k for k in keys if keys.count(k) > 1})
            if repeated:
                labels = ",".join(f"{n}{i}" for n, i in repeated[:6])
                raise OuterpickError(
                    f"chain {chain.name!r} repeats {len(repeated)} residue number(s) "
                    f"({labels}{', ...' if len(repeated) > 6 else ''}): a chain ID "
                    f"used twice in the file (gemmi merges the blocks). Re-letter the "
                    f"chains first; the symmetry fit and every position would "
                    f"otherwise be silently wrong"
                )


def load_structure(path: Path) -> gemmi.Structure:
    if not path.exists():
        raise OuterpickError(f"structure missing: {path}")
    try:
        st = gemmi.read_structure(str(path))
    except Exception as exc:  # gemmi raises RuntimeError / ValueError on bad input
        raise OuterpickError(f"cannot read {path.name}: {exc}") from exc
    if len(st) == 0:
        raise OuterpickError(f"no model in {path.name}")
    if len(st) > 1:
        raise OuterpickError(
            f"{path.name} holds {len(st)} models; outerpick reads one assembly per file"
        )
    st.setup_entities()
    refuse_repeated_residues(st, path.name)
    st.remove_alternative_conformations()
    st.remove_hydrogens()
    st.remove_waters()
    return st


def read_protomers(st: gemmi.Structure, src: str) -> list[Protomer]:
    """Every polymer (amino-acid) chain of the first model, in FILE ORDER. A chain with
    no amino acid is ignored (ligand, ion) unless it is a nucleic acid, which a protein
    Cn assembly does not contain: that is an error naming it."""
    model = st[0]
    out: list[Protomer] = []
    seen: set[str] = set()
    for chain in model:
        if chain.name in seen:
            raise OuterpickError(f"chain {chain.name!r} appears twice in {src}")
        seen.add(chain.name)
        aa = [r for r in chain if _is_amino_acid(r)]
        if not aa:
            if any(_is_nucleic_acid(r) for r in chain):
                raise OuterpickError(
                    f"chain {chain.name!r} is a nucleic acid; outerpick fits protein "
                    f"Cn assemblies only"
                )
            continue
        missing_ca = [r.seqid.num for r in aa if r.find_atom("CA", "*") is None]
        if missing_ca:
            raise OuterpickError(
                f"chain {chain.name!r}: {len(missing_ca)} residue(s) have no CA "
                f"(e.g. {missing_ca[:5]}); the axis fit and the ranking both need CA"
            )
        out.append(
            Protomer(
                name=chain.name,
                resnums=[r.seqid.num for r in aa],
                icodes=[r.seqid.icode.strip() for r in aa],
                resnames=[r.name for r in aa],
                tokens=[_token(r) for r in aa],
                letters=[_letter(r) for r in aa],
                bfac=[float(r.find_atom("CA", "*").b_iso) for r in aa],
                label_seq=[
                    (int(r.label_seq) if r.label_seq is not None else None) for r in aa
                ],
                ca=np.asarray(
                    [r.find_atom("CA", "*").pos.tolist() for r in aa], dtype=float
                ),
            )
        )
    return out


def require_same_molecule(ref: Protomer, others: list[Protomer]) -> None:
    for other in others:
        if other.n_res != ref.n_res:
            raise OuterpickError(
                f"chain {other.name!r} has {other.n_res} residues but --chain "
                f"{ref.name!r} has {ref.n_res}: the polymer chains are not the same "
                f"molecule, so this is not a homo-oligomer"
            )
        if other.tokens != ref.tokens:
            first = next(i for i, (a, b) in enumerate(zip(ref.tokens, other.tokens)) if a != b)
            raise OuterpickError(
                f"chain {other.name!r} differs in sequence from --chain {ref.name!r} "
                f"(first difference at position {first + 1}: {ref.tokens[first]} vs "
                f"{other.tokens[first]}): the polymer chains are not the same molecule"
            )


# ---------------------------------------------------------------------------
# Symmetry fit
# ---------------------------------------------------------------------------


def kabsch(p: np.ndarray, q: np.ndarray) -> tuple[np.ndarray, np.ndarray, float]:
    """Rigid superposition of ``p`` onto ``q`` (both (N, 3), paired): ``q ~ p @ rot.T +
    trans``. Reflections are excluded. Returns ``(rot, trans, rmsd)``."""
    if p.shape != q.shape or p.shape[0] < 3:
        raise OuterpickError(f"need >= 3 paired CA for a superposition, got {p.shape[0]}")
    pm, qm = p.mean(axis=0), q.mean(axis=0)
    pc, qc = p - pm, q - qm
    u, _, vt = np.linalg.svd(pc.T @ qc)
    d = np.sign(np.linalg.det(vt.T @ u.T))
    rot = vt.T @ np.diag([1.0, 1.0, d]) @ u.T
    trans = qm - rot @ pm
    rmsd = float(np.sqrt((((pc @ rot.T) - qc) ** 2).sum(axis=1).mean()))
    return rot, trans, rmsd


def rotation_about(axis: np.ndarray, degrees: float) -> np.ndarray:
    """Right-handed rotation matrix about the unit ``axis`` by ``degrees`` (Rodrigues)."""
    a = axis / np.linalg.norm(axis)
    c, s = math.cos(math.radians(degrees)), math.sin(math.radians(degrees))
    k = np.array([[0.0, -a[2], a[1]], [a[2], 0.0, -a[0]], [-a[1], a[0], 0.0]])
    return np.eye(3) * c + s * k + (1.0 - c) * np.outer(a, a)


def _axis_of(rot: np.ndarray) -> np.ndarray:
    """Unit axis of a rotation, sign arbitrary: the eigenvector of the symmetric part
    (R + R^T)/2 = cos(t) I + (1 - cos(t)) a a^T with the largest eigenvalue. Unlike the
    antisymmetric-part formula it stays well defined at 180 degrees (a C2 operator)."""
    vals, vecs = np.linalg.eigh((rot + rot.T) / 2.0)
    return vecs[:, int(np.argmax(vals))]


def _unsigned_angle(rot: np.ndarray) -> float:
    cos = float(np.clip((np.trace(rot) - 1.0) / 2.0, -1.0, 1.0))
    return math.degrees(math.acos(cos))


def _signed_angle(rot: np.ndarray, axis: np.ndarray) -> float:
    """Angle of ``rot`` about the unit ``axis`` in [0, 360). The antisymmetric part of a
    rotation is sin(t) * axis, so its projection on ``axis`` is sin(t)."""
    w = 0.5 * np.array(
        [rot[2, 1] - rot[1, 2], rot[0, 2] - rot[2, 0], rot[1, 0] - rot[0, 1]]
    )
    s = float(axis @ w)
    c = float((np.trace(rot) - 1.0) / 2.0)
    return math.degrees(math.atan2(s, c)) % 360.0


@dataclass
class CnFit:
    n: int
    accepted: bool = False
    problems: list[str] = field(default_factory=list)
    axis: np.ndarray | None = None  # unit direction (sign: largest component positive)
    point: np.ndarray | None = None  # the axis point closest to the CA centroid
    rmsd: float | None = None  # CA of the assembly vs the ideal Cn about the axis
    axis_dev: float | None = None  # worst angle between an operator axis and the axis
    angle_dev: float | None = None  # worst |angle - nearest multiple of 360/n|


def fit_cn(
    ref: Protomer,
    others: list[Protomer],
    max_rmsd: float,
    max_axis_dev: float,
    max_angle_dev: float,
) -> CnFit:
    n = len(others) + 1
    fit = CnFit(n=n)
    if n < 2:
        fit.problems.append(
            "only one polymer chain: a Cn assembly needs at least two protomers "
            "(this is a monomer, not an assembly)"
        )
        return fit
    step = 360.0 / n

    # Work about the CA centroid of the whole assembly: an exact Cn has it ON the axis,
    # and a structure far from the origin would otherwise feed lever-arm noise into
    # the fixed-point solve.
    centre = np.concatenate([ref.ca] + [o.ca for o in others]).mean(axis=0)
    p0 = ref.ca - centre
    ops: list[tuple[np.ndarray, np.ndarray]] = []
    for other in others:
        rot, trans, _ = kabsch(p0, other.ca - centre)
        ops.append((rot, trans))

    unsigned = [_unsigned_angle(rot) for rot, _ in ops]
    for other, ang in zip(others, unsigned):
        if ang < COINCIDENT_DEG:
            fit.problems.append(
                f"chain {other.name!r} superposes on --chain {ref.name!r} with a "
                f"rotation of {ang:.2f} deg: two protomers share one position, so "
                f"there is no symmetry axis"
            )
    if fit.problems:
        return fit

    axes = [_axis_of(rot) for rot, _ in ops]
    # Common axis: the sign-free principal direction of the operator axes.
    scatter = sum(np.outer(a, a) for a in axes)
    vals, vecs = np.linalg.eigh(scatter)
    u = vecs[:, int(np.argmax(vals))]
    if u[int(np.argmax(np.abs(u)))] < 0:
        u = -u
    fit.axis = u
    fit.axis_dev = max(
        math.degrees(math.acos(float(np.clip(abs(a @ u), 0.0, 1.0)))) for a in axes
    )

    angles = [_signed_angle(rot, u) for rot, _ in ops]
    ks_raw = [int(round(t / step)) for t in angles]
    fit.angle_dev = max(abs(t - k * step) for t, k in zip(angles, ks_raw))
    ks = [k % n for k in ks_raw]
    if sorted(ks) != list(range(1, n)):
        fit.problems.append(
            f"the {n - 1} other chains take rotation steps {sorted(ks)} of 360/{n} = "
            f"{step:.2f} deg instead of each of 1..{n - 1} once: the chains are not "
            f"the {n} images of one protomer under a C{n}"
        )

    # Axis point: every operator fixes the axis line, (I - R) x = t. Solve all of them
    # together, pinning the component along the axis to the centroid's.
    rows = [np.eye(3) - rot for rot, _ in ops] + [u[None, :]]
    rhs = [trans for _, trans in ops] + [np.zeros(1)]
    sol, *_ = np.linalg.lstsq(np.vstack(rows), np.concatenate(rhs), rcond=None)
    point = sol  # in the centred frame

    # Ideal Cn about (u, point): each chain predicted from --chain by its own step.
    sq = 0.0
    count = 0
    for other, k in zip(others, ks):
        rot_k = rotation_about(u, k * step)
        pred = (p0 - point) @ rot_k.T + point
        diff = pred - (other.ca - centre)
        sq += float((diff * diff).sum())
        count += diff.shape[0]
    fit.rmsd = math.sqrt(sq / count)
    fit.point = point + centre

    if fit.rmsd > max_rmsd:
        fit.problems.append(
            f"CA of the assembly sit {fit.rmsd:.2f} A from the ideal C{n} about the "
            f"fitted axis (limit {max_rmsd:g} A): not a symmetric assembly"
        )
    if fit.axis_dev > max_axis_dev:
        fit.problems.append(
            f"the superposition axes disagree by up to {fit.axis_dev:.2f} deg (limit "
            f"{max_axis_dev:g}): not one rotation axis (a dihedral or an asymmetric "
            f"arrangement)"
        )
    if fit.angle_dev > max_angle_dev:
        fit.problems.append(
            f"the rotation angles are up to {fit.angle_dev:.2f} deg from multiples of "
            f"{step:.2f} (limit {max_angle_dev:g}): not a C{n}"
        )
    fit.accepted = not fit.problems
    return fit


# ---------------------------------------------------------------------------
# Region and ranking
# ---------------------------------------------------------------------------


def region_positions(
    ref: Protomer, ranges: list[tuple[int, int]], frame: str = DEFAULT_REGION_FRAME
) -> list[int]:
    """0-based positions (file order) of the region's residues in ``ref``.

    ``frame='auth'``: the ranges are FILE residue numbers (PDB residue numbers / mmCIF
    auth_seq_id). ``frame='pos1'``: the ranges are 1-based POSITIONS along the chain in
    file order (what mutate or hisbond position columns hold). Every number of every
    range must name a residue of the chain: a gap is an error, never a smaller region.
    """
    if frame not in REGION_FRAMES:
        raise OuterpickError(f"--region-frame must be one of {REGION_FRAMES}, got {frame!r}")
    if any(code for code in ref.icodes):
        raise OuterpickError(
            f"chain {ref.name!r} has insertion codes: an integer residue number does "
            f"not identify a residue there, and --region cannot be applied"
        )
    if frame == "auth":
        index = {num: i for i, num in enumerate(ref.resnums)}
        span = f"the chain's file numbering runs {ref.resnums[0]}..{ref.resnums[-1]} over {ref.n_res} residues"
    else:
        index = {pos: pos - 1 for pos in range(1, ref.n_res + 1)}
        span = f"the chain has positions 1..{ref.n_res}"
    chosen: set[int] = set()
    for lo, hi in ranges:
        if hi - lo + 1 > MAX_RANGE_WIDTH:
            raise OuterpickError(f"region range {lo}-{hi} is implausibly wide")
        absent = [num for num in range(lo, hi + 1) if num not in index]
        if absent:
            raise OuterpickError(
                f"region {lo}-{hi} ({frame} frame) names {len(absent)} residue(s) chain "
                f"{ref.name!r} does not have (e.g. {absent[:6]}); {span}"
            )
        chosen.update(index[num] for num in range(lo, hi + 1))
    return sorted(chosen)


def radial_distances(xyz: np.ndarray, axis: np.ndarray, point: np.ndarray) -> np.ndarray:
    """Perpendicular distance of each row of ``xyz`` from the line ``point + s*axis``."""
    rel = xyz - point
    along = rel @ axis
    perp = rel - np.outer(along, axis)
    return np.sqrt((perp * perp).sum(axis=1))


def pick_hotspots(
    positions: list[int], radius: np.ndarray, n_hotspots: int, min_sep: int
) -> list[int]:
    """Greedy: residues by radius descending (ties: lower position first), each kept
    only if it lies >= ``min_sep`` positions from every one already kept."""
    order = sorted(positions, key=lambda i: (-float(radius[i]), i))
    chosen: list[int] = []
    for i in order:
        if all(abs(i - j) >= min_sep for j in chosen):
            chosen.append(i)
            if len(chosen) == n_hotspots:
                break
    return chosen


# ---------------------------------------------------------------------------
# One design
# ---------------------------------------------------------------------------


def _fmt(value: float, digits: int) -> str:
    return f"{value:.{digits}f}"


def na_row(n_hotspots: int) -> dict[str, str]:
    return {c: NA for c in result_columns(n_hotspots)}


def flank_motif(ref: Protomer, i: int) -> str:
    """The one-letter motif of the chain from i-FLANK_HALF to i+FLANK_HALF, the pick in
    the middle; '-' pads past either terminus. Read from the file's own chain, so it
    can be compared with the monomer sequence the design tool receives."""
    return "".join(
        ref.letters[j] if 0 <= j < ref.n_res else "-"
        for j in range(i - FLANK_HALF, i + FLANK_HALF + 1)
    )


def measure(
    src: Path,
    region_text: str,
    chain: str,
    n_hotspots: int,
    min_sep: int,
    max_fit_rmsd: float,
    max_axis_dev: float,
    max_angle_dev: float,
    region_frame: str = DEFAULT_REGION_FRAME,
    region_arg: str = UNSET,
    region_depth: str = UNSET,
    region_error: str = UNSET,
) -> dict[str, str]:
    """One design -> one TSV row (dict of bare column -> text, ``status`` included).
    Raises nothing for a premise failure: returns an ``error:`` row carrying whichever
    trust columns were measured. ``region_error`` is the submit-time failure to resolve
    the region ('-' when there was none): it becomes this design's error row."""
    row = na_row(n_hotspots)
    row["status"] = "OK"
    row["chain"] = chain
    row["n_hotspots"] = str(n_hotspots)
    row["min_sep"] = str(min_sep)
    row["region_frame"] = region_frame
    row["input_format"] = "cif" if is_cif_path(src) else "pdb"
    if region_arg != UNSET:
        row["region_arg"] = region_arg
    if region_depth != UNSET:
        row["region_lineage_depth"] = region_depth
    try:
        if region_error != UNSET:
            raise OuterpickError(f"could not resolve --region {region_arg!r}: {region_error}")
        if region_frame not in REGION_FRAMES:
            raise OuterpickError(f"--region-frame must be one of {REGION_FRAMES}, got {region_frame!r}")
        ranges = parse_region(region_text)
        row["region"] = format_region(ranges)
        st = load_structure(src)
        protomers = read_protomers(st, src.name)
        row["n_chains"] = str(len(protomers))
        names = [p.name for p in protomers]
        if chain not in names:
            raise OuterpickError(
                f"--chain {chain!r} is not a polymer chain of the file (polymer "
                f"chains: {', '.join(names) or 'none'})"
            )
        ref = next(p for p in protomers if p.name == chain)
        others = [p for p in protomers if p.name != chain]
        # Where the chain's numbering sits, so a shifted region is visible in the table.
        row["chain_n_res"] = str(ref.n_res)
        row["chain_res_first"] = str(ref.resnums[0])
        row["chain_res_last"] = str(ref.resnums[-1])
        if not others:
            raise OuterpickError(
                f"only one polymer chain ({chain!r}): a Cn assembly needs at least two "
                f"protomers in the file (this looks like a monomer)"
            )
        require_same_molecule(ref, others)

        fit = fit_cn(ref, others, max_fit_rmsd, max_axis_dev, max_angle_dev)
        # Trust metrics are written whichever way the fit went: they diagnose it.
        if fit.rmsd is not None:
            row["fit_rmsd"] = _fmt(fit.rmsd, 4)
        if fit.axis_dev is not None:
            row["axis_dev"] = _fmt(fit.axis_dev, 4)
        if fit.angle_dev is not None:
            row["angle_dev"] = _fmt(fit.angle_dev, 4)
        if not fit.accepted:
            raise OuterpickError("; ".join(fit.problems))
        assert fit.axis is not None and fit.point is not None
        row["sym_order"] = str(fit.n)
        for axis_name, value in zip("xyz", fit.axis):
            row[f"axis_dir_{axis_name}"] = _fmt(float(value), 6)
        for axis_name, value in zip("xyz", fit.point):
            row[f"axis_point_{axis_name}"] = _fmt(float(value), 4)

        positions = region_positions(ref, ranges, region_frame)
        row["region_n_res"] = str(len(positions))
        radius = radial_distances(ref.ca, fit.axis, fit.point)
        picks = pick_hotspots(positions, radius, n_hotspots, min_sep)
        if len(picks) < n_hotspots:
            raise OuterpickError(
                f"only {len(picks)} of {n_hotspots} requested hotspots fit in the "
                f"{len(positions)}-residue region with --min-sep {min_sep}"
            )
        _check_picks(picks, positions, radius, min_sep)
        if row["input_format"] == "cif":
            lacking = [ref.resnums[i] for i in picks if ref.label_seq[i] is None]
            if lacking:
                raise OuterpickError(
                    f"the mmCIF has no label_seq_id for picked residue(s) {lacking}"
                )
        for k, i in enumerate(picks, start=1):
            row[f"hotspot{k}_res_id"] = str(ref.resnums[i])
            row[f"hotspot{k}_pos1"] = str(i + 1)
            row[f"hotspot{k}_resname"] = ref.resnames[i]
            row[f"hotspot{k}_flank"] = flank_motif(ref, i)
            row[f"hotspot{k}_radius"] = _fmt(float(radius[i]), 3)
            row[f"hotspot{k}_bfactor"] = _fmt(ref.bfac[i], 2)
            row[f"hotspot{k}_is_terminal"] = str(i == 0 or i == ref.n_res - 1)
            if row["input_format"] == "cif":
                row[f"hotspot{k}_label_seq_id"] = str(ref.label_seq[i])
        # Best REGION residue that was not picked, --min-sep ignored: a near-tie says
        # the crest is sharp. NA (not 0) when the region holds only the pick.
        others_r = [float(radius[j]) for j in positions if j != picks[0]]
        if others_r:
            row["hotspot1_radius_runner_up"] = _fmt(max(others_r), 3)
            row["hotspot1_radius_margin"] = _fmt(float(radius[picks[0]]) - max(others_r), 3)
    except Exception as exc:  # noqa: BLE001 - every failure of one design is data
        # Keep every trust column measured BEFORE the failure (they diagnose it). The
        # hotspot columns are NA. sym_order / axis_dir / axis_point were only written
        # after the symmetry fit was ACCEPTED, so they are NA unless the failure came
        # later (an absent region, too few hotspots), where they are still true.
        failed = na_row(n_hotspots)
        for col in TRUST_FIRST:
            failed[col] = row[col]
        expected = isinstance(exc, (OuterpickError, ValueError))
        failed["status"] = "error: " + (
            str(exc) if expected else f"unexpected {type(exc).__name__}: {exc}"
        )
        return failed
    return row


def _check_picks(
    picks: list[int], positions: list[int], radius: np.ndarray, min_sep: int
) -> None:
    """Self-consistency of the selection (NOT an independent check of the radii): every
    pick is in the region, radii never increase down the list, and the separation
    holds pairwise."""
    inside = set(positions)
    if not all(i in inside for i in picks):
        raise OuterpickError("internal: a pick lies outside the region")
    radii = [float(radius[i]) for i in picks]
    if any(b > a + 1e-9 for a, b in zip(radii, radii[1:])):
        raise OuterpickError("internal: hotspot radii are not non-increasing")
    for a in range(len(picks)):
        for b in range(a + 1, len(picks)):
            if abs(picks[a] - picks[b]) < min_sep:
                raise OuterpickError("internal: --min-sep violated")


# ---------------------------------------------------------------------------
# Task driver
# ---------------------------------------------------------------------------


def read_task_file(path: Path, expect: int) -> list[tuple[str, ...]]:
    """``name, structure, region, region_arg, region_lineage_depth, region_error`` per
    design (tab-separated, no empty cell: '-' marks none / unresolved); the count must
    match the manifest line's, so a half-visible task file is a named failure and not a
    short run."""
    designs: list[tuple[str, ...]] = []
    with open(path) as handle:
        for lineno, line in enumerate(handle, start=1):
            line = line.rstrip("\n")
            if not line.strip():
                continue
            fields = line.split("\t")
            if len(fields) != 6 or not all(f.strip() for f in fields):
                raise SystemExit(
                    f"FATAL: {path} line {lineno} should have 6 non-empty tab-separated "
                    f"fields (name, structure, region, region_arg, region_lineage_depth, "
                    f"region_error), got {line!r}"
                )
            designs.append(tuple(fields))
    if len(designs) != expect:
        raise SystemExit(
            f"FATAL: {path} holds {len(designs)} design(s) but the manifest line said "
            f"{expect}: refusing to run a partial task"
        )
    return designs


def write_result(out_dir: Path, name: str, row: dict[str, str], n_hotspots: int) -> None:
    columns = ["name", "status"] + result_columns(n_hotspots)
    path = out_dir / f"{name}.tsv"
    tmp = out_dir / f".{name}.tsv.tmp"
    with open(tmp, "w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(columns)
        writer.writerow([name] + [row.get(c, NA) for c in columns[1:]])
    tmp.replace(path)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--task-file", type=Path, required=True)
    parser.add_argument("--n-designs", type=int, required=True)
    parser.add_argument("--chain", required=True)
    parser.add_argument("--n-hotspots", type=int, default=DEFAULT_N_HOTSPOTS)
    parser.add_argument("--min-sep", type=int, default=DEFAULT_MIN_SEP)
    parser.add_argument("--max-fit-rmsd", type=float, default=DEFAULT_MAX_FIT_RMSD)
    parser.add_argument("--max-axis-dev", type=float, default=DEFAULT_MAX_AXIS_DEV)
    parser.add_argument("--max-angle-dev", type=float, default=DEFAULT_MAX_ANGLE_DEV)
    parser.add_argument("--region-frame", choices=REGION_FRAMES, default=DEFAULT_REGION_FRAME)
    parser.add_argument("--out-dir", type=Path, required=True)
    args = parser.parse_args(argv)

    designs = read_task_file(args.task_file, args.n_designs)
    args.out_dir.mkdir(parents=True, exist_ok=True)
    n_ok = 0
    for name, structure, region, region_arg, region_depth, region_error in designs:
        t0 = time.time()
        try:
            row = measure(
                Path(structure),
                region,
                args.chain,
                args.n_hotspots,
                args.min_sep,
                args.max_fit_rmsd,
                args.max_axis_dev,
                args.max_angle_dev,
                args.region_frame,
                region_arg,
                region_depth,
                region_error,
            )
        except Exception as exc:  # backstop: measure() already turns failures into rows
            row = na_row(args.n_hotspots)
            row["status"] = f"error: unexpected {type(exc).__name__}: {exc}"
        row["seconds"] = _fmt(time.time() - t0, 3)
        n_ok += row["status"] == "OK"
        write_result(args.out_dir, name, row, args.n_hotspots)
    print(f"outerpick: {n_ok}/{len(designs)} designs OK", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
