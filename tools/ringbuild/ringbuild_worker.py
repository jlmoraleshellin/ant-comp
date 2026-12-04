#!/usr/bin/env python3
"""
Extend one chain "repeat | linker | repeat" cut out of a cyclic (Cn) complex into a chain
of ``--repeats-per-chain`` repeats, and write the whole ring made of such chains, IN THE
FRAME OF THE ORIGINAL COMPLEX. The per-array-task step of the ringbuild tool;
interpretation, traps and how to read the outputs: .claude/skills/ringbuild/SKILL.md.

PREMISE. Every design was cut from a proper Cn complex (the REFERENCE, ``--ref-col``:
every protomer, one file). The design is ONE polymer chain (``--chain``, default A) laid
out, in FILE ORDER and counting amino acids only, as

    R_a (positions 1..W) | linker (W+1 .. n-(W-d)) | R_b (the last W-d positions)

where W = ``--repeat-length`` and d = ``--skip-first``: R_a is the first repeat, cut from
reference chain 1 (``--ref-chains``, default A,B: the first of the two); R_b lacks the
first d residues of the repeat because the generator's linker replaced them, and was cut
from reference chain 2, at its positions d+1..W. The reference's two chains must be
NEIGHBOURS in the ring. The N of the ring is the number of chains of the reference,
never inferred. Cyclic (Cn) only. Other chains, ligands, waters and hydrogens of either
file are ignored and NOT written; a residue of the design chain (or of a reference
chain) that is neither an amino acid nor water is an ERROR ROW (it would shift every
later position).

POSITIONS are always 1-based positions along a chain in file order, amino acids only. No
auth or label numbering is read anywhere.

ALGORITHM (per design)
  1. Read the design chain (CA on every residue, one model) and segment it from W, d and
     the chain length n; the linker length n - 2W + d must be >= 1 and, when
     ``--linker-length`` is given, equal to it (an exact check of d: W is already caught
     by the reference chain length). Without it the row records
     ``linker_check=not_checked``.
  2. Read the reference: its polymer chains must be the SAME molecule (equal length and
     sequence); N = their number. Both ``--ref-chains`` must exist and have length W
     (an independent check of W). FIT the exact Cn from the reference alone (outerpick's
     machinery): axis line, per-chain signed angle in multiples of 360/N; gates
     ``--max-ref-rmsd``, ``--max-axis-dev``, ``--max-angle-dev``. Chain 2 must be one step
     from chain 1 (k = +1 or -1 mod N, else an error row): k sets the sign of the step S, a
     rotation by +-360/N about the reference axis taking chain 1 to chain 2.
  3. PLACE THE DESIGN in the reference frame: ONE joint rigid Kabsch (CA, no reflection)
     of the design onto the reference, R_a to chain 1 at 1..W and R_b to chain 2 at
     d+1..W (2W-d pairs). Gates: rmsd <= ``--max-fit-rmsd`` and the largest single pair
     <= ``--max-pair-dev`` (an rmsd hides a few badly mispaired residues). The transform
     is applied to the WHOLE design chain, all atoms. These gates catch a LOCALLY wrong
     pairing; they do NOT catch a shifted register on screw-invariant (helical or tandem)
     repeats, and a d wrong by k mispairs only k residues of a long repeat. The
     fraction of mapped positions whose residue name equals the reference's is recorded
     (not gated: a generator may redesign most of the sequence); identity at positions
     the generator was told to keep is a real check of d on such repeats.
  3b. N CROSS-CHECK FROM THE DESIGN ITSELF: the rotation angle of Kabsch(R_a CA d+1..W ->
     R_b CA 1..W-d) of the DESIGN must be within ``--max-angle-dev`` of 360/N (the design's
     repeats keep the generator's backbone). It catches a reference of another order (a
     C11 or C13 of the same repeat passes the rmsd gate at a small ring radius), a wrong
     ``--ref-chains`` pair and a stale or wrong lineage reference. Recorded as
     ``design_angle``.
  4. Chain 0 = R_a, L, R_b (the design's own coordinates, moved rigidly into the
     reference frame), then for j = 1..q-2: S^j(L), S^j(R_b), then the tail S^(q-1)(L):
     full (``--tail-full``), trimmed (``--tail-trim K`` drops the LAST K residues) or
     absent (``--no-tail``); exactly one is required. S is the EXACT reference step (a
     rotation about the fitted reference axis by +-360/N), so the ring closes (S^N is the
     identity to rounding error).
  5. Ring = chain c is S^(q*c) applied to chain 0, c = 0..N/q-1, chain IDs A, B, C, ... in
     c order, every chain renumbered 1..len, all atoms carried, residue names kept; q must
     divide N. ``--asu-only`` writes chain A only. Consequence: the written ring overlays
     the reference complex (its repeats sit on the reference's monomers, modulo the d
     trimmed residues), so a clash or comparison tool sees the same frame.

THE TABLE gets ONLY ``status`` and ``path`` (collect_ringbuild.py). This worker's raw
per-design TSV keeps every diagnostic: N and the reference fit numbers, the step sign,
the placement rmsd and largest pair, the identity fractions, segment lengths, chain
length written, and the TAIL MEASUREMENT, which separates two things (heavy-atom
distances in A, per tail residue and the minimum, tail of chain c against chain (c+1)
mod (N/q), minimised over c; all NA when there is no tail or the ring is one chain). By
construction a FULL tail's last ~d residues occupy the place of chain c+1's first d
residues (the generator's linker end replaced them in the dimer) and its last residue is
covalently bonded to chain c+1's residue d+1, so one minimum over the whole next chain
would just read that junction:
  * ``tail_zone_*``: against the next chain's residues 1..d (the zone the generator's
    linker replaced; NA when d = 0);
  * ``tail_rest_*``: against the rest of the next chain, EXCLUDING residues 1..d and the
    junction partner (residue d+1).
Nothing here is a clash verdict: the tool measures, it does not check.

CONDITIONS UNDER WHICH THE NUMBERS ARE MEANINGLESS
  * The reference is not the complex the design was cut from (another complex, another
    pose of the same repeat): the joint fit can still pass and the ring is built in the
    wrong frame/geometry. Nothing checks provenance.
  * A repeat with internal periodicity (a repeat of repeats, a helix): a d off by one
    period still superposes, and no geometric gate can see it. ``--linker-length`` and
    the identity fractions are the only handles.
  * ``--ref-chains`` neighbours in the wrong ORDER: the step sign flips and the ring is
    built the other way round; the placement gates fail only if the design really was
    cut in the other direction.

WHAT EACH OUTPUT IS BLIND TO
  * The written ring is a geometric copy. Nothing checks clashes (the tail against the
    next chain's first residues is only MEASURED, ``tail_zone_*`` and ``tail_rest_*``),
    sequence sense, side-chain packing, chain connectivity at the seam of copies or
    whether the assembly is stable.
  * Residues of copies are not re-chosen: names and side chains are those of the source
    residues (the linker's and R_b's), which in a generator output may be placeholders.

Error rows. Every failure of one design is data (``status`` starting ``error:``), never
a failed task. ``path`` is NA on every error row and the output file is removed. The
trust columns measured before the failure stay (they name it). NA is never 0.

Usage (standalone, one task file of 11-field lines):
    python ringbuild_worker.py --task-file task_0.tsv --n-designs 3 --repeats-per-chain 3 \\
        --tail-mode full --out-dir out/
"""

import argparse
import csv
import math
import os
import re
import sys
import time
from dataclasses import dataclass, field
from pathlib import Path

import gemmi
import numpy as np

# Defaults, shared with run_ringbuild.py (which imports them) so the two never drift.
DEFAULT_CHAIN = "A"
DEFAULT_REF_CHAINS = "A,B"
DEFAULT_MAX_FIT_RMSD = 1.0  # A, design vs reference, joint CA fit (R_a + R_b)
DEFAULT_MAX_PAIR_DEV = 3.0  # A, the largest single paired-CA distance after that fit
DEFAULT_MAX_REF_RMSD = 1.0  # A, reference CA vs the ideal Cn generated from its own fit
DEFAULT_MAX_AXIS_DEV = 2.0  # deg, worst reference operator axis vs the common axis
DEFAULT_MAX_ANGLE_DEV = 2.0  # deg, worst reference angle vs the nearest multiple of 360/N
DEFAULT_FORMAT = "pdb"
FORMATS = ("pdb", "cif")
TAIL_MODES = ("full", "trim", "none")
# A reference rotation below this is "two chains on top of each other": no axis.
COINCIDENT_DEG = 1.0
MIN_SECOND_REPEAT = 3  # Kabsch needs >= 3 paired CA

# Single-character chain IDs of a PDB file, in the order they are assigned. A PDB column
# holds one character: gemmi writes a longer name into the neighbouring columns and
# corrupts the residue name (measured), so a ring needing more chains is refused. mmCIF
# continues with two-letter names.
PDB_CHAIN_IDS = list("ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789")
CIF_CHAIN_IDS = PDB_CHAIN_IDS + [a + b for a in PDB_CHAIN_IDS[:26] for b in PDB_CHAIN_IDS[:26]]

NA = ""  # the TSV spelling of NA (empty cell)
UNSET = "-"  # a task-file cell is never empty: this marks "none" / "unresolved"

RESULT_COLUMNS = [
    # the request, echoed
    "input_format",
    "chain",
    "out_format",
    "ref_path",
    "ref_chains",
    "repeat_length_arg",
    "skip_first_arg",
    "linker_length_arg",
    "lineage_depth",
    "repeat_length",
    "skip_first",
    "linker_length",
    "linker_check",
    "repeats_per_chain",
    "tail_mode",
    "tail_trim",
    "asu_only",
    "max_fit_rmsd",
    "max_pair_dev",
    "max_ref_rmsd",
    "max_axis_dev",
    "max_angle_dev",
    # segmentation of the design
    "n_input_res",
    "second_repeat_len",
    "linker_len",
    "tail_len",
    # the reference
    "ref_n_chains",
    "ref_chain_len",
    "ref_fit_rmsd",
    "ref_axis_dev",
    "ref_angle_dev",
    "ref_step_k",
    "ring_order",
    "ring_chains",
    "axis_dir_x",
    "axis_dir_y",
    "axis_dir_z",
    "axis_point_x",
    "axis_point_y",
    "axis_point_z",
    # the design placed on the reference
    "place_rmsd",
    "place_pair_dev",
    "design_angle",
    "ra_n_identical",
    "ra_identity",
    "rb_n_identical",
    "rb_identity",
    # what was written
    "n_chains",
    "chain_len",
    "n_atoms",
    "seam_ca_dist",
    "tail_zone_min_dist",
    "tail_zone_resid_min_dists",
    "tail_rest_min_dist",
    "tail_rest_resid_min_dists",
    "path",
    "seconds",
]
# Fields that exist only on a row that wrote a file: NA on every error row.
WRITTEN_ONLY = [
    "n_chains",
    "chain_len",
    "n_atoms",
    "seam_ca_dist",
    "tail_zone_min_dist",
    "tail_zone_resid_min_dists",
    "tail_rest_min_dist",
    "tail_rest_resid_min_dists",
    "path",
]


class RingbuildError(Exception):
    """A premise failure of one design: becomes an ``error:`` row, never a crash."""


# ---------------------------------------------------------------------------
# Geometry (the Kabsch / axis / angle code of outerpick, copied: tool run modules
# do not import each other)
# ---------------------------------------------------------------------------


def kabsch(p: np.ndarray, q: np.ndarray) -> tuple[np.ndarray, np.ndarray, float]:
    """Rigid superposition of ``p`` onto ``q`` (both (N, 3), paired): ``q ~ p @ rot.T +
    trans``. Reflections are excluded. Returns ``(rot, trans, rmsd)``."""
    if p.shape != q.shape or p.shape[0] < 3:
        raise RingbuildError(f"need >= 3 paired CA for a superposition, got {p.shape[0]}")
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


def axis_of(rot: np.ndarray) -> np.ndarray:
    """Unit axis of a rotation, sign arbitrary: the eigenvector of the symmetric part
    (R + R^T)/2 = cos(t) I + (1 - cos(t)) a a^T with the largest eigenvalue. Unlike the
    antisymmetric-part formula it stays well defined at 180 degrees (a C2 operator)."""
    vals, vecs = np.linalg.eigh((rot + rot.T) / 2.0)
    return vecs[:, int(np.argmax(vals))]


def signed_angle(rot: np.ndarray, axis: np.ndarray) -> float:
    """Angle of ``rot`` about the unit ``axis`` in [0, 360). The antisymmetric part of a
    rotation is sin(t) * axis, so its projection on ``axis`` is sin(t)."""
    w = 0.5 * np.array(
        [rot[2, 1] - rot[1, 2], rot[0, 2] - rot[2, 0], rot[1, 0] - rot[0, 1]]
    )
    s = float(axis @ w)
    c = float((np.trace(rot) - 1.0) / 2.0)
    return math.degrees(math.atan2(s, c)) % 360.0


def unsigned_angle(rot: np.ndarray) -> float:
    cos = float(np.clip((np.trace(rot) - 1.0) / 2.0, -1.0, 1.0))
    return math.degrees(math.acos(cos))


@dataclass
class RingStep:
    """The exact ring operator S: a rotation about the line ``point + s * axis`` by
    ``step_deg`` (= +-360/N). S maps reference chain 1 onto reference chain 2."""

    axis: np.ndarray
    point: np.ndarray
    step_deg: float

    def apply(self, xyz: np.ndarray, power: int) -> np.ndarray:
        """S^power applied to ``xyz`` (A, 3): the EXACT rotation by ``power * step_deg``.
        No wrap-around is applied (S^N is computed, not assumed to be the identity)."""
        rot = rotation_about(self.axis, power * self.step_deg)
        return (xyz - self.point) @ rot.T + self.point


# ---------------------------------------------------------------------------
# The reference complex
# ---------------------------------------------------------------------------


@dataclass
class RefChain:
    """One polymer chain of the reference reduced to what the fit needs."""

    name: str
    resnames: list[str]  # residue names, amino acids only, file order
    ca: np.ndarray  # (L, 3)

    @property
    def n_res(self) -> int:
        return len(self.resnames)


@dataclass
class RefFit:
    n: int
    problems: list[str] = field(default_factory=list)
    axis: np.ndarray | None = None  # unit direction (largest component positive)
    point: np.ndarray | None = None  # a point of the axis line
    rmsd: float | None = None  # CA of the other chains vs the ideal Cn from the fit
    axis_dev: float | None = None  # worst angle between an operator axis and the axis
    angle_dev: float | None = None  # worst |angle - nearest multiple of 360/n|
    ks: dict[str, int] = field(default_factory=dict)  # chain name -> step index from base

    @property
    def accepted(self) -> bool:
        return not self.problems


def fit_reference(
    chains: list[RefChain], base: str, max_rmsd: float, max_axis_dev: float, max_angle_dev: float
) -> RefFit:
    """Fit the exact Cn of the reference (a copy of outerpick's ``fit_cn``, with a chosen
    base chain and the step indices returned): every other chain is superposed on
    ``base`` (Kabsch on CA, paired by position), each superposition is a rotation whose
    axis and signed angle are read off; accepted only if the axes agree, every angle is a
    multiple of 360/n taking n-1 DISTINCT multiples, and the assembly sits within
    ``max_rmsd`` of the ideal Cn. n is the number of chains, never inferred."""
    ref = next(c for c in chains if c.name == base)
    others = [c for c in chains if c.name != base]
    n = len(chains)
    fit = RefFit(n=n)
    if n < 2:
        fit.problems.append(
            "only one polymer chain in the reference: a Cn complex needs at least two protomers"
        )
        return fit
    step = 360.0 / n
    centre = np.concatenate([c.ca for c in chains]).mean(axis=0)
    p0 = ref.ca - centre
    ops = [kabsch(p0, o.ca - centre)[:2] for o in others]
    for other, (rot, _) in zip(others, ops):
        ang = unsigned_angle(rot)
        if ang < COINCIDENT_DEG:
            fit.problems.append(
                f"reference chain {other.name!r} superposes on chain {base!r} with a rotation "
                f"of {ang:.2f} deg: two protomers share one position, so there is no axis"
            )
    if fit.problems:
        return fit
    axes = [axis_of(rot) for rot, _ in ops]
    vals, vecs = np.linalg.eigh(sum(np.outer(a, a) for a in axes))
    u = vecs[:, int(np.argmax(vals))]
    if u[int(np.argmax(np.abs(u)))] < 0:
        u = -u
    fit.axis = u
    fit.axis_dev = max(
        math.degrees(math.acos(float(np.clip(abs(a @ u), 0.0, 1.0)))) for a in axes
    )
    angles = [signed_angle(rot, u) for rot, _ in ops]
    ks_raw = [int(round(t / step)) for t in angles]
    fit.angle_dev = max(abs(t - k * step) for t, k in zip(angles, ks_raw))
    ks = [k % n for k in ks_raw]
    fit.ks = {o.name: k for o, k in zip(others, ks)}
    fit.ks[base] = 0
    if sorted(ks) != list(range(1, n)):
        fit.problems.append(
            f"the {n - 1} other reference chains take rotation steps {sorted(ks)} of 360/{n} "
            f"= {step:.2f} deg instead of each of 1..{n - 1} once: the chains are not the "
            f"{n} images of one protomer under a C{n}"
        )
    rows = [np.eye(3) - rot for rot, _ in ops] + [u[None, :]]
    rhs = [trans for _, trans in ops] + [np.zeros(1)]
    point = np.linalg.lstsq(np.vstack(rows), np.concatenate(rhs), rcond=None)[0]
    sq = 0.0
    count = 0
    for other, k in zip(others, ks):
        pred = (p0 - point) @ rotation_about(u, k * step).T + point
        diff = pred - (other.ca - centre)
        sq += float((diff * diff).sum())
        count += diff.shape[0]
    fit.rmsd = math.sqrt(sq / count)
    fit.point = point + centre
    if fit.rmsd > max_rmsd:
        fit.problems.append(
            f"the reference's CA sit {fit.rmsd:.2f} A from the ideal C{n} about its fitted "
            f"axis (limit {max_rmsd:g} A, --max-ref-rmsd): not a symmetric complex"
        )
    if fit.axis_dev > max_axis_dev:
        fit.problems.append(
            f"the reference's superposition axes disagree by up to {fit.axis_dev:.2f} deg "
            f"(limit {max_axis_dev:g}): not one rotation axis (a dihedral or an asymmetric "
            f"arrangement)"
        )
    if fit.angle_dev > max_angle_dev:
        fit.problems.append(
            f"the reference's rotation angles are up to {fit.angle_dev:.2f} deg from "
            f"multiples of {step:.2f} (limit {max_angle_dev:g}): not a C{n}"
        )
    return fit


def read_reference_chains(path: Path) -> list[RefChain]:
    """Every polymer (amino-acid) chain of the reference, file order; the chains must be
    the SAME molecule. A chain with no amino acid (ligand, ion) is ignored; a nucleic
    acid, a non-amino-acid residue inside a protein chain, a missing CA or a repeated
    chain ID is an error."""
    st = load_structure(path, None)
    chains: list[RefChain] = []
    seen: set[str] = set()
    for ch in st[0]:
        aa = [r for r in ch if _is_amino_acid(r)]
        if not aa:
            if any((gemmi.find_tabulated_residue(r.name) or None) and
                   gemmi.find_tabulated_residue(r.name).is_nucleic_acid() for r in ch):
                raise RingbuildError(
                    f"reference chain {ch.name!r} is a nucleic acid; ringbuild builds protein rings"
                )
            continue
        if ch.name in seen:
            raise RingbuildError(f"reference chain {ch.name!r} appears twice in {path.name}")
        seen.add(ch.name)
        foreign = [r for r in ch if not _is_amino_acid(r)]
        if foreign:
            names = ", ".join(f"{r.name} {r.seqid.num}" for r in foreign[:5])
            raise RingbuildError(
                f"reference chain {ch.name!r} holds {len(foreign)} residue(s) that are neither "
                f"amino acids nor water ({names}): positions count amino acids only"
            )
        missing = [i + 1 for i, r in enumerate(aa) if r.find_atom("CA", "*") is None]
        if missing:
            raise RingbuildError(
                f"reference chain {ch.name!r}: {len(missing)} residue(s) have no CA "
                f"(positions {missing[:5]})"
            )
        chains.append(
            RefChain(
                name=ch.name,
                resnames=[r.name for r in aa],
                ca=np.asarray([r.find_atom("CA", "*").pos.tolist() for r in aa], dtype=float),
            )
        )
    for other in chains[1:]:
        ref = chains[0]
        if other.n_res != ref.n_res:
            raise RingbuildError(
                f"reference chain {other.name!r} has {other.n_res} residues but chain "
                f"{ref.name!r} has {ref.n_res}: the polymer chains of the reference are not "
                f"the same molecule, so it is not a homo-oligomer (cut it to the Cn protomers "
                f"first)"
            )
        if other.resnames != ref.resnames:
            first = next(i for i, (a, b) in enumerate(zip(ref.resnames, other.resnames)) if a != b)
            raise RingbuildError(
                f"reference chain {other.name!r} differs in sequence from chain {ref.name!r} "
                f"(first difference at position {first + 1}: {ref.resnames[first]} vs "
                f"{other.resnames[first]}): the polymer chains are not the same molecule"
            )
    return chains


_REF_CACHE: dict[tuple, object] = {}


def analyse_reference(
    path: Path, base: str, max_rmsd: float, max_axis_dev: float, max_angle_dev: float
) -> tuple[list[RefChain], RefFit]:
    """Read and fit the reference once per file and limits (a task holds many designs of
    one complex). Failures are cached too, as the same error."""
    try:
        stat = path.stat()
        key = (str(path), stat.st_mtime_ns, stat.st_size, base, max_rmsd, max_axis_dev, max_angle_dev)
    except OSError as exc:
        raise RingbuildError(f"reference missing: {path} ({exc.strerror})") from exc
    if key not in _REF_CACHE:
        try:
            chains = read_reference_chains(path)
            if base not in [c.name for c in chains]:
                _REF_CACHE[key] = (chains, None)
            else:
                _REF_CACHE[key] = (chains, fit_reference(chains, base, max_rmsd, max_axis_dev, max_angle_dev))
        except RingbuildError as exc:
            _REF_CACHE[key] = exc
    hit = _REF_CACHE[key]
    if isinstance(hit, RingbuildError):
        raise hit
    return hit  # type: ignore[return-value]


@dataclass
class Placement:
    rot: np.ndarray
    trans: np.ndarray
    rmsd: float
    pair_dev: float
    problems: list[str] = field(default_factory=list)


def place_design(
    ca: np.ndarray,
    ref1: RefChain,
    ref2: RefChain,
    width: int,
    skip: int,
    max_fit_rmsd: float,
    max_pair_dev: float,
) -> Placement:
    """ONE joint rigid fit of the design onto the reference: R_a (design positions 1..W)
    to ref1 at 1..W and R_b (the last W-d design positions) to ref2 at d+1..W. ``q ~ p
    @ rot.T + trans`` maps the design into the reference frame."""
    n = ca.shape[0]
    m = width - skip
    p = np.concatenate([ca[:width], ca[n - m :]])
    q = np.concatenate([ref1.ca[:width], ref2.ca[skip:width]])
    rot, trans, rmsd = kabsch(p, q)
    paired = np.linalg.norm(p @ rot.T + trans - q, axis=1)
    worst = int(np.argmax(paired))
    pl = Placement(rot, trans, rmsd, float(paired[worst]))
    if rmsd > max_fit_rmsd:
        pl.problems.append(
            f"the design does not superpose on the reference: CA rmsd {rmsd:.2f} A over "
            f"{p.shape[0]} pairs (R_a 1..{width} on chain {ref1.name!r}, R_b on chain "
            f"{ref2.name!r} positions {skip + 1}..{width}; limit {max_fit_rmsd:g} A, "
            f"--max-fit-rmsd). A wrong --chain, --repeat-length, --skip-first or "
            f"--ref-chains, or a reference that is not this design's complex, gives this"
        )
    elif pl.pair_dev > max_pair_dev:
        if worst < width:
            where = f"R_a position {worst + 1} and reference chain {ref1.name!r} position {worst + 1}"
        else:
            j = worst - width
            where = (
                f"R_b position {j + 1} (design position {n - m + j + 1}) and reference chain "
                f"{ref2.name!r} position {skip + j + 1}"
            )
        pl.problems.append(
            f"after the joint fit (CA rmsd {rmsd:.2f} A) {where} are {pl.pair_dev:.2f} A apart "
            f"(limit {max_pair_dev:g} A, --max-pair-dev): a locally wrong pairing (an rmsd "
            f"hides a few badly mispaired residues), so --repeat-length or --skip-first is wrong"
        )
    return pl


def identity(design_names: list[str], ref_names: list[str]) -> tuple[int, float]:
    """(number of mapped positions whose residue name equals the reference's, fraction)."""
    same = sum(a == b for a, b in zip(design_names, ref_names))
    return same, same / len(ref_names)


# ---------------------------------------------------------------------------
# Structure
# ---------------------------------------------------------------------------


def _is_amino_acid(res: gemmi.Residue) -> bool:
    info = gemmi.find_tabulated_residue(res.name)
    return bool(info and info.is_amino_acid())


def is_cif_path(path: Path) -> bool:
    name = path.name.lower()
    if name.endswith(".gz"):
        name = name[:-3]
    return name.endswith((".cif", ".mmcif"))


def load_structure(path: Path, chains: list[str] | None = None) -> gemmi.Structure:
    """Read the file: one model, no repeated residue numbers in ``chains`` (every amino-
    acid chain when None): gemmi merges two blocks that share a chain ID, and the altloc
    filter then silently discards the duplicates, so this must run BEFORE
    ``remove_alternative_conformations``."""
    if not path.exists():
        raise RingbuildError(f"structure missing: {path}")
    try:
        st = gemmi.read_structure(str(path))
    except Exception as exc:  # gemmi raises RuntimeError / ValueError on bad input
        raise RingbuildError(f"cannot read {path.name}: {exc}") from exc
    if len(st) == 0:
        raise RingbuildError(f"no model in {path.name}")
    if len(st) > 1:
        raise RingbuildError(
            f"{path.name} holds {len(st)} models; ringbuild reads one model per file"
        )
    for ch in st[0]:
        if chains is not None and ch.name not in chains:
            continue
        keys = [(r.seqid.num, r.seqid.icode.strip()) for r in ch if _is_amino_acid(r)]
        repeated = sorted({k for k in keys if keys.count(k) > 1})
        if repeated:
            labels = ",".join(f"{n}{i}" for n, i in repeated[:6])
            raise RingbuildError(
                f"chain {ch.name!r} repeats {len(repeated)} residue number(s) ({labels}"
                f"{', ...' if len(repeated) > 6 else ''}): a chain ID used twice in the "
                f"file (gemmi merges the blocks), so the order along the chain is not "
                f"trustworthy. Re-letter the chains first"
            )
    st.remove_alternative_conformations()
    st.remove_hydrogens()
    st.remove_waters()
    return st


def read_chain(st: gemmi.Structure, chain: str, src: str) -> list[gemmi.Residue]:
    """The amino acids of ``chain`` in FILE ORDER, each with a CA."""
    model = st[0]
    polymer: list[str] = []
    found = None
    for ch in model:
        if any(_is_amino_acid(r) for r in ch):
            polymer.append(ch.name)
        if ch.name == chain:
            if found is not None:
                raise RingbuildError(f"chain {chain!r} appears twice in {src}")
            found = ch
    if found is None or chain not in polymer:
        raise RingbuildError(
            f"chain {chain!r} is not a polymer chain of {src} (polymer chains: "
            f"{', '.join(polymer) or 'none'})"
        )
    foreign = [r for r in found if not _is_amino_acid(r)]
    if foreign:
        names = ", ".join(f"{r.name} {r.seqid.num}" for r in foreign[:5])
        raise RingbuildError(
            f"chain {chain!r} holds {len(foreign)} residue(s) that are neither amino acids "
            f"nor water ({names}{', ...' if len(foreign) > 5 else ''}): positions count "
            f"amino acids only, so they would shift every later position. Cut the chain "
            f"clean first (chainsel)"
        )
    aa = [r for r in found if _is_amino_acid(r)]
    missing = [i + 1 for i, r in enumerate(aa) if r.find_atom("CA", "*") is None]
    if missing:
        raise RingbuildError(
            f"chain {chain!r}: {len(missing)} residue(s) have no CA (positions "
            f"{missing[:5]}{', ...' if len(missing) > 5 else ''}); the placement is fitted on CA"
        )
    return aa


def chain_ids(n_chains: int, out_format: str) -> list[str]:
    pool = PDB_CHAIN_IDS if out_format == "pdb" else CIF_CHAIN_IDS
    if n_chains > len(pool):
        hint = " Use --format cif." if out_format == "pdb" else ""
        raise RingbuildError(
            f"the ring has {n_chains} chains but a {out_format} file can name "
            f"{len(pool)}.{hint}"
        )
    return pool[:n_chains]


# ---------------------------------------------------------------------------
# Layout and ring
# ---------------------------------------------------------------------------


@dataclass
class Segments:
    n: int  # residues of the input chain
    width: int  # W
    skip: int  # d
    second: int  # W - d
    linker: int  # n - 2W + d


def segment(n: int, width: int, skip: int) -> Segments:
    if width < 1:
        raise RingbuildError(f"--repeat-length must be >= 1 (got {width})")
    if skip < 0:
        raise RingbuildError(f"--skip-first must be >= 0 (got {skip})")
    second = width - skip
    if second < MIN_SECOND_REPEAT:
        raise RingbuildError(
            f"the second repeat would have W - d = {width} - {skip} = {second} residues; "
            f"the ring step needs at least {MIN_SECOND_REPEAT}"
        )
    linker = n - width - second
    if linker < 1:
        raise RingbuildError(
            f"linker length {linker} < 1: the chain has {n} residues and "
            f"--repeat-length {width} --skip-first {skip} leave {n} - {width} - "
            f"({width} - {skip}) = {linker} between the repeats"
        )
    return Segments(n=n, width=width, skip=skip, second=second, linker=linker)


def tail_length(linker: int, mode: str, trim: int) -> int:
    if mode == "full":
        return linker
    if mode == "none":
        return 0
    if mode == "trim":
        if trim < 1:
            raise RingbuildError(f"--tail-trim must be >= 1 (got {trim})")
        if trim >= linker:
            raise RingbuildError(
                f"--tail-trim {trim} removes the whole {linker}-residue final linker "
                f"(it must be < {linker}); use --no-tail for no tail"
            )
        return linker - trim
    raise RingbuildError(f"unknown tail mode {mode!r}")


def build_layout(seg: Segments, q: int, tail_len: int) -> list[tuple[int, int]]:
    """Chain 0 as ``(source position (0-based), power of S)`` per residue, in order:
    R_a, L, R_b verbatim (power 0), then S^j(L), S^j(R_b) for j = 1..q-2, then the first
    ``tail_len`` residues of S^(q-1)(L)."""
    linker = list(range(seg.width, seg.width + seg.linker))
    second = list(range(seg.width + seg.linker, seg.n))
    layout = [(i, 0) for i in range(seg.n)]
    for j in range(1, q - 1):
        layout += [(i, j) for i in linker] + [(i, j) for i in second]
    layout += [(i, q - 1) for i in linker[:tail_len]]
    return layout


def ring_coordinates(
    res_xyz: list[np.ndarray], layout: list[tuple[int, int]], step: RingStep, q: int, n_chains: int
) -> tuple[list[np.ndarray], np.ndarray]:
    """Coordinates of every chain of the ring. Returns (one (A, 3) array per chain, the
    (len(layout),) atom counts per position). Chain c holds S^(power + q*c) of every
    position; power 0 of chain 0 is the input, verbatim (no operator is applied)."""
    x0 = np.concatenate([res_xyz[i] for i, _ in layout], axis=0)
    counts = np.array([res_xyz[i].shape[0] for i, _ in layout], dtype=int)
    power = np.repeat(np.array([p for _, p in layout], dtype=int), counts)
    groups = {int(p): np.nonzero(power == p)[0] for p in np.unique(power)}
    out: list[np.ndarray] = []
    for c in range(n_chains):
        xc = x0.copy()
        for p, idx in groups.items():
            total = p + q * c
            if total != 0:
                xc[idx] = step.apply(x0[idx], total)
        out.append(xc)
    return out, counts


def _per_residue_min(tail: np.ndarray, starts: np.ndarray, other: np.ndarray) -> np.ndarray:
    """Per tail residue, the minimum heavy-atom distance to the atoms ``other``."""
    per_atom = np.empty(tail.shape[0])
    for lo in range(0, tail.shape[0], 128):  # blocks: bounded memory on a long chain
        block = tail[lo : lo + 128]
        d2 = ((block[:, None, :] - other[None, :, :]) ** 2).sum(axis=2)
        per_atom[lo : lo + 128] = np.sqrt(d2.min(axis=1))
    return np.minimum.reduceat(per_atom, starts)


def tail_distances(
    chains_xyz: list[np.ndarray], counts: np.ndarray, tail_len: int, skip: int
) -> dict[str, list[float] | None] | None:
    """The tail of chain c against chain (c+1) mod M, minimised over c, per tail residue:
    ``zone`` = against the next chain's residues 1..d (None when d = 0), ``rest`` = against
    the next chain EXCLUDING residues 1..d and residue d+1 (the covalent partner of a
    full tail's last residue). None when there is no tail or the ring is one chain."""
    n_chains = len(chains_xyz)
    if tail_len == 0 or n_chains < 2:
        return None
    n_tail_atoms = int(counts[-tail_len:].sum())
    starts = np.concatenate([[0], np.cumsum(counts[-tail_len:])[:-1]])
    zone_end = int(counts[:skip].sum())
    junction_end = int(counts[: skip + 1].sum())
    zone = np.full(tail_len, np.inf)
    rest = np.full(tail_len, np.inf)
    for c in range(n_chains):
        tail = chains_xyz[c][-n_tail_atoms:]
        nxt = chains_xyz[(c + 1) % n_chains]
        if skip > 0:
            zone = np.minimum(zone, _per_residue_min(tail, starts, nxt[:zone_end]))
        rest = np.minimum(rest, _per_residue_min(tail, starts, nxt[junction_end:]))
    return {
        "zone": [float(v) for v in zone] if skip > 0 else None,
        "rest": [float(v) for v in rest],
    }


def build_structure(
    name: str,
    aa: list[gemmi.Residue],
    layout: list[tuple[int, int]],
    chains_xyz: list[np.ndarray],
    counts: np.ndarray,
    names: list[str],
    out_format: str,
) -> gemmi.Structure:
    st = gemmi.Structure()
    st.name = re.sub(r"[^A-Za-z0-9_.-]", "_", name) or "ringbuild"
    model = gemmi.Model("1")
    for cname, xyz in zip(names, chains_xyz):
        chain = gemmi.Chain(cname)
        off = 0
        for pos, ((i, _), k) in enumerate(zip(layout, counts), start=1):
            res = chain.add_residue(aa[i])
            res.het_flag = "A"  # every kept residue is written as ATOM (a source HETATM flag is dropped)
            res.seqid = gemmi.SeqId(pos, " ")
            res.label_seq = pos
            res.subchain = ""
            res.entity_id = ""
            for atom, (x, y, z) in zip(res, xyz[off : off + int(k)]):
                atom.pos = gemmi.Position(float(x), float(y), float(z))
            off += int(k)
        model.add_chain(chain)
    st.add_model(model)
    if out_format == "cif":
        st.setup_entities()
    return st


def write_structure(st: gemmi.Structure, out: Path, out_format: str) -> None:
    """Write through a temporary name, then rename: a killed task never leaves a partial
    file at the final path."""
    tmp = out.with_name(f".{out.name}.tmp")
    try:
        if out_format == "pdb":
            st.write_pdb(str(tmp))
        else:
            st.make_mmcif_document().write_file(str(tmp))
        os.replace(tmp, out)
    finally:
        if tmp.exists():
            tmp.unlink()


# ---------------------------------------------------------------------------
# One design
# ---------------------------------------------------------------------------


def _fmt(value: float, digits: int) -> str:
    return f"{value:.{digits}f}"


def na_row() -> dict[str, str]:
    return {c: NA for c in RESULT_COLUMNS}


def _int_cell(text: str, flag: str) -> int:
    if not re.fullmatch(r"-?\d+", str(text).strip()):
        raise RingbuildError(f"{flag} resolved to {text!r}, not an integer")
    return int(str(text).strip())


def measure(
    src: Path,
    out_path: Path,
    ref_path: str,
    width_text: str,
    skip_text: str,
    chain: str,
    ref_chains: str,
    q: int,
    tail_mode: str,
    tail_trim: int,
    asu_only: bool,
    out_format: str,
    max_fit_rmsd: float = DEFAULT_MAX_FIT_RMSD,
    max_pair_dev: float = DEFAULT_MAX_PAIR_DEV,
    max_ref_rmsd: float = DEFAULT_MAX_REF_RMSD,
    max_axis_dev: float = DEFAULT_MAX_AXIS_DEV,
    max_angle_dev: float = DEFAULT_MAX_ANGLE_DEV,
    repeat_arg: str = UNSET,
    skip_arg: str = UNSET,
    depth: str = UNSET,
    resolve_error: str = UNSET,
    linker_text: str = UNSET,
    linker_arg: str = UNSET,
) -> dict[str, str]:
    """One design -> one TSV row (dict of bare column -> text, ``status`` included). Writes
    ``out_path`` on success and removes it on any failure; returns an ``error:`` row
    carrying whichever trust columns were measured before the failure."""
    row = na_row()
    row["status"] = "OK"
    row["chain"] = chain
    row["out_format"] = out_format
    row["ref_path"] = ref_path if ref_path != UNSET else NA
    row["ref_chains"] = ref_chains
    row["repeats_per_chain"] = str(q)
    row["tail_mode"] = tail_mode
    row["tail_trim"] = str(tail_trim)
    row["asu_only"] = str(bool(asu_only))
    for key, value in (
        ("max_fit_rmsd", max_fit_rmsd),
        ("max_pair_dev", max_pair_dev),
        ("max_ref_rmsd", max_ref_rmsd),
        ("max_axis_dev", max_axis_dev),
        ("max_angle_dev", max_angle_dev),
    ):
        row[key] = f"{value:g}"
    row["input_format"] = "cif" if is_cif_path(src) else "pdb"
    if repeat_arg != UNSET:
        row["repeat_length_arg"] = repeat_arg
    if skip_arg != UNSET:
        row["skip_first_arg"] = skip_arg
    row["linker_check"] = "not_checked" if linker_arg == UNSET else "checked"
    if linker_arg != UNSET:
        row["linker_length_arg"] = linker_arg
    if depth != UNSET:
        row["lineage_depth"] = depth
    try:
        if resolve_error != UNSET:
            raise RingbuildError(resolve_error)
        if out_format not in FORMATS:
            raise RingbuildError(f"--format must be one of {FORMATS}, got {out_format!r}")
        if q < 2:
            raise RingbuildError(f"--repeats-per-chain must be >= 2 (got {q})")
        names = [c.strip() for c in ref_chains.split(",")]
        if len(names) != 2 or not all(names) or names[0] == names[1]:
            raise RingbuildError(f"--ref-chains must be two different chain names, got {ref_chains!r}")
        width = _int_cell(width_text, "--repeat-length")
        skip = _int_cell(skip_text, "--skip-first")
        row["repeat_length"], row["skip_first"] = str(width), str(skip)

        # ---- the design chain
        st = load_structure(src, [chain])
        aa = read_chain(st, chain, src.name)
        seg = segment(len(aa), width, skip)
        row["n_input_res"] = str(seg.n)
        row["second_repeat_len"] = str(seg.second)
        row["linker_len"] = str(seg.linker)
        if linker_arg != UNSET:
            want_linker = _int_cell(linker_text, "--linker-length")
            row["linker_length"] = str(want_linker)
            if seg.linker != want_linker:
                direction = (
                    "--skip-first too small or --repeat-length too large"
                    if seg.linker < want_linker
                    else "--skip-first too large or --repeat-length too small"
                )
                raise RingbuildError(
                    f"the linker length is {seg.linker} (n - 2W + d = {seg.n} - {2 * width} + "
                    f"{skip}) but --linker-length says {want_linker}: {direction}"
                )
        tail_len = tail_length(seg.linker, tail_mode, tail_trim)
        row["tail_len"] = str(tail_len)

        # ---- the reference: chains, Cn fit, the two chains and their step
        rpath = Path(ref_path)
        chains, rfit = analyse_reference(rpath, names[0], max_ref_rmsd, max_axis_dev, max_angle_dev)
        order = len(chains)
        row["ref_n_chains"] = str(order)
        polymer = [c.name for c in chains]
        absent = [c for c in names if c not in polymer]
        if absent:
            raise RingbuildError(
                f"--ref-chains {ref_chains!r}: chain {absent[0]!r} is not a polymer chain of "
                f"the reference (polymer chains: {', '.join(polymer)})"
            )
        by_name = {c.name: c for c in chains}
        ref1, ref2 = by_name[names[0]], by_name[names[1]]
        row["ref_chain_len"] = str(ref1.n_res)
        if ref1.n_res != width:
            raise RingbuildError(
                f"reference chain {ref1.name!r} has {ref1.n_res} residues but --repeat-length "
                f"is {width} (all {order} reference chains have {ref1.n_res}): W is wrong, or "
                f"this is not the complex the design was cut from"
            )
        assert rfit is not None
        if rfit.rmsd is not None:
            row["ref_fit_rmsd"] = _fmt(rfit.rmsd, 4)
        if rfit.axis_dev is not None:
            row["ref_axis_dev"] = _fmt(rfit.axis_dev, 4)
        if rfit.angle_dev is not None:
            row["ref_angle_dev"] = _fmt(rfit.angle_dev, 4)
        if not rfit.accepted:
            raise RingbuildError("; ".join(rfit.problems))
        assert rfit.axis is not None and rfit.point is not None
        k = rfit.ks[ref2.name]
        steps_apart = min(k, order - k)
        if steps_apart != 1:
            raise RingbuildError(
                f"reference chains {ref1.name} and {ref2.name} are {steps_apart} steps apart "
                f"in a C{order}: R_a and R_b must be neighbours"
            )
        sign = 1 if k == 1 else -1
        row["ref_step_k"] = str(sign)
        row["ring_order"] = str(order)
        for axis_name, value in zip("xyz", rfit.axis):
            row[f"axis_dir_{axis_name}"] = _fmt(float(value), 6)
        for axis_name, value in zip("xyz", rfit.point):
            row[f"axis_point_{axis_name}"] = _fmt(float(value), 4)
        if order % q:
            raise RingbuildError(
                f"the ring has {order} repeats; {q} per chain does not tile it"
            )
        n_ring = order // q
        row["ring_chains"] = str(n_ring)
        step = RingStep(rfit.axis, rfit.point, sign * 360.0 / order)

        # ---- the design placed on the reference
        ca = np.asarray([r.find_atom("CA", "*").pos.tolist() for r in aa], dtype=float)
        rot_d = kabsch(ca[skip:width], ca[seg.n - seg.second :])[0]
        design_angle = unsigned_angle(rot_d)
        row["design_angle"] = _fmt(design_angle, 4)
        pl = place_design(ca, ref1, ref2, width, skip, max_fit_rmsd, max_pair_dev)
        row["place_rmsd"] = _fmt(pl.rmsd, 4)
        row["place_pair_dev"] = _fmt(pl.pair_dev, 4)
        design_names = [r.name for r in aa]
        for key, mine, theirs in (
            ("ra", design_names[:width], ref1.resnames),
            ("rb", design_names[seg.n - seg.second :], ref2.resnames[skip:]),
        ):
            same, frac = identity(mine, theirs)
            row[f"{key}_n_identical"], row[f"{key}_identity"] = str(same), _fmt(frac, 4)
        if pl.problems:
            raise RingbuildError("; ".join(pl.problems))
        angle_gap = abs(design_angle - 360.0 / order)
        if angle_gap > max_angle_dev:
            raise RingbuildError(
                f"the design's own R_a to R_b step is {design_angle:.2f} deg but the reference "
                f"is a C{order} ({360.0 / order:.2f} deg; difference {angle_gap:.2f} deg, limit "
                f"{max_angle_dev:g}, --max-angle-dev): the reference is of another order, or "
                f"--ref-chains names the wrong pair, or this is not the design's complex"
            )

        # ---- build, in the reference frame
        n_out = 1 if asu_only else n_ring
        chain_names = chain_ids(n_out, out_format)
        layout = build_layout(seg, q, tail_len)
        res_xyz = [
            np.asarray([a.pos.tolist() for a in r], dtype=float) @ pl.rot.T + pl.trans for r in aa
        ]
        chains_xyz, counts = ring_coordinates(res_xyz, layout, step, q, n_ring)
        if tail_mode == "full":
            ca_idx = [next(k for k, a in enumerate(r) if a.name.strip() == "CA") for r in aa]
            offs = np.concatenate([[0], np.cumsum(counts)[:-1]])
            last, first_kept = len(layout) - 1, skip  # residue d+1 of the next chain
            seam = max(
                float(np.linalg.norm(
                    chains_xyz[c][offs[last] + ca_idx[layout[last][0]]]
                    - chains_xyz[(c + 1) % n_ring][offs[first_kept] + ca_idx[layout[first_kept][0]]]
                ))
                for c in range(n_ring)
            )
            row["seam_ca_dist"] = _fmt(seam, 3)
        tail = tail_distances(chains_xyz, counts, tail_len, skip)
        if tail is not None:
            for key in ("zone", "rest"):
                if tail[key] is not None:
                    row[f"tail_{key}_min_dist"] = _fmt(min(tail[key]), 3)
                    row[f"tail_{key}_resid_min_dists"] = ",".join(_fmt(v, 2) for v in tail[key])

        out_st = build_structure(
            src.stem, aa, layout, chains_xyz[:n_out], counts, chain_names, out_format
        )
        write_structure(out_st, out_path, out_format)
        row["n_chains"] = str(n_out)
        row["chain_len"] = str(len(layout))
        row["n_atoms"] = str(int(counts.sum()) * n_out)
        row["path"] = os.path.abspath(out_path)
    except Exception as exc:  # noqa: BLE001 - every failure of one design is data
        failed = {c: row[c] for c in RESULT_COLUMNS if c not in WRITTEN_ONLY}
        for c in WRITTEN_ONLY:
            failed[c] = NA
        expected = isinstance(exc, (RingbuildError, ValueError))
        failed["status"] = "error: " + (
            " ".join(str(exc).split()) if expected else f"unexpected {type(exc).__name__}: {exc}"
        )
        for stale in (out_path, out_path.with_name(f".{out_path.name}.tmp")):
            if stale.exists():
                stale.unlink()
        return failed
    return row


# ---------------------------------------------------------------------------
# Task driver
# ---------------------------------------------------------------------------

TASK_FIELDS = 11  # name, structure, reference, width, skip, linker, repeat_arg, skip_arg, linker_arg, depth, error


def read_task_file(path: Path, expect: int) -> list[tuple[str, ...]]:
    """``name, structure, reference, width, skip, linker, repeat_arg, skip_arg, linker_arg,
    lineage_depth, error`` per design (tab-separated, no empty cell: '-' marks none /
    unresolved); the count must match the manifest line's, so a half-visible task file is a
    named failure and not a short run."""
    designs: list[tuple[str, ...]] = []
    with open(path) as handle:
        for lineno, line in enumerate(handle, start=1):
            line = line.rstrip("\n")
            if not line.strip():
                continue
            fields = line.split("\t")
            if len(fields) != TASK_FIELDS or not all(f.strip() for f in fields):
                raise SystemExit(
                    f"FATAL: {path} line {lineno} should have {TASK_FIELDS} non-empty "
                    f"tab-separated fields (name, structure, reference, width, skip, linker, "
                    f"repeat_arg, skip_arg, linker_arg, lineage_depth, error), got {line!r}"
                )
            designs.append(tuple(fields))
    if len(designs) != expect:
        raise SystemExit(
            f"FATAL: {path} holds {len(designs)} design(s) but the manifest line said "
            f"{expect}: refusing to run a partial task"
        )
    return designs


def write_result(out_dir: Path, name: str, row: dict[str, str]) -> None:
    columns = ["name", "status"] + RESULT_COLUMNS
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
    parser.add_argument("--chain", default=DEFAULT_CHAIN)
    parser.add_argument("--ref-chains", default=DEFAULT_REF_CHAINS)
    parser.add_argument("--repeats-per-chain", type=int, required=True)
    parser.add_argument("--tail-mode", choices=TAIL_MODES, required=True)
    parser.add_argument("--tail-trim", type=int, default=0)
    parser.add_argument("--asu-only", action="store_true")
    parser.add_argument("--format", choices=FORMATS, default=DEFAULT_FORMAT)
    parser.add_argument("--max-fit-rmsd", type=float, default=DEFAULT_MAX_FIT_RMSD)
    parser.add_argument("--max-pair-dev", type=float, default=DEFAULT_MAX_PAIR_DEV)
    parser.add_argument("--max-ref-rmsd", type=float, default=DEFAULT_MAX_REF_RMSD)
    parser.add_argument("--max-axis-dev", type=float, default=DEFAULT_MAX_AXIS_DEV)
    parser.add_argument("--max-angle-dev", type=float, default=DEFAULT_MAX_ANGLE_DEV)
    parser.add_argument("--out-dir", type=Path, required=True)
    args = parser.parse_args(argv)

    designs = read_task_file(args.task_file, args.n_designs)
    args.out_dir.mkdir(parents=True, exist_ok=True)
    n_ok = 0
    for name, structure, ref, width, skip, linker, repeat_arg, skip_arg, linker_arg, depth, error in designs:
        t0 = time.time()
        out_path = args.out_dir / f"{name}.{args.format}"
        try:
            row = measure(
                Path(structure),
                out_path,
                ref,
                width,
                skip,
                args.chain,
                args.ref_chains,
                args.repeats_per_chain,
                args.tail_mode,
                args.tail_trim,
                args.asu_only,
                args.format,
                args.max_fit_rmsd,
                args.max_pair_dev,
                args.max_ref_rmsd,
                args.max_axis_dev,
                args.max_angle_dev,
                repeat_arg,
                skip_arg,
                depth,
                error,
                linker,
                linker_arg,
            )
        except Exception as exc:  # backstop: measure() already turns failures into rows
            row = na_row()
            row["status"] = f"error: unexpected {type(exc).__name__}: {exc}"
            if out_path.exists():
                out_path.unlink()
        row["seconds"] = _fmt(time.time() - t0, 3)
        n_ok += row["status"] == "OK"
        write_result(args.out_dir, name, row)
    print(f"ringbuild: {n_ok}/{len(designs)} designs OK", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
