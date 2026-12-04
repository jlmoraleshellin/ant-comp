#!/usr/bin/env python3
"""
Per design, scan which cut around a removed hairpin (how many extra residues to remove on
the left and on the right) and which loop length can plausibly bridge the gap that is
left, from the CA trace of one predicted ring. The per-array-task step of the loopscan
tool; interpretation, traps and the thresholds: .claude/skills/loopscan/SKILL.md.

PREMISE. ONE structure per design holding the FULL ring WITH the hairpins (every ring
chain in one file), one scanned chain (``--chain``) made of R fused repeats, and R spans
(one per repeat, the per-design values arrive in the task file) of 1-based POSITIONS
along that chain in FILE ORDER counting amino acids only. Position p is the p-th amino
acid of the chain as the file lists it: no auth or label numbering is read. The scan is a
purely geometric feasibility test on the CA trace and the backbone atoms N, CA, C, O of
every chain. It is blind to sequence, side chains, hydrogen bonds, the membrane, the
design model and whether any loop of that length actually folds the way the straight
line suggests.

SYMMETRY ASSUMPTION. One (a, b) is applied to every repeat: the contig that reads the
numbers has one value per design. In repeat r the removed residues are
[START_r - a, END_r + b]; the left anchor is i = START_r - a - 1 and the right anchor is
j = END_r + b + 1 (the residues kept on either side). A cut (a, b) is feasible only if it
is feasible in ALL repeats.

THE TEST, per (a, b) and repeat:
  * anchors: i - 1 and j + 1 must exist in the chain, and i-1, i, j, j+1 must not fall
    inside ANOTHER repeat's removed span at this (a, b); removed spans of two repeats must
    not overlap;
  * gap = |CA_i - CA_j|; n_new = max(min_loop, ceil(gap / reach) - 1); infeasible if
    n_new > max_loop or gap > (n_new + 1) * 3.8 (3.8 A is the hard CA-CA bound; with
    reach <= 3.8 the second test cannot fire, it is kept as an independent statement);
  * clearance: the minimum distance from the straight CA_i -> CA_j segment, minus its
    first and last 1.5 A, to every backbone atom (N, CA, C, O) of every residue of every
    chain, EXCLUDING (on the scanned chain only) the positions [i - flank_ignore,
    j + flank_ignore] and every removed span of this (a, b) (those residues are deleted).
    The other chains keep ALL their residues, hairpins included. The distance to the
    segment is computed exactly (point to segment), which is the limit of dense sampling.
    A segment shorter than 3.0 A is replaced by its midpoint. Infeasible below
    min_clearance;
  * turn: theta_in = angle(CA_i - CA_{i-1}, CA_j - CA_i), theta_out = angle(CA_j - CA_i,
    CA_{j+1} - CA_j), 0..180 degrees, 0 = straight on; infeasible if either exceeds
    max_turn.

RANKING. The feasible cuts are sorted by (a + b, loop_len, worst_theta_in +
worst_theta_out, a, b), loop_len = max n_new over the repeats and worst = max over the
repeats (each worst angle rounded to the 0.1 degree the TSV prints before it is summed, so
float noise never decides a rank); ``--candidate K`` picks the K-th. The thresholds are first guesses.

OUTPUT. The table gets (collect_loopscan.py) only the status and the chosen trim_left,
trim_right and loop_len. Everything else stays in this worker's raw per-design TSV: the
design-level fields (trust: chain, chain_n_res, n_chains, resolved spans, lineage depth,
the parameters) repeated on each row, then one row per scanned (a, b, repeat). An error
row never carries a chosen cut (NA, never 0); when the scan ran, its rows are still
written, because they say why nothing was feasible.

Usage (standalone, one task file of ``name<TAB>structure<TAB>spans<TAB>spans_arg<TAB>
depth<TAB>span_error`` lines):
    python loopscan_worker.py --task-file task_0.tsv --n-designs 3 --chain A \\
        --min-loop 3 --max-loop 8 --max-trim-left 6 --max-trim-right 6 --out-dir out/
"""

import argparse
import csv
import math
import re
import sys
import time
from dataclasses import dataclass
from pathlib import Path

import gemmi
import numpy as np

# Defaults, shared with run_loopscan.py (which imports them) so the two never drift.
# All of these are FIRST GUESSES, not tuned on real rings.
DEFAULT_CANDIDATE = 1
# Angstrom of CA-CA span credited per loop residue. 3.8 is the hard bound (a trans
# peptide CA-CA); 3.2 leaves room for the loop not to be fully stretched.
DEFAULT_REACH = 3.2
MAX_REACH = 3.8
DEFAULT_MIN_CLEARANCE = 3.5  # A, straight anchor-to-anchor segment vs backbone atoms
DEFAULT_MAX_TURN = 150.0  # deg
DEFAULT_FLANK_IGNORE = 2  # residues either side of the anchors not tested for clearance
END_MARGIN = 1.5  # A trimmed off each end of the segment before the clearance test
MAX_SCAN_CUTS = 100_000  # (max_trim_left + 1) * (max_trim_right + 1)
BACKBONE = ("N", "CA", "C", "O")
EPS = 1e-9

NA = ""  # the TSV spelling of NA (empty cell)
UNSET = "-"  # a task-file cell is never empty: this marks "none" / "unresolved"

REASONS = (
    "anchor_outside_chain",
    "anchor_in_removed_span",
    "spans_overlap",
    "loop_too_long",
    "gap_beyond_reach",
    "clearance",
    "turn_in",
    "turn_out",
)

# Design-level columns (same value on every row of one design), trust columns first.
DESIGN_FIELDS = [
    "chain",
    "chain_n_res",
    "n_chains",
    "spans",
    "spans_arg",
    "span_lineage_depth",
    "candidate",
    "n_cuts_scanned",
    "n_cuts_feasible",
    "trim_left",
    "trim_right",
    "loop_len",
    "min_loop",
    "max_loop",
    "max_trim_left",
    "max_trim_right",
    "reach",
    "min_clearance",
    "max_turn",
    "flank_ignore",
    "seconds",
]
# One row per scanned (a, b, repeat).
SCAN_FIELDS = [
    "a",
    "b",
    "repeat",
    "removed_start",
    "removed_end",
    "removed_seq",
    "anchor_left",
    "anchor_right",
    "resname_left",
    "resname_right",
    "gap",
    "n_new",
    "clearance",
    "theta_in",
    "theta_out",
    "repeat_feasible",
    "reason",
    "cut_feasible",
    "cut_loop_len",
    "cut_turn_sum",
    "cut_rank",
    "is_chosen",
]
COLUMNS = ["name", "status"] + DESIGN_FIELDS + SCAN_FIELDS


class LoopscanError(Exception):
    """A premise failure of one design: becomes an ``error:`` row, never a failed task."""


# ---------------------------------------------------------------------------
# Spans
# ---------------------------------------------------------------------------

_SPAN = re.compile(r"^\s*(\d+)\s*:\s*(\d+)\s*$")


def parse_span(text: str) -> tuple[int, int]:
    """``START:END`` (1-based positions, both inclusive) -> (start, end)."""
    m = _SPAN.match(text)
    if not m:
        raise LoopscanError(f"span {text!r} is not START:END with positive integers")
    start, end = int(m.group(1)), int(m.group(2))
    if start < 1 or end < start:
        raise LoopscanError(f"span {text!r} must satisfy 1 <= START <= END")
    return start, end


def format_spans(spans: list[tuple[int, int]]) -> str:
    return ",".join(f"{s}:{e}" for s, e in spans)


def parse_spans(text: str) -> list[tuple[int, int]]:
    parts = [p for p in text.split(",") if p.strip()]
    if not parts:
        raise LoopscanError("no span")
    return [parse_span(p) for p in parts]


# ---------------------------------------------------------------------------
# Structure
# ---------------------------------------------------------------------------


@dataclass
class Ring:
    """The scanned chain's CA trace and every backbone atom of every chain."""

    chain: str
    ca: np.ndarray  # (L, 3) CA of the scanned chain, position p at row p-1
    resnames: list[str]
    letters: list[str]
    atoms: np.ndarray  # (M, 3) N, CA, C, O of every amino-acid residue of every chain
    atom_on_chain: np.ndarray  # (M,) bool: atom belongs to the scanned chain
    atom_pos: np.ndarray  # (M,) 1-based position along its own chain (file order)
    n_chains: int

    @property
    def length(self) -> int:
        return len(self.resnames)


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


def refuse_repeated_residues(st: gemmi.Structure) -> None:
    """Refuse a chain that holds the same residue number twice. Must run BEFORE
    ``remove_alternative_conformations()``: gemmi merges two blocks that share a chain ID
    into one chain, and the altloc filter would then silently discard the duplicates."""
    for model in st:
        for chain in model:
            keys = [(r.seqid.num, r.seqid.icode.strip()) for r in chain if _is_amino_acid(r)]
            repeated = sorted({k for k in keys if keys.count(k) > 1})
            if repeated:
                labels = ",".join(f"{n}{i}" for n, i in repeated[:6])
                raise LoopscanError(
                    f"chain {chain.name!r} repeats {len(repeated)} residue number(s) "
                    f"({labels}{', ...' if len(repeated) > 6 else ''}): a chain ID used "
                    f"twice in the file (gemmi merges the blocks). Re-letter the chains "
                    f"first; every position would otherwise be silently wrong"
                )


def load_structure(path: Path) -> gemmi.Structure:
    if not path.exists():
        raise LoopscanError(f"structure missing: {path}")
    try:
        st = gemmi.read_structure(str(path))
    except Exception as exc:  # gemmi raises RuntimeError / ValueError on bad input
        raise LoopscanError(f"cannot read {path.name}: {exc}") from exc
    if len(st) == 0:
        raise LoopscanError(f"no model in {path.name}")
    if len(st) > 1:
        raise LoopscanError(f"{path.name} holds {len(st)} models; loopscan reads one ring per file")
    st.setup_entities()
    refuse_repeated_residues(st)
    st.remove_alternative_conformations()
    st.remove_hydrogens()
    st.remove_waters()
    return st


def read_ring(st: gemmi.Structure, chain_name: str, src: str) -> Ring:
    """The scanned chain and the obstacle atoms, in FILE ORDER, amino acids only. A chain
    with no amino acid (ligand, ion) is ignored; a nucleic acid is an error (its backbone
    is not N, CA, C, O, so it would silently not count as an obstacle)."""
    model = st[0]
    seen: set[str] = set()
    polymer: list[gemmi.Chain] = []
    for chain in model:
        if chain.name in seen:
            raise LoopscanError(f"chain {chain.name!r} appears twice in {src}")
        seen.add(chain.name)
        aa = [r for r in chain if _is_amino_acid(r)]
        if not aa:
            if any(_is_nucleic_acid(r) for r in chain):
                raise LoopscanError(
                    f"chain {chain.name!r} is a nucleic acid; loopscan's obstacle test "
                    f"knows protein backbones only"
                )
            continue
        polymer.append(chain)
    names = [c.name for c in polymer]
    if chain_name not in names:
        raise LoopscanError(
            f"--chain {chain_name!r} is not a polymer chain of the file (polymer chains: "
            f"{', '.join(names) or 'none'})"
        )
    xyz: list[list[float]] = []
    on_chain: list[bool] = []
    pos: list[int] = []
    ca: list[list[float]] = []
    resnames: list[str] = []
    letters: list[str] = []
    for chain in polymer:
        aa = [r for r in chain if _is_amino_acid(r)]
        scanned = chain.name == chain_name
        if scanned:
            missing = [p for p, r in enumerate(aa, start=1) if r.find_atom("CA", "*") is None]
            if missing:
                raise LoopscanError(
                    f"chain {chain_name!r}: {len(missing)} residue(s) have no CA "
                    f"(positions {missing[:5]}); the scan needs the CA of every residue"
                )
        for p, res in enumerate(aa, start=1):
            for atom_name in BACKBONE:
                atom = res.find_atom(atom_name, "*")
                if atom is None:
                    continue
                xyz.append(atom.pos.tolist())
                on_chain.append(scanned)
                pos.append(p)
            if scanned:
                ca.append(res.find_atom("CA", "*").pos.tolist())
                resnames.append(res.name)
                letters.append(_letter(res))
    return Ring(
        chain=chain_name,
        ca=np.asarray(ca, dtype=float),
        resnames=resnames,
        letters=letters,
        atoms=np.asarray(xyz, dtype=float),
        atom_on_chain=np.asarray(on_chain, dtype=bool),
        atom_pos=np.asarray(pos, dtype=int),
        n_chains=len(polymer),
    )


# ---------------------------------------------------------------------------
# Geometry
# ---------------------------------------------------------------------------


def turn_angle(v1: np.ndarray, v2: np.ndarray) -> float:
    """Angle between two vectors in degrees, 0 = same direction, 180 = reversed."""
    n1, n2 = float(np.linalg.norm(v1)), float(np.linalg.norm(v2))
    if n1 < EPS or n2 < EPS:
        raise LoopscanError("two consecutive CA coincide (zero-length vector)")
    cos = float(np.dot(v1, v2)) / (n1 * n2)
    return math.degrees(math.acos(max(-1.0, min(1.0, cos))))


def segment_clearance(points: np.ndarray, start: np.ndarray, end: np.ndarray) -> float:
    """Minimum distance from ``points`` to the segment start-end (inf when there are no
    points). Exact point-to-segment distance."""
    if len(points) == 0:
        return math.inf
    d = end - start
    dd = float(np.dot(d, d))
    if dd < EPS:
        return float(np.min(np.linalg.norm(points - start, axis=1)))
    t = np.clip((points - start) @ d / dd, 0.0, 1.0)
    closest = start + t[:, None] * d
    return float(np.min(np.linalg.norm(points - closest, axis=1)))


def loop_length(gap: float, reach: float, min_loop: int) -> int:
    return max(min_loop, math.ceil(gap / reach - EPS) - 1)


# ---------------------------------------------------------------------------
# The scan
# ---------------------------------------------------------------------------


@dataclass
class ScanResult:
    rows: list[dict[str, str]]  # one per (a, b, repeat); cut-level fields not yet filled
    cuts: list[dict]  # one per (a, b): feasible, loop_len, turn_sum, rank
    feasible: list[tuple[int, int]]  # ranked, best first


def _fmt(value: float, digits: int) -> str:
    return f"{value:.{digits}f}"


def scan(
    ring: Ring,
    spans: list[tuple[int, int]],
    min_loop: int,
    max_loop: int,
    max_trim_left: int,
    max_trim_right: int,
    reach: float,
    min_clearance: float,
    max_turn: float,
    flank_ignore: int,
) -> ScanResult:
    length = ring.length
    # The spans themselves (zero trim) must sit inside the chain and not overlap.
    for s, e in spans:
        if e > length:
            raise LoopscanError(
                f"span {s}:{e} runs past the end of chain {ring.chain!r} ({length} residues "
                f"counting amino acids only, file order)"
            )
    ordered = sorted(spans)
    for (s1, e1), (s2, e2) in zip(ordered, ordered[1:]):
        if s2 <= e1:
            raise LoopscanError(f"spans {s1}:{e1} and {s2}:{e2} overlap")

    rows: list[dict[str, str]] = []
    cuts: list[dict] = []
    for a in range(max_trim_left + 1):
        for b in range(max_trim_right + 1):
            removed = [(s - a, e + b) for s, e in spans]
            overlapping = set()
            for r1 in range(len(removed)):
                for r2 in range(r1 + 1, len(removed)):
                    lo1, hi1 = removed[r1]
                    lo2, hi2 = removed[r2]
                    if lo1 <= hi2 and lo2 <= hi1:
                        overlapping.update((r1, r2))
            cut_rows: list[dict[str, str]] = []
            flags: list[bool] = []
            n_news: list[int] = []
            thin: list[float] = []
            thout: list[float] = []
            for r, (lo, hi) in enumerate(removed):
                i, j = lo - 1, hi + 1
                row = {c: NA for c in SCAN_FIELDS}
                row.update(
                    a=str(a),
                    b=str(b),
                    repeat=str(r + 1),
                    removed_start=str(lo),
                    removed_end=str(hi),
                    anchor_left=str(i),
                    anchor_right=str(j),
                )
                reasons: list[str] = []
                if i - 1 < 1 or j + 1 > length:
                    reasons.append("anchor_outside_chain")
                else:
                    row["removed_seq"] = "".join(ring.letters[lo - 1 : hi])
                    row["resname_left"] = ring.resnames[i - 1]
                    row["resname_right"] = ring.resnames[j - 1]
                    for s2, (lo2, hi2) in enumerate(removed):
                        if s2 != r and any(lo2 <= p <= hi2 for p in (i - 1, i, j, j + 1)):
                            reasons.append("anchor_in_removed_span")
                            break
                    if r in overlapping:
                        reasons.append("spans_overlap")
                    p_im1, p_i = ring.ca[i - 2], ring.ca[i - 1]
                    p_j, p_jp1 = ring.ca[j - 1], ring.ca[j]
                    gap = float(np.linalg.norm(p_j - p_i))
                    if gap < EPS:
                        raise LoopscanError(f"CA of anchors {i} and {j} coincide")
                    n_new = loop_length(gap, reach, min_loop)
                    if n_new > max_loop:
                        reasons.append("loop_too_long")
                    if gap > (n_new + 1) * MAX_REACH + EPS:
                        reasons.append("gap_beyond_reach")
                    # clearance
                    if gap > 2 * END_MARGIN:
                        f0, f1 = END_MARGIN / gap, 1.0 - END_MARGIN / gap
                    else:
                        f0 = f1 = 0.5
                    seg0 = p_i + f0 * (p_j - p_i)
                    seg1 = p_i + f1 * (p_j - p_i)
                    excluded = np.zeros(length + 2, dtype=bool)
                    excluded[max(i - flank_ignore, 0) : min(j + flank_ignore, length + 1) + 1] = True
                    for lo2, hi2 in removed:
                        excluded[max(lo2, 0) : min(hi2, length + 1) + 1] = True
                    keep = ~(ring.atom_on_chain & excluded[ring.atom_pos])
                    clearance = segment_clearance(ring.atoms[keep], seg0, seg1)
                    if clearance < min_clearance:
                        reasons.append("clearance")
                    th_in = turn_angle(p_i - p_im1, p_j - p_i)
                    th_out = turn_angle(p_j - p_i, p_jp1 - p_j)
                    if th_in > max_turn:
                        reasons.append("turn_in")
                    if th_out > max_turn:
                        reasons.append("turn_out")
                    row.update(
                        gap=_fmt(gap, 3),
                        n_new=str(n_new),
                        clearance="inf" if math.isinf(clearance) else _fmt(clearance, 3),
                        theta_in=_fmt(th_in, 1),
                        theta_out=_fmt(th_out, 1),
                    )
                    n_news.append(n_new)
                    thin.append(th_in)
                    thout.append(th_out)
                ok = not reasons
                row["repeat_feasible"] = str(ok)
                row["reason"] = "ok" if ok else "|".join(reasons)
                flags.append(ok)
                cut_rows.append(row)
            cut_ok = all(flags)
            loop_len = max(n_news) if len(n_news) == len(removed) else None
            # Rounded to the 0.1 degree the TSV prints: the ranking must not be decided
            # by float noise (two straight cuts read 1e-7 vs 3e-7 degrees).
            turn_sum = (
                round(round(max(thin), 1) + round(max(thout), 1), 1)
                if len(thin) == len(removed)
                else None
            )
            cuts.append(
                dict(a=a, b=b, feasible=cut_ok, loop_len=loop_len, turn_sum=turn_sum, rows=cut_rows)
            )
            rows.extend(cut_rows)

    feasible_cuts = [c for c in cuts if c["feasible"]]
    feasible_cuts.sort(key=lambda c: (c["a"] + c["b"], c["loop_len"], c["turn_sum"], c["a"], c["b"]))
    for rank, c in enumerate(feasible_cuts, start=1):
        c["rank"] = rank
    for c in cuts:
        for row in c["rows"]:
            row["cut_feasible"] = str(c["feasible"])
            if c["loop_len"] is not None:
                row["cut_loop_len"] = str(c["loop_len"])
            if c["turn_sum"] is not None:
                row["cut_turn_sum"] = _fmt(c["turn_sum"], 1)
            if c["feasible"]:
                row["cut_rank"] = str(c["rank"])
    return ScanResult(rows=rows, cuts=cuts, feasible=[(c["a"], c["b"]) for c in feasible_cuts])


def reason_tally(cuts: list[dict]) -> str:
    """For the status text of 'nothing feasible': how many cuts each reason blocks."""
    counts = {k: 0 for k in REASONS}
    for c in cuts:
        seen = set()
        for row in c["rows"]:
            seen.update(x for x in row["reason"].split("|") if x and x != "ok")
        for k in seen:
            counts[k] += 1
    parts = [f"{k} {n}" for k, n in counts.items() if n]
    return ", ".join(parts) or "none"


# ---------------------------------------------------------------------------
# One design
# ---------------------------------------------------------------------------


def blank_design(params: dict) -> dict[str, str]:
    row = {c: NA for c in DESIGN_FIELDS}
    row["chain"] = params["chain"]
    for k in (
        "candidate",
        "min_loop",
        "max_loop",
        "max_trim_left",
        "max_trim_right",
        "reach",
        "min_clearance",
        "max_turn",
        "flank_ignore",
    ):
        row[k] = str(params[k])
    return row


def measure(
    src: Path,
    spans_text: str,
    spans_arg: str,
    depth: str,
    span_error: str,
    params: dict,
) -> tuple[str, dict[str, str], list[dict[str, str]]]:
    """One design -> (status, design-level fields, scan rows). Raises nothing for a
    premise failure: returns an ``error:`` status with the design fields measured so far
    and, when the scan ran, its rows. The chosen trim_left / trim_right / loop_len are
    filled only for an ``OK`` status."""
    design = blank_design(params)
    if spans_arg != UNSET:
        design["spans_arg"] = spans_arg
    if depth != UNSET:
        design["span_lineage_depth"] = depth
    scan_rows: list[dict[str, str]] = []
    try:
        if span_error != UNSET:
            raise LoopscanError(f"could not resolve --span {spans_arg!r}: {span_error}")
        spans = parse_spans(spans_text)
        design["spans"] = format_spans(spans)
        st = load_structure(src)
        ring = read_ring(st, params["chain"], src.name)
        design["chain_n_res"] = str(ring.length)
        design["n_chains"] = str(ring.n_chains)
        result = scan(
            ring,
            spans,
            params["min_loop"],
            params["max_loop"],
            params["max_trim_left"],
            params["max_trim_right"],
            params["reach"],
            params["min_clearance"],
            params["max_turn"],
            params["flank_ignore"],
        )
        scan_rows = result.rows
        design["n_cuts_scanned"] = str(len(result.cuts))
        design["n_cuts_feasible"] = str(len(result.feasible))
        if not result.feasible:
            raise LoopscanError(
                f"no feasible cut among {len(result.cuts)} scanned (cuts blocked by: "
                f"{reason_tally(result.cuts)})"
            )
        k = params["candidate"]
        if len(result.feasible) < k:
            raise LoopscanError(
                f"only {len(result.feasible)} feasible cut(s) among {len(result.cuts)} "
                f"scanned; --candidate {k} asked for the {k}-th"
            )
        a, b = result.feasible[k - 1]
        chosen = next(c for c in result.cuts if c["a"] == a and c["b"] == b)
        for row in chosen["rows"]:
            row["is_chosen"] = "True"
        for c in result.cuts:
            if c is not chosen:
                for row in c["rows"]:
                    row["is_chosen"] = "False"
        design["trim_left"] = str(a)
        design["trim_right"] = str(b)
        design["loop_len"] = str(chosen["loop_len"])
        return "OK", design, scan_rows
    except Exception as exc:  # noqa: BLE001 - every failure of one design is data
        expected = isinstance(exc, (LoopscanError, ValueError))
        status = "error: " + (str(exc) if expected else f"unexpected {type(exc).__name__}: {exc}")
        design["trim_left"] = design["trim_right"] = design["loop_len"] = NA
        return " ".join(status.split()), design, scan_rows


# ---------------------------------------------------------------------------
# Task driver
# ---------------------------------------------------------------------------


def read_task_file(path: Path, expect: int) -> list[tuple[str, ...]]:
    """``name, structure, spans, spans_arg, span_lineage_depth, span_error`` per design
    (tab-separated, no empty cell: '-' marks none / unresolved); the count must match
    the manifest line's, so a half-visible task file is a named failure, not a short run."""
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
                    f"fields (name, structure, spans, spans_arg, span_lineage_depth, "
                    f"span_error), got {line!r}"
                )
            designs.append(tuple(fields))
    if len(designs) != expect:
        raise SystemExit(
            f"FATAL: {path} holds {len(designs)} design(s) but the manifest line said "
            f"{expect}: refusing to run a partial task"
        )
    return designs


def write_result(
    out_dir: Path,
    name: str,
    status: str,
    design: dict[str, str],
    scan_rows: list[dict[str, str]],
) -> None:
    path = out_dir / f"{name}.tsv"
    tmp = out_dir / f".{name}.tsv.tmp"
    with open(tmp, "w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(COLUMNS)
        head = [name, status] + [design.get(c, NA) for c in DESIGN_FIELDS]
        if not scan_rows:
            writer.writerow(head + [NA] * len(SCAN_FIELDS))
        for row in scan_rows:
            writer.writerow(head + [row.get(c, NA) for c in SCAN_FIELDS])
    tmp.replace(path)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--task-file", type=Path, required=True)
    parser.add_argument("--n-designs", type=int, required=True)
    parser.add_argument("--chain", required=True)
    parser.add_argument("--min-loop", type=int, required=True)
    parser.add_argument("--max-loop", type=int, required=True)
    parser.add_argument("--max-trim-left", type=int, required=True)
    parser.add_argument("--max-trim-right", type=int, required=True)
    parser.add_argument("--candidate", type=int, default=DEFAULT_CANDIDATE)
    parser.add_argument("--reach", type=float, default=DEFAULT_REACH)
    parser.add_argument("--min-clearance", type=float, default=DEFAULT_MIN_CLEARANCE)
    parser.add_argument("--max-turn", type=float, default=DEFAULT_MAX_TURN)
    parser.add_argument("--flank-ignore", type=int, default=DEFAULT_FLANK_IGNORE)
    parser.add_argument("--out-dir", type=Path, required=True)
    args = parser.parse_args(argv)

    params = dict(
        chain=args.chain,
        min_loop=args.min_loop,
        max_loop=args.max_loop,
        max_trim_left=args.max_trim_left,
        max_trim_right=args.max_trim_right,
        candidate=args.candidate,
        reach=args.reach,
        min_clearance=args.min_clearance,
        max_turn=args.max_turn,
        flank_ignore=args.flank_ignore,
    )
    designs = read_task_file(args.task_file, args.n_designs)
    args.out_dir.mkdir(parents=True, exist_ok=True)
    n_ok = 0
    for name, structure, spans_text, spans_arg, depth, span_error in designs:
        t0 = time.time()
        try:
            status, design, scan_rows = measure(
                Path(structure), spans_text, spans_arg, depth, span_error, params
            )
        except Exception as exc:  # backstop: measure() already turns failures into rows
            status = f"error: unexpected {type(exc).__name__}: {exc}"
            design, scan_rows = blank_design(params), []
        design["seconds"] = _fmt(time.time() - t0, 3)
        n_ok += status == "OK"
        write_result(args.out_dir, name, status, design, scan_rows)
    print(f"loopscan: {n_ok}/{len(designs)} designs OK", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
