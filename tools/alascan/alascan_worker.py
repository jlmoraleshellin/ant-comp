#!/usr/bin/env python3
"""
HOW MUCH OF THE INTERFACE ENERGY DOES ONE DESIGNED SIDE CHAIN CARRY?

Per design, per named binder position: mutate that residue to alanine (``--mutate-to``),
repack the SAME neighbourhood as the wild type, and record the change in Rosetta's
interface energy. ``ddg = dG(mutant) - dG(wild type)`` in REU, so **POSITIVE means
removing the side chain WEAKENED binding, i.e. the residue contributes**. Also records,
on the wild-type repacked pose, the direct two-body interaction energy of each scanned
residue with the target chains, total and by term (REU, NEGATIVE = favourable).

THE PREMISE. One structure file per design holding the binder chain(s) and the target
chain(s) of a bound complex, already relaxed with hydrogens by the ``pyrosetta`` tool
(``-i pyrosetta_<label>_path``), plus ``--positions``: 1-BASED positions along the binder
chains' protein residues IN POSE ORDER (the order PyRosetta read them, which is file
order), never residue numbers. The quantity is the SAME ONE ``pyrosetta_<label>_if_dG``
reports: the ref2015 score function created exactly as the bundled ``pyrosetta`` tool
creates it, and ``InterfaceAnalyzerMover`` built from the dock-chains string with
``set_pack_separated(True)`` and ``set_compute_packstat(True)``, applied to a clone --
so ``input_dg`` (the input pose scored with no repack of ours) must reproduce the stored
``pyrosetta_<label>_if_dG`` of the same row to within the analyzer's own packing noise.
That identity is the invariant a verifier checks. ``input_dg`` IS A SINGLE ANALYZER
DRAW, not a mean: the yardstick for "within noise" is the row's own ``wt_dg_sd``, an
UPPER BOUND on the analyzer-only noise (it also carries our repack's spread).

WHEN THE NUMBERS ARE MEANINGLESS.

* On an UNRELAXED structure. InterfaceAnalyzer repacks only the separated partners, so a
  predictor's clashes land entirely in the bound state and every dG (and therefore every
  ddG) is dominated by ``fa_rep``. Score the relaxed pose.
* On a file with NO HYDROGENS on a scanned histidine. PyRosetta would build them itself
  and CHOOSE the tautomer, so the wild-type side chain would not be the designed one.
  Such a design is an ERROR ROW here, never a number.
* As a PROTONATION measurement. This removes a NEUTRAL side chain; it does not protonate
  it. A large ddG says the neutral His carries interface energy, which is the necessary
  condition for protonation to break something -- not the sufficient one. The pKa is
  ``propka``; which ring nitrogen accepts or donates is ``hisbond``.
* Across provenances. A ddG from a relaxed pose and one from a raw prediction are not
  one population; nor are two leaves run with different ``--repack-radius``,
  ``--mutate-to``, ``--minimize`` or ``--nrepeats``. Every one of those is echoed.

WHAT EACH COLUMN IS BLIND TO is in ``.claude/skills/alascan/SKILL.md``; the short form:
these are Rosetta energy units on ONE static repacked conformation, with a fixed
backbone. No entropy, no water, no conformational change on mutation, no affinity.

Errors are recorded as data (a status starting with ``error:``) so a partial array still
collects, and an error row keeps the echo and the trust facts established before the
failure with every science column NA. NA IS NEVER 0: 0 REU is a measurement ("this side
chain contributes nothing") and decides whether a filter keeps the row.

Normally invoked per array task by the alascan tool -- run ``sapia run alascan`` rather
than calling this directly. Standalone, for one design (needs ``pyrosetta`` importable)::

    python alascan_worker.py --task-file one.tsv --binder-chains A --target-chains B \\
        --if-partners B_A --positions-arg '12,45' --expect-resname HIS \\
        --repack-radius 8.0 --nrepeats 3 --seed 1 --mutate-to ALA --minimize none \\
        --out-dir /tmp/alascan_check

MODULE-LEVEL IMPORTS ARE STANDARD LIBRARY ONLY, and must stay that way: run_alascan.py
and collect_alascan.py import this file for the shared constants and parsers, so a
module-level failure here would break tool DISCOVERY for every ``sapia`` command -- and
this same file runs inside the tool image, which has no prosapia. ``pyrosetta`` is
imported inside the functions that use it.
"""

import argparse
import csv
import hashlib
import math
import sys
from pathlib import Path
from typing import Any

# --- the quantity: copied from the bundled pyrosetta tool so the two agree ---------
# prosapia/tools/pyrosetta/pyrosetta_worker.py (commit 08b84ba, prosapia
# 0.1.0.post56.dev0): same init flags, same score function, same analyzer settings.
# CHANGING EITHER LINE MAKES alascan_input_dg A DIFFERENT QUANTITY FROM pyrosetta_if_dG.
INIT_FLAGS = "-mute all -ignore_unrecognized_res -ignore_zero_occupancy false"
SCOREFXN = "ref2015"

# Per-centre column sets, as in propka. Past the cap every row-level column and
# centres_spec still covers every centre; centres_reported says how many got columns.
MAX_CENTRE_COLUMNS = 4

# The 20 canonical amino acids, the only legal --mutate-to targets.
AMINO_ACIDS = (
    "ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE",
    "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL",
)

# Spellings of one residue that --expect-resname accepts as that residue. PyRosetta
# canonicalises every histidine variant to name3 'HIS' on load, so the aliases matter
# for what the CALLER may type, and the centre<k>_resname echo is always the name3
# PyRosetta read (HIS for a file that said HIE: the tautomer lives in hisbond).
RESNAME_ALIASES = {
    "HIS": ("HIS", "HID", "HIE", "HIP", "HSD", "HSE", "HSP"),
    "ASP": ("ASP", "ASH"),
    "GLU": ("GLU", "GLH"),
    "LYS": ("LYS", "LYN"),
    "CYS": ("CYS", "CYX", "CYM"),
}
EXPECT_RESNAME_NONE = "none"

# --minimize: 'none' is repack only with the backbone AND the chi angles fixed after
# packing; 'sc' adds a side-chain (chi-only) minimisation of the repack set.
MINIMIZE_NONE = "none"
MINIMIZE_SC = "sc"
MINIMIZE_MODES = (MINIMIZE_NONE, MINIMIZE_SC)

DEFAULT_REPACK_RADIUS = 8.0
DEFAULT_NREPEATS = 3
DEFAULT_SEED = 1
DEFAULT_MUTATE_TO = "ALA"
DEFAULT_DESIGNS_PER_TASK = 2

# Set by run_alascan.py in the sub-manifest when --expect-binder-len-col resolved
# nowhere: a check asked for and impossible is an error row, never a skipped check.
UNRESOLVED_EXPECT = "__unresolved__"

# The by-term split of a scanned residue's pair energy with the target, in the order the
# columns are written. 'hbond' is the SUM of the four hbond score terms read off the
# pair edge: hbond_bb_sc and hbond_sc are pairwise-decomposed by Rosetta, the two
# backbone-backbone terms are NOT (they read 0 on an edge by default), which is correct
# for a side chain's contribution. 'other' is total minus the five, i.e. the remaining
# short-range two-body terms of ref2015 -- ANY of them, not a closed list (lk_ball_wtd
# and dslf_fa13 are the ones that normally carry it, but a term added to the function,
# or any other pairwise term with weight, lands here too).
PAIR_TERMS = ("fa_atr", "fa_rep", "fa_sol", "fa_elec", "hbond", "other")

# The per-centre fields, in column order. 'idx1' is the 1-BASED POSITION SUPPLIED for
# this centre, i.e. the k-th value of --positions: THE JOIN KEY back to whatever
# produced the positions (hisbond's centre<k>_idx1, propka's centre<k>_resnum via the
# chain, atomiumph's centre<k>_idx1). 'resname' is PyRosetta's name3 echo.
CENTRE_FIELDS = (
    "idx1",
    "chain",
    "resnum",
    "resname",
    "ddg_mean",
    "ddg_sd",
    *[f"e_target_{t}" for t in ("total", *PAIR_TERMS)],
)
CENTRE_STR_FIELDS = frozenset({"chain", "resname"})
CENTRE_INT_FIELDS = frozenset({"idx1", "resnum"})
# NA when --nrepeats is 1: a standard deviation over one sample is not 0, it is absent.
CENTRE_SD_FIELDS = frozenset({"ddg_sd"})

# Bare metric names; collect_alascan.py hands them to the driver. TRUST FIRST.
TRUST_COLUMNS = [
    # The spec these if_* numbers describe, as pyrosetta_if_partners does.
    "if_partners",
    "binder_chains",
    "target_chains",
    # Every chain LETTER the pose carries, in pose order: the set --binder-chains and
    # --target-chains are checked against. NOT the same thing as n_chains, which is
    # Rosetta's own conformation chain count (a chain break, a ligand or a terminal
    # patch can make n_chains LARGER than the number of letters, which is normal).
    "chain_ids_found",
    "n_res",
    "n_chains",
    "binder_chains_n_res",
    "target_n_res",
    "expect_binder_len",
    # The --positions template verbatim (provenance of every position on the row) and
    # this design's resolved positions, every one of them including past the cap.
    "centres_source",
    "centres_spec",
    # 0 = every island came from the design's OWN table; otherwise the DEEPEST island.
    # A LITERAL --positions list (no braces) resolves no island at all and also reports
    # 0: read it with centres_source, which shows whether there were islands.
    "centres_lineage_depth",
    "centres_n",
    "centres_reported",
    # How many positions were read AND matched --expect-resname. NA (never a count)
    # when --expect-resname is 'none': not checked is not 'checked and matched'.
    "centres_resname_ok",
    "expect_resname",
    "structure_has_hydrogens",
    "mutate_to",
    "repack_radius",
    "nrepeats",
    "seed",
    "minimize",
    "scorefxn",
    "pyrosetta_version",
]
SCIENCE_COLUMNS = [
    # dG_separated of the INPUT pose with no repack of ours: the invariant against
    # pyrosetta_<label>_if_dG. REU, MORE NEGATIVE = STRONGER.
    "input_dg",
    "wt_dg_mean",
    "wt_dg_sd",
    # wt_dg_mean - input_dg. Large magnitude = our repack moved the interface energy.
    "wt_minus_input",
    "n_repack_res",
    *[
        f"centre{k}_{field}"
        for k in range(1, MAX_CENTRE_COLUMNS + 1)
        for field in CENTRE_FIELDS
    ],
    "ddg_all_mean",
    "ddg_all_sd",
    # 1 when there is only one centre, so 'all' is a second, independent sample of that
    # one mutation rather than a combination.
    "ddg_all_is_single",
    # ddg_all - sum(single ddg), REU. POSITIVE = the centres together matter more than
    # the sum of their parts. NA when there is only one centre.
    "ddg_cooperativity",
]
METRIC_COLUMNS = TRUST_COLUMNS + SCIENCE_COLUMNS
RESULT_COLUMNS = ["name", "status", "path", *METRIC_COLUMNS]

# Echo of the question rather than a measurement: set before anything can fail and kept
# on every error row.
ECHO_COLUMNS = {
    "if_partners",
    "binder_chains",
    "target_chains",
    "centres_source",
    "expect_resname",
    "mutate_to",
    "repack_radius",
    "nrepeats",
    "seed",
    "minimize",
    "scorefxn",
}

# State labels. They name the seed stream as well as the kept pose files, so renaming
# one changes every number of a rerun.
STATE_INPUT = "input"
STATE_WT = "wt"
STATE_ALL = "all"


class StructureError(ValueError):
    """The structure was read but is not what this tool was pointed at."""


class Args(argparse.Namespace):
    task_file: Path
    binder_chains: str
    target_chains: str
    if_partners: str
    positions_arg: str
    expect_resname: str
    repack_radius: float
    nrepeats: int
    seed: int
    mutate_to: str
    minimize: str
    keep_poses: bool
    input_column: str
    out_dir: Path


# --- parsers shared with run_alascan.py (one definition, not a hand-kept copy) -----


def split_list(value: str) -> list[str]:
    return [tok.strip() for tok in value.split(",") if tok.strip()]


def parse_positions(text: str) -> list[int]:
    """``'12,45'`` -> ``[12, 45]``: 1-BASED positions along the binder chains.

    Raises on anything malformed. The position list defines the question, so guessing
    at it is never right: a bad list is refused at submit AND here.
    """
    positions: list[int] = []
    for part in text.split(","):
        part = part.strip()
        if not part:
            raise ValueError(
                f"empty position in {text!r}; expected comma-separated 1-based "
                f"positions along the binder chains, e.g. '12,45'"
            )
        try:
            value = int(part)
        except ValueError:
            raise ValueError(
                f"position {part!r} in {text!r} is not an integer; expected "
                f"comma-separated 1-based positions, e.g. '12,45'"
            ) from None
        if value < 1:
            raise ValueError(
                f"position {value} in {text!r} is not >= 1; positions are 1-BASED "
                f"along the binder chains, so 0 is never one of them"
            )
        positions.append(value)
    if not positions:
        raise ValueError("the position list is empty: there is nothing to scan")
    if len(set(positions)) != len(positions):
        dup = sorted({p for p in positions if positions.count(p) > 1})
        raise ValueError(
            f"position(s) {dup} appear twice in {text!r}; one residue scanned twice "
            f"would be mutated twice in the all-centres mutant and double-counted in "
            f"ddg_cooperativity"
        )
    return positions


def parse_mutate_to(text: str) -> str:
    """The mutation target as an upper-case canonical three-letter name."""
    name = text.strip().upper()
    if name not in AMINO_ACIDS:
        raise ValueError(
            f"--mutate-to {text!r} is not one of the 20 canonical amino acids "
            f"({', '.join(AMINO_ACIDS)}); a non-canonical target would need a patch "
            f"this tool does not carry"
        )
    return name


def parse_expect_resname(text: str) -> str:
    """``''``/``'none'`` -> ``'none'``; otherwise a canonical three-letter name.

    An alias (HIE, HID, ...) is accepted and canonicalised, because PyRosetta reports
    every histidine as name3 ``HIS`` and the check is made against that.
    """
    name = (text or "").strip().upper()
    if not name or name == EXPECT_RESNAME_NONE.upper():
        return EXPECT_RESNAME_NONE
    for canonical, aliases in RESNAME_ALIASES.items():
        if name in aliases:
            return canonical
    if name not in AMINO_ACIDS:
        raise ValueError(
            f"--expect-resname {text!r} is neither one of the 20 canonical amino "
            f"acids nor a known alias of one ({', '.join(sorted(a for al in RESNAME_ALIASES.values() for a in al))})"
        )
    return name


def parse_minimize(text: str) -> str:
    mode = (text or "").strip().lower()
    if mode not in MINIMIZE_MODES:
        raise ValueError(
            f"--minimize {text!r} is not one of {', '.join(MINIMIZE_MODES)}"
        )
    return mode


def parse_interface_spec(spec: str) -> tuple[list[str], list[str]]:
    """``'B_A'`` -> ``(['B'], ['A'])``. Syntax only; the pose check is in measure()."""
    if spec.count("_") != 1:
        raise ValueError(
            f"interface spec {spec!r} must hold exactly one underscore, as "
            f"'<chains>_<chains>' (e.g. 'B_A', 'ABC_D')"
        )
    left, right = spec.split("_")
    if not left or not right:
        raise ValueError(f"interface spec {spec!r} has an empty side")
    letters = list(left) + list(right)
    if len(set(letters)) != len(letters):
        raise ValueError(f"interface spec {spec!r} repeats a chain letter")
    return list(left), list(right)


def _parse_expect(raw: str, column: str) -> int | None:
    """An expected binder length from a table cell: an integer, or a sequence's length.

    Anything else raises: a silently ignored check is worse than no check.
    """
    text = raw.strip()
    if not text:
        return None
    if text == UNRESOLVED_EXPECT:
        raise ValueError(
            f"the binder-length check was asked for but {column} resolves nowhere for "
            f"this design (neither on its own row nor on any ancestor); a check that "
            f"cannot be made is an error, not a skipped check"
        )
    try:
        return int(text)
    except ValueError:
        pass
    # '60.0' is the same length: pandas floats an int column once any row is NA.
    try:
        value = float(text)
    except ValueError:
        pass
    else:
        if value.is_integer():
            return int(value)
        raise ValueError(
            f"{column} holds {raw!r}, which is not a whole number of residues; a "
            f"binder length cannot be fractional"
        )
    seq = text.replace(" ", "").upper()
    if seq.isalpha():
        return len(seq)
    raise ValueError(
        f"{column} holds {raw!r}, which is neither an integer length nor a plain "
        f"one-letter sequence; the binder-length check cannot be made"
    )


# --- determinism ------------------------------------------------------------------


def derive_seed(base: int, name: str, state: str, repeat: int) -> int:
    """A deterministic per-(design, state, repeat) RNG seed in [1, 2**31 - 1].

    sha256 of the four parts, NOT ``hash()`` (which is salted per process). The seed
    therefore does not depend on how designs were packed into tasks or on the order
    they were read in, so a rerun with the same ``--seed`` is byte-identical.
    """
    key = f"{int(base)}|{name}|{state}|{int(repeat)}".encode()
    return int(hashlib.sha256(key).hexdigest()[:8], 16) % (2**31 - 2) + 1


def _set_seed(seed: int) -> None:
    """Point Rosetta's global RNG at ``seed``.

    Raises if neither binding spelling exists: an unseeded run would still produce
    numbers, and they would silently not be reproducible, which is the failure this
    tool must not have.
    """
    from pyrosetta import rosetta

    generator = rosetta.numeric.random.rg()
    for attempt in (lambda: generator.set_seed(int(seed)),
                    lambda: generator.set_seed("mt19937", int(seed))):
        try:
            attempt()
            return
        except Exception:  # noqa: BLE001 - try the other binding spelling
            continue
    raise RuntimeError(
        "could not seed Rosetta's RNG: numeric.random.rg().set_seed accepted neither "
        "(int) nor (str, int) in this PyRosetta build. Every number this tool writes "
        "would be irreproducible, so the design is refused rather than measured"
    )


# --- PyRosetta plumbing -----------------------------------------------------------

_INITIALISED = False


def init_pyrosetta() -> None:
    """``pyrosetta.init`` with the bundled tool's flags, once per process."""
    global _INITIALISED
    if _INITIALISED:
        return
    import pyrosetta

    pyrosetta.init(INIT_FLAGS)
    _INITIALISED = True


def pyrosetta_version() -> str:
    """A version string for the build that produced the numbers (never a silent ''),"""
    try:
        from importlib.metadata import version

        return str(version("pyrosetta"))
    except Exception:  # noqa: BLE001 - fall through to Rosetta's own string
        pass
    try:
        from pyrosetta import rosetta

        return str(rosetta.utility.Version.version())
    except Exception:  # noqa: BLE001
        return "unknown"


def _resolve(module_names: tuple[str, ...], attr: str) -> Any:
    """The first ``<module>.<attr>`` that exists, else a loud error naming both."""
    from pyrosetta import rosetta

    for module_name in module_names:
        node: Any = rosetta
        for part in module_name.split("."):
            node = getattr(node, part, None)
            if node is None:
                break
        if node is not None and hasattr(node, attr):
            return getattr(node, attr)
    raise RuntimeError(
        f"this PyRosetta build has {attr} in none of "
        f"{', '.join('rosetta.' + m for m in module_names)}"
    )


def interface_dg(pose: Any, sfxn: Any, spec: str) -> float:
    """``dG_separated`` for ``spec`` -- THE SAME CALL the bundled pyrosetta tool makes.

    InterfaceAnalyzerMover built from the dock-chains string (newer builds only take a
    DockingPartners object), ``set_scorefunction``, ``set_pack_separated(True)``,
    ``set_compute_packstat(True)``, applied to a CLONE so the caller's pose is not
    touched. REU, MORE NEGATIVE = STRONGER BINDING. The separated state is REPACKED, so
    this value carries the packer's own noise even with no repack of ours.
    """
    from pyrosetta import rosetta

    if hasattr(rosetta.core.pose, "DockingPartners"):
        partners = rosetta.core.pose.DockingPartners.docking_partners_from_string(spec)
        analyzer = rosetta.protocols.analysis.InterfaceAnalyzerMover(partners)
    else:
        analyzer = rosetta.protocols.analysis.InterfaceAnalyzerMover(spec)
    analyzer.set_scorefunction(sfxn)
    analyzer.set_pack_separated(True)
    analyzer.set_compute_packstat(True)
    analyzer.apply(pose.clone())
    return float(analyzer.get_interface_dG())


def mutate(pose: Any, position: int, resname: str) -> None:
    """Replace residue ``position`` with ``resname``, backbone kept, no packing.

    The side chain is rebuilt with ideal internal geometry; the repack that follows is
    the SAME one the wild type gets, which is what makes the difference of the two dG
    values cancel the protocol. A refusal (or a silent no-op) raises.
    """
    mutator_cls = _resolve(("protocols.simple_moves", "protocols.minimization_packing"),
                           "MutateResidue")
    mutator_cls(position, resname).apply(pose)
    got = pose.residue(position).name3()
    if got != resname:
        raise RuntimeError(
            f"mutation of residue {position} to {resname} left {got} in the pose; "
            f"PyRosetta refused the mutation"
        )


def repack(pose: Any, sfxn: Any, repack_set: set[int], minimize: str) -> None:
    """Repack ``repack_set`` (and only it) with extra chi sampling, then optionally
    minimise those side chains.

    The packer task is IDENTICAL for the wild type and for every mutant -- the same
    residues, the same options, restrict_to_repacking everywhere (the mutation was
    already applied by ``mutate``) -- which is the whole reason a ddG from this protocol
    means anything: what the protocol itself does cancels in the difference.

    include_current keeps the input rotamer in the rotamer set (so a repack can never
    make the pose worse than it started by missing it), ex1/ex2 are the extra chi
    sampling of the usual Rosetta ddG protocol.
    """
    from pyrosetta import rosetta

    task = rosetta.core.pack.task.TaskFactory.create_packer_task(pose)
    for i in range(1, pose.total_residue() + 1):
        residue_task = task.nonconst_residue_task(i)
        if i not in repack_set:
            residue_task.prevent_repacking()
            continue
        residue_task.restrict_to_repacking()
        residue_task.or_include_current(True)
        residue_task.or_ex1(True)
        residue_task.or_ex2(True)
    packer_cls = _resolve(("protocols.minimization_packing", "protocols.simple_moves"),
                          "PackRotamersMover")
    packer_cls(sfxn, task).apply(pose)

    if minimize == MINIMIZE_SC:
        move_map = rosetta.core.kinematics.MoveMap()
        move_map.set_bb(False)
        move_map.set_jump(False)
        move_map.set_chi(False)
        for i in sorted(repack_set):
            move_map.set_chi(i, True)
        min_cls = _resolve(("protocols.minimization_packing", "protocols.simple_moves"),
                           "MinMover")
        min_cls(move_map, sfxn, "lbfgs_armijo_nonmonotone", 0.01, True).apply(pose)


def pair_energies(
    pose: Any, sfxn: Any, residue: int, partners: list[int]
) -> dict[str, float]:
    """The two-body interaction energy of ``residue`` with ``partners``, REU, WEIGHTED.

    Summed over the pose's energy graph edges between ``residue`` and each partner
    residue: ``total`` is ``edge.dot(weights)``, i.e. every short-range two-body term;
    the named terms are that edge's unweighted values times the score function's own
    weights. NEGATIVE = FAVOURABLE. ``other`` is ``total`` minus the five named terms,
    so the six always reconstruct the total exactly.

    BLIND TO: long-range two-body and one-body terms (they are not on an edge), and to
    backbone-backbone hydrogen bonds, which ref2015 does not decompose pairwise by
    default -- correct for a side chain's contribution, wrong if read as "every hbond".
    """
    from pyrosetta import rosetta

    scoring = rosetta.core.scoring
    named = {
        "fa_atr": (scoring.fa_atr,),
        "fa_rep": (scoring.fa_rep,),
        "fa_sol": (scoring.fa_sol,),
        "fa_elec": (scoring.fa_elec,),
        "hbond": (
            scoring.hbond_sr_bb,
            scoring.hbond_lr_bb,
            scoring.hbond_bb_sc,
            scoring.hbond_sc,
        ),
    }
    sfxn(pose)  # the energy graph is only current after a score
    graph = pose.energies().energy_graph()
    weights = sfxn.weights()
    out = {"total": 0.0, **{term: 0.0 for term in PAIR_TERMS}}
    for partner in partners:
        edge = graph.find_energy_edge(residue, partner)
        if edge is None:
            continue
        out["total"] += float(edge.dot(weights))
        emap = edge.fill_energy_map()
        for term, score_types in named.items():
            for score_type in score_types:
                out[term] += float(emap[score_type]) * float(sfxn.get_weight(score_type))
    out["other"] = out["total"] - sum(out[term] for term in PAIR_TERMS if term != "other")
    return out


# --- statistics -------------------------------------------------------------------


def _mean(values: list[float]) -> float:
    return sum(values) / len(values)


def _sd(values: list[float]) -> float | None:
    """Sample standard deviation (ddof = 1), or None for a single sample.

    NOT 0: one repeat gives no estimate of the spread, and a 0 would read as "perfectly
    reproducible" in exactly the place the noise matters most.
    """
    if len(values) < 2:
        return None
    mean = _mean(values)
    return math.sqrt(sum((v - mean) ** 2 for v in values) / (len(values) - 1))


# --- the structure ----------------------------------------------------------------


def residues_with_hydrogens(path: Path) -> tuple[bool, set[tuple[str, str]]]:
    """``(any hydrogen in the file, {(chain, resnum+icode) carrying one})`` from the PDB.

    Read from the FILE, not from the pose: ``pose_from_pdb`` BUILDS missing hydrogens
    and picks a histidine's tautomer itself, so a pose always has them and could never
    answer this. The element column (77-78) decides; when it is blank the first
    alphabetic character of the atom name does, as PROPKA's reader does.
    """
    any_h = False
    carriers: set[tuple[str, str]] = set()
    with open(path, "r", errors="replace") as handle:
        for line in handle:
            if not line.startswith(("ATOM  ", "HETATM")):
                continue
            element = line[76:78].strip().upper()
            if not element:
                name = line[12:16].strip()
                element = next((c for c in name if c.isalpha()), "").upper()
            if element not in ("H", "D"):
                continue
            any_h = True
            carriers.add((line[21].strip(), line[22:27].strip()))
    return any_h, carriers


def measure(
    structure: Path,
    name: str,
    binder_chains: list[str],
    target_chains: list[str],
    spec: str,
    positions: list[int],
    expect_resname: str,
    expect_len: int | None,
    expect_col: str,
    repack_radius: float,
    nrepeats: int,
    base_seed: int,
    mutate_to: str,
    minimize: str,
    poses_dir: Path | None,
    metrics: dict,
) -> None:
    """Fill ``metrics`` for one design. Raises (the caller records an error row)."""
    if not structure.exists():
        raise FileNotFoundError(f"structure missing: {structure}")

    init_pyrosetta()
    import pyrosetta

    metrics["pyrosetta_version"] = pyrosetta_version()
    pose = pyrosetta.pose_from_pdb(str(structure))
    sfxn = pyrosetta.create_score_function(SCOREFXN)
    info = pose.pdb_info()
    if info is None:
        raise StructureError(
            f"{structure} gave a pose with no PDBInfo, so no residue can be mapped to a "
            f"chain letter"
        )

    n_res = pose.total_residue()
    chain_of = {i: str(info.chain(i)).strip() for i in range(1, n_res + 1)}
    found: list[str] = []
    for i in range(1, n_res + 1):
        if chain_of[i] not in found:
            found.append(chain_of[i])
    metrics["n_res"] = n_res
    metrics["n_chains"] = pose.num_chains()
    metrics["chain_ids_found"] = ",".join(found)

    for label, chains in (("--binder-chains", binder_chains),
                          ("--target-chains", target_chains)):
        absent = [c for c in chains if c not in found]
        if absent:
            raise StructureError(
                f"chain(s) {','.join(absent)} of {label} are absent from "
                f"{structure.name} (chains present: {','.join(found) or 'none'})"
            )
    extra = [c for c in found if c not in binder_chains and c not in target_chains]
    if extra:
        raise StructureError(
            f"chain(s) {','.join(extra)} of {structure.name} are in neither "
            f"--binder-chains nor --target-chains; the interface spec {spec!r} would "
            f"then describe a different separation than the one you asked for, so the "
            f"design is refused rather than scored"
        )

    binder_residues = [
        i for i in range(1, n_res + 1)
        if chain_of[i] in binder_chains and pose.residue(i).is_protein()
    ]
    target_residues = [
        i for i in range(1, n_res + 1)
        if chain_of[i] in target_chains and pose.residue(i).is_protein()
    ]
    metrics["binder_chains_n_res"] = len(binder_residues)
    metrics["target_n_res"] = len(target_residues)
    if not binder_residues:
        raise StructureError(
            f"--binder-chains {','.join(binder_chains)} hold no protein residue in "
            f"{structure.name}"
        )
    if not target_residues:
        raise StructureError(
            f"--target-chains {','.join(target_chains)} hold no protein residue in "
            f"{structure.name}"
        )
    if expect_len is not None:
        metrics["expect_binder_len"] = expect_len
        if expect_len != len(binder_residues):
            raise StructureError(
                f"binder chain(s) {','.join(binder_chains)} of {structure.name} hold "
                f"{len(binder_residues)} protein residues but {expect_col} says "
                f"{expect_len}; the positions are counted along those chains, so every "
                f"one of them would land on the wrong residue"
            )

    # --- the position mapping, the thing most worth getting wrong -----------------
    any_h, h_carriers = residues_with_hydrogens(structure)
    metrics["structure_has_hydrogens"] = any_h

    centres: list[dict[str, Any]] = []
    resname_ok = 0
    checking_resname = expect_resname != EXPECT_RESNAME_NONE
    if checking_resname:
        # Set BEFORE the loop so an error row whose FIRST centre failed carries 0 --
        # "none of them matched" -- rather than an absent column. With no
        # --expect-resname the column stays NA on every row: nothing was checked, and a
        # count here would read as 'checked and matched'.
        metrics["centres_resname_ok"] = 0
    for position in positions:
        if position > len(binder_residues):
            raise StructureError(
                f"position {position} is past the end of binder chain(s) "
                f"{','.join(binder_chains)}, which hold {len(binder_residues)} protein "
                f"residues in {structure.name}"
            )
        residue_index = binder_residues[position - 1]
        residue = pose.residue(residue_index)
        resname = residue.name3().strip().upper()
        chain = chain_of[residue_index]
        resnum = int(info.number(residue_index))
        icode = str(info.icode(residue_index)).strip()
        if checking_resname:
            accepted = RESNAME_ALIASES.get(expect_resname, (expect_resname,))
            if resname not in accepted:
                raise StructureError(
                    f"position {position} of binder chain(s) "
                    f"{','.join(binder_chains)} is {resname} {chain}{resnum}, not "
                    f"{expect_resname} -- either the positions do not map onto this "
                    f"structure, or they were never {expect_resname} centres"
                )
            resname_ok += 1
            metrics["centres_resname_ok"] = resname_ok  # how far the check got
        if resname == mutate_to:
            # Mutating X to X repacks and measures nothing, and a ddG of ~0 would be
            # indistinguishable from a bystander. Refuse instead.
            raise StructureError(
                f"position {position} is already {resname} {chain}{resnum} and "
                f"--mutate-to is {mutate_to}: the 'mutant' would be the wild type, so "
                f"its ddG would be packing noise reported as a residue that "
                f"contributes nothing"
            )
        centres.append(
            {
                "position": position,
                "index": residue_index,
                "chain": chain,
                "resnum": resnum,
                "key": (chain, f"{resnum}{icode}"),
                "resname": resname,
            }
        )
    metrics["centres_reported"] = min(len(centres), MAX_CENTRE_COLUMNS)
    for k, centre in enumerate(centres[:MAX_CENTRE_COLUMNS], start=1):
        # idx1 is the position SUPPLIED for centre k, echoed back: the join key to the
        # tool that produced it. It is the k-th value of --positions in every
        # execution, so it is not itself a check -- the residue-name check is.
        metrics[f"centre{k}_idx1"] = centre["position"]
        metrics[f"centre{k}_chain"] = centre["chain"]
        metrics[f"centre{k}_resnum"] = centre["resnum"]
        metrics[f"centre{k}_resname"] = centre["resname"]

    # The hydrogens LAST of the structure checks, so an error row still carries the
    # mapping (which chain, which residue number, which residue name) it got to.
    needs = (
        "This tool needs a structure already relaxed WITH hydrogens (the pyrosetta "
        "tool's <leaf>_path): without them PyRosetta builds them itself and CHOOSES "
        "each histidine's tautomer, so the wild-type side chain scored here would not "
        "be the designed one"
    )
    if not any_h:
        raise StructureError(f"{structure.name} carries no hydrogen at all. {needs}")
    bare = [c for c in centres if c["key"] not in h_carriers]
    if bare:
        listed = ", ".join(f"{c['resname']} {c['chain']}{c['resnum']}" for c in bare)
        raise StructureError(
            f"scanned residue(s) {listed} carry no hydrogen in {structure.name} "
            f"(the file has hydrogens elsewhere). {needs}"
        )

    # --- the repack neighbourhood: ONE set, computed once from the wild type -------
    # Every state (wild type, each single mutant, the all-centres mutant) repacks
    # exactly this set, so the protocol cancels in every difference.
    scanned = {c["index"] for c in centres}
    repack_set = set(scanned)
    radius_sq = repack_radius * repack_radius
    side_chain_atoms = []
    for centre in centres:
        residue = pose.residue(centre["index"])
        atoms = [
            residue.xyz(atom)
            for atom in range(residue.first_sidechain_atom(), residue.nheavyatoms() + 1)
        ]
        if not atoms:
            # A residue with no side-chain heavy atom (glycine): fall back to its whole
            # backbone rather than contributing nothing, which would silently shrink the
            # neighbourhood instead of saying so.
            atoms = [residue.xyz(atom) for atom in range(1, residue.nheavyatoms() + 1)]
        side_chain_atoms.extend(atoms)
    for i in range(1, n_res + 1):
        if i in repack_set:
            continue
        residue = pose.residue(i)
        hit = False
        for atom in range(1, residue.nheavyatoms() + 1):
            xyz = residue.xyz(atom)
            for centre_xyz in side_chain_atoms:
                if xyz.distance_squared(centre_xyz) <= radius_sq:
                    hit = True
                    break
            if hit:
                break
        if hit:
            repack_set.add(i)
    metrics["n_repack_res"] = len(repack_set)

    # --- the measurement ----------------------------------------------------------
    _set_seed(derive_seed(base_seed, name, STATE_INPUT, 0))
    metrics["input_dg"] = interface_dg(pose, sfxn, spec)

    states: list[tuple[str, dict[int, str]]] = [(STATE_WT, {})]
    for k, centre in enumerate(centres, start=1):
        states.append((f"centre{k}", {centre["index"]: mutate_to}))
    states.append((STATE_ALL, {c["index"]: mutate_to for c in centres}))

    dgs: dict[str, list[float]] = {state: [] for state, _ in states}
    for repeat in range(1, nrepeats + 1):
        for state, mutations in states:
            working = pose.clone()
            for index, resname in sorted(mutations.items()):
                mutate(working, index, resname)
            _set_seed(derive_seed(base_seed, name, state, repeat))
            repack(working, sfxn, repack_set, minimize)
            dgs[state].append(interface_dg(working, sfxn, spec))
            if repeat == 1:
                if poses_dir is not None:
                    poses_dir.mkdir(parents=True, exist_ok=True)
                    working.dump_pdb(str(poses_dir / f"{state}.pdb"))
                if state == STATE_WT:
                    # The pair energies are read off the FIRST repeat's wild-type
                    # repacked pose, so they carry no spread of their own.
                    for k, centre in enumerate(centres[:MAX_CENTRE_COLUMNS], start=1):
                        energies = pair_energies(
                            working, sfxn, centre["index"], target_residues
                        )
                        for term, value in energies.items():
                            metrics[f"centre{k}_e_target_{term}"] = value

    metrics["wt_dg_mean"] = _mean(dgs[STATE_WT])
    metrics["wt_dg_sd"] = _sd(dgs[STATE_WT])
    metrics["wt_minus_input"] = metrics["wt_dg_mean"] - metrics["input_dg"]

    # Differenced repeat by repeat. THEY DO NOT SHARE A PACKING DRAW: every state of
    # every repeat gets its OWN derived seed, so the pairing is bookkeeping, not
    # variance reduction -- the difference carries var(mutant) + var(wild type), and
    # ddg_sd is the SD of that sum, not of the mutant alone.
    per_state_ddg = {
        state: [dgs[state][r] - dgs[STATE_WT][r] for r in range(nrepeats)]
        for state, _ in states
        if state != STATE_WT
    }
    for k in range(1, min(len(centres), MAX_CENTRE_COLUMNS) + 1):
        values = per_state_ddg[f"centre{k}"]
        metrics[f"centre{k}_ddg_mean"] = _mean(values)
        metrics[f"centre{k}_ddg_sd"] = _sd(values)
    metrics["ddg_all_mean"] = _mean(per_state_ddg[STATE_ALL])
    metrics["ddg_all_sd"] = _sd(per_state_ddg[STATE_ALL])
    metrics["ddg_all_is_single"] = 1 if len(centres) == 1 else 0
    if len(centres) > 1:
        # Per repeat, then averaged: all-mutant ddG minus the sum of the single ddGs.
        singles = [per_state_ddg[f"centre{k}"] for k in range(1, len(centres) + 1)]
        metrics["ddg_cooperativity"] = _mean(
            [
                per_state_ddg[STATE_ALL][r] - sum(s[r] for s in singles)
                for r in range(nrepeats)
            ]
        )
    # else: NA. With one centre the all-mutant is a SECOND SAMPLE of that same mutation,
    # so a cooperativity would be packing noise dressed as a measurement.


# --- output -----------------------------------------------------------------------


def _fmt(value) -> str:
    if value is None:
        return ""
    if isinstance(value, bool):
        return "True" if value else "False"
    if isinstance(value, float):
        return f"{value:.6f}"
    return str(value)


def write_result(out_dir: Path, name: str, status: str, path: str, metrics: dict) -> None:
    out_dir.mkdir(parents=True, exist_ok=True)
    with open(out_dir / f"{name}.tsv", "w", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(RESULT_COLUMNS)
        writer.writerow(
            [name, status, path, *(_fmt(metrics.get(c)) for c in METRIC_COLUMNS)]
        )


def main() -> None:
    ap = argparse.ArgumentParser(
        description="How much interface energy does each designed side chain carry?"
    )
    ap.add_argument(
        "--task-file",
        type=Path,
        required=True,
        help="Tab-separated 'name<TAB>structure<TAB>positions<TAB>positions_depth<TAB>"
        "expect_col<TAB>expect_value<TAB>positions_error' rows, one per design, SEVEN "
        "fields always. 'positions' is the resolved comma-separated 1-based list and "
        "'positions_depth' how far up the lineage it resolved (0 = the design's own "
        "table); 'positions_error' carries the submit-time reason it could not be "
        "resolved and is re-raised as this design's status.",
    )
    ap.add_argument("--binder-chains", required=True, help="Comma-joined binder chains.")
    ap.add_argument("--target-chains", required=True, help="Comma-joined target chains.")
    ap.add_argument(
        "--if-partners",
        required=True,
        help="The InterfaceAnalyzer dock-chains spec, '<target><_><binder>'. Echoed as "
        "the if_partners column and checked against the pose.",
    )
    ap.add_argument(
        "--positions-arg",
        default="",
        help="The --positions template verbatim, echoed as centres_source. Never parsed "
        "here: the task file carries the already-resolved positions.",
    )
    ap.add_argument("--expect-resname", default=EXPECT_RESNAME_NONE)
    ap.add_argument("--repack-radius", type=float, required=True)
    ap.add_argument("--nrepeats", type=int, required=True)
    ap.add_argument("--seed", type=int, required=True)
    ap.add_argument("--mutate-to", required=True)
    ap.add_argument("--minimize", required=True, choices=list(MINIMIZE_MODES))
    ap.add_argument("--keep-poses", action="store_true")
    ap.add_argument(
        "--input-column",
        default="the input structure column",
        help="Only used to name the column in the 'could not resolve' error.",
    )
    ap.add_argument("--out-dir", type=Path, required=True)
    args = ap.parse_args(namespace=Args())

    binder_chains = split_list(args.binder_chains)
    target_chains = split_list(args.target_chains)
    if not binder_chains:
        raise ValueError("--binder-chains is empty")
    if not target_chains:
        raise ValueError("--target-chains is empty")
    overlap = sorted(set(binder_chains) & set(target_chains))
    if overlap:
        raise ValueError(
            f"chain {overlap[0]} is in both --binder-chains and --target-chains; the "
            f"binder cannot be its own binding partner"
        )
    left, right = parse_interface_spec(args.if_partners)
    if sorted(left) != sorted(target_chains) or sorted(right) != sorted(binder_chains):
        raise ValueError(
            f"--if-partners {args.if_partners!r} does not describe "
            f"{','.join(target_chains)} against {','.join(binder_chains)}"
        )
    if not math.isfinite(args.repack_radius) or args.repack_radius <= 0:
        raise ValueError("--repack-radius must be a positive number of angstroms")
    if args.nrepeats < 1:
        raise ValueError("--nrepeats must be >= 1")
    mutate_to = parse_mutate_to(args.mutate_to)
    expect_resname = parse_expect_resname(args.expect_resname)
    minimize = parse_minimize(args.minimize)

    echo = {
        "if_partners": args.if_partners,
        "binder_chains": ",".join(binder_chains),
        "target_chains": ",".join(target_chains),
        "centres_source": args.positions_arg,
        "expect_resname": expect_resname,
        "mutate_to": mutate_to,
        "repack_radius": args.repack_radius,
        "nrepeats": args.nrepeats,
        "seed": args.seed,
        "minimize": minimize,
        "scorefxn": SCOREFXN,
    }

    with open(args.task_file) as f:
        members = [line.rstrip("\n").split("\t") for line in f if line.strip()]

    for member in members:
        if len(member) != 7:
            raise ValueError(
                f"malformed task row {member!r}: expected exactly 7 tab-separated "
                f"fields 'name<TAB>structure<TAB>positions<TAB>positions_depth<TAB>"
                f"expect_col<TAB>expect_value<TAB>positions_error', got {len(member)}"
            )
        (
            name,
            src,
            positions_cell,
            positions_depth,
            expect_col,
            expect_raw,
            positions_error,
        ) = member
        expect_col = expect_col or "the expected-binder-length column"
        metrics = dict(echo)
        try:
            # THE POSITIONS FIRST, before the structure: a reader interrogating a
            # structure-less error row needs to see WHICH positions it was asked about.
            if positions_error.strip():
                raise ValueError(
                    f"could not resolve --positions {args.positions_arg!r} for this "
                    f"design: {positions_error.strip()}"
                )
            if not positions_cell.strip():
                raise ValueError(
                    f"no positions reached this design from --positions "
                    f"{args.positions_arg!r}; there is nothing to scan"
                )
            positions = parse_positions(positions_cell)
            metrics["centres_spec"] = ",".join(str(p) for p in positions)
            metrics["centres_n"] = len(positions)
            if positions_depth.strip():
                metrics["centres_lineage_depth"] = int(positions_depth)
            if not src.strip():
                raise ValueError(
                    f"could not resolve a structure path from column "
                    f"{args.input_column!r} for this design -- neither on its own row "
                    f"nor on any ancestor (parent_name/parent_table)"
                )
            expect_len = _parse_expect(expect_raw, expect_col)
            measure(
                Path(src),
                name,
                binder_chains,
                target_chains,
                args.if_partners,
                positions,
                expect_resname,
                expect_len,
                expect_col,
                args.repack_radius,
                args.nrepeats,
                args.seed,
                mutate_to,
                minimize,
                (args.out_dir / f"{name}_poses") if args.keep_poses else None,
                metrics,
            )
            # The log line BEFORE the OK TSV, and .get everywhere: anything that raises
            # while reporting must leave an error row, never overwrite a good result
            # that is already on disk with one.
            print(
                f"{name}: if_partners={metrics.get('if_partners')} "
                f"positions={metrics.get('centres_spec')} "
                f"input_dg={_fmt(metrics.get('input_dg'))} "
                f"wt_dg={_fmt(metrics.get('wt_dg_mean'))}"
                f"+-{_fmt(metrics.get('wt_dg_sd'))} "
                f"wt_minus_input={_fmt(metrics.get('wt_minus_input'))} "
                f"n_repack_res={metrics.get('n_repack_res')} "
                + " ".join(
                    f"ddg{k}={_fmt(metrics.get(f'centre{k}_ddg_mean'))}"
                    f"+-{_fmt(metrics.get(f'centre{k}_ddg_sd'))}"
                    for k in range(1, int(metrics.get("centres_reported") or 0) + 1)
                )
                + f" ddg_all={_fmt(metrics.get('ddg_all_mean'))} "
                f"coop={_fmt(metrics.get('ddg_cooperativity'))}"
            )
            write_result(args.out_dir, name, "OK", src, metrics)
        except Exception as e:  # noqa: BLE001 - errors are recorded as data
            msg = " ".join(str(e).split())[:300]  # one line: it lands in a TSV cell
            print(f"{name}: ERROR {msg}", file=sys.stderr)
            # Echo and trust facts survive; every science column is empty (NA, never 0).
            kept = {
                k: v for k, v in metrics.items()
                if k in ECHO_COLUMNS or k in TRUST_COLUMNS
            }
            write_result(args.out_dir, name, f"error: {msg}", "", kept)


if __name__ == "__main__":
    main()
