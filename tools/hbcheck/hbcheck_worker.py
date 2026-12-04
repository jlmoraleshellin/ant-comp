#!/usr/bin/env python3
"""
Did the designed hydrogen-bond networks survive into the PREDICTED structure? The
per-array-task step of the hbcheck tool. Interpretation, traps and how to read the
columns: the tool's skill, .claude/skills/hbcheck/SKILL.md.

PREMISE. ONE structure per design, holding a binder chain (``--binder-chain``) and
whatever else the file carries, plus one or more NAMED GROUPS of 1-BASED POSITIONS
ALONG THAT CHAIN IN FILE ORDER (``--group-spec`` names the groups and the table
columns the positions came from; the per-design values arrive in the task file). Per
group the worker answers three questions and nothing else:

  1. IDENTITY -- which residues are actually at those positions, and do they match the
     expected string when one was given.
  2. HYDROGEN BONDS WITHIN THE GROUP -- between the SIDE CHAINS of the group's
     residues, by the heavy-atom proxy below.
  3. BURIAL -- the side-chain solvent accessibility of each of the group's residues,
     computed WITH EVERY CHAIN OF THE FILE PRESENT.

THE HYDROGEN-BOND MEASUREMENT IS A HEAVY-ATOM PROXY, AND THE FILES HAVE NO HYDROGENS.
An AlphaFold3 or Boltz model carries no H atoms at all, so neither the H...A distance
nor the D-H...A angle that define a hydrogen bond can be computed, and NEITHER ATOM OF
A PAIR CAN BE CALLED THE DONOR. What is computed instead, for every pair of polar
side-chain heavy atoms (N and O; S is excluded -- see below) belonging to two
DIFFERENT residues of the same group:

    --min-hb-dist <= dist(X, Y) <= --max-hb-dist          (defaults 2.4 and 3.5 A)
  AND angle(dir(X), X->Y) <= --max-angle                  (default 90 degrees)
  AND angle(dir(Y), Y->X) <= --max-angle                  (the SAME test at both ends)

where ``dir(A)`` is the negated sum of the unit vectors from A to its bonded heavy-atom
ANTECEDENTS (SIDE_CHAIN_POLAR below): the direction A's hydrogen or lone pair points
into. For a ring nitrogen with two antecedents that is the external ring bisector; for
a hydroxyl with one it is simply "away from the carbon it hangs off". The test is
symmetric and deliberately loose: 90 degrees says the partner sits in the hemisphere
the free valences point into, which is as much as a hydrogen-free model can support.
A pair under --min-hb-dist is a CLASH, not a bond: it is excluded from both counts and
reported as <group>_n_too_close, while <group>_min_dist stays the UNCONDITIONAL
minimum so the clash is still visible.

THE COLUMNS SAY 'HB PROXY', NOT 'HBOND', AND THEY MEAN IT: a 3.5 A window plus a
90-degree hemisphere at each end is a POLAR CONTACT consistent with a hydrogen bond,
not a hydrogen bond. Hence <group>_n_hb_proxy, <group>_hb_proxy and
<group>_n_res_pairs_hb_proxy.

TWO COUNTS, DELIBERATELY. <group>_n_contacts_geom counts every atom pair passing the
window and both cones. <group>_n_hb_proxy counts the subset whose two atoms could
chemically bond: a pair of donor-only atoms (two Arg nitrogens) or a pair of
acceptor-only atoms (two carboxylate oxygens) is refused, everything else is kept.
That classification is the STANDARD-RULES TABLE in SIDE_CHAIN_POLAR, not a
calculation, and a histidine ring nitrogen is 'both' because without hydrogens its
tautomer is unknown. n_hb_proxy <= n_contacts_geom always; the gap is how many
geometric contacts the chemistry refused.

BURIAL IS A RELATIVE SIDE-CHAIN SASA, COMPUTED FROM THE FILE ALONE. For each group
residue: Shrake-Rupley SASA (Bondi radii, 1.4 A probe, 960 sphere points) of its
SIDE-CHAIN heavy atoms (everything except N, CA, C, O, OXT) with EVERY non-excluded
atom of the file present, divided by the same sum computed with ONLY THAT RESIDUE'S
OWN ATOMS present -- same coordinates, same rotamer, its own backbone still occluding.
So <group>_sc_relsasa_* is the fraction of that side chain's own accessible surface
that survives in the complex: LOWER IS MORE BURIED. THE SCALE IS NOT 0-1 IN PRACTICE:
a side chain on the surface of a folded chain is already occluded by its own
neighbours, so a fully solvent-exposed one measures about 0.5-0.7 and only an isolated
residue could reach 1.0 (measured on a synthetic probe: 0.007 for a residue packed
inside a shell, 0.63 for one sticking into solvent). No reference table of maximum
accessibilities is used, and none is needed: the normalisation is the residue itself.
The absolute number is reported too (<group>_sc_sasa_max, A^2).

THE SAME RATIO IS REPORTED A SECOND TIME WITH ONLY THE BINDER CHAIN PRESENT
(<group>_sc_relsasa_binder_only, the MAXIMUM over the group's residues, i.e. its least
buried one). That is the column that separates the campaign's two cases: a network
buried in the binder's OWN FOLD is buried in both environments, while one that drifted
to the binder-target interface is buried only when the target occludes it -- and reads
exactly like a core network in sc_relsasa_max alone. Only the all-chains value feeds
the _buried gate; the binder-only one is reported, never gated on.

A residue with no side-chain heavy atom (glycine) has nothing to measure: its relative
values are NA, it is counted in <group>_n_res_no_sc, the group's mean/max aggregate
over ONLY the residues that have a side chain, and the <group>_buried gate is False --
not NA, because "the network position holds a glycine" is a measured verdict about the
design, not a failure to measure.

THE TWO GATES ARE CONVENIENCES OVER THE RAW NUMBERS, and they are the only columns
that bake in a threshold:
    <group>_buried = every residue's sc_relsasa <= --max-sc-relsasa, and no residue
                     lacks a side chain
    <group>_formed = <group>_n_hb_proxy >= 1 AND <group>_buried
Neither is evidence the network is the one HBDesigner designed, and the burial
threshold is a flag precisely so a campaign can set its own.

THE MAPPING IS THE RISK, AND IT IS CHECKED. A position outside the binder chain fails
the design. A NON-AMINO-ACID RESIDUE ANYWHERE IN THE BINDER CHAIN fails it too, the
same refusal hbgraft makes: dropping a water or a ligand would silently shift every
later ordinal, and a silent shift is the failure this tool exists to catch. A
DUPLICATE POSITION within a group fails it: a group cannot bond a residue to itself.
An --expect-seq string that does not match the residues found fails the design, with
the residues found kept on the error row: the predictor folded the sequence it was
given, so a wrong residue means a wrong position mapping and every number would be
measured on the wrong residues. Optionally the binder chain's residue count is checked
against an expected length, which catches a chain letter that exists but is the wrong
molecule.

NA IS NEVER 0. A design that cannot be measured gets ``status = 'error: ...'`` and
every SCIENCE column empty, keeping only the echo of the question and the trust facts
established before the failure. Zero is a measurement ("these two residues do not
touch"); NA is the absence of one.

WHAT THIS WORKER NEVER LOOKS AT: the target, the interface, the predictor's
confidence, the rest of the binder (a network residue hydrogen-bonded to a residue
OUTSIDE its group, or to a backbone atom, is not counted -- only side chain to side
chain, within the group), sulfur (CYS SG, MET SD), and water.

Normally run per array task by hbcheck.sh; run ``sapia run hbcheck`` rather than this.
"""

import argparse
import csv
import gzip
import sys
from pathlib import Path

import gemmi
import numpy as np

# The absent marker run_hbcheck.py writes into a sub-manifest field, and the
# unresolvable marker it writes for a position, an expected sequence or an expected
# length it could not resolve. Kept in sync BY HAND with run_hbcheck.py: the two
# modules do not import each other (this one runs inside the tool image, with no
# prosapia installed).
ABSENT = "-"
UNRESOLVED = "?"

_CIF_SUFFIXES = (".cif", ".mmcif", ".cif.gz", ".mmcif.gz")

# Backbone atom names, excluded from "side chain". OXT is backbone too.
BACKBONE_ATOMS = {"N", "CA", "C", "O", "OXT"}

# Shrake-Rupley, same construction as ringfit's: enough points that a lone atom's area
# is within ~0.1% of the analytical 4*pi*r^2, cheap enough for a few thousand atoms.
N_SPHERE_POINTS = 960
PROBE_RADIUS = 1.4
# Bondi van der Waals radii for the elements a protein model contains.
BONDI_RADII = {"C": 1.70, "N": 1.55, "O": 1.52, "S": 1.80, "P": 1.80, "SE": 1.90}
DEFAULT_RADIUS = 1.70
MAX_RADIUS = max([*BONDI_RADII.values(), DEFAULT_RADIUS])
# Two atoms' solvent spheres can only overlap within this distance, so it bounds the
# SASA neighbour search.
SASA_INFLUENCE = 2 * (MAX_RADIUS + PROBE_RADIUS)

# Residue names that are the same residue as far as this tool is concerned: the
# protonation-state and force-field variants of histidine. Which nitrogen carries the
# hydrogen is exactly what a hydrogen-free model cannot say, so they are all HIS here.
RESNAME_ALIASES = {
    "HID": "HIS", "HIE": "HIS", "HIP": "HIS",
    "HSD": "HIS", "HSE": "HIS", "HSP": "HIS",
    "CYX": "CYS", "CYM": "CYS",
    "ASH": "ASP", "GLH": "GLU", "LYN": "LYS",
    "MSE": "MET",
}

THREE_TO_ONE = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q",
    "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K",
    "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W",
    "TYR": "Y", "VAL": "V",
}

# ---------------------------------------------------------------------------
# Hydrogen-bonding capability of each polar SIDE-CHAIN heavy atom, and the bonded
# heavy atoms its hydrogen/lone-pair direction is computed from. ONE LITERAL, ONE
# PLACE.
#
# THIS IS A STANDARD-RULES TABLE, NOT A CALCULATION: it is the textbook donor/acceptor
# capability of each side-chain N/O atom, written down, plus that atom's covalent
# antecedents. It looks at no geometry, no protonation and no pKa.
#
#   'donor'    can only donate a hydrogen (its nitrogen carries one)
#   'acceptor' can only accept one
#   'both'     either, depending on a hydrogen this tool cannot see (the hydroxyls,
#              and a histidine ring nitrogen whose tautomer is unknown)
#
# BACKBONE N AND O ARE ABSENT ON PURPOSE: the question is whether the designed SIDE
# CHAINS bond each other. SULFUR IS ABSENT ON PURPOSE: CYS SG and MET SD are weak,
# long-distance hydrogen-bond partners whose geometry this window would misjudge; a
# network built on a cysteine is out of this tool's scope and its bond is NOT counted.
# ---------------------------------------------------------------------------
DONOR_ONLY = "donor"
ACCEPTOR_ONLY = "acceptor"
BOTH_CAPABLE = "both"

SIDE_CHAIN_POLAR: dict[tuple[str, str], tuple[str, tuple[str, ...]]] = {
    ("SER", "OG"): (BOTH_CAPABLE, ("CB",)),
    ("THR", "OG1"): (BOTH_CAPABLE, ("CB",)),
    ("TYR", "OH"): (BOTH_CAPABLE, ("CZ",)),
    ("ASN", "OD1"): (ACCEPTOR_ONLY, ("CG",)),
    ("ASN", "ND2"): (DONOR_ONLY, ("CG",)),
    ("GLN", "OE1"): (ACCEPTOR_ONLY, ("CD",)),
    ("GLN", "NE2"): (DONOR_ONLY, ("CD",)),
    ("ASP", "OD1"): (ACCEPTOR_ONLY, ("CG",)),
    ("ASP", "OD2"): (ACCEPTOR_ONLY, ("CG",)),
    ("GLU", "OE1"): (ACCEPTOR_ONLY, ("CD",)),
    ("GLU", "OE2"): (ACCEPTOR_ONLY, ("CD",)),
    ("LYS", "NZ"): (DONOR_ONLY, ("CE",)),
    ("ARG", "NE"): (DONOR_ONLY, ("CD", "CZ")),
    ("ARG", "NH1"): (DONOR_ONLY, ("CZ",)),
    ("ARG", "NH2"): (DONOR_ONLY, ("CZ",)),
    ("HIS", "ND1"): (BOTH_CAPABLE, ("CG", "CE1")),
    ("HIS", "NE2"): (BOTH_CAPABLE, ("CD2", "CE1")),
    ("TRP", "NE1"): (DONOR_ONLY, ("CD1", "CE2")),
}

# Whole-design metric names, in the order a reader should read them: the echo of the
# question and the trust facts first, the two science columns last. Bare names;
# collect_hbcheck.py hands them to the driver, which leaf-prefixes them
# (hbcheck_<name> / hbcheck_<label>_<name>).
FIXED_TRUST_COLUMNS = [
    "binder_chain",
    "input_column",
    "groups",
    "n_groups",
    "chain_ids_found",
    "structure_has_hydrogens",
    "binder_chain_n_res",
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
]
FIXED_SCIENCE_COLUMNS = ["n_groups_formed", "all_formed"]

# Per-group suffixes. The two lists are the WHOLE contract between this worker and
# collect_hbcheck.py (which rebuilds the column names from the row's own `groups`
# cell), and the split is what the NA-is-never-0 rule turns on: every SCIENCE column
# is emptied on an error row, every TRUST column survives it.
GROUP_TRUST_SUFFIXES = [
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
]
GROUP_SCIENCE_SUFFIXES = [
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
]


class StructureError(ValueError):
    """The file was read but holds nothing measurable, or could not be parsed."""


class Args(argparse.Namespace):
    task_file: Path
    binder_chain: str
    min_hb_dist: float
    max_hb_dist: float
    max_angle: float
    max_sc_relsasa: float
    group_spec: str
    expect_spec: str
    exclude_resnames: str
    expect_len_col: str
    input_column: str
    out_dir: Path


def split_list(value: str) -> list[str]:
    return [token.strip() for token in value.split(",") if token.strip()]


def canonical_resname(resname: str) -> str:
    """Upper-cased residue name with the force-field variants folded onto the parent
    residue (HIE -> HIS, MSE -> MET)."""
    key = resname.strip().upper()
    return RESNAME_ALIASES.get(key, key)


# ---------------------------------------------------------------------------
# Reading atom records (never gemmi's structure reader: the 0.7.5 readers MERGE
# residues that repeat a number within a chain, which would scramble the file order
# the positions are counted in). Same reader as hisbond's, kept standalone because
# the two workers run in separate images and never import each other.
# ---------------------------------------------------------------------------


class Residue:
    """One residue, as the file lists it: name, key, and its heavy atoms."""

    __slots__ = ("chain", "resname", "seq", "icode", "names", "elements", "xyz")

    def __init__(self, chain: str, resname: str, seq: str, icode: str) -> None:
        self.chain = chain
        self.resname = resname
        self.seq = seq
        self.icode = icode
        self.names: list[str] = []
        self.elements: list[str] = []
        self.xyz: list[tuple[float, float, float]] = []

    def add(self, name: str, element: str, xyz: tuple[float, float, float]) -> None:
        """Add an atom, keeping the FIRST conformer of each atom name.

        Atom names are unique within a residue except across alternate locations, so
        a repeat is an altloc copy. Taking the first one seen -- rather than only a
        blank or 'A' altloc -- is correct for a file whose conformers are labelled
        'B'/'C', where an altloc-letter rule would drop the residue's atoms entirely.
        """
        if name in self.names:
            return
        self.names.append(name)
        self.elements.append(element)
        self.xyz.append(xyz)

    def atom(self, name: str) -> tuple[float, float, float] | None:
        for i, n in enumerate(self.names):
            if n == name:
                return self.xyz[i]
        return None

    def resnum(self) -> int | None:
        """The author residue number as an integer, or None when the file gave none."""
        try:
            return int(self.seq)
        except (TypeError, ValueError):
            return None

    def label(self) -> str:
        return f"{self.chain}{self.seq}{self.icode}"


_TAB_CACHE: dict[str, bool] = {}


def _excluded_residue(resname: str) -> bool:
    """True for a residue gemmi tabulates as something other than an amino acid
    (water, ion, known ligand). Untabulated names are NOT excluded, so an unusual
    designed residue still consumes a position."""
    key = resname.strip().upper()
    if key not in _TAB_CACHE:
        info = gemmi.find_tabulated_residue(key)
        _TAB_CACHE[key] = bool(info) and not info.is_amino_acid()
    return _TAB_CACHE[key]


def _element_of(name: str, element: str) -> str:
    """The atom's element symbol, upper-cased; guessed from a PDB-style atom name
    only when the element column is blank."""
    if element:
        return element.upper()
    stripped = name.strip()
    # ' CA ' is a carbon alpha; 'CA  ' is calcium. With no element column the only
    # honest guess is the first alphabetic character of the name field.
    for ch in stripped:
        if ch.isalpha():
            return ch.upper()
    return ""


class _Collector:
    """Accumulates residues per chain, in file order."""

    def __init__(self) -> None:
        self.chains_present: list[str] = []
        self.residues: dict[str, list[Residue]] = {}
        self._last_key: dict[str, tuple[str, str, str]] = {}
        self.has_hydrogens = False

    def saw_chain(self, chain: str) -> None:
        if chain not in self.residues:
            self.chains_present.append(chain)
            self.residues[chain] = []

    def add_atom(
        self,
        chain: str,
        resname: str,
        seq: str,
        icode: str,
        altloc: str,
        name: str,
        element: str,
        xyz: tuple[float, float, float],
    ) -> None:
        self.saw_chain(chain)
        el = _element_of(name, element)
        if el in ("H", "D"):
            # Dropped entirely: every measurement here is heavy-atom only, and a file
            # that does carry hydrogens must not silently change a distance, an angle
            # or a SASA. That the file HAD them is reported
            # (structure_has_hydrogens), because it changes nothing in the numbers and
            # a reader should know the proxy was used anyway.
            self.has_hydrogens = True
            return
        # One conformer per atom name; `Residue.add` keeps the FIRST one seen, which
        # is altloc-letter agnostic. `altloc` is therefore not filtered on here -- it
        # stays in the signature because the residue key must not split on it.
        key = (resname, seq, icode)
        if self._last_key.get(chain) != key:
            self._last_key[chain] = key
            self.residues[chain].append(Residue(chain, resname, seq, icode))
        self.residues[chain][-1].add(name, el, xyz)


def _is_cif(path: Path) -> bool:
    return path.name.lower().endswith(_CIF_SUFFIXES)


def _read_text(path: Path) -> str:
    if path.name.lower().endswith(".gz"):
        with gzip.open(path, "rt") as f:
            return f.read()
    return path.read_text()


def _read_pdb(path: Path) -> _Collector:
    out = _Collector()
    n_atoms = 0
    for line in _read_text(path).splitlines():
        record = line[:6]
        if record == "ENDMDL" and n_atoms:
            break  # first model only
        if record not in ("ATOM  ", "HETATM"):
            continue
        if len(line) < 54:
            raise StructureError(f"truncated {record.strip()} record: {line!r}")
        n_atoms += 1
        out.add_atom(
            chain=line[20:22].strip(),
            resname=line[17:21].strip(),
            seq=line[22:26].strip(),
            icode=line[26].strip(),
            altloc=line[16].strip(),
            name=line[12:16].strip(),
            element=line[76:78].strip() if len(line) >= 78 else "",
            xyz=(float(line[30:38]), float(line[38:46]), float(line[46:54])),
        )
    if n_atoms == 0:
        raise StructureError(f"no ATOM/HETATM records in {path.name}")
    return out


def _read_cif(path: Path) -> _Collector:
    block = gemmi.cif.read(str(path)).sole_block()

    def col(*tags: str) -> list[str] | None:
        for tag in tags:
            values = block.find_values(f"_atom_site.{tag}")
            if len(values):
                return [gemmi.cif.as_string(v) for v in values]
        return None

    x, y, z = col("Cartn_x"), col("Cartn_y"), col("Cartn_z")
    chain_col = col("auth_asym_id", "label_asym_id")
    atom_col = col("auth_atom_id", "label_atom_id")
    comp_col = col("auth_comp_id", "label_comp_id")
    if (
        x is None or y is None or z is None
        or chain_col is None or atom_col is None or comp_col is None
    ):
        raise StructureError(f"no usable _atom_site loop in {path.name}")
    seq_col = col("auth_seq_id", "label_seq_id")
    icode_col = col("pdbx_PDB_ins_code")
    alt_col = col("label_alt_id")
    elem_col = col("type_symbol")
    model_col = col("pdbx_PDB_model_num")

    def blank(v: str) -> str:
        return "" if v in ("", ".", "?") else v

    out = _Collector()
    first_model = model_col[0] if model_col else None
    for i in range(len(x)):
        if model_col is not None and model_col[i] != first_model:
            continue  # first model only
        out.add_atom(
            chain=chain_col[i],
            resname=comp_col[i],
            seq=blank(seq_col[i]) if seq_col else "",
            icode=blank(icode_col[i]) if icode_col else "",
            altloc=blank(alt_col[i]) if alt_col else "",
            name=atom_col[i],
            element=blank(elem_col[i]) if elem_col else "",
            xyz=(float(x[i]), float(y[i]), float(z[i])),
        )
    if not out.chains_present:
        raise StructureError(f"no atoms in the _atom_site loop of {path.name}")
    return out


def read_structure(path: Path) -> _Collector:
    if not path.exists():
        raise FileNotFoundError(f"structure missing: {path}")
    try:
        return _read_cif(path) if _is_cif(path) else _read_pdb(path)
    except StructureError:
        raise
    except Exception as e:  # noqa: BLE001 - any parse failure is "unreadable"
        raise StructureError(f"unreadable structure {path.name}: {e}") from e


# ---------------------------------------------------------------------------
# Solvent accessibility (Shrake-Rupley), same construction as ringfit's
# ---------------------------------------------------------------------------


class _Grid:
    """Uniform bucket grid over a point set, for neighbour lookups within one cell."""

    def __init__(self, coords: np.ndarray, cell: float) -> None:
        self.cell = cell
        self.coords = coords
        buckets: dict[tuple[int, int, int], list[int]] = {}
        if coords.size:
            keys = np.floor(coords / cell).astype(int)
            for i, key in enumerate(map(tuple, keys)):
                buckets.setdefault(key, []).append(i)  # type: ignore[arg-type]
        self.arrays = {k: np.asarray(v) for k, v in buckets.items()}

    def near(self, point: np.ndarray) -> np.ndarray:
        cx, cy, cz = (int(v) for v in np.floor(point / self.cell))
        found = [
            self.arrays[(cx + dx, cy + dy, cz + dz)]
            for dx in (-1, 0, 1)
            for dy in (-1, 0, 1)
            for dz in (-1, 0, 1)
            if (cx + dx, cy + dy, cz + dz) in self.arrays
        ]
        return np.concatenate(found) if found else np.empty(0, dtype=int)


def _sphere_points(n: int) -> np.ndarray:
    """``n`` near-uniform points on the unit sphere (golden-spiral / Fibonacci)."""
    i = np.arange(n, dtype=float) + 0.5
    phi = np.arccos(1.0 - 2.0 * i / n)
    theta = np.pi * (1.0 + 5.0**0.5) * i
    return np.stack(
        [np.cos(theta) * np.sin(phi), np.sin(theta) * np.sin(phi), np.cos(phi)], axis=1
    )


SPHERE = _sphere_points(N_SPHERE_POINTS)


def sasa(
    coords: np.ndarray, radii: np.ndarray, eval_idx: np.ndarray | None = None
) -> np.ndarray:
    """Shrake-Rupley SASA (A^2) per evaluated atom, occluded by *all* of ``coords``.

    ``eval_idx`` restricts which atoms are EVALUATED, never which ones occlude, so the
    side chain of one residue can be measured against a whole complex cheaply.
    """
    n_atoms = coords.shape[0]
    idx = np.arange(n_atoms) if eval_idx is None else np.asarray(eval_idx, dtype=int)
    if n_atoms == 0 or idx.size == 0:
        return np.zeros(idx.size)

    r = radii + PROBE_RADIUS
    grid = _Grid(coords, SASA_INFLUENCE)
    out = np.zeros(idx.size)
    for k, i in enumerate(idx):
        cand = grid.near(coords[i])
        cand = cand[cand != i]
        if cand.size:
            delta = coords[cand] - coords[i]
            dist = np.sqrt(np.einsum("ij,ij->i", delta, delta))
            keep = dist < r[i] + r[cand]
            cand, dist = cand[keep], dist[keep]
            cand = cand[np.argsort(dist)]  # nearest first: occludes the most
        points = coords[i] + r[i] * SPHERE
        for j in cand:
            delta = points - coords[j]
            open_mask = np.einsum("ij,ij->i", delta, delta) > r[j] ** 2
            if not open_mask.all():
                points = points[open_mask]
                if points.shape[0] == 0:
                    break
        out[k] = 4.0 * np.pi * r[i] ** 2 * points.shape[0] / N_SPHERE_POINTS
    return out


def _radius(element: str) -> float:
    return BONDI_RADII.get(element.upper(), DEFAULT_RADIUS)


# ---------------------------------------------------------------------------
# Groups
# ---------------------------------------------------------------------------


class Group:
    """One named group: where its positions came from, and what was resolved."""

    __slots__ = ("name", "position_cols", "expect_col", "positions", "expect_seq")

    def __init__(
        self,
        name: str,
        position_cols: list[str],
        expect_col: str | None,
        positions: list[str],
        expect_seq: str,
    ) -> None:
        self.name = name
        self.position_cols = position_cols
        self.expect_col = expect_col
        self.positions = positions  # raw strings; '?' means unresolvable
        self.expect_seq = expect_seq  # '' = not asked for, '?' = asked, unresolvable


def parse_group_spec(spec: str) -> list[tuple[str, list[str]]]:
    """``'hh:c1,c2;hr:c3,c4'`` -> ``[('hh', ['c1','c2']), ('hr', ['c3','c4'])]``."""
    groups: list[tuple[str, list[str]]] = []
    for token in spec.split(";"):
        token = token.strip()
        if not token:
            continue
        if ":" not in token:
            raise ValueError(f"malformed --group-spec entry {token!r}")
        name, columns = token.split(":", 1)
        groups.append((name.strip(), split_list(columns)))
    if not groups:
        raise ValueError("--group-spec is empty: there is nothing to measure")
    return groups


def parse_expect_spec(spec: str) -> dict[str, str]:
    """``'hh=col_a;hr=col_b'`` -> ``{'hh': 'col_a', 'hr': 'col_b'}``; 'none' -> {}."""
    if spec.strip().lower() == "none":
        return {}
    out: dict[str, str] = {}
    for token in spec.split(";"):
        token = token.strip()
        if not token:
            continue
        if "=" not in token:
            raise ValueError(f"malformed --expect-spec entry {token!r}")
        name, column = token.split("=", 1)
        out[name.strip()] = column.strip()
    return out


def parse_payload(
    payload: str, spec: list[tuple[str, list[str]]], expect_cols: dict[str, str]
) -> list[Group]:
    """The per-design payload ``'hh=18,19|HH;hr=20,?|RH'`` -> Group objects.

    The payload's groups must be exactly the --group-spec's, in the same order: the
    two come from the same submit and a disagreement means the manifest and the task
    file were written by different runs.
    """
    parsed: list[Group] = []
    tokens = [t.strip() for t in payload.split(";") if t.strip()]
    if len(tokens) != len(spec):
        raise ValueError(
            f"this design's payload has {len(tokens)} group(s) but the manifest "
            f"declares {len(spec)}: the task file and the manifest disagree"
        )
    for token, (name, position_cols) in zip(tokens, spec):
        if "=" not in token or "|" not in token:
            raise ValueError(f"malformed group payload {token!r}")
        got_name, rest = token.split("=", 1)
        positions_text, expect_text = rest.split("|", 1)
        if got_name.strip() != name:
            raise ValueError(
                f"payload group {got_name.strip()!r} where the manifest declares "
                f"{name!r}: the task file and the manifest disagree"
            )
        positions = [p.strip() for p in positions_text.split(",") if p.strip()]
        if len(positions) != len(position_cols):
            raise ValueError(
                f"group {name!r} has {len(positions)} position value(s) for "
                f"{len(position_cols)} column(s)"
            )
        parsed.append(
            Group(
                name=name,
                position_cols=position_cols,
                expect_col=expect_cols.get(name),
                positions=positions,
                expect_seq=expect_text.strip(),
            )
        )
    return parsed


def expected_residues(expect_seq: str, n: int, column: str) -> list[str]:
    """An --expect-seq cell -> ``n`` canonical three-letter residue names.

    Accepts a one-letter string ('HH') or a comma-joined three-letter list
    ('HIS,HIS'). A length disagreement is a refusal, not a truncation: the check was
    asked for and a partial check is not one.
    """
    text = expect_seq.strip()
    if "," in text:
        names = [canonical_resname(tok) for tok in split_list(text)]
    else:
        letters = text.replace(" ", "").upper()
        if not letters.isalpha():
            raise ValueError(
                f"{column} holds {expect_seq!r}, which is neither a one-letter "
                f"sequence nor a comma-joined three-letter list; the identity check "
                f"cannot be made"
            )
        one_to_three = {v: k for k, v in THREE_TO_ONE.items()}
        try:
            names = [one_to_three[letter] for letter in letters]
        except KeyError as e:
            raise ValueError(
                f"{column} holds {expect_seq!r}: {e.args[0]!r} is not a standard "
                f"amino-acid letter"
            ) from None
    if len(names) != n:
        raise ValueError(
            f"{column} holds {expect_seq!r} ({len(names)} residue(s)) but the group "
            f"has {n} position(s); the identity check cannot be made"
        )
    return names


def parse_expect_len(raw: str, column: str) -> int | None:
    """An expected binder length from a table cell: an integer, or a sequence whose
    length is taken. ``'-'`` means the check was not asked for."""
    text = raw.strip()
    if not text or text == ABSENT:
        return None
    if text == UNRESOLVED:
        raise ValueError(
            f"the binder-length check was asked for but {column} resolves nowhere "
            f"for this design (neither on its own row nor on any ancestor); a check "
            f"that cannot be made is an error, not a skipped check"
        )
    try:
        return int(text)
    except ValueError:
        pass
    # A float string with an integral value is the SAME length: an integer column of
    # the table round-trips as '60.0' the moment any row of it is NA, because pandas
    # makes the whole column float64.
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


# ---------------------------------------------------------------------------
# The measurement
# ---------------------------------------------------------------------------


def _polar_side_chain_atoms(
    residue: Residue, position: int
) -> list[tuple[str, np.ndarray, np.ndarray, str]]:
    """``(label, coordinate, direction, class)`` per polar side-chain heavy atom.

    ``direction`` is the unit vector the atom's hydrogen or lone pair points along:
    the negated sum of the unit vectors to its bonded heavy-atom antecedents. A
    residue missing one of those antecedents RAISES -- an incomplete side chain at a
    designed network position is a trust failure, not an atom to skip quietly.
    """
    resname = canonical_resname(residue.resname)
    out: list[tuple[str, np.ndarray, np.ndarray, str]] = []
    for name in residue.names:
        key = (resname, name.strip().upper())
        if key not in SIDE_CHAIN_POLAR:
            continue
        kind, antecedents = SIDE_CHAIN_POLAR[key]
        origin = residue.atom(name)
        if origin is None:  # unreachable: the name came from this residue
            continue
        point = np.asarray(origin, dtype=float)
        vectors = []
        for antecedent in antecedents:
            xyz = residue.atom(antecedent)
            if xyz is None:
                raise ValueError(
                    f"residue {resname} at position {position} has {name} but no "
                    f"{antecedent}; its hydrogen-bond direction cannot be computed "
                    f"and the side chain is incomplete"
                )
            delta = np.asarray(xyz, dtype=float) - point
            norm = float(np.linalg.norm(delta))
            if norm == 0.0:
                raise ValueError(
                    f"residue {resname} at position {position} has {name} and "
                    f"{antecedent} at the same coordinate"
                )
            vectors.append(delta / norm)
        direction = -np.sum(vectors, axis=0)
        norm = float(np.linalg.norm(direction))
        if norm == 0.0:
            raise ValueError(
                f"residue {resname} at position {position}: the antecedents of {name} "
                f"are collinear with it, so no direction can be computed"
            )
        out.append(
            (
                f"{position}:{resname}:{name.strip().upper()}",
                point,
                direction / norm,
                kind,
            )
        )
    return out


def _angle(direction: np.ndarray, delta: np.ndarray) -> float:
    """Angle (degrees) between a unit direction and a vector."""
    norm = float(np.linalg.norm(delta))
    if norm == 0.0:
        return 0.0
    cosine = float(np.dot(direction, delta / norm))
    return float(np.degrees(np.arccos(max(-1.0, min(1.0, cosine)))))


def _compatible(kind_a: str, kind_b: str) -> bool:
    """Could these two atoms bond at all? Two donor-only atoms cannot, and neither can
    two acceptor-only ones; 'both' pairs with anything."""
    if kind_a == BOTH_CAPABLE or kind_b == BOTH_CAPABLE:
        return True
    return kind_a != kind_b


def _fmt_dist(value: float | None) -> str:
    return "NA" if value is None else f"{value:.2f}"


def measure_group(
    group: Group,
    residues: list[Residue],
    positions: list[int],
    all_xyz: np.ndarray,
    all_radii: np.ndarray,
    atom_index: dict[int, list[int]],
    binder_xyz: np.ndarray,
    binder_radii: np.ndarray,
    binder_atom_index: dict[int, list[int]],
    min_hb: float,
    max_hb: float,
    max_angle: float,
    max_relsasa: float,
    metrics: dict,
) -> bool:
    """Fill ``metrics`` with one group's science columns. Returns its ``formed`` gate.

    ``residues`` are the group's residues, in the group's own column order, and
    ``positions`` their 1-based positions along the binder chain. ``all_xyz`` /
    ``all_radii`` are every non-excluded heavy atom of the WHOLE file, which is what
    makes the burial a burial in the complex, and ``atom_index`` maps each residue
    (by identity) to its atoms' indices in those arrays, in the residue's own atom
    order -- so a side chain is located in the environment by construction and never
    by matching coordinates. ``binder_xyz`` / ``binder_radii`` /
    ``binder_atom_index`` are the same three for the BINDER CHAIN ALONE, which is what
    separates a network buried in the binder's own fold from one buried only because
    the target sits on it.
    """
    g = group.name

    # --- polar contacts within the group -----------------------------------
    atoms = [
        _polar_side_chain_atoms(residue, position)
        for residue, position in zip(residues, positions)
    ]
    n_hb_proxy = 0
    n_geom = 0
    n_too_close = 0
    min_dist: float | None = None
    min_pair: str | None = None
    entries: list[str] = []
    bonded_pairs: set[tuple[int, int]] = set()
    for i in range(len(residues)):
        for j in range(i + 1, len(residues)):
            for label_a, point_a, dir_a, kind_a in atoms[i]:
                for label_b, point_b, dir_b, kind_b in atoms[j]:
                    delta = point_b - point_a
                    dist = float(np.linalg.norm(delta))
                    # UNCONDITIONAL: the closest approach whatever the window says, so
                    # a sub-min_hb_dist clash is readable rather than invisible.
                    if min_dist is None or dist < min_dist:
                        min_dist = dist
                        min_pair = f"{label_a}-{label_b}"
                    if dist < min_hb:
                        n_too_close += 1
                        continue
                    if dist > max_hb:
                        continue
                    angle_a = _angle(dir_a, delta)
                    angle_b = _angle(dir_b, -delta)
                    if angle_a > max_angle or angle_b > max_angle:
                        continue
                    n_geom += 1
                    if not _compatible(kind_a, kind_b):
                        continue
                    n_hb_proxy += 1
                    bonded_pairs.add((i, j))
                    entries.append(
                        f"{label_a}-{label_b}={dist:.2f}/{angle_a:.1f}/{angle_b:.1f}"
                    )

    # --- burial, in two environments ---------------------------------------
    # 1) every non-excluded chain of the file -- the gate, and the number the campaign
    #    asked for; 2) the binder chain alone -- the same ratio with the target taken
    #    away, which is the only thing that tells a CORE network from one that drifted
    #    to the interface and is buried by the target. The mean/max below aggregate
    #    over the residues that HAVE a side chain; a glycine is counted in n_no_sc and
    #    fails the gate rather than being averaged in as a 0.
    per_res: list[str] = []
    rel_values: list[float] = []
    rel_binder_values: list[float] = []
    abs_values: list[float] = []
    n_no_sc = 0
    for residue, position in zip(residues, positions):
        resname = canonical_resname(residue.resname)
        sc_idx = [
            k
            for k, name in enumerate(residue.names)
            if name.strip().upper() not in BACKBONE_ATOMS
        ]
        if not sc_idx:
            # Glycine, or a residue stripped to its backbone. Nothing to measure: NA,
            # never 0.0 (0 A^2 would read as "perfectly buried").
            n_no_sc += 1
            per_res.append(f"{position}:{resname}=NA/NA/NA")
            continue
        if id(residue) not in atom_index:
            raise ValueError(
                f"residue {resname} at position {position} was removed from the "
                f"burial environment by --exclude-resnames; a group residue cannot "
                f"be excluded from the structure it is measured in"
            )
        global_idx = [atom_index[id(residue)][k] for k in sc_idx]
        in_complex = float(
            sasa(all_xyz, all_radii, np.asarray(global_idx, dtype=int)).sum()
        )
        res_xyz = np.asarray(residue.xyz, dtype=float)
        res_radii = np.asarray([_radius(e) for e in residue.elements], dtype=float)
        alone = float(sasa(res_xyz, res_radii, np.asarray(sc_idx, dtype=int)).sum())
        if alone <= 0.0:
            # Impossible for a real side chain in isolation (nothing but its own
            # residue is present), so this is a broken residue rather than a buried
            # one -- and dividing by it would manufacture a burial of 0/0.
            raise ValueError(
                f"residue {resname} at position {position} has zero side-chain SASA "
                f"even in isolation; its coordinates are not usable"
            )
        relative = in_complex / alone
        # The SAME residue, the SAME isolated-residue normaliser, a smaller
        # environment: only the binder chain occludes. >= relative by construction.
        if id(residue) not in binder_atom_index:
            raise ValueError(
                f"residue {resname} at position {position} is not in the binder-only "
                f"atom set; the binder-only burial cannot be computed"
            )
        binder_idx = [binder_atom_index[id(residue)][k] for k in sc_idx]
        in_binder = float(
            sasa(binder_xyz, binder_radii, np.asarray(binder_idx, dtype=int)).sum()
        )
        relative_binder = in_binder / alone
        per_res.append(
            f"{position}:{resname}={in_complex:.2f}/{relative:.3f}"
            f"/{relative_binder:.3f}"
        )
        abs_values.append(in_complex)
        rel_values.append(relative)
        rel_binder_values.append(relative_binder)

    buried = bool(
        n_no_sc == 0
        and rel_values
        and max(rel_values) <= max_relsasa
    )
    formed = bool(n_hb_proxy >= 1 and buried)

    metrics.update(
        {
            f"{g}_n_hb_proxy": n_hb_proxy,
            f"{g}_n_contacts_geom": n_geom,
            f"{g}_n_res_pairs_hb_proxy": len(bonded_pairs),
            f"{g}_n_too_close": n_too_close,
            f"{g}_min_dist": min_dist,
            f"{g}_min_dist_pair": min_pair,
            f"{g}_hb_proxy": ";".join(entries),
            f"{g}_sc_sasa_max": max(abs_values) if abs_values else None,
            f"{g}_sc_relsasa_mean": (
                float(np.mean(rel_values)) if rel_values else None
            ),
            f"{g}_sc_relsasa_max": max(rel_values) if rel_values else None,
            # The MAXIMUM over the group's residues (its least buried one), same
            # statistic as sc_relsasa_max -- the name carries the ENVIRONMENT, not the
            # statistic, which is this tool's one naming irregularity.
            f"{g}_sc_relsasa_binder_only": (
                max(rel_binder_values) if rel_binder_values else None
            ),
            f"{g}_per_res_sasa": ";".join(per_res),
            f"{g}_n_res_no_sc": n_no_sc,
            f"{g}_buried": buried,
            f"{g}_formed": formed,
        }
    )
    return formed


def measure(
    path: Path,
    binder_chain: str,
    groups: list[Group],
    excluded: set[str],
    min_hb: float,
    max_hb: float,
    max_angle: float,
    max_relsasa: float,
    expect_len: int | None,
    expect_len_col: str,
    metrics: dict,
) -> dict:
    """One structure + its groups -> metrics. Raises on anything that makes the
    measurement -- or the MAPPING behind it -- untrustworthy; main() records the
    exception as the design's status, with every SCIENCE column NA.

    ``metrics`` is filled IN PLACE as facts are established, so an error row still
    carries what was known before the failure (the chains found, the binder's residue
    count, the residues found at the positions) -- those are what diagnose a wrong
    chain letter or a wrong position mapping."""
    found = read_structure(path)
    metrics["chain_ids_found"] = ",".join(found.chains_present)
    metrics["structure_has_hydrogens"] = found.has_hydrogens

    if binder_chain not in found.residues:
        raise ValueError(
            f"binder chain {binder_chain} absent from {path.name} "
            f"(have: {','.join(found.chains_present) or 'none'})"
        )

    # The binder's residue list IN FILE ORDER -- this is what a position indexes into.
    # A NON-AMINO-ACID RESIDUE IN THIS CHAIN IS A REFUSAL, not a residue to drop: the
    # same rule hbgraft applies. Dropping it would renumber every later residue
    # silently, and a silent ordinal shift is exactly the failure this tool exists to
    # catch. (gemmi's residue table decides what counts as an amino acid; an
    # UNTABULATED name is accepted, so a designed non-standard residue still consumes
    # a position. This is a DIFFERENT filter from --exclude-resnames, which only
    # decides what occludes in the burial calculation.)
    binder_res = list(found.residues[binder_chain])
    het = [r for r in binder_res if _excluded_residue(r.resname)]
    if het:
        preview = ",".join(
            f"{r.resname.strip()}{r.seq}" for r in het[:5]
        ) + (" ..." if len(het) > 5 else "")
        raise ValueError(
            f"binder chain {binder_chain} of {path.name} holds {len(het)} "
            f"non-amino-acid residue(s) ({preview}); they would shift every later "
            f"position, so the chain is refused rather than silently renumbered"
        )
    if not binder_res:
        raise ValueError(
            f"binder chain {binder_chain} of {path.name} has no amino-acid residues"
        )
    metrics["binder_chain_n_res"] = len(binder_res)

    if expect_len is not None:
        metrics["expect_binder_len"] = expect_len
        if expect_len != len(binder_res):
            raise ValueError(
                f"binder chain {binder_chain} of {path.name} has {len(binder_res)} "
                f"residues but {expect_len_col} says {expect_len}; the positions "
                f"would land on the wrong residues"
            )

    # --- positions and identity, per group ---------------------------------
    # all_positions_in_range stays NA until every group's positions have been read and
    # checked: "no position was found out of range" must not be written before the
    # positions were read at all.
    n_checked = 0
    resolved: list[tuple[Group, list[Residue], list[int]]] = []
    for group in groups:
        g = group.name
        positions: list[int] = []
        for column, raw in zip(group.position_cols, group.positions):
            if raw == UNRESOLVED:
                raise ValueError(
                    f"group {g}: column {column} resolves to no integer position for "
                    f"this design (neither on its own row nor on any ancestor); a "
                    f"position that cannot be read is an error, never a skipped "
                    f"position"
                )
            positions.append(int(raw))
        metrics[f"{g}_positions"] = ",".join(str(p) for p in positions)
        n_checked += len(positions)
        repeated = sorted({p for p in positions if positions.count(p) > 1})
        if repeated:
            metrics["n_positions_checked"] = n_checked
            raise ValueError(
                f"group {g}: position(s) {','.join(str(p) for p in repeated)} appear "
                f"twice; a group measures bonds BETWEEN its residues and a residue "
                f"cannot bond itself, so two of its columns resolving to the same "
                f"position is a mapping error"
            )
        out_of_range = [p for p in positions if p < 1 or p > len(binder_res)]
        if out_of_range:
            metrics["all_positions_in_range"] = False
            metrics["n_positions_checked"] = n_checked
            raise ValueError(
                f"group {g}: position(s) {','.join(str(p) for p in out_of_range)} are "
                f"outside chain {binder_chain} of {path.name}, which has "
                f"{len(binder_res)} residues"
            )
        group_res = [binder_res[p - 1] for p in positions]
        names = [canonical_resname(r.resname) for r in group_res]
        metrics[f"{g}_resnames"] = ",".join(names)
        metrics[f"{g}_seq"] = "".join(THREE_TO_ONE.get(n, "X") for n in names)
        resnums = [r.resnum() for r in group_res]
        metrics[f"{g}_resnums"] = ",".join(
            "NA" if n is None else str(n) for n in resnums
        )
        metrics[f"{g}_pos_eq_resnum"] = all(
            rn is not None and rn == p for rn, p in zip(resnums, positions)
        )
        metrics[f"{g}_n_res"] = len(group_res)

        if group.expect_seq:
            column = group.expect_col or f"the --expect-seq column of {g}"
            if group.expect_seq == UNRESOLVED:
                raise ValueError(
                    f"group {g}: the identity check was asked for but {column} "
                    f"resolves nowhere for this design; a check that cannot be made "
                    f"is an error, not a skipped check"
                )
            expected = expected_residues(group.expect_seq, len(positions), column)
            metrics[f"{g}_expect_seq"] = "".join(
                THREE_TO_ONE.get(n, "X") for n in expected
            )
            matched = expected == names
            metrics[f"{g}_seq_match"] = matched
            if not matched:
                raise ValueError(
                    f"group {g}: {column} expects {','.join(expected)} at positions "
                    f"{','.join(str(p) for p in positions)} of chain {binder_chain} "
                    f"but {path.name} holds {','.join(names)}; the position mapping "
                    f"is wrong and every number would be measured on the wrong "
                    f"residues"
                )
        resolved.append((group, group_res, positions))
    metrics["n_positions_checked"] = n_checked
    metrics["all_positions_in_range"] = True
    # The whole-design form of the per-group column, so a filter can gate on the
    # numbering agreeing without knowing the run's group names.
    metrics["all_pos_eq_resnum"] = all(
        bool(metrics[f"{group.name}_pos_eq_resnum"]) for group, _res, _pos in resolved
    )

    # --- the burial environments: the whole file, and the binder chain alone -
    # The residue names are matched AS THE FILE SPELLS THEM (upper-cased), not
    # canonicalised: excluding 'MET' must not silently also remove an MSE. The
    # binder-only arrays carry the SAME residues under the SAME --exclude-resnames
    # rule, so the two ratios differ only by what was taken away.
    xyz: list[tuple[float, float, float]] = []
    radii: list[float] = []
    atom_index: dict[int, list[int]] = {}
    binder_xyz_list: list[tuple[float, float, float]] = []
    binder_radii_list: list[float] = []
    binder_atom_index: dict[int, list[int]] = {}
    n_excluded_atoms = 0
    for chain in found.chains_present:
        for residue in found.residues[chain]:
            if residue.resname.strip().upper() in excluded:
                n_excluded_atoms += len(residue.names)
                continue
            indices: list[int] = []
            binder_indices: list[int] = []
            for element, point in zip(residue.elements, residue.xyz):
                indices.append(len(xyz))
                xyz.append(point)
                radii.append(_radius(element))
                if chain == binder_chain:
                    binder_indices.append(len(binder_xyz_list))
                    binder_xyz_list.append(point)
                    binder_radii_list.append(_radius(element))
            atom_index[id(residue)] = indices
            if chain == binder_chain:
                binder_atom_index[id(residue)] = binder_indices
    metrics["n_atoms_excluded"] = n_excluded_atoms
    metrics["n_occluder_atoms"] = len(xyz)
    metrics["n_occluder_atoms_binder"] = len(binder_xyz_list)
    if not xyz:
        raise ValueError(
            f"{path.name} has no heavy atom left after --exclude-resnames; burial "
            f"cannot be computed"
        )
    all_xyz = np.asarray(xyz, dtype=float)
    all_radii = np.asarray(radii, dtype=float)
    binder_xyz = np.asarray(binder_xyz_list, dtype=float).reshape(-1, 3)
    binder_radii = np.asarray(binder_radii_list, dtype=float)

    # --- the science, per group --------------------------------------------
    n_formed = 0
    for group, group_res, positions in resolved:
        if measure_group(
            group,
            group_res,
            positions,
            all_xyz,
            all_radii,
            atom_index,
            binder_xyz,
            binder_radii,
            binder_atom_index,
            min_hb,
            max_hb,
            max_angle,
            max_relsasa,
            metrics,
        ):
            n_formed += 1
    metrics["n_groups_formed"] = n_formed
    metrics["all_formed"] = n_formed == len(groups)
    return metrics


# ---------------------------------------------------------------------------
# Output
# ---------------------------------------------------------------------------


def _fmt(value) -> str:
    if value is None:
        return ""
    if isinstance(value, bool):
        return "True" if value else "False"
    if isinstance(value, float):
        return f"{value:.6f}"
    return str(value)


def result_columns(group_names: list[str]) -> list[str]:
    """The per-design TSV header for this run's groups.

    collect_hbcheck.py rebuilds exactly this list from the row's own ``groups`` cell,
    which is why that cell is written on EVERY row, error rows included.
    """
    columns = ["name", "status", "path", *FIXED_TRUST_COLUMNS]
    for name in group_names:
        columns += [f"{name}_{suffix}" for suffix in GROUP_TRUST_SUFFIXES]
        columns += [f"{name}_{suffix}" for suffix in GROUP_SCIENCE_SUFFIXES]
    columns += FIXED_SCIENCE_COLUMNS
    return columns


def write_result(
    out_dir: Path,
    name: str,
    status: str,
    path: str,
    metrics: dict,
    group_names: list[str],
) -> None:
    out_dir.mkdir(parents=True, exist_ok=True)
    columns = result_columns(group_names)
    with open(out_dir / f"{name}.tsv", "w", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(columns)
        w.writerow(
            [name, status, path, *(_fmt(metrics.get(c)) for c in columns[3:])]
        )


def main() -> None:
    ap = argparse.ArgumentParser(
        description="Do the designed hydrogen-bond networks still form in this "
        "structure, and are they still buried?"
    )
    ap.add_argument(
        "--task-file",
        type=Path,
        required=True,
        help="Tab-separated 'name<TAB>structure<TAB>expect_len<TAB>payload' rows, one "
        "per design. '-' marks an absent field and '?' an unresolvable value; no "
        "field is ever empty.",
    )
    ap.add_argument("--binder-chain", required=True,
                    help="The binder chain ID, in the auth_asym_id namespace.")
    ap.add_argument("--min-hb-dist", type=float, required=True)
    ap.add_argument("--max-hb-dist", type=float, required=True)
    ap.add_argument("--max-angle", type=float, required=True)
    ap.add_argument("--max-sc-relsasa", type=float, required=True)
    ap.add_argument("--group-spec", required=True,
                    help="'<name>:<col>,<col>;<name>:<col>,<col>' -- the groups and "
                         "the table columns their positions came from (echoed).")
    ap.add_argument("--expect-spec", default="none",
                    help="'<name>=<column>;...' or 'none': which column supplied each "
                         "group's expected residues (echoed).")
    ap.add_argument("--exclude-resnames", default="none",
                    help="Comma-joined residue names dropped from the burial "
                         "environment, or 'none'.")
    ap.add_argument("--expect-len-col", default="none",
                    help="Only used to name the column in error messages.")
    ap.add_argument("--input-column", default="the input structure column",
                    help="Only used to name the column in the 'could not resolve' "
                         "error.")
    ap.add_argument("--out-dir", type=Path, required=True)
    args = ap.parse_args(namespace=Args())

    binder_chain = args.binder_chain.strip()
    if not binder_chain:
        raise ValueError("--binder-chain is empty")
    if args.min_hb_dist < 0:
        raise ValueError("--min-hb-dist must be >= 0")
    if args.max_hb_dist <= 0:
        raise ValueError("--max-hb-dist must be > 0")
    if args.min_hb_dist >= args.max_hb_dist:
        raise ValueError(
            f"--min-hb-dist ({args.min_hb_dist}) must be below --max-hb-dist "
            f"({args.max_hb_dist}); otherwise the window is empty and no bond can "
            f"ever qualify"
        )
    if not 0 < args.max_angle <= 180:
        raise ValueError("--max-angle must be in (0, 180]")
    if not 0 <= args.max_sc_relsasa <= 1:
        raise ValueError("--max-sc-relsasa must be a fraction in [0, 1]")

    spec = parse_group_spec(args.group_spec)
    expect_cols = parse_expect_spec(args.expect_spec)
    unknown = sorted(set(expect_cols) - {name for name, _ in spec})
    if unknown:
        raise ValueError(f"--expect-spec names undeclared group(s): {unknown}")
    group_names = [name for name, _ in spec]
    excluded = {
        token.upper()
        for token in split_list(args.exclude_resnames)
        if token.lower() != "none"
    }
    expect_len_col = args.expect_len_col or "the expected-binder-length column"

    echo = {
        "binder_chain": binder_chain,
        "input_column": args.input_column,
        "groups": ",".join(group_names),
        "n_groups": len(group_names),
        "excluded_resnames": ",".join(sorted(excluded)) or "none",
        "min_hb_dist": args.min_hb_dist,
        "max_hb_dist": args.max_hb_dist,
        "max_angle": args.max_angle,
        "max_sc_relsasa": args.max_sc_relsasa,
    }
    for name, columns in spec:
        echo[f"{name}_position_cols"] = ",".join(columns)
        echo[f"{name}_expect_col"] = expect_cols.get(name)

    # Every key an ERROR row may keep: the echo of the question plus the trust facts
    # established before the failure. Everything else is science and is dropped, so a
    # half-finished measurement can never be read as a measured 0.
    keepable = set(echo) | set(FIXED_TRUST_COLUMNS)
    for name in group_names:
        keepable |= {f"{name}_{suffix}" for suffix in GROUP_TRUST_SUFFIXES}

    with open(args.task_file) as f:
        members = [line.rstrip("\n").split("\t") for line in f if line.strip()]

    for member in members:
        if len(member) != 4:
            raise ValueError(
                f"malformed task row {member!r}: expected "
                f"'name<TAB>structure<TAB>expect_len<TAB>payload'"
            )
        name, src, expect_len_raw, payload = member
        metrics = dict(echo)
        try:
            groups = parse_payload(payload, spec, expect_cols)
            if src.strip() in ("", ABSENT):
                raise ValueError(
                    f"could not resolve a structure path from column "
                    f"{args.input_column!r} for this design -- neither on its own row "
                    f"nor on any ancestor (parent_name/parent_table)"
                )
            expect_len = parse_expect_len(expect_len_raw, expect_len_col)
            measure(
                Path(src),
                binder_chain,
                groups,
                excluded,
                args.min_hb_dist,
                args.max_hb_dist,
                args.max_angle,
                args.max_sc_relsasa,
                expect_len,
                expect_len_col,
                metrics,
            )
            write_result(args.out_dir, name, "OK", src, metrics, group_names)
            summary = " ".join(
                f"{g}: n_hb_proxy={metrics[f'{g}_n_hb_proxy']} "
                f"(geom={metrics[f'{g}_n_contacts_geom']} "
                f"too_close={metrics[f'{g}_n_too_close']}) "
                f"min_dist={_fmt_dist(metrics[f'{g}_min_dist'])} "
                f"relsasa_max={_fmt_dist(metrics[f'{g}_sc_relsasa_max'])} "
                f"(binder_only={_fmt_dist(metrics[f'{g}_sc_relsasa_binder_only'])}) "
                f"buried={metrics[f'{g}_buried']} formed={metrics[f'{g}_formed']} "
                f"[{metrics[f'{g}_resnames']} @ {metrics[f'{g}_positions']}]"
                for g in group_names
            )
            print(f"{name}: all_formed={metrics['all_formed']} | {summary}")
        except Exception as e:  # noqa: BLE001 - errors are recorded as data
            msg = " ".join(str(e).split())  # one line: it lands in a TSV cell
            print(f"{name}: ERROR {msg}", file=sys.stderr)
            # The ECHO of the question and whatever TRUST facts were established
            # before the failure survive -- they are what diagnose a wrong chain
            # letter, a wrong position mapping or a residue that is not the one the
            # design pinned. EVERY SCIENCE COLUMN IS EMPTY (NA), never 0.
            kept = {k: v for k, v in metrics.items() if k in keepable}
            write_result(args.out_dir, name, f"error: {msg}", "", kept, group_names)


if __name__ == "__main__":
    main()
