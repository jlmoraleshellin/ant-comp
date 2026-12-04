#!/usr/bin/env python3
"""Per-task step of atomprobe: atom-group B, RMSD against a reference and closest approach to a binder.

Per design, writes <name>.tsv (one row) and, on success, <name>_atoms.tsv (every group atom).
Every refusal is recorded as 'error: ...' with every number empty (NA), never 0.
"""

import argparse
import csv
import sys
from dataclasses import dataclass
from pathlib import Path

import atomprobe_spec as spec
import gemmi
import numpy as np

WATER_NAMES = {"HOH", "WAT", "DOD", "H2O"}
BASIC_NITROGENS = {"LYS": {"NZ"}, "ARG": {"NE", "NH1", "NH2"}}
# Atom pairs a predictor or generator labels arbitrarily. PHE and TYR flip both pairs together.
EQUIVALENT_PAIRS = {
    "ASP": (("OD1", "OD2"),),
    "GLU": (("OE1", "OE2"),),
    "ARG": (("NH1", "NH2"),),
    "VAL": (("CG1", "CG2"),),
    "LEU": (("CD1", "CD2"),),
    "PHE": (("CD1", "CD2"), ("CE1", "CE2")),
    "TYR": (("CD1", "CD2"), ("CE1", "CE2")),
}
ATOM_COLUMNS = [
    "group",
    "chain",
    "resnum",
    "resname",
    "atom",
    "ref_atom",
    "b",
    "disp_to_ref",
    "nearest_binder",
    "nearest_binder_dist",
]
DECIMALS = 3


def refuse_repeated_residues(st: gemmi.Structure, label: str) -> None:
    """Must run before remove_alternative_conformations(): gemmi merges a reused chain letter
    into one chain, and the altloc filter then silently drops the repeated residues."""
    for chain in st[0]:
        keys = [
            (r.seqid.num, r.seqid.icode.strip())
            for r in chain
            if r.name.strip().upper() not in WATER_NAMES
        ]
        repeated = sorted({k for k in keys if keys.count(k) > 1})
        if repeated:
            shown = ",".join(f"{n}{i}" for n, i in repeated[:5])
            raise ValueError(
                f"chain {chain.name} of the {label} structure holds {len(repeated)} residue "
                f"number(s) more than once ({shown}{'...' if len(repeated) > 5 else ''}): a "
                f"chain letter used twice, or alternative residue identities; atomprobe pairs "
                f"residues by number and will not guess"
            )


class Structure:
    def __init__(self, path: Path, label: str):
        if not path.exists():
            raise FileNotFoundError(f"{label} structure missing: {path}")
        st = gemmi.read_structure(str(path))
        if len(st) == 0:
            raise ValueError(f"no model in the {label} structure {path.name}")
        refuse_repeated_residues(st, label)
        st.remove_alternative_conformations()
        st.remove_hydrogens()
        self.label = label
        self.model = st[0]
        b_values = [
            a.b_iso
            for c in self.model
            for r in c
            if r.name.strip().upper() not in WATER_NAMES
            for a in r
        ]
        if not b_values:
            raise ValueError(f"no non-water heavy atoms in the {label} structure {path.name}")
        self.b_min, self.b_max = float(min(b_values)), float(max(b_values))
        self.chain_names = [c.name for c in self.model]
        self._residues: dict[str, dict[int, gemmi.Residue]] = {}

    def residues(self, chain: str) -> dict[int, gemmi.Residue]:
        if chain not in self._residues:
            if chain not in self.chain_names:
                raise ValueError(
                    f"chain {chain} is absent from the {self.label} structure "
                    f"(chains: {','.join(self.chain_names)})"
                )
            by_number: dict[int, gemmi.Residue] = {}
            for c in self.model:
                if c.name != chain:
                    continue
                for res in c:
                    if res.name.strip().upper() in WATER_NAMES:
                        continue
                    num = res.seqid.num
                    if num in by_number:
                        raise ValueError(
                            f"chain {chain} of the {self.label} structure has residue number "
                            f"{num} twice (insertion codes or a repeated number); atomprobe "
                            f"matches residues by number only"
                        )
                    by_number[num] = res
            self._residues[chain] = by_number
        return self._residues[chain]

    def span(self, chain: str) -> str:
        nums = sorted(self.residues(chain))
        return f"{nums[0]}-{nums[-1]} ({len(nums)} residues)" if nums else "no residues"

    def residue(self, chain: str, num: int, context: str) -> gemmi.Residue:
        try:
            res = self.residues(chain).get(num)
        except ValueError as e:
            raise ValueError(f"{context}: {e}") from e
        if res is None:
            raise ValueError(
                f"{context}: residue {chain}{num} is absent from the {self.label} structure "
                f"(chain {chain} spans {self.span(chain)})"
            )
        return res

    def binder_atoms(self, chain: str) -> list["BinderAtom"]:
        self.residues(chain)
        atoms: list[BinderAtom] = []
        for c in self.model:
            if c.name != chain:
                continue
            for res in c:
                if res.name.strip().upper() in WATER_NAMES:
                    continue
                label = f"{chain}{res.seqid.num}{res.seqid.icode.strip()}"
                for a in res:
                    atoms.append(
                        BinderAtom(
                            label,
                            res.name.strip(),
                            a.name.strip(),
                            a.element.name.upper(),
                            np.array([a.pos.x, a.pos.y, a.pos.z]),
                        )
                    )
        if not atoms:
            raise ValueError(f"binder chain {chain} has no heavy atoms in the input structure")
        return atoms


@dataclass
class BinderAtom:
    residue: str
    resname: str
    atom: str
    element: str
    xyz: np.ndarray

    @property
    def is_basic_nitrogen(self) -> bool:
        return self.atom in BASIC_NITROGENS.get(self.resname.upper(), ())


@dataclass
class GroupAtom:
    group: str
    chain: str
    resnum: int
    resname: str
    atom: str
    element: str
    b: float
    xyz_in: np.ndarray
    xyz_ref: np.ndarray
    partner: str | None = None
    xyz_ref_partner: np.ndarray | None = None


def fit_pairs(
    pred: Structure, ref: Structure, fits: list[spec.Fit]
) -> tuple[np.ndarray, np.ndarray]:
    in_xyz: list[np.ndarray] = []
    ref_xyz: list[np.ndarray] = []
    differing: list[str] = []
    for fit in fits:
        pred_res, ref_res = pred.residues(fit.chain), ref.residues(fit.chain)
        if fit.first is None:
            pred_nums = sorted(n for n, r in pred_res.items() if r.find_atom("CA", "*"))
            ref_nums = sorted(n for n, r in ref_res.items() if r.find_atom("CA", "*"))
            if pred_nums != ref_nums:
                raise ValueError(
                    f"fit chain {fit.chain}: {len(pred_nums)} residues with a CA in the input "
                    f"({pred.span(fit.chain)}) but {len(ref_nums)} in the reference "
                    f"({ref.span(fit.chain)}); the numbering differs, give a residue range"
                )
            nums: list[int] = pred_nums
        else:
            assert fit.last is not None
            nums = list(range(fit.first, fit.last + 1))
        for num in nums:
            context = f"fit chain {fit.chain}"
            p = pred.residue(fit.chain, num, context)
            r = ref.residue(fit.chain, num, context)
            if p.name.strip() != r.name.strip():
                differing.append(f"{fit.chain}{num} {p.name.strip()} vs {r.name.strip()}")
            p_ca, r_ca = p.find_atom("CA", "*"), r.find_atom("CA", "*")
            if p_ca is None or r_ca is None:
                where = pred.label if p_ca is None else ref.label
                raise ValueError(f"fit residue {fit.chain}{num} has no CA in the {where} structure")
            in_xyz.append(np.array([p_ca.pos.x, p_ca.pos.y, p_ca.pos.z]))
            ref_xyz.append(np.array([r_ca.pos.x, r_ca.pos.y, r_ca.pos.z]))
    if differing:
        raise ValueError(
            f"{len(differing)} of {len(in_xyz)} fit positions have different residue names in "
            f"the input and the reference (first: {differing[0]}): a numbering shift or a "
            f"different sequence"
        )
    return np.array(in_xyz).reshape(-1, 3), np.array(ref_xyz).reshape(-1, 3)


def superpose(mobile: np.ndarray, target: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Kabsch: rotation and translation with ``mobile @ rot.T + shift ~ target``."""
    mobile_centre, target_centre = mobile.mean(axis=0), target.mean(axis=0)
    u, _, vt = np.linalg.svd((mobile - mobile_centre).T @ (target - target_centre))
    sign = 1.0 if np.linalg.det(vt.T @ u.T) >= 0 else -1.0
    rot = vt.T @ np.diag([1.0, 1.0, sign]) @ u.T
    return rot, target_centre - rot @ mobile_centre


def resolve_group(group: spec.Group, pred: Structure, ref: Structure) -> list[GroupAtom]:
    context = f"group {group.name}"
    atoms: list[GroupAtom] = []
    for num in range(group.first, group.last + 1):
        p = pred.residue(group.chain, num, context)
        r = ref.residue(group.chain, num, context)
        if p.name.strip() != r.name.strip():
            raise ValueError(
                f"{context}: residue {group.chain}{num} is {p.name.strip()} in the input and "
                f"{r.name.strip()} in the reference: a numbering shift or a different sequence"
            )
        partners = equivalent_partners(group, num, p.name.strip())
        for atom_name in group.atoms:
            p_atom, r_atom = p.find_atom(atom_name, "*"), r.find_atom(atom_name, "*")
            for structure, found in ((pred, p_atom), (ref, r_atom)):
                if found is None:
                    raise ValueError(
                        f"{context}: atom {atom_name} of residue {group.chain}{num} "
                        f"({p.name.strip()}) is absent from the {structure.label} structure"
                    )
            atoms.append(
                GroupAtom(
                    group.name,
                    group.chain,
                    num,
                    p.name.strip(),
                    atom_name,
                    p_atom.element.name.upper(),
                    float(p_atom.b_iso),
                    np.array([p_atom.pos.x, p_atom.pos.y, p_atom.pos.z]),
                    np.array([r_atom.pos.x, r_atom.pos.y, r_atom.pos.z]),
                    partners.get(atom_name),
                    None,
                )
            )
        for a in atoms[-len(group.atoms) :]:
            if a.partner is not None:
                other = r.find_atom(a.partner, "*")
                a.xyz_ref_partner = np.array([other.pos.x, other.pos.y, other.pos.z])
    return atoms


def equivalent_partners(group: spec.Group, num: int, resname: str) -> dict[str, str]:
    """Atom name -> its equivalent partner, for each pair the group holds completely. A pair the
    group holds with one member only is refused."""
    partners: dict[str, str] = {}
    for first, second in EQUIVALENT_PAIRS.get(resname.upper(), ()):
        held = [a for a in (first, second) if a in group.atoms]
        if len(held) == 1:
            raise ValueError(
                f"group {group.name}: residue {group.chain}{num} ({resname}) holds {held[0]} but "
                f"not {second if held[0] == first else first} of the equivalent pair "
                f"{first}/{second}; equivalent atoms are labelled arbitrarily by predictors and "
                f"generators, so a group must include both"
            )
        if len(held) == 2:
            partners[first], partners[second] = second, first
    return partners


def assign_reference(
    group_atoms: list[GroupAtom], moved: np.ndarray
) -> tuple[np.ndarray, list[str], dict[str, int]]:
    """Per residue, the lower-squared-error of the two assignments of equivalent atoms (all
    pairs of a residue flip together). Returns per-atom displacement, the reference atom name
    actually compared, and the number of residues that used the swapped assignment per group."""
    displacement = np.empty(len(group_atoms))
    ref_names = [a.atom for a in group_atoms]
    swapped: dict[str, int] = {}
    by_residue: dict[tuple[str, int], list[int]] = {}
    for k, a in enumerate(group_atoms):
        by_residue.setdefault((a.group, a.resnum), []).append(k)
        swapped.setdefault(a.group, 0)
    for (group, _), idx in by_residue.items():
        keep = np.array([np.linalg.norm(moved[k] - group_atoms[k].xyz_ref) for k in idx])
        flipped = np.array(
            [
                np.linalg.norm(
                    moved[k]
                    - (
                        group_atoms[k].xyz_ref
                        if group_atoms[k].xyz_ref_partner is None
                        else group_atoms[k].xyz_ref_partner
                    )
                )
                for k in idx
            ]
        )
        if (flipped**2).sum() < (keep**2).sum():
            displacement[idx] = flipped
            for k in idx:
                partner = group_atoms[k].partner
                if partner is not None:
                    ref_names[k] = partner
            swapped[group] += 1
        else:
            displacement[idx] = keep
    return displacement, ref_names, swapped


def groups_found(groups: list[spec.Group], resolved: dict[str, list[GroupAtom]]) -> str:
    parts = []
    for g in groups:
        atoms = resolved[g.name]
        names = [a.resname for a in atoms if a.atom == g.atoms[0]]
        numbers = f"{g.first}" if g.first == g.last else f"{g.first}-{g.last}"
        parts.append(f"{g.name}={g.chain}{numbers}[{','.join(names)}]:{','.join(g.atoms)}")
    return ";".join(parts)


def round_d(values: np.ndarray) -> np.ndarray:
    return np.round(values, DECIMALS)


def contact_columns(
    name: str,
    rows: slice,
    distances: np.ndarray,
    group_atoms: list[GroupAtom],
    binder: list[BinderAtom],
    contact_cutoff: float,
    polar_cutoff: float,
) -> dict[str, object]:
    d = distances[rows]
    mine = group_atoms[rows]
    i, j = np.unravel_index(np.argmin(d), d.shape)
    closest = (
        f"{binder[j].residue}:{binder[j].resname}:{binder[j].atom}"
        f"~{mine[i].chain}{mine[i].resnum}:{mine[i].atom}"
    )
    near_group = d.min(axis=0)
    basic = np.array([b.is_basic_nitrogen for b in binder])
    group_oxygens = [k for k, a in enumerate(mine) if a.element == "O"]
    n_polar = None
    if group_oxygens:
        polar = np.array([b.element in ("N", "O") for b in binder])
        n_polar = int(((d[group_oxygens].min(axis=0) <= polar_cutoff) & polar).sum())
    return {
        f"{name}_min_dist": float(d[i, j]),
        f"{name}_closest": closest,
        f"{name}_n_within": int((near_group <= contact_cutoff).sum()),
        f"{name}_n_polar": n_polar,
        f"{name}_n_basic": int(((near_group <= contact_cutoff) & basic).sum()),
    }


def measure(
    pred_path: Path,
    ref_path: Path,
    fits: list[spec.Fit],
    groups: list[spec.Group],
    contact_names: list[str],
    binder_chain: str | None,
    contact_cutoff: float,
    polar_cutoff: float,
    min_fit_ca: int,
) -> tuple[dict[str, object], list[list[object]]]:
    if pred_path.resolve() == ref_path.resolve():
        raise ValueError(f"the reference is the input file itself ({pred_path}): circular")
    pred = Structure(pred_path, "input")
    ref = Structure(ref_path, "reference")

    fit_in, fit_ref = fit_pairs(pred, ref, fits)
    if len(fit_in) < min_fit_ca:
        raise ValueError(
            f"only {len(fit_in)} CA atoms in the superposition (minimum {min_fit_ca}, "
            f"--min-fit-ca)"
        )
    rot, shift = superpose(fit_in, fit_ref)
    fit_rmsd = float(np.sqrt(((fit_in @ rot.T + shift - fit_ref) ** 2).sum(axis=1).mean()))

    fit_chains = {f.chain for f in fits}
    for chain in sorted({g.chain for g in groups} - fit_chains):
        n_in, n_ref = len(pred.residues(chain)), len(ref.residues(chain))
        if n_in != n_ref:
            raise ValueError(
                f"group chain {chain} is not a fit chain and has {n_in} residues in the input "
                f"but {n_ref} in the reference: not the same chain (a peptide-free complex "
                f"puts the binder under this letter?)"
            )

    resolved = {g.name: resolve_group(g, pred, ref) for g in groups}
    group_atoms = [a for g in groups for a in resolved[g.name]]
    in_xyz = np.array([a.xyz_in for a in group_atoms])
    displacement, ref_names, n_swapped = assign_reference(group_atoms, in_xyz @ rot.T + shift)

    binder: list[BinderAtom] = []
    distances = np.empty((len(group_atoms), 0))
    if binder_chain is not None:
        binder = pred.binder_atoms(binder_chain)
        binder_xyz = np.array([b.xyz for b in binder])
        distances = round_d(np.linalg.norm(in_xyz[:, None, :] - binder_xyz[None, :, :], axis=-1))

    metrics: dict[str, object] = {
        "fit_n_ca": len(fit_in),
        "fit_rmsd": round(fit_rmsd, DECIMALS),
        "input_b_min": round(pred.b_min, 2),
        "input_b_max": round(pred.b_max, 2),
        "groups_found": groups_found(groups, resolved),
        "binder_chain": binder_chain,
        "binder_n_res": len(pred.residues(binder_chain)) if binder_chain is not None else None,
    }
    start = 0
    for g in groups:
        atoms = resolved[g.name]
        stop = start + len(atoms)
        metrics[f"{g.name}_n_atoms"] = len(atoms)
        metrics[f"{g.name}_mean_b"] = round(float(np.mean([a.b for a in atoms])), DECIMALS)
        metrics[f"{g.name}_rmsd_fitframe"] = round(
            float(np.sqrt((displacement[start:stop] ** 2).mean())), DECIMALS
        )
        metrics[f"{g.name}_n_swapped"] = n_swapped[g.name]
        if g.name in contact_names:
            metrics.update(
                contact_columns(
                    g.name,
                    slice(start, stop),
                    distances,
                    group_atoms,
                    binder,
                    contact_cutoff,
                    polar_cutoff,
                )
            )
        start = stop

    audit: list[list[object]] = []
    for k, a in enumerate(group_atoms):
        nearest, nearest_dist = "", ""
        if binder:
            j = int(np.argmin(distances[k]))
            nearest = f"{binder[j].residue}:{binder[j].resname}:{binder[j].atom}"
            nearest_dist = float(distances[k, j])
        audit.append(
            [
                a.group,
                a.chain,
                a.resnum,
                a.resname,
                a.atom,
                ref_names[k],
                round(a.b, 2),
                round(float(displacement[k]), DECIMALS),
                nearest,
                nearest_dist,
            ]
        )
    return metrics, audit


def write_tsv(path: Path, header: list[str], rows: list[list[object]]) -> None:
    with open(path, "w", newline="") as f:
        writer = csv.writer(f, delimiter="\t")
        writer.writerow(header)
        writer.writerows(rows)


def cell(value: object) -> str:
    return "" if value is None else str(value)


def main() -> None:
    ap = argparse.ArgumentParser(description="Per-design atom-group measurements.")
    ap.add_argument("--task-file", type=Path, required=True)
    ap.add_argument("--fit-chains", required=True)
    ap.add_argument("--groups", required=True, help=f"--group specs joined with {spec.LIST_SEP!r}")
    ap.add_argument("--contact-groups", required=True, help=f"comma-joined names or {spec.NONE!r}")
    ap.add_argument("--binder-chain", required=True, help=f"chain or {spec.NONE!r}")
    ap.add_argument("--contact-cutoff", type=float, required=True)
    ap.add_argument("--polar-cutoff", type=float, required=True)
    ap.add_argument("--min-fit-ca", type=int, required=True)
    ap.add_argument("--input-column", required=True)
    ap.add_argument("--ref-column", required=True)
    ap.add_argument("--out-dir", type=Path, required=True)
    args = ap.parse_args()

    fits = spec.parse_fit(args.fit_chains)
    groups = [spec.parse_group(t) for t in args.groups.split(spec.LIST_SEP)]
    contact_names = [] if args.contact_groups == spec.NONE else args.contact_groups.split(",")
    binder_chain = None if args.binder_chain == spec.NONE else args.binder_chain
    spec.check_flags(fits, groups, contact_names, binder_chain)
    columns = list(spec.columns([g.name for g in groups], contact_names))

    with open(args.task_file) as f:
        members = [line.rstrip("\n").split("\t") for line in f if line.strip()]

    for member in members:
        if len(member) != 3:
            raise ValueError(f"malformed task row {member!r}: expected 'name<TAB>input<TAB>reference'")
        name, pred_src, ref_src = member
        atoms_path = args.out_dir / f"{name}_atoms.tsv"
        try:
            for column, value in ((args.input_column, pred_src), (args.ref_column, ref_src)):
                if not value.strip():
                    raise ValueError(
                        f"could not resolve a structure path from column {column!r}, neither on "
                        f"the row nor on any ancestor"
                    )
            metrics, audit = measure(
                Path(pred_src),
                Path(ref_src),
                fits,
                groups,
                contact_names,
                binder_chain,
                args.contact_cutoff,
                args.polar_cutoff,
                args.min_fit_ca,
            )
            write_tsv(atoms_path, ATOM_COLUMNS, audit)
            row = [name, "OK", str(atoms_path)] + [cell(metrics.get(c)) for c in columns]
            print(f"{name}: fit_n_ca={metrics['fit_n_ca']} fit_rmsd={metrics['fit_rmsd']} OK")
        except Exception as e:  # noqa: BLE001 - errors are recorded as data
            print(f"{name}: ERROR {e}", file=sys.stderr)
            atoms_path.unlink(missing_ok=True)
            row = [name, f"error: {e}", ""] + [""] * len(columns)
        write_tsv(args.out_dir / f"{name}.tsv", ["name", "status", "path", *columns], [row])


if __name__ == "__main__":
    main()
