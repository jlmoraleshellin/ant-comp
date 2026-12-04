"""Flag grammar and column names of atomprobe (stdlib only).

The manifest builder, the worker and the collector all read this module, so the grammar, every
refusal and the column list cannot drift apart.

  --fit-chains 'A:1-180,B'            CA superposition: chain A residues 1-180, all of chain B
  --group 'asp6co:C:6:OD1,OD2'        NAME:CHAIN:RESIDUES:ATOMS, residues '6' or '4-8'
  --group 'mid:C:4-8:backbone'        'backbone' is N,CA,C,O
"""

import re
from dataclasses import dataclass

NONE = "-"
LIST_SEP = "|"
BACKBONE = ("N", "CA", "C", "O")
RESERVED_NAMES = frozenset({"fit", "groups", "binder"})

_NAME = re.compile(r"[a-z][a-z0-9]*")
_CHAIN = re.compile(r"[A-Za-z0-9]")
_RESIDUES = re.compile(r"(\d+)(?:-(\d+))?")
_ATOM = re.compile(r"[A-Z0-9']+")


@dataclass(frozen=True)
class Group:
    name: str
    chain: str
    first: int
    last: int
    atoms: tuple[str, ...]


@dataclass(frozen=True)
class Fit:
    chain: str
    first: int | None
    last: int | None


def _residue_range(flag: str, text: str) -> tuple[int, int]:
    m = _RESIDUES.fullmatch(text)
    if m is None:
        raise ValueError(
            f"{flag}: cannot parse residues {text!r}: expected '6' or '4-8' (residue numbers, "
            f"1 or more digits; no insertion codes, no negative numbers)."
        )
    first = int(m.group(1))
    last = int(m.group(2)) if m.group(2) is not None else first
    if last < first:
        raise ValueError(f"{flag}: residue range {text!r} ends before it starts.")
    return first, last


def parse_group(text: str) -> Group:
    parts = [p.strip() for p in text.strip().split(":")]
    if len(parts) != 4:
        raise ValueError(
            f"--group {text!r}: expected NAME:CHAIN:RESIDUES:ATOMS with exactly three colons, "
            f"e.g. 'asp6co:C:6:OD1,OD2'."
        )
    name, chain, residues, atoms = parts
    if not _NAME.fullmatch(name):
        raise ValueError(
            f"--group {text!r}: name {name!r} must be lowercase letters and digits, starting "
            f"with a letter (no underscore: it would make the column names ambiguous)."
        )
    if name in RESERVED_NAMES:
        raise ValueError(
            f"--group {text!r}: {name!r} is reserved (it would collide with a trust column); "
            f"reserved: {', '.join(sorted(RESERVED_NAMES))}."
        )
    if not _CHAIN.fullmatch(chain):
        raise ValueError(f"--group {text!r}: chain {chain!r} must be one letter or digit.")
    first, last = _residue_range(f"--group {text!r}", residues)
    if atoms.lower() == "backbone":
        atom_names = BACKBONE
    else:
        atom_names = tuple(a.strip().upper() for a in atoms.split(",") if a.strip())
        bad = [a for a in atom_names if not _ATOM.fullmatch(a)]
        if not atom_names or bad:
            raise ValueError(
                f"--group {text!r}: cannot parse atoms {atoms!r}: expected comma-separated "
                f"atom names ('CB,CG,OD1,OD2') or 'backbone'."
            )
        if len(set(atom_names)) != len(atom_names):
            raise ValueError(f"--group {text!r}: an atom is listed twice in {atoms!r}.")
    return Group(name, chain, first, last, atom_names)


def parse_fit(text: str) -> list[Fit]:
    fits: list[Fit] = []
    for token in text.split(","):
        token = token.strip()
        if not token:
            continue
        chain, colon, residues = token.partition(":")
        chain = chain.strip()
        if not _CHAIN.fullmatch(chain):
            raise ValueError(
                f"--fit-chains {text!r}: cannot parse {token!r}: expected 'A' (whole chain) or "
                f"'A:1-180' (residue range)."
            )
        if colon:
            first, last = _residue_range(f"--fit-chains {text!r}", residues.strip())
            fits.append(Fit(chain, first, last))
        else:
            fits.append(Fit(chain, None, None))
    if not fits:
        raise ValueError("--fit-chains is empty: name the chains the superposition is fitted on.")
    chains = [f.chain for f in fits]
    if len(set(chains)) != len(chains):
        raise ValueError(f"--fit-chains {text!r} names a chain twice; write one range per chain.")
    return fits


def format_group(g: Group) -> str:
    numbers = f"{g.first}" if g.first == g.last else f"{g.first}-{g.last}"
    return f"{g.name}:{g.chain}:{numbers}:{','.join(g.atoms)}"


def format_fits(fits: list[Fit]) -> str:
    return ",".join(
        f.chain if f.first is None else f"{f.chain}:{f.first}-{f.last}" for f in fits
    )


def check_flags(
    fits: list[Fit],
    groups: list[Group],
    contact_names: list[str],
    binder_chain: str | None,
) -> None:
    if not groups:
        raise ValueError("at least one --group is required.")
    names = [g.name for g in groups]
    if len(set(names)) != len(names):
        dup = sorted({n for n in names if names.count(n) > 1})
        raise ValueError(f"--group names must be unique; repeated: {', '.join(dup)}.")
    if len(set(contact_names)) != len(contact_names):
        raise ValueError(f"--contact-group lists a name twice: {contact_names}.")
    unknown = [n for n in contact_names if n not in names]
    if unknown:
        raise ValueError(
            f"--contact-group {', '.join(unknown)} is not a --group name (defined: "
            f"{', '.join(names)})."
        )
    if contact_names and binder_chain is None:
        raise ValueError("--contact-group needs --binder-chain.")
    if binder_chain is not None and not contact_names:
        raise ValueError("--binder-chain given without any --contact-group.")
    if binder_chain is not None:
        if not _CHAIN.fullmatch(binder_chain):
            raise ValueError(f"--binder-chain {binder_chain!r} must be one letter or digit.")
        used = {f.chain for f in fits} | {g.chain for g in groups}
        if binder_chain in used:
            raise ValueError(
                f"--binder-chain {binder_chain} is also a fit or group chain "
                f"(fit {sorted({f.chain for f in fits})}, group {sorted({g.chain for g in groups})}); "
                f"the binder must be a different chain from everything it is measured against."
            )


def columns(group_names: list[str], contact_names: list[str]) -> dict[str, type]:
    """Bare collected column names, in table order; the driver prefixes ``atomprobe_<label>_``."""
    cols: dict[str, type] = {
        "fit_n_ca": int,
        "fit_rmsd": float,
        "input_b_min": float,
        "input_b_max": float,
        "groups_found": str,
        "binder_chain": str,
        "binder_n_res": int,
    }
    for name in group_names:
        cols[f"{name}_n_atoms"] = int
        cols[f"{name}_mean_b"] = float
        cols[f"{name}_rmsd_fitframe"] = float
        cols[f"{name}_n_swapped"] = int
    for name in contact_names:
        cols[f"{name}_min_dist"] = float
        cols[f"{name}_closest"] = str
        cols[f"{name}_n_within"] = int
        cols[f"{name}_n_polar"] = int
        cols[f"{name}_n_basic"] = int
    return cols
