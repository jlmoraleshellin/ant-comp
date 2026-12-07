"""Structure loading for chainsel: which residues count, and the two readers.

``load_structure`` is the ordinary reader (plus a guard against repeated numbering);
``load_structure_positional`` is the split-mode reader.
"""

import gzip
from collections import Counter
from pathlib import Path

import gemmi


# Protonation-state names gemmi does not tabulate; they are amino acids.
PROTONATION_NAMES = frozenset({"HIP", "HID", "HIE", "ASH", "GLH", "CYX", "CYM", "LYN"})


def is_polymer_residue(res: gemmi.Residue) -> bool:
    """The --keep-het test: a tabulated amino or nucleic acid, or a protonation name."""
    if res.name in PROTONATION_NAMES:
        return True
    info = gemmi.find_tabulated_residue(res.name)
    return bool(info and (info.is_amino_acid() or info.is_nucleic_acid()))


def stripped_backbone(model: gemmi.Model, chain_ids: list[str]) -> Counter:
    """Names of residues the default strip drops although they carry N, CA and C."""
    counts: Counter = Counter()
    for chain in model:
        if chain.name in chain_ids:
            for res in chain:
                if not is_polymer_residue(res) and {"N", "CA", "C"} <= {a.name for a in res}:
                    counts[res.name] += 1
    return counts


def is_polymer_member(res: gemmi.Residue) -> bool:
    """A polymer residue, or a non-tabulated one an mmCIF numbered with label_seq_id."""
    return is_polymer_residue(res) or res.label_seq is not None


def chain_residues(
    model: gemmi.Model, chain_id: str, strip_het: bool
) -> list[gemmi.Residue]:
    """Residues of every chain object named chain_id, in file order."""
    return [
        res
        for chain in model
        if chain.name == chain_id
        for res in chain
        if not strip_het or is_polymer_residue(res)
    ]


def is_cif(path: Path) -> bool:
    name = path.name.lower().removesuffix(".gz")
    return name.endswith((".cif", ".mmcif"))


def _read_text(path: Path) -> str:
    if path.name.lower().endswith(".gz"):
        with gzip.open(path, "rt") as f:
            return f.read()
    return path.read_text()


def load_structure(
    path: Path, guard_chains: list[str], strip_het: bool
) -> gemmi.Structure:
    """Read a structure; refuse a kept chain whose numbering repeats inside it."""
    if not path.exists():
        raise FileNotFoundError(f"structure missing: {path}")
    st = gemmi.read_structure(str(path))
    if len(st) > 0:
        check_numbering_not_repeated(st[0], guard_chains, strip_het, path)
    st.remove_alternative_conformations()
    st.remove_hydrogens()
    if len(st) == 0:
        raise ValueError(f"no model in {path}")
    return st


def check_numbering_not_repeated(
    model: gemmi.Model, chain_ids: list[str], strip_het: bool, path: Path
) -> None:
    """Raise when a kept chain repeats its residue numbering.

    gemmi merges residues that share (number, insertion code, name) and
    remove_alternative_conformations() then deletes later residues sharing a number,
    so such a chain would be written short with status OK. Two signatures, checked on
    the residues that would be written, before alternative conformations are dropped:
    (a) a polymer residue holding the same (atom name, altloc) twice; (b) a number
    shared by residues where two have a blank-altloc atom or two use the same altloc
    letter. Microheterogeneity is exempt. Not caught: a stripped residue (water)
    numbered like, and placed before, a polymer residue.
    """
    for chain_id in chain_ids:
        by_seqid: dict[tuple[int, str], list[gemmi.Residue]] = {}
        for res in chain_residues(model, chain_id, strip_het):
            if is_polymer_residue(res):
                atoms = [(a.name, a.altloc) for a in res if not a.is_hydrogen()]
                if len(set(atoms)) != len(atoms):
                    raise ValueError(
                        f"numbering repeats inside chain {chain_id} of {path.name}: "
                        f"residue {res.name} {res.seqid.num}{res.seqid.icode.strip()} "
                        f"holds the same atom twice (two residues merged on read); "
                        f"this mode would write a wrong chain -- use --split"
                    )
            by_seqid.setdefault((res.seqid.num, res.seqid.icode), []).append(res)  # type: ignore[arg-type]
        for (num, icode), group in by_seqid.items():
            if len(group) < 2:
                continue
            with_blank = sum(1 for r in group if any(not a.has_altloc() for a in r))
            letters = [
                c for r in group for c in {a.altloc for a in r if a.has_altloc()}
            ]
            if with_blank >= 2 or len(set(letters)) != len(letters):
                names = "/".join(res.name for res in group)
                raise ValueError(
                    f"numbering repeats inside chain {chain_id} of {path.name}: "
                    f"{len(group)} residues ({names}) are numbered "
                    f"{num}{icode.strip()}; the reader would drop all but one -- "
                    f"use --split"
                )


# Split mode cannot use gemmi's reader as is: it merges and deletes residues whose
# numbers repeat inside a chain, which is exactly the input split mode exists for.
# So every residue's number is first rewritten in the source text to its position in
# its chain, and the reader's answer is checked against the residues delimited here.


def _positional_pdb(text: str) -> tuple[str, dict[str, int]]:
    """Rewrite each residue number (cols 23-27) of the first model to its 1-based
    position in its chain; return the text and the residue count per chain.

    A residue starts at a change of (chain, name, number, insertion code) or at an
    (atom name, altloc) already seen in the current residue. ANISOU records follow
    the atom before them.
    """
    out: list[str] = []
    counts: dict[str, int] = {}
    prev_key: tuple[str, str, str] | None = None
    seen: set[tuple[str, str]] = set()
    current: dict[str, int] = {}
    done = False
    for line in text.splitlines(keepends=True):
        record = line[:6]
        if not done and record in ("ATOM  ", "HETATM", "ANISOU"):
            if len(line.rstrip("\r\n")) < 27:
                raise ValueError(
                    f"truncated {record.strip()} record: {line.rstrip()!r}"
                )
            chain = line[20:22].strip()
            if record == "ANISOU":
                if chain not in current:
                    raise ValueError(f"ANISOU before any atom of chain {chain!r}")
                num = current[chain]
            else:
                key = (chain, line[17:21], line[22:27])
                atom = (line[12:16], line[16])
                if key != prev_key or atom in seen:
                    counts[chain] = counts.get(chain, 0) + 1
                    seen = set()
                prev_key = key
                seen.add(atom)
                num = current[chain] = counts[chain]
            if num > 9999:
                raise ValueError(
                    f"chain {chain} has more than 9999 residues; PDB columns cannot "
                    f"hold its positions -- use an mmCIF source"
                )
            line = f"{line[:22]}{num:4d} {line[27:]}"
        elif record == "ENDMDL" and counts:
            done = True
        out.append(line)
    return "".join(out), counts


def _positional_cif(doc: gemmi.cif.Document) -> dict[str, int]:
    """_positional_pdb for an mmCIF _atom_site loop, in place: auth_seq_id
    (label_seq_id if there is no auth column) becomes the position in the auth chain
    and insertion codes are cleared (gemmi groups residues on auth_seq_id)."""
    block = doc.sole_block()

    def col(*tags: str):
        for tag in tags:
            values = block.find_values(f"_atom_site.{tag}")
            if len(values):
                return values
        return None

    seq = col("auth_seq_id", "label_seq_id")
    chain_col = col("auth_asym_id", "label_asym_id")
    comp = col("auth_comp_id", "label_comp_id")
    atom_col = col("auth_atom_id", "label_atom_id")
    if seq is None or chain_col is None or comp is None or atom_col is None:
        raise ValueError("mmCIF has no usable _atom_site loop")
    icode = col("pdbx_PDB_ins_code")
    alt = col("label_alt_id")
    model = col("pdbx_PDB_model_num")
    label_asym = col("label_asym_id")

    counts: dict[str, int] = {}
    prev_key: tuple[str, ...] | None = None
    seen: set[tuple[str, str]] = set()
    first_model = model[0] if model is not None else None
    for i in range(len(seq)):
        if model is not None and model[i] != first_model:
            continue
        chain = gemmi.cif.as_string(chain_col[i])
        key = (
            chain,
            comp[i],
            seq[i],
            icode[i] if icode is not None else "",
            label_asym[i] if label_asym is not None else "",
        )
        atom = (atom_col[i], alt[i] if alt is not None else "")
        if key != prev_key or atom in seen:
            counts[chain] = counts.get(chain, 0) + 1
            seen = set()
        prev_key = key
        seen.add(atom)
        seq[i] = str(counts[chain])
        if icode is not None:
            icode[i] = "?"
    return counts


def load_structure_positional(path: Path) -> gemmi.Structure:
    """Load for split mode: every residue's number is its position in its chain, and
    gemmi must hand back exactly positions 1..N per chain, else the cut is refused."""
    if not path.exists():
        raise FileNotFoundError(f"structure missing: {path}")
    if is_cif(path):
        doc = gemmi.cif.read(str(path))
        counts = _positional_cif(doc)
        st = gemmi.make_structure_from_block(doc.sole_block())
    else:
        text, counts = _positional_pdb(_read_text(path))
        st = gemmi.read_pdb_string(text)
    st.merge_chain_parts()
    if len(st) == 0:
        raise ValueError(f"no model in {path}")

    def numbers(model: gemmi.Model) -> dict[str, list[int]]:
        by_chain: dict[str, list[int]] = {}
        for chain in model:
            by_chain.setdefault(chain.name, []).extend(r.seqid.num for r in chain)  # type: ignore[arg-type]
        return by_chain

    for chain_id, nums in numbers(st[0]).items():
        if nums != list(range(1, counts.get(chain_id, 0) + 1)):
            raise ValueError(
                f"chain {chain_id} of {path.name}: the reader returned {len(nums)} "
                f"residues for {counts.get(chain_id, 0)} delimited, or out of order "
                f"-- refusing to cut by position"
            )
    st.remove_alternative_conformations()
    st.remove_hydrogens()
    # Neither call removes a residue (a hydrogen-only residue stays, with no atoms;
    # extract_split refuses it); check that none merged or moved.
    for chain_id, nums in numbers(st[0]).items():
        if any(b <= a for a, b in zip(nums, nums[1:])):
            raise ValueError(
                f"chain {chain_id} of {path.name}: residue order changed while "
                f"dropping alternative conformations/hydrogens"
            )
    return st
