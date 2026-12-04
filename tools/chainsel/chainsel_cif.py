"""mmCIF output for chainsel: label ids, entities, _chem_comp types, read-back check.

gemmi's setup_entities() alone leaves label_seq_id unset, names polymer asyms
'<chain>xp', writes no _entity_poly_seq and types every _chem_comp '.'. Two regimes,
reported in the ``cif_ids`` column:

  kept          no output chain was renamed, merged or cut and the source mmCIF's ids
                are consistent: its label ids, entities and _entity_poly_seq are kept.
  regenerated   anything else: label_asym_id = the output chain letter, label_seq_id
                1..N over the chain's polymer residues, fresh entity ids.

Imported by chainsel_worker only for --out-format cif.
"""

import itertools
import string
from collections.abc import Callable
from pathlib import Path

import gemmi
from chainsel_read import PROTONATION_NAMES

POLYMER = gemmi.EntityType.Polymer
cif_str = gemmi.cif.as_string

# _entity_poly.type -> _chem_comp.type for a member residue the name guess misses
POLYMER_MEMBER_TYPES = {
    "polypeptide(L)": "L-peptide linking",
    "polypeptide(D)": "D-peptide linking",
    "polyribonucleotide": "RNA linking",
    "polydeoxyribonucleotide": "DNA linking",
}


def _label_names():
    """A, B, ..., Z, AA, AB, ... (label_asym_id style)."""
    for n in itertools.count(1):
        for tup in itertools.product(string.ascii_uppercase, repeat=n):
            yield "".join(tup)


def _source_ids_intact(
    chain: gemmi.Chain,
    src_seq: dict[str, list[str]],
    is_member: Callable[[gemmi.Residue], bool],
) -> bool:
    """True when the chain's residues still carry the source's ids and they agree with
    the source entity sequence (a polymer residue's label_seq_id names its residue)."""
    for res in chain:
        if not res.subchain or not res.entity_id:
            return False
        if is_member(res):
            seq = src_seq.get(res.entity_id)
            if (
                res.label_seq is None
                or not seq
                or not 1 <= res.label_seq <= len(seq)
                or seq[res.label_seq - 1] != res.name
            ):
                return False
    return True


def finish_entities(
    st: gemmi.Structure,
    src: gemmi.Structure,
    rewritten: set[str],
    is_member: Callable[[gemmi.Residue], bool],
) -> str:
    """Set up entities and label ids; return 'kept' or 'regenerated'.

    ``rewritten`` names the output chains that were renamed, merged or cut.
    """
    model = st[0]
    if not any(chain.name in rewritten for chain in model):
        src_seq = {e.name: list(e.full_sequence) for e in src.entities}
        if all(_source_ids_intact(chain, src_seq, is_member) for chain in model):
            st.setup_entities()
            for ent in st.entities:
                if ent.entity_type == POLYMER and not ent.full_sequence:
                    if not src_seq.get(ent.name):
                        raise ValueError(
                            f"mmCIF output: entity {ent.name} has no source "
                            f"_entity_poly_seq to copy (gemmi {gemmi.__version__})"
                        )
                    ent.full_sequence = src_seq[ent.name]
            return "kept"
    member = [[is_member(res) for res in chain] for chain in model]
    for chain in model:
        for res in chain:
            res.subchain = ""
            res.entity_id = ""
            res.label_seq = None
            if res.name in PROTONATION_NAMES:  # gemmi guesses from record type and position
                res.entity_type = POLYMER
    st.setup_entities()
    _regenerate_cif_ids(st, member)
    return "regenerated"


def _regenerate_cif_ids(st: gemmi.Structure, member: list[list[bool]]) -> None:
    """Fresh ids after setup_entities(): the output chain letter as polymer
    label_asym_id (next free letter if taken), further letters for ligands and
    waters, label_seq_id 1..N over each chain's polymer residues ('.' otherwise),
    entity ids 1.., one entity per chain, _entity_poly_seq from the residue names.
    ``member`` flags what the worker ordered as polymer; raises if gemmi typed a
    residue differently."""
    model = st[0]
    for chain, flags in zip(model, member):
        for res, is_member in zip(chain, flags):
            if (res.entity_type == POLYMER) != is_member:
                where = f"chain {chain.name} residue {res.name} {res.seqid.num}"
                if is_member:
                    raise ValueError(
                        f"{where}: a tabulated amino acid or nucleotide (or a numbered "
                        f"polymer member) that the source files in a "
                        f"{str(res.entity_type).split('.')[-1]} entity, e.g. a free "
                        f"GLY additive. It cannot be written as a CIF (a PDB writes it "
                        f"as part of the chain)"
                    )
                raise ValueError(
                    f"{where}: ordered as a ligand but gemmi {gemmi.__version__} "
                    f"types it as polymer; refusing to write inconsistent mmCIF ids"
                )
    used: set[str] = set()
    names = _label_names()

    def fresh(prefer: str | None = None) -> str:
        if prefer and prefer not in used:
            used.add(prefer)
            return prefer
        for n in names:
            if n not in used:
                used.add(n)
                return n
        raise AssertionError("unreachable")

    rename: dict[str, str] = {}
    for chain in model:  # polymer first, so each takes its own chain letter
        for res in chain:
            if res.entity_type == POLYMER and res.subchain not in rename:
                rename[res.subchain] = fresh(chain.name)
    for chain in model:  # then ligands and waters take the remaining letters
        for res in chain:
            if res.subchain not in rename:
                rename[res.subchain] = fresh()
    ent_id = {ent.name: str(i + 1) for i, ent in enumerate(st.entities)}
    sub_ent = {sub: ent_id[ent.name] for ent in st.entities for sub in ent.subchains}
    poly_names: dict[str, list[str]] = {}
    seq_source: dict[str, str] = {}  # entity -> the subchain its sequence comes from
    for chain in model:
        n = 0
        for res in chain:
            old = res.subchain
            res.subchain = rename[old]
            res.entity_id = sub_ent[old]
            if res.entity_type == POLYMER:
                n += 1
                res.label_seq = n
                if seq_source.setdefault(res.entity_id, res.subchain) == res.subchain:
                    poly_names.setdefault(res.entity_id, []).append(res.name)
    for ent in st.entities:
        new = ent_id[ent.name]
        if ent.entity_type == POLYMER:
            if new not in poly_names:
                raise ValueError(f"polymer entity {ent.name} has no residues")
            ent.full_sequence = poly_names[new]
        ent.subchains = [rename[sub] for sub in ent.subchains]
        ent.name = new


def _chem_comp_type(name: str) -> str:
    """Guess _chem_comp.type from a residue name; 'non-polymer' for anything not a
    tabulated amino or nucleic acid or a protonation name (set_chem_comp_types upgrades polymer members)."""
    if name in PROTONATION_NAMES:
        return "L-peptide linking"
    info = gemmi.find_tabulated_residue(name)
    if info is not None:
        if info.is_amino_acid():
            if name == "GLY":
                return "peptide linking"
            if info.kind == gemmi.ResidueKind.AAD:
                return "D-peptide linking"
            return "L-peptide linking"
        if info.kind == gemmi.ResidueKind.RNA:
            return "RNA linking"
        if info.kind == gemmi.ResidueKind.DNA:
            return "DNA linking"
    return "non-polymer"


def _source_block(src: Path) -> gemmi.cif.Block:
    """The source mmCIF's first data block that holds atoms."""
    try:
        doc = gemmi.cif.read(str(src))
        for block in doc:
            if len(block.find_loop("_atom_site.id")) > 0:
                return block
    except (RuntimeError, ValueError) as e:
        raise ValueError(f"cannot read {src.name}: {e}") from None
    raise ValueError(f"{src.name} has no data block with an _atom_site loop")


def source_chem_types(src: Path, src_is_cif: bool) -> dict[str, str]:
    """_chem_comp.id -> type as the source mmCIF states it ({} for a PDB or a source
    without a usable table: every type is then guessed)."""
    if not src_is_cif:
        return {}
    try:
        table = _source_block(src).find("_chem_comp.", ["id", "type"])
        pairs = [(cif_str(r[0]), cif_str(r[1])) for r in table]
    except ValueError:
        return {}
    return {name: kind for name, kind in pairs if kind not in ("", ".", "?")}


def set_chem_comp_types(block: gemmi.cif.Block, source_types: dict[str, str]) -> None:
    """Replace gemmi's '.' _chem_comp.type with the source's own type, else the name
    guess; a 'non-polymer' guess for a residue inside an _entity_poly_seq takes its
    entity's polymer type. Raises if there is no table (a viewer would then not read
    the chains as protein)."""
    table = block.find("_chem_comp.", ["id", "type"])
    if len(table) == 0:
        raise ValueError(f"gemmi {gemmi.__version__} wrote no _chem_comp table")
    poly_type = {
        r[0]: cif_str(r[1]) for r in block.find("_entity_poly.", ["entity_id", "type"])
    }
    member_type: dict[str, str] = {}
    for ent, mon in block.find("_entity_poly_seq.", ["entity_id", "mon_id"]):
        if poly_type.get(ent) in POLYMER_MEMBER_TYPES:
            member_type.setdefault(cif_str(mon), POLYMER_MEMBER_TYPES[poly_type[ent]])
    for i in range(len(table)):
        name = cif_str(table[i][0])
        kind = source_types.get(name) or _chem_comp_type(name)
        if kind.lower() == "non-polymer":  # a source may spell its types in upper case
            kind = member_type.get(name, kind)
        table.column(1)[i] = gemmi.cif.quote(kind)


def _source_polymer_rows(src: Path) -> dict[tuple[str, str], set[tuple[str, str]]]:
    """(auth chain, label_seq_id) -> {(label_asym_id, label_comp_id)} over the source
    mmCIF's polymer atom rows (sets: microheterogeneity, several asyms per auth chain)."""
    block = _source_block(src)
    cols = ["label_seq_id", "label_asym_id", "label_comp_id"]
    table = block.find("_atom_site.", ["auth_asym_id"] + cols)
    if len(table) == 0:
        table = block.find("_atom_site.", ["label_asym_id"] + cols)
    rows: dict[tuple[str, str], set[tuple[str, str]]] = {}
    for row in table:
        chain, label_seq, asym, comp = map(cif_str, row)
        if label_seq not in (".", "?"):
            rows.setdefault((chain, label_seq), set()).add((asym, comp))
    return rows


def verify_cif_output(
    path: Path,
    st: gemmi.Structure,
    regime: str,
    src: Path,
    out_ids: list[str],
    n_res: int,
    n_atoms: int,
) -> str:
    """Re-read the written CIF and raise if it contradicts itself or what chainsel
    reported: _chem_comp types present, _entity / _struct_asym / _atom_site agreeing,
    label_seq_id fitting _entity_poly_seq with matching residue names, row and
    residue counts equal to n_atoms and n_res; 'regenerated' also needs every polymer
    auth_asym_id equal to its label_asym_id, 'kept' every polymer label_asym_id and
    comp among the source rows. Returns the cif_label_chains value ('H=A,L=B')."""
    block = gemmi.cif.read(str(path)).sole_block()
    comp_type = {
        cif_str(r[0]): cif_str(r[1]) for r in block.find("_chem_comp.", ["id", "type"])
    }
    if not comp_type or any(t in ("", ".", "?") for t in comp_type.values()):
        raise ValueError("written CIF has no _chem_comp.type values (or a '.')")
    # cif_str: gemmi quotes some ids (e.g. 'A_2'); compare the unquoted values
    ent_type = {cif_str(r[0]): cif_str(r[1]) for r in block.find("_entity.", ["id", "type"])}
    struct_asym = {
        cif_str(r[0]): cif_str(r[1]) for r in block.find("_struct_asym.", ["id", "entity_id"])
    }
    members: dict[str, list[str]] = {}
    for ent, mon in block.find("_entity_poly_seq.", ["entity_id", "mon_id"]):
        members.setdefault(cif_str(ent), []).append(cif_str(mon))
    for ent in st.entities:
        rows = len(members.get(ent.name, []))
        if ent.entity_type == POLYMER and rows != len(ent.full_sequence):
            raise ValueError(
                f"entity {ent.name}: _entity_poly_seq has {rows} rows, expected "
                f"{len(ent.full_sequence)}"
            )
    for mon in sorted({m for names in members.values() for m in names} & PROTONATION_NAMES):
        if not comp_type.get(mon, "").lower().endswith("linking"):
            raise ValueError(f"{mon} is in an _entity_poly_seq but typed {comp_type.get(mon)!r}")
    for ent, kind in ent_type.items():
        if kind == "polymer" and not any(
            comp_type.get(mon, "").lower().endswith("linking")
            for mon in members.get(ent, [])
        ):
            raise ValueError(f"polymer entity {ent} has no residue typed '*linking'")
    cols = ["label_asym_id", "label_entity_id", "label_seq_id", "label_comp_id"]
    cols += ["auth_asym_id", "auth_seq_id", "pdbx_PDB_ins_code"]
    table = block.find("_atom_site.", cols)
    if len(table) == 0:
        raise ValueError("written CIF has no _atom_site rows (or lacks a column)")
    if len(table) != n_atoms:
        raise ValueError(f"_atom_site has {len(table)} rows, wrote {n_atoms} atoms")
    source = _source_polymer_rows(src) if regime == "kept" else {}
    # label_asym_id -> {(auth_seq_id, insertion code): {label_seq_id, ...}}
    seqs: dict[str, dict[tuple, set]] = {}
    entity_of: dict[str, str] = {}
    label_of: dict[str, list[str]] = {}  # auth chain -> its polymer label_asym_ids
    residues = set()
    for row in table:
        asym, ent, label_seq, comp, auth, auth_seq, icode = map(cif_str, row)
        if ent not in ent_type:
            raise ValueError(f"label_asym_id {asym}: entity {ent} is not in _entity")
        if struct_asym.get(asym) != ent or entity_of.setdefault(asym, ent) != ent:
            raise ValueError(f"asym {asym}, entity {ent}: not what _struct_asym says")
        residues.add((auth, auth_seq, icode, comp))
        if ent_type[ent] != "polymer":
            continue
        seqs.setdefault(asym, {}).setdefault((auth_seq, icode), set()).add(label_seq)
        if asym not in label_of.setdefault(auth, []):
            label_of[auth].append(asym)
        if regime == "regenerated" and auth != asym:
            raise ValueError(f"polymer auth_asym_id {auth} but label_asym_id {asym}")
        if regime == "kept" and (asym, comp) not in source.get((auth, label_seq), ()):
            raise ValueError(
                f"polymer chain {auth} label_seq_id {label_seq}: {asym}/{comp} is not "
                f"among the source's {sorted(source.get((auth, label_seq), ()))}"
            )
        # the residue at label_seq_id must be the one _entity_poly_seq names there
        names = members.get(ent, [])
        at = int(label_seq) - 1 if label_seq.isdigit() else None
        if at is not None and names[at : at + 1] != [cif_str(comp)]:
            raise ValueError(
                f"polymer asym {asym} label_seq_id {label_seq}: residue {comp} is not "
                f"_entity_poly_seq's {names[at : at + 1]}"
            )
    unused = sorted(set(struct_asym) - set(entity_of))
    if unused:
        raise ValueError(f"_struct_asym lists asym ids with no atoms: {unused}")
    if len(residues) != n_res:
        raise ValueError(f"_atom_site holds {len(residues)} residues, wrote {n_res}")
    polymer_chains = {
        chain.name for chain in st[0] if any(r.entity_type == POLYMER for r in chain)
    }
    if regime == "regenerated" and set(label_of) != polymer_chains:
        raise ValueError(
            f"polymer chains in the file {sorted(label_of)}, written "
            f"{sorted(polymer_chains)}"
        )
    for asym, rows in seqs.items():
        ent = entity_of[asym]
        if any(len(v) != 1 or not next(iter(v)).isdigit() for v in rows.values()):
            raise ValueError(f"polymer asym {asym}: label_seq_id is not an integer")
        nums = [int(next(iter(v))) for v in rows.values()]
        total = len(members.get(ent, []))
        overflow = max(nums) > total or (regime == "regenerated" and len(nums) != total)
        if len(set(nums)) != len(nums) or overflow:
            raise ValueError(
                f"polymer label_asym_id {asym}: label_seq_id does not fit the "
                f"_entity_poly_seq of entity {ent} ({total} rows)"
            )
    return ",".join(
        f"{chain}={'+'.join(label_of.get(chain, ['.']))}" for chain in out_ids
    )


def write_cif(
    st: gemmi.Structure,
    out: Path,
    src: Path,
    src_is_cif: bool,
    regime: str,
    out_ids: list[str],
    n_res: int,
    n_atoms: int,
) -> str:
    """Write the CIF, verify it by reading it back, return cif_label_chains."""
    doc = st.make_mmcif_document()
    set_chem_comp_types(doc.sole_block(), source_chem_types(src, src_is_cif))
    doc.write_file(str(out))
    return verify_cif_output(out, st, regime, src, out_ids, n_res, n_atoms)
