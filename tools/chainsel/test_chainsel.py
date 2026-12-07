"""Tests for chainsel on tiny synthetic structures (no network, no Modal).

Run:  uv run pytest tools/chainsel/test_chainsel.py -q
"""

import os
import re
import shutil
import subprocess
import sys
from pathlib import Path
from types import SimpleNamespace

import gemmi
import pandas as pd
import pytest

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))  # the worker imports its siblings as plain modules

import chainsel_cif  # noqa: E402
import chainsel_read  # noqa: E402
import chainsel_spec as spec  # noqa: E402
import chainsel_worker  # noqa: E402
from prosapia.core import CollectCtx, ManifestCtx, by_design  # noqa: E402
from prosapia.core.executors import PRELUDE_PATH  # noqa: E402
from prosapia.core.tool_registry import discover  # noqa: E402

THREE = {"A": "ALA", "G": "GLY", "K": "LYS", "L": "LEU", "S": "SER", "V": "VAL"}


# --- synthetic structures ------------------------------------------------------


def pdb_text(chains: dict[str, list], extra: list[str] = ()) -> str:  # type: ignore[assignment]
    """chains: id -> [(one-letter or 3-letter name, number[, bfactor])]. Residues are
    written in the order given (so numbers may repeat); each gets N, CA, C, O."""
    lines, serial = [], 0
    for chain_id, residues in chains.items():
        for item in residues:
            name, num, b = (*item, 0.0)[:3] if len(item) == 2 else item
            name = THREE.get(name, name)  # type: ignore[arg-type]
            for i, atom in enumerate(("N", "CA", "C", "O")):
                serial += 1
                lines.append(
                    f"ATOM  {serial:5d} {atom:<4s} {name:>3s} {chain_id}{num:4d}    "
                    f"{10.0 * serial:8.3f}{0.1 * num:8.3f}{float(i):8.3f}  1.00{b:6.2f}"
                    f"           {atom[0]}"
                )
        lines.append("TER")
    return "\n".join(lines + list(extra) + ["END"]) + "\n"


def het_lines(chain_id: str, serial: int = 900) -> list[str]:
    fmt = "HETATM{:5d} {:<4s} {:>3s} {}{:4d}    {:8.3f}{:8.3f}{:8.3f}  1.00  9.00           {}"
    return [
        fmt.format(serial, "C1", "LIG", chain_id, 101, 1, 1, 1, "C"),
        fmt.format(serial + 1, "O", "HOH", chain_id, 201, 2, 2, 2, "O"),
    ]


MULTI = pdb_text(
    {
        "A": [("A", 1), ("G", 2), ("K", 3)],
        "B": [("L", 1), ("S", 2)],
        "C": [("V", 1), ("A", 2)],
        "D": [("G", 1), ("G", 2), ("G", 3)],
    },
    het_lines("A"),
)
# Binder 1..3 then target 1..4 inside ONE chain, so numbers repeat; GLY 2 occurs twice.
# B-factor 0 on the binder, 1 on the target.
FUSED = pdb_text(
    {
        "A": [("A", 1, 0), ("G", 2, 0), ("K", 3, 0), ("A", 1, 1), ("G", 2, 1), ("A", 3, 1), ("G", 4, 1)],
    },
    het_lines("A"),
)


@pytest.fixture
def work(tmp_path):
    for name, text in {"multi.pdb": MULTI, "fused.pdb": FUSED}.items():
        (tmp_path / name).write_text(text)
    return tmp_path


PER_DESIGN_FLAGS = ("--chains", "--split", "--renumber-from")


def task_file(work: Path, *lines: tuple[str, ...]) -> Path:
    """A sub-manifest of name<TAB>src<TAB>chains<TAB>split<TAB>renumber-from lines."""
    path = work / "task_0.tsv"
    path.write_text("".join("\t".join(line) + "\n" for line in lines))
    return path


def run_worker(work: Path, src: str, *flags: str, fmt: str = "pdb"):
    """Run the worker in-process on a one-design batch; return (result row, output path)."""
    specs = dict.fromkeys(PER_DESIGN_FLAGS, "")
    task_flags, rest = [], list(flags)
    while rest:
        flag = rest.pop(0)
        if flag in specs:
            specs[flag] = rest.pop(0)
        else:
            task_flags.append(flag)
    task = task_file(work, ("d1", str(work / src), *(specs[f] for f in PER_DESIGN_FLAGS)))
    out, tsv = work / f"d1.{fmt}", work / "d1.tsv"
    argv = ["chainsel_worker.py", "--task-file", str(task), *task_flags,
            "--out-format", fmt, "--out-dir", str(work)]
    old = sys.argv
    sys.argv = argv
    try:
        chainsel_worker.main()
    finally:
        sys.argv = old
    df = pd.read_csv(tsv, sep="\t", dtype=str, keep_default_na=False)
    return df.iloc[0].to_dict(), out


def residues(path: Path) -> dict[str, list[tuple[str, int]]]:
    st = gemmi.read_structure(str(path))
    return {c.name: [(r.name, r.seqid.num) for r in c] for c in st[0]}  # type: ignore[misc]


# --- grammar -------------------------------------------------------------------


def test_chains_bare_rename_merge_mixed_and_order():
    assert spec.parse_chains("B,A") == [(["B"], "B"), (["A"], "A")]
    assert spec.parse_chains("A:X, B:Y") == [(["A"], "X"), (["B"], "Y")]
    assert spec.parse_chains("C+A:A,B") == [(["C", "A"], "A"), (["B"], "B")]  # order kept
    assert spec.parse_chains("A:B,B:A") == [(["A"], "B"), (["B"], "A")]  # a swap is fine


@pytest.mark.parametrize(
    "value, message",
    [
        ("A:B:C", "malformed"),
        (":A", "no source chain"),
        ("A:", "no output ID"),
        ("A+C", "no output ID"),
        ("A+A:A", "source chain twice"),
        ("A,A", "more than once"),
        ("A+C:A,B+C:B", "more than once"),
        ("A:X,B:X", "same output ID"),
        (",", "empty"),
    ],
)
def test_chains_guards(value, message):
    with pytest.raises(ValueError, match=message):
        spec.parse_chains(value)


def test_split_parse_and_canonical_form():
    splits = spec.parse_split(" A:1-60>D + 61-212>A , B:1-60>E+61-212>B ")
    assert splits == [("A", [(1, 60, "D"), (61, 212, "A")]), ("B", [(1, 60, "E"), (61, 212, "B")])]
    req = spec.parse_request("", "A:1-3>D+4-9>A", False, "", "pdb")
    assert req.split_spec == "A:1-3>D+4-9>A" and req.out_ids == ["D", "A"]


@pytest.mark.parametrize(
    "value, message",
    [
        ("", "empty"),
        ("A:1-3>D+5-9>A", "gap"),
        ("A:2-9>D", "gap"),  # does not start at position 1
        ("A:1-5>D+4-9>A", "overlaps"),
        ("A:1-3>D+4-9>D", "more than once"),
        ("A:1-3>D,A:4-9>A", "twice"),
        ("A:0-3>D", "1-based"),
        ("A:5-3>D", "before it starts"),
        ("A:x-3>D", "non-integer"),
        ("A:1-{n}>D", "non-integer"),
        ("A:1-3", "malformed"),
        ("A:1-3>", "no output chain ID"),
        ("A:13>D", "range"),
        ("1-3>D", "malformed"),
    ],
)
def test_split_guards(value, message):
    with pytest.raises(ValueError, match=message):
        spec.parse_split(value)


def test_renumber_from_rules():
    assert spec.parse_renumber_from("A:19-59, C:107", ["A", "C"]) == {"A": (19, 59), "C": (107, 0)}
    with pytest.raises(ValueError, match="EVERY kept source chain"):
        spec.parse_renumber_from("A:1", ["A", "C"])
    with pytest.raises(ValueError, match="does not keep"):
        spec.parse_renumber_from("A:1,Z:1", ["A"])
    with pytest.raises(ValueError, match="twice"):
        spec.parse_renumber_from("A:1,A:2", ["A"])
    with pytest.raises(ValueError, match="before it starts"):
        spec.parse_renumber_from("A:9-1", ["A"])
    with pytest.raises(ValueError, match="non-integer"):
        spec.parse_renumber_from("A:x", ["A"])
    with pytest.raises(ValueError, match="malformed"):
        spec.parse_renumber_from("A", ["A"])


@pytest.mark.parametrize(
    "chains, split, renumber, renumber_from, message",
    [
        ("", "", False, "", "needs a chain selection"),
        ("A", "A:1-3>D", False, "", "cannot be combined with --chains"),
        ("", "A:1-3>D", False, "A:1", "cannot be combined with --renumber-from"),
        ("A", "", True, "A:1", "--renumber and --renumber-from"),
    ],
)
def test_flag_guards(chains, split, renumber, renumber_from, message):
    with pytest.raises(ValueError, match=message):
        spec.parse_request(chains, split, renumber, renumber_from, "pdb")


def test_split_accepts_renumber_as_a_noop():
    assert spec.parse_request("", "A:1-3>D", True, "", "pdb").splits


def test_pdb_needs_one_character_ids_cif_does_not():
    with pytest.raises(ValueError, match="one-character"):
        spec.parse_request("A:AA", "", False, "", "pdb")
    with pytest.raises(ValueError, match="one-character"):
        spec.parse_request("", "A:1-3>XX", False, "", "pdb")
    assert spec.parse_request("A:AA", "", False, "", "cif").out_ids == ["AA"]


def test_canonical_specs_round_trip():
    req = spec.parse_request("A+C:A, B", "", False, "A:1-4, C:5, B:7", "pdb")
    assert (req.chains_spec, req.renumber_from_spec) == ("A+C:A,B:B", "A:1-4,C:5,B:7")
    again = spec.parse_request(req.chains_spec, "", False, req.renumber_from_spec, "pdb")
    assert (again.groups, again.starts) == (req.groups, req.starts)


# --- extract / merge / split ---------------------------------------------------


def test_keep_order_and_rename(work):
    row, out = run_worker(work, "multi.pdb", "--chains", "B,A")
    assert row["status"] == "OK" and row["chains"] == "B,A" and row["n_chains"] == "2"
    assert list(residues(out)) == ["B", "A"]  # written in the order given
    assert row["n_res"] == "5" and row["n_atoms"] == "20"
    assert "chain_n_res" not in row and "cif_label_chains" not in row  # split/cif columns absent

    row, out = run_worker(work, "multi.pdb", "--chains", "B:Q")
    assert residues(out) == {"Q": [("LEU", 1), ("SER", 2)]}


def test_default_strips_het_and_keep_het_keeps_it(work):
    row, _ = run_worker(work, "multi.pdb", "--chains", "A")
    assert row["n_res"] == "3"
    row, out = run_worker(work, "multi.pdb", "--chains", "A", "--keep-het")
    assert row["n_res"] == "5"
    assert {name for name, _ in residues(out)["A"]} >= {"LIG", "HOH"}


def test_merge_renumber_is_continuous_and_never_resorted(work):
    row, out = run_worker(work, "multi.pdb", "--chains", "C+A:A,B:B", "--renumber")
    assert row["n_chains"] == "2" and row["n_res"] == "7" and row["chains"] == "A,B"
    # C's residues first, then A's, numbered 1..5 across the seam
    assert residues(out)["A"] == [("VAL", 1), ("ALA", 2), ("ALA", 3), ("GLY", 4), ("LYS", 5)]


def test_merge_with_colliding_numbers_is_an_error_and_writes_no_file(work):
    row, out = run_worker(work, "multi.pdb", "--chains", "A+C:A")
    assert row["status"].startswith("error: merged chain A") and "duplicate residue numbers" in row["status"]
    assert row["path"] == "" and row["n_res"] == "" and not out.exists()


def test_renumber_from_numbers_each_source_chain_and_checks_length(work):
    row, out = run_worker(work, "multi.pdb", "--chains", "A+C:A", "--renumber-from", "A:10-12,C:20-21")
    assert row["status"] == "OK"
    assert [n for _, n in residues(out)["A"]] == [10, 11, 12, 20, 21]
    row, out = run_worker(work, "multi.pdb", "--chains", "A", "--renumber-from", "A:1-9")
    assert row["status"].startswith("error: chain A") and "--renumber-from says 1-9" in row["status"]
    assert not out.exists()
    row, _ = run_worker(work, "multi.pdb", "--chains", "A+C:A", "--renumber-from", "A:10")  # C missing
    assert "EVERY kept source chain" in row["status"]


def test_absent_chain_is_an_error_row_and_no_file(work):
    (work / "d1.pdb").write_text("stale")  # a leftover must not survive an error
    row, out = run_worker(work, "multi.pdb", "--chains", "A,Z")
    assert row["status"] == "error: chain Z not in multi.pdb (have: A,B,C,D)"
    assert (row["path"], row["n_chains"], row["n_res"], row["chains"], row["n_atoms"]) == ("",) * 5
    assert not out.exists()


def test_missing_source_is_an_error_row(work):
    row, out = run_worker(work, "nope.pdb", "--chains", "A")
    assert row["status"].startswith("error: structure missing") and not out.exists()


def test_split_cuts_by_position_when_numbers_repeat(work):
    row, out = run_worker(work, "fused.pdb", "--split", "A:1-3>D+4-7>A")
    assert row["status"] == "OK" and row["chains"] == "A,D"  # ascending ID order
    assert row["chain_n_res"] == "A=4,D=3" and row["chain_mean_b"] == "A=1.00,D=0.00"
    assert row["n_res"] == "7" and row["n_atoms"] == "28"
    assert residues(out) == {
        "A": [("ALA", 1), ("GLY", 2), ("ALA", 3), ("GLY", 4)],
        "D": [("ALA", 1), ("GLY", 2), ("LYS", 3)],
    }


def test_split_with_keep_het_counts_the_het_positions(work):
    row, _ = run_worker(work, "fused.pdb", "--split", "A:1-3>D+4-9>A", "--keep-het")
    assert row["chain_n_res"] == "A=6,D=3"


@pytest.mark.parametrize("segments", ["A:1-3>D+4-6>A", "A:1-3>D+4-8>A"])
def test_split_checksum_refuses_a_wrong_end(work, segments):
    row, out = run_worker(work, "fused.pdb", "--split", segments)
    assert row["status"].startswith("error: chain A of fused.pdb has 7 residues but --split")
    assert row["chain_n_res"] == "" and not out.exists()


def test_split_absent_source_chain(work):
    row, out = run_worker(work, "fused.pdb", "--split", "Q:1-3>D+4-7>A")
    assert row["status"] == "error: chain Q not in fused.pdb (have: A)" and not out.exists()


def test_chains_mode_refuses_a_chain_whose_numbers_repeat(work):
    row, out = run_worker(work, "fused.pdb", "--chains", "A")
    assert row["status"].startswith("error: numbering repeats inside chain A") and not out.exists()


def test_renumber_alone_numbers_each_output_chain_from_one(work):
    _, out = run_worker(work, "multi.pdb", "--chains", "A,B", "--renumber")
    assert [n for _, n in residues(out)["B"]] == [1, 2]


# --- mmCIF output --------------------------------------------------------------


def test_cif_output_is_regenerated_and_verified(work):
    row, out = run_worker(work, "multi.pdb", "--chains", "A,B", fmt="cif")
    assert row["status"] == "OK" and row["cif_label_chains"] == "A=A,B=B"
    st = gemmi.read_structure(str(out))
    n_atoms = sum(len(r) for c in st[0] for r in c)
    # read back independently of the worker's own call
    assert chainsel_cif.verify_cif_output(out, st, ["A", "B"], 5, n_atoms) == "A=A,B=B"
    with pytest.raises(ValueError, match="atom"):
        chainsel_cif.verify_cif_output(out, st, ["A", "B"], 5, n_atoms + 1)
    with pytest.raises(ValueError, match="residues"):
        chainsel_cif.verify_cif_output(out, st, ["A", "B"], 6, n_atoms)

    # ids are regenerated even when nothing is renamed: a re-extraction of that mmCIF
    # takes the output chain letter, never the source's own label ids.
    shutil.copy(out, work / "src.cif")
    row, _ = run_worker(work, "src.cif", "--chains", "A", fmt="cif")
    assert row["cif_label_chains"] == "A=A"
    row, _ = run_worker(work, "src.cif", "--chains", "A:Q", fmt="cif")
    assert row["cif_label_chains"] == "Q=Q"


def test_cif_split_and_merge(work):
    row, _ = run_worker(work, "fused.pdb", "--split", "A:1-3>D+4-7>A", fmt="cif")
    assert row["cif_label_chains"] == "A=A,D=D"
    row, _ = run_worker(work, "multi.pdb", "--chains", "A+C:A", "--renumber", fmt="cif")
    assert row["status"] == "OK" and row["cif_label_chains"] == "A=A"


def test_cif_error_row_has_na_cif_columns(work):
    row, out = run_worker(work, "multi.pdb", "--chains", "Z", fmt="cif")
    assert row["status"].startswith("error:") and row["cif_label_chains"] == "" and not out.exists()


# --- protonation-state residue names -------------------------------------------

PROTONATION = ["HIP", "HID", "HIE", "ASH", "GLH", "CYX", "CYM", "LYN"]
POSITIONS = {"middle": ("ALA", "X", "GLY"), "last": ("ALA", "GLY", "X")}


def as_hetatm(text: str, name: str) -> str:
    """The same file with the records of residue `name` written as HETATM."""
    return "".join(
        ("HETATM" + line[6:]) if line.startswith("ATOM") and line[17:20] == name else line
        for line in text.splitlines(keepends=True)
    )


def prot_pdb(name: str, het: bool, pos: str = "middle") -> str:
    seq = [name if r == "X" else r for r in POSITIONS[pos]]
    text = pdb_text({"A": [(r, i + 1) for i, r in enumerate(seq)]})
    return as_hetatm(text, name) if het else text


def cif_text_from_pdb(text: str) -> str:
    """A minimal mmCIF (no entity tables) from pdb_text(): label ids = auth ids, and
    HETATM kept as HETATM."""
    hdr = ("data_t\nloop_\n_atom_site.group_PDB\n_atom_site.id\n_atom_site.type_symbol\n"
           "_atom_site.label_atom_id\n_atom_site.label_alt_id\n_atom_site.label_comp_id\n"
           "_atom_site.label_asym_id\n_atom_site.label_entity_id\n_atom_site.label_seq_id\n"
           "_atom_site.pdbx_PDB_ins_code\n_atom_site.Cartn_x\n_atom_site.Cartn_y\n_atom_site.Cartn_z\n"
           "_atom_site.occupancy\n_atom_site.B_iso_or_equiv\n_atom_site.auth_seq_id\n"
           "_atom_site.auth_comp_id\n_atom_site.auth_asym_id\n_atom_site.auth_atom_id\n"
           "_atom_site.pdbx_PDB_model_num\n")
    rows = []
    for n, line in enumerate((ln for ln in text.splitlines() if ln[:6] in ("ATOM  ", "HETATM")), 1):
        rec, atom, res, ch, num = line[:6].strip(), line[12:16].strip(), line[17:20].strip(), line[21], int(line[22:26])
        x, y, z, occ, b = line[30:38], line[38:46], line[46:54], line[54:60], line[60:66]
        rows.append(f"{rec} {n} {atom[0]} {atom} . {res} {ch} 1 {num} ? {x} {y} {z} {occ} {b} {num} {res} {ch} {atom} 1")
    return hdr + "\n".join(rows) + "\n"


def read_cif_tables(path: Path):
    block = gemmi.cif.read(str(path)).sole_block()
    comp = {r[0]: gemmi.cif.as_string(r[1]) for r in block.find("_chem_comp.", ["id", "type"])}
    seq = [gemmi.cif.as_string(r[1]) for r in block.find("_entity_poly_seq.", ["entity_id", "mon_id"])]
    atoms = [(r[0], r[1], r[2], r[3]) for r in block.find(
        "_atom_site.", ["label_asym_id", "label_seq_id", "auth_seq_id", "label_comp_id"])]
    return comp, seq, atoms


@pytest.mark.parametrize("name", PROTONATION)
@pytest.mark.parametrize("het", [False, True], ids=["ATOM", "HETATM"])
@pytest.mark.parametrize("pos", POSITIONS)
def test_protonation_names_are_protein_residues_in_a_plain_extraction(work, name, het, pos):
    (work / "p.pdb").write_text(prot_pdb(name, het, pos))
    for flags in ([], ["--keep-het"]):  # the polymer count is the same either way
        row, out = run_worker(work, "p.pdb", "--chains", "A", *flags)
        assert row["status"] == "OK" and row["n_res"] == "3" and row["n_atoms"] == "12"
        assert [r for r, _ in residues(out)["A"]] == [name if r == "X" else r for r in POSITIONS[pos]]


@pytest.mark.parametrize("name", PROTONATION)
@pytest.mark.parametrize("het", [False, True], ids=["ATOM", "HETATM"])
@pytest.mark.parametrize("pos", POSITIONS)
def test_protonation_names_in_cif_output_are_typed_polymer(work, name, het, pos):
    (work / "p.pdb").write_text(prot_pdb(name, het, pos))
    for flags in ([], ["--keep-het"]):
        row, out = run_worker(work, "p.pdb", "--chains", "A", *flags, fmt="cif")
        assert row["status"] == "OK", row["status"]
        assert (row["cif_label_chains"], row["n_res"]) == ("A=A", "3")
        comp, seq, atoms = read_cif_tables(out)
        assert comp[name] == "L-peptide linking"
        assert seq == [name if r == "X" else r for r in POSITIONS[pos]]  # _entity_poly_seq
        assert sorted({(a[1], a[3]) for a in atoms}) == sorted(
            (str(i + 1), name if r == "X" else r) for i, r in enumerate(POSITIONS[pos]))
    # that mmCIF is itself a valid source: a plain extraction keeps its label ids
    shutil.copy(out, work / "src.cif")
    row, _ = run_worker(work, "src.cif", "--chains", "A", fmt="cif")
    assert (row["status"], row["cif_label_chains"], row["n_res"]) == ("OK", "A=A", "3")
    row, _ = run_worker(work, "src.cif", "--chains", "A")
    assert (row["status"], row["n_res"]) == ("OK", "3")


@pytest.mark.parametrize("name", PROTONATION)
@pytest.mark.parametrize("het", [False, True], ids=["ATOM", "HETATM"])
@pytest.mark.parametrize("src_fmt", ["pdb", "cif"])
@pytest.mark.parametrize("out_fmt", ["pdb", "cif"])
def test_protonation_names_count_as_split_positions(work, name, het, src_fmt, out_fmt):
    """Binder 1..3 then target 1..3 in one chain (numbers repeat), the name in both."""
    seq = [("ALA", 1, 0), (name, 2, 0), ("GLY", 3, 0), ("ALA", 1, 1), (name, 2, 1), ("GLY", 3, 1)]
    text = pdb_text({"A": seq})
    text = as_hetatm(text, name) if het else text
    (work / f"s.{src_fmt}").write_text(text if src_fmt == "pdb" else cif_text_from_pdb(text))
    for flags in ([], ["--keep-het"]):
        row, out = run_worker(work, f"s.{src_fmt}", "--split", "A:1-3>D+4-6>A", *flags, fmt=out_fmt)
        assert row["status"] == "OK", row["status"]
        assert (row["chain_n_res"], row["chain_mean_b"]) == ("A=3,D=3", "A=1.00,D=0.00")
        assert (row["n_res"], row["n_atoms"]) == ("6", "24")
        want = ["ALA", name, "GLY"]
        assert residues(out) == {"A": list(zip(want, (1, 2, 3))), "D": list(zip(want, (1, 2, 3)))}
        if out_fmt == "cif":
            assert row["cif_label_chains"] == "A=A,D=D"
            assert read_cif_tables(out)[0][name] == "L-peptide linking"


@pytest.mark.parametrize("name", PROTONATION)
@pytest.mark.parametrize("het", [False, True], ids=["ATOM", "HETATM"])
@pytest.mark.parametrize("out_fmt", ["pdb", "cif"])
def test_protonation_names_through_merge_and_renumbering(work, name, het, out_fmt):
    text = pdb_text({"A": [("ALA", 1), (name, 2)], "B": [("GLY", 1), (name, 2), ("LYS", 3)]})
    (work / "m.pdb").write_text(as_hetatm(text, name) if het else text)
    row, out = run_worker(work, "m.pdb", "--chains", "A+B:A", "--renumber", fmt=out_fmt)
    assert (row["status"], row["n_res"], row["n_atoms"]) == ("OK", "5", "20"), row["status"]
    assert residues(out)["A"] == list(zip(["ALA", name, "GLY", name, "LYS"], range(1, 6)))
    row, out = run_worker(work, "m.pdb", "--chains", "A+B:A", "--renumber-from", "A:10-11,B:20-22", fmt=out_fmt)
    assert row["status"] == "OK" and row["n_res"] == "5", row["status"]
    assert [n for _, n in residues(out)["A"]] == [10, 11, 20, 21, 22]
    row, _ = run_worker(work, "m.pdb", "--chains", "A", "--renumber-from", "A:1-3", fmt=out_fmt)
    assert "has 2 residues but --renumber-from says 1-3" in row["status"]  # the count includes them


def test_all_protonation_names_in_one_chain(work):
    seq = ["ALA"] + PROTONATION + ["GLY"]
    (work / "all.pdb").write_text(pdb_text({"A": [(r, i + 1) for i, r in enumerate(seq)]}))
    for fmt in ("pdb", "cif"):
        row, out = run_worker(work, "all.pdb", "--chains", "A", fmt=fmt)
        assert row["status"] == "OK" and row["n_res"] == "10" and row["n_atoms"] == "40"
    comp, entity_seq, _ = read_cif_tables(out)
    assert entity_seq == seq and all(comp[n] == "L-peptide linking" for n in PROTONATION)


def test_the_protonation_set_is_exactly_the_documented_one():
    for name in PROTONATION:
        res = gemmi.Residue()
        res.name = name
        assert chainsel_read.is_polymer_residue(res), name
    for name in ("HSD", "HSE", "HSP", "TYM", "ARN", "HIN", "HOH", "LIG"):  # not added
        res = gemmi.Residue()
        res.name = name
        assert not chainsel_read.is_polymer_residue(res), name
    assert chainsel_read.PROTONATION_NAMES == set(PROTONATION)


def test_polymer_test_is_one_function():
    res = gemmi.Residue()
    res.name = "ALA"
    assert chainsel_read.is_polymer_residue(res)
    res.name = "HOH"
    assert not chainsel_read.is_polymer_residue(res)


# --- the task script, the manifest builder and the collector -------------------


def test_task_script_runs_the_worker_as_a_script(tmp_path):
    """Exactly how an executor runs it: the .sh, then the worker from SAPIA_TOOL_DIR."""
    src = tmp_path / "multi.pdb"
    src.write_text(MULTI)
    out_dir = tmp_path / "out"
    out_dir.mkdir()
    task = task_file(tmp_path, ("d1", str(src), "C+A:A", "", ""))
    manifest = tmp_path / "manifest.tsv"
    manifest.write_text("\t".join([str(task), "pdb", "0", "1"]) + "\n")
    env = {
        **os.environ,
        "SAPIA_PRELUDE": str(PRELUDE_PATH),
        "SAPIA_SCHEDULER": "modal",  # skips site activation
        "SAPIA_TASK_ID": "1",
        "SAPIA_TOOL_DIR": str(HERE),
        "PIPELINE_PYTHON": sys.executable,
    }
    done = subprocess.run(
        ["bash", str(HERE / "chainsel.sh"), str(manifest), str(out_dir)],
        cwd=tmp_path, env=env, capture_output=True, text=True,
    )
    assert done.returncode == 0, done.stderr
    result = pd.read_csv(out_dir / "d1.tsv", sep="\t").iloc[0]
    assert result["status"] == "OK" and result["n_res"] == 5 and (out_dir / "d1.pdb").is_file()


def test_task_script_writes_a_fallback_row_when_the_worker_crashes(tmp_path):
    task = task_file(tmp_path, ("d1", "/dev/null", "A:A", "", ""))
    manifest = tmp_path / "manifest.tsv"
    manifest.write_text("\t".join([str(task), "pdb", "0", "0"]) + "\n")
    env = {**os.environ, "SAPIA_PRELUDE": str(PRELUDE_PATH), "SAPIA_SCHEDULER": "modal",
           "SAPIA_TASK_ID": "1", "SAPIA_TOOL_DIR": str(HERE), "PIPELINE_PYTHON": "false"}
    (tmp_path / "out").mkdir()
    done = subprocess.run(["bash", str(HERE / "chainsel.sh"), str(manifest), str(tmp_path / "out")],
                          cwd=tmp_path, env=env, capture_output=True, text=True)
    assert done.returncode != 0
    assert "error: worker crashed" in (tmp_path / "out" / "d1.tsv").read_text()


@pytest.fixture(scope="module")
def tool(tmp_path_factory):
    """The Tool as the registry loads it (spec.py as a package, relative imports)."""
    root = tmp_path_factory.mktemp("tools")
    shutil.copytree(HERE, root / "chainsel", ignore=shutil.ignore_patterns("__pycache__", "test_*"))
    return discover(root)["chainsel"]


def manifest_for(tool, tmp_path, *, input_column="pdb_path", df=None, text=MULTI, n=3, **flags):
    if df is None:
        src = tmp_path / "multi.pdb"
        src.write_text(text)
        df = pd.DataFrame({"pdb_path": [str(src), str(tmp_path / "gone.pdb")], "n": [n, 3]},
                         index=["d1", "d2"])
    fields = dict(
        input_column=input_column, force=False, table="t1", gpus_per_task=1, chains="",
        split="", renumber=False, renumber_from="", out_format="pdb", keep_het=False,
        designs_per_task=100,
    )
    args = SimpleNamespace(**{**fields, **flags})
    ctx = ManifestCtx(
        source_df=df, target_df=df, args=args, submission_dir=tmp_path, leaf="chainsel",  # type: ignore[arg-type]
        tool_creates_table=False, lookup=lambda name, col: df.at[name, col] if col in df.columns else None,
        write_meta=lambda **_: None,
    )
    return tool.build_manifest_fn(ctx), args


def shard(row: tuple) -> list[tuple[str, ...]]:
    """The (name, src, chains, split, renumber-from) lines one manifest row points at."""
    return [tuple(ln.split("\t")) for ln in Path(row[0]).read_text().splitlines()]


def members(rows) -> list[tuple[str, ...]]:
    return [m for row in rows for m in shard(row)]


def test_manifest_rows_are_canonical_and_cpu_only(tool, tmp_path):
    rows, args = manifest_for(tool, tmp_path, chains=" C+A:A , B", renumber_from="C:1-2,A:3-5,B:1-2")
    assert args.gpus_per_task == 0
    assert len(rows) == 1  # d2's file is missing: skipped with a message
    task, fmt, keep_het, renumber = rows[0]
    assert (fmt, keep_het, renumber) == ("pdb", "0", "0")
    (name, src, chains, split, renumber_from), = members(rows)
    assert (name, chains, split, renumber_from) == (
        "d1", "C+A:A,B:B", "", "C:1-2,A:3-5,B:1-2")
    assert Path(src).is_absolute() and Path(task).is_absolute()


def test_manifest_resolves_expr_islands_per_design(tool, tmp_path):
    rows, _ = manifest_for(tool, tmp_path, split="A:1-{n}>D+{n+1}-9>A")
    assert members(rows)[0][3] == "A:1-3>D+4-9>A"


def test_designs_per_task_splits_the_batch(tool, tmp_path):
    src = tmp_path / "multi.pdb"
    src.write_text(MULTI)
    df = pd.DataFrame({"pdb_path": [str(src)] * 3, "n": 3}, index=["d1", "d2", "d3"])
    rows, _ = manifest_for(tool, tmp_path, df=df, chains="A", designs_per_task=2)
    assert [len(shard(r)) for r in rows] == [2, 1]
    assert [m[0] for m in members(rows)] == ["d1", "d2", "d3"]


def test_designs_per_task_must_be_positive(tool, tmp_path):
    with pytest.raises(ValueError, match="--designs-per-task must be >= 1"):
        manifest_for(tool, tmp_path, chains="A", designs_per_task=0)


@pytest.mark.parametrize(
    "flags, message",
    [
        ({}, "needs a chain selection"),
        ({"chains": "A", "split": "A:1-3>D"}, "cannot be combined"),
        ({"split": "A:1-3>D+5-9>A"}, "gap"),
        ({"chains": "A:AA"}, "one-character"),
        ({"chains": "A", "renumber_from": "A:1"}, None),  # valid
        ({"chains": "A+C:A", "renumber_from": "A:1"}, "EVERY kept"),
        ({"split": "A:1-{n}>D+{n+2}-9>A"}, "design 'd1'"),  # per-design failure names the design
    ],
)
def test_manifest_refuses_bad_flags_at_submit_time(tool, tmp_path, flags, message):
    if message is None:
        manifest_for(tool, tmp_path, **flags)
        return
    with pytest.raises(ValueError, match=message):
        manifest_for(tool, tmp_path, **flags)


def test_manifest_requires_an_input_column(tool, tmp_path):
    with pytest.raises(ValueError, match="no default input column"):
        manifest_for(tool, tmp_path, input_column="not applicable", chains="A")
    with pytest.raises(ValueError, match="Structure columns available: pdb_path"):
        manifest_for(tool, tmp_path, input_column="nope", chains="A")


def collect(tool, leaf_dir: Path, df: pd.DataFrame):
    ctx = CollectCtx(
        df=df, args=SimpleNamespace(force=True), table_name="t1", leaf="chainsel", leaf_dir=leaf_dir,  # type: ignore[arg-type]
        out_dir=leaf_dir, status_col="chainsel_status", path_col="chainsel_path", parent_table=None,
        parent_df=df, lookup=lambda n, c: None, creates_table=False, default_input_column="pdb_path",
    )
    return by_design(tool.collect_fn)(ctx)


def test_collect_reads_tsv_rows_with_na_never_zero(tool, tmp_path):
    sub = tmp_path / ".submissions" / "01"
    sub.mkdir(parents=True)
    header = "name\tstatus\tpath\tn_chains\tn_res\tchains\tn_atoms"
    (sub / "ok.tsv").write_text(f"{header}\nok\tOK\t/x/ok.pdb\t2\t5\tB,A\t20\n")
    (sub / "bad.tsv").write_text(f"{header}\nbad\terror: chain Z not in x (have: A)\t\t\t\t\t\n")
    (sub / "empty.tsv").write_text(header + "\n")
    df = pd.DataFrame({"pdb_path": ["a", "b", "c", "d"]}, index=["ok", "bad", "empty", "none"])
    out = collect(tool, tmp_path, df)
    assert out["ok"] == {"chainsel_status": "OK", "chainsel_path": "/x/ok.pdb", "chainsel_n_chains": 2,
                         "chainsel_n_res": 5, "chainsel_n_atoms": 20, "chainsel_chains": "B,A",
                         "chainsel_chain_n_res": None, "chainsel_chain_mean_b": None,
                         "chainsel_cif_label_chains": None}
    assert out["bad"]["chainsel_status"].startswith("error: chain Z")
    assert out["bad"]["chainsel_path"] == "" and out["bad"]["chainsel_n_res"] is None
    assert out["empty"]["chainsel_status"] == "error: empty tsv"
    assert out["none"] == {"chainsel_status": "missing"}


def test_collect_newest_submission_wins_and_a_silent_one_falls_back(tool, tmp_path):
    """The framework, not the tool, picks the submission: newest first, and a design
    with no TSV in a newer one is answered by an older one."""
    header = "name\tstatus\tpath\tn_chains\tn_res\tchains\tn_atoms"
    for sub, status in (("01", "error: old"), ("02", "OK")):
        d = tmp_path / ".submissions" / sub
        d.mkdir(parents=True)
        (d / "d1.tsv").write_text(f"{header}\nd1\t{status}\t\t\t\t\t\n")
    (tmp_path / ".submissions" / "01" / "d2.tsv").write_text(f"{header}\nd2\tOK\t/p\t1\t1\tA\t4\n")
    df = pd.DataFrame({"pdb_path": ["a", "b"]}, index=["d1", "d2"])
    out = collect(tool, tmp_path, df)
    assert out["d1"]["chainsel_status"] == "OK"
    assert out["d2"]["chainsel_status"] == "OK"  # killed in 02: 01's result is returned


# --- review fixes --------------------------------------------------------------


def run_task(tmp_path: Path, row: tuple) -> Path:
    """Run chainsel.sh on one manifest row the way an executor does; return OUT_DIR."""
    manifest = tmp_path / "manifest.tsv"
    manifest.write_text("\t".join(row) + "\n")
    out_dir = tmp_path / "out"
    out_dir.mkdir(exist_ok=True)
    env = {**os.environ, "SAPIA_PRELUDE": str(PRELUDE_PATH), "SAPIA_SCHEDULER": "modal",
           "SAPIA_TASK_ID": "1", "SAPIA_TOOL_DIR": str(HERE), "PIPELINE_PYTHON": sys.executable}
    done = subprocess.run(["bash", str(HERE / "chainsel.sh"), str(manifest), str(out_dir)],
                          cwd=tmp_path, env=env, capture_output=True, text=True)
    assert done.returncode == 0, done.stderr
    return out_dir


def test_split_row_through_the_task_script_and_collector(tool, tmp_path):
    rows, _ = manifest_for(tool, tmp_path, text=FUSED, split="A:1-3>D+4-7>A")
    assert members(rows)[0][2:4] == ("", "A:1-3>D+4-7>A")  # empty chains, non-empty split
    out_dir = run_task(tmp_path, rows[0])
    got = collect(tool, out_dir, pd.DataFrame({"pdb_path": ["x"]}, index=["d1"]))["d1"]
    assert got["chainsel_status"] == "OK" and got["chainsel_chains"] == "A,D"
    assert got["chainsel_chain_n_res"] == "A=4,D=3" and got["chainsel_chain_mean_b"] == "A=1.00,D=0.00"
    assert got["chainsel_cif_label_chains"] is None and Path(got["chainsel_path"]).is_file()


def test_one_bad_design_does_not_abort_the_rest_of_its_shard(tool, tmp_path):
    """A shard runs designs in series, so an error row must not cost its batch mates."""
    src = tmp_path / "multi.pdb"
    src.write_text(MULTI)
    task = task_file(
        tmp_path,
        ("d1", str(src), "A", "", ""),
        ("d2", str(src), "Z", "", ""),  # chain Z is absent from the structure
        ("d3", str(src), "B", "", ""),
    )
    out_dir = run_task(tmp_path, (str(task), "pdb", "0", "0"))
    names = ["d1", "d2", "d3"]
    got = collect(tool, out_dir, pd.DataFrame({"pdb_path": ["x"] * 3}, index=names))
    assert got["d1"]["chainsel_status"] == "OK" and got["d3"]["chainsel_status"] == "OK"
    assert got["d2"]["chainsel_status"].startswith("error: chain Z not in")
    assert got["d2"]["chainsel_path"] == "" and got["d2"]["chainsel_n_res"] is None
    assert Path(got["d1"]["chainsel_path"]).is_file()


def test_cif_row_with_chain_named_NA_survives_collect(tool, tmp_path):
    """pandas' default NA tokens would turn the chain id 'NA' into NaN."""
    rows, _ = manifest_for(tool, tmp_path, chains="A:NA", out_format="cif")
    out_dir = run_task(tmp_path, rows[0])
    got = collect(tool, out_dir, pd.DataFrame({"pdb_path": ["x"]}, index=["d1"]))["d1"]
    assert got["chainsel_status"] == "OK", got
    assert got["chainsel_chains"] == "NA"
    assert got["chainsel_cif_label_chains"] == "NA=NA"
    assert got["chainsel_path"].endswith("d1.cif")


@pytest.mark.parametrize("out_id", ["B+C", "B C", "B.", "B\tC", "B\nC", "B!"])
def test_output_ids_must_be_alphanumeric(out_id):
    with pytest.raises(ValueError, match="letters, digits") as err:
        spec.parse_request(f"A:{out_id}", "", False, "", "cif")
    assert repr(out_id) in str(err.value)
    assert ("A+C:A" in str(err.value)) == ("+" in out_id)  # the merge hint only when it applies
    if "+" not in out_id:  # in --split a '+' separates segments, so it is a malformed segment
        with pytest.raises(ValueError, match="letters, digits"):
            spec.parse_request("", f"A:1-3>{out_id}+4-9>A", False, "", "cif")


def test_output_id_message_names_the_id():
    with pytest.raises(ValueError, match=r"'B\+C'.*A\+C:A"):
        spec.parse_chains("A:B+C")
    assert spec.parse_chains("A:Ab1")[0][1] == "Ab1"


@pytest.mark.parametrize("out_id", ["A-2", "A_2", "x-y_1"])
def test_output_ids_may_carry_dash_and_underscore(out_id, work):
    """Assembly-style ids such as 'A-2' are accepted and cannot confuse the grammars."""
    req = spec.parse_request(f"A:{out_id}", "", False, "", "cif")
    assert req.out_ids == [out_id] and req.chains_spec == f"A:{out_id}"
    assert spec.parse_request(req.chains_spec, "", False, "", "cif").groups == req.groups
    split = spec.parse_split(f"A:1-3>{out_id}+4-9>B")  # '-' in an id vs the '1-3' range
    assert split == [("A", [(1, 3, out_id), (4, 9, "B")])]
    req = spec.parse_request("", f"A:1-3>{out_id}+4-9>B", False, "", "cif")
    assert spec.parse_split(req.split_spec) == req.splits
    row, out = run_worker(work, "multi.pdb", "--chains", f"A:{out_id}", fmt="cif")
    assert (row["status"], row["chains"]) == ("OK", out_id), row["status"]
    assert row["cif_label_chains"].startswith(f"{out_id}=")
    shutil.copy(out, work / "again.cif")  # and as a source: the 'kept' read-back copes with quoted ids
    row, _ = run_worker(work, "again.cif", "--chains", out_id, fmt="cif")
    assert row["status"] == "OK", row["status"]


def test_removed_flags_are_argparse_errors(tool):
    """Proves the strict argparse parser rejects them (no custom code, no aliases)."""
    from argparse import ArgumentParser

    parser = ArgumentParser(exit_on_error=False)
    tool.add_run_args_fn(parser)
    for flag in ("--rename-to", "--merge-groups", "--split-groups"):
        with pytest.raises((SystemExit, Exception), match=r"unrecognized|2") as err:
            parser.parse_args([flag, "A"])
        assert "unrecognized" in str(err.value) or isinstance(err.value, SystemExit)
    assert parser.parse_args(["--split", "A:1-3>D+4-9>A"]).split == "A:1-3>D+4-9>A"


@pytest.mark.parametrize("value, what", [("{missing}", "not found"), ("{n}", "not an integer")])
def test_expr_failure_names_the_design_once(tool, tmp_path, value, what):
    df = pd.DataFrame({"pdb_path": [str(tmp_path / "x.pdb")], "n": [2.5]}, index=["d1"])
    (tmp_path / "x.pdb").write_text(MULTI)
    with pytest.raises(ValueError, match=what) as err:
        manifest_for(tool, tmp_path, df=df, split=f"A:1-{value}>D+4-9>A")
    assert str(err.value).count("design 'd1'") == 1, str(err.value)


def test_modal_image_pins_gemmi_exactly():
    assert 'pip_install("gemmi==0.7.5")' in (HERE / "modal_image.py").read_text()


def test_worker_logs_the_gemmi_version_to_stdout_only(work, capsys):
    row, out = run_worker(work, "multi.pdb", "--chains", "A")
    assert f"gemmi {gemmi.__version__}" in capsys.readouterr().out  # type: ignore[attr-defined]
    assert gemmi.__version__ not in (work / "d1.tsv").read_text() and row["status"] == "OK"  # type: ignore[attr-defined]
    assert gemmi.__version__ not in out.read_text()  # type: ignore[attr-defined]


@pytest.mark.parametrize("name", PROTONATION)
def test_a_chain_made_only_of_protonation_names_is_typed_peptide(work, name):
    """gemmi types a chain's polymer from its tabulated residues; none here are."""
    (work / "o.pdb").write_text(pdb_text({"A": [(name, 1), (name, 2)]}))
    row, out = run_worker(work, "o.pdb", "--chains", "A", fmt="cif")
    assert (row["status"], row["n_res"]) == ("OK", "2"), row["status"]
    comp, seq, _ = read_cif_tables(out)
    assert comp[name] == "L-peptide linking" and seq == [name, name]


@pytest.mark.parametrize("name", PROTONATION)
def test_chains_mode_still_refuses_repeated_numbering_when_only_these_residues_collide(work, name):
    """Binder (ALA 1, X 2) fused with target (GLY 1, X 2): only the X residues share a
    name and number, so a stripped X would let the collision through."""
    (work / "f.pdb").write_text(pdb_text({"A": [("ALA", 1), (name, 2), ("GLY", 1), (name, 2)]}))
    row, out = run_worker(work, "f.pdb", "--chains", "A")
    assert row["status"].startswith("error: numbering repeats inside chain A"), row["status"]
    assert not out.exists()
    row, _ = run_worker(work, "f.pdb", "--split", "A:1-2>D+3-4>A")  # by position it is fine
    assert (row["status"], row["chain_n_res"]) == ("OK", "A=2,D=2")


@pytest.mark.parametrize("name", PROTONATION)
def test_a_free_het_residue_of_these_names_is_polymer_in_both_formats(work, name):
    """Unlike an ordinary amino acid (a free GLY after TER is refused for a CIF), these
    names count as polymer whatever the record type or TER: PDB and CIF agree."""
    het = [f"HETATM{900 + i:5d} {a:<4s} {name} A 101    {1.0 + i:8.3f}   1.000   1.000  1.00  9.00           {a[0]}"
           for i, a in enumerate(("N", "CA"))]
    (work / "f.pdb").write_text(pdb_text({"A": [("ALA", 1), ("GLY", 2)]}, het))
    row, _ = run_worker(work, "f.pdb", "--chains", "A")
    assert (row["status"], row["n_res"]) == ("OK", "3")
    row, out = run_worker(work, "f.pdb", "--chains", "A", fmt="cif")
    assert (row["status"], row["n_res"], row["cif_label_chains"]) == ("OK", "3", "A=A"), row["status"]
    assert read_cif_tables(out)[1] == ["ALA", "GLY", name]
    (work / "g.pdb").write_text(pdb_text({"A": [("ALA", 1), ("GLY", 2)]}, [h.replace(name, "GLY") for h in het]))
    row, _ = run_worker(work, "g.pdb", "--chains", "A", fmt="cif")  # the ordinary amino acid
    assert row["status"].startswith("error: chain A residue GLY 101")


# --- second review --------------------------------------------------------------

PARENT = {"HIP": "HIS", "HID": "HIS", "HIE": "HIS", "ASH": "ASP", "GLH": "GLU", "CYX": "CYS", "CYM": "CYS", "LYN": "LYS"}


def squash(text: str) -> str:
    return " ".join(text.split())


def test_help_and_docstring_list_the_eight_names_and_deny_the_rest(tool):
    from argparse import ArgumentParser

    parser = ArgumentParser()
    tool.add_run_args_fn(parser)
    doc = sys.modules[tool.build_manifest_fn.__module__].__doc__
    for text in (squash(parser.format_help()), squash(doc)):  # type: ignore[arg-type]
        for name in PROTONATION:
            assert name in text, name
        assert "HID..." not in text and "not recognised" in text.lower()
        for other in ("HSD", "HSE", "HSP", "TYM", "ARN", "HIN"):
            assert other in text, other


def test_usage_example_names_a_real_column(tool):
    doc = sys.modules[tool.build_manifest_fn.__module__].__doc__
    assert "rfdiffusion3_path" in doc and "rfd_path" not in doc  # type: ignore[operator]


def test_stripped_backbone_residues_are_reported_on_stdout_only(work, capsys):
    (work / "h.pdb").write_text(pdb_text({"A": [("ALA", 1), ("HSD", 2), ("HSD", 3), ("HSE", 4), ("GLY", 5)]}))
    row, out = run_worker(work, "h.pdb", "--chains", "A")
    say = capsys.readouterr().out
    assert "stripped 3 residue(s) with backbone atoms outside the recognised set: HSD x2, HSE x1" in say
    # the status, the counts and the files are exactly what they were without the message
    assert row["status"] == "OK" and (row["n_res"], row["n_atoms"]) == ("2", "8")
    assert "residue(s)" not in (work / "d1.tsv").read_text() and "residue(s)" not in out.read_text()
    assert (work / "d1.tsv").read_text().splitlines()[0] == "name\tstatus\tpath\tn_chains\tn_res\tchains\tn_atoms"
    run_worker(work, "h.pdb", "--chains", "A", "--keep-het")  # nothing is stripped now
    assert "stripped" not in capsys.readouterr().out
    run_worker(work, "multi.pdb", "--chains", "A")  # a ligand and a water carry no backbone
    assert "stripped" not in capsys.readouterr().out


def test_stripped_report_in_split_mode(work, capsys):
    (work / "h.pdb").write_text(pdb_text({"A": [("ALA", 1, 0), ("HSD", 2, 0), ("GLY", 3, 1)]}))
    row, _ = run_worker(work, "h.pdb", "--split", "A:1-1>D+2-2>A")
    assert row["status"] == "OK" and row["chain_n_res"] == "A=1,D=1"
    assert "stripped 1 residue(s) with backbone atoms outside the recognised set: HSD x1" in capsys.readouterr().out


# TER-less files: gemmi must still type a HETATM-record or first-residue HIP as polymer.
TERLESS = {"middle": ("ALA", "X", "GLY"), "first": ("X", "ALA", "GLY"), "last": ("ALA", "GLY", "X")}


@pytest.mark.parametrize("name", ["HIP", "LYN"])
@pytest.mark.parametrize("het", [False, True], ids=["ATOM", "HETATM"])
@pytest.mark.parametrize("pos", TERLESS)
def test_without_ter_records_these_residues_stay_in_the_polymer(work, name, het, pos):
    seq = [name if r == "X" else r for r in TERLESS[pos]]
    text = pdb_text({"A": [(r, i + 1) for i, r in enumerate(seq)]})
    text = "".join(ln for ln in text.splitlines(keepends=True) if not ln.startswith("TER"))
    (work / "n.pdb").write_text(as_hetatm(text, name) if het else text)
    row, out = run_worker(work, "n.pdb", "--chains", "A")
    assert (row["status"], row["n_res"], row["n_atoms"]) == ("OK", "3", "12")
    lines = out.read_text().splitlines()
    last_atom = max(i for i, ln in enumerate(lines) if ln[:6] in ("ATOM  ", "HETATM"))
    assert all(i > last_atom for i, ln in enumerate(lines) if ln.startswith("TER"))  # none between residues
    assert [r for r, _ in residues(out)["A"]] == seq
    row, out = run_worker(work, "n.pdb", "--chains", "A", fmt="cif")
    assert (row["status"], row["n_res"], row["cif_label_chains"]) == ("OK", "3", "A=A"), row["status"]
    assert read_cif_tables(out)[1] == seq
    row, out = run_worker(work, "n.pdb", "--split", "A:1-1>D+2-3>E")
    assert (row["status"], row["chain_n_res"]) == ("OK", "D=1,E=2")
    row, out = run_worker(work, "n.pdb", "--split", "A:1-1>D+2-3>E", fmt="cif")
    assert (row["status"], row["cif_label_chains"]) == ("OK", "D=D,E=E"), row["status"]


def swap_names(text: str, name: str, parent: str) -> str:
    """Rewrite residue name columns 18-20 of ATOM/HETATM/TER lines."""
    return "".join(
        ln[:17] + parent + ln[20:] if ln[:6] in ("ATOM  ", "HETATM", "TER   ") and ln[17:20] == name else ln
        for ln in text.splitlines(keepends=True)
    )


def mask_names(text: str) -> list[str]:
    return [ln[:17] + "   " + ln[20:] if ln[:6] in ("ATOM  ", "HETATM", "TER   ", "ANISOU") else ln
            for ln in text.splitlines()]


TWIN_MODES = {
    "chains": ["--chains", "A"],
    "merge": ["--chains", "A+B:A", "--renumber-from", "A:10-12,B:20-21"],
    "split": ["--split", "A:1-1>X+2-3>Y"],
}


@pytest.mark.parametrize("name", PROTONATION)
@pytest.mark.parametrize("pos", POSITIONS)
@pytest.mark.parametrize("mode", TWIN_MODES)
def test_a_twin_with_the_standard_parent_gives_identical_output(tmp_path, name, pos, mode):
    """The residue named X and its standard parent must give the same files and TSV
    fields, up to the residue-name columns, whatever the flags."""
    seq = [name if r == "X" else r for r in POSITIONS[pos]]
    text = pdb_text({"A": [(r, i + 1) for i, r in enumerate(seq)], "B": [("GLY", 1), ("ALA", 2)]})
    dirs = {}
    for label, body in (("x", text), ("y", swap_names(text, name, PARENT[name]))):
        dirs[label] = tmp_path / label
        dirs[label].mkdir()
        (dirs[label] / "s.pdb").write_text(body)
    for fmt in ("pdb", "cif"):
        for keep in ([], ["--keep-het"]):
            got = {}
            for label, d in dirs.items():
                row, out = run_worker(d, "s.pdb", *TWIN_MODES[mode], *keep, fmt=fmt)
                assert row["status"] == "OK", (label, row["status"])
                row.pop("path")
                got[label] = (row, out.read_text())
            where = (name, pos, mode, fmt, keep)
            assert got["x"][0] == got["y"][0], where  # every TSV field
            if fmt == "pdb":
                assert mask_names(got["x"][1]) == mask_names(got["y"][1]), where
            else:  # mmCIF: the same file once the name is written as its parent
                one = {"HIS": "H", "ASP": "D", "GLU": "E", "CYS": "C", "LYS": "K"}[PARENT[name]]
                norm = re.sub(rf"\({name}\)", one, got["x"][1])  # _entity_poly one-letter codes
                assert re.sub(rf"\b{name}\b", PARENT[name], norm) == got["y"][1], where
            assert name in got["x"][1] and name not in got["y"][1], where


def test_verify_refuses_a_protonation_name_typed_as_non_polymer(work):
    row, out = run_worker(work, "multi.pdb", "--chains", "A", fmt="cif")
    (work / "p.pdb").write_text(prot_pdb("HIP", False))
    row, out = run_worker(work, "p.pdb", "--chains", "A", fmt="cif")
    assert row["status"] == "OK"
    st = gemmi.read_structure(str(out))
    n_atoms = sum(len(r) for c in st[0] for r in c)
    assert chainsel_cif.verify_cif_output(out, st, ["A"], 3, n_atoms) == "A=A"
    doc = gemmi.cif.read(str(out))
    table = doc.sole_block().find("_chem_comp.", ["id", "type"])
    for i in range(len(table)):
        if gemmi.cif.as_string(table[i][0]) == "HIP":
            table.column(1)[i] = gemmi.cif.quote("non-polymer")
    bad = work / "bad.cif"
    doc.write_file(str(bad))
    with pytest.raises(ValueError, match="HIP"):
        chainsel_cif.verify_cif_output(bad, st, ["A"], 3, n_atoms)


# --- third review -----------------------------------------------------------------


def atom_lines(name, num, atoms=("N", "CA", "C", "O"), het=False, chain="A", serial=500):
    rec = "HETATM" if het else "ATOM  "
    return [f"{rec}{serial + i:5d} {a:<4s} {name:>3s} {chain}{num:4d}    {10.0 * (serial + i):8.3f}   1.000   1.000  1.00  9.00           {a[0]}"
            for i, a in enumerate(atoms)]


def chain_text(residues: list[tuple], ter_after: int | None = None) -> str:
    """residues: (name, number, atoms, het). A TER is written after residue index `ter_after`."""
    out, serial = [], 1
    for i, (name, num, atoms, het) in enumerate(residues):
        out += atom_lines(name, num, atoms, het, serial=serial)
        serial += len(atoms)
        if ter_after == i:
            out.append("TER")
    return "\n".join(out + ["END"]) + "\n"


FULL = ("N", "CA", "C", "O")
KEPT_MSG = "named like protonated amino acids that sit outside the polymer run or lack backbone atoms"
# (id, residues, TER after index, what the line must name per mode: chains/split)
KEPT_CASES = {
    "after_ter_full_backbone": ([("ALA", 1, FULL, False), ("GLY", 2, FULL, False), ("X", 101, FULL, True)], 1, "X A101", "X E1"),
    "after_ter_n_ca_only": ([("ALA", 1, FULL, False), ("GLY", 2, FULL, False), ("X", 101, ("N", "CA"), True)], 1, "X A101", "X E1"),
    "in_chain_n_ca_only": ([("ALA", 1, FULL, False), ("GLY", 2, FULL, False), ("X", 3, ("N", "CA"), False)], None, "X A3", "X E1"),
    "atom_record_in_chain": ([("ALA", 1, FULL, False), ("X", 2, FULL, False), ("GLY", 3, FULL, False)], None, None, None),
    "hetatm_in_chain_before_ter": ([("ALA", 1, FULL, False), ("X", 2, FULL, True), ("GLY", 3, FULL, False)], 2, None, None),
}


@pytest.mark.parametrize("name", ["HIP", "CYX"])
@pytest.mark.parametrize("case", KEPT_CASES)
@pytest.mark.parametrize("mode", ["pdb", "cif", "split"])
def test_kept_outside_the_polymer_run_is_reported_on_stdout(work, capsys, name, case, mode):
    residues_, ter, want_chains, want_split = KEPT_CASES[case]
    (work / "k.pdb").write_text(chain_text([(name if r[0] == "X" else r[0], *r[1:]) for r in residues_], ter))
    if mode == "split":
        n = len(residues_)
        row, out = run_worker(work, "k.pdb", "--split", f"A:1-{n - 1}>D+{n}-{n}>E")
        want = want_split.replace("X", name) if want_split else None
    else:
        row, out = run_worker(work, "k.pdb", "--chains", "A", fmt=mode)
        want = want_chains.replace("X", name) if want_chains else None
    say = capsys.readouterr().out
    lines = [ln for ln in say.splitlines() if KEPT_MSG in ln]
    assert row["status"] == "OK", row["status"]  # the status, TSV and files are as before
    assert KEPT_MSG not in (work / "d1.tsv").read_text() and "kept 1" not in out.read_text()
    if want is None:
        assert lines == [], lines
    else:
        assert lines == [f"d1: kept 1 residue(s) {KEPT_MSG}: {want}"], lines


@pytest.mark.parametrize("name", PROTONATION)
def test_a_ligand_asym_named_like_one_of_them_in_a_source_cif_is_regenerated(work, name, capsys):
    """A source mmCIF holding the name as a separate non-polymer entity (label_seq_id '.')
    takes the 'regenerated' regime and the residue joins the polymer, with or without
    --keep-het (the baseline kept such a source's ids and a non-polymer entity)."""
    het = atom_lines(name, 101, FULL, het=True, serial=900)
    st = gemmi.read_pdb_string(pdb_text({"A": [("ALA", 1), ("GLY", 2)]}, het))
    st.setup_entities()
    st.make_mmcif_document().write_file(str(work / "lig.cif"))
    assert "non-polymer" in (work / "lig.cif").read_text()  # the source really has a ligand entity
    for flags in ([], ["--keep-het"]):
        row, out = run_worker(work, "lig.cif", "--chains", "A", *flags, fmt="cif")
        assert (row["status"], row["n_res"], row["cif_label_chains"]) == ("OK", "3", "A=A"), row["status"]
        comp, seq, _ = read_cif_tables(out)
        assert seq == ["ALA", "GLY", name] and comp[name] == "L-peptide linking"
        assert KEPT_MSG in capsys.readouterr().out  # visible: HETATM outside the polymer run
    row, _ = run_worker(work, "lig.cif", "--chains", "A")
    assert (row["status"], row["n_res"]) == ("OK", "3")


def test_an_unmodelled_residue_is_dropped_from_the_written_entity_poly_seq(work):
    """A source whose _entity_poly_seq lists HIP at a residue absent from _atom_site is
    accepted, and the regenerated _entity_poly_seq lists only the residues written: the
    file never claims a residue it does not hold (the old 'kept' regime copied it over)."""
    (work / "m.pdb").write_text(prot_pdb("HIP", False))
    _, out = run_worker(work, "m.pdb", "--chains", "A", fmt="cif")
    kept = [ln for ln in out.read_text().splitlines() if not (ln.startswith("ATOM") and " HIP " in ln)]
    (work / "unmod.cif").write_text("\n".join(kept) + "\n")
    assert read_cif_tables(work / "unmod.cif")[1] == ["ALA", "HIP", "GLY"]
    assert all(a[3] != "HIP" for a in read_cif_tables(work / "unmod.cif")[2])
    row, out = run_worker(work, "unmod.cif", "--chains", "A", fmt="cif")
    assert (row["status"], row["n_res"]) == ("OK", "2"), row["status"]
    assert read_cif_tables(out)[1] == ["ALA", "GLY"]


def test_quoted_entity_ids_in_a_source_cif_do_not_break_writing(work):
    run_worker(work, "multi.pdb", "--chains", "A,B", fmt="cif")
    doc = gemmi.cif.read(str(work / "d1.cif"))
    block = doc.sole_block()
    ids = {"1": "E 1", "2": "E 2"}  # a space forces gemmi to quote them when written
    for cat, tag in (("_entity.", "id"), ("_entity_poly.", "entity_id"), ("_entity_poly_seq.", "entity_id"),
                     ("_struct_asym.", "entity_id"), ("_atom_site.", "label_entity_id")):
        table = block.find(cat, [tag])
        for i in range(len(table)):
            if gemmi.cif.as_string(table.column(0)[i]) in ids:
                table.column(0)[i] = gemmi.cif.quote(ids[gemmi.cif.as_string(table.column(0)[i])])
    doc.write_file(str(work / "q.cif"))
    row, out = run_worker(work, "q.cif", "--chains", "A,B", fmt="cif")
    assert (row["status"], row["cif_label_chains"]) == ("OK", "A=A,B=B"), row["status"]
    # The quoted source ids are read without tripping the writer, and never carried over.
    assert "'E 1'" not in out.read_text()
    assert [r.str(0) for r in gemmi.cif.read(str(out)).sole_block().find("_entity.", ["id"])] == ["1", "2"]


def test_names_only_chain_has_peptide_polymer_type(work):
    (work / "o.pdb").write_text(pdb_text({"A": [("HIP", 1), ("HID", 2)]}))
    _, out = run_worker(work, "o.pdb", "--chains", "A", fmt="cif")
    entity_poly = gemmi.cif.read(str(out)).sole_block().find("_entity_poly.", ["entity_id", "type"])
    assert [gemmi.cif.as_string(r[1]) for r in entity_poly] == ["polypeptide(L)"]


def test_a_single_hetatm_chain_is_typed_peptide_by_name(work):
    """A one-residue chain gets no polymer type from gemmi; the name must decide."""
    (work / "s.pdb").write_text(chain_text([("ALA", 1, FULL, False), ("HIP", 2, FULL, True)]))
    row, out = run_worker(work, "s.pdb", "--split", "A:1-1>D+2-2>E", fmt="cif")
    assert row["status"] == "OK", row["status"]
    assert read_cif_tables(out)[0]["HIP"] == "L-peptide linking"


def test_stripped_line_also_for_cif_output_and_not_for_errors_nucleic_acids_or_ca_only(work, capsys):
    msg = "stripped 1 residue(s) with backbone atoms outside the recognised set: HSD x1"
    (work / "h.pdb").write_text(chain_text([("ALA", 1, FULL, False), ("HSD", 2, FULL, False)]))
    row, _ = run_worker(work, "h.pdb", "--chains", "A", fmt="cif")
    assert row["status"] == "OK" and msg in capsys.readouterr().out
    row, _ = run_worker(work, "h.pdb", "--chains", "Z")  # an error row prints no line
    assert row["status"].startswith("error:") and "stripped" not in capsys.readouterr().out
    (work / "na.pdb").write_text(chain_text([("DA", 1, FULL, False), ("DC", 2, FULL, False)]))
    run_worker(work, "na.pdb", "--chains", "A")  # nucleic acids are polymer: nothing stripped
    assert "stripped" not in capsys.readouterr().out
    (work / "ca.pdb").write_text(chain_text([("ALA", 1, FULL, False), ("HSD", 2, ("CA",), False)]))
    row, _ = run_worker(work, "ca.pdb", "--chains", "A")  # no N and C: stripped without a line
    assert row["n_res"] == "1" and "stripped" not in capsys.readouterr().out


def test_docstring_says_a_missing_line_proves_nothing(tool):
    doc = squash(sys.modules[tool.build_manifest_fn.__module__].__doc__)  # type: ignore[arg-type]
    assert "does not mean nothing was stripped" in doc
