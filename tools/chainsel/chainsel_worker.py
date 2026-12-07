#!/usr/bin/env python3
"""Extract, rename, merge or cut the chains of a batch of structures into new files.

Reads PDB or mmCIF (gemmi), uses the first model only, drops hydrogens and
alternative conformations, and writes per design a PDB or mmCIF plus a one-row
result TSV (errors are recorded as data: a status starting with 'error:', no
output file, and the rest of the batch still runs).

Usage (one task file of name<TAB>src<TAB>chains<TAB>split<TAB>renumber-from lines):
    python chainsel_worker.py --task-file task_0.tsv --out-dir out
"""

import argparse
import csv
import sys
from collections import Counter
from pathlib import Path
from typing import NamedTuple

import chainsel_spec
import gemmi
from chainsel_read import (
    chain_residues,
    is_polymer_member,
    load_structure,
    load_structure_positional,
    is_cif,
    stripped_backbone,
)
from chainsel_read import PROTONATION_NAMES

METRIC_COLUMNS = ["n_chains", "n_res", "chains", "n_atoms"]
SPLIT_COLUMNS = ["chain_n_res", "chain_mean_b"]  # split mode only
CIF_COLUMNS = ["cif_ids", "cif_label_chains"]  # --out-format cif only


class Extracted(NamedTuple):
    st: gemmi.Structure
    out_ids: list[str]
    n_res: int
    n_atoms: int
    cif_ids: str | None
    chain_n_res: dict[str, int] | None = None  # split mode only
    chain_mean_b: dict[str, float] | None = None
    stripped: Counter | None = None  # default strip: residues with backbone atoms removed
    promoted: tuple[str, ...] = ()  # protonation-named residues kept outside the polymer run


def polymer_first(items: list, residue_of) -> list:
    """Stable partition, polymer before ligands/waters (CIF output only: gemmi types a
    residue as polymer only inside the chain's leading polymer run)."""
    poly = [x for x in items if is_polymer_member(residue_of(x))]
    return poly + [x for x in items if not is_polymer_member(residue_of(x))]


# --- extracting ----------------------------------------------------------------


def _no_residues(chain_id: str, src: Path, strip_het: bool) -> ValueError:
    hint = " after stripping HETATM/ligands/waters (--keep-het)" if strip_het else ""
    return ValueError(f"chain {chain_id} of {src.name} has no residues{hint}")


def _promoted(out_st: gemmi.Structure) -> tuple[str, ...]:
    """Protonation-named residues kept although gemmi would not type them as polymer
    (outside the polymer run, e.g. after TER) or they lack N, CA or C. Probed on a copy,
    before the CIF path forces them to polymer."""
    probe = out_st.clone()
    probe.setup_entities()
    return tuple(
        f"{res.name} {chain.name}{res.seqid.num}{res.seqid.icode.strip()}"
        for chain in probe[0]
        for res in chain
        if res.name in PROTONATION_NAMES
        and (res.entity_type != gemmi.EntityType.Polymer or not {"N", "CA", "C"} <= {a.name for a in res})
    )


def _finish(
    src: Path, st: gemmi.Structure, model: gemmi.Model, cif: bool, rewritten: set[str]
) -> tuple[gemmi.Structure, str | None, tuple[str, ...]]:
    out_st = gemmi.Structure()
    out_st.name = src.stem
    out_st.spacegroup_hm = st.spacegroup_hm
    out_st.cell = st.cell
    out_st.add_model(model)
    promoted = _promoted(out_st)
    if not cif:
        out_st.setup_entities()
        return out_st, None, promoted
    import chainsel_cif

    cif_ids = chainsel_cif.finish_entities(out_st, st, rewritten, is_polymer_member)
    return out_st, cif_ids, promoted


def extract(
    src: Path,
    groups: list[chainsel_spec.Group],
    strip_het: bool,
    renumber: bool,
    starts: chainsel_spec.Starts,
    cif: bool,
) -> Extracted:
    """Chains/merge mode. Raises on an absent or empty chain, a segment whose length
    contradicts its --renumber-from range, or a merged chain with repeated numbers."""
    st = load_structure(
        src, [chain for sources, _ in groups for chain in sources], strip_het
    )
    model = st[0]
    present = [chain.name for chain in model]
    out_model = gemmi.Model(1)
    out_ids: list[str] = []
    n_res = n_atoms = 0
    rewritten: set[str] = set()  # output chains whose source mmCIF ids cannot be kept

    for sources, out_id in groups:
        out_chain = gemmi.Chain(out_id)
        items: list[tuple[int, gemmi.Residue, int | None]] = []
        for chain_id in sources:
            if chain_id not in present:
                raise ValueError(
                    f"chain {chain_id} not in {src.name} (have: {','.join(present)})"
                )
            residues = chain_residues(model, chain_id, strip_het)
            if not residues:
                raise _no_residues(chain_id, src, strip_het)
            first = None
            if starts:
                first, last = starts[chain_id]
                if last and len(residues) != last - first + 1:
                    raise ValueError(
                        f"chain {chain_id} of {src.name} has {len(residues)} "
                        f"residues but --renumber-from says {first}-{last} "
                        f"({last - first + 1})"
                    )
            # Written in the order the entry lists its sources, never re-sorted.
            items.extend((i, res, first) for i, res in enumerate(residues))
            n_res += len(residues)

        if cif:
            items = polymer_first(items, lambda item: item[1])
        for i, res, first in items:
            copy = res.clone()
            if first is not None:
                copy.seqid = gemmi.SeqId(first + i, " ")
            elif renumber:  # continuous across a merge seam
                copy.seqid = gemmi.SeqId(len(out_chain) + 1, " ")
            out_chain.add_residue(copy)
            n_atoms += len(copy)

        if len(sources) > 1:
            check_unique_numbering(out_chain, sources, src)
        if len(sources) > 1 or sources[0] != out_id:  # merged or renamed
            rewritten.add(out_id)
        out_model.add_chain(out_chain)
        out_ids.append(out_id)

    if n_res == 0:
        raise ValueError(f"nothing extracted from {src.name}")
    out_st, cif_ids, promoted = _finish(src, st, out_model, cif, rewritten)
    stripped = stripped_backbone(model, [c for sources, _ in groups for c in sources]) if strip_het else None
    return Extracted(out_st, out_ids, n_res, n_atoms, cif_ids, stripped=stripped, promoted=promoted)


def check_unique_numbering(chain: gemmi.Chain, sources: list[str], src: Path) -> None:
    """A merged chain must not repeat a (number, insertion code): consumers that index
    residues by number would silently lose some."""
    keys = [f"{res.seqid.num}{str(res.seqid.icode).strip()}" for res in chain]
    seen: set[str] = set()
    dups: list[str] = []
    for key in keys:
        if key in seen and key not in dups:
            dups.append(key)
        seen.add(key)
    if dups:
        shown = ",".join(dups[:5]) + ("..." if len(dups) > 5 else "")
        raise ValueError(
            f"merged chain {chain.name} of {src.name} ({'+'.join(sources)}) has "
            f"duplicate residue numbers ({shown}): the segments carry independent "
            f"numbering. Pass --renumber (1..N across the merged chain) or "
            f"--renumber-from '<chain>:<first>[-<last>],...' (auth numbering per segment)"
        )


def extract_split(
    src: Path, splits: list[chainsel_spec.Split], strip_het: bool, cif: bool
) -> Extracted:
    """Split mode: cut source chains into segments by 1-based position, one output
    chain per segment, written in ascending ID order and renumbered 1..N.

    Raises on an absent or empty source chain, a residue left without atoms, or
    segments that do not end exactly at the chain's residue count (the checksum).
    """
    st = load_structure_positional(src)
    model = st[0]
    present = [chain.name for chain in model]

    cut: dict[str, list[gemmi.Residue]] = {}
    for chain_id, segments in splits:
        if chain_id not in present:
            raise ValueError(
                f"chain {chain_id} not in {src.name} (have: {','.join(present)})"
            )
        residues = chain_residues(model, chain_id, strip_het)
        if not residues:
            raise _no_residues(chain_id, src, strip_het)
        hollow = [i + 1 for i, res in enumerate(residues) if len(res) == 0]
        if hollow:
            raise ValueError(
                f"chain {chain_id} of {src.name} has residue(s) with no atoms left "
                f"after dropping hydrogens/alternative conformations, at "
                f"position(s) {','.join(map(str, hollow[:5]))}"
                f"{'...' if len(hollow) > 5 else ''}"
            )
        covered = segments[-1][1]
        if covered != len(residues):
            shown = "+".join(f"{a}-{b}>{o}" for a, b, o in segments)
            raise ValueError(
                f"chain {chain_id} of {src.name} has {len(residues)} residues but "
                f"--split '{chain_id}:{shown}' covers {covered}"
            )
        for first, last, out_id in segments:
            cut[out_id] = residues[first - 1 : last]

    out_model = gemmi.Model(1)
    out_ids = sorted(cut)
    n_res = n_atoms = 0
    chain_n_res: dict[str, int] = {}
    chain_mean_b: dict[str, float] = {}
    for out_id in out_ids:
        out_chain = gemmi.Chain(out_id)
        b_sum, b_n = 0.0, 0
        segment = polymer_first(cut[out_id], lambda res: res) if cif else cut[out_id]
        for i, res in enumerate(segment):
            copy = res.clone()
            copy.seqid = gemmi.SeqId(i + 1, " ")
            copy.subchain = ""  # a clone keeps the source's ids, wrong for a cut
            copy.entity_id = ""
            out_chain.add_residue(copy)
            for atom in copy:
                b_sum += atom.b_iso
                b_n += 1
        if b_n == 0:
            raise ValueError(f"output chain {out_id} of {src.name} has no atoms")
        out_model.add_chain(out_chain)
        chain_n_res[out_id] = len(cut[out_id])
        chain_mean_b[out_id] = b_sum / b_n
        n_res += len(cut[out_id])
        n_atoms += b_n

    out_st, cif_ids, promoted = _finish(src, st, out_model, cif, set(out_ids))
    stripped = stripped_backbone(model, [chain_id for chain_id, _ in splits]) if strip_het else None
    return Extracted(out_st, out_ids, n_res, n_atoms, cif_ids, chain_n_res, chain_mean_b, stripped, promoted)


# --- writing -------------------------------------------------------------------


def write_structure(src: Path, out: Path, out_format: str, ex: Extracted) -> str | None:
    """Write the structure; for a CIF, read it back and return cif_label_chains."""
    out.parent.mkdir(parents=True, exist_ok=True)
    if out_format != "cif":
        ex.st.write_pdb(str(out))
        return None
    import chainsel_cif

    assert ex.cif_ids is not None
    return chainsel_cif.write_cif(
        ex.st, out, src, is_cif(src), ex.cif_ids, ex.out_ids, ex.n_res, ex.n_atoms
    )


def per_chain(values: dict, fmt: str = "{}") -> str:
    """{'A': 152, 'D': 60} -> 'A=152,D=60'."""
    return ",".join(f"{k}={fmt.format(v)}" for k, v in values.items())


def write_result(
    result_tsv: Path, name: str, status: str, path: str, metrics: dict, extra: list[str]
) -> None:
    """One-row TSV. A metric that does not apply is an empty cell (NA), never 0."""
    result_tsv.parent.mkdir(parents=True, exist_ok=True)
    with open(result_tsv, "w", newline="") as f:
        writer = csv.writer(f, delimiter="\t")
        writer.writerow(["name", "status", "path", *METRIC_COLUMNS, *extra])
        writer.writerow(
            [name, status, path]
            + ["" if metrics.get(c) is None else str(metrics[c]) for c in METRIC_COLUMNS + extra]
        )


class Design(NamedTuple):
    name: str
    src: Path
    chains: str
    split: str
    renumber_from: str


def read_task_file(path: Path) -> list[Design]:
    """name<TAB>src<TAB>chains<TAB>split<TAB>renumber-from per design."""
    designs = []
    for n, line in enumerate(path.read_text().splitlines(), 1):
        if not line.strip():
            continue
        fields = line.split("\t")
        if len(fields) != 5:
            raise ValueError(
                f"{path}: line {n} has {len(fields)} field(s), expected 5 "
                f"(name, src, chains, split, renumber-from)"
            )
        designs.append(Design(fields[0], Path(fields[1]), *fields[2:]))
    return designs


def one(d: Design, args: argparse.Namespace, out_dir: Path) -> None:
    """Write one design's structure and result TSV. Errors are recorded as data."""
    cif = args.out_format == "cif"
    split = bool(d.split.strip())
    extra = (SPLIT_COLUMNS if split else []) + (CIF_COLUMNS if cif else [])
    out = out_dir / f"{d.name}.{args.out_format}"
    result_tsv = out_dir / f"{d.name}.tsv"
    try:
        req = chainsel_spec.parse_request(
            d.chains, d.split, args.renumber, d.renumber_from, args.out_format
        )
        strip_het = not args.keep_het
        if split:
            ex = extract_split(d.src, req.splits, strip_het, cif)
        else:
            ex = extract(d.src, req.groups, strip_het, args.renumber, req.starts, cif)
        if ex.stripped:
            names = ", ".join(f"{n} x{c}" for n, c in sorted(ex.stripped.items()))
            print(
                f"{d.name}: stripped {sum(ex.stripped.values())} residue(s) with "
                f"backbone atoms outside the recognised set: {names}"
            )
        if ex.promoted:
            print(
                f"{d.name}: kept {len(ex.promoted)} residue(s) named like protonated amino "
                f"acids that sit outside the polymer run or lack backbone atoms: "
                f"{', '.join(ex.promoted)}"
            )
        label_chains = write_structure(d.src, out, args.out_format, ex)
        metrics = {
            "n_chains": len(ex.out_ids),
            "n_res": ex.n_res,
            "chains": ",".join(ex.out_ids),
            "n_atoms": ex.n_atoms,
            "cif_ids": ex.cif_ids,
            "cif_label_chains": label_chains,
        }
        if split:
            assert ex.chain_n_res is not None and ex.chain_mean_b is not None
            metrics["chain_n_res"] = per_chain(ex.chain_n_res)
            metrics["chain_mean_b"] = per_chain(ex.chain_mean_b, "{:.2f}")
        print(
            f"{d.name}: wrote {out.name} -- {metrics['n_chains']} chain(s) "
            f"{metrics['chains']}, {ex.n_res} residues, {ex.n_atoms} atoms"
            + (f", cif ids {ex.cif_ids}" if ex.cif_ids else "")
        )
        write_result(result_tsv, d.name, "OK", str(out), metrics, extra)
    except Exception as e:  # noqa: BLE001 - errors are recorded as data
        print(f"{d.name}: ERROR {e}", file=sys.stderr)
        try:  # a half-written file would be read downstream as complete
            out.unlink(missing_ok=True)
        except OSError:
            pass
        write_result(result_tsv, d.name, f"error: {e}", "", {}, extra)


def main() -> None:
    ap = argparse.ArgumentParser(description="Extract, rename, merge or cut chains.")
    ap.add_argument(
        "--task-file",
        type=Path,
        required=True,
        help="name<TAB>src<TAB>chains<TAB>split<TAB>renumber-from per design.",
    )
    ap.add_argument("--renumber", action="store_true")
    ap.add_argument("--keep-het", action="store_true")
    ap.add_argument("--out-format", choices=("pdb", "cif"), default="pdb")
    ap.add_argument("--out-dir", type=Path, required=True)
    args = ap.parse_args()
    print(f"gemmi {gemmi.__version__}")  # task log only

    for d in read_task_file(args.task_file):
        one(d, args, args.out_dir)


if __name__ == "__main__":
    main()
