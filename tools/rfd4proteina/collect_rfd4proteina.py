#!/usr/bin/env python3
"""Collect RFD4-Proteina generations into a child table, one row per generated design.

Targets the prosapia dev API at 08b84ba. The driver (``base_collect.by_design``) walks
``<leaf>/.submissions/<NN>`` newest first and rebinds ``ctx.out_dir`` to each, so this
collector only ever looks inside the ONE submission it is handed; a design the handed
submission did not run emits nothing and falls through to an older one. The bookkeeping
is read from ``<submission>/.rfd4proteina.json``; a leaf written before submission dirs
is read from the leaf's own ``.meta.json``.

Columns are what the tool produced: the structure columns, ``n_preserved_found`` /
``src_map`` / ``renumber_offset`` and ``cif_path``. An error row carries every column as
NA (``cif_path`` where a file exists), never 0.
"""

import json
from pathlib import Path
from typing import Any, Iterable, NamedTuple

import pandas as pd

from prosapia.core import Collected, CollectCtx, CollectEach, DesignCtx

TASKS_DIRNAME = "tasks"
SAMPLES_SUBPATH = ("out", "inference_samples")
GENERATED_SUFFIX = "_generated.cif"
COMPRESSED_SUFFIX = "_generated.cif.zst"
# Written by run_rfd4proteina.py into the submission dir. Must equal its
# SUBMISSION_META_NAME (no shared import: the two modules are loaded independently).
SUBMISSION_META_NAME = ".rfd4proteina.json"
LEAF_META_NAME = ".meta.json"

# The error-row builder fills this exact list with NA, so a column added to the happy
# path and forgotten here would be silently dropped from every error row.
# Every numeric column is a count or an identifier with no "better" direction.
SOURCE_COLUMNS = [
    "n_preserved_found",
    "src_map",
    "renumber_offset",
]
STRUCTURE_COLUMNS = [
    "designed_chain",
    "n_designed_chains",
    "designed_length",
    "designed_sequence",
    "designed_generated",
    "n_generated",
    "chains",
    "n_chains",
    "length",
    "sequence",
    "chain_types",
    "n_atoms",
]
# Where the model invented residues in the designed chain: ``n_generated_segments`` runs
# of consecutive generated residues, each as 1-based START / END positions along the chain
# in FILE ORDER (the frame ProteinMPNN's --fixed-positions and ringbuild use), written as
# ``seg<k>_start`` / ``seg<k>_end`` for k = 1..n_generated_segments and no further. Integers,
# so a downstream {expr} can use them. Those pairs are NOT in ALL_COLUMNS: how many there
# are differs per design, so a design with fewer segments simply has no cell for the higher
# k (an error row has none at all).
SEGMENT_COUNT_COLUMN = "n_generated_segments"
ALL_COLUMNS = SOURCE_COLUMNS + STRUCTURE_COLUMNS + [SEGMENT_COUNT_COLUMN, "cif_path"]

# The table round-trips through pd.read_csv with DEFAULT na_values
# (data_manager.py::read_frame_from_tsv), so any of these written as a literal string
# comes back as NaN and quietly fails an isin([...]) filter meant to keep those rows.
PANDAS_NA_STRINGS = frozenset(
    ["", "#N/A", "#N/A N/A", "#NA", "-1.#IND", "-1.#QNAN", "-NaN", "-nan", "1.#IND",
     "1.#QNAN", "<NA>", "N/A", "NA", "NULL", "NaN", "None", "n/a", "nan", "null"]
)

# A separator that occurs in no NA token makes every joined value of two or more parts
# safe BY CONSTRUCTION. "/" fails that test (N/A, n/a, #N/A) and chain ids N and A are
# ordinary, so the per-chain columns do not use it even though rfdiffusion3_length does.
CHAIN_SEP = ";"
LIST_SEP = ","
assert not ({"protein", "dna", "rna", "other"} & PANDAS_NA_STRINGS)
assert all(
    sep not in token for sep in (CHAIN_SEP, LIST_SEP) for token in PANDAS_NA_STRINGS
), "a join separator occurs inside a pandas NA token; joined values could read as NaN"
assert not any(
    f"{a}{sep}{b}" in PANDAS_NA_STRINGS
    for sep in (CHAIN_SEP, LIST_SEP)
    for a in "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789#<>-."
    for b in "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789#<>-."
)

_AA3 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q",
    "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K",
    "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W",
    "TYR": "Y", "VAL": "V", "MSE": "M", "SEC": "U", "PYL": "O",
}
_DNA = {"DA": "A", "DC": "C", "DG": "G", "DT": "T", "DU": "U"}
_RNA = {"A": "A", "C": "C", "G": "G", "U": "U", "I": "I"}
_UNKNOWN_RESIDUE = "X"
_BLANK_LABELS = ("", ".", "?")

_ATOM_SITE_FIELDS = [
    "label_asym_id",
    "label_comp_id",
    "label_seq_id",
    "?auth_asym_id",
    "?auth_seq_id",
    "?annotation_src-component_1_atom",
    "?label_atom_id",
]
_LABEL_CHAIN, _COMP, _LABEL_SEQ, _AUTH_CHAIN, _AUTH_SEQ, _SRC, _ATOM = range(7)
_NO_SEQ_ID = -1


class Residue(NamedTuple):
    seq: int
    comp: str
    src: str


# Upstream's SA_SRC labels (transforms/inference_annotations.py), read from the code
# rather than the docs: "<chain><res_id>" (A17) for a residue taken from the input,
# "<min>-<max>" (50-120) for one the model invented, "." for unassigned. So a GENERATED
# residue is any whose label is not of the preserved form -- a designed residue does not
# simply carry a blank label.
def _is_expandable_label(label: str) -> bool:
    parts = label.split("-")
    return len(parts) == 2 and parts[0].isdigit() and parts[1].isdigit()


def _split_preserved_label(label: str) -> tuple[str, int] | None:
    if label in _BLANK_LABELS or _is_expandable_label(label):
        return None
    alpha = 0
    while alpha < len(label) and label[alpha].isalpha():
        alpha += 1
    if alpha == 0:
        return None
    chain, number = label[:alpha], label[alpha:]
    try:
        return chain, int(number)
    except ValueError:
        return None


def _compact_ranges(numbers: list[int]) -> str:
    if not numbers:
        return ""
    runs: list[tuple[int, int]] = []
    start = prev = numbers[0]
    for number in numbers[1:]:
        if number == prev + 1:
            prev = number
            continue
        runs.append((start, prev))
        start = prev = number
    runs.append((start, prev))
    return ",".join(f"{a}" if a == b else f"{a}-{b}" for a, b in runs)


def _one_letter(comp: str) -> str:
    for table in (_AA3, _DNA, _RNA):
        if comp in table:
            return table[comp]
    return _UNKNOWN_RESIDUE


def _chain_type(comps: list[str]) -> str:
    if any(c in _AA3 for c in comps):
        return "protein"
    if any(c in _DNA for c in comps):
        return "dna"
    if any(c in _RNA for c in comps):
        return "rna"
    return "other"


def _parse_residues(cif: Path) -> tuple[list[str], dict[str, list[Residue]], int]:
    import gemmi

    block = gemmi.cif.read(str(cif)).sole_block()
    table = block.find("_atom_site.", _ATOM_SITE_FIELDS)
    if not len(table):
        raise ValueError("no _atom_site rows (or a missing label_* column)")

    def field(row, index: int) -> str:
        return "." if not row.has(index) else str(row[index]).strip().strip("'\"")

    chains: list[str] = []
    residues: dict[str, list[Residue]] = {}
    n_atoms = 0
    previous_key = None
    seen_atoms: set[str] = set()
    for row in table:
        n_atoms += 1
        comp, src, atom = field(row, _COMP), field(row, _SRC), field(row, _ATOM)
        # auth ids when present: that is what gemmi writes into the PDB behind
        # <leaf>_path, so designed_chain names the letter downstream tools will see.
        chain = field(row, _AUTH_CHAIN)
        if chain in _BLANK_LABELS:
            chain = field(row, _LABEL_CHAIN)
        raw_seq = field(row, _AUTH_SEQ)
        if raw_seq in _BLANK_LABELS:
            raw_seq = field(row, _LABEL_SEQ)
        try:
            seq = int(raw_seq)
        except ValueError:
            seq = _NO_SEQ_ID

        key = (chain, seq, comp)
        # A repeated atom name is what separates two ADJACENT non-polymer residues that
        # share chain, seq and comp -- two waters, or two copies of a ligand, which
        # carry label_seq_id "." and collapse onto the same sentinel seq.
        if key != previous_key or (atom and atom in seen_atoms):
            if chain not in residues:
                residues[chain] = []
                chains.append(chain)
            residues[chain].append(Residue(seq, comp, src))
            previous_key = key
            seen_atoms = {atom} if atom else set()
        else:
            seen_atoms.add(atom)
            if src not in _BLANK_LABELS and residues[chain][-1].src in _BLANK_LABELS:
                residues[chain][-1] = residues[chain][-1]._replace(src=src)
    return chains, residues, n_atoms


def _preserved_in(chain_residues: list[Residue]) -> list[tuple[int, tuple[str, int]]]:
    """``[(output residue number, (source chain, source residue number)), ...]``."""
    labels = [_split_preserved_label(r.src) for r in chain_residues]
    return [
        (residue.seq, label)
        for residue, label in zip(chain_residues, labels)
        if label
    ]


def _generated_segments(chain_residues: list[Residue]) -> list[tuple[int, int]]:
    """``[(start, end), ...]``: 1-based runs of consecutive generated residues, file order.

    A residue is generated when its source label is not of the preserved form, the same
    rule ``_designed_chains`` counts with. Positions are the residue's place along the
    chain in the file, not its residue number.
    """
    runs: list[tuple[int, int]] = []
    start: int | None = None
    for position, residue in enumerate(chain_residues, start=1):
        if _split_preserved_label(residue.src):
            if start is not None:
                runs.append((start, position - 1))
                start = None
        elif start is None:
            start = position
    if start is not None:
        runs.append((start, len(chain_residues)))
    return runs


def _designed_chains(
    chains: list[str], residues: dict[str, list[Residue]]
) -> tuple[dict[str, Any], list[str], dict[str, int]]:
    """Which chains the model invented residues in, and how many in each.

    A chain counts as designed when it holds at least one GENERATED residue, not when
    it holds no preserved one: a motif scaffold carries both.
    """
    designed: list[str] = []
    generated_per_chain: dict[str, int] = {}
    for chain in chains:
        n_generated = len(residues[chain]) - len(_preserved_in(residues[chain]))
        generated_per_chain[chain] = n_generated
        if n_generated:
            designed.append(chain)
    columns = {
        "n_generated": sum(generated_per_chain.values()),
        "designed_chain": LIST_SEP.join(designed) or pd.NA,
        "n_designed_chains": len(designed),
    }
    return columns, designed, generated_per_chain


def _source_mapping(
    chains: list[str], residues: dict[str, list[Residue]]
) -> dict[str, Any]:
    """The source LABELS the output carries, and the offset from them to its own numbers.

    These columns report what is written in the file's ``SA_SRC`` annotation. They do
    not promise input residue numbers. Reading `rfd4-proteina==0.0.3`,
    ``contig_spec.py::_build_run_preserved_atoms`` renumbers each preserved segment from
    1 per chain-run and ``AddSrcComponentAnnotation`` builds the label from that
    renumbered id, which would make a label a SLOT in the assembled design rather than a
    residue of the input. That reading has never been confirmed on a real output.
    """
    preserved_found = 0
    src_map_parts: list[str] = []
    offset_parts: list[str] = []
    for chain in chains:
        preserved = _preserved_in(residues[chain])
        if not preserved:
            continue
        preserved_found += len(preserved)
        by_source_chain: dict[str, list[int]] = {}
        offsets: set[int] = set()
        for out_seq, (src_chain, src_seq) in preserved:
            by_source_chain.setdefault(src_chain, []).append(src_seq)
            offsets.add(src_seq - out_seq)
        ranges = CHAIN_SEP.join(
            f"{c}{_compact_ranges(sorted(v))}" for c, v in sorted(by_source_chain.items())
        )
        src_map_parts.append(f"{chain}={ranges}")
        offset_parts.append(
            f"{chain}:{next(iter(offsets)):+d}" if len(offsets) == 1 else f"{chain}:nonlinear"
        )
    return {
        "n_preserved_found": preserved_found,
        "src_map": LIST_SEP.join(src_map_parts) or pd.NA,
        "renumber_offset": LIST_SEP.join(offset_parts) or pd.NA,
    }


def _read_generated(cif: Path) -> dict[str, Any]:
    # Plain gemmi on the raw _atom_site loop. Reading these annotations through
    # atomworks instead would need `import rfproteina.conditions` BEFORE
    # `atomworks.io.parse`, or every annotation column is silently dropped.
    chains, residues, n_atoms = _parse_residues(cif)
    data, designed, generated_per_chain = _designed_chains(chains, residues)
    data.update(_source_mapping(chains, residues))

    lengths = [len(residues[c]) for c in chains]
    sequences = ["".join(_one_letter(r.comp) for r in residues[c]) for c in chains]
    types = [_chain_type([r.comp for r in residues[c]]) for c in chains]
    data.update(
        {
            "chains": CHAIN_SEP.join(chains),
            "n_chains": len(chains),
            "length": CHAIN_SEP.join(map(str, lengths)),
            "sequence": CHAIN_SEP.join(sequences),
            "chain_types": CHAIN_SEP.join(types),
            "n_atoms": n_atoms,
        }
    )

    if len(designed) == 1:
        # The WHOLE chain, which is what a predictor folds; designed_generated is the
        # invented part, smaller by the motif length for a scaffold.
        index = chains.index(designed[0])
        data["designed_length"] = lengths[index]
        data["designed_sequence"] = sequences[index]
        data["designed_generated"] = generated_per_chain[designed[0]]
        segments = _generated_segments(residues[designed[0]])
        data[SEGMENT_COUNT_COLUMN] = len(segments)
        for k, (start, end) in enumerate(segments, start=1):
            data[f"seg{k}_start"] = start
            data[f"seg{k}_end"] = end
    else:
        # Zero or several designed chains: there is no single binder sequence to hand
        # to mkcomplex, and picking one would be worse than saying nothing.
        data["designed_length"] = pd.NA
        data["designed_sequence"] = pd.NA
        data["designed_generated"] = pd.NA
        data[SEGMENT_COUNT_COLUMN] = pd.NA
    return data


def _write_pdb(cif: Path) -> Path:
    # Deliberately not prosapia.utils.ensure_pdb: its cache is keyed by SOURCE PATH, so
    # a CIF rewritten at the same path would get the PREVIOUS PDB. Writing beside the
    # CIF avoids the cache.
    import gemmi

    destination = cif.with_name(cif.name[: -len(".cif")] + ".pdb")
    structure = gemmi.read_structure(str(cif))
    structure.setup_entities()
    structure.write_pdb(str(destination))
    return destination


def _count_pdb_atoms_or_report_zero(pdb: Path, design: str) -> int:
    # gemmi writes an EMPTY pdb (CRYST1 + END), with no error, when the source loop
    # lacks a column it needs. Count rather than trust.
    #
    # UnicodeDecodeError as well as OSError: read_text() decodes, and this runs
    # OUTSIDE design_row's try blocks, so an escaping exception would abort the whole
    # collect with not one row written -- the failure the _write_pdb guard exists to
    # prevent. An unreadable file counts as zero atoms and the row degrades.
    try:
        return sum(
            1
            for line in pdb.read_text().splitlines()
            if line.startswith(("ATOM  ", "HETATM"))
        )
    except (OSError, UnicodeDecodeError) as exc:
        print(f"{design}: {pdb.name} unreadable after conversion: {exc}")
        return 0


def _read_json(path: Path) -> dict:
    if not path.is_file():
        return {}
    try:
        data = json.loads(path.read_text())
    except (ValueError, OSError):
        return {}
    return data if isinstance(data, dict) else {}


def _tasks_root(ctx: CollectCtx, meta: dict) -> Path:
    recorded = meta.get("tasks_root")
    if recorded and Path(str(recorded)).is_dir():
        return Path(str(recorded))
    return ctx.out_dir / TASKS_DIRNAME  # a run_dir moved between filesystems


def _submission_meta(ctx: CollectCtx) -> dict:
    """This submission's bookkeeping.

    ``<submission>/.rfd4proteina.json`` is what the run writes (the leaf-wide
    ``.meta.json`` is merged across submissions, so its ``tasks``/``rows`` would only
    ever describe the newest one). A leaf written before submission dirs has no
    submission dir at all -- the driver hands the LEAF as ``out_dir`` -- and its
    bookkeeping is in the leaf sidecar, so that is the fallback.
    """
    own = _read_json(ctx.out_dir / SUBMISSION_META_NAME)
    if own:
        return own
    if ctx.out_dir == ctx.leaf_dir:
        return _read_json(ctx.leaf_dir / LEAF_META_NAME)
    return {}


def _error_row(**known: Any) -> dict[str, Any]:
    # Nothing measurable: every column is NA, because a 0 would be a measurement a
    # filter could keep.
    row = {column: pd.NA for column in ALL_COLUMNS}
    row.update(known)
    return row


def _generated_files(samples: Path, key: str, suffix: str) -> list[Path]:
    """One key's generated files, never a sibling key's.

    ``<key>_*`` would let ``d_0`` collect ``d_0_1``'s designs as its own replicates --
    and those are exactly the row names this tool and rfd3 mint.
    """
    if not key or not samples.is_dir():
        return []
    found = []
    for path in sorted(samples.glob(f"{key}_[0-9]*/{key}_[0-9]*_generated{suffix}")):
        example_id = path.name[: -len(f"_generated{suffix}")]
        stem, _, replicate = example_id.rpartition("_")
        if stem == key and replicate.isdigit():
            found.append(path)
    return found


def collect_rfd4proteina(ctx: CollectCtx) -> CollectEach:
    # ONE submission. The driver rebinds ctx.out_dir per submission dir, newest first,
    # and calls this factory again for each; a design this submission did not run emits
    # nothing, which is how the driver is told to try an older one.
    meta = _submission_meta(ctx)
    tasks_root = _tasks_root(ctx, meta)
    tasks: dict[str, dict] = meta.get("tasks", {}) or {}
    rows_meta: dict[str, dict] = meta.get("rows", {}) or {}
    # A root run iterates the task groups it recorded; a child run iterates the PARENT
    # table's rows, each of which lives inside whichever shard task ran it.
    mode = str(meta.get("mode") or ("root" if ctx.parent_table is None else "child"))
    unit_word = "row" if mode == "child" else "task"
    submission = ctx.out_dir.name if ctx.out_dir != ctx.leaf_dir else "flat leaf"

    print(
        f"Collecting RFD4-Proteina designs (submission {submission}, {mode} run) from "
        f"{tasks_root}"
    )
    if not tasks_root.is_dir():
        print(f"  WARNING: {tasks_root} does not exist - nothing to collect")
    if not tasks:
        print(
            f"  WARNING: submission {submission} records no per-task metadata "
            f"({SUBMISSION_META_NAME} absent or empty). Nothing is collected FROM IT: "
            "every design falls through to an older submission, or is left alone. If "
            "this is the newest submission and it really ran, its sidecar was lost."
        )
    if mode == "child" and not rows_meta:
        print(
            f"  WARNING: submission {submission} is a child run but records no per-row "
            "metadata, so no row can be matched to a task. Every ready row is reported "
            "on the SKIPPED line and THIS SUBMISSION WILL PRODUCE NO ROWS AT ALL -- it "
            "will not mark anything missing or failed."
        )

    tally = {"expected": 0, "found": 0, "ok": 0, "error": 0, "empty_units": 0}
    per_task: dict[str, dict[str, int]] = {}
    not_submitted: list[str] = []
    units = [str(n) for n in ctx.ready.index]

    def locate(name: str) -> tuple[dict, list[Path], list[Path]]:
        if mode == "child":
            unit = dict(rows_meta.get(name, {}))
            samples = (tasks_root / str(unit.get("group", ""))).joinpath(*SAMPLES_SUBPATH)
            key = str(unit.get("design_key", ""))
            return (
                unit,
                _generated_files(samples, key, ".cif"),
                _generated_files(samples, key, ".cif.zst"),
            )
        unit = dict(tasks.get(name, {}))
        samples = (tasks_root / name).joinpath(*SAMPLES_SUBPATH)
        keys = unit.get("keys") or []
        if keys:
            cifs = [p for k in keys for p in _generated_files(samples, str(k), ".cif")]
            zsts = [p for k in keys for p in _generated_files(samples, str(k), ".cif.zst")]
            return unit, sorted(cifs), sorted(zsts)
        # Sidecar predating `keys`: the whole task dir, correct because a root task
        # only ever holds one key.
        cifs = sorted(samples.glob(f"*/*{GENERATED_SUFFIX}")) if samples.is_dir() else []
        zsts = sorted(samples.glob(f"*/*{COMPRESSED_SUFFIX}")) if samples.is_dir() else []
        return unit, cifs, zsts

    def design_row(cif: Path, design: str) -> tuple[Collected, bool]:
        example_id = cif.name[: -len(GENERATED_SUFFIX)]
        # _generated_files proved the id is `<this key>_<digits>`.
        replicate = example_id.rpartition("_")[2]
        name = f"{design}_{replicate}"
        error_data = _error_row(cif_path=str(cif))

        try:
            parsed = _read_generated(cif)
        except Exception as exc:
            print(f"{design}: ERROR - {cif.name} unreadable: {exc}")
            return Collected(
                name=name,
                parent=design,
                status=f"error: unreadable generated cif ({type(exc).__name__}: {exc})",
                data=error_data,
            ), True

        # collect_from_args saves the table once, at the end, so an exception escaping
        # here would abort the leaf with not one row written -- including rows already
        # computed. gemmi raises on structures it will not write (a multi-character
        # chain id has no PDB column).
        try:
            pdb = _write_pdb(cif)
        except Exception as exc:
            print(f"{design}: ERROR - {cif.name} could not be converted to PDB: {exc}")
            return Collected(
                name=name,
                parent=design,
                status=f"error: cif to pdb conversion failed ({type(exc).__name__}: {exc})",
                data=error_data,
            ), True

        if _count_pdb_atoms_or_report_zero(pdb, design) == 0:
            print(f"{design}: ERROR - {cif.name} converted to an EMPTY pdb")
            return Collected(
                name=name,
                parent=design,
                status="error: cif to pdb conversion produced no atoms",
                data=error_data,
            ), True

        return Collected(
            name=name,
            parent=design,
            path=str(pdb),
            status="OK",
            data={**parsed, "cif_path": str(cif)},
        ), False

    def was_submitted(name: str) -> bool:
        # CollectCtx.ready for a CREATE is every parent row with a present input column
        # (base_collect.py), NOT the rows THIS submission sent: rows dropped by -f/-w,
        # rows of another submission, and rows of an earlier one are all in it. Emitting
        # for those would invent phantom failures AND, worse under submission dirs, would
        # claim the design so the driver never consults the submission that really ran it.
        if mode == "child":
            return name in rows_meta
        if tasks:
            return name in tasks
        # No sidecar. A flat legacy leaf is the whole run, so it answers for everything;
        # a submission dir without one ran nothing this collector can attribute.
        return ctx.out_dir == ctx.leaf_dir

    def print_totals() -> None:
        for group in sorted(per_task):
            slot = per_task[group]
            flag = "" if slot["found"] == slot["expected"] else "   <-- MISMATCH"
            print(
                f"TASK {group}: {slot['found']} generated cif(s) against "
                f"{slot['expected']} expected{flag}"
            )
        submitted = len(units) - len(not_submitted)
        print(
            f"TOTAL (submission {submission}, {mode}): {tally['found']} generated cif(s) "
            f"found against {tally['expected']} expected across {submitted} submitted "
            f"{unit_word}(s); {tally['ok']} OK row(s), {tally['error']} error "
            f"row(s), {tally['empty_units']} {unit_word}(s) produced nothing"
        )
        if not_submitted:
            preview = ", ".join(not_submitted[:5])
            more = " ..." if len(not_submitted) > 5 else ""
            print(
                f"SKIPPED: {len(not_submitted)} of {len(units)} ready "
                f"{unit_word}(s) are not in submission {submission}'s sidecar and were "
                f"not collected here ({preview}{more}). That is expected when the run "
                "used -f/--filter or -w/--where, or when another submission ran them -- "
                "the driver consults the older submissions for those. It is NOT a "
                "failure and mints no rows."
            )

    def one(d: DesignCtx) -> Iterable[Collected]:
        if not was_submitted(str(d.name)):
            not_submitted.append(str(d.name))
            return

        unit, cifs, zsts = locate(d.name)
        expected = unit.get("n_replicates_task")
        n_expected = int(expected) if isinstance(expected, int) else 0
        tally["expected"] += n_expected
        tally["found"] += len(cifs)
        slot = per_task.setdefault(str(unit.get("group", d.name)), {"expected": 0, "found": 0})
        slot["expected"] += n_expected
        slot["found"] += len(cifs)

        if not cifs:
            tally["empty_units"] += 1
            tally["error"] += 1
            note = "" if not zsts else f" ({len(zsts)} compressed .cif.zst present instead)"
            print(f"{d.name}: ERROR - expected {expected} generated cif(s), found 0{note}")
            yield Collected(
                name=f"{d.name}_failed",
                parent=d.name,
                status=f"error: no generated structures (expected {expected}){note}",
                data=_error_row(),
            )
            return

        for cif in cifs:
            collected, is_error = design_row(cif, str(d.name))
            tally["error" if is_error else "ok"] += 1
            yield collected

        print(
            f"{d.name}: {len(cifs)} design(s) collected for this {unit_word}, expected "
            f"{expected} ({'match' if expected == len(cifs) else 'MISMATCH'})"
        )

    # The driver gives no end-of-submission signal, so the last design this submission
    # answers for prints its summary. "Last" is the last ready name the sidecar lists,
    # not the last ready name: the driver skips designs a NEWER submission already
    # answered, so keying on the table's last row would silently drop the summary.
    answered = [n for n in units if was_submitted(n)]
    last_answered = answered[-1] if answered else (units[-1] if units else None)
    if not answered:
        print(
            f"  submission {submission} lists none of the {len(units)} ready "
            f"{unit_word}(s); nothing is collected from it."
        )

    def each(d: DesignCtx) -> Iterable[Collected]:
        yield from one(d)
        if last_answered is not None and str(d.name) == last_answered:
            print_totals()

    return each
