"""Collect AtomiUM FASTA outputs into a child table, one row per designed sequence.

Lineage is ``<output_dir>/grp_<g>/seqs/<stem>.fa``: the submitter symlinks each input
as ``<design_name>.pdb``, so the FASTA stem IS the parent row (stamped ``parent_name``).

The FASTA is not ProteinMPNN's, so this does not share its parser::

    >_init_sequence, chains=D                  <- echo of the native input, skipped
    MKT...
    >gen_sample_0, temperature=0.1, seq_rec=0.43
    MRE...

The echo is recognised by the first comma-separated field (case-insensitive), so the
``chains=`` suffix and any further field are tolerated. There is no score column, and
``seq_rec`` is similarity to the INPUT sequence, not quality. ``sample`` recurs once
per ``--sampling-temp`` value, so rows are keyed by entry index (``<parent>_a<i>``)
and (``sample``, ``temperature``) identify a draw. Details:
``.claude/skills/atomium/SKILL.md``.

Which positions the designer was free to change: ``designed_chain``, ``n_designed_chains``,
``designed_length``, ``n_designed_segments`` and ``seg<k>_start`` / ``seg<k>_end`` (1-based,
inclusive runs of NOT-fixed positions along the designed chain), read from the task's jsonls;
a failure is NA plus ``designed_positions_error`` and a count line, never a failed row.
Details beside ``DesignedPositions`` below and in the skill.

Usage:
    sapia collect atomium outputs/<run> --table <the table the run reserved>
"""

import json
from pathlib import Path
from typing import Any, Dict, Iterable, Iterator, List, Tuple

import pandas as pd

from prosapia.core import (
    Collected,
    CollectCtx,
    CollectEach,
    DesignCtx,
)

# The header AtomiUM gives the native sequence it echoes first in every FASTA.
INIT_HEADER = "_init_sequence"

# Trailing ``key=value`` fields on a generated header.
HEADER_FIELDS: Dict[str, type] = {
    "temperature": float,
    "seq_rec": float,
}


def parse_atomium_header(header: str) -> Dict[str, Any]:
    """Parse ``gen_sample_0, temperature=0.1, seq_rec=0.43``; bad fields become NA."""
    out: Dict[str, Any] = {"sample": pd.NA}
    out.update({k: pd.NA for k in HEADER_FIELDS})
    for part in header.split(","):
        part = part.strip()
        if part.startswith("gen_sample_"):
            try:
                out["sample"] = int(part[len("gen_sample_") :])
            except ValueError:
                pass
            continue
        if "=" not in part:
            continue
        key, value = part.split("=", 1)
        key, value = key.strip(), value.strip()
        if key in HEADER_FIELDS:
            try:
                out[key] = HEADER_FIELDS[key](value)
            except ValueError:
                out[key] = pd.NA
    return out


def parse_fasta(fasta_path: Path) -> List[Tuple[str, str]]:
    entries: List[Tuple[str, str]] = []
    header = ""
    seq_lines: List[str] = []
    with open(fasta_path) as f:
        for line in f:
            line = line.strip()
            if line.startswith(">"):
                if header:
                    entries.append((header, "".join(seq_lines)))
                header = line[1:]
                seq_lines = []
            else:
                seq_lines.append(line)
    if header:
        entries.append((header, "".join(seq_lines)))
    return entries


# --- Which positions the designer was free to change (additive block; the same text sits
# in the atomium collector and in the proteinmpnn fork). Read from the jsonls the task ran
# on, next to seqs/: parsed_pdbs.jsonl (``name`` + one ``seq_chain_<X>`` per chain),
# assigned_pdbs.jsonl (``{name: [designed, fixed]}``), fixed_pdbs.jsonl (``{name: {chain:
# [1-based positions]}}``). Positions index the PARSED chain: the staged file's residues in
# file order, a numbering gap filled by ``-``; that is as long as the chain in the sampled
# sequence. "Designed" = not fixed = allowed to change (the sampled residue may equal the
# input). n_designed_segments runs of consecutive designed positions of the designed chain
# are written as seg<k>_start / seg<k>_end (1-based, inclusive, k = 1..n and no further, so
# they are in no column list and a design with fewer runs has no cell for a higher k).
# Designed chains with one length and one segment list (--symmetry): the first is
# designed_chain. Otherwise designed_chain is the comma-joined list, designed_length is NA
# unless the lengths agree, and the segment columns are NA. An error leaves all of them NA
# and says why in designed_positions_error; the row's other columns and status stand.
PARSED_JSONL = "parsed_pdbs.jsonl"
ASSIGNED_JSONL = "assigned_pdbs.jsonl"
FIXED_JSONL = "fixed_pdbs.jsonl"
SEGMENT_COUNT_COLUMN = "n_designed_segments"
ERROR_COLUMN = "designed_positions_error"
# The error-row builder (_na_designed) fills exactly these with NA.
DESIGNED_COLUMNS = ["designed_chain", "n_designed_chains", "designed_length", SEGMENT_COUNT_COLUMN]


def _jsonl_objects(path: Path) -> Iterator[dict]:
    with open(path) as f:
        for n, line in enumerate(f, start=1):
            if not line.strip():
                continue
            try:
                obj = json.loads(line)
            except json.JSONDecodeError as exc:
                raise ValueError(f"{path.name} line {n} is not JSON: {exc}")
            if not isinstance(obj, dict):
                raise ValueError(f"{path.name} line {n} is not a JSON object")
            yield obj


def _read_parsed(path: Path) -> Dict[str, Dict[str, int]]:
    """``{design: {chain: parsed length}}``, chains in the file's key order."""
    out: Dict[str, Dict[str, int]] = {}
    for obj in _jsonl_objects(path):
        name = obj.get("name")
        if not isinstance(name, str):
            raise ValueError(f"{path.name}: an object has no string 'name'")
        chains: Dict[str, int] = {}
        for key, value in obj.items():
            if key.startswith("seq_chain_"):
                if not isinstance(value, str) or not value:
                    raise ValueError(f"{path.name}: {name} {key} is not a sequence string")
                chains[key[len("seq_chain_") :]] = len(value)
        if not chains:
            raise ValueError(f"{path.name}: {name} has no seq_chain_<X> key")
        out[name] = chains
    return out


def _read_name_map(path: Path) -> Dict[str, Any]:
    merged: Dict[str, Any] = {}
    for obj in _jsonl_objects(path):
        merged.update(obj)
    return merged


def _read_expected(tasks_dir: Path) -> Dict[str, Tuple[str, str]]:
    """``{grp dir name: (chains, fixed_positions)}`` from the task sub-manifests.

    Fields 1-3 of every row are ``grp_dir  chains  fixed_positions`` in both tools. It is
    only used to tell "the run made no such jsonl" from "the jsonl is gone".
    """
    out: Dict[str, Tuple[str, str]] = {}
    if tasks_dir.is_dir():
        for tsv in sorted(tasks_dir.glob("*.tsv")):
            for line in tsv.read_text().splitlines():
                fields = line.split("\t")
                if len(fields) >= 3 and fields[0].strip():
                    out[Path(fields[0].strip()).name] = (fields[1].strip(), fields[2].strip())
    return out


def _runs(length: int, fixed: set) -> List[Tuple[int, int]]:
    """Inclusive 1-based runs of positions 1..length that are not in ``fixed``."""
    runs: List[Tuple[int, int]] = []
    start = None
    for pos in range(1, length + 1):
        if pos in fixed:
            if start is not None:
                runs.append((start, pos - 1))
                start = None
        elif start is None:
            start = pos
    if start is not None:
        runs.append((start, length))
    return runs


def _na_designed(error: str) -> Dict[str, Any]:
    data: Dict[str, Any] = {k: pd.NA for k in DESIGNED_COLUMNS}
    data[ERROR_COLUMN] = error
    return data


class DesignedPositions:
    """Reads the jsonls of one grp dir once and answers per design (errors cached too)."""

    def __init__(self, tasks_dir: Path) -> None:
        self._expected = _read_expected(tasks_dir)
        self._blocks: Dict[Tuple[Path, str], Any] = {}

    def _optional(self, path: Path, grp: Path, which: int, what: str) -> Dict[str, Any] | None:
        # A missing jsonl is legitimate only when the run was given no such flag.
        if path.is_file():
            return _read_name_map(path)
        expected = self._expected.get(grp.name)
        if expected is None:
            raise ValueError(f"{path.name} is missing and the task manifest is unreadable: cannot tell whether {what} were set")
        if expected[which]:
            raise ValueError(f"{path.name} is missing but the task manifest lists {what} {expected[which]!r}")
        return None

    def _compute(self, grp: Path, name: str) -> Tuple[Dict[str, Any], List[int]]:
        parsed_path = grp / PARSED_JSONL
        if not parsed_path.is_file():
            raise ValueError(f"{PARSED_JSONL} not found in {grp.name}")
        parsed = _read_parsed(parsed_path)
        if name not in parsed:
            raise ValueError(f"{name} is not in {grp.name}/{PARSED_JSONL}")
        lengths = parsed[name]
        assigned = self._optional(grp / ASSIGNED_JSONL, grp, 0, "chains to design")
        if assigned is None:
            designed = sorted(lengths)  # no chain list: every chain is designed
        else:
            entry = assigned.get(name)
            if not (isinstance(entry, list) and len(entry) == 2 and isinstance(entry[0], list)):
                raise ValueError(f"{ASSIGNED_JSONL}: {name} is not [[designed], [fixed]]: {entry!r}")
            designed = sorted(str(c) for c in entry[0])  # the designer sorts them too
        if not designed:
            raise ValueError(f"{name}: no designed chain")
        unknown = [c for c in designed if c not in lengths]
        if unknown:
            raise ValueError(f"designed chain(s) {unknown} are not chains of {name} ({sorted(lengths)})")
        fixed_map = self._optional(grp / FIXED_JSONL, grp, 1, "fixed positions")
        per_chain: List[Tuple[int, List[Tuple[int, int]]]] = []
        for chain in designed:
            length = lengths[chain]
            fixed: set = set()
            if fixed_map is not None:
                raw = (fixed_map.get(name) or {}).get(chain)
                if not isinstance(raw, list):
                    raise ValueError(f"{FIXED_JSONL}: no position list for {name} chain {chain}")
                # 0 or a negative index would silently pin a residue from the far end.
                if any(type(p) is not int or not 1 <= p <= length for p in raw):
                    raise ValueError(f"{FIXED_JSONL}: {name} chain {chain} holds positions outside 1..{length}")
                fixed = set(raw)
            per_chain.append((length, _runs(length, fixed)))
        data: Dict[str, Any] = {"n_designed_chains": len(designed), ERROR_COLUMN: ""}
        if all(entry == per_chain[0] for entry in per_chain):
            length, segments = per_chain[0]
            data["designed_chain"] = designed[0]
            data["designed_length"] = length
            data[SEGMENT_COUNT_COLUMN] = len(segments)
            for k, (start, end) in enumerate(segments, start=1):
                data[f"seg{k}_start"] = start
                data[f"seg{k}_end"] = end
        else:
            data["designed_chain"] = ",".join(designed)
            all_lengths = {length for length, _ in per_chain}
            data["designed_length"] = all_lengths.pop() if len(all_lengths) == 1 else pd.NA
            data[SEGMENT_COUNT_COLUMN] = pd.NA
        return data, [length for length, _ in per_chain]

    def columns(self, grp: Path, name: str, sequence: str) -> Dict[str, Any]:
        """The designed-position columns of one sampled sequence, or NA plus the reason."""
        key = (grp, name)
        if key not in self._blocks:
            try:
                self._blocks[key] = self._compute(grp, name)
            except Exception as exc:  # non-fatal: the row's other columns must survive
                text = str(exc) if isinstance(exc, ValueError) else f"{type(exc).__name__}: {exc}"
                self._blocks[key] = text
        block = self._blocks[key]
        if isinstance(block, str):
            return _na_designed(block)
        data, lengths = block
        # Independent of the jsonls: the sampled sequence is the designed chains only,
        # sorted by chain letter and joined by '/', so its pieces must have these lengths.
        got = [len(piece) for piece in sequence.split("/")]
        if got != lengths:
            return _na_designed(
                f"sampled sequence has chain lengths {got}, the parsed designed chains {lengths}"
            )
        return dict(data)


def collect_atomium(ctx: CollectCtx) -> CollectEach:
    """Per-parent collector: one child row ``<parent>_a<i>`` per sampled sequence."""
    # The staged input is symlinked as <design>.pdb: the FASTA stem is the parent row.
    fasta_by_parent: Dict[str, Path] = {}
    for subdir in sorted(p for p in ctx.out_dir.iterdir() if p.is_dir()):
        if subdir.name in ("atomium_logs", "atomium_tasks"):
            continue
        seqs_dir = subdir / "seqs"
        if not seqs_dir.is_dir():
            continue
        for fasta_path in seqs_dir.glob("*.fa"):
            fasta_by_parent[fasta_path.stem] = fasta_path

    # Designed positions (non-fatal): the jsonls the tasks ran on sit beside seqs/.
    designed = DesignedPositions(ctx.out_dir / "atomium_tasks")
    tally = {"rows": 0, "error": 0}
    present = [str(n) for n in ctx.ready.index if str(n) in fasta_by_parent]
    last = present[-1] if present else None  # no end signal from the driver: it prints the count

    def one(d: DesignCtx) -> Iterable[Collected]:
        fasta_path = fasta_by_parent.get(d.name)
        if fasta_path is None:
            print(f"{d.name}: no FASTA found (skipping)")
            return

        entries = parse_fasta(fasta_path)
        n_entries = len(entries)
        n_designed = 0

        for i, (header, sequence) in enumerate(entries):
            # Skip AtomiUM's echo of the native input sequence.
            if header.split(",", 1)[0].strip().casefold() == INIT_HEADER.casefold():
                continue
            n_designed += 1

            # Bare column names; the driver leaf-prefixes them.
            data: Dict[str, Any] = {"iteration": i, "sequence": sequence}
            data.update(parse_atomium_header(header))
            columns = designed.columns(fasta_path.parent.parent, d.name, sequence)
            data.update(columns)
            tally["rows"] += 1
            tally["error"] += bool(columns[ERROR_COLUMN])
            yield Collected(
                name=f"{d.name}_a{i}",
                parent=d.name,
                path=fasta_path,
                data=data,
            )

        if n_designed == 0:
            print(
                f"{d.name}: FASTA has {n_entries} entr(y/ies), "
                "none designed (skipping)"
            )

        if d.name == last:
            print(
                f"{tally['error']} of {tally['rows']} child rows carry a {ERROR_COLUMN} "
                f"(submission {ctx.out_dir.name})"
            )

    return one
