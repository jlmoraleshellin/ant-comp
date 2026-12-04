#!/usr/bin/env python3
"""Point-mutation grammar, child naming and the per-child edit. Stdlib only: runs on a bare node, and the builder and collector import it."""

from __future__ import annotations

import argparse
import csv
import hashlib
import re
import string
import sys
from pathlib import Path
from typing import NamedTuple

STANDARD = "ACDEFGHIKLMNPQRSTVWY"
MAX_CHAINS = 26
MAX_NAME = 120
NAME_RE = re.compile(r"[A-Za-z0-9][A-Za-z0-9._-]*")
ISLAND_RE = re.compile(r"\{[^}]*\}")
# '@' stands for one whole {expr} island while a template is checked; a position is an integer or '@'.
# CHAINS is a run of distinct letters ("ABCD:H45A" = one entry per chain), never a range: "A:C45A" is chain A, wild type C.
ENTRY_RE = re.compile(r"(?:([A-Z]+):)?([A-Z])?([1-9][0-9]*|@)([A-Z])")
COLUMNS = ["name", "parent", "status", "sequence", "mutation", "chains", "from_aa", "to_aa",
           "n_positions", "n_wt_checked", "wt_found", "n_wt_mismatch", "n_diff", "n_chains", "len_total"]


class MutError(ValueError):
    """A row-level failure: becomes ``error: <message>``."""


class Refused(MutError):
    """An edit that did not apply; carries what the check found, for the trust columns."""

    def __init__(self, message, found, n_mismatch):
        super().__init__(message)
        self.found, self.n_mismatch = found, n_mismatch


class Entry(NamedTuple):
    chain: str
    wt: str | None  # None: no wild-type letter given, nothing is checked
    pos: int  # 0 only in a template, for an unresolved island
    new: str

    @property
    def token(self) -> str:
        return f"{self.chain}{self.wt or ''}{self.pos}{self.new}"

    @property
    def text(self) -> str:
        return f"{self.chain}:{self.wt or ''}{self.pos}{self.new}"


def parse_entries(text: str, n_segments: int | None = None) -> list[Entry]:
    """Entries sorted by (chain, position). ``n_segments=None`` checks a template (islands allowed,
    bare = chain A); otherwise ``text`` is literal and a bare entry needs a one-chain input."""
    if "@" in text or re.search(r"[\t\r\n]", text):
        raise MutError(f"--mut {text!r} contains '@', a tab or a newline")
    masked = ISLAND_RE.sub("@", text)
    parts = [p.strip() for p in masked.split(",")]
    if any(p == "" for p in parts):
        raise MutError(f"--mut {text!r} is empty or has an empty entry (leading, trailing or doubled ',')")
    entries = []
    for raw in parts:
        m = ENTRY_RE.fullmatch(raw)
        if not m:
            hint = (" (letters are uppercase only)" if re.search(r"[a-z]", raw) else
                    " (the position must be a positive integer without sign or leading zero)"
                    if re.search(r"[A-Z]-\d|[A-Z]0\d*[A-Z]?", raw) else "")
            raise MutError(f"malformed entry {raw!r} in --mut {text!r}: expected [CHAIN:]<WT><POS><NEW>, e.g. 'B:H45A'{hint}")
        chains, wt, pos, new = m.groups()
        for what, letter in (("wild-type", wt), ("new", new)):
            if letter is not None and letter not in STANDARD:
                raise MutError(f"entry {raw!r}: {what} residue {letter!r} is not one of the 20 standard uppercase codes {STANDARD}")
        if wt == new:
            raise MutError(f"entry {raw!r} mutates {wt} to the same residue {new}")
        if chains is None:
            if n_segments not in (None, 1):
                raise MutError(f"entry {raw!r} names no chain but the input has {n_segments} chains: write the chain, e.g. 'A:{raw}'")
            chains = "A"
        if len(set(chains)) != len(chains):
            raise MutError(f"entry {raw!r} repeats a chain letter")
        if pos == "@" and n_segments is not None:
            raise MutError(f"entry {raw!r} still carries an unresolved island")
        entries += [Entry(c, wt, 0 if pos == "@" else int(pos), new) for c in chains]
    placed = [(e.chain, e.pos) for e in entries if e.pos]
    if len(set(placed)) != len(placed):
        raise MutError(f"--mut {text!r} names a chain and position twice: one child cannot carry two mutations at one position")
    return sorted(entries, key=lambda e: (e.chain, e.pos))


def canonical(entries: list[Entry]) -> str:
    """The form of the ``mutation`` column; it feeds back into ``--mut``."""
    return ",".join(e.text for e in entries)


def child_name(parent: str, entries: list[Entry]) -> str:
    name = parent + "_" + "-".join(e.token for e in entries)
    if len(name) > MAX_NAME:
        name = f"{parent}_m{len(entries)}-{hashlib.sha1(canonical(entries).encode()).hexdigest()[:8]}"
    return name


def stub_name(parent: str, raw_mut: str) -> str:
    """Name of a row whose ``--mut`` could not become entries; stable under rerun, never a real token."""
    return f"{parent}_err-{hashlib.sha1(raw_mut.encode()).hexdigest()[:8]}"


def split_sequence(sequence: str) -> list[str]:
    segments = sequence.split("/")
    if sequence == "" or "" in segments:
        raise MutError("blank input sequence or an empty chain (leading, trailing or doubled '/')")
    if len(segments) > MAX_CHAINS:
        raise MutError(f"{len(segments)} chains exceeds the {MAX_CHAINS}-chain ceiling (chains map positionally onto A-Z)")
    for i, seg in enumerate(segments):
        if bad := sorted({c for c in seg if c not in STANDARD}):
            raise MutError(f"invalid residue(s) {''.join(bad)!r} in input chain {string.ascii_uppercase[i]} (only the 20 standard uppercase codes)")
    return segments


def apply(sequence: str, entries: list[Entry]) -> dict:
    """Check every entry (chain exists, position inside the chain, wild type matches), then edit.
    ``Refused`` names every offending entry; ``found`` has '?' where an entry cannot be looked up."""
    segments = split_sequence(sequence)
    found, problems, n_mismatch = [], [], 0  # wild type given: checked; omitted: found only recorded, and a residue already NEW is a no-op
    for e in entries:
        i = string.ascii_uppercase.index(e.chain)
        if i >= len(segments):
            problems.append(f"chain {e.chain} is beyond the {len(segments)} chain(s) of the input (chains map positionally: A = first segment)")
        elif e.pos > len(segments[i]):
            problems.append(f"chain {e.chain} position {e.pos} is beyond the chain's length {len(segments[i])} (positions are 1-based indices along the chain's own string)")
        else:
            here = segments[i][e.pos - 1]
            found.append(here)
            if e.wt is not None and here != e.wt:
                n_mismatch += 1
                problems.append(f"chain {e.chain} position {e.pos}: expected {e.wt}, found {here} (wrong numbering frame, wrong chain or wrong sequence column?)")
            continue
        found.append("?")
    if problems:  # a mismatch count is a measurement only when every entry could be looked up
        raise Refused("; ".join(problems), found, None if "?" in found else n_mismatch)
    for e in entries:
        i = string.ascii_uppercase.index(e.chain)
        segments[i] = segments[i][: e.pos - 1] + e.new + segments[i][e.pos:]
    new = "/".join(segments)
    n_diff = sum(a != b for a, b in zip(sequence, new))
    expected = sum(f != e.new for f, e in zip(found, entries))
    if len(new) != len(sequence) or n_diff != expected:
        raise MutError(f"internal check failed: {n_diff} differing position(s), expected {expected}")
    return {"sequence": new, "wt_found": found, "n_diff": n_diff}


def run_line(line: str) -> dict:
    """One task line ``child, parent, sequence, submit_error, mut`` -> the result row. The builder runs
    it too, to preview which rows will be errors. ``mut`` has its islands resolved (or is the raw
    template when ``submit_error`` is set)."""
    fields = line.rstrip("\n").split("\t")
    if len(fields) != 5:
        raise MutError(f"malformed task line: {len(fields)} fields, expected 5")
    child, parent, sequence, submit_error, mut = fields
    sequence = sequence.strip()
    row: dict = {"name": child, "parent": parent}
    try:
        if submit_error:
            raise MutError(submit_error)
        entries = parse_entries(mut, sequence.count("/") + 1)
        row.update(mutation=canonical(entries), chains=",".join(e.chain for e in entries),
                   from_aa=",".join(e.wt or "?" for e in entries), to_aa=",".join(e.new for e in entries),
                   n_positions=len(entries), n_wt_checked=sum(e.wt is not None for e in entries))
        try:
            segments = split_sequence(sequence)
            row.update(n_chains=len(segments), len_total=sum(map(len, segments)))
        except MutError:
            pass  # apply() raises the same error as the row's status
        done = apply(sequence, entries)
        found = ",".join(done["wt_found"])  # the residue actually replaced, also where no wild type was given
        row.update(sequence=done["sequence"], from_aa=found, wt_found=found, n_wt_mismatch=0, n_diff=done["n_diff"])
        row["status"] = "OK"
    except Refused as exc:
        row.update(wt_found=",".join(exc.found), n_wt_mismatch=exc.n_mismatch, status="error: " + _clean(exc))
    except MutError as exc:
        row["status"] = "error: " + _clean(exc)
    return row


def _clean(text) -> str:
    """One line, no tabs, bounded: a status must not break the TSV."""
    text = " ".join(str(text).split())
    return text if len(text) <= 300 else text[:297] + "..."


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--line", required=True)
    parser.add_argument("--out-dir", required=True)
    args = parser.parse_args()
    name = args.line.split("\t", 1)[0]
    try:
        row = run_line(args.line)
    except Exception as exc:  # any failure, a bug included, must land as data, never as a lost row
        row = {"name": name, "status": "error: " + _clean(exc if isinstance(exc, MutError) else f"unexpected {exc!r}")}
    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    with open(out_dir / f"{name}.tsv", "w", newline="") as fh:
        writer = csv.writer(fh, delimiter="\t", lineterminator="\n")
        writer.writerow(COLUMNS)
        writer.writerow(["" if row.get(c) is None else row[c] for c in COLUMNS])
    print(f"{name}: {row['status']}", file=sys.stdout if row["status"] == "OK" else sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
