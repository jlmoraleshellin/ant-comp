#!/usr/bin/env python3
"""
One design's region replacement, written to ``<out_dir>/<name>.tsv``.

Pure string work with the standard library only (it must run on a bare node without
the prosapia venv, so no ``X | None`` annotations are evaluated and nothing is
imported from prosapia). ``from __future__ import annotations`` needs Python >= 3.7; on an
older ``python3`` the task dies at import and collects as ``error: worker crashed``. The manifest builder resolved the region to literal 1-based
``start:end`` spans and the chain mini-language to letters; this worker re-validates
both, because it is what reads the task line, and applies the edit.

Task line, tab-separated, in this order (the last field is never empty):
    name, sequence, chains, regions, expect_removed, submit_error, replacement

* ``chains``: comma-joined chain letters, e.g. ``A,B,C``; letter i maps to segment i of
  the ``/``-separated sequence (A = first).
* ``regions``: ``start:end`` spans joined by ``/``: ONE span (applied to every chain) or
  one per chain, index-parallel. Empty when the builder could not resolve the region.
* ``expect_removed``: the literal the cut must equal on every edited chain, or ``-`` when the
  check is OFF. An EMPTY field is a malformed line and an error row: off is never empty.
* ``submit_error``: a non-empty message the builder could not turn into a task
  (an unresolvable ``{expr}`` island, whitespace inside the sequence): the row becomes an
  error row carrying it.

Every failure is an ``error: ...`` status with exit code 0, so the array collects.
Columns that describe the EDIT (sequence, removed, chain_lens_after, len_after,
len_delta, n_edited) are empty on an error row, never 0. The columns that describe the
INPUT (n_chains, len_before, chain_lens_before) are filled as soon as the input has
parsed into valid chains, and the echoes of what was asked (chains, region,
replacement, expect_removed) are filled whenever the task line carried them, because they
diagnose the failure (expect_removed stays empty = NA when the check is off).
"""

from __future__ import annotations

import argparse
import csv
import re
import string
import sys
from pathlib import Path

# fullmatch, never match + '$' ('$' accepts a trailing newline).
AA_RE = re.compile(r"[ACDEFGHIKLMNPQRSTVWY]+")
# Task-line field meaning "no --expect-removed check" (kept in sync BY HAND with run_mutate.py's
# NO_EXPECT). An EMPTY field is refused as a malformed line, so off and empty never coincide.
NO_EXPECT = "-"
MAX_CHAINS = 26

RESULT_COLUMNS = [
    "name",
    "status",
    "sequence",
    "removed",
    "chain_lens_before",
    "chain_lens_after",
    "len_before",
    "len_after",
    "len_delta",
    "n_chains",
    "n_edited",
    "chains",
    "region",
    "replacement",
    "expect_removed",
]


class Refused(Exception):
    """A row-level failure: becomes ``error: <message>``, never a crash."""


def _clean(text: str, limit: int = 200) -> str:
    """One line, no tabs, bounded: a status must not break the TSV."""
    text = " ".join(str(text).split())
    return text if len(text) <= limit else text[: limit - 3] + "..."


def _head(text: str, n: int = 40) -> str:
    return text if len(text) <= n else text[:n] + "..."


def parse_spans(field: str) -> list[tuple[int, int]]:
    """``'49:95'`` or ``'49:95/50:96'`` -> ``[(49, 95), ...]`` (1-based, inclusive)."""
    spans = []
    for group in field.split("/"):
        parts = group.split(":")
        if len(parts) != 2 or not all(re.fullmatch(r"[0-9]+", p) for p in parts):
            raise Refused(f"malformed region span {group!r} in the task line")
        start, end = int(parts[0]), int(parts[1])
        if start < 1 or end < start:
            raise Refused(f"region span {group!r} must satisfy 1 <= start <= end")
        spans.append((start, end))
    return spans


def apply_edit(
    sequence: str,
    chains: list[str],
    spans: list[tuple[int, int]],
    replacement: str,
    expect_removed: str | None,
) -> dict:
    """The whole edit on one ``/`` complex; raises ``Refused`` with the reason."""
    if sequence == "":
        raise Refused("empty input sequence")
    segments = sequence.split("/")
    if any(s == "" for s in segments):
        raise Refused("input sequence has an empty chain (a leading, trailing or doubled '/')")
    for i, seg in enumerate(segments):
        if not AA_RE.fullmatch(seg):
            bad = sorted({c for c in seg if c not in "ACDEFGHIKLMNPQRSTVWY"})
            raise Refused(
                f"invalid residue(s) {''.join(bad)!r} in input chain "
                f"{string.ascii_uppercase[i] if i < MAX_CHAINS else i + 1} "
                f"(only the 20 standard uppercase one-letter codes)"
            )
    if len(segments) > MAX_CHAINS:
        raise Refused(
            f"{len(segments)} chains exceeds the {MAX_CHAINS}-chain ceiling: chains map "
            f"positionally onto A-Z downstream"
        )
    if not AA_RE.fullmatch(replacement):
        raise Refused("replacement is empty or has a non-standard residue")
    if expect_removed is not None and not AA_RE.fullmatch(expect_removed):
        raise Refused("--expect-removed has a non-standard residue")

    if len(set(chains)) != len(chains):
        raise Refused(f"chain list names a chain twice: {','.join(chains)}")
    index = []
    for letter in chains:
        if len(letter) != 1 or letter not in string.ascii_uppercase:
            raise Refused(f"chain {letter!r} is not a letter A-Z")
        i = string.ascii_uppercase.index(letter)
        if i >= len(segments):
            raise Refused(
                f"chain {letter} is beyond the {len(segments)} chain(s) of the input "
                f"(chain letters map positionally: A = first segment)"
            )
        index.append(i)
    if len(spans) not in (1, len(chains)):
        raise Refused(
            f"{len(spans)} region groups for {len(chains)} chains (give one, or one per chain)"
        )
    per_chain = spans * len(chains) if len(spans) == 1 else spans

    lens_before = [len(s) for s in segments]
    new_segments = list(segments)
    removed = []
    for letter, i, (start, end) in zip(chains, index, per_chain):
        seg = segments[i]
        if end > len(seg):
            raise Refused(
                f"region {start}:{end} lies outside chain {letter} (length {len(seg)}); "
                f"a region is never clipped"
            )
        cut = seg[start - 1 : end]
        if expect_removed is not None and cut != expect_removed:
            raise Refused(
                f"chain {letter} residues {start}:{end} are {_head(cut)!r} "
                f"({len(cut)} aa), not the expected {_head(expect_removed)!r} "
                f"({len(expect_removed)} aa): wrong numbering convention or wrong chain"
            )
        removed.append(cut)
        new_segments[i] = seg[: start - 1] + replacement + seg[end:]

    lens_after = [len(s) for s in new_segments]
    return {
        "sequence": "/".join(new_segments),
        "removed": "/".join(removed),
        "chain_lens_before": ",".join(map(str, lens_before)),
        "chain_lens_after": ",".join(map(str, lens_after)),
        "len_before": sum(lens_before),
        "len_after": sum(lens_after),
        "len_delta": sum(lens_after) - sum(lens_before),
        "n_chains": len(segments),
        "n_edited": len(chains),
    }


def _input_facts(sequence: str) -> dict:
    """Input-only columns, for an error row whose input was itself valid."""
    segments = sequence.split("/")
    if sequence == "" or any(not AA_RE.fullmatch(s) for s in segments) or len(segments) > MAX_CHAINS:
        return {}
    lens = [len(s) for s in segments]
    return {
        "chain_lens_before": ",".join(map(str, lens)),
        "len_before": sum(lens),
        "n_chains": len(segments),
    }


def run_line(line: str) -> dict:
    fields = line.rstrip("\n").split("\t")
    if len(fields) != 7:
        raise Refused(f"malformed task line: {len(fields)} fields, expected 7")
    name, sequence, chains_f, regions, expect_f, submit_error, replacement = fields
    sequence = sequence.strip()
    chains = [c for c in chains_f.split(",") if c]
    # NO_EXPECT = check off (echoed as empty = NA); an EMPTY field is a malformed line, never "off".
    expect_removed = None if expect_f == NO_EXPECT else expect_f
    row = {
        "name": name,
        "chains": ",".join(chains),
        "region": regions,
        "replacement": replacement,
        "expect_removed": expect_removed or "",
    }
    try:
        if submit_error:
            raise Refused(submit_error)
        if expect_f == "":
            raise Refused("malformed task line: empty expect_removed field (the check is off only as '-')")
        if not chains:
            raise Refused("no chains in the task line")
        if not regions:
            raise Refused("no region in the task line")
        row.update(apply_edit(sequence, chains, parse_spans(regions), replacement, expect_removed))
        row["status"] = "OK"
    except Refused as exc:
        row.update(_input_facts(sequence))
        row["status"] = "error: " + _clean(exc)
    return row


def write_row(out_dir: Path, row: dict) -> None:
    path = out_dir / f"{row['name']}.tsv"
    with open(path, "w", newline="") as fh:
        writer = csv.writer(fh, delimiter="\t", lineterminator="\n")
        writer.writerow(RESULT_COLUMNS)
        writer.writerow(["" if row.get(c) is None else row[c] for c in RESULT_COLUMNS])


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[1])
    parser.add_argument("--line", required=True, help="the task's manifest line")
    parser.add_argument("--out-dir", required=True)
    args = parser.parse_args()

    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    name = args.line.split("\t", 1)[0]
    try:
        row = run_line(args.line)
    except Refused as exc:  # a line too malformed to echo
        row = {"name": name, "status": "error: " + _clean(exc)}
    except Exception as exc:  # a bug must still land as data, never as a lost row
        row = {"name": name, "status": "error: unexpected " + _clean(repr(exc))}
    write_row(out_dir, row)
    print(f"{name}: {row['status']}", file=sys.stderr if row["status"] != "OK" else sys.stdout)
    return 0


if __name__ == "__main__":
    sys.exit(main())
