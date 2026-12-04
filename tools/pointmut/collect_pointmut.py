"""Collector for pointmut: one child row per task listed by ANY submission. Columns and traps: .claude/skills/pointmut/SKILL.md."""

from collections.abc import Iterable
from pathlib import Path
from typing import Any

import pandas as pd
from prosapia.core import CollectCtx, CollectEach, Collected, DesignCtx
from prosapia.core.naming import submission_dirs

from . import pointmut_worker as pm

STR_COLUMNS = ["sequence", "mutation", "chains", "from_aa", "to_aa", "wt_found"]
INT_COLUMNS = ["n_positions", "n_wt_checked", "n_wt_mismatch", "n_diff", "n_chains", "len_total"]
DATA_COLUMNS = STR_COLUMNS + INT_COLUMNS  # all required on an OK row: a cut-short file reads as NaN in the tail
TASKS_DIRNAME = "pointmut_tasks"


def _count(col: str, text: str) -> int:
    try:
        number = float(text)  # '300.0' is fine: a float write-back
        if number >= 0 and number == int(number):
            return int(number)
    except (ValueError, OverflowError):
        pass
    raise ValueError(f"{col}={text[:60]!r} is not a non-negative integer")


def _disagrees(data: dict[str, Any], parent_cell: str | None) -> str | None:
    """Why an OK row's cells disagree with each other or with the PARENT TABLE's cell, or None."""
    if missing := [c for c in DATA_COLUMNS if data[c] is None]:
        return f"incomplete (missing: {', '.join(missing)})"
    seq = data["sequence"]
    if len(seq.replace("/", "")) != data["len_total"] or seq.count("/") + 1 != data["n_chains"]:
        return "inconsistent (sequence differs from len_total / n_chains)"
    try:
        entries = pm.parse_entries(data["mutation"], data["n_chains"])
    except pm.MutError as exc:
        return f"inconsistent (mutation cell does not parse: {exc})"
    found = data["wt_found"].split(",")
    want = {"chains": ",".join(e.chain for e in entries), "to_aa": ",".join(e.new for e in entries), "from_aa": data["wt_found"],
            "n_positions": len(entries), "n_wt_checked": sum(e.wt is not None for e in entries), "n_wt_mismatch": 0,
            # an entry whose residue already is NEW (from_aa == to_aa) is a no-op and does not count
            "n_diff": sum(f != e.new for f, e in zip(found, entries))}
    bad = [c for c, v in want.items() if data[c] != v]
    bad += ["wt_found"] if len(found) != len(entries) or any(e.wt not in (None, f) for e, f in zip(entries, found)) else []
    if bad:
        return f"inconsistent (cells disagree with mutation: {', '.join(bad)})"
    if parent_cell is not None:  # the independent check: redo the edit on the parent's own cell
        try:
            done = pm.apply(parent_cell, entries)
            if done["sequence"] != seq or ",".join(done["wt_found"]) != data["wt_found"]:
                return "inconsistent (the child is not the parent's cell with this mutation)"
        except pm.MutError as exc:
            return f"inconsistent (the parent's cell no longer fits: {exc}; changed since the run?)"
    return None


def _read(tsv: Path, parent_cell: str | None) -> tuple[str, dict[str, Any], bool]:
    """``(status, data, unusable)``. An unusable file becomes an error row with NA everywhere, never an
    abort (a failing collect would also block every resubmit, which pre-collects)."""
    na = {c: None for c in DATA_COLUMNS}
    try:
        if not tsv.read_bytes().endswith(b"\n"):
            return "error: unreadable result tsv (truncated: no final newline)", na, True
        # keep_default_na off: 'NA' is a valid chain, not a missing value
        df = pd.read_csv(tsv, sep="\t", dtype=str, keep_default_na=False, na_values=[""])
    except (ValueError, OSError) as exc:
        return f"error: unreadable result tsv ({type(exc).__name__})", na, True
    if df.empty:
        return "error: empty tsv", na, True
    row = df.iloc[0]
    status = row.get("status")
    if pd.isna(status):
        return "error: no status recorded in the result tsv", na, True
    if status != "OK" and not status.startswith("error:"):
        return f"error: unrecognised status {status[:60]!r} in the result tsv", na, True
    data = {c: (None if pd.isna(row.get(c)) else str(row[c])) for c in DATA_COLUMNS}
    try:
        for c in INT_COLUMNS:
            if data[c] is not None:
                data[c] = _count(c, data[c])
    except ValueError as exc:
        return f"error: unreadable result tsv (bad value: {exc})", na, True
    if status == "OK" and (why := _disagrees(data, parent_cell)):
        return f"error: OK row {why} in the result tsv", na, True
    return status, data, False  # a worker-written error row is usable: it keeps its echoes and checks


def _listed(sub: Path) -> dict[str, str]:
    """``{child: parent}`` from a submission's task list."""
    tasks = sub / TASKS_DIRNAME
    pairs = (line.split("\t") for f in sorted(tasks.glob("task_*.tsv")) for line in f.read_text().splitlines()) if tasks.is_dir() else ()
    return {child: parent for child, parent in pairs}


def collect_pointmut(ctx: CollectCtx) -> CollectEach:
    # The driver lets the newest submission that emits anything for a parent answer for it, which
    # would leave a child of an older submission (a --mut added later) uncollected or frozen at an old
    # error. So every submission is read here, newest wins per child, all handed over on the first call.
    subs = submission_dirs(ctx.leaf_dir)  # newest first
    answers: dict[str, tuple[str, Path]] = {}
    for sub in reversed(subs):
        answers.update({child: (parent, sub) for child, parent in _listed(sub).items()})
    by_parent: dict[str, list[str]] = {}
    for child, (parent, _) in sorted(answers.items()):
        by_parent.setdefault(parent, []).append(child)
    if unseen := sorted(set(by_parent) - {str(n) for n in ctx.ready.index}):
        raise ValueError(
            f"pointmut collect: parent row(s) {', '.join(unseen[:5])} named by a task list are not in this collect's "
            f"ready set (cell blanked, or the row left the table): their children would be silently dropped."
        )

    input_column = (ctx._meta() or {}).get("input_column")
    rows: dict[str, tuple[str, dict[str, Any]]] = {}
    n_missing = n_unusable = 0
    for child, (parent, sub) in answers.items():
        tsv = sub / f"{child}.tsv"
        if not tsv.is_file():
            n_missing += 1
            rows[child] = ("error: no result tsv (task did not finish, was killed, or never launched; collect again after it ends)",
                           {c: None for c in DATA_COLUMNS})
            continue
        cell = ctx.parent_df.at[parent, input_column] if input_column in ctx.parent_df.columns else None
        status, data, unusable = _read(tsv, cell.strip() if isinstance(cell, str) else None)
        rows[child] = (status, data)
        n_unusable += unusable
    if ctx.out_dir == subs[0]:  # the driver rebinds out_dir per submission: print once
        n_ok = sum(s == "OK" for s, _ in rows.values())
        print(f"pointmut collect: {len(answers)} child(ren) listed across {len(subs)} submission(s) for {len(by_parent)} parent "
              f"row(s): {n_ok} OK, {n_missing} without a result tsv, {n_unusable} with an unusable one (all error rows).")

    def one(d: DesignCtx) -> Iterable[Collected]:
        for child in by_parent.get(d.name, []):
            status, data = rows[child]
            yield Collected(name=child, parent=d.name, status=status, path="", data=data)

    return one
