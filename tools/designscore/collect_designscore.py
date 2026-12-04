#!/usr/bin/env python3
"""
Collect designscore results: ``<leaf>_status`` plus, only for what the run asked for,

    <leaf>_score   float, the module's score for the row (the module's own direction: this tool does
                   not know whether higher is better); NA when the module returned NaN
    <leaf>_rank    integer, 1 = the HIGHEST score (negate a lower-is-better score in the
                   module), ties share the lowest rank (1, 1, 3); NA when the score is NaN or the
                   group key is NA

from the per-row TSVs under ``<run_dir>/<table>/designscore[_<label>]/.submissions/<NN>/`` (the
newest submission listing a row in ``designscore_tasks/`` answers for it; no TSV = ``missing``). The
raw fields ``score_is_na``, ``group_key`` and ``script_md5`` stay in the TSVs.

A rerun that stops asking for ``score`` or ``rank`` blanks the column this leaf already holds: only
the two exact names ``<leaf>_score`` / ``<leaf>_rank`` of THIS leaf, never a prefix sweep (a labelled
leaf ``designscore_x`` has columns of its own and is never touched by the unlabelled leaf). A row
outside the run's ranked set (``-f``/``-w``) is ``missing`` with its columns NA. An error or missing row
has every column NA, never 0.

Prints one count line per submission: rows read, OK, NaN scores, NA group keys, error or missing.
"""

import math
from collections.abc import Iterable
from pathlib import Path

import pandas as pd
from prosapia.core import CollectCtx, CollectEach, Collected, DesignCtx
from prosapia.core.naming import submission_dirs

from . import designscore_spec as spec


def _submitted(sub: Path) -> set[str]:
    """The row names a submission's task file lists."""
    tasks_dir = sub / spec.TASKS_DIRNAME
    names: set[str] = set()
    for task_file in tasks_dir.glob("task_*.tsv") if tasks_dir.is_dir() else []:
        names.update(line for line in task_file.read_text().splitlines() if line.strip())
    return names


def _parse(row: pd.Series) -> dict[str, float | int | None]:
    """The collected values of one OK row, or ValueError when the row breaks its own contract."""
    na = str(row.get("score_is_na", ""))
    if na not in ("0", "1"):
        raise ValueError(f"score_is_na is {na!r}")
    grouped = "group_key" in row.index
    group_na = grouped and str(row["group_key"]) == ""
    out: dict[str, float | int | None] = {}
    if spec.SCORE in row.index:
        text = str(row[spec.SCORE])
        if text == "":
            if na != "1":
                raise ValueError("empty score on a row whose score is not NA")
            out[spec.SCORE] = None
        else:
            value = float(text)
            if not math.isfinite(value) or na != "0":
                raise ValueError(f"score {text!r} (score_is_na {na})")
            out[spec.SCORE] = value
    if spec.RANK in row.index:
        text = str(row[spec.RANK])
        if text == "":
            if na != "1" and not group_na:
                raise ValueError("empty rank on a row with a score and a group key")
            out[spec.RANK] = None
        else:
            if na == "1" or group_na:
                raise ValueError(f"rank {text!r} on a row with an NA score or group key")
            value = float(text)
            if value != int(value) or value < 1:
                raise ValueError(f"rank {text!r} is not an integer >= 1")
            out[spec.RANK] = int(value)
    return out


def collect_designscore(ctx: CollectCtx) -> CollectEach:
    stale = [c for c in spec.OUTPUT_COLUMNS if f"{ctx.leaf}_{c}" in ctx.df.columns]
    oldest = ctx.out_dir == submission_dirs(ctx.leaf_dir)[-1]
    submitted = _submitted(ctx.out_dir)

    results: dict[str, pd.Series | None] = {}
    for name in (str(n) for n in ctx.ready.index):
        tsv = ctx.out_dir / f"{name}.tsv"
        if tsv.is_file():
            frame = pd.read_csv(tsv, sep="\t", dtype=str, keep_default_na=False)
            results[name] = frame.iloc[0] if len(frame) else None
        elif name in submitted:
            results[name] = None

    parsed: dict[str, dict | str] = {}
    for name, row in results.items():
        if row is None:
            parsed[name] = "missing"
        elif str(row["status"]) != "OK":
            parsed[name] = str(row["status"])
        else:
            try:
                parsed[name] = _parse(row)
            except ValueError as e:
                parsed[name] = f"error: OK row breaks the result contract: {e}"
    ok_rows = [results[n] for n, p in parsed.items() if isinstance(p, dict)]
    n_ok = len(ok_rows)
    n_nan = sum(1 for r in ok_rows if str(r["score_is_na"]) == "1")
    n_na_key = sum(1 for r in ok_rows if "group_key" in r.index and str(r["group_key"]) == "")
    grouping = any("group_key" in r.index for r in ok_rows)
    print(
        f"designscore {ctx.leaf}/{ctx.out_dir.name}: {len(results)} rows read, {n_ok} OK, {n_nan} with a NaN "
        f"score (NA score and rank), "
        + (f"{n_na_key} with an NA group key (NA rank), " if grouping else "")
        + f"{len(results) - n_ok} error or missing."
        + ("" if ok_rows or not results else " No OK row to tell whether the run was grouped.")
    )

    def one(d: DesignCtx) -> Iterable[Collected]:
        blank = {c: pd.NA for c in stale}
        if d.name not in parsed:
            # Silence hands the row to an older submission; the oldest has nothing to hand to.
            if oldest:
                yield Collected(status="missing", data=blank)
            return
        result = parsed[d.name]
        if isinstance(result, str):
            yield Collected(status=result, data=blank)
            return
        data = dict(blank)
        data.update({c: (pd.NA if v is None else v) for c, v in result.items()})
        yield Collected(status="OK", data=data)

    return one
