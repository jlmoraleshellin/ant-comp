#!/usr/bin/env python3
"""
Collect rankjoin results into the table.

Reads <name>.tsv per row from the submission dir. Columns are written as
rankjoin_<label>_<column>; the attached columns and their types come from the leaf's run
sidecar, which the run recorded. An error row has every value NA.

    in_file    1 if the row's name is in the table file, 0 if not (a real 0; a row that is not in
               the file is status OK)
    file_md5   md5 of the table file, the same on every row
    <column>   the file's value for the row, typed as the file has it (int, float or string);
               NA when the row is not in the file (the tool refuses NA cells, so NA here never
               comes from the file itself)

Statuses: 'OK' (including rows not in the file); 'error: ...' (table file changed since submit,
unreadable, crashed worker); 'missing' when the row has no result file. No path column.

Usage:
    sapia collect rankjoin outputs/run -t table0_pooled -l v4
"""

from collections.abc import Iterable
from typing import Any

import pandas as pd
from prosapia.core import CollectCtx, CollectEach, Collected, DesignCtx
from prosapia.core.base_run import read_run_meta

from . import rankjoin_spec as spec
from .run_rankjoin import COLUMNS_KEY, FILE_NAMES_KEY, KINDS_KEY, TASKS_DIRNAME


def collect_rankjoin(ctx: CollectCtx) -> CollectEach:
    meta = read_run_meta(ctx.leaf_dir)
    for key in (COLUMNS_KEY, KINDS_KEY, FILE_NAMES_KEY):
        if key not in meta:
            raise RuntimeError(
                f"{ctx.leaf_dir / '.meta.json'} does not record {key}; collect cannot know which "
                f"columns to read. Re-run the leaf."
            )
    types = spec.collected_columns(meta[COLUMNS_KEY], meta[KINDS_KEY])

    submitted: set[str] = set()
    tasks_dir = ctx.out_dir / TASKS_DIRNAME
    for task_file in tasks_dir.glob("task_*.tsv") if tasks_dir.is_dir() else []:
        submitted.update(line for line in task_file.read_text().split("\n") if line)

    results: dict[str, pd.Series | None] = {}
    for name in (str(n) for n in ctx.ready.index):
        tsv = ctx.out_dir / f"{name}.tsv"
        if tsv.is_file():
            frame = pd.read_csv(tsv, sep="\t", dtype=str, keep_default_na=False)
            results[name] = frame.iloc[0] if len(frame) else None
        elif name in submitted:
            results[name] = None
    n_in_file = sum(1 for r in results.values() if r is not None and r["status"] == "OK" and r["in_file"] == "1")
    n_not_in_file = sum(1 for r in results.values() if r is not None and r["status"] == "OK" and r["in_file"] == "0")
    n_failed = sum(1 for r in results.values() if r is None or r["status"] != "OK")
    print(
        f"rankjoin {ctx.out_dir.name}: {len(results)} rows read, {n_in_file} in the file "
        f"(the file lists {meta[FILE_NAMES_KEY]}), {n_not_in_file} not in the file, {n_failed} error or missing."
    )

    def one(d: DesignCtx) -> Iterable[Collected]:
        if d.name not in results:
            return
        row = results[d.name]
        if row is None:
            yield Collected(status="missing", data={c: pd.NA for c in types})
            return
        status = str(row["status"])
        if status != "OK":
            yield Collected(status=status, data={c: pd.NA for c in types})
            return
        data: dict[str, Any] = {}
        for column, kind in types.items():
            text = row[column]
            data[column] = pd.NA if text == "" else kind(text)
        yield Collected(status=status, data=data)

    return one
