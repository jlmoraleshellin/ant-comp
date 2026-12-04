#!/usr/bin/env python3
"""
Collect ringbuild results into the table it ran against.

Reads the per-design <name>.tsv written by ringbuild_worker.py and adds only the driver's
<prefix>_status and <prefix>_path (the written ring file): ``ringbuild_status`` and
``ringbuild_path``, or ``ringbuild_<label>_...`` under ``-l``. The worker does all the
gating, so this reads the status and the path and trusts them; the diagnostics stay in the
raw per-design TSVs on disk. ``path`` is empty on every row whose status is not ``OK``.

Usage:
    sapia collect ringbuild outputs/RUN --table table
"""

from collections.abc import Iterable

import pandas as pd
from prosapia.core import CollectCtx, CollectEach, Collected, DesignCtx


def collect_ringbuild(ctx: CollectCtx) -> CollectEach:
    def one(d: DesignCtx) -> Iterable[Collected]:
        tsv = ctx.out_dir / f"{d.name}.tsv"
        if not tsv.is_file():
            return
        df = pd.read_csv(tsv, sep="\t", dtype=str, keep_default_na=False)
        if df.empty:
            yield Collected(status="error: empty tsv", path="", data={})
            return
        row = df.iloc[0]
        status = str(row["status"])
        path = str(row.get("path", "")) if status == "OK" else ""
        yield Collected(status=status, path=path, data={})

    return one
