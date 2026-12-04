#!/usr/bin/env python3
"""
Collect loopscan results into the table it ran against.

Reads the per-design <name>.tsv written by loopscan_worker.py and adds the driver's
<prefix>_status plus three integer columns, ``<prefix>_trim_left``, ``<prefix>_trim_right``
and ``<prefix>_loop_len`` (``loopscan_trim_left`` ..., or ``loopscan_<label>_...`` under
``-l``): for the chosen candidate cut, the extra residues removed on the left of each
span, the extra residues removed on the right of each span, and the loop length (residues)
to put in their place. All three are usable in ``{expr}``. Nothing else goes into the
table; the scan (every (a, b) and repeat: anchors, gap, n_new, clearance, theta_in,
theta_out, reason, rank) stays in the raw per-design TSVs on disk. The worker does all the
gating, so this reads the status and the three integers and trusts them. The three are
NA on every row whose status is not ``OK``, never 0.

The raw TSV holds one row per scanned (a, b, repeat) with the design-level fields repeated
on each, so only the first row is read here.

Usage:
    sapia collect loopscan outputs/RUN --table table
"""

from collections.abc import Iterable

import pandas as pd
from prosapia.core import CollectCtx, CollectEach, Collected, DesignCtx

INT_COLUMNS = ("trim_left", "trim_right", "loop_len")


def collect_loopscan(ctx: CollectCtx) -> CollectEach:
    def one(d: DesignCtx) -> Iterable[Collected]:
        tsv = ctx.out_dir / f"{d.name}.tsv"
        if not tsv.is_file():
            return
        empty = {c: None for c in INT_COLUMNS}
        df = pd.read_csv(tsv, sep="\t", dtype=str, keep_default_na=False, nrows=1)
        if df.empty:
            yield Collected(status="error: empty tsv", path="", data=empty)
            return
        row = df.iloc[0]
        status = str(row["status"])
        if status != "OK":
            yield Collected(status=status, path="", data=empty)
            return
        data = {}
        for c in INT_COLUMNS:
            text = str(row[c]).strip() if c in df.columns else ""
            if not text:
                yield Collected(status=f"error: OK row without {c}", path="", data=empty)
                return
            data[c] = int(float(text))
        yield Collected(status=status, path="", data=data)

    return one
