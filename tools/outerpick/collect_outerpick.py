#!/usr/bin/env python3
"""
Collect outerpick results into the table it ran against.

Reads the per-design <name>.tsv written by outerpick_worker.py and adds the driver's
<prefix>_status plus one integer column per hotspot, ``<prefix>_hotspot<k>_res_id`` for
k = 1..n_hotspots (``outerpick_hotspot1_res_id``, or ``outerpick_<label>_...`` under
``-l``): the picked residue as the assembly file numbers it (PDB residue number / mmCIF
auth_seq_id), usable in ``{expr}``. Nothing else goes into the table; the diagnostics stay
in the raw per-design TSVs on disk. The worker does all the gating, so this reads the
status and the residue ids and trusts them. ``res_id`` is NA on every row whose status is
not ``OK``, never 0.

Usage:
    sapia collect outerpick outputs/RUN --table table
"""

import re
from collections.abc import Iterable

import pandas as pd
from prosapia.core import CollectCtx, CollectEach, Collected, DesignCtx

_RES_ID = re.compile(r"^hotspot\d+_res_id$")


def collect_outerpick(ctx: CollectCtx) -> CollectEach:
    def one(d: DesignCtx) -> Iterable[Collected]:
        tsv = ctx.out_dir / f"{d.name}.tsv"
        if not tsv.is_file():
            return
        df = pd.read_csv(tsv, sep="\t", dtype=str, keep_default_na=False)
        res_cols = [c for c in df.columns if _RES_ID.match(c)]
        if df.empty:
            yield Collected(status="error: empty tsv", path="", data={c: None for c in res_cols})
            return
        row = df.iloc[0]
        status = str(row["status"])
        data = {c: None for c in res_cols}
        if status == "OK":
            for c in res_cols:
                if str(row[c]).strip():
                    data[c] = int(float(row[c]))
        yield Collected(status=status, path="", data=data)

    return one
