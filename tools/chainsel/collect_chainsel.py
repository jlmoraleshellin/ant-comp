#!/usr/bin/env python3
"""
Collect chainsel results into the table.

Reads the per-design <name>.tsv written by chainsel.sh and adds, besides the driver's
<prefix>_status and <prefix>_path (the written structure):

    n_chains          output chains written (a merge lowers it)
    n_res             residues written, over all output chains
    n_atoms           atoms written
    chains            output chain IDs, comma-joined, in written order
    chain_n_res       --split only: residues per output chain, 'A=152,D=60'
    chain_mean_b      --split only: mean B-factor per output chain, 'A=1.00,D=0.00'
    cif_ids           --out-format cif only: 'kept' (source mmCIF label ids) or
                      'regenerated' (label_asym_id = chain letter, label_seq_id 1..N)
    cif_label_chains  --out-format cif only: label_asym_id written per output chain,
                      in the order of 'chains', e.g. 'H=A,L=B'

A column that does not apply, or any column of an error row, is NA, never 0.

Usage:
    sapia collect chainsel outputs/RUN --table table
"""

from collections.abc import Iterable
from typing import Any

import pandas as pd
from prosapia.core import CollectCtx, CollectEach, Collected, DesignCtx

# Bare column names; the driver prefixes them with the tool leaf.
INT_COLUMNS = ["n_chains", "n_res", "n_atoms"]
STR_COLUMNS = ["chains", "chain_n_res", "chain_mean_b", "cif_ids", "cif_label_chains"]


def _fields(row: pd.Series | None) -> dict[str, Any]:
    """One result row -> collected columns; a missing or blank cell is None (NA)."""
    data: dict[str, Any] = {c: None for c in INT_COLUMNS + STR_COLUMNS}
    if row is None:
        return data
    for col in INT_COLUMNS + STR_COLUMNS:
        value = row.get(col)
        if value is None or pd.isna(value) or str(value).strip() == "":
            continue
        data[col] = int(float(value)) if col in INT_COLUMNS else str(value)
    return data


def collect_chainsel(ctx: CollectCtx) -> CollectEach:
    def one(d: DesignCtx) -> Iterable[Collected]:
        tsv = ctx.out_dir / f"{d.name}.tsv"
        if not tsv.is_file():
            return
        # Text columns as str, and no NA tokens: a chain may be called 'NA'. pandas
        # ignores dtype keys for columns a TSV lacks.
        df = pd.read_csv(
            tsv, sep="\t", dtype={c: str for c in STR_COLUMNS}, keep_default_na=False
        )
        if df.empty:
            yield Collected(status="error: empty tsv", path="", data=_fields(None))
            return
        row = df.iloc[0]
        status = str(row["status"])
        if status != "OK":
            yield Collected(status=status, path="", data=_fields(None))
            return
        path = row.get("path")
        yield Collected(
            status=status,
            path="" if path is None or pd.isna(path) else str(path),
            data=_fields(row),
        )

    return one
