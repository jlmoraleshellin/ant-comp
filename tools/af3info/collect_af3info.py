#!/usr/bin/env python3
"""
Collect af3info results: ``<prefix>_status``, ``<prefix>_path`` and one ``<prefix>_<field>`` column
per metric in the per-design TSVs under ``<run_dir>/<table>/af3info[_<label>]/.submissions/<NN>/``
(the newest submission listing a design in ``af3info_tasks/`` answers for it; no TSV = ``missing``).
Names, signs and how to read them: ``.claude/skills/af3info/SKILL.md``.

Only the blocks the TSV header carries are written. Every column the table already holds under
this leaf that the TSV does not carry is blanked on each yielded row, so a rerun with other
blocks keeps no earlier values. Region columns (``<name>_n_res``, ``_plddt``, ``_plddt_min``) are
dynamic: a region is recognised by its ``<name>_n_res``, which no other column ends with.
``n_low_plddt`` (only with ``--low-plddt``) is the one count column; the per-block counts of an
earlier version (``designed_/binder_/<name>_n_low_plddt``) are not known here, so they are neither
read nor blanked.
``ipsae_binder_min`` and ``ipsae_min_<x>`` are derived here.
NA (empty) is never 0: an error or missing row has every numeric column NA (``binder_seq_match``
aside, kept when measured before the error).
"""

import math
import re
from collections.abc import Iterable
from pathlib import Path
from typing import Any

import pandas as pd
from prosapia.core import CollectCtx, CollectEach, Collected, DesignCtx
from prosapia.core.naming import submission_dirs

TASKS_DIRNAME = "af3info_tasks"

# Bare column names per block, leaf-prefixed by the driver; kept in step with the worker by name.
CORE_STR = ["chains", "input_source"]
CORE_INT = ["n_tokens", "n_res_struct", "stem_matches_name"]
CORE_FLOAT = ["plddt_bfac_maxdiff", "plddt_mean", "plddt_min"]
BINDER_INT = ["binder_n_res", "n_target_res", "binder_seq_match"]
BINDER_FLOAT = [
    "chain_pae_min_maxdiff",
    "chain_pae_min_margin",
    "binder_plddt",
    "binder_plddt_min",
    "chains_ptm_binder",
    "iptm_binder_mean",
    "iptm_binder_max",
    "iptm_binder_top2",
    "ipsae_binder_mean",
    "ipsae_binder_max",
    "ipsae_binder_top2",
    "ipsae_pae_cutoff",
]
BINDER_DERIVED = ["ipsae_binder_min"]  # computed HERE, never read from the TSV
DESIGNED_INT = ["designed_n_res"]
DESIGNED_FLOAT = ["designed_plddt", "designed_plddt_min"]
# --low-plddt: one whole-structure count (integer), present when the TSV header carries it.
LOW_MARKER = "n_low_plddt"
LOW_CORE_INT = ["n_low_plddt"]

# A block is present when its marker is in the TSV header.
BINDER_MARKER = "binder_n_res"
DESIGNED_MARKER = "designed_n_res"

STR_COLUMNS = CORE_STR
INT_COLUMNS = CORE_INT + BINDER_INT + DESIGNED_INT + LOW_CORE_INT
FLOAT_COLUMNS = CORE_FLOAT + BINDER_FLOAT + DESIGNED_FLOAT
FIXED_COLUMNS = STR_COLUMNS + INT_COLUMNS + FLOAT_COLUMNS + BINDER_DERIVED

# A fixed ipsae_*/iptm_* name missing here would be parsed as a per-chain column.
KNOWN = set(FIXED_COLUMNS) | {"name", "status", "path"}

# A free region <name>: [a-z][a-z0-9]* (no underscore); its three columns end like this.
REGION_TRUST = re.compile(r"([a-z][a-z0-9]*)_n_res")
REGION_SUFFIXES = ("n_res", "plddt", "plddt_min")

# The forward-direction per-chain prefix; its suffix is the chain key.
IPSAE_FORWARD_PREFIX = "ipsae_binder_to_"

# Legitimately NA on an OK row: no pair under the PAE cutoff, or no --sequence-column.
OPTIONAL_ON_OK = {"ipsae_binder_mean", "ipsae_binder_max", "ipsae_binder_top2", "binder_seq_match"}

# Numeric values kept on an ERROR row when measured before the error.
KEPT_ON_ERROR = ["binder_seq_match"]


def ipsae_min_columns(
    directions: dict[str, tuple[float | None, float | None]],
) -> dict[str, float | None]:
    """ipsae_min_<k> per target chain and ipsae_binder_min: OUR aggregate, not ipsae.py's.

    ``directions`` maps a chain key k to (ipsae_binder_to_<k>, ipsae_<k>_to_binder).
    A non-finite direction (NaN/inf) counts as None, so neither min nor max depends on
    argument order. ipsae_min_<k> is the WEAKER direction of that one binder-vs-k
    pair, None when either direction is None (a direction with no sub-cutoff pair has
    no ipSAE, and a 0.0 would read as measured). ipsae_binder_min is the MAX over
    chains of ipsae_min_<k>: the best chain on which BOTH directions are DEFINED (each
    has >= 1 sub-cutoff PAE pair; the weaker may still be low), NOT the weakest chain
    (a min over chains would be None or ~0 for any one-protomer binder); None when no
    chain has both. Higher is better for both, 0-1. The reference writes only "asym"
    and "max" (= the larger direction) rows; it has no min. Source-identical in
    collect_boltzconf.py and collect_af3conf.py.
    """

    def finite(value: float | None) -> float | None:
        return value if value is not None and math.isfinite(value) else None

    out: dict[str, float | None] = {}
    for key, (forward, reverse) in directions.items():
        forward, reverse = finite(forward), finite(reverse)
        out[f"ipsae_min_{key}"] = (
            None if forward is None or reverse is None else min(forward, reverse)
        )
    defined = [v for v in out.values() if v is not None]
    out["ipsae_binder_min"] = max(defined) if defined else None
    return out


def _ipsae_chain_keys(header: Iterable[str]) -> list[str]:
    """Chain keys of the TSV's ipSAE block, read off ``ipsae_binder_to_<k>``."""
    return [c[len(IPSAE_FORWARD_PREFIX) :] for c in header if c.startswith(IPSAE_FORWARD_PREFIX)]


def _is_per_chain(column: str) -> bool:
    """A per-target-chain column: an iptm_*/ipsae_* name that is not in KNOWN."""
    if column in KNOWN:
        return False
    return column.startswith("iptm_") or column.startswith("ipsae_")


def _region_names(columns: Iterable[str]) -> list[str]:
    """Region names whose ``<name>_n_res`` is among the (bare) columns; fixed names excluded."""
    return [
        m.group(1)
        for c in columns
        if c not in KNOWN and (m := REGION_TRUST.fullmatch(c)) and not _is_per_chain(c)
    ]


def _region_columns(names: Iterable[str]) -> list[str]:
    return [f"{n}_{suffix}" for n in names for suffix in REGION_SUFFIXES]


def _stale(ctx: CollectCtx) -> list[str]:
    """Bare names of the columns the TABLE already carries under this leaf (fixed or per-chain).

    A 'missing' or 'error: empty tsv' row has no header, and a rerun may request other
    blocks or target chains: blanking these on every yielded row keeps no earlier values.
    """
    leaf = ctx.leaf
    out: list[str] = []
    bare_columns = [
        str(c)[len(leaf) + 1 :] for c in ctx.df.columns if str(c).startswith(f"{leaf}_")
    ]
    for bare in bare_columns:
        if bare in FIXED_COLUMNS or _is_per_chain(bare):
            out.append(bare)
    # Only <name>_n_res marks a region: a sibling leaf's `<label>_plddt_min` is not one of ours.
    return out + _region_columns(_region_names(bare_columns))


def _present(row: pd.Series, col: str) -> Any | None:
    """The cell's value, or None when the column is absent, NaN or blank."""
    value = row.get(col)
    if value is None or pd.isna(value) or str(value).strip() == "":
        return None
    return value


def _submitted(sub: Path) -> set[str]:
    """The design names a submission's task files list (first field of each line)."""
    tasks_dir = sub / TASKS_DIRNAME
    if not tasks_dir.is_dir():
        if any(sub.glob("*.tsv")):
            raise RuntimeError(
                f"submission {sub} holds per-design TSVs but no {TASKS_DIRNAME}/: the "
                f"designs it ran are unknown, so a killed one would collect an older "
                f"submission's result. Restore {TASKS_DIRNAME}/ or move the submission aside."
            )
        return set()
    names: set[str] = set()
    for task_file in tasks_dir.glob("task_*.tsv"):
        for line in task_file.read_text().splitlines():
            if line.strip():
                names.add(line.split("\t", 1)[0])
    return names


def collect_af3info(ctx: CollectCtx) -> CollectEach:
    """Per-design collector; variants on one table are told apart by ``--dir-label``."""

    stale = _stale(ctx)
    oldest = ctx.out_dir == submission_dirs(ctx.leaf_dir)[-1]
    flat = ctx.out_dir == ctx.leaf_dir
    submitted = set() if flat else _submitted(ctx.out_dir)
    # The driver stops reading flat TSVs once .submissions exists; they predate every submission.
    legacy = ctx.leaf_dir if oldest and not flat else None

    def _tsv(name: str) -> Path | None:
        for base in (ctx.out_dir, None if name in submitted else legacy):
            if base is not None and (path := base / f"{name}.tsv").is_file():
                return path
        return None

    def one(d: DesignCtx) -> Iterable[Collected]:
        tsv_path = _tsv(d.name)
        if tsv_path is None:
            # Silence hands the design to an older submission; a listed one answers here.
            if oldest or d.name in submitted:
                yield Collected(status="missing", path="", data={c: None for c in stale})
            return

        result_df = pd.read_csv(tsv_path, sep="\t", dtype=str, keep_default_na=False)
        if result_df.empty:
            yield Collected(status="error: empty tsv", path="", data={c: None for c in stale})
            return

        header = list(result_df.columns)
        in_header = set(header)
        binder_on = BINDER_MARKER in in_header
        designed_on = DESIGNED_MARKER in in_header
        ipsae_keys = _ipsae_chain_keys(header) if binder_on else []
        dynamic = [c for c in header if _is_per_chain(c)]
        regions = _region_names(header)
        region_cols = _region_columns(regions)
        low_on = LOW_MARKER in in_header
        written = [c for c in header if c in KNOWN and c not in {"name", "status", "path"}]
        derived = [*(BINDER_DERIVED if binder_on else []), *(f"ipsae_min_{k}" for k in ipsae_keys)]
        data: dict[str, Any] = {
            c: None for c in dict.fromkeys([*written, *dynamic, *derived, *region_cols, *stale])
        }
        row = result_df.iloc[0]
        status = str(row["status"])
        for col in STR_COLUMNS:
            if (value := _present(row, col)) is not None:
                data[col] = str(value)
        if status != "OK":
            # Numeric columns stay NA, except binder_seq_match when the worker wrote it.
            for col in KEPT_ON_ERROR:
                if (value := _present(row, col)) is not None:
                    data[col] = int(float(value))
            yield Collected(status=status, path="", data=data)
            return

        # An OK row must carry every always-measurable column of each block it asked for.
        expected = [*CORE_INT, *CORE_FLOAT]
        if binder_on:
            expected += [*BINDER_INT, *BINDER_FLOAT]
        if designed_on:
            expected += [*DESIGNED_INT, *DESIGNED_FLOAT]
        expected += region_cols
        if low_on:
            expected += LOW_CORE_INT
        optional = {
            *OPTIONAL_ON_OK,
            *(c for c in dynamic if c.startswith("ipsae_") and not c.startswith("ipsae_nres_")),
        }
        missing = [
            c for c in [*expected, *dynamic] if c not in optional and _present(row, c) is None
        ]
        # ipsae_min_<k> needs both directions IN THE HEADER (each may be NA as a value).
        missing += [
            f"ipsae_{k}_to_binder" for k in ipsae_keys if f"ipsae_{k}_to_binder" not in in_header
        ]
        if missing:
            # A hole in an OK row is a contract breach, not a value.
            yield Collected(
                status=f"error: OK row missing {','.join(missing)}", path="", data=data
            )
            return
        for col in INT_COLUMNS + [c for c in region_cols if c.endswith("_n_res")]:
            if (value := _present(row, col)) is not None:
                data[col] = int(float(value))
        for col in FLOAT_COLUMNS + dynamic + [c for c in region_cols if not c.endswith("_n_res")]:
            if (value := _present(row, col)) is not None:
                data[col] = float(value)
        if binder_on:
            # From the two parsed direction columns, so every TSV collects them the same way.
            data.update(
                ipsae_min_columns(
                    {
                        k: (data[f"ipsae_binder_to_{k}"], data[f"ipsae_{k}_to_binder"])
                        for k in ipsae_keys
                    }
                )
            )
        path = _present(row, "path")
        yield Collected(status=status, path="" if path is None else str(path), data=data)

    return one
