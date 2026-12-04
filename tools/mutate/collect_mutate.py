#!/usr/bin/env python3
"""
Collect mutate results into the table the run read.

mutate is an ``update`` tool: it annotates each selected row in place, keyed by the row's own
name, and adds no row. Reads the per-design TSVs mutate_worker.py wrote under
<run_dir>/<table>/mutate[_<label>]/.submissions/<NN>/ and gives every row that submission
listed in its ``mutate_tasks/`` (written by the manifest builder from the manifest itself) a
``mutate_status``. The driver stamps ``mutate_status`` and ``mutate_path`` and leaf-prefixes
the columns (``-l`` gives ``mutate_<label>_*``). The input column is never touched, and every
other column of the row stays beside the new ones, valid for the OLD sequence only.

THE COUNT INVARIANT: rows submitted == rows that carry a ``mutate_status`` from this run,
whatever the result. A row whose edit failed has ``mutate_status = error: ...`` and the edit
columns NA. A submitted row whose task left no result TSV (killed, still running, never
launched) has ``error: no result tsv ...``, never a skipped one; collecting again after the
task ends overwrites it with the real row. A result TSV that is zero-byte, unparsable, without
its final newline (the worker always writes one), header only, with a blank or unrecognised
status, with a count that is not an integer (or is negative for an unsigned count), or an OK
row that is incomplete or whose cells disagree (a file cut short mid-write) gives ``error:
unreadable result tsv ...``, ``error: empty tsv``, ``error: no status recorded ...``,
``error: unrecognised status ...`` or ``error: OK row incomplete|inconsistent ...``, never an
abort. The collect prints, per scanned submission (named), how many listed rows had no result
file and how many had an unusable one, and how many of the listed rows this collect writes;
the counts describe that submission's files, and a row that a newer submission also lists is
answered by the newer one.
The ``mutate_tasks/`` list is the manifest's own record and equals the submitted count by
construction, so it is not an independent check; the independent ones are the table's row
count after ``-f`` and the raw ``<name>.tsv`` files of the submission.

WHAT THE UPDATE DRIVER DOES TO OTHER ROWS (``by_design`` in ``prosapia/core/base_collect.py``).
It iterates ``CollectCtx.ready``: rows with a present input cell and, unless ``--force``, a
``mutate_status`` that is not OK. A row in that set that NO submission LISTS is stamped
``mutate_status = missing``, which also writes NaN into the row's other ``mutate_*`` columns
(a row that an older submission lists is answered by that older submission instead): every
row left out of the run by ``-f`` or ``-w`` that is not already OK and that no earlier
submission lists. A row with a blank input cell is normally never in that set, so it keeps an
empty status; the exception is a sidecar whose recorded input column is not a column of the
table (a first run that forgot ``-i`` records ``not applicable``): ``clean_ready`` then returns
the whole frame and the pre-collect stamps ``missing`` on EVERY non-OK row, blank ones
included. Rows already OK are left alone unless ``sapia collect --force`` (a ``run --force``
resubmit is not collected by the pre-collect, which never forces). A forced collect puts every
non-blank row in the ready set, so after the leaf dir was deleted (no submission lists the
row) it would stamp ``missing`` over a valid OK row and wipe its ``mutate_*`` cells.

Columns (bare names; the driver prefixes ``mutate_``). One spelling for every name:
lower-case snake_case, quantity first and qualifier last (``len_before``,
``chain_lens_after``). Not written: ``mutate_path`` is always empty (no structure).

    sequence           the whole edited '/' complex (the predictor's input column)
    removed            TRUST: the cut segment of each edited chain, '/'-joined in the
                       order of --chains; a homo-oligomer gives N identical segments
    chain_lens_before  per-chain residue counts of the INPUT, comma-joined, chain order
    chain_lens_after   the same after the edit (every chain, edited or not)
    len_before         total residues of the input, summed over all chains
    len_after          total residues after the edit
    len_delta          len_after - len_before, SIGNED: negative = shorter. With ONE region
                       group it is n_edited * (len(replacement) - region width); with
                       index-parallel groups of different widths it is the sum over chains of
                       len(replacement) - width_i
    n_chains           number of '/' segments (identical before and after)
    n_edited           number of chains the region was replaced on
    chains             echo of --chains as letters, comma-joined
    region             echo of the region as applied: 'start:end' (one group, every
                       chain) or '/'-joined per-chain groups; 1-based, inclusive,
                       resolved per design when --region used {expr} islands
    replacement        echo of --replacement
    expect_removed     echo of --expect-removed; empty (NA) when the check was NOT made

An error row (status 'error: ...') has NA for sequence, removed, chain_lens_after,
len_after, len_delta and n_edited, never 0. The INPUT facts (chain_lens_before,
len_before, n_chains) are present when the input parsed into valid chains, and the four
echoes are present on every row the worker wrote in full, because they diagnose the
failure. These statuses carry NA in EVERY data column, input facts and echoes included (the
echoes are not read back from the manifest): ``no result tsv``, ``unreadable result tsv``,
``empty tsv``, ``no status recorded``, ``unrecognised status``, ``OK row incomplete`` or
``inconsistent`` (all minted here), and,
written by the worker or the shell wrapper with only a name and a status, ``malformed task
line: N fields``, ``unexpected ...`` and ``worker crashed``. The one irregularity:
``expect_removed`` is empty both when the check was off and on every one of those rows, so
"``expect_removed`` is NA means the check was not made" is only valid on OK rows; a filter on
``mutate_expect_removed.isna()`` also catches the rows above.

Every text cell is read here as a string with pandas' default NA tokens OFF: 'NA' is a
valid peptide (Asn-Ala) and 'N/A' is a legitimate '/'-joined value (an N on one chain, an A on
the next). prosapia's own table reader does NOT turn them off, so an exact 'NA' or 'N/A' cell
(a replacement, a removed segment, a two-chain complex of one residue each) reads back as
missing, and the next write by ANOTHER leaf into the table saves that cell EMPTY (this
collect rewrites it with the value again: disk wins); the skill lists it.

Usage:
    sapia collect mutate outputs/20260928_100140_7ojg_binder -t table1 [-l <label>]
"""

from collections.abc import Iterable
from pathlib import Path
from typing import Any

import pandas as pd
from prosapia.core import CollectCtx, CollectEach, Collected, DesignCtx

# Bare column names; the driver leaf-prefixes them (mutate_<name>).
STR_COLUMNS = [
    "sequence",
    "removed",
    "chain_lens_before",
    "chain_lens_after",
    "chains",
    "region",
    "replacement",
    "expect_removed",
]
INT_COLUMNS = ["len_before", "len_after", "len_delta", "n_chains", "n_edited"]
SIGNED_COLUMNS = {"len_delta"}  # the only count that may be negative
RESULT_COLUMNS = STR_COLUMNS + INT_COLUMNS
# What the worker ALWAYS writes on an OK row. expect_removed is absent on purpose: it is
# legitimately empty when the check is off. A cut-short file is read by pandas as NaN in the
# trailing cells, so a missing one of these on an OK row means a truncated or foreign file.
REQUIRED_ON_OK = [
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
]

TASKS_DIRNAME = "mutate_tasks"
def _empty() -> dict[str, Any]:
    return {c: None for c in RESULT_COLUMNS}


def _present(row: pd.Series, col: str) -> Any | None:
    """The cell's value, or None when the column is absent or blank."""
    value = row.get(col)
    if value is None or pd.isna(value) or str(value).strip() == "":
        return None
    return value


def _fields(row: pd.Series) -> dict[str, Any]:
    """One result row -> columns; a blank cell is a missing field, not a zero."""
    data = _empty()
    for col in STR_COLUMNS:
        if (value := _present(row, col)) is not None:
            data[col] = str(value)
    for col in INT_COLUMNS:
        if (value := _present(row, col)) is not None:
            data[col] = _count(col, str(value), signed=col in SIGNED_COLUMNS)
    return data


def _head(text: str, n: int = 60) -> str:
    return text if len(text) <= n else text[:n] + "..."


def _count(col: str, text: str, signed: bool) -> int:
    """A count cell as an int. ``300.0`` is fine (a float write-back); ``12.7``, ``inf``,
    ``abc`` and, unless ``signed``, a negative are not: ValueError with a short message."""
    try:
        number = float(text)
    except ValueError:
        number = float("nan")
    if not number == number or number in (float("inf"), float("-inf")) or number != int(number):
        raise ValueError(f"{col}={_head(text)!r} is not an integer")
    if number < 0 and not signed:
        raise ValueError(f"{col}={_head(text)!r} is negative")
    return int(number)


def _inconsistent(data: dict[str, Any]) -> str | None:
    """Why an OK row's own cells disagree, or None. Cheap cross-checks a truncation breaks."""
    missing = [c for c in REQUIRED_ON_OK if data[c] is None]
    if missing:
        return f"incomplete (missing: {', '.join(missing)})"
    seq = data["sequence"]
    if len(seq.replace("/", "")) != data["len_after"]:
        return "inconsistent (sequence length differs from len_after)"
    if seq.count("/") + 1 != data["n_chains"]:
        return "inconsistent (chain count of the sequence differs from n_chains)"
    try:
        before = [int(x) for x in data["chain_lens_before"].split(",")]
        after = [int(x) for x in data["chain_lens_after"].split(",")]
    except ValueError:
        return "inconsistent (chain_lens cell is not a comma-joined list of integers)"
    if len(before) != data["n_chains"] or len(after) != data["n_chains"]:
        return "inconsistent (chain_lens entries differ from n_chains)"
    if sum(before) != data["len_before"] or sum(after) != data["len_after"]:
        return "inconsistent (chain_lens do not sum to len_before / len_after)"
    if data["len_delta"] != data["len_after"] - data["len_before"]:
        return "inconsistent (len_delta differs from len_after - len_before)"
    return None


def _error_row(status: str) -> Collected:
    """The row of a design whose result could not be used: all data columns NA."""
    return Collected(status=status, path="", data=_empty())


def _read_result(tsv_path: Path) -> tuple[Collected, bool]:
    """The row for a design whose result file exists, and whether the file was UNUSABLE.

    Unusable (an error row with NA in every data column, never an abort of the collect, which
    would also block every resubmit because ``run_tool`` pre-collects): zero-byte or garbled,
    no final newline (the worker always writes one, so a file without it was cut short),
    header only, blank or unrecognised status, a count that is not an integer (negative for the
    unsigned ones), or an OK row that is incomplete or whose cells disagree with each other
    (a file truncated mid-write). A worker-written ``error:`` row is NOT unusable: it keeps its
    input facts and echoes.
    """
    # dtype=str and no default NA tokens: 'NA' is a valid peptide, not a missing value.
    # EmptyDataError, ParserError and UnicodeDecodeError are all ValueError subclasses.
    try:
        if not tsv_path.read_bytes().endswith(b"\n"):
            return _error_row("error: unreadable result tsv (truncated: no final newline)"), True
        result_df = pd.read_csv(
            tsv_path, sep="\t", dtype=str, keep_default_na=False, na_values=[""]
        )
    except (ValueError, OSError) as exc:
        return _error_row(f"error: unreadable result tsv ({type(exc).__name__})"), True
    if result_df.empty:
        return _error_row("error: empty tsv"), True

    row = result_df.iloc[0]
    # A blank or absent status cell reads as NaN: say so, never 'nan'.
    status = _present(row, "status")
    if status is None:
        return _error_row("error: no status recorded in the result tsv"), True
    status = str(status)
    if status != "OK" and not status.startswith("error:"):
        return _error_row(f"error: unrecognised status {_head(status)!r} in the result tsv"), True
    try:
        data = _fields(row)
    except ValueError as exc:
        return _error_row(f"error: unreadable result tsv (bad value: {exc})"), True
    if status == "OK" and (why := _inconsistent(data)) is not None:
        return _error_row(f"error: OK row {why} in the result tsv"), True
    # An error row keeps its input facts and echoes (they diagnose it); the edit
    # columns are blank in the TSV, so they read as NA here, never as 0.
    return Collected(status=status, path="", data=data), False


def _submitted(sub: Path) -> set[str]:
    """The design names a submission's task files list (first field of each line)."""
    tasks_dir = sub / TASKS_DIRNAME
    if not tasks_dir.is_dir():
        if any(sub.glob("*.tsv")):
            raise RuntimeError(
                f"submission {sub} holds per-design TSVs but no {TASKS_DIRNAME}/: the "
                f"rows it ran are unknown, so a row could end without a mutate_status. "
                f"Restore {TASKS_DIRNAME}/ or move the submission aside."
            )
        return set()
    names: set[str] = set()
    for task_file in tasks_dir.glob("task_*.tsv"):
        for line in task_file.read_text().splitlines():
            if line.strip():
                names.add(line.split("\t", 1)[0])
    return names


def collect_mutate(ctx: CollectCtx) -> CollectEach:
    """Per-design collector: every row the submission listed gets a mutate_status."""

    submitted = _submitted(ctx.out_dir)
    ready = {str(n) for n in ctx.ready.index}
    # Classify every listed row once, so the count line can separate "no result file" from
    # "a file that could not be used" (both give error rows, for different reasons).
    rows: dict[str, Collected] = {}
    n_missing = n_unusable = 0
    for name in sorted(submitted):
        tsv_path = ctx.out_dir / f"{name}.tsv"
        if not tsv_path.is_file():
            n_missing += 1
            rows[name] = _error_row(
                "error: no result tsv (task did not finish, was killed, or never launched; "
                "collect again after it ends)",
            )
            continue
        rows[name], unusable = _read_result(tsv_path)
        n_unusable += unusable
    # Printed once per scanned submission (by_design walks them newest first). The counts
    # describe THIS submission's files; a row that a newer submission also lists is answered by
    # the newer one. Listed rows outside this collect's ready set (already OK in the table) are
    # not rewritten unless the collect is forced.
    print(
        f"mutate collect [submission {ctx.out_dir.name}]: {len(submitted)} row(s) listed, "
        f"{len(submitted) - n_missing} with a result TSV, {n_missing} without (error row if this "
        f"submission answers for the row); of those with a file, {n_unusable} unusable "
        f"(unreadable / truncated / empty / no or unrecognised status / OK row incomplete or "
        f"inconsistent: error row if this submission answers); {len(submitted & ready)} of the "
        f"listed rows are in this collect's ready set ({len(submitted - ready)} already OK, or "
        f"blanked since the submission: written only by a forced collect)."
    )

    def one(d: DesignCtx) -> Iterable[Collected]:
        if d.name in rows:  # not listed = not part of this submission: an older one answers
            yield rows[d.name]

    return one
