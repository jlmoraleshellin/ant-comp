#!/usr/bin/env python3
"""
Collect alascan results into the table.

Reads the per-design <name>.tsv files alascan_worker.py wrote under
<run_dir>/<table>/alascan[_<label>]/.submissions/<NN>/ (newest submission that lists a
design in its alascan_tasks/ answers for it; a leaf from before submission dirs is read
as the oldest one) and merges them back as <prefix>_status, <prefix>_path (the structure
PyRosetta read: a converted PDB when the input was a CIF) and one <prefix>_<field>
column per metric. Every column and how to read it:
``.claude/skills/alascan/SKILL.md``.

SPELLING IS BRITISH for everything about a scanned residue: the count is ``centres_n``
(propka's spelling, not hisbond's ``centers_n``) and the per-residue columns are
``centre<k>_*``. The FLAG that names them is ``--positions`` and its verbatim echo is
``centres_source``: one irregularity, documented in the skill, kept because the flag
takes positions and the columns describe centres. ``binder_chains_n_res`` follows the
flag it describes (``--binder-chains``), as propka does.

Two column families, trust first:

  trust    ``if_partners`` (the InterfaceAnalyzer spec these dG values describe; read it
           before comparing any dG across rows or runs), ``binder_chains`` /
           ``target_chains`` / ``chain_ids_found``, ``n_res`` / ``n_chains`` /
           ``binder_chains_n_res`` / ``target_n_res`` / ``expect_binder_len``,
           ``centres_source`` / ``centres_spec`` / ``centres_lineage_depth`` /
           ``centres_n`` / ``centres_reported`` / ``centres_resname_ok`` /
           ``expect_resname``, ``structure_has_hydrogens``, and the protocol echo
           ``mutate_to`` / ``repack_radius`` / ``nrepeats`` / ``seed`` / ``minimize`` /
           ``scorefxn`` / ``pyrosetta_version``.
  science  ``input_dg`` (the invariant against pyrosetta_<label>_if_dG), ``wt_dg_mean`` /
           ``_sd``, ``wt_minus_input``, ``n_repack_res``, per centre k the mapping
           (``idx1`` / ``chain`` / ``resnum`` / ``resname``), ``ddg_mean`` / ``ddg_sd``
           and the pair energies with the target, and the all-centres mutant
           (``ddg_all_mean`` / ``_sd`` / ``ddg_all_is_single`` / ``ddg_cooperativity``).

``n_chains`` IS NOT THE NUMBER OF CHAIN LETTERS. It is Rosetta's own conformation chain
count, which a chain break, a ligand or a terminal patch can raise above the number of
letters; ``n_chains >= len(chain_ids_found)`` is normal and neither is an error.
``chain_ids_found`` is the letter set ``--binder-chains`` / ``--target-chains`` are
checked against.

SIGNS. ``input_dg``, ``wt_dg_mean`` and every ``e_target_*`` are REU where MORE NEGATIVE
IS STRONGER / MORE FAVOURABLE. Every ``ddg_*`` is mutant minus wild type, so POSITIVE
MEANS THE RESIDUE CONTRIBUTES (removing it weakened binding).

``input_dg`` IS A SINGLE ANALYZER DRAW, not a mean: ``pack_separated`` repacks the
separated partners, so it carries the analyzer's own noise. The yardstick for comparing
it with a stored ``pyrosetta_<label>_if_dG`` is this row's ``wt_dg_sd``, which is an
UPPER BOUND on that noise (it also contains the spread of our own neighbourhood repack).
A difference inside it is agreement; a systematic offset across the batch is not.

NA (empty) marks a value not measured: every 'error: ...' and 'missing' row has all
science columns NA and keeps only the echo and the trust facts established before the
failure. 0 REU is a MEASUREMENT ("this side chain contributes nothing") and the two must
stay apart. A standard deviation over one repeat is NA, never 0.

Statuses: 'OK'; 'error: ...' (an unresolvable structure or position list, a missing or
unreadable file, an absent chain, a chain in neither --binder-chains nor
--target-chains, a position past the end of the binder chains, a residue that is not
--expect-resname, a residue that is ALREADY --mutate-to (a no-op mutation would read as
a measured bystander), a binder length disagreeing with --expect-binder-len-col, a
scanned residue with no hydrogen in the file, a mutation PyRosetta refused, a packer or
analyzer failure, an unseedable RNG, a crashed worker); 'missing' when the newest submission
listing the design has no TSV for it, or no submission has one.
"""

from collections.abc import Iterable
from pathlib import Path
from typing import Any

import pandas as pd
from prosapia.core import CollectCtx, CollectEach, Collected, DesignCtx
from prosapia.core.naming import submission_dirs

# Every name comes from the worker: the three hard-coded lists (the worker's output, the
# reader below and the error-row list) cannot drift apart. The worker imports only the
# standard library at module level (it also runs in the tool image) and must stay that
# way, because a module-level failure there breaks DISCOVERY for every sapia command.
from .alascan_worker import (
    CENTRE_FIELDS,
    CENTRE_INT_FIELDS,
    CENTRE_SD_FIELDS,
    CENTRE_STR_FIELDS,
    EXPECT_RESNAME_NONE,
    MAX_CENTRE_COLUMNS,
    SCIENCE_COLUMNS as WORKER_SCIENCE_COLUMNS,
)

TASKS_DIRNAME = "alascan_tasks"

# How far the wild-type repack may move the interface energy before collect SAYS SO.
# Reported, never applied: the tool gates on nothing.
DRIFT_REPORT_REU = 5.0

_CENTRE_STR = [
    f"centre{k}_{f}"
    for k in range(1, MAX_CENTRE_COLUMNS + 1)
    for f in CENTRE_FIELDS
    if f in CENTRE_STR_FIELDS
]
_CENTRE_INT = [
    f"centre{k}_{f}"
    for k in range(1, MAX_CENTRE_COLUMNS + 1)
    for f in CENTRE_FIELDS
    if f in CENTRE_INT_FIELDS
]
_CENTRE_FLOAT = [
    f"centre{k}_{f}"
    for k in range(1, MAX_CENTRE_COLUMNS + 1)
    for f in CENTRE_FIELDS
    if f not in CENTRE_STR_FIELDS | CENTRE_INT_FIELDS
]

STR_COLUMNS = [
    "if_partners",
    "binder_chains",
    "target_chains",
    "chain_ids_found",
    "centres_source",
    "centres_spec",
    "expect_resname",
    "mutate_to",
    "minimize",
    "scorefxn",
    "pyrosetta_version",
    *_CENTRE_STR,
]
BOOL_COLUMNS = [
    "structure_has_hydrogens",
]
INT_COLUMNS = [
    "n_res",
    "n_chains",
    "binder_chains_n_res",
    "target_n_res",
    "expect_binder_len",
    "centres_lineage_depth",
    "centres_n",
    "centres_reported",
    "centres_resname_ok",
    "nrepeats",
    "seed",
    "n_repack_res",
    "ddg_all_is_single",
    *_CENTRE_INT,
]
FLOAT_COLUMNS = [
    "repack_radius",
    "input_dg",
    "wt_dg_mean",
    "wt_dg_sd",
    "wt_minus_input",
    "ddg_all_mean",
    "ddg_all_sd",
    "ddg_cooperativity",
    *_CENTRE_FLOAT,
]
RESULT_COLUMNS = STR_COLUMNS + BOOL_COLUMNS + INT_COLUMNS + FLOAT_COLUMNS

# The MEASUREMENT, as opposed to the echo and the trust facts: every one is emptied on
# an error row. Taken from the worker so the two lists cannot diverge.
SCIENCE_COLUMNS = list(WORKER_SCIENCE_COLUMNS)

# What an OK row MAY leave NA. Every one of these is checked CONDITIONALLY in one()
# against the row's own echo -- the per-centre columns against centres_reported, the
# three _sd columns against nrepeats, ddg_cooperativity against centres_n and
# centres_resname_ok against expect_resname -- because an unconditional 'optional'
# would let a worker that stopped writing them collect as a clean OK row.
OPTIONAL_ON_OK = {
    "expect_binder_len",
    # NA exactly when --expect-resname is 'none': nothing was checked.
    "centres_resname_ok",
    "wt_dg_sd",
    "ddg_all_sd",
    "ddg_cooperativity",
    *_CENTRE_STR,
    *_CENTRE_INT,
    *_CENTRE_FLOAT,
}


def _empty() -> dict[str, Any]:
    return {c: None for c in RESULT_COLUMNS}


def _present(row: pd.Series, col: str) -> Any | None:
    """The cell's value, or None when the column is absent, NaN or blank."""
    value = row.get(col)
    if value is None or pd.isna(value) or str(value).strip() == "":
        return None
    return value


def _as_bool(value: Any) -> bool:
    """A worker-written 'True'/'False' cell as a bool (never ``bool(str)``)."""
    text = str(value).strip().lower()
    if text in ("true", "1"):
        return True
    if text in ("false", "0"):
        return False
    raise ValueError(f"{value!r} is not a boolean")


def _submitted(sub: Path) -> set[str]:
    """The design names a submission's task files list (first field of each line)."""
    tasks_dir = sub / TASKS_DIRNAME
    if not tasks_dir.is_dir():
        if any(sub.glob("*.tsv")):
            raise RuntimeError(
                f"submission {sub} holds per-design TSVs but no {TASKS_DIRNAME}/: the "
                f"designs it ran are unknown, so a killed one would collect an older "
                f"submission's result. Restore {TASKS_DIRNAME}/ or move the submission "
                f"aside."
            )
        return set()
    names: set[str] = set()
    for task_file in tasks_dir.glob("task_*.tsv"):
        for line in task_file.read_text().splitlines():
            if line.strip():
                names.add(line.split("\t", 1)[0])
    return names


def _answering_tsvs(leaf_dir: Path) -> list[Path]:
    """Per design name, the TSV collect answers from: newest listing submission first,
    then a flat leaf's own TSVs for names no submission listed."""
    subs = submission_dirs(leaf_dir)
    seen: set[str] = set()
    out: list[Path] = []
    for sub in subs + ([leaf_dir] if subs[-1] != leaf_dir else []):
        for tsv_path in sorted(sub.glob("*.tsv")):
            if tsv_path.stem not in seen:
                out.append(tsv_path)
                seen.add(tsv_path.stem)
        if sub != leaf_dir:
            seen |= _submitted(sub)
    return out


def _report_repack_drift(leaf_dir: Path) -> None:
    """Print, ALWAYS when there are OK rows, how far the wild-type repack moved the
    interface energy away from the input pose.

    ``wt_minus_input`` is the one number that says whether the protocol itself did
    something large before any mutation was made; a leaf whose drift is tens of REU is
    one whose ddG values rest on a pose the input was not. A count, never a gate. The
    denominator is every OK per-design TSV the leaf answers with, NOT the rows this
    collect wrote (a non-force re-collect skips rows that are already OK).
    """
    drifts: list[float] = []
    for tsv_path in _answering_tsvs(leaf_dir):
        try:
            frame = pd.read_csv(tsv_path, sep="\t", dtype=str, keep_default_na=False)
        except (OSError, pd.errors.ParserError, pd.errors.EmptyDataError):
            continue
        if frame.empty or "status" not in frame.columns:
            continue
        row = frame.iloc[0]
        if str(row["status"]) != "OK":
            continue
        try:
            drifts.append(float(str(row.get("wt_minus_input", "")).strip()))
        except ValueError:
            continue  # an OK row without it is a breach, caught per design in one()
    if not drifts:
        return
    above = sum(1 for d in drifts if abs(d) > DRIFT_REPORT_REU)
    worst = max(drifts, key=abs)
    print(
        f"alascan: wt_minus_input: {above} of {len(drifts)} OK rows move the interface "
        f"energy by more than {DRIFT_REPORT_REU:.1f} REU on the wild-type repack "
        f"(largest {worst:+.2f} REU). Large drift does not invalidate a ddG (the "
        f"mutant gets the same protocol) but it does mean the scored pose is not the "
        f"input pose."
    )


def collect_alascan(ctx: CollectCtx) -> CollectEach:
    """Per-design collector; variants on one table are told apart by ``--dir-label``."""
    # The driver calls this once per submission, newest first: report once, for the leaf.
    if ctx.out_dir == submission_dirs(ctx.leaf_dir)[0]:
        _report_repack_drift(ctx.leaf_dir)

    oldest = ctx.out_dir == submission_dirs(ctx.leaf_dir)[-1]
    flat = ctx.out_dir == ctx.leaf_dir
    submitted = set() if flat else _submitted(ctx.out_dir)
    # The driver stops reading flat TSVs once .submissions exists; they predate every
    # submission.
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
                yield Collected(status="missing", path="", data=_empty())
            return

        result_df = pd.read_csv(tsv_path, sep="\t", dtype=str, keep_default_na=False)
        if result_df.empty:
            yield Collected(status="error: empty tsv", path="", data=_empty())
            return

        row = result_df.iloc[0]
        status = str(row["status"])
        data = _empty()

        # Echo and trust facts survive on error rows too; no science column is filled.
        for col in RESULT_COLUMNS:
            if (value := _present(row, col)) is None:
                continue
            try:
                if col in BOOL_COLUMNS:
                    data[col] = _as_bool(value)
                elif col in INT_COLUMNS:
                    data[col] = int(value)
                elif col in FLOAT_COLUMNS:
                    data[col] = float(value)
                else:
                    data[col] = str(value)
            except ValueError:
                yield Collected(
                    status=f"error: unreadable {col} cell {value!r}",
                    path="",
                    data=_empty(),
                )
                return

        if status != "OK":
            # Every science column stays NA: a 0 here would read as a measurement.
            for col in SCIENCE_COLUMNS:
                data[col] = None
            yield Collected(status=status, path="", data=data)
            return

        def breach(message: str) -> Collected:
            return Collected(status=f"error: {message}", path="", data=_empty())

        missing = [
            c for c in RESULT_COLUMNS if c not in OPTIONAL_ON_OK and data.get(c) is None
        ]
        if missing:
            # A hole in an OK row is a contract breach, not a value.
            yield breach(f"OK row missing {','.join(missing)}")
            return

        centres_n = int(data["centres_n"])
        n_reported = int(data["centres_reported"])
        nrepeats = int(data["nrepeats"])
        checked = data.get("expect_resname") != EXPECT_RESNAME_NONE
        # The residue-name count follows the row's own expect_resname echo: a count
        # when the check was asked for, NA when it was not. NA is not 'all matched',
        # and a count without the flag would claim a check nobody made.
        if checked and data.get("centres_resname_ok") != centres_n:
            # Cannot come from this worker (it raises): a foreign TSV, never silent.
            yield breach(
                f"OK row maps {data.get('centres_resname_ok')} of {centres_n} centres "
                f"in centres_resname_ok"
            )
            return
        if not checked and data.get("centres_resname_ok") is not None:
            yield breach(
                f"OK row has centres_resname_ok {data.get('centres_resname_ok')} with "
                f"expect_resname {data.get('expect_resname')!r}: nothing was checked"
            )
            return
        if n_reported != min(centres_n, MAX_CENTRE_COLUMNS):
            yield breach(
                f"OK row reports {n_reported} centres of {centres_n}, expected "
                f"{min(centres_n, MAX_CENTRE_COLUMNS)}"
            )
            return
        if data["ddg_all_is_single"] != (1 if centres_n == 1 else 0):
            yield breach(
                f"OK row has ddg_all_is_single {data['ddg_all_is_single']} with "
                f"{centres_n} centre(s)"
            )
            return

        problems: list[str] = []
        # A hole inside the reported centres is a breach; past them NA is the normal
        # shape and a VALUE is a breach (it would describe a centre nobody asked about).
        for k in range(1, MAX_CENTRE_COLUMNS + 1):
            for field in CENTRE_FIELDS:
                col = f"centre{k}_{field}"
                within = k <= n_reported
                # A standard deviation needs two samples; with one repeat it is absent.
                expected = within and not (field in CENTRE_SD_FIELDS and nrepeats < 2)
                if expected and data.get(col) is None:
                    problems.append(f"{col} NA")
                elif not expected and data.get(col) is not None:
                    problems.append(
                        f"{col} filled "
                        + ("past centres_reported" if not within else "with nrepeats=1")
                    )
        # The row-level standard deviations follow the row's own --nrepeats, and the
        # cooperativity its own centre count: with one centre the all-centres mutant is
        # a second sample of that one mutation, so a cooperativity would be noise.
        for col, expected in (
            ("wt_dg_sd", nrepeats >= 2),
            ("ddg_all_sd", nrepeats >= 2),
            ("ddg_cooperativity", centres_n >= 2),
        ):
            if expected and data.get(col) is None:
                problems.append(
                    f"{col} NA with nrepeats={nrepeats} centres_n={centres_n}")
            elif not expected and data.get(col) is not None:
                problems.append(
                    f"{col} filled with nrepeats={nrepeats} centres_n={centres_n}"
                )
        if problems:
            yield breach(f"OK row: {'; '.join(problems)}")
            return

        path = _present(row, "path")
        yield Collected(status=status, path="" if path is None else str(path), data=data)

    return one
