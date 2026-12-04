#!/usr/bin/env python3
"""
Submit an array (SLURM, Modal or local) that turns a user-written score module into per-row
columns: a score, and a rank of that score over all rows or within a group (parent, grandparent,
any column). Flags, columns and traps: ``.claude/skills/designscore/SKILL.md``.

PREMISE. ``action: update`` (``-t`` required), CPU only. The score is whatever the module's
``apply_score(df) -> Series`` returns for the table frame; the tool opens no structure and measures
nothing. The module sees the SAME lineage-joined frame a ``-f`` module sees (ancestor columns whose
name is taken appear as ``<table>.<column>``), restricted to the rows this run iterates: the table
after ``-f``/``-w``. The rank is over exactly those rows.

WHERE THE COMPUTATION LIVES. A rank needs the whole table, so it cannot be computed per design in a
task. The builder (this module) computes everything: it runs the user's module, resolves the group
key, ranks, and writes the result to ``designscore_tasks/scores.tsv`` in the submission dir. The task
(designscore.sh + designscore_worker.py, standard library) only turns that file into the per-design
``<name>.tsv`` files the collector reads, after checking its md5. The module runs as arbitrary code
in the process that runs ``sapia run``, exactly like a ``-f`` module.

THE COLUMNS ARE MEANINGLESS when the module's formula is not what the caller thinks it is: the table
records only the numbers. The script is copied into the submission dir and its md5 is in every
per-row raw file, ``run.json`` and the leaf sidecar; a changed script, flag or ranked set needs a new
``-l`` (refused at submit under the old one, see ``_check_signature``).

BLIND TO: whether the score is a good one, which columns the module read, and whether the ancestors
of a ``--group-up`` are the designs the caller means (the group key is written to the raw files only).

Usage:
    sapia run designscore outputs/run -t table12 --score-module score.py --score --rank \\
        --group-up 2 -l best_per_gp
"""

import json
from argparse import ArgumentParser
from pathlib import Path

import pandas as pd

from prosapia.core import CommonArgs, DataManager, ManifestCtx, clean_ready
from prosapia.core.base_run import read_run_meta
from prosapia.core.executors import volume_path

from . import designscore_frame as frame_ops
from . import designscore_spec as spec


class DesignscoreArgs(CommonArgs):
    score_module: Path
    score: bool
    rank: bool
    group_by: str | None
    group_up: int | None
    group_from: str | None


def add_run_designscore_args(parser: ArgumentParser) -> None:
    # --script is the base flag for the per-task .sh, so the module is --score-module.
    parser.add_argument(
        "--score-module",
        type=Path,
        required=True,
        help="Python file defining apply_score(df) -> Series (one numeric score per row, NaN allowed, "
        "no inf), run on the lineage-joined frame of the rows this run iterates (after -f/-w). It runs "
        "as arbitrary code, like a -f module. No default.",
    )
    parser.add_argument(
        "--score",
        action="store_true",
        help="Write the per-row score column designscore_[<label>_]score. At least one of --score, "
        "--rank is required.",
    )
    parser.add_argument(
        "--rank",
        action="store_true",
        help="Write the rank column designscore_[<label>_]rank (1 = best, ties share the lowest rank, "
        "NaN score -> NA). The HIGHEST score is rank 1 (negate a lower-is-better score in the module). "
        "Computed from the module's score even without --score.",
    )
    parser.add_argument(
        "--group-by",
        type=str,
        default=None,
        help="Rank within the groups of this column of the lineage-joined frame (an ancestor column "
        "whose name is taken is <table>.<column>). A row whose key is NA gets an NA rank. Needs --rank; "
        "exclusive with --group-up and --group-from. Default: one group of all rows.",
    )
    parser.add_argument(
        "--group-up",
        type=int,
        default=None,
        help="Rank within the ancestor N generations up (N >= 1; 1 = parent_name, 2 = grandparent). "
        "Refused when the ranked rows' ancestors at any of those hops live in more than one table. "
        "Needs --rank; exclusive with --group-by and --group-from. Default: one group of all rows.",
    )
    parser.add_argument(
        "--group-from",
        type=str,
        default=None,
        metavar="TABLE",
        help="Rank within the row's ancestor in the registered table TABLE (the key is that ancestor's row "
        "name), wherever it sits in the lineage: rows may reach TABLE by different numbers of hops. A row "
        "with no ancestor in TABLE gets an NA rank. Refused: TABLE equal to the run's table, no ranked row "
        "with an ancestor in TABLE. Needs --rank; exclusive with --group-by and --group-up.",
    )


def build_designscore_manifest(ctx: ManifestCtx[DesignscoreArgs]) -> list[tuple[str, ...]]:
    # The driver has already made this (empty) submission dir. A refused or empty run removes it: a
    # leaf with a submission dir is collected at the next `sapia run`, and a collect of a leaf that
    # never submitted would stamp status 'missing' on every row.
    try:
        rows = _build(ctx)
    except Exception:
        _discard_empty_submission(ctx.submission_dir)
        raise
    if not rows:
        _discard_empty_submission(ctx.submission_dir)
    return rows


def _discard_empty_submission(submission_dir: Path) -> None:
    for directory in (submission_dir, submission_dir.parent):
        try:
            directory.rmdir()
        except OSError:
            pass


def _check_flags(args: DesignscoreArgs) -> None:
    if args.input_column != spec.NO_INPUT_COLUMN:
        raise ValueError("designscore reads no structure column: drop -i/--input-column.")
    if not args.score and not args.rank:
        raise ValueError("nothing to write: pass --score, --rank, or both.")
    groupings = [n for n, v in (("--group-by", args.group_by), ("--group-up", args.group_up), ("--group-from", args.group_from)) if v is not None]
    if groupings and not args.rank:
        raise ValueError(f"{' / '.join(groupings)} only apply with --rank.")
    if len(groupings) > 1:
        raise ValueError(f"{' and '.join(groupings)} are mutually exclusive.")
    if args.group_up is not None and args.group_up < 1:
        raise ValueError("--group-up must be >= 1 (1 = parent_name, 2 = grandparent).")
    if args.group_by is not None and not args.group_by.strip():
        raise ValueError("--group-by is empty.")
    if args.group_from is not None and not args.group_from.strip():
        raise ValueError("--group-from is empty.")


def _fmt_score(value: float) -> str:
    return "" if value != value else repr(float(value))


def _clean_text(value, what: str) -> str:
    text = str(value)
    if any(c in text for c in "\t\n\r"):
        raise ValueError(f"{what} {text!r} contains a tab or newline; it cannot be written to a TSV.")
    return text


def _check_signature(recorded: dict | None, new: dict, force: bool, leaf_name: str) -> None:
    """Refuse a rerun that would mix two computations in one leaf.

    The table cannot record the formula, so the leaf sidecar holds the last accepted run's signature.
    Changed module, ranked set, scores or grouping: always refused (new -l). A changed
    set of outputs (--score / --rank added or dropped) is refused without --force, because only a
    forced run re-materialises every row (a dropped rank is then blanked by ``collect --force``).
    """
    if recorded is None:
        return
    differing: list[str] = []
    for key in ("module_md5", "scores_md5"):
        if recorded.get(key) != new[key]:
            differing.append(key)
    if recorded["outputs"]["rank"] and new["outputs"]["rank"]:
        for key in ("group_by", "group_up", "group_from", "groups_md5"):
            if recorded.get(key) != new[key]:
                differing.append(key)
    if differing:
        detail = {k: f"{recorded.get(k)!r} -> {new[k]!r}" for k in differing}
        hints = {
            "module_md5": "the score module's bytes changed",
            "scores_md5": "the ranked rows or their scores changed (a different -f/-w, a table that grew, or "
            "a column the module reads changed)",
            "group_by": "the grouping changed",
            "group_up": "the grouping changed",
            "group_from": "the grouping changed",
            "groups_md5": "the group keys of the ranked rows changed",
        }
        raise ValueError(
            f"{leaf_name} already holds designscore rows from a different computation "
            f"({'; '.join(sorted({hints[k] for k in differing}))}): {detail}. A rank is only meaningful "
            f"within one computation, so rows of two would be mixed. Use a new -l/--dir-label."
        )
    if recorded["outputs"] != new["outputs"] and not force:
        raise ValueError(
            f"{leaf_name} was run with outputs {recorded['outputs']}, this run asks {new['outputs']}. Rows "
            f"already OK are not resubmitted, so they would keep the old set. Pass --force to re-materialise "
            f"every row (then `sapia collect ... --force` to write them, blanking a dropped column), or use "
            f"a new -l/--dir-label."
        )


def _build(ctx: ManifestCtx[DesignscoreArgs]) -> list[tuple[str, ...]]:
    args = ctx.args
    args.gpus_per_task = 0
    _check_flags(args)

    module_path = Path(args.score_module).expanduser().resolve()
    score_fn = frame_ops.load_score_fn(module_path)
    module_bytes = module_path.read_bytes()
    module_md5 = spec.md5_bytes(module_bytes)

    # The rows this run iterates, after -f/-w (the driver filtered ctx.source_df), minus rows
    # `sapia clean` retired. The resume skip (ctx.ready) is NOT applied here: a rank is a property of
    # the whole set, so the set is always every iterated row, and only what is materialised is resumed.
    ranked = clean_ready(ctx.source_df, args.input_column)
    if ranked.empty:
        raise ValueError(f"no rows to score: table '{args.table}' has no rows after -f/-w.")
    if ranked.index.has_duplicates:
        raise ValueError(f"table '{args.table}' has repeated row names; designscore keys everything by name.")

    with DataManager(Path(args.run_dir)) as (dm, _, rm):
        joined = dm.join_lineage(args.table)
        registered = {str(t) for t in rm.get_registry().index}
    missing = ranked.index.difference(joined.index)
    if len(missing):
        raise ValueError(f"{len(missing)} ranked row(s) are not in the lineage-joined frame: {list(missing[:5])}")
    frame = joined.loc[ranked.index]

    scores = frame_ops.compute_scores(score_fn, frame, module_path)
    keys = None
    if args.group_by is not None:
        keys = frame_ops.group_keys_by(frame, args.group_by)
    elif args.group_up is not None:
        keys = frame_ops.group_keys_up(frame, args.group_up)
    elif args.group_from is not None:
        keys = frame_ops.group_keys_from(frame, args.group_from, args.table, registered)
    ranks = frame_ops.rank_scores(scores, keys) if args.rank else None

    names = [_clean_text(n, "row name") for n in frame.index]
    score_text = [_fmt_score(v) for v in scores]
    key_text = [
        "" if pd.isna(k) else _clean_text(k, "group key") for k in (keys if keys is not None else [pd.NA] * len(names))
    ]
    rank_text = [
        "" if pd.isna(r) else str(int(r)) for r in (ranks if ranks is not None else [pd.NA] * len(names))
    ]
    n_nan_score = sum(1 for t in score_text if t == "")
    n_na_key = sum(1 for k in key_text if k == "") if keys is not None else 0

    outputs = {"score": bool(args.score), "rank": bool(args.rank)}
    signature = {
        "module_md5": module_md5,
        "scores_md5": spec.digest(list(zip(names, score_text))),
        "outputs": outputs,
        "group_by": args.group_by,
        "group_up": args.group_up,
        "group_from": args.group_from,
        "groups_md5": spec.digest(list(zip(names, key_text))) if keys is not None else None,
    }
    leaf_dir = ctx.submission_dir.parent.parent
    _check_signature(read_run_meta(leaf_dir).get(spec.SIGNATURE_KEY), signature, args.force, leaf_dir.name)

    to_write = [str(n) for n in ctx.ready.index]
    print(
        f"designscore: {len(names)} rows ranked (table '{args.table}' after -f/-w), {n_nan_score} with a NaN "
        f"score, {n_na_key} with an NA group key (NA rank); {len(to_write)} row(s) to write; "
        f"score module md5 {module_md5}."
    )
    if not to_write:
        return []

    tasks_dir = ctx.submission_dir / spec.TASKS_DIRNAME
    tasks_dir.mkdir(parents=True, exist_ok=True)
    scores_file = tasks_dir / spec.SCORES_FILE
    spec.write_tsv(
        scores_file,
        spec.SCORES_HEADER,
        [
            [n, s, r, "1" if s == "" else "0", k]
            for n, s, r, k in zip(names, score_text, rank_text, key_text)
        ],
    )
    (tasks_dir / spec.MODULE_COPY).write_bytes(module_bytes)  # the bytes the md5 and the run used
    task_file = tasks_dir / "task_0.tsv"
    task_file.write_text("".join(f"{n}\n" for n in to_write))
    (tasks_dir / spec.RUN_RECORD_FILE).write_text(
        json.dumps(
            {
                "score_module": str(module_path),
                "score_module_copy": spec.MODULE_COPY,
                "score_module_md5": module_md5,
                "table": args.table,
                "n_ranked": len(names),
                "n_written": len(to_write),
                "n_nan_score": n_nan_score,
                "n_na_group_key": n_na_key,
                "filter": str(args.filter) if args.filter else None,
                "where": args.where,
                "force": bool(args.force),
                "signature": signature,
            },
            indent=2,
            default=str,
        )
    )

    # Last: a refused submit must not rewrite what collect reads.
    ctx.write_meta(**{spec.SIGNATURE_KEY: signature})
    outputs_csv = ",".join(c for c in spec.OUTPUT_COLUMNS if outputs[c])
    return [
        (
            str(volume_path(task_file)),
            str(volume_path(scores_file)),
            spec.md5_file(scores_file),
            module_md5,
            outputs_csv,
            "1" if keys is not None else "0",
        )
    ]
