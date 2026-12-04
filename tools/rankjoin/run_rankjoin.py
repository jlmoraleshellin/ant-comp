#!/usr/bin/env python3
"""
Submit an array (SLURM or Modal) that attaches columns of a tab-separated file to table rows,
keyed by the exact row name.

PREMISE. The file's first column is `name` and holds the exact names of table rows: nothing is
stripped, lowercased or matched by prefix. The tool attaches whatever the file says and measures
nothing; a row whose name is not in the file gets in_file 0 and NA in every attached column.

THE COLUMNS ARE MEANINGLESS when the file's values were made for another table (names that match
by accident), and the tool cannot tell. A name in the file that is not a row of the table refuses
the whole run at submit, so a suffix or spelling mismatch cannot silently attach nothing.

BLIND TO: what the values mean and whether they are current; file_md5 records which file was read.

Usage:
    sapia run rankjoin outputs/run -t table0_pooled --table-file outputs/run/inputs/rank_pooled_v4.tsv \\
        --columns rank,score,tier -l v4
"""

from argparse import ArgumentParser
from pathlib import Path

from prosapia.core import CommonArgs, ManifestCtx
from prosapia.core.base_run import read_run_meta
from prosapia.core.executors import volume_path

from . import rankjoin_spec as spec

TASKS_DIRNAME = "rankjoin_tasks"
SIGNATURE_KEY = "rankjoin_signature"
COLUMNS_KEY = "rankjoin_columns"
KINDS_KEY = "rankjoin_kinds"
FILE_NAMES_KEY = "rankjoin_file_n_names"


class RankjoinArgs(CommonArgs):
    table_file: Path
    columns: str
    designs_per_task: int


def add_run_rankjoin_args(parser: ArgumentParser) -> None:
    parser.add_argument(
        "--table-file",
        type=Path,
        required=True,
        help="Tab-separated file with a header row, first column `name` holding exact table row "
        "names. On Modal it must be on the runs Volume (for example <run_dir>/inputs/). No default.",
    )
    parser.add_argument(
        "--columns",
        type=str,
        required=True,
        help="File columns to attach, comma-separated: lowercase letters, digits and underscores. "
        "Each must be in the file. No default.",
    )
    parser.add_argument(
        "--designs-per-task",
        type=int,
        default=1000,
        help="Table rows per task (default 1000).",
    )


def build_rankjoin_manifest(ctx: ManifestCtx[RankjoinArgs]) -> list[tuple[str, ...]]:
    # The driver has already made this (empty) submission dir. A refused or empty run removes it:
    # a leaf with a submission dir is collected at the next `sapia run`, and a collect of a leaf
    # that never submitted would stamp status 'missing' on every row.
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


def _build(ctx: ManifestCtx[RankjoinArgs]) -> list[tuple[str, ...]]:
    args = ctx.args
    args.gpus_per_task = 0

    if args.input_column != spec.NO_INPUT_COLUMN:
        raise ValueError("rankjoin reads no structure column: drop -i/--input-column.")
    if args.designs_per_task < 1:
        raise ValueError("--designs-per-task must be >= 1.")
    columns = spec.parse_columns(args.columns)
    table_names = {str(n) for n in ctx.target_df.index}
    if not table_names:
        raise ValueError(f"table '{args.table}' has no rows.")

    table_file = spec.read_table_file(args.table_file, columns)
    unmatched = [n for n in table_file.names if n not in table_names]
    if unmatched:
        raise ValueError(
            f"{len(unmatched)} of {len(table_file.names)} names in {args.table_file} are not rows "
            f"of table '{args.table}': {spec.listed(unmatched)}. Nothing is submitted. The file "
            f"must carry the exact row names; no suffix is added or removed."
        )

    file_path = str(volume_path(args.table_file))
    signature = {"table_file": file_path, "file_md5": table_file.md5, "columns": columns}
    leaf_dir = ctx.submission_dir.parent.parent
    recorded = read_run_meta(leaf_dir).get(SIGNATURE_KEY)
    if recorded is not None and recorded != signature:
        changed = {
            k: f"{recorded.get(k)!r} -> {signature[k]!r}" for k in signature if recorded.get(k) != signature[k]
        }
        raise ValueError(
            f"{leaf_dir.name} already holds rankjoin rows from a different file or columns "
            f"({changed}). Collect reads one set of columns per leaf: use a new -l/--dir-label."
        )

    names = [str(n) for n in ctx.ready.index]
    print(
        f"rankjoin: {len(table_file.names)} names in the file, all rows of '{args.table}'; "
        f"{len(names)} row(s) to process, {len(set(names) & set(table_file.names))} of them in the file."
    )
    if not names:
        return []

    tasks_dir = ctx.submission_dir / TASKS_DIRNAME
    tasks_dir.mkdir(parents=True, exist_ok=True)
    manifest_rows: list[tuple[str, ...]] = []
    for t, i in enumerate(range(0, len(names), args.designs_per_task)):
        task_file = tasks_dir / f"task_{t}.tsv"
        task_file.write_text("".join(f"{n}\n" for n in names[i : i + args.designs_per_task]))
        manifest_rows.append((str(volume_path(task_file)), file_path, table_file.md5, ",".join(columns)))

    # Last: a refused submit must not rewrite what collect reads.
    ctx.write_meta(
        **{
            SIGNATURE_KEY: signature,
            COLUMNS_KEY: columns,
            KINDS_KEY: table_file.kinds,
            FILE_NAMES_KEY: len(table_file.names),
        }
    )
    return manifest_rows
