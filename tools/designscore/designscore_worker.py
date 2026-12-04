#!/usr/bin/env python3
"""Per-task step of designscore: turns the builder's scores.tsv into the per-row <name>.tsv files.

Computes nothing: the score, rank and group key were computed by the manifest builder over the whole
ranked set (a rank needs every row) and written to scores.tsv. This step checks that file's md5
against the one the run was submitted with, then writes one result per name of the task file. Every
refusal is an 'error: ...' row with every value empty (NA), never 0. Standard library only.
"""

import argparse
import sys
from pathlib import Path

import designscore_spec as spec


def main() -> None:
    ap = argparse.ArgumentParser(description="Write per-row designscore results from scores.tsv.")
    ap.add_argument("--task-file", type=Path, required=True)
    ap.add_argument("--scores-file", type=Path, required=True)
    ap.add_argument("--expected-md5", required=True)
    ap.add_argument("--script-md5", required=True)
    ap.add_argument("--outputs", required=True, help="comma-separated: score, rank, or both")
    ap.add_argument("--grouped", choices=("0", "1"), required=True)
    ap.add_argument("--out-dir", type=Path, required=True)
    args = ap.parse_args()

    outputs = [c for c in args.outputs.split(",") if c]
    unknown = [c for c in outputs if c not in spec.OUTPUT_COLUMNS]
    if not outputs or unknown:
        raise SystemExit(f"--outputs {args.outputs!r}: expected score, rank or both")
    grouped = args.grouped == "1"
    header = spec.result_header(outputs, grouped)
    names = [line.rstrip("\n") for line in args.task_file.open() if line.strip()]

    scores = None
    problem = None
    try:
        seen = spec.md5_file(args.scores_file) if args.scores_file.is_file() else ""
        if seen != args.expected_md5:
            raise ValueError(f"scores file md5 is {seen or 'absent'}, the run was submitted with {args.expected_md5}")
        scores = spec.read_scores_file(args.scores_file)
    except Exception as e:  # noqa: BLE001 - errors are recorded as data
        problem = f"error: {e}"
        print(problem, file=sys.stderr)

    for name in names:
        values = {"name": name, "path": "", "script_md5": args.script_md5}
        if scores is None:
            values["status"] = problem
        elif name not in scores:
            values["status"] = "error: name not in scores.tsv"
        else:
            r = scores[name]
            values["status"] = "OK"
            values["score"] = r["score"]
            values["rank"] = r["rank"]
            values["score_is_na"] = r["score_is_na"]
            values["group_key"] = r["group_key"]
        spec.write_tsv(args.out_dir / f"{name}.tsv", header, [[values.get(c, "") for c in header]])
    print(f"{len(names)} rows written, scores file {'unreadable' if scores is None else 'read'}")


if __name__ == "__main__":
    main()
