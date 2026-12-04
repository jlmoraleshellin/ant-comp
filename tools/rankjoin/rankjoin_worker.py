#!/usr/bin/env python3
"""Per-task step of rankjoin: looks each row name up in the table file by exact string equality.

Per row, writes <name>.tsv (one row). Every refusal is an 'error: ...' row with every value empty
(NA), never 0; a row that is simply not in the file is status OK with in_file 0.
"""

import argparse
import csv
import sys
from pathlib import Path

import rankjoin_spec as spec


def write_tsv(path: Path, header: list[str], row: list[str]) -> None:
    with open(path, "w", newline="") as f:
        writer = csv.writer(f, delimiter="\t")
        writer.writerow(header)
        writer.writerow(row)


def main() -> None:
    ap = argparse.ArgumentParser(description="Attach table-file columns to rows by exact name.")
    ap.add_argument("--task-file", type=Path, required=True)
    ap.add_argument("--table-file", type=Path, required=True)
    ap.add_argument("--expected-md5", required=True)
    ap.add_argument("--columns", required=True)
    ap.add_argument("--out-dir", type=Path, required=True)
    args = ap.parse_args()

    columns = spec.parse_columns(args.columns)
    header = ["name", "status", "path", "in_file", "file_md5", *columns]
    names = [line.rstrip("\n") for line in args.task_file.open() if line.strip()]

    table_file = None
    problem = None
    seen_md5 = ""
    try:
        seen_md5 = spec.file_md5(args.table_file) if args.table_file.is_file() else ""
        if seen_md5 and seen_md5 != args.expected_md5:
            raise ValueError(f"table file md5 is {seen_md5}, the run was submitted with {args.expected_md5}")
        table_file = spec.read_table_file(args.table_file, columns)
    except Exception as e:  # noqa: BLE001 - errors are recorded as data
        problem = f"error: {e}"
        print(problem, file=sys.stderr)

    for name in names:
        if table_file is None:
            row = [name, problem, "", "", seen_md5, *[""] * len(columns)]
        elif name in table_file.values:
            row = [name, "OK", "", "1", table_file.md5, *[table_file.values[name][c] for c in columns]]
        else:
            row = [name, "OK", "", "0", table_file.md5, *[""] * len(columns)]
        write_tsv(args.out_dir / f"{name}.tsv", header, row)
    print(f"{len(names)} rows written, table file {'unreadable' if table_file is None else 'read'}")


if __name__ == "__main__":
    main()
