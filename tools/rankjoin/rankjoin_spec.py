"""Table-file grammar and column names of rankjoin (stdlib only).

The manifest builder, the worker and the collector all read this module, so the file rules, every
refusal and the column list cannot drift apart.

  name<TAB>rank<TAB>score<TAB>tier        header row; the first column is `name`, exact row names
  --columns rank,score,tier               file columns to attach, lowercase letters, digits, underscores
"""

import csv
import hashlib
import io
import re
from collections import Counter
from dataclasses import dataclass
from pathlib import Path

NO_INPUT_COLUMN = "not applicable"
NAME_HEADER = "name"
RESERVED_COLUMNS = ("in_file", "file_md5", "status", "path")
MAX_LISTED = 10

_COLUMN = re.compile(r"[a-z][a-z0-9_]*")
_INT = re.compile(r"[+-]?\d+")
_FLOAT = re.compile(r"[+-]?(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?")
_NULL_TOKENS = frozenset({"", "na", "nan", "null", "none", "inf", "-inf", "+inf", "infinity", "-infinity"})

KIND_TYPES: dict[str, type] = {"int": int, "float": float, "str": str}


@dataclass(frozen=True)
class TableFile:
    md5: str
    names: list[str]
    kinds: dict[str, str]
    values: dict[str, dict[str, str]]


def parse_columns(text: str) -> list[str]:
    columns = [c.strip() for c in text.split(",")]
    if not text.strip() or "" in columns:
        raise ValueError(f"--columns {text!r}: expected comma-separated file column names, none empty.")
    for column in columns:
        if not _COLUMN.fullmatch(column):
            raise ValueError(
                f"--columns: {column!r} is not lowercase letters, digits and underscores starting "
                f"with a letter; it becomes part of the table column name."
            )
        if column in RESERVED_COLUMNS:
            raise ValueError(
                f"--columns: {column!r} would collide with the tool's own column "
                f"rankjoin_<label>_{column}; reserved: {', '.join(RESERVED_COLUMNS)}."
            )
    repeated = sorted({c for c in columns if columns.count(c) > 1})
    if repeated:
        raise ValueError(f"--columns lists {', '.join(repeated)} more than once.")
    return columns


def file_md5(path: Path) -> str:
    return hashlib.md5(path.read_bytes()).hexdigest()


def listed(items: list[str]) -> str:
    shown = ", ".join(items[:MAX_LISTED])
    return f"{shown} (and {len(items) - MAX_LISTED} more)" if len(items) > MAX_LISTED else shown


def _kind(texts: list[str]) -> str:
    if all(_INT.fullmatch(t) for t in texts):
        return "int"
    if all(_INT.fullmatch(t) or _FLOAT.fullmatch(t) for t in texts):
        return "float"
    return "str"


def read_table_file(path: Path, columns: list[str]) -> TableFile:
    if not path.is_file():
        raise ValueError(
            f"table file {path} does not exist. On Modal it must be on the runs Volume (for "
            f"example <run_dir>/inputs/), because the tasks read it from there."
        )
    raw = path.read_bytes()
    try:
        text = raw.decode("utf-8")
    except UnicodeDecodeError as e:
        raise ValueError(f"table file {path} is not UTF-8 text: {e}.") from None
    rows = list(csv.reader(io.StringIO(text, newline=""), delimiter="\t", quoting=csv.QUOTE_NONE))
    if not rows or not rows[0]:
        raise ValueError(f"table file {path} is empty.")
    header = rows[0]
    if header[0] != NAME_HEADER:
        elsewhere = f" ('{NAME_HEADER}' is column {header.index(NAME_HEADER) + 1})" if NAME_HEADER in header else ""
        raise ValueError(
            f"table file {path}: the first header cell is {header[0]!r}, it must be "
            f"{NAME_HEADER!r}{elsewhere}. A byte-order mark or a space also shows here."
        )
    repeated = [h for h, n in Counter(header).items() if n > 1]
    if repeated:
        raise ValueError(f"table file {path}: header repeats {', '.join(repr(h) for h in repeated)}.")
    absent = [c for c in columns if c not in header]
    if absent:
        raise ValueError(f"table file {path}: --columns {', '.join(absent)} not in the header ({', '.join(header)}).")
    if len(rows) == 1:
        raise ValueError(f"table file {path} has a header and no data rows.")

    index = {c: header.index(c) for c in columns}
    names: list[str] = []
    values: dict[str, dict[str, str]] = {}
    for line_no, row in enumerate(rows[1:], start=2):
        if len(row) != len(header):
            raise ValueError(f"table file {path} line {line_no}: {len(row)} cells, the header has {len(header)}.")
        name = row[0]
        if not name:
            raise ValueError(f"table file {path} line {line_no}: empty name.")
        names.append(name)
        values[name] = {}
        for column, i in index.items():
            if row[i].strip().lower() in _NULL_TOKENS:
                raise ValueError(
                    f"table file {path} line {line_no}: {column} is {row[i]!r}. An empty or NA "
                    f"cell is refused, so that NA in the table always means 'not in the file'."
                )
            values[name][column] = row[i]
    repeated = [n for n, count in Counter(names).items() if count > 1]
    if repeated:
        raise ValueError(f"table file {path}: {len(repeated)} name(s) repeated: {listed(repeated)}.")

    kinds = {c: _kind([values[n][c] for n in names]) for c in columns}
    return TableFile(hashlib.md5(raw).hexdigest(), names, kinds, values)


def collected_columns(columns: list[str], kinds: dict[str, str]) -> dict[str, type]:
    """Bare collected column names, in table order; the driver prefixes ``rankjoin_<label>_``."""
    cols: dict[str, type] = {"in_file": int, "file_md5": str}
    for column in columns:
        cols[column] = KIND_TYPES[kinds[column]]
    return cols
