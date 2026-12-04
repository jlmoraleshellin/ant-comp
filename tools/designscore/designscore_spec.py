"""Names, file layout and the per-row result format of designscore (standard library only).

The manifest builder, the worker and the collector all read this module, so the column list and
the raw file layout cannot drift apart. The worker runs in a slim image with no pandas: nothing
that needs pandas lives here (see designscore_frame.py).

Per submission dir <leaf>/.submissions/<NN>/:

  designscore_tasks/scores.tsv       what the builder computed, one row per RANKED row (the rank set)
  designscore_tasks/task_0.tsv       the names this submission materialises (one per line)
  designscore_tasks/run.json         the run's audit record (flags, md5s, counts)
  designscore_tasks/designscore_score_module.py   copy of the user's module, as it was run
  <name>.tsv                         per-row result the collector reads

Per-row <name>.tsv header: name, status, path, [score], [rank], score_is_na, [group_key], script_md5.
score / rank are present only when asked for; group_key only when ranked within groups. score_is_na,
group_key and script_md5 are raw audit fields: the collector reads them but never writes them as
table columns.
"""

import csv
import hashlib
from pathlib import Path

NO_INPUT_COLUMN = "not applicable"

TASKS_DIRNAME = "designscore_tasks"
SCORES_FILE = "scores.tsv"
RUN_RECORD_FILE = "run.json"
MODULE_COPY = "designscore_score_module.py"
SIGNATURE_KEY = "designscore_signature"

# Bare collected column names; the driver prefixes the leaf: designscore[_<label>]_score.
SCORE = "score"
RANK = "rank"
OUTPUT_COLUMNS = (SCORE, RANK)

SCORES_HEADER = ["name", "score", "rank", "score_is_na", "group_key"]


def result_header(outputs: list[str], grouped: bool) -> list[str]:
    """Header of a per-row <name>.tsv for the outputs asked for."""
    return [
        "name",
        "status",
        "path",
        *[c for c in OUTPUT_COLUMNS if c in outputs],
        "score_is_na",
        *(["group_key"] if grouped else []),
        "script_md5",
    ]


def md5_bytes(data: bytes) -> str:
    return hashlib.md5(data).hexdigest()


def md5_file(path: Path) -> str:
    return md5_bytes(path.read_bytes())


def digest(pairs: list[tuple[str, str]]) -> str:
    """md5 over (name, value) pairs sorted by name: independent of row order."""
    return md5_bytes("\n".join(f"{n}\t{v}" for n, v in sorted(pairs)).encode())


def write_tsv(path: Path, header: list[str], rows: list[list[str]]) -> None:
    with open(path, "w", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n", quoting=csv.QUOTE_NONE, escapechar=None)
        writer.writerow(header)
        writer.writerows(rows)


def read_scores_file(path: Path) -> dict[str, dict[str, str]]:
    """scores.tsv as {name: {column: text}}; a repeated name or a wrong header raises."""
    with open(path, newline="") as f:
        reader = csv.reader(f, delimiter="\t", quoting=csv.QUOTE_NONE)
        rows = list(reader)
    if not rows or rows[0] != SCORES_HEADER:
        raise ValueError(f"{path}: header is {rows[0] if rows else None}, expected {SCORES_HEADER}")
    out: dict[str, dict[str, str]] = {}
    for line_no, row in enumerate(rows[1:], start=2):
        if len(row) != len(SCORES_HEADER):
            raise ValueError(f"{path} line {line_no}: {len(row)} cells, expected {len(SCORES_HEADER)}")
        if row[0] in out:
            raise ValueError(f"{path} line {line_no}: name {row[0]!r} repeated")
        out[row[0]] = dict(zip(SCORES_HEADER, row))
    return out
