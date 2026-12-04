"""Pair ``design_ph.py``'s sequences with its metrics rows, and say how.

THE JOIN IS THE RISK. Sequences come from ``<stem>.fa`` and numbers from
``<stem>.metrics.csv``; if their orders diverge, every design silently inherits
another's ``ddE_mean``. ``align_entries`` returns a ``Join`` whose ``mode`` records
which pairing was used and is published as ``join_mode``:

  1. ``key`` on the design id (header first token == metrics ``name``), or on
     ``(id, lambda)`` when ids repeat; ``lambda`` and ``mutations`` are then
     cross-checked (``join_checked_fields``). The rounded echoes (``dE_complex``,
     ``ddE``) are never compared: the header prints 3 decimals, the CSV 4.
  2. ``key`` on shared identity ``key=value`` header fields (headers without an id).
  3. ``positional``, only when no key exists: counts equal, shared fields compared.
  4. ``failed``: counts differ, key value sets disagree, a cross-checked field
     disagrees, or a metrics row overflows its header. The parent then gets ONE
     ``error`` row with the evidence, never numbers it cannot place.

``align_ext`` pairs the optional ``<stem>.ext.fa`` (the full-length sequence) the
same way, reporting through ``ext_join_mode`` / ``ext_status``.
"""

import csv
import re
from pathlib import Path
from typing import Any, NamedTuple

import pandas as pd

# Header fields that identify a draw; a shared measurement would contradict a pairing.
IDENTITY_FIELDS = frozenset(
    {"lambda", "lam", "sample", "seed", "index", "design", "id", "name"}
)

# Key csv.DictReader files surplus fields under; such a row is shifted, hence an error.
OVERFLOW_KEY = "__overflow__"

# Preamble (input echo) headers, matched exactly: a substring would drop a real design.
PREAMBLE_HEADERS = {
    "_init_sequence",
    "init",
    "init_sequence",
    "native",
    "native_sequence",
    "input",
    "input_sequence",
    "seed",
    "seed_sequence",
    "wt",
}




def parse_fasta(path: Path, join: str = "") -> list[tuple[str, str]]:
    """``[(header, sequence)]`` in file order; the header excludes the leading '>'.

    ``join`` glues a wrapped sequence's lines: ``""`` for canonical FASTA, ``" "`` for
    ``.ext.fa``, whose tokens would otherwise fuse (``GLU-DHIS-S``).
    """
    entries: list[tuple[str, str]] = []
    header: str | None = None
    seq: list[str] = []
    for line in path.read_text().splitlines():
        line = line.strip()
        if line.startswith(">"):
            if header is not None:
                entries.append((header, join.join(seq)))
            header, seq = line[1:].strip(), []
        elif line and header is not None:
            seq.append(line)
    if header is not None:
        entries.append((header, join.join(seq)))
    return entries


def parse_header(header: str) -> dict[str, str]:
    """``key=value`` fields of a comma-separated FASTA header.

    A bare ``<word>_<int>`` token (``gen_sample_0``) becomes a field so it can serve
    as a join key; any other bare token is ignored.
    """
    fields: dict[str, str] = {}
    for part in header.split(","):
        part = part.strip()
        if not part:
            continue
        if "=" in part:
            key, value = part.split("=", 1)
            fields[key.strip()] = value.strip()
            continue
        head, _, tail = part.rpartition("_")
        if head and tail.isdigit():
            fields[head] = tail
    return fields


def read_metrics(path: Path) -> tuple[list[str], list[dict[str, str]], int]:
    """``(column order, rows, n_overflow)`` of a metrics CSV, every value kept as text.

    Coercion happens once, visibly, in ``_as_number``. ``n_overflow`` counts rows with
    MORE fields than the header: their values are shifted, so the caller must error.
    """
    n_overflow = 0
    with open(path, newline="") as f:
        reader = csv.DictReader(f, restkey=OVERFLOW_KEY)
        columns = [c for c in (reader.fieldnames or []) if c]
        rows: list[dict[str, str]] = []
        for raw in reader:
            if raw.get(OVERFLOW_KEY):
                n_overflow += 1
            rows.append(
                {
                    k: (v if v is not None else "")
                    for k, v in raw.items()
                    if k and k != OVERFLOW_KEY
                }
            )
    return columns, rows, n_overflow


def _as_number(text: str) -> Any:
    """'3' -> 3, '0.25' -> 0.25, 'abc' -> 'abc', '' -> NA. Never 0 for a missing value."""
    text = text.strip()
    if text == "":
        return pd.NA
    try:
        return int(text)
    except ValueError:
        pass
    try:
        return float(text)
    except ValueError:
        return text


def _norm(text: str) -> str:
    """Join-key normalisation: numbers compare as numbers ('0.250' == '0.25')."""
    text = text.strip()
    try:
        return repr(float(text))
    except ValueError:
        return text.casefold()


# --- the join ---


class Join(NamedTuple):
    """The outcome of pairing FASTA entries with metrics rows.

    ``mode`` is "key" | "positional" | "failed"; ``keys`` the fields rows were matched
    on; ``checked`` the shared fields compared value by value (empty with "positional"
    means nothing corroborated the order); ``pairs`` (entry, row) in FASTA order;
    ``note`` why it failed.
    """

    mode: str
    keys: list[str]
    checked: list[str]
    pairs: list[tuple[tuple[str, str], dict[str, str]]]
    note: str = ""


def is_identity_field(name: str, bare: set[str]) -> bool:
    """Is this header field an IDENTIFIER of a draw, rather than a measurement?

    Only identifiers may key or cross-check a join: comparing a rounded ``seq_rec=0.43``
    with the CSV's full precision would fail a correct pairing.
    """
    return name.casefold() in IDENTITY_FIELDS or name in bare


def bare_field_names(header: str) -> set[str]:
    """Fields ``parse_header`` made from bare ``<word>_<int>`` tokens.

    Positional identifiers by construction (``gen_sample_0``).
    """
    names: set[str] = set()
    for part in header.split(","):
        part = part.strip()
        if not part or "=" in part:
            continue
        head, _, tail = part.rpartition("_")
        if head and tail.isdigit():
            names.add(head)
    return names


def shared_fields(
    headers: list[dict[str, str]], columns: list[str], bare: set[str]
) -> list[str]:
    """Identity fields that EVERY header carries and a metrics column also names."""
    if not headers:
        return []
    lower_to_col = {c.casefold(): c for c in columns}
    return [
        k
        for k in headers[0]
        if k.casefold() in lower_to_col
        and all(k in h for h in headers)
        and is_identity_field(k, bare)
    ]


def first_token(header: str) -> str:
    """The first comma-separated token of a FASTA header.

    For a design this is its id (the metrics ``name``); for the echo, ``<stem>_native``.
    """
    return header.split(",")[0].strip()


# Stage-1 seeds under --seed-mode generate (design_ph.py:1772-1779): not designs.
_STAGE1_SEED_RE = r"stage1_seed_s\d+"


def is_preamble_header(header: str, stem: str | None) -> bool:
    """Is this header a non-design entry (the input echo, or a stage-1 seed)?

    Exact match on the whole first token, bare or as ``<stem>_<name>`` (what design_ph
    writes, e.g. ``<stem>_native``, ``<stem>_stage1_seed_s0``). Never a substring:
    ``>native_like_lam0_s0`` is a design.
    """
    token = first_token(header).casefold()
    if token in PREAMBLE_HEADERS:
        return True
    if not stem:
        return False
    prefix = f"{stem.casefold()}_"
    if not token.startswith(prefix):
        return False
    rest = token[len(prefix) :]
    return rest in PREAMBLE_HEADERS or re.fullmatch(_STAGE1_SEED_RE, rest) is not None


def drop_preamble(
    entries: list[tuple[str, str]], stem: str | None = None
) -> tuple[list[tuple[str, str]], int]:
    """Strip a leading echo of the input sequence, if the header says that is what it is."""
    dropped = 0
    while entries and is_preamble_header(entries[0][0], stem):
        entries = entries[1:]
        dropped += 1
    return entries, dropped


# Metrics columns that may hold the design id (design_ph writes ``name``).
DESIGN_ID_COLUMNS = ("name",)

# Identifiers cross-checked after pairing (never measurements: header 3 dp, CSV 4 dp).
CROSS_CHECKS: tuple[tuple[str, str, str], ...] = (
    ("lambda", "lambda", "number"),
    ("mutations", "n_mutations", "int"),
)


def _agree(header_text: str, metrics_text: str, kind: str) -> bool:
    """Do a header field and a metrics cell carry the same identifier value?"""
    a, b = header_text.strip(), metrics_text.strip()
    if a == "" or b == "":
        return True  # nothing to contradict; absence is not disagreement
    try:
        if kind == "int":
            return int(round(float(a))) == int(round(float(b)))
        return float(a) == float(b)
    except ValueError:
        return _norm(a) == _norm(b)


def _design_id_join(
    entries: list[tuple[str, str]],
    headers: list[dict[str, str]],
    columns: list[str],
    rows: list[dict[str, str]],
) -> Join | None:
    """Pair on the design id: the header's first token and the metrics ``name`` cell.

    ``None`` when no id evidence exists, so the shared-field logic runs. A contradiction
    (different draws, a disagreeing identifier) is a failed join, never a positional
    guess. Only this join tells apart draws identical in sequence and ddE (_s0 vs _s1).
    """
    if not entries or not rows:
        return None
    lower_to_col = {c.casefold(): c for c in columns}
    id_col = next(
        (lower_to_col[c] for c in DESIGN_ID_COLUMNS if c in lower_to_col), None
    )
    if id_col is None:
        return None

    lam_col = lower_to_col.get("lambda")
    h_ids: list[tuple[str, ...]] = [(first_token(h),) for h, _ in entries]
    m_ids: list[tuple[str, ...]] = [(str(r.get(id_col, "")).strip(),) for r in rows]
    key_names = [id_col]

    # If ids repeat (multi-lambda sweep?), (id, lambda) is still a key, never position.
    if not all(i[0] for i in h_ids) or len(set(h_ids)) != len(h_ids):
        if lam_col is None or not all("lambda" in h for h in headers):
            return None  # genuinely no key; the shared-field logic may still find one
        h_ids = [(first_token(h), _norm(hdr["lambda"]))
                 for (h, _), hdr in zip(entries, headers)]
        m_ids = [(str(r.get(id_col, "")).strip(), _norm(str(r.get(lam_col, ""))))
                 for r in rows]
        key_names = [id_col, lam_col]
        if not all(i[0] for i in h_ids) or len(set(h_ids)) != len(h_ids):
            return Join(
                "failed", [], key_names, [],
                f"the FASTA design ids are not unique, and nor is "
                f"({', '.join(key_names)}): {len(set(h_ids))} distinct key(s) over "
                f"{len(h_ids)} entries, so no two draws can be told apart",
            )

    label = ",".join(key_names)
    if not all(i[0] for i in m_ids) or len(set(m_ids)) != len(m_ids):
        return Join(
            "failed", [], key_names, [],
            f"the metrics key ({label}) is not unique ({len(set(m_ids))} distinct "
            f"value(s) over {len(m_ids)} row(s)), so it cannot identify a draw",
        )
    if set(h_ids) != set(m_ids):
        missing = sorted(":".join(k) for k in set(h_ids) - set(m_ids))
        shown = ", ".join(missing[:3]) + (" …" if len(missing) > 3 else "")
        return Join(
            "failed", [], key_names, [],
            f"FASTA headers and the metrics ({label}) name different draws "
            f"({len(set(h_ids) - set(m_ids))} FASTA id(s) absent from the metrics "
            f"file: {shown})",
        )

    by_id = {m: r for m, r in zip(m_ids, rows)}
    pairs = [(entry, by_id[i]) for entry, i in zip(entries, h_ids)]

    checked = list(key_names)
    for field, column, kind in CROSS_CHECKS:
        col = lower_to_col.get(column.casefold())
        if col is None or not any(field in h for h in headers):
            continue
        compared = 0
        for i, (header, row) in enumerate(zip(headers, [r for _, r in pairs])):
            cell = str(row.get(col, "")).strip()
            # Count a field as checked only where both sides had a value.
            if field not in header or header[field].strip() == "" or cell == "":
                continue
            compared += 1
            if not _agree(header[field], cell, kind):
                return Join(
                    "failed", [], checked + [col], [],
                    f"design id pairing contradicted at entry {i} "
                    f"({':'.join(h_ids[i])!r}): header says {field}={header[field]!r}, "
                    f"metrics column {col!r} says {cell!r}",
                )
        if compared and col not in checked:
            checked.append(col)
    return Join("key", key_names, checked, pairs)


def align_entries(
    entries: list[tuple[str, str]], columns: list[str], rows: list[dict[str, str]]
) -> Join:
    """Pair FASTA entries with metrics rows using shared identity fields as evidence."""
    raw = [h for h, _ in entries]
    headers = [parse_header(h) for h in raw]
    bare = set().union(*(bare_field_names(h) for h in raw)) if raw else set()

    # Strongest evidence first: the design id, which the program writes on both sides.
    id_join = _design_id_join(entries, headers, columns, rows)
    if id_join is not None:
        return id_join

    shared = shared_fields(headers, columns, bare)
    lower_to_col = {c.casefold(): c for c in columns}

    def metric(row: dict[str, str], field: str) -> str:
        return row.get(lower_to_col[field.casefold()], "")

    if shared and rows:
        h_keys = [tuple(_norm(h[k]) for k in shared) for h in headers]
        m_keys = [tuple(_norm(metric(r, k)) for k in shared) for r in rows]
        unique = len(set(h_keys)) == len(h_keys) and len(set(m_keys)) == len(m_keys)
        if unique:
            if set(h_keys) != set(m_keys):
                # Unique keys with different value sets: the files do not correspond.
                return Join(
                    "failed", [], shared, [],
                    f"shared field(s) {', '.join(shared)} are unique in both files but "
                    f"name different draws ({len(set(h_keys) - set(m_keys))} FASTA "
                    f"value(s) absent from the metrics file)",
                )
            by_key = {tuple(_norm(metric(r, k)) for k in shared): r for r in rows}
            pairs = [
                (entry, by_key[tuple(_norm(h[k]) for k in shared)])
                for entry, h in zip(entries, headers)
            ]
            return Join("key", shared, shared, pairs)

    if len(entries) != len(rows):
        # checked stays []: nothing was compared, so naming fields would overclaim.
        return Join(
            "failed", [], [], [],
            f"{len(entries)} FASTA entries vs {len(rows)} metrics rows, and no shared "
            f"join key in the headers",
        )

    pairs = list(zip(entries, rows))
    # A non-unique shared field (lambda) still corroborates a positional pairing.
    for field in shared:
        for i, ((header, _), row) in enumerate(pairs):
            want, got = _norm(headers[i][field]), _norm(metric(row, field))
            if want != got:
                return Join(
                    "failed", [], shared, [],
                    f"positional pairing contradicted at entry {i}: header says "
                    f"{field}={headers[i][field]!r}, metrics row says "
                    f"{metric(row, field)!r} ({header!r})",
                )
    return Join("positional", [], shared, pairs)


class ExtJoin(NamedTuple):
    """The outcome of pairing the extended FASTA onto the canonical one.

    As ``Join``, with "missing" for an absent ``.ext.fa``; ``seqs`` are the extended
    sequences in the order of ``entries``.
    """

    mode: str
    checked: list[str]
    seqs: list[str]
    note: str = ""


def align_ext(
    entries: list[tuple[str, str]], ext_entries: list[tuple[str, str]]
) -> ExtJoin:
    """Extended sequences in the order of ``entries``, mirroring ``align_entries``.

    The caller records the outcome in ``ext_status`` / ``ext_checked_fields``.
    """
    if not ext_entries:
        return ExtJoin("missing", [], [])
    raw = [h for h, _ in entries]
    ext_raw = [h for h, _ in ext_entries]
    headers = [parse_header(h) for h in raw]
    ext_headers = [parse_header(h) for h in ext_raw]
    bare = set().union(*(bare_field_names(h) for h in raw + ext_raw))

    # Strongest evidence first, as in _design_id_join (.ext.fa repeats the headers).
    h_ids: list[tuple[str, ...]] = [(first_token(h),) for h in raw]
    e_ids: list[tuple[str, ...]] = [(first_token(h),) for h in ext_raw]
    key_names = ["design_id"]
    usable = (
        all(i[0] for i in h_ids)
        and all(i[0] for i in e_ids)
        and len(set(h_ids)) == len(h_ids)
        and len(set(e_ids)) == len(e_ids)
    )
    # Composite fallback as in _design_id_join; pairing by position would be a guess.
    if not usable and all("lambda" in h for h in headers + ext_headers):
        h_ids = [(first_token(r), _norm(h["lambda"])) for r, h in zip(raw, headers)]
        e_ids = [(first_token(r), _norm(h["lambda"]))
                 for r, h in zip(ext_raw, ext_headers)]
        key_names = ["design_id", "lambda"]
        usable = (
            all(i[0] for i in h_ids)
            and all(i[0] for i in e_ids)
            and len(set(h_ids)) == len(h_ids)
            and len(set(e_ids)) == len(e_ids)
        )
        if not usable:
            return ExtJoin(
                "failed", key_names, [],
                f"neither the design id nor ({', '.join(key_names)}) is unique across "
                f"the two FASTAs, so no two draws can be told apart",
            )
    if usable:
        if set(h_ids) != set(e_ids):
            return ExtJoin(
                "failed", key_names, [],
                f"the canonical and extended FASTAs name different draws "
                f"({len(set(h_ids) - set(e_ids))} canonical id(s) absent from "
                f"the .ext.fa)",
            )
        by_id = {i: h for i, h in zip(e_ids, ext_headers)}
        seq_by_id = {i: seq for i, (_, seq) in zip(e_ids, ext_entries)}
        checked = list(key_names)
        for field, _column, kind in CROSS_CHECKS:
            if field in checked or not any(field in h for h in headers):
                continue
            compared = 0
            for i, (h, ident) in enumerate(zip(headers, h_ids)):
                other = by_id[ident]
                # Both sides must carry a value for the field to count as checked.
                if (field not in h or field not in other
                        or h[field].strip() == "" or other[field].strip() == ""):
                    continue
                compared += 1
                if not _agree(h[field], other[field], kind):
                    return ExtJoin(
                        "failed", checked + [field], [],
                        f"design id pairing contradicted at entry {i} "
                        f"({':'.join(ident)!r}): canonical header says "
                        f"{field}={h[field]!r}, extended header says "
                        f"{other[field]!r}",
                    )
            if compared:
                checked.append(field)
        return ExtJoin("key", checked, [seq_by_id[i] for i in h_ids])

    shared = (
        [
            k
            for k in headers[0]
            if all(k in h for h in headers + ext_headers) and is_identity_field(k, bare)
        ]
        if headers
        else []
    )

    if shared:
        h_keys = [tuple(_norm(h[k]) for k in shared) for h in headers]
        e_keys = [tuple(_norm(h[k]) for k in shared) for h in ext_headers]
        if len(set(h_keys)) == len(h_keys) and len(set(e_keys)) == len(e_keys):
            if set(h_keys) != set(e_keys):
                return ExtJoin(
                    "failed", shared, [],
                    f"shared field(s) {', '.join(shared)} are unique in both FASTAs but "
                    f"name different draws",
                )
            by_key = {k: seq for k, (_, seq) in zip(e_keys, ext_entries)}
            return ExtJoin("key", shared, [by_key[k] for k in h_keys])

    if len(entries) != len(ext_entries):
        return ExtJoin(
            "failed", [], [],
            f"{len(entries)} canonical sequences vs {len(ext_entries)} extended ones",
        )

    for field in shared:
        for i, (h, e) in enumerate(zip(headers, ext_headers)):
            if _norm(h[field]) != _norm(e[field]):
                return ExtJoin(
                    "failed", shared, [],
                    f"positional pairing contradicted at entry {i}: canonical header "
                    f"says {field}={h[field]!r}, extended header says {e[field]!r}",
                )
    return ExtJoin("positional", shared, [seq for _, seq in ext_entries])


