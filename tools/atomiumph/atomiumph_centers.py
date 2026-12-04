"""Read ``<stem>.centers.json`` and turn the pinned centres into columns.

THE CENTRES ARE PUBLISHED TWICE, for two different readers. ``centers`` is the packed
AUDIT cell (``<index0>:<token>`` joined by ';', 0-BASED, token included): it is the
only record of HIS-S vs HIS-P and NO TOOL PARSES IT. ``centre<k>_idx1`` are plain
1-BASED integers in the SAME ORDER, the form a downstream flag consumes through the
``{expr}`` island layer (one island is one integer), e.g.
``--centers '{atomiumph_centre1_idx1},{atomiumph_centre2_idx1}'``. Both come from one
pass over ``centers.json``, so they cannot disagree about which centre is centre<k>.

``centre<k>_idx1`` IS A POSITION ALONG THE DESIGNED SEQUENCE OF THIS ROW
(``atomiumph_sequence``). Where an index into that sequence is a position along no
single chain -- ``--output-scope all``, or ``--binder-chains`` naming more than one
chain -- the columns are NA and ``centres_idx1_basis`` says which refusal fired,
never a plausible wrong number. ``n_centres_idx1`` must equal ``n_centers``.

``dE_complex`` / ``dE_apo`` are ``;``-joined per-centre strings: the numeric column
keeps a single value (NA with several centres) and ``<name>_centres`` the verbatim
string; ``ddE_centres`` and ``ddE_min`` derive from them (design_ph.py:1859-1877).
"""

import json
import re
from pathlib import Path
from typing import Any, NamedTuple

import pandas as pd

# Target-dependent columns, blanked under --binder-alone (NA numeric, "" text).
TARGET_DEPENDENT_NUMERIC = (
    "dE_apo",
    "dE_apo_mean",
    "ddE",
    "ddE_mean",
    "ddE_min",
    "interface_fraction",
    "charge_field_min",
    "charge_field_max",
)
TARGET_DEPENDENT_TEXT = ("dE_apo_centres", "ddE_centres")

# Per-centre ``;``-joined strings (design_ph.py:1859-1860); see per_centre_energies.
PER_CENTRE_COLUMNS = ("dE_complex", "dE_apo")

# How many centres get a numeric ``centre<k>_idx1`` column. Cap, not a limit on the
# run: ``--centers-per-type`` defaults to 2 and multiplies by the number of token types
# (his_p/his_s 1, acid_p 2, all_p 3), so 2/4/6 centres are the defaults and a raised
# --centers-per-type reaches more. 12 covers --centers-per-type up to 12 for the two
# His modes, 6 for acid_p and 4 for all_p, at one integer column each. Truncation is
# NEVER silent: ``n_centres_idx1`` < ``n_centers`` and ``centres_idx1_basis`` says
# 'truncated', and ``centers`` keeps every centre.
MAX_CENTRE_COLUMNS = 12



_CENTER_LIST_KEYS = ("centers", "selected_centers", "chosen_centers", "pinned_centers")
_CHAIN_KEYS = ("chain", "chain_id", "chain_name", "binder_chain", "asym_id")
# Most explicit first; the matched key is reported in ``centers_resnum_key``.
# ``index``/``idx`` ride at the END so no existing match changes: _first returns the
# first PRESENT key, so appending can only rescue an entry that matched nothing before.
# Every member of _INDEX0_KEYS must appear here or the index0 branch is unreachable.
_RESNUM_KEYS = (
    "resnum", "res_num", "res_id", "resi", "residue", "seqpos", "position", "pos",
    "index", "idx",
)
# Keys read as 0-based indices: only these get ``_index0`` and the sequence check.
_INDEX0_KEYS = frozenset({"position", "pos", "seqpos", "index", "idx"})
if not _INDEX0_KEYS <= set(_RESNUM_KEYS):  # not assert: -O would strip the guard
    raise RuntimeError(
        f"index0 key(s) {sorted(_INDEX0_KEYS - set(_RESNUM_KEYS))} are not in "
        f"_RESNUM_KEYS, so _first can never match them and the index0 branch is "
        f"unreachable: every centre would refuse with a misleading basis."
    )
# Keys that may carry the protonation TOKEN; only a full token (HIS-S, ASP) counts.
_STATE_KEYS = ("token", "state", "target_state", "microstate", "residue_state", "aa")
# One key, not aliases (a bare ``score`` could be anything); collected as the minimum.
_PLACEMENT_KEYS = ("placement_score",)

# Keys that record which positions could move; design_ph writes ``free_positions``.
_REDESIGN_KEYS = (
    "n_redesign",
    "free_positions",
    "redesign_set",
    "redesign_positions",
    "redesign",
)

THREE_TO_ONE = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q",
    "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K",
    "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W",
    "TYR": "Y", "VAL": "V",
}
ONE_LETTERS = frozenset(THREE_TO_ONE.values())


def residue_letter(token: Any) -> str | None:
    """The 1-letter residue a protonation TOKEN names, or ``None`` if unrecognised.

    From the token, never ``--center-mode``: ``HIS-S`` -> ``H``, ``GLU-D`` -> ``E``; a
    bare 3-letter code works. A bare 1-letter value is NOT accepted: a ``state`` of "S"
    is a protonation state, not serine. ``None`` means "cannot check", i.e. NA.
    """
    head = str(token).split("-")[0].strip().upper()
    if len(head) != 3:
        return None
    return THREE_TO_ONE.get(head)


def _center_token(value: Any) -> str | None:
    """``value`` if it is a protonation token (``XXX`` or ``XXX-Y``), else ``None``."""
    if value is None:
        return None
    text = str(value).strip()
    head = text.split("-")[0]
    return text if len(head) == 3 and head.isalpha() else None


def _parse_metrics_centers(cell: Any) -> set[tuple[int, str]] | None:
    """``{(index, token)}`` from a metrics ``centers`` cell (``10:HIS-S``), or ``None``.

    The multi-centre separator is unverified, so ``;`` ``,`` ``|`` and whitespace are
    accepted; ``None`` becomes NA in the caller, never a failure.
    """
    if cell is None:
        return None
    text = str(cell).strip()
    if not text:
        return None
    out: set[tuple[int, str]] = set()
    for part in re.split(r"[;,|\s]+", text):
        part = part.strip()
        if not part:
            continue
        index_text, sep, token = part.partition(":")
        if not sep:
            return None
        index = _as_index(index_text)
        tok = _center_token(token)
        if index is None or tok is None:
            return None
        out.add((index, tok.upper()))
    return out or None


class Centers(NamedTuple):
    """``columns`` for every child row, plus the evidence kept out of them.

    ``checks`` is ``[(index0, letter, token)]`` for sequence-checking each centre;
    ``pairs`` is ``{(index0, token)}`` for cross-checking a metrics row's own cell.
    ``idx1`` is ``([index0 + 1 | None, ...], basis)`` IN THE ORDER OF ``centers``, kept
    OUT of ``columns`` because whether it may be written depends on the row (see
    ``idx1_columns``): an error row must never carry a position.
    """

    columns: dict[str, Any]
    checks: list[tuple[int, str, str]]
    pairs: set[tuple[int, str]] | None = None
    idx1: tuple[list[int | None], str] = ([], "unavailable")


def _first(mapping: dict, keys: tuple[str, ...]) -> tuple[Any, str]:
    """``(value, key)`` of the first present key, or ``(None, "")``."""
    for key in keys:
        if key in mapping and mapping[key] not in (None, ""):
            return mapping[key], key
    return None, ""


def _as_index(value: Any) -> int | None:
    """``value`` as an integer index, or ``None`` when it is not one."""
    if isinstance(value, bool):
        return None
    if isinstance(value, int):
        return value
    try:
        text = str(value).strip()
        return int(text) if text == str(int(text)) else None
    except (TypeError, ValueError):
        return None


def parse_centers(path: Path | None) -> Centers:
    """Audit columns from ``<stem>.centers.json``, plus the centres to sequence-check.

    Schema: ``{"centers": [{"position": 10, "token": "HIS-S", "placement_score": 0.7}],
    "free_positions": [...], "center_mode": ...}``. ``position`` is a 0-based index into
    the binder chain; there is no chain, residue number or charge-field range
    (``charge_field_*`` stay NA). ``centers_source`` names the key the centres came
    from; ``unparsed`` leaves only the centre columns NA.
    """
    out: dict[str, Any] = {
        "centers": "",
        "n_centers": pd.NA,
        "centers_source": "missing",
        "centers_resnum_key": "",
        "placement_metric": "",
        "redesign_scope": "",
        "placement_score_min": pd.NA,
        "charge_field_min": pd.NA,
        "charge_field_max": pd.NA,
        "n_redesign": pd.NA,
    }
    if path is None or not path.is_file():
        return Centers(out, [], None)
    try:
        obj = json.loads(path.read_text())
    except (OSError, json.JSONDecodeError):
        out["centers_source"] = "unreadable"
        return Centers(out, [], None)

    entries: list | None = None
    source = "unparsed"
    if isinstance(obj, list):
        entries, source = obj, "<root list>"
    elif isinstance(obj, dict):
        for key in _CENTER_LIST_KEYS:
            value = obj.get(key)
            if isinstance(value, list):
                entries, source = value, key
                break

    checks: list[tuple[int, str, str]] = []
    pairs: set[tuple[int, str]] = set()
    pairs_complete = True
    # One slot per entry, in the SAME order as the ``centers`` labels below, so
    # centre<k>_idx1 and the k-th ';'-joined entry of atomiumph_centers can never
    # disagree about which centre is centre<k>. None = this entry's number is not a
    # 0-based index (so +1 would be a guess); any None makes the whole row refuse.
    idx1_values: list[int | None] = []
    # The FIRST reason an entry got no position, or None when every entry got one.
    idx1_refusal: str | None = None
    if entries is not None:
        labels, resnum_keys = [], []
        placements: list[float] = []
        for entry in entries:
            if isinstance(entry, dict):
                placement, _ = _first(entry, _PLACEMENT_KEYS)
                score = _num_or_na(placement) if placement is not None else pd.NA
                if score is not pd.NA:
                    placements.append(float(score)) # type: ignore
                chain, _ = _first(entry, _CHAIN_KEYS)
                resnum, resnum_key = _first(entry, _RESNUM_KEYS)
                state, _ = _first(entry, _STATE_KEYS)
                index = _as_index(resnum)
                token = _center_token(state)
                if index is not None and token is not None:
                    pairs.add((index, token.upper()))
                else:
                    # Inexpressible centre: the set is incomparable, so NA.
                    pairs_complete = False
                # 1-BASED position = 0-based index + 1, and ONLY from an index0 key.
                # Each refusal gets its OWN reason: "not_index0" standing in for three
                # different causes sends a reader looking in the wrong place.
                if not resnum_key:
                    reason = "no_resnum_key"      # none of _RESNUM_KEYS in this entry
                elif resnum_key not in _INDEX0_KEYS:
                    reason = "not_index0"         # a residue NUMBER; +1 would be a guess
                elif index is None or index < 0:
                    # _as_index refuses a float (10.0) and anything non-integral, and a
                    # negative index addresses nothing: both are a malformed number,
                    # not a numbering convention.
                    reason = "bad_index"
                else:
                    reason = None
                if reason is None:
                    idx1_values.append(index + 1)  # type: ignore[operator]
                else:
                    idx1_values.append(None)
                    idx1_refusal = idx1_refusal or reason
                if resnum_key:
                    # Label the numbering convention in the column.
                    resnum_keys.append(
                        f"{resnum_key}_index0"
                        if resnum_key in _INDEX0_KEYS
                        else resnum_key
                    )
                    letter = residue_letter(token) if token is not None else None
                    if resnum_key in _INDEX0_KEYS and index is not None and letter:
                        checks.append((index, letter, str(token)))
                parts = [str(x) for x in (chain, resnum, state) if x is not None]
                labels.append(":".join(parts) if parts else json.dumps(entry, sort_keys=True))
            else:
                labels.append(str(entry))
                pairs_complete = False
                idx1_values.append(None)
                idx1_refusal = idx1_refusal or "not_a_mapping"
        out["centers"] = ";".join(labels)
        out["n_centers"] = len(entries)
        out["centers_resnum_key"] = ",".join(sorted(set(resnum_keys)))
        # Minimum, not mean: one weak centre dooms the placement. NA, never 0.
        out["placement_score_min"] = min(placements) if placements else pd.NA
    out["centers_source"] = source

    if isinstance(obj, dict):
        # placement_metric picks the centres and its default varies by commit.
        for key in ("placement_metric", "redesign_scope"):
            value = obj.get(key)
            if isinstance(value, str) and value:
                out[key] = value
        lo, hi = _charge_field_range(obj)
        out["charge_field_min"], out["charge_field_max"] = lo, hi
        for key in _REDESIGN_KEYS:
            value = obj.get(key)
            if isinstance(value, bool):
                continue
            if isinstance(value, int):
                out["n_redesign"] = value
                break
            if isinstance(value, list):
                out["n_redesign"] = len(value)
                break

    if not idx1_values:
        basis = "unavailable"
    else:
        basis = idx1_refusal or "index0+1"
    return Centers(
        out,
        checks,
        pairs if (pairs and pairs_complete) else None,
        (idx1_values, basis),
    )


def idx1_columns(
    centres: Centers, output_scope: str, binder_chains: str, seq_check: Any
) -> dict[str, Any]:
    """``centre<k>_idx1`` for this row, or NA with ``centres_idx1_basis`` saying why.

    The positions another tool pins (``--centers '{atomiumph_centre1_idx1},...'``):
    1-BASED along the DESIGNED SEQUENCE of this row (``atomiumph_sequence``), in the
    order of the ``centers`` audit cell. There is no direction -- a position is not
    better high or low.

    A number is written only when all five hold, and ``centres_idx1_basis`` names the
    first that did not:

      ``unavailable``        centers.json was absent, unreadable or held no entries.
      ``not_a_mapping``      a centre entry was not a JSON object at all.
      ``no_resnum_key``      a centre entry carried none of the known number keys.
      ``not_index0``         a centre's number came from a resnum/resi-style key, so
                             it is a residue number and +1 would be a guess.
      ``bad_index``          an index0 key whose value is not a non-negative integer
                             (``10.0`` included: one float in a future upstream JSON
                             must not read as a numbering-convention problem).
      ``output_scope_<s>``   the run did not use ``--output-scope binder``, so the
                             designed sequence is the WHOLE COMPLEX ('/'-joined) and
                             the index is not a position along the binder chain. An
                             empty scope (no sidecar) is ``output_scope_unknown``.
      ``multi_binder_chain`` ``--binder-chains`` named MORE THAN ONE chain. The
                             designed sequence is then their CONCATENATION WITH NO
                             '/' separator, so ``check_centers_against_sequence``
                             passes and an index into it is a position along no single
                             chain -- while every consumer (hisbond's --binder-chain,
                             atomium's --fixed-positions) counts along ONE. With
                             chains A(40) and B(55), a centre in A at concatenated
                             position 20 would land on residue 20 of B.
      ``binder_chains_unknown``  the sidecar recorded no ``--binder-chains`` at all
                             (an older leaf), so the one-chain premise is unchecked.
      ``seq_unverified``     ``centers_seq_check`` is not True for this row, so
                             nothing confirmed the designed sequence carries the
                             centre's residue at that index.
      ``seq_check_failed``   the designed sequence CONTRADICTED the centres, so the
                             row is an error row (stamped by the caller, not here).
      ``error_row``          this row is an error row for any other reason: no
                             position is published on one.
      ``truncated``          written, but only the first MAX_CENTRE_COLUMNS of them.
      ``index0+1``           written, all of them.

    ``n_centres_idx1`` is how many were written; it must equal ``n_centers``, and any
    smaller value (0 included) means some centre has no column.
    """
    out: dict[str, Any] = {
        f"centre{k}_idx1": pd.NA for k in range(1, MAX_CENTRE_COLUMNS + 1)
    }
    values, basis = centres.idx1
    if basis != "index0+1":
        # 0 of n is a measurement; nothing parsed at all is NA.
        out["n_centres_idx1"] = 0 if values else pd.NA
        out["centres_idx1_basis"] = basis
        return out
    scope = (output_scope or "").strip()
    if scope != "binder":
        out["n_centres_idx1"] = 0
        out["centres_idx1_basis"] = f"output_scope_{scope or 'unknown'}"
        return out
    # _check_chains stores the list space-separated; accept commas too.
    chains = [c for c in str(binder_chains or "").replace(",", " ").split() if c]
    if not chains:
        # NOT multi_binder_chain: telling a reader the run named more than one chain
        # when it named none is a false diagnosis in the column whose job IS the
        # diagnosis. An older leaf with no sidecar lands here.
        out["n_centres_idx1"] = 0
        out["centres_idx1_basis"] = "binder_chains_unknown"
        return out
    if len(chains) != 1:
        out["n_centres_idx1"] = 0
        out["centres_idx1_basis"] = "multi_binder_chain"
        return out
    if seq_check is not True:
        out["n_centres_idx1"] = 0
        out["centres_idx1_basis"] = "seq_unverified"
        return out
    for k, idx1 in enumerate(values[:MAX_CENTRE_COLUMNS], start=1):
        out[f"centre{k}_idx1"] = idx1
    written = min(len(values), MAX_CENTRE_COLUMNS)
    out["n_centres_idx1"] = written
    out["centres_idx1_basis"] = "index0+1" if written == len(values) else "truncated"
    return out


def check_centers_against_sequence(
    checks: list[tuple[int, str, str]], sequence: str
) -> tuple[Any, str]:
    """Does the designed sequence carry each centre's residue at the centre's index?

    The one check that catches a wrong index base. Returns ``(True, "")``,
    ``(False, why)``, or ``(NA, "")`` when it could not run (no centres or tokens, or a
    multi-chain ``sequence`` under ``--output-scope all``).
    """
    if not checks or not sequence or "/" in sequence:
        return pd.NA, ""
    for index, letter, token in checks:
        if not 0 <= index < len(sequence):
            return False, (
                f"centre {token!r} is at index {index}, outside the "
                f"{len(sequence)}-residue designed sequence"
            )
        if sequence[index] != letter:
            return False, (
                f"centre {token!r} is at index {index}, where the designed sequence "
                f"has {sequence[index]!r} and not the {letter!r} the token names"
            )
    return True, ""


def check_centers_against_metrics(
    pairs: set[tuple[int, str]] | None, cell: Any
) -> tuple[Any, str]:
    """Does this row's ``centers`` cell name the same centres as ``centers.json``?

    Returns ``(True, "")``, ``(False, why)``, or ``(NA, "")`` when either side cannot be
    read as ``(index, token)`` pairs: an unverified separator is never a failure.
    """
    if not pairs:
        return pd.NA, ""
    other = _parse_metrics_centers(cell)
    if other is None:
        return pd.NA, ""
    if other == pairs:
        return True, ""
    only_json = sorted(f"{i}:{t}" for i, t in pairs - other)
    only_csv = sorted(f"{i}:{t}" for i, t in other - pairs)
    return False, (
        f"centers.json names {{{', '.join(sorted(f'{i}:{t}' for i, t in pairs))}}} but "
        f"this row's metrics centers cell names "
        f"{{{', '.join(sorted(f'{i}:{t}' for i, t in other))}}}"
        + (f"; only in centers.json: {', '.join(only_json)}" if only_json else "")
        + (f"; only in the metrics row: {', '.join(only_csv)}" if only_csv else "")
    )


def check_sequence_ext(ext_seq: str, sequence: str) -> tuple[bool, str]:
    """Is ``sequence_ext`` the same molecule as ``sequence``, token for token?

    One token per residue, and every token that resolves to a residue must BE that
    residue; an unresolvable token is skipped (unrecognised is not disagreement).
    """
    tokens = ext_seq.split()
    if not tokens:
        return False, "the extended sequence is empty"
    if len(tokens) != len(sequence):
        return False, (
            f"{len(tokens)} extended token(s) against {len(sequence)} residue(s) in the "
            f"canonical sequence"
        )
    for i, token in enumerate(tokens):
        letter = residue_letter(token)
        if letter is None:
            letter = token.strip().upper() if len(token.strip()) == 1 else None
        if letter is not None and letter != sequence[i]:
            return False, (
                f"token {i} is {token!r} ({letter}) but the canonical sequence has "
                f"{sequence[i]!r} there"
            )
    return True, ""


def split_per_centre(cell: Any) -> list[str]:
    """The per-centre fields of a ``;``-joined metrics cell, in file order."""
    text = "" if cell is None else str(cell).strip()
    return [x.strip() for x in text.split(";")] if text else []


def _floats(parts: list[str]) -> list[float] | None:
    """``parts`` as floats, or ``None`` if any is not finite.

    ``nan`` is rejected: design_ph writes it per centre on the apo side with no target.
    """
    out: list[float] = []
    for part in parts:
        try:
            value = float(part)
        except (TypeError, ValueError):
            return None
        if value != value or value in (float("inf"), float("-inf")):
            return None
        out.append(value)
    return out


class PerCentre(NamedTuple):
    """Per-centre energy columns for ONE design row.

    A non-empty ``note`` means the row contradicts itself: the caller fails the parent.
    """

    columns: dict[str, Any]
    note: str = ""


def per_centre_energies(
    row: dict[str, str], lower_to_col: dict[str, str], n_centers: Any
) -> PerCentre:
    """Split ``dE_complex`` / ``dE_apo`` into numeric, verbatim and derived columns.

    ``ddE_min`` is the point: ``ddE_mean`` cannot tell two half-switching histidines
    from one that carries all of it. Contradictions fail the parent (``note``): counts
    that disagree with each other, the row's ``centers`` cell or ``centers.json``, or a
    ``mean(per-centre ddE)`` more than 2e-3 from the file's ``ddE_mean``.
    Source: design_ph.py:1859-1868.
    """
    out: dict[str, Any] = {
        "dE_complex_centres": "",
        "dE_apo_centres": "",
        "ddE_centres": "",
        "ddE_min": pd.NA,
    }
    raw: dict[str, list[str]] = {}
    for name in PER_CENTRE_COLUMNS:
        col = lower_to_col.get(name.casefold())
        parts = split_per_centre(row.get(col, "")) if col else []
        raw[name] = parts
        out[f"{name}_centres"] = ";".join(parts)

    complex_parts, apo_parts = raw["dE_complex"], raw["dE_apo"]
    if not complex_parts or not apo_parts:
        return PerCentre(out)

    if len(complex_parts) != len(apo_parts):
        return PerCentre(out, (
            f"{len(complex_parts)} per-centre dE_complex value(s) against "
            f"{len(apo_parts)} dE_apo value(s)"
        ))
    # The row's own centres cell; centers.json is compared by centers_match_metrics.
    centres_col = lower_to_col.get("centers")
    centres_cell = row.get(centres_col, "") if centres_col else ""
    cell_centres = split_per_centre(centres_cell)
    if cell_centres and len(cell_centres) != len(complex_parts):
        return PerCentre(out, (
            f"{len(complex_parts)} per-centre energy value(s) against "
            f"{len(cell_centres)} centre(s) in this row's centers cell "
            f"({centres_cell!r})"
        ))
    if not isinstance(n_centers, int) or n_centers <= 0:
        pass
    elif len(complex_parts) != n_centers:
        return PerCentre(out, (
            f"{len(complex_parts)} per-centre energy value(s) against "
            f"{n_centers} centre(s) in centers.json"
        ))

    complex_values = _floats(complex_parts)
    apo_values = _floats(apo_parts)
    if complex_values is None or apo_values is None:
        # nan apo (no target) or unparseable: keep the strings, derived columns stay NA.
        return PerCentre(out)

    ddes = [c - a for c, a in zip(complex_values, apo_values)]
    out["ddE_centres"] = ";".join(f"{v:.4f}" for v in ddes)
    out["ddE_min"] = min(ddes)

    mean_col = lower_to_col.get("dde_mean")
    stated = row.get(mean_col, "").strip() if mean_col else ""
    if stated:
        try:
            value = float(stated)
        except ValueError:
            return PerCentre(out)
        if value == value:  # not nan
            got = sum(ddes) / len(ddes)
            # 2e-3: the parts are rounded to 4 dp before we see them, the mean is not.
            if abs(got - value) > 2e-3:
                return PerCentre(out, (
                    f"the per-centre ddE values average {got:.4f} but the file's "
                    f"ddE_mean is {value:.4f}; the columns do not describe the same "
                    f"design"
                ))
    return PerCentre(out)


def hamming(a: str, b: str) -> Any:
    """Per-position differences between two equal-length strings, else NA.

    NA on a length mismatch, never a truncated count (not versions of one design).
    """
    if not a or not b or len(a) != len(b):
        return pd.NA
    return sum(1 for x, y in zip(a, b) if x != y)


def blank_target_columns(data: dict[str, Any]) -> None:
    """Under ``--binder-alone``, blank every target-dependent column in place.

    NA, never 0 or an error: the row is ``OK`` and a zero would read as a measurement.
    Only present columns are touched, and ``placement_metric`` is corrected to
    ``dE_complex``, which is what actually ranked the centres (no apo graph).
    """
    for key in TARGET_DEPENDENT_NUMERIC:
        if key in data:
            data[key] = pd.NA
    for key in TARGET_DEPENDENT_TEXT:
        if key in data:
            data[key] = ""
    if data.get("placement_metric"):
        data["placement_metric"] = "dE_complex"


def _charge_field_range(obj: dict) -> tuple[Any, Any]:
    """The charge-field range, in whichever of three shapes the file uses, else NA/NA."""
    if "charge_field_min" in obj or "charge_field_max" in obj:
        return _num_or_na(obj.get("charge_field_min")), _num_or_na(obj.get("charge_field_max"))
    for key in ("charge_field", "charge_field_range", "charge_range"):
        value = obj.get(key)
        if isinstance(value, (list, tuple)) and len(value) == 2:
            return _num_or_na(value[0]), _num_or_na(value[1])
        if isinstance(value, dict):
            return _num_or_na(value.get("min")), _num_or_na(value.get("max"))
    return pd.NA, pd.NA


def _num_or_na(value: Any) -> Any:
    if isinstance(value, bool) or value is None:
        return pd.NA
    if isinstance(value, (int, float)):
        return value
    try:
        return float(str(value))
    except (TypeError, ValueError):
        return pd.NA

