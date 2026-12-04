"""The table-side computation of designscore: load the user's module, validate its score, resolve
the group key, rank. pandas and numpy; used by the manifest builder only (never by the worker).

Conventions mirror the ``-f/--filter`` loader of prosapia's base_run (``load_filter_fn``): the same
three failures with the same wording, with ``apply_score`` in place of ``apply_filter``.
"""

import importlib.util
from collections.abc import Callable
from pathlib import Path

import numpy as np
import pandas as pd

PARENT_NAME = "parent_name"
PARENT_TABLE = "parent_table"

ScoreFn = Callable[[pd.DataFrame], "pd.Series | np.ndarray | list"]


def load_score_fn(module_path: Path) -> ScoreFn:
    if not module_path.is_file():
        raise FileNotFoundError(f"--score-module {module_path} does not exist or is not a file.")
    spec = importlib.util.spec_from_file_location("score_module", module_path)
    if spec is None or spec.loader is None:
        raise ImportError(f"Could not load module from {module_path}")
    module = importlib.util.module_from_spec(spec)
    try:
        spec.loader.exec_module(module)
    except Exception as e:  # noqa: BLE001 - the user's code; name the file
        raise ValueError(f"score module {module_path} failed on import: {type(e).__name__}: {e}") from e
    if not hasattr(module, "apply_score"):
        raise AttributeError(f"{module_path} does not define an 'apply_score' function")
    return module.apply_score


def compute_scores(fn: ScoreFn, frame: pd.DataFrame, module_path: Path) -> pd.Series:
    """Run ``apply_score`` on a copy of ``frame`` and return a float64 Series on ``frame.index``.

    Refuses (whole run, no partial): a raise, a result that is not a one-dimensional
    Series/array/list of the frame's length, a Series whose index is not the frame's, a
    non-numeric or boolean result, +/-inf. NaN is a legitimate score (NA).
    """
    try:
        result = fn(frame.copy())
    except Exception as e:  # noqa: BLE001 - the user's code; name the file
        raise ValueError(f"score module {module_path}: apply_score raised {type(e).__name__}: {e}") from e

    n = len(frame)
    if isinstance(result, pd.DataFrame):
        raise ValueError(
            f"score module {module_path}: apply_score returned a DataFrame; it must return one score per "
            f"row as a Series or array of length {n}."
        )
    if isinstance(result, pd.Series):
        if len(result) != n:
            raise ValueError(
                f"score module {module_path}: apply_score returned {len(result)} values for {n} rows."
            )
        if result.index.has_duplicates or set(result.index) != set(frame.index):
            raise ValueError(
                f"score module {module_path}: the returned Series is not indexed by the frame's row names "
                f"(it would be aligned on the index). Return a Series built from df, or an array "
                f"(.to_numpy()) in row order."
            )
        series = result.reindex(frame.index)
    else:
        try:
            values = np.asarray(result)
        except Exception as e:  # noqa: BLE001
            raise ValueError(
                f"score module {module_path}: apply_score returned {type(result).__name__}, which is not "
                f"array-like: {e}"
            ) from e
        if values.ndim != 1 or len(values) != n:
            raise ValueError(
                f"score module {module_path}: apply_score returned shape {values.shape}; expected "
                f"({n},), one score per row."
            )
        series = pd.Series(values, index=frame.index)

    dtype = series.dtype
    if pd.api.types.is_bool_dtype(dtype) or not pd.api.types.is_numeric_dtype(dtype) or pd.api.types.is_complex_dtype(dtype):
        raise ValueError(
            f"score module {module_path}: apply_score returned dtype {dtype}; scores must be numeric "
            f"(int or float, NaN allowed). Booleans and strings are refused: convert explicitly, e.g. "
            f".astype(float) or pd.to_numeric(...)."
        )
    out = series.to_numpy(dtype=float, na_value=np.nan)
    bad = np.isinf(out)
    if bad.any():
        names = list(series.index[bad][:5])
        raise ValueError(
            f"score module {module_path}: apply_score returned +/-inf for {int(bad.sum())} row(s) "
            f"(first: {names}). Return NaN for an undefined score, not an infinity."
        )
    return pd.Series(out, index=frame.index, dtype=float)


def group_keys_by(frame: pd.DataFrame, column: str) -> pd.Series:
    if column not in frame.columns:
        raise KeyError(
            f"--group-by column {column!r} not in the table columns (the lineage-joined frame; an "
            f"ancestor column whose name is taken is <table>.<column>)."
        )
    return frame[column]


def _single_table(frame: pd.DataFrame, column: str, hop: int) -> str:
    """The one table the ``hop``-th ancestors of every ranked row live in, read from ``column``."""
    if column not in frame.columns:
        raise ValueError(
            f"--group-up needs column {column!r} (the {_ordinal(hop)} ancestor's table), which the "
            f"lineage-joined frame does not have: the table has no ancestors that deep."
        )
    tables = sorted({str(t) for t in frame[column].dropna()})
    if not tables:
        raise ValueError(
            f"--group-up: no ranked row has a {_ordinal(hop)} ancestor ({column!r} is empty on every row): "
            f"the lineage is shallower than that."
        )
    if len(tables) > 1:
        raise ValueError(
            f"--group-up: the ranked rows' {_ordinal(hop)} ancestors live in {len(tables)} different "
            f"tables ({', '.join(tables)}), so the same name could be two designs. Restrict the run to "
            f"one parent table with -w/-f, or use --group-by on a column you trust."
        )
    return tables[0]


def _ordinal(n: int) -> str:
    return {1: "parent", 2: "grandparent"}.get(n, f"{n}-generation")


def group_keys_up(frame: pd.DataFrame, n: int) -> pd.Series:
    """The name of each row's ancestor ``n`` generations up (1 = parent), NA where it has none.

    Read off the lineage-joined frame the way ``DataManager.join_lineage`` lays it out: a child's own
    ``parent_name`` / ``parent_table`` are its parent's name and table; the parent table's columns of
    the same names are joined in as ``<parent_table>.parent_name`` / ``<parent_table>.parent_table``
    (the grandparent's name and table), and so on up. Every hop's table must be one table across
    the ranked rows; a mixed case is refused, never guessed.
    """
    if n < 1:
        raise ValueError("--group-up must be >= 1 (1 = parent_name).")
    table_col = PARENT_TABLE
    for hop in range(1, n + 1):
        table = _single_table(frame, table_col, hop)
        if hop == n:
            break
        table_col = f"{table}.{PARENT_TABLE}"
    # The key is the name column of the (n-1)-th ancestor table's own parent_name: the child's
    # for n = 1, else the one qualified with the table the (n-1)-th ancestor lives in.
    if n == 1:
        key_col = PARENT_NAME
    else:
        prev = table_col[: -len(f".{PARENT_TABLE}")]
        key_col = f"{prev}.{PARENT_NAME}"
    if key_col not in frame.columns:
        raise ValueError(
            f"--group-up {n} needs column {key_col!r}, which the lineage-joined frame does not have: the "
            f"registry lineage of this table does not pass through the rows' recorded parent tables."
        )
    keys = frame[key_col]
    if keys.isna().all():
        raise ValueError(
            f"--group-up {n}: the {_ordinal(n)} name ({key_col!r}) is NA on every ranked row, so every "
            f"rank would be NA. The lineage is not that deep, or the ancestor rows are missing."
        )
    return keys


def group_keys_from(frame: pd.DataFrame, table: str, own_table: str, registered: set[str]) -> pd.Series:
    """The name of each row's ancestor that lives in ``table`` (NA where it has none).

    Reads the lineage-joined frame the way ``DataManager.join_lineage`` lays it out: the pairs
    (``parent_table``, ``parent_name``) and every (``<T>.parent_table``, ``<T>.parent_name``) present;
    for each row the pair whose table column equals ``table`` supplies the key, from its name column.
    Rows may reach ``table`` by different numbers of hops. A row that matches in more than one pair is
    refused, never resolved; a row with no match has an NA key. Refused: ``table`` equal to the run's
    own table, and a run where no ranked row has an ancestor in ``table`` (the tables that do appear
    in the lineage columns are listed).
    """
    if table == own_table:
        raise ValueError(
            f"--group-from {table!r} is the table this run ranks; rows are not their own ancestors. "
            f"Use --group-by for a column of this table."
        )
    pairs = [(PARENT_TABLE, PARENT_NAME)] + [
        (c, c[: -len(PARENT_TABLE)] + PARENT_NAME) for c in frame.columns if str(c).endswith(f".{PARENT_TABLE}")
    ]
    pairs = [(t, n) for t, n in pairs if t in frame.columns and n in frame.columns]
    present = sorted({str(v) for t, _ in pairs for v in frame[t].dropna()})
    key = pd.Series(pd.NA, index=frame.index, dtype=object)
    n_hits = pd.Series(0, index=frame.index, dtype=int)
    for tcol, ncol in pairs:
        hit = (frame[tcol] == table).fillna(False).to_numpy(dtype=bool)
        n_hits += hit.astype(int)
        key[hit] = frame.loc[hit, ncol].to_numpy()
    multi = frame.index[n_hits.to_numpy() > 1]
    if len(multi):
        raise ValueError(
            f"--group-from {table!r}: {len(multi)} ranked row(s) have {table!r} as an ancestor table at more "
            f"than one hop (first: {list(multi[:5])}); the key is ambiguous, so nothing is guessed."
        )
    if (n_hits == 0).all():
        why = "" if table in registered else f" ({table!r} is not a registered table of this run_dir)"
        raise ValueError(
            f"--group-from {table!r}: no ranked row has an ancestor in that table{why}. Parent tables that "
            f"appear in the lineage columns of the ranked rows: {', '.join(present) or 'none (a root table)'}. "
            f"A typo in the table name is the likely cause."
        )
    return key


def rank_scores(scores: pd.Series, keys: pd.Series | None) -> pd.Series:
    """Rank 1 = the HIGHEST score, ties share the lowest rank (method 'min'); float Series, NaN if unranked.

    A NaN score, or an NA group key, is never ranked (NaN rank). Groups rank independently; NA keys
    are not a group of their own. A lower-is-better score is negated in the module.
    """
    valid = scores.notna()
    if keys is not None:
        valid &= keys.notna()
    ranks = pd.Series(np.nan, index=scores.index, dtype=float)
    if not valid.any():
        return ranks
    if keys is None:
        ranks[valid] = scores[valid].rank(method="min", ascending=False)
    else:
        ranks[valid] = scores[valid].groupby(keys[valid], sort=False).rank(method="min", ascending=False)
    return ranks
