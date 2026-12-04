#!/usr/bin/env python3
"""
Submit an array (SLURM or Modal) that REPLACES one contiguous region of chosen chains of
a ``/``-separated complex sequence with a given segment, and writes the edited complex as
a new sequence column of the SAME row.

THIS IS NOT A POINT-MUTATION TOOL. The region (1 to hundreds of residues) is cut out and
the segment is written in its place, so the chain length CHANGES whenever the two lengths
differ (49:95 replaced by GGSGG turns 47 residues into 5, 42 shorter). It is pure string
work: no structure is read, no GPU, the whole per-design step lives in ``mutate_worker.py``.

``action: update``. ``-t`` is required (the CLI enforces it for an update tool: ``base_parser``
makes ``--table`` required, ``core/base_run.py`` ``build_run_parser``). Each selected row gets
``mutate_*`` columns in the table it was read from; no row is added, and the input column is
never modified. THE TRADE-OFF: every other column of the row (structure columns, position
columns such as ``fixed_positions``, hisbond centres and hbcheck networks, scores, predictor
outputs) stays in the same row and describes the OLD sequence and numbering. ``-f``, ``-w``
and ``{expr}`` see those columns as if they described ``mutate_sequence``. The edited
designs stay in the same generation as their parents.

THE PREMISE, AND WHEN THE NUMBERS ARE MEANINGLESS. The input column must hold the complex
as one ``/``-separated string whose segment i is chain letter ``A + i`` (the form the
predictors parse, see ``prosapia.utils.chains``). The tool trusts that the 1-based
positions in ``--region`` are indices along EACH CHAIN'S OWN STRING, which is not the
numbering of any structure file: rfd3 and rfd4proteina renumber every chain from 1 while
a PDB keeps auth numbering. A region written in file numbering lands on the wrong
residues and still returns a plausible string. ``--expect-removed`` is the check that
catches that, and ``mutate_removed`` (the cut segment of every edited chain) is the trust
column that shows it.

WHAT IT DOES TO EVERYTHING DOWNSTREAM. Every residue after the region shifts by
``len(region) - len(replacement)``, so every position column made on the old numbering and
every structure column of the row are invalid for the new sequence, and they are in the same
row. Rebuild them against ``mutate_sequence`` before use, and run a downstream predictor
under its own ``-l`` (its output lands in the same row as the original's, and a same-leaf
rerun skips the rows that are already OK). Identical edited chains are still identical
strings, so a predictor still collapses them into one entity.

BLIND TO: whether the edited chain folds, whether the replacement is sensible, whether the
cut residues were structurally important, and any structure at all. It checks letters,
lengths and (optionally) the removed segment, nothing physical.

THE MINI-LANGUAGES, read from the prosapia source:

* ``--chains`` is ``expand_chain_spec``: ``A:F``, ``A,B,C``, ``A:C,E`` (``:`` is an
  inclusive letter range). There is NO "all chains" form (an empty spec expands to
  nothing and is refused here), so a homo-oligomer is named in full. Letters map
  POSITIONALLY onto the ``/`` segments (A = first, as ``select_chains``); a letter
  beyond the input's chain count is an error row, never skipped. A chain listed twice
  is refused at submit (it would be edited twice).
* ``--region`` is ``parse_positions``: ``start:end`` inclusive, 1-based, ``{expr}`` islands
  resolved per design. Groups are separated by ``/``. Open-ended ranges (``10:``) are NOT
  supported (they need a chain length the parser is not given here) and are refused. The
  region must be ONE contiguous ascending span; ``10:12,20:30`` is refused, never joined.
  One group applies to every chain of ``--chains``; as many groups as chains pair
  index-parallel; any other count is refused at submit.

``{expr}`` islands resolve from the row's OWN table first: when this table has the column,
the row's own cell is the answer and a blank cell never falls back to an ancestor (a region
silently borrowed from another design would cut the wrong residues with status OK); only an
ABSENT column walks the lineage. That guard covers ONLY the row's own table: for a column
absent here but held at two ancestor levels, ``DataManager.lookup`` returns the first
non-null one, so a design whose nearest-ancestor cell is blank silently takes a grand-
ancestor's number and the edit lands OK. Read ``mutate_region`` per row; a literal
``--region`` has no such risk. A literal region is resolved once at submit and a bad one
aborts the run before anything is queued; a row whose island does not resolve becomes an
error row.

``default_input_column`` is the ``"not applicable"`` sentinel (as in propka, hisbond,
alascan), so the builder raises unless ``-i/--input-column`` is given, and the column must
exist in THIS table.

REFUSED AT SUBMIT, BEFORE ANYTHING IS QUEUED: any selected row with a BLANK input cell. The
update-collect only iterates ``clean_ready(df, input_column)`` (``CollectCtx.ready`` in
``prosapia/core/base_collect.py``), which drops blank cells, so such a row could never be
handed to the collector and would keep an EMPTY ``mutate_status`` whatever the task wrote;
the same is true of any row that is never submitted. Refusing is the only way every selected
row ends with an explanation in ``mutate_status``. Filter the blank rows out with ``-f``.

Only the parser-level checks (``--chains``, ``--replacement``, ``--expect-removed``, a
literal ``--region``) fail before anything is written. EVERYTHING the builder refuses (``-i``,
blank cells, the region-groups-vs-chains count, an unresolvable island) runs AFTER
``run_from_args`` has made the leaf dir, run ``check_input_column`` and written
``.meta.json`` (recording THIS run's ``input_column``) and made ``.submissions/NN``. For an
update tool no registry row is written (``resolve_output_table`` just returns the table). A
builder refusal therefore leaves a sidecar and an empty submission dir, and the NEXT
``sapia run`` on that leaf pre-collects the empty submission, which stamps
``mutate_status = missing`` on every ready row that no submission lists, and NaN in its other
``mutate_*`` columns (``by_design``, update branch); when the sidecar's input column is not a
column of the table (a first run that forgot ``-i``) that is every non-OK row, blank ones
included. Harmless: ``missing`` is not OK, so the row is submitted again. A
failing ``-f`` module is the same, minus the empty submission dir. With the same ``-i`` on
the retry that is harmless. With a different one: a first run that forgot ``-i`` records
``'not applicable'``, and the corrected rerun exits with ``SystemExit ... was run with
--input-column 'not applicable' ... pass --dir-label`` (``check_input_column``). For an update
tool that advice is legitimate (``-l`` is the variant mechanism) but the columns become
``mutate_<label>_*``, so every filter written for ``mutate_*`` must be rewritten and ``-l`` must
be repeated on collect. The alternative is to delete that leaf's ``.meta.json`` (a worker
cannot: ask for a script). ``write_run_meta`` also runs before the builder and overwrites
``args`` and ``timestamp`` even on a "No designs to submit" run, so the sidecar describes the
LAST attempt, not the rows in the table: the ``mutate_region`` and ``mutate_expect_removed``
echo columns are the real record.

``--region`` is expanded into a Python list at parse time (``parse_chain_positions``), so a
pathological literal such as ``49:950000000`` can hang or exhaust memory: a typo hazard,
not a wrong number.

``--expect-removed`` is OFF when the flag is omitted (``None``); an explicitly EMPTY string
is refused at parse, so ``--expect-removed "$LOOP"`` with ``LOOP`` unset cannot silently
switch the check off. The task line carries ``-`` for "off" (``NO_EXPECT``); an empty field
is a malformed line. The submit prints ``expect-removed check: ON (...)`` or ``OFF``.

Flags, columns and traps: ``.claude/skills/mutate/SKILL.md``.

Usage:
    sapia run mutate outputs/20260928_100140_7ojg_binder \\
        --table table1 -i mkcomplex_sequence -l loopcut \\
        --region 49:95 --chains A:F --replacement GGSGG --expect-removed <the 47-mer>
"""

import re
import string
from argparse import ArgumentParser, ArgumentTypeError
from typing import cast

import pandas as pd

from prosapia.core import CommonArgs, LookupFn, ManifestCtx, clean_ready
from prosapia.utils import expand_chain_spec, parse_positions

# The sentinel default_input_column (see the module docstring).
NO_DEFAULT_COLUMN = "not applicable"

# fullmatch, never match + '$': '$' also accepts a trailing newline, which would be written
# into the manifest row (a tab-separated, newline-terminated line) and corrupt task numbering.
AA_RE = re.compile(r"[ACDEFGHIKLMNPQRSTVWY]+")
# Task-line field meaning "no --expect-removed check". It cannot be a residue string, and an
# EMPTY field is a malformed line (the worker refuses it), so "off" and "empty" stay different.
NO_EXPECT = "-"
ISLAND_RE = re.compile(r"\{[^}]*\}")
MAX_CHAINS = 26


class MutateArgs(CommonArgs):
    region: str
    chains: str
    replacement: str
    expect_removed: str | None


def _check_chains(spec: str) -> list[str]:
    """``--chains`` -> letters; raises on an empty, duplicated or non-A-Z spec."""
    chains = expand_chain_spec(spec)
    if not chains:
        raise ValueError(
            "--chains names no chain: there is no 'all chains' form, name them, e.g. 'A:F'."
        )
    if len(set(chains)) != len(chains):
        raise ValueError(f"--chains lists a chain twice: {','.join(chains)}.")
    bad = [c for c in chains if c not in string.ascii_uppercase]
    if bad:
        raise ValueError(f"--chains: {bad} is not a chain letter A-Z.")
    return chains


def _check_replacement(text: str) -> str:
    if not AA_RE.fullmatch(text):
        raise ValueError(
            f"--replacement must be non-empty and use only the 20 standard uppercase "
            f"one-letter codes ACDEFGHIKLMNPQRSTVWY, got {text!r}."
        )
    return text


def _check_expect_removed(text: str | None) -> str | None:
    """``None`` = flag omitted = check OFF. An explicit empty string is refused: an unset
    shell variable (``--expect-removed "$LOOP"``) must not silently switch the check off."""
    if text is None:
        return None
    if text == "":
        raise ValueError(
            "--expect-removed was given an EMPTY string (an unset shell variable?). Omit the "
            "flag to make no check, or give the literal sequence the cut must equal."
        )
    if not AA_RE.fullmatch(text):
        raise ValueError(
            f"--expect-removed must use only the 20 standard uppercase one-letter codes, "
            f"got {text!r}."
        )
    return text


def _check_region_literal(spec: str) -> str:
    """A region without islands is fully checkable now; one with islands per design."""
    if not spec.strip():
        raise ValueError("--region is empty; give e.g. '49:95'.")
    if "{" not in spec:
        _resolve_spans(spec, _no_lookup, "(literal)", None)
    return spec


def _argparse_type(check):
    """Wrap a validator so a failure is a usage error BEFORE anything is written (leaf dir, sidecar)."""

    def wrapped(text: str):
        try:
            check(text)
        except ValueError as exc:
            raise ArgumentTypeError(str(exc))
        return text

    return wrapped


def add_run_mutate_args(parser: ArgumentParser) -> None:
    parser.add_argument(
        "--region",
        type=_argparse_type(_check_region_literal),
        required=True,
        help="The region to REPLACE, in the positions mini-language: 'start:end' "
        "inclusive and 1-BASED, e.g. '49:95'. NO DEFAULT. Positions are INDICES ALONG "
        "EACH CHAIN'S OWN STRING in the input column, NOT residue numbers of any "
        "structure file (rfd3/rfd4proteina renumber chains from 1, a PDB keeps auth "
        "numbering): check mutate_removed, or pass --expect-removed to make a wrong "
        "numbering an error. '{expr}' islands resolve per design from the row's own "
        "table (a blank own cell errors, it never borrows an ancestor's value). The "
        "region must be ONE contiguous ascending span ('10:12,20:30' is refused) and "
        "must lie inside every selected chain (an overrun is an error row, never "
        "clipped); open-ended ranges ('10:') are refused. One group applies to every "
        "chain of --chains; with as many '/'-separated groups as chains they pair "
        "index-parallel ('49:95/50:96' for --chains A,B); any other count is refused "
        "at submit.",
    )
    parser.add_argument(
        "--chains",
        type=_argparse_type(_check_chains),
        required=True,
        help="The chains to edit, in the chain mini-language (',' separates, ':' is an "
        "inclusive letter range): 'A:F', 'A,B,C'. NO DEFAULT and NO 'all chains' form: "
        "name every chain of a homo-oligomer. Letters map POSITIONALLY onto the "
        "'/'-separated segments of the input (A = first segment). A letter beyond the "
        "input's chain count is an ERROR ROW for that design, never skipped; a chain "
        "named twice is refused at submit. Chains not named pass through unchanged.",
    )
    parser.add_argument(
        "--replacement",
        type=_argparse_type(_check_replacement),
        required=True,
        help="The literal segment written in place of the region on every edited chain: "
        "non-empty, uppercase, the 20 standard one-letter codes ACDEFGHIKLMNPQRSTVWY. "
        "NO DEFAULT. Its length need not equal the region's, so the chain length "
        "changes by len(replacement) - len(region).",
    )
    parser.add_argument(
        "--expect-removed",
        type=_argparse_type(_check_expect_removed),
        default=None,
        help="Optional literal sequence the cut segment must equal on EVERY edited "
        "chain (default: flag omitted = the check is NOT made; an explicitly EMPTY string "
        "is refused, so an unset shell variable cannot switch the check off). A mismatch is an error row "
        "naming the chain and what was found. This is the check that fails on a wrong "
        "numbering convention. It is meaningful for homo-oligomers (every chain is the "
        "same string) and errors on heteromers by construction.",
    )


def _span(positions: list[int], what: str) -> tuple[int, int]:
    """One parsed group as ``(start, end)``; anything but one ascending run is refused."""
    if not positions:
        raise ValueError(f"{what}: an empty region group")
    start = positions[0]
    if start < 1:
        raise ValueError(f"{what}: positions are 1-based, got {start}")
    if positions != list(range(start, start + len(positions))):
        raise ValueError(
            f"{what}: the region must be ONE contiguous ascending span, got "
            f"{positions[:6]}{'...' if len(positions) > 6 else ''} (a multi-fragment "
            f"region is never silently joined)"
        )
    return start, positions[-1]


def _resolve_spans(
    spec: str, lookup: LookupFn, name: str, n_chains: int | None
) -> list[tuple[int, int]]:
    """The region as ``(start, end)`` spans; ``n_chains=None`` skips the group-count check."""
    groups = parse_positions(spec, lookup, name)
    if not groups:
        raise ValueError("--region resolved to nothing")
    if n_chains is not None and len(groups) not in (1, n_chains):
        raise ValueError(
            f"--region has {len(groups)} groups for {n_chains} chains (give one group, "
            f"or exactly one per chain)"
        )
    return [_span(g, "--region") for g in groups]


def _no_lookup(name: str, column: str):
    raise ValueError(f"--region names column {column!r} inside braces but is literal here")


class _OwnFirstLookup:
    """``{expr}`` lookup that never lets a blank own cell borrow an ancestor's value.

    ``ctx.lookup`` returns the first NON-NULL value up the lineage, so a design whose own
    region column is blank would be cut at another design's coordinates with status OK.
    When this table HAS the column the row's own cell is returned as is (NaN included,
    which ``resolve_expr`` turns into an error); only an absent column (or a
    ``table.column`` reference) falls through to the lineage.
    """

    def __init__(self, ctx: ManifestCtx[MutateArgs]) -> None:
        self._df = ctx.source_df
        self._lineage = ctx.lookup

    def __call__(self, name: str, column: str):
        if column in self._df.columns:
            if name not in self._df.index:
                return pd.NA
            value = self._df.at[name, column]
            return value.iloc[0] if isinstance(value, pd.Series) else value
        return self._lineage(name, column)


def _head(text: str, n: int = 60) -> str:
    return text if len(text) <= n else text[:n] + "..."


def _cell(value: object) -> str:
    """A sequence cell as a string; null becomes '' (an error row downstream)."""
    if value is None:
        return ""
    try:
        if pd.isna(value):  # type: ignore[arg-type]
            return ""
    except (TypeError, ValueError):
        return ""
    return str(value).strip()


def _field(spans: list[tuple[int, int]]) -> str:
    return "/".join(f"{a}:{b}" for a, b in spans)


def build_mutate_manifest(ctx: ManifestCtx[MutateArgs]) -> list[tuple[str, ...]]:
    ctx.args.gpus_per_task = 0  # CPU-only tool

    column = ctx.args.input_column
    if column == NO_DEFAULT_COLUMN:
        available = ", ".join(
            str(c) for c in ctx.source_df.columns if str(c).endswith("_sequence")
        )
        raise ValueError(
            f"mutate has no default input column: pass -i/--input-column with the column "
            f"holding the '/'-separated COMPLEX sequence to edit (chain A = first "
            f"segment). Sequence columns in table '{ctx.args.table}': "
            f"{available or '(none)'}. A binder-only column is a one-chain complex and "
            f"takes --chains A."
        )
    if column not in ctx.source_df.columns:
        raise ValueError(
            f"-i {column!r} is not a column of table '{ctx.args.table}'. mutate reads the "
            f"row's own cell and never walks the lineage for the sequence."
        )

    # The same checks the argument parser ran, so a caller that bypasses it is refused too.
    chains = _check_chains(ctx.args.chains)
    replacement = _check_replacement(ctx.args.replacement)
    expect = _check_expect_removed(ctx.args.expect_removed)  # None = check off
    spec = ctx.args.region
    _check_region_literal(spec)
    # Group count is knowable before any island resolves ('/' is not an operator).
    masked = ISLAND_RE.sub("0", spec).strip().strip("[]").strip()
    n_groups = len(masked.split("/"))
    if n_groups not in (1, len(chains)):
        raise ValueError(
            f"--region has {n_groups} '/'-separated groups for {len(chains)} chains "
            f"({','.join(chains)}): give one group (applied to every chain) or exactly "
            f"one per chain."
        )
    literal_spans: list[tuple[int, int]] | None = None
    if "{" not in spec:
        literal_spans = _resolve_spans(spec, _no_lookup, "(literal)", len(chains))

    # Every selected row must end with an explanation in mutate_status. The update-collect only
    # iterates rows with a present input cell (clean_ready), so a blank row would be submitted,
    # never collected and keep an EMPTY status: refuse the whole run instead, loudly.
    selected = ctx.source_df
    kept = clean_ready(selected, column)
    blank = [str(n) for n in selected.index.difference(kept.index, sort=False)]
    if blank:
        preview = ", ".join(blank[:5]) + (" ..." if len(blank) > 5 else "")
        raise ValueError(
            f"{len(blank)} of {len(selected)} selected row(s) of table '{ctx.args.table}' "
            f"have a blank {column!r}: {preview}. The collect step skips blank-input rows, "
            f"so they would keep an EMPTY mutate_status whatever the task wrote. Exclude "
            f"them with -f (a module whose apply_filter keeps rows where "
            f"df[{column!r}].notna()) and run again."
        )

    # ctx.ready for an update tool: the selected rows with a present input cell minus those whose
    # <leaf>_status is already OK in this table (unless --force). core/base_run.py ManifestCtx.ready.
    rows = ctx.ready

    lookup = _OwnFirstLookup(ctx)
    chains_field = ",".join(chains)
    manifest_rows: list[tuple[str, ...]] = []
    n_submit_errors = 0
    for name in rows.index:
        name = cast(str, name)
        sequence = _cell(rows.at[name, column])
        spans_field, submit_error = "", ""
        if re.search(r"\s", sequence):
            sequence, submit_error = "", "input sequence contains whitespace inside it"
        elif literal_spans is not None:
            spans_field = _field(literal_spans)
        else:
            try:
                spans_field = _field(_resolve_spans(spec, lookup, name, len(chains)))
            except ValueError as exc:
                submit_error = f"region: {' '.join(str(exc).split())}"
        n_submit_errors += bool(submit_error)
        manifest_rows.append(
            (
                name,
                sequence,
                chains_field,
                spans_field,
                NO_EXPECT if expect is None else expect,
                submit_error,
                # Last: always non-empty, so the line never ends on an empty field.
                replacement,
            )
        )

    if manifest_rows:
        # The collector gives every design listed here a mutate_status, and only those.
        tasks_dir = ctx.submission_dir / "mutate_tasks"
        tasks_dir.mkdir(parents=True, exist_ok=True)
        (tasks_dir / "task_0.tsv").write_text("".join(f"{row[0]}\n" for row in manifest_rows))
    check = "OFF" if expect is None else f"ON ({_head(expect)}, {len(expect)} aa)"
    print(f"mutate: expect-removed check: {check}")
    print(
        f"mutate: {len(manifest_rows)} row(s) submitted, each will carry a mutate_status "
        f"({len(selected) - len(rows)} selected row(s) already OK in this leaf and skipped); "
        f"{n_submit_errors} already refused at submit (they collect as error rows)."
    )
    return manifest_rows
