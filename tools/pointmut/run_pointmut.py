"""Manifest builder for pointmut: one task per input row and ``--mut``, each a child row. Flags, columns and traps: .claude/skills/pointmut/SKILL.md."""

import argparse
import re
from argparse import ArgumentParser
from typing import cast

import pandas as pd

from prosapia.core import PARENT_NAME, CommonArgs, ManifestCtx, status_column
from prosapia.utils import resolve_template

from . import pointmut_worker as pm

NO_DEFAULT_COLUMN = "not applicable"  # -i is required, so the default is never used
TASKS_DIRNAME = "pointmut_tasks"
PREVIEW = 3  # error rows whose reason the submit output prints


class PointmutArgs(CommonArgs):
    mut: list[str]


def _key(text: str):
    """Comparable form of a literal --mut (bare = chain A, entries sorted, wild type ignored); None when it has an island."""
    entries = pm.parse_entries(text)
    return None if any(e.pos == 0 for e in entries) else tuple((e.chain, e.pos, e.new) for e in entries)


def _norm(text: str) -> str:
    return ",".join(p.strip() for p in text.split(","))


class _AppendMut(argparse.Action):
    """Repeatable ``--mut``, each value checked at parse time against the earlier ones."""

    def __call__(self, parser, namespace, values, option_string=None):
        current = list(getattr(namespace, self.dest, None) or [])
        try:
            key = _key(values)
            for other in current:
                if key is None:  # islands resolve per row: only an identical template is known to repeat
                    same = _norm(values) == _norm(other)
                else:
                    same = key == _key(other)
                if same:
                    raise pm.MutError(f"--mut {values!r} repeats --mut {other!r} (same effective mutation, same child): give each once")
        except pm.MutError as exc:
            raise argparse.ArgumentError(self, str(exc))
        setattr(namespace, self.dest, current + [values])


def add_run_pointmut_args(parser: ArgumentParser) -> None:
    # Without -t a create tool registers an empty ROOT table before the builder runs, and a forgotten
    # -i records the sentinel in .meta.json so the corrected run is refused: both fail at parse instead.
    for action in parser._actions:
        if action.dest in ("table", "input_column"):
            action.required = True
    parser.add_argument(
        "--mut",
        action=_AppendMut,
        required=True,
        metavar="MUT",
        help="REPEATABLE and required; each --mut is ONE CHILD of every input row. A --mut is "
        "ENTRY[,ENTRY...] with ENTRY = [CHAINS:][WT]<POS><NEW>, e.g. 'B:H45A' (chain B, wild "
        "type H at 1-based position 45, new residue A), 'A:H45A,B:K12R' (two positions "
        "together in one child), 'ABCD:H45A' (the same mutation on chains A,B,C,D: a run of "
        "distinct letters, never a range, so 'A:C45A' is chain A with wild type C) or 'B:45A' "
        "(no wild type: nothing is checked, wt_found records what was replaced). POS is an "
        "index along THAT CHAIN'S OWN STRING of the input column (segment i of a '/'-joined "
        "input = chain A+i), NOT a structure file's residue number; a wild-type letter, when "
        "given, is checked against the string and a mismatch is an error row naming chain, "
        "position, expected and found. A bare entry ('H45A') means chain A and is accepted "
        "only on a single-chain input. A --mut hits ONLY the chains it names. Letters are "
        "uppercase, the 20 standard codes, NEW != WT. POS may be a whole {expr} island, e.g. "
        "'A:H{centre1_idx1}A', resolved per row from the row's own table first (a blank own "
        "cell errors, it never borrows an ancestor's value); islands are integers only. Two "
        "--mut with the same effective mutation (wild type ignored) are refused. NO DEFAULT.",
    )


class _OwnFirstLookup:
    """``{expr}`` lookup that never lets a blank own cell borrow an ancestor's value: when this
    table has the column its cell is the answer (NaN included); only an absent column walks the lineage."""

    def __init__(self, ctx: ManifestCtx[PointmutArgs]) -> None:
        self._df, self._lineage = ctx.source_df, ctx.lookup

    def __call__(self, name: str, column: str):
        return self._df.at[name, column] if column in self._df.columns else self._lineage(name, column)


def build_pointmut_manifest(ctx: ManifestCtx[PointmutArgs]) -> list[tuple[str, ...]]:
    ctx.args.gpus_per_task = 0  # CPU-only tool
    column, templates, rows = ctx.args.input_column, ctx.args.mut, ctx.source_df
    if column not in rows.columns:
        raise ValueError(f"-i {column!r} is not a column of table {ctx.args.table!r} (the lineage is never walked for the sequence).")

    cells = {cast(str, n): ("" if pd.isna(v) else str(v).strip()) for n, v in rows[column].items()}
    if blank := [n for n, c in cells.items() if c == ""]:
        raise ValueError(
            f"{len(blank)} of {len(rows)} selected row(s) have a blank {column!r}: {', '.join(blank[:5])}. "
            f"A row without a sequence would get no child, not even an error one. A cell holding exactly "
            f"'NA' also reads as blank (prosapia's table reader). Exclude them with -f."
        )
    if bad := [n for n in cells if not pm.NAME_RE.fullmatch(n)]:
        raise ValueError(
            f"parent row name(s) {', '.join(bad[:5])} cannot prefix a child name or a file name "
            f"(start with a letter or digit; letters, digits, '.', '_' and '-' only)."
        )

    # ctx.ready is not used: for a create tool it drops a parent once ANY child is OK, so a second
    # --mut on the same child table would submit nothing. Resume is per child instead.
    target, status = ctx.target_df, status_column(ctx.leaf)
    done = set(target.index[target[status].isin(["OK", "cleaned"])]) if status in target.columns else set()
    held = target[PARENT_NAME].dropna().astype(str).to_dict() if PARENT_NAME in target.columns else {}

    lookup = _OwnFirstLookup(ctx)
    manifest: list[tuple[str, ...]] = []
    owner: dict[str, tuple[str, str]] = {}
    island_errors: dict[str, list[str]] = {t: [] for t in templates if "{" in t}
    n_skipped = 0
    for parent, sequence in cells.items():
        for template in templates:
            error, literal, entries = "", template, None
            try:
                literal = resolve_template(template, lookup, parent)
                entries = pm.parse_entries(literal, sequence.count("/") + 1)
            except ValueError as exc:  # an unresolvable island (plain ValueError) or a MutError
                error = " ".join(str(exc).split())
                if literal == template and template in island_errors:  # the island itself failed
                    error = f"--mut {template!r}: {error}"
                    island_errors[template].append(error)
            name = pm.child_name(parent, entries) if entries else pm.stub_name(parent, template)
            field = sequence
            if re.search(r"\s", sequence):  # a tab or newline would corrupt the manifest line
                field, error = "", error or "input sequence contains whitespace inside it"
            if name in owner:
                raise ValueError(
                    f"child name {name!r} would be minted twice (parent {parent!r} with --mut {template!r}, "
                    f"and parent {owner[name][0]!r} with --mut {owner[name][1]!r}): two --mut resolve to the "
                    f"same mutation on one row, or an error name collided. Make the --mut distinct."
                )
            owner[name] = (parent, template)
            if held.get(name, parent) != parent:
                raise ValueError(f"child name {name!r} already exists in the child table under parent {held[name]!r}, not {parent!r}.")
            if name in done and not ctx.args.force:
                n_skipped += 1
            else:
                manifest.append((name, parent, field, error, template if error else literal))

    for template, errs in island_errors.items():
        if errs and len(errs) == len(cells):
            raise ValueError(
                f"--mut {template!r}: its {{expr}} island failed on all {len(errs)} selected row(s): a typo or a "
                f"missing column, not a data problem. It would mint one error child per row. First: {errs[0]}"
            )

    if manifest:  # the collector gives every child listed here a status, and only those
        tasks_dir = ctx.submission_dir / TASKS_DIRNAME
        tasks_dir.mkdir(parents=True, exist_ok=True)
        (tasks_dir / "task_0.tsv").write_text("".join(f"{r[0]}\t{r[1]}\n" for r in manifest))
    errors = [r for r in (pm.run_line("\t".join(m)) for m in manifest) if r["status"] != "OK"]
    print(f"pointmut: {len(manifest)} child task(s) from {len(cells)} row(s) x {len(templates)} --mut "
          f"({n_skipped} already OK in the child table and skipped; --force resubmits them).")
    print(f"pointmut: {len(errors)} of them will collect as error rows (grammar, island, chain, position, wild type, input letters).")
    for r in errors[:PREVIEW]:
        print(f"  e.g. {r['name']}: {r['status'][7:]}")
    return manifest
