"""Collect ``design_ph.py`` outputs into a child table, one row per designed sequence.

The submitter symlinks each input as ``grp_<g>/inputs/<design_name>.pdb`` and
``design_ph.py`` names every output after that stem, so the stem IS the parent row::

    <leaf>/.submissions/<NN>/**/<stem>.metrics.csv, .fa, .ext.fa, .centers.json,
    .couplings.csv

The search is a recursive glob (the layout under ``--out_folder`` is undocumented)
over every submission of the leaf, newest first, then over the leaf itself for a
run_dir written before submission dirs; per stem the newest submission's files win,
and a stem found twice INSIDE one of them is an error, not a first match.
``summary.csv`` is ignored and ``couplings.csv`` stays a file (``couplings_path``),
not columns.

Pairing the sequences with the metrics rows is the risk this tool manages, and lives
in ``atomiumph_join.py``; the pinned protonation centres and the per-centre energies
live in ``atomiumph_centers.py``. Both docstrings are worth reading before trusting a
number.

Under ``--binder-alone`` (sidecar ``atomiumph_binder_alone``) every row has
``binder_alone = True`` and the target-dependent columns are NA. That is an allowlist
of names, so re-read the metrics header on a new pin. Semantics and traps:
``docs/tools/atomiumph.md``.

Usage:
    sapia collect atomiumph outputs/<run> --table <the table the run reserved>
"""

import json
from pathlib import Path
from typing import Any, Iterable

import pandas as pd

from prosapia.core import Collected, CollectCtx, CollectEach, DesignCtx
from prosapia.core.naming import SUBMISSIONS_DIRNAME, submission_dirs

from .atomiumph_centers import (
    MAX_CENTRE_COLUMNS,
    PER_CENTRE_COLUMNS,
    blank_target_columns,
    check_centers_against_metrics,
    check_centers_against_sequence,
    check_sequence_ext,
    hamming,
    idx1_columns,
    parse_centers,
    per_centre_energies,
    split_per_centre,
)
from .atomiumph_join import (
    _as_number,
    align_entries,
    align_ext,
    drop_preamble,
    first_token,
    parse_fasta,
    read_metrics,
)

# Sidecar written by the run (see run_atomiumph.py); the chains are run-wide.
META_FILENAME = ".meta.json"
EXPECTED_KEY = "atomiumph_expected_per_structure"
BINDER_CHAINS_KEY = "atomiumph_binder_chains"
TARGET_CHAINS_KEY = "atomiumph_target_chains"
CENTER_MODE_KEY = "atomiumph_center_mode"
OUTPUT_SCOPE_KEY = "atomiumph_output_scope"
# Model noise decides which centres are picked; older leaves recover it from the tasks.
MODEL_NOISE_KEY = "atomiumph_model_noise"
LAM_SWEEP_KEY = "atomiumph_lam_sweep"
# Changes which positions may move, so two values are not like-for-like.
PROTECT_TITRATABLE_KEY = "atomiumph_protect_titratable"
# Modelled because the upstream client defaults it to 0.5 and design_ph.py to 0.0.
APO_WEIGHT_KEY = "atomiumph_apo_weight"
# The value design_ph was GIVEN (--binder-alone forces 0.0), not the one typed.
CHARGE_PRIOR_KEY = "atomiumph_charge_prior"
# True = no target in the graph: target-dependent numbers are undefined, not measured.
BINDER_ALONE_KEY = "atomiumph_binder_alone"


# Written per subgroup by atomiumph.sh from the image's baked /opt/atomium_ph/COMMIT.
COMMIT_FILENAME = "image_commit.txt"

# Suffixes design_ph.py appends to the stem; ".ext.fa" must be tried before ".fa".
SUFFIXES = (
    ("metrics", ".metrics.csv"),
    ("couplings", ".couplings.csv"),
    ("centers", ".centers.json"),
    ("ext_fa", ".ext.fa"),
    ("fa", ".fa"),
)

# Directories the run creates that never hold design_ph output.
SKIP_DIRS = ("atomiumph_logs", "atomiumph_tasks", "inputs")

# Names this collector owns; a colliding metrics column becomes metrics_<name>.
RESERVED = {
    "join_mode",
    "join_key",
    "join_checked_fields",
    "ext_join_mode",
    "ext_checked_fields",
    "ext_status",
    "center_mode",
    "output_scope",
    "n_metrics_rows",
    "n_fa_entries",
    "n_ext_entries",
    "n_expected",
    "n_preamble_dropped",
    "entry_index",
    "binder_alone",
    "binder_chains",
    "target_chains",
    "image_commit",
    "sequence",
    "sequence_ext",
    "seq_len",
    "centers",
    "n_centers",
    "centers_source",
    "centers_resnum_key",
    "placement_score_min",
    "charge_field_min",
    "charge_field_max",
    "n_redesign",
    "centers_seq_check",
    "centers_match_metrics",
    # Numeric centre positions (idx1_columns); British 'centre', see the docstring.
    *[f"centre{k}_idx1" for k in range(1, MAX_CENTRE_COLUMNS + 1)],
    "n_centres_idx1",
    "centres_idx1_basis",
    "dE_complex_centres",
    "dE_apo_centres",
    "ddE_centres",
    "ddE_min",
    "placement_metric",
    "redesign_scope",
    "output_predates_meta",
    "native_sequence",
    "n_diff_native",
    "model_noise",
    "lam_sweep",
    "protect_titratable",
    # design_ph echoes apo_weight too (design_ph.py:1869); kept as metrics_apo_weight.
    "apo_weight",
    # Same reasoning as apo_weight; --binder-alone makes it mode-dependent.
    "charge_prior",
    "metrics_path",
    "couplings_path",
    "header",
    # metrics.csv carries `name` (design id) and `centers` ("10:HIS-S"): both renamed.
    "name",
}

# Known collisions, renamed silently; any other collision prints a warning.
EXPECTED_COLLISIONS = {"name", "centers", "apo_weight"}


# --- file discovery ---


def index_outputs(
    out_dir: Path, skip: tuple[str, ...] = ()
) -> dict[str, dict[str, list[Path]]]:
    """Map ``stem -> kind -> [paths]`` for every design_ph output under ``out_dir``.

    Recursive (the layout under ``--out_folder`` is undocumented), and lists so an
    ambiguous stem can be reported instead of resolved by luck. ``skip`` names further
    directories to walk past: a legacy flat leaf is indexed with
    ``skip=(SUBMISSIONS_DIRNAME,)`` so a submission's output is not read as the leaf's.
    """
    index: dict[str, dict[str, list[Path]]] = {}
    for path in sorted(out_dir.rglob("*")):
        if not path.is_file():
            continue
        parts = path.relative_to(out_dir).parts[:-1]
        if any(part in SKIP_DIRS or part in skip for part in parts):
            continue
        name = path.name
        for kind, suffix in SUFFIXES:
            if name.endswith(suffix) and len(name) > len(suffix):
                stem = name[: -len(suffix)]
                index.setdefault(stem, {}).setdefault(kind, []).append(path)
                break
    return index


def commit_for(path: Path, out_dir: Path) -> str:
    """The image commit recorded beside this output, walking up to ``out_dir`` (the
    leaf: an output may sit in a submission dir or, on an old leaf, directly under it)."""
    here = path.parent
    while True:
        marker = here / COMMIT_FILENAME
        if marker.is_file():
            try:
                return marker.read_text().strip()
            except OSError:
                return ""
        if here == out_dir or here.parent == here:
            return ""
        here = here.parent



# --- the collector ---


def read_meta(out_dir: Path) -> dict:
    """The leaf's sidecar, or ``{}`` for a run_dir written without one.

    It lives at the LEAF, not in a submission dir: the driver writes it once per run
    and collect stamps every submission's rows from it.
    """
    path = out_dir / META_FILENAME
    if not path.is_file():
        return {}
    try:
        meta = json.loads(path.read_text())
    except (OSError, json.JSONDecodeError):
        return {}
    return meta if isinstance(meta, dict) else {}


# Flags recoverable from the argv tail, by column (--lam has its own TSV field).
_TAIL_FLAGS = {"model_noise": "--checkpoint_model_noise",
               "charge_prior": "--charge_prior",
               "protect_titratable": "--protect_titratable",
               "apo_weight": "--apo_weight"}


def noise_and_lam_from_tasks(out_dir: Path) -> tuple[str, str]:
    """``(model_noise, lam_sweep)`` recovered from the sub-manifests, else ``("", "")``.

    Values that differ across rows are unknown, never a guessed default.
    """
    noises: set[str] = set()
    lams: set[str] = set()
    for task_file in task_files(out_dir):
        try:
            text = task_file.read_text()
        except OSError:
            continue
        for line in text.splitlines():
            if not line.strip():
                continue
            fields = line.split("\t")
            if len(fields) < 5:
                continue
            lams.add(fields[3].strip())
            tail = fields[4].split()
            for i, token in enumerate(tail):
                if token == "--checkpoint_model_noise" and i + 1 < len(tail):
                    noises.add(tail[i + 1])
                elif token.startswith("--checkpoint_model_noise="):
                    noises.add(token.split("=", 1)[1])
    noise = noises.pop() if len(noises) == 1 else ""
    lam = lams.pop() if len(lams) == 1 else ""
    return noise, lam


def task_files(leaf_dir: Path) -> list[Path]:
    """Every submission's sub-manifests, newest submission first, then a flat leaf's."""
    subs = submission_dirs(leaf_dir)
    dirs = subs + ([leaf_dir] if subs[-1] != leaf_dir else [])
    return [f for d in dirs for f in sorted((d / "atomiumph_tasks").glob("task_*.tsv"))]


def run_params_from_tasks(out_dir: Path) -> dict[str, str]:
    """Run parameters recoverable from the sub-manifests, ``{column: value}``.

    For leaves whose ``.meta.json`` predates a key. A value not identical across every
    row -- of every submission -- is omitted, never defaulted: an absent key reads as NA.
    """
    found: dict[str, set[str]] = {k: set() for k in _TAIL_FLAGS}
    lams: set[str] = set()
    for task_file in task_files(out_dir):
        try:
            text = task_file.read_text()
        except OSError:
            continue
        for line in text.splitlines():
            fields = line.split("\t")
            if len(fields) < 5 or not line.strip():
                continue
            lams.add(fields[3].strip())
            tail = fields[4].split()
            for column, flag in _TAIL_FLAGS.items():
                for i, token in enumerate(tail):
                    if token == flag and i + 1 < len(tail):
                        found[column].add(tail[i + 1])
                    elif token.startswith(f"{flag}="):
                        found[column].add(token.split("=", 1)[1])
    out = {k: (v.pop() if len(v) == 1 else "") for k, v in found.items()}
    out["lam_sweep"] = lams.pop() if len(lams) == 1 else ""
    return out


def _error_row(parent: str, message: str, data: dict[str, Any]) -> Collected:
    """One child row recording that this parent's output could not be trusted.

    ``path=""`` so a later ``-i atomiumph_path`` cannot hand a .metrics.csv to a tool.
    """
    return Collected(name=f"{parent}_p0", parent=parent, path="",
                     status=f"error: {message}", data=data)


def collect_atomiumph(ctx: CollectCtx) -> CollectEach:
    """Per-parent collector: one child row ``<parent>_p<i>`` per designed sequence."""
    # Leaf-wide, newest submission first: per stem the newest submission's files win,
    # which is the rule by_design applies per design. A create tool keys its output by
    # stem, so a submission's task list is not needed to tell the two apart.
    subs = submission_dirs(ctx.leaf_dir)
    index: dict[str, dict[str, list[Path]]] = {}
    for sub in subs:
        for stem, kinds in index_outputs(sub).items():
            index.setdefault(stem, kinds)
    if subs[-1] != ctx.leaf_dir:
        # A leaf written before submission dirs: its own output is older than every one.
        for stem, kinds in index_outputs(
            ctx.leaf_dir, skip=(SUBMISSIONS_DIRNAME,)
        ).items():
            index.setdefault(stem, kinds)
    meta = read_meta(ctx.leaf_dir)
    expected = meta.get(EXPECTED_KEY)
    expected = expected if isinstance(expected, int) else pd.NA
    # --binder-alone: no target in the graph; absent (older leaves) means False.
    binder_alone = bool(meta.get(BINDER_ALONE_KEY, False))
    run_columns = {
        "binder_alone": binder_alone,
        "binder_chains": str(meta.get(BINDER_CHAINS_KEY, "")),
        "target_chains": str(meta.get(TARGET_CHAINS_KEY, "")),
        # Run-wide, and both decide how a row must be read.
        "center_mode": str(meta.get(CENTER_MODE_KEY, "")),
        "output_scope": str(meta.get(OUTPUT_SCOPE_KEY, "")),
    }
    # Model noise decides which centres are picked; older leaves fall back to the tasks.
    sidecar = {
        "model_noise": str(meta.get(MODEL_NOISE_KEY, "") or ""),
        "lam_sweep": str(meta.get(LAM_SWEEP_KEY, "") or ""),
        "protect_titratable": str(meta.get(PROTECT_TITRATABLE_KEY, "") or ""),
        "apo_weight": str(meta.get(APO_WEIGHT_KEY, "") or ""),
        "charge_prior": str(meta.get(CHARGE_PRIOR_KEY, "") or ""),
    }
    if not all(sidecar.values()):
        from_tasks = run_params_from_tasks(ctx.leaf_dir)
        for key, value in sidecar.items():
            sidecar[key] = value or from_tasks.get(key, "")
    run_columns.update(sidecar)
    warned: set[str] = set()
    stale_warned: set[str] = set()

    # Advisory only: mtimes are unsound (partial reruns, copies); submit is the guard.
    meta_mtime = 0.0
    meta_path = ctx.leaf_dir / META_FILENAME
    if meta_path.is_file():
        try:
            meta_mtime = meta_path.stat().st_mtime
        except OSError:
            meta_mtime = 0.0

    def stale_files(files: dict[str, list[Path]]) -> list[Path]:
        """Output files older than the sidecar, i.e. left by an earlier submit."""
        if not meta_mtime:
            return []
        out: list[Path] = []
        for paths in files.values():
            for path in paths:
                try:
                    if path.stat().st_mtime < meta_mtime:
                        out.append(path)
                except OSError:
                    continue
        return sorted(out)

    # Batch mode does not abort on a per-structure failure: report the count once.
    # The driver calls this per submission and the index is leaf-wide: report once.
    absent = [str(n) for n in ctx.ready.index if str(n) not in index]
    if absent and ctx.out_dir == subs[0]:
        shown = ", ".join(absent[:20]) + (" …" if len(absent) > 20 else "")
        print(
            f"atomiumph: {len(absent)} of {len(ctx.ready.index)} parent(s) produced no "
            f"design_ph output and collect no rows: {shown}\n"
            f"  (batch mode does not abort on a per-structure failure -- read the "
            f"failure list at the end of the task's .out)"
        )

    def one(d: DesignCtx) -> Iterable[Collected]:
        files = index.get(d.name)
        if not files:
            # Reported above; the framework leaves the parent uncollected.
            return

        base: dict[str, Any] = {
            "join_mode": "",
            "join_key": "",
            "join_checked_fields": "",
            "ext_join_mode": "",
            "ext_checked_fields": "",
            "n_metrics_rows": pd.NA,
            "n_fa_entries": pd.NA,
            "n_ext_entries": pd.NA,
            "n_expected": expected,
            # NA, not 0: an error row that never parsed the FASTA observed no preamble.
            "n_preamble_dropped": pd.NA,
            # NA, never False: an error row has not disagreed, it was just not checked.
            "centers_seq_check": pd.NA,
            "centers_match_metrics": pd.NA,
            # Numeric centre positions: NA on every error row (see idx1_columns).
            **{f"centre{k}_idx1": pd.NA for k in range(1, MAX_CENTRE_COLUMNS + 1)},
            "n_centres_idx1": pd.NA,
            # An explicit value, not "": an error row publishes no position, and a
            # blank basis would be an eighth, undocumented reason.
            "centres_idx1_basis": "error_row",
            # False = this stem's files are newer than the sidecar, i.e. normal.
            "output_predates_meta": False,
            "native_sequence": "",
            "n_diff_native": pd.NA,
            **run_columns,
            "image_commit": "",
        }

        stale = stale_files(files)
        if stale:
            base["output_predates_meta"] = True
            if d.name not in stale_warned:
                stale_warned.add(d.name)
                print(
                    f"atomiumph: {d.name}: {len(stale)} output file(s) are OLDER than "
                    f"the leaf's {META_FILENAME}. Either this leaf was submitted twice "
                    f"under one dir label and these are the earlier run's results "
                    f"(in which case the run columns on these rows are WRONG), or the "
                    f"run_dir was copied in a way that did not preserve mtimes. "
                    f"Check atomiumph_output_predates_meta before using these rows."
                )

        for kind in ("metrics", "fa", "ext_fa", "centers", "couplings"):
            if len(files.get(kind, [])) > 1:
                where = ", ".join(str(p) for p in files[kind])
                yield _error_row(
                    d.name, f"ambiguous output: {len(files[kind])} {kind} files ({where})",
                    {**base, "join_mode": "failed"},
                )
                return

        metrics_path = files.get("metrics", [None])[0]
        fasta_path = files.get("fa", [None])[0]
        if metrics_path is None or fasta_path is None:
            missing = ".metrics.csv" if metrics_path is None else ".fa"
            # Any file of the stem anchors the image_commit.txt walk, if there is one.
            anchor = next((p for paths in files.values() for p in paths), None)
            base["image_commit"] = commit_for(anchor, ctx.leaf_dir) if anchor else ""
            yield _error_row(
                d.name, f"incomplete output: {d.name}{missing} is absent",
                {**base, "join_mode": "failed"},
            )
            return

        base["image_commit"] = commit_for(metrics_path, ctx.leaf_dir)
        columns, rows, n_overflow = read_metrics(metrics_path)
        # The stem is the parent name, and design_ph writes the echo as <stem>_native.
        all_entries = parse_fasta(fasta_path)
        entries, dropped = drop_preamble(all_entries, d.name)
        # Keep the `_native` echo (never a stage-1 seed): the n_diff_native baseline.
        native = next(
            (
                seq
                for head, seq in all_entries[: max(dropped, 0)]
                if first_token(head).casefold()
                in (f"{d.name.casefold()}_native", "native")
            ),
            "",
        )
        # join=" ": .ext.fa is space-separated tokens, so wrapped lines must not fuse.
        ext_entries, _ = drop_preamble(
            parse_fasta(files["ext_fa"][0], join=" ") if files.get("ext_fa") else [],
            d.name,
        )
        base.update(
            n_metrics_rows=len(rows),
            n_fa_entries=len(entries),
            n_ext_entries=len(ext_entries),
            n_preamble_dropped=dropped,
            native_sequence=native,
        )

        if n_overflow:
            yield _error_row(
                d.name,
                f"malformed metrics: {n_overflow} row(s) carry more fields than the "
                f"{len(columns)}-column header, so their values are shifted",
                {**base, "join_mode": "failed"},
            )
            return

        join = align_entries(entries, columns, rows)
        if join.mode == "failed":
            # Never paper over this: an error row, not numbers on the wrong sequences.
            yield _error_row(
                d.name, f"cannot map sequences to metrics: {join.note}",
                {**base, "join_mode": "failed",
                 "join_checked_fields": ",".join(join.checked)},
            )
            return

        ext = align_ext(entries, ext_entries)
        base.update(
            join_mode=join.mode,
            join_key=",".join(join.keys),
            join_checked_fields=",".join(join.checked),
            ext_join_mode=ext.mode,
            ext_checked_fields=",".join(ext.checked),
        )

        centers = parse_centers(files.get("centers", [None])[0])
        couplings = files.get("couplings", [None])[0]

        # Centre trust check: the sequence must carry the token's residue at its index.
        seq_checks = [
            check_centers_against_sequence(centers.checks, sequence)
            for (_, sequence), _ in join.pairs
        ]
        bad = next(((v, why) for v, why in seq_checks if v is False), None)
        if bad is not None:
            yield _error_row(
                d.name,
                f"centres do not match the designed sequence: {bad[1]}. The centre "
                f"index base (centers_resnum_key="
                f"{centers.columns['centers_resnum_key']!r}) or the designed chain is "
                f"wrong, so no centre column can be trusted",
                {**base, "join_mode": join.mode,
                 "join_key": ",".join(join.keys),
                 "join_checked_fields": ",".join(join.checked),
                 **centers.columns, "centers_seq_check": False,
                 # The one failure that disproves the index base: say so in the basis.
                 "centres_idx1_basis": "seq_check_failed"},
            )
            return

        # Second check: centers.json vs each row's own centers cell; unreadable is NA.
        lower_cols = {c.casefold(): c for c in columns}

        # Per-centre energy split and consistency checks, before any row is yielded.
        per_centre = [
            per_centre_energies(row, lower_cols, centers.columns.get("n_centers"))
            for _, row in join.pairs
        ]
        bad_pc = next((x for x in per_centre if x.note), None)
        if bad_pc is not None:
            yield _error_row(
                d.name,
                f"per-centre energies are inconsistent: {bad_pc.note}",
                {**base, "join_mode": join.mode,
                 "join_key": ",".join(join.keys),
                 "join_checked_fields": ",".join(join.checked),
                 **centers.columns},
            )
            return

        metrics_centers_col = lower_cols.get("centers")
        match_checks = [
            check_centers_against_metrics(
                centers.pairs,
                row.get(metrics_centers_col, "") if metrics_centers_col else None,
            )
            for _, row in join.pairs
        ]
        bad_match = next(((v, why) for v, why in match_checks if v is False), None)
        if bad_match is not None:
            yield _error_row(
                d.name,
                f"centres disagree between centers.json and the metrics rows: "
                f"{bad_match[1]}. The per-parent centre columns would describe a "
                f"different design from the row they sit on",
                {**base, "join_mode": join.mode,
                 "join_key": ",".join(join.keys),
                 "join_checked_fields": ",".join(join.checked),
                 **centers.columns, "centers_seq_check": seq_checks[0][0],
                 "centers_match_metrics": False},
            )
            return

        # .ext.fa has its own status: its absence must not hide a good ddE_mean.
        ext_status = {
            "missing": f"error: {d.name}.ext.fa is absent",
            "failed": f"error: cannot map sequence_ext: {ext.note}",
        }.get(ext.mode, "OK")

        for i, ((header, sequence), row) in enumerate(join.pairs):
            data: dict[str, Any] = dict(base)
            data["entry_index"] = i
            data["sequence"] = sequence
            data["seq_len"] = len(sequence)
            # Distance from the echoed input (NA on a length mismatch or absent echo).
            data["n_diff_native"] = hamming(sequence, native)
            data["centers_match_metrics"] = match_checks[i][0]
            # sequence_ext must be THIS design, token for token.
            ext_seq = ext.seqs[i] if ext.seqs else ""
            row_ext_status = ext_status
            if ext_seq:
                ok_ext, why = check_sequence_ext(ext_seq, sequence)
                if not ok_ext:
                    ext_seq = ""
                    row_ext_status = (
                        f"error: sequence_ext does not match the canonical sequence: "
                        f"{why}"
                    )
            data["ext_status"] = row_ext_status
            data["sequence_ext"] = ext_seq
            # Metrics columns pass through verbatim; new upstream columns need no code.
            for column in columns:
                key = column
                if key in RESERVED:
                    # Known collisions (name, centers) become metrics_<name> quietly.
                    key = f"metrics_{column}"
                    if column not in warned and column not in EXPECTED_COLLISIONS:
                        warned.add(column)
                        print(
                            f"atomiumph: metrics column {column!r} collides with a "
                            f"trust column; collected as {key!r}"
                        )
                if column.casefold() in {c.casefold() for c in PER_CENTRE_COLUMNS}:
                    # Numeric only: several centres -> NA (see <name>_centres).
                    parts = split_per_centre(row.get(column, ""))
                    data[key] = _as_number(parts[0]) if len(parts) == 1 else pd.NA
                else:
                    data[key] = _as_number(row.get(column, ""))
            data.update(per_centre[i].columns)
            data.update(centers.columns)
            data["centers_seq_check"] = seq_checks[i][0]
            # After centers.columns and the seq check: idx1 is gated on both.
            data.update(
                idx1_columns(
                    centers,
                    run_columns["output_scope"],
                    run_columns["binder_chains"],
                    seq_checks[i][0],
                )
            )
            data["metrics_path"] = str(metrics_path)
            data["couplings_path"] = str(couplings) if couplings else ""
            data["header"] = header
            # Last: blank what is undefined without a target.
            if binder_alone:
                blank_target_columns(data)
            yield Collected(
                name=f"{d.name}_p{i}",
                parent=d.name,
                path=fasta_path,
                status="OK",
                data=data,
            )

    return one
