#!/usr/bin/env python3
"""Submit RFD4-Proteina (`rfd4-generate`) tasks from a condition spec; see the skill.

Targets the prosapia dev API at 08b84ba: ``ManifestCtx`` carries ``source_df`` /
``submission_dir`` / ``leaf``, and every submit writes into its own
``<leaf>/.submissions/<NN>/``. The collector reads its bookkeeping from
``<submission>/.rfd4proteina.json``; only ``root_designs`` goes to the leaf sidecar,
unioned with what earlier submissions recorded.
"""

import json
import random
import re
import shutil
from contextlib import contextmanager
from argparse import ArgumentParser
from pathlib import Path
from typing import Any

import yaml

from prosapia.core import CommonArgs, ManifestCtx
from prosapia.core.data_manager import LookupFn
from prosapia.core.executors import volume_path
from prosapia.utils import resolve_template

SPEC_DIRNAME = "spec"
SUBMISSION_META_NAME = ".rfd4proteina.json"
# Not {braces}: those are the {expr} island syntax, whose grammar is integers only.
TARGET_TOKEN = "@TARGET_SEGMENTS@"
TASKS_DIRNAME = "tasks"
STAGED_SPEC_NAME = "spec.yaml"

# The value -i holds when the caller never passed one. Must equal spec.py's default.
NO_INPUT_COLUMN = "not applicable"

_DESIGN_KEY = re.compile(r"^[A-Za-z0-9_]+$")


class RFD4ProteinaArgs(CommonArgs):
    spec: str | None
    designs: str | None
    contig: str | None
    num_replicates: int
    num_jobs: int
    shard_size: int
    seed: int | None
    design_prefix: str | None
    compile_model: bool
    no_prevalidate: bool
    quiet_model: bool
    set: list[str]
    target_segments: str | None


def add_run_rfd4proteina_args(parser: ArgumentParser) -> None:
    parser.add_argument(
        "--spec",
        type=str,
        required=True,
        help="REQUIRED. Condition spec (.yaml/.yml/.json). ROOT run (no -t): every "
        "top-level key is a design and carries its own CIF `input`, resolved against "
        "THIS file's directory. CHILD run (-t): a TEMPLATE with one key and NO "
        "`input`, whose contig/conditions may carry {expr} islands resolved per row. "
        "Allowed fields: input, input_as_annotated_cif, contig, conditions, plus the "
        "reserved top-level `global_args`.",
    )
    parser.add_argument(
        "--designs",
        type=str,
        default=None,
        help="ROOT only: comma-separated subset of the spec's design keys (default: "
        "all). In a child run select rows with -f/-w.",
    )
    parser.add_argument(
        "--contig",
        type=str,
        default=None,
        help="Contig written into EVERY design key that runs, replacing the spec's own "
        "(a missing key gains it). Default: the spec is untouched. Verbatim and "
        "unchecked: rfd4 syntax (one comma-separated string, `/0` chain break, "
        "label_seq_id residue ids, designed segments as length ranges), not rfd3's. "
        "ROOT: set in the staged copy of the spec after --designs; the spec file is "
        "not modified; {expr} islands are not resolved. CHILD: set on the template "
        "before {expr} resolution, so islands are resolved per row, e.g. "
        "'60-80, /0, A1-{rfd4proteina_n_preserved_found}'. May contain "
        f"{TARGET_TOKEN}, substituted when --target-segments is given. An empty string "
        "is written as an empty string.",
    )
    parser.add_argument(
        "--num-replicates",
        type=int,
        default=1,
        help="Designs per design key. ROOT: the TOTAL per key, which --num-jobs splits "
        "across tasks. CHILD: the number per ROW, so the run is rows x this. Default 1.",
    )
    parser.add_argument(
        "--num-jobs",
        type=int,
        default=1,
        help="ROOT only: tasks to split each key's replicates across. In a child run "
        "the rows are the fan-out and --shard-size is the packing. Default 1.",
    )
    parser.add_argument(
        "--shard-size",
        type=int,
        default=4,
        help="CHILD only: table rows packed into one `rfd4-generate` call, run in "
        "series with the weights loaded once. Default 4 (lower than rfdiffusion3's 10: "
        "a task holds shard_size x --num-replicates designs and upstream publishes no "
        "per-design runtime). Raise it once a run has been measured.",
    )
    parser.add_argument(
        "--seed",
        type=int,
        default=None,
        help="Base seed; task k runs with base + k. Unset, a base is drawn once and "
        "printed; it is also in manifest field 5 and each task's log, not in the "
        "table or the sidecar. Upstream's own default is `seed + job_id` with job_id "
        "0, i.e. identical designs from every task.",
    )
    parser.add_argument(
        "--design-prefix",
        type=str,
        default=None,
        help="Prefix for ROOT row names and for CHILD shard directories only (default: "
        "none). ROOT rows are <prefix><design_key>_t<task>_<replicate>; CHILD rows "
        "stay <parent_row>_<replicate>, so two child runs from one parent table into "
        "the same child table collide on row names. --table-label forks a child run.",
    )
    parser.add_argument(
        "--compile-model",
        action="store_true",
        help="Re-enable torch.compile (drops the preset's compile_lengths: null). OFF "
        "by default: the warm-up costs minutes and its cache dies with the container.",
    )
    parser.add_argument(
        "--no-prevalidate",
        action="store_true",
        help="Skip prevalidate_inputs, which is ON by default so a bad spec fails "
        "before the first sample. It runs AFTER the weights load, so it saves GPU "
        "time, not model-load time.",
    )
    parser.add_argument(
        "--quiet-model",
        action="store_true",
        help="Run with verbose=false (upstream's default). Verbose is ON here because "
        "the per-design condition summary is the only place a condition that matched "
        "ZERO atoms shows, and that is not an error upstream.",
    )
    parser.add_argument(
        "--set",
        action="append",
        default=[],
        metavar="KEY=VALUE",
        help="Raw Hydra override, verbatim and repeatable (e.g. --set batch_size=4). "
        "Hydra syntax is key=value, never --key value. An override naming one of this "
        "tool's own overrides (inference_experiment, metrics_tags, skip_existing, "
        "compress_outputs, save_chain_of_interest, verbose, prevalidate_inputs, "
        "compile_lengths) replaces it, and the builder says which it dropped; inputs, "
        "out_dir, subset_to_examples, num_replicates and seed are fixed arguments of "
        "the task script and are not deduplicated (what Hydra does with a duplicate "
        "key is not established here). Overrides reach the program by word splitting, so a value must contain no SPACE (write "
        "[a,b], never [a, b]); do not pass ~metrics (unnecessary, and bash tilde-"
        "expands it).",
    )
    parser.add_argument(
        "--target-segments",
        type=str,
        default=None,
        help=f"Run-level target crop, substituted into the spec wherever the literal "
        f"{TARGET_TOKEN} appears. Comma-separated contig tokens in the INPUT frame, "
        "chain breaks included, e.g. 'B71-183, /0, B207-262'. {expr} islands are "
        "resolved per row in a child run. Nothing checks that the residues exist.",
    )


def _load_spec(spec_path: Path) -> dict[str, Any]:
    return yaml.safe_load(spec_path.read_text())  # YAML is a JSON superset


def _examples(spec: dict[str, Any]) -> dict[str, dict]:
    """Design keys with ``global_args`` folded in, as upstream's split_global_args does."""
    global_args = spec.get("global_args", {})
    return {
        key: {**global_args, **example}
        for key, example in spec.items()
        if key != "global_args"
    }


def _with_contig(design: dict, contig: str | None) -> dict:
    return design if contig is None else {**design, "contig": contig}


def _input_paths(example: dict, spec_dir: Path) -> list[Path]:
    raw = example["input"]
    entries = [raw] if isinstance(raw, str) else list(raw)
    # Upstream resolves a relative input against the SPEC FILE's directory.
    return [
        p if p.is_absolute() else (spec_dir / p).resolve() for p in map(Path, entries)
    ]


def _unique_name(name: str, taken: set[str]) -> str:
    candidate, index = name, 2
    while candidate in taken:
        candidate = f"{index}_{name}"
        index += 1
    return candidate


def _stage(
    examples: dict[str, dict],
    spec: dict[str, Any],
    spec_path: Path,
    staging: Path,
) -> Path:
    """Copy a root spec and its structures into one dir, rewriting `input` to basenames.

    Upstream resolves a relative input against the spec file's own directory, so a spec
    copied alone would look in the wrong place and ``../../x.cif`` would escape the leaf.
    """
    staging.mkdir(parents=True, exist_ok=True)
    spec_dir = spec_path.parent

    staged_names: dict[Path, str] = {}
    for example in examples.values():
        for source in _input_paths(example, spec_dir):
            if source in staged_names:
                continue
            staged_names[source] = _unique_name(source.name, set(staged_names.values()))
            shutil.copy2(source, staging / staged_names[source])

    staged_spec: dict[str, Any] = {}
    if isinstance(spec.get("global_args"), dict):
        staged_spec["global_args"] = dict(spec["global_args"])
    for key, example in examples.items():
        rewritten = dict(example)
        names = [staged_names[s] for s in _input_paths(example, spec_dir)]
        rewritten["input"] = names[0] if isinstance(example["input"], str) else names
        staged_spec[key] = rewritten

    out = staging / STAGED_SPEC_NAME
    out.write_text(
        yaml.safe_dump(staged_spec, sort_keys=False, default_flow_style=False)
    )
    shutil.copy2(spec_path, staging / f"original{spec_path.suffix}")
    return out


def _write_child_spec(
    instantiated: dict[str, dict], spec_path: Path, staging: Path
) -> Path:
    """Write the instantiated child spec with ABSOLUTE inputs, copying no structures."""
    staging.mkdir(parents=True, exist_ok=True)
    out = staging / STAGED_SPEC_NAME
    out.write_text(
        yaml.safe_dump(instantiated, sort_keys=False, default_flow_style=False)
    )
    shutil.copy2(spec_path, staging / f"template{spec_path.suffix}")
    return out


@contextmanager
def _cached_table_reads(lookup: LookupFn):
    """Memoise ``DataManager.read_frame`` while a manifest is built.

    ``lookup`` re-parses every ancestor TSV on every hop, for every placeholder of every
    row: thousands of rows over wide tables look like a hang. The tables are read-only
    during the build, so one parse per table is enough. Falls back to a no-op when the
    lookup is not a bound ``DataManager.lookup`` partial.
    """
    dm = getattr(getattr(lookup, "func", None), "__self__", None)
    original = getattr(dm, "read_frame", None)
    if original is None:
        yield
        return
    cache: dict[str, Any] = {}

    def cached(table_name: str):
        if table_name not in cache:
            cache[table_name] = original(table_name)
        return cache[table_name]

    dm.read_frame = cached
    try:
        yield
    finally:
        dm.read_frame = original


def _resolve_tree(obj: Any, lookup: LookupFn, name: str) -> Any:
    """Resolve {expr} islands in a PARSED spec tree, for one row.

    Parsed, never raw text: a condition spec is full of YAML flow mappings whose braces
    are structure, not islands. Non-string keys pass through untouched.
    """
    if isinstance(obj, dict):
        return {
            (
                resolve_template(k, lookup, name) if isinstance(k, str) else k
            ): _resolve_tree(v, lookup, name)
            for k, v in obj.items()
        }
    if isinstance(obj, list):
        return [_resolve_tree(v, lookup, name) for v in obj]
    if isinstance(obj, str):
        return resolve_template(obj, lookup, name)
    return obj


def _substitute_target(obj: Any, segments: str) -> Any:
    """Replace ``@TARGET_SEGMENTS@`` everywhere in a PARSED spec tree."""
    if isinstance(obj, dict):
        return {
            (
                k.replace(TARGET_TOKEN, segments) if isinstance(k, str) else k
            ): _substitute_target(v, segments)
            for k, v in obj.items()
        }
    if isinstance(obj, list):
        return [_substitute_target(v, segments) for v in obj]
    if isinstance(obj, str):
        return obj.replace(TARGET_TOKEN, segments)
    return obj


def _row_keys(names: list[str]) -> dict[str, str]:
    """``{row_name: design_key}``, raising when two rows sanitise to one key.

    A collision would share one output directory, and the second design would
    overwrite the first with no error anywhere.
    """
    keys: dict[str, str] = {}
    source_of: dict[str, str] = {}
    for name in names:
        key = re.sub(r"[^A-Za-z0-9_]", "_", name)
        if key in source_of:
            raise ValueError(
                f"row names {source_of[key]!r} and {name!r} both sanitise to the design "
                f"key {key!r}; rename one row or filter one out."
            )
        source_of[key] = name
        keys[name] = key
    return keys


def _override_key(token: str) -> str:
    return token.split("=", 1)[0].lstrip("+~").strip()


def _tool_overrides(args: RFD4ProteinaArgs) -> list[str]:
    return [
        # quickstart composes NO metrics group and runs eagerly (compile_lengths: null).
        "inference_experiment=quickstart",
        # Belt and braces if a caller swaps the experiment: refolding metrics would
        # need an AF2/AF3/OpenFold3 runtime this tool does not carry.
        "metrics_tags=[]",
        # Upstream's default is true, which silently skips any design whose
        # *_generated.cif already exists and still reports success. prosapia's
        # --force/label rules own the rerun contract.
        "skip_existing=false",
        # The collector reads plain CIF with gemmi; .cif.zst would need a decoder.
        "compress_outputs=false",
        "save_chain_of_interest=false",
        f"verbose={'false' if args.quiet_model else 'true'}",
        f"prevalidate_inputs={'false' if args.no_prevalidate else 'true'}",
    ] + ([] if args.compile_model else ["compile_lengths=null"])


def _resolved_overrides(args: RFD4ProteinaArgs) -> str:
    tool_overrides = _tool_overrides(args)
    user_keys = {_override_key(s) for s in args.set}
    kept = [o for o in tool_overrides if _override_key(o) not in user_keys]
    dropped = [o for o in tool_overrides if _override_key(o) in user_keys]
    if dropped:
        print(
            f"NOTE: --set replaces this tool's own override(s): {', '.join(dropped)}. "
            "Hydra refuses the same key twice, so yours is used."
        )
    return " ".join(kept + list(args.set))


def _split_replicates(total: int, njobs: int) -> list[int]:
    """Even split, remainder to the lowest task ids, as upstream's split_replicates_by_job."""
    per, remainder = divmod(total, njobs)
    return [per + (1 if i < remainder else 0) for i in range(njobs)]


def _base_seed(args: RFD4ProteinaArgs) -> int:
    return (
        args.seed if args.seed is not None else random.SystemRandom().randrange(2**31)
    )


def _write_submission_meta(ctx: ManifestCtx[RFD4ProteinaArgs], **fields: Any) -> Path:
    """Write THIS submission's bookkeeping next to its outputs.

    Not ``ctx.write_meta``: that merges into the leaf-wide ``.meta.json``, so a second
    submit into the same leaf would replace the first submission's ``tasks``/``rows``.
    """
    path = ctx.submission_dir / SUBMISSION_META_NAME
    path.write_text(json.dumps(fields, indent=2, default=str))
    return path


def _union_root_designs(
    ctx: ManifestCtx[RFD4ProteinaArgs], groups: list[str]
) -> list[str]:
    """This submission's groups plus every earlier submission's, order preserved.

    ``CollectCtx.ready`` for a ROOT create reads ``root_designs`` from the LEAF sidecar,
    which every submission shares. Overwriting it would make the previous submission's
    designs invisible to every later collect.
    """
    existing: list[str] = []
    leaf_dir = ctx.submission_dir.parent.parent
    try:
        previous = json.loads((leaf_dir / ".meta.json").read_text())
        recorded = previous.get("root_designs")
        if isinstance(recorded, list):
            existing = [str(g) for g in recorded]
    except (OSError, ValueError):
        existing = []
    merged = list(existing)
    merged.extend(g for g in groups if g not in existing)
    return merged


def _manifest_row(
    group: str,
    keys: list[str],
    task: int,
    replicates: int,
    seed: int,
    spec_arg: Path,
    tasks_root: Path,
    overrides: str,
) -> tuple[str, ...]:
    return (
        group,
        ",".join(keys),
        str(task),
        str(replicates),
        str(seed),
        str(spec_arg),
        str(tasks_root / group),
        overrides,
        str(len(keys) * replicates),
    )


def _build_root(
    ctx: ManifestCtx[RFD4ProteinaArgs], spec_path: Path
) -> list[tuple[str, ...]]:
    args = ctx.args
    raw_spec = _load_spec(spec_path)
    examples = _examples(raw_spec)

    # The key rides in the comma-joined `subset_to_examples` field and the collector's
    # `{key}_[0-9]*` glob, so a comma or a glob character would corrupt both.
    for key in examples:
        if not _DESIGN_KEY.match(key):
            raise ValueError(f"design key {key!r} must match [A-Za-z0-9_]+")

    if args.designs:
        wanted = [k.strip() for k in args.designs.split(",") if k.strip()]
        examples = {k: examples[k] for k in wanted if k in examples}

    examples = {k: _with_contig(v, args.contig) for k, v in examples.items()}

    if args.target_segments:
        examples = {
            k: _substitute_target(v, args.target_segments) for k, v in examples.items()
        }

    staged_spec = _stage(
        examples, raw_spec, spec_path, ctx.submission_dir / SPEC_DIRNAME
    )
    base_seed = _base_seed(args)
    overrides = _resolved_overrides(args)
    tasks_root = volume_path(ctx.submission_dir) / TASKS_DIRNAME
    spec_arg = volume_path(staged_spec)

    shares = _split_replicates(args.num_replicates, args.num_jobs)
    prefix = args.design_prefix or ""

    rows: list[tuple[str, ...]] = []
    groups: list[str] = []
    task_meta: dict[str, dict[str, Any]] = {}
    task_index = 0
    for key in examples:
        for job, share in enumerate(shares):
            group = f"{prefix}{key}_t{job}"
            seed = base_seed + task_index
            rows.append(
                _manifest_row(
                    group, [key], job, share, seed, spec_arg, tasks_root, overrides
                )
            )
            groups.append(group)
            task_meta[group] = {"n_replicates_task": share, "keys": [key]}
            task_index += 1

    _write_submission_meta(
        ctx, mode="root", tasks_root=str(tasks_root), tasks=task_meta
    )
    # A root run has no parent table for collect to iterate; the group names are the only
    # thing it can key off, and the framework reads them from the LEAF sidecar.
    ctx.write_meta(root_designs=_union_root_designs(ctx, groups))

    print(
        f"ROOT run: submitting {len(rows)} rfd4-generate task(s) for {len(examples)} "
        f"design key(s) from {spec_path.name}: {args.num_replicates} replicate(s) per "
        f"key over {args.num_jobs} task(s) (shares {shares}), base seed {base_seed}"
    )
    return rows


def _build_child(
    ctx: ManifestCtx[RFD4ProteinaArgs], spec_path: Path
) -> list[tuple[str, ...]]:
    args = ctx.args
    template = _with_contig(
        next(iter(_examples(_load_spec(spec_path)).values())), args.contig
    )

    names = [str(n) for n in ctx.ready.index]
    keys = _row_keys(names)

    instantiated: dict[str, dict] = {}
    row_meta: dict[str, dict[str, Any]] = {}
    with _cached_table_reads(ctx.lookup):
        for name in names:
            key = keys[name]
            resolved = _resolve_tree(template, ctx.lookup, name)
            resolved["input"] = str(
                volume_path(str(ctx.ready.at[name, args.input_column]).strip())
            )
            if args.target_segments:
                segments = resolve_template(args.target_segments, ctx.lookup, name)
                resolved = _substitute_target(resolved, segments)
            instantiated[key] = resolved
            row_meta[name] = {"design_key": key}

    staged_spec = _write_child_spec(
        instantiated, spec_path, ctx.submission_dir / SPEC_DIRNAME
    )
    base_seed = _base_seed(args)
    overrides = _resolved_overrides(args)
    tasks_root = volume_path(ctx.submission_dir) / TASKS_DIRNAME
    spec_arg = volume_path(staged_spec)
    prefix = args.design_prefix or ""

    rows: list[tuple[str, ...]] = []
    task_meta: dict[str, dict[str, Any]] = {}
    for shard, start in enumerate(range(0, len(names), args.shard_size)):
        chunk = names[start : start + args.shard_size]
        group = f"{prefix}shard{shard}"
        shard_keys = [keys[n] for n in chunk]
        rows.append(
            _manifest_row(
                group,
                shard_keys,
                shard,
                args.num_replicates,
                base_seed + shard,
                spec_arg,
                tasks_root,
                overrides,
            )
        )
        task_meta[group] = {"keys": shard_keys}
        for name in chunk:
            row_meta[name].update(
                {"group": group, "n_replicates_task": args.num_replicates}
            )

    _write_submission_meta(
        ctx, mode="child", tasks_root=str(tasks_root), tasks=task_meta, rows=row_meta
    )

    print(
        f"CHILD run: submitting {len(rows)} rfd4-generate task(s) for {len(names)} "
        f"row(s) of {args.table!r} from the template {spec_path.name}: "
        f"{args.num_replicates} replicate(s) per row, {args.shard_size} row(s) per "
        f"task, base seed {base_seed}"
    )
    return rows


def build_rfd4proteina_manifest(
    ctx: ManifestCtx[RFD4ProteinaArgs],
) -> list[tuple[str, ...]]:
    spec_path = Path(ctx.args.spec).resolve() # type: ignore
    if ctx.args.table is None:
        return _build_root(ctx, spec_path)
    return _build_child(ctx, spec_path)


__all__ = [
    "TARGET_TOKEN",
    "NO_INPUT_COLUMN",
    "SPEC_DIRNAME",
    "SUBMISSION_META_NAME",
    "STAGED_SPEC_NAME",
    "TASKS_DIRNAME",
    "add_run_rfd4proteina_args",
    "build_rfd4proteina_manifest",
]
