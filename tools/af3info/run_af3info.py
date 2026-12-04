#!/usr/bin/env python3
"""
Submit an array (SLURM or Modal): extra numbers from the files an alphafold3 leaf already
wrote, per design; no re-prediction. Flags, columns and traps: ``.claude/skills/af3info/SKILL.md``.

``action: update`` (``-t`` required), CPU only; ``-i`` has no default: it names the column
holding AF3's ``<prefix>_model.cif``, beside which the sibling JSONs are read. Blocks: core
(only ``-i``), binder (``--binder-chains`` + ``--target-chains``), designed region
(``--designed-chain`` + ``--designed-prefix``), free regions (``--region-chain`` + repeatable
``--region NAME=SPANS``, ``{expr}`` islands resolved per design here); optional ``--low-plddt
CUTOFF`` adds one whole-structure count of residues strictly below the cutoff (``--low-plddt-trim N`` ignores the termini of each chain). The numbers are meaningless on a structure
that is not this row's prediction, so the lineage walk of the structure and sequence columns
is off unless ``--allow-lineage``. Each run writes a fresh submission dir and lists its
designs in ``af3info_tasks/``, so a killed task collects as ``missing``.
"""

import re
from argparse import ArgumentParser
from pathlib import Path
from typing import cast

import pandas as pd

from prosapia.core import CommonArgs, DataManager, ManifestCtx
from prosapia.core.executors import volume_path
from prosapia.core.naming import PARENT_NAME, PARENT_TABLE, status_column
from prosapia.utils import expand_chain_spec, resolve_template

# The sentinel default_input_column (several alphafold3 leaves exist, none is a default).
NO_DEFAULT_COLUMN = "not applicable"

TOOL_NAME = "af3info"
# No dir-label segment may start with these. iptm/ipsae/ipae: the collector resets per-chain
# columns by prefix. binder/designed: leaf af3info_binder's plddt_min IS leaf af3info's
# binder_plddt_min in the table (likewise designed_plddt_min), so the two would overwrite each other.
RESERVED_LABEL_STEMS = ("iptm", "ipsae", "ipae", "binder", "designed")
DEFAULT_IPSAE_PAE_CUTOFF = 15.0
# rfd4proteina writes the first, proteinmpnn and atomium the second; same seg<k> / designed_length cells.
SEGMENT_COUNTS = ("n_generated_segments", "n_designed_segments")
# A region NAME is [a-z][a-z0-9]* and none of these: they are (or prefix) a fixed column stem,
# so <name>_plddt / _plddt_min / _n_res could clash with a fixed column or read as a per-chain one.
REGION_NAME = re.compile(r"[a-z][a-z0-9]*")
RESERVED_REGION_NAMES = {
    "plddt", "binder", "designed", "chain", "chains", "n", "stem", "input", "target", "status",
    "path", "name", "region", "regions", "tokens",
}
RESERVED_REGION_PREFIXES = ("iptm", "ipsae", "ipae")


class Af3infoArgs(CommonArgs):
    binder_chains: str | None
    target_chains: str | None
    ipsae_pae_cutoff: float | None
    sequence_column: str | None
    designed_prefix: str | None
    designed_chain: str | None
    region: list[str] | None
    region_chain: str | None
    low_plddt: float | None
    low_plddt_trim: int | None
    designs_per_task: int
    allow_lineage: bool


def _clean(value: object) -> str | None:
    """A table cell as a non-empty string, or None for null/blank/absent."""
    if value is None:
        return None
    try:
        if pd.isna(value):  # type: ignore[arg-type]
            return None
    except (TypeError, ValueError):  # arrays and other non-scalars
        return None
    text = str(value).strip()
    return text or None


def _resolve(
    ctx: ManifestCtx[Af3infoArgs], name: str, column: str, allow_lineage: bool
) -> tuple[str | None, str]:
    """(value or None, the source it came from).

    A table that HAS ``column`` answers from the row's own cell, and a blank never falls
    back to an ancestor; the lineage is walked only when the column is ABSENT and
    ``--allow-lineage`` was given.
    """
    if column in ctx.source_df.columns:
        if name not in ctx.source_df.index:
            return None, "own table"
        return _clean(ctx.source_df.at[name, column]), "own table"
    if not allow_lineage:
        return None, "lineage (refused)"
    return _clean(ctx.lookup(name, column)), "lineage"


def _as_int(text: str | None, what: str) -> int:
    """A table cell as an integer (a pandas float 12.0 is fine, 12.5 is not)."""
    if text is None:
        raise ValueError(f"{what} is blank")
    try:
        value = float(text)
    except ValueError:
        raise ValueError(f"{what} is {text!r}, not a number") from None
    if value != int(value):
        raise ValueError(f"{what} is {text!r}, not an integer")
    return int(value)


def _designed_region(
    ctx: ManifestCtx[Af3infoArgs], name: str, prefix: str
) -> tuple[int, str]:
    """(designed_length, 'a-b,c-d') of one design from the leaf's segment columns.

    If this table carries ``<prefix>_n_generated_segments`` (rfd4proteina) or
    ``<prefix>_n_designed_segments`` (proteinmpnn, atomium) every value comes from the
    row's own cells and a blank is an error (a nearest-non-null walk would mix a child's
    count with a parent's ``seg<k>``); only when the table has neither does ``ctx.lookup``
    walk the lineage. Raises ValueError with the reason; the caller makes it an error row.
    """
    own_count = next((c for c in SEGMENT_COUNTS if f"{prefix}_{c}" in ctx.source_df.columns), None)
    own = own_count is not None

    def cell(column: str) -> str | None:
        full = f"{prefix}_{column}"
        if own:
            if full not in ctx.source_df.columns:
                return None
            return _clean(ctx.source_df.at[name, full])
        return _clean(ctx.lookup(name, full))

    count_col = own_count
    if count_col is None:  # lineage: the first count name that resolves for this design
        count_col = next((c for c in SEGMENT_COUNTS if cell(c) is not None), SEGMENT_COUNTS[0])
    n = _as_int(cell(count_col), f"{prefix}_{count_col}")
    if n < 1:
        raise ValueError(f"{prefix}_{count_col} is {n}: no designed segment to score")
    length = _as_int(cell("designed_length"), f"{prefix}_designed_length")
    segments = []
    for k in range(1, n + 1):
        start = _as_int(cell(f"seg{k}_start"), f"{prefix}_seg{k}_start")
        end = _as_int(cell(f"seg{k}_end"), f"{prefix}_seg{k}_end")
        segments.append(f"{start}-{end}")
    return length, ",".join(segments)


class _ColumnAwareLookup:
    """A ``resolve_template`` lookup that never inherits a blank own cell (a copy of loopscan's).

    It stops at the first table (own, then ancestors) whose COLUMNS hold the name and returns
    that cell as is, NaN included, so a blank becomes an error row instead of another row's
    number. ``DataManager.lookup`` would return the nearest non-null.
    """

    def __init__(self, df: pd.DataFrame, run_dir: Path) -> None:
        self._df = df
        self._read_frame = DataManager(Path(run_dir)).read_frame
        self._frames: dict[str, pd.DataFrame] = {}

    def _frame(self, table: str) -> pd.DataFrame:
        if table not in self._frames:
            self._frames[table] = self._read_frame(table)
        return self._frames[table]

    def __call__(self, name: str, column: str):
        cur_df, cur_name = self._df, name
        seen: set[tuple[str, str]] = set()
        while True:
            if column in cur_df.columns:
                if cur_name not in cur_df.index:
                    return pd.NA
                value = cur_df.at[cur_name, column]
                return value.iloc[0] if isinstance(value, pd.Series) else value
            if cur_name not in cur_df.index:
                return pd.NA
            row = cur_df.loc[cur_name]
            if isinstance(row, pd.DataFrame):
                row = row.iloc[0]
            parent_table = row.get(PARENT_TABLE) if PARENT_TABLE in row.index else None
            parent_name = row.get(PARENT_NAME) if PARENT_NAME in row.index else None
            if parent_table is None or parent_name is None or pd.isna(parent_table) or pd.isna(parent_name):
                return pd.NA
            key = (str(parent_table), str(parent_name))
            if key in seen:
                return pd.NA
            seen.add(key)
            cur_df, cur_name = self._frame(str(parent_table)), str(parent_name)


def _parse_region_args(values: list[str]) -> list[tuple[str, bool, str]]:
    """--region NAME=SPANS strings -> [(name, complement, span template)], validated."""
    out: list[tuple[str, bool, str]] = []
    for raw in values:
        name, sep, spans = raw.partition("=")
        name, spans = name.strip(), spans.strip()
        if not sep or not spans:
            raise ValueError(f"--region {raw!r} is not NAME=SPANS.")
        if not REGION_NAME.fullmatch(name):
            raise ValueError(
                f"--region name {name!r} must be lowercase letters and digits starting with a "
                f"letter, no underscore (the columns are <name>_plddt, <name>_plddt_min, <name>_n_res)."
            )
        if name in RESERVED_REGION_NAMES or name.startswith(RESERVED_REGION_PREFIXES):
            raise ValueError(
                f"--region name {name!r} collides with a fixed column stem of af3info "
                f"({', '.join(sorted(RESERVED_REGION_NAMES))}; prefixes {'/'.join(RESERVED_REGION_PREFIXES)}). "
                f"Pick another."
            )
        if any(name == other for other, _, _ in out):
            raise ValueError(f"--region name {name!r} is given twice.")
        complement = spans.startswith("!")
        template = spans.lstrip("!").strip()
        outside = re.sub(r"\{[^}]*\}", "", template)
        if re.search(r"\{[^}]*\.[^}]*\}", template):
            raise ValueError(
                f"--region {name}: a '{{table.column}}' island is NOT supported; only bare "
                f"column names resolve (own table first, then the lineage)."
            )
        if "/" in outside or "[" in outside or any(ch in raw for ch in "\t\n\r;"):
            raise ValueError(
                f"--region {name}: SPANS describes ONE chain: no '/', brackets, ';' or whitespace "
                f"controls. Give the chain with --region-chain."
            )
        if not template:
            raise ValueError(f"--region {name}: no span after '!'.")
        out.append((name, complement, template))
    return out


def _resolve_region(lookup, design: str, complement: bool, template: str) -> str:
    """The region's spans for one design as '[!]a:b,c:d' (integers only); ValueError on any problem."""
    resolved = resolve_template(template, lookup, design)
    spans: list[str] = []
    for token in resolved.split(","):
        token = token.strip()
        if not token:
            continue
        start_text, sep, end_text = token.partition(":")
        try:
            start = int(start_text)
            end = int(end_text) if sep else start
        except ValueError:
            raise ValueError(f"span {token!r} is not an integer 'a:b' or 'a'") from None
        if start < 1 or end < start:
            raise ValueError(f"span {token!r} must satisfy 1 <= start <= end")
        spans.append(f"{start}:{end}")
    if not spans:
        raise ValueError("no span")
    if not complement:
        previous_end = 0
        for span in sorted(spans, key=lambda t: int(t.split(":")[0])):
            start, end = (int(x) for x in span.split(":"))
            if start <= previous_end:
                raise ValueError(f"spans overlap at {span} (previous ends at {previous_end})")
            previous_end = end
    return ("!" if complement else "") + ",".join(spans)


def add_run_af3info_args(parser: ArgumentParser) -> None:
    parser.add_argument(
        "--binder-chains",
        type=str,
        default=None,
        help="Binder block (needs --target-chains): the binder chain, EXACTLY ONE (chain_ptm "
        "and chain_pair_iptm are per chain). AF3 letters chains positionally in the sequence "
        "it was given; check binder_n_res against the designed length.",
    )
    parser.add_argument(
        "--target-chains",
        type=str,
        default=None,
        help="Binder block (needs --binder-chains): the target chain(s), chain mini-language "
        "('A,B,C', 'A:C'), disjoint from the binder. The ORDER is the order of the per-chain "
        "columns (iptm_a, iptm_b, ...), named after the chain letter in lower case.",
    )
    parser.add_argument(
        "--ipsae-pae-cutoff",
        type=float,
        default=None,
        help="Binder block only (default 15.0, as boltzconf): PAE cutoff in A for ipsae_*, a "
        "pair counts when pae < cutoff, strictly. Echoed into ipsae_pae_cutoff; ipSAEs at "
        "different cutoffs must never be compared or pooled.",
    )
    parser.add_argument(
        "--sequence-column",
        type=str,
        default=None,
        help="Binder block only, optional: the '/'-chainbreak sequence column alphafold3 ran "
        "on (normally mkcomplex_sequence). The CIF chain named by --binder-chains is compared "
        "with the SAME letter's segment and binder_seq_match written 1/0; unset = NA "
        "(unchecked). Resolved like the structure column.",
    )
    parser.add_argument(
        "--designed-prefix",
        type=str,
        default=None,
        help="Designed block (needs --designed-chain): the leaf prefix of the rfd4proteina "
        "leaf whose columns carry the designed positions, e.g. rfd4proteina_loops_c1. Read "
        "per design: <prefix>_n_generated_segments (or _n_designed_segments), <prefix>_seg<k>_start/_end, "
        "<prefix>_designed_length.",
    )
    parser.add_argument(
        "--designed-chain",
        type=str,
        default=None,
        help="Designed block (needs --designed-prefix): the ONE chain whose designed region "
        "is scored, as the file letters it (AF3 letters chains positionally; in a "
        "homo-oligomer name chain A, the copies are tied by symmetry).",
    )
    parser.add_argument(
        "--region",
        action="append",
        default=None,
        metavar="NAME=SPANS",
        help="Free region (repeatable, needs --region-chain): NAME is [a-z][a-z0-9]* (no "
        "underscore); SPANS is a comma list of 'a:b' (inclusive) or 'a', 1-based along "
        "--region-chain in file order, each number may be an {expr} island (integers, + - * //, "
        "bare column names, own table first then lineage; {table.column} is not supported). A "
        "leading '!' means every residue of the chain EXCEPT the spans: paste the very same "
        "string given to proteinmpnn --fixed-positions to get the designed residues. Writes "
        "<NAME>_plddt, <NAME>_plddt_min, <NAME>_n_res.",
    )
    parser.add_argument(
        "--region-chain",
        type=str,
        default=None,
        help="Needs --region: the ONE chain letter, as the file letters it, that every "
        "--region indexes.",
    )
    parser.add_argument(
        "--low-plddt",
        type=float,
        default=None,
        metavar="CUTOFF",
        help="Optional, no default: also write the NUMBER of residues whose pLDDT is STRICTLY below "
        "CUTOFF (0-100 scale, in (0, 100]); a residue exactly at CUTOFF is not counted. Same per-residue "
        "pLDDT as plddt_mean (mean over the residue's atoms, not the CA). ONE column: n_low_plddt, over "
        "the protein residues of all chains. The table does not record CUTOFF: a changed value needs a "
        "fresh -l.",
    )
    parser.add_argument(
        "--low-plddt-trim",
        type=int,
        default=None,
        metavar="N",
        help="Needs --low-plddt; integer >= 0 (absent = 0): ignore the first N and the last N protein "
        "residues of EVERY chain in n_low_plddt only (2N per chain); a chain with <= 2N protein "
        "residues makes the row an error. The table does not record N: a changed value needs a fresh -l.",
    )
    parser.add_argument(
        "--allow-lineage",
        action="store_true",
        help="Allow the structure (and --sequence-column) to be read from an ANCESTOR table "
        "when this table lacks the column. OFF by default: a child table would otherwise be "
        "scored on its parent's prediction. Read input_source afterwards.",
    )
    parser.add_argument(
        "--designs-per-task",
        type=int,
        default=20,
        help="Designs scored per task (default 20): the work per design is small.",
    )


def _validate_binder(args: Af3infoArgs) -> tuple[list[str], list[str]]:
    binder = expand_chain_spec(args.binder_chains)
    targets = expand_chain_spec(args.target_chains)
    if len(binder) != 1:
        raise ValueError(
            f"--binder-chains must name exactly one chain, got {len(binder)} "
            f"({args.binder_chains!r}): chain_ptm and chain_pair_iptm are per chain, so "
            f"two binder chains could only be averaged into a number that reads like one "
            f"chain's confidence."
        )
    if not targets:
        raise ValueError("--target-chains must name at least one chain (e.g. 'A,B,C').")
    if len(set(targets)) != len(targets):
        raise ValueError(f"--target-chains lists a chain twice: {targets}.")
    if overlap := sorted(set(binder) & set(targets)):
        raise ValueError(f"chain(s) {','.join(overlap)} are named as both binder and target.")
    keys = [c.lower() for c in targets]
    if len(set(keys)) != len(keys):
        raise ValueError(
            f"--target-chains {targets} collide once lower-cased into column names "
            f"({keys}); rename the chains before scoring them."
        )
    # Column names need one-character chain keys, else a key could shadow a fixed name.
    if bad := sorted(k for k in keys if len(k) != 1 or not k.isalnum()):
        raise ValueError(
            f"--target-chains produced multi-character or non-alphanumeric column key(s) "
            f"{bad}: per-chain column names (ipsae_max_<x>, ...) assume a single-character "
            f"chain key."
        )
    return binder, targets


def build_af3info_manifest(ctx: ManifestCtx[Af3infoArgs]) -> list[tuple[str, ...]]:
    ctx.args.gpus_per_task = 0  # CPU-only tool: callers never need -g 0
    args = ctx.args

    binder_on = (args.binder_chains is not None) + (args.target_chains is not None)
    if binder_on == 1:
        raise ValueError("--binder-chains and --target-chains go together: give both or neither.")
    binder_on = binder_on == 2
    if not binder_on and (args.ipsae_pae_cutoff is not None or args.sequence_column is not None):
        raise ValueError(
            "--ipsae-pae-cutoff and --sequence-column belong to the binder block: give "
            "--binder-chains and --target-chains, or drop them."
        )
    designed_on = (args.designed_prefix is not None) + (args.designed_chain is not None)
    if designed_on == 1:
        raise ValueError("--designed-prefix and --designed-chain go together: give both or neither.")
    designed_on = designed_on == 2

    binder: list[str] = []
    targets: list[str] = []
    cutoff = ""
    if binder_on:
        binder, targets = _validate_binder(args)
        pae_cutoff = DEFAULT_IPSAE_PAE_CUTOFF if args.ipsae_pae_cutoff is None else args.ipsae_pae_cutoff
        if pae_cutoff <= 0:
            raise ValueError("--ipsae-pae-cutoff must be > 0.")
        cutoff = f"{pae_cutoff}"
    designed_chain = ""
    designed_prefix = ""
    if designed_on:
        chains = expand_chain_spec(args.designed_chain)
        if len(chains) != 1:
            raise ValueError(
                f"--designed-chain must name exactly one chain, got {len(chains)} "
                f"({args.designed_chain!r}): the segment positions count along one chain."
            )
        designed_chain = chains[0]
        designed_prefix = str(args.designed_prefix).strip()
        if not designed_prefix:
            raise ValueError("--designed-prefix is empty.")
    if (args.region is None) != (args.region_chain is None):
        raise ValueError("--region and --region-chain go together: give both or neither.")
    regions: list[tuple[str, bool, str]] = []
    region_chain = ""
    if args.region is not None:
        regions = _parse_region_args(args.region)
        rchains = expand_chain_spec(args.region_chain)
        if len(rchains) != 1:
            raise ValueError(
                f"--region-chain must name exactly one chain, got {len(rchains)} "
                f"({args.region_chain!r}): region positions count along one chain."
            )
        region_chain = rchains[0]
    if args.designs_per_task < 1:
        raise ValueError("--designs-per-task must be >= 1.")
    low_plddt = ""
    if args.low_plddt is not None:
        if not 0.0 < args.low_plddt <= 100.0:  # also refuses nan and inf
            raise ValueError(
                f"--low-plddt must be in (0, 100] on AF3's 0-100 pLDDT scale, got {args.low_plddt}; "
                f"a residue is counted when its pLDDT is strictly below the cutoff."
            )
        low_plddt = repr(float(args.low_plddt))
    if args.low_plddt_trim is not None and args.low_plddt is None:
        raise ValueError("--low-plddt-trim needs --low-plddt: it only changes which residues n_low_plddt counts.")
    if args.low_plddt_trim is not None and args.low_plddt_trim < 0:
        raise ValueError(f"--low-plddt-trim must be an integer >= 0, got {args.low_plddt_trim}.")
    low_trim = "" if args.low_plddt_trim is None else str(int(args.low_plddt_trim))

    leaf = ctx.leaf
    label = leaf[len(TOOL_NAME) + 1 :] if leaf.startswith(f"{TOOL_NAME}_") else ""
    bad_segments = [s for s in label.split("_") if s.lower().startswith(RESERVED_LABEL_STEMS)]
    if bad_segments:
        raise ValueError(
            f"-l/--dir-label {label!r} has the segment(s) {bad_segments} that equal or "
            f"start with a reserved column stem ({'/'.join(RESERVED_LABEL_STEMS)}): a "
            f"sibling af3info leaf would read this leaf's {leaf}_* columns as its own and "
            f"blank or overwrite them. Pick a label without those segments."
        )

    # Region columns are <name>_n_res / _plddt / _plddt_min: a leaf labelled <name> writes the same
    # <name>_plddt_min (its core column), so the two leaves would overwrite each other.
    table_columns = {str(c) for c in ctx.source_df.columns}
    if label and f"{TOOL_NAME}_{label}_n_res" in table_columns:
        raise ValueError(
            f"-l/--dir-label {label!r} is the name of a --region of leaf {TOOL_NAME} already in "
            f"table '{args.table}' ({TOOL_NAME}_{label}_n_res): both would write {leaf}_plddt_min. "
            f"Pick another label."
        )
    for region_name, _, _ in regions:
        if f"{leaf}_{region_name}_status" in table_columns:
            raise ValueError(
                f"--region name {region_name!r} is the label of a sibling leaf already in table "
                f"'{args.table}' ({leaf}_{region_name}_status): both would write "
                f"{leaf}_{region_name}_plddt_min. Pick another name."
            )

    column = args.input_column
    available = ", ".join(str(c) for c in ctx.source_df.columns if str(c).endswith("_path"))
    if column == NO_DEFAULT_COLUMN:
        raise ValueError(
            f"af3info has no default input column: pass -i/--input-column with the column "
            f"holding AF3's PREDICTED STRUCTURE (alphafold3_path or alphafold3_<label>_path; "
            f"the confidence JSONs are found beside it). Structure columns in table "
            f"'{args.table}': {available or '(none)'}."
        )
    if column not in ctx.source_df.columns and not args.allow_lineage:
        raise ValueError(
            f"table '{args.table}' has no column {column!r}. af3info does NOT walk the "
            f"lineage by default: an AF3 prediction belongs to one sequence, so reading an "
            f"ancestor's would score the PARENT's structure under each child's name. "
            f"Structure columns here: {available or '(none)'}. Pass --allow-lineage if the "
            f"rows of this table really are the molecules that were predicted."
        )
    seq_column = args.sequence_column
    if seq_column is not None and seq_column not in ctx.source_df.columns and not args.allow_lineage:
        raise ValueError(
            f"table '{args.table}' has no --sequence-column {seq_column!r}, and af3info does "
            f"not walk the lineage by default: a parent's sequence is not this design's. "
            f"Pass --allow-lineage only if the rows of this table are the molecules that "
            f"were predicted."
        )

    # Not ctx.ready: it drops blank-input rows, which must become error rows.
    ready = ctx.source_df
    status_col = status_column(ctx.leaf)
    if not args.force and status_col in ready.columns:
        ready = ready[ready[status_col] != "OK"]

    # name, structure, source, designed_length, designed_segments, designed_error,
    # region_error, regions, sequence
    members: list[tuple[str, ...]] = []
    n_unresolved = 0
    n_designed_bad = 0
    first_designed_error = ""
    n_region_bad = 0
    first_region_error = ""
    # Never ctx.lookup for --region: a blank own cell must not borrow an ancestor row's number.
    region_lookup = _ColumnAwareLookup(ctx.source_df, args.run_dir) if regions else None
    for name in ready.index:
        name = cast(str, name)
        raw, source = _resolve(ctx, name, column, args.allow_lineage)
        sequence = ""
        if seq_column is not None:
            seq_raw, _ = _resolve(ctx, name, seq_column, args.allow_lineage)
            sequence = (seq_raw or "").replace(" ", "").upper()
        d_length = d_segments = d_error = ""
        if designed_on:
            try:
                length, segments = _designed_region(ctx, name, designed_prefix)
                d_length, d_segments = str(length), segments
            except ValueError as e:
                d_error = str(e)
                n_designed_bad += 1
                first_designed_error = first_designed_error or f"{name}: {e}"
        r_error = r_field = ""
        if regions:
            try:
                r_field = ";".join(
                    f"{rname}={_resolve_region(region_lookup, name, complement, template)}"
                    for rname, complement, template in regions
                )
            except Exception as e:  # noqa: BLE001 - a per-design failure is an error row
                r_error = " ".join(str(e).split()) or "unresolved"
                n_region_bad += 1
                first_region_error = first_region_error or f"{name}: {r_error}"
        path_field = ""
        if raw is None:
            n_unresolved += 1
            print(
                f"{name}: could not resolve {column} (blank own cell, or absent from this "
                f"table and every ancestor) -- submitting anyway so the task records an error"
            )
        else:
            # As-is: the file must stay beside AF3's sibling JSONs.
            path_field = str(volume_path(Path(raw)))
        members.append(
            (name, path_field, source, d_length, d_segments, d_error, r_error, r_field, sequence)
        )

    if n_unresolved:
        print(
            f"af3info: {n_unresolved}/{len(members)} design(s) could not resolve {column}. "
            f"Their tasks write 'error: could not resolve ...', but a row whose OWN {column} "
            f"cell is blank is skipped by collect (clean_ready) and KEEPS whatever af3info "
            f"status it already had, including a stale OK -- gate filters on "
            f"alphafold3_status == 'OK'."
        )
    if members and n_unresolved == len(members):
        raise ValueError(
            f"af3info resolved no structure at all for any of the {len(members)} ready "
            f"designs via column {column!r} (searched table '{args.table}' and its "
            f"ancestors). Check -i/--input-column."
        )
    if designed_on:
        print(
            f"af3info: designed region of {len(members) - n_designed_bad}/{len(members)} "
            f"design(s) resolved from {designed_prefix}_*; {n_designed_bad} become error rows."
        )
        if members and n_designed_bad == len(members):
            raise ValueError(
                f"af3info resolved the designed region of none of the {len(members)} ready "
                f"designs from --designed-prefix {designed_prefix!r} (first: "
                f"{first_designed_error}). Check the prefix: it is the rfd4proteina leaf "
                f"prefix, e.g. rfd4proteina or rfd4proteina_<label>."
            )

    if regions:
        print(
            f"af3info: regions {','.join(r for r, _, _ in regions)} resolved for "
            f"{len(members) - n_region_bad}/{len(members)} design(s); {n_region_bad} become error rows."
        )
        if members and n_region_bad == len(members):
            raise ValueError(
                f"--region resolved for NONE of the {len(members)} ready designs (first: "
                f"{first_region_error}). Likely a typo, a column absent from the table and its "
                f"ancestors, a negative or reversed span, or a '{{table.column}}' island (NOT "
                f"supported: only bare column names resolve). Not {len(members)} bad designs: "
                f"nothing submitted."
            )

    tasks_dir = ctx.submission_dir / "af3info_tasks"
    tasks_dir.mkdir(parents=True, exist_ok=True)
    per_task = args.designs_per_task
    manifest_rows: list[tuple[str, ...]] = []
    for t, i in enumerate(range(0, len(members), per_task)):
        task_file = tasks_dir / f"task_{t}.tsv"
        with open(task_file, "w") as f:
            for member in members[i : i + per_task]:
                # The sequence rides LAST: it is the only optional free-text field.
                f.write("\t".join(member) + "\n")
        manifest_rows.append(
            (
                str(volume_path(task_file)),
                ",".join(binder),
                ",".join(targets),
                cutoff,
                column,
                seq_column or "",
                designed_chain,
                designed_prefix,
                region_chain,
                ",".join(r for r, _, _ in regions),
                low_plddt,
                low_trim,
            )
        )
    return manifest_rows
