"""
Assemble a multi-chain complex sequence around each design's own chain.

Writes a '/'-separated sequence: the --prepend chains, --copies copies of the design's
own chain, then the --append chains. --input-column must hold a single chain of the 20
standard uppercase letters. Identical chains collapse into one predictor entity, so
--copies N or --prepend T,T asks for an N-chain homo-oligomer. The design chains are
chains design_chain_index .. design_chain_index + design_copies - 1 of the output.

Usage:
    sapia run mkcomplex outputs/RUN --table table1 \
        --prepend MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQ

    sapia run mkcomplex outputs/RUN --table table1 --prepend T,T,T --copies 3 -C 400

Each design is one task (one container on Modal), so pass a larger -C (e.g. 400) for a wide table.
"""

import re
from argparse import ArgumentParser
from typing import cast

from prosapia.core import CommonArgs, ManifestCtx

# Same alphabet as the awk regex in mkcomplex.sh; keep the two in step.
AA = re.compile(r"[ACDEFGHIKLMNPQRSTVWY]+")
# Predictors map chains onto letters A-Z and silently drop any chain past the 26th.
MAX_CHAINS = 26


class MkcomplexArgs(CommonArgs):
    prepend: str
    append: str
    copies: int


def add_run_mkcomplex_args(parser: ArgumentParser) -> None:
    parser.add_argument(
        "--prepend",
        default="",
        help="Comma-separated chain sequences placed before the design, in order "
        "(20 standard uppercase one-letter codes).",
    )
    parser.add_argument(
        "--append",
        default="",
        help="Comma-separated chain sequences placed after the design, in order.",
    )
    parser.add_argument(
        "--copies",
        type=int,
        default=1,
        help="Consecutive copies of the design's own chain (default 1).",
    )


def _chains(flag: str, value: str) -> list[str]:
    chains = [c.strip() for c in value.split(",")] if value else []
    for chain in chains:
        if not AA.fullmatch(chain):
            raise ValueError(
                f"{flag}: {chain[:40]!r} is not a chain of the 20 standard "
                f"one-letter codes (empty element or other character)."
            )
    return chains


def build_mkcomplex_manifest(ctx: ManifestCtx[MkcomplexArgs]) -> list[tuple[str, ...]]:
    ctx.args.gpus_per_task = 0  # CPU-only tool
    args = ctx.args

    prepend, append = _chains("--prepend", args.prepend), _chains("--append", args.append)
    if args.copies < 1:
        raise ValueError(f"--copies must be >= 1, got {args.copies}.")
    if not (prepend or append or args.copies > 1):
        raise ValueError(
            "nothing to assemble: pass --prepend and/or --append, or --copies N > 1 "
            "(otherwise the output would only copy the input column)."
        )
    n_chains = len(prepend) + args.copies + len(append)
    if n_chains > MAX_CHAINS:
        raise ValueError(f"{n_chains} chains requested; at most {MAX_CHAINS} are allowed.")

    column = args.input_column
    if column not in ctx.source_df.columns:
        like = [c for c in ctx.source_df.columns if "seq" in str(c).lower()]
        raise ValueError(
            f"input column {column!r} is not in the table; pass -i with one of its "
            f"sequence columns: {', '.join(like) or '(none found)'}."
        )

    ready = ctx.ready
    cells = {name: str(ready.at[name, column]).strip() for name in ready.index}
    for name, cell in cells.items():
        if re.search(r"[\t\n\r]", cell):
            raise ValueError(f"design {name!r}: sequence cell contains an interior tab, newline or carriage return.")
    return [
        (
            cast(str, name),
            cells[name],
            ",".join(prepend),
            ",".join(append),
            str(args.copies),
        )
        for name in ready.index
    ]
