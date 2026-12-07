"""
Collect seqjoin results into the table.

Reads <name>.tsv for each design and writes <leaf>_status plus:

    sequence            the assembled '/'-separated complex sequence
    chain_lens          per-chain lengths, comma-joined, in chain order
    design_chain_index  0-based index of the first copy of the design's chain
    design_copies       number of consecutive design copies (--copies)

The design chains are chains design_chain_index .. design_chain_index + design_copies - 1.

Usage:
    sapia collect seqjoin outputs/RUN --table table1
"""

import re
from collections.abc import Iterable

from prosapia.core import CollectCtx, CollectEach, Collected, DesignCtx

COLUMNS = ("sequence", "chain_lens", "design_chain_index", "design_copies")


def _error(status: str) -> Collected:
    return Collected(status=status, data=dict.fromkeys(COLUMNS))


def _consistent(seq, lens, idx, copies) -> bool:
    """The four OK-row columns are well formed and agree with each other."""
    patterns = ((seq, r"[A-Z]+(/[A-Z]+)*"), (lens, r"[0-9]+(,[0-9]+)*"), (idx, "[0-9]+"), (copies, "[0-9]+"))
    if not all(v and re.fullmatch(p, v) for v, p in patterns):
        return False
    chains = seq.split("/")
    return (
        [len(c) for c in chains] == [int(n) for n in lens.split(",")]
        and int(copies) >= 1
        and int(idx) + int(copies) <= len(chains)
    )


def collect_seqjoin(ctx: CollectCtx) -> CollectEach:
    # The TSV is parsed by hand, not with pandas.read_csv as make_symmdef does: a ragged row,
    # a stray quote or bad bytes must become an error row for that design, never abort the
    # collect for every design.
    def one(d: DesignCtx) -> Iterable[Collected]:
        tsv = ctx.out_dir / f"{d.name}.tsv"
        if not tsv.is_file():
            return
        text = tsv.read_text(encoding="utf-8", errors="replace")
        lines = [ln for ln in text.split("\n") if ln]  # not splitlines(): it also splits on U+2028 etc.
        if len(lines) < 2:
            yield _error("error: empty tsv")
            return
        head, vals = [h.strip() for h in lines[0].split("\t")], lines[1].split("\t")
        if len(head) != len(vals):
            yield _error("error: malformed tsv")
            return
        row = {h: v.strip() for h, v in zip(head, vals)}
        status = row.get("status") or "error: tsv has no status"
        data = {c: row.get(c) or None for c in COLUMNS}
        # A task killed mid-write can leave a cut last field, so a complete file ends in a newline.
        if status == "OK" and text.endswith("\n") and _consistent(*data.values()):
            data["design_chain_index"], data["design_copies"] = int(data["design_chain_index"]), int(data["design_copies"])  # type: ignore[arg-type]
            yield Collected(status=status, data=data)
        else:
            yield _error("error: inconsistent tsv" if status == "OK" else status)

    return one
