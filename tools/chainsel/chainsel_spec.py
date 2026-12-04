"""Parsing and validation of chainsel's selection flags (stdlib only).

Used by the manifest builder at submit time and again by the worker on each task, so
both always agree on the grammar and on every refusal.

  --chains 'A,B'            keep chains, written in the order given
  --chains 'A:X,B:Y'        keep and rename (a bare id means id:id)
  --chains 'A+C:A,B+D:B'    merge source chains into one output chain
  --split  'A:1-60>D+61-212>A'   cut a chain by 1-based position
"""

import re
from dataclasses import dataclass

_OUT_ID = re.compile(r"[A-Za-z0-9_-]+")


def _check_out_id(flag: str, out_id: str) -> None:
    if not _OUT_ID.fullmatch(out_id):
        hint = " Merging is written 'A+C:A', with '+' left of the colon." if "+" in out_id else ""
        raise ValueError(
            f"{flag} output chain ID {out_id!r} must contain only letters, digits, "
            f"'_' and '-'.{hint}"
        )


# One output chain: source chain ids in write order, and the id it is written under.
Group = tuple[list[str], str]
# One split source chain: its id and its segments (first, last, out_id).
Segment = tuple[int, int, str]
Split = tuple[str, list[Segment]]
# Source chain -> (first number, last number or 0 when no end was given).
Starts = dict[str, tuple[int, int]]


def split_list(value: str) -> list[str]:
    """Comma-joined list -> stripped, non-empty tokens."""
    return [tok.strip() for tok in value.split(",") if tok.strip()]


def parse_chains(value: str) -> list[Group]:
    """'A+C:A,B' -> [(['A', 'C'], 'A'), (['B'], 'B')]."""
    groups: list[Group] = []
    for entry in split_list(value):
        if entry.count(":") > 1:
            raise ValueError(
                f"--chains entry {entry!r} is malformed: write '<chain>', "
                f"'<chain>:<out_id>' or '<chain>+<chain>:<out_id>'."
            )
        left, colon, out_id = entry.partition(":")
        sources = [tok.strip() for tok in left.split("+") if tok.strip()]
        out_id = out_id.strip()
        if not sources:
            raise ValueError(f"--chains entry {entry!r} names no source chain.")
        if colon and not out_id:
            raise ValueError(f"--chains entry {entry!r} names no output ID after ':'.")
        if not colon:
            if len(sources) > 1:
                raise ValueError(
                    f"--chains entry {entry!r} merges chains but gives no output ID: "
                    f"write '{entry}:<out_id>', e.g. 'A+C:A'."
                )
            out_id = sources[0]
        _check_out_id("--chains", out_id)
        if len(set(sources)) != len(sources):
            raise ValueError(f"--chains entry {entry!r} names a source chain twice.")
        groups.append((sources, out_id))
    if not groups:
        raise ValueError("--chains is empty: give e.g. 'E', 'A:X' or 'A+C:A'.")
    kept = [chain for sources, _ in groups for chain in sources]
    if len(set(kept)) != len(kept):
        raise ValueError(
            f"--chains writes a source chain more than once: {kept}. Each source "
            f"chain belongs to exactly one output chain."
        )
    out_ids = [out_id for _, out_id in groups]
    if len(set(out_ids)) != len(out_ids):
        raise ValueError(
            f"--chains gives two entries the same output ID: {out_ids}. Chains are "
            f"never merged implicitly; write them as one entry (e.g. 'A+C:A')."
        )
    return groups


def parse_split(value: str) -> list[Split]:
    """'A:1-60>D+61-212>A,B:1-60>E' -> [('A', [(1, 60, 'D'), (61, 212, 'A')]), ...].

    Checks everything that does not need the structure: the grammar, a source chain
    named twice, a repeated output ID and the tiling (from position 1, in order, no
    gap, no overlap). That the last segment ends at the chain's real residue count is
    checked per structure by the worker.
    """
    entries = split_list(value)
    if not entries:
        raise ValueError("--split is empty: give e.g. 'A:1-60>D+61-212>A'.")
    splits: list[Split] = []
    seen: set[str] = set()
    out_ids: list[str] = []
    for entry in entries:
        if entry.count(":") != 1:
            raise ValueError(
                f"--split entry {entry!r} is malformed: write "
                f"'<chain>:<first>-<last>><out_id>[+<first>-<last>><out_id>...]'."
            )
        chain, segs_str = (tok.strip() for tok in entry.split(":"))
        if not chain:
            raise ValueError(f"--split entry {entry!r} names no source chain.")
        if chain in seen:
            raise ValueError(
                f"--split names source chain {chain} twice: give all of its "
                f"segments in one entry, joined with '+'."
            )
        seen.add(chain)
        segments: list[Segment] = []
        for tok in segs_str.split("+"):
            tok = tok.strip()
            if tok.count(">") != 1:
                raise ValueError(
                    f"--split segment {tok!r} of {entry!r} is malformed: write "
                    f"'<first>-<last>><out_id>', e.g. '1-60>D'."
                )
            rng, out_id = (part.strip() for part in tok.split(">"))
            if not out_id:
                raise ValueError(
                    f"--split segment {tok!r} of {entry!r} names no output chain ID "
                    f"after '>'."
                )
            _check_out_id("--split", out_id)
            first_str, sep, last_str = rng.partition("-")
            if not sep:
                raise ValueError(
                    f"--split segment {tok!r} of {entry!r} needs a position range "
                    f"'<first>-<last>' before '>'."
                )
            try:
                first, last = int(first_str), int(last_str)
            except ValueError:
                raise ValueError(
                    f"--split segment {tok!r} of {entry!r} has a non-integer position "
                    f"(positions are 1-based integers; wrap a table column in braces, "
                    f"e.g. '1-{{binder_len}}>D')."
                ) from None
            if first < 1:
                raise ValueError(
                    f"--split segment {tok!r} of {entry!r}: positions are 1-based."
                )
            if last < first:
                raise ValueError(
                    f"--split segment {tok!r} of {entry!r} ends ({last}) before it "
                    f"starts ({first})."
                )
            segments.append((first, last, out_id))
            out_ids.append(out_id)
        expected = 1
        for first, last, out_id in segments:
            if first < expected:
                raise ValueError(
                    f"--split chain {chain}: segment {first}-{last}>{out_id} overlaps "
                    f"the previous one (next free position is {expected}). Segments "
                    f"must tile the chain in order, each residue once."
                )
            if first > expected:
                what = "the chain start" if expected == 1 else "the previous segment"
                raise ValueError(
                    f"--split chain {chain}: gap -- segment {first}-{last}>{out_id} "
                    f"starts at {first} but {what} leaves position {expected} "
                    f"uncovered. Segments must tile the chain from position 1, in "
                    f"order; there is no syntax to drop residues."
                )
            expected = last + 1
        splits.append((chain, segments))
    dups = sorted({o for o in out_ids if out_ids.count(o) > 1})
    if dups:
        raise ValueError(
            f"--split writes output chain ID(s) {dups} more than once. Each segment "
            f"is its own output chain and needs its own ID."
        )
    return splits


def parse_renumber_from(value: str, kept: list[str]) -> Starts:
    """'A:19-59,C:107' -> {'A': (19, 59), 'C': (107, 0)}.

    Every kept source chain must be listed exactly once: a partly renumbered file
    would mix two numbering schemes with nothing to mark it.
    """
    starts: Starts = {}
    for entry in split_list(value):
        if entry.count(":") != 1:
            raise ValueError(
                f"--renumber-from entry {entry!r} is malformed: write "
                f"'<chain>:<first>' or '<chain>:<first>-<last>', e.g. 'A:19-59'."
            )
        chain, rng = (tok.strip() for tok in entry.split(":"))
        if not chain:
            raise ValueError(f"--renumber-from entry {entry!r} names no chain.")
        if chain in starts:
            raise ValueError(f"--renumber-from names chain {chain} twice.")
        first_str, _, last_str = rng.partition("-")
        try:
            first = int(first_str)
            last = int(last_str) if last_str else 0
        except ValueError:
            raise ValueError(
                f"--renumber-from entry {entry!r} has a non-integer residue number."
            ) from None
        if last_str and last < first:
            raise ValueError(
                f"--renumber-from entry {entry!r} ends ({last}) before it starts "
                f"({first})."
            )
        starts[chain] = (first, last)
    unknown = sorted(set(starts) - set(kept))
    if unknown:
        raise ValueError(
            f"--renumber-from names chain(s) {unknown} that this run does not keep. "
            f"Kept source chains: {kept}."
        )
    unlisted = [chain for chain in kept if chain not in starts]
    if unlisted:
        raise ValueError(
            f"--renumber-from must give a start for EVERY kept source chain; "
            f"{unlisted} are missing."
        )
    return starts


def check_flags(chains: str, split: str, renumber: bool, renumber_from: str) -> None:
    """The flag combinations that need no parsing."""
    if split.strip():
        clashing = [
            flag
            for flag, value in (("--chains", chains), ("--renumber-from", renumber_from))
            if value.strip()
        ]
        if clashing:
            raise ValueError(
                f"--split cannot be combined with {' or '.join(clashing)}: it names "
                f"the chains to cut and what each piece is called, and always "
                f"renumbers each output chain 1..N."
            )
    elif not chains.strip():
        raise ValueError(
            "chainsel needs a chain selection: pass --chains (e.g. 'E', 'A:X' or "
            "'A+C:A') or --split (e.g. 'A:1-60>D+61-212>A')."
        )
    if renumber and renumber_from.strip():
        raise ValueError(
            "--renumber and --renumber-from cannot be combined: --renumber numbers "
            "each OUTPUT chain 1..N, --renumber-from numbers each SOURCE chain from "
            "the number you give it. Pick one."
        )


@dataclass
class Request:
    """A validated selection. ``splits`` is non-empty in split mode, else ``groups``."""

    groups: list[Group]
    splits: list[Split]
    starts: Starts

    @property
    def out_ids(self) -> list[str]:
        if self.splits:
            return [out for _, segs in self.splits for _, _, out in segs]
        return [out for _, out in self.groups]

    @property
    def chains_spec(self) -> str:
        return ",".join(f"{'+'.join(src)}:{out}" for src, out in self.groups)

    @property
    def split_spec(self) -> str:
        return ",".join(
            f"{chain}:" + "+".join(f"{a}-{b}>{o}" for a, b, o in segs)
            for chain, segs in self.splits
        )

    @property
    def renumber_from_spec(self) -> str:
        return ",".join(
            f"{chain}:{first}" if not last else f"{chain}:{first}-{last}"
            for chain, (first, last) in self.starts.items()
        )


def parse_request(
    chains: str,
    split: str,
    renumber: bool,
    renumber_from: str,
    out_format: str,
) -> Request:
    """Validate every flag that can be checked without the structure."""
    check_flags(chains, split, renumber, renumber_from)
    if split.strip():
        req = Request([], parse_split(split), {})
    else:
        groups = parse_chains(chains)
        kept = [chain for sources, _ in groups for chain in sources]
        starts = parse_renumber_from(renumber_from, kept) if renumber_from.strip() else {}
        req = Request(groups, [], starts)
    if out_format == "pdb":
        too_long = [out for out in req.out_ids if len(out) != 1]
        if too_long:
            raise ValueError(
                f"--out-format pdb needs one-character chain IDs, but the output IDs "
                f"{too_long} are longer. Shorten them or use --out-format cif."
            )
    return req
