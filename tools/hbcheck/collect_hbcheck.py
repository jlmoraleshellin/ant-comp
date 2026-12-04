#!/usr/bin/env python3
"""
Collect hbcheck results into the table.

Reads the per-design <name>.tsv files hbcheck_worker.py wrote under
<run_dir>/<table>/hbcheck[_<label>]/ and merges them back as <prefix>_status,
<prefix>_path (the structure that was measured) and one <prefix>_<field> column per
metric.

THE COLUMN NAMES DEPEND ON THE RUN'S --network NAMES. A run with
``--network hh:... --network hr:...`` writes hbcheck_hh_* and hbcheck_hr_*; the group
names are read back from each row's own ``groups`` cell (as hbgraft reads its tags),
so this collector never has to guess which run wrote the file. A crash-fallback row
written by hbcheck.sh carries no ``groups`` cell and collects as a status with no
measurement, which is honest.

EVERY RETURN PATH BLANKS THIS LEAF'S COLUMNS, AND NO SIBLING LEAF'S.
``DataManager.update`` writes only the keys present in ``data``, so a row that fails on
a RERUN would otherwise keep the previous run's numbers beside its new ``missing`` /
``error:`` status -- numbers possibly taken at other cutoffs, whose echoed cutoff
columns would be stale too. The blank set is (this leaf's existing columns in the
table) UNION (this row's own group-derived names), so renaming a group with
``--network`` clears the old group's columns instead of leaving them beside the new
ones.

"THIS LEAF'S COLUMNS" IS NOT "EVERYTHING AFTER THE PREFIX". An unlabelled leaf is
``hbcheck`` and a labelled one ``hbcheck_<label>``, so the unlabelled leaf's prefix is a
STRICT PREFIX of every labelled leaf's columns: a naive prefix test would sweep
``hbcheck_verification_hh_formed`` (and ``hbcheck_verification_status``) into the blank
set, and one collect on the unlabelled leaf would null the verification leaf's science
AND its status -- destroying the evidence that it ever ran, on the very workflow this
tool prescribes (verify under ``-l verification``, then run the campaign unlabelled).
``_stale_columns`` therefore keeps only bare names it can DERIVE: the fixed columns,
plus (every group name this leaf has ever recorded in its own ``groups`` column) x (the
per-group suffixes), minus anything whose bare name belongs to a longer sibling leaf
directory. A group whose name no row of the table ever recorded is the one case not
cleared -- there is nothing left naming it. (``groups`` is itself a fixed column, so
the record and the columns it names are always blanked in the same pass.)

THE RESIDUAL FAILURE DIRECTION IS RETENTION, DELIBERATELY. If this set ever misses a
column, the cost is a stale value left beside a fresh status -- visible, and caught by
the status gate. The alternative error, sweeping too wide, would NULL ANOTHER LEAF'S
STATUS and destroy the evidence that it ever ran. Every ambiguous case here is resolved
towards keeping.

NAMING CONVENTION, ONE RULE THROUGHOUT: lower case, snake case; a per-group column is
``<group>_<quantity>`` and a whole-design column has no group part; counts start with
``n_``; distances are angstroms and angles degrees; an aggregate's statistic is the
LAST word (``sc_relsasa_mean``, ``sc_relsasa_max``). THE IRREGULARITIES, all three:
``sc_relsasa_max`` is the LEAST buried residue of the group (higher = more exposed), so
the "max" is the worst case and not the best; ``sc_relsasa_binder_only`` carries its
ENVIRONMENT where the others carry a statistic, and it too is a MAXIMUM over the
group's residues; and ``min_dist`` is an UNCONDITIONAL minimum, so a value below
``min_hb_dist`` is a clash that counts in no contact count.

WHY ``hb_proxy`` AND NOT ``hbond``: a 3.5 A window plus a 90-degree hemisphere at each
end, on a structure with no hydrogens, is a polar contact consistent with a hydrogen
bond. The column names say what was measured.

  THE TRUST COLUMNS -- read these before any of the others:
    binder_chain          the chain the positions were counted along (echo).
    input_column          the table column the structure came from (echo).
    groups                the group names, comma-joined, in the run's own order
                          (echo). This is what names every other column.
    n_groups              how many groups that is.
    chain_ids_found       every chain ID in the file, in file order. A binder chain
                          that is not in this list is an error row.
    structure_has_hydrogens  True if any H/D atom was present. THE MEASUREMENT IS
                          HEAVY-ATOM ONLY EITHER WAY -- hydrogens are dropped from the
                          contacts and from the SASA -- so this changes no number; it
                          says whether the hydrogen-free proxy was used on a file that
                          could in principle have supported more. An AF3/Boltz model
                          is always False.
    binder_chain_n_res    residues of the binder chain, from atom records in file
                          order, waters/ions/tabulated ligands dropped. THIS is what a
                          position indexes into. Compare it with the binder length you
                          expect: a chain letter that exists but is the wrong molecule
                          is the expensive failure here.
    expect_binder_len     the expected length --expect-binder-len-col supplied. NA
                          when the flag was not used. A disagreement is an error row.
    n_positions_checked   positions read across all groups (the sum of the groups'
                          n_res on an OK row).
    all_positions_in_range  True when every position fell inside the binder chain. An
                          out-of-range position is an error row carrying False.
    all_pos_eq_resnum     the whole-design form of <group>_pos_eq_resnum: True when
                          position == auth resnum for EVERY position of EVERY group,
                          so a filter can gate on the numbering agreeing without
                          knowing the run's group names.
    excluded_resnames     residue names dropped from the burial environment (echo),
                          'none' when nothing was.
    n_atoms_excluded      how many atoms that removed. 0 for a clean protein model;
                          non-zero means the file held a water/ligand and it did NOT
                          count towards burial.
    n_occluder_atoms      heavy atoms that DID occlude: every non-excluded atom of
                          every chain. A number near n_occluder_atoms_binder means the
                          file is not a complex and the "with everything present"
                          burial IS the binder-only burial.
    n_occluder_atoms_binder  of those, the ones in the binder chain -- the environment
                          <group>_sc_relsasa_binder_only was computed in. It is always
                          <= n_occluder_atoms, and the difference is the target.
    min_hb_dist / max_hb_dist / max_angle / max_sc_relsasa
                          the distance window (A), the angle cone (degrees) and the
                          burial gate (fraction) this leaf used. A count or a gate is
                          comparable only with another at the same four, so CHANGING
                          ANY OF THEM NEEDS --force (or a fresh -l): a plain rerun
                          skips the already-OK rows and the leaf would hold two
                          cutoff regimes at once.
    <group>_position_cols the table columns the group's positions came from (echo), in
                          the order every per-group cell is written in.
    <group>_positions     the positions actually used, comma-joined, 1-based along the
                          binder chain IN FILE ORDER.
    <group>_n_res         how many positions the group has.
    <group>_resnames      the residues FOUND there, three-letter, in the same order.
    <group>_seq           the same as one-letter codes ('HH', 'RH'). THE IDENTITY
                          CHECK a reader makes by eye.
    <group>_expect_col    which column supplied the expected residues (echo). NA when
                          --expect-seq was not given for this group.
    <group>_expect_seq    those expected residues, one-letter. NA when not given.
    <group>_seq_match     True when they matched. On an OK row it is True or NA -- a
                          MISMATCH IS AN ERROR ROW, because the predictor folds the
                          sequence it was given and a wrong residue means a wrong
                          position mapping. The error row keeps resnames, seq and
                          expect_seq, so the mismatch is readable.
    <group>_resnums       the author residue numbers (auth_seq_id) of the same
                          residues, comma-joined; 'NA' for one the file gave no
                          integer for.
    <group>_pos_eq_resnum True when position == resnum for EVERY position of the
                          group, i.e. the binder chain is numbered contiguously from 1
                          (as AF3 output is) and the two namespaces coincide. False
                          means anything built from resnum would pin another residue.

  THE SCIENCE, per group. Every one of these is NA on an error row.
    <group>_n_hb_proxy    qualifying intra-group side-chain POLAR CONTACTS consistent
                          with a hydrogen bond: ATOM PAIRS, not residue pairs, counted
                          between the side chains of two DIFFERENT residues of the
                          group. HIGHER IS BETTER; >= 1 is what the _formed gate asks
                          for. A HEAVY-ATOM PROXY -- the files carry no hydrogens, so
                          this is a distance window plus a hemisphere test at each end,
                          with neither atom assigned as the donor (see the skill).
                          NOT a hydrogen-bond count; the name says so.
    <group>_n_contacts_geom  the same count BEFORE the chemistry filter, i.e. every
                          pair passing the window and both cones even when the two
                          atoms could not bond (two Arg nitrogens, two carboxylate
                          oxygens). Always >= n_hb_proxy; the gap is what the chemistry
                          refused.
    <group>_n_res_pairs_hb_proxy  distinct RESIDUE pairs of the group with at least
                          one qualifying contact. For a two-residue network this is 0
                          or 1, and it is the honest "did the pair touch" number when a
                          bifurcated contact inflates n_hb_proxy.
    <group>_n_too_close   atom pairs UNDER min_hb_dist: a clash the predictor
                          produced, counted in neither count above. Expected 0.
    <group>_min_dist      the UNCONDITIONAL closest approach (A) between polar
                          side-chain heavy atoms of two different group residues --
                          it ignores the window, so a clash is visible here while
                          counting nowhere else. LOWER IS CLOSER, and 2.6-3.2 is the
                          range a real hydrogen bond lives in. NA when the group holds
                          no pair of polar side-chain atoms at all (two leucines).
    <group>_min_dist_pair which pair achieved it, as
                          '<pos>:<RESNAME>:<ATOM>-<pos>:<RESNAME>:<ATOM>'. NA with
                          min_dist.
    <group>_hb_proxy      every qualifying contact, ';'-joined, as
                          '<pos>:<RES>:<ATOM>-<pos>:<RES>:<ATOM>=<dist>/<angle at the
                          first atom>/<angle at the second>'. NA when n_hb_proxy is 0
                          -- read the COUNT, not this cell, to decide.
    <group>_sc_sasa_max   the largest side-chain SASA (A^2) over the group's residues,
                          computed with every non-excluded chain present. ABSOLUTE
                          area: HIGHER IS MORE EXPOSED. NA when no residue of the
                          group has a side chain.
    <group>_sc_relsasa_mean / <group>_sc_relsasa_max
                          the same side-chain SASA divided, per residue, by that
                          residue's side-chain SASA with ONLY ITS OWN ATOMS present
                          (same coordinates, same rotamer): the fraction of its own
                          accessible surface that survives in the complex. LOWER IS
                          MORE BURIED. THE SCALE IS NOT 0-1 IN PRACTICE -- a side chain
                          on the surface of a folded chain is already occluded by its
                          neighbours, so a fully exposed one reads about 0.5-0.7 and
                          only an isolated residue could reach 1.0 (measured on a
                          synthetic probe: 0.007 buried, 0.63 exposed). ``_max`` is the
                          LEAST buried residue of the group and is what the gate uses.
                          BOTH AGGREGATE OVER ONLY THE RESIDUES THAT HAVE A SIDE CHAIN
                          -- a glycine is counted in n_res_no_sc, never averaged in as
                          a 0. NA when no residue of the group has a side chain.
    <group>_sc_relsasa_binder_only
                          the SAME ratio with ONLY THE BINDER CHAIN occluding, again
                          the MAXIMUM over the group's residues (the name carries the
                          environment, not the statistic). >= sc_relsasa_max by
                          construction. THIS IS WHAT SEPARATES A CORE NETWORK FROM AN
                          INTERFACE ONE: a network buried in the binder's own fold is
                          low in both columns, while one that drifted to the
                          binder-target interface is low only in sc_relsasa_max and
                          high here. Reported, NEVER gated on -- _buried uses the
                          all-chains value alone.
    <group>_per_res_sasa  per residue, ';'-joined:
                          '<pos>:<RESNAME>=<absolute A^2>/<relative>/<relative with
                          the binder chain alone>'. 'NA/NA/NA' for a residue with no
                          side chain.
    <group>_n_res_no_sc   residues of the group with no side-chain heavy atom (a
                          glycine). Expected 0; any other value makes _buried False
                          (fail-closed: a glycine cannot hold a designed network).
    <group>_buried        CONVENIENCE GATE over the numbers above: every residue's
                          relative side-chain SASA <= max_sc_relsasa AND no residue
                          without a side chain. Not a measurement -- the threshold is
                          the run's --max-sc-relsasa, so two leaves at different
                          thresholds must not be pooled on this column.
    <group>_formed        CONVENIENCE GATE: n_hb_proxy >= 1 AND buried. THE FILTER
                          COLUMN. It does not say the network is the one HBDesigner
                          designed, only that A buried intra-group bond exists at this
                          run's cutoffs.

  THE SCIENCE, whole design:
    n_groups_formed       how many groups' _formed is True. 0..n_groups.
    all_formed            True when every group formed. The one-column form of the
                          campaign question.

NA (empty) rather than 0 marks a value that was not measured: every 'error: ...' row
and every 'missing' row has all SCIENCE columns NA and keeps only the echo of the
question plus the trust facts established before the failure. A real measured value is
never replaced by NA -- and 0 is a measurement ("these two side chains do not touch"),
which is exactly why the two must stay distinguishable.

Statuses: 'OK'; 'error: ...' (unresolvable structure or position, missing/unreadable
file, an absent binder chain, A NON-AMINO-ACID RESIDUE IN THE BINDER CHAIN (refused
rather than dropped, because dropping it would shift every later position), a position
outside the chain, a position repeated within a group, A RESIDUE THAT IS NOT THE
EXPECTED ONE, an incomplete side chain at a network position, a binder length
disagreeing with --expect-binder-len-col, a crashed worker); 'missing' when the design
has no TSV.

Usage:
    sapia collect hbcheck outputs/<run> --table <the table the run annotated>
"""

from collections.abc import Iterable
from typing import Any

import pandas as pd
from prosapia.core import CollectCtx, CollectEach, Collected, DesignCtx

# Whole-design columns. Bare names; the driver leaf-prefixes them (hbcheck_<name> /
# hbcheck_<label>_<name>).
FIXED_STR = [
    "binder_chain",
    "input_column",
    "groups",
    "chain_ids_found",
    "excluded_resnames",
]
FIXED_BOOL = [
    "structure_has_hydrogens",
    "all_positions_in_range",
    "all_pos_eq_resnum",
    "all_formed",
]
FIXED_INT = [
    "n_groups",
    "binder_chain_n_res",
    "expect_binder_len",
    "n_positions_checked",
    "n_atoms_excluded",
    "n_occluder_atoms",
    "n_occluder_atoms_binder",
    "n_groups_formed",
]
FIXED_FLOAT = ["min_hb_dist", "max_hb_dist", "max_angle", "max_sc_relsasa"]

# Per-group suffixes, by type. Kept in sync BY HAND with GROUP_TRUST_SUFFIXES and
# GROUP_SCIENCE_SUFFIXES in hbcheck_worker.py: the two modules do not import each
# other (the worker runs inside the tool image, with no prosapia). The `unknown`
# check in `_fields` is what catches a drift -- a column the worker writes and this
# list does not name would otherwise be silently dropped.
GROUP_STR = [
    "position_cols",
    "positions",
    "resnames",
    "seq",
    "expect_col",
    "expect_seq",
    "resnums",
    "min_dist_pair",
    "hb_proxy",
    "per_res_sasa",
]
GROUP_BOOL = ["seq_match", "pos_eq_resnum", "buried", "formed"]
GROUP_INT = [
    "n_res",
    "n_hb_proxy",
    "n_contacts_geom",
    "n_res_pairs_hb_proxy",
    "n_too_close",
    "n_res_no_sc",
]
GROUP_FLOAT = [
    "min_dist",
    "sc_sasa_max",
    "sc_relsasa_mean",
    "sc_relsasa_max",
    "sc_relsasa_binder_only",
]

# The MEASUREMENT, as opposed to the echo of the question and the trust facts. Named
# explicitly (never by slicing a list) because the whole NA-is-never-0 contract turns
# on this set: every one of these is emptied on a non-OK row.
FIXED_SCIENCE = ["n_groups_formed", "all_formed"]
GROUP_SCIENCE = [
    "n_hb_proxy",
    "n_contacts_geom",
    "n_res_pairs_hb_proxy",
    "n_too_close",
    "min_dist",
    "min_dist_pair",
    "hb_proxy",
    "sc_sasa_max",
    "sc_relsasa_mean",
    "sc_relsasa_max",
    "sc_relsasa_binder_only",
    "per_res_sasa",
    "n_res_no_sc",
    "buried",
    "formed",
]

# What an OK row need NOT carry, and why:
#   expect_binder_len        NA unless --expect-binder-len-col was given
#   <g>_expect_col/_expect_seq/_seq_match   NA unless --expect-seq named that group
#   <g>_min_dist/_min_dist_pair             NA when the group holds no pair of polar
#                                           side-chain heavy atoms at all
#   <g>_hb_proxy                            EMPTY (NA) when n_hb_proxy is 0 -- read
#                                           the count, never the cell
#   <g>_sc_sasa_max, _sc_relsasa_mean/_max, NA when no residue of the group has a
#   <g>_sc_relsasa_binder_only              side chain (every one a glycine)
FIXED_OPTIONAL_ON_OK = {"expect_binder_len"}
GROUP_OPTIONAL_ON_OK = {
    "expect_col",
    "expect_seq",
    "seq_match",
    "min_dist",
    "min_dist_pair",
    "hb_proxy",
    "sc_sasa_max",
    "sc_relsasa_mean",
    "sc_relsasa_max",
    "sc_relsasa_binder_only",
}

# Written by the worker and consumed by the framework, not collected as data.
BOOKKEEPING = ("name", "status", "path")


def _typed(group_names: list[str]) -> tuple[list[str], list[str], list[str], list[str]]:
    """(strings, bools, ints, floats) for one run's group names."""
    strings = list(FIXED_STR)
    bools = list(FIXED_BOOL)
    ints = list(FIXED_INT)
    floats = list(FIXED_FLOAT)
    for name in group_names:
        strings += [f"{name}_{s}" for s in GROUP_STR]
        bools += [f"{name}_{s}" for s in GROUP_BOOL]
        ints += [f"{name}_{s}" for s in GROUP_INT]
        floats += [f"{name}_{s}" for s in GROUP_FLOAT]
    return strings, bools, ints, floats


def _science(group_names: list[str]) -> list[str]:
    columns = list(FIXED_SCIENCE)
    for name in group_names:
        columns += [f"{name}_{s}" for s in GROUP_SCIENCE]
    return columns


def _required_on_ok(group_names: list[str]) -> list[str]:
    """Columns an OK row must carry. Built by NAMING the optional ones per group --
    never by splitting a column name on '_', which a group name containing an
    underscore would break."""
    optional = set(FIXED_OPTIONAL_ON_OK)
    for name in group_names:
        optional |= {f"{name}_{suffix}" for suffix in GROUP_OPTIONAL_ON_OK}
    strings, bools, ints, floats = _typed(group_names)
    return [c for c in strings + bools + ints + floats if c not in optional]


def _recorded_groups(ctx: CollectCtx, leaf: str) -> list[str]:
    """Every group name this leaf has ever written, from its own ``groups`` column.

    That column is written on EVERY row the worker produces, error rows included, so it
    is the record of which per-group columns this leaf owns -- including a group a
    later ``--network`` renamed away, which is exactly what the blanking has to clear.
    """
    df = getattr(ctx, "df", pd.DataFrame())
    column = f"{leaf}_groups"
    if column not in df.columns:
        return []
    names: list[str] = []
    for cell in df[column].dropna():
        for name in str(cell).split(","):
            name = name.strip()
            if name and name not in names:
                names.append(name)
    return names


def _stale_columns(ctx: CollectCtx) -> list[str]:
    """Bare column names THIS LEAF owns in the table -- and no sibling leaf's.

    Without this, a row that fails on a RERUN -- 'missing', 'error: empty tsv', a
    crash-fallback row, a row whose groups were renamed -- would KEEP the science
    values an earlier run wrote, because ``DataManager.update`` writes only the keys
    present in ``data``. The status would read 'missing' beside somebody's measured
    numbers, possibly taken at different cutoffs whose echoed values are stale too.

    THE PREFIX TEST ALONE IS WRONG, and dangerously so (see the module docstring): the
    unlabelled leaf ``hbcheck`` is a strict prefix of the labelled ``hbcheck_<label>``,
    so ``hbcheck_verification_hh_formed`` and ``hbcheck_verification_status`` would be
    swept in and nulled by a collect that has nothing to do with them. So a bare name
    is kept only when it is one this leaf could legally have written:

      * a fixed column, or one of (a group name recorded in this leaf's own ``groups``
        column) x (the per-group suffixes) -- which still covers a renamed-away group;
      * AND it does not begin with the label of a LONGER sibling leaf directory, which
        closes the residual case of a group literally named ``verification_hh``.

    ``name``/``status``/``path`` cannot pass the first test, so the framework's own
    columns are excluded by construction rather than by a name check.
    """
    leaf = ctx.out_dir.name
    legal = set(FIXED_STR + FIXED_BOOL + FIXED_INT + FIXED_FLOAT)
    group_suffixes = GROUP_STR + GROUP_BOOL + GROUP_INT + GROUP_FLOAT
    for name in _recorded_groups(ctx, leaf):
        legal |= {f"{name}_{suffix}" for suffix in group_suffixes}

    # The labels of every sibling leaf whose columns would share this leaf's prefix.
    # Directory names, not table columns: a sibling leaf exists on disk whether or not
    # it has been collected yet. The glob is f"{leaf}_*" and NOT the tool's own name:
    # only a leaf starting with this leaf's prefix can shadow it, and a hand-synced
    # tool-name constant would silently empty this set in a fork of the tool.
    #
    # THIS DEPENDS ON ONE DECISION MADE IN ANOTHER FILE: run_hbcheck.py puts the task
    # sub-manifests in `out_dir / "hbcheck_tasks"`, i.e. INSIDE the leaf, not beside
    # it. If that ever moves next to the leaf, "hbcheck_tasks" becomes a sibling
    # directory, "tasks_" becomes a foreign prefix, and a group named `tasks` would
    # stop being cleared.
    foreign: set[str] = set()
    parent = ctx.out_dir.parent
    if parent.is_dir():
        for sibling in parent.glob(f"{leaf}_*"):
            if sibling.is_dir():
                foreign.add(sibling.name[len(leaf) + 1 :] + "_")

    out: list[str] = []
    for column in getattr(ctx, "df", pd.DataFrame()).columns:
        text = str(column)
        if not text.startswith(f"{leaf}_"):
            continue
        bare = text[len(leaf) + 1 :]
        if not bare or bare not in legal:
            continue
        if any(bare.startswith(prefix) for prefix in foreign):
            continue
        out.append(bare)
    return out


def _empty(*column_sets: Iterable[str]) -> dict[str, Any]:
    """``{column: None}`` over the union of the given name lists, order preserved."""
    names: list[str] = []
    for columns in column_sets:
        names.extend(columns)
    return {c: None for c in dict.fromkeys(names)}


def _present(row: pd.Series, col: str) -> Any | None:
    """The cell's value, or None when the column is absent, NaN or blank."""
    value = row.get(col)
    if value is None or pd.isna(value) or str(value).strip() == "":
        return None
    return value


def _as_bool(value: Any) -> bool:
    """A worker-written 'True'/'False' cell as a real bool. Never bool(str) --
    bool('False') is True."""
    text = str(value).strip().lower()
    if text in ("true", "1"):
        return True
    if text in ("false", "0"):
        return False
    raise ValueError(f"{value!r} is not a boolean")


def collect_hbcheck(ctx: CollectCtx) -> CollectEach:
    """Per-design hbcheck collector. The column names depend on the run's --network
    group names, which are read back from each row's own ``groups`` cell. Variants
    (two structure columns, or two cutoff sets, on one table) are distinguished by
    --dir-label."""

    # One count line over the whole leaf, so an error is visible at collect time
    # rather than only as an NA in a column somebody filters on.
    tallies: dict[str, int] = {}
    for tsv_path in sorted(p for p in ctx.out_dir.glob("*.tsv") if p.is_file()):
        try:
            frame = pd.read_csv(tsv_path, sep="\t", dtype=str, keep_default_na=False)
            status = str(frame.iloc[0]["status"]) if not frame.empty else "empty tsv"
        except Exception:  # noqa: BLE001 - an unreadable file is counted, not fatal
            status = "unreadable tsv"
        key = "OK" if status == "OK" else status.split(":", 1)[0]
        tallies[key] = tallies.get(key, 0) + 1
    total = sum(tallies.values())
    breakdown = ", ".join(f"{n} {k}" for k, n in sorted(tallies.items())) or "none"
    print(f"hbcheck collect: {total} result file(s) in {ctx.out_dir.name}: {breakdown}")

    # Every column this leaf already owns in the table. EVERY return path below blanks
    # these, so a failed rerun can never leave an earlier run's numbers beside a
    # 'missing' or 'error:' status -- including when --network renamed the groups.
    stale = _stale_columns(ctx)

    def one(d: DesignCtx) -> Iterable[Collected]:
        tsv_path = ctx.out_dir / f"{d.name}.tsv"
        if not tsv_path.is_file():
            yield Collected(status="missing", path="", data=_empty(stale))
            return

        result_df = pd.read_csv(tsv_path, sep="\t", dtype=str, keep_default_na=False)
        if result_df.empty:
            yield Collected(status="error: empty tsv", path="", data=_empty(stale))
            return

        row = result_df.iloc[0]
        status = str(row["status"])
        groups_cell = _present(row, "groups")
        if groups_cell is None:
            # A crash-fallback row written by hbcheck.sh: a status and nothing else.
            # There is no honest way to name its own columns, but the leaf's existing
            # ones must still be cleared.
            yield Collected(status=status, path="", data=_empty(stale))
            return
        group_names = [g.strip() for g in str(groups_cell).split(",") if g.strip()]
        strings, bools, ints, floats = _typed(group_names)
        blank = _empty(stale, strings, bools, ints, floats)

        data: dict[str, Any] = dict(blank)
        unknown = sorted(
            set(row.index)
            - set(strings) - set(bools) - set(ints) - set(floats)
            - set(BOOKKEEPING)
        )
        if unknown:
            yield Collected(
                status=(
                    f"error: result TSV carries unknown column(s) "
                    f"{','.join(unknown)}"
                ),
                path="",
                data=dict(blank),
            )
            return

        # The echo of the question, and whatever trust facts the worker established,
        # survive on an ERROR row too -- they are what diagnose a wrong chain letter,
        # a wrong position mapping or a residue that is not the one the design pinned.
        for col in strings + ints + floats:
            if (value := _present(row, col)) is not None:
                try:
                    if col in ints:
                        data[col] = int(float(value))
                    elif col in floats:
                        data[col] = float(value)
                    else:
                        data[col] = str(value)
                except ValueError:
                    yield Collected(
                        status=f"error: unreadable {col} cell {value!r}",
                        path="",
                        data=dict(blank),
                    )
                    return
        for col in bools:
            if (value := _present(row, col)) is not None:
                try:
                    data[col] = _as_bool(value)
                except ValueError:
                    yield Collected(
                        status=f"error: unreadable {col} cell {value!r}",
                        path="",
                        data=dict(blank),
                    )
                    return

        if status != "OK":
            # Every science column stays NA: a 0 here would read as a measurement.
            for col in _science(group_names):
                data[col] = None
            yield Collected(status=status, path="", data=data)
            return

        missing = [c for c in _required_on_ok(group_names) if data.get(c) is None]
        if missing:
            # An OK row must carry every non-optional column; a hole is a contract
            # breach, not a value -- surface it as an error rather than a half-filled
            # OK row that a filter would happily accept. A leaf collected under an
            # older build of this tool lands here: RE-RUN it with --force, do not
            # patch the table by hand.
            yield Collected(
                status=f"error: OK row missing {','.join(missing)}",
                path="",
                data=dict(blank),
            )
            return
        if data["n_groups"] != len(group_names):
            yield Collected(
                status=(
                    f"error: OK row says n_groups={data['n_groups']} but names "
                    f"{len(group_names)} group(s)"
                ),
                path="",
                data=dict(blank),
            )
            return

        path = _present(row, "path")
        yield Collected(status=status, path="" if path is None else str(path), data=data)

    return one
