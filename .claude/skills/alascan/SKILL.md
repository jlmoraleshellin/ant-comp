---
name: alascan
description: >-
  How much of the binder/target interface energy does ONE named binder side chain carry? Mutates each named position to alanine, repacks the SAME neighbourhood as the wild type and writes ddG (REU, POSITIVE = the residue contributes) plus that residue's direct two-body energy with the target, off a RELAXED complex WITH HYDROGENS (`-i pyrosetta_<label>_path`). Load before composing an alascan run, and before reading any `ddg_*`: it removes a NEUTRAL side chain, it does NOT protonate one, so a large ddG is the necessary condition for an acid switch and never the sufficient one. Covers the `{expr}` position islands, `input_dg` as the identity against `pyrosetta_<label>_if_dG`, and why `ddg_sd` is often exactly 0 and a second `--seed` is the real error bar (0.1-0.25 REU).
---

> **Verification status: VERIFIED on real data, with one checklist item outstanding.**
> `tool-reviewer` read the code and found no blocker. A worker ran **12 designs of
> `table1_merged_intall`** (campaign `20261028_104124_tfr1_ph6_pool`, **PyRosetta
> 2026.39+release.49e05e797c**, Modal) under a verification label: it ran first try, the
> same seed gave byte-identical columns across different task packing, the position mapping
> held on 12 of 12 designs, and every break-it input produced an error row. It then scanned
> all **636** interface survivors of that campaign (OK 636). Statements carrying a number
> from that run are marked **(observed)**.
>
> **Still not done: check 3 of `verifying-a-tool`, the independent recompute of a dG by a
> second PyRosetta session** — there is no PyRosetta on the workstation. The energies rest
> on check 1 (agreement with the `pyrosetta` leaf through `input_dg`) and on code review,
> **not on a second code path**. Treat a disagreement with a `pyrosetta` leaf as the tool's
> problem until that check is run.
>
> **Not committed:** `tools/alascan/` is untracked, and `prosapia.toml` has no `alascan`
> entry under `[activation]`, so **today it runs on Modal only**.

# alascan

**Custom tool** (`tools/alascan/`, not bundled with prosapia). **`action: update`**: annotates
the table it ran against and mints no child. **`-t`, `-i/--input-column`, `--binder-chains`,
`--target-chains` and `--positions` are required** (no honest default for any of them). CPU
only: the builder forces `gpus_per_task = 0`, so `-g 0` is never needed. Runs on **Modal**
(`modal_image.py` ships, identical to the bundled pyrosetta tool's) and, once an
`alascan` entry exists under `[activation]` in `prosapia.toml`, on **vib** (it needs the same
environment as `pyrosetta`, so point it at the same shared `pyrosetta.sh`; note `alascan.sh`
reads `$PYROSETTA_PYTHON`, not `$PIPELINE_PYTHON`). Resources: 1 CPU, 4 GiB,
4 h per task. `sapia run alascan --help` is authoritative for flags; the run loop is in
`running-a-step`.

It answers one question: **for each named binder position, how much interface energy does
that side chain carry?** Campaign sequencing lives in `ph-switch`, commissioning in
`verifying-a-tool`.

## Premise, and when its numbers are meaningless

One structure file per design holding the binder chain(s) and the target chain(s) of a bound
complex, **already relaxed WITH HYDROGENS by the `pyrosetta` tool** (`-i
pyrosetta_<label>_path`), plus `--positions`: a comma-separated list of **1-BASED POSITIONS
ALONG THE BINDER CHAINS' PROTEIN RESIDUES IN POSE (FILE) ORDER**, not residue numbers.

The protocol, identical for the wild type and for every mutant:

1. load the complex, score it with **ref2015** created exactly as the bundled `pyrosetta`
   tool creates it, under the same init flags
   (`-mute all -ignore_unrecognized_res -ignore_zero_occupancy false`);
2. `input_dg` = `InterfaceAnalyzerMover` (`pack_separated`, `compute_packstat`, applied to a
   clone) on the **input pose with no repack of ours**;
3. compute the repack set **once, from the wild type**: every residue of either side with any
   heavy atom within `--repack-radius` of a scanned residue's **side-chain** heavy atoms, the
   scanned residues included;
4. per state (wild type; one mutant per centre; one all-centres mutant) and per repeat:
   mutate (backbone kept, `MutateResidue`), seed the RNG deterministically, repack **that same
   set** (`include_current`, `ex1`, `ex2`), optionally minimise chi (`--minimize sc`), then run
   the analyzer again;
5. `ddg = dG(mutant of repeat r) - dG(wild type of repeat r)`, averaged over repeats.

**Because the two states get the same protocol, what the protocol does cancels in the
difference. Because they get different RNG draws, what the packer does does not** — that is
what `_sd` is for.

**The two sides of that difference do NOT share a packing draw.** Every state of every
repeat gets its own derived seed, so the repeat index is bookkeeping, not variance
reduction: the difference carries `var(mutant) + var(wild type)`, and `centre<k>_ddg_sd` is
the SD of that sum, not of the mutant alone.

**`_sd` UNDERSTATES THE REAL SPREAD, AND IS OFTEN EXACTLY 0. (observed)** The packer lands
in a few discrete minima, so three repeats frequently return the identical energy: on the
verification leaf **9 of 22 centres had `ddg_sd` exactly 0.0**, and `wt_dg_sd` was exactly 0
on **5 of 12 designs**. Those zeros are real repeats agreeing, not a bug and not an NA — but
they are not evidence that the number is reproducible from a different starting draw. The
same designs re-run with `--seed 2` moved their ddG by **0.11 REU median, 0.25 REU max**.
**Treat 0.1-0.25 REU as the empirical noise floor of a ddG**, not whatever `_sd` says, and
**for any design that matters re-run it with a second `--seed` under its own `-l`** and use
the seed-to-seed shift as the error bar. More repeats under one seed do not fix this.

`input_dg` is **one analyzer draw, not a mean** (`pack_separated` repacks the separated
partners, which is stochastic). It should reproduce the row's stored
`pyrosetta_<label>_if_dG`. **`wt_dg_sd` is NOT usable as the yardstick in practice
(observed)**: it is exactly 0 on a large share of rows (5 of 12 above), so "within `wt_dg_sd`"
degenerates to "exactly equal". **Judge the agreement in REU, from the distribution.**
Observed on the verification leaf: `input_dg - pyrosetta_rlx_if_dG` agreed **within 0.03 REU
on 9 of 12 designs, median +0.0026 REU**, with **one outlier at -0.74 REU** (about -5 sd of
the rest). So: a per-row difference of a few hundredths of a REU is agreement, an occasional
outlier of a few tenths is the analyzer's separated repack finding another minimum and is
expected at this rate, and a systematic offset across the batch is the finding — check
`if_partners` and `pyrosetta_version` first.

| situation | what happens |
| --- | --- |
| A position whose residue is not `--expect-resname` | **The row ERRORS**, every science column NA. This is the check that makes a wrong position mapping loud instead of plausible. |
| `--expect-resname` not passed | No identity check at all: a wrong position is scanned silently, and `centres_resname_ok` is **NA on every row** (not a count — "not checked" is not "checked and matched"). **Pass it.** |
| A position whose residue is ALREADY `--mutate-to` (an ALA at a scanned position of an alanine scan) | **The row ERRORS.** Mutating X to X measures nothing, and its ddG would be packing noise published as a residue that contributes nothing. |
| The file has no hydrogen, or a scanned residue has none | **The row ERRORS.** PyRosetta would build the hydrogens itself and CHOOSE each histidine's tautomer, so the wild-type side chain would not be the designed one. |
| A chain of the file is in neither `--binder-chains` nor `--target-chains` | **The row ERRORS.** The interface spec would describe a separation nobody asked for (the trap `pyrosetta --interface A_BCD` walks into). |
| Binder length disagrees with `--expect-binder-len-col` | **The row ERRORS.** The defence against a chain letter that exists but is the wrong molecule. |
| An **unrelaxed** structure | It runs and returns numbers dominated by `fa_rep`: the analyzer repacks only the separated partners, so the bound state keeps every clash. Do not. |
| A binder-only structure | `--target-chains` is absent, so **the row errors**. |
| Two leaves with different `--repack-radius`, `--mutate-to`, `--minimize` or `-i` | Both run and neither errors. They are **not one population**; every one of those is echoed in a column, so split on it before ranking. |

**IT MEASURES A NEUTRAL SIDE CHAIN'S CONTRIBUTION, NOT A PROTONATION PENALTY.** Removing a
histidine is not protonating it: alanine leaves a cavity, a protonated His leaves a positive
charge in the same place with the same volume. A large `ddg` says the neutral His carries
interface energy, which is the **necessary** condition for protonation to break the interface
and never the sufficient one. The pKa is `propka` (`dpka`, `switch_ph<tag>_all`); which ring
nitrogen accepts or donates is `hisbond` (`per_centre_role_target`,
`n_centres_switch_candidate_clean`). The strongest structural case for an acid switch is a
**large `ddg` AND an acceptor-role contact AND a `pka_free` near the release pH** — three
tools, read together.

**These are Rosetta energy units on ONE static repacked conformation with a fixed backbone.**
Not kcal/mol, not an affinity, not a measured ddG of binding.

## Trust columns: read these before the science

| Column | Expected | How to read it |
| --- | --- | --- |
| `alascan_status` | `OK` | The only proof of success. `error: ...` rows keep the echo and the trust facts established before the failure; every science column is NA. |
| `alascan_if_partners` | e.g. `B_A` | **Read first, before any dG.** The InterfaceAnalyzer dock-chains spec these numbers describe, derived as `<target chains>_<binder chains>`. `dG_separated` is symmetric in the two sides, so the ORDER does not change the number — the MEMBERSHIP does. Never compare `dG` across rows whose `if_partners` differ. **This column is alascan's own: the bundled `pyrosetta` tool writes no `if_partners`**, so when comparing with a pyrosetta leaf the spec has to come from that leaf's label or the campaign log. |
| `alascan_expect_resname` | `HIS` for a His scan; `none` means no check was made | **Read before `centres_resname_ok`.** The echo that says whether the mapping was checked at all. |
| `alascan_centres_resname_ok` | **equals `alascan_centres_n`**, or **NA** | How many scanned positions were read **and matched `--expect-resname`**. On an `OK` row with the flag set it always equals `centres_n` (a mismatch fails the design), so the real check is that the row is `OK`; on an error row it is how many matched before the failing one, **`0` when the very first centre failed**. **With `--expect-resname none` it is NA on every row, never a count** — nothing was checked, and a count there would read as "checked and matched". A filter that wants the mapping guaranteed must test `expect_resname` too, as the example below does. |
| `alascan_centres_n` | the number of positions in `--positions` | How many positions were SUPPLIED, not how many were found. Denominator of `centres_reported`. Compare with the centre count of whatever produced the positions (e.g. `atomiumph_n_centers`): **that comparison is the non-tautological one.** |
| `alascan_centres_source` | the `--positions` string you typed | The template verbatim, braces included — the provenance of every position on the row. Identical on every row of a leaf. Kept on error rows. **Irregular name, on purpose: the FLAG is `--positions` and the COLUMNS are `centres_*`.** |
| `alascan_centres_spec` | e.g. `12,45` | This design's RESOLVED positions, comma-joined, **every one of them including past the 4-column cap**. Set before any structure check, so it survives every error row that reached the task. |
| `alascan_centres_lineage_depth` | **`0`** on a table carrying the position columns itself | `0` = every island resolved from the design's OWN table. `> 0` = the **DEEPEST** island resolved that many steps up (normal when alascan runs on a grandchild of the row that produced the positions). **Positions are never inherited to fill a blank** — the walk stops at the first table that HAS the column — so a depth > 0 means the whole column was absent here, not that one cell was patched. Still check the lineage is one producer row per branch. **A LITERAL `--positions '12,45'` also reports `0`, having resolved no island at all**: read it together with `centres_source`, which shows whether there were any braces. |
| `alascan_binder_chains_n_res` | the binder length you expect | Protein residues in `--binder-chains`, in pose order: **what a position counts along.** A target-length value means the chain letters name the wrong molecule. |
| `alascan_expect_binder_len` | = `binder_chains_n_res` | NA when `--expect-binder-len-col` was not used, and then nothing rules out a wrong chain letter. |
| `alascan_binder_chains` / `_target_chains` | the letters you passed, comma-joined | Echo of **which molecule is which** in every dG on the row, and the two sides `if_partners` was built from. Kept on error rows: on a row that errored with an absent chain, these and `chain_ids_found` are the whole diagnosis. |
| `alascan_target_n_res` / `_n_res` / `_chain_ids_found` | the complex you think you scored | `n_res` is the pose's residue count (**PyRosetta's**, after `-ignore_unrecognized_res` dropped anything it did not know); `chain_ids_found` is **the set of chain LETTERS in pose order, and the only thing `--binder-chains` / `--target-chains` are checked against**. `binder_chains_n_res + target_n_res` need not equal `n_res` if the file carries non-protein residues. |
| `alascan_n_chains` | `>= len(chain_ids_found)` | **NOT the number of chain letters.** It is Rosetta's own *conformation* chain count, which a chain break, a ligand or a terminal patch can push above the number of letters. `n_chains > len(chain_ids_found)` is normal and is not an error; never use it to check a chain flag — use `chain_ids_found`. |
| `alascan_structure_has_hydrogens` | **`True`** | False cannot reach an `OK` row (it errors), so this is what an error row is read with. |
| `alascan_mutate_to` / `_repack_radius` / `_nrepeats` / `_seed` / `_minimize` / `_scorefxn` | `ALA` / `8.0` / `3` / `1` / `none` / `ref2015` | The protocol echo. **Two leaves differing in any of them are not comparable column for column.** |
| `alascan_pyrosetta_version` | one value across the leaf | The build behind every number. PyRosetta ships its score-function parameters, so leaves on different builds must not be pooled — and `input_dg` can only match a `pyrosetta` leaf run on the same build. |
| `alascan_centres_reported` | `min(centres_n, 4)` | How many centres got `centre<k>_*` columns. **The cap is 4**, each centre costing 13 columns; past it `centres_spec` still lists every position and every row-level column still covers them. **With more than 4 centres, `ddg_all_mean` and `ddg_cooperativity` are computed over ALL of them, so they depend on single ddG values that have no columns** — the cooperativity of a 5-centre row cannot be reconstructed from the table. Split such a design across leaves, or read `centres_spec` and accept it. |

## The question, and the threshold that belongs to it

**The question is "is this designed histidine a load-bearing interface residue, or a
bystander?"** A bystander cannot release anything on protonation; a load-bearing His whose
contact is acceptor-role is the strongest structural case a static model can make.

**The tool sets no threshold and must not.** `centre<k>_ddg_mean` is in REU on one repacked
conformation, its noise depends on the radius, the repeat count and the residue, and the only
honest bar is one read off the batch. Record the bar you pick in the campaign log, not here;
the illustrative `1.0 REU` in the filter below is a placeholder, not a recommendation.

**What the verification batch actually looked like (observed; 22 centres over 12 designs,
`--repack-radius 8.0`, `--mutate-to ALA`, `--nrepeats 3`, binder A vs target B).** Reported
so a reader has a scale, NOT as a threshold:

| quantity | observed |
| --- | --- |
| `centre<k>_ddg_mean` over 22 centres | min **0.15**, median **2.87**, max **8.5** REU; **none negative** |
| by `hisbond` role: acceptor-only centres | mean **5.70** REU (n = 4) |
| donor-only centres | mean **2.79** REU (n = 11) |
| no qualifying contact | mean **1.98** REU (n = 7) |
| `ddg_mean` vs `centre<k>_e_target_total` | Spearman **-0.74** (more favourable pair energy, larger ddG — the expected sign) |
| `centre<k>_e_target_fa_atr` / `_fa_rep` / `_fa_sol` | `fa_atr` negative and `fa_rep`, `fa_sol` positive on **all 22** |
| empirical noise scale | **0.1-0.25 REU** (seed-to-seed), while `ddg_sd` was 0.0 on 9 of 22 |

The role ordering (acceptor-only > donor-only > none) is the direction a pH switch wants and
it is **one batch of 12 designs, not a result**; report it, do not rank on it alone.

**There is no background, and that is the batch's main limitation.** Every number above is a
*designed histidine*. Without the ddG of the OTHER interface residues of the same binders
there is nothing to say whether 2.87 REU is large for a buried interface side chain or
simply typical of one — a large aromatic or a buried Arg might score the same. A context
scan of all interface residues (the v2 described under "what it is blind to") is what would
supply it; until then, **do not report a designed His as a "hot spot", only as carrying
N REU of interface energy.**

A conventional reading of an alanine scan ("> 1 kcal/mol is a hot spot") belongs to
**experimental** ddGs of binding in kcal/mol. This column is REU from a fixed-backbone repack
and is not that quantity; do not carry the bar across.

## Invocation and flags

```bash
sapia run alascan <run_dir> -t table1_merged_intall -i pyrosetta_rlx_path \
    --binder-chains A --target-chains B \
    --positions '{atomiumph_centre1_idx1},{atomiumph_centre2_idx1}' \
    --expect-resname HIS --expect-binder-len-col atomiumph_seq_len \
    --keep-poses -l verification

sapia collect alascan <run_dir> -t table1_merged_intall -l verification
```

**`collect` needs the same `-l` as the run**: the label is part of the column leaf
(`alascan_verification_status`), and without it collect looks in `.../alascan/`, finds nothing
and reports every design missing.

| Flag | Default | Meaning |
| --- | --- | --- |
| `-i/--input-column` | **none, required** (`"not applicable"` sentinel) | The structure column of the **relaxed complex WITH HYDROGENS**, normally `pyrosetta_<label>_path`. Resolved up the lineage, but a blank OWN cell never falls back to an ancestor. A CIF is converted with `ensure_pdb` at submit time (cached under `run_dir/.cif_to_pdb`, shared with pyrosetta and propka); `<leaf>_path` records the file PyRosetta read. |
| `--binder-chains` | **none, required** | Chain mini-language (`A`, `A,B`, `A:C`). Positions are counted along these chains' protein residues in pose order. Single-letter IDs only. |
| `--target-chains` | **none, required** | Same language, disjoint from the binder (checked at submit). Together they must cover **every** chain of the structure or the design errors. |
| `--positions` | **none, required** | Comma-separated **1-based** binder positions (`12,45`). Per-design values go in as `{expr}` islands, **one island per centre**: `'{atomiumph_centre1_idx1},{atomiumph_centre2_idx1}'`. Positions must be `>= 1` and distinct (refused at submit and in the worker). A design whose island resolves to nothing is an **error row**; if EVERY design fails, the submit is refused instead. |
| `--expect-resname` | **`none`, and that is the wrong default for a His scan** | Three-letter name every scanned position must hold. `HIS` accepts the variants `HID/HIE/HIP/HSD/HSE/HSP`. A position holding another amino acid is an **error row**. |
| `--expect-binder-len-col` | **none, and that is the wrong default** | Column holding the expected binder length (an integer, or a one-letter sequence). A disagreement is an error row; a check asked for and unresolvable is also an error row. |
| `--mutate-to` | `ALA` | Validated against the 20 canonical amino acids. `GLY` also removes CB and adds backbone entropy this static protocol cannot see; anything else makes the ddG a substitution, not a deletion. |
| `--repack-radius` | `8.0` A | Around the scanned residues' **side-chain heavy atoms**, both chains, scanned residues included. One set, computed from the wild type, repacked identically in every state. Must be > 0. Cost rises steeply with it. |
| `--nrepeats` | `3` | Repeats of the whole protocol with different derived seeds. **With `1`, every `_sd` column is NA (not 0) and the row carries no estimate of its own noise.** With `3`, **(observed)** `ddg_sd` still came out exactly 0 on 9 of 22 centres: more repeats under one base seed do not measure the real spread — a **second `--seed`** does. |
| `--seed` | `1` | Base seed. Every packing operation is preceded by a seed derived by sha256 from (base, design name, state, repeat), so the result does **not** depend on how designs were packed into tasks, and a rerun with the same seed is byte-identical **(observed: identical columns across two runs with different `--designs-per-task`)**. **Changing it is the honest error bar:** seed 1 vs seed 2 moved ddG by 0.11 REU median, 0.25 max **(observed)**. |
| `--minimize` | `none` | `none` = repack only, backbone and chi fixed afterwards. `sc` adds a chi-only minimisation of the repack set (lbfgs_armijo_nonmonotone, tol 0.01): slower, and a different population. |
| `--keep-poses` | off | Keep the FIRST repeat's repacked poses as `<submission dir>/<name>_poses/{wt,centre<k>,all}.pdb`. **Turn it on for a verification leaf**: they are what an independent recompute needs. |
| `--designs-per-task` | `2` | One design is expensive (see below). |

**Cost (observed, Modal, 1 CPU, ~700-residue complex, `--repack-radius 8.0`,
`--nrepeats 3`).** One design is `(centres_n + 2) x --nrepeats` repack+analyzer pairs plus
one analyzer run for `input_dg`: **9 pairs for 1 centre, 12 for 2, 15 for 3**. Measured:
**about 11 s per pair** plus **about 20 s of container start-up and pose loading**, so a
2-centre design is **about 152 s** end to end. With `--designs-per-task 2`, tasks ran
**3.2 to 4.7 min** wall — far inside the 4 h walltime, so `-T` needs no raising and
`--designs-per-task` could go higher if container start-up matters. **A full 636-design
table is about 23 CPU-hours in 318 tasks.** (The earlier 10-30 min per design estimate was
wrong by an order of magnitude; it is gone.)

**`set_compute_packstat(True)` is on in EVERY analyzer call** — once for `input_dg` and once
per state per repeat. It is on only because the bundled `pyrosetta` tool has it on, and that
is what makes `input_dg` the same quantity as `pyrosetta_<label>_if_dG`; **no packstat value
is collected**. At 11 s per pair the whole thing is cheap enough that turning it off is not
worth the loss of that identity, and doing so would need a re-verification of invariant 1.

## Traps, each with its signature

- **`--expect-resname` left at its default scans whatever is there.** *Signature:* a clean
  `OK` row with `centres_resname_ok` **NA** and a `centre<k>_resname` of `LEU`. The NA is
  the column refusing to claim a check nobody asked for; `expect_resname == "none"` is the
  other half of the signature. Never read an NA there as "all matched".
- **A wrong chain letter without `--expect-binder-len-col`.** *Lucky:* `error: position 12 of
  binder chain(s) B is VAL B12, not HIS`. *Unlucky:* a healthy `OK` row with `binder_chains_n_res`
  640 where 60 was expected. Read `binder_chains_n_res` on every batch even with the flag set.
- **A third chain in the file.** *Signature:* `error: chain(s) C ... are in neither
  --binder-chains nor --target-chains`. Deliberate: the alternative is the
  `pyrosetta --interface A_BCD` failure, a believable dG for an interface nobody asked about.
- **A structure with no hydrogens.** *Signature:* `error: <file> carries no hydrogen at all.`
  or `error: scanned residue(s) HIS A12 carry no hydrogen ...`. Point `-i` at the relaxed
  `pyrosetta` output, not at a Boltz/AF3 CIF.
- **`--nrepeats 1` makes every `_sd` NA and the ddG unfalsifiable.** *Signature:* an
  all-NA `centre1_ddg_sd` column. A ddG quoted without its spread is a number with unknown
  sign on a polar residue. The NA is the tool refusing to print `0.0`.
- **A `_sd` of exactly 0 is common and does NOT mean the number is reproducible.**
  *Signature (observed):* `ddg_sd == 0.0` on 9 of 22 centres and `wt_dg_sd == 0.0` on 5 of
  12 designs with `--nrepeats 3`. The packer lands in a few discrete minima, so repeats
  under one base seed agree exactly while a **different `--seed` moves the ddG by 0.1-0.25
  REU**. Never quote a `_sd` of 0 as precision, never use `wt_dg_sd` as a tolerance (it
  degenerates to "exactly equal"), and get the error bar from a second seed.
- **With ONE centre, `ddg_all_mean` is not a combination — it is a second, independent sample
  of that same mutation.** *Signature:* `ddg_all_is_single == 1`, `ddg_cooperativity` NA.
  The gap `ddg_all_mean - centre1_ddg_mean` is then **pure packing noise** and is worth
  reading as a free noise estimate. `ddg_cooperativity` is NA rather than 0 exactly so that a
  definitional zero cannot be mistaken for a measurement.
- **`input_dg` carries the analyzer's own noise even though nothing of ours repacked, and an
  occasional row is off by a few tenths of a REU.** `pack_separated=True` repacks the
  separated partners, which is stochastic, and `input_dg` is **one draw, not a mean**.
  *Observed:* agreement with `pyrosetta_rlx_if_dG` **within 0.03 REU on 9 of 12 designs
  (median +0.0026)**, with **one design at -0.74 REU**, i.e. the separated repack found
  another minimum on that row. That single outlier is expected behaviour at roughly this
  rate, not a mapping failure. *Signature of a real problem:* a **systematic** offset across
  the batch, a different `if_partners`, or a different `pyrosetta_version`. **Do not use
  `wt_dg_sd` as the tolerance** — see the `_sd == 0` trap above.
- **An island that resolves to nothing errors that row; it does not shorten the scan.**
  *Signature:* at submit, `<design>: could not resolve --positions '...': ... column
  '...centre2_idx1' not found (or empty) in lineage -- submitting anyway so the task records
  an error`, then `error: could not resolve --positions ...` with `centres_spec` NA. **It
  fires even when an ancestor row HAS a value** — that is the point. Split the leaf by centre
  count (`-f`) if the table is heterogeneous.
- **If EVERY design fails to resolve `--positions`, the submit is REFUSED.** *Signature:*
  `alascan resolved --positions '...' for NONE of the N ready designs ...`. That is a typo in
  the flag or a wrong `-t`.
- **A comma-joined cell cannot ride through one island.** *Signature:* at submit,
  `<design>: could not resolve --positions '{atomiumph_centers}': could not convert string
  to float: '5:HIS-S'` — prosapia's `expr.py` calls `float()` on the cell first, so the
  message is a float error, not "is not an integer". Name one numeric column per centre.
- **A position that is already the mutation target.** *Signature:* `error: position 7 is
  already ALA A7 and --mutate-to is ALA: the 'mutant' would be the wild type ...`. Refused
  rather than measured, because a no-op mutation's ddG is packing noise that reads exactly
  like a bystander. **(observed)** It is refused **in the worker, not at submit** — so
  `--mutate-to HIS` on a histidine scan costs a full submit, a container per task and an
  error row per design, instead of exiting at the command line. Check `--mutate-to` against
  `--expect-resname` yourself before submitting.
- **A submit the parser refuses leaves an EMPTY leaf directory behind. (observed)**
  *Signature:* a `ValueError` traceback at the command line (`--repack-radius 0`,
  `--nrepeats 0`, `--mutate-to XAA`, `--positions '12,12'`, `--positions '0'`, a two-letter
  chain) and, under `<run_dir>/<table>/alascan[_<label>]/`, nothing but `.meta.json` and an
  empty `.submissions/`. No task ran and nothing is corrupt, but the leaf now EXISTS: its
  `.meta.json` has already recorded `input_column`, which is what poisons a later submit
  with a different `-i` (next trap). After a refused submit, either fix the flag and
  re-submit on the same `-l`, or delete that leaf dir before changing `-i`.
- **A converted CIF is cached by path, not by content** (shared with pyrosetta and propka):
  a predictor re-run `--force` into the same CIF path is read from the SUPERSEDED cached PDB.
  *Signature:* `alascan_path` under `.cif_to_pdb/` older than the input CIF.
- **A first submit on a fresh leaf without `-i` poisons the leaf**, as in propka: the driver
  writes `input_column` into the leaf's `.meta.json` before the builder refuses the run.
  *Signature:* `'alascan[_<label>]' was run with --input-column 'not applicable'`. Use a fresh
  `-l`.
- **Tool discovery blast radius**: `spec.py` imports `run_alascan.py` and `collect_alascan.py`,
  both of which import `alascan_worker.py` for the shared constants and parsers, so a
  module-level exception in the worker breaks discovery for **every** `sapia` command. The
  worker imports only the standard library at module level (`import pyrosetta` lives inside
  functions) because the same file runs in the tool image, which has no prosapia.
- **Reruns skip `OK` rows** unless `--force`; a corrected run needs `--force` or a new `-l`.
- **Submit proof per executor** is in `running-a-step`; an exit code proves nothing.

## What it collects

All columns are leaf-prefixed `alascan_` (`alascan_<label>_` with `-l`). On disk: one
`<name>.tsv` per design under `<run_dir>/<table>/alascan[_<label>]/.submissions/<NN>/`, the
submission's sub-manifests in `alascan_tasks/`, and with `--keep-poses` the first repeat's
poses in `<name>_poses/`. Collect answers each design from the newest submission whose
sub-manifests list it. Trust columns are in the table above; the science columns are below.

**SIGNS, once: `input_dg`, `wt_dg_mean` and every `e_target_*` are REU where MORE NEGATIVE IS
STRONGER / MORE FAVOURABLE. Every `ddg_*` is mutant minus wild type, so POSITIVE MEANS THE
RESIDUE CONTRIBUTES.**

| Column | Meaning | Sign / direction | How to read it |
| --- | --- | --- | --- |
| `input_dg` | `dG_separated` of the **input** pose, no repack of ours — **a single analyzer draw, not a mean** | REU, **lower = stronger** | **The invariant.** Must reproduce `pyrosetta_<label>_if_dG` of the same row **within this row's `wt_dg_sd`**, the available upper bound on the analyzer's own packing noise. A systematic difference across the batch means the two leaves are not describing the same quantity — check `if_partners` and `pyrosetta_version` before anything else. |
| `wt_dg_mean` / `wt_dg_sd` | the same quantity after OUR repack, mean and sample SD over `--nrepeats` | REU, **lower = stronger**; SD >= 0 | The baseline every `ddg` is measured against. `wt_dg_sd` is the protocol's own noise on this design: **a `ddg` smaller than it is not a measurement.** `wt_dg_sd` is NA with `--nrepeats 1`. |
| `wt_minus_input` | `wt_dg_mean - input_dg` | REU, **signed**; near 0 is best | How far our repack moved the interface energy before any mutation. Negative = the repack found a better-packed interface than the input had; positive = worse. A large magnitude does not invalidate a ddG (the mutant gets the same protocol) but it does mean **the scored pose is not the input pose**. Collect prints how many OK rows exceed 5 REU in magnitude. |
| `n_repack_res` | residues in the repack set | count, higher = slower and noisier | Scales with `--repack-radius` and with how many centres are close together. A value near `n_res` means the radius is repacking the whole complex. The radius is measured from the scanned residues' **side-chain** heavy atoms (for a residue with none — glycine — the tool falls back to its backbone heavy atoms; **unreachable under `--expect-resname HIS`**, and under no `--expect-resname` it is the only thing keeping a GLY centre from contributing no radius centres at all). |
| `centre<k>_idx1` | the 1-based position SUPPLIED for centre k, echoed back | — | **The join key** to whatever produced the positions (`hisbond_<leaf>_centre<k>_idx1`, `atomiumph_centre<k>_idx1`), with no arithmetic. It is the k-th value of `--positions` in every execution, so **it is not itself a check** — the residue-name check is. NA past `centres_reported` and on error rows. |
| `centre<k>_chain` / `_resnum` / `_resname` | where position k landed | — | **The mapping, the first science columns to read.** `resnum` is the auth residue number as PyRosetta read it; `resname` is PyRosetta's `name3`, so **every histidine variant reads `HIS`** (`HIE` in the file still shows `HIS`: the tautomer lives in `hisbond_centre<k>_tautomer`). NA past `centres_reported` and on error rows. |
| `centre<k>_ddg_mean` | mean over repeats of (mutant dG of repeat r − wild-type dG of repeat r) | REU, **POSITIVE = removing the side chain WEAKENED binding = the residue contributes** | **The headline.** A value near 0 is a bystander; a negative value means the mutant scored *better*, which happens for a strained or clashing side chain and is a finding, not an error. Read it **with** `centre<k>_ddg_sd`. |
| `centre<k>_ddg_sd` | sample SD (ddof 1) of those per-repeat differences | REU, >= 0, **smaller = more reproducible** | The within-design noise. The two sides of each difference have **independent** seeds, so this is the SD of `var(mutant) + var(wild type)`, not of the mutant alone. **NA, never 0, with `--nrepeats 1`.** The bar on `ddg_mean` belongs well above the batch's typical value here. |
| `centre<k>_e_target_total` | that residue's direct two-body energy with the TARGET chains, on the first repeat's wild-type repacked pose | REU, **NEGATIVE = favourable** | A different quantity from `ddg`: it is what the residue *is worth* in place, with no mutation, no repacking response and no desolvation of the hole. A residue can have a strongly negative `e_target_total` and a small `ddg` when the repack fills the cavity well. |
| `centre<k>_e_target_fa_atr` / `_fa_rep` / `_fa_sol` / `_fa_elec` / `_hbond` / `_other` | the same sum, split by score term, **already weighted** | REU; `fa_atr`, `fa_elec`, `hbond` negative = favourable; `fa_rep` and `fa_sol` positive = penalty | The six **sum exactly to `_total`** by construction. **`_other` is whatever short-range two-body term is not one of the five named** — it is a remainder, not a named quantity: normally `lk_ball_wtd` and `dslf_fa13`, but any other pairwise term with weight (including one added to the score function) lands there too, so a large `_other` is something to go and look at rather than a known term. `_hbond` is the four hbond terms read off the pair edge; **backbone-backbone hbonds are not pairwise-decomposed by ref2015 and read 0**, which is right for a side chain's contribution and wrong if read as "every hbond this residue makes". |
| `ddg_all_mean` / `ddg_all_sd` | the same ddG for the mutant carrying **all** scanned positions at once | REU, **positive = the set contributes**; SD NA with 1 repeat | With 2+ centres this is the combined cost. **With one centre it is a second independent sample of that one mutation** (`ddg_all_is_single == 1`). |
| `ddg_all_is_single` | `1` when `centres_n == 1` | flag | Says whether `ddg_all_*` is a combination or a repeat. |
| `ddg_cooperativity` | mean over repeats of (all-centres ddG − sum of the single ddGs) | REU, **POSITIVE = the centres together matter more than the sum of their parts** | Negative = the singles double-count a shared contact. **NA when `centres_n == 1`** (it would be packing noise, and a 0 would read as "no cooperativity"). |
| `alascan_path` | the structure that was scored; `""` on an error row | — | Framework-stamped. A converted PDB when the input was a CIF. |

**NA is never 0, and an empty status is a third thing.**

| Situation | `alascan_status` | science columns |
| --- | --- | --- |
| Success | `OK` | all filled (bar the documented conditional NAs) |
| Per-design refusal (wrong residue, a residue already equal to `--mutate-to`, position past the chain, absent chain, uncovered chain, binder length mismatch, no hydrogens, a refused mutation, a packer/analyzer failure, an unseedable RNG) | `error: ...` | NA; echo and trust columns kept (including `centres_resname_ok`, which on an error row says how many centres matched **before** the failing one, `0` when it was the first) |
| `--positions` island resolved to nothing, or the structure column resolved to nothing | `error: could not resolve ...` | NA |
| Worker crashed / no per-design TSV | `error: worker crashed` / `missing` | NA |
| **The table HAS the structure column and this row's own cell is blank** | collect skips the row, so the status stays **empty** | NA |

**Compare the count of non-empty `alascan_status` values with the row count**, and report
`df["alascan_status"].value_counts(dropna=False)` with any survivor count.

## A filter a caller can write

```python
L = "alascan"            # a leaf run with `-l verification` is L = "alascan_verification"
K = 1                    # the centre to gate on


def apply_filter(df):
    # NA fails every clause, so error rows drop silently: COUNT THE STATUSES TOO.
    ok = df[f"{L}_status"] == "OK"
    # The mapping was checked, i.e. --expect-resname was passed AND matched. BOTH
    # clauses are needed: without the flag centres_resname_ok is NA (nothing was
    # checked), and NaN != centres_n, so this correctly admits nothing.
    mapped = (df[f"{L}_expect_resname"] == "HIS") & (
        df[f"{L}_centres_resname_ok"] == df[f"{L}_centres_n"])
    # The tool's own echo of the expected length: NA on both sides without
    # --expect-binder-len-col, and NaN != NaN, so this admits nothing then.
    right_chain = df[f"{L}_binder_chains_n_res"] == df[f"{L}_expect_binder_len"]
    one_interface = df[f"{L}_if_partners"] == "B_A"
    # The side chain carries interface energy, by more than this design's own noise.
    # 1.0 IS A PLACEHOLDER: take the bar from the batch and record it in the campaign log.
    contributes = df[f"{L}_centre{K}_ddg_mean"].fillna(-1e9) >= 1.0
    # NOT `>= 2 * ddg_sd`: ddg_sd is exactly 0 on a large share of rows (observed, 9 of
    # 22 centres), which would make that clause vacuous where it matters most. Use the
    # empirical floor instead, and get a real error bar from a second --seed.
    above_noise = df[f"{L}_centre{K}_ddg_mean"].fillna(0) >= 0.25
    return df[ok & mapped & right_chain & one_interface & contributes & above_noise]
```

The pH-switch form adds the other two tools' clauses on the same rows:
`hisbond_<leaf>_n_centres_switch_candidate_clean >= 1` (an acceptor-role contact acid would
break) and `propka_<leaf>_centre<K>_pka_free >= 6.0` (it is actually protonated at the
release pH). Those belong to `ph-switch`, not here.

## Invariants a worker can check

Run on the first real leaf, under a `verification` label, with `--keep-poses`. **Checks 1,
2, 3b, 4, 5 and 6 were run on 12 designs of `table1_merged_intall` and held; check 3 was
not run.** The results are recorded against each.

**Real checks:**

1. **`input_dg` against the stored interface energy.** For every OK row,
   `alascan_<leaf>_input_dg` must reproduce that row's `pyrosetta_<label>_if_dG`, at the
   same `pyrosetta_version` and over the same two sides. **There is no
   `pyrosetta_if_partners` column to compare `alascan_if_partners` against** — the bundled
   pyrosetta tool records no spec (see the `pyrosetta` skill), so the two sides must be
   matched by hand: read the `--interface` spec off the pyrosetta leaf's `-l` label or the
   campaign log and check it names the same chain membership as `alascan_if_partners`
   (order is irrelevant, membership is not). **If that spec cannot be established, the
   check cannot be run** — say so rather than reporting agreement. **Judge it in REU from the distribution, not against
   `wt_dg_sd`** — that column is exactly 0 on a large share of rows and the ratio is then
   undefined or infinite. Report the distribution of the difference, never just a pass: a
   **systematic** offset is the finding. **This is the only check tying this tool's REU to
   the campaign's.** *(observed: within **0.03 REU on 9 of 12** designs, median **+0.0026
   REU**, one design at **-0.74 REU** — one separated-repack minimum away, not a mapping
   failure. `wt_dg_sd` was 0.0 on 5 of 12, which is why the ratio form was dropped.)*
2. **The position mapping against two independent tools.** `alascan_centre<k>_resnum` must
   equal `hisbond_<leaf>_centre<k>_resnum` and `propka_<leaf>_centre<k>_resnum` for the same
   design, `alascan_centre<k>_idx1` must equal `hisbond_<leaf>_centre<k>_idx1` (and the
   producer's `atomiumph_centre<k>_idx1`), and the residue read out of the raw PDB at that
   (chain, resnum) must be a histidine. Note the spelling difference: hisbond writes
   `centers_n`, propka and alascan `centres_n`. *(observed: held on **12 of 12** designs.)*
3. **An independent recompute.** From `--keep-poses`' `wt.pdb` and one `centre<k>.pdb`, a
   separate script (its own PyRosetta session, not this tool's code path) must reproduce that
   state's `dG_separated` and hence the ddG, and the six `e_target_*` terms of one centre must
   sum to `e_target_total`. The pose files are the input; agreement of the tool with itself
   proves nothing. **STILL NOT DONE: there is no PyRosetta on the workstation**, so no dG has
   been recomputed by a second code path. Everything resting on the *energies* being the
   right energies currently rests on check 1 (the agreement with the `pyrosetta` leaf) and
   on code review alone. Run it in a container of the tool's own image when the chance comes.
3b. **The poses themselves, with no PyRosetta at all** (the structural invariant: it checks
   what the protocol DID, independently of what it reported). From the same `wt.pdb` and
   `centre1.pdb`: (a) **every backbone atom is identical to the PDB's three decimals EXCEPT
   the mutated residue's own carbonyl `O` and `HA`**, which `MutateResidue` rebuilds from
   ideal internal geometry — **(observed)** across all 22 mutations the rebuilt `O` moved by
   a median of 0.025 A (max 0.088) and `HA` by at most 0.061 A, while that residue's `N`,
   `CA`, `C` and **every backbone atom of every other residue (93,603 comparisons) were
   identical to 0.0000**, and `wt.pdb` equalled the input PDB exactly. So the invariant is
   *"backbone identical except the mutated residue's own `O` and `HA`"*; **(a) as originally
   written — every backbone atom identical — is WRONG and would fail a healthy run.** Any
   displacement of an `N`, `CA` or `C`, or of another residue's backbone, still falsifies the
   premise; (b) the residues carrying **any displaced side-chain atom** are a **subset of the
   repack set**, i.e. nothing outside it moved; (c) recompute the repack set from `wt.pdb`
   alone (residues of either chain with a heavy atom within `--repack-radius` of centre 1's
   side-chain heavy atoms, plus the centres themselves) and it must have **exactly
   `n_repack_res` members**; (d) the residue at (`centre1_chain`, `centre1_resnum`) is a
   **His in `wt.pdb` and an Ala in `centre1.pdb`**. With more than one centre, (c) uses the
   union over all centres' side chains, which is what the tool builds. *(observed: (b), (c)
   and (d) held.)*
4. **Reproducibility.** The same `--seed` twice (a second label, `--force`, and ideally a
   different `--designs-per-task`) must give **byte-identical** columns on every design.
   *(observed: held, including across different task packing — the seed derivation does not
   depend on how designs were binned.)* A different `--seed` is the **error bar, not a
   confirmation of `_sd`**: *(observed: ddG moved by 0.11 REU median, 0.25 max, while
   `ddg_sd` was 0.0 on 9 of 22 centres — so `_sd` understates the spread and the original
   form of this check, "within roughly the reported `_sd`", does not test what it claimed.)*
5. **Counts.** `centres_n` equals the number of positions in `centres_spec`, equals the number
   of `{expr}` islands in `centres_source`, **and equals the centre count of the tool that
   produced the positions** (the last is the non-tautological one).
   `centres_lineage_depth == 0` must mean every column named in `centres_source` is in this
   table's own header. *(observed: held.)*
6. **Repack drift.** Report the distribution of `wt_minus_input` and the count collect printed.
   *(observed: run; the collect count line printed as designed.)*

**Break-it controls**, each under its own `-l`, never `verification`. **(observed: every one
below produced error rows / a refusal, none produced a number.)**

- a position on a residue that is not a His, with `--expect-resname HIS`: every such row must
  be `error: position ... is <RESNAME> ..., not HIS` with every science column NA;
- a wrong `--binder-chains` letter: an error row per design, with `chain_ids_found` filled;
- a position beyond the end of the binder chains: an error row naming the chain length;
- a hydrogen-stripped copy of one relaxed PDB: an error row, not a number;
- a scanned position whose residue is already the `--mutate-to` target: an error row naming
  the position. **It is caught in the WORKER, not at submit** (observed), so
  `--mutate-to HIS` on a His scan costs a full submit and a container per task;
- `--repack-radius 0`, `--nrepeats 0`, `--mutate-to XAA`, `--positions '12,12'`,
  `--positions '0'` and two-letter chain IDs are refused **at submit**, as a `ValueError`
  traceback. **(observed)** Each such refusal still leaves an empty leaf dir (`.meta.json`
  plus an empty `.submissions/`) behind — see the trap above before re-submitting with a
  different `-i`.

**Tautologies** (true by construction; do not report them as checks): the six `e_target_*`
terms summing to `e_target_total` **as computed by this tool** (check 3's independent
recompute is the real version); `centres_reported == min(centres_n, 4)`;
`centres_resname_ok == centres_n` on an OK row **run with `--expect-resname`** (and its NA
on a row run without it); `centre<k>_idx1` equalling the k-th value of `centres_spec`;
`ddg_all_is_single == (centres_n == 1)`; `ddg_cooperativity` being NA when
`centres_n == 1`; `wt_minus_input == wt_dg_mean - input_dg`.

## What it is blind to

- **Protonation.** It removes a neutral side chain. The pKa and the pH-dependent weakening
  are `propka` (`dpka`, `pka_free`, `switch_ph<tag>_all`); whether the contact is of the kind
  acid breaks is `hisbond` (`per_centre_role_target`,
  `n_centres_switch_candidate_clean`).
- **The backbone.** Fixed throughout. A mutation that would let a helix shift, or a loop
  reorder, reads as a cavity that nothing fills.
- **Entropy, water and the unfolded state.** No solvation of the cavity by real water, no
  side-chain entropy gain, no change in binder stability. A residue can be worth a lot here
  and cost nothing in a real K_D.
- **Everything outside the repack radius.** A residue that would reorganise 12 A away is held
  fixed; raise `--repack-radius` to ask, and accept the extra noise.
- **The tautomer, and which nitrogen does what.** PyRosetta canonicalises every histidine to
  `name3` `HIS`, and `centre<k>_resname` shows that; the tautomer is `hisbond`.
- **The rest of the interface — and therefore the BACKGROUND a ddG should be read against.**
  Only the named positions are scanned, so the batch says a designed His carries, say,
  2.87 REU median **(observed)** and says nothing about what a *typical* large interface side
  chain of the same binders carries. Without that background a designed His cannot honestly
  be called a hot spot, only "carrying N REU". The v2 that supplies it is a per-residue
  context scan of every interface residue, and it is **not** this tool: at the observed
  11 s per repack+analyzer pair, a ~40-residue interface is `(40 + 2) x 3 = 126` pairs,
  about **23 min per design** against 2.5 min here — roughly 10x, a fan-out decision and not
  a flag.
- **Whether the pose is right at all.** It scores the coordinates it is given: the pose gate
  is `boltzconf` / `af3conf` and `usalign`, the interface's shape is `cms` and `epitope`, and
  the whole-interface energy is `pyrosetta`'s `if_dG` / `if_sc` / `if_dSASA`.
