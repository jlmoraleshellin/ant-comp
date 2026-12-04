---
name: hbcheck
description: >-
  Did the designed buried H-bond networks SURVIVE into the predicted structure? Takes a structure column plus one repeatable `--network <name>:<position columns>` group of binder positions, and writes per group the residues actually found there, intra-group side-chain polar contacts by a hydrogen-free heavy-atom proxy (`_n_hb_proxy`), relative side-chain burial in the complex AND in the binder alone, and a `<group>_formed` gate. Load before composing an hbcheck run or reading any `_n_hb_proxy`, `_sc_relsasa_*` or `_formed`. Traps: positions are 1-based along the binder chain in FILE ORDER (not auth resnums), `_sc_relsasa_max` is the LEAST buried residue and lower is better (an exposed side chain reads ~0.5-0.7, not 1.0), and a residue-identity mismatch is an error row, not a False.
---

# hbcheck

**Custom tool** (`tools/hbcheck/`, not bundled with prosapia). CPU-only; the manifest
builder forces `gpus_per_task = 0`, so **you never need `-g 0`**. Runs on Modal
(`modal_image.py`: `debian_slim` + `gemmi==0.7.5` + `numpy`) and on vib with no setup —
see *Executors*.

**`action: update`, `-t` required, `-i` required.** One row in, the same row out with
`hbcheck_*` columns added. No child table: "did this design's network survive its own
prediction" is a property of a design that already exists.

> **STATUS: NOT YET VERIFIED.** The tool has been exercised on a synthetic structure
> only. Before any campaign uses its columns it needs `tool-reviewer` on the code and a
> worker run on real data under a `verification` label (`verifying-a-tool`).

## Premise, and when its numbers are meaningless

hbcheck assumes:

- **The design carries named groups of positions that were put there on purpose** — an
  hbdesigner network grafted by hbgraft, a motif, a hand-picked pair — and each group's
  positions arrive as **one integer column per position**, resolved up the lineage.
- **The structure was produced independently of that intent.** The question only means
  something when the structure is a *prediction from sequence* (an `alphafold3_path`, a
  `boltz_path`): the designed complex the networks were grafted onto trivially contains
  them, so scoring it answers "was the graft written correctly", not "did the network
  survive". Nothing stops you pointing `-i` at either; the tool cannot tell.
- **Positions are 1-BASED ORDINALS ALONG `--binder-chain`, IN FILE ORDER** — the
  numbering generators renumber every chain to (1..L). They are **not** author residue
  numbers; `<group>_pos_eq_resnum` and the whole-design `all_pos_eq_resnum` say whether
  the two namespaces coincide in this file. **A non-amino-acid residue anywhere in the
  binder chain is an error row**, not a residue to skip: dropping it would shift every
  later ordinal silently, which is the failure this tool exists to catch. Same refusal
  `hbgraft` makes.
- **The file is the whole complex.** Burial is computed with every non-excluded chain
  present. On a binder-only file every number is still produced and every residue looks
  more exposed than it is in the complex the design is for; `n_occluder_atoms`,
  `n_occluder_atoms_binder` and `chain_ids_found` are what expose that.

**When a premise fails that the tool can see, it writes an `error:` row** — an absent
binder chain, a non-amino-acid residue in the binder chain, a position outside the
chain, a position repeated within a group, an unreadable position, a residue that is
not the expected one, an incomplete side chain at a network position, a binder length
disagreeing with `--expect-binder-len-col`. Error rows keep the echo and the trust
facts and have **every science column NA, never 0**. On a **rerun**, a row that fails
also has every column *this* leaf owns blanked (and no other leaf's — see "Columns
collected"), so a `missing` status can never sit beside an earlier run's numbers.

**Out of scope, deliberately:**

- **whether the network it finds is the network HBDesigner designed.** HBDesigner's
  `hb_score_hb`, `saturation`, `buried_heavy_unsats` and `avg_burial` were computed by
  Rosetta, with hydrogens, on *its own* structure; nothing here is comparable with
  them, and hbcheck re-measures a geometry, not a design score.
- **the binder-target interface and the target** — that is `epitope`, `ifacegeom`,
  `cms`, `dockq`, `pyrosetta --interface`. These networks are *inside* the binder.
- **contacts to anything outside the group**: a network residue bonded to another
  binder residue, to a backbone atom, or to the target is **not counted**. Only side
  chain to side chain, within one group.

## Trust columns — read these before any science column

| Column | Expected | How to read it |
| --- | --- | --- |
| `hbcheck_binder_chain` | the designed binder's letter | Echo of `--binder-chain`. A chain that exists but is the wrong molecule produces plausible numbers on wrong residues; this and the next three are what catch it. |
| `hbcheck_binder_chain_n_res` | the binder's length | Residues of that chain **in file order, all of them**: a water, ion or tabulated ligand in the binder chain is an **error row**, never dropped, because dropping it would shift every later position. **This is what a position indexes into.** Compare it with the binder length you expect. |
| `hbcheck_expect_binder_len` | the same number | Only when `--expect-binder-len-col` was given; a disagreement is an error row, not a column. NA otherwise. |
| `hbcheck_chain_ids_found` | every chain of the complex | File order. The binder chain must be in it or the row errors. |
| `hbcheck_<g>_resnames` / `_seq` | the residues the design pinned | What is **actually** at those positions (`HIS,HIS` / `HH`). The identity check a reader makes by eye. |
| `hbcheck_<g>_expect_seq` / `_seq_match` | the pinned string / `True` | Only when `--expect-seq` named that group. **On an OK row `_seq_match` is `True` or NA — a mismatch is an ERROR ROW**, because the predictor folds the sequence it was given, so a wrong residue means a wrong position mapping. The error row keeps `resnames`, `seq` and `expect_seq`. **On its own this is a WEAK check for a two-residue His/His group**: a shift that happens to land on two other histidines passes it. It is only strong combined with `--expect-binder-len-col` (which fixes the chain) and `all_pos_eq_resnum` (which fixes the numbering) — pass both. |
| `hbcheck_<g>_positions` / `_position_cols` | the positions / their columns | Echo: which columns were resolved and what they resolved to, so a wrong `--network` mapping is visible in the table instead of inferred. |
| `hbcheck_<g>_pos_eq_resnum` | `True` for AF3 output | Position == auth resnum for **every** position of the group. `False` means the chain is not numbered 1..L and anything built from `_resnums` would pin another residue. |
| `hbcheck_all_pos_eq_resnum` | `True` for AF3 output | The same over **every group**, so a filter can gate on the numbering without knowing the run's group names. |
| `hbcheck_all_positions_in_range` | `True` | `False` only on the error row that an out-of-range position produced. |
| `hbcheck_n_positions_checked` | sum of the groups' `n_res` | Cheap arithmetic check that every group was read. |
| `hbcheck_n_occluder_atoms` / `hbcheck_n_occluder_atoms_binder` | all non-excluded heavy atoms of the file / of the binder chain | What occluded in each of the two burial calculations. **If the two are close, the file is not a complex** and `sc_relsasa_max` *is* `sc_relsasa_binder_only`. Their difference is **every non-binder chain's** non-excluded heavy atoms — the target *and* any other chain, ligand or cofactor the file carries, not the target alone. |
| `hbcheck_n_atoms_excluded` / `hbcheck_excluded_resnames` | 0 / `DOD,HOH,WAT` | Atoms removed by `--exclude-resnames`. Non-zero means the file held a water/ligand and it did **not** count towards burial. |
| `hbcheck_structure_has_hydrogens` | `False` for AF3/Boltz | **Changes no number** — hydrogens are dropped from the contacts and from the SASA either way. It tells you whether the hydrogen-free proxy was used on a file that could in principle have supported more. |
| `hbcheck_min_hb_dist`, `_max_hb_dist`, `_max_angle`, `_max_sc_relsasa` | the run's cutoffs | A count or a gate is comparable only with another at the same four. Two leaves with different cutoffs must not be pooled — and **changing any cutoff needs `--force` or a fresh `-l`**, because a plain rerun skips the already-`OK` rows and would leave one leaf holding two cutoff regimes. The same goes for renaming a `--network` group. |

## The question, and the threshold that belongs to it

Three different gates live in this tool and they must not be collapsed:

- **"did the pair touch?"** → `<g>_n_hb_proxy >= 1` (or `<g>_n_res_pairs_hb_proxy >= 1`,
  which is the honest number when a bifurcated contact inflates the atom-pair count).
  A real intra-network hydrogen bond sits at `<g>_min_dist` ≈ 2.6–3.2 Å.
- **"is it buried?"** → `<g>_sc_relsasa_max <= --max-sc-relsasa`. **LOWER IS MORE
  BURIED**, and `_max` is the group's **least** buried residue. **The scale is not
  0–1 in practice:** the normaliser is the same side chain *in isolation*, and a side
  chain on the surface of a folded chain is already occluded by its own neighbours, so
  a fully solvent-exposed one measures about **0.5–0.7** and only a free residue could
  reach 1.0. The two anchors measured so far, on a **synthetic** probe: **0.007** for a
  residue packed inside a shell, **0.63** for one sticking into solvent. The default
  0.25 is a convention, **not a calibration** — no bar has been measured against this
  implementation on real data, so read the distribution of `<g>_sc_relsasa_max` on the
  first real leaf before trusting it.
- **"buried in the BINDER, or buried by the rest of the file?"** →
  `<g>_sc_relsasa_binder_only`. A network in the binder's own core is low in both
  burial columns; one that drifted to the binder-target interface is low in
  `_sc_relsasa_max` and **high** here, and would otherwise read `buried = True`
  exactly like a core network. Reported, **never gated on** — `_buried` uses the
  all-chains value alone, so this is the column you add to your own filter when the
  campaign wants a *core* network. **It has no measured anchor at all**: every number
  this skill puts on it (0.30 in the filter below, ~0.4 in trap 8) is a **placeholder**
  until the first real leaf. The distribution to read is `_sc_relsasa_binder_only`
  **beside** `_sc_relsasa_max` on the same designs — the gap between them is the part
  of the burial the non-binder chains are doing — and the bar belongs to the campaign,
  not to this document.

`<g>_formed` is the AND of the first two, and it is a **convenience over the raw
numbers**: it bakes in this run's cutoffs, knows nothing about the binder-only burial,
and says nothing about whether the network is the designed one.

## Invocation and flags

```bash
sapia run hbcheck <run_dir> -t table5 -i alphafold3_path \
  --binder-chain D \
  --network hh:hbgraft_fix18,hbgraft_fix19 \
  --network hr:hbgraft_fix20,hbgraft_fix21 \
  --expect-seq hh:hbgraft_hh_seq --expect-seq hr:hbgraft_hr_seq \
  --expect-binder-len-col atomium_sequence
sapia collect hbcheck <run_dir> -t table5
```

`--expect-binder-len-col` takes **either** an integer length **or** a plain one-letter
sequence whose length is used — `atomium_sequence` is the column that exists on an
atomium table. **Pass both checks.** With neither, the submit prints
`*** POSITION MAPPING UNVERIFIED for all N design(s) ***` and nothing stops a constant
offset producing plausible numbers on the wrong residues with status `OK`.

| Flag | Default | Meaning |
| --- | --- | --- |
| `-i/--input-column` | **none — required** | The structure to read. `default_input_column` is the `"not applicable"` sentinel, so a missing `-i` raises at submit instead of scoring the wrong file. Resolved up the lineage. |
| `--binder-chain` | **none — required** | Exactly one chain ID. No default: which letter the binder gets depends on the chain order handed to the predictor. |
| `--network NAME:COL,COL[,...]` | **none — required, repeatable** | One group: a name plus **one integer column per position**, ≥2 columns. The column order is the order every per-group cell is written in and the order `--expect-seq` is compared against. The name becomes part of every column of that group; it must match `[a-z][a-z0-9_]{0,15}` and a collision with a fixed column name is refused at submit. |
| `--expect-seq NAME:COLUMN` | **none — not checked, repeatable** | Expected residues per group: one-letter (`HH`) or comma-joined three-letter (`HIS,HIS`). **Pass it whenever the column exists.** A mismatch is an error row. Weak on its own for a His/His pair (a shift onto two other histidines passes) — combine with the length check. Naming an undeclared group is refused at submit. A cell containing `|`, `;`, tab or newline — the characters that separate fields in the task file — makes that design an **error row**; it is never rewritten, because stripping the separator would invent a different, equally valid expectation (`H\|H` → `HH`). The submit prints which cell and why. |
| `--expect-binder-len-col` | none | Table column with the expected binder length — an integer **or** a plain one-letter sequence (`atomium_sequence`), whose length is used. A disagreement is an error row. The check that catches a chain letter which exists but is the wrong molecule. Like the `--expect-seq` cell, a value containing `|`, `;`, tab or newline makes the design an **error row** rather than being rewritten (`MKV\|AGH` would otherwise become a plausible length of 6); **both** free-text cells get the same treatment, and in both an empty cell after that check is an error too, never a silently skipped check. |
| `--min-hb-dist` | `2.4` | Below this a pair is a **clash**, not a bond: it counts in neither count and lands in `<g>_n_too_close`. `<g>_min_dist` stays the unconditional minimum. |
| `--max-hb-dist` | `3.5` | The usual N/O···N/O donor-acceptor bar. |
| `--max-angle` | `90.0` | Applied **at both atoms**: the angle between the direction that atom's hydrogen/lone pair points (the negated sum of unit vectors to its bonded heavy-atom antecedents — the external ring bisector for a ring N) and the vector to the partner. 90° = "the partner is in the hemisphere the free valences point into". `180` makes it a pure distance test. |
| `--max-sc-relsasa` | `0.25` | The `<g>_buried` gate, on the all-chains value. **A convention, not a calibration**, and the scale tops out near 0.5–0.7 for an exposed side chain, not 1.0 (see above). |
| `--exclude-resnames` | `HOH,DOD,WAT` | Residue names removed from the **burial environment** (they occlude nothing). Add a ligand that should not count as burial; `none` keeps every atom. Hydrogens are always dropped regardless. A group residue whose own name is listed is an error row. |
| `--designs-per-task` | `20` | Designs per array task. The work is a fraction of a second per design. |
| `-l/--dir-label` | empty | Use it to score two structure columns (the designed complex and its prediction) onto one table: the columns become `hbcheck_<label>_*`. |

Resources: `#SBATCH` 1 CPU, 4 G, 30 min; Modal `RESOURCES = {"cpu": 1, "memory": "4G",
"timeout": "00:30:00"}`.

**Executors.** Modal: ready (the image builds on first run). **vib: ready too** — `tools/`
syncs automatically and the task script calls `sapia_activate_workspace`, so it runs in the env `sapia` was submitted from (the workspace venv on vib, the image on Modal), so it needs **no `[activation]` entry in `prosapia.toml` and no activation script at all**; the
workspace venv already carries `gemmi` and `numpy`. (Before the 2026-12-04 pin bump this
tool had no activation entry and every vib task died at activation.) It has still never
been run on either executor: see the verification note above.

## Traps, with their signatures

1. **A position column that is a resnum, not an ordinal.** Signature: `_pos_eq_resnum`
   is `False` and `_resnames` are not what you pinned — or, worse, `_seq_match` errors
   the row. hbgraft's `fix1..fixN` are already 1-based-within-chain ordinals; a hotspot
   list copied from a PDB viewer is not.
2. **`fix<k>` numbering is positional, not semantic.** hbgraft writes `fixed_idx` as
   *motif, then the `--a-tag` network, then the `--b-tag` one*, each in its own
   `<tag>_positions` order. With a 17-residue motif the `hh` pair is `fix18,fix19` —
   **if the motif size changes, every index shifts.** Check `hbgraft_n_fixed` and
   `hbgraft_fixed_residues` before writing the `--network` flags; the `--expect-seq`
   check is what turns a shifted index into an error instead of a plausible number.
3. **A blank own-cell input column is skipped at collect.** The run submits it anyway
   (it lands as `error: could not resolve ...`), but `filter_ready` drops it from the
   collect's ready set, so its `hbcheck_status` stays **empty**. Signature: non-empty
   statuses are fewer than the row count. Compare the two.
4. **`<g>_hb_proxy` is empty when `n_hb_proxy` is 0** and therefore reads as NA in the
   table. **Read the count, not the cell**, to decide whether a contact exists.
5. **`_sc_relsasa_max` is the worst case, not the best.** Higher = more exposed, and
   `_max` is the least buried residue. Filtering `>= 0.25` keeps the *exposed* designs.
6. **A clash counts nowhere.** A pair under `--min-hb-dist` is in neither `_n_hb_proxy`
   nor `_n_contacts_geom`. Signature: `_n_too_close >= 1` with `_min_dist` below 2.4
   while `_n_hb_proxy` is 0 — the network collapsed onto itself, which is not the same
   failure as "the residues drifted apart".
7. **Two leaves at different cutoffs are not comparable, and one leaf can hold both.**
   A rerun with a changed cutoff or a renamed group **skips the already-`OK` rows**
   unless you pass `--force` (or a fresh `-l`), leaving two regimes side by side under
   one column name. The cutoffs are echoed as columns for exactly this reason.
8. **A buried network that is buried by the TARGET.** Signature: `_sc_relsasa_max` well
   under the threshold while `_sc_relsasa_binder_only` is high (≳0.4 — **a placeholder,
   not a measured bar**; see above). The network left the binder's core and sits in the
   interface; `_formed` is still `True`, because the gate uses the all-chains value.
9. **Sulfur is invisible.** A network built on CYS SG or MET SD gets `n_hb_proxy = 0`
   and `min_dist` NA (no polar atom pair) even if the geometry is perfect. Out of
   scope, by construction.
10. **A group of one position is refused at submit**, because its `_n_hb_proxy` would
    be 0 and its `_formed` `False` by construction. So is a group whose two columns
    resolve to the **same** position, and a group name that would collide with a fixed
    column.
11. **One mistyped `--network` column is refused at submit**, per column, not per
    group: `hbcheck resolved no position at all from column 'fix99' (group 'hr')`. A
    column that resolves for *some* designs still produces error rows for the rest, and
    the submit prints the count.
12. **A water or ligand inside the binder chain errors the row** rather than being
    dropped: `holds 1 non-amino-acid residue(s) (HOH500)`. Dropping it would shift every
    later position. Give the predictor's binder chain, not a merged one.
13. **A list-shaped expectation cell errors its design.** Signature, at submit:
    `<design>: <column> holds 'H|H', which contains '|' -- the characters that separate
    fields in the task file. The cell is REFUSED rather than rewritten ...`, and the row
    collects as `error: ... resolves nowhere`. `--expect-seq` wants one group's residues
    (`HH`, or `HIS,HIS`), not a `|`/`;`-joined list of several groups'.

## Columns collected

Leaf-prefixed `hbcheck_` (or `hbcheck_<label>_`). `<g>` is a `--network` name, so with
`--network hh:... --network hr:...` the table carries `hbcheck_hh_n_hb_proxy`,
`hbcheck_hr_n_hb_proxy`, and so on.

**Naming convention, one rule throughout:** lower case, snake case; a per-group column
is `<group>_<quantity>` and a whole-design column has no group part; counts start with
`n_`; distances are ångström and angles degrees; an aggregate's statistic is the **last**
word (`sc_relsasa_mean`, `sc_relsasa_max`). The three irregularities: `_sc_relsasa_max`
is the **least buried** residue (so "max" is the worst case); `_sc_relsasa_binder_only`
carries its **environment** where the others carry a statistic, and it too is a
**maximum**; and `_min_dist` is an **unconditional** minimum (so a value under
`min_hb_dist` is a clash counted in no count).

**Why `hb_proxy` and not `hbond`:** a 3.5 Å window plus a 90° hemisphere at each end,
on a structure with no hydrogens, is a *polar contact consistent with* a hydrogen bond.
The names say what was measured.

**On a rerun, every column this leaf owns is rewritten or blanked** — including the
columns of a group that `--network` no longer names — so a `missing` or `error:` status
can never sit beside an earlier run's numbers. **No other leaf's columns are touched**:
the blank set is derived from this tool's own column names crossed with the group names
this leaf itself recorded, not from "everything after the prefix", because the
unlabelled leaf's prefix is a strict prefix of every `-l` leaf's columns. A collect on
`hbcheck` therefore leaves `hbcheck_verification_*` exactly as it was — which
invariant 7 checks.

### Trust and echo (survive on error rows)

| Column | Sign / direction | How to read it |
| --- | --- | --- |
| `status` | — | `OK` is the only proof of success. `error: ...`, or `missing` when the design has no TSV. |
| `path` | — | The structure that was measured. Empty on an error row. |
| `binder_chain`, `input_column`, `groups`, `n_groups` | — | Echo of the question. `groups` is what names every other column. |
| `chain_ids_found` | — | Every chain ID, file order. |
| `structure_has_hydrogens` | — | `True`/`False`. Changes no number (see trust table). |
| `binder_chain_n_res` | — | Residues of the binder chain, file order. A non-amino-acid residue in that chain is an error row, never dropped. |
| `expect_binder_len` | — | NA unless `--expect-binder-len-col`. |
| `n_positions_checked` | — | Positions read across all groups. |
| `all_positions_in_range` | `True` wanted | `False` only on the out-of-range error row; **NA** on any error row that failed before the positions were read. |
| `all_pos_eq_resnum` | `True` expected for AF3 | Every group's `_pos_eq_resnum` at once — gate on this when you do not want to name the groups. **NA on an error row**: it is only written once every group's positions have been read, so `!= True` is not the same as `False`. |
| `excluded_resnames`, `n_atoms_excluded`, `n_occluder_atoms`, `n_occluder_atoms_binder` | `n_atoms_excluded` 0 expected | The two burial environments: what was dropped, what occluded in the complex, and how much of that was the binder chain. |
| `min_hb_dist`, `max_hb_dist`, `max_angle`, `max_sc_relsasa` | — | The run's cutoffs, Å / Å / degrees / fraction. |
| `<g>_position_cols`, `<g>_positions`, `<g>_n_res` | — | Where the group came from and what it resolved to. |
| `<g>_resnames`, `<g>_seq` | — | The residues **found**, three-letter and one-letter, in column order. |
| `<g>_expect_col`, `<g>_expect_seq`, `<g>_seq_match` | `True` wanted | NA when `--expect-seq` did not name the group. A mismatch is an error row, so on an OK row `_seq_match` is `True` or NA. |
| `<g>_resnums` | — | Author residue numbers of the same residues; `NA` per position the file gave no integer for. |
| `<g>_pos_eq_resnum` | `True` expected for AF3 | Position == resnum for every position of the group. |

### Science (NA on every error and missing row)

| Column | Sign / direction | How to read it |
| --- | --- | --- |
| `<g>_n_hb_proxy` | **higher is better**, ≥1 is the gate | Qualifying intra-group side-chain **polar contacts**, counted as **ATOM pairs** between two different residues of the group. A heavy-atom proxy: distance window + a hemisphere test at each end, **no donor assigned**, no hydrogen seen. Not a hydrogen-bond count. |
| `<g>_n_contacts_geom` | higher = looser | The same count **before** the chemistry filter (a donor-only/donor-only or acceptor-only/acceptor-only pair is refused from `n_hb_proxy`). Always ≥ `n_hb_proxy`; the gap is what the chemistry refused. |
| `<g>_n_res_pairs_hb_proxy` | higher is better | Distinct **residue** pairs with ≥1 qualifying contact. 0 or 1 for a two-residue network; the honest "did the pair touch" when a bifurcated contact inflates `n_hb_proxy`. |
| `<g>_n_too_close` | **0 wanted** | Atom pairs under `min_hb_dist` — a clash the predictor produced, counted in neither count above. |
| `<g>_min_dist` | Å, **unconditional**; 2.6–3.2 is a bond | Closest approach between polar side-chain heavy atoms of two different group residues, ignoring the window — so a clash is visible here and nowhere else. NA when the group holds no pair of polar side-chain atoms at all. |
| `<g>_min_dist_pair` | — | Which pair achieved it: `<pos>:<RESNAME>:<ATOM>-<pos>:<RESNAME>:<ATOM>`. NA with `min_dist`. |
| `<g>_hb_proxy` | — | Every qualifying contact, `;`-joined: `<pos>:<RES>:<ATOM>-<pos>:<RES>:<ATOM>=<dist>/<angle at the first atom>/<angle at the second>`. **NA when `n_hb_proxy` is 0.** |
| `<g>_sc_sasa_max` | Å², **higher = more exposed** | Largest side-chain SASA over the group's residues, with every non-excluded chain present. Absolute area. NA when no residue of the group has a side chain. |
| `<g>_sc_relsasa_mean`, `<g>_sc_relsasa_max` | **lower is more buried**; ~0.5–0.7 is fully exposed, not 1.0 | That side-chain SASA divided, per residue, by the same residue's side-chain SASA with **only its own atoms** present (same coordinates, same rotamer, its own backbone still occluding): the fraction of its own accessible surface that survives in the complex. `_max` is the **least buried** residue and is what the gate uses. **Both aggregate over only the residues that HAVE a side chain** — a glycine is counted in `_n_res_no_sc`, never averaged in as a 0. NA when no residue of the group has a side chain. Measured anchors (synthetic): 0.007 packed, 0.63 solvent-exposed. |
| `<g>_sc_relsasa_binder_only` | same scale, **lower is more buried**; ≥ `_sc_relsasa_max` | The same ratio with **only the binder chain** occluding, again the **maximum** over the group's residues. Low here **and** in `_sc_relsasa_max` = buried in the binder's own fold, which is what the campaign designed. High here with a low `_sc_relsasa_max` = the network is buried by the other chains, not by the binder. **Reported, never gated on, and with no measured anchor yet** — any threshold in this skill is a placeholder. **The two maxima need not be the same residue**, so `_sc_relsasa_binder_only - _sc_relsasa_max` is a difference between two possibly different residues and is not a per-residue quantity; the per-residue pairing is `per_res_sasa`'s second and third fields. |
| `<g>_per_res_sasa` | — | Per residue: `<pos>:<RESNAME>=<absolute Å²>/<relative>/<relative, binder alone>`; `NA/NA/NA` for a residue with no side chain. |
| `<g>_n_res_no_sc` | **0 wanted** | Residues of the group with no side-chain heavy atom (a glycine). Any other value makes `_buried` `False` — fail-closed: a glycine cannot hold a designed network. |
| `<g>_buried` | `True` wanted | **Gate:** every residue's relative side-chain SASA ≤ `max_sc_relsasa` **and** no residue without a side chain. Depends on the run's threshold. |
| `<g>_formed` | `True` wanted | **Gate, the filter column:** `n_hb_proxy >= 1 AND buried`. Blind to `_sc_relsasa_binder_only`. Not evidence the network is the designed one. |
| `n_groups_formed` | higher is better, 0..`n_groups` | How many groups' `_formed` is `True`. |
| `all_formed` | `True` wanted | Every group formed. The one-column form of the campaign question. |

**Booleans with NA are object dtype** in pandas: compare with `== True`, never
`.astype(bool)` (`bool("False")` is `True`).

**Raw output on disk:** `<run_dir>/<table>/hbcheck[_<label>]/<design>.tsv`, one row per
design with exactly these columns plus `name`/`status`/`path`; the per-task
sub-manifests live under `hbcheck_tasks/`.

## A filter a caller writes

The campaign question — *both designed networks still form, and both are buried* —
written against these columns (`-f` module):

```python
def apply_filter(df):
    return df[
        (df["hbcheck_status"] == "OK")
        & (df["hbcheck_hh_formed"] == True)
        & (df["hbcheck_hr_formed"] == True)
    ]
```

The same thing without the baked-in thresholds, which is what to use once the first
real leaf has shown the burial distribution — and with the two additions the gate
columns cannot express: a network buried in the **binder's own core** rather than by
the target, and no glycine at a network position:

```python
def apply_filter(df):
    return df[
        (df["hbcheck_status"] == "OK")
        & (df["hbcheck_all_pos_eq_resnum"] == True)
        & (df["hbcheck_hh_n_res_pairs_hb_proxy"] >= 1)
        & (df["hbcheck_hr_n_res_pairs_hb_proxy"] >= 1)
        & (df["hbcheck_hh_sc_relsasa_max"] <= 0.15)
        & (df["hbcheck_hr_sc_relsasa_max"] <= 0.15)
        & (df["hbcheck_hh_sc_relsasa_binder_only"] <= 0.30)
        & (df["hbcheck_hr_sc_relsasa_binder_only"] <= 0.30)
        & (df["hbcheck_hh_n_res_no_sc"] == 0)
        & (df["hbcheck_hr_n_res_no_sc"] == 0)
        & (df["hbcheck_hh_n_too_close"] == 0)
        & (df["hbcheck_hr_n_too_close"] == 0)
    ]
```

## Invariants a worker can check on the first real leaf

Real checks (each uses evidence from outside the number it tests):

0. **THE HEADLINE CHECK — route the burial arithmetic through a different input.**
   Take one design, strip it to its binder chain with `chainsel`, and re-run hbcheck on
   that file under a throwaway label with **the same flags**. Require, on that design:
   the stripped run's `<g>_sc_relsasa_max` **equals** the full run's
   `<g>_sc_relsasa_binder_only` to **0.001**, and the stripped run's
   `n_occluder_atoms` **equals** the full run's `n_occluder_atoms_binder` **exactly**.
   The same quantity then has two independent derivations — one from the two-environment
   code path inside one task, one from a genuinely binder-only file. (Monotonicity,
   `_sc_relsasa_binder_only >= _sc_relsasa_max`, is true by construction and proves
   nothing.)
1. **`hbcheck_binder_chain_n_res` equals the binder length from the parent table**
   (the length of `atomium_sequence`). Independent source.
2. **`hbcheck_<g>_seq` equals `hbgraft_<tag>_seq`** on the ancestor row — and if it
   does, pass `--expect-seq` so the next run turns the agreement into a gate.
3. **Reproduce one `<g>_min_dist` by hand**: open the structure, measure the two atoms
   `<g>_min_dist_pair` names. It should match to 0.01 Å.
4. **`hbcheck_n_occluder_atoms` matches the file's heavy-atom count** (`grep -c '^ATOM'`
   minus hydrogens minus `n_atoms_excluded`), and `n_occluder_atoms_binder` matches the
   binder chain's alone. Catches a burial computed on part of the complex.
5. **Deliberately bad inputs must error**, each with every science column NA — not a
   number:
   - `--binder-chain` set to a target chain, or `--expect-seq` pointing at a column
     that disagrees (→ the mismatch error, with `_resnames` still readable);
   - a **water inserted into the binder chain** of a copied structure (→ `holds 1
     non-amino-acid residue(s) ...`, never a silently shifted position);
   - a group whose **two columns resolve to the same integer** (→ `position(s) N
     appear twice`).
6. **A rerun that fails must not keep the old numbers**: collect once, then delete one
   design's `<design>.tsv` and re-collect with `--force`. That row must become
   `missing` with **every** `hbcheck_*` science column NA, not with the previous run's
   values beside the new status.
7. **A verification leaf must survive the campaign run that follows it.** Snapshot the
   table's `hbcheck_<label>_*` columns (or the whole `<table>.tsv`) after the
   verification collect; run and collect the **unlabelled** leaf; require those columns
   — `hbcheck_<label>_status` first — to be **byte-identical** afterwards. The
   unlabelled leaf's prefix is a strict prefix of the labelled one's columns, so this
   is the regression check for the blanking logic, and `verifying-a-tool` requires it
   of every pre-existing column anyway.

Tautologies, **not** evidence: `n_positions_checked` equalling the sum of the groups'
`n_res` (both come from the same parse); `n_hb_proxy <= n_contacts_geom` (true by
construction); `_sc_relsasa_binder_only >= _sc_relsasa_max` (true by construction);
`_formed` agreeing with `_n_hb_proxy` and `_buried` (it is their AND).

## What it is blind to

- **Whether this is the designed network.** It re-measures geometry. HBDesigner's own
  scores are on its own structure, with hydrogens, and are not comparable — there is no
  column here that says "the design's intent was met", only "a buried intra-group polar
  contact exists at these cutoffs".
- **Real hydrogen-bond geometry.** No H···A distance and no D–H···A angle exist in a
  hydrogen-free model, and neither atom is assigned as the donor, so a geometrically
  qualifying pair may be chemically impossible in the real tautomer. **That is why the
  columns are named `_hb_proxy`.** For the donor/acceptor reading of a **histidine**
  contact (and the pH consequences) use `hisbond`, which reads the tautomer when
  hydrogens are present.
- **Everything outside the group**: a network residue bonded to another binder residue,
  to a backbone atom, or to the target is invisible here. Interface hydrogen bonds are
  `pyrosetta --interface` (`if_hbonds`) and `hisbond`.
- **Whether the network moved.** `_sc_relsasa_binder_only` tells you the burial is the
  binder's own doing, not *where* on the binder the network sits. Nothing here compares
  the predicted positions with the designed structure — that is `usalign` on the binder
  chain, and `hbgraft`'s own `min_cb_*` on the design side.
- **Unsatisfied buried polars.** A buried network with one bond and three stranded
  donors scores the same `_formed` as a saturated one. `pyrosetta`'s `if_delta_unsat` /
  `buried_unsat` is the closest available answer, and it is interface-wide.
- **Energy, packing and strain.** `<g>_buried` is geometric burial, not a solvation
  term; nothing here is repacked or relaxed (`pyrosetta`).
- **The predictor's confidence at those residues.** A network can be "formed" in a
  structure the model had no confidence in — read `af3conf` / `boltzconf` and the
  per-residue pLDDT alongside.
- **Sulfur, and non-standard residues.** CYS SG / MET SD are not polar partners here,
  and a residue absent from the side-chain table contributes no atoms (its burial is
  still measured).
- **The target, the pose, the interface.** `epitope`, `ifacegeom`, `cms`, `dockq`.
