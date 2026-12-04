---
name: hbgraft
description: >-
  Can TWO independently designed H-bond networks (one per hbdesigner leaf) plus a pinned motif live on the SAME rfd3 backbone? Pairs every OK network of leaf A with every OK network of leaf B, writes the grafted poly-glycine complex with all three groups in place, and mints a child row per pair carrying their Cbeta separations and one `fixed_positions` / `fix1..fixN` hand-off. Load before composing an hbgraft run or reading any `min_cb_*`. Traps: it sets NO separation threshold (that is your `-f`), `--a-tag`/`--b-tag` rename every column, and a `skip:` row reads ~0 A by construction.
---

# hbgraft

**Custom tool** (`tools/hbgraft/`, not bundled with prosapia). CPU-only; the manifest
builder forces `gpus_per_task = 0`, so **you never need `-g 0`** — passing it anyway is
harmless and changes nothing (measured: a run with `-g 0` produced a task spec of
cpu 2, memory 8192, timeout 3600, identical to a run without it).

**`action: create`, `-t` required.** One task per **backbone** (never per pair); one
child row per **pair**, named `<backbone>_g<hash8>` (a hash of the pair's two source
rows, so a rerun reproduces it — gotcha 12), with `parent_name` = the A-side
network's row and the B-side row in a column. `<backbone>_g0` is a **failure record for
the whole backbone**, not a design — the `_hb0` convention from hbdesigner.

## Premise, and when its numbers are meaningless

hbgraft assumes, and **checks**, all of this:

- **Two hbdesigner leaves designed networks onto the same binder.** A network is a
  `(row, leaf)` pair, not a row: one `table2` row can hold an OK network under several
  leaves at once, and each contributes independently.
- **The network files and the reference complex's binder chain are the same chain** —
  same residue count, same residue numbers, and an all-CA fit within `--max-fit-rmsd`.
  **Sequence identity is never compared**: numbering and that fit RMSD are the whole of
  what tells two same-length designs apart, which is why the flag is required and has
  no default. They need not be in the same **frame**:
  HBDesigner keeps its input's coordinates, and that input was typically a *prediction*
  of the backbone, tens of angstroms away. The all-CA superposition is the tool's job.
- **The reference complex's binder chain is numbered 1..L.** Position lists here are
  1-based *indices*; only on 1..L numbering are index and residue number the same
  thing. Any other numbering is an **error for that backbone**, never a silent offset.
- **The `--backbone-column` file is an exact extract of that binder chain.** This is the
  only evidence that `--complex-columns` picked the right reference structure, and it is
  measured without superposing anything (`bb_vs_complex_maxdev`).
- **The motif position list belongs to the binder chain.** `--motif-chain-column` is how
  you make the tool verify that rather than assume it.

**When the premise does not hold, it does not return a number** — it writes an
`error:` row with the reason and no path. That is deliberate and it is the difference
between this tool and a script: there is no input for which it quietly reports a
plausible separation computed on a wrong mapping.

Out of scope, by construction:

- it **designs nothing** and **repacks nothing**. Every sidechain is a rigid copy;
- it **judges nothing**. There is no separation threshold flag and no distance gate:
  every non-overlapping pair is grafted and measured, and the cut is your `-f` filter;
- it cannot say whether the two networks are chemically compatible, whether either is
  still *satisfied* on this backbone, or whether the grafted sidechains clash with a
  sequence that does not exist yet;
- it cannot rescue a network designed on a different backbone — there is no alignment
  step and **no sequence comparison**: the numbering must already agree and the all-CA
  fit must pass `--max-fit-rmsd`.

## Trust columns — read these before any `min_cb_*`

| Column | Expected | How to read it |
| --- | --- | --- |
| `bb_vs_complex_maxdev` | **0.000** | Largest CA deviation between the `--backbone-column` binder and the chosen complex's binder chain, with **no superposition**. The proof that `--complex-columns` picked the complex these networks belong to. Above `--max-backbone-dev` (0.01) the backbone is an error row. |
| `<a>_fit_rmsd`, `<b>_fit_rmsd` | a few Å, and **similar to each other** | All-CA RMSD of the network file onto the reference binder chain. This is the **identity** check — same length and same numbering is *not* the same backbone — and it is **gated by the required `--max-fit-rmsd`**: above it the network becomes an error row with this column still filled, so the distribution stays readable. A few Å is normal when the network was designed on a *prediction* of this backbone. It says nothing about the local site. |
| `<a>_local_bb_rmsd`, `<b>_local_bb_rmsd` | small | N/CA/C RMSD over a ±3-residue window around each network residue, **each window superposed on its own**, worst of the network's residues. A sidechain hangs off *its own* residue, so this — not the global fit — says whether the local backbone is the same shape at all. Frame-independent, and blind to a hinge elsewhere in the chain. **It averages ~21 atoms**, so one twisted central residue is diluted by its six neighbours: read it alongside `internal_dd`/`sc_dd`, which are the gates. The window is sequence-contiguous and may contain the partner network residue or motif residues — harmless, only N/CA/C enter it. |
| `<a>_local_window`, `<b>_local_window` | 7, or fewer at a terminus | Residues in the window that produced that worst value (±3 clamped at the chain ends). A 4 means the site is at a terminus and the comparison saw half the context. |
| `<a>_site_disp_global`, `<b>_site_disp_global` | anything; **not a gate** | How far the network site lands from its reference position under the **global** fit, before re-anchoring. **Provenance only: it does not affect one grafted coordinate**, because every sidechain is placed by its own residue's N/CA/C fit. A hinge between two rigid halves inflates it while the graft is identical. **Do not filter on it** — that discards good grafts and keeps bad ones. Use `local_bb_rmsd`. |
| `<a>_anchor_fit_max`, `<b>_anchor_fit_max` | ~0.00–0.05 Å (measured 0.02 on real data) | **A max of RMS values, not a max atom residual:** for each network residue, the N/CA/C fit that places its sidechain leaves a residual, that residual is taken as an **RMS over the residue's 3 atoms**, and the column is the **maximum over the network's residues** of those RMS values. So the worst *single atom* can be larger than the column — measured 0.0241 Å on a residue whose column read 0.0204. It is the size of the disagreement between the two files' backbone triangles, and therefore the source of the ~1° chi shift in gotcha 9b. Two real residues' triangles are near-congruent, so a large value means the two files disagree about the residue itself. |
| `<a>_internal_dd`, `<b>_internal_dd` | **exactly 0.0 for an unchanged backbone**; near 0 is good | (reference virtual CB–CB separation) − (the network file's **own virtual** CB–CB separation), signed, for the worst-changing pair **over all the network's residue pairs** (NA for a one-residue network). Virtual CB on *both* sides, each built from that file's own N/CA/C, so there is no constant offset: a backbone that did not change reads 0.0000 (verified to 6e-15). A large magnitude means the two residues no longer sit the distance apart the network was designed at. **One of the two gates on whether the H-bond survives the transfer.** |
| `<a>_sc_dd`, `<b>_sc_dd` | near 0 Å | The same comparison one level closer to the chemistry: change in the **closest sidechain heavy-atom approach**, (as grafted) − (in its own file), signed, again the worst-changing pair **over all the network's residue pairs** — a 2-residue network (the usual case) has exactly one pair, a larger one is not reduced to its first two. That approach *is* the designed hydrogen-bond separation, so this is how many Å the transfer moved it. NA for a one-residue network. **The other gate.** |
| `graft_abc_maxdev`, `graft_chaind_ca_maxdev` | **0.0000** | The written file **re-read from disk** vs its sources: non-binder chains, and the binder chain's CA. Above `--max-copy-dev` (0.001) the row becomes an error with no path, so a non-zero value never reaches the table. Exactly 0.0000 for a PDB reference complex; a mmCIF one can show up to 5e-4, because the graft is written as PDB and PDB coordinates are fixed-point with 3 decimals. That also bounds where the complex may sit: the field is 8 characters wide, so a coordinate outside ±9999.999 Å cannot be written and comes back as a verification error, not a silent truncation. |
| `n_pos_overlap`, `overlap_positions` | 0 on every `OK` row | Positions shared by any two of the three groups. **Read it before any `min_*`**: an overlapping pair is a `skip:` row whose `min_cb_*` is ~0 *by construction*, not because the groups are close. |
| `motif_seq`, `n_motif_sc_atoms` | the real motif, >0 | The motif residues **as the reference complex holds them**, in motif order. All `G` and `0` means the complex carries no motif sidechains: `min_heavy_*_motif` is then NA (a `note` says so) and only the `min_cb_*` columns mean anything. |
| `<a>_n_sc_atoms`, `<b>_n_sc_atoms` | ~6 (His) / ~7 (Arg) | Sidechain atoms (CB inclusive) each network contributes. NA on a row whose network file was refused. |

**Why trust columns are not optional here:** rfd3 renumbers every output chain from 1,
hbdesigner reports its network in *PDB numbering* but its `fixed_positions` in
*1-based-within-chain* positions, and the network files arrive in a different frame from
the structure they are grafted into. Three numbering conventions and two frames meet in
this tool, and every one of them produces plausible coordinates when wrong.

## The question it answers, and the threshold that belongs to it

> *Can these two networks and the motif be designed into one sequence without touching
> each other?*

Three independent requirements. The tool measures all three and sets **none** of the
thresholds: every number below is a property of your campaign, chosen after reading the
distribution over the OK rows and recorded in the campaign log.

1. **No position collision** — `n_pos_overlap == 0`. This one is absolute and is the
   tool's own: an overlapping pair cannot be grafted at all and comes back as a
   `skip:` row.
2. **Enough separation between the groups** — `min_cb_hh_hr`, `min_cb_hh_motif`,
   `min_cb_hr_motif`. Read the distribution of `min_cb_all`, then pick `T`. (A figure
   of ~8 Å has been used elsewhere for "two networks that do not share an
   environment"; it is a number from someone else's analysis, not a default here.)
3. **The networks survived the transfer** — `internal_dd` and `sc_dd`, per side. These
   are the gate on whether the grafted network is still *the network that was
   designed*: `internal_dd` is how much its two residues' Cβ separation changed,
   `sc_dd` how much the closest sidechain approach — the designed hydrogen bond —
   changed. Both read 0 for an unchanged backbone, so the distribution is centred on 0
   and you are choosing a half-width. Pair them with `local_bb_rmsd`, which says
   whether the local backbone the sidechain hangs off is the same shape at all.

**Do not gate on `site_disp_global`** (the old `anchor_rmsd`). It is a residual in the
global frame, and the graft does not live in that frame: a hinge-shifted but locally
identical site would be discarded, and a locally deformed site inside a well-fitting
region would be kept. `local_bb_rmsd` is the question that was meant.

**What the numbers looked like on 3 backbones** (43 pairs, 6 source networks; the first
real run, 2026-10-17). **This is a 3-backbone sample, not a calibration** — it is here
so you recognise the order of magnitude, not so you can borrow a cut-off:

| | range seen |
| --- | --- |
| `fit_rmsd` (all-CA, network vs reference) | 1.22 – 1.76 Å |
| `local_bb_rmsd` | 0.15 – 1.79 Å |
| `internal_dd` | −1.21 – +0.95 Å |
| `sc_dd` | −0.48 – +1.73 Å |
| pairs skipped for position overlap | 28 % (12 of 43) |

Two things to take from it rather than the numbers themselves: `fit_rmsd` sits well
inside a 3.0 Å gate on this campaign's data, so that gate is doing identity work and
not quietly trimming the set; and `local_bb_rmsd` spans an order of magnitude *within*
that narrow `fit_rmsd` range, which is the whole reason the two are different columns.

`min_heavy_*` is a *secondary* read: the rigid distance between the sidechains **as
placed**, before any design. A small value warns that the placement is tight; it is not
an energy and nothing was repacked.

## Invocation

```bash
# the campaign's run: one His/His network + one His/Arg network + 17 pinned motif
# residues on each rfd3 backbone
sapia run hbgraft <run_dir> -t table2_red17 \
    --a-leaf hbdesigner_hh_prod --a-tag hh \
    --b-leaf hbdesigner_hr_prod --b-tag hr \
    --backbone-column chainsel_design_binder_path \
    --complex-columns rfdiffusion3_scaleup0_path rfdiffusion3_scaleup1_path \
                      rfdiffusion3_scaleup2_path rfdiffusion3_scaleup3_path \
                      rfdiffusion3_scaleup4_path rfdiffusion3_scaleup5_path \
                      rfdiffusion3_scaleup6_path rfdiffusion3_scaleup7_path \
                      rfdiffusion3_scaleup8_path rfdiffusion3_scaleup9_path \
    --motif-positions-column atomium_fixed_positions \
    --motif-chain-column motifrmsd_motif_full_fixed_positions_chain \
    --binder-chain D --max-fit-rmsd 3.0 -C 60

# then poll as usual and collect into the CHILD table the run reserved:
sapia collect hbgraft <run_dir> -t table3_red17
```

### Flags

| Flag | Default | Notes |
| --- | --- | --- |
| `--a-leaf` | **required** | Leaf of the first network source. Every row with `<leaf>_status == "OK"` contributes one network to group A. The A-side row becomes `parent_name`, and `<a-leaf>_path` becomes the **collect key**. |
| `--b-leaf` | **required** | Leaf of the second source. Must differ from `--a-leaf`. |
| `--a-tag` | `a` | Column-name fragment for group A. **Pass the chemistry (`hh`), not the default** — the campaign's columns are `hh_row`, `min_cb_hh_hr`, … and a filter written against one run's tags KeyErrors on another's. Lowercase letters/digits only. |
| `--b-tag` | `b` | Same, for group B (`hr`). |
| `--backbone-column` | **required** | Column with the binder alone, extracted from the reference complex (`chainsel_design_binder_path`). Groups the table's rows into backbones, and is the trust evidence for the complex choice. Its **file stem names the backbone** unless `--backbone-name-column` is given. |
| `--backbone-chain` | `A` | Chain ID of the binder inside that file. An extract is usually renamed, so this is **not** `--binder-chain`. |
| `--complex-columns` | **required**, 1+ | Candidate columns for the reference complex. **Exactly one must be non-null per backbone**; zero or two is an error naming the row. The winner is recorded as `complex_column`. |
| `--motif-positions-column` | **required** | Column with the motif position list in the prosapia mini-language (`22,24:27,…`), resolved up the lineage. A null value is an error, never an empty motif. |
| `--motif-chain-column` | **required** | Column naming the chain the motif list refers to; its value must equal `--binder-chain`. Required because it is the only guard against a motif list written for another chain, and a motif whose chain nobody recorded is not one this tool can use. |
| `--binder-chain` | `D` | Binder chain in the reference complex. Must be numbered 1..L (checked). Every other chain is copied through unchanged. |
| `--network-chain` | empty = `--binder-chain` | Binder chain inside the hbdesigner output files. |
| `--backbone-name-column` | unset = the `--backbone-column` file's stem | Column holding the backbone's name. Child rows are `<name>_g<hash8>`, so a stem that is not the ancestor design's name makes the row names misleading. Two backbones resolving to one name is a submit-time error. |
| `--max-fit-rmsd` | **required, no default** | Largest all-CA RMSD, after superposition, between a network file and the reference binder chain. It is the only thing between a network and a *different* backbone of the same length and numbering — sequence is never compared — so the value is a property of the campaign, not of the tool: pass what you already know about how far your predictions sit from your design backbones (3.0 when the networks were designed on predictions that passed a 2 Å binder-fold gate). A network above it is an error row with `fit_rmsd` still recorded. |
| `--max-backbone-dev` | `0.01` Å | Tolerance for `bb_vs_complex_maxdev`. **Never raise it to make a mismatch pass** — a mismatch means the wrong complex. |
| `--max-copy-dev` | `0.001` Å | Tolerance for the re-read verification. |
| `-i/--input-column` | **refused** | hbgraft iterates the whole table (a row may hold only a B-side network) and derives the collect key from `--a-leaf`. Passing `-i` is a loud error. |

Resources: 2 CPU / 8 G / 1 h per backbone (`RESOURCES` in `modal_image.py`, *Modal
only*; the `#SBATCH` header carries the same). A backbone with ~35 pairs is minutes.
**Disk:** every grafted pair is a full copy of the complex (~350 KB for a 530-residue
assembly); 4 000 pairs is ~1.4 GB on the Volume.

## Gotchas, each with its signature

**1. The separation threshold is yours, and `skip:` rows read like perfect hits.** On a
`skip: position overlap …` row the two groups literally share a position, so
`min_cb_*` is `0.0` and `min_heavy_*` is near 0. **Signature:** a sort by
`min_cb_all` ascending puts the skip rows on top. Always gate on
`hbgraft_status == "OK"` first — that single condition excludes every skip and every
error row. Note the converse does **not** hold: a `skip:` status is not the only way an
overlapping pair appears. The network checks run first, so a pair that both overlaps
*and* carries a network refused by `--max-fit-rmsd` is an `error:` row with
`n_pos_overlap > 0`. **Count overlaps with `n_pos_overlap`, never by counting `skip:`
statuses.**

**2. `--a-tag`/`--b-tag` rename columns.** With the defaults you get `a_row`,
`min_cb_a_b`; with `--a-tag hh --b-tag hr` you get `hh_row`, `min_cb_hh_hr`.
**Signature:** `KeyError: 'hbgraft_min_cb_hh_hr'` in a `-f` module, or a table whose
columns are `hbgraft_min_cb_a_b`. The tags are recorded on every row (`a_tag`, `b_tag`,
`a_leaf`, `b_leaf`) so a table can always say which run wrote it.

**3. A bad row refuses the whole submit, on purpose.** A network whose
`resnum_shift_max != 0`, whose file is missing, whose `network_seq` and
`fixed_positions` disagree, or whose backbone resolves to zero or two
`--complex-columns` raises **at submit time**, naming the row. **Signature:** a
`ValueError` and no `Submitting N designs` line (on Modal, no
`<script>_modal.json` — remember `--cmd` always exits 0). This is the cheap place to
fail; drop the offending row with `-f` if it is genuinely broken.

**4. Two hbgraft runs on one table collide unless you label them.** The leaf is
`hbgraft` (+ `-l/--dir-label`), so a second run with different leaves writes into the
same out_dir and the same columns. **This is not only about the leaves: ANY changed
flag is a different run** — `--max-fit-rmsd`, `--motif-positions-column`, the complex
columns, the chains. The row names depend only on the two source rows (gotcha 12), so a
re-run with a changed flag lands on **rows of the same names carrying different
values**, and the table cannot show that two settings are mixed in it. **Signature:**
`collect` reports more pair rows than the second run produced, or a child table mixing
two `a_leaf` values, or — worst, because it is invisible — a column whose distribution
shifted without the row count changing. Give any changed invocation its own
`--table-label <label>` (hbgraft is a create tool: `-l` was removed in the 2026-12-04 pin
bump, so the child table is the only thing that can keep two settings apart).

**5. Absent child rows never mean "no pair works".** A backbone with networks on only
one of the two leaves is **not a task at all**; the submit line says how many
(`… N with BOTH (one task each) …`). A killed task writes no TSV and collect prints
`no result TSV … (skipping)`. **Signature:** the child row count is below
`sum over backbones of |A| x |B|` from the submit summary.

**6. `_g0` is a failure record, not a design.** The reference complex could not be read,
its binder chain did not match the extracted backbone, or the worker crashed. Status
`error:`, no path, parented on the backbone's first A-side row. It carries whatever had
already been measured — above all the `bb_vs_complex_maxdev` it was refused *on*, which
is the number that says which complex column was wrong.

**7. An error row still carries the position-level answer.** When a network file is
refused, `n_pos_overlap`, `overlap_positions` and every `min_cb_*` are still filled —
they need only the reference backbone. A network refused by `--max-fit-rmsd` also keeps
its `fit_rmsd`, so you can see how far out it was. `local_bb_rmsd`, `internal_dd`,
`sc_dd`, `min_heavy_*` and `fixed_*` are NA. **Signature:** a row with numbers and an `error:` status; the status is
the gate, not the presence of data. The message names **only the first offending
network, the A-side one**, even when the B-side network is also out of bounds — read
both `<a>_fit_rmsd` and `<b>_fit_rmsd`, which are filled either way, rather than
trusting the message to list every cause.

**8. `fixed_positions` is NA on a skip row.** A union with a repeated position is not a
valid fixed-position set, so the whole `fixed_*` / `fix<i>` block is NA rather than a
list that would silently pin 20 positions where you expected 21. **Signature:**
`hbgraft_n_fixed` is NA exactly where `n_pos_overlap > 0`.

**9. Histidine protonation variants are folded to `HIS` at NETWORK positions only**
(HID/HIE/HIP/HSD/HSE/HSP); the sidechain atoms are copied unchanged. **Motif residues
are cloned verbatim from the reference complex**, so a motif `HIE` stays `HIE` in the
graft while `fixed_residues` reports it as `H`. `MSE` is deliberately **not** renamed —
it carries selenium. **Signature:** a graft whose residue names mix `HIS` and `HIE`;
look at which group the position belongs to before calling it a bug.

**9b. What the written file is, atom for atom.** Chain order is every non-binder chain
in the reference complex's own order, **binder chain last**. Cloned atoms (all of chains
A/B/C, the motif residues, and the N/CA/C/O of every other binder position) keep the
reference's occupancy and B-factor; the grafted network **sidechain** atoms are new and
are written with occupancy 1.00 and B 0.00. So a `chainsel`-style `chain_mean_b` over
the binder chain of a graft is a *mixture* of the reference's B-factors and those
zeros — not a quantity to compare across tools.

**Heavy atoms only.** HBDesigner's network files carry hydrogens; the graft drops them,
on both the grafted sidechains and everything else it writes. Anything downstream that
needs protons (PROPKA, a hydrogen-bond detector that does not add its own) has to
protonate the file first.

**What the sidechain keeps, and what moves.** The sidechain's own internal geometry is
preserved exactly — it is moved as a rigid body — so a *sidechain-only* torsion is
identical to the design file up to PDB rounding: measured 0.01–0.06° for His
CB–CG–ND1–CE1 and Arg CB–CG–CD–NE. **chi1 and chi2 are not**, because they are defined
through the backbone, and the graft takes the backbone from the reference: the two
files' N/CA/C triangles differ by 0.005–0.024 Å, and the least-squares fit that places
the sidechain turns that into **0.07–1.7° of chi**, roughly 1° per 0.02 Å of
triangle difference. So do not expect chi equality to 1e-3°, and do not read a ~1°
chi shift as a bug: it is the price of putting the designed rotamer on the reference
backbone rather than the designed one. `anchor_fit_max` is the column that reports the
size of that triangle difference.

**10. The graft is poly-glycine outside the 3 groups, by design.** It is a *pinning
scaffold* for the next sequence-design step, not a foldable protein. Do not predict it,
do not score it, do not read a sequence off it — the same rule as hbdesigner's output.

**11. gemmi is pinned to 0.7.5.** The reader merges residues that repeat a number within
a chain (hbgraft refuses such a binder chain outright, so the merge cannot happen
silently) and the PDB writer's 3-decimal output is what makes `graft_abc_maxdev` exactly
0.0000. Upgrade deliberately.

**12. Child row names are content hashes, and that is what makes a rerun safe.** A row
is `<backbone>_g<hash8>`, the hash taken over `<a row>|<a leaf>|<b row>|<b leaf>`. So a
rerun reproduces exactly the rows it produced before — even after another
`sapia collect hbdesigner` has added or removed networks — a pair that disappears leaves
its old row untouched, and a new pair arrives as a new row. A positional `_g<i>` would
instead have re-pointed an existing row (with every downstream atomium/boltz column
already collected onto it) at a different pair. **The reproducibility is of the NAMES,
for an unchanged invocation**: the hash covers the pair's identity, not the flags, so a
rerun with a different `--max-fit-rmsd` (or motif column, or complex columns) rewrites
the same names with different numbers — see gotcha 4, and use a fresh `--table-label`.
**Signature:** row names that do not sort into the enumeration order; read `<a>_row` /
`<b>_row`, never the hash.

**13. An alternative conformer is now a refusal, not a silent choice.** A repeated
heavy-atom name anywhere in the reference complex's binder chain, the `--backbone-column`
extract or a network file is an error — `_g0` for the first two, an error row for every
pair of that network — because hbgraft would otherwise measure conformer A while
cloning every conformer into the graft. **Signature:** a status naming the residue and
`(alternative conformers)`. The remedy is `chainsel`, which rewrites a structure without
them.

**14. A rerun clears the backbone's previous output first.** The task script deletes
`<out_dir>/<backbone>.tsv` and `<out_dir>/<backbone>/` before the worker starts, because
the worker writes its TSV only at the end: without that, a crashed rerun would leave the
*previous* run's TSV in place and collect would fold it in as this run's results.
**Signature:** after a crashed task, collect prints `no result TSV … (skipping)` for that
backbone — which is the honest answer, "not assessed".

## What it collects

Leaf-prefixed `hbgraft_`. `<a>`/`<b>` are the run's tags — `hh`/`hr` in the campaign.

| Column | Meaning | How to read it |
| --- | --- | --- |
| `status` | `OK`, `skip: position overlap …`, or `error: …` | **The only proof of success.** Gate on `== "OK"` before anything else. |
| `path` | The grafted complex (PDB) | Chains copied verbatim + a rewritten binder chain. Empty on skip and error rows. |
| *(trust)* `bb_vs_complex_maxdev`, `<a>_fit_rmsd`, `<b>_fit_rmsd`, `<a>_local_bb_rmsd`, `<b>_local_bb_rmsd`, `<a>_local_window`, `<b>_local_window`, `<a>_site_disp_global`, `<b>_site_disp_global`, `<a>_anchor_fit_max`, `<b>_anchor_fit_max`, `<a>_internal_dd`, `<b>_internal_dd`, `<a>_sc_dd`, `<b>_sc_dd`, `graft_abc_maxdev`, `graft_chaind_ca_maxdev`, `n_pos_overlap`, `overlap_positions`, `motif_seq`, `n_motif_sc_atoms`, `<a>_n_sc_atoms`, `<b>_n_sc_atoms` | see the trust table above | Read first; they decide whether the rest means anything. **`site_disp_global` is provenance, not a gate.** |
| `min_cb_<a>_<b>` | Closest **virtual-CB** approach between the two networks' positions | Virtual CB built from the reference backbone at *every* position, so this is a property of the backbone and the position sets — rotamer-independent and defined on glycine. **The column the threshold goes on.** |
| `min_cb_<a>_motif`, `min_cb_<b>_motif` | the same, each network vs the motif | Same reading. |
| `min_cb_all` | min of the three | The one-number summary for a first look at the distribution. |
| `<a>_internal_dd`, `<b>_internal_dd`, `<a>_sc_dd`, `<b>_sc_dd` | How much the transfer moved each network's **own** geometry: its two residues' virtual-Cβ separation, and their closest sidechain approach (the designed H-bond), graft − design file, signed | Also gates, not just trust: a pair can be beautifully separated and still carry a network that no longer holds together. Both are 0 for an unchanged backbone, so pick a half-width. |
| `min_heavy_<a>_<b>`, `min_heavy_<a>_motif`, `min_heavy_<b>_motif`, `min_heavy_all` | Closest **sidechain heavy-atom** approach (CB inclusive), as placed | Secondary. NA when one side has no sidechain atom at all. Not an energy — nothing was repacked. |
| `fixed_positions` | Motif, then `<a>`, then `<b>`, as one 1-based position list for the binder chain | The hand-off to atomium/proteinmpnn. NA on a skip row. |
| `fixed_residues` | The identities at those positions, one letter each, same order | Audit string: check it starts with `motif_seq`. |
| `n_fixed` | How many positions | Check against motif size + the two network sizes (21 in the campaign) before any `--fixed-positions`. |
| `fix1 … fixN` | The same positions, **one integer per column** | prosapia's `{expr}` islands resolve integers only, so this is the per-row route: `--fixed-positions '{hbgraft_fix1},{hbgraft_fix2},…'`. NA on skip/error rows, which then raise at submit — filter first. |
| `backbone`, `chain`, `n_res` | The backbone's name, the binder chain, its length | `n_res` is L; every position column is 1..L. |
| `complex_column`, `complex_path`, `backbone_path` | Which of `--complex-columns` won, and the two input files | `complex_column` is the audit of the "exactly one non-null" rule. |
| `a_tag`, `b_tag`, `a_leaf`, `b_leaf` | The run's tags and the two leaves | Says which combination this table holds. |
| `motif_positions`, `n_motif` | The resolved motif list and its size | Compare `n_motif` to the campaign's motif size. |
| `<a>_row`, `<b>_row` | The two parent networks' rows in the input table | `<a>_row` is also `parent_name`; `<b>_row` is the lineage edge the table cannot carry. |
| `<a>_network`, `<b>_network` | hbdesigner's own description (`D117H:D28H`, PDB numbering) | For reading, not for indexing — use the position columns. |
| `<a>_seq`, `<b>_seq`, `<a>_positions`, `<b>_positions`, `<a>_n_res`, `<b>_n_res` | Each network's identities, positions and size | `<x>_n_res` is the network's residue count (2 in the campaign), not the chain length. |
| `<a>_rank`, `<b>_rank` | hbdesigner's own rank (1 = its best) | Useful for de-duplicating down to one pair per backbone. |
| `note` | Free text when something degraded but did not fail | Currently only: the motif carries no sidechain atoms. |

On disk:

```
<run_dir>/<child_table>/hbgraft/
├── hbgraft_specs/<backbone>.json     what the task was told (every resolved input)
├── <backbone>.tsv                    one row per pair (+ the _g0 record)
└── <backbone>/<backbone>_g<hash8>.pdb  the grafted complexes
```

The raw `<backbone>.tsv` carries **two columns the collected table does not**, because
the collector consumes them: `parent_row` (which becomes the row's `parent_name`) and
`fixed_idx` (which is exploded into `fix1 … fixN`). `name`, `status` and `path` are
likewise re-stamped by the framework under the leaf prefix. If you are reading the raw
TSV directly, those are the names to look for; if you are reading the table, they are
not there.

## Filters you can now write

`-f` takes a **path to a module**, never an inline expression.

**The first filter below is a template, not a runnable module:** every `...` is a
placeholder and prosapia will fail it with a `TypeError` at submit time until you
replace it with the number you chose from the distribution.

```python
# <run_dir>/filters/separated_pairs.py
# Pairs whose three groups are genuinely apart AND whose networks survived the
# transfer. EVERY number below is a CAMPAIGN number, not a tool default: run
# hbgraft first, read the distributions over the status == "OK" rows, choose, and
# record the values in the campaign log.
T_SEP = ...        # min_cb_* floor, A. Read hbgraft_min_cb_all.
MAX_LOCAL = ...    # local_bb_rmsd ceiling, A. Read both *_local_bb_rmsd.
MAX_DD = ...       # |internal_dd| ceiling, A. Centred on 0; pick a half-width.
MAX_SC_DD = ...    # |sc_dd| ceiling, A. Same, for the designed H-bond distance.
N_FIXED = ...      # motif size + the two network sizes (21 in this campaign).

def apply_filter(df):
    return df[
        (df["hbgraft_status"] == "OK")
        & (df["hbgraft_n_pos_overlap"] == 0)
        & (df["hbgraft_min_cb_hh_hr"] >= T_SEP)
        & (df["hbgraft_min_cb_hh_motif"] >= T_SEP)
        & (df["hbgraft_min_cb_hr_motif"] >= T_SEP)
        & (df["hbgraft_hh_local_bb_rmsd"] <= MAX_LOCAL)
        & (df["hbgraft_hr_local_bb_rmsd"] <= MAX_LOCAL)
        & (df["hbgraft_hh_internal_dd"].abs() <= MAX_DD)
        & (df["hbgraft_hr_internal_dd"].abs() <= MAX_DD)
        & (df["hbgraft_hh_sc_dd"].abs() <= MAX_SC_DD)
        & (df["hbgraft_hr_sc_dd"].abs() <= MAX_SC_DD)
        & (df["hbgraft_n_fixed"] == N_FIXED)
    ]
```

Note what is **not** in that filter: `site_disp_global`. It is the global-frame residual
and gating on it is wrong in both directions — see the threshold section.

```python
# <run_dir>/filters/one_pair_per_backbone.py
# the best-ranked pair per backbone, for a cheap first fan-out
def apply_filter(df):
    ok = df[df["hbgraft_status"] == "OK"]
    return ok.sort_values(["hbgraft_hh_rank", "hbgraft_hr_rank"]).groupby(
        "hbgraft_backbone", as_index=False
    ).head(1)
```

Then the hand-off, with all 21 positions pinned:

```bash
sapia run atomium <run_dir> -t table3_red17 -i hbgraft_path \
    -f <run_dir>/filters/separated_pairs.py \
    --fixed-positions '{hbgraft_fix1},{hbgraft_fix2},…,{hbgraft_fix21}'
```

(`n_fixed == 21` in the filter is what makes that literal list safe: an NA `fix21`
raises at submit time, which is loud but costs a submit.)

## What it is blind to

- **Whether either network is still satisfied.** hbgraft transfers geometry, not
  hydrogen bonds. `internal_dd`, `sc_dd` and `local_bb_rmsd` bound how much the
  geometry moved;
  nothing here re-evaluates burial or saturation — that was **hbdesigner**'s judgement
  on a different backbone, and re-checking it on this one needs a scoring run
  (`pyrosetta`) after sequence design.
- **Whether the pair is designable.** Two groups 9 Å apart can still be impossible to
  pack around. **atomium**/**proteinmpnn** answer that, and **boltz**/**alphafold3** +
  **usalign** say whether the result folds.
- **Chemistry of any kind.** No energy, no protonation, no pKa. `propka` and `hisbond`
  are the tools for histidine chemistry; `min_heavy_*` is a ruler, not a potential.
- **Whether the motif is where it should be.** hbgraft copies the motif positions it is
  given from the reference complex; that the complex really carries the motif is
  `motifrmsd`'s question, and `motif_seq` is only the audit string.
- **Whether the binder still binds.** Nothing about the interface is measured —
  `epitope`, `cms` and `dockq` own that.
