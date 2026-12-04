# Using AtomiUM-pH

`sapia run atomiumph` designs **pH-selective** binder sequences with AtomiUM's `design_ph.py`, spawning a new child table. It pins titratable binder residues (His, Asp or Glu) into a chosen protonation state and redesigns the sequence around them, so that state is favoured **in the complex more than in the free binder**. That difference, not the raw energy, is what makes binding depend on pH.

Input must be a **complex** — binder chains plus target chains — because the free binder is built by deleting the target chains, and without them there is nothing to contrast against. One child row per `(lambda, sample)` draw.

`sapia run atomiumph --help` is the authoritative flag list; this page covers the three flags with no default, what the energies mean, and what to check before believing a row.

## The three required choices

None of these has a default, because every wrong value produces a healthy-looking table of the wrong molecule.

```bash
--binder-chains B --target-chains A --center-mode his_s
```

- **`--binder-chains`** — the chain(s) redesigned. Upstream defaults to `A`; a generated binder complex usually carries the target on A and the binder on B, so inheriting that default would redesign the target.
- **`--target-chains`** — the chain(s) **deleted** to build the free-binder reference. `ddE` is defined only when these are given and disjoint from the binder chains.
- **`--center-mode`** — which pH behaviour you are designing, and the flag most worth getting right:

| mode | centre | binds | releases | use |
| --- | --- | --- | --- | --- |
| `his_s` | neutral His | at neutral pH | in acid | recycling / endosomal release |
| `his_p` | protonated His | in acid | at neutral pH | tumour or endosomal capture |
| `acid_p`, `all_p` | Asp / Glu | — | below ~5.8 only | **diagnostic only** |

Asp and Glu sit near pKa 4, so they only switch far below physiological pH; they are not usable for either histidine challenge. Upstream defaults to `acid_p` and this tool deliberately does not inherit that. Note that `his_s` also **reverses the charge prior**: it seeks a positive (Arg/Lys) target environment, where `his_p` seeks a negative one.

`--centers-per-type` (default 2) sets how many centres are pinned per token type — one histidine gives a transition too shallow to separate pH 6.5 from 7.4 over a window of 1.5 units. `his_p`/`his_s` have one token type, `acid_p` two and `all_p` three, so the default gives 2, 4 or 6 centres. `--placement-region` (default `interface`) says where they may go.

## The lambda sweep

```bash
--lam 0.0 0.5 1.0 --num-seq 8
```

Lambda weights the selective term — `log p(target context) - lambda * log p(comparison context)`. **`0.0` is the internal control** and is required unless you pass `--no-control`, which you should only do when the control for these same backbones already exists in another table. Without it there is nothing to say whether a good `ddE` came from the selection pressure or from the backbone.

`--num-seq` sequences are drawn at **each** lambda, so rows per structure is `len(--lam) x --num-seq`: the example above is 24 per input.

## Which positions may change (`--redesign-scope`)

- `coupling` (default) — candidates ranked by **measured** influence on the centres' `dE`, via an alanine scan written to a `.couplings.csv`. Best quality, and the costly one: a scan of `n_candidates x n_centers` forward passes per structure.
- `neighbourhood` — graph neighbours of the centres, capped by `--neighbour-k` (12) and `--max-mutations` (20). Upstream's default.
- `binder` — every designable binder position; for a raw backbone or a sequence you do not trust.

`--seed-mode` pairs with this: `native` (default) redesigns from the sequence already in the input PDB, `generate` first writes a full binder sequence with the centres unpinned — which is what a raw poly-glycine backbone needs.

## Reading the energies

`dE_complex` and `dE_apo` are the pinned state's energy in the complex and in the free binder; **`ddE` is their difference and is the selectivity number**. With several centres both are `;`-joined per-centre strings: the numeric column then holds NA and the verbatim string lives in `<name>_centres`, with `ddE_centres` and `ddE_min` derived from them. A single centre gives a plain number.

Before ranking on any of it, read the trust columns:

| column | why |
| --- | --- |
| `atomiumph_join_mode` | how sequences were paired with metrics rows. `failed` means the tool refused to place numbers it could not match, and the parent carries one `error` row instead. |
| `atomiumph_centres_idx1_basis` | why `centre<k>_idx1` is NA, when it is |
| `atomiumph_n_centres_idx1` vs `atomiumph_n_centers` | a shortfall means some centre has no position column |
| `atomiumph_binder_alone` | whether this row has a target at all |
| `atomiumph_output_predates_meta` | output older than the run's own metadata: the run columns on these rows may describe a different run |

## The centres, twice

`atomiumph_centers` is the packed **audit** cell — `<index0>:<token>` joined by `;`, 0-based, token included. It is the only record of HIS-S versus HIS-P, and nothing parses it.

`atomiumph_centre<k>_idx1` are plain **1-based integers** in the same order, which is the form a downstream flag consumes through `{expr}` islands:

```bash
--centers '{atomiumph_centre1_idx1},{atomiumph_centre2_idx1}'
```

These index **the designed sequence of that row**. Where an index into that sequence is a position along no single chain — `--output-scope all`, or `--binder-chains` naming more than one chain — the columns are NA and `centres_idx1_basis` says which refusal fired, rather than a plausible position on the wrong molecule. Only the first 12 centres get a column; past that `n_centres_idx1` falls below `n_centers` and the basis reads `truncated`, so nothing is lost silently.

## `--binder-alone` is a different question

It runs `design_ph.py` on the binder with **no target in the graph**. This is not a cheaper version of the normal run. It exists for `--placement-region core`: core is a neighbour count over every chain present, so with the target in the file a "core" centre can be buried under the *target* and fully exposed in the free binder.

The consequences are structural: `ddE` is undefined and collects as NA (never 0), every target-dependent column is NA, and `--apo-weight` and `--charge-prior` are forced to 0.0. A non-empty `--target-chains`, any lambda but 0.0, `--placement-region interface`, and a staged structure holding a chain other than the binder are all refused at submit time — cut the binder out with [`chainsel`](chainsel.md) and point `-i` at that column. **Give it its own `--table-label`**: the two modes must never share a leaf.

## How the array is distributed

Structures are bin-packed onto tasks of at most `--designs-per-task` (default 5, lower than atomium's 10 because a `design_ph` run is far more expensive). Every structure is seeded identically, so one gives the same designs alone or inside a batch.

**A task that hits its timeout loses the whole chunk**, finished structures included — outputs only come back when the call completes. Size `-T` against `--designs-per-task`, and lower the latter before raising the former.

## Example

```bash
# a binder that releases in acid: neutral-His centres, a lambda sweep with its control
sapia run atomiumph outputs/RUN --table table2 -i boltz_path \
    --table-label ph_his_s \
    --binder-chains B --target-chains A \
    --center-mode his_s --lam 0.0 0.5 1.0 --num-seq 8 \
    --designs-per-task 5 -T 08:00:00
sapia collect atomiumph outputs/RUN --table table3_ph_his_s
```
