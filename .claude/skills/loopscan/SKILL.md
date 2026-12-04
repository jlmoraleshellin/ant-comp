---
name: loopscan
description: >-
  Per design, which cut around the hairpin of each repeat of a predicted ring chain (extra residues to remove on the left and on the right) and which loop length can plausibly bridge the gap left, so a diffused loop in an rfd4proteina contig can read its numbers from the table? An update tool: takes a structure column holding the FULL predicted ring WITH the hairpins (all ring chains, one file), required `--chain`, one `--span START:END` per repeat, `--max-trim-left`, `--max-trim-right`, `--min-loop`, `--max-loop` (no defaults), scans every (a, b) with the SAME (a, b) in every repeat from CA geometry alone, and writes only `trim_left`, `trim_right`, `loop_len` (integers, usable in `{expr}`) plus the status; the whole scan stays in raw per-design TSVs on disk. Load before composing a loopscan run, and before putting its columns into a contig: every threshold is an untuned first guess, the tool has NOT been run on real data, and it is blind to sequence, side chains and whether a loop of that length folds.
---

# loopscan

**Custom tool** (`tools/loopscan/`, not bundled with prosapia). **`action: update`**: annotates the table it ran against, mints no child. **`-t`, `-i/--input-column`, `--chain`, `--span`, `--max-trim-left`, `--max-trim-right`, `--min-loop` and `--max-loop` are required**: `-i` has **no default** (the builder refuses the run and lists the table's `_path` columns), and none of the others has one either, each being a property of the campaign. CPU only: the builder forces `gpus_per_task = 0`, so `-g 0` is never needed. Both executors are wired up: `modal_image.py` ships (`debian_slim` + `gemmi==0.7.5` + `numpy`, 1 CPU, 2 GiB, 30 min) and on vib the task script calls `sapia_activate_workspace`, so it runs in the submitting venv (which already has gemmi and numpy) and needs no `[activation]` entry in `prosapia.toml` and no activation script — nothing to add before a vib run. Cost: about 0.3 s per design for 256 cuts on a synthetic 4 x 300-residue ring (local machine, structure read excluded), packed `--designs-per-task` (default 100) per task.

**Verification status: this tool has NOT been run on real data.** It was exercised only on synthetic structures (straight chains with known gaps, a single-residue obstacle at a known distance, a kink that forces a trim, one end-to-end local run with a parent-table lineage). It needs `tool-reviewer` on the code and then a worker verification run on a real ring under its own `-l` label (the `verifying-a-tool` skill) before a campaign uses a column of it. Nothing below about real rings is measured.

It answers one question: **if the hairpin of each repeat is removed and replaced by a short diffused loop, how many extra residues should be removed on each side, and how long should the loop be, for the two kept ends to be bridgeable without running through the rest of the ring?** The reason to ask: the removed span and the loop length were the same for every design, and the loops came out badly predicted. The choice rides lineage as three integer columns that a later `{expr}` puts into the rfd4proteina contig, the way outerpick's `hotspot<k>_res_id` is used. Campaign sequencing lives in the campaign log, the run loop in `running-a-step`, commissioning in `verifying-a-tool`.

## What the table holds, and where the numbers went

The collected table carries exactly four things (plus the framework's own `loopscan_path` column, which is always empty): **`loopscan_status`**, **`loopscan_trim_left`**, **`loopscan_trim_right`** and **`loopscan_loop_len`**, written for the chosen candidate. With `-l` the prefix is `loopscan_<label>_`. Nothing else: no gap, clearance, turn angle, anchor, rank or feasible-cut count, and **no trust column** (the user asked for a minimal collector; the trust values are in the raw TSV, see below, and a worker must read them).

The tool measures all of that and gates on it. The numbers live in two places: **the status text of an error row** (`error: no feasible cut among 441 scanned (cuts blocked by: loop_too_long 300, clearance 441)`) and **the raw per-design TSVs on disk**, `<run_dir>/<table>/loopscan[_<label>]/.submissions/NN/<name>.tsv`. Each raw TSV has one row per scanned (a, b, repeat), with the design-level fields repeated on every row; the collector reads only the first row. On an error row after the scan ran (nothing feasible, or fewer than K feasible) the scan rows are still there, because they say why.

## Premise, and when its numbers are meaningless

One structure file per design holding **the whole predicted ring with its hairpins in place** (every ring chain), one scanned chain (`--chain`) made of R fused repeats, and R spans (`--span`, one per repeat) written as **1-based positions along that chain in FILE ORDER, counting amino acids only** (the frame of ringbuild, outerpick, hisbond and mutate: no auth or label numbering is read, a ligand or water inside the chain does not count). The rfd4proteina input is the same chain in the same order, so these positions are meant to be its contig numbers (see Numbering).

For every (a, b) with a in 0..`--max-trim-left` and b in 0..`--max-trim-right`, **the same (a, b) is applied to every repeat** (the contig has one value per design). In repeat r the removed residues are START_r - a .. END_r + b, the left anchor is i = START_r - a - 1 and the right anchor is j = END_r + b + 1 (the residues kept on either side). A cut is feasible only if it is feasible in all repeats, and its `loop_len` is the maximum over the repeats of the loop each needs. The tests, per repeat:

- **anchors**: i-1 and j+1 must exist in the chain (the turn angles use them), and i-1, i, j, j+1 must not fall inside **another** repeat's removed span at this (a, b); two removed spans must not overlap.
- **gap** = |CA_i - CA_j|. **n_new** = max(`--min-loop`, ceil(gap / `--reach`) - 1). Infeasible if n_new > `--max-loop`, or if gap > (n_new + 1) x 3.8 A (the hard CA-CA bound; with `--reach` at most 3.8 this second test can never fire, so its silence is not evidence).
- **clearance**: the minimum distance from the straight CA_i to CA_j segment, minus its first and last 1.5 A, to every backbone atom (N, CA, C, O) of every residue of every chain, **excluding on the scanned chain only** the positions i - `--flank-ignore` .. j + `--flank-ignore` and every removed span of this (a, b) (those residues are deleted). **The other chains keep all their residues, hairpins included**: in the real design their hairpins may be rebuilt too, so this is conservative. The distance is the exact point-to-segment distance (the limit of dense sampling); a segment shorter than 3.0 A is replaced by its midpoint. Infeasible below `--min-clearance`.
- **turn**: theta_in = angle between (CA_{i-1} to CA_i) and (CA_i to CA_j); theta_out = angle between (CA_i to CA_j) and (CA_j to CA_{j+1}). 0 degrees is straight on, 180 is reversed. Infeasible if either exceeds `--max-turn`.

Ranking of the feasible cuts: (a + b) ascending, then `loop_len` ascending, then the sum of the worst theta_in and the worst theta_out over the repeats ascending (**each worst angle rounded to the 0.1 degree the TSV prints before the sum, so float noise never decides a rank**; two exactly straight cuts tie and fall to a, then b), then a, then b. `--candidate K` takes the K-th.

**These thresholds are first guesses, not tuned on real rings**: `--reach` 3.2, `--min-clearance` 3.5, `--max-turn` 150, `--flank-ignore` 2. The reach and the straight-line clearance are crude: a real loop leaves the straight line.

| Situation | What happens |
| --- | --- |
| No feasible cut in the scan | **Error row** `no feasible cut among N scanned (cuts blocked by: <reason> <count>, ...)`; the counts are cuts that carry each reason, so they overlap; all three integers NA |
| Fewer than K feasible cuts for `--candidate K` | **Error row** `only F feasible cut(s) among N scanned; --candidate K asked for the K-th`; integers NA |
| `--chain` is not a polymer chain of the file | Error row listing the polymer chains |
| A span runs past the end of the chain, or two spans overlap at zero trim | Error row naming the span |
| A `--span` island cannot be resolved for this design (blank own cell, column nowhere in the lineage, a negative or reversed result) | **Error row for that design** (`could not resolve --span ...`), the rest of the run proceeds; no number is inherited from another row. If NO design resolves, the builder raises instead (a typo, not N bad designs) |
| The structure file is missing, unreadable, holds several models, repeats a residue number inside a chain (a chain letter used twice) or lacks a CA in the scanned chain | Error row (`structure missing`, `cannot read ...`, `holds N models`, `repeats N residue number(s)`, `no CA`) |
| A nucleic-acid chain in the file | Error row: the obstacle test knows protein backbones only. A ligand, ion or water chain is **ignored** (not an obstacle) |
| Any unexpected exception inside one design | Error row `error: unexpected <Type>: ...` |

The numbers are meaningless when: the spans are in another frame than file-order positions (a shifted span is not an error, see Traps); the file is not the ring the spans were written for; the chains are not the ones the design will keep; or the hairpins are not geometrically alike, so that one (a, b) cannot suit all repeats (the best uniform cut is then a compromise that the raw rows show repeat by repeat).

## Trust: read these before the science

The table has none; read them in the raw TSV of a few designs first.

- **`chain_n_res`**: the length of the scanned chain as counted here (amino acids only, file order). It must equal the length the span columns were written for (for the ring of 3 repeats, 3W + 75). A different number means the file is not the one the spans refer to.
- **`removed_seq`** (per row): the one-letter sequence of the residues removed at that (a, b). At a = b = 0 it must be the hairpin of that repeat (the transmembrane-like stretch); compare it with the design's own sequence at the positions of the span. This is the independent check of the position frame; a `removed_seq` that is not the hairpin means every number is about other residues.
- **`resname_left`, `resname_right`** (per row): the residues at the two anchors, to compare with the residues that flank the hairpin in the sequence.
- **`n_chains`**: the number of polymer chains of the file (4 for the ring described). **`spans`**: the resolved spans, which must be what you meant; **`span_lineage_depth`**: how far up the lineage the `--span` islands were found (0 = the table's own).

## Invocation and flags

```bash
sapia run loopscan <run_dir> \
    -t table1 \
    -i ring_path \
    --chain A \
    --span '{hp1_start}:{hp1_end}' --span '{hp2_start}:{hp2_end}' --span '{hp3_start}:{hp3_end}' \
    --max-trim-left 6 --max-trim-right 6 --min-loop 3 --max-loop 8

sapia collect loopscan <run_dir> -t table1
```

`hp1_start` and the others are placeholders for the campaign's own integer position columns. `{expr}` islands in `--span` are resolved per design **at submit time** with a **column-aware walk** (a copy of outerpick's): it stops at the first table, starting from the design's own, that has the column, and takes that cell as is, NaN included. So **a blank own cell is an error row for that design and never another row's number**, and a column absent from the table walks up the lineage. Islands are integers only (`+ - * //`), and **only bare column names are supported**: a `{table.column}` island is never found and makes every design an error row; an all-fail run then raises, and the message names this cause. A `--span` may not contain a comma or `|`.

| Flag | Default | What it does |
| --- | --- | --- |
| `-i` / `--input-column` | *(sentinel: none)* | The structure column holding the FULL predicted ring (all chains, hairpins in). PDB or mmCIF. **Required.** |
| `--chain` | *(none, required)* | The chain to scan, as the file letters it; the other chains are obstacles. Predictors may relabel chains: check the letter on one file. |
| `--span START:END` | *(none, required)* | Repeatable, **exactly one per repeat** (3 for a chain of 3 fused repeats; the tool cannot count the repeats and accepts any number of at least one). 1-based positions along the chain, both inclusive: the residues removed at zero extra trim. May embed `{expr}`. |
| `--max-trim-left` | *(none, required)* | Extra residues removable beyond START on the left, scanned 0..N. |
| `--max-trim-right` | *(none, required)* | Extra residues removable beyond END on the right, scanned 0..N. |
| `--min-loop` | *(none, required)* | Shortest loop (residues), at least 1. The loop is never shorter than this, even if the gap needs less. |
| `--max-loop` | *(none, required)* | Longest loop (residues) accepted, at least `--min-loop`. |
| `--candidate` | `1` | Take the K-th ranked feasible cut. Alternative cuts go under another `-l`. |
| `--reach` | `3.2` | A of CA-CA span credited per loop residue, in (0, 3.8]. Lower asks for longer loops. First guess. |
| `--min-clearance` | `3.5` | A, smallest accepted distance of the straight segment to any backbone atom. First guess. |
| `--max-turn` | `150` | Degrees (0 straight on, 180 reversed), largest accepted turn at either anchor. First guess. |
| `--flank-ignore` | `2` | Residues of the scanned chain either side of the anchors not tested for clearance. |
| `--designs-per-task` | `100` | Designs per task (amortises the container cold start). |

The scan is capped at 100000 cuts (`(max-trim-left + 1) x (max-trim-right + 1)`); the builder refuses a larger one.

## Using the columns in an rfd4proteina contig

The numbers are meant for a child rfd4proteina run whose parent table is the loopscan table (or a descendant of it, since `{expr}` walks the lineage). The contig keeps chain A up to the residue before the left anchor, puts the loop, and resumes after the right anchor; with the hairpin positions in the campaign's own columns (placeholders `hp1_start`, `hp1_end`, ..., `chain_len`):

```yaml
ring_loops:
  contig: "A1-{hp1_start-loopscan_trim_left-1}, {loopscan_loop_len}, A{hp1_end+loopscan_trim_right+1}-{hp2_start-loopscan_trim_left-1}, {loopscan_loop_len}, A{hp2_end+loopscan_trim_right+1}-{hp3_start-loopscan_trim_left-1}, {loopscan_loop_len}, A{hp3_end+loopscan_trim_right+1}-{chain_len}"
```

**The columns carry the loopscan leaf's own `-l` prefix**: under `-l v2` they are `loopscan_v2_trim_left`, `loopscan_v2_trim_right` and `loopscan_v2_loop_len`, and the template must say so. Filter to `loopscan_status == "OK"` before the rfd4proteina run: on an error row the integers are NA and the downstream `{expr}` aborts with `column 'loopscan_trim_left' not found (or empty) in lineage`. Two traps stay with the caller, neither is checked here. First, **rfd4proteina spec ids are mmCIF `label_seq_id`, not file-order positions**; the contig numbers equal the positions only if the CIF the design tool receives has `label_seq_id` running 1..L over that chain with no gap, in the same order as the ring file (see the rfd4proteina skill). Second, whether the rfd4proteina contig accepts an island as a bare loop length has not been run here: probe one design before fanning out.

## Traps, each with its signature

- **`Submitting N designs` is far under the table's row count.** The driver counts manifest rows, which are tasks of up to `--designs-per-task` designs. Check the row count at collect (`Collected N row(s)`).
- **`removed_seq` in the raw TSV is not the hairpin, or `chain_n_res` is not the expected length, and the status is `OK`.** The spans are in another frame (auth numbers, label ids, positions of the monomer instead of the ring chain) or the file is another design's. A span in the wrong frame is shifted silently as long as it stays inside the chain; the table shows nothing.
- **Every row is `error: no feasible cut ... clearance N`.** Either the thresholds are too tight for the real rings or the other chains' hairpins are in the way (they count as obstacles). Read a few raw TSVs: the `clearance` column per (a, b, repeat) and the `reason` cells show which repeat is the blocker, and the status text tallies the reasons.
- **`loop_too_long` blocks most cuts.** `--max-loop` is below what the gap needs at `--reach`; raising `--reach` (up to 3.8) shortens the needed loop but promises a nearly fully stretched loop.
- **One repeat decides every design.** The same (a, b) is applied to all repeats, so the worst repeat sets the cut; the raw rows show it as the repeat whose `reason` is not `ok`.
- **`loop_len` is larger than a repeat needs.** It is the maximum over the repeats and never below `--min-loop`; the other repeats get a longer loop than their gap needs.
- **A downstream `{expr}` silently resolves to an ancestor's value.** Every other tool resolves islands with the ordinary lookup (nearest non-null up the lineage), so if an earlier loopscan leaf of the same label ran on an ancestor table, a row whose own `trim_left` is NA picks up that ancestor's number. Signature: a child's integer equal to its parent's although the child's `loopscan_status` is an error. Use one `-l` per variant and filter on `OK`.
- **The integers read `6.0` in a table that has any error row.** pandas turns an integer column holding NA into floats; the column is integral when every row is OK. An `{expr}` island resolves `6.0` to 6 (a local end-to-end run on synthetic data read `0.0` and `10.0` columns; `utils/expr.py` accepts any integral float), so this is cosmetic.
- **A rerun of some designs under the same label does not change the table until a forced collect.** `sapia collect` leaves rows that are already `OK` alone; after `sapia run ... --force` run `sapia collect loopscan <run_dir> -t table1 --force`.
- **A run limited with `-w` or `-f`, then a plain `sapia collect`, turns the status of rows no submission left a result file for into `missing`.**
- **The table records nothing about how a leaf was produced.** Not `-i`, not `--chain`, not the spans, not the trims, loop limits or any threshold (the raw TSV echoes them). Use a new `-l` whenever any of them changes, including `--candidate`, or two questions share one set of columns.

## Columns collected

Prefix `loopscan_` (plus `-l` label: `loopscan_<label>_<field>`). **The table matches `collect_loopscan.py` name for name.**

| Column | Meaning | Type and direction | How to read it |
| --- | --- | --- | --- |
| `loopscan_status` | `OK`, `error: <reason>` or `missing` | | **`OK` is the only proof of success.** An error row's text carries the reason and, for a no-feasible-cut row, the tally of blocking reasons. `missing`: no submission left a result file for the design |
| `loopscan_trim_left` | the chosen a: extra residues removed on the LEFT of every span (the span is START - a .. END + b) | integer >= 0; larger = more removed | usable in `{expr}`; **NA on every error and missing row, never 0**. 0 is a real answer: the unmodified span is feasible |
| `loopscan_trim_right` | the chosen b: extra residues removed on the RIGHT of every span | integer >= 0; larger = more removed | as above |
| `loopscan_loop_len` | residues of the new loop between the kept ends: the maximum over the repeats of max(`--min-loop`, ceil(gap / `--reach`) - 1) | integer, at least `--min-loop`, at most `--max-loop`; larger = longer loop | the number to put where the contig has the loop length |
| `loopscan_path` | the framework's own column | always empty | no artifact; ignore |

The raw TSV (`.submissions/NN/<name>.tsv`) holds, design level (repeated on each row): `chain`, `chain_n_res`, `n_chains`, `spans`, `spans_arg`, `span_lineage_depth`, `candidate`, `n_cuts_scanned`, `n_cuts_feasible`, `trim_left`, `trim_right`, `loop_len` (the chosen cut, empty unless OK), the echoed parameters `min_loop`, `max_loop`, `max_trim_left`, `max_trim_right`, `reach`, `min_clearance`, `max_turn`, `flank_ignore`, and `seconds`; then per (a, b, repeat): `a`, `b`, `repeat` (1-based, in `--span` order), `removed_start`, `removed_end`, `removed_seq`, `anchor_left`, `anchor_right`, `resname_left`, `resname_right`, `gap` (A), `n_new` (residues), `clearance` (A, larger is safer, `inf` when no atom is left to test), `theta_in` and `theta_out` (degrees, smaller is straighter), `repeat_feasible`, `reason` (`ok` or `|`-joined from `anchor_outside_chain`, `anchor_in_removed_span`, `spans_overlap`, `loop_too_long`, `gap_beyond_reach`, `clearance`, `turn_in`, `turn_out`), and the cut-level `cut_feasible`, `cut_loop_len`, `cut_turn_sum` (the rank key, degrees), `cut_rank` (1 = best, empty if infeasible) and `is_chosen`. Geometry cells are empty where the anchors do not exist (`anchor_outside_chain`). A worker that crashed leaves a two-column TSV (`name`, `status = error: worker crashed`).

## A filter a caller writes

```python
def apply_filter(df):
    return df[df["loopscan_status"] == "OK"]
```

Run a filter like this before any run whose `{expr}` reads a `loopscan_` column. To keep only designs that needed no extra trimming: `df[(df["loopscan_status"] == "OK") & (df["loopscan_trim_left"] == 0) & (df["loopscan_trim_right"] == 0)]`. A threshold on `loopscan_loop_len` belongs to the campaign, not to this tool.

## Invariants a worker can check on the first real leaf

Real checks (independent of the tool's own arithmetic), reading the table, the raw TSV and the structure file:

- **The frame**: for one design, read residues START..END of `--chain` straight from the ring file (counting amino acids only) and compare them with `removed_seq` at a = b = 0, and with the hairpin sequence the campaign knows. This is the check that matters most and the one nothing else makes.
- **A hand recompute of one cut**: take the chosen row of one repeat, read CA of `anchor_left` and `anchor_right` from the file, and recompute `gap`, `n_new`, `theta_in` and `theta_out` by hand; compute the distance from the middle of the segment to the nearest backbone atom of another chain and compare it with `clearance` (it must be at least the tool's value, the tool takes the minimum over the whole segment).
- **The ranking**: sort the feasible cuts of the raw TSV by (a + b, `cut_loop_len`, `cut_turn_sum`, a, b) and confirm `cut_rank` and that `is_chosen` sits on rank `--candidate`. The `gap_beyond_reach` test is a tautology for `--reach` up to 3.8 and proves nothing by not firing.
- **Counts**: `n_cuts_scanned` = (`max_trim_left` + 1) x (`max_trim_right` + 1) and the raw TSV has that many cuts x R rows (R = the number of `--span` flags).
- **Table against raw TSV**: `loopscan_trim_left`, `_trim_right` and `_loop_len` equal the chosen row's `a`, `b` and `cut_loop_len`.
- **Break-it inputs that must error with every integer NA**: a `--chain` the file lacks, a span past the chain end, two overlapping spans, a `--span` island whose own cell is blank on one row while an ancestor has a value (that row must error, not inherit), a thresholds set that nothing can satisfy (`--min-clearance 100`).
- **Rigid-motion invariance**: moving the whole ring by an arbitrary rotation and translation must leave all three integers unchanged.

## What it is blind to

- **Sequence and side chains.** Only N, CA, C, O of the backbone count as obstacles and only CA of the anchors enters the gap. A loop that is geometrically bridgeable may still be impossible for the residues around it. Side-chain clashes and burial: ringfit on a prediction of the final design.
- **Whether the loop folds.** A straight-line clearance and a CA-CA reach say nothing about the loop's own path, which leaves the straight line; the diffused loop's quality is judged on the prediction (confidence tools), not here. The `--reach` and `--max-turn` defaults are guesses, not a calibration.
- **Whether a loop is too short for a short gap.** There is no lower bound on the gap: a very small gap with `--min-loop` residues is accepted, although such a loop must bulge.
- **The membrane, hydrogen bonds and the other chains' redesign.** The other chains are fixed obstacles with their hairpins in place; nothing says the real design keeps them so.
- **Different needs per repeat.** One (a, b) for all repeats: a cut that suits repeat 1 but not repeat 3 is infeasible, and the tool cannot propose different cuts per repeat.
- **The frame of the spans.** The tool never sees the monomer the design tool receives; only `removed_seq` against the known hairpin shows a wrong frame.
