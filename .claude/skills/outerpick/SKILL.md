---
name: outerpick
description: >-
  Which residue of one protomer of a Cn-symmetric assembly points most radially OUTWARD from the symmetry axis, so a single-atom hotspot on it can steer a designed linker to the outside of the assembly? An update tool: takes a structure column holding the FULL Cn assembly (all protomers, one file), `--chain` and `--region` (both required, no defaults), fits the axis from the file and writes only the integer `hotspot<k>_res_id` (the assembly file's AUTH residue number, usable in an `{expr}`) plus the status into the table; the fit numbers, axis, flank and radius stay in the raw per-design TSVs on disk and in the status text of an error row. Load before composing an outerpick run, and before putting `hotspot<k>_res_id` into an rfd4proteina or rfd3 spec: it is the assembly file's number, so the monomer the design tool receives must keep that numbering, and checking that is the caller's. Radial distance from the axis is the only criterion; exposure, reach, clashes, termini and disorder are not checked.
---

# outerpick

**Custom tool** (`tools/outerpick/`, not bundled with prosapia). **`action: update`**: annotates the table it ran against, mints no child. **`-t`, `-i/--input-column`, `--chain` and `--region` are required**: `-i` has **no default** (the builder refuses the run and lists the table's `_path` columns), `--chain` has **no default** (the default-chain-A trap exists elsewhere in this workbench), `--region` is a required flag. CPU only: the builder forces `gpus_per_task = 0`, so `-g 0` is never needed. Runs on **both executors**: `modal_image.py` ships (`debian_slim` + `gemmi==0.7.5` + `numpy`) and on vib the task script calls `sapia_activate_workspace`, so it runs in the submitting venv and needs no `[activation]` entry in `prosapia.toml` and no activation script. Fast: a CA superposition and a sort, median 2.0 ms and maximum 7.6 ms per design on 25 synthetic assemblies (n = 2 to 12, 60-residue protomers, PDB, local machine, file read included), packed `--designs-per-task` (default 100) per task.

It answers one question: **inside a region of one protomer, which residues sit farthest from the Cn symmetry axis?** The reason to ask is a design on a MONOMER that was cut out of a Cn assembly (C6 so far, any order works): a single-atom hotspot on an outward-facing residue is given to the design model so the linker it designs goes to the outside of the assembly, and the choice rides lineage as an integer column that a later `{expr}` island puts into the spec, the way hisbond's `centre<k>_idx1` is used. Campaign sequencing lives in the campaign log, the run loop in `running-a-step`, commissioning in `verifying-a-tool`.

**Verification status.** The user reports having run it on their own data: it works and the flank was right. That is the user's statement; it is not a worker verification under `verifying-a-tool`, and no worker has checked a real leaf.

## What the table holds, and where the numbers went

The collected table carries exactly two things (plus the framework's own `outerpick_path` column, which is always empty): **`outerpick_status`** (`OK`, `error: ...` or `missing`) and **`outerpick_hotspot<k>_res_id`** for k = 1..`--n-hotspots`, an integer, `hotspot1` the most outward. With `-l` the prefix is `outerpick_<label>_`. Nothing else is written: no symmetry order, chain count, axis, fit quality, position, residue name, flank, radius or B-factor.

The tool still **measures** all of that and **gates** on it. The numbers live in two places only: **the status text of an error row** (a failed gate names the measured value, for example `CA of the assembly sit 4.80 A from the ideal C3 about the fitted axis (limit 1 A)`), and **the raw per-design TSVs on disk**, `<run_dir>/<table>/outerpick[_<label>]/.submissions/NN/<name>.tsv`, one row each, which keep every diagnostic field (`sym_order`, `n_chains`, `axis_dir_*`, `axis_point_*`, `fit_rmsd`, `axis_dev`, `angle_dev`, `chain_n_res`, `region`, `hotspot<k>_pos1`, `_resname`, `_flank`, `_radius`, `_bfactor`, `_is_terminal`, `_label_seq_id`, the hotspot1 runner-up and margin, ...). A worker verifying a leaf reads those files. The collector parses every raw TSV in full, runs all its re-checks (below) and only then projects to status + `res_id`, so a row that is `OK` in the table passed every check.

## Premise, and when its numbers are meaningless

One structure file per design holding **the whole Cn assembly and nothing else of polymer**: every protomer, as chains of the same molecule (same length, same sequence). **"Outside" means ONLY this: radially outward from the fitted Cn axis, measured at the CA of each candidate residue, inside `--region`.** There is no reachability gate, no exposure or clash calculation and no linker-length logic. CA is the ranking atom: a residue whose side chain points inward or sideways can still win if its CA is far out.

The axis is **fitted from the file, never assumed**, and the same code accepts exactly symmetrised input and a looser model: the gates decide, nothing is annotated. n is the number of polymer (amino-acid) chains. Every other chain is superposed on `--chain` (Kabsch on CA, paired by position in the chain), each superposition is a rotation, and its axis, angle and fixed point are read off. The fit is **accepted only if** all axes agree (`--max-axis-dev`, default 2.0 degrees), every angle is a multiple of 360/n and the n-1 chains take n-1 distinct multiples (`--max-angle-dev`, default 2.0 degrees), and the CA of the n-1 non-reference chains lie within `--max-fit-rmsd` (default 1.0 A) of the images of `--chain` that the fitted axis generates. Nothing assumes the axis is z, passes through the origin, that chains are lettered A, B, C or that the file lists them in cyclic order. For n = 2 there is one operator, so the axis-agreement gate is trivially met and acceptance rests on the angle and the RMSD gates.

| Situation | What happens |
| --- | --- |
| One polymer chain (a monomer) | **Error row** (`only one polymer chain ... looks like a monomer`), every `res_id` NA |
| Two chains differ in length or sequence | **Error row naming the offending chain** (`chain 'Q' has 50 residues but --chain 'K' has 60`, or the first differing position). A target or partner chain in the file lands here: cut the assembly to the Cn protomers first (chainsel) |
| Dihedral, asymmetric or only approximately symmetric arrangement | **Error row**: the axes disagree by tens of degrees, the rotation steps are not each of 1..n-1 once, or the RMSD is over the limit; the measured value is in the status text |
| Two chains on top of each other (rotation under 1 degree) | Error row: no axis exists |
| Nucleic-acid chain in the file | Error row: protein Cn assemblies only. A ligand, ion or water chain is **ignored**, not counted as a protomer |
| `--chain` is not a polymer chain of the file | Error row listing the polymer chains |
| `--region` names a residue the chain lacks (past the end, or across a numbering gap) | **Error row** naming the absent numbers, the frame and the chain's real range, never a silently smaller region. Two ranges that skip the gap are fine |
| A `--region` island cannot be resolved for this design (blank own cell, column nowhere in the lineage) | **Error row for that design** (`could not resolve --region ...`), the rest of the run proceeds; no number is inherited from another row. If NO design resolves, the builder raises instead (a typo, not N bad designs) |
| The structure file is missing | Error row (`structure missing`), submitted anyway so the row carries a status |
| `--chain` carries an insertion code, a chain ID is used twice in the file, or the file has more than one model | Error row (an integer residue number would not identify a residue; gemmi merges the repeated-ID blocks and would silently drop residues) |
| Fewer residues qualify than `--n-hotspots` under `--min-sep` | **Error row** (`only 1 of 2 requested hotspots fit ...`), never a short list |
| mmCIF without a `label_seq_id` for a picked residue | Error row (the raw TSV carries that column and it cannot be filled) |
| Any unexpected exception inside one design | Error row `error: unexpected <Type>: ...` |

## The thresholds

Three gates, all conventions that were not tuned on real assemblies: `--max-fit-rmsd 1.0`, `--max-axis-dev 2.0`, `--max-angle-dev 2.0`. They were chosen to pass generator output and typical predictions and to fail a dihedral or a noisy chain by a wide margin. Exact synthetic assemblies written to 3 decimals read an RMSD of 0.0007 to 0.0012 A and a synthetic 0.15 A per-coordinate noise read 0.36 to 0.63 A (synthetic only; real generator and predictor output has not been measured). A radius has no conventional threshold and is not in the table.

## Invocation and flags

```bash
sapia run outerpick <run_dir> \
    -t table1 \
    -i assembly_path \
    --chain A --region '22-47,60-{region_end}' \
    --n-hotspots 2 --min-sep 4

sapia collect outerpick <run_dir> -t table1
```

`{expr}` islands in `--region` are resolved per design **at submit time** with a **column-aware walk** (a copy of hisbond's): it stops at the first table, starting from the design's own, that has the column, and takes that cell as is, NaN included. So **a blank own cell is an error row for that design and never another row's number**, and a column absent from the table walks up the lineage. Islands are integers only, and **only bare column names are supported**: a `{table.column}` island (which other tools' expression language accepts) is passed to the copied lookup as the plain name `table.column`, is never found, and makes every design an error row; an all-fail run then raises, and the message names this cause.

| Flag | Default | What it does |
| --- | --- | --- |
| `-i` / `--input-column` | *(sentinel: none)* | The structure column holding the FULL Cn assembly. PDB or mmCIF. **Required.** |
| `--chain` | *(none, required)* | The protomer chain whose residues are the candidates, as the file letters it. The fit superposes every other chain on this one. |
| `--region` | *(none, required)* | Comma-separated ranges of `--chain`: `22-47,60-80`, `30`, negative bounds allowed (`-5-10`). May embed `{expr}`. Written in the frame `--region-frame` names. |
| `--region-frame` | `auth` | `auth`: the assembly file's own residue numbers (PDB residue numbers, mmCIF `auth_seq_id`). `pos1`: 1-based **positions along `--chain` in file order**, the frame of a position column from mutate or hisbond. A region in the wrong frame is shifted without any error and nothing in the table shows it: in `pos1` the region always lies inside the chain, so the only handles are the raw TSV's `chain_n_res` against the length of the molecule that produced the positions, and its `hotspot<k>_resname` / `_flank` against that molecule. |
| `--n-hotspots` | `1` | How many hotspots, most outward first. |
| `--min-sep` | `4` | Minimum separation in residues ALONG THE CHAIN between two chosen hotspots, greedy in rank order. A convention: an alpha helix turns every about 3.6 residues, so hotspots 4 apart sit about one turn apart. Irrelevant for `--n-hotspots 1`; `1` allows adjacent residues. |
| `--max-fit-rmsd` | `1.0` | Largest accepted RMSD (A) of the n-1 non-reference chains' CA from the images of `--chain`. |
| `--max-axis-dev` | `2.0` | Largest accepted disagreement (degrees) between the chain-to-chain rotation axes. |
| `--max-angle-dev` | `2.0` | Largest accepted deviation (degrees) of a rotation angle from the nearest multiple of 360/n. |
| `--designs-per-task` | `100` | Designs per task (amortises the container cold start). |

Ranking: the perpendicular distance of each candidate's CA from the fitted axis, descending; ties broken by the lower position; the top `--n-hotspots` subject to `--min-sep`.

## Numbering: the traps that make a correct number land on the wrong residue

With only `hotspot<k>_res_id` in the table, the one number to reason about is **the AUTH residue number of the ASSEMBLY file** (PDB residue number, mmCIF `auth_seq_id`); it is also the frame `--region` is written in by default. The user reports, from their own data, that it lines up with the monomer they hand to the design tool. **That is the user's confirmation for their pipeline; it is not a property the tool checks.** The monomer file the design tool receives is its own numbering: generators renumber every chain from 1 (rfd3, rfd4proteina, Boltz), and a monomer cut out of an assembly may carry other numbers than the assembly file. Whether the number is the right residue in THAT file is the caller's to check, and the tool cannot: it never sees the monomer.

The raw TSV is where to look, because the table no longer carries it: `hotspot<k>_flank` is the one-letter motif of the chain from the pick minus 2 to plus 2 (5 characters, the pick in the middle, `-` past a terminus, `X` for an unknown residue), read from the assembly file's chain; look up the number you will use in the monomer's sequence and compare the 5-letter window with `_flank` (a match is strong evidence; `_resname` alone matches by chance one time in about 20). The same TSV holds `hotspot<k>_pos1` (1-based position along the chain in file order, amino acids only) and `hotspot<k>_label_seq_id` (the mmCIF `label_seq_id`, NA for a PDB input), which is the id an rfd4proteina spec actually uses: it equals `res_id` only when the file's label and auth numbering coincide.

## Using a hotspot column in a spec

rfd4proteina `C_HOT` is atom-level; the single-atom form uses the table's column:

```yaml
C_HOT:
  true:
    - select: "sel('A/*/{outerpick_hotspot1_res_id}/[CA]')"
```

`A` is the chain of the file the design tool receives (the monomer). **This is right when that monomer keeps the assembly's auth numbering, which is the user's case**, and rfd4proteina spec ids are `label_seq_id`, so it additionally relies on the monomer CIF's `label_seq_id` equalling that number. If the monomer is renumbered, read `_pos1` or `_label_seq_id` from the raw TSV instead; the table does not carry them. **The frame is the caller's to confirm on one design before fanning out.** rfd3 `select_hotspots` takes an atom-level dict (`A{outerpick_hotspot1_res_id}: CA` in block YAML, where `A` is the input file's chain and the number is that file's own numbering); that form with a column island has not been run in this workbench, so probe it on one design first. A spec that names `hotspot2` needs the run to have used `--n-hotspots 2` or more, otherwise the column does not exist. Filter to `outerpick_status == "OK"` before any run that reads these columns.

## Traps, each with its signature

- **`Submitting N designs` is far under the table's row count.** The driver counts manifest rows, which are tasks of up to `--designs-per-task` designs: `Submitting 1 designs` for four rows is correct here. Check the row count at collect (`Collected N row(s)`), not at submit.
- **A downstream `{expr}` aborts with `column 'outerpick_hotspot1_res_id' not found (or empty) in lineage`.** The row is an error row (NA `res_id`) and the ordinary lookup has nothing to resolve. Filter to `outerpick_status == "OK"` with `-f` first. (outerpick's own `--region` islands do not abort: they give an error row for that design.)
- **A downstream `{expr}` (an rfd4proteina template, say) silently resolves to an ancestor's hotspot.** Every other tool resolves islands with the ordinary lookup, which returns the nearest NON-NULL value up the lineage, so if an earlier outerpick leaf of the same label ran on an ancestor table, a row whose own `res_id` is NA picks up that ancestor's id and the design is built against another residue. Signature: a child's `res_id` equal to its parent's although the child's `outerpick_status` is an error. Use one `-l` per variant and filter on `OK` before the hand-off.
- **`res_id` reads as `22.0` in a table that has any error row.** pandas turns an integer column holding NA into floats; the column is integral when every row is OK. An `{expr}` island resolves `22.0` to 22 (checked on a local run), so this is cosmetic.
- **Every row is an error with `... not the same molecule`.** The file holds a target, binder or partner chain besides the Cn protomers. Cut the assembly down first.
- **Every row is `error: ... superposes on --chain`, or the status says the chains do not form the Cn you expect.** Two protomers share coordinates in the file, or the file holds only part of the ring. The status text names the measured value.
- **An error row of `CA of the assembly sit N A from the ideal Cn ...` on a prediction.** The limit is a gate: raise `--max-fit-rmsd` knowingly (N is in the status text) and check the picked residue against the raw TSV's radius and runner-up before using it.
- **`error: region A-B (auth frame) names N residue(s) chain 'X' does not have`** on a chain with a numbering gap (a chain break) or a shifted frame: split the range into two that skip the gap, or fix the frame.
- **`error: could not resolve --region ...` or a run that raises `resolved for NONE of the designs`.** A blank own cell for that design, a column nowhere in the lineage, or a `{table.column}` island (use the bare column name).
- **A rerun of some designs under the same label does not change the table until a forced collect.** `sapia collect` leaves rows that are already `OK` alone (framework behaviour); `sapia collect outerpick <run_dir> -t table1 --force` takes the newer submission's rows. Designs the newer submission has no result file for keep the older submission's result.
- **A rerun with a smaller `--n-hotspots` under the same label leaves the old higher-k `res_id` columns as they were.** prosapia writes only the columns an update carries, so `outerpick_hotspot2_res_id` of the larger run keeps its old values beside the new status. Use a new `-l` per variant.
- **A run limited with `-w` or `-f`, then a plain `sapia collect`, turns the status of rows no submission left a result file for into `missing`.** The framework stamps `missing` on every ready design that no submission of the leaf has a result file for, and writes NA into the other columns that collect writes for other rows, so an earlier `error:` message of such a row (non-OK, and so in the ready set) is overwritten by `missing`. Rows already `OK` are not in the ready set and are untouched unless collect is forced; a design with a result file in ANY submission is answered by it.
- **A leaf collected by the PREVIOUS version of this tool keeps its old columns.** That version wrote `sym_order`, `n_chains`, `axis_*`, `fit_rmsd`, `hotspot<k>_flank` and many other columns; prosapia writes only the columns an update carries and the tool does not delete columns, so on re-collecting into the same leaf the old columns stay beside the new `res_id` with their OLD values (and stale values for the designs that are rerun). Use a new `-l`, or drop the old `outerpick_*` columns by hand, when re-collecting. The old values were measured by the same gates, but a row rerun now no longer updates them.
- **The table records nothing about how a leaf was produced.** Not `-i`, not `--chain`, not `--region`, not `--region-frame`, not `--n-hotspots`, `--min-sep` or the three tolerance flags (the raw TSVs echo most of them). Use a new `-l` whenever the assembly column, the chain, the region, the frame or the gates change, or two different questions share one set of columns.

## Columns collected

Prefix `outerpick_` (plus `-l` label: `outerpick_<label>_<field>`).

| Column | Meaning | Type and direction | How to read it |
| --- | --- | --- | --- |
| `outerpick_status` | `OK`, `error: <reason>` or `missing` | | **`OK` is the only proof of success.** An error row's text carries the measured gate values. `missing`: no submission left a result file for the design |
| `outerpick_hotspot<k>_res_id` | the picked residue, as the assembly file numbers it (PDB residue number / mmCIF `auth_seq_id`) | integer; k = 1 is the most outward | usable in `{expr}`; **NA on every error and missing row, never 0** |
| `outerpick_path` | the framework's own column | always empty | no artifact; ignore |

Nothing else with the `outerpick_` prefix is written. The raw TSVs under `.submissions/NN/` hold the rest (see "What the table holds"); their fields are not table columns.

## A filter a caller writes

```python
def apply_filter(df):
    return df[df["outerpick_status"] == "OK"]
```

Run a filter like this before any run whose `{expr}` reads an `outerpick_hotspot<k>_res_id` column.

## Invariants a worker can check on the first real leaf

Real checks (independent of the tool's own arithmetic), reading only the table and the files:

- **The residue identity at the picked number**: read residue `hotspot1_res_id` of `--chain` straight from the assembly file and confirm it exists; compare the raw TSV's `hotspot1_resname` and `_flank` with it, and with the **monomer file the design tool receives** at the number used in the spec.
- **A hand recompute of the choice with no axis fit**: for an exact Cn the centroid of the n images of one residue's CA lies ON the axis and the images are coplanar perpendicular to it, so with rho_r = the distance from the `--chain` CA of residue r to the mean of that residue's CA over all n chains, `argmax rho_r` over the region must equal `hotspot1_res_id`. For `hotspot2`, the same over residues at least `--min-sep` positions from `hotspot1`. On a loosely symmetric model the centroid is only near the axis and a near-tie can flip.
- **The order against the generator**: the raw TSV's `n_chains` / `sym_order` against the Cn order the assembly was generated with.
- **Rigid-motion invariance**: moving a whole assembly by an arbitrary rotation and translation must leave every `res_id` unchanged.
- **Break-it inputs that must error with every `res_id` NA**: a monomer (one chain), an assembly with a non-Cn arrangement (a dihedral, or one chain moved), a `--region` naming a residue the chain lacks, and a `--region` island whose own cell is blank on one row while an ancestor has a value (that row must error, not inherit).

## What it is blind to

- **Exposure, reach and clashes.** The picked residue may be buried in its own fold, behind a neighbouring protomer's helix, or unreachable by the linker length. Nothing here measures it. Exposure and burial: hbcheck's side-chain relative SASA gives a number for chosen positions; reach: linkpath's route length between termini; clashes with the rest of the ring: ringfit, or a prediction of the final design.
- **Termini and disorder.** The farthest CA is often a frayed terminus or a low-confidence loop, and the table does not say. The raw TSV carries `hotspot<k>_is_terminal` (the terminus of the file's chain only, not of the molecule it was cut from) and `hotspot<k>_bfactor` (pLDDT on a 0-100 scale only for AF3-style files; Boltz and generator files may use another scale or a constant, and a constant B says nothing).
- **That the hotspot steers the linker.** Whether a single-atom hotspot on the picked residue moves a design model's linker to the outside is an empirical result of the user's own probe, not something this tool establishes or guarantees.
- **Side-chain direction.** The ranking atom is CA. A residue with its side chain turned inward can win.
- **How sharp the choice is.** Near-ties are normal (a helix crest between two residues): the best residue can be almost as far out as its neighbour. The raw TSV's `hotspot1_radius_margin` is the gap to the best other region residue; the table does not carry it, and it says nothing about sensitivity to the axis fit.
- **The monomer's own numbering.** The tool never sees the file the design tool receives (see Numbering).
- **Anything outside the region.** A far better residue outside `--region` is invisible by design.
- **Mirror and handedness.** The fit rejects an improper (mirrored) chain through the RMSD gate; it says nothing about whether the assembly is the one you meant.
