---
name: atomprobe
description: >-
  What do a few NAMED ATOMS of one chain of a predicted structure look like, per design: how confident (mean B), how far from the same atoms in a reference structure of the same design (RMSD after a CA superposition, no refit, equivalent atoms such as ASP OD1/OD2 matched either way), and how close to a binder chain (closest heavy-atom pair, binder atoms within a cutoff, polar and basic-nitrogen counts)? An update tool that reads a structure column plus a reference-structure column and writes `<group>_*` columns per atom group you define with repeatable `--group NAME:CHAIN:RESIDUES:ATOMS`. Load before composing an atomprobe run, and before reading any `_rmsd_fitframe`, `_mean_b` or `_n_polar`: `_mean_b` is pLDDT only for AF3-style files, the RMSD is measured in the frame of the fit chains only and is comparable with no other RMSD, and `_n_polar` and `_n_basic` are distance proxies (no angles, no protonation, HIS not counted).
---

# atomprobe

**Custom tool** (lives in `tools/atomprobe/`). `action: update`, `-t` required, CPU only (the builder forces `gpus_per_task = 0`), runs on Modal and on SLURM. It measures atom groups, which is the gap the neighbouring tools leave: `epitope` is residue-level contact (it cannot separate a carboxylate from the backbone of the same residue), `chainsel` reports a mean B per residue group but cannot select atoms and does no RMSD, `dockq` and `usalign` score whole poses and whole structures, not atom groups.

## Premise, and when the numbers are meaningless

One predicted structure (`-i`) and one reference structure of the same design (`--ref-col`), chains carrying the same letters, residues pairing by chain letter and residue number. Residue NAMES must agree at every fitted and every grouped position: a disagreement is an `error:` row, never a plausible RMSD. Every refusal is an `error:` row with every column NA (NA is never 0); the status text carries the numbers.

Rules the tool enforces, each an `error:` row when broken:

- **Equivalent atoms are labelled arbitrarily** by AF3 and by generators (ASP OD1/OD2, GLU OE1/OE2, ARG NH1/NH2, VAL CG1/CG2, LEU CD1/CD2, PHE and TYR CD1/CD2 with CE1/CE2). For every residue whose group holds BOTH atoms of such a pair, the tool takes, per residue, the lower-error of the two assignments after the fit (the pairs of a PHE or TYR flip together, never independently) and counts the residues that used the swapped assignment in `<g>_n_swapped`. A group holding only ONE member of a pair for a residue is refused (name, residue and atom in the message): include both. A group that holds only the CD pair of a TYR is matched on that pair alone. The audit TSV's `ref_atom` column names the reference atom actually compared. `_mean_b` and every contact column use the input only and are unaffected; `<g>_closest` may name either member of an equivalent pair.
- **A repeated residue number in a raw chain** (a reused chain letter, insertion codes, alternative residue identities) is refused before any altloc filtering, which would otherwise drop the second copy silently. Input and reference are both checked.
- **A group chain that is not a fit chain must have the same residue count in input and reference** (both counts in the message). Group residues are otherwise checked only at the grouped positions, so a chain letter that means the binder in one file and the peptide in the other is caught here.

The numbers are meaningless when:

- the reference is not the same design's model (the fit is clean and the RMSD is about nothing; the tool cannot tell);
- the fit chains move relative to the group (a flexible peptide is judged in the frame of the fit chains only, so a rigid-body shift of the peptide reads as RMSD);
- `_mean_b` is read as confidence on a file whose B is not confidence.

| input file | `_mean_b` means | honest columns |
| --- | --- | --- |
| AlphaFold3-style output (B = pLDDT) | mean pLDDT of the group atoms, higher = more confident | all |
| a generator output (RFD4, rfd3) | whatever the generator wrote (often a constant); not confidence | `_rmsd_fitframe`, `_min_dist`, counts; ignore `_mean_b` |
| any other predictor | unknown: open one file and look at the B column before trusting it | check first |

A file with no B variation is not an error: `_mean_b` is then that constant. `input_b_min` and `input_b_max` (over all non-water heavy atoms of the first model of the input) show it in the table: an AF3 file shows a wide span, a generator file `min == max`.

Residue numbers are what gemmi reads (auth numbering for mmCIF; CIF is converted to PDB first by `ensure_pdb`). Chains are one letter or digit. Residues are matched by number only: a chain holding two residues with the same number (insertion codes) is an error row.

## Trust columns, read before the science

| column | expected | if it is off |
| --- | --- | --- |
| `fit_n_ca` | the number of CA atoms you expect to fit on (the sum of the fit ranges and chain lengths). A range entry (`A:1-180`) must find every position in both files; a whole-chain entry (`B`) only requires the same set of CA residue numbers in both | compare it with the count you expect: a whole-chain entry cannot tell a chain that lost residues in both files from a complete one. Prefer explicit ranges |
| `fit_rmsd` | small, on the scale of the structures' agreement over the fitted chains; the number is a property of the pair, read its distribution across designs | a design far above its batch has a poor frame: every `_rmsd_fitframe` of that row is measured in it |
| `input_b_min`, `input_b_max` | the B span over all non-water heavy atoms of the first model of the input: wide for a predictor that writes confidence, `min == max` for a generator file | `min == max` means `_mean_b` is a constant and says nothing about confidence |
| `groups_found` | the groups as resolved in the INPUT: `name=C6[ASP]:CB,CG,OD1,OD2;mid=C4-8[GLY,ALA,ASP,GLY,VAL]:N,CA,C,O`. Eyeball the residue names against the sequence you expect at those positions | names that are not the residues you meant mean the numbering is not what you assumed |
| `binder_chain`, `binder_n_res` | the letter you passed and the residue count of that chain in the input; both NA without a contact group | `binder_n_res` against the binder length you expect: a swapped binder letter shows here (a 10-residue chain where a 100-residue binder should be) and in `<g>_closest` |

## The question and the threshold that belongs to it

- Is the atom group confident, and is it where the reference has it? `_mean_b` (higher = more confident, AF3-style files only) and `_rmsd_fitframe` (A, lower = closer to the reference, no refit). Thresholds are not conventional here; take them from the measured distribution of the batch.
- Does the group sit close to a given binder chain, and with which kind of neighbour? `_min_dist` (A, smaller = closer), `_closest`, `_n_within`, `_n_polar`, `_n_basic`. `--contact-cutoff` 4.0 and `--polar-cutoff` 3.5 are distance conventions for contact and for a hydrogen-bond or salt-bridge proxy, not energies.

## Invocation and flags

```
sapia run atomprobe <run_dir> -t <table> -i <predicted structure column> --ref-col <reference structure column> \
    --fit-chains A:1-180,B \
    --group asp6sc:C:6:CB,CG,OD1,OD2 --group asp6co:C:6:OD1,OD2 \
    --group mid:C:4-8:backbone --group pep:C:1-10:backbone \
    --contact-group asp6co --binder-chain D -l <label>
sapia collect atomprobe <run_dir> -t <table> -l <label>
```

Intended use on a predicted complex of chains A (heavy chain, 281 residues), B (b2m, 99), C (peptide, 10), D (binder; chain C in a peptide-free complex, so the binder chain letter is a flag) against the RFD4 output as reference: `-i alphafold3_fold1_path --ref-col rfd4proteina_path`. The group definitions above are an example; none is a default.

| flag | default | meaning |
| --- | --- | --- |
| `-i/--input-column` | **sentinel `not applicable`: the run refuses without it** | the predicted structure column; row first, then up the lineage |
| `--ref-col` | none, required | the reference structure column, same resolution; must differ from `-i`, and a design whose two paths are the same file is an error row |
| `--fit-chains` | none, required | CA superposition set, comma-separated: `A` (every residue of chain A with a CA, which must be the same residue numbers in both files) or `A:1-180` (a range, every position must exist in both files); one entry per chain |
| `--group NAME:CHAIN:RESIDUES:ATOMS` | none, at least one | repeatable. NAME lowercase letters and digits, starting with a letter, no underscore (it is part of the column names); `fit`, `groups`, `binder` are reserved. CHAIN one letter or digit. RESIDUES `6` or `4-8`. ATOMS comma-separated (`CB,CG,OD1,OD2`) or the word `backbone` for N,CA,C,O. Every atom of every residue must exist in both files |
| `--contact-group NAME` | none | repeatable; must be a `--group` NAME; adds the five closest-approach columns |
| `--binder-chain` | none | required with `--contact-group`, refused without it; must not be a fit chain or a group chain. Read from the INPUT |
| `--contact-cutoff` | 4.0 A | heavy-atom distance, inclusive, for `_n_within` and `_n_basic` |
| `--polar-cutoff` | 3.5 A | distance, inclusive, for `_n_polar` |
| `--min-fit-ca` | 10 | fewest CA atoms in the superposition (at least 3); fewer is an error row stating the number |
| `--designs-per-task` | 20 | designs per task; the work is milliseconds per design |
| `-l/--dir-label` | empty | leaf `atomprobe_<label>`; columns are `atomprobe_<label>_<column>` |

Resources: 2 CPUs, 4 GB, 30 minutes. Modal: `debian_slim + gemmi + numpy`, nothing else, no volumes. SLURM: the task script calls `sapia_activate_workspace`, so it runs in the env `sapia` was submitted from (the workspace venv on vib, the image on Modal), so it needs **no `[activation]` entry in `prosapia.toml` and no activation script at all** — the workspace venv already carries gemmi and numpy. `{expr}` islands are not supported in any flag (braces fail to parse).

## Traps, each with its signature

- **A changed flag under the same `-l`** is refused at submit: `already holds atomprobe rows measured with different flags ({...})`, listing the keys that differ. Collect reads one set of column names per leaf, so use a new `-l`. A leaf collected under different cutoffs, groups or fit set is not comparable with the new one.
- **`-i` forgotten**: `atomprobe has no default input column` and nothing is submitted.
- **A whole-chain fit against a truncated reference** (`--fit-chains A` while the reference holds only part of A): `fit chain A: 281 residues with a CA in the input (1-281) but 180 in the reference`. Give the range (`A:1-180`).
- **A wrong binder letter that exists in the file is not an error.** Chain C of a peptide-free complex and chain C of a peptide complex are different molecules. Read `binder_n_res` and `<g>_closest` (binder residue name and number) against what you believe the binder is; a missing letter is `chain Z is absent from the input structure (chains: ...)`.
- **A reference of the wrong design is not detected** unless a residue name differs at a fitted or grouped position; a same-sequence different backbone gives a clean fit and a meaningless RMSD.
- **`_n_polar` is NA, not 0, for a group with no oxygen atom** (nothing to measure from). A real 0 on a group with oxygens means no binder N or O within the cutoff.
- **`_n_polar` counts every binder N or O**, including backbone atoms and oxygens (an O...O pair is counted although two acceptors do not bond). It is a distance proxy.
- **`_n_basic` counts LYS NZ and ARG NE, NH1, NH2 only. HIS is not counted** (its protonation state is the question, not an input). A histidine ND1/NE2 within the cutoff appears in `_n_within` and, if within the polar cutoff of a group oxygen, in `_n_polar`.
- **Binder atoms are every non-water atom of the binder chain**, a ligand or metal included.
- **The C-terminal O of a chain's last residue is not an equivalent pair with OXT**: a predictor and a generator may label the two terminal oxygens differently, and the tool does not swap them. A backbone group that includes the LAST residue of a chain can read up to about 0.35 A too high on a 40-atom peptide group, and `_n_swapped` will not show it. End such a group one residue earlier if the number matters.
- **Ties** in `_closest` go to the first group atom in the order you listed the group atoms, then the first binder atom in file order.
- **A blank own `-i` cell** gets no row-level status: the collect-time `ctx.ready` drops a row whose input cell is blank on the table, so the row is simply not collected. A `status == "OK"` filter excludes it.
- **The same flags spelled differently are one set** for the leaf guard (`A:1-180, B` and `A:1-180,B`, atom case): the signature uses the canonical form.
- **A `_rmsd_fitframe` is comparable with nothing else**: not with `usalign` rmsd, DockQ LRMSD, or this tool's own `fit_rmsd` (different atoms, different frame, equivalent-atom matching).
- **Error rows hold NA in every column, trust columns included**; the numbers that diagnosed the failure are in the status text. The resume skip only skips `OK` rows, so an error row is retried on the next `run`.
- gemmi is pinned to 0.7.5 in the Modal image (reader behaviour on repeated chain blocks was measured on that version).
- Counts are integers on every OK row; in a table that also holds an NA row, pandas reads them back as floats (`== 1` still works).

## Columns collected

All columns are `atomprobe_<label>_<name>`. `_status`: `OK` is the only proof of success; `error: ...` for an absent chain, residue or atom (the group, residue and structure are named), a residue-name mismatch, too few CA atoms, a circular reference, an unresolved path, a crashed worker; `missing` when no result file exists. `_path` is the per-design audit TSV `<name>_atoms.tsv` in the submission directory: one row per group atom with `group, chain, resnum, resname, atom, ref_atom, b, disp_to_ref, nearest_binder, nearest_binder_dist` (the last two cover every group atom whenever `--binder-chain` is given, not only contact groups, and are empty otherwise). The audit TSV also carries `ref_atom`, the reference atom actually compared after the equivalent-atom choice.

Trust columns first.

| column | type | meaning | sign and direction |
| --- | --- | --- | --- |
| `fit_n_ca` (trust) | int | CA atoms in the superposition | count; fixed by the files and flags |
| `fit_rmsd` (trust) | float, A | RMSD of those CA atoms after the fit | lower = the two structures agree on the fit chains |
| `groups_found` (trust) | string | the groups as resolved in the input, `name=<chain><residues>[<names>]:<atoms>` joined by `;` | read against the sequence you expect |
| `input_b_min` (trust) | float | smallest B over all non-water heavy atoms of the first model of the input structure | NA on error rows; with `input_b_max`, `min == max` marks a file whose B is not confidence |
| `input_b_max` (trust) | float | largest B over the same atoms | as above |
| `binder_chain` (trust) | string | the binder chain used | NA without a contact group |
| `binder_n_res` (trust) | int | residues of the binder chain in the input | count; NA without a contact group |
| `<g>_n_atoms` | int | atoms measured in group `<g>` | count |
| `<g>_mean_b` | float | arithmetic mean of the B-factors of the group atoms in the INPUT | higher = more confident only when B is pLDDT (AF3-style files) |
| `<g>_rmsd_fitframe` | float, A | sqrt of the mean squared distance between the group atoms (input, moved by the CA fit) and the same atoms of the reference, equivalent atoms matched per residue in the better assignment; no refit on the group | lower = closer to the reference; 0 is a real value; never NA on an OK row. Not comparable with `usalign` rmsd, DockQ LRMSD or `fit_rmsd` |
| `<g>_n_swapped` | int | residues of the group where the swapped assignment of equivalent atoms was used | count; 0 is a real value (none needed it, or the group has no equivalent pair) |
| `<g>_min_dist` | float, A | smallest heavy-atom distance from any group atom to any binder atom (contact groups) | smaller = closer; rounded to 0.001 A |
| `<g>_closest` | string | that pair, `<binder chain+res>:<resname>:<atom>~<group chain+res>:<atom>`, e.g. `D45:LYS:NZ~C6:OD1` | identity of the closest approach |
| `<g>_n_within` | int | binder heavy ATOMS (not pairs, not residues) within `--contact-cutoff` of any group atom | higher = more binder next to the group; a bidentate ARG reads 2 |
| `<g>_n_polar` | int | binder N or O atoms within `--polar-cutoff` of any group OXYGEN atom | hydrogen-bond or salt-bridge proxy; NA when the group has no oxygen |
| `<g>_n_basic` | int | binder basic nitrogen ATOMS (LYS NZ, ARG NE/NH1/NH2) within `--contact-cutoff` of any group atom | salt-bridge proxy; HIS not counted; a bidentate ARG reads 2 |

`<g>` is the group NAME. Distances are rounded to 0.001 A before any comparison, so `<g>_n_within >= 1` exactly when `<g>_min_dist <= --contact-cutoff`.

## A filter expression

```python
def apply_filter(df):
    p = "atomprobe_fold1_"
    return df[
        (df[p + "status"] == "OK")
        & (df[p + "asp6sc_mean_b"] >= B_MIN)
        & (df[p + "mid_rmsd_fitframe"] <= RMSD_MAX)
        & (df[p + "asp6co_min_dist"] <= 4.0)
        & (df[p + "asp6co_n_basic"] >= 1)
    ]
```

`B_MIN` and `RMSD_MAX` are set from the measured distribution of the batch; the skill gives no threshold. `4.0` is the default `--contact-cutoff`, so the third line is `asp6co_n_within >= 1` written as a distance. Replace `fold1` with the label.

## Invariants a worker can check

Real checks (independent of the code under test):

- `fit_n_ca` against a count of CA atoms of the fit chains and ranges taken from the raw reference file.
- One group's `_rmsd_fitframe`: load both raw files, superpose on the same CA pairs with an independent implementation, take the RMSD of the group atoms by hand.
- One `_min_dist` and `_closest`: take the two atoms' coordinates from the raw input file and measure.
- `_mean_b` of one group: the B column of those atoms in the raw input file.
- `groups_found` residue names against the known sequence at those positions.
- A reference with one residue moved by a known vector: that group's `_rmsd_fitframe` equals the vector length (and the others read 0 to the file's coordinate precision).
- A reference built from the input with the two oxygens of an ASP swapped: that group reads `_rmsd_fitframe` 0 and `_n_swapped` 1; a PHE/TYR ring flipped jointly also reads 0, one pair swapped alone does not.
- A random proper rotation plus translation of the whole input as the reference: `fit_rmsd` and every group RMSD 0 to the coordinate precision; a mirrored copy gives a clearly non-zero `fit_rmsd`.
- `input_b_min` and `input_b_max` against the raw input's B column.
- Break-it inputs, each an `error:` row with NA numbers: a group holding one oxygen of a carboxylate; a chain letter that is longer in the input than in the reference and is not a fit chain; a raw file that reuses a chain letter; a reference with one grouped residue renamed; one grouped atom deleted from the reference; a reference equal to the input file; `--min-fit-ca` above `fit_n_ca`. Refused at submit: a binder chain that is a fit chain, duplicate group names, a `--contact-group` that is not a group.

Consistency only, proves nothing about correctness: `_n_within >= 1` iff `_min_dist <= cutoff` (both come from one matrix); `fit_n_ca` equal to the `--fit-chains` sizes of the same file (the flags define both).

## What it is blind to

- Energy and hydrogen-bond geometry: `_n_polar` and `_n_basic` use heavy-atom distances only (no angle, no protonation state, no hydrogens). `pyrosetta` and `alascan` answer energy questions.
- Whole-pose correctness and the binding mode of the whole peptide: `dockq`, `usalign`.
- Residue-level contact and which target residues the binder touches: `epitope`.
- Confidence about the right thing: `_mean_b` is the predictor's per-atom number, not evidence the placement is right; for AF3 the chain-pair and interface confidences are `af3conf`.
- Frame: `_rmsd_fitframe` is in the frame of the fit chains. A group that moved because the fit chains moved is invisible, and so is a reference that is itself a prediction of the same sequence.
- A group atom that is absent is an error, so a partially modelled residue cannot be measured at all here.
