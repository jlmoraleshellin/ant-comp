---
name: ringbuild
description: >-
  How do I turn ONE chain "repeat | linker | repeat" cut out of a Cn complex into a chain of q repeats (repeat-linker-repeat-linker-repeat-linker) and the whole reduced ring of N/q such chains, written in the frame of the ORIGINAL complex, ready for sequence design with a chain tie? An update tool: takes the design column (`-i`, `--chain` default A), `--ref-col` (the original full Cn complex, resolved per design up the lineage), `--ref-chains` (default A,B), `--repeat-length`, `--skip-first`, `--repeats-per-chain`, and exactly one tail flag, all required (`--linker-length` is an optional check); places the design on the reference by one joint fit, builds the rest with the reference's own EXACT step (N is the reference's chain count) and writes one PDB or mmCIF per design. The table gets only `ringbuild_status` and `ringbuild_path`; the diagnostics stay in the raw per-design TSVs and in the status text of an error row. Load before composing a ringbuild run and before trusting a ring file: it has NOT been run on real data; a wrong `--skip-first` is caught exactly only by `--linker-length` (and on helical or tandem repeats by no geometry at all); a full tail overlaps the next chain by construction; the tail is measured, never checked for clashes.
---

# ringbuild

**Custom tool** (`tools/ringbuild/`, not bundled with prosapia). **`action: update`**: the row keeps its identity, no child table; the written file's path is annotated onto it. **Required, no default: `-t`, `-i/--input-column` (the builder refuses the run and lists the table's `_path` columns), `--ref-col`, `--repeat-length`, `--skip-first`, `--repeats-per-chain` and exactly one of `--tail-full` / `--tail-trim K` / `--no-tail`** (the tail group is an argparse required group: no silent default tail). `--linker-length` is optional. `--chain` defaults to `A` and `--ref-chains` to `A,B`. CPU only: the builder forces `gpus_per_task = 0`, so `-g 0` is never needed. Runs on **both executors**: `modal_image.py` ships (`debian_slim` + `gemmi==0.7.5` + `numpy`), and on vib the task script calls `sapia_activate_workspace`, so it runs in the submitting venv and needs no `[activation]` entry in `prosapia.toml` and no activation script (same as outerpick). Fast: **from the development suite on synthetic input** (local machine, file I/O included, the reference read once per task), one design with N = 12, 150-residue repeats and a 30-residue linker, q = 3, took a median of about 45 ms for backbone-only atoms and about 120 ms with 8 atoms per residue, packed `--designs-per-task` (default 100) per task. That suite is not in the repo, and every numeric claim in this skill that is not a default comes from it, on synthetic rings.

It answers one question: **given a design chain that holds two neighbouring repeats of a Cn complex joined by a generated linker, and the complex it was cut from, what is the same ring when each chain holds q repeats, written on top of the original?** Because the complex is Cn, the linker between ANY two neighbours is the same linker rotated by one ring step, so the pair extends to `repeat-linker-repeat-linker-repeat-linker` and the whole ring becomes N/q chains, each the asymmetric unit of a smaller ring. Nothing about the ring order or the repeat count is hard-coded. A worked example with a real-campaign shape is further down, labelled as an example. Campaign sequencing lives in the campaign log, the run loop in `running-a-step`, commissioning in `verifying-a-tool`.

**Verification status.** **This tool has NOT been run on real data.** It has a development suite on synthetic exact rings (not in the repo) whose truth is an independently built Cn ring (see "Invariants a worker can check"); that proves the arithmetic, the layout and the file writing, and nothing about a real generator's output: its chain letters, whether the repeats keep their backbone, what `place_rmsd` and `place_pair_dev` read on it, or whether W and d are what the contig says. It has been through two source reviews, and the gates below are the result; it still needs `tool-reviewer` on the changed code and then a worker run on real data under a `verification` label (`verifying-a-tool`) before a campaign uses a ring file.

## What the table holds, and where the numbers went

The collected table carries exactly two things: **`ringbuild_status`** (`OK`, `error: ...` or `missing`) and **`ringbuild_path`** (the written ring file; **empty on every row that is not `OK`**, never a path from an earlier run under the same label: every design a submission lists is overwritten, path included). With `-l` the prefix is `ringbuild_<label>_`. Nothing else is written: no ring order, chain count, segment length, fit quality, axis or distance. Detecting a bad input is the tool's job; annotating a good one with what the user already knows is not.

The tool still **measures** all of that and **gates** on it. The numbers live in two places: **the status text of an error row** (a failed gate names the measured value, for example `the design does not superpose on the reference: CA rmsd 4.28 A over 120 pairs (R_a 1..60 on chain 'A', R_b on chain 'B' positions 4..60; limit 1 A, --max-fit-rmsd)`) and **the raw per-design TSVs on disk**, `<run_dir>/<table>/ringbuild[_<label>]/.submissions/NN/<name>.tsv`, one row each, next to the ring files `<name>.pdb|cif` (see "Columns collected"). The ring file itself holds only the atoms.

## Premise, and when its numbers are meaningless

Every design was cut from a proper Cn complex, the **reference** (`--ref-col`: every protomer, one file, the ORIGINAL complex). The design is one structure file (PDB or mmCIF) holding **one polymer chain (`--chain`, default A) laid out, in FILE ORDER and counting amino acids only, as `R_a | linker | R_b`**: positions 1..W are the first repeat (W = `--repeat-length`); the last W-d positions are the second repeat (d = `--skip-first`), which lacks the first d residues of the repeat because the generator's linker replaced them; everything in between is the linker, of any length >= 1, which may differ per design (linker length = n - 2W + d, n = residues of the chain). **R_a was cut from reference chain 1 (positions 1..W) and R_b from reference chain 2 (positions d+1..W)**, the two chains named by `--ref-chains` (default `A,B`, in that order), and the two must be NEIGHBOURS in the ring. **Cyclic (Cn) only.** Other chains, ligands, waters and hydrogens of either file are ignored and not written; a residue of the design chain or of a reference chain that is neither an amino acid nor water is an **error row** (it would shift every later position).

**Chain tie in sequence design.** The ring file has N/q chains of identical length and residue names. ProteinMPNN `--symmetry N/q` (or `auto`) ties those N/q chains position by position and **does NOT tie the q repeats within a chain**: R_a, R_b, R_c of chain A are designed independently, which is the intended design when each chain is the asymmetric unit of the smaller ring (`--tied-positions` is mutually exclusive with `--symmetry`).

**How N and the step are obtained.** N is **the number of polymer chains of the reference, exactly, never inferred from an angle**. The reference's chains must be the same molecule (equal length and sequence, else an error naming the offender). The tool fits the exact Cn from the reference alone (outerpick's machinery: axis line, per-chain signed angle in multiples of 360/N, gates `--max-ref-rmsd` 1.0 A, `--max-axis-dev` 2.0 deg, `--max-angle-dev` 2.0 deg, all about the REFERENCE), requires both `--ref-chains` to exist and to have length W (this is what catches a wrong W), and requires chain 2 to be one step from chain 1 (+1 or -1 mod N). That step index sets the sign of the ring step S, a rotation by +-360/N about the reference axis taking chain 1 to chain 2; `--ref-chains B,A` reverses it and builds the ring the other way round. **q must divide N.**

**N is cross-checked from the design itself.** The rotation angle of the Kabsch fit of the DESIGN's R_a (CA, positions d+1..W) onto its R_b (positions 1..W-d) must be within `--max-angle-dev` of 360/N (the design's repeats keep the generator's backbone, so this should hold to well under a degree; it is recorded as `design_angle`). It is an independent cross-check of N and catches **a reference of another order** (a C11 or C13 of the same repeat passes the 1 A fit gate at a small ring radius: in the suite a C13 reference read 2.31 deg off and was stopped only by this check), **a wrong `--ref-chains` pair**, and **a stale or wrong lineage reference**. It cannot see an error smaller than `--max-angle-dev`: at N = 12 that is 2 deg, wider than the 2.3 deg between C12 and C13, so tighten the flag if the design is known to be clean.

**The design is placed on the reference** by ONE joint rigid Kabsch (CA, no reflection): R_a onto chain 1 at 1..W and R_b onto chain 2 at d+1..W, 2W-d pairs, applied to the whole design chain (all atoms). **The written ring is therefore in the reference complex's frame**: its repeats sit on the reference's monomers (modulo the d trimmed residues), so it overlays the original model and a downstream clash or comparison tool sees the same frame. Chain A's first n residues are the design's own coordinates, moved rigidly; everything added is generated by the exact step.

| Situation | What happens |
| --- | --- |
| `--ref-col` cannot be resolved for this design (blank own cell when the table has the column; nowhere in the lineage when it lacks it) | **Error row for that design** (`could not resolve --ref-col ...`), the rest of the run proceeds; never another design's reference. If NO design resolves the builder raises, naming the likely cause |
| The reference file is missing or unreadable | Error row (`reference missing: ...`) |
| The reference holds a chain that is not the same molecule (a partner, a binder), or only one polymer chain | Error row naming the offending chain (`reference chain 'M' has 30 residues but chain 'A' has 60`), or `--ref-chains` names a chain it lacks. Cut the reference to the Cn protomers first (chainsel) |
| The reference is not a clean Cn (axes disagree, steps are not each of 1..N-1 once, CA far from the ideal Cn) | **Error row** with the measured value (`the reference's CA sit 2.50 A from the ideal C12 about its fitted axis (limit 1 A, --max-ref-rmsd)`) |
| `--ref-chains` are not neighbours | **Error row**: `reference chains A and C are 2 steps apart in a C12: R_a and R_b must be neighbours` |
| A reference chain has a length other than `--repeat-length` | **Error row naming both lengths**. **This is the check of W** (W so large that no linker is left errors on the linker length first) |
| The design does not superpose on the reference (a wrong `--chain` that exists, a wrong d that is too SMALL on a short repeat, `--ref-chains` in the wrong order, a mirrored R_b, another complex's reference) | **Error row**: `the design does not superpose on the reference: CA rmsd X A over N pairs (limit 1 A, --max-fit-rmsd)` |
| A few residues badly mispaired while the rmsd stays small | **Error row** from `--max-pair-dev` (default 3.0 A), naming the worst pair: `after the joint fit (CA rmsd 0.50 A) R_b position 43 ... and reference chain 'B' position 46 are 4.94 A apart` |
| The reference has another order than the design's repeats (a C13 reference for a C12 design) while the fit gates pass | **Error row**: `the design's own R_a to R_b step is 30.00 deg but the reference is a C13 (27.69 deg; difference 2.31 deg, limit 2, --max-angle-dev)` |
| `--linker-length` given and `n - 2W + d` differs | **Error row naming both numbers**: `the linker length is 17 (n - 2W + d = ...) but --linker-length says 14: --skip-first too large or --repeat-length too small` (too small a d gives a linker too SHORT). **This is the exact check of d**, in either direction |
| `--linker-length` not given (recorded in the raw TSV as `linker_check=not_checked`) and d wrong by k | **NOT caught by the geometry.** A d too LARGE by k superposes the correct shorter pairing exactly (the ring is unchanged, `linker_len` reads k too long, the tail carries k extra residues); a d too small by 1-3 in a 150-residue repeat mispairs only that many residues and the rmsd may stay under the gate |
| A repeat with internal periodicity (a helix, a tandem of tandems) | A shifted register superposes: **no geometric gate sees it**, with or without `--linker-length` (which still catches the d whose k changes the linker length). The identity fractions are the handle |
| q does not divide N | **Error row**: `the ring has 12 repeats; 5 per chain does not tile it` |
| Linker length < 1, or the second repeat shorter than 3 residues | Error row naming the numbers. A monomer-only chain lands here |
| `--tail-trim K` with K >= the linker length | Error row (`use --no-tail`). Zero or two tail flags, zero or two linker flags, or `--tail-trim 0`, is refused at SUBMIT |
| The design chain is not in the file | Error row listing the polymer chains. A wrong `--chain` that exists fails the superposition above |
| A residue has no CA; more than one model; a chain ID used twice in the file (gemmi merges the blocks) | Error row naming it |
| `--repeat-length`, `--skip-first` or `--linker-length` cannot be resolved for this design (blank own cell, nowhere in the lineage, a non-integer) | **Error row for that design**; no number is inherited from another row. If NO design resolves, the builder raises |
| The ring needs more chains than the format can name | Error row (`the ring has 63 chains but a pdb file can name 62. Use --format cif.`) |
| Any unexpected exception inside one design | Error row `error: unexpected <Type>: ...` |

**The reference is only as good as its provenance.** Nothing checks that the reference is the complex the design was cut from. A reference of another complex with the same repeat can pass the joint fit and give a ring in the wrong geometry (the design-angle cross-check catches another order, not another pose); a reference holding a different pose of the same repeat is built on as it is.

## What the gates catch, and what they do not

- **`--max-fit-rmsd` (1.0 A) and `--max-pair-dev` (3.0 A)** gate the joint fit of the design on the reference. Together they catch a locally wrong pairing. They do **not** catch a shifted register on screw-invariant (helical or tandem) repeats, and a d wrong by k mispairs only k residues of a long repeat, which an rmsd averages away.
- **`--linker-length` is the exact check of d; W is caught by the reference chain length.** It is optional. The tool always derives the linker length per design as `n - 2W + d`, so designs with different linker lengths each get their own, and that number can never disagree with itself: it becomes a check only when you pass the generator's number (a `{expr}` column works per design). **Pass `--linker-length` whenever the generator's linker length is known.** Without it, a wrong d is accepted whenever the repeat is long or periodic.
- **The design angle (`--max-angle-dev`, 2.0 deg)** cross-checks N from the design itself (see the premise).
- **The reference gates** (`--max-ref-rmsd`, `--max-axis-dev`, `--max-angle-dev`) say the reference is a clean Cn. They say nothing about the design.
- **The residue-identity fractions** in the raw TSV (`ra_identity`, `rb_identity`: the fraction of mapped positions whose residue name equals the reference's, with the counts) are **not a gate**, because a generator may redesign most of the sequence. **Identity at positions the generator was told to keep is a real check of d on screw-invariant repeats, where geometry alone cannot tell a shifted register**: read it per design.
- The numbers measured in the development suite (random-coil synthetic repeats, not helical, not your protein): a W off by 1 reads as a reference-length error; a d too small by 3 gave an rmsd of 4.3 A on a 60-residue repeat (only the 3 mispaired residues, which in that synthetic design lie far from their partners: the synthetic linker was not placed where the replaced residues were, whereas in a real design the linker's end replaces them, so the mispaired distances can be small and the rmsd can stay under the gate); three residues moved 5 A in a 150-residue repeat gave an rmsd of 0.50 A and a largest pair of 4.9 A. They are not properties of your repeats.

## Positions: 1-based along a chain, in file order, amino acids only

**Every position in this tool (`--repeat-length`, `--skip-first`, every segment, the reference chains) is a 1-based position along its chain in FILE ORDER counting amino acids only**, the same frame as outerpick's `pos1`, hisbond and hbcheck. **No auth or label numbering is read anywhere** (not the PDB residue number, not mmCIF `auth_seq_id` or `label_seq_id`, no insertion code): numbering gaps, negative numbers and insertion codes in the design change nothing (checked: identical output). The output is renumbered 1..len in every chain. This moves the burden to the order of the residues in the files: a chain whose residues are not in sequence order is read in the order the file lists them.

## What is built

Chain A is `R_a, L, R_b` (the design's own coordinates in the reference frame), then for j = 1..q-2 the generated `S^j(L), S^j(R_b)`, then the tail `S^(q-1)(L)` per the tail flag; S maps reference chain 1 onto chain 2, so `S(L)` lies between R_b and the third repeat and `S^(q-1)(L)` is the linker that would follow the q-th repeat. Chain c of the ring is S^(q*c) applied to chain A, lettered A, B, C, ... in c order, renumbered 1..len, every atom of every residue carried (side chains, B-factors, occupancies, residue names). **Every kept residue is written as an `ATOM` record**, even if the source flagged it `HETATM` (ProteinMPNN's parser reads ATOM lines); PDB atom serials are unique and sequential over the whole ring (TER records take a number). S is the EXACT rotation about the fitted reference axis by +-360/N, so the ring closes (S^N is the identity to rounding error). **Length of every chain = n + (q-2) * (linker + (W-d)) + tail_len**, with tail_len = the linker length, that minus K, or 0 (for W = 150, d = 3, linker 30, q = 3: 534 residues with the full tail, 531 with `--tail-trim 3`). `--asu-only` writes chain A only. Hydrogens are dropped on read and are not in the output.

## The tail, and what `tail_zone_*`, `tail_rest_*` and `seam_ca_dist` measure

The last linker `S^(q-1)(L)` has no repeat after it in the chain: it is meant to sit in the interface with the NEXT chain's first repeat. Exactly one is required: **`--tail-full`**, **`--tail-trim K`** (K >= 1, K < linker length: drop the LAST K residues, the end that would join the next chain's first repeat), **`--no-tail`** (no final linker; q = 3 gives repeat-linker-repeat-linker-repeat).

**By construction a FULL tail overlaps the next chain.** In the dimer the generator's linker replaced the repeat's first d residues, so the last ~d residues of a full tail occupy the place of the next chain's residues 1..d, and its last residue is covalently bonded to the next chain's residue d+1 (a heavy-atom C-N bond is about 1.3 A). A single minimum over the whole next chain would therefore read that junction or overlap, never "room". That is why **the worked example uses `--tail-trim d`**. The raw TSV separates the measurements, in A, per tail residue (comma-joined, first tail residue next to the last repeat to last, the end that joins the next chain) and as a minimum, tail of chain c against chain (c+1) mod (N/q), minimised over c:

- **`tail_zone_min_dist` / `tail_zone_resid_min_dists`**: distance to the next chain's residues **1..d** (the zone the generator's linker replaced). **NA when d = 0.**
- **`tail_rest_min_dist` / `tail_rest_resid_min_dists`**: distance to the rest of the next chain, **excluding residues 1..d and residue d+1** (the covalent partner).
- **`seam_ca_dist`** (full tail only, NA otherwise; also computed for a one-chain ring, where the next chain is chain A itself): the CA of the last tail residue of chain c to the CA of residue d+1 of chain c+1, the largest over c. In a design whose linker really connects the repeats it is the CA-CA bond, about 3.8 A.

**What a connected full tail reads (checked on synthetic rings built that way, not yet on real output):** the last d tail residues sit on the next chain's residues 1..d, so the last d values of `tail_zone_resid_min_dists` are near 0 and the values before them rise (0.38 to 12 A in the synthetic rings); the natural trim is **K >= d**; and `seam_ca_dist` is 3.8 A. **What a trimmed tail reads:** with K = d the zone distances no longer reach 0 (0.4 to 3.7 A on the synthetic rings). The `tail_rest_*` values read the tail against the rest of the next chain (0.6 to 5 A on the synthetic rings). Zone and rest are NA when there is no tail or the ring is one chain (q = N: the "next chain" would be the chain itself); they are computed from the full ring in memory, so `--asu-only` reports them too; **the table does not carry them**. **These are measurements. No distance is a threshold and nothing here is a clash verdict: the tool measures, it does not check.**

## Invocation and flags

```bash
sapia run ringbuild <run_dir> \
    -t table1 \
    -i <design column> \
    --ref-col <column holding the original complex> --ref-chains A,B \
    --repeat-length '{W_expr}' --skip-first <d> --linker-length <generator linker length> \
    --repeats-per-chain <q> --tail-trim <K>

sapia collect ringbuild <run_dir> -t table1
```

`{expr}` islands in `--repeat-length`, `--skip-first` and `--linker-length` are resolved per design **at submit time** with a **column-aware walk** (a copy of hisbond's and outerpick's): it stops at the first table, starting from the design's own, that has the column, and takes that cell as is, NaN included. So **a blank own cell is an error row for that design and never another row's number**, and a column absent from the table walks up the lineage (`lineage_depth` in the raw TSV records how far). Islands are integers only (`+ - * //`), and **only bare column names are supported**: a `{table.column}` island is never found and makes every design an error row; an all-fail run then raises, and the message names this cause.

| Flag | Default | What it does |
| --- | --- | --- |
| `-i` / `--input-column` | *(sentinel: none)* | The design column holding the chain laid out as `R_a | linker | R_b`. PDB or mmCIF. **Required.** |
| `--ref-col` | *(none, required)* | The column holding the ORIGINAL full Cn complex the design was cut from (every protomer, one file). Resolved per design (see below). Must differ from `-i` (refused at submit). |
| `--chain` | `A` | The design's one polymer chain. A chain the file lacks is an error row listing the polymer chains; a wrong chain that exists fails the superposition. |
| `--ref-chains` | `A,B` | The two reference chains R_a and R_b were cut from, in that order. Neighbours in the ring, length W. `B,A` builds the ring the other way round. |
| `--repeat-length` | *(none, required)* | W, the first repeat's length; positions 1..W. `{expr}` allowed. |
| `--skip-first` | *(none, required)* | d, the N-terminal residues of the first repeat the second repeat lacks (0 only if the second repeat is complete). `{expr}` allowed. |
| `--linker-length` | *(optional)* | The generator's linker length per design (`{expr}` allowed); `n - 2W + d` must equal it, else an error row. Not given: no check, recorded as `linker_check=not_checked`. |
| `--repeats-per-chain` | *(none, required)* | q >= 2, repeats in each output chain. Must divide N, the reference's chain count. |
| `--tail-full` / `--tail-trim K` / `--no-tail` | *(exactly one required)* | The tail behaviour (see "The tail"). K >= 1, K < linker length. |
| `--asu-only` | off | Write only chain A. Default: the whole reduced ring, N/q chains. |
| `--format` | `pdb` | `pdb` or `cif`. A pdb file names 62 chains (A-Z, a-z, 0-9; mixed case is how a ring past 26 chains is lettered); more is an error row. |
| `--max-fit-rmsd` | `1.0` | Largest accepted CA rmsd (A) of the design on the reference (joint fit). |
| `--max-pair-dev` | `3.0` | Largest accepted single paired-CA distance (A) after that fit. |
| `--max-ref-rmsd` | `1.0` | Largest accepted rmsd (A) of the reference's CA from the ideal Cn of its own fit. |
| `--max-axis-dev` | `2.0` | Largest accepted disagreement (deg) between the reference's chain-to-chain rotation axes. |
| `--max-angle-dev` | `2.0` | Largest accepted deviation (deg) of a reference rotation angle from a multiple of 360/N, **and** of the design's own R_a-to-R_b angle from 360/N. |
| `--designs-per-task` | `100` | Designs per task (amortises the container cold start). |

**How `--ref-col` is resolved (the lineage mechanism, dockq's rule, which is the hisbond rule).** Per design: if the design's table HAS the column, the row's own cell is used, and a blank cell is an unresolved reference (**never an ancestor's value**); if the table lacks it, the nearest ancestor's value is used (`ctx.lookup`, the nearest non-null up the lineage). The builder submits every ready design, an unresolved one becomes an error row, and it prints `ringbuild: N design(s) against M distinct reference structure(s)`: **M should equal the number of parent complexes**. **That printed line is the only guard against a wrong reference.** Two traps: the natural reference column may also exist on the design table with another meaning (a prediction of the design), and that own cell is then used silently; and with two lineage generations holding a same-named column, the nearest non-null wins, which may be the wrong generation. The design-angle cross-check catches a reference of another order, nothing else about provenance.

## Example: a real-campaign shape (an example, not the premise)

An rfd4proteina table whose rows are designs of `first repeat (A1..W) + 30 generated residues + second repeat (4..W)` for a C12 ring, the original C12 complex in a column of an ancestor table (`complex_path`), chains A and B of it merged into the design's chain A (the defaults), the repeat length known per design in a column `worms_total_length` (the contig's W is `worms_total_length + 8`, d = 3, the generator's linker 30), three repeats per chain, and the whole ring (12 / 3 = 4 chains) for ProteinMPNN with all four chains tied:

```bash
sapia run ringbuild <run_dir> -t table1 -i rfd4proteina_path \
    --ref-col complex_path --ref-chains A,B \
    --repeat-length '{worms_total_length+8}' --skip-first 3 --linker-length 30 \
    --repeats-per-chain 3 --tail-trim 3 -l ring3
sapia collect ringbuild <run_dir> -t table1 -l ring3

sapia run proteinmpnn <run_dir> -t table1 -i ringbuild_ring3_path --symmetry 4 ...
```

`--tail-trim 3` (the user's d) because a full tail's last d residues sit on the next chain's first d residues by construction (see "The tail"); drop `--tail-trim 3` for `--tail-full` only if that overlap is wanted and handled elsewhere. Confirm the design's chain letter against the rfd4proteina row (`--chain` defaults to A; that it is A in the rfd4 output is an assumption, not a checked fact). **The ring file has four chains, so `--symmetry 4` (or `auto`) fits and `--fixed-positions` then describes ONE chain** (proteinmpnn's skill: `--symmetry` ties all chains and lets `--fixed-positions` describe a single asymmetric unit; it is a plain number, `4`, not `C4`). Each chain is 3W + 81 residues here. `--symmetry` ties the four chains position by position; it does not tie the three repeats inside a chain.

## Traps, each with its signature

- **The next `sapia run` with `-i` is refused with `'ringbuild' was run with --input-column 'not applicable'; this run uses 'X'. One leaf takes one input column: pass --dir-label`.** An earlier run on the same leaf was refused for lacking `-i` (the sentinel default) and the framework had already recorded `not applicable` as the leaf's input column. Use a new `-l` (observed on the local executor; every tool with the sentinel default behaves so).
- **A rerun with a changed flag (q, tail, `--asu-only`, `--format`, `--chain`, `--ref-col`, `--ref-chains`, the linker flags) submits nothing, or its rows keep their old path.** The framework skips rows already `OK` in the leaf, and the table records nothing about how a leaf was produced. Use a new `-l` for every variant, or `--force`.
- **A rerun of some designs under the same label does not change the table until a forced collect.** `sapia collect` leaves rows that are already `OK` alone (framework behaviour); `sapia collect ringbuild <run_dir> -t table1 --force` takes the newer submission's rows. Designs the newer submission has no result file for keep the older submission's result.
- **A run limited with `-w` or `-f` and collected under a NEW label marks the unselected rows `missing`.** The framework stamps `missing` on every ready design that no submission of the leaf lists (observed: `ringbuild_v3_status` read `missing`, path empty, on a row a `-w tag=c12_a` run did not select). Rows already `OK` under the same label are untouched.
- **`Submitting N designs` is far under the table's row count.** The driver counts manifest rows, which are tasks of up to `--designs-per-task` designs. Check the row count at collect time (`Collected N row(s)`).
- **A downstream `-i ringbuild_path` submits fewer designs than the table has.** Error and `missing` rows have an empty path, so `clean_ready` drops them: filter on `OK` and compare counts.
- **Every row errors with `reference chain 'M' has N residues but chain 'A' has L`.** The reference file holds a partner or a binder besides the Cn protomers. Cut it to the protomers first.
- **`d` wrong by k and every row still `OK`.** Only `--linker-length` (exact) and the identity fractions expose it; the raw TSV's `linker_check` says whether it was checked, and `linker_len` against the generator's linker length is the cue when it was not.
- **The written PDB starts with `CRYST1    1.000    1.000    1.000  90.00  90.00  90.00 P 1`** (gemmi's placeholder for a structure with no cell; not a crystal) and then only the atoms: **no REMARK lines and no other record about how the file was built**. A ring file written by an earlier version may still carry `REMARK 999 ringbuild` lines; they are ignored.
- **A ring past 26 chains uses lowercase and digit chain IDs in a PDB, and two-letter IDs in mmCIF.** A reader that lowercases chain IDs would merge `A` and `a`.
- **Accuracy through a 3-decimal PDB is a thousandth or two of an Angstrom.** On the development suite's exact synthetic rings the written copies sit up to 0.0015 A from the exact ring (0.0023 A after moving the reference), and 0 on unrounded floats. Real generator output is not exact anyway.
- **The gate limits are conventions, not tuned on real output.** `--max-fit-rmsd 1.0` and `--max-pair-dev 3.0` were chosen to pass a generator that kept the repeats' backbone and fail a mispaired design by a wide margin on random-coil synthetic repeats; whether they fit your repeats is unknown until a verification run.

## Columns collected

Prefix `ringbuild_` (plus `-l` label: `ringbuild_<label>_<field>`).

| Column | Meaning | Type and direction | How to read it |
| --- | --- | --- | --- |
| `ringbuild_status` | `OK`, `error: <reason>` or `missing` | | `OK` means the worker's gates passed, **no more**: the collector is a plain collect and trusts the worker's status and path. An error row's text carries the measured gate values. `missing`: no submission left a result file for the design |
| `ringbuild_path` | the written ring file (`<name>.pdb` or `<name>.cif` under the submission directory), in the reference frame | a path; **empty on every non-OK row** | feed it to a downstream `-i`. One structure: N/q chains of identical length and residue names, numbered 1..len, lettered A, B, C... |

Nothing else with the `ringbuild_` prefix is written. The raw TSVs under `.submissions/NN/` hold the rest; **their fields are not table columns**. One spelling convention throughout (snake_case, quantity then qualifier); the irregularities: the flag echoes `repeat_length`, `skip_first` and `linker_length` keep the flag's own name while measured lengths end in `_len`, and `ring_order` is the reference's chain count (`ref_n_chains`, repeated).

**Raw per-design TSV** (`<name>.tsv`; a field that does not apply, or any field not measured before a failure, is empty; on an error row the fields measured before the failing gate stay, the output fields are empty; never 0). Trust fields first:

| Field | Meaning | Unit and direction | How to read it |
| --- | --- | --- | --- |
| `place_rmsd` | CA rmsd of the joint fit of the design on the reference (R_a on chain 1, R_b on chain 2, 2W-d pairs) | A, lower is better | **Trust.** Gate `--max-fit-rmsd`. Synthetic exact rings: about 0.0005 |
| `place_pair_dev` | the largest single paired-CA distance after that fit | A, lower is better | **Trust.** Gate `--max-pair-dev`. Catches a few badly mispaired residues |
| `design_angle` | the rotation angle of the design's own R_a (d+1..W) onto its R_b (1..W-d), unsigned | deg | **Trust.** Must be within `--max-angle-dev` of 360/N (gated): the independent cross-check of N |
| `linker_check`, `linker_len`, `linker_length` | `checked` or `not_checked`; n - 2W + d; the generator's linker length you passed | text; residues | compare `linker_len` with the generator's length; only `checked` makes a mismatch an error |
| `ra_identity`, `ra_n_identical`, `rb_identity`, `rb_n_identical` | fraction (and count) of mapped positions whose residue name equals the reference's, R_a and R_b separately | 0-1, counts | **Not gated.** Identity at positions the generator was told to keep is a real check of d on screw-invariant repeats |
| `ref_n_chains` = `ring_order`, `ring_chains` | N, the reference's chain count; N/q | integers | compare with the ring you designed |
| `ref_chain_len` | residues per reference chain | residues | equals W (gated) |
| `ref_fit_rmsd`, `ref_axis_dev`, `ref_angle_dev` | the reference's fit to its ideal Cn | A; deg; deg, lower is better | gates `--max-ref-rmsd`, `--max-axis-dev`, `--max-angle-dev` |
| `ref_step_k` | +1 or -1: the sign of the step S. S turns by `ref_step_k` x 360/N about the printed axis (`axis_dir_*`), taking reference chain 1 to chain 2 | +-1 | with `ref_step_k` = -1, S turns by -360/N about the printed axis; the axis orientation is fixed (largest component positive), so the sign is only meaningful with it |
| `axis_dir_x/y/z`, `axis_point_x/y/z` | the reference's axis (unit direction, largest component positive) and a point on it, in the reference frame (= the written file's frame) | unit; A | informational |
| `second_repeat_len`, `n_input_res`, `tail_len` | W - d, n, residues of the tail | residues | |
| `n_chains`, `chain_len`, `n_atoms` | chains written (1 for `--asu-only`); residues per chain; atoms written in all chains | counts | chain_len = n + (q-2)*(linker + W-d) + tail_len |
| `seam_ca_dist` | CA of the last tail residue of chain c to CA of residue d+1 of chain c+1, largest over c; full tail only | A; empty otherwise | about 3.8 A in a connected design, within `place_pair_dev` + the reference's own deviation (see the invariants) |
| `tail_zone_min_dist`, `tail_zone_resid_min_dists` | tail vs the next chain's residues 1..d | A; empty if no tail, one chain, or d = 0 | see "The tail" |
| `tail_rest_min_dist`, `tail_rest_resid_min_dists` | tail vs the next chain excluding residues 1..d and residue d+1 | A; empty if no tail or one chain | see "The tail" |
| `input_format`, `chain`, `out_format`, `ref_path`, `ref_chains`, `repeat_length_arg`, `skip_first_arg`, `linker_length_arg`, `lineage_depth`, `repeat_length`, `skip_first`, `repeats_per_chain`, `tail_mode`, `tail_trim`, `asu_only`, the five `max_*` limits, `path`, `seconds` | the request as resolved for this design, the written path, the time | | `*_arg` are the templates verbatim; `lineage_depth` 0 means the islands were found in the design's own table; `ref_path` is the reference this design was built against |

## A filter a caller writes

```python
def apply_filter(df):
    return df[df["ringbuild_status"] == "OK"]
```

Run a filter like this before a run whose `-i` is `ringbuild_path`. The table has no science column to threshold on by design; the gates are inside the tool.

## Invariants a worker can check on the first real leaf

Real checks, independent of the tool's own TSV and arithmetic (the first four are the reviewer's recipe; the reference is the independent source):

1. **The ring step in the INPUT**: with your own Kabsch, superpose R_a's CA (positions d+1..W of the design) onto R_b's CA (positions 1..W-d of the design's second repeat) and confirm the rotation angle is 360/N (30 deg for a C12) within about 1 deg. For the same design, superpose the design's R_a and R_b on the reference chains yourself (R_a on chain 1 at 1..W, R_b on chain 2 at d+1..W) and confirm an rmsd near `place_rmsd`.
2. **The ring file**: take the N repeat blocks of the written ring in chain order (chain A's repeat 1 CA at d+1..W, then every repeat's last W-d CA, chain by chain), Kabsch each onto the next with wrap-around from the last to the first: every operator must have the same angle, axis and sign as in (1) (about 360/N, the reference axis, the sign of `ref_step_k`).
3. **Continuity at the seam, for a full tail**: the CA of the last tail residue of chain c to the CA of residue d+1 of chain c+1 is 3.8 A within a tolerance of `place_pair_dev` + the reference's own deviation (`ref_fit_rmsd`), not a bare "about 3.8". It holds only if the generator's linker really connects the repeats.
4. **`linker_len` equals the generator's linker length** (30 in the example), design by design, whether or not `--linker-length` was passed.
5. **The frame**: in the ring file, every repeat's CA sits on a reference chain without any superposition (in-place rmsd of order the placement rmsd), all N on different chains. This is the independent reference-match the collector also runs.
6. **Identity at kept positions**: for residues the generator was told to keep, `ra_identity` / `rb_identity` (or your own comparison of the design's residue names with the reference's at the mapped positions) are 1.0; a shifted register on helical repeats shows here and nowhere in the geometry.
7. **Break-it inputs that must error with the path empty**: a monomer-only chain, a `--repeat-length` off by 1 (the reference-length error), a `--skip-first` too small, a `--skip-first` too large with `--linker-length` passed, `--ref-chains A,C`, a reference that is not a clean Cn, a reference of another order (a C13 for a C12 design), a design with a wrong `--chain`, a q that does not divide N, a missing CA, two models, a ligand residue inside `--chain`, a `--repeat-length` island whose own cell is blank while an ancestor has a value (that row must error, not inherit), a `--ref-col` whose own cell is blank while an ancestor has a value (same).
8. **No stale file**: rerun a design that now errors with `--force` and collect with `--force`; its `ringbuild_path` must be empty.

## What it is blind to

- **The reference's provenance.** Nothing checks that the reference is the complex the design was cut from; the joint fit gates and the design angle catch only a gross mismatch of the repeats or of the order.
- **A wrong d on helical or tandem repeats, and any wrong d without `--linker-length` when the repeat is long.** See the gates section; the identity fractions are the handle.
- **Clashes.** The tail against the next chain's first residues, the copies against each other, and everything against the rest of the assembly are not tested; the tail measurement is a number in the raw TSV. A real assessment of the assembly is a prediction of the ring (boltz or alphafold3, with mkcomplex for the sequences) and a geometric check such as ringfit; the ring is in the reference frame, so the original model overlays it.
- **Sequence.** The copies carry the source residues' names and side chains; if the generator output is poly-glycine or placeholders, so is the ring. **Sequence design is not done here**: it is ProteinMPNN (`--symmetry N/q` or `auto`, `-i ringbuild_path`, `--fixed-positions` for one chain), and the q repeats inside a chain are not tied.
- **Chain connectivity at the copies' seams.** Only `seam_ca_dist` (full tail) measures it; it is right only if the generated linker really connects the repeats in the input.
- **The first d residues.** Chain A's first repeat keeps its first d residues; copies of R_b lack them by construction, as in the premise. Whether the junction at each repeat start is what the design wants is a design question.
- **Non-cyclic symmetry.** A dihedral reference fails the reference gates; a screw or helical complex is not a ring.
- **Other chains, ligands, waters, hydrogens, alternative conformations beyond the first.** Dropped; a ring with a bound partner needs the partner added afterwards (chainsel to cut, mkcomplex or a predictor to complete).
- **Stability and foldability of the assembly.** Geometry only.
