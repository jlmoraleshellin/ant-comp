---
name: chainsel
description: >-
  Writes a new structure file per design holding chosen chains of a structure column (`chainsel_path`), by keeping or renaming chains, merging several source chains into one, or cutting one chain into several by residue position, for example the binder out of a complex, split protomers merged back, or an RFdiffusion fused binder-plus-target chain split apart. Load before composing a chainsel run, before a binder-vs-binder comparison, before ringfit on a split prediction or epitope, atomium or usalign on a fused RFdiffusion design, and before trusting `n_res`, `chain_n_res` or `chain_mean_b`. Traps are that a wrong chain or a tiling-but-wrong cut does not error, the old `--rename-to`, `--merge-groups` and `--split-groups` flags no longer exist, and a leaf collected with the previous tool needs a new `-l`.
---

# chainsel

**`action: update`**, `-t` required: it annotates the table it reads and mints no child. CPU-only, the builder forces `gpus_per_task = 0` (no `-g 0`). Runs on local, slurm and Modal (`#SBATCH` and Modal `RESOURCES` both 1 CPU, 4 GB, 20 min). A project-local tool in `tools/chainsel/` shaped for later bundling; the tool itself carries no campaign lore, this skill does.

It reads a structure column (PDB or mmCIF), keeps the chains you name and writes them to a new file whose path is collected as `chainsel_path`, an ordinary structure column for the next tool. In the binder workflow it exists because whole-file comparisons are dominated by the target: extract the binder from the designed and from the predicted complex, then compare binder to binder (the fold question), separately from the whole-complex pose question. It also makes a trimmed, split target usable (merge `A+C` back into one protomer chain for ringfit) and separates a fused RFdiffusion chain into binder and target (`--split`).

## Premise, and what happens when it fails

- **You know the chain letters or positions, and the tool trusts them.** An absent chain is an error row and no file, never a shorter file. A chain that is present but wrong (the target extracted instead of the binder, a cut that tiles but lands one residue off) is a clean `OK` file. Read the trust columns below on every row.
- **Chains are named by AUTH id** (the PDB chain column, `auth_asym_id`), not the mmCIF label id: on an mmCIF with auth H/L and label A/B, `--chains A` is `error: chain A not in <file> (have: H,L)`. **Chains not named are dropped**, with no warning.
- **First model only**; hydrogens and alternative conformations are dropped on read.
- **Chain lettering differs between tools.** A predictor letters chains in the order of the `/` sequence that `seqjoin` built (the binder is usually last); a generator may letter it otherwise. Open one real file before choosing `--chains`.

| Mode | Honest columns | NA by construction |
| --- | --- | --- |
| `--chains` (keep, rename, merge) | `n_res`, `chains`, `n_chains`, `n_atoms` | `chain_n_res`, `chain_mean_b` |
| `--split` | all of the above plus `chain_n_res`, `chain_mean_b` | none |
| `--out-format cif` | the mode's columns plus `cif_label_chains` | on `pdb` output `cif_label_chains` |

A column that does not apply, and every column of an error row, is NA, never 0.

## Trust columns, read before using the file

1. **`n_res`** against the length you designed (a merge writes the sum of its segments). If it equals the target's length you extracted the target. Short by one with status `OK` means a residue was lost to one of the reader traps below.
2. **`chains`** against what you asked for (output ids, in written order; for a cif these are auth ids).
3. **`chain_n_res`** (split only), compare the whole string to the lengths you designed. A count you did not design means the cut is in the wrong place; this is the column that always shows a wrong cut of known lengths.
4. **`chain_mean_b`** (split only), mean B-factor over each output chain's written atoms, 2 decimals. It only identifies chains where the source encodes the binder/target boundary in B (RFdiffusion symmetric output, see below); on a prediction or a relaxed model it says nothing. A value strictly between the extremes is a mixed chain, but a clean-looking value does not prove a clean cut: one leaked residue on a chain of about 200 residues can round away (it moves the mean by less than 0.005). Never read it without `chain_n_res`.
5. **`cif_label_chains`** (cif only) before writing any label-id spec (see mmCIF).

**RFdiffusion fused layout** (symmetric mode, as recorded in the earlier skill; not verified against a real file): one chain per subunit fuses the diffused binder and the fixed target, e.g. chains A,B,C of 212 residues, positions 1-60 binder (GLY, B-factor 0) and 61-212 target (B-factor 1), with residue NUMBERS running 1-60 then 1-152, so numbers repeat inside each chain. `--split 'A:1-60>D+61-212>A,B:1-60>E+61-212>B,C:1-60>F+61-212>C'` then gives `chain_n_res` `A=152,B=152,C=152,D=60,E=60,F=60` and `chain_mean_b` `A=1.00,B=1.00,C=1.00,D=0.00,E=0.00,F=0.00`: 0.00 marks a binder chain (diffused residues carry B 0) and 1.00 a target chain (fixed residues carry B 1). The cut `A:1-59>D+60-212>A` also tiles and succeeds, but reads `A=153,D=59` and `A=0.99`: one binder residue sits in the target chain. Output numbering is RFdiffusion's, not the original target PDB's, so hotspots in the original numbering still need the offset (see `epitope`).

## The question, and which threshold belongs to it

chainsel answers no scientific question and carries no threshold: it selects. The gates it supports are equalities against lengths you designed (`n_res`, `chain_n_res`), and the downstream gates (binder fold, pose, epitope) keep their own thresholds in the skills of the tools that compute them.

## Invocation and flags

```bash
sapia run chainsel <run_dir> -t table1 -i boltz_path --chains E:A -l pred_binder
sapia collect chainsel <run_dir> -t table1 -l pred_binder
sapia run chainsel <run_dir> -t table0 -i rfdiffusion3_path --split 'A:1-60>D+61-212>A' -l split
```

| Flag | Default | Meaning |
| --- | --- | --- |
| `-i/--input-column` | **`not applicable` sentinel, so `-i` is required** | The structure column. The builder raises, naming the table's `*_path` columns, if it is the sentinel or not in the table. chainsel reads the table it updates and does not walk the lineage. |
| `--chains` | `""` | Comma-joined, written in the order given. `E` keeps E; `A:X,B:Y` renames (a bare `E` means `E:E`); `A+C:A,B+D:B` merges sources into one output chain, residues in the listed order, never re-sorted. A merge needs its `:out_id`. Output ids match `[A-Za-z0-9_-]+`; `+`, `:`, `,`, whitespace and `.` are refused at submit (the `A+C:A` merge hint appears only for an id containing `+`). Exclusive with `--split`. |
| `--split` | `""` | `'A:1-60>D+61-212>A,B:1-60>E+61-212>B'`. Comma separates source chains, `+` separates a chain's segments, each segment is `first-last>out_id`, 1-based POSITIONS in the chain's residue order, not residue numbers. Segments must tile the chain exactly: start at 1, contiguous, in order, ending at the chain's real residue count. Exclusive with `--chains` and `--renumber-from`. `{expr}` islands (e.g. `A:1-{binder_len}>D+{binder_len + 1}-212>A`) are resolved per design at submit, integers only; a failing design aborts the whole submit with `design '<name>': ...`. Only `--split` takes islands. |
| `--renumber` | off | Each output chain 1..N in written order, insertion codes dropped, continuous across a merge seam (41+49 residues give 1..90). Default keeps source numbers and insertion codes, and a merged chain with repeated numbers is an error. **A no-op with `--split`, which always renumbers 1..N.** Exclusive with `--renumber-from`. |
| `--renumber-from` | `""` | `'A:19-59,C:107-155'`: each SOURCE chain numbered consecutively from its first number (gaps inside a segment are not reproduced). The optional `-last` is a checksum against the residue count written. Every kept source chain must be listed. |
| `--out-format` | `pdb` | `pdb` or `cif`. `pdb` needs one-character output ids (refused at submit otherwise); `cif` allows longer ones. |
| `--keep-het` | off | Default keeps only amino acid and nucleic acid residues (and the eight protonation names below) and strips ligands, ions and waters. In a `cif` an output chain's ligands and waters are written after its polymer. |
| `--designs-per-task` | `100` | Designs packed into one task, run in series. One structure is a fraction of a second of gemmi, so this amortises the container cold start, not the computation. A design that errors (absent chain, a cut that does not tile) is an error row and its batch mates still run. Refused at submit if `< 1`. |
| `-l/--dir-label` | `""` | Names the leaf and every column prefix (`chainsel_<label>_*`). Two extractions on one table (designed binder, predicted binder) need two labels; pass the same `-l` to `collect`. |

Combinations refused at submit (nothing queued): neither `--chains` nor `--split`; `--split` with `--chains` or `--renumber-from`; `--renumber` with `--renumber-from`; a source chain named twice or two entries with one output id; a gap, overlap or non-1 start in `--split`; `--renumber-from` naming an unkept chain or missing a kept one.

**Migration from the previous interface.** The old flags are now argparse errors.

| Old | New |
| --- | --- |
| `--chains E --rename-to X` | `--chains 'E:X'` |
| `--chains A,B --rename-to X,Y` | `--chains 'A:X,B:Y'` |
| `--merge-groups 'A+C:A,B+D:B'` | `--chains 'A+C:A,B+D:B'` |
| `--split-groups 'A:1-60>D+61-212>A'` | `--split 'A:1-60>D+61-212>A'` |
| `--renumber`, `--renumber-from`, `--out-format`, `--keep-het`, `-i`, `-l` | unchanged in meaning |

The worker's own CLI changed too (`--groups` and `--rename-to` are gone; it takes `--chains` and `--split`), and so did the manifest line layout. A submission queued with the previous tool and run with this one is not supported (not verified; inferred from the changed layout).

**Re-run rule (user decision, 2026-11-06): changing any flag on an already-collected leaf needs a NEW `-l`, never `--force`.** Prosapia's `collect` answers a design from an OLDER submission when its task was killed in the newest one (the old row, status `OK`, old flags), and `--force` on `run` alone collects nothing. This gap is in prosapia's collect, shared by tools like boltz and usalign; the per-tool guard was deliberately dropped. After any re-run, check for `missing` rows and dead tasks yourself.

## Traps, each with its signature

- **Protonation-state names are now KEPT as protein residues, a deliberate departure from the previous tool.** HIP, HID, HIE, ASH, GLH, CYX, CYM and LYN count in `n_res`, `n_atoms`, `chain_n_res` and as `--split` positions, with or without `--keep-het`, ATOM or HETATM record alike. **Leaves collected with the previous tool are not comparable**: `n_res`, `n_atoms`, `chain_n_res`, `chain_mean_b` and `n_chains` can change, and an old `--split` spec can now fail the tiling checksum (`error: chain A of <file> has N residues but --split ... covers M`). Re-run under a NEW `-l`. **NOT recognised, so still stripped by default with status `OK`** (the help and docstring now say so; gemmi 0.7.5 does not tabulate them): HSD, HSE, HSP, TYM, ARN, HIN; a design carrying those comes back `OK` with `n_res` below the chain length. **Where to look:** the worker prints `<name>: stripped N residue(s) with backbone atoms outside the recognised set: HSD x2, ...` to the TASK STDOUT only (never the table): the `.out` file in the leaf's `chainsel_logs/` directory (`chainsel_<id>.out` local, `chainsel_<jobid>_<taskid>.out` slurm; the Modal container log location is not verified). It fires only under the default strip, for non-polymer residues carrying N, CA and C, so **the absence of that line does not prove nothing was stripped**: residues lacking any of N, CA or C (modified nucleotides, caps, CA-only residues) go silently. The name test is name-only, so one of the eight names could in principle collide with a real ligand code in a source file: not verified, unlikely for predictor or RFdiffusion output.
- **A kept residue named like one of the eight that sits outside the polymer run or lacks N, CA or C is folded into the polymer, and only the task log says so.** A free HETATM residue of the eight names (for example after a `TER`) is polymer in both PDB and cif output and counts in `n_res` (and gets a `label_seq_id` in the cif's `_entity_poly_seq`); a chain whose only residue is a HETATM HIP is typed polymer. The worker prints `<name>: kept N residue(s) named like protonated amino acids that sit outside the polymer run or lack backbone atoms: HIP A101` (in `--split` the position is the output chain and number, `HIP E1`) to the same task stdout `.out` file; nothing goes into the table. A free ordinary amino acid in the same place (a free GLY) is still refused for cif output. **A source mmCIF holding one of the eight names as a separate non-polymer entity** (a ligand asym with `label_seq_id` `.`) the residue becomes polymer in the written cif, with or without `--keep-het` (`n_res` counts it); the previous tool stripped it by default and, with `--keep-het`, wrote it as a non-polymer. `_entity_poly` writes these residues as `(HIP)` in the one-letter code.
- **A first `run` without `-i` poisons the leaf.** The framework writes `input_column` into the leaf's `.meta.json` before the builder runs, so the sentinel `not applicable` is recorded, the builder then refuses, and every later run on that leaf is refused. Signature: `'chainsel_<label>' was run with --input-column 'not applicable'; this run uses '<col>'`. Use a fresh `-l`.
- **Missing input files are skipped at submit with a printed line only** (`<name>: MISSING <path> (skipping)`), so `Submitting N designs` is below the table's row count and, after collect, those rows read `missing`. Compare N to the row count.
- **A chain whose residue numbers repeat is refused in `--chains` mode**: `error: numbering repeats inside chain A of <file> ... use --split`. gemmi's reader merges or deletes such residues, which would write a short chain. To keep a whole fused chain use one segment, `--split 'A:1-212>A'`. Not caught: a water or ligand numbered like, and placed before, a polymer residue (`n_res` one short, status `OK`).
- **`--split` positions count the residues chainsel keeps** (polymer only unless `--keep-het`, so a ligand shifts nothing by default), delimited from the file text (a new residue at any change of chain, name, number or insertion code, or a repeated atom name). Two alternative residues at one site count as two positions; a residue left with no atoms after dropping hydrogens is an error (`residue(s) with no atoms left ... at position(s) N`); a PDB source chain over 9999 residues is refused (use an mmCIF source).
- **`--split` output is written in ascending output-id order**, whatever order you listed (plain string sort for multi-character cif ids), residues in source order. `chains`, `chain_n_res` and `chain_mean_b` follow that order.
- **`--renumber` changes what "residue 12" means.** Anything pairing residues by number (`ringfit --resnum-match resnum`, a hotspot list, a mutation table) breaks. On a merge it runs across the seam; use `--renumber-from` for numbers matched against a reference.
- **A merge lowers `n_chains` but not `n_res`**: `A+C:A,B+D:B` on a 4-chain prediction gives `n_chains` 2, `chains` `A,B`, `n_res` still the sum written. If `n_chains` did not drop, no merge happened.
- **gemmi is pinned to `==0.7.5` in the Modal image** (checked in `modal_image.py`); the split-mode reader workaround and the mmCIF writing rely on 0.7.5 behaviour. The local `.venv` has 0.7.5 (checked); `uv.lock` pins 0.7.5 and the cluster bootstrap installs from it (the cluster's installed version is not verified). Re-check split and cif output by hand on a gemmi upgrade.
- **No activation config is needed anywhere.** The task script calls `sapia_activate_workspace`, so it runs in the env `sapia` was submitted from (the workspace venv on vib, the image on Modal), so it needs **no `[activation]` entry in `prosapia.toml` and no activation script at all**: on vib it puts the submitting venv's `bin` first on `PATH`, and under Modal it is a no-op. The local executor works the same way, with no cluster script involved.
- **mmCIF output.** Label ids are ALWAYS regenerated: `label_asym_id` = output chain letter (so `label_asym_id` == `auth_asym_id` in every written file), `label_seq_id` 1..N over the polymer residues (numbering gaps closed, `auth_seq_id` keeps the written numbers), one entity per chain numbered from 1, and `_entity_poly_seq` built from the residues actually written. A source mmCIF's own label ids, entities and `_entity_poly_seq` are never carried over, so the file cannot describe a chain or an unmodelled residue it no longer holds. (Before 2026-12-07 a `kept` regime preserved a consistent source's ids when nothing was renamed, merged or cut, and reported which in a `cif_ids` column; both are gone.) Tools that read label ids (the rfd4proteina contig style) need `cif_label_chains` (`H=A,L=B`, read back from the written file, in `chains` order), not `chains`. The written cif is re-read and a contradiction (row or atom counts, entity or asym tables, `_chem_comp.type`) turns the row into an error with no file. A free ordinary amino-acid additive (a GLY after a `TER`) filed in a non-polymer entity is an error for cif and a chain member in PDB output. The read-back also requires any of the eight protonation names present in `_entity_poly_seq` to be typed `*linking` in `_chem_comp`. The cif entity text writes them as `(HIP)`, gemmi's form for non-standard residues (see the trap above); whether atomworks or RFD4-Proteina readers accept that form was NOT verified. A chainsel cif has not been tried as a Boltz forced template.
- **A chain id literally `NA` or `None`** survives the collector (it reads the TSV without NA tokens), but prosapia reloads the table with pandas' default NA tokens (`data_manager.py` `read_csv`), so `chainsel_chains` reads back as NaN there; avoid such output ids. **Failures exit 0**; the truth is `chainsel_status` after collect.

## Columns collected (`chainsel_` prefix, or `chainsel_<label>_`)

| Column | Meaning | Reading |
| --- | --- | --- |
| `_status` | `OK`, `error: <reason>` or `missing` | The only proof of success. |
| `_path` | The written structure, `<run_dir>/<table>/chainsel[_<label>]/.submissions/<NN>/<name>.<pdb or cif>` | Empty on error rows (no file written). |
| `_n_chains` | Output chains written | A counter, no better direction. A merge lowers it. |
| `_n_res` | Residues written, over all output chains | **Trust.** Counter; compare with the designed length. |
| `_n_atoms` | Atoms written, hydrogens and alternative conformations already gone | Counter. |
| `_chains` | Output chain ids, comma-joined, in written order | **Trust.** Auth ids for a cif. |
| `_chain_n_res` | `A=152,D=60`: residues per output chain | **Trust, split only.** String; compare whole or parse. |
| `_chain_mean_b` | `A=1.00,D=0.00`: mean B per output chain, 2 decimals | **Trust, split only.** Source B-factor units; meaningful only where B encodes the boundary. |
| `_cif_label_chains` | `H=A,L=B`: the label_asym_id of each output chain | **Trust, cif only.** `.` for a chain with no polymer (text, not NA). |

The names are the collector's (`collect_chainsel.py`: `n_chains`, `n_res`, `n_atoms` integers; `chains`, `chain_n_res`, `chain_mean_b`, `cif_label_chains` text, with no NA tokens so a chain named `NA` survives).

## Filter

```python
def apply_filter(df):
    # -l split gives chainsel_split_*. NA rows compare False, so error rows drop out.
    return df[
        (df["chainsel_split_status"] == "OK")
        & (df["chainsel_split_chain_n_res"] == "A=152,B=152,C=152,D=60,E=60,F=60")
        & (df["chainsel_split_chain_mean_b"] == "A=1.00,B=1.00,C=1.00,D=0.00,E=0.00,F=0.00")
    ]
```

For a plain extraction: `(df["chainsel_pred_binder_status"] == "OK") & (df["chainsel_pred_binder_n_res"] == BINDER_LEN)`. The expected strings and lengths are a property of the campaign (binder and target lengths), not of the table: take them from the campaign log. For varying lengths parse `dict(kv.split("=") for kv in s.split(","))`.

## Downstream consumers (flags checked against each tool's `--help`)

- `usalign --col-a/--col-b` on two chainsel columns with `--mm 0`: the binder-vs-binder fold comparison; which usalign column is honest is in the usalign skill. `--col-b` walks the lineage, chainsel does not: run chainsel on the table that holds the structure column.
- `hbgraft --backbone-column <chainsel path column>` takes the binder alone extracted from the reference complex; `--backbone-chain` defaults to `A`, so extract with `--chains '<src>:A'` or pass the letter.
- `atomiumph --binder-alone -i <chainsel path column>` needs a file holding only the binder chain, and `--binder-chains` must name its letter.
- `ringfit` takes exactly two `--target-chains`, one per protomer: merge a split protomer first (`--chains 'A+C:A,B+D:B,E:E' --renumber-from 'A:19-59,C:107-155,B:19-59,D:107-155'`, the binder carried as its own entry or it is dropped), then `-i chainsel_<label>_path --target-chains A,B --resnum-match resnum`. Read `ringfit_resnum_offset` (expected 0) and `ringfit_seq_match_frac` (about 1.0) afterwards.
- `epitope` and `atomium` on a split fused design: `epitope --design-chains D,E,F --target-chains A,B,C -i chainsel_split_path`, `atomium --chains-to-design D,E,F --symmetry 3 -i chainsel_split_path` (flags exist; the combination on a real split file is not verified). `epitope -i` must hold both sides; a binder-only chainsel file gives an absent-target error.

## Invariants a worker can check on a first real leaf

Under a `verification` label, from the raw source and output TEXT, not from gemmi through the tool (PDB output has no read-back, so `n_res` and `n_atoms` are counters):

1. **Raw-text recompute** (the complement): the count of distinct (auth chain, auth_seq_id, icode) over model-1 `ATOM` rows of the kept source chains equals `n_res`. Adjust for the traps: count `HETATM` rows whose residue name is one of the eight protonation names or a tabulated modified residue, and with `--split` on a chain with repeated numbers count residues by contiguous run (a new residue at each change of name, number or icode, or a repeated atom name), because distinct numbers undercount there, which is why split exists.
2. The count of non-hydrogen `ATOM` and `HETATM` lines of the output file equals `n_atoms`. (In `--split` runs `n_res` equals the sum of `chain_n_res`, but that is a tautology: both come from the same counters.)
3. For a merge, `n_res` equals the sum of the segment residue counts and `n_chains` is the number of entries.
4. **Protonation TWIN check (baseline-free, independent of the previous tool).** Take a real protonated structure x and a twin x' with HIP, HID, HIE renamed HIS, ASH ASP, GLH GLU, CYX and CYM CYS, LYN LYS (residue-name columns only), run the tool on both with identical flags and a separate `-l` each. Expected: the PDB outputs are byte-identical except residue-name columns 18-20; every TSV field (`n_res`, `n_atoms`, `chain_n_res`, `chain_mean_b`, `chains`, `cif_*`) is identical; for cif output the files are identical modulo the residue name and the `(HIP)`-style one-letter form in the entity text. A difference means the eight names are being treated differently from their parents (the tool's tests cover this on synthetic files only, not real structures).
5. Break-it inputs that must come back as error rows with NA columns and no file: an absent chain, a split whose last segment is one short, `--renumber-from` with a wrong `-last`, a merge with colliding numbers and no `--renumber`, a fused chain under `--chains`. The old flags must be argparse errors.

## What it is blind to

- **Whether the cut or the chain is the one you meant**, beyond `n_res`, `chain_n_res` and (where B encodes it) `chain_mean_b`. It trusts letters and positions.
- **Geometry**: it never checks that pieces are folded, in contact or in the right frame; `usalign` answers fold, `epitope`, `ringfit` and `dimerfit` answer pose.
- **Chain identity by content**: a present wrong chain is extracted happily; `epitope_design_chains` and the length columns are the guard.
- **Numbering provenance**: `--renumber` and `--renumber-from` rewrite numbers without checking them against any reference; `ringfit_resnum_offset` is the check.
- **The previous tool's results**: rows made before the protonation-name change differ silently; there is no column marking which version wrote a row, so keep the leaf label.
