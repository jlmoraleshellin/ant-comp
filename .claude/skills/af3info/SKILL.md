---
name: af3info
description: >-
  What extra do the files an alphafold3 leaf already wrote say about a design, for any AF3 run (monomer, homo-oligomer, ring, binder-target complex)? Reads the prediction beside `<prefix>_model.cif` and writes whole-protein pLDDT with trust columns; optionally the binder's pLDDT, `chain_ptm`, symmetrised `chain_pair_iptm` and ipSAE under boltzconf's names (`--binder-chains` + `--target-chains`), the pLDDT of the region an rfd4proteina design generated (`--designed-chain` + `--designed-prefix`), the pLDDT of named residue regions you give as spans (`--region-chain` + `--region NAME=SPANS`; `!` + a proteinmpnn `--fixed-positions` string = the residues ProteinMPNN designed), and with `--low-plddt CUTOFF` (optionally `--low-plddt-trim N` to ignore each chain's termini) one whole-protein count of residues below a pLDDT cutoff (a per-parent pick of the least frayed design). Load before composing an af3info run, comparing `af3info_*` with `boltzconf_*`, or trusting a per-chain AF3 number. Traps: per-residue pLDDT is the mean over the residue's atoms, not the CA (leaves from before that change are not comparable), a failing block fails the whole row, a changed flag (including `--low-plddt` / `--low-plddt-trim`, which no column records) needs a fresh `-l`, and for the binder block `chain_pae_min_maxdiff` / `chain_pae_min_margin` are the columns to read first.
---

# af3info

**Per-residue pLDDT here is the MEAN of `atom_plddts` over all atoms of the residue, not the CA atom's value. Leaves collected before this change used the CA atom, so their `plddt_mean`, `plddt_min`, `binder_plddt(_min)`, `designed_plddt(_min)` and `<name>_plddt(_min)` are NOT comparable with new ones: rerun with a fresh `-l` (the builder skips `OK` rows without `--force` anyway). Residue means are lower than CA values on average (side-chain atoms are usually less confident), so a cutoff chosen on CA numbers (for example 70 on `--low-plddt`) is not equivalent.**

Per design, extra numbers read from the files an `alphafold3` leaf already wrote: CPU only, no re-prediction, Modal and vib. **`action: update`** (annotates the table in place, `-t` required, the builder forces `gpus_per_task = 0`). It replaces `af3conf` (last section). `alphafold3` collects whole-complex numbers only (its `iptm` is diluted by every target–target pair); nothing else collects per-chain `chain_ptm`, `chain_pair_iptm`, the PAE matrix or per-residue pLDDT.

Four blocks: **core** (always, only `-i`), **binder** (`--binder-chains` + `--target-chains`, both or neither), **designed region** (`--designed-chain` + `--designed-prefix`, both or neither), **free regions** (`--region-chain` + one or more `--region NAME=SPANS`, both or neither). **One status per row**: a failing block makes the whole row `error: <reason>`, every numeric column NA, never 0 (kept: the strings `chains`, `input_source`, and `binder_seq_match` when measured before the error). To keep one block's failure from killing another, run the blocks as separate leaves under different `-l`. **The table does not record how a leaf was produced**: a changed flag (blocks, chains, cutoff, prefix) needs a fresh `-l`; a rerun on the same `-l` needs `--force` on run and collect.

## Premise, and when the numbers are meaningless

Each failure is an error row naming the reason, except the one marked unchecked.

- **`-i` is AF3's own `<prefix>_model.cif`** with its `_confidences.json` beside it (and `_summary_confidences.json` for the binder block): `error: … is not named <prefix>_model.cif`, `… is missing beside the structure`.
- **One token per residue, and token i / atom i are CIF residue i / atom i**: `error: N tokens but M residues` (a multi-atom ligand or modified residue anywhere is tokenised per atom; a one-atom ion passes), `error: token i is chain X … but residue i … is chain Y`. Residues of a named chain need an integer `label_seq_id`.
- **pLDDT is 0–100 and equals the B-factor, values are finite**: `error: atom_plddts and the structure's B-factors disagree …`. A CA atom is no longer required (the residue value is the mean over its atoms; a residue with no atom records would be an `error:`, which cannot occur in a parsed file).
- **Binder block: named chains are protein** (the `d0` floor is the protein 1.0, so DNA would come back inflated with clean trust columns): `error: chain(s) B (has DA) … look like a nucleic acid`. An unnamed nucleic-acid chain is fine and left out of `plddt_mean`.
- **Binder block: summary index k is the k-th chain of `token_chain_ids`, one binder chain, same complex**: `error: chain_pair_pae_min in the summary disagrees by up to X A`, blind when `chain_pae_min_margin` ≤ 0.1. That `chain_ptm` / `chain_pair_iptm` share the order is **unchecked**.
- **Designed block: the chain has `<prefix>_designed_length` protein residues, segments inside it, sorted, disjoint**: `error: designed chain B has N protein residues in … but <prefix>_designed_length is M`, `designed segment a-b is not inside chain B`, `… overlap or are unsorted`.
- **Free regions: the chain has at least as many protein residues as the largest position; spans satisfy 1 <= a <= b and are disjoint; a `!` complement is not empty**: `error: region mpnn: region span 1:70 runs past chain A, which has 60 protein residues in …`, `… the complement of the listed spans is empty`, `… spans overlap` (not in a `!` complement: a valid fixed-positions string may overlap). A span that does not resolve for a design (blank own cell, column nowhere in the lineage, reversed) is an error row for it; if NO design resolves the submit raises.
- **The rows of `-t` are the molecules that were predicted**: the submit raises if the structure (or `--sequence-column`) column is absent from `-t`, unless `--allow-lineage`.

## Trust columns: read before the science

| Column | Expected | Read it as |
| --- | --- | --- |
| `plddt_bfac_maxdiff` | **0.0** (above 0.05 errors) | max \|`atom_plddts` − B-factor\| over every atom: validates the atom order all pLDDT reads through |
| `n_tokens`, `n_res_struct` | equal | residues, nucleotides included |
| `chains` | the letters you expect | chain letters found in the file, comma-joined, file order |
| `stem_matches_name` | `1` | `0` = AF3 sanitised the name or `-i` is a per-sample model. A `1` does not prove identity (a stale `results_shard_*`) |
| `input_source` | `own table` | `lineage` only with `--allow-lineage` |
| `designed_n_res` | summed segment lengths | residues `designed_plddt` averages |
| `<name>_n_res` | the count you expect | free regions: residues `<name>_plddt` averages; nothing ties your spans to what a tool did |
| `chain_pae_min_maxdiff` | **≤ 0.05 Å** (above 0.1 errors) | `chain_pair_pae_min` recomputed from the PAE over the chain blocks, identity order. Blind to permutations the matrix is invariant to (identical copies) |
| `chain_pae_min_margin` | **> 0.1 Å** | smallest maxdiff over every two-chain swap. At or below 0.1 the check could not have caught a swap on this row (not an error); `chains_ptm_binder` and which `iptm_<x>` is which copy stay unchecked |
| `binder_n_res` | the designed binder length | **the only catch for a wrong `--binder-chains` letter**; equal-length chains defeat it |
| `n_target_res` | the expected target total | any other value is a wrong input or `--target-chains` |
| `binder_seq_match` | `1`; NA = unchecked | binder chain equals the SAME letter's segment of `--sequence-column`. `0` is a value, not an error; a target letter passed as binder matches itself |

## Invocation and flags

```bash
# -w filters on a COLUMN (not name=): one design's exact alphafold3_path for the smoke test.
sapia run af3info <run_dir> -t <table> -i alphafold3_path -l verification -w alphafold3_path=<exact path>   # core only
sapia run af3info <run_dir> -t <table> -i alphafold3_path --binder-chains D --target-chains A:C --sequence-column mkcomplex_sequence
sapia run af3info <run_dir> -t <table> -i alphafold3_path --designed-chain A --designed-prefix rfd4proteina_loops_c1   # then: sapia collect af3info <run_dir> -t <table>
# ProteinMPNN-designed residues: paste the SAME string given to proteinmpnn --fixed-positions after '!'
sapia run af3info <run_dir> -t <table> -i alphafold3_path --region-chain A --region 'mpnn=!1:{rfd4proteina_loops_c1_seg1_start-7},{rfd4proteina_loops_c1_seg1_end+6}:{rfd4proteina_loops_c1_designed_length}'
# count residues below pLDDT 70, ignoring the first and last 5 residues of every chain: fresh -l per cutoff AND trim
sapia run af3info <run_dir> -t <table> -i alphafold3_path -l low70t5 --low-plddt 70 --low-plddt-trim 5   # then: sapia collect af3info <run_dir> -t <table> -l low70t5
```

| Flag | Default | Note |
| --- | --- | --- |
| `-t/--table` | none | **Required** |
| `-i/--input-column` | **sentinel `not applicable`: required in practice** | AF3's predicted structure column (`alphafold3_path`, `alphafold3_<label>_path`) |
| `--binder-chains` | unset | **exactly one chain**; AF3 letters are positional: after `mkcomplex` the binder is the LAST chain |
| `--target-chains` | unset | chain mini-language (`A,B,C`, `A:C`), disjoint from the binder; **the order is the order of the per-chain columns**, named by the lower-cased letter |
| `--ipsae-pae-cutoff` | `15.0` | binder block only (error otherwise). Å; a pair counts when `pae < cutoff`, strictly |
| `--sequence-column` | unset | binder block only (error otherwise). The `/`-chainbreak column alphafold3 ran on; segment i is chain `chr(ord('A') + i)`. If alphafold3 ran with `--positions` slicing the binder, the correct chain gives `0` |
| `--designed-prefix` | unset | the leaf prefix of an rfd4proteina (generated residues) or proteinmpnn / atomium (residues free to change) leaf. Read per design: `<prefix>_n_generated_segments` or `<prefix>_n_designed_segments`, `_seg<k>_start/_end` (k = 1..n), `_designed_length` |
| `--designed-chain` | unset | **one** chain letter, as the FILE letters it; in a homo-oligomer name chain A (copies are tied by symmetry) |
| `--region-chain` | unset | with `--region`: **one** chain letter as the FILE letters it; positions are 1-based along it in file order, amino acids only |
| `--region` | unset | repeatable `NAME=SPANS`. NAME `[a-z][a-z0-9]*` (no underscore), not a fixed stem (`plddt`, `binder`, `designed`, `chain(s)`, `n`, `stem`, `input`, `target`, `status`, `path`, `name`, `region(s)`, `tokens`, `iptm*`, `ipsae*`, `ipae*`). SPANS: comma list of `a:b` (inclusive) or `a`; numbers may be `{expr}` islands (integers, `+ - * //`, bare columns; `{table.column}` refused). Leading `!` = every residue EXCEPT the spans. One chain: no `/` |
| `--low-plddt` | unset (nothing new computed or written) | CUTOFF in (0, 100], else the submit raises. Writes ONE column, `n_low_plddt`: protein residues of all chains with pLDDT **strictly below** CUTOFF (a residue exactly at it is not counted), over the same per-residue value as `plddt_mean` / `plddt_min` (the mean of `atom_plddts` over all atoms of the residue), one count per residue. **The table does not record the cutoff** (it is echoed only as `low_plddt_cutoff` in the per-design raw TSV under `.submissions/<NN>/`): a changed value needs a fresh `-l`, as every other flag |
| `--low-plddt-trim` | unset = 0 | needs `--low-plddt` (refused alone); integer N >= 0 (negative or non-integer refused). In `n_low_plddt` only, ignores the first N and the last N protein residues of **every chain** (file order), so 4 chains lose 8N residues; `plddt_mean`, `plddt_min` and every other column keep all residues. A chain with <= 2N protein residues makes the row `error: ... chain X has only M protein residues` (never a silent 0). **Not recorded in the table either** (echoed as `low_plddt_trim` in the raw TSV): a changed N needs a fresh `-l` (e.g. `-l low70t5`) |
| `--allow-lineage` | **off** | structure and `--sequence-column` may come from an ancestor table; read `input_source` |
| `--designs-per-task` | `20` | |
| `-l/--dir-label` | empty | **refused if a `_`-segment starts with `iptm`, `ipsae`, `ipae`, `binder` or `designed`**: the collector resets per-chain columns by prefix, and `af3info_binder`'s `plddt_min` IS `af3info`'s `binder_plddt_min` in the table |

Resources: 2 CPU, 4 GiB, 30 min per task; Modal image `debian_slim` + `gemmi==0.7.5` + `numpy==2.5.3`. **On vib it is ready to run**: the task script calls `sapia_activate_workspace`, so it runs in the env `sapia` was submitted from (the workspace venv on vib, the image on Modal), so it needs **no `[activation]` entry in `prosapia.toml` and no activation script at all**.

Region islands use loopscan's own-table-first walk (a copy of its resolver): the first table with the column answers and a blank cell is an error row, never an ancestor's number; no `--allow-lineage` needed. Designed positions: if `-t` carries `<prefix>_n_generated_segments` or `<prefix>_n_designed_segments`, every value is the row's own cell and a blank is an error row (no nearest-non-null mixing of a child's count with a parent's `seg<k>`); if `-t` carries neither, the lineage is walked (nearest non-null), so a proteinmpnn child reads its backbone's positions without `--allow-lineage`. A design that cannot resolve (count NA, a missing seg cell, 0 segments) is an error row with the reason; if NO design resolves the submit raises (a prefix typo).

## Columns collected

Prefix `af3info_` (or `af3info_<label>_`). Columns of a block not requested are absent, and an earlier run's values under this leaf are blanked on collect. `_status` is `OK` / `error: …` / `missing`: `OK` is the only proof of success, with `alphafold3_status == "OK"`. `_path` is the scored structure (on Modal `/runs/outputs/…` against `alphafold3_path`'s `outputs/…`: strip `/runs/` to compare). Trust columns are above. Higher is better for every score.

| Column | Block | Meaning |
| --- | --- | --- |
| `plddt_mean`, `plddt_min` | core | residue-mean pLDDT (0–100; per residue the mean of `atom_plddts` over all its atoms) averaged / minimised over every protein residue of the file; `_min` shows a frayed terminus. All chains, blind to placement |
| `binder_plddt`, `binder_plddt_min` | binder | the same, binder chain only (boltzconf's is Boltz's per-token value; af3conf and earlier af3info leaves used the CA atom). Feeds only these two columns; ipSAE and the `iptm_*` / `chain_*` columns do not read pLDDT |
| `chains_ptm_binder` | binder | AF3 `chain_ptm` of the binder, 0–1; order assumed |
| `iptm_binder_mean` / `_max` / `_top2` | binder | mean / highest / mean of two highest per-target-chain symmetrised `chain_pair_iptm`; `_max` or `_top2` for a binder spanning protomers, `_mean` is diluted |
| `iptm_<x>` | binder | the same for chain x; never NA on OK |
| `ipsae_pae_cutoff` | binder | Å: **never pool ipSAEs at different cutoffs** |
| `ipsae_binder_max` | binder | highest `ipsae_max_<x>`, 0–1: **the headline interface column**; NA only when no chain has a pair under the cutoff |
| `ipsae_binder_top2` / `_mean` | binder | carry the reference's 0.0 for an unreached chain: diluted, never gate on `_mean` |
| `ipsae_binder_min`, `ipsae_min_<x>` | binder | `ipsae_min_<x>` = weaker direction of binder–x (NA if either is NA); `ipsae_binder_min` = MAX over chains of it (best chain's weaker direction, not the weakest chain). Derived in the collector; ours |
| `ipsae_binder_to_<x>`, `ipsae_<x>_to_binder`, `ipsae_max_<x>` | binder | frame on the binder / on x / the larger; NA when no pair is under the cutoff, never 0.0 |
| `ipsae_n0res_*_<x>`, `ipsae_d0res_max_<x>`, `ipsae_nres_binder_<x>`, `ipsae_nres_<x>` | binder | SUPPORT. `n0res`: residues behind the best score (2 is one residue, not an interface); `d0res` is 1.0 for every `n0res ≤ 26`; `nres_*` are real counts, 0 is real and is exactly when `ipsae_binder_to_<x>` is NA |
| `designed_plddt`, `designed_plddt_min` | designed | mean / worst residue-mean pLDDT over the union of the designed residues |
| `<name>_plddt`, `<name>_plddt_min` | region | mean / worst residue-mean pLDDT (0–100) over the region's residues, same definition; one trio per `--region`, blanked on collect when no longer requested |
| `n_low_plddt` | core, `--low-plddt` | integer: protein residues of the file (all chains, minus the `--low-plddt-trim` termini of each chain) with residue-mean pLDDT < CUTOFF. **Lower is better**; 0 is a measurement (NA = error row, mask on `_status`). The cutoff and trim are in the column name nowhere: name the `-l` after them. **The only count column**: leaves collected with the previous version also carry `designed_n_low_plddt`, `<name>_n_low_plddt` and `binder_n_low_plddt`, which new leaves never write, and a rerun does not touch them |

The pLDDT of the non-designed part is derivable, not a column: (chain_n_res × mean − `designed_n_res` × `designed_plddt`) / (chain_n_res − `designed_n_res`), with `binder_plddt` and `binder_n_res` as mean and chain_n_res when the binder is the designed chain. **NA is never 0**; mask on `af3info_status` first. ipSAE is a verbatim port of `boltzconf_worker.py` (`ipsae_d0`, `ipsae_asym`, `reject_nucleic_acid`; `DunbrackLab/IPSAE/ipsae.py`): raw asymmetric PAE, strict `<`, NA instead of the reference's 0.0. Compare with `boltzconf_*` only as ranks within one batch, same cutoff and target set (AF3 stores PAE to 0.1 Å).

## Filter

Cuts come from your own batch's distribution (`table-analyst`). To pick one design per parent by confidence, require `af3info_status == "OK"`, then within each `parent_name` take the row with the smallest `af3info_<label>_n_low_plddt` (the cutoff and trim are the ones you passed to that `-l`, written nowhere in the table: name the label after them, e.g. `-l low70t5`).

```python
def apply_filter(df):
    ok = ((df["alphafold3_status"] == "OK") & (df["af3info_status"] == "OK")
          & (df["af3info_input_source"] == "own table") & (df["af3info_stem_matches_name"] == 1)
          & df["af3info_binder_n_res"].between(40, 60)          # the DESIGNED binder length
          & (df["af3info_ipsae_pae_cutoff"] == 15.0))
    good = df[ok]
    return good[(good["af3info_designed_plddt"] >= 75.0) & (good["af3info_designed_n_res"] >= 8)
                & (good["af3info_ipsae_binder_max"] >= good["af3info_ipsae_binder_max"].quantile(0.75))
                & (good["af3info_ipsae_n0res_binder_to_a"] >= 8)]   # support behind the score
```

If `chains_ptm_binder` or a per-chain value decides, also require `af3info_chain_pae_min_margin > 0.1`.

## Traps, with their signatures

- **Siblings come from the file, not the design name**: `… is not named <prefix>_model.cif` on every row means the wrong column. Only the top-ranked model is read.
- **Stale OK after the alphafold3 leaf changes underneath**: run AND collect with `--force`, or a fresh `-l`. A blank own input cell keeps the row's old status (`clean_ready` drops it from collect): the `alphafold3_status` gate removes it.
- **The designed frame gate checks a count, not an arrangement**: a chain of the right length with other content (an equal-length `mutate` swap, a rebuilt chain) passes. Check a residue at a segment position (Invariants).
- **Paste the SAME fixed-positions string.** The table does not record what proteinmpnn fixed, so `--region 'mpnn=!<string>'` is only as right as your copy: another `--fixed-positions`, `--symmetry` tying or chain scores other residues and still says `OK`. Copy it from the proteinmpnn command with its `{expr}` islands unchanged; it describes ONE chain (`/` is refused), and with `--symmetry` the chain scored stands for the tied copies.
- **A region name equal to a `-l` label collides** (`af3info_<label>_plddt_min` would be written by both). The submit refuses either order when the other is already in the table.
- **Memory**: `pae` is a Python list, ~150 MB at 1100 tokens (n²; the 4 GiB limit near 7k), in every block. Signature: every design of a task `missing`; raise `--mem`, a lower `--designs-per-task` does not help.
- **A first submit without `-i` poisons the leaf** (`not applicable` is recorded before the builder refuses): `'af3info[_<label>]' was run with --input-column 'not applicable'`. Use a fresh `-l`.
- **Reruns**: each run writes a fresh `.submissions/<NN>/` listing its designs in `af3info_tasks/`: a killed task collects `missing`, never an older `OK`.

## Invariants a worker can check

On a first real leaf under a `verification` label, against numbers af3info did not compute:

- `plddt_mean` / `plddt_min` equal the mean / min over protein residues of the per-residue mean B-factor of all atoms in the CIF; `n_res_struct` equals `len(token_chain_ids)` in the raw confidences JSON; `chains` equals the CIF's chain ids.
- Designed: the residue at a segment's start (designed chain, file order) is the one `<prefix>_designed_sequence` has there (independent source); `designed_plddt` equals the mean of the per-residue mean B-factor over those positions; `designed_n_res` = Σ(`seg<k>_end − seg<k>_start + 1`). Break it: `designed_length` edited by one must give `error:` naming both numbers.
- Regions: recompute `<name>_plddt` from the per-residue mean B-factors at the span positions (`!`: every position not in the string). For an MPNN region, the residues that differ from the backbone's sequence (the parent row) must all lie inside the region, and the fixed ones must be identical.
- Binder: `binder_n_res` equals the designed length and the segment length in `mkcomplex_sequence`; max \|summary `chain_pair_pae_min` − block minimum of `pae`\| equals `chain_pae_min_maxdiff`, the smallest over every swap equals `chain_pae_min_margin`. A target letter as `--binder-chains` gives a clean `OK`, `binder_seq_match = 1` and a target's length; a non-AF3 structure column gives `error:` and NA everywhere.

## What it is blind to

- **Whether the design is the intended molecule**: every column is the predictor's belief about its own output; identity rests on `stem_matches_name`, `binder_seq_match` (named chain) and the length gate, and nothing catches a stale shard.
- **Placement and contacts**: `epitope` (where it bound), `dockq` (reference mode), `usalign` (self-consistency), `cms`, `pyrosetta` (area, shape, energy), `ringfit` (protomer occupancy); `ipae_*` is boltzconf only.
- **`<name>_plddt` is a confidence over residues you chose**: it does not know they are the ones a tool designed or that the sequence there changed. **`designed_plddt` is a confidence, not designability**, and knows the residues are the generated ones only through the length gate. Also blind: chain swaps the PAE minima cannot separate, the order of `chain_ptm` / `chain_pair_iptm`, other samples and seeds, the reference's other scores (`ipSAE_d0chn`, `pDockQ`, LIS), and AF3's `iptm`, `ptm`, `has_clash` (from `alphafold3`).

## Verification status of `--low-plddt` and `--low-plddt-trim`

Checked on synthetic predictions only (hand-built CIF and confidences JSON with set pLDDT values, non-CA atoms 20 points from the CA so the CA and residue-mean readings differ; the pLDDT columns and `n_low_plddt` equal an independent gemmi residue-mean recompute; with the trim, low residues planted at the termini and in the middle of both chains of a 2-chain file count only the middle ones and a residue exactly at the cutoff is not counted; `--low-plddt-trim 0` equals the untrimmed count; a chain with <= 2N residues errors the row with NA; trim without `--low-plddt` and a negative trim are refused; a run without the flags is byte-identical to the previous version; dropping `--low-plddt` blanks `n_low_plddt` on collect). **Not run on real AF3 output.**

## Changes from af3conf

`chains` is now the letters found in the file (the `binder|targets` echo is gone; flags are in the leaf's `.meta.json`). `ranking_score` is no longer echoed (`alphafold3_ranking_score` has it). New: `plddt_mean`, `plddt_min`, the designed block, the free `--region` block, the reserved label stems `binder` and `designed`. Binder-block names are the same; its values were identical to the old worker on synthetic predictions while af3info read the CA atom, but `binder_plddt` and `binder_plddt_min` now use the residue mean and differ from af3conf's; `af3conf_*` and `af3info_*` are different leaves.
