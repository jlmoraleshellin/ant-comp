# Using chainsel

`sapia run chainsel` writes a new structure file per design holding a chosen set of its chains, and records the path as `chainsel_path`. It annotates the table it reads (an `update` tool), so a later step consumes `chainsel_path` like any other structure column.

Four things it does, from one small chain language: **keep** a subset of chains, **rename** them, **merge** several source chains into one output chain, or — with `--split` — **cut** one source chain into several by residue position. Typical uses are pulling the binder out of a predicted complex, merging protomers that a predictor split apart, and splitting an RFdiffusion design whose binder and target share one fused chain.

`sapia run chainsel --help` is the authoritative flag list; this page covers the two languages and what to check afterwards.

## Keeping, renaming and merging (`--chains`)

Comma-joined, **in output order**. A bare id means `id:id`; `source:output` renames; `A+C:A` merges:

```bash
--chains E                  # keep chain E only, still called E
--chains A:X,B:Y            # keep A and B, write them as X and Y
--chains 'A+C:A,B+D:B'      # merge A and C into one chain A, B and D into one chain B
```

Chains are named by their **auth ID** — the chain column you see in a PDB file — not the mmCIF label ID. **Chains you do not name are dropped**, which is the point of the tool and also its sharpest edge: `--chains A` on a complex silently gives you a binder-only file if A is the binder, and a target-only file if it is not.

A merge keeps residues in the order listed and never re-sorts them. Merged chains with repeated residue numbers are an error unless you renumber.

## Cutting by position (`--split`)

```bash
--split 'A:1-60>D+61-212>A,B:1-60>E+61-212>B'
```

Read it as: of source chain `A`, positions 1-60 become chain `D` and positions 61-212 become chain `A`. Positions are **1-based counts of the residues chainsel keeps** (polymer only, unless `--keep-het`) — not the residue numbers in the file. The segments must **tile each chain exactly**, with no gap and no overlap, which is what stops a typo from quietly dropping a stretch of the protein.

Output chains are written in ascending ID order, not the order you listed, and are always renumbered 1..N. `{expr}` islands resolve per design, so a cut point can come from a column:

```bash
--split 'A:1-{binder_len}>B+{binder_len+1}-{total_len}>A'
```

`--split` is exclusive with `--chains`.

## Numbering

- `--renumber` — renumber each output chain 1..N, continuous across a merge.
- `--renumber-from 'A:19-59,C:107-155'` — number each source chain consecutively from `<first>`; the optional `-<last>` is checked against the residue count, which is the cheapest way to assert you kept what you meant to. Every kept chain must be listed.

The default keeps the source numbers. The two flags are mutually exclusive, and neither affects `--split`, which always renumbers.

## What is kept

By default only amino- and nucleic-acid residues, including the protonation-state names `HIP`, `HID`, `HIE`, `ASH`, `GLH`, `CYX`, `CYM` and `LYN`. Other protonation spellings (the CHARMM `HSD`, `HSE`, `HSP`, and `TYM`, `ARN`, `HIN`) are **not** recognised and are stripped. `--keep-het` keeps HETATM residues — ligands, ions, waters — as well.

Input may be PDB or mmCIF; only the first model is read, and hydrogens and alternative conformations are dropped. `--out-format cif` writes mmCIF; the default PDB needs one-character chain IDs.

`-i`/`--input-column` is **required** — there is no default structure column, because no structure column is a defensible guess.

## What to check afterwards

A chain that does not exist is an error row and no file. A wrong chain or a tiling-but-wrong cut **is not detected**: the file is written and looks fine. Read the columns:

| column | meaning |
| --- | --- |
| `chainsel_n_chains` | output chains written (a merge lowers it) |
| `chainsel_n_res` | residues written, over all output chains |
| `chainsel_n_atoms` | atoms written |
| `chainsel_chains` | output chain IDs, comma-joined, in written order |
| `chainsel_chain_n_res` | `--split` only: residues per output chain, `A=152,D=60` |
| `chainsel_chain_mean_b` | `--split` only: mean B-factor per output chain |
| `chainsel_cif_ids`, `chainsel_cif_label_chains` | `--out-format cif` only: whether source mmCIF label ids were kept, and the `label_asym_id` per output chain |

A column that does not apply, and every column of an error row, is NA — never 0. `chain_mean_b` is the fastest check after a split on a prediction: a segment that came out of the target and a segment that came out of the binder rarely share a mean confidence.

## How the array is distributed

CPU-only, and a fraction of a second of gemmi per design, so the cost is mostly per-task overhead. `--designs-per-task` (default 100) packs that many designs into one task, run in series. Lower it for more parallelism; raise `-C` to run more tasks at once.

A design that errors — an absent chain, a cut that does not tile — is an error row and the rest of its batch still runs.

## Example

```bash
# pull the binder (chain A) out of a predicted complex, for a monomer refold
sapia run chainsel outputs/RUN --table table3 -i boltz_path --chains A
sapia collect chainsel outputs/RUN --table table3

# split an RFdiffusion design whose binder and target share one chain
sapia run chainsel outputs/RUN --table table1 -i rfdiffusion3_path \
    --split 'A:1-60>B+61-212>A' --out-format cif
```
