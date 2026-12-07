# Using RFD4-Proteina

`sapia run rfd4proteina` generates designs with RFD4-Proteina, spawning a new child table. What sets it apart from [RFdiffusion3](rfdiffusion3.md) is that it **co-designs sequence and all-atom structure in one pass** — the output CIF carries side chains and residue identities, not a poly-glycine backbone — and that the design problem lives in a **condition spec**: a YAML or JSON file whose top-level keys are design names. You pick binder, motif scaffold or refinement with the spec, not with a mode flag.

Input is **CIF only**. A PDB column is never converted and is not checked here; upstream rejects it.

`sapia run rfd4proteina --help` is the authoritative flag list; this page covers the spec and its numbering traps, root versus child runs, and which columns to read first.

## The spec

Three fields per design key: `input` (a path to `.cif`/`.bcif`/`.mmjson`, bare or `.gz`/`.zst`, resolved **against the spec file's own directory**), `contig`, and `conditions`.

A contig is one comma-separated string: `/0` breaks a chain, a bare number or range is an expandable (designed) segment whose length is drawn per design, and an alpha-leading token like `A17-131` preserves that range of the input.

```yaml
# a de-novo binder chain, a chain break, then the whole target chain A
pdl1_binder:
  input: 5o45_cropped.cif.zst
  contig: "50-120, /0, A17-131"
  conditions:
    C_CRDGRP:                                  # target backbone as one rigid group
      1:
        - select: "sel('A/*/*/[N,CA,C,O]') and not has_nan_coord()"
    C_SEQ:                                     # the target's sequence is known
      true:
        - select: "sel('A')"
    C_HOT:                                     # hotspots are ATOM-level, not a residue list
      true:
        - select: "sel('A/*/56/[CG,OH]')"
        - select: "sel('A/*/115/[CG,SD]')"
        - select: "sel('A/*/123/[CD2,OH]')"
```

Two numbering traps, neither of which errors:

**Residue ids in a spec are mmCIF `label_seq_id`, not `auth_seq_id`** — the numbering PyMOL hides unless you `set cif_use_auth, off`. A contig in the wrong frame preserves other residues than the ones you named; upstream raises only when the span runs outside the chain, so a wrong-frame span that happens to sit inside the chain's label range is accepted silently.

**Every output chain is renumbered from 1, the target included.** A spec written against `A17-131` comes back as residues 1-115 of chain A, and every downstream residue index inherits that offset. `rfd4proteina_src_map` and `rfd4proteina_renumber_offset` carry the `SA_SRC` labels, which are the only route back to the input's numbers.

`--contig STRING` overwrites the contig of **every** design key that runs, silently and unchecked. In a root run it is written into that submission's staged copy of the spec (your file is not modified) and may hold no `{expr}` island; in a child run it is set on the template before resolution, so islands resolve per row. Varying the contig over one spec needs a fresh `--table-label` per variant.

## Root vs child

- **Root** (no `-t`): the spec carries its own `input` and every top-level key is a design problem. `--designs` selects a subset of keys, `--num-replicates` is the **total** per key, and `--num-jobs` splits those replicates over tasks. There is no lineage, so a `{expr}` island anywhere in the spec, `--contig` or `--target-segments` is refused at submit time rather than passed to upstream as literal braces.
- **Child** (`-t <table>` plus `-i <CIF column>`): the spec is a one-key **template** with **no** `input` (the `-i` column overrides any it sets), instantiated once per ready row and named after it. `contig` and `conditions` may carry `{expr}` islands resolved on that row, `--num-replicates` is per row, and `--num-jobs` is ignored because the rows are the fan-out.

Use `rfd4proteina_cif_path` as `-i`, never `rfd4proteina_path`, which is the converted PDB.

```yaml
# child template: keep the parent design's preserved chain, build a new chain against it
rescaffold:
  contig: "60-80, /0, A1-{rfd4proteina_n_preserved_found}"
  conditions:
    C_CRDGRP:
      1:
        - select: "sel('A/*/*/[N,CA,C,O]') and not has_nan_coord()"
    C_SEQ:
      true:
        - select: "sel('A')"
```

That contig sizes the preserved range from the parent row's own file rather than from the crystal structure it came from, which is the point — but check two things on the parent generation first. `rfd4proteina_n_preserved_found` is the total over **all** preserved chains, so confirm `rfd4proteina_src_map` names a single output chain; and confirm `rfd4proteina_designed_chain` is *not* `A`, since the template assumes the preserved chain is the one lettered A.

## How the array is distributed

One task is one `rfd4-generate` process with its own output directory and an explicit seed of `base + task_index`. Several design keys and several replicates inside one task share that process, so the weights load once for all of them.

| Lever | Mode | Effect | Model load |
| --- | --- | --- | --- |
| `--designs K1,K2` | root | Selects which spec keys run; each gets its own tasks. | — |
| `--num-replicates N` | both | Root: the **total** per key, divided by `--num-jobs`. Child: N designs **per row**, so the run is rows x N. | — |
| `--num-jobs N` | root | Splits one key's replicates over N tasks. Ignored in child mode. | **Once per task.** |
| `--shard-size N` | child | Packs N rows into one task, run **in series** in one process. | **Once per task**, shared by its N rows. |

A child task therefore holds `--shard-size x --num-replicates` designs in series. Upstream publishes no per-design runtime, so size the shard from a measured run and raise `-T` to match.

## What to read on the rows

`rfd4proteina_status` first: `OK` is the only proof of success, and an error row carries every column as NA except `rfd4proteina_cif_path` where a file exists.

Then the design itself. `rfd4proteina_designed_chain` is the chain the model invented residues in, derived from the structure rather than assumed. `rfd4proteina_designed_sequence` and `_designed_length` describe that whole chain — what a predictor folds — while `_designed_generated` is just the invented part, smaller when a motif sits in the same chain. `rfd4proteina_n_generated_segments` and `_seg<k>_start` / `_end` say where along the chain the invented residues sit, as 1-based integers a downstream `{expr}` can consume, for example to build a ProteinMPNN `--fixed-positions` for the loops only.

**No column here says a design is good.** Metrics are forced off — they would need an AF2/AF3/OpenFold3 runtime this tool does not carry — so there is no confidence, designability or interface score, and a co-designed sequence is not independent validation of its own backbone. Confidence comes from a predictor step afterwards.

Re-collecting into a table that already holds older columns from this leaf **leaves them in place**: the driver writes only the columns a collect emits and never deletes a row. Put new work under a fresh `--table-label` so it lands in a clean child table.

## Other overrides

`--seed` (base seed), `--design-prefix`, `--compile-model` (re-enables torch.compile, off by default because the warm-up cache dies with the container), `--no-prevalidate` (prevalidation is on by default and fails a bad spec before the first sample), `--quiet-model`, and repeatable `--set key=value` for any Hydra option without a flag.

`--set` values must contain no space. A key that is one of the tool's own overrides replaces it and the builder says which it dropped. `skip_existing` is forced to `false` so prosapia's `--force` and label rules own the rerun contract.

**`partial_t` is a corruption level in (0,1), not Angstroms** — near 1 stays close to the input, the opposite direction and unit from rfd3's `--partial-t`. Partial diffusion is reachable only through `--set`, and nothing here checks its settings; a designed segment written as a length range is generated from scratch whatever `partial_t` says. **Symmetry is not supported** (upstream marks it planned).

## Backends

On Modal the weights live on a Volume mounted at `HF_HOME`, named `sapia-rfd4proteina-hf` and renamable under `[modal.volumes]` in `prosapia.toml`. **Populate it once before the first run**: many containers racing to download the same 1.74 GB bundle at first use is the failure mode to avoid. On SLURM, point `[activation] rfd4proteina` at an activation script and send GPU work to a GPU partition with `-p`.

## Example

```bash
# first run: a binder spec, 4 designs over 2 tasks
sapia run rfd4proteina outputs/RUN --spec specs/pdl1.yaml \
    --num-replicates 4 --num-jobs 2 -e modal --table-label v1

# child run: one template per row of a previous table, 4 rows per task
sapia run rfd4proteina outputs/RUN -t table2 -i rfd4proteina_cif_path \
    --spec specs/rescaffold_template.yaml \
    --num-replicates 4 --shard-size 4 -e modal -T 06:00:00

# contig from the flag, resolved per row
sapia run rfd4proteina outputs/RUN -t table2 -i rfd4proteina_cif_path \
    --spec specs/rescaffold_template.yaml \
    --contig '60-80, /0, A1-{rfd4proteina_n_preserved_found}' \
    --table-label c1 -e modal
```
