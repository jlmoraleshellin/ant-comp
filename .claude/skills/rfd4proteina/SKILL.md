---
name: rfd4proteina
description: >-
  Which binders, motif scaffolds or complexes does RFD4-Proteina co-design, sequence AND all-atom structure together, from a condition spec? `create` on Modal and vib, ROOT from `--spec <yaml>` or CHILD from a table (`-t` + a CIF column, spec as a `{expr}` template); writes the designed chain, its sequence, and the source labels the output carries (`src_map`, `renumber_offset`). Load before composing an rfd4proteina run, writing a condition spec or template, or reading any residue number off its rows. Traps: the chain-break literal is `/0`; residue ids in a spec are mmCIF `label_seq_id`, not `auth_seq_id`; every output chain is renumbered from 1, the TARGET included; `-i` must be a CIF column (a PDB is not checked here: upstream rejects it, and nothing converts it); a condition that matches zero atoms is NOT an error upstream; the tool checks no numbering, preserved residues, crop or partial-diffusion setting; `sel('B/*/N')` parses `N` as a residue id.
---

# rfd4proteina

Wraps **RFD4-Proteina** (`rfd4-generate`, package `rfd4-proteina`, import `rfproteina`), a Baker Lab x NVIDIA latent flow-matching model that **co-designs sequence and all-atom structure** from a YAML/JSON *condition spec*. `action="create"`, with a **root** mode (no `-t`, the spec carries its own inputs) and a **child** mode (`-t <table> -i <cif column>`, the spec is a per-row template). Runs on `--executor modal` and `--executor slurm` (vib).

**It is not `rfdiffusion3`.** Different model, different package, CIF-only input, a different spec language, and it emits side chains and a sequence rather than a backbone. No rfd3 hotspot flag or `--extra-spec` field carries over, and `--contig` takes rfd4 contig syntax, not rfd3's.

## Premise, and when the numbers are meaningless

The design problem lives in the `--spec` file: which structure to read (`input`), which of its residues to keep (`contig`), and what to tell the model about them (`conditions`); `--contig` can overwrite the spec's contig for every key that runs. This tool is a **pass-through**: it stages the spec with every structure it references, splits replicates across tasks, and turns the generated CIFs into rows. It never authors, translates, infers or checks a spec (`--contig` and `--target-segments` only write the strings you give into the staged copy); whatever upstream does with it, an error in the task's `.err` or silent acceptance, is what you get.

The numbers are meaningless when:

| Condition | What you see | What it means |
| --- | --- | --- |
| A `select` string matches zero atoms | the run completes, exits 0, designs look fine | **not an error upstream.** The model was told nothing about that region. Only the per-design condition summary in the task log shows it; the tool runs `verbose=true` so it is there. |
| The spec's residue ids are `auth_seq_id` | nothing at submit; the designs preserve other residues than the ones you named, or upstream raises in the task `.err` | spec ids are **`label_seq_id`** (atomworks parses with `use_author_fields=False`). Renumber the contig. |
| You read a residue number off these rows as an input number | silently off by the chain's offset | every output chain is renumbered from 1. `renumber_offset` / `src_map` carry the `SA_SRC` labels, which are not confirmed to be input numbers (see **Source-label columns**). |
| `compress_outputs` was turned back on via `--set` | `found: 0` in the task log, an error row per task | the collector reads plain `.cif` only. |
| A quality judgement is wanted | there is no such column | nothing here scores a design. See **Blind to**. |

**Alpha software.** The Modal image pins `rfd4-proteina==0.0.3`, the only PyPI release; upstream `main` is ahead of it and the published docs already drift from the code (`*_input.cif` is documented but not written; the `SA_SRC` label format in the docs is not the one the code writes). A version bump needs a fresh verification run.

**Every upstream claim here was checked against the PINNED release, not just against `main`.** The 0.0.3 wheel (`py3-none-any`, no platform constraint) was unpacked and diffed: `configs/inference.yaml`, `configs/inference_experiment/quickstart.yaml`, `generate.py`, `proteina.py`, `inference_utils/{datasets,condition_spec,contig_spec}.py`, `transforms/inference_annotations.py`, `utils/{standard_annotations,structure_files,hub,common}.py` and `metrics/utils/metrics_utils.py` are **byte-identical** to the clone at `main` HEAD, including the checkpoint revision pin `a06e2509c7033b010fc43614e9fd840303588502`. Redo that diff when the pin moves.

**This tool targets the installed prosapia** (`0.1.0.post56.dev0+08b84ba`): `ManifestCtx` carries `source_df` / `target_df` / `submission_dir` / `leaf`, every submit writes into its own `<leaf>/.submissions/<NN>/`, and a collector's `out_dir` is the submission dir being collected (`leaf_dir` is the leaf). The collector reads its per-task and per-row bookkeeping from `<submission>/.rfd4proteina.json`, because the leaf-wide `.meta.json` is merged across submissions; only `root_designs` goes to the leaf sidecar.

### Out of scope (say so rather than assume it works)

Not wired up here, deliberately: inference-time **search / beam search / guidance**; **refolding metrics** (they need an AF2/AF3/OpenFold3 runtime this tool does not carry — metrics are forced off); **training**; **symmetry** (upstream marks it *Planned*); **cyclic peptides** (an open upstream issue claims support but documents no input format); the **antibody/VHH** path (`--config-name vhh`, which this tool does not select; whether `--set=--config-name=vhh` reaches Hydra is unknown); **partial diffusion as a flag** (it is reachable only through `--set`, see the input policy below); **PDB inputs in any form**, including conversion (see the input policy below); **multi-key child templates** (the tool instantiates the first key of the template and ignores the rest).

**Non-polypeptide chains (DNA/RNA/ligand) may appear in outputs. Support is NOT claimed.** `chain_types` records what was found, classified from residue names; that classification has not been checked against a real nucleic-acid or ligand output.

## What this tool does not check

It checks nothing about the design problem. Not checked: the spec's fields, suffixes or types; that `input` files exist or are CIF; that the contig's residues (from the spec or from `--contig`) exist, are in `label_seq_id` numbering or are the ones you meant; that a `--target-segments` crop exists in the input or is the right window; that residues you conditioned came back where they were; the partial-diffusion settings (`partial_t_*`, `partial_trajectory_fraction_steps`, their ranges, their exclusions, and their combination with an expandable contig); `--num-replicates`, `--num-jobs`, `--shard-size` and `--designs` values and combinations; a `{expr}` island in a root spec; the size of `--shard-size x --num-replicates` against the walltime. Where upstream raises, the error is in the task's `.err` and the collector reports `error: no generated structures`; where upstream accepts, the design runs against whatever you wrote.

Odd inputs fail loudly with unrelated errors, none refused: `--num-jobs 0` (ZeroDivisionError); `--shard-size 0` (`range()` ValueError); a negative `--shard-size` (no rows: sidecar written, "No designs to submit.", exit 0); a negative `--num-replicates` (a real task with `num_replicates=-3`); `--num-jobs` above `--num-replicates` (0-replicate tasks that may each load the model, exit 1 in the task script, one `<group>_failed` error row each); a non-string YAML key, an empty `global_args:`, an empty spec file or an empty child template (TypeError / AttributeError / StopIteration); the root key rule runs over ALL spec keys before `--designs`, so a stray odd key blocks a run that never selected it; `--designs` with unknown keys drops them silently, and with none matching prints "submitting 0 ..." and exits 0.

Two things are checked, because the tool's own plumbing depends on them: a ROOT design key must match `[A-Za-z0-9_]+` (it rides in the comma-joined `subset_to_examples` field and in the collector's `<key>_[0-9]*` glob), and in a CHILD run two row names that sanitise to the same design key raise (they would share one output directory and the second design would overwrite the first with no error anywhere).

### Source-label columns, read with care

`n_preserved_found`, `src_map` and `renumber_offset` report what is written in the generated CIF's `SA_SRC` annotation (`annotation_src-component_1_atom`): a residue taken from the input carries `<chain><res_id>`, one the model invented carries `<min>-<max>`. They follow the token the code reads, and the collector's own docstring says that whether that token is the residue's number in the INPUT or its slot in the ASSEMBLED design (a contig renumbers each preserved segment from 1 per chain-run, per the 0.0.3 source) was **never confirmed on a real output**. Under the slot reading `renumber_offset` would be 0 and `src_map` would not name input residues. Use invariant 2 below to settle it before treating `input = output + offset` as true.

| Column | Read it as |
| --- | --- |
| `n_preserved_found` | residues in the generated CIF carrying a preserved source label. Not compared with anything: it is a count of what is there |
| `src_map` | per preserved output chain, the labels it carries, e.g. `A=A17-131`; `;`-joined per source chain, `,`-joined per output chain |
| `renumber_offset` | per preserved chain, `label - output residue number`, e.g. `A:+16`; `A:nonlinear` means the chain is not one contiguous mapping |

A further check runs silently and is not a column: after converting the generated CIF to PDB, the collector counts atoms in the PDB. gemmi writes an **empty** PDB (just `CRYST1` + `END`) with no error when the source `_atom_site` loop lacks a column it needs; such a row becomes `error: cif to pdb conversion produced no atoms` rather than a structure column pointing at nothing.

## Root run vs child run

| | ROOT (no `-t`) | CHILD (`-t <table> -i <cif column>`) |
| --- | --- | --- |
| where the design problem comes from | every top-level key of `--spec`, each with its own `input` and `conditions` (its `contig` from the spec, or from `--contig`) | one template key in `--spec`, instantiated once per ready row |
| `input` in the spec | **required** per key | **ignored**: the table supplies it and the tool overwrites whatever the template sets |
| `{expr}` islands | **refused at submit** (no lineage): the run errors naming `--spec`, `--contig` or `--target-segments` | resolved per row up the lineage, integers only |
| `--num-replicates` | the **TOTAL** per design key | the number **per row** (run size = rows x this) |
| `--num-jobs` | splits those replicates over tasks, one key per task | ignored; the rows are the fan-out |
| `--shard-size` | ignored | design keys (rows) packed into ONE `rfd4-generate` call, in series, weights loaded once |
| `--designs` | selects spec keys (a key not in the spec is silently dropped) | ignored; select rows with `-f`/`-w` |
| row name | `<design_key>_t<task>_<replicate>` | `<parent_row>_<replicate>` |
| `parent_name` | `NA` (root table, gen 0) | the input row |
| staging | the spec and every structure it names are **copied** into the leaf and `input` rewritten to bare filenames | the instantiated spec is written with **absolute** `input` paths; nothing is copied |

### The child-run input policy: CIF only, never converted

`-i` must name a column holding a CIF-like structure (`.cif`, `.bcif` or `.mmjson`, bare or `.gz`/`.gzip`/`.zst`). **This tool never converts a structure and does not check the suffix:** a PDB column reaches upstream unchanged, and upstream rejects PDB for a condition spec (see the trap below). Do not convert silently to get past it: a converted file's `label_seq_id` need not equal its old residue numbers (gaps, insertion codes) while the spec's residue ids *are* `label_seq_id`, so every contig and hotspot would shift with no error anywhere, and converting cannot restore the bonds and formal charges that are upstream's stated reason for rejecting PDB.

This tool's own `rfd4proteina_cif_path` is a CIF column, so **a generated design can be fed back in as the structure of a new spec**. `rfd4proteina_path` is the converted PDB. If you must start from a PDB, convert deliberately outside the tool, check the result, and add the CIF as its own column.


**That feed-back is not partial diffusion**, and the child template below is not a partial-diffusion template: it preserves a chain of a previous design and generates a new chain against it. Partial diffusion is reachable only through `--set`: the pair `generation.args.partial_t_backbone` / `generation.args.partial_t_latent`, or `generation.args.partial_trajectory_fraction_steps=<f>`. The tool checks none of these settings. From upstream's 0.0.3 source (a source reading, not a confirmation from real output): `partial_t` is a corruption level in (0,1), near 1 stays close to the input, the opposite direction and unit from `rfdiffusion3 --partial-t`; expandable contig segments carry no input coordinates, so a designed segment written as a LENGTH RANGE is generated from scratch whatever `partial_t` is, and a chain to be partially diffused must be preserved by a contig range such as `A1-<n>`; every flow token is noised, so conditioned atoms come back near their input, not at it. Upstream documents partial diffusion only with a bare structure as `inputs=` (`docs/how-to/partial-diffusion.md`); nothing in the source ties the settings to a dataset kind.

### A worked child template

**Read this before writing one: the residue ids in a child template are in the INPUT ROW's own frame.** When `-i` is `rfd4proteina_cif_path`, that input is itself an rfd4 output, so **every one of its chains is already renumbered from 1** and the original target's `A17-131` is that file's `A1-115`. Carrying the original numbers over is the easiest way to preserve the wrong residues: a range that still falls inside the renumbered chain keeps whichever residues carry those numbers, and nothing here flags it. So **prefer an `{expr}` that reads the range from a parent column over a literal**.

```yaml
# specs/rescaffold_template.yaml -- exactly one key, no `input`.
# Keep the whole preserved chain of the parent design, generate a new chain against it.
#
# `A1-{rfd4proteina_n_preserved_found}` is the point of the example: it sizes the
# range from THIS row's own file instead of from the crystal structure the parent was
# built from. {expr} is integers only, and the column name is the bare parent leaf
# prefix -- a create tool's leaf is always its tool name, so never add a label here.
#
# TWO PRECONDITIONS, both of which you must check on the parent generation:
#   1. the parent preserved exactly ONE chain. `n_preserved_found` is the total over
#      ALL chains, so with two preserved chains this range is their sum and overruns.
#      Check `src_map` on the parent: one `<chain>=` entry, not several.
#   2. that preserved chain is lettered A. NOT VERIFIED against upstream: the letter
#      comes from the input's own chain id for a preserved segment, so it is A only
#      because the parent spec's target was chain A. Confirm `designed_chain` is NOT A
#      on the parent generation, and read the chain letters out of `chains`.
#
# The designed segment stays a literal: it is a LENGTH, not an index into the input.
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

```
sapia run rfd4proteina outputs/RUN -t table1 -i rfd4proteina_cif_path \
    --spec specs/rescaffold_template.yaml --num-replicates 4 --shard-size 4 -e modal
sapia collect rfd4proteina outputs/RUN --table table2
```

Resolution runs on the **parsed tree**, never on the raw text, and leaves non-string keys alone: `C_CRDGRP: {1: ...}` keys on the integer `1` and `C_SEQ: {true: ...}` on the boolean `True`, and a walker that stringifies keys turns them into `"1"` and `"True"` — a spec that still parses as YAML and then means something else. Row names are mapped to design keys by replacing every character outside `[A-Za-z0-9_]` with `_`; a collision after sanitising is an error, not a silent overwrite.

## Invocation and flags

```
# ROOT. rfd4proteina is a CREATE tool: it has no -l/--dir-label (argparse rejects it).
# Variants are kept apart by --table-label, which forks the child TABLE, not the columns.
sapia run rfd4proteina outputs/RUN --spec specs/pdl1.yaml \
    --num-replicates 8 --num-jobs 4 -e modal --table-label v1
sapia collect rfd4proteina outputs/RUN --table table1_v1

# ROOT, contig from the flag (spec keys keep input and conditions); one --table-label per contig variant
sapia run rfd4proteina outputs/RUN --spec specs/pdl1.yaml --contig '50-120, /0, A17-131' \
    --table-label c1 -e modal

# CHILD
sapia run rfd4proteina outputs/RUN -t table1 -i rfd4proteina_cif_path \
    --spec specs/rescaffold_template.yaml --num-replicates 4 --shard-size 4 -e modal
sapia collect rfd4proteina outputs/RUN --table table2

# CHILD, contig from the flag with an {expr} island read per row. The parent's columns are
# always bare -- rfd4proteina_cif_path, rfd4proteina_n_preserved_found -- whatever
# --table-label the parent ran under; the label is in the TABLE name, never the column name.
sapia run rfd4proteina outputs/RUN -t table1_v1 -i rfd4proteina_cif_path \
    --spec specs/rescaffold_template.yaml --shard-size 4 -e modal \
    --contig '60-80, /0, A1-{rfd4proteina_n_preserved_found}' --table-label c1
```

| Flag | Default | What it does |
| --- | --- | --- |
| `--spec PATH` | **required** | the condition spec (`.yaml`/`.yml`/`.json`). ROOT: every key carries its own `input`; the spec and every structure it names are copied into the leaf and the `input` paths rewritten to bare filenames, because upstream resolves a relative `input` against the **spec file's own directory**. CHILD: one key (the first is used), no `input`, `{expr}` allowed |
| `-i/--input-column` | none usable (**needed in a child run**) | the CIF column. A root run reads no column, so the default is a placeholder: a child run without `-i` fails in the builder with `KeyError: 'not applicable'` before anything is submitted, but only after the driver has written that column into the leaf's `.meta.json` (see the trap below) |
| `--designs K1,K2` | every key in the spec | ROOT only: subset of design keys, in the order given. A key not in the spec is silently dropped. Ignored in a child run |
| `--num-replicates N` | **1** | ROOT: the **TOTAL** per design key, split by `--num-jobs`. CHILD: the number **per row** |
| `--num-jobs N` | 1 | ROOT only: tasks to split each key's replicates over. Not clamped: above `--num-replicates` some tasks get 0 replicates (what upstream does with them is unchecked). Ignored in a child run |
| `--shard-size N` | **4** | CHILD only: rows packed into one `rfd4-generate` call, in series, weights loaded once. Lower than rfdiffusion3's 10 on purpose: a task holds `shard_size x --num-replicates` designs and upstream publishes no per-design runtime, so the product is what blows the walltime. Nothing warns about it |
| `--seed N` | drawn once at build time | base seed. Task k runs with `base + k`. A drawn base is only printed at submit, written in manifest field 5 (`.manifests/<table>_<leaf>_<stamp>_manifest.txt`) and in each task's log (`seed:`); it is in neither the sidecar nor the table, and the leaf `.meta.json` `args.seed` holds `None` |
| `--design-prefix S` | none | prefix for ROOT row names and for CHILD shard directories only; CHILD rows stay `<parent_row>_<replicate>`. Two child runs from one parent table into the same child table collide on row names and merge their leaves' columns into one row; `--table-label` forks a child run into its own table |
| `--compile-model` | off (eager) | turns torch.compile back on. The warm-up costs minutes and the Inductor cache dies with the container, so it only pays off for a long task |
| `--no-prevalidate` | off, i.e. **prevalidation is ON** | prevalidation builds each unique design once before generating. It runs **after** the weights load, so it saves GPU time, not model-load time |
| `--quiet-model` | off, i.e. **`verbose=true`** | verbose is on so the per-design condition summary (the only place a zero-atom condition shows) reaches the log |
| `--set KEY=VALUE` | none | raw Hydra override, repeatable, verbatim. Replaces a tool override of the same key and the builder says which it dropped. Only these are replaced: `inference_experiment`, `metrics_tags`, `skip_existing`, `compress_outputs`, `save_chain_of_interest`, `verbose`, `prevalidate_inputs`, `compile_lengths`. `inputs`, `out_dir`, `subset_to_examples`, `num_replicates` and `seed` are fixed arguments of the task script and are not deduplicated; what Hydra does with a duplicate key is not established here |
| `--contig STRING` | none (spec untouched) | **overwrites** the contig of every design key that runs with exactly this string, silently: a spec key with its own contig loses it, a key without one gains it, a YAML list is replaced by the string. Verbatim, no strip, no check; `--contig ''` writes an empty string, which upstream's `if contig:` (source reading, `condition_spec.py`) treats as no contig. It is rfd4 syntax: one comma-separated string, `/0` chain break, `label_seq_id` residue ids, designed segments as length ranges (`'60-80, /0, A1-115'`). ROOT: set in the staged copy after `--designs`; the spec file is never modified, and a `{expr}` island is refused at submit (as for any root spec text). CHILD: set on the template BEFORE `{expr}` resolution, so islands are resolved per row, integers only, like the template's own contig. It may contain `@TARGET_SEGMENTS@`, still substituted when `--target-segments` is given. No conflict check with the spec. Varying the contig over one spec needs a fresh `--table-label` per variant, and since the 2026-12-04 pin bump that is the ONLY way: a create tool has no `-l`, so every run writes identically-named `rfd4proteina_*` columns. Root rows are `<key>_t<task>_<replicate>`, so two variants on one table land on the same rows and the second silently overwrites the first's columns. `--table-label` forks the child table and keeps them apart. The root staged `spec.yaml` keeps the raw `global_args` block as written (not overwritten, not target-substituted), so a spec with `global_args.contig` shows two contigs there, the old one under `global_args` and the flag's in every key; the key wins (upstream's `split_global_args` is `{**global_args, **example}`, a source reading) and the tool folds `global_args` into each key before the overwrite, so the run uses the flag's. **The only reliable per-submission record of the contig is that submission's `<leaf>/.submissions/<NN>/spec/spec.yaml`**: root `original.<ext>` is the spec as written, and in a child run `template.<ext>` is the UNFLAGGED template and still shows the template's own contig. The leaf `.meta.json` holds `args.contig` for the latest ATTEMPTED run (the driver rewrites `args` on every submit before the builder runs), so it can name the contig of a build that failed (an unresolvable `{expr}`, a missing column), and runs without the flag record `null`; `.rfd4proteina.json` does not carry it |
| `--target-segments S` | none | run-level target crop, substituted into the spec wherever the literal `@TARGET_SEGMENTS@` appears (keys and values). `S` is comma-separated contig tokens in the INPUT frame, chain breaks included, e.g. `'B71-183, /0, B207-262'`; `{expr}` islands in it are resolved per row in a child run. Nothing checks that the flag and the token appear together, or that the residues exist in the input |

Fixed by the tool, with the reason: `inference_experiment=quickstart` (composes **no** metrics group, `compile_lengths: null`), `metrics_tags=[]`, `skip_existing=false` (upstream's default `true` silently skips any design whose `*_generated.cif` exists and still reports success — prosapia's `--force`/label rules own the rerun contract), `compress_outputs=false`, `save_chain_of_interest=false`.

**Fan-out shape.** One task = one `rfd4-generate` with its own fresh `out_dir` and an **explicit seed** (`base + task_index`): in a root run one design key and one shard of its replicates, in a child run `--shard-size` keys each with `--num-replicates` replicates. `gen_njobs`/`job_id` are deliberately unused: upstream derives `seed + job_id`, so a fixed seed with `job_id` unset gives every task identical designs; and when `gen_njobs > num_replicates` upstream shards **examples** instead of replicates and every task keeps the full replicate count. Both are silent.

Several keys and replicates share one seed inside a task. They cannot coincide: `generate.py` calls `seed_everything` **once** and the noise then comes from the global `torch.randn` stream (`configs/inference.yaml`: "production draws with plain torch.randn"), and the only re-seeding callback, `RankSeedCallback`, is wired into `train.py` only. Confirm it anyway on the first real run — two replicates of one key in one task must have different sequences.

**Resources.** GPU tool, `-g 1` (the default). Modal default `A100` (40 GB) — upstream documents only ">=40 GB recommended, smallest tested A100-40GB" and no runtime at all; raise it with `--modal-gpu A100-80GB`. Timeout 4 h is a guard, not an estimate; size it with `-T` once a first run is measured. The task log prints wall time and a coarse peak GPU-memory figure (10 s `nvidia-smi` poll, whole device) — read them before sizing a fan-out. `peak gpu: 0 MiB` is also printed when nothing was measured (no `nvidia-smi` on the host), so read 0 as unmeasured. On vib, GPU work goes only to a `_co_pi` partition, written `--partitions <name>:<gpu_count>`.

### Modal: populate the weights Volume once

The image mounts one Volume at `HF_HOME` (`sapia-rfd4proteina-hf`, renamable under `[modal.volumes]` in `prosapia.toml`). The loader fetches only `config.json` + `model.safetensors` (1.74 GB) from `nvidia/RFD4-Proteina` at the revision pinned in upstream's `configs/inference.yaml`; it is public and needs no token. **Many containers racing to populate the same Volume at first use is the failure mode to avoid**, so populate it once from a shell on the image (as `foundry install` is done for rfd3) before the first fan-out:

```
python -c "from huggingface_hub import snapshot_download; snapshot_download('nvidia/RFD4-Proteina', revision='a06e2509c7033b010fc43614e9fd840303588502', allow_patterns=['config.json','model.safetensors'])"
```

### vib: what the activation script must provide

The `rfd4proteina` entry under `[activation]` in `prosapia.toml` must point at a script (written by the user, not by this tool) that provides:

* a **Python 3.12** environment (`requires-python = ">=3.12,<3.13"`) with `rfd4-proteina[all-cuda12]` or `[all-cuda13]` installed — pin the same `0.0.3` the Modal image pins, or record the difference, because the two backends then run different code;
* **`atomworks==3.0.4` exactly.** rfd4-proteina asks only for `>=3.0.4,<4`, but every residue number this tool reports is a `label_seq_id` *because* atomworks parses CIFs with `use_author_fields=False`, and that was verified in 3.0.4 and nowhere else. The Modal image pins it and fails the build if the pin does not take; a vib environment on a different 3.x would make `src_map`, `renumber_offset` and every preserved count quietly suspect, with the two backends disagreeing and nothing saying so;
* `rfd4-generate` on `PATH` (override with `RFD4PROTEINA_BIN`);
* `HF_HOME` pointing at a cache that **already holds** the pinned bundle. Compute nodes commonly have no outbound network; pre-populate it from the login node with the `snapshot_download` call above, or pass a local bundle directory with `--set hf_ckpt_path=/path/to/bundle` (a directory holding `config.json` + `model.safetensors`);
* `build-essential`-equivalent toolchain only if `--compile-model` is used (Inductor compiles at run time);
* optionally `DATA_PATH`, needed only by a caller who sets `hf_ckpt_path=null` to use native `.ckpt` files.

## Traps, each with its signature

| Trap | Signature |
| --- | --- |
| `/0` is the chain break, not `:` or a space | without it, a run with one preserved segment and one designed segment comes back as ONE chain: `n_chains` is 1 and `designed_chain` is NA |
| Comma-separated contig, one string | `contig: [50-120, /0, A17-131]` is a YAML list. The tool no longer checks the type; it reaches upstream as written, and the outcome is in the task `.err` |
| Residue ids are mmCIF `label_seq_id` | no submit-time signal. The designs preserve other residues than you named, or upstream raises in the task `.err` when a span runs outside the chain. PyMOL shows auth unless `set cif_use_auth, off` |
| **A literal `"NA"` in a column is read back as NaN** | the table round-trips through `pd.read_csv` with default `na_values` (`data_manager.py::read_frame_from_tsv`), and `NA`, `None`, `nan`, `null`, `N/A`, `n/a` and `""` are all in that set. No categorical value this tool writes is one of them (the collector asserts it at import). The one residual edge is a sequence that happens to spell one: a 2-residue designed chain of Asn+Ala gives `designed_sequence == "NA"`, which comes back NaN. Read `designed_length` alongside it |
| A range running past the end of a renumbered chain, or a gapped target | `n_preserved_found` is lower than the residues you named, or the task fails in `.err`. Two causes read the same: a crystal input with an unmodelled loop, or a contig written for an ORIGINAL numbering and pointed at an rfd4 output, every chain of which is renumbered from 1. Read `src_map` to see which residues were actually kept |
| **Nothing checks that the preserved residues are the ones you meant** | a wrong-frame contig whose numbers exist in the chain preserves other residues and passes every column. Only invariant 2 catches it: take the first preserved residue of a chain in `_path`, add `renumber_offset`, and check the residue NAME at that `label_seq_id` in the input |
| **`partial_t` is a CORRUPTION LEVEL in (0,1), not Angstroms** | nothing errors; the designs are just not what you meant. Near **1** stays CLOSE to the input, near 0 approaches full generation — the opposite direction and a different unit from `rfdiffusion3 --partial-t` (about 5-15 A), which is the thing you will pattern-match to. Per the 0.0.3 source upstream also treats `partial_trajectory_fraction_steps` vs `partial_t_backbone`/`partial_t_latent`, and both vs `generation=inverse_folding`, as mutually exclusive; this tool does not check it |
| **An expandable length range is re-rolled PER DESIGN** | a contig `"150-350, /0, A17-131"` gives a different binder length for every replicate, and the preserved residues are **not** subtracted from that count (upstream `skills/.../tasks/motif.md`). `rfdiffusion3`'s `--length min-max` draws one length per BATCH, so the mental model does not carry over. Use a degenerate range (`"180-180"`) for a fixed length |
| **A `subset_to_examples` key that matches nothing is SILENT in spec mode** | upstream's own comment in `generate.py` says both datasets raise on it, but `ConditionSpecDataset` filters silently (`datasets.py`) and raises only when the result is empty. In a shard that means the key's designs simply never appear — caught here only by the task's `expected: N / found: M` line and the collector's count lines |
| A second submission into the same leaf | each `sapia run` writes into a fresh `<leaf>/.submissions/<NN>` and the task script clears only its own out dir inside it, so earlier submissions' CIFs and PDBs stay. Collect walks submissions newest first and the first one whose sidecar lists a design answers for it. A create tool does not resubmit a parent that already has an OK child unless `--force`. Row names repeat across submissions, so a re-collect rewrites rows in place (see the stale-columns note under **Columns collected**); put a variant that must not touch earlier rows under a fresh `--table-label` |
| Every output chain is renumbered from 1, **including the target** | the output chain A runs 1-115 whatever the input numbering. `src_map` / `renumber_offset` carry the `SA_SRC` labels (e.g. `A=A17-131`, `A:+16` if they are input numbers; see **Source-label columns**) |
| CIF only | a `.pdb` input is not checked here and reaches upstream, where `condition_spec.py::_validate_structure_file_suffix` rejects PDB outright for a condition spec (PDB does not reliably encode bonds and formal charges). Allowed, derived from atomworks 3.0.4's `CIF_LIKE_EXTENSIONS`: `.cif`, `.bcif`, `.mmjson`, each bare or with `.gz`/`.gzip`/`.zst`. Upstream's own `skills/.../overrides.md` says `inputs=` accepts PDB; that is about the **bare-structure** `inputs=` path and does not hold for a condition spec |
| A condition matching 0 atoms is **not** an error | the run exits 0 with full output and no warning. Only the verbose per-design summary shows it |
| `sel('B/*/N')` parses `N` as a **residue id**, not an atom name | upstream raises on the selection. Atom names need the fourth field: `sel('B/*/*/N')` |
| Fixing a side-chain coordinate also fixes residue **identity** | a sequence-redesign task must condition backbone atoms only (`[N,CA,C,O]`); atom37 reveals the identity |
| Adjacent preserved segments are concatenated as one contiguous chain | upstream issue #65: `"A558, A657, A710, 180-180, /0, B3-7"` raises `[bond_length] … exceed the polymerization limit of 2.0 A … 13.44 A`. Loud, but it means you cannot say "these motif residues, free spacing": put an explicit length range between motif residues (`"120-140, A558, 80-100, A657, …"`) |
| `skip_existing` defaults to **true** upstream | not here (forced `false`), but a hand-run `rfd4-generate` into a used `out_dir` silently skips and reports success |
| A failed CIF write is `logger.warning` only and the process still **exits 0** | neither the exit code nor `Collected N row(s)` is proof. The task log prints `expected: N / found: M`, the collector prints a per-task line and a `TOTAL:` line including zero |
| A fixed seed with no per-task offset duplicates designs | not possible through this tool (it assigns `base + task_index`), but a hand-run `rfd4-generate seed=42` in parallel produces identical designs in every process |
| `--set` values reach the program by word splitting | a value with a space becomes two arguments. Write `[a,b]`, never `[a, b]`. Do not pass `~metrics`: metrics are already off and bash tries to tilde-expand it |
| A digit-only or Hydra-literal key | `[A-Za-z0-9_]+` accepts `123`, `true`, `null`, `1e3` and `inf` (and a sanitised child row name can be digit-only). The task script passes `subset_to_examples=[123]`, which Hydra may parse as an int or bool list while the staged YAML key is a string, so in a shard with other keys that key's designs may never appear, surfacing only as `error: no generated structures`. Whether upstream compares int to str is not decidable from the code here |
| Design keys must match `[A-Za-z0-9_]+` | the builder raises (ROOT). The key is passed as a Hydra override value, comma-joined into `subset_to_examples`, baked into every row name and used in the collector's glob. In a child run row names are sanitised into keys instead, and a collision raises |
| Child run with no `-i` | `KeyError: 'not applicable'` from the builder (the placeholder column is not in the table, so every row is "ready" and the lookup fails), before anything is submitted. By then the driver has already written `input_column: 'not applicable'` into the leaf's `.meta.json` and created an empty `.submissions/<NN>`, so the corrected retry into the same leaf exits with `... was run with --input-column 'not applicable' ... pass --dir-label` and submits nothing (on an existing leaf the same slip stops earlier with the same kind of message, naming the recorded column). **That message names a flag this tool does not have**: `--dir-label` is update-tools-only since the 2026-12-04 pin bump, and the advice is the driver's, written for both actions. The way out for a create tool is a fresh `--table-label`, which puts the retry in a new child table and so a new leaf directory, or deleting that leaf's `.meta.json`, which a worker has no command for: ask for a script |
| A `{expr}` island in a ROOT spec | refused at submit with a ValueError naming the source (`--spec`, `--contig`, `--target-segments`); nothing is submitted |
| An unresolvable `{expr}` in a child template | `resolve_template` raises and the **whole submit** aborts, rather than skipping that row (rfd3 skips; this tool does not, because a silent skip reads as a filter problem) |

### The first-run spec (upstream's own PD-L1 binder example)

Fetch the target once (27 KB), put it next to the spec, and keep the relative path:

```
curl -LO https://raw.githubusercontent.com/RosettaCommons/RFD4-Proteina/main/docs/examples/inputs/5o45_cropped.cif.zst
```

```yaml
pdl1_binder:
  input: 5o45_cropped.cif.zst          # PD-L1, chain A, label_seq_id 17-131
  contig: "50-120, /0, A17-131"        # de-novo binder chain, chain break, whole target
  conditions:
    C_CRDGRP:                          # one rigid group: target backbone internal geometry
      1:
        - select: "sel('A/*/*/[N,CA,C,O]') and not has_nan_coord()"
    C_SEQ:                             # the target's sequence is fully known
      true:
        - select: "sel('A')"
    C_HOT:                             # hotspots are ATOM-level, unlike rfd3's select_hotspots
      true:
        - select: "sel('A/*/56/[CG,OH]')"    # TYR56
        - select: "sel('A/*/115/[CG,SD]')"   # MET115
        - select: "sel('A/*/123/[CD2,OH]')"  # TYR123
```

`C_HOT` is an atom-level boolean annotation selected with the same query syntax — **not** rfd3's residue list. Upstream's training distribution used few hotspots (target atoms within 4.5 A of the binder, a geometric(p=0.2) count capped at 10 % of eligible atoms, and none at all 5 % of the time), so a long hotspot list is out of distribution. One spec file may hold several design keys plus a reserved `global_args` mapping folded into each.

## Columns collected

Prefix `rfd4proteina_`, always — a create tool's leaf is its tool name, so no label ever enters a column name. Every numeric column here is a **count** or an **identifier** — none is a quality score, so none has a "better" direction. Units are residues, chains or atoms. **`_status` first:** filter on `OK` before reading any column. An error row carries every column as `NA` (never 0), except `cif_path` on rows whose file exists.

| Column | Meaning | Sign / direction | How to read it |
| --- | --- | --- | --- |
| `_status` | `OK`, or `error: …` | — | **`OK` is the only proof of success.** Error statuses: no generated structures (the task produced nothing; the reason is in its `.err`), unreadable CIF, conversion failed, empty PDB after conversion |
| `_path` | the generated design as **PDB**, written next to its CIF in the task dir and rewritten on every collect (NOT `ensure_pdb`, whose path-keyed cache would hand back the previous design's PDB after a `--force` rerun). Chain ids, residue names and counts preserved | — | what downstream tools consume |
| `cif_path` | the original generated CIF | — | the file a child run takes as `-i`; keeps the annotation columns `_path` loses; the exact path to the raw files |
| `n_preserved_found` | preserved source labels in the output | count, residues | see **Source-label columns** |
| `src_map` | `A=A17-131`, `;`-joined per source chain, `,`-joined per output chain | — | the `SA_SRC` labels per output chain |
| `renumber_offset` | `A:+16`, `,`-joined; or `A:nonlinear` | signed offset, residues | `label - output residue number` |
| `designed_chain` | chain id(s) holding **at least one generated residue**, comma-joined | — | the binder's letter, **derived from the structure**, never assumed. Feed it to `chainsel`/`seqjoin`. A motif-scaffold chain counts here even though it also carries the motif |
| `n_designed_chains` | how many | count, chains | 1 for a single binder or a single scaffold |
| `designed_length` | residues in that chain, **whole chain including any motif** | count, residues; `NA` unless exactly one designed chain | what a predictor folds, and the band a binder-length filter means |
| `designed_generated` | of those, the ones the model invented | count, residues; `NA` unless exactly one designed chain | **equal to `designed_length` for a de-novo binder**; smaller for a motif scaffold, by the motif length |
| `designed_sequence` | that chain's one-letter sequence (`X` for an unknown residue) | — | `NA` unless exactly one designed chain. The hand-off to `seqjoin`/boltz |
| `n_generated` | generated residues in the whole structure | count, residues | a de-novo binder against a fixed target: equals `designed_length` |
| `n_generated_segments` | runs of consecutive generated residues in the designed chain | count; `NA` unless exactly one designed chain | for a contig such as `A1-50, 4, A..., 4, A..., 4, A...` it is 3 |
| `seg<k>_start`, `seg<k>_end` | the k-th run as inclusive 1-based positions along the designed chain, **file order, not residue numbers** | integers, **only for k = 1..`n_generated_segments`**: no padding and no cap, so a design with 3 runs has no `seg4_*` cell (blank in the table) and an error row has none | integers, so a downstream `{expr}` can use them, e.g. ProteinMPNN `--fixed-positions '1:{seg1_start-4},{seg1_end+6}:{seg2_start-4},...'`. Read from the same `SA_SRC` labels as `n_generated` (any residue whose label is not of the preserved `<chain><n>` form); that those labels mark invented residues was read from the upstream code, and the numbering question under **Source-label columns** does not touch it, but check `seg*` against one real CIF before relying on it. They carry the bare `rfd4proteina_` prefix like the others. Positions are in the designed chain's own numbering, which is the frame of a ring chain only when that chain is built into the ring unchanged (ringbuild keeps chain A's first residues as the design's own). A `{expr}` that names a `seg<k>` a design lacks fails for that design |
| `chains` | chain ids in file order, **`;`-joined** | — | not `/`-joined: chains lettered N then A would spell `N/A`, a pandas NA string, and come back as NaN |
| `n_chains` | how many | count, chains | |
| `length` | per-chain residue counts in file order, **`;`-joined** | counts, residues | same idea as `rfdiffusion3_length`, but `;` not `/` (see `chains`) |
| `sequence` | per-chain one-letter sequences, **`;`-joined**, file order | — | read from the **CIF**, not the PDB. `;` because two 1-residue chains Asn and Ala would otherwise spell `N/A` |
| `chain_types` | `protein`/`dna`/`rna`/`other` per chain, **`;`-joined** | — | classified from residue names; **unverified on real non-protein output** |
| `n_atoms` | atoms in the generated CIF | count, atoms | |

The run settings (design key, seed, task, input path, contig) are not columns. The row name is `<prefix><design_key>_t<task>_<replicate>` (root) or `<parent_row>_<replicate>` (child); `cif_path` names the raw file. A table row cannot say which contig produced it: read the staged `<leaf>/.submissions/<NN>/spec/spec.yaml`. The staged spec, the sidecar and the task directories are under `<leaf>/.submissions/<NN>/`, and the per-task logs are in `<leaf>/rfd4proteina_logs`.

**Re-collecting into a table that already holds this leaf's older columns leaves them in place.** The driver writes only the columns a collect emits (`DataManager.apply_updates`): this collector rewrites the columns above (and one `seg<k>_start` / `seg<k>_end` pair per generated run) plus `_status` and `_path` for the rows it emits and leaves every other column of those rows as it was, and it never deletes a row. A leaf collected before the columns were trimmed carries 55 more (`preserved_ok`, `fixed<k>_idx1`, `binder_*` and the rest); after a `--force` rerun with different designs they describe the OLD design beside the new `designed_sequence`. Rows the new collect does not emit also stay: a rerun with fewer replicates leaves `<row>_3` as an old OK row (its `_path` points into the earlier submission's directory, which still exists), and a `<parent>_failed` row stays after a later success. The safe practice is new work under a fresh `--table-label <x>`: the child lands in a new table (`table<gen>_<x>`) with none of the old columns or rows. Since the 2026-12-04 pin bump it is also the ONLY way — `-l` used to give a create run its own leaf directory and column prefix on the same child table, and that no longer exists, so two runs from one parent table without distinct `--table-label`s overwrite each other's columns on the same rows.

### Multi-value columns: which separator, and why

Two separators, never interchangeable. Neither occurs inside any pandas NA token, which is what makes a joined value safe by construction (`/` is not: `N/A`, `n/a`, `#N/A`).

| Separator | Columns | Why that one |
| --- | --- | --- |
| **`;`** | `chains`, `length`, `sequence`, `chain_types` | one entry per chain, in file order, so the four line up positionally and are read together. `;` rather than the `/` `rfdiffusion3_length` uses, because chains lettered N then A would spell `N/A` |
| **`,`** | `designed_chain`, `src_map`, `renumber_offset` | a SET, not a per-chain vector: only the chains that qualify appear, so there is nothing to line up. Splitting one of these on `;` (or a `;`-joined column on `,`) yields one element and looks like it worked |

Inside `src_map` a second level uses `;` (`A=A17-131;B2-9`) — per source chain within one output chain. The remaining NA edge is a single-element value that spells a token by itself (`designed_sequence == "NA"` for a 2-residue Asn-Ala chain); no separator can fix that, so read `designed_length` beside it.

**On-disk layout**, if you open raw output: `<leaf>/.submissions/<NN>/tasks/<group>/out/inference_samples/<example_id>/<example_id>_generated.cif`, plus `<leaf>/.submissions/<NN>/tasks/<group>/gpu_mem.txt`, `<leaf>/.submissions/<NN>/.rfd4proteina.json` (the collector's bookkeeping), and the staged `<leaf>/.submissions/<NN>/spec/spec.yaml` (root: `original.<ext>` and the copied structures beside it; child: `template.<ext>`, no copies). In a child run `<group>` is `shard<N>` and holds several rows' designs; `<example_id>` is `<design_key>_<i>`, so one row's designs are the `<design_key>_<digits>` directories — matched with the numeric suffix and then re-checked by splitting the id, because a plain `<key>_*` would make `d_0` collect `d_0_1`'s designs, and row names like those are exactly what this tool and rfd3 mint. The PDB at `_path` sits beside each CIF as `<example_id>_generated.pdb`.

**Collect iterates more rows than the run submitted.** For a create tool `CollectCtx.ready` is every parent row with a present input column (`base_collect.py`), not the rows this submission sent — so rows dropped by `-f`/`-w`, or belonging to an earlier submission, are in it. Those are skipped and reported on one `SKIPPED:` line; they mint no rows (the convention bundled `rfdiffusion3` follows) and are excluded from the expected-vs-found counts. A `SKIPPED:` count you did not expect means your `-f`/`-w` did something other than you thought. There is **no per-design score JSON** (upstream removed it) and **no `*_input.cif`** (documented but not written by `rfd4-generate`); nothing here depends on either. The designed/preserved split is read from the CIF's extra `_atom_site` columns, chiefly `annotation_src-component_1_atom` (`SA_SRC`). If you read those with **atomworks**, `import rfproteina.conditions` **before** `atomworks.io.parse` or every annotation column is silently dropped; plain gemmi/biotite has no such ordering problem.

## A filter a caller would write

```python
def apply_filter(df):
    return df[
        (df["rfd4proteina_status"] == "OK")
        & (df["rfd4proteina_designed_length"].astype(float).between(60, 110))
    ]
```

For a **motif scaffold**, band `designed_generated` instead of `designed_length` if you mean "how much was invented"; `designed_length` is the whole chain, motif included.

One design per task as a cheap probe: root, `--num-replicates <ntasks> --num-jobs <ntasks>`; child, `--num-replicates 1 --shard-size 1`.

After a child run, keep only the designs whose parent row you still believe in by filtering on `parent_name`.

## Invariants a worker can check on a first leaf

Real checks:

1. `n_preserved_found` reproduced by hand: `grep` the preserved-form labels in `annotation_src-component_1_atom` of one `*_generated.cif`, count distinct residues, compare with the column.
2. `renumber_offset` against the structure: take the first preserved residue of chain A in the PDB at `_path`, add the offset, and confirm the residue name matches that residue in the **input** CIF at that `label_seq_id`.
3. Row count against raw files: `find <leaf>/.submissions/*/tasks/*/out/inference_samples -name '*_generated.cif' | wc -l` (one submission's directory if the leaf has several) equals the number of non-`error` rows plus any mismatch rows.
4. Break it: run a spec whose `contig` names a residue range the input does not have, or point `input` (root) / `-i` (child) at a `.pdb`. Nothing is refused at submit; each must come back as an error row (no generated structures) with upstream's message in the task `.err`, or, if upstream accepts it, as a design against other residues than you named.
5. Child run only — the design went against the row you think: open the `-i` column of the `parent_name` row and confirm its preserved residues match `src_map` for that row's designs (the instantiated inputs are also in `<leaf>/.submissions/<NN>/spec/spec.yaml`).
6. Child run only — two replicates of ONE key inside ONE task differ: compare `rfd4proteina_designed_sequence` for `<row>_0` and `<row>_1`. Identical sequences would mean the per-example noise is re-seeded, which the source says it is not.
7. Child run only — the `{expr}` resolved per row and not run-wide: in `<leaf>/.submissions/<NN>/spec/spec.yaml` the `contig` must differ between rows whose template columns differ.
8. **Mandatory, rerun safety.** Re-run the same parents under a fresh `--table-label` and collect into the new table (a `--force` collect into the old table keeps that table's older columns; see the note under **Columns collected**). For one row, the residues in the PDB at `_path` must match `sequence`.
9. Motif scaffold, if the campaign uses one: `designed_generated < designed_length` and `n_designed_chains == 1`, rather than the 0-designed-chains-with-status-OK that a "chain with no preserved residue" rule gives.
10. **`designed_chain` against upstream's own answer.** Re-run one task with `--set save_chain_of_interest=true`; upstream then writes a per-design `<id>_chain.cif` holding its "chain of interest". Compare its chain id and residue count with `designed_chain` / `designed_length`. **It is a cross-check, not a definition match**: upstream's `get_chain_of_interest` (`rfproteina/utils/chain.py`) is a heuristic over the INPUT conditioning — one chain -> that chain; else the one protein chain; else least sequence conditioning per residue, tie-broken by least coordinate conditioning, else the first in sorted order **with a warning** — while `designed_chain` reads generated residues out of the OUTPUT's `SA_SRC`. They agree for a binder against a fixed target and for a single-chain motif scaffold; where several chains carry generated residues, ours lists them all and upstream must still pick one. A disagreement on a binder run is a real finding; a disagreement on a two-designed-chain run is not.
11. A key that matches nothing: `subset_to_examples` is a fixed argument of the task script, so it cannot be forced through `--set`. If a task log shows `expected: N / found: M` with M < N, confirm the missing designs surface as an `error: no generated structures` row, not as a quiet success.
12. **Before copying the child template**, on the parent generation: confirm `rfd4proteina_designed_chain` is NOT `A` and that `rfd4proteina_src_map` names exactly one output chain. The template's `A1-{rfd4proteina_n_preserved_found}` assumes the preserved chain is lettered A (unverified against upstream) and that it is the only preserved chain (`n_preserved_found` is the total over all of them).
13. `--contig`, ROOT run with two keys (one with its own `contig`, the spec also with a `global_args.contig`) and `--designs` selecting one: the spec file's checksum is unchanged; in `<leaf>/.submissions/<NN>/spec/spec.yaml` exactly the selected key carries the flag string byte for byte and the unselected key is absent. CHILD run: the staged `spec.yaml` contig differs between rows whose `{expr}` columns differ. Either mode: `rfd4proteina_n_preserved_found` of a collected row equals the sum of the preserved tokens in the flag string (`A17-131` gives 115), counted by hand from the labels in the CIF's `annotation_src-component_1_atom` (the column is the collector's own count, so the hand count is the independent part).

**Optional GPU-free pre-flight, for anyone with a clone** (the pinned wheel ships no `scripts/`, and this tool never runs them): `scripts/write_condition_spec_cifs.py spec.yaml --out-dir ./cifs` materialises the annotated CIFs a spec would build, and the upstream `rfd4-proteina-annotated-cif` skill ships `scripts/check_annotated_cif.py`. Both are the cheapest way to catch a spec mistake before a GPU task; neither is part of this tool's contract.

Tautologies (do **not** count them as verification): `n_chains` equal to the number of entries in `chains`; `designed_length` equal to the designed chain's entry in `length` (both come from the same list in the collector); a row name equal to what the builder wrote into it.

## Blind to

Nothing collected here says a design is good, designable, foldable or on-target. **The co-designed sequence is not independent validation of its own backbone** (same logic as `laproteina` and `bindcraft2`). The tool no longer checks numbering, preserved residues, fixed residues, target crops or partial-diffusion settings, and no column says whether any of them was right.

| Question it cannot answer | Tool that can |
| --- | --- |
| does the binder fold, and is the interface real? | `boltz` / `alphafold3`, then `boltzconf` / `af3conf` |
| did it use the hotspots; where on the target did it land; does it clash? | `epitope`, `ringfit` |
| is the pose the one we wanted? | `dockq`, `usalign` |
| is the interface physically good (packing, energy)? | `cms`, `pyrosetta` |
| is the sequence any good independently of this model? | `proteinmpnn`, `atomium`, then refold |

Per column: `designed_sequence` is blind to expressibility and aggregation. `chain_types` is blind to ligands and modified residues beyond a residue-name lookup. `src_map`/`renumber_offset` are blind to insertion codes and follow whichever numbering `SA_SRC` carries. `n_preserved_found` is blind to whether the preserved residues are the right ones or in the right **place** (it counts, it does not superpose — `usalign`/`dockq` do that).

**Child mode has two blind spots of its own, and neither produces an error.**

* **A wrong `-i` gives a plausible design against the wrong structure.** Nothing in the table records the `-i` column or the input path; the leaf's `.meta.json` records the input column and `<leaf>/.submissions/<NN>/spec/spec.yaml` the instantiated inputs. Check them, and check that `parent_name` is the lineage you meant.
* **Nothing in the table says the template *suited* the row.** `{expr}` resolving proves the template produced a legal spec for that row, not a sensible one: a contig written for a 115-residue target applied to a 60-residue row still runs. The per-row condition summary in the task log (`verbose=true`) is the only place a condition that matched the wrong thing shows, and `epitope` / `usalign` against the parent are what actually answer it.
