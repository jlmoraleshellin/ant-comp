---
name: mutate
description: >-
  How do I replace a contiguous region of one or more chains of a complex sequence with a given segment, such as cutting residues 49-95 of every chain of a homo-oligomer and writing GGSGG there? An update tool: takes a `/`-separated complex sequence column (`-t` and `-i` are mandatory) and writes `mutate_sequence` into the SAME row, plus the cut segment `mutate_removed`, per-chain lengths and the signed length change; no child table. It REPLACES a region and changes the length; it is not a point-mutation tool. Load before composing a mutate run and before using any column of an edited row. Traps: positions are 1-based indices along each chain's own string, not file residue numbers, so read `mutate_removed` first; every other column of the row (structure, position columns, scores, predictor outputs) stays and describes the OLD sequence and numbering, and `-f`, `-w` and `{expr}` see them.
---

# mutate

**Custom tool** (`tools/mutate/`, not bundled with prosapia). **`action: update`**: it adds `mutate_*` columns to the rows it read, in the same table; `-t` is required (the CLI enforces it for an update tool). Pure string work: no structure is read, no GPU (the builder sets `gpus_per_task = 0`). Runs on **Modal** (`modal_image.py`: bare slim Debian, 1 CPU, 1 GB) and on **vib** (1 CPU, 1 GB, 10 min), the vib executor being unconfirmed (see Invocation). The per-design step is `tools/mutate/mutate_worker.py`, standard-library Python only.

**Verification status: not run on real data.** The user declined real-data verification for this tool on 2026-11-04. It was written from the prosapia source and tested only on synthetic strings and frames (the driver's own `by_design`, `_finalize_update` and `apply_updates`), never on a leaf. Do not read this skill as "verified": the first real use is an unverified run, and `verifying-a-tool` has not been applied.

## What `update` means here, and what it costs

Each selected row gets `mutate_sequence` and the other `mutate_*` columns in the SAME row, beside the original sequence column (which is never modified). That is the user's choice, and the cost is plain:

- **Every other column of the row stays and describes the OLD sequence and numbering**: structure columns (`*_path`), position columns (`fixed_positions`, hisbond `centre<k>_idx1`, hbcheck networks, epitope residue lists), scores, predictor outputs. Nothing marks them as stale. Residues after the region shifted by `len(region) - len(replacement)` (here 42 positions earlier).
- **`-f`, `-w` and `{expr}` see those columns as if they described `mutate_sequence`.** A filter on `boltz_iptm` selects on the old complex's score; `--centers '{hisbond_centre1_idx1}'` on a downstream run reads the old numbering from the row's own cell, with no error and no lineage involved.
- **Safe practice:** rebuild every position column and structure against `mutate_sequence` before using it (predict `mutate_sequence`, then re-derive centres, networks and hotspots from that structure), and run a downstream predictor **under its own `-l`** (for example `-l edited`, columns `boltz_edited_*`). Its output lands in the same row as the original predictor's; under the same leaf the rows already `OK` are skipped, so the old prediction would stay and the new one never run.
- **Variants of the edit use `-l`**: one label per parameter set (`-l loopcut`, columns `mutate_loopcut_*`), `-l` repeated on collect. Two parameter sets under one leaf overwrite each other's rows, or are skipped as already `OK`.
- **A same-label rerun after an OK run skips the OK rows** (`<leaf>_status == "OK"` in the table); `--force` redoes them, and a `--force` run must be followed, once its array has finished, by `sapia collect ... --force` because the pre-collect never forces (see Invocation and Traps).

## Premise, and when the numbers are meaningless

The input column holds the complex as ONE `/`-separated string, where segment *i* is chain letter `A + i` (the form the predictors parse; `select_chains` in `prosapia.utils.chains` zips onto `string.ascii_uppercase`). The tool cuts `--region` out of every chain in `--chains` and writes `--replacement` there. **Positions are 1-based INDICES along each chain's own string, never residue numbers of any structure file.** rfd3 and rfd4proteina renumber every output chain from 1, a PDB keeps auth numbering, an mmCIF `label_seq_id` is a third frame: a region written in the wrong frame lands on the wrong residues, the length arithmetic still works, and the output is a plausible string. Nothing in the tool can tell a wrong frame from a right one except `--expect-removed`.

**What it does when the premise fails:** it errors, as `mutate_status = error: ...` with the edit columns NA, never a clipped or partial edit and never a plausible sequence. A region past the end of any selected chain, a chain letter beyond the input's chain count, a lowercase or non-standard residue anywhere in the input or the replacement, an `--expect-removed` mismatch: each is an error row. (A non-contiguous LITERAL region is refused at submit; one that comes out of `{expr}` islands on a row is an error row for that row.)

## Trust columns, read before the science

1. **`mutate_removed`**: the segment cut from each edited chain, `/`-joined in the order of `--chains`. **Read it first, on the first row, against the residues you meant to cut.** For `--region 49:95 --chains A:F` on a homo-oligomer it must be six identical 47-mers, `/`-joined. Six different strings on a homo-oligomer, or a cut that is not the loop you meant, is a wrong numbering frame.
2. **`mutate_status`**: `OK` is the only proof of success. An error status carries the reason, and for a `--expect-removed` mismatch it names the chain and shows what was found. **`missing` is not a failure**: it marks a ready row that no submission lists (left out of the run by `-f`/`-w` with no earlier submission, or left by an earlier refused run); `NA` means the row was never collected (a blank input cell stays `NA`, except after a refused first run that forgot `-i`, which makes the next pre-collect stamp every non-OK row `missing`, blank ones included: see Invocation).
3. **The row count**: rows submitted must equal rows that carry a `mutate_status` from this run (see Invariants). A row whose task left no usable result is still stamped, with an `error: ...` status.
4. **`mutate_len_delta`**: with ONE region group it equals `n_edited * (len(replacement) - region width)`; for six chains, region 49:95 (47 residues) and `GGSGG` (5): `6 * (5 - 47) = -252`, each chain loses 42. With index-parallel groups of different widths it is the SUM over chains of `len(replacement) - width_i`. The worker computes it from the same lengths, so it checks the arithmetic, not the frame, and it is not an independent check. Only `mutate_removed` and `--expect-removed` test the frame.
5. **`mutate_region`, `mutate_chains`, `mutate_replacement`, `mutate_expect_removed`**: echoes of what was asked, per row, present on every row the worker wrote in full. `mutate_region` is the resolved span after `{expr}` islands, the audit trail for a per-row region. `mutate_expect_removed` is empty (NA) when the check was **not** made, **on OK rows only**: the rows listed under Columns collected as carrying NA everywhere (no result file, unreadable file, malformed task line, worker crash, ...) are NA here too, so a filter on `mutate_expect_removed.isna()` as "check not made" also catches them. Filter on `mutate_status == "OK"` first.

## The question and its filter

The question is "give me the same complex with this region swapped for that segment". `-f` takes a **path to a Python module** defining `apply_filter(df)`, not an expression string; the frame it receives holds the row's own columns (the OLD structure, scores and positions included) joined with the ancestors' (a colliding name appears as `<table>.<col>`, ancestor `*_status` columns are dropped). `-w COL=VALUE` goes through the same frame. A `-f` module is imported and run in the DRIVER process (`_get_filter_fn_from_module` in `run_from_args`), at submit time on the machine running `sapia run`, not by the tasks; keeping modules in a `filters/` subdir of the run_dir is a workspace convention from the `prosapia` skill, not a requirement.

```python
def apply_filter(df):
    return df[(df["mutate_status"] == "OK") & (df["mutate_len_after"] < df["mutate_len_before"])]
```

**On a partly run table.** The update driver stamps `mutate_status = missing` on every ready row (a present input cell, not already `OK`) that NO submission lists (`by_design`, update branch in `prosapia/core/base_collect.py`); a row that an older submission lists, for example one carrying an `error:` row, is answered by that older submission instead. So a row left out of a run by `-f`/`-w` that no earlier run listed reads `missing` after the next collect, and a `missing` stamp writes NaN into the row's other `mutate_*` columns (harmless for a non-`OK` row). A row with a blank input cell is normally never in the ready set and stays `NA`; the exception is a sidecar whose recorded input column is not a column of the table (a first run that forgot `-i` records `not applicable`, or a wrong name): then `clean_ready` returns the whole frame and the pre-collect stamps `missing` on EVERY non-`OK` row, blank-input rows included. That is harmless for resubmission (`missing` is not `OK`, so the row is submitted again). Rows already `OK` are left alone. So `mutate_status == "OK"` is the only filter that selects edited rows; `missing` rows are not failures; do not count `missing` or `NA` as errors. Integer columns without blanks keep their integer form through a collect (checked on a synthetic table); `mutate_len_*`, `mutate_n_chains` and `mutate_n_edited` carry blanks on unselected rows, so another leaf's read-and-write cycle can write them as `1550.0`, and any collect whose updates include an error row OR a `missing` stamp writes them as `1550.0` (pandas builds the update frame with `float64` where a `None` or a missing cell sits among ints; the `missing` case is the common one on a partly run table; not a wrong value; unobserved in a real table).

## Invocation and flags

```bash
sapia run mutate <run_dir> -t table1 -i <complex sequence column> -l <label> \
    --region 49:95 --chains A:F --replacement GGSGG [--expect-removed <the 47 residues>]
#   mutate: expect-removed check: ON (<first 60 aa>, 47 aa)      <- or OFF
#   mutate: N row(s) submitted, each will carry a mutate_status (K selected row(s) already OK in this leaf and skipped); M already refused at submit
#   Submitting N designs
#   Output:  <run_dir>/table1/mutate_<label>/.submissions/<NN>
sapia collect mutate <run_dir> -t table1 -l <label>

# redoing rows already OK (new region, same label) is TWO steps, in this order:
sapia run mutate <run_dir> -t table1 -i <column> -l <label> --force --region ... --chains ... --replacement ...
#   ... wait until the whole array has finished ...
sapia collect mutate <run_dir> -t table1 -l <label> --force
```

**Why two steps, and the post-check.** After `sapia run --force` a plain `sapia collect` ignores every row that was already `OK` (`CollectCtx.ready` drops them; the pre-collect inside `run_tool` never forces), so if only some old `OK` rows were rerun, or only some tasks of the new array finished, the table holds rows from two parameter sets that all read `mutate_status == OK` and differ only in `mutate_region` and `mutate_removed`. A forced collect taken BEFORE the newer array has finished overwrites a valid `OK` row with `error: no result tsv ...` and NA data. After the forced collect check that `mutate_region` has ONE distinct value per label and that the count of `mutate_status == OK` equals the N of the newest submit line.

`-t` is the table you read AND write; collect takes the same `-t`, and `-l` must match the run's. Read the `expect-removed check:` line: `OFF` when you meant to check is the failure this line exists to show.

| Flag | Default | Notes |
| --- | --- | --- |
| `-t/--table` | **none; required** | The table holding the complex column; the `mutate_*` columns are written into it |
| `-i/--input-column` | **none (sentinel `not applicable`); mandatory** | The column holding the `/` complex, e.g. `mkcomplex_sequence`. No other tool's column name is assumed. The builder raises without it, listing the table's `*_sequence` columns, and raises if the column is not in this table (the lineage is never walked for the sequence) |
| `-l/--dir-label` | `""` | Names this parameter set: columns `mutate_<label>_*`, leaf dir `mutate_<label>`. **One label per parameter set**; repeat it on collect. A leaf takes one input column |
| `--region` | **none; required** | Positions mini-language, 1-based inclusive `start:end`. Must be ONE contiguous ascending span (see below). `{expr}` islands allowed. Open-ended ranges (`49:`) are refused |
| `--chains` | **none; required** | Chain mini-language: `A:F`, `A,B,C`, `A:C,E`. **There is no "all chains" form** (an empty spec expands to nothing and is refused), so name every chain of the oligomer. Letters map positionally onto the `/` segments (A = first). A chain named twice is refused |
| `--replacement` | **none; required** | Literal segment written in place: non-empty, uppercase, `ACDEFGHIKLMNPQRSTVWY`; a trailing newline or space is refused |
| `--expect-removed` | **omitted = check OFF** | Literal sequence the cut must equal on EVERY edited chain. **An explicit empty string is refused at parse** (so `--expect-removed "$LOOP"` with `LOOP` unset fails instead of turning the check off). The task line carries `-` for off |
| `--force` | off | Resubmit rows already `OK` in this leaf; collect them with `sapia collect ... --force` |

`--chains`, `--replacement`, `--expect-removed` and a literal `--region` are validated by the argument parser, so a typo fails with a usage error before anything is written. **Only those fail first.** Everything the builder refuses (the input column, blank cells, the `--region` groups versus `--chains` count, an `{expr}` island) comes after the driver has made the leaf dir, run `check_input_column`, written `.meta.json` (recording this run's `input_column`) and made an empty `.submissions/<NN>`. For an update tool no registry row is written (`resolve_output_table` just returns the table).

**A builder refusal leaves state, and one case is harmful.** It leaves a `.meta.json` and an empty `.submissions/<NN>`, and the NEXT `sapia run` on that leaf pre-collects that empty submission, which stamps `mutate_status = missing` on every ready row that no submission lists, and NaN in its other `mutate_*` columns (harmless: `missing` is not `OK`, so they are submitted again). When the sidecar's input column is not a column of the table (a first run that forgot `-i` records `not applicable`, or a wrong name), `clean_ready` returns the whole frame, so that pre-collect stamps `missing` on EVERY non-`OK` row, blank-input rows included. A failing `-f` module, or one with no `apply_filter`, is refused the same way, minus the empty submission dir (`new_submission_dir` runs after the filter). With the SAME `-i` on the retry that is harmless. With a different one it is not: a first run that forgot `-i` records `'not applicable'` (a wrong `-i` records the wrong name), and the corrected rerun exits `SystemExit ... was run with --input-column 'not applicable' ... pass --dir-label` (`check_input_column`). **For an update tool that advice is legitimate** (`-l` is the variant mechanism), but the columns become `mutate_<label>_*`, so every filter written for `mutate_*` selects nothing until it is rewritten with the label, and `-l` must be repeated on collect. The other way out is to delete that leaf's `.meta.json`, which a worker cannot do: ask the user for a script. `write_run_meta` runs before the builder and overwrites `args` and `timestamp` even on a `No designs to submit.` run, so the sidecar's `args` describes the LAST attempt, not the rows in the table: the `mutate_region` and `mutate_expect_removed` echo columns are the real record.

**Multi-chain semantics of `--region`.** One group applies to every chain of `--chains`; as many `/`-separated groups as chains pair index-parallel (`--chains A,B --region '49:95/50:96'`); any other count is refused at submit (by the builder). `10:12,20:30` is refused (two fragments are never joined). `10:12,13:20` is accepted because it is exactly the one span `10:20`.

**`{expr}` islands.** `--region '{loop_start}:{loop_end}'` resolves one integer per island per row. When this table HAS the column, the row's own cell is the answer and a blank cell is an error row, never an ancestor's value. **That guard covers only the row's own table**: for a column absent from this table but held at two ancestor levels, `DataManager.lookup` returns the first non-null value, so a design whose nearest-ancestor cell is blank silently takes a grand-ancestor's number and the edit lands `OK`. *Signature:* none in the status; `mutate_region` is the only record. **Safe practice:** read `mutate_region` per row (and `mutate_removed` against it), or keep the region columns in this table itself. A literal `--region` has no such risk. A row whose island does not resolve becomes `error: region: ...`. Islands hold integers only.

**Refused at submit, nothing queued: any selected row with a blank input cell.** The update-collect only iterates rows with a present input cell (`CollectCtx.ready` uses `clean_ready(df, input_column)`), so such a row could never be handed to the collector and would keep an EMPTY `mutate_status` whatever the task wrote. The run is refused with the count and the first names instead. Exclude them with `-f` (a module keeping `df[<column>].notna()` rows). The propka builder's comments warn of the same driver behaviour.

The submit line `mutate: N row(s) submitted, each will carry a mutate_status (K selected row(s) already OK in this leaf and skipped); M already refused at submit` gives the expected count: **N**. M counts rows refused before any task ran (unresolved island, whitespace inside the sequence); they still get an error status.

**`--expect-removed` is meaningful for homo-oligomers, where every chain carries the same residues at the region, and errors on heteromers by construction** (the chains differ, so no single literal matches them all). On a heteromer leave it off and read `mutate_removed` by eye, or run one `mutate` per distinct chain.

**Interpreter, and vib.** `mutate.sh` runs `${PIPELINE_PYTHON:-python3}`; the house default in the other tools is `PIPELINE_PYTHON` falling back to `python`, so this tool differs. The worker uses `from __future__ import annotations`, so `python3` must be at least 3.7: on an older one every task dies at import and collects as `error: worker crashed` with a non-zero `.exit`. On vib the task script calls `sapia_activate_workspace`, which puts the submitting venv's `bin` first on `PATH`, so `python3` is that venv's — no `.env` wiring, and it needs no `[activation]` entry in `prosapia.toml` and no activation script. This has not been checked on the cluster. **Modal** needs nothing. Resources are the `#SBATCH` lines, overridable with `-c/-T/--mem`; raise `-C` to the row count, since one task is milliseconds of string work.

## Traps

- **Wrong numbering frame, plausible output.** *Signature:* `mutate_status` is `OK`, the length change is what you expected, and `mutate_removed` is not the loop you meant to cut (or differs between chains of a homo-oligomer). The cure is `--expect-removed` with the literal 47-mer, which turns it into `error: chain A residues 49:95 are '...', not the expected '...': wrong numbering convention or wrong chain`.
- **The old columns of the row are stale.** Structure, positions, scores and predictor outputs beside `mutate_sequence` describe the old chains; see "What `update` means here". *Signature:* a downstream tool reads a position that is a different residue now, or a score looks fine for a sequence that was never predicted.
- **A downstream predictor under the same leaf skips the edited rows.** Boltz or AF3 run on `-i mutate_sequence` without a new `-l` finds `boltz_status == OK` from the original prediction and submits nothing (`No designs to submit.`). Give it its own `-l`.
- **After an OK run with a wrong region, rerunning with the right region and the SAME label does nothing.** It prints `No designs to submit.` and keeps the wrong rows, because the already-OK skip is real: `ManifestCtx.ready` (`prosapia/core/base_run.py`) drops rows whose `<leaf>_status` is `OK`, unless `--force`. The fix is `--force` plus `sapia collect ... --force`, or a new `-l` (a new leaf and new columns, keeping both).
- **`--force` needs `sapia collect --force`.** The collect that `run_tool` runs before a resubmit never forces, and the update-collect skips rows already `OK` (`drop_collected`), so the new results of a `--force` run are not written until, once the array has finished, you run `sapia collect mutate <run_dir> -t <table> [-l <label>] --force` (taken earlier it overwrites valid `OK` rows with `error: no result tsv`; see Invocation). **Never `collect --force` after the leaf dir `<run_dir>/<table>/<leaf>` was deleted** (the rerun-and-delete rule in `running-a-step` deletes it, which removes `.submissions` while the table cells stay): a forced collect puts every non-blank row in the ready set, an `OK` row that no submission lists gets the `missing` stamp, and `apply_updates` overwrites its `mutate_*` cells with NaN, destroying a valid edit.
- **`sapia run` on an existing leaf collects first.** `run_tool` runs this collector on the leaf's earlier submissions before it submits, and a collect failure aborts the submit. A row whose task is still running, was killed or never launched collects as `error: no result tsv ...`, so the run resubmits it; wait for an earlier array to finish before running again. **With `--force`, a NEWER submission that has not produced its files overwrites an older submission's valid `OK` row with an error row on the next forced collect**: because it is still running, was killed, or never launched at all (an sbatch or Modal failure after the builder wrote `mutate_tasks/task_0.tsv`, which leaves a submission listing rows with no TSVs). The collect scans newest first and the first submission that lists a row answers for it. Loud and recoverable: rerun the task.
- **Identical edited chains still collapse into one predictor entity.** Six edited identical chains are six identical strings, so Boltz and AF3 read one entity with six chain ids, as before the edit. *Signature:* `mutate_n_chains` 6 but fewer entities in the predictor's input spec or confidence JSON.
- **Edited and unedited chains are not told apart downstream.** Chains outside `--chains` pass through unchanged; only `mutate_chain_lens_after` against `mutate_chain_lens_before` shows which changed.
- **`NA` and `N/A` cells read back as missing, and are then lost.** `NA` (Asn-Ala) is a valid peptide, and `N/A` is a legitimate `/`-joined value: `mutate_removed` for `--region 5:5 --chains A,B` with an N on chain A and an A on chain B is exactly `N/A`, an `OK` row; a complex of one residue per chain would give the same in `mutate_sequence`. The collector keeps them (it reads cells with pandas' default NA tokens off), but prosapia's own table reader does not: pandas' defaults include `NA` and `N/A`, so the next read of the table sees NaN. mutate's OWN re-collect rewrites the cell with the value again (`apply_updates` overwrites existing cells, disk wins), so the loss happens on the first write by ANOTHER leaf into the table (or any write of a row mutate does not re-emit): that write saves the cell EMPTY on disk, permanently. Exact `NA` cells behave the same: a 2-residue cut or `--replacement NA`, a 2-residue `mutate_sequence`, `mutate_expect_removed`. *Signature:* an `OK` row with a missing `mutate_removed`, `mutate_replacement` or `mutate_expect_removed` that was not missing at collect time.
- **A huge literal `--region` can hang the submit.** The span is expanded into a Python list at parse time (`parse_chain_positions`), so a typo such as `49:950000000` can hang or exhaust memory. A typo hazard, not a wrong number; there is no bound.
- **More than 26 chains is refused**, even when the edited chains are among the first 26 (chains map onto A-Z downstream, so the extra ones would be unreachable).
- **`Collected N row(s)` counts the rows written**, error rows included, and `missing` stamps on unselected rows.
- **Integer columns can turn float.** For a ONE-chain complex `mutate_chain_lens_before` is a bare integer string such as `300`; once the column holds an NA row, another tool's read and write cycle can turn it into `300.0`, and then `str.split(",")` plus `int()` fails. The 6-chain first use is unaffected, since `chain_lens_*` there contain commas. The collector accepts `300.0` in a count cell of a result file; it refuses `12.7`, `inf` and a negative `len_before`/`len_after`/`n_chains`/`n_edited`.

## Columns collected (`mutate_` prefix; `mutate_<label>_` with `-l`)

One spelling for all: lower-case snake_case, quantity first and qualifier last (`len_before`, `chain_lens_after`). The one irregularity is that `mutate_chains`, `mutate_region`, `mutate_replacement` and `mutate_expect_removed` name the flag they echo, not a quantity. `mutate_path` is always empty (no structure is written).

| Column | Meaning | Sign, direction, how to read |
| --- | --- | --- |
| `status` (**trust**) | `OK`, `error: ...`, or `missing` | `OK` is the only proof of success; `missing` = not answered for in any submission |
| `removed` (**trust**) | cut segment of each edited chain, `/`-joined in `--chains` order | strings; a homo-oligomer gives N identical segments; NA on error rows |
| `sequence` | the whole edited `/` complex | the predictor's input column; NA on error rows |
| `chain_lens_before` | per-chain residue counts of the input, comma-joined, chain order | present on an error row when the input itself was valid and a result file was read |
| `chain_lens_after` | the same after the edit, every chain | compare with mkcomplex `chain_lens`; NA on error rows |
| `len_before` | total residues of the input | integer |
| `len_after` | total residues after the edit | integer; NA on error rows |
| `len_delta` | `len_after - len_before`, **signed: negative = shorter** | integer; `-252` for six chains each losing 42; NA on error rows, never 0 |
| `n_chains` | number of `/` segments | same before and after |
| `n_edited` | chains the region was replaced on | NA on error rows |
| `chains` | `--chains` as letters, comma-joined | echo |
| `region` | resolved region as applied: `49:95` (one group, every chain) or per-chain groups `/`-joined | echo; the per-row audit of an `{expr}` region |
| `replacement` | `--replacement` | echo |
| `expect_removed` | `--expect-removed` | echo; NA means the check was not made, but only on OK rows: it is NA on every row listed below as NA everywhere, so read the status first |

On an error row the worker wrote in full (a region, chain, residue or `--expect-removed` error), the edit columns (`sequence`, `removed`, `chain_lens_after`, `len_after`, `len_delta`, `n_edited`) are NA, the input facts (`chain_lens_before`, `len_before`, `n_chains`) are present when the input parsed, and the echoes are present, because they diagnose the failure. **These rows have NA in every data column, input facts and echoes included; only `mutate_status` is set:** `no result tsv`, `unreadable result tsv`, `empty tsv`, `no status recorded`, `unrecognised status`, `OK row incomplete` or `OK row inconsistent` (all written by the collector), and the worker's `malformed task line: N fields` and `unexpected ...` (it writes only a name and a status) and the shell wrapper's `worker crashed`; the unselected `missing` rows too. A filter on `mutate_expect_removed.isna()` as "check not made" therefore also catches them; that reading is valid on OK rows only. `len_after < len_before` is False on an NA, so a filter that tests it also needs the status test.

## Error rows, not plausible strings

Each is a row with `mutate_status = error: ...` and the edit columns empty (NA, never 0); the task exits 0, so the rest of the array collects.

| Input | Result |
| --- | --- |
| Missing `--region`, `--chains` or `--replacement` | Argparse usage error; nothing written, nothing queued |
| Missing `-i` (the sentinel), `-i` not in the table | Builder refusal: nothing queued, **but** the driver has already written `.meta.json` and an empty `.submissions/<NN>` (see the harmful case above) |
| Duplicate chain in `--chains`, empty chain spec, `--replacement` or `--expect-removed` outside the 20 uppercase codes, an empty `--expect-removed` | Refused at submit (usage error) |
| `--region` with a group count other than 1 or the chain count, a non-contiguous or descending region, an open-ended range | Refused at submit (a literal region); an `{expr}` region that fails on one row is an error row for that row |
| Any selected row with a blank input cell | **Refused at submit for the whole run** (see above); not an error row |
| Region end beyond any selected chain's length | `error: region S:E lies outside chain X (length N); a region is never clipped` |
| Chain letter beyond the input's segment count | `error: chain X is beyond the N chain(s) of the input` |
| Whitespace-only input cell | `error: empty input sequence` |
| Whitespace inside the sequence (a space or tab between residues) | `error: input sequence contains whitespace inside it` (set by the builder; the sequence is not sent) |
| An `{expr}` region that does not resolve on a row, or resolves to a non-contiguous span or the wrong group count | `error: region: design '<name>': ...` (for example `column 'x' not found (or empty) in lineage`) |
| Lowercase or non-standard residue (`X`, `U`, ...) in any input chain | `error: invalid residue(s) ... in input chain X` |
| Empty segment (`A//B`, leading or trailing `/`) | `error: input sequence has an empty chain` |
| More than 26 chains | `error: ... exceeds the 26-chain ceiling` |
| `--expect-removed` mismatch on any edited chain | `error: chain X residues S:E are '...', not the expected '...'` |
| Submitted row whose task left no result file (killed, still running, never launched) | `error: no result tsv ...`; collect again after the task ends and the row is overwritten |
| Result file zero-byte, unparsable, cut short (no final newline), header only, blank or unrecognised status, a count that is not an integer (`12.7`, `inf`, `abc`, or negative for `len_before`, `len_after`, `n_chains`, `n_edited`), or an `OK` row that is incomplete or whose cells disagree | `error: unreadable result tsv (truncated: no final newline)`, `error: unreadable result tsv (bad value: ...)`, `error: empty tsv`, `error: no status recorded in the result tsv`, `error: unrecognised status '...' in the result tsv`, `error: OK row incomplete (missing: ...) in the result tsv` or `error: OK row inconsistent (...) in the result tsv`; the collect does not abort and prints how many listed rows had no file and how many had an unusable one |
| Task line not seven fields; an unexpected exception in the worker; the interpreter or worker file missing | `error: malformed task line: N fields, expected 7`; `error: unexpected ...`; `error: worker crashed` (with a non-zero task exit) |

## Invariants a worker can check on a first real leaf

Under a `verification` label, once the user chooses to verify (they declined on 2026-11-04).

**Count, from independent sources.** The number of rows that carry a `mutate_status` from this run equals the table's row count after the `-f` filter minus the rows already `OK` before the run (the N of the submit line), and equals the number of raw `<name>.tsv` files in the submission dir (`.submissions/<NN>/*.tsv`). The submit line's N and the `mutate_tasks/` list come from the same manifest rows, so they are not independent of each other. The collector prints one line per scanned submission and names it: `mutate collect [submission <NN>]: N row(s) listed, A with a result TSV, W without (...); of those with a file, U unusable (...); R of the listed rows are in this collect's ready set (...)`. The counts describe that submission's files; a row that a newer submission also lists is answered by the newer one. The check `A == N`, `W == 0`, `U == 0` (`A + W == N` always) and `R == N` applies to the line of the submission you are verifying, on a finished array; after a `--force` subset rerun the newest line has the subset's N and an older line has the original N. **`U == 0` does not mean the tasks succeeded**: a worker `error:` row and the shell's `error: worker crashed` row are not counted as unusable, so `mutate_status` still has to be read.

**What is and is not independent.** The input column is never written by mutate, so the table itself can supply the original sequence; the independent copy is a backup of the table made before a collect (the worker protocol takes one before every collect, and the md5 chain in the step record names it; the implicit pre-collect inside `sapia run` on an existing leaf is not one it is told to back up), which no collect or later leaf has touched. Because mutate never writes its input column, any such backup works. `recompute` reads that table (or the backup), the raw per-design `<name>.tsv` files of ONE submission (`.submissions/<NN>/`) and the flags you pass, never the `mutate_*` cells of the table. `compare_table` reads the table's `mutate_*` cells at the row `name` and the same raw files, to test the collector and table layer. Neither is independent of the worker's own raw output (`sequence` and `removed` come from it), and the same-formula assertions of `recompute` share the 1-based convention `[start-1:end]` with the worker, so **nothing here tests the numbering convention**: the frame anchor below does.

**The edit, recomputed from the original sequences, and the table checked against the raw files.** Both functions were smoke-tested on synthetic frames through the real collector driver, never against a real table. `recompute` asserts the edit chain by chain (including, computed from the ORIGINAL chain lengths and the flags rather than from the tool's cells, each chain's new length and `len_delta == sum over edited chains of (len(replacement) - (e - s + 1))`) and then that `n_ok + n_err == expected_n` and `n_ok > 0`, where `expected_n` is **the N of the submit line for this submission** (not the table's row count: rows skipped as already OK, or a `--force` subset rerun, make the submission smaller, and the assert then fails loudly, never passes falsely), so a wrong `sub_dir` (the empty `.submissions/<NN>` a builder refusal leaves, an older submission with no TSVs) or a run in which every row failed fails loudly instead of reading as a pass; a zero-byte raw file raises a clear error. Its span list is fixed for the whole call: with a per-row `{expr}` region it gives a false FAIL on rows with a different span (never a false PASS), so call it once per span group. `compare_table` is the check on the collector's column mapping, int cast and which status lands on which row. It takes the same `expected_n` and asserts `len(raw) == expected_n` and `len(raw) > 0` (so run alone on an empty submission dir it fails, it does not pass), prints the table status of every row the submission's `mutate_tasks/` lists that has no raw file (the collector's `error: no result tsv ...` rows, seen instead of skipped), and prints the number of raw results it compared. It reads the table as plain strings, treats blank as NA and compares the integer columns through `float()` (they can be written `300.0`); string columns compare exactly, so for a ONE-chain complex `chain_lens_before` `300` against a cell later written `300.0` is a loud false FAIL. With `-l <label>` pass `prefix="mutate_<label>_"`. Include one error row and the last row in what you read. Bind to the flags of the run (worked example `49:95`, `GGSGG`, chains `A:F`):

```python
import csv
from pathlib import Path

RESULT_COLUMNS = [  # the worker's columns after name and status
    "sequence", "removed", "chain_lens_before", "chain_lens_after", "len_before", "len_after",
    "len_delta", "n_chains", "n_edited", "chains", "region", "replacement", "expect_removed",
]
INT_COLUMNS = {"len_before", "len_after", "len_delta", "n_chains", "n_edited"}


def read_tsv(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def raw_results(sub_dir):
    """{row name: its raw result row} for one submission; a zero-byte file is an error."""
    out = {}
    for tsv in sorted(Path(sub_dir).glob("*.tsv")):
        rows = read_tsv(tsv)
        if not rows:
            raise ValueError(f"{tsv} is empty or has no data row: not a result the worker wrote")
        out[tsv.stem] = rows[0]
    return out


def recompute(table_tsv, sub_dir, column, chains, spans, replacement, expected_n, expect=None):
    """Recheck every OK result of a submission against the ORIGINAL sequences.

    table_tsv    path of the table .tsv holding the input column. mutate never writes that column,
                 so the table itself can supply it; a backup of the table made before a collect
                 (any such backup works, the worker takes one before every collect) is the copy
                 that no collect or later leaf has touched: pass that file to be independent of
                 the collector and of any later write to the table
    sub_dir      <run_dir>/<table>/mutate[_<label>]/.submissions/<NN>  (the raw <name>.tsv files)
    column       the --input-column
    chains       the edited letters in --chains order, e.g. "ABCDEF"
    spans        [(start, end)], 1-based inclusive: ONE span for every chain, or one per chain.
                 Fixed for the whole call: with a per-row {expr} region it FAILS on rows whose
                 span differs (a false FAIL, never a false PASS); recompute per span group.
    replacement  --replacement
    expected_n   the N of the submit line for THIS submission (not the table's row count after -f:
                 rows skipped as already OK, or a --force subset rerun, make the submission smaller)
    expect       the --expect-removed literal, or None
    """
    orig = {r["name"]: r[column] for r in read_tsv(table_tsv)}
    per_chain = spans * len(chains) if len(spans) == 1 else spans
    results = raw_results(sub_dir)
    n_ok = n_err = 0
    for name, r in results.items():
        if r["status"] != "OK":
            n_err += 1
            print(name, r["status"][:90])
            continue
        n_ok += 1
        p, c, removed = orig[name].split("/"), r["sequence"].split("/"), r["removed"].split("/")
        assert len(c) == len(p), name
        for k, letter in enumerate(chains):
            i, (s, e) = ord(letter) - 65, per_chain[k]
            R, pc, cc = replacement, p[i], c[i]
            # same-formula check (shares the 1-based convention with the tool)
            assert cc == pc[: s - 1] + R + pc[e:], (name, letter)
            assert pc[s - 1 : e] == removed[k], (name, letter)
            # inversion check (different arithmetic): rebuild the original from the edited chain
            assert cc[: s - 1] + removed[k] + cc[s - 1 + len(R):] == pc, (name, letter)
            assert cc[s - 1 : s - 1 + len(R)] == R, (name, letter)
            if s >= 2:
                assert pc[s - 2] == cc[s - 2], (name, letter)       # left flank kept
            if e < len(pc):
                assert pc[e] == cc[s - 1 + len(R)], (name, letter)  # right flank kept
            if expect is not None:
                assert removed[k] == expect, (name, letter)
            # computed from the ORIGINAL chain length and the flags, not from the tool's cells
            assert len(cc) == len(pc) - (e - s + 1) + len(R), (name, letter, "chain length")
        delta = sum(len(replacement) - (e - s + 1) for (s, e) in per_chain[: len(chains)])
        assert int(float(r["len_delta"])) == delta, (name, "len_delta", delta)
        for i in set(range(len(p))) - {ord(x) - 65 for x in chains}:
            assert c[i] == p[i], (name, i)                          # unedited, byte-identical
    # a wrong sub_dir (the empty .submissions/00 a refusal leaves, an older submission) or a
    # run in which every row failed must not read as a pass
    assert n_ok + n_err == expected_n, f"{n_ok} OK + {n_err} error rows, expected {expected_n}"
    assert n_ok > 0, "no OK row was recomputed: wrong sub_dir, or every row failed"
    print(f"{n_ok} OK rows recomputed, {n_err} error rows listed")


def compare_table(table_tsv, sub_dir, expected_n, prefix="mutate_"):
    """The table's mutate_* cells, at the row name, against the raw per-design TSVs: checks the
    collector and table layer (column mapping, int cast, which status lands on which row).
    prefix       "mutate_", or "mutate_<label>_" when the run used -l <label>
    Reads the table as plain strings; blank = NA; the int columns compare through float() because
    they can be written as 300.0 (the string columns compare exactly, so a one-chain
    chain_lens_before of "300" against a cell later written "300.0" is a loud false FAIL).
    expected_n   the N of the submit line for THIS submission. Listed rows with no raw file (the
                 collector's "error: no result tsv" rows) are printed before the count is asserted,
                 so they are seen rather than skipped."""
    with open(table_tsv, newline="") as fh:
        table = {r["name"]: r for r in csv.DictReader(fh, delimiter="\t")}
    raw = raw_results(sub_dir)
    listed = set()
    for task_file in (Path(sub_dir) / "mutate_tasks").glob("task_*.tsv"):
        listed |= {ln.split("\t", 1)[0] for ln in task_file.read_text().splitlines() if ln.strip()}
    for name in sorted(listed - set(raw)):
        row = table.get(name)
        print(name, "NO RAW FILE; table status:", "row absent" if row is None else row[prefix + "status"][:80])
    assert len(raw) == expected_n and len(raw) > 0, (
        f"{len(raw)} raw results, expected {expected_n}: wrong sub_dir, or tasks wrote nothing"
    )
    bad = []
    for name, r in raw.items():
        row = table.get(name)
        if row is None:
            bad.append((name, "no table row"))
            continue
        if row[prefix + "status"] != r["status"]:
            bad.append((name, f"status {row[prefix + 'status'][:50]!r} != raw {r['status'][:50]!r}"))
            continue
        for col in RESULT_COLUMNS:
            got_raw, got = r.get(col) or None, row.get(prefix + col) or None
            if col in INT_COLUMNS and got_raw is not None and got is not None:
                got_raw, got = float(got_raw), float(got)
            if got_raw != got:
                bad.append((name, f"{col}: raw {str(got_raw)[:30]!r} != table {str(got)[:30]!r}"))
    assert not bad, bad[:10]
    print(f"table agrees with {len(raw)} raw results")

# worked example (both calls take the SAME expected_n, the N of the submit line for this submission):
#   recompute("<table backup made before a collect>.tsv", "<run_dir>/table1/mutate/.submissions/00", "mkcomplex_sequence",
#             "ABCDEF", [(49, 95)], "GGSGG", expected_n=<N>, expect=<the 47-mer or None>)
#   compare_table("<run_dir>/table1.tsv", "<run_dir>/table1/mutate/.submissions/00", expected_n=<N>)
```

- **Real:** the break-it inputs must error: a region ending past the chain length, a chain letter one past the segment count, an explicitly empty `--expect-removed ""`, and an `--expect-removed` literal **shifted by one residue** (`chain[s:e+1]` instead of `[s-1:e]`), which must give an error row naming the chain.
- **Real, frame anchor independent of the worker:** compare `removed` of chain A with the loop's residues read from the row's own structure file (its residues in file order, the numbering the structure uses), not from any sequence column. This is the only check that tests the numbering convention itself.
- **Real:** the original sequence column is byte-identical before and after the run (compare with a table backup made before the run), and every column that is not `mutate_*` is unchanged except the ones another leaf wrote.
- **Real:** the count of rows with a non-NA `mutate_status` from this run equals the rows after `-f` minus the rows already `OK` (the N of the submit line), and `mutate_region` has one distinct value per label.
- **Not independent:** `len_delta == n_edited * (len(rep) - len(region))` read off the tool's own columns checks arithmetic only; the version above, computed from the original chain lengths and the flags, is the real one.

## Not checked without real data

Never exercised on a real leaf, so unknown until a verification run: that the executors pass the task line through intact (seven fields, with an empty `submit_error` field, so a `\t\t` in the middle of every normal line; collapsed tabs would give a `malformed task line` error row, not a wrong number); that the executors stage `mutate_worker.py` at `SAPIA_TOOL_DIR`; `python3` on the vib nodes and its version; the Modal image build; the collector against real submission dirs, the `run_tool` pre-collect and `ctx.ready` on the cluster's pinned prosapia; how rfd3 and rfd4proteina number chains in real outputs; how the table reader treats `NA` and `N/A` cells in practice (read from the pandas defaults, not observed); the `{expr}` island path (`_OwnFirstLookup` and `parse_positions` on a real table, per-row regions); the `missing` stamping and the empty-submission pre-collect on a real partly run table (checked only through the driver's functions on a synthetic frame); and the int-to-float dtype behaviour of the table (pandas behaviour read from a synthetic table, not seen in a real one).

## What it is blind to

- **Whether the numbering frame is right.** It cannot know what the residues are in a structure. `--expect-removed` and `mutate_removed` are the only checks, and both rest on you knowing what the cut should be. Structure-side numbering is answered by the tool that made the structure (for example `rfd4proteina_src_map` for rfd4proteina outputs).
- **Folding, stability, and whether the cut loop or the replacement matters structurally.** A `GGSGG` swap can remove a helix cap or a binding contact and the row is still `OK`. Structural consequences need a predictor on `mutate_sequence` (boltz, alphafold3) and then `boltzconf`, `af3conf`, `usalign` or `pyrosetta` on the result.
- **The other columns of the row.** It does not remap hotspots, centres or networks and does not mark any column as stale; see "What `update` means here".
- **Chain identity.** It maps letters to segments by position only. It does not check that segment B is the chain you call B in a structure; that depends on the tool that made the column (for an mkcomplex table, its `design_chain_index` and `chain_lens` say where the design chain sits).
- **Unedited chains.** They are copied verbatim and checked only for the 20-letter alphabet.
