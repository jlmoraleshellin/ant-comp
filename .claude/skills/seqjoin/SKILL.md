---
name: seqjoin
description: >-
  How do I make a predictor fold the whole binder-target complex instead of the binder alone? Builds a `/`-separated complex sequence in `seqjoin_sequence` by putting literal fixed chains (`--prepend`, `--append`) around each design's own sequence, with `--copies N` for a homo-oligomeric design chain. Load before composing a seqjoin run or any Boltz or AF3 run on a binder table, and before reading `design_chain_index`. Traps are that the default `-i` is `proteinmpnn_sequence`, which is usually the wrong column (always pass `-i`), that identical chains are collapsed into one predictor entity, that the old `--prepend-seqs`, `--append-seqs`, `--repeat` and `--design-copies` flags are gone, and that a changed flag on a collected leaf needs a new `-l`.
---

# seqjoin

**`action: update`**, `-t` required: it adds a sequence column to the table it reads, in place. Pure string work, no structure is read. CPU-only, the builder forces `gpus_per_task = 0` (no `-g 0`). Runs on local, slurm and Modal; the task is bash and awk (1 CPU, 1 GB, 10 min; the Modal image is bare Debian slim). The awk is portable: the tests pass with gawk, mawk and busybox awk each put first on `PATH` (checked 2026-11-06; the test file is not parametrised per awk, so repeat that after changing the script). The task script calls `sapia_activate_workspace`, so it needs no `[activation]` entry in `prosapia.toml` and no activation script; a local run just uses the submitting venv, and confirm on one design.

## Premise

A sequence designer redesigns only the binder chain, so a column such as `proteinmpnn_sequence` or `atomium_sequence` holds the binder monomer alone. Feeding it to Boltz or AF3 folds the binder in isolation: confident-looking monomer numbers and no interface, and nothing errors. seqjoin writes a new column with the fixed target chains put back around the design's own sequence, in the `/` chain-break form the predictors parse. On a binder table it goes between the designer and the predictor, and the predictor's input is `seqjoin_sequence`.

The output is `--prepend` chains, then `--copies` copies of the design's chain, then `--append` chains, joined by `/`. The input cell must be ONE chain of the 20 standard uppercase letters (`ACDEFGHIKLMNPQRSTVWY`); anything else (`X`, lowercase, a `/`, an interior or whitespace-only cell) is an error row, not a pass-through. An empty or NA cell is not submitted at all (the framework only submits rows with a present input). Known `X` source: `trifuse_sequence` can contain `X` (its `one_letter` returns `X` for a residue gemmi does not tabulate), so count characters outside the alphabet in the input column before a run.

**Nothing checks the fixed sequences against any structure.** If the target was trimmed, pass the trimmed sequence yourself; a mismatch gives the predictor residues the reference does not have, later pairings shift, and the numbers look plausible.

## Trust columns, read before using the row

There is no alignment here, so the trust evidence is shape. On the first row check `seqjoin_chain_lens` (the target lengths you pasted, then the design's length repeated `design_copies` times, then the appended lengths) and `design_chain_index`. A wrong `-i` column shows as a wrong design length in `chain_lens`.

## The question, and which threshold belongs to it

seqjoin answers no scientific question and carries no threshold: it builds the predictor's input. The only bounds are structural (at most 26 chains, the 20-letter alphabet) plus the predictor's own size budget, which is a campaign property.

## Invocation and flags

```bash
sapia run seqjoin <run_dir> -t table1 -i atomium_sequence --prepend <target sequence>
sapia run seqjoin <run_dir> -t table1 -i <fused sequence column> --prepend T,T,T --copies 3
sapia collect seqjoin <run_dir> -t table1
```

| Flag | Default | Meaning |
| --- | --- | --- |
| `-i/--input-column` | **`proteinmpnn_sequence`, usually the WRONG column in a campaign (atomium, trifuse and other tables): always pass `-i`** | The design's own sequence. If the column is absent from the table the builder raises, naming it and the table's columns containing `seq`; if it exists but is the wrong one, nothing detects it. |
| `--prepend` | `""` | Comma-separated literal chains placed before the design, in order. Whitespace around a chain is stripped. |
| `--append` | `""` | The same, placed after the design. |
| `--copies` | `1` | Consecutive copies of the row's own chain. |
| `--designs-per-task` | `500` | Designs packed into one task, run in series. The work is a few microseconds of awk per design, so this amortises the container cold start, not the computation; a 5000-row table is ten tasks. A design whose sequence is rejected is an error row and its batch mates still run. |
| `-C/--max-concurrent` | `40` (framework) | Tasks run at once, not designs — with the default `--designs-per-task` a wide table rarely needs more. On Modal an over-large value queues against a plan cap shared with the group (not verified here). |

Refused at submit (nothing queued): `--designs-per-task < 1`; a fixed chain outside the alphabet, including an empty element (`T,,T`) and a trailing comma (`T,`); `--copies < 1`; none of `--prepend`, `--append` or `--copies > 1` (it would only copy the column); more than 26 chains in total; a design cell containing an INTERIOR tab, newline or carriage return (the cell is stripped first, so a trailing newline from a FASTA-derived column is fine); a missing `-i` column.

**Migration from the previous interface.** The old flags are now argparse errors.

| Old | New |
| --- | --- |
| `--prepend-seqs X` | `--prepend X` |
| `--append-seqs X` | `--append X` |
| `--design-copies N` | `--copies N` |
| `--repeat N` | list the chain N times: `--prepend T,T` |
| `--prepend-fasta`, `--append-fasta`, `--separator` | removed: paste the sequences; the separator is always `/` |

**Re-run rule (user decision, 2026-11-06): changing any flag on an already-collected leaf needs a NEW `-l`, never `--force`.** Prosapia's `collect` answers a design from an OLDER submission when its task was killed in the newest one (the old row, status `OK`, old flags), and `--force` on `run` alone collects nothing. This gap is in prosapia's collect, shared by tools like boltz and usalign; the per-tool guard was deliberately dropped. After any re-run, check for `missing` rows and dead tasks yourself.

## Traps, each with its signature

- **Identical chains collapse into ONE predictor entity** (per the tool's docstring; the predictors' own behaviour was not re-checked here). `--copies N` or `--prepend T,T` therefore asks for an N-chain homo-oligomer and the predictor imposes the symmetry; three DIFFERENT chains cannot be built from copies. Signature of the misunderstanding: `chain_lens` lists six chains but the predictor's input spec or confidence JSON has two entities.
- **Chain order decides chain letters downstream.** Chains map positionally onto A-Z, so prepending puts the target first and the binder last (`design_chain_index` 3 is letter D); anything naming chains afterwards (`boltzconf` and `af3conf --binder-chains`, `ringfit --target-chains`, per-chain BSA) must agree. Decide prepend against append once. A 27th chain would be dropped silently by the predictors' letter mapping (builder comment, not verified in the predictors), hence the 26 cap.
- **Cost grows faster than the copy count.** A 3-copy design of 170 residues beside three 152-residue targets is 966 residues; sum `chain_lens` before launching a predictor.
- **One-binder-chain consumers describe a single protomer when `--copies > 1`.** `boltzconf` and `af3conf` take exactly one `--binder-chains` chain and `hisbond` exactly one `--binder-chain` (checked in each `--help`); `propka --binder-chains` takes a list, so name every protomer to compare the oligomer with itself alone. Work out the letters from `design_chain_index` and `design_copies` first.
- **Tables made with the previous tool keep stale columns.** `seqjoin_n_chains` and `seqjoin_total_len` are no longer written, so nothing overwrites them (the framework's merge only updates the columns a collector emits); a `--force` re-run does not clear them. **A re-collect over a leaf whose TSVs have no `design_copies` marks OK rows `error: inconsistent tsv`.** Use a NEW `-l` instead of `--force`: new columns, the old ones kept for the record. A TSV from the previous tool that does carry `design_copies` still collects (the extra columns are ignored).
- **Integer columns print as `1.0` in a real table once any row is NA**, so write `== 3`, never a string compare.
- **A submit-time raise queues nothing**; the leaf dir and its `.meta.json` remain. A bad design cell is a per-row error and the array still exits 0.

## Columns collected (`seqjoin_` prefix)

| Column | Meaning | Reading |
| --- | --- | --- |
| `_status` | `OK`, `error: ...` or `missing` | The only proof of success. Error texts: `error: invalid design sequence (...)`, `error: malformed manifest line` (the task script refuses a line with the wrong field count, `copies` not a positive integer without a leading zero, or `copies` above 26; the builder never emits these), `error: empty tsv`, `error: malformed tsv`, `error: inconsistent tsv`, `error: tsv has no status`. An `OK` TSV is demoted to `error: inconsistent tsv` (all four columns NA) unless the file ends with a newline (a task killed mid-write), `sequence` matches `[A-Z]+(/[A-Z]+)*`, `chain_lens` matches `[0-9]+(,[0-9]+)*`, the per-chain lengths of `sequence` equal `chain_lens`, `design_copies >= 1`, and `design_chain_index + design_copies` is at most the chain count. |
| `_sequence` | The assembled `/`-separated complex | The predictor's input column. NA on error rows. |
| `_chain_lens` | Per-chain lengths, comma-joined, in chain order | **Trust.** Counts every design copy. |
| `_design_chain_index` | 0-based index of the FIRST design copy | **Trust.** With `--copies N` the design chains are `index` ... `index + design_copies - 1` (`TT/MKV/MKV/MKV` gives index 1, copies 3). Letter = `chr(ord('A') + index)` on a predictor that letters positionally. |
| `_design_copies` | The `--copies` value used | **Trust.** NA on error rows and on rows collected from TSVs that lack it. |

Every value column is NA on an error row, never 0. The names match `collect_seqjoin.py` (`sequence`, `chain_lens`, `design_chain_index`, `design_copies`); `n_chains` and `total_len` are gone, and `path` is not written.

## Filter

```python
def apply_filter(df):
    ok = df[df["seqjoin_status"] == "OK"]
    total = ok["seqjoin_chain_lens"].map(lambda s: sum(int(x) for x in s.split(",")))
    # MAX_RES is the predictor budget, a campaign property: take it from the campaign log
    return ok[(ok["seqjoin_design_copies"] == 3) & (ok["seqjoin_design_chain_index"] == 3) & (total < MAX_RES)]
```

`-f` takes a path to a module defining `apply_filter(df)`, not an expression; `-w COL=VALUE` is the string-compare alternative.

## Invariants a worker can check on a first real leaf

Under a `verification` label, on every OK row. (1) **Independent recompute, from the table's `-i` column and the CLI flags only, never from the TSV:** `sequence.split('/') == PREPEND + [cell.strip()] * COPIES + APPEND` (PREPEND and APPEND the lists you passed, COPIES the `--copies` value, cell the row's own `-i` cell), `chain_lens` equals the lengths of those chains, `design_chain_index == len(PREPEND)` and `design_copies == COPIES`. (2) Total chains at most 26. (3) No stale `seqjoin_n_chains` or `seqjoin_total_len` remains in any collected table (a leaf made with the previous tool keeps them; see the trap above). (4) The collector's own consistency check (lengths agree with `chain_lens`, index and copies within the chain count) is partly a tautology, so do not count it as evidence. Break-it inputs that must give error rows with NA columns: a design cell with `X`, a lowercase one, and a whitespace-only one. Bad flags (`--copies 0`, a lowercase `--prepend`) must stop at submit.

## What it is blind to

- **Whether the fixed sequences match the structure you will score against**: no structure is read; `ringfit_seq_match_frac` compares design and reference residues where a reference structure is available (see the ringfit skill).
- **Whether the design column is the right one**: any sequence in the alphabet passes; the length in `chain_lens` is the only tell.
- **What the predictor does with the entities**: collapse, letters and the 26-chain letter limit are the predictor's behaviour, not checked here; see the `boltz` and `alphafold3` skills.
- **Whether the complex is physically sensible**: a homo-oligomer request imposes symmetry without checking it can form.
