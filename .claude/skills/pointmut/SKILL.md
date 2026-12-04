---
name: pointmut
description: >-
  How do I make single-residue changes (point mutations) to a sequence, such as H45A on chain B of a complex or K12R and H45A together, and get each variant as its own row ready for a predictor? The point-mutation tool: a `create` tool that reads a sequence column (one chain, or a `/`-joined complex such as `mkcomplex_sequence`; `-t` and `-i` mandatory) and mints one CHILD row per repeatable `--mut` and input row, carrying `pointmut_sequence` plus the mutation as applied, an optional wild-type check and counts. `mutate` replaces a whole region and changes the length; it is not a point-mutation tool. Load before composing a pointmut run, and before trusting any child: positions are 1-based indices along each chain's own string, NOT structure-file residue numbers (rfd3 and rfd4proteina renumber from 1, a PDB keeps auth numbering), and the wild-type letter, which is optional, is the only guard against a wrong frame. Covers the `--mut` grammar, `{expr}` positions, child names, rerun behaviour. Tested on synthetic data only.
---

# pointmut

**Custom tool** (`tools/pointmut/`, not bundled with prosapia). **`action: create`**: every `--mut` of every input row becomes a CHILD row in a new table (`table<gen+1>[_<label>]`), `parent_name` = the input row. `-t` and `-i` are mandatory and enforced at parse time. Pure string work: no structure is read or written, no GPU (the builder sets `gpus_per_task = 0`). Runs on **Modal** (bare slim Debian, 1 CPU, 1 GB) and on **vib** (1 CPU, 1 GB, 10 min; the task script calls `sapia_activate_workspace`, so the submitting venv's `python` is used and it needs no `[activation]` entry in `prosapia.toml` and no activation script). Files: `spec.py`, `run_pointmut.py`, `collect_pointmut.py`, `pointmut.sh`, `pointmut_worker.py` (stdlib only; also holds the grammar and edit that builder and collector import), `modal_image.py`.

**Verification status: tested only on synthetic data.** The manifest builder, the task script and the collector have run on synthetic strings and a synthetic run_dir with the local executor, never on a real leaf. `verifying-a-tool` has not been applied, so the first real use is an unverified run.

Because the child starts clean, nothing of the old sequence is left beside the new one: the stale-column problem of an update tool that writes into the parent's own row does not arise. The cost is the other way round: the parent's structure, position and score columns are reached only through lineage (`-f`, `-w`, `{expr}` and `lookup` see them), and **they describe the wild-type sequence**, not the child.

## Premise, and when the numbers are meaningless

The input column holds one chain, or a complex as ONE `/`-separated string whose segment *i* is chain letter `A + i` (the form the predictors parse). **Positions are 1-based indices along each chain's own string, never residue numbers of a structure file.** rfd3 and rfd4proteina renumber every chain from 1, a PDB keeps auth numbering, an mmCIF `label_seq_id` is a third frame: a position written in the wrong frame lands on the wrong residue and the output is still a plausible sequence.

An entry that carries a wild-type letter has it checked against the string: **a mismatch is an error row** naming chain, position, expected and found. That is the only guard the tool can offer, it is **opt-in** (an entry without a letter checks nothing, `pointmut_n_wt_checked` says how many were checked), and a wrong frame still passes it by chance about once in twenty entries, so a mutation set that passes on every row of a batch is evidence and a single passing row is not.

It errors (never clips, wraps or guesses) on: a chain beyond the input's chain count, a position beyond the chain's length, a wild-type mismatch, a bare entry on a multi-chain input, any residue of the input that is not one of the 20 standard uppercase letters (an `X`, a lowercase letter, a gap), an empty chain.

## Trust columns, read before the science

1. **`pointmut_status`**: `OK` is the only proof of success. Everything else is `error: ...` with the reason. Error children exist as rows (named like any other child, or `<parent>_err-<hash8>` when the `--mut` text itself could not be turned into entries), so a filter must test `== "OK"`.
2. **`pointmut_mutation`**: the mutation as applied, chain always explicit, entries sorted by (chain, position): `B:H45A`, `A:H45A,B:K12R`. **Read it on the first rows against what you meant**, especially after `{expr}` islands. It is valid input for `--mut`.
3. **`pointmut_n_wt_checked`**: how many entries carried a wild-type letter and were checked; 0 means the whole mutation ran unchecked, so audit it through `pointmut_wt_found`.
4. **`pointmut_wt_found`**: the residue actually found in the parent string at each entry, also where no wild type was given (`?` where the chain or position does not exist). Equals `pointmut_from_aa` on every OK row; on a mismatch it is what was there instead.
5. **`pointmut_n_wt_mismatch`**: counts checked entries only; 0 on every OK row, greater than 0 on a mismatch row, NA when an entry could not be looked up at all.
6. **`pointmut_n_diff`**: residues that differ between the parent string and `pointmut_sequence`, recomputed by comparing the two strings; must equal `pointmut_n_positions` minus the no-op entries (those whose `from_aa` equals `to_aa`), so it is 0 for a child whose entries were all no-ops, whose sequence is then identical to the parent's. NA on an error row.

## The question

"Give me this sequence with these residues changed, one row per variant." No score, no threshold: the columns are identity and bookkeeping.

## Invocation and flags

```bash
sapia run pointmut <run_dir> -t table1 -i mkcomplex_sequence --table-label pm \
    --mut B:H45A --mut B:H45K --mut 'A:H{centre1_idx1}A,B:K12R'
#   pointmut: N child task(s) from R row(s) x M --mut (K child(ren) already OK in the child table and skipped; ...)
#   pointmut: X of them will collect as error rows (grammar, island, chain, position, wild type, input letters).
#     e.g. <child>: <first reasons>
#   Submitting N designs        <- children (rows x --mut minus skipped), not rows
#   Output:  <run_dir>/table2_pm/pointmut/.submissions/<NN>
sapia collect pointmut <run_dir> -t table2_pm
```

The `Output:` line gives the child table; `collect -t` takes THAT table, never the input table.

**The `--mut` grammar.** One `--mut` is ONE child. `--mut` is `ENTRY[,ENTRY...]` with `ENTRY = [CHAINS:][WT]<POS><NEW>`:

- `CHAINS` is a run of distinct uppercase letters, segment *i* of a `/`-joined input is chain `A + i`. `ABCD:H45A` expands at parse time to `A:H45A,B:H45A,C:H45A,D:H45A` in the same child, so every rule below applies per chain. It is **never a range**: prosapia's `A:C` means a range elsewhere, here `A:C45A` is chain A, wild type C. A bare entry (`H45A`, `45A`) means chain A and is accepted **only on a single-chain input**; on a `/`-joined input it is an error row, never a guess.
- `WT` is optional: the residue expected at `POS` (`A:H45A` is checked, `A:45A` and `A:{expr}A` are not). `NEW` is the residue written there; both one of `ACDEFGHIKLMNPQRSTVWY`, uppercase, and `NEW != WT` (`A:H45H` is a parse error). An unchecked entry whose residue already is `NEW` is not an error but a **no-op**: the child is still minted and OK, that position is unchanged, and `from_aa` equals `to_aa` there. A checked entry stays strict: `A:H45A` on a residue that is already A is a wild-type mismatch error, even though A is the wanted residue, because relaxing it would let a wrong frame pass whenever the wrong residue happens to equal `NEW`. `POS` always starts with a digit or `{`, so the grammar is unambiguous.
- `POS` a positive integer without sign or leading zero, or a whole `{expr}` island (below).
- Comma-joined entries are several positions mutated together in that one child. Whitespace is allowed around commas only.
- A mutation hits **only the chains it names**. There is no "all chains" form: name every chain (`ABCD:H45A`). No commas and no ranges inside the chain part.

Refused at parse, before anything is written: no `--mut`, a malformed entry, lowercase or non-standard letters, `WT == NEW`, a repeated chain letter (`ABAC:`), the same chain and position twice in one `--mut` (also through an expansion: `ABCD:H45A,B:H45A`), and two `--mut` with the same effective mutation, which ignores the wild-type letter (`A:H45A`, `H45A` and `A:45A` are one mutation, the second is refused; or the same entries in another order). They are refused, not merged. A missing `-t` or `-i` is a parse error too.

| Flag | Default | Notes |
| --- | --- | --- |
| `-t/--table` | **none; required** | The table holding the sequence column |
| `-i/--input-column` | **none (sentinel); required** | Sequence column, one chain or `/`-joined. No other tool's column name is assumed. Must be a column of THIS table: the lineage is never walked for the sequence |
| `--mut` | **none; repeatable, required** | See the grammar. Each value is one child per input row |
| `--table-label` | `""` | **Pass one** when the table you read already has a child from another create tool, or you branch: a create child table name is derived from the parent alone, so without a label two experiments share `table<gen+1>` |
| `-l/--dir-label` | `""` | Columns `pointmut_<label>_*`; repeat on collect. A leaf takes one input column |
| `-f`, `-w` | none | Select input rows. The frame holds the row's own columns joined with its ancestors' |
| `--force` | off | Resubmit children already `OK`; the collect that follows overwrites them |
| `-e`, `-C`, `-c`, `-T`, `--mem` | executor defaults | The builder forces `gpus_per_task = 0` |

**`{expr}` islands.** `A:H{centre1_idx1}A` or `A:H{centre1_idx1 + 1}A,B:K{k}R`, resolved per row at submit with prosapia's `resolve_template`: integers, bare column names, `table.column`, `+ - * //`; integers only (`{boltz_plddt}` raises `not an integer`). An island is the WHOLE position (`H4{c}A` is refused). Columns resolve from the row's OWN table first: if this table has the column, the row's own cell is the answer and a blank cell does **not** borrow an ancestor's value. Only a column absent from this table walks the lineage, and there the nearest non-null ancestor wins, so a column held at two ancestor levels with a blank nearest cell silently takes the grandparent's number. Read `pointmut_mutation` per row.

An island that does not resolve on a row (absent or blank cell, non-integer, resolves below 1) makes an error child named `<parent>_err-<hash8>` for that row and the run goes on. If it fails on EVERY ready row of its `--mut` the run aborts instead: a typo, not a data problem.

**Child names** are `<parent>_<TOKEN>[-<TOKEN>...]`, `TOKEN = <chain><WT><POS><NEW>` (`<chain><POS><NEW>` where no wild type was given), tokens sorted by (chain, position): `d7_BH45A`, `d7_AH45A-BK12R`, `d7_B45A`. The same mutation with and without a wild-type letter is two names. Derived from the effective mutation only, never from flag order. Over 120 characters the name is `<parent>_m<N>-<hash8>`. A parent name that is not a safe file-name prefix (letters, digits, `.`, `_`, `-`, starting alphanumeric) aborts the run.

**Rerun behaviour.** The framework's own skip for a create tool drops a parent once ANY child of it is OK, so a second run adding a new `--mut` would submit nothing. This tool does not use it: it skips per child, a child whose name is already `OK` in the child table. Names are deterministic, so a rerun cannot mint a duplicate; a child that is an error row is submitted again each run (and fails the same way until the cause is fixed). A new `--mut` on the same child table adds children and keeps the old ones; the collect reads every submission, not only the newest. Two `--mut` that resolve to the same child name on a row, or a name already held by a different parent, abort the run.

**Blank input cells abort the run** (they would produce no child at all, not an error child). Exclude them with `-f`. The prosapia table reader also loses a cell holding exactly `NA` (it reads as missing), which then counts as blank.

## Traps

- **Wrong numbering frame**, signature: `error: chain B position 45: expected H, found K (wrong numbering frame, ...)` on most rows of a batch. A frame that is wrong but passes the letter check for some rows is the silent case: look at `pointmut_wt_found` across the batch, and mutate a position whose wild type is uncommon. **Without a wild-type letter nothing guards the frame at all** (`pointmut_n_wt_checked` = 0): compare `pointmut_wt_found` with the residues you expected.
- **`Submitting N designs` is the child count**, rows times `--mut` minus the already-OK children. A number far under that means children were skipped as OK (the printed line says how many) or the `-f` filter was narrow.
- **A bare entry on a `/` input** errors for that row (`names no chain but the input has 2 chains`) and mints `<parent>_err-<hash8>`: write `A:H45A`.
- **Error children persist.** After you fix an island column and rerun, the real child is minted under its proper name and the earlier `<parent>_err-<hash8>` row stays in the table with its error status. Filter on `pointmut_status == "OK"`.
- **A no-op child is OK.** An unchecked entry whose residue already is the wanted one changes nothing: spot it by `from_aa == to_aa` at that entry, and by `n_diff` below `n_positions` (0 means the child's sequence equals the parent's, so a predictor would re-fold the wild type under a variant name). Filter on `pointmut_n_diff > 0` to drop all-no-op children.
- **Chains differ after a one-chain hit on a homo-oligomer.** `-i pointmut_sequence` into boltz or alphafold3 then folds distinct entities (the parent's identical chains were collapsed into one). A mutation on every chain (`ABCD:H45A`) keeps them identical.
- **Structure columns of the child's lineage describe the wild type.** `-f` on `boltz_iptm` in the child table reads the PARENT's score. Predict `pointmut_sequence`, under its own table, before reading any structure number for the variant.
- **Integer columns read back as float** (`1.0`) once any row of the table is NA, as prosapia's table writer does. Compare numerically (`>= 2`), not as text.
- **`NA` is a valid sequence.** The collector reads cells with the default NA tokens off; prosapia's reader does not, so an exact `NA` or `N/A` cell is lost when another leaf next writes the table (the next collect of this leaf writes it back).
- **Forgetting `--table-label`** when the parent table already has a child from another create tool merges the two experiments into one table.
- **A builder refusal after the leaf exists** (blank cell, island abort, name collision) leaves an empty registered child table and an empty submission dir; the next run reuses them.

## Columns collected

Bare names; the driver prefixes `pointmut_` (`-l` inserts the label). Trust columns first. All are written by `tools/pointmut/collect_pointmut.py` and the table below matches it name for name.

| Column | Meaning | Sign, direction, how to read |
| --- | --- | --- |
| `pointmut_status` | `OK` or `error: ...` (**trust**) | `OK` only proves the edit applied and the collector's checks passed |
| `pointmut_mutation` | mutation as applied, canonical (**trust**, echo) | `CHAIN:[WT]POSNEW` entries, one per chain after expansion, sorted, comma-joined; WT shown only where given; NA on an error whose text did not parse |
| `pointmut_n_wt_checked` | entries that carried a wild-type letter (**trust**) | count, present on OK rows; 0 = nothing was checked |
| `pointmut_wt_found` | residue found at each entry in the parent (**trust**) | same order as `from_aa`; the audit of an unchecked entry; `?` = chain or position missing; equals `from_aa` on OK |
| `pointmut_n_wt_mismatch` | checked entries whose found residue is not the wild type (**trust**) | count, 0 on OK; NA when an entry was unreachable |
| `pointmut_n_diff` | residues differing between parent and child (**trust**) | count, equals `n_positions` minus the no-op entries on OK (0 = nothing changed); NA on error, never 0 |
| `pointmut_sequence` | the whole edited string, same `/` form as the input | the column to feed a predictor with `-i`; NA on error |
| `pointmut_chains` | chain letter of each entry | comma-joined, same order as `mutation` |
| `pointmut_from_aa`, `pointmut_to_aa` | residue replaced and new residue of each entry | comma-joined; `from_aa` is the wild type given, or on an OK row the residue found (`?` on an error row for an unchecked entry); read as "from to", e.g. `H` -> `A` |
| `pointmut_n_positions` | entries (positions changed in this child) | count |
| `pointmut_n_chains`, `pointmut_len_total` | chains and total residues of the input | unchanged by the edit; there is no signed length column |
| `pointmut_path` | always empty (no structure) | not a path |

Lineage columns `parent_name`, `parent_table`, `gen` are stamped by the driver. Raw per-child results are `<run_dir>/<child table>/pointmut[_<label>]/.submissions/<NN>/<child>.tsv`, and the child list of a submission is `.../pointmut_tasks/task_0.tsv` (child, parent). Error rows carry NA, never 0, in `sequence` and `n_diff`, the echoes whenever the `--mut` text parsed, `wt_found` whenever the check ran. Statuses minted at collect (`no result tsv`, `unreadable result tsv`, `empty tsv`, `no status recorded`, `unrecognised status`, `OK row incomplete|inconsistent`) and worker crashes carry NA in every data column.

## A filter expression

On the child table, for a predictor run or a shortlist (`-f` takes a path to a module defining `apply_filter(df)`, not an expression):

```python
def apply_filter(df):
    return df[(df["pointmut_status"] == "OK") & (df["pointmut_mutation"] == "B:H45A")]
```

## Invariants a worker can check

Under a verification label, on a first real leaf (`verifying-a-tool`):

- **Hand recompute (real).** Read the parent's sequence cell from the parent TSV with `keep_default_na=False`, index the named chain and position by hand, apply the edit in Python, compare with `pointmut_sequence`. The collector already compares each OK child with the parent's cell (the edit redone on that cell must give the child's sequence and the same `wt_found`), so a disagreement shows as `error: OK row inconsistent ...`; the hand recompute is the human check of the same thing.
- **Count against raw files (real).** Children in the child table == lines in `.submissions/<NN>/pointmut_tasks/task_0.tsv` == `<child>.tsv` files == rows of the input times `--mut` minus skipped. The task list is the manifest's own record, so only the file count and the parent table's row count are independent.
- **Frame check (real).** Take one mutation known from the structure file (auth numbering) and its position in the sequence string; run both; the wrong-frame one must error or hit a different wild type.
- **Break-it inputs, each must error and name the cause:** wrong wild type, position beyond the chain length, a chain beyond the input, a bare entry on a `/` input, an island on a blank cell, a mutation to the same residue with a wild-type letter (`A:H45H`, parse error), a checked `A:H45A` on a residue that already is A (mismatch error row), a duplicated `--mut` or a duplicate through an expansion (parse error), a wild-type mismatch on one chain of an `ABCD:` entry (error row naming that chain).
- **Rerun (real).** The same command again: row count of the child table unchanged, no duplicate names, only error children resubmitted.
- **Regression.** The parent table's rows and columns are byte-identical before and after (a create tool does not touch it).
- `n_diff == n_positions - no-op entries` and `wt_found == from_aa` on OK rows are enforced by worker and collector (a doctored `n_diff` or an edit on a no-op chain is caught); they prove nothing about the frame.
- **No-op check (real).** `ABCD:{expr}A` on a tetramer whose chain C already holds A: OK, `n_diff` 3, chain C's entry has `from_aa == to_aa == A`.

## What it is blind to

- **Whether the variant folds, binds or is stable.** It checks letters, indices and the wild-type residue. `boltz` or `alphafold3` (with `-i pointmut_sequence`) answer the fold, `propka` and `hisbond` the His chemistry after a structure exists.
- **Whether the position is the one you meant.** When given, the wild-type letter catches a frame error 19 times in 20 for a random residue, not an off-by-one onto the same letter, and not a position in the right frame that is simply the wrong residue. Compare `pointmut_mutation` with the structure.
- **Anything structural.** No contact, burial, interface or secondary-structure information is read. `atomprobe`, `hbcheck`, `epitope` answer those on a predicted structure of the child.
- **The parent's structure and scores**, which belong to the wild type (see above).
- **Region replacement, insertion or deletion**: the length never changes. `mutate` replaces a region.
