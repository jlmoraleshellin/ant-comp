---
name: designscore
description: >-
  Which design is the best one per parent, per grandparent or overall, under a score you define in Python? Runs a `--score-module` (`apply_score(df) -> Series` on the lineage-joined table frame, like a `-f` module) and writes a per-row score and/or a rank (over the rows run after `-f`/`-w`, or within `--group-by COL` / `--group-up N` / `--group-from TABLE`) as columns, so "best per grandparent" becomes a filter. An update tool: no structure, no GPU, no target. Load before composing a designscore run, and before filtering on `designscore_*_rank`: ties share a rank so `rank == 1` can keep several rows per group, a row outside the `-f`/`-w` set is `missing`, and the table does not record the formula, only the leaf's raw files and sidecar do. NOT yet verified on real data.
---

# designscore

**Custom tool** (lives in `tools/designscore/`, meant for later copy into prosapia's bundle: it imports nothing project-specific). `action: update`, `-t` required, CPU only (the builder forces `gpus_per_task = 0`), standard library in the task, `-i` refused. It opens no structure and measures nothing: it turns a score YOU write into columns and ranks it. `rankjoin` attaches a score made OUTSIDE the table; `table-analyst` answers one-off questions about a batch; this tool puts a rule into the table, per row, so that `-f` can select on it.

**Verification status: synthetic data only.** Every behaviour below was checked on a hand-built run_dir (three generations, two parent tables, ties, NaN scores) with the `local` executor against an independent recompute. It has not run on a real run_dir, on Modal, or on vib, and `tool-reviewer` has not read it. Do not use its columns for a decision before a worker verification under a `verification` label (see Invariants).

## Premise, and when the numbers are meaningless

- The score is whatever `apply_score(df)` returns. `df` is the SAME lineage-joined frame a `-f` module receives (the table with its ancestors' columns joined in; an ancestor column whose name is already taken appears as `<table>.<column>`, ancestor `*_status` columns are dropped, `*_path` kept), **restricted to the rows this run iterates**.
- **The rows this run iterates are the table after `-f` and `-w`** (the driver applies them before the builder, `base_run.run_from_args`; confirmed by a run where a `-f` dropped the best row and the runner-up became rank 1). The rank is over exactly those rows. Rows outside that set are written nothing and collect as `designscore_status == missing` with NA score and rank. A module that normalises over `df` (a z-score, a percentile) normalises over that set too.
- **The module runs as arbitrary code** in the process that runs `sapia run` (the same trust as a `-f` module): it can read files, call anything, and it receives a copy of the frame, so mutating `df` changes nothing.
- The numbers are meaningless when the formula is not what the caller believes: **the table records only the numbers.** The formula's audit trail is outside the table: the script is copied to `<run_dir>/<table>/designscore[_<label>]/.submissions/<NN>/designscore_tasks/designscore_score_module.py`, its md5 is in every per-row raw TSV (`script_md5`), in `designscore_tasks/run.json` and in the leaf sidecar `.meta.json` (`designscore_signature`).
- A rank is only comparable within one computation. A rerun on the same `-l` that changes the module, the ranked set or its scores, or the grouping is refused (see Traps).

Refused at submit, nothing submitted, a message naming the problem, table untouched:

| refusal | message contains |
| --- | --- |
| neither `--score` nor `--rank` | `nothing to write` |
| `--rank-order` (the flag no longer exists) | argparse: `unrecognized arguments: --rank-order` |
| `--group-by`, `--group-up` or `--group-from` without `--rank`; any two together; `--group-up` below 1; an empty `--group-by` / `--group-from` | `only apply with --rank`; `mutually exclusive`; `must be >= 1`; `is empty` |
| `-i` | `reads no structure column` |
| module file missing, no `apply_score`, an exception on import or inside `apply_score` | the file name and `does not exist`, `does not define an 'apply_score' function`, `failed on import`, `apply_score raised <Type>: <message>` |
| result of the wrong length or shape, a DataFrame, a Series whose index is not the frame's row names, a non-numeric or boolean dtype, any +/-inf | the file name and `returned N values for M rows`, `expected (M,)`, `returned a DataFrame`, `not indexed by the frame's row names`, `scores must be numeric`, `+/-inf` |
| `--group-by` column not in the joined frame | `not in the table columns` |
| `--group-up N` reaching above the root, or NA on every ranked row | `does not have`, `NA on every ranked row` |
| `--group-up N` where the ranked rows' ancestors at any hop live in more than one table | `different tables` (the tables are listed); `--group-from` is the option that accepts such a table |
| `--group-from TABLE` equal to the table the run ranks | `is the table this run ranks` |
| `--group-from TABLE` that no ranked row has an ancestor in (a typo, a table of another branch, an unregistered name) | `no ranked row has an ancestor in that table`, plus `is not a registered table of this run_dir` when it is not registered, and the parent tables that do appear in the lineage columns |
| `--group-from TABLE` where a row has TABLE as ancestor table in more than one lineage pair | `more than one hop` (the rows are listed); nothing is picked |
| no ranked rows, repeated row names, a name or group key containing a tab or newline | the reason |

NaN is a legitimate score (NA). Integers are accepted and stored as floats. A returned Series is aligned on the row names (reordered is fine); an array or list is taken in the frame's order.

## Trust columns, read before the values

This tool maps nothing from a structure, so there is no collected trust column; what protects a read is below.

| what | expected | if it is off |
| --- | --- | --- |
| the builder line `designscore: N rows ranked ... K with a NaN score, G with an NA group key (NA rank); W row(s) to write; score module md5 ...` | N is the number of rows you meant to rank (after `-f`/`-w`); K and G are the NAs you expect | N far from the expected set: the `-f`/`-w` selected something else; G close to N: the group key is mostly NA (see Traps) |
| the collect count line `designscore <leaf>/<NN>: R rows read, A OK, K with a NaN score, G with an NA group key (NA rank), E error or missing` | `E` is 0 for the rows of that submission | `E > 0`: read `<leaf>_status` on those rows |
| `<leaf>_status` | `OK` on every row of the ranked set | `missing` is also every row outside the `-f`/`-w` set; `error: scores file md5 is X, the run was submitted with Y` means `scores.tsv` was edited after submit; `error: OK row breaks the result contract` means the raw TSV is inconsistent (an empty rank on a row with a score and a group key, a rank on a row with an NA score) |
| `group_key` in the raw per-row TSV (`.submissions/<NN>/<name>.tsv`, only when grouped) | the name of the parent / grandparent / column value the row was ranked in | the only record of what `--group-up` resolved to: open it for one row of a new run and compare with the lineage by hand |

## The question and the threshold that belongs to it

Which row is best within its group, under my score? **Rank 1 is always the HIGHEST score** (there is no rank-order flag). A lower-is-better quantity is made higher-is-better by negating it inside `apply_score` (`return -df["clashes"]`); the score column then holds the negated value, so filter on the rank, or negate back when reading the score. The module owns the direction of the score. **Ties** use method `min` (pandas `rank(method="min")`): equal scores share the lowest rank (1, 1, 3), so **`rank == 1` can keep more than one row per group**. For exactly one row per group, put a tie-break into the score (for example subtract `1e-9 * df["<column>"]` of a column that differs).

A NaN score gets an NA rank, and so does a row whose group key is NA (it is not ranked as a group of all NAs). `rank <= k` drops those rows, as does `rank == 1`.

## Invocation and flags

```
sapia run designscore <run_dir> -t table12 --score-module <run_dir>/inputs/score_gp.py --score --rank --group-up 2 -l best_gp
sapia collect designscore <run_dir> -t table12 -l best_gp
```

A module for it (illustrative: the `alphafold3` and `af3info` column names are what those collectors write; read the table header of your run first):

```python
def apply_score(df):
    return df["alphafold3_ranking_score"] - 0.01 * df["af3info_n_low_plddt"]
```

| flag | default | meaning |
| --- | --- | --- |
| `--score-module` | none, required | Python file defining `apply_score(df) -> Series`. **Not `--script`**: `-s/--script` is the base flag for the per-task `.sh` and cannot be redeclared. Read in the process running `sapia run`; on Modal it need not be on the Volume (the task never opens it) |
| `--score` | off | write `designscore[_<label>]_score` |
| `--rank` | off | write `designscore[_<label>]_rank`; computed from the module's score even without `--score`; the highest score is rank 1 |
| `--group-by COL` | none (one group of all rows) | rank within the groups of a column of the lineage-joined frame; an ancestor column whose name is taken is `<table>.<column>`. NA key: NA rank. Needs `--rank`; exclusive with `--group-up` and `--group-from` |
| `--group-up N` | none (one group of all rows) | rank within the ancestor N generations up, N >= 1: 1 is `parent_name`, 2 the grandparent; refuses a mixed parent table. Needs `--rank`; exclusive with `--group-by` and `--group-from` |
| `--group-from TABLE` | none (one group of all rows) | rank within the row's ancestor in the registered table `TABLE` (an exact name); the key is that ancestor's row name. Works wherever TABLE sits in each row's lineage, so rows may reach it by different numbers of hops (the case `--group-up` refuses). A row with no ancestor in TABLE: NA key, NA rank. Needs `--rank`; exclusive with `--group-by` and `--group-up` |
| `-i/--input-column` | sentinel `not applicable` | no structure is read; passing `-i` is refused |
| `-f`, `-w` | none | select the rows to score AND rank (see Premise) |
| `-l/--dir-label` | empty | leaf `designscore_<label>`, columns `designscore_<label>_score` / `_rank` / `_status` |
| `--force` | off | resubmit every row; see Traps for what it changes |

At least one of `--score`, `--rank` is required. **How `--group-from TABLE` resolves**: on the lineage-joined frame, for every pair of columns (`parent_table`, `parent_name`) and (`<T>.parent_table`, `<T>.parent_name`) present, the rows whose table column equals `TABLE` take the key from that pair's name column. A row that matches in two pairs is refused; a row that matches none has an NA key; `TABLE` equal to the run's own table is refused. **How `--group-up N` resolves**: the way `DataManager.join_lineage` lays the frame out. `--group-up 1` reads `parent_name`; `--group-up 2` reads `<T1>.parent_name` where `T1` is the one value of `parent_table` across the ranked rows (the parent's table); `--group-up 3` reads `<T2>.parent_name` where `T2` is the one value of `<T1>.parent_table`, and so on. A hop whose table is not one table across the ranked rows is refused instead of guessed (the same name can be two designs in two tables). `-w` or `-f` to one parent table makes a mixed table runnable.

Resources: 1 CPU, 2 GB, 30 minutes for the one task. **Modal**: `debian_slim`, no packages, no volumes (the task copies a file; unverified on Modal). **SLURM / vib**: the task script calls `sapia_activate_workspace`, so it runs in the env `sapia` was submitted from (the workspace venv on vib, the image on Modal), so it needs **no `[activation]` entry in `prosapia.toml` and no activation script at all**. **Local executor**: the same path, no script needed. `{expr}` is not used.

## Traps, each with its signature

- **`Submitting 1 designs` is not the row count.** The builder computes the whole set and submits ONE task that writes every per-row file; the real count is in the builder line (`W row(s) to write`).
- **`rank == 1` returns more rows than groups.** Signature: more rows than parents after the filter. Ties share the lowest rank; add a tie-break to the score for exactly one.
- **A row outside the `-f`/`-w` set is `missing`, not absent.** The collect driver iterates the whole table, so every unselected row gets `designscore_status == missing` with NA score and rank. Filter on `status == OK` as well as the rank.
- **`-f` in the same command narrows the ranked set; it does not select on the rank.** To rank first and select after, run designscore, then use a second `-f` on `designscore_<label>_rank` in the NEXT step. Dropping rows with `-f` changes every rank (the best row removed makes the runner-up rank 1).
- **A changed script, flag, grouping (including `--group-from`), ranked set or an upstream column the module reads is refused under the same `-l`**: `designscore_<label> already holds designscore rows from a different computation (...): {module_md5|scores_md5|group_by|group_up|group_from|groups_md5: 'old' -> 'new'}. ... Use a new -l/--dir-label.` Always a new `-l`; `--force` does not lift this. A per-fork run with `-w` on a merged table therefore also needs its own `-l`. The signature is the leaf sidecar's `designscore_signature`: the last ACCEPTED run (a refused run leaves it alone, though the driver still rewrites the sidecar's `args` and `filter`/`where` with the refused attempt: `args` shows the last attempted run, `designscore_signature` the last accepted one).
- **Changing only which outputs are written** (adding or dropping `--score` / `--rank`) is refused without `--force`: `was run with outputs {...}, this run asks {...}`. Rows already `OK` are not resubmitted, so they would keep the old set. With `run --force` every row is rewritten (a new submission), and **`sapia collect ... --force` is then needed to write it into the table** (rows already `OK` are not re-read otherwise). A dropped column is blanked (NA) by that collect, only the exact names `designscore[_<label>]_score` / `_rank` of this leaf: a sibling leaf's columns, including `designscore_<label>_*` next to an unlabelled leaf, are never touched.
- **Resume**: rerun with the same command and rows still `OK` print `No designs to submit.`; rows not `OK` (a `missing` after a lost raw file) are resubmitted and written from a computation over the WHOLE set, so a partial resume gives the same rank as a full run (checked: the table after a 3-row resume is identical to the table of the full run).
- **`--group-up` beyond the lineage**: `--group-up 3` on a generation-2 table is refused (`does not have`), not silently all-NA. A partial gap (some rows with no ancestor that high) gives NA keys for those rows, counted in the `G` of the count line.
- **A mostly-NA group key** (G near N): `--group-by` on a column that is empty for most rows, or `--group-up` through a table whose ancestors are missing from the parent table. Those rows have NA rank.
- **`--group-from TABLE` follows the same join as `-f` (the registry chain of the run's table), so a row that enters the lineage at a table off that chain gets NA for tables beyond it.** Checked on a synthetic table whose rows have parents in `table2` and in `table1` (both registered below the run's table's parent): `--group-from table1` gives every row with a parent in either table its `table1` ancestor, but `--group-from table0` gives NA to the rows whose parent is directly in `table1` (the join does not continue from them) while a hand walk of their own `parent_table`/`parent_name` pointers reaches `table0`. Signature: the `G` of the count line is larger than the rows you know have no such ancestor. Pick a TABLE every row reaches, or compare one NA row by hand against the raw tables. `--group-from` does not accept an ambiguous row (two lineage pairs naming TABLE): it refuses the run.
- **Floats are exact in the raw TSV and may differ in the last digit in the table.** The raw per-row `score` is `repr(float)`; pandas' default CSV reader parses `0.6499999999999999` one unit in the last place off. Never test two columns for equality, and never compare the table's score to a recompute with `==`.
- **Integers turn to floats once any later collect rewrites the table**: `rank` may read as `1.0`. `<= k` and `== 1` are unaffected.
- **Booleans are refused as scores** (`scores must be numeric`): convert explicitly (`.astype(float)`). A string or object column is refused likewise; `pd.to_numeric(...)` first.
- **A Series with a default RangeIndex is refused** (it would be aligned on the row names and come back NaN): return `.to_numpy()` or a Series built from `df`.

## Columns collected

All columns are `designscore[_<label>]_<name>`; the driver writes the prefix. Collected only for what the run asked for. There is no `_path` column.

| column | type | meaning | sign and direction |
| --- | --- | --- | --- |
| `_score` (with `--score`) | float | the module's value for the row | the module's own direction; NA when the module returned NaN, and on `missing` and `error:` rows; never 0 as a stand-in |
| `_rank` (with `--rank`) | integer | position of the row's score within its group (or the whole ranked set) | 1 = the HIGHEST score (negate a lower-is-better score in the module); ties share the lowest rank (1, 1, 3); NA when the score is NaN, the group key is NA, and on `missing` and `error:` rows |
| `_status` | string | `OK` is the only proof the row was written | `missing` also marks every row outside the `-f`/`-w` set |

Raw only, never table columns: `score_is_na`, `group_key`, `script_md5` in `.submissions/<NN>/<name>.tsv`; `scores.tsv` (the builder's whole result, one row per ranked row), `task_0.tsv` (the names this submission writes), `run.json` (flags, counts, md5s, the signature) and the script copy in `.submissions/<NN>/designscore_tasks/`.

## A filter expression

```python
def apply_filter(df):
    p = "designscore_best_gp_"
    return df[(df[p + "status"] == "OK") & (df[p + "rank"] == 1)]
```

Replace `best_gp` with the label. Best per grandparent, with several rows kept on a tie; add `& (df[p + "score"] >= 0.8)` for a floor on the score (the floor belongs to the campaign, not the tool).

## Invariants a worker can check

Real checks (independent of the tool's own ranking):

- the `N rows ranked` of the builder line against the row count of the table after the same `-f`/`-w`, counted outside the tool;
- the number of `OK` rows against N, and `missing` rows against the table size minus N;
- three groups taken by hand (smallest, largest, one with a tie): list the module's inputs from the raw table columns, recompute the score with your own code, and rank within the group by counting strictly better scores (`1 + count`); equal to `_rank` row by row;
- for `--group-from TABLE` and `--group-up N`: read the ancestor of three rows (for `--group-from`, one reaching TABLE by a different number of hops than the others if the table mixes them) by walking each row's own `parent_table` / `parent_name` through the raw tables by hand (not through the tool) and compare with `group_key` in the raw TSV; the N-th ancestor of three rows by walking `parent_name` through the registry's tables by hand (not through the tool) and compare with `group_key` in the raw TSV;
- `script_md5` in a raw TSV against `md5sum` of the script, and the copy in `designscore_tasks/` byte-identical to the script;
- break-it inputs, each refused with nothing submitted: a module returning too few values, a string column, an inf; `--rank-order` (argparse rejects it); `--group-from` with a table that is not an ancestor; `--group-up` on a table whose rows have two parent tables; the same leaf rerun with an edited module.

Consistency only, proves nothing about correctness: `rank` against `score` within one leaf (both come from one builder computation); a `min` rank of 1 in every group.

## What it is blind to

- Whether the score is a good one, and which columns the module read: the formula lives in the module and its audit copy, not in the table. A column the module read that is later re-collected changes the score (the next run under the same `-l` is refused, by `scores_md5`).
- What `--group-up` resolved to, beyond the raw `group_key`: no table column carries the group. Compare one row by hand on the first run.
- Structure and sequence: it never opens a design. A filter is only as good as the columns the module reads (`dockq`, `epitope`, `boltzconf`, `af3info` and the other measurement tools answer questions about the design).
- Whether two rows in a group are the same design (a duplicate sequence ranks as two rows); `table-analyst` answers duplicates.
- Statistical meaning of a rank across groups of different sizes: rank 1 of a group of 2 and of a group of 200 are not the same evidence.
