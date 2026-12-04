---
name: rankjoin
description: >-
  Which table rows did a per-design value made OUTSIDE the table (a local ranking, a shortlist, a score file) select, and what value did each get? An update tool that left-joins columns of a small tab-separated file onto table rows by exact row name and writes them as `rankjoin_<label>_<column>` plus `in_file`, `file_md5` and a status, so the value can be filtered with `-f`, survives lineage and is auditable. Load before composing a rankjoin run, and before reading an NA in an attached column: NA with status OK and `in_file` 0 means "not in the file", never a bad rank, and a file name that is not a table row refuses the whole run.
---

# rankjoin

**Custom tool** (lives in `tools/rankjoin/`). `action: update`, `-t` required, CPU only (the builder forces `gpus_per_task = 0`), standard library only, runs on Modal and on SLURM. It measures nothing: it attaches what the file says. `merge` pools whole tables, `epitope` and `atomprobe` measure structures; none of them attaches an external file's values to rows.

## Premise, and when the numbers are meaningless

The file is tab-separated with a header row. Its first column is `name` and holds the EXACT row names of the table: nothing is stripped, lowercased or matched by prefix, and the tool knows nothing about merge suffixes (a pooled table's rows may be `s2_c4_t27_1_scaleup2` or bare `e4_c4_t0_0`; the file must carry them as the table has them). The join is string equality on the name.

Everything below is refused at submit with nothing submitted, a message naming the problem, and the table untouched:

- a name in the file that is not a row of the table (the whole table is searched, not the `-w`/`-f` subset): the message gives the count and up to 10 names;
- a file that is empty, has a header and no rows, has `name` anywhere but the first header cell, repeats a header cell or a name, has a row with a different number of cells than the header, or a blank line (a file ending in two newlines included);
- a requested column that is not in the header, or an empty or NA-like cell (`NA`, `nan`, `none`, `null`, `inf`) in a requested column: refusing them is what keeps NA in the table meaning "not in the file";
- a column name that is not lowercase letters, digits and underscores starting with a letter, one listed twice, or one of `in_file`, `file_md5`, `status`, `path` (these would collide with the tool's own columns);
- a table with no rows; `-i`; a leaf already holding rows from another file or other `--columns` (see Traps).

The numbers are meaningless when the file was made for another table whose names happen to match (the tool cannot tell), and when the file is stale: `file_md5` records which bytes were read, not whether they are current.

## Trust columns, read before the values

| column | expected | if it is off |
| --- | --- | --- |
| `in_file` | 1 for the rows the file names, 0 for all others, on every OK row. The count of 1s over a full run equals the number of data rows of the file; `collect` prints `N in the file (the file lists M)` | N below M means rows were not collected or not in this run (`-w`, `--force` not given); a filtered run cannot reach M |
| `file_md5` | equal to `md5sum` of the file, identical on every row of the leaf | two values in one leaf: the file changed between runs; an error row may carry the md5 that was seen |
| `_status` | `OK` on every row processed, rows not in the file included | `error: table file md5 is X, the run was submitted with Y` (the file was edited after submit), `error: worker crashed`, `missing` (no result file, or the row was outside a filtered run) |

## The question and the threshold that belongs to it

Which rows did the file select, and what did it say about them? The tool has no opinion on the values. For a ranking file whose `rank` is 1 = best, `rankjoin_<label>_rank <= 20` keeps the top 20 (the convention is the file's, not the tool's: a file ranking the other way round is filtered the other way round). Whether a `score` is higher-is-better is likewise the file's.

## Invocation and flags

```
sapia run rankjoin <run_dir> -t table0_pooled --table-file <run_dir>/inputs/rank_pooled_v4.tsv --columns rank,score,tier -l v4
sapia collect rankjoin <run_dir> -t table0_pooled -l v4
```

| flag | default | meaning |
| --- | --- | --- |
| `--table-file` | none, required | the tab-separated file. **Modal: it must be on the runs Volume, for example `<run_dir>/inputs/`**, because the tasks read it from there and the builder reads it at submit; a path that does not exist is refused naming that. SLURM: a path the cluster can read |
| `--columns` | none, required | comma-separated file columns to attach, each must be in the header |
| `--designs-per-task` | 1000 | table rows per task |
| `-i/--input-column` | sentinel `not applicable` | no structure column is read; passing `-i` is refused |
| `-l/--dir-label` | empty | leaf `rankjoin_<label>`; columns are `rankjoin_<label>_<column>` |

Resources: 1 CPU, 2 GB, 30 minutes per task. Modal image: `debian_slim`, no pip packages, no volumes. SLURM: the task script calls `sapia_activate_workspace`, so it runs in the submitting venv and needs no `[activation]` entry in `prosapia.toml` and no activation script — nothing to add before a vib run. `-w COL=VALUE` and `-f` select the rows to process; `{expr}` is not used.

Column types: each attached column is typed over the WHOLE file: all cells integers (`[+-]?digits`) gives an integer column, all numbers (decimal point or exponent allowed) a float column, anything else a string column. One `2.5` among integers makes the column float; one letter makes it string. `007` is the integer 7. Names and string values are never trimmed or case-changed.

## Traps, each with its signature

- **A suffix or spelling mismatch** between file and table: `N of M names in <file> are not rows of table '<t>': a, b, ... Nothing is submitted.` The tool does not guess; fix the file. A trailing space or a case difference shows the same way.
- **An NA in an attached column has two meanings that the other columns separate.** `status == OK` and `in_file == 0`: the row is not in the file. `status` `missing` or `error: ...`: the row was not processed (NA in `in_file` too). A numeric filter on the attached column (`<= 20`) drops both; `in_file == 0` selects only the first.
- **A filtered run (`-w`, `-f`) marks every unselected row `missing`** at collect, with NA in every column, because the collect driver iterates the whole table. A later run without `--force` processes exactly the non-`OK` rows, so the remaining rows can be run afterwards (the file is still checked against the whole table).
- **A changed file or `--columns` under the same `-l` is refused** at submit: `rankjoin_<label> already holds rankjoin rows from a different file or columns ({...})`, listing `table_file`, `file_md5` or `columns`. Editing the file in place counts (the md5 differs). Use a new `-l`.
- **The file edited after submit and before the tasks start**: every row of that task is `error: table file md5 is X, the run was submitted with Y`, NA in the values. The leaf guard then refuses a re-run with the edited file (the md5 differs), so use a new `-l`.
- **Integers turn to floats once any later collect rewrites the table.** `rankjoin` writes `1`, but a column with NA rows is read back by pandas as float, and the next collect of any tool writes it as `1.0`. Comparisons (`<= 20`, `== 1`) are unaffected; a string column is unaffected.
- **A refused submit leaves the table, the registry and the leaf's submissions as they were** (only the leaf directory and its log directory remain, and the sidecar). It is safe to fix the file and run again under the same `-l`.
- **Rows already `OK` are not resubmitted**: re-running the same command prints `No designs to submit.`. After a change that should refresh values, a new `-l` is the way; `--force` on both `run` and `collect` re-reads under the same file and columns.
- **No quoting**: a field starting with `"` keeps the quote in the value (the file is read as plain tab-separated text, so a name or value can contain quotes and commas, never a tab or a newline). A UTF-8 byte-order mark makes the first header cell not `name` and is refused.
- `sapia run` first collects the leaf's earlier submissions (framework behaviour), so a `rankjoin <n>: ... rows read` line may print before a submit; it is the count line of that older submission.

## Columns collected

All columns are `rankjoin_<label>_<name>`; the file's column names are kept as they are (lowercase, underscores), so `rank` becomes `rankjoin_v4_rank`. There is no `_path` column. `_status`: `OK` is the only proof the row was processed; it includes rows that are not in the file.

| column | type | meaning | sign and direction |
| --- | --- | --- | --- |
| `in_file` (trust) | int | 1 if the row's name is in the file, 0 if not | a real 0, never NA on an OK row; NA only on `missing` or `error:` rows |
| `file_md5` (trust) | string | md5 of the table file | provenance; the same on every OK row |
| `<column>` for each `--columns` entry | int, float or string as the file has it | the file's cell for the row | whatever the file says (for the intended `rank`, 1 = best); NA when the row is not in the file, and on `missing` or `error:` rows; never 0 as a stand-in |

`collect` prints one line per submission: `rankjoin <n>: R rows read, A in the file (the file lists M), B not in the file, E error or missing.`

## A filter expression

```python
def apply_filter(df):
    p = "rankjoin_v4_"
    return df[(df[p + "status"] == "OK") & (df[p + "in_file"] == 1) & (df[p + "rank"] <= 20)]
```

Replace `v4` with the label. `in_file == 1` alone selects every row the file names; `(df[p + "in_file"] == 0)` selects the rest.

## Invariants a worker can check

Real checks (independent of the tool's table-side join):

- the number of rows with `in_file == 1` against the number of data rows of the file (`wc -l` minus 1), and the number of rows with a non-NA `rank` against the same;
- `file_md5` against `md5sum` of the file;
- three names taken from the file by hand (first, last, one in the middle): the table's `rank`, `score` and `tier` for those rows equal the file's cells;
- three rows that are not in the file: `in_file` 0, NA in every attached column, status `OK`;
- break-it inputs, each refused at submit with nothing submitted and the table unchanged: a file with one name that is not a table row; a duplicate name; a requested column that is not in the header; the same leaf re-run with another file or columns.

Consistency only, proves nothing about correctness: an attached column NA exactly where `in_file` is 0 (both come from one lookup).

## What it is blind to

- Whether the values mean what the column name suggests, whether the ranking was made on the current columns of this table, and whether a name present in both refers to the same design (a name reused across generations matches). The campaign log holds how the file was made; `table-analyst` reproduces a ranking from table columns.
- Structure and sequence: it never opens a design. `epitope`, `atomprobe`, `dockq` and the other measurement tools answer questions about the design itself.
- Whole tables: `merge` pools sibling tables; this tool attaches columns to rows of one table.
