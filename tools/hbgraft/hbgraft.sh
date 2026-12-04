#!/bin/bash
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=01:00:00
#SBATCH --job-name=hbgraft

# One BACKBONE per array task (never one per pair): the worker reads the task's JSON
# spec, re-expresses every A-side and B-side network in the reference complex's frame,
# enumerates the pairs and writes <OUT_DIR>/<backbone>.tsv plus
# <OUT_DIR>/<backbone>/<backbone>_g<hash8>.pdb for collect_hbgraft.py to fold in.
#
# The manifest line is: backbone name<TAB>spec json<TAB>g0 parent row<TAB>n pairs.
# The third field exists only so that a crash here can still write a parented failure
# record; the worker takes it from the spec. CPU-only; the worker needs gemmi + numpy,
# so it runs under $PIPELINE_PYTHON (default `python`).

set -euo pipefail

# Shared scaffolding: sets MANIFEST/OUT_DIR/SAPIA_TASK_ID/SAPIA_LINE.
source "${SAPIA_PRELUDE:?}"

# Site-specific activation (required off Modal) — see docs/configuration.md.
sapia_activate_workspace

PY=${PIPELINE_PYTHON:-python}

# NOTE: never name a manifest field after a bash special variable (GROUPS, UID,
# PIPESTATUS, ...) — the assignment fails with rc=1 and, under `set -e`, the task dies
# with EMPTY .out and .err.
NAME=$(echo "$SAPIA_LINE" | cut -f1)
SPEC_FILE=$(echo "$SAPIA_LINE" | cut -f2)
G0_PARENT=$(echo "$SAPIA_LINE" | cut -f3)
# Kept last and always non-empty, so the manifest line never ends on an empty field.
N_PAIRS=$(echo "$SAPIA_LINE" | cut -f4)

if [ -z "$NAME" ] || [ -z "$SPEC_FILE" ] || [ -z "$G0_PARENT" ] || [ -z "$N_PAIRS" ]; then
    echo "hbgraft: manifest line has fewer than 4 fields: $SAPIA_LINE" >&2
    exit 2
fi

echo "[$(date +%T)] task $SAPIA_TASK_ID: hbgraft on backbone $NAME ($N_PAIRS pairs)"

# Clear this backbone's previous output BEFORE running. The worker writes its TSV in
# one go at the end and never truncates in between, so a stale file from an earlier
# run would otherwise survive a crash here and be collected as that run's results --
# with an OK status and a path to a graft nobody re-made. Removing it first makes
# "the task did not finish" look like what it is: no evidence at all. Only this
# backbone's own files are touched.
# Both paths use the ${VAR:?} form: an empty OUT_DIR or NAME aborts the task instead
# of expanding to a path that means something else. The name itself is validated at
# submit time (letters, digits, '.', '-', '_' only -- never a separator or '..'), so
# it cannot reach outside this backbone's own files.
rm -f "${OUT_DIR:?}/${NAME:?}.tsv"
rm -rf "${OUT_DIR:?}/${NAME:?}"

# If the worker crashes before it can record error-as-data, write the failure record
# itself so the backbone is visible in the table instead of silently absent. The
# worker's return code is re-raised, so the task's exit status means what it says.
WORKER_RC=0
"$PY" "${SAPIA_TOOL_DIR:?}/hbgraft_worker.py" \
        --spec "$SPEC_FILE" \
        --out-dir "$OUT_DIR" || WORKER_RC=$?

if [ "$WORKER_RC" -ne 0 ] && [ ! -f "$OUT_DIR/${NAME}.tsv" ]; then
    printf 'name\tparent_row\tstatus\tpath\n' >"$OUT_DIR/${NAME}.tsv"
    printf '%s_g0\t%s\terror: worker crashed (rc=%s)\t\n' \
        "$NAME" "$G0_PARENT" "$WORKER_RC" >>"$OUT_DIR/${NAME}.tsv"
fi

exit "$WORKER_RC"
