#!/bin/bash
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:10:00
#SBATCH --job-name=mutate

# One design's region replacement into <name>.tsv; line: name sequence chains regions expect_removed submit_error replacement

set -euo pipefail

# Shared scaffolding: sets MANIFEST/OUT_DIR/SAPIA_TASK_ID/SAPIA_LINE.
source "${SAPIA_PRELUDE:?}"

# The worker is standard-library Python; this pins the workspace venv on a compute node.
sapia_activate_workspace

PY=${PIPELINE_PYTHON:-python3}

NAME=$(printf '%s' "$SAPIA_LINE" | cut -f1)
RESULT_TSV="$OUT_DIR/${NAME}.tsv"

echo "[$(date +%T)] task $SAPIA_TASK_ID: mutate for $NAME"

# The worker turns every row-level failure into an error row and exits 0; a nonzero rc is a crash
# (no interpreter, unreadable line). Write a fallback error row, but keep the rc so .exit is honest.
WORKER_RC=0
"$PY" "${SAPIA_TOOL_DIR:?}/mutate_worker.py" --line "$SAPIA_LINE" --out-dir "$OUT_DIR" || WORKER_RC=$?

if [ "$WORKER_RC" -ne 0 ] && [ ! -f "$RESULT_TSV" ]; then
    printf 'name\tstatus\n%s\terror: worker crashed\n' "$NAME" >"$RESULT_TSV"
fi

exit "$WORKER_RC"
