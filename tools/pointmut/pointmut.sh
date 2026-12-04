#!/bin/bash
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:10:00
#SBATCH --job-name=pointmut
# One child's point mutation(s) into <child>.tsv; line: child parent sequence submit_error mut
set -euo pipefail
source "${SAPIA_PRELUDE:?}"

# The worker is stdlib Python; this pins the workspace venv on a compute node (no-op on modal).
sapia_activate_workspace
PY=${PIPELINE_PYTHON:-python}
command -v "$PY" >/dev/null 2>&1 || PY=python3  # a bare node may only have python3

NAME=$(printf '%s' "$SAPIA_LINE" | cut -f1)
echo "[$(date +%T)] task $SAPIA_TASK_ID: pointmut for $NAME"

# The worker turns row failures into error rows and exits 0; a nonzero rc is a crash: keep it for .exit, but leave a row.
RC=0
"$PY" "${SAPIA_TOOL_DIR:?}/pointmut_worker.py" --line "$SAPIA_LINE" --out-dir "$OUT_DIR" || RC=$?
if [ "$RC" -ne 0 ] && [ ! -f "$OUT_DIR/$NAME.tsv" ]; then
    printf 'name\tstatus\n%s\terror: worker crashed\n' "$NAME" >"$OUT_DIR/$NAME.tsv"
fi
exit "$RC"
