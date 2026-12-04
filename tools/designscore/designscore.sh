#!/bin/bash
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:30:00
#SBATCH --job-name=designscore

# One array task = every row this submission writes. The manifest line is: task file (one row name
# per line), scores.tsv (computed by the manifest builder), its expected md5, the md5 of the score
# module, the outputs (score, rank or score,rank), grouped (0|1). The worker writes <name>.tsv per
# row for collect_designscore.py. It computes nothing; standard library only.

set -euo pipefail

source "${SAPIA_PRELUDE:?}"

sapia_activate_workspace

PY=${PIPELINE_PYTHON:-python}

# Never name a field after a bash special (GROUPS, UID...): under `set -e` the task dies with empty .out.
TASK_FILE=$(echo "$SAPIA_LINE" | cut -f1)
SCORES_FILE=$(echo "$SAPIA_LINE" | cut -f2)
EXPECTED_MD5=$(echo "$SAPIA_LINE" | cut -f3)
MODULE_MD5=$(echo "$SAPIA_LINE" | cut -f4)
OUTPUT_COLUMNS=$(echo "$SAPIA_LINE" | cut -f5)
GROUPED=$(echo "$SAPIA_LINE" | cut -f6)

echo "[$(date +%T)] task $SAPIA_TASK_ID: designscore writing $(wc -l <"$TASK_FILE") rows (outputs=$OUTPUT_COLUMNS grouped=$GROUPED)"

# The return code is re-raised: on Modal the .exit file is the only completion signal.
WORKER_RC=0
"$PY" "${SAPIA_TOOL_DIR:?}/designscore_worker.py" \
        --task-file "$TASK_FILE" \
        --scores-file "$SCORES_FILE" \
        --expected-md5 "$EXPECTED_MD5" \
        --script-md5 "$MODULE_MD5" \
        --outputs "$OUTPUT_COLUMNS" \
        --grouped "$GROUPED" \
        --out-dir "$OUT_DIR" || WORKER_RC=$?

# A crashed worker leaves some rows without a result: give each an error row so collect sees it.
if [ "$WORKER_RC" -ne 0 ]; then
    while IFS= read -r NAME || [ -n "$NAME" ]; do
        [ -n "$NAME" ] || continue
        if [ ! -f "$OUT_DIR/${NAME}.tsv" ]; then
            printf 'name\tstatus\tpath\n%s\terror: worker crashed\t\n' "$NAME" >"$OUT_DIR/${NAME}.tsv"
        fi
    done <"$TASK_FILE"
fi

exit "$WORKER_RC"
