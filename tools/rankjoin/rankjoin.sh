#!/bin/bash
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:30:00
#SBATCH --job-name=rankjoin

# One array task = one batch of table rows. The manifest line is: task file (one row name per
# line), table file, expected md5 of the table file, attached columns. The worker writes
# <name>.tsv per row for collect_rankjoin.py. Standard library only.

set -euo pipefail

source "${SAPIA_PRELUDE:?}"

sapia_activate_workspace

PY=${PIPELINE_PYTHON:-python}

TASK_FILE=$(echo "$SAPIA_LINE" | cut -f1)
TABLE_FILE=$(echo "$SAPIA_LINE" | cut -f2)
EXPECTED_MD5=$(echo "$SAPIA_LINE" | cut -f3)
ATTACHED_COLUMNS=$(echo "$SAPIA_LINE" | cut -f4)

echo "[$(date +%T)] task $SAPIA_TASK_ID: rankjoin on $(wc -l <"$TASK_FILE") rows"

# The return code is re-raised: on Modal the .exit file is the only completion signal.
WORKER_RC=0
"$PY" "${SAPIA_TOOL_DIR:?}/rankjoin_worker.py" \
        --task-file "$TASK_FILE" \
        --table-file "$TABLE_FILE" \
        --expected-md5 "$EXPECTED_MD5" \
        --columns "$ATTACHED_COLUMNS" \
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
