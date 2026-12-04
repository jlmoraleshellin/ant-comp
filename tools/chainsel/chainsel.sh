#!/bin/bash
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:20:00
#SBATCH --job-name=chainsel

# Write one design's chain selection to $OUT_DIR/<name>.<fmt> and a one-row result TSV
# $OUT_DIR/<name>.tsv for collect_chainsel.py. The worker needs gemmi, so it runs
# under $PIPELINE_PYTHON (default `python`).

set -euo pipefail

# Shared scaffolding: sets MANIFEST/OUT_DIR/SAPIA_TASK_ID/SAPIA_LINE.
source "${SAPIA_PRELUDE:?}"

# Site-specific activation (required) -- see docs/configuration.md.
sapia_activate_workspace

PY=${PIPELINE_PYTHON:-python}

NAME=$(echo "$SAPIA_LINE" | cut -f1)
SRC=$(echo "$SAPIA_LINE" | cut -f2)
SEL_CHAINS=$(echo "$SAPIA_LINE" | cut -f3)
SEL_SPLIT=$(echo "$SAPIA_LINE" | cut -f4)
RENUMBER_FROM=$(echo "$SAPIA_LINE" | cut -f5)
OUT_FORMAT=$(echo "$SAPIA_LINE" | cut -f6)
KEEP_HET=$(echo "$SAPIA_LINE" | cut -f7)
RENUMBER=$(echo "$SAPIA_LINE" | cut -f8)

RESULT_TSV="$OUT_DIR/${NAME}.tsv"

# `if` blocks, not `[[ ... ]] && ...`, which returns 1 under `set -e` when the flag is off.
EXTRA=()
if [[ "$KEEP_HET" == "1" ]]; then
    EXTRA+=(--keep-het)
fi
if [[ "$RENUMBER" == "1" ]]; then
    EXTRA+=(--renumber)
fi

echo "[$(date +%T)] task $SAPIA_TASK_ID: chainsel for $NAME"

# If the worker itself crashes (before it can record an error as data), write a
# fallback error TSV so collect still sees this design.
WORKER_RC=0
"$PY" "${SAPIA_TOOL_DIR:?}/chainsel_worker.py" \
        --name "$NAME" \
        --src "$SRC" \
        --chains "$SEL_CHAINS" \
        --split "$SEL_SPLIT" \
        --renumber-from "$RENUMBER_FROM" \
        --out-format "$OUT_FORMAT" \
        ${EXTRA[@]+"${EXTRA[@]}"} \
        --out "$OUT_DIR/${NAME}.${OUT_FORMAT}" \
        --result-tsv "$RESULT_TSV" || WORKER_RC=$?

if [ "$WORKER_RC" -ne 0 ]; then
    printf 'name\tstatus\tpath\n' >"$RESULT_TSV"
    printf '%s\terror: worker crashed\t\n' "$NAME" >>"$RESULT_TSV"
fi

exit "$WORKER_RC"
