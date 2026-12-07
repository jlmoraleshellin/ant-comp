#!/bin/bash
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:30:00
#SBATCH --job-name=chainsel

# Write one batch of chain selections per array task. The manifest line points at a
# sub-manifest (name, src, chains, split, renumber-from per design) and carries the
# run-wide flags; each design gets $OUT_DIR/<name>.<fmt> plus a one-row result TSV
# $OUT_DIR/<name>.tsv for collect_chainsel.py. The worker needs gemmi, so it runs
# under $PIPELINE_PYTHON (default `python`).

set -euo pipefail

# Shared scaffolding: sets MANIFEST/OUT_DIR/SAPIA_TASK_ID/SAPIA_LINE.
source "${SAPIA_PRELUDE:?}"

# Site-specific activation (required) -- see docs/configuration.md.
sapia_activate_workspace

PY=${PIPELINE_PYTHON:-python}

TASK_FILE=$(echo "$SAPIA_LINE" | cut -f1)
OUT_FORMAT=$(echo "$SAPIA_LINE" | cut -f2)
KEEP_HET=$(echo "$SAPIA_LINE" | cut -f3)
RENUMBER=$(echo "$SAPIA_LINE" | cut -f4)

echo "[$(date +%T)] task $SAPIA_TASK_ID: chainsel on $(wc -l <"$TASK_FILE") designs"

# `if` blocks, not `[[ ... ]] && ...`, which returns 1 under `set -e` when the flag is off.
EXTRA=()
if [[ "$KEEP_HET" == "1" ]]; then
    EXTRA+=(--keep-het)
fi
if [[ "$RENUMBER" == "1" ]]; then
    EXTRA+=(--renumber)
fi

# If the worker itself crashes (before it can record error-as-data), write a fallback
# error TSV for every design of this task that has none, so collect still sees them.
if ! "$PY" "${SAPIA_TOOL_DIR:?}/chainsel_worker.py" \
        --task-file "$TASK_FILE" \
        --out-format "$OUT_FORMAT" \
        ${EXTRA[@]+"${EXTRA[@]}"} \
        --out-dir "$OUT_DIR"; then
    while IFS=$'\t' read -r NAME _REST || [ -n "$NAME" ]; do
        [ -n "$NAME" ] || continue
        if [ ! -f "$OUT_DIR/${NAME}.tsv" ]; then
            printf 'name\tstatus\tpath\n%s\terror: worker crashed\t\n' "$NAME" \
                >"$OUT_DIR/${NAME}.tsv"
        fi
    done <"$TASK_FILE"
    exit 1
fi
