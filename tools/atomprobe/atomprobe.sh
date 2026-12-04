#!/bin/bash
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
#SBATCH --time=00:30:00
#SBATCH --job-name=atomprobe

# One array task = one batch of designs. The manifest line points at a sub-manifest
# (name<TAB>input structure<TAB>reference structure per design; an empty structure field is
# turned into an error row by the worker). The worker writes <name>.tsv and <name>_atoms.tsv
# per design for collect_atomprobe.py. CPU only; needs gemmi + numpy under $PIPELINE_PYTHON.

set -euo pipefail

source "${SAPIA_PRELUDE:?}"

sapia_activate_workspace

PY=${PIPELINE_PYTHON:-python}

# Never name a manifest field after a bash special variable (GROUPS, UID, ...): the assignment
# fails and, under `set -e`, the task dies with empty .out and .err.
TASK_FILE=$(echo "$SAPIA_LINE" | cut -f1)
FIT_CHAINS=$(echo "$SAPIA_LINE" | cut -f2)
SEL_GROUPS=$(echo "$SAPIA_LINE" | cut -f3)
SEL_CONTACT=$(echo "$SAPIA_LINE" | cut -f4)
BINDER_CHAIN=$(echo "$SAPIA_LINE" | cut -f5)
CONTACT_CUTOFF=$(echo "$SAPIA_LINE" | cut -f6)
POLAR_CUTOFF=$(echo "$SAPIA_LINE" | cut -f7)
MIN_FIT_CA=$(echo "$SAPIA_LINE" | cut -f8)
INPUT_COLUMN=$(echo "$SAPIA_LINE" | cut -f9)
REF_COLUMN=$(echo "$SAPIA_LINE" | cut -f10)

echo "[$(date +%T)] task $SAPIA_TASK_ID: atomprobe on $(wc -l <"$TASK_FILE") designs"

# The return code is captured and re-raised: the .exit file is the only completion signal on
# Modal, so it has to say whether the worker crashed.
WORKER_RC=0
"$PY" "${SAPIA_TOOL_DIR:?}/atomprobe_worker.py" \
        --task-file "$TASK_FILE" \
        --fit-chains "$FIT_CHAINS" \
        --groups "$SEL_GROUPS" \
        --contact-groups "$SEL_CONTACT" \
        --binder-chain "$BINDER_CHAIN" \
        --contact-cutoff "$CONTACT_CUTOFF" \
        --polar-cutoff "$POLAR_CUTOFF" \
        --min-fit-ca "$MIN_FIT_CA" \
        --input-column "$INPUT_COLUMN" \
        --ref-column "$REF_COLUMN" \
        --out-dir "$OUT_DIR" || WORKER_RC=$?

# A crashed worker leaves some designs without a result: give each an error row so collect sees it.
if [ "$WORKER_RC" -ne 0 ]; then
    while IFS=$'\t' read -r NAME _INPUT _REF || [ -n "$NAME" ]; do
        [ -n "$NAME" ] || continue
        if [ ! -f "$OUT_DIR/${NAME}.tsv" ]; then
            printf 'name\tstatus\tpath\n%s\terror: worker crashed\t\n' "$NAME" >"$OUT_DIR/${NAME}.tsv"
        fi
    done <"$TASK_FILE"
fi

exit "$WORKER_RC"
