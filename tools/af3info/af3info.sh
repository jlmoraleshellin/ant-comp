#!/bin/bash
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
#SBATCH --time=00:30:00
#SBATCH --job-name=af3info

# One batch per task; line: sub-manifest binder target ipsae_pae_cutoff input_col seq_col designed_chain designed_prefix region_chain region_names low_plddt low_plddt_trim
# (binder..seq_col empty = no binder block, designed_* empty = no designed block, region_* empty = no regions, low_plddt empty = no count, low_plddt_trim empty = 0)

set -euo pipefail

# Shared scaffolding: sets MANIFEST/OUT_DIR/SAPIA_TASK_ID/SAPIA_LINE.
source "${SAPIA_PRELUDE:?}"

# Site-specific activation (required off Modal) — see docs/configuration.md.
sapia_activate_workspace

PY=${PIPELINE_PYTHON:-python}

# Never name a field after a bash special (GROUPS, UID...): under `set -e` the task dies with empty .out.
TASK_FILE=$(echo "$SAPIA_LINE" | cut -f1)
BINDER_CHAINS=$(echo "$SAPIA_LINE" | cut -f2)
TARGET_CHAINS=$(echo "$SAPIA_LINE" | cut -f3)
IPSAE_PAE_CUTOFF=$(echo "$SAPIA_LINE" | cut -f4)
INPUT_COLUMN=$(echo "$SAPIA_LINE" | cut -f5)
INPUT_COLUMN=${INPUT_COLUMN:-the input structure column}
SEQ_COLUMN=$(echo "$SAPIA_LINE" | cut -f6)
DESIGNED_CHAIN=$(echo "$SAPIA_LINE" | cut -f7)
DESIGNED_PREFIX=$(echo "$SAPIA_LINE" | cut -f8)
REGION_CHAIN=$(echo "$SAPIA_LINE" | cut -f9)
REGION_NAMES=$(echo "$SAPIA_LINE" | cut -f10)
LOW_PLDDT=$(echo "$SAPIA_LINE" | cut -f11)
LOW_PLDDT_TRIM=$(echo "$SAPIA_LINE" | cut -f12)

BLOCK_ARGS=()
if [ -n "$BINDER_CHAINS" ]; then
    BLOCK_ARGS+=(--binder-chains "$BINDER_CHAINS" --target-chains "$TARGET_CHAINS" \
                 --ipsae-pae-cutoff "${IPSAE_PAE_CUTOFF:?manifest field 4 (ipSAE PAE cutoff) is empty}")
    if [ -n "$SEQ_COLUMN" ]; then
        BLOCK_ARGS+=(--sequence-column "$SEQ_COLUMN")
    fi
fi
if [ -n "$DESIGNED_CHAIN" ]; then
    BLOCK_ARGS+=(--designed-chain "$DESIGNED_CHAIN" --designed-prefix "$DESIGNED_PREFIX")
fi
if [ -n "$REGION_CHAIN" ]; then
    BLOCK_ARGS+=(--region-chain "$REGION_CHAIN" --region-names "$REGION_NAMES")
fi
if [ -n "$LOW_PLDDT" ]; then
    BLOCK_ARGS+=(--low-plddt "$LOW_PLDDT")
    if [ -n "$LOW_PLDDT_TRIM" ]; then
        BLOCK_ARGS+=(--low-plddt-trim "$LOW_PLDDT_TRIM")
    fi
fi

echo "[$(date +%T)] task $SAPIA_TASK_ID: af3info on $(wc -l <"$TASK_FILE") designs" \
     "(binder=${BINDER_CHAINS:-none} target=${TARGET_CHAINS:-none} designed=${DESIGNED_CHAIN:-none} regions=${REGION_NAMES:-none} low_plddt=${LOW_PLDDT:-none} trim=${LOW_PLDDT_TRIM:-none})"

# A worker crash writes a fallback error TSV per design without one; its rc is re-raised so .exit is honest.
WORKER_RC=0
"$PY" "${SAPIA_TOOL_DIR:?}/af3info_worker.py" \
        --task-file "$TASK_FILE" \
        --input-column "$INPUT_COLUMN" \
        --out-dir "$OUT_DIR" \
        ${BLOCK_ARGS[@]+"${BLOCK_ARGS[@]}"} || WORKER_RC=$?

if [ "$WORKER_RC" -ne 0 ]; then
    while IFS=$'\t' read -r NAME _SRC || [ -n "$NAME" ]; do
        [ -n "$NAME" ] || continue
        if [ ! -f "$OUT_DIR/${NAME}.tsv" ]; then
            printf 'name\tstatus\tpath\n%s\terror: worker crashed\t\n' "$NAME" \
                >"$OUT_DIR/${NAME}.tsv"
        fi
    done <"$TASK_FILE"
fi

exit "$WORKER_RC"
