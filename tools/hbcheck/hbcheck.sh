#!/bin/bash
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:30:00
#SBATCH --job-name=hbcheck

# Ask, for one batch of designs per array task: do the designed hydrogen-bond
# networks still form in this structure, and are they still buried? The manifest line
# is: sub-manifest<TAB>binder chain<TAB>min hb dist<TAB>max hb dist<TAB>max angle<TAB>
# max sc relsasa<TAB>input column<TAB>group spec<TAB>expect spec<TAB>excluded
# resnames<TAB>expect-len column. The sub-manifest holds
# name<TAB>structure<TAB>expect len<TAB>payload per design, where '-' marks an absent
# field and '?' an unresolvable value, so NO field is ever empty and `cut` cannot
# shift. The worker writes <name>.tsv per design for collect_hbcheck.py. CPU-only; the
# worker needs gemmi + numpy, so it runs under $PIPELINE_PYTHON (default `python`).

set -euo pipefail

# Shared scaffolding: sets MANIFEST/OUT_DIR/SAPIA_TASK_ID/SAPIA_LINE.
source "${SAPIA_PRELUDE:?}"

# Site-specific activation (required off Modal) — see docs/configuration.md.
sapia_activate_workspace

PY=${PIPELINE_PYTHON:-python}

# NOTE: never name a manifest field after a bash special variable (GROUPS, UID,
# PIPESTATUS, ...) — the assignment fails with rc=1 and, under `set -e`, the task
# dies with EMPTY .out and .err. SEL_GROUPS below is exactly that trap avoided.
TASK_FILE=$(echo "$SAPIA_LINE" | cut -f1)
BINDER_CHAIN=$(echo "$SAPIA_LINE" | cut -f2)
MIN_HB_DIST=$(echo "$SAPIA_LINE" | cut -f3)
MAX_HB_DIST=$(echo "$SAPIA_LINE" | cut -f4)
MAX_ANGLE=$(echo "$SAPIA_LINE" | cut -f5)
MAX_RELSASA=$(echo "$SAPIA_LINE" | cut -f6)
INPUT_COLUMN=$(echo "$SAPIA_LINE" | cut -f7)
INPUT_COLUMN=${INPUT_COLUMN:-the input structure column}
SEL_GROUPS=$(echo "$SAPIA_LINE" | cut -f8)
EXPECT_SPEC=$(echo "$SAPIA_LINE" | cut -f9)
EXPECT_SPEC=${EXPECT_SPEC:-none}
EXCLUDE_RESNAMES=$(echo "$SAPIA_LINE" | cut -f10)
EXCLUDE_RESNAMES=${EXCLUDE_RESNAMES:-none}
EXPECT_LEN_COL=$(echo "$SAPIA_LINE" | cut -f11)
EXPECT_LEN_COL=${EXPECT_LEN_COL:-none}

echo "[$(date +%T)] task $SAPIA_TASK_ID: hbcheck on $(wc -l <"$TASK_FILE") designs" \
     "(binder=$BINDER_CHAIN groups=$SEL_GROUPS" \
     "${MIN_HB_DIST}<=dist<=$MAX_HB_DIST A, angle<=$MAX_ANGLE deg at BOTH atoms," \
     "buried at rel sc SASA <= $MAX_RELSASA; heavy-atom only, no hydrogens)"

# If the worker itself crashes before recording error-as-data, write a fallback error
# TSV for every design of this task that has none, so collect still sees them. The
# worker's return code is captured and re-raised at the end, so the task's exit status
# (the .exit file on Modal) means what it says.
WORKER_RC=0
"$PY" "${SAPIA_TOOL_DIR:?}/hbcheck_worker.py" \
        --task-file "$TASK_FILE" \
        --binder-chain "$BINDER_CHAIN" \
        --min-hb-dist "$MIN_HB_DIST" \
        --max-hb-dist "$MAX_HB_DIST" \
        --max-angle "$MAX_ANGLE" \
        --max-sc-relsasa "$MAX_RELSASA" \
        --group-spec "$SEL_GROUPS" \
        --expect-spec "$EXPECT_SPEC" \
        --exclude-resnames "$EXCLUDE_RESNAMES" \
        --expect-len-col "$EXPECT_LEN_COL" \
        --input-column "$INPUT_COLUMN" \
        --out-dir "$OUT_DIR" || WORKER_RC=$?

if [ "$WORKER_RC" -ne 0 ]; then
    while IFS=$'\t' read -r NAME _REST || [ -n "$NAME" ]; do
        [ -n "$NAME" ] || continue
        if [ ! -f "$OUT_DIR/${NAME}.tsv" ]; then
            printf 'name\tstatus\tpath\n%s\terror: worker crashed\t\n' "$NAME" \
                >"$OUT_DIR/${NAME}.tsv"
        fi
    done <"$TASK_FILE"
fi

exit "$WORKER_RC"
