#!/bin/bash
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=04:00:00
#SBATCH --job-name=alascan

# One batch of designs per task; manifest line, THIRTEEN fields, none ever empty:
#   sub-manifest binder_chains target_chains if_partners repack_radius nrepeats seed
#   mutate_to minimize keep_poses input_col positions_arg expect_resname
# Sub-manifest row (seven fields): name structure positions depth expect_col
#   expect_value positions_error  (the last four may be empty).
# Rosetta is single-threaded, so one CPU per task; -c/-T/--mem override these.

set -euo pipefail

# Shared scaffolding: sets MANIFEST/OUT_DIR/SAPIA_TASK_ID/SAPIA_LINE.
source "${SAPIA_PRELUDE:?}"

# Site activation (required off Modal): $PYROSETTA_PYTHON / `python` must import pyrosetta.
sapia_activate

PY=${PYROSETTA_PYTHON:-python}

# Never name a field after a bash special (GROUPS, UID...): under `set -e` the task
# dies with empty .out and .err and no diagnostic anywhere.
field() { echo "$SAPIA_LINE" | cut -f"$1"; }
TASK_FILE=$(field 1)
BINDER_CHAINS=$(field 2)
TARGET_CHAINS=$(field 3)
IF_PARTNERS=$(field 4)
REPACK_RADIUS=$(field 5)
NREPEATS=$(field 6)
BASE_SEED=$(field 7)
MUTATE_TO=$(field 8)
MINIMIZE_MODE=$(field 9)
KEEP_POSES=$(field 10)
INPUT_COLUMN=$(field 11)
POSITIONS_ARG=$(field 12)
EXPECT_RESNAME=$(field 13)
: "${EXPECT_RESNAME:?manifest field 13 (expect_resname) is empty: re-submit with the current run_alascan.py}"

FLAGS=()
[ "$KEEP_POSES" = "1" ] && FLAGS+=(--keep-poses)

echo "[$(date +%T)] task $SAPIA_TASK_ID: alascan on $(wc -l <"$TASK_FILE") designs" \
     "(interface $IF_PARTNERS, binder $BINDER_CHAINS vs target $TARGET_CHAINS;" \
     "mutate to $MUTATE_TO; repack radius $REPACK_RADIUS A; $NREPEATS repeat(s);" \
     "minimize=$MINIMIZE_MODE; base seed $BASE_SEED; expect resname $EXPECT_RESNAME)"

# A worker crash writes a fallback error TSV per design without one; its rc is re-raised
# so the task's .exit is honest.
WORKER_RC=0
"$PY" "${SAPIA_TOOL_DIR:?}/alascan_worker.py" \
        --task-file "$TASK_FILE" \
        --binder-chains "$BINDER_CHAINS" \
        --target-chains "$TARGET_CHAINS" \
        --if-partners "$IF_PARTNERS" \
        --repack-radius "$REPACK_RADIUS" \
        --nrepeats "$NREPEATS" \
        --seed "$BASE_SEED" \
        --mutate-to "$MUTATE_TO" \
        --minimize "$MINIMIZE_MODE" \
        --expect-resname "$EXPECT_RESNAME" \
        --input-column "$INPUT_COLUMN" \
        --positions-arg "$POSITIONS_ARG" \
        ${FLAGS[@]+"${FLAGS[@]}"} \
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
