#!/bin/bash
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:30:00
#SBATCH --job-name=ringbuild

# Extend, for one batch of designs per array task, a chain "repeat | linker | repeat" cut
# out of a Cn complex into a chain of q repeats and write the whole ring (one structure
# file per design, in the reference complex's frame). The manifest line is: sub-manifest
# <TAB>n_designs<TAB>chain<TAB>ref_chains<TAB>q<TAB>tail_mode<TAB>tail_trim<TAB>asu_only
# <TAB>format<TAB>max_fit_rmsd<TAB>max_pair_dev<TAB>max_ref_rmsd<TAB>max_axis_dev<TAB>
# max_angle_dev. The sub-manifest holds name<TAB>structure<TAB>reference<TAB>width<TAB>
# skip<TAB>linker<TAB>repeat_arg<TAB>skip_arg<TAB>linker_arg<TAB>depth<TAB>error per design
# (the {expr} islands already resolved at submit; '-' = none / not given / unresolved).
# The worker writes <name>.<format> and <name>.tsv per design for collect_ringbuild.py.
# CPU-only; the manifest builder sets gpus_per_task = 0. The worker needs gemmi + numpy,
# so it runs under $PIPELINE_PYTHON (default `python`).

set -euo pipefail

# Shared scaffolding: sets MANIFEST/OUT_DIR/SAPIA_TASK_ID/SAPIA_LINE.
source "${SAPIA_PRELUDE:?}"

# Site-specific activation (required off Modal) -- see docs/configuration.md.
sapia_activate_workspace

PY=${PIPELINE_PYTHON:-python}

# --- manifest-line guard -----------------------------------------------------
# `sed -n Np` on a file that does not (yet) show N lines EXITS 0 WITH EMPTY OUTPUT, so
# a half-visible manifest reaches the worker as plausible-looking empty arguments
# (measured on rpxdock, 2026-10-02). Retry briefly, then FAIL LOUDLY.
sapia_read_manifest_line() {
    local attempt line nlines
    for attempt in 1 2 3 4 5; do
        line=$(sed -n "${SAPIA_TASK_ID}p" "$MANIFEST" || true)
        if [ -n "$line" ]; then
            printf '%s' "$line"
            return 0
        fi
        nlines=$(wc -l <"$MANIFEST" 2>/dev/null || echo "?")
        echo "[$(date +%T)] WARNING: manifest line $SAPIA_TASK_ID empty on attempt" \
             "$attempt/5 (manifest '$MANIFEST' shows $nlines lines); retrying" >&2
        sleep $((attempt * 5))
    done
    return 1
}

if [ -z "${SAPIA_LINE:-}" ]; then
    echo "[$(date +%T)] manifest line $SAPIA_TASK_ID came back EMPTY; re-reading" >&2
    SAPIA_LINE=$(sapia_read_manifest_line) || {
        echo "FATAL: task $SAPIA_TASK_ID could not read line $SAPIA_TASK_ID of" \
             "'$MANIFEST' after 5 attempts. Refusing to run with empty inputs." >&2
        exit 1
    }
fi

# NOTE: manifest-field locals are prefixed. Bash pre-sets names like GROUPS, UID and
# PIPESTATUS; assigning a command substitution to one fails with rc=1 and, under
# `set -e`, kills the task with EMPTY .out and .err.
RB_NFIELDS=$(printf '%s' "$SAPIA_LINE" | awk -F'\t' '{print NF}')
if [ "$RB_NFIELDS" -ne 14 ]; then
    echo "FATAL: task $SAPIA_TASK_ID read a manifest line with $RB_NFIELDS field(s)," \
         "expected 14 (task_file, n_designs, chain, ref_chains, q, tail_mode, tail_trim," \
         "asu_only, format, max_fit_rmsd, max_pair_dev, max_ref_rmsd, max_axis_dev," \
         "max_angle_dev). line='$SAPIA_LINE'" >&2
    exit 1
fi
RB_TASK_FILE=$(echo "$SAPIA_LINE" | cut -f1)
RB_N_DESIGNS=$(echo "$SAPIA_LINE" | cut -f2)
RB_CHAIN=$(echo "$SAPIA_LINE" | cut -f3)
RB_REF_CHAINS=$(echo "$SAPIA_LINE" | cut -f4)
RB_Q=$(echo "$SAPIA_LINE" | cut -f5)
RB_TAIL_MODE=$(echo "$SAPIA_LINE" | cut -f6)
RB_TAIL_TRIM=$(echo "$SAPIA_LINE" | cut -f7)
RB_ASU_ONLY=$(echo "$SAPIA_LINE" | cut -f8)
RB_FORMAT=$(echo "$SAPIA_LINE" | cut -f9)
RB_MAX_RMSD=$(echo "$SAPIA_LINE" | cut -f10)
RB_MAX_PAIR_DEV=$(echo "$SAPIA_LINE" | cut -f11)
RB_MAX_REF_RMSD=$(echo "$SAPIA_LINE" | cut -f12)
RB_MAX_AXIS_DEV=$(echo "$SAPIA_LINE" | cut -f13)
RB_MAX_ANGLE_DEV=$(echo "$SAPIA_LINE" | cut -f14)

for _pair in "task_file=$RB_TASK_FILE" "n_designs=$RB_N_DESIGNS" "chain=$RB_CHAIN" \
             "ref_chains=$RB_REF_CHAINS" "q=$RB_Q" "tail_mode=$RB_TAIL_MODE" \
             "tail_trim=$RB_TAIL_TRIM" "asu_only=$RB_ASU_ONLY" "format=$RB_FORMAT" \
             "max_fit_rmsd=$RB_MAX_RMSD" "max_pair_dev=$RB_MAX_PAIR_DEV" \
             "max_ref_rmsd=$RB_MAX_REF_RMSD" "max_axis_dev=$RB_MAX_AXIS_DEV" \
             "max_angle_dev=$RB_MAX_ANGLE_DEV"; do
    if [ -z "${_pair#*=}" ]; then
        echo "FATAL: task $SAPIA_TASK_ID read a malformed manifest line: " \
             "'${_pair%%=*}' is empty. line='$SAPIA_LINE'" >&2
        exit 1
    fi
done

if [ ! -s "$RB_TASK_FILE" ]; then
    echo "FATAL: task $SAPIA_TASK_ID: task file '$RB_TASK_FILE' is missing or empty." \
         "The manifest line parsed, but this container cannot see the sub-manifest." >&2
    exit 1
fi
# --- end manifest-line guard -------------------------------------------------

# `if` block, not `[ ... ] && ...`, which returns 1 under `set -e` when the flag is off.
RB_EXTRA=()
if [ "$RB_ASU_ONLY" = "1" ]; then
    RB_EXTRA+=(--asu-only)
fi

echo "[$(date +%T)] task $SAPIA_TASK_ID: ringbuild on $RB_N_DESIGNS design(s)" \
     "(chain=$RB_CHAIN ref_chains=$RB_REF_CHAINS q=$RB_Q tail=$RB_TAIL_MODE" \
     "trim=$RB_TAIL_TRIM asu_only=$RB_ASU_ONLY format=$RB_FORMAT" \
     "fit_rmsd<=$RB_MAX_RMSD pair_dev<=$RB_MAX_PAIR_DEV ref_rmsd<=$RB_MAX_REF_RMSD" \
     "axis_dev<=$RB_MAX_AXIS_DEV angle_dev<=$RB_MAX_ANGLE_DEV)"

# The worker records per-design failures as data and still exits 0. If it crashes
# before it can, write a fallback error TSV for every design of this task that has
# none, so collect still sees them, and re-raise the exit status.
if ! "$PY" "${SAPIA_TOOL_DIR:?}/ringbuild_worker.py" \
        --task-file "$RB_TASK_FILE" \
        --n-designs "$RB_N_DESIGNS" \
        --chain "$RB_CHAIN" \
        --ref-chains "$RB_REF_CHAINS" \
        --repeats-per-chain "$RB_Q" \
        --tail-mode "$RB_TAIL_MODE" \
        --tail-trim "$RB_TAIL_TRIM" \
        --format "$RB_FORMAT" \
        --max-fit-rmsd "$RB_MAX_RMSD" \
        --max-pair-dev "$RB_MAX_PAIR_DEV" \
        --max-ref-rmsd "$RB_MAX_REF_RMSD" \
        --max-axis-dev "$RB_MAX_AXIS_DEV" \
        --max-angle-dev "$RB_MAX_ANGLE_DEV" \
        ${RB_EXTRA[@]+"${RB_EXTRA[@]}"} \
        --out-dir "$OUT_DIR"; then
    while IFS=$'\t' read -r RB_NAME _REST || [ -n "$RB_NAME" ]; do
        [ -n "$RB_NAME" ] || continue
        if [ ! -f "$OUT_DIR/${RB_NAME}.tsv" ]; then
            printf 'name\tstatus\n%s\terror: worker crashed\n' \
                "$RB_NAME" >"$OUT_DIR/${RB_NAME}.tsv"
        fi
    done <"$RB_TASK_FILE"
    exit 1
fi
