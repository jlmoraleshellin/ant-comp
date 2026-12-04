#!/bin/bash
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:30:00
#SBATCH --job-name=outerpick

# Pick, for one batch of designs per array task, the residue of one protomer of a Cn
# assembly that lies farthest from the fitted symmetry axis, inside a region. The
# manifest line is: sub-manifest<TAB>n_designs<TAB>chain<TAB>n_hotspots<TAB>min_sep<TAB>
# max_fit_rmsd<TAB>max_axis_dev<TAB>max_angle_dev<TAB>region_frame. The sub-manifest
# holds name<TAB>structure<TAB>region<TAB>region_arg<TAB>depth<TAB>region_error per
# design (the {expr} islands of --region already resolved at submit; '-' = none). The worker writes <name>.tsv per design for collect_outerpick.py.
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
OP_NFIELDS=$(printf '%s' "$SAPIA_LINE" | awk -F'\t' '{print NF}')
if [ "$OP_NFIELDS" -ne 9 ]; then
    echo "FATAL: task $SAPIA_TASK_ID read a manifest line with $OP_NFIELDS field(s)," \
         "expected 9 (task_file, n_designs, chain, n_hotspots, min_sep," \
         "max_fit_rmsd, max_axis_dev, max_angle_dev, region_frame). line='$SAPIA_LINE'" >&2
    exit 1
fi
OP_TASK_FILE=$(echo "$SAPIA_LINE" | cut -f1)
OP_N_DESIGNS=$(echo "$SAPIA_LINE" | cut -f2)
OP_CHAIN=$(echo "$SAPIA_LINE" | cut -f3)
OP_N_HOTSPOTS=$(echo "$SAPIA_LINE" | cut -f4)
OP_MIN_SEP=$(echo "$SAPIA_LINE" | cut -f5)
OP_MAX_RMSD=$(echo "$SAPIA_LINE" | cut -f6)
OP_MAX_AXIS_DEV=$(echo "$SAPIA_LINE" | cut -f7)
OP_MAX_ANGLE_DEV=$(echo "$SAPIA_LINE" | cut -f8)
OP_REGION_FRAME=$(echo "$SAPIA_LINE" | cut -f9)

for _pair in "task_file=$OP_TASK_FILE" "n_designs=$OP_N_DESIGNS" "chain=$OP_CHAIN" \
             "n_hotspots=$OP_N_HOTSPOTS" "min_sep=$OP_MIN_SEP" \
             "max_fit_rmsd=$OP_MAX_RMSD" "max_axis_dev=$OP_MAX_AXIS_DEV" \
             "max_angle_dev=$OP_MAX_ANGLE_DEV" "region_frame=$OP_REGION_FRAME"; do
    if [ -z "${_pair#*=}" ]; then
        echo "FATAL: task $SAPIA_TASK_ID read a malformed manifest line: " \
             "'${_pair%%=*}' is empty. line='$SAPIA_LINE'" >&2
        exit 1
    fi
done

if [ ! -s "$OP_TASK_FILE" ]; then
    echo "FATAL: task $SAPIA_TASK_ID: task file '$OP_TASK_FILE' is missing or empty." \
         "The manifest line parsed, but this container cannot see the sub-manifest." >&2
    exit 1
fi
# --- end manifest-line guard -------------------------------------------------

echo "[$(date +%T)] task $SAPIA_TASK_ID: outerpick on $OP_N_DESIGNS design(s)" \
     "(chain=$OP_CHAIN n_hotspots=$OP_N_HOTSPOTS min_sep=$OP_MIN_SEP" \
     "fit_rmsd<=$OP_MAX_RMSD axis_dev<=$OP_MAX_AXIS_DEV angle_dev<=$OP_MAX_ANGLE_DEV" \
     "region_frame=$OP_REGION_FRAME)"

# The worker records per-design failures as data and still exits 0. If it crashes
# before it can, write a fallback error TSV for every design of this task that has
# none, so collect still sees them, and re-raise the exit status.
if ! "$PY" "${SAPIA_TOOL_DIR:?}/outerpick_worker.py" \
        --task-file "$OP_TASK_FILE" \
        --n-designs "$OP_N_DESIGNS" \
        --chain "$OP_CHAIN" \
        --n-hotspots "$OP_N_HOTSPOTS" \
        --min-sep "$OP_MIN_SEP" \
        --max-fit-rmsd "$OP_MAX_RMSD" \
        --max-axis-dev "$OP_MAX_AXIS_DEV" \
        --max-angle-dev "$OP_MAX_ANGLE_DEV" \
        --region-frame "$OP_REGION_FRAME" \
        --out-dir "$OUT_DIR"; then
    while IFS=$'\t' read -r OP_NAME _REST || [ -n "$OP_NAME" ]; do
        [ -n "$OP_NAME" ] || continue
        if [ ! -f "$OUT_DIR/${OP_NAME}.tsv" ]; then
            printf 'name\tstatus\n%s\terror: worker crashed\n' \
                "$OP_NAME" >"$OUT_DIR/${OP_NAME}.tsv"
        fi
    done <"$OP_TASK_FILE"
    exit 1
fi
