#!/bin/bash
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:30:00
#SBATCH --job-name=loopscan

# Scan, for one batch of designs per array task, the cuts around the removed hairpins of
# one ring chain. The manifest line is: sub-manifest<TAB>n_designs<TAB>chain<TAB>min_loop<TAB>
# max_loop<TAB>max_trim_left<TAB>max_trim_right<TAB>candidate<TAB>reach<TAB>min_clearance<TAB>
# max_turn<TAB>flank_ignore. The sub-manifest holds name<TAB>structure<TAB>spans<TAB>
# spans_arg<TAB>depth<TAB>span_error per design (the {expr} islands of --span already
# resolved at submit; '-' = none). The worker writes <name>.tsv per design for
# collect_loopscan.py. CPU-only; the manifest builder sets gpus_per_task = 0. The worker
# needs gemmi + numpy, so it runs under $PIPELINE_PYTHON (default `python`).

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
LS_NFIELDS=$(printf '%s' "$SAPIA_LINE" | awk -F'\t' '{print NF}')
if [ "$LS_NFIELDS" -ne 12 ]; then
    echo "FATAL: task $SAPIA_TASK_ID read a manifest line with $LS_NFIELDS field(s)," \
         "expected 12 (task_file, n_designs, chain, min_loop, max_loop, max_trim_left," \
         "max_trim_right, candidate, reach, min_clearance, max_turn, flank_ignore)." \
         "line='$SAPIA_LINE'" >&2
    exit 1
fi
LS_TASK_FILE=$(echo "$SAPIA_LINE" | cut -f1)
LS_N_DESIGNS=$(echo "$SAPIA_LINE" | cut -f2)
LS_CHAIN=$(echo "$SAPIA_LINE" | cut -f3)
LS_MIN_LOOP=$(echo "$SAPIA_LINE" | cut -f4)
LS_MAX_LOOP=$(echo "$SAPIA_LINE" | cut -f5)
LS_MAX_TRIM_LEFT=$(echo "$SAPIA_LINE" | cut -f6)
LS_MAX_TRIM_RIGHT=$(echo "$SAPIA_LINE" | cut -f7)
LS_CANDIDATE=$(echo "$SAPIA_LINE" | cut -f8)
LS_REACH=$(echo "$SAPIA_LINE" | cut -f9)
LS_MIN_CLEARANCE=$(echo "$SAPIA_LINE" | cut -f10)
LS_MAX_TURN=$(echo "$SAPIA_LINE" | cut -f11)
LS_FLANK_IGNORE=$(echo "$SAPIA_LINE" | cut -f12)

for _pair in "task_file=$LS_TASK_FILE" "n_designs=$LS_N_DESIGNS" "chain=$LS_CHAIN" \
             "min_loop=$LS_MIN_LOOP" "max_loop=$LS_MAX_LOOP" \
             "max_trim_left=$LS_MAX_TRIM_LEFT" "max_trim_right=$LS_MAX_TRIM_RIGHT" \
             "candidate=$LS_CANDIDATE" "reach=$LS_REACH" \
             "min_clearance=$LS_MIN_CLEARANCE" "max_turn=$LS_MAX_TURN" \
             "flank_ignore=$LS_FLANK_IGNORE"; do
    if [ -z "${_pair#*=}" ]; then
        echo "FATAL: task $SAPIA_TASK_ID read a malformed manifest line: " \
             "'${_pair%%=*}' is empty. line='$SAPIA_LINE'" >&2
        exit 1
    fi
done

if [ ! -s "$LS_TASK_FILE" ]; then
    echo "FATAL: task $SAPIA_TASK_ID: task file '$LS_TASK_FILE' is missing or empty." \
         "The manifest line parsed, but this container cannot see the sub-manifest." >&2
    exit 1
fi
# --- end manifest-line guard -------------------------------------------------

echo "[$(date +%T)] task $SAPIA_TASK_ID: loopscan on $LS_N_DESIGNS design(s)" \
     "(chain=$LS_CHAIN loop=$LS_MIN_LOOP..$LS_MAX_LOOP trim<=$LS_MAX_TRIM_LEFT/$LS_MAX_TRIM_RIGHT" \
     "candidate=$LS_CANDIDATE reach=$LS_REACH clearance>=$LS_MIN_CLEARANCE" \
     "turn<=$LS_MAX_TURN flank_ignore=$LS_FLANK_IGNORE)"

# The worker records per-design failures as data and still exits 0. If it crashes
# before it can, write a fallback error TSV for every design of this task that has
# none, so collect still sees them, and re-raise the exit status.
if ! "$PY" "${SAPIA_TOOL_DIR:?}/loopscan_worker.py" \
        --task-file "$LS_TASK_FILE" \
        --n-designs "$LS_N_DESIGNS" \
        --chain "$LS_CHAIN" \
        --min-loop "$LS_MIN_LOOP" \
        --max-loop "$LS_MAX_LOOP" \
        --max-trim-left "$LS_MAX_TRIM_LEFT" \
        --max-trim-right "$LS_MAX_TRIM_RIGHT" \
        --candidate "$LS_CANDIDATE" \
        --reach "$LS_REACH" \
        --min-clearance "$LS_MIN_CLEARANCE" \
        --max-turn "$LS_MAX_TURN" \
        --flank-ignore "$LS_FLANK_IGNORE" \
        --out-dir "$OUT_DIR"; then
    while IFS=$'\t' read -r LS_NAME _REST || [ -n "$LS_NAME" ]; do
        [ -n "$LS_NAME" ] || continue
        if [ ! -f "$OUT_DIR/${LS_NAME}.tsv" ]; then
            printf 'name\tstatus\n%s\terror: worker crashed\n' \
                "$LS_NAME" >"$OUT_DIR/${LS_NAME}.tsv"
        fi
    done <"$LS_TASK_FILE"
    exit 1
fi
