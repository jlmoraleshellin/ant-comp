#!/bin/bash
#SBATCH --job-name=rfd4proteina
#SBATCH --time=04:00:00
#SBATCH --nodes=1
#SBATCH --gpus=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G

# One task = one `rfd4-generate` run over the design keys in manifest field 2.
#
# No gen_njobs/job_id: upstream derives `seed + job_id`, so a fixed seed with job_id
# unset gives every task identical designs. The submitter assigns explicit per-task
# seeds instead.
#
# -u but NOT -e: this script must reach its own file accounting even when
# rfd4-generate fails, so a failure is counted and visible rather than a task that
# dies with nothing to collect.
set -uo pipefail

source "${SAPIA_PRELUDE:?}"
sapia_activate

# RFD4_ prefix: a plain assignment to one of bash's special variables fails silently
# under set -e, with empty .out and .err and no diagnostic anywhere.
RFD4_GROUP=$(printf '%s' "$SAPIA_LINE" | cut -f1)
RFD4_KEYS=$(printf '%s' "$SAPIA_LINE" | cut -f2)
RFD4_TASK=$(printf '%s' "$SAPIA_LINE" | cut -f3)
RFD4_REPS=$(printf '%s' "$SAPIA_LINE" | cut -f4)
RFD4_SEED=$(printf '%s' "$SAPIA_LINE" | cut -f5)
RFD4_SPEC=$(printf '%s' "$SAPIA_LINE" | cut -f6)
RFD4_ROOT=$(printf '%s' "$SAPIA_LINE" | cut -f7)
RFD4_OVERRIDES=$(printf '%s' "$SAPIA_LINE" | cut -f8)
RFD4_EXPECTED=$(printf '%s' "$SAPIA_LINE" | cut -f9)

: "${RFD4_GROUP:?manifest field 1 (group) is empty}"
: "${RFD4_KEYS:?manifest field 2 (design keys) is empty}"
: "${RFD4_ROOT:?manifest field 7 (task root) is empty}"
: "${RFD4_EXPECTED:?manifest field 9 (expected design count) is empty}"

RFD4_BIN=${RFD4PROTEINA_BIN:-rfd4-generate}
RFD4_OUT="$RFD4_ROOT/out"
RFD4_GPUMEM_FILE="$RFD4_ROOT/gpu_mem.txt"

echo "[$(date +%T)] task $SAPIA_TASK_ID: rfd4-generate '$RFD4_GROUP'"
echo "  design keys: $RFD4_KEYS (shard $RFD4_TASK)"
echo "  replicates:  $RFD4_REPS per key, $RFD4_EXPECTED design(s) expected"
echo "  seed:        $RFD4_SEED"
echo "  spec:        $RFD4_SPEC"
echo "  out_dir:     $RFD4_OUT"
echo "  overrides:   ${RFD4_OVERRIDES:-(none)}"

# A --force rerun keeps the leaf's directory, so a stale *_generated.cif from a longer
# previous run would be counted and collected as if this run had produced it.
rm -rf "$RFD4_OUT" "$RFD4_GPUMEM_FILE" "$RFD4_ROOT/hydra_outputs"
mkdir -p "$RFD4_OUT"

# generate.py exits 0 without generating anything when `<out_dir>/../results_*.csv`
# exists. Nothing in rfproteina writes it, but clearing it removes an exit-0 no-op.
find "$RFD4_ROOT" -maxdepth 1 -name 'results_*.csv' -print -delete 2>/dev/null || true

# hydra.run.dir is ./hydra_outputs and generate.py's load_dotenv() reads the cwd, so
# run from this task's own directory rather than the submit dir.
cd "$RFD4_ROOT" || exit 1

export HYDRA_FULL_ERROR=1
export PYTORCH_CUDA_ALLOC_CONF=${PYTORCH_CUDA_ALLOC_CONF:-expandable_segments:True}

# Sets RFD4_POLL_PID; the caller kills it after rfd4-generate returns.
start_gpu_memory_poll() {
    command -v nvidia-smi > /dev/null 2>&1 || return 0
    (
        while :; do
            nvidia-smi --query-gpu=memory.used --format=csv,noheader,nounits 2>/dev/null \
                | sort -n | tail -1 >> "$RFD4_GPUMEM_FILE"
            sleep 10
        done
    ) &
    RFD4_POLL_PID=$!
}

RFD4_POLL_PID=""
start_gpu_memory_poll

# $RFD4_OVERRIDES must word-split into separate argv entries, but must NOT glob: an
# ordinary override like `compile_lengths=[128,256]` is a bracket pattern the shell
# would replace with a matching filename before rfd4-generate saw it.
set -f

RFD4_T0=$(date +%s)

"$RFD4_BIN" \
    inputs="$RFD4_SPEC" \
    out_dir="$RFD4_OUT" \
    subset_to_examples="[$RFD4_KEYS]" \
    num_replicates="$RFD4_REPS" \
    seed="$RFD4_SEED" \
    $RFD4_OVERRIDES
RFD4_RC=$?

set +f

RFD4_WALL=$(( $(date +%s) - RFD4_T0 ))
[ -n "$RFD4_POLL_PID" ] && kill "$RFD4_POLL_PID" 2> /dev/null

RFD4_GPUMEM=0
if [ -s "$RFD4_GPUMEM_FILE" ]; then
    RFD4_GPUMEM=$(sort -n "$RFD4_GPUMEM_FILE" | tail -1)
fi

count_generated() {
    find "$RFD4_OUT/inference_samples" -mindepth 2 -maxdepth 2 \
        -name "*_generated.cif$1" 2> /dev/null | wc -l | tr -d ' '
}

# Upstream logs a failed CIF write as a warning and still exits 0, so the exit code is
# not proof that anything was written. Count the files.
RFD4_FOUND=$(count_generated "")
RFD4_COMPRESSED=$(count_generated ".zst")

echo "[$(date +%T)] task $SAPIA_TASK_ID: rfd4-generate rc=$RFD4_RC"
echo "  wall:        ${RFD4_WALL}s"
echo "  peak gpu:    ${RFD4_GPUMEM} MiB (10 s poll, whole device)"
echo "  expected:    $RFD4_EXPECTED generated cif(s)"
echo "  found:       $RFD4_FOUND"
if [ "$RFD4_COMPRESSED" -gt 0 ]; then
    echo "  WARNING: $RFD4_COMPRESSED *_generated.cif.zst present. compress_outputs was"
    echo "           overridden; the collector reads plain .cif only and will not see them."
fi

if [ "$RFD4_RC" -ne 0 ]; then
    echo "ERROR: rfd4-generate exited $RFD4_RC" >&2
    exit "$RFD4_RC"
fi
if [ "$RFD4_FOUND" -eq 0 ]; then
    echo "ERROR: rfd4-generate exited 0 but wrote no *_generated.cif under" >&2
    echo "       $RFD4_OUT/inference_samples. A failed CIF write is warning-only" >&2
    echo "       upstream, so read the log above for 'failed to save CIF'." >&2
    exit 1
fi
if [ "$RFD4_FOUND" -ne "$RFD4_EXPECTED" ]; then
    echo "ERROR: expected $RFD4_EXPECTED generated cif(s), found $RFD4_FOUND" >&2
    echo "       (a partial task still collects what it wrote; the missing designs" >&2
    echo "        become error rows at collect time.)" >&2
    exit 1
fi
