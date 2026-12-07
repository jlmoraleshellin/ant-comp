#!/bin/bash
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:30:00
#SBATCH --job-name=seqjoin

# Assemble one batch of complex sequences per array task. The manifest line points at a
# sub-manifest (name<TAB>design sequence per design) and carries prepend, append, copies;
# each design gets $OUT_DIR/<name>.tsv (name, status, sequence, chain_lens,
# design_chain_index, design_copies) for collect_seqjoin.py.

set -euo pipefail
source "${SAPIA_PRELUDE:?}"

# The task is plain bash and awk; this only pins the workspace venv on a compute node.
sapia_activate_workspace

TASK_FILE=$(cut -f1 <<<"$SAPIA_LINE")
PREPEND=$(cut -f2 <<<"$SAPIA_LINE")
APPEND=$(cut -f3 <<<"$SAPIA_LINE")
COPIES=$(cut -f4 <<<"$SAPIA_LINE")

echo "[$(date +%T)] task $SAPIA_TASK_ID: seqjoin on $(wc -l <"$TASK_FILE") designs"

# A bad design sequence is one row with status 'error: ...' (empty cells -> NA) and the
# rest of the batch still runs. Only a malformed sub-manifest or bad flags abort.
if ! awk -F'\t' -v od="$OUT_DIR" -v pre="$PREPEND" -v app="$APPEND" -v cp="$COPIES" '
function row(status, seq, lens, idx, copies,   out) {
    out = od "/" $1 ".tsv"
    print "name\tstatus\tsequence\tchain_lens\tdesign_chain_index\tdesign_copies" > out
    printf "%s\t%s\t%s\t%s\t%s\t%s\n", $1, status, seq, lens, idx, copies > out
    # One open handle per design would hit the descriptor limit on a wide task.
    close(out)
}
BEGIN { badcp = (cp !~ /^[1-9][0-9]*$/ || cp + 0 > 26) }
{
    # Without a name there is no design to blame, so that alone aborts the task.
    if ($1 == "") {
        print "FATAL: sub-manifest line " NR " has no design name" > "/dev/stderr"
        exit 1
    }
    # A bad copies field is task-wide, a bad field count is one design; both stay data.
    if (badcp || NF != 2) {
        row("error: malformed manifest line", "", "", "", "")
        next
    }
    # Same alphabet as AA in run_seqjoin.py; keep the two in step.
    if ($2 !~ /^[ACDEFGHIKLMNPQRSTVWY]+$/) {
        row("error: invalid design sequence (empty, a character outside the 20 standard one-letter codes, or a / chain break): " substr($2, 1, 40), "", "", "", "")
        next
    }
    # split() clears its array, but these accumulators must be reset per design.
    seq = ""
    lens = ""
    n = split(pre, chain, ",")
    first = n
    for (i = 0; i < cp; i++) chain[++n] = $2
    m = split(app, tail, ",")
    for (i = 1; i <= m; i++) chain[++n] = tail[i]
    for (i = 1; i <= n; i++) {
        seq = (i > 1 ? seq "/" : "") chain[i]
        lens = (i > 1 ? lens "," : "") length(chain[i])
    }
    row("OK", seq, lens, first, cp + 0)
}' "$TASK_FILE"; then
    # awk died before recording error-as-data: leave every unwritten design an error row.
    while IFS=$'\t' read -r NAME _SEQ || [ -n "$NAME" ]; do
        [ -n "$NAME" ] || continue
        if [ ! -f "$OUT_DIR/${NAME}.tsv" ]; then
            printf 'name\tstatus\tsequence\tchain_lens\tdesign_chain_index\tdesign_copies\n' \
                >"$OUT_DIR/${NAME}.tsv"
            printf '%s\terror: worker crashed\t\t\t\t\n' "$NAME" >>"$OUT_DIR/${NAME}.tsv"
        fi
    done <"$TASK_FILE"
    exit 1
fi
