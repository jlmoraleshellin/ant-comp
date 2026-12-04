#!/bin/bash
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:10:00
#SBATCH --job-name=mkcomplex

# One design's complex sequence -> <name>.tsv (name, status, sequence, chain_lens,
# design_chain_index, design_copies). Manifest line: name, design sequence, prepend, append, copies.

set -euo pipefail
source "${SAPIA_PRELUDE:?}"

# The task is plain bash and awk; this only pins the workspace venv on a compute node.
sapia_activate_workspace

NAME=$(cut -f1 <<<"$SAPIA_LINE")
echo "[$(date +%T)] task $SAPIA_TASK_ID: mkcomplex for $NAME"

# A bad design sequence is a row with status 'error: ...' (empty cells -> NA), exit 0.
awk -F'\t' -v out="$OUT_DIR/$NAME.tsv" '
function row(status, seq, lens, idx, copies) {
    print "name\tstatus\tsequence\tchain_lens\tdesign_chain_index\tdesign_copies" > out
    printf "%s\t%s\t%s\t%s\t%s\t%s\n", $1, status, seq, lens, idx, copies > out
}
{
    if (NF != 5 || $5 !~ /^[1-9][0-9]*$/ || $5 + 0 > 26) {
        row("error: malformed manifest line", "", "", "", "")
        exit
    }
    # Same alphabet as AA in run_mkcomplex.py; keep the two in step.
    if ($2 !~ /^[ACDEFGHIKLMNPQRSTVWY]+$/) {
        row("error: invalid design sequence (empty, a character outside the 20 standard one-letter codes, or a / chain break): " substr($2, 1, 40), "", "", "", "")
        exit
    }
    n = split($3, chain, ",")
    first = n
    for (i = 0; i < $5; i++) chain[++n] = $2
    m = split($4, tail, ",")
    for (i = 1; i <= m; i++) chain[++n] = tail[i]
    for (i = 1; i <= n; i++) {
        seq = (i > 1 ? seq "/" : "") chain[i]
        lens = (i > 1 ? lens "," : "") length(chain[i])
    }
    row("OK", seq, lens, first, $5 + 0)
}' <<<"$SAPIA_LINE"
