# Using seqjoin

`sapia run seqjoin` builds the multi-chain sequence a predictor should fold, by putting fixed chains around each design's own sequence. It annotates the table it reads (an `update` tool), writing `seqjoin_sequence`: the `--prepend` chains, then `--copies` copies of the design's chain, then the `--append` chains, joined by `/`.

The point is that a designer gives you a binder alone. Folding that sequence tells you whether the binder folds, not whether it binds. `seqjoin` puts the target back around it so Boltz or AlphaFold3 predicts the complex.

`sapia run seqjoin --help` is the authoritative flag list; this page covers what the assembled sequence means and the two choices that decide it.

## The chains

```bash
# one target chain in front of every design
--prepend MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQ

# a target in front, another behind
--prepend MKTAYIAK... --append GSHMAS...

# a C3 target: three copies, written out
--prepend T,T,T
```

`--prepend` and `--append` are comma-separated **literal sequences**, not column names — the target does not vary per design, so it is typed once on the command line. Each must be the 20 standard uppercase one-letter codes; anything else is a submit-time error, not a bad row.

`--copies N` repeats the design's own chain N times, for a homo-oligomeric design:

```bash
--prepend T,T,T --copies 3        # 3 target chains + 3 copies of the design = 6 chains
```

At least one of `--prepend`, `--append` or `--copies > 1` is required: with none of them the output would only copy the input column. At most 26 chains in total, since predictors map chains onto letters A-Z.

**Identical chains collapse into one entity.** A predictor given `T/T/T` sees one sequence with three copies, which is what you want for a homo-oligomer — and also why `--prepend T,T` and `--copies 2` are indistinguishable downstream. Write the chains you mean the complex to have.

## Which column to join (`-i`)

The default is `proteinmpnn_sequence`, the binder monomer a ProteinMPNN run wrote. **Pass `-i` explicitly whenever the sequence came from anywhere else** — another designer, a re-collected leaf, a different label — because a default that resolves to the wrong column assembles a complex around the wrong chain and nothing downstream will say so. If the column is not in the table, the submit fails and names the sequence columns it did find.

The cell must be a single chain: a value that already carries a `/` is an error row, so a sequence that is already a complex is never silently nested inside another one.

## What lands on the row

| column | meaning |
| --- | --- |
| `seqjoin_sequence` | the assembled `/`-separated complex sequence |
| `seqjoin_chain_lens` | per-chain lengths, comma-joined, in chain order |
| `seqjoin_design_chain_index` | 0-based index of the first copy of the design's chain |
| `seqjoin_design_copies` | number of consecutive design copies (`--copies`) |

The design chains are `design_chain_index` .. `design_chain_index + design_copies - 1`. That pair is how a later step finds the binder among the chains: with `--prepend T,T,T` the design starts at index 3, so a confidence tool asked for "the binder" should be pointed at chain D, not chain A.

## How the array is distributed

The task is bash and awk — no GPU, no model, a few microseconds per design — so the cost is entirely per-task overhead. `--designs-per-task` (default 500) packs that many designs into one task, run in series, which is what keeps a 5000-row table to ten containers instead of five thousand. Lower it for more parallelism; raise `-C` to run more tasks at once.

A design whose sequence is rejected is an error row and the rest of its batch still runs.

## Example

```bash
# a binder table from proteinmpnn, folded against a C3 target
sapia run seqjoin outputs/RUN --table table2 -i proteinmpnn_sequence \
    --prepend T,T,T
sapia collect seqjoin outputs/RUN --table table2

# then fold the complex, not the binder
sapia run boltz outputs/RUN --table table2 -i seqjoin_sequence
```
