# Using AtomiUM

`sapia run atomium` designs sequences for backbones with AtomiUM, spawning a new child table. AtomiUM is a noise-conditioned, ProteinMPNN-like designer: it is trained to denoise a backbone perturbed by a known sigma, so it tolerates a rough or generated backbone instead of assuming a crystal-quality one.

**The interface is deliberately the same as [ProteinMPNN](proteinmpnn.md)'s**: the same chain and position mini-languages, the same `--symmetry` shortcut, the same `--bias-aa` and `--set` escape hatches, and the same auto-grouping onto tasks. If you know the one, you know the other, and the differences are the short list at the end of this page.

`sapia run atomium --help` is the authoritative flag list. The grammar for chains and positions is shared with every other tool and lives in **[Chains and positions](../chains-and-positions.md)**.

## Noise level (`--model-noise`)

The one flag ProteinMPNN has no analogue for, and the first one to think about:

```bash
--model-noise n05       # default: trained to denoise 0.5 A of backbone noise
--model-noise n00       # 0.0 A: trust the input geometry as given
--model-noise n07       # 0.7 A: tolerate a rough backbone
```

`n00` .. `n07` are sigmas in Angstrom (`n01` = 0.1 A), plus the `n05_v2` retrain. Higher noise tolerates a rougher backbone; lower trusts the input geometry more. The value selects a weights file, so an unknown one is rejected at submit time rather than after a GPU container has started.

## Chains and positions

Identical to ProteinMPNN:

```bash
--chains-to-design A:C,E                    # -> "A B C E"
--fixed-positions 9:23/10,11,18:20,22       # keep these FIXED (not redesigned)
--tied-positions  1:8/1:8                    # TIE across chains
--fixed-positions 24:{hairpin_length-1}/…   # arithmetic + a lineage column
```

`/` breaks chains, with one group per designed chain mapping one-to-one onto `--chains-to-design` in order; `,` separates fragments; `start:end` is inclusive; `{...}` islands resolve a table column up the lineage. Positions are 1-indexed within each **parsed** chain — chains are renumbered 1..L, so this is not original PDB numbering.

`--symmetry auto|N` is the same homo-oligomer convenience: it ties all chains, and lets a single `--fixed-positions` group describe one asymmetric unit, broadcast across the designed chains. Mutually exclusive with `--tied-positions`.

## Sampling

```bash
--num-seq-per-target 8        # sequences per design, per temperature
--sampling-temp '0.1 0.2'     # a full set at EACH temperature
--seed 37                     # 0 means a random seed per task
```

`--sampling-temp` takes **one or more** space-separated temperatures, and AtomiUM generates a full `--num-seq-per-target` set at each: two temperatures and `--num-seq-per-target 8` is 16 sequences per design, not 8. This is the one sampling knob that differs in shape from ProteinMPNN's.

`--bias-aa "D:1.39 E:1.39"` applies a **global** composition bias, and `--set` forwards a raw flag to `atomium.py` verbatim (repeatable); tokens are split on whitespace, so a value containing a space cannot go through it.

## How the array is distributed

The same scheme as ProteinMPNN. Designs with an identical `(chains, fixed_positions, tie_mode, tied_positions)` signature are **auto-grouped** and share one batched `atomium.py` call with the model loaded once; groups are then bin-packed onto tasks of at most `--designs-per-task` designs (default 10), run sequentially on the task's GPU.

The model-load cost is paid per group, not per design. Because positions resolve per design through the lineage, two designs share a batch only when their *resolved* parameters match. Lower `--designs-per-task` for more parallelism, raise it for fewer tasks.

## What lands on the rows

One child row per sampled sequence, named `<parent>_a<i>`:

| column | meaning |
| --- | --- |
| `atomium_sequence` | the designed sequence — the designed chains only, joined by `/` |
| `atomium_sample`, `atomium_temperature` | which draw this row is |
| `atomium_seq_rec` | similarity to the INPUT sequence, **not** a quality score |
| `atomium_designed_chain`, `atomium_n_designed_chains`, `atomium_designed_length` | which chain(s) the designer was free to change |
| `atomium_n_designed_segments`, `atomium_seg<k>_start` / `_end` | 1-based inclusive runs of not-fixed positions along the designed chain |
| `atomium_designed_positions_error` | why the three rows above are NA, when they are |

There is **no score column**. AtomiUM reports no per-sequence confidence, and `seq_rec` is recovery against the input, so a high value means the design stayed close to what it was given, not that it is good. Confidence comes from a predictor step afterwards.

The `seg<k>_*` columns exist so a later step can pin what this one designed: they are plain integers a `{expr}` island can consume, for example to build a `--fixed-positions` for the loops only. `k` runs 1..n and no further, so a design with fewer segments simply has no cell for a higher `k`.

**`atomium_sequence` is the designed chains alone**, not the complex. To fold the complex, put the target back with [`seqjoin`](seqjoin.md) first.

## Differences from ProteinMPNN

- `--model-noise` picks the weights; there is no ProteinMPNN equivalent.
- `--sampling-temp` takes several temperatures, each giving a full `--num-seq-per-target` set.
- No `--batch-size`: upstream's flag only chunks, and is live or dead depending on the pinned commit.
- No `--ca_only`, `--use_soluble_model`, `--save_score` or `--save_probs`.
- No `score` or `global_score` column, and `seq_rec` replaces ProteinMPNN's `seq_recovery`.
- `--seed 0` means a random seed, rather than seed zero.

## Example

```bash
# design 8 sequences per backbone on a rough generated backbone, larger tasks
sapia run atomium outputs/RUN --table table1 -i rfdiffusion3_path \
    --table-label atomium --model-noise n05 --num-seq-per-target 8 \
    --designs-per-task 20
sapia collect atomium outputs/RUN --table table2_atomium
```
