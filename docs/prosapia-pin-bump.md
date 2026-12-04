# The prosapia pin bump of 2026-12-04

ant-comp moved from `prosapia 0.1.0.post56.dev0+08b84ba` to `0.1.0.post118.dev0+e8ba021` — 62 commits, **five** breaking changes to the tool-facing contract. This file records what changed and what was done, so a later reader can tell a deliberate rewrite from a bug.

It was a flag day: the old and new contracts are mutually exclusive in three places, so every change below landed with the pin, not before it.

| | old (`08b84ba`) | new (`e8ba021`) |
| --- | --- | --- |
| activation | prelude sources `.env`; `sapia_activate VAR` reads `$VAR` | no `.env`; `sapia_activate` reads `$SAPIA_ACTIVATE`, set from `prosapia.toml`; new `sapia_activate_workspace` needs no config |
| Modal volumes | `def volumes()` called; `VOLUMES` ignored | `VOLUMES` dict read; a surviving `volumes` attribute **raises** |
| volume helper | `get_named_volume(env_var, default)` | **removed** — importing it is an `ImportError` at tool-discovery time, which breaks every `sapia` command |
| `-l` / `--dir-label` | on every tool | **update tools only**, on `run` *and* `collect`; create tools get `--table-label` |
| tools dir | `$PROSAPIA_TOOLS_DIR` | **removed** — `[core] tools_dir` in `prosapia.toml` |

## What the config now looks like

`prosapia.toml` at the repo root replaces every prosapia key that was in `.env`. `.env` keeps exactly three values (`SAPIA_VIB_HOST`, `SAPIA_VIB_WORKSPACE`, `SAPIA_VIB_ACCOUNT`) and is now read only by `scripts/vib.sh`. Nothing reads both files.

Two things are worth knowing about it:

- **Paths resolve against the config file, not the cwd.** That is why `${SAPIA_VIB_WORKSPACE}` interpolation disappeared: the workspace copy of `prosapia.toml` resolves its own relative paths.
- **`[modal.volumes]` is keyed by the tool's DEFAULT volume name**, not by an env var: `sapia-rfd3-checkpoints = "rfd3-checkpoints"`. A tool whose default you already use needs no entry, which is why only three renames survived out of the five `.env` had.

**`prosapia.toml` is in the `scripts/vib.sh` rsync allowlist.** It has to be: `sapia` on the login node reads `./prosapia.toml`, and a workspace without it loses every `[activation]` entry and every volume rename.

## Activation: 21 tools stopped needing any

The real simplification. `sapia_activate_workspace` runs a task in the env `sapia` was submitted from — the workspace venv on vib, the image on Modal — so a pure-Python tool needs **no `[activation]` entry and no script on the cluster**.

Of 33 project tools, **21 took it**: af3conf, af3info, atomprobe, boltzconf, chainsel, designscore, dimerfit, epitope, hbcheck, hbgraft, hisbond, ifacegeom, linkpath, loopscan, mkcomplex, mutate, outerpick, pointmut, rankjoin, ringbuild, ringfit. Nine of those had a `.env` entry pointing at `activation/vib/prosapia_python.sh`; the other twelve had none at all and **died at activation on vib before this bump** — they are now runnable there for the first time.

The remaining **12 wrap cluster-installed software** and keep bare `sapia_activate` plus an `[activation]` entry: alascan, atomium, atomiumph, bindcraft2, cms, dockq, hbdesigner, laproteina, propka, protonpottsmpnn, rfd4proteina, rpxdock. (Only six of those have an entry today; the other six were never ported to vib and stay Modal-only, listed commented-out in `prosapia.toml`.)

`activation/vib/prosapia_python.sh` is now dead. It is kept as a tombstone that warns on stderr, so an older run_dir's logs still explain themselves; it is safe to delete.

Two name changes came with the move: `SAPIA_ACTIVATE_SYMMDEF` → `make_symmdef` (the key is the TOOL NAME), and `SAPIA_ACTIVATE_ALIGN_SYMM_AXIS` → dropped, because upstream's `align_symm_axis` is itself a workspace tool now.

## `volumes()` → `VOLUMES`

Four tools each had the dead import at module top level, so on the new pin they failed during tool discovery — breaking every `sapia` command, not just those four. All four are now plain declarations:

| tool | declaration |
| --- | --- |
| `bindcraft2` | `VOLUMES = {CACHE_DIR: "bindcraft-cache"}` |
| `laproteina` | `VOLUMES = {CKPT_DIR: "lpc-checkpoints", ASSETS_DIR: "lpc-assets"}` |
| `rfd4proteina` | `VOLUMES = {HF_CACHE_DIR: "sapia-rfd4proteina-hf"}` |
| `rpxdock` | `VOLUMES = {HSCORE_DIR: "rpxdock-hscore"}` |

`scripts/rpxdock_pickle/gen_pickles.py` called `mi.volumes()` and was fixed with them; it builds its Volumes from `VOLUMES` directly and no longer loads `.env`.

## Create tools lost `-l`: a behaviour change, not a rename

**13 create tools**, not the 10 first counted — the bundled `proteinmpnn`, `rfdiffusion` and `rfdiffusion3` are affected too: atomium, atomiumph, bindcraft2, hbdesigner, hbgraft, laproteina, pointmut, proteinmpnn, protonpottsmpnn, rfd4proteina, rfdiffusion, rfdiffusion3, rpxdock.

`-l` is **rejected by argparse** on both `run` and `collect`, and a create tool's `dir_label` is forced to `""`. So its leaf is always the bare tool name and **its columns are always `<tool>_*`**. `rpxdock_verification_score` cannot exist any more.

That is the part that is not a rename. `-l` used to put two variants side by side *in one table* under different column names; `--table-label` puts them in *different tables* under identical column names. Two create runs that are not given distinct `--table-label`s now land on the same rows of the same table and the second **silently overwrites** the first.

Documentation corrected for it: the `prosapia` workflow skill (the leaf rule, the flag table, the Labels section), the `rpxdock`, `rfd4proteina`, `bindcraft2`, `hbdesigner`, `hbgraft` and `atomiumph` skills, and the `vib-worker` / `modal-worker` agents. Three tools also told the user to use the dead flag in their own output, and were fixed: two `run_atomiumph.py` error messages and the `--stage` help in `collect_bindcraft2.py`. `--reuse-campaigns TABLE[:LABEL]` keeps parsing `:LABEL` so pre-bump run_dirs still resolve, with its help text saying so.

## What was verified

- All 44 tools (33 project + 11 bundled) discover with no import error; `run --help` and `collect --help` parse for every project tool.
- The prelude's three paths, run in a stripped environment (`env -i`) exactly as an executor calls them: `sapia_activate_workspace` resolves `python` to the workspace venv with gemmi and numpy importable; bare `sapia_activate` sources the script `$SAPIA_ACTIVATE` names; with no entry it fails with `sapia: set [activation] <tool> in your prosapia config`; both are no-ops under `SAPIA_SCHEDULER=modal`.
- A full local-executor `run` + `collect` of `mkcomplex` (update, workspace activation) wrote correct `mkcomplex_*` columns onto a two-row imported table.
- A local `pointmut` run (create) confirmed the new label contract end to end: `-l v1` is rejected with `unrecognized arguments`, `--table-label v1` minted `table1_v1` with leaf dir `table1_v1/pointmut/` and bare `pointmut_*` columns.

**Not verified:** anything on vib or Modal. No cluster run and no Modal submit has happened on the new pin. Before the first real step, `bash scripts/vib.sh status` will report `pin: MISMATCH` — the workspace venv needs `bootstrap` (with `--commit <pushed sha>` if `uv.lock` still points at an editable checkout), and the first `sync` must carry the new `prosapia.toml`.

## What this bump did not touch

The measurements. No column, number or collector changed, so leaves collected before the bump stay comparable with leaves collected after — with the single exception that a create tool previously separated by `-l` now forks a table, so its output lands somewhere else and under a different column name than the old leaf wrote.
