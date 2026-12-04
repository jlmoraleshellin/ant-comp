"""Modal image for hbgraft (used by ``--executor modal``).

The worker is pure Python -- gemmi to read and write structures, numpy for the Kabsch
superpositions and the distance blocks -- so the image is a slim Debian with those two
wheels and nothing else: no GPU, no scipy, no biopython, and it builds in seconds. The
superposition is implemented here rather than imported, which is what keeps the image
at two dependencies.

gemmi is pinned to 0.7.5, the version this tool's behaviour was measured on. Two things
depend on it: the reader MERGES residues that repeat a number within a chain (hbgraft
refuses such a binder chain outright -- it requires 1..L numbering -- so the merge can
never happen silently), and the PDB writer's 3-decimal output is what makes
``graft_abc_maxdev`` exactly 0.0000 for a PDB reference complex. Upgrade deliberately.

The manifest builder sets ``gpus_per_task = 0``, so callers never need ``-g 0``.
"""

import modal

# One task = one backbone: the reference complex is read once and each pair writes and
# re-reads a copy of it. Minutes, not hours, for a few dozen pairs.
RESOURCES = {"cpu": 2, "memory": "8G", "timeout": "01:00:00"}


def image() -> modal.Image:
    return modal.Image.debian_slim(python_version="3.12").pip_install(
        "gemmi==0.7.5", "numpy"
    )
