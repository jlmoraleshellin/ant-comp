"""Modal image for hbcheck (used by ``--executor modal``).

The worker is pure Python -- gemmi's CIF document parser and residue table, numpy for
the distance/angle arithmetic and the Shrake-Rupley SASA -- so the image is a slim
Debian with those two wheels and nothing else: no GPU, no scipy, no biopython, no
Rosetta. gemmi is pinned to 0.7.5, the version this behaviour was measured on: its
structure reader MERGES residues that repeat a number within a chain, which is why
this worker reads atom records itself and why a position can be trusted to count
residues in file order. The manifest builder sets ``gpus_per_task = 0``, so callers
never need ``-g 0``.
"""

import modal

RESOURCES = {"cpu": 1, "memory": "4G", "timeout": "00:30:00"}


def image() -> modal.Image:
    return modal.Image.debian_slim(python_version="3.12").pip_install(
        "gemmi==0.7.5", "numpy"
    )
