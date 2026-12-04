"""Modal image for loopscan (used by ``--executor modal``).

The worker is pure Python -- gemmi for structure parsing, numpy for the distances and
angles -- so the image is a slim Debian with those two wheels and nothing else: no GPU, no
torch, no scipy, no biopython. gemmi is pinned to 0.7.5, the version the repeated-residue
guard was measured on (in outerpick and ringbuild). The manifest builder sets
``gpus_per_task = 0``, so callers never need ``-g 0``.
"""

import modal

RESOURCES = {"cpu": 1, "memory": "2G", "timeout": "00:30:00"}


def image() -> modal.Image:
    return modal.Image.debian_slim(python_version="3.12").pip_install(
        "gemmi==0.7.5", "numpy"
    )
