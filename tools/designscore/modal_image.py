"""Modal image for designscore (used by ``--executor modal``).

The task only copies the builder's scores.tsv into per-row files (the score module runs in the
builder, not here), so it needs the standard library and nothing else: slim Debian, no packages, no
GPU, no volumes. The manifest builder sets ``gpus_per_task = 0``.
"""

import modal

RESOURCES = {"cpu": 1, "memory": "2G", "timeout": "00:30:00"}


def image() -> modal.Image:
    return modal.Image.debian_slim(python_version="3.12")
