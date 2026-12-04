"""Modal image for atomprobe: the worker reads structures with gemmi and does its geometry in numpy."""

import modal

RESOURCES = {"cpu": 2, "memory": "4G", "timeout": "00:30:00"}


def image() -> modal.Image:
    return modal.Image.debian_slim(python_version="3.12").pip_install("gemmi==0.7.5", "numpy")
