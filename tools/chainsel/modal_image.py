"""Modal image for chainsel (used by ``--executor modal``): gemmi only, CPU."""

import modal

RESOURCES = {"cpu": 1, "memory": "4G", "timeout": "00:30:00"}


def image() -> modal.Image:
    # Pinned: split mode and the tests rely on gemmi 0.7.5's reader/writer. Upgrade deliberately.
    return modal.Image.debian_slim(python_version="3.12").pip_install("gemmi==0.7.5")
