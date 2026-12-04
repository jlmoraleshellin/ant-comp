"""Modal image for pointmut: the worker is stdlib Python, so bare slim Debian, no GPU."""

import modal

RESOURCES = {"cpu": 1, "memory": "1G", "timeout": "00:10:00"}


def image() -> modal.Image:
    return modal.Image.debian_slim(python_version="3.12")
