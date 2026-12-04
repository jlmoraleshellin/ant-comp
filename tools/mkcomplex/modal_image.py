"""Modal image for mkcomplex (``--executor modal``): the task is bash and awk, so bare Debian."""

import modal

RESOURCES = {"cpu": 1, "memory": "1G", "timeout": "00:10:00"}


def image() -> modal.Image:
    return modal.Image.debian_slim(python_version="3.12")
