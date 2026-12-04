import modal

RESOURCES = {"cpu": 1, "memory": "2G", "timeout": "00:30:00"}


def image() -> modal.Image:
    return modal.Image.debian_slim(python_version="3.12")
