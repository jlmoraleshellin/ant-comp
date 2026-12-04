"""Modal image for alascan (used by ``--executor modal``).

THE IMAGE IS THE BUNDLED pyrosetta TOOL'S, LINE FOR LINE
(``prosapia/tools/pyrosetta/modal_image.py``, commit 08b84ba): same base, same Python,
same installer. That is deliberate and load-bearing -- ``alascan_input_dg`` is meant to
reproduce ``pyrosetta_<label>_if_dG`` of the same row, and PyRosetta's score function
parameters ship with the wheel, so a different build would quietly make the two
different quantities. If this file and the bundled one ever diverge, say so in the
campaign log and treat the leaves as non-comparable.

``pyrosetta-installer`` downloads the release wheel (~1.5 GB) from RosettaCommons at
image-BUILD time, inside the first submit call after any change here: give that call
15+ minutes. Rosetta is single-threaded, so one CPU and no GPU (the manifest builder
forces ``gpus_per_task = 0``).

RESOURCES differ from the bundled tool's only in the timeout: one alascan design is
(mutants + 1) x --nrepeats repacks and as many InterfaceAnalyzer runs (each of which
repacks the separated partners and computes packstat) on the whole complex, where the
bundled tool does one relax and one analyzer. Memory and CPU are unchanged.

PyRosetta is free for non-commercial use; commercial use needs a Rosetta license.
"""

import modal

RESOURCES = {"cpu": 1, "memory": "4G", "timeout": "04:00:00"}


def image() -> modal.Image:
    return (
        modal.Image.debian_slim(python_version="3.12")
        .pip_install("pyrosetta-installer")
        .run_commands(
            "python -c 'import pyrosetta_installer; pyrosetta_installer.install_pyrosetta()'"
        )
    )
