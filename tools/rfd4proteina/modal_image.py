"""Modal image for rfd4proteina, built like the repo's own Dockerfile."""

import modal

HF_CACHE_DIR = "/hf_cache"
DATA_DIR = "/data"

# The only PyPI release; upstream `main` is ahead of it and its docs already drift
# from its code. A bump needs a fresh verification run: the output layout can change.
RFD4_VERSION = "0.0.3"
# cu126 is the conservative choice: CUDA 13 wheels need a much newer host driver and
# Modal's was never verified. On a kernel/driver mismatch try all-cuda13 / cu130.
RFD4_EXTRA = "all-cuda12"
TORCH_BACKEND = "cu126"
# Every residue number this tool reports is a label_seq_id *because* atomworks parses
# with `use_author_fields=False` (io/utils/io_utils.py), verified in 3.0.4 only.
# rfd4-proteina asks for a >=3.0.4,<4 range, so without this pin a rebuild could
# silently invalidate src_map, renumber_offset and every preserved count.
ATOMWORKS_VERSION = "3.0.4"
# The Dockerfile's security pins: the base image's pip and certifi still trust a CA
# compromised in Oct 2026. Mirrored from the repo, not independently verified.
PIP_WHEEL_URL = (
    "https://files.pythonhosted.org/packages/3f/06/"
    "3e4420302363fbb71be3c7f35ce042f54bfca330e3e66b3a2e3c4cca579f/"
    "pip-26.2.2-py3-none-any.whl"
    "#sha256=fd7f4dfa8190e014013b9f08f3e973f4e4c26ffd179a204895533a7254813a70"
)
UV_MIN_VERSION = "0.13.4"
CERTIFI_FLOOR = "certifi>=2026.10.19"
CONSTRAINTS_FILE = "/tmp/rfd4-constraints.txt"

# build-essential: torch.compile compiles C++/CUDA glue at RUN time, not build time.
# The libx* packages are OpenBabel's dlopen dependencies; without them its plugins
# fail and the error surfaces as an unrelated tuple-unpacking bug frames away.
APT_PACKAGES = ("ca-certificates", "build-essential", "libxrender1", "libx11-6", "libxext6")

# Upstream publishes no runtime and no VRAM figure beyond ">=40 GB recommended,
# smallest tested A100-40GB". Modal's "A100" is the 40 GB part; the timeout is a
# guard, not an estimate.
RESOURCES = {"gpu": "A100", "cpu": 8, "memory": "48G", "timeout": "04:00:00"}

_INSTALL = (
    f"uv pip install --system --no-cache -c {CONSTRAINTS_FILE} "
    f"--torch-backend {TORCH_BACKEND} "
    "--only-binary tmol,tmol-ops-cu12,tmol-ops-cu13 "
    f'"rfd4-proteina[{RFD4_EXTRA}]=={RFD4_VERSION}" '
    f'"atomworks[ml,openbabel]=={ATOMWORKS_VERSION}"'
)

# These checks fail the BUILD, where a bad resolution is cheap to see; without them it
# first shows up on a task that has already reserved a GPU.
_CHECK_IMPORTS = (
    'python -c "import torch, atomworks, rfproteina, rfd4_proteina; '
    "from openbabel import pybel; "
    "assert pybel.readstring('smi', 'CCO').OBMol.NumAtoms() == 3; "
    "print('torch', torch.__version__)\""
)
_CHECK_ATOMWORKS_PIN = (
    'python -c "from importlib.metadata import version; '
    f"v = version('atomworks'); assert v == '{ATOMWORKS_VERSION}', "
    f"f'atomworks {{v}} installed, expected {ATOMWORKS_VERSION}'; "
    "print('atomworks', v)\""
)
# Reported, never fatal: rfproteina swallows this import failure at DEBUG level, so a
# missing fused kernel is a slowdown rather than an error, and the check may itself
# need a GPU the builder does not have.
_CHECK_CUEQUIVARIANCE = (
    'python -c "import cuequivariance_torch; print(\'CUEQ_IMPORT: ok\')" '
    "|| echo 'CUEQ_IMPORT: FAILED on the CPU builder - see the task log'"
)
_LIST_PINS = (
    "python -m pip list 2>/dev/null | grep -Ei "
    "'^(rfd4-proteina|torch|atomworks|biotite|cuequivariance|tmol|hydra-core) ' || true"
)

ENV = {
    "HF_HOME": HF_CACHE_DIR,
    # configs/inference.yaml interpolates ${oc.env:DATA_PATH} for the NATIVE
    # checkpoint path: unread while hf_ckpt_path is set, a Hydra resolution failure
    # the moment someone passes hf_ckpt_path=null.
    "DATA_PATH": DATA_DIR,
    "PYTHONNOUSERSITE": "1",
    "TMOL_DISABLE_WHEEL_FETCH": "1",
    "TMOL_JIT_FALLBACK": "0",
    "TMOL_USE_JIT": "0",
    "NVIDIA_VISIBLE_DEVICES": "all",
    "NVIDIA_DRIVER_CAPABILITIES": "compute,utility",
}


def image() -> modal.Image:
    return (
        modal.Image.debian_slim(python_version="3.12")
        .apt_install(*APT_PACKAGES)
        .run_commands(
            f'python -m pip install --no-cache-dir "pip @ {PIP_WHEEL_URL}"',
            f'python -m pip install --no-cache-dir "uv>={UV_MIN_VERSION}"',
            f"printf '{CERTIFI_FLOOR}\\n' > {CONSTRAINTS_FILE}",
            _INSTALL,
            f"rm -f {CONSTRAINTS_FILE}",
            _CHECK_IMPORTS,
            _CHECK_ATOMWORKS_PIN,
            _CHECK_CUEQUIVARIANCE,
            _LIST_PINS,
            "rfd4-generate --help > /dev/null",
        )
        .env(ENV)
    )


# The Inductor cache deliberately stays in the container's /tmp: sharing a compile
# cache between concurrent containers is worse than paying the warm-up.
VOLUMES = {HF_CACHE_DIR: "sapia-rfd4proteina-hf"}
