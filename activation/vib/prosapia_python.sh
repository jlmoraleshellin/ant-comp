# DEAD since the prosapia pin bump of 2026-12-04. Nothing points here any more.
#
# Its whole job -- activate the workspace venv on a compute node so a pure-Python tool
# finds gemmi and numpy -- is now done by `sapia_activate_workspace`, a prelude function
# that prosapia ships. Every tool that used to name this file calls that instead, and so
# needs no [activation] entry in prosapia.toml and no script on the cluster at all.
#
# Kept only so an older run_dir's logs still explain themselves. Safe to delete.
#
# If you are writing a NEW pure-Python tool: do not point anything here. Put
# `sapia_activate_workspace` in its .sh and add nothing to prosapia.toml.

echo "activation/vib/prosapia_python.sh is deprecated: use sapia_activate_workspace" >&2

source "${SAPIA_VIB_WORKSPACE:?set SAPIA_VIB_WORKSPACE in the workspace .env}/.venv/bin/activate"
export PIPELINE_PYTHON="${SAPIA_VIB_WORKSPACE}/.venv/bin/python"
