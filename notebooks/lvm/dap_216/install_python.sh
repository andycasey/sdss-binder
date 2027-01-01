#!/bin/bash
# Install the LVM-DAP (Python, 2.1.6) in a new directory:   bash install_python.sh [DIRECTORY]
# Needs git and Python 3.11 or 3.12. It does not change any other installation.
set -euo pipefail
dir=${1:-$HOME/lvmdap_tutorial}
mkdir -p "$dir"; cd "$dir"
python=$(command -v python3.12 || command -v python3.11 || true)
[ -n "$python" ] || { echo "Python 3.11 or 3.12 is needed. With conda: conda create -n py312 -c conda-forge python=3.12; conda activate py312"; exit 1; }
[ -d lvmdap ] || git clone --depth 1 https://github.com/sdss/lvmdap.git
[ -d dapenv ] || "$python" -m venv dapenv
export PYTHONNOUSERSITE=1                       # ignore the packages of ~/.local
unset PYTHONPATH
dapenv/bin/python -m pip install ./lvmdap
dapenv/bin/lvm-dap-conf --version
echo "Done. Activate it with:  source $PWD/dapenv/bin/activate"
