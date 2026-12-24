#!/bin/sh
set -eu
root=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
export CONDA_PREFIX="$root/.conda-env"
python="$CONDA_PREFIX/bin/python"
if [ ! -f "$CONDA_PREFIX/conda-meta/history" ] || [ ! -x "$python" ]; then
    echo "Project Conda environment missing. Run sh install.sh first. See INSTALL.md." >&2
    exit 2
fi
unset PYTHONPATH PYTHONHOME
export PATH="$CONDA_PREFIX/bin:$PATH" PYTHONNOUSERSITE=1 PYTHONUTF8=1
if [ "$#" -eq 0 ]; then
    exec "$python" "$root/demo.py"
fi
exec "$python" "$root/md_rmc.py" "$@"
