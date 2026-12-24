#!/bin/sh
set -eu
root=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
python=${MD_RMC_PYTHON:-python3}
if [ -x "$root/.conda-env/bin/python" ] && [ -f "$root/.conda-env/conda-meta/history" ]; then
    python="$root/.conda-env/bin/python"
fi
exec "$python" -I -X utf8 "$root/install.py" "$@"
