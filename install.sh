#!/bin/sh
set -eu
root=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
python=${MD_RMC_PYTHON:-python3}
if [ -x "$root/.venv/bin/python" ]; then
    python="$root/.venv/bin/python"
fi
exec "$python" -I "$root/install.py" "$@"
