#!/bin/sh
set -eu
root=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
python="$root/.venv/bin/python"
if [ ! -x "$python" ]; then
    echo "Run sh install.sh first. See INSTALL.md." >&2
    exit 2
fi
unset PYTHONPATH PYTHONHOME
export PYTHONUTF8=1
if [ "$#" -eq 0 ]; then
    exec "$python" "$root/demo.py"
fi
exec "$python" "$root/md_rmc.py" "$@"
