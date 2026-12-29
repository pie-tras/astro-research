#!/bin/sh
# Search the finished part of a Gaia run for single dips and pack what is worth sharing into one file.
# Only reads the run folder, so it can be used while a run is stopped or going on.
#
#   scripts/share_gaia.sh [RUN_FOLDER]     data/gaia by default
set -eu
root=$(CDPATH= cd -- "$(dirname -- "$0")/.." && pwd)
run=${1:-$root/data/gaia}
[ -f "$run/run.toml" ] || { echo "$run is not a run folder" >&2; exit 1; }
run=$(CDPATH= cd -- "$run" && pwd)

python=python3
if ! "$python" -c 'import numpy, pyarrow' 2>/dev/null; then
    python=$root/.venv/bin/python
    if ! "$python" -c 'import numpy, pyarrow' 2>/dev/null; then
        echo "Installing numpy and pyarrow into $root/.venv ..." >&2
        python3 -m venv "$root/.venv" || { echo "On Ubuntu: sudo apt install python3-venv, then try again." >&2; exit 1; }
        "$python" -m pip install --quiet numpy pyarrow
    fi
fi

lists=$(mktemp -d)
trap 'rm -rf "$lists"' EXIT
echo "Searching for single dips, strict limits ..." >&2
"$python" "$root/python/quiet_dips.py" "$run" -o "$lists/dips.csv" | tail -n 1 | sed 's/.*: /  /'
echo "Searching for single dips, gentle limits ..." >&2
"$python" "$root/python/quiet_dips.py" "$run" -o "$lists/gentle.csv" --min-visits 3 --max-days 1500 --quiet 4 --max-strays 0.2 --max-change 1 --max-drift 1 | tail -n 1 | sed 's/.*: /  /'
"$root/survey" export "$lists/dips.csv" "$lists/gentle.csv" --dir "$run"
