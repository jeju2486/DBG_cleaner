#!/usr/bin/env bash
# Run from the clone inside the dataset root. Preserve the original cohort run.
set -euo pipefail
repo=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/../.." && pwd)
cd "$repo"
export ROOT=${ROOT:-$(dirname -- "$repo")}
export OUT="$ROOT/dbg_cleaner_output/saureus-local"
export PYTHONPATH="$repo${PYTHONPATH:+:$PYTHONPATH}"
python_bin=${DBG_PYTHON:-python}
audit=${CARRIAGE_OUT:-"$ROOT/dbg_audit/saureus-local"}
if [[ -e "$audit" || -L "$audit" ]]; then
    echo "Already exists: $audit. Set CARRIAGE_OUT to a new directory." >&2
    exit 1
fi
"$python_bin" -u -m dbg_cleaner.runner saureus all --re-run --reference \
    --threads "${THREADS:-24}" --no-unitigs --maf 0.05
"$python_bin" -u -m dbg_cleaner.runner saureus carriage --maf 0.05 --carriage-out "$audit"
