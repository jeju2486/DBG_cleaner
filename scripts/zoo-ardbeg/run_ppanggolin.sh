#!/usr/bin/env bash
# Run directly from the clone inside the dataset root.
set -euo pipefail
repo=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/../.." && pwd)
export ROOT=${ROOT:-$(dirname -- "$repo")}
export THREADS=${THREADS:-24}
export PYTHONPATH="$repo${PYTHONPATH:+:$PYTHONPATH}"
exec "${DBG_PYTHON:-python}" -u -m dbg_cleaner.ppanggolin "$@"
