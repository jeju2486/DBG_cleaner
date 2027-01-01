#!/usr/bin/env bash
# Run directly from the clone inside the dataset root.
# THREADS=24 bash scripts/zoo-ardbeg/run_ppanggolin.sh neisseria all
# THREADS=24 bash scripts/zoo-ardbeg/run_ppanggolin.sh klebsiella all
# THREADS=24 bash scripts/zoo-ardbeg/run_ppanggolin.sh saureus_benchmark all
# Panel discovery and shared map selection live in dbg_cleaner.ppanggolin.
set -euo pipefail
repo=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/../.." && pwd)
# Also support a copy under the dataset root's scripts/zoo-ardbeg.
if [[ -f "$repo/DBG_cleaner/dbg_cleaner/ppanggolin.py" ]]; then
    repo="$repo/DBG_cleaner"
fi
export ROOT=${ROOT:-$(dirname -- "$repo")}
export THREADS=${THREADS:-24}
export PYTHONPATH="$repo${PYTHONPATH:+:$PYTHONPATH}"
exec "${DBG_PYTHON:-python}" -u -m dbg_cleaner.ppanggolin "$@"
