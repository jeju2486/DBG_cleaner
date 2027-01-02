#!/usr/bin/env bash
# Run directly from the clone inside the dataset root.
# Both all and --re-run regenerate overview.html and overview_data/ automatically.
# Compare experimental eligibility with the default using saved family results:
# THREADS=24 bash scripts/zoo-ardbeg/run_ppanggolin.sh neisseria --re-run --compact --experimental-eligibility
# Resume existing results and keep the family alignment cache in one file:
# THREADS=24 bash scripts/zoo-ardbeg/run_ppanggolin.sh saureus --re-run --compact
# Existing regional run, family calls and alignments only (no map or graph rebuild):
# THREADS=24 bash scripts/zoo-ardbeg/run_ppanggolin.sh saureus family
# Full pipeline including separate family and regional results:
# THREADS=24 bash scripts/zoo-ardbeg/run_ppanggolin.sh saureus all
# THREADS=24 bash scripts/zoo-ardbeg/run_ppanggolin.sh saureus_benchmark all
# THREADS=24 bash scripts/zoo-ardbeg/run_ppanggolin.sh neisseria all
# THREADS=24 bash scripts/zoo-ardbeg/run_ppanggolin.sh klebsiella all
# Each dataset trains on its own samples. --manifest sets both training and analysis inputs.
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
