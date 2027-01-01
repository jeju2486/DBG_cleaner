#!/usr/bin/env bash
# Place under kovar/scripts/zoo-ardbeg/. ROOT can also point at another dataset root.
# THREADS=24 bash ./scripts/zoo-ardbeg/run_dbg_cleaner.sh saureus all --reference --re-run
# --reference caches a chromosome under $ROOT/assemblies/reference/.
# --reference /path/to/chromosome.fna reads an existing local FASTA.
set -euo pipefail
if [[ ${1:-} == --ppanggolin ]]; then
    shift
    exec bash "$(dirname -- "${BASH_SOURCE[0]}")/run_ppanggolin.sh" "$@"
fi
if [[ -z ${ROOT:-} ]]; then
    ROOT=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/../.." && pwd)
fi
export ROOT
exec "${DBG_PYTHON:-python}" -u -m dbg_cleaner.runner "$@"
