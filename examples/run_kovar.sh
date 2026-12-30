#!/usr/bin/env bash
# Run with TREE=rooted.nwk and optionally DBG_RUN=/path/to/run or its graph/ child.
set -euo pipefail
species=${1:-saureus}
[[ $# -le 1 && $species =~ ^[a-zA-Z0-9][a-zA-Z0-9_.-]*$ ]] || { echo "Usage: $0 [dataset]" >&2; exit 2; }
root=${ROOT:-$PWD}
out=${OUT:-$root/kovar_output/$species}
tree=${TREE:-$out/prepared_inputs/${species}_core.rooted.treefile}
py=${KOVAR_PYTHON:-python}
bp=${DISTAL_BP:-10000}
[[ -s "$tree" ]] || { echo "Missing rooted tree: $tree" >&2; exit 1; }

export PYTHONPATH="$(cd "$(dirname "$0")/.." && pwd)${PYTHONPATH:+:$PYTHONPATH}"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export PYTHONUNBUFFERED=1
selection=$("$py" - "$root/dbg_cleaner_output/$species" "${DBG_RUN:-}" <<'PY'
import sys
from pathlib import Path
from ko_variation.profiles import select_run
try:
    print(*select_run(Path(sys.argv[1]), Path(sys.argv[2]) if sys.argv[2] else None), sep="\t")
except (OSError, ValueError, KeyError) as error:
    sys.exit(f"DBG cleaner input error: {error}")
PY
)
IFS=$'\t' read -r dataset run <<< "$selection"
tag="profiles-$dataset-${bp}bp"
results=${RESULTS:-$out/conditional-$tag}
mkdir -p "$out"
{
    echo "[$(date -Is)] $run -> $results"
    "$py" -m ko_variation.calculate --features profiles --input "$run" --tree "$tree" \
        --out "$results" --mode production --threads "${THREADS:-4}" --distal-bp "$bp" --resume
    view=$(mktemp -d "$out/view-$tag-XXXXXX")
    "$py" -m ko_variation.visualise --input "$run" --results "$results" --out "$view"
    echo "Matrix: $view/matrix.html"
} 2>&1 | tee -a "$out/conditional-$tag.log"
