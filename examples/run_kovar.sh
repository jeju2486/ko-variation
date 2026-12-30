#!/usr/bin/env bash
# Fresh by default. --re-run resumes compatible results.
set -euo pipefail
species=
mode=--fresh
for arg in "$@"; do
    if [[ $arg == --re-run ]]; then mode=--resume
    elif [[ ! $species && $arg =~ ^[a-zA-Z0-9][a-zA-Z0-9_.-]*$ ]]; then species=$arg
    else echo "Usage: $0 [dataset] [--re-run]" >&2; exit 2; fi
done
species=${species:-saureus}
root=${ROOT:-$PWD}
out=${OUT:-$root/kovar_output/$species}
py=${KOVAR_PYTHON:-python}
bp=${DISTAL_BP:-10000}

export PYTHONPATH="$(cd "$(dirname "$0")/.." && pwd)${PYTHONPATH:+:$PYTHONPATH}"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export PYTHONUNBUFFERED=1
mkdir -p "$out"
exec 9>>"$out/.kovar.lock"
flock -n 9 || { echo "KOVAR output busy: $out" >&2; exit 1; }
selection=$("$py" - "$root" "$out" "$species" <<'PY'
import os, sys
from pathlib import Path
from ko_variation.profiles import select_run
from ko_variation.runner_tree import select_tree
root, out, species = sys.argv[1:]
override = os.getenv("DBG_RUN")
try:
    tag, graph = select_run(Path(root)/"dbg_cleaner_output"/species, Path(override) if override else None)
    tree = select_tree(Path(root), Path(out), species, graph, os.getenv("TREE"), os.getenv("RAW_TREE"))
    print(tag, graph, tree, sep="\t")
except (OSError, ValueError, KeyError) as error:
    sys.exit(f"KOVAR input error: {error}")
PY
)
IFS=$'\t' read -r dataset run tree <<< "$selection"
results=${RESULTS:-$out/results}
view="$out/view"
log="$out/calculation.log"
tee_options=()
if [[ $mode == --resume ]]; then
    tee_options=(-a)
    legacy="$out/conditional-profiles-$dataset-${bp}bp"
    if [[ ! ${RESULTS:-} && ! -e $results && -f $legacy/conditional_identity.json ]]; then
        results=$legacy
    fi
    [[ -f $results/conditional_identity.json ]] || { echo "No previous run in $results. Omit --re-run to start." >&2; exit 1; }
fi
[[ ! -L $log && ! -L $results && ! -L $view ]] || { echo "Refusing linked outputs" >&2; exit 1; }
{
    echo "[$(date -Is)] $mode | $run -> $results"
    echo "Rooted tree: $tree"
    "$py" -m ko_variation.calculate --features profiles --input "$run" --tree "$tree" \
        --out "$results" --mode production --threads "${THREADS:-4}" --distal-bp "$bp" "$mode"
    "$py" -m ko_variation.visualise --input "$run" --results "$results" --out "$view" --refresh
    echo "Matrix: $view/matrix.html"
} 2>&1 | tee "${tee_options[@]}" "$log"
