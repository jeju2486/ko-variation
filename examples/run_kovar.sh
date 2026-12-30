#!/usr/bin/env bash
# TREE supplies a rooted tree. RAW_TREE requests midpoint rooting of an IQ-TREE file.
set -euo pipefail
species=${1:-saureus}
[[ $# -le 1 && $species =~ ^[a-zA-Z0-9][a-zA-Z0-9_.-]*$ ]] || { echo "Usage: $0 [dataset]" >&2; exit 2; }
root=${ROOT:-$PWD}
out=${OUT:-$root/kovar_output/$species}
py=${KOVAR_PYTHON:-python}
bp=${DISTAL_BP:-10000}

export PYTHONPATH="$(cd "$(dirname "$0")/.." && pwd)${PYTHONPATH:+:$PYTHONPATH}"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export PYTHONUNBUFFERED=1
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
tag="profiles-$dataset-${bp}bp"
results=${RESULTS:-$out/conditional-$tag}
mkdir -p "$out"
{
    echo "[$(date -Is)] $run -> $results"
    echo "Rooted tree: $tree"
    "$py" -m ko_variation.calculate --features profiles --input "$run" --tree "$tree" \
        --out "$results" --mode production --threads "${THREADS:-4}" --distal-bp "$bp" --resume
    view=$(mktemp -d "$out/view-$tag-XXXXXX")
    "$py" -m ko_variation.visualise --input "$run" --results "$results" --out "$view"
    echo "Matrix: $view/matrix.html"
} 2>&1 | tee -a "$out/conditional-$tag.log"
