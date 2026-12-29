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
run=$("$py" - "$root/dbg_cleaner_output/$species" "${DBG_RUN:-}" <<'PY'
import json, sys
from pathlib import Path
from ko_variation.profiles import FILES
base, override = map(Path, sys.argv[1:])
if sys.argv[2]:
    graphs = [override if (override/"graph.json").is_file() else override/"graph"]
else:
    files = sorted(base.glob("*/graph/summary.json"), key=lambda p: p.stat().st_mtime_ns, reverse=True)
    graphs = [p.parent for p in files]
for graph in graphs:
    if not all((graph.parent/"analysis"/name).is_file() for name in FILES):
        continue
    summary = json.loads((graph/"summary.json").read_text(encoding="utf8"))
    if summary["unitigs"] == summary["markers"] == 0:
        print(graph.resolve())
        break
else:
    sys.exit("No completed unitig-free DBG cleaner run with SNP analysis. Set DBG_RUN.")
PY
)
tag="profiles-$(basename "$(dirname "$run")")-${bp}bp"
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
