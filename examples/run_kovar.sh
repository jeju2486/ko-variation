#!/usr/bin/env bash
# THREADS sets the number of worker processes. --re-run resumes, otherwise start fresh.
# --ppanggolin selects a completed DBG cleaner all export, isolated by MAP_VERSION and COLLECTION.
set -euo pipefail
export PYTHONPATH="$(cd "$(dirname "$0")/.." && pwd)${PYTHONPATH:+:$PYTHONPATH}"
if [[ ${1:-} == --benchmark ]]; then
    shift
    exec "${KOVAR_PYTHON:-python}" -m benchmarks.hierarchical "$@"
fi
if [[ ${1:-} == --benchmark-production ]]; then
    shift
    exec "${KOVAR_PYTHON:-python}" -m benchmarks.conditional_production "$@"
fi
species=
regional=0
mode=--fresh
for arg in "$@"; do
    if [[ $arg == --ppanggolin ]]; then regional=1
    elif [[ $arg == --re-run && $mode == --fresh ]]; then mode=--resume
    elif [[ $arg == --view-only && $mode == --fresh ]]; then mode=--view-only
    elif [[ $arg == --audit-scores && $mode == --fresh ]]; then mode=--audit-scores
    elif [[ $arg == --progress && $mode == --fresh ]]; then mode=--progress
    elif [[ ! $species && $arg =~ ^[a-zA-Z0-9][a-zA-Z0-9_.-]*$ ]]; then species=$arg
    else echo "Usage: $0 [dataset] [--ppanggolin] [--re-run | --view-only | --audit-scores | --progress]" >&2; exit 2; fi
done
species=${species:-saureus}
root=${ROOT:-$PWD}
out=${OUT:-$root/kovar_output/$species}
py=${KOVAR_PYTHON:-python}
bp=${DISTAL_BP:-10000}
backend=${NULL_BACKEND:-tree}
features=${FEATURES:-profiles}
base_out=$out
map_species=$species
if ((regional)); then
    [[ $species != saureus_benchmark ]] || map_species=saureus
    version=${MAP_VERSION:-v1}
    collection=${COLLECTION:-$species}
    for key in "$version" "$collection"; do
        [[ $key =~ ^[a-zA-Z0-9_][a-zA-Z0-9_.-]*$ ]] || { echo "Invalid map version or collection" >&2; exit 2; }
    done
    export DBG_RUN=${DBG_RUN:-$root/dbg_ppanggolin_output/$map_species/$version/$collection}
    out="$out/ppanggolin/$version/$collection"
fi
case "$backend" in
    dense) ;;
    tree) out="$out/tree" ;;
    *) echo "NULL_BACKEND must be dense or tree" >&2; exit 2 ;;
esac
# Prefer the same reviewed root across backends and feature sets.
if [[ ! ${TREE:-} && ! ${RAW_TREE:-} ]]; then
    for base in "$base_out" "$out" "$base_out/$backend"; do
        saved="$base/prepared_inputs/${species}_core.rooted.treefile"
        if [[ -f $saved ]]; then export TREE="$saved"; break; fi
    done
fi
# Keep the original SNP-inclusive checkpoint, view and log intact.
case "$features" in
    profiles) out="$out/profiles" ;;
    profiles-with-snps) ;; # Original revision 2 paths and settings.
    *) echo "FEATURES must be profiles or profiles-with-snps" >&2; exit 2 ;;
esac

export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 NUMBA_NUM_THREADS=1
export PYTHONUNBUFFERED=1
if [[ $mode == --progress ]]; then
    results=${RESULTS:-$out/results}
    if [[ $features == profiles-with-snps && ! ${RESULTS:-} && ! -e $results ]]; then
        shopt -s nullglob
        legacy=("$out"/conditional-profiles-*-"$bp"bp/conditional.sqlite)
        [[ ${#legacy[@]} == 1 ]] || { echo "Set RESULTS to the active calculation directory." >&2; exit 1; }
        results=${legacy[0]%/*}
    fi
    exec "$py" -m benchmarks.conditional_progress "$results"
fi
# Tool 2 auto-detects the selected run's overview.html unless overridden.
if [[ -n ${DBG_PREVIEW:-} && ( -n ${REFERENCE:-} || ! -r $DBG_PREVIEW || ! -f $DBG_PREVIEW ) ]]; then
    echo "Set DBG_PREVIEW to a readable projected HTML file or REFERENCE to a sample ID. Choose one." >&2
    exit 2
fi
mkdir -p "$out"
exec 9>>"$out/.kovar.lock"
flock -n 9 || { echo "KOVAR output busy: $out" >&2; exit 1; }
selection=$("$py" - "$root" "$out" "$species" "$mode" "$regional" "$map_species" <<'PY'
import os, sys
from pathlib import Path
from ko_variation.profiles import select_run
root, out, species, mode, regional, map_species = sys.argv[1:]
override = os.getenv("DBG_RUN")
try:
    tag, graph = select_run(Path(root)/"dbg_cleaner_output"/map_species, Path(override) if override else None)
    if (graph/"locus_regions.tsv").is_file() != (regional == "1"):
        sys.exit("PPanGGOLiN inputs require --ppanggolin and a completed DBG cleaner all export.")
    tree = ""
    if mode == "--audit-scores":
        tree = os.getenv("TREE") or Path(out)/"prepared_inputs"/f"{species}_core.midpoint.treefile"
        if not Path(tree).is_file():
            sys.exit("Set TREE to the original rooted tree used for this calculation.")
    elif mode != "--view-only":
        from ko_variation.runner_tree import select_tree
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
if [[ $mode != --fresh ]]; then
    tee_options=(-a)
    legacy="$out/conditional-profiles-$dataset-${bp}bp"
    if [[ $features == profiles-with-snps && ! ${RESULTS:-} && ! -e $results && -f $legacy/conditional_identity.json ]]; then
        results=$legacy
    fi
    [[ -f $results/conditional_identity.json ]] || { echo "No previous run in $results. Check RESULTS and DBG_RUN." >&2; exit 1; }
fi
[[ ! -L $log && ! -L $results && ! -L $view ]] || { echo "Refusing linked outputs" >&2; exit 1; }
visualise=("$py" -m ko_variation.visualise --input "$run" --results "$results" --out "$view" --refresh
           --expected-null-backend "$backend" --expected-features "$features")
if [[ -n ${REFERENCE:-} ]]; then visualise+=(--reference "$REFERENCE"); fi
if [[ -n ${DBG_PREVIEW:-} ]]; then visualise+=(--reference-preview "$DBG_PREVIEW"); fi
if [[ $mode == --audit-scores ]]; then
    [[ $features == profiles && $backend == tree ]] || { echo "Audit requires tree profiles." >&2; exit 2; }
    exec "$py" -m benchmarks.conditional_replay --input "$run" --results "$results" \
        --tree "$tree" --responses "${AUDIT_RESPONSES:-3}"
fi
if [[ $mode == --view-only ]]; then
    [[ -f $results/conditional_summary.json ]] || { echo "No completed results in $results." >&2; exit 1; }
    exec "${visualise[@]}"
fi
{
    echo "[$(date -Is)] $mode | $features | $run -> $results"
    if [[ $mode == --resume ]]; then echo "Resuming from $results/conditional.sqlite"; fi
    echo "Rooted tree: $tree"
    "$py" -m ko_variation.calculate --features "$features" --input "$run" --tree "$tree" \
        --out "$results" --search bounded --null-backend "$backend" --effect-backend dense \
        --threads "${THREADS:-4}" --distal-bp "$bp" "$mode"
    "${visualise[@]}"
} 2>&1 | tee "${tee_options[@]}" "$log"
