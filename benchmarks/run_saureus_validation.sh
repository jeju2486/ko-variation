#!/usr/bin/env bash
# Run from any working directory. Validation data paths are relative to --root.
set -euo pipefail
repo="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd -P)"
python_executable="${KOVAR_PYTHON:-python}"
export PYTHONPATH="$repo${PYTHONPATH:+:$PYTHONPATH}"
exec "$python_executable" -m benchmarks.saureus_validation "$@"
