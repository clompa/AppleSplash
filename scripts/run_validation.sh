#!/usr/bin/env bash
set -euo pipefail
build=true
if [[ "${1:-}" == "--no-build" ]]; then build=false; shift; fi
root="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)"
export UV_CACHE_DIR="${UV_CACHE_DIR:-$root/.cache/uv}"
if "$build"; then "$root/scripts/build.sh"; fi
if [[ ! -x "${BUILD_DIR:-$root/build}/dam_break" ]]; then
  echo "Simulator not found. Run scripts/build.sh first." >&2
  exit 1
fi
ctest --test-dir "${BUILD_DIR:-$root/build}" --output-on-failure
exec uv run --project "$root" --locked python "$root/scripts/validate.py" "${BUILD_DIR:-$root/build}/dam_break" "$@"
