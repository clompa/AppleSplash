#!/usr/bin/env bash
set -euo pipefail
root="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)"
build=true
if [[ "${1:-}" == "--no-build" ]]; then build=false; shift; fi
if "$build"; then "$root/scripts/build.sh"; fi
binary="${BUILD_DIR:-$root/build}/dam_break"
if [[ ! -x "$binary" ]]; then
  echo "Simulator not found. Run scripts/build.sh first." >&2
  exit 1
fi
export UV_CACHE_DIR="${UV_CACHE_DIR:-$root/.cache/uv}"
exec uv run --project "$root" --locked python "$root/scripts/energy_investigation.py" --binary "$binary" "$@"
