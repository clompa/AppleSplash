#!/usr/bin/env bash
set -euo pipefail
# Plotting never compiles C++; accept the common launcher flag for consistency.
if [[ "${1:-}" == "--no-build" ]]; then shift; fi
root="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)"
export UV_CACHE_DIR="${UV_CACHE_DIR:-$root/.cache/uv}"
exec uv run --project "$root" --locked python "$root/scripts/plot.py" "$@"
