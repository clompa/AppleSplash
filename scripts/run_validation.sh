#!/usr/bin/env bash
set -euo pipefail
root="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)"
export UV_CACHE_DIR="${UV_CACHE_DIR:-$root/.cache/uv}"
"$root/scripts/build.sh"
ctest --test-dir "${BUILD_DIR:-$root/build}" --output-on-failure
exec uv run --project "$root" --locked python "$root/scripts/validate.py" "${BUILD_DIR:-$root/build}/dam_break" "$@"
