#!/usr/bin/env bash
set -euo pipefail
root="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)"
config="${1:-$root/configs/dam_break.json}"
run="${2:-$root/outputs/dam_break_$(date -u +%Y%m%dT%H%M%S)_$$}"
if [[ -e "$run" ]]; then echo "Refusing to overwrite existing run: $run" >&2; exit 1; fi
"$root/scripts/build.sh"
status=0
"${BUILD_DIR:-$root/build}/dam_break" "$config" "$run" || status=$?
if [[ -d "$run" ]]; then python3 "$root/scripts/provenance.py" "$run" "${BUILD_DIR:-$root/build}"; fi
exit "$status"
