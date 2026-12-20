#!/usr/bin/env bash
set -euo pipefail
if [[ "${1:-}" == "--no-build" ]]; then exit 0; fi
root="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)"
build_dir="${BUILD_DIR:-$root/build}"
eigen_root="${EIGEN_ROOT:-$HOME/spaces/libs/eigen}"
# Enable particle parallelism by default; callers can explicitly request OFF.
args=()
# Optional machine-local dependency paths, shared by headless and viewer builds.
# Explicit -D arguments below/at the command line take precedence over this preload.
local_init="$root/build/deps/local-dependencies.cmake"
if [[ -f "$local_init" ]]; then args+=(-C "$local_init"); fi
args+=(-DAPPLE_ENABLE_OPENMP="${APPLE_ENABLE_OPENMP:-ON}" -S "$root" -B "$build_dir" -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTING=ON)
if [[ -d "$eigen_root/Eigen" ]]; then args+=("-DEIGEN_ROOT=$eigen_root"); fi
cmake "${args[@]}" "$@"
cmake --build "$build_dir" --parallel "${BUILD_JOBS:-2}"
