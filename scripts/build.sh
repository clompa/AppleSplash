#!/usr/bin/env bash
set -euo pipefail
root="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)"
build_dir="${BUILD_DIR:-$root/build}"
eigen_root="${EIGEN_ROOT:-$HOME/spaces/libs/eigen}"
args=(-S "$root" -B "$build_dir" -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTING=ON)
if [[ -d "$eigen_root/Eigen" ]]; then args+=("-DEIGEN_ROOT=$eigen_root"); fi
cmake "${args[@]}" "$@"
cmake --build "$build_dir" --parallel "${BUILD_JOBS:-2}"
