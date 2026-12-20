"""Save the exact source files used by a local experiment, plus dependency/build metadata."""
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import sys

root = Path(__file__).resolve().parents[1]
run, build = map(Path, sys.argv[1:3])
files = [root / n for n in ("CMakeLists.txt", "pyproject.toml", "uv.lock", "PROJECT_MANIFEST.md", "README.md", ".clang-format")]
for folder in ("src", "apps", "scripts", "experiments", "tests", "docs", "cmake"):
    files.extend(p for p in (root / folder).rglob("*") if p.is_file() and "__pycache__" not in p.parts)
hashes = {}
for file in files:
    if not file.exists():
        continue
    relative = file.relative_to(root)
    hashes[str(relative)] = hashlib.sha256(file.read_bytes()).hexdigest()
    dest = run / "source" / relative
    dest.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(file, dest)

def git(*args, cwd=root):
    result = subprocess.run(["git", *args], cwd=cwd, text=True, capture_output=True)
    return result.stdout.strip() if result.returncode == 0 else None

cache = build / "CMakeCache.txt"
settings = {}
if cache.exists():
    for line in cache.read_text().splitlines():
        if line.startswith(("EIGEN_ROOT:", "CMAKE_BUILD_TYPE:", "CMAKE_CXX_COMPILER:", "CMAKE_CXX_FLAGS:", "CMAKE_CXX_FLAGS_RELEASE:", "CMAKE_EXE_LINKER_FLAGS:", "JSON_INCLUDE_DIR:", "APPLE_BUILD_VIEWER:", "APPLE_ENABLE_OPENMP:", "POLYSCOPE_ROOT:", "BULLET_SOURCE_ROOT:", "APPLE_BULLET_INCLUDE:", "APPLE_BulletDynamics_LIBRARY:", "APPLE_BulletCollision_LIBRARY:", "APPLE_LinearMath_LIBRARY:")):
            key, value = line.split("=", 1)
            settings[key.split(":")[0]] = value
metadata = {"git_head": git("rev-parse", "HEAD"), "git_status": git("status", "--short"),
            "source_sha256": hashes, "cmake": settings,
            "eigen_commit": git("rev-parse", "HEAD", cwd=settings["EIGEN_ROOT"]) if settings.get("EIGEN_ROOT") else None,
            "executable_sha256": hashlib.sha256((build / "dam_break").read_bytes()).hexdigest()}
water_input = run / "initial_water_state.json"
if water_input.is_file():
    metadata["initial_water_state_sha256"] = hashlib.sha256(water_input.read_bytes()).hexdigest()
(run / "provenance.json").write_text(json.dumps(metadata, indent=2) + "\n")
