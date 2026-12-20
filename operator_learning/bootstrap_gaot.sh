#!/usr/bin/env bash
# Isolated ML environment; never modifies the simulator build or system Python.
set -euo pipefail
here="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
revision=549c5a5f7113e23ba5e91469f2f8bbb1567fae46
upstream="$here/third_party/GAOT"
mkdir -p "$here/third_party"
if [[ ! -d "$upstream" ]]; then
  timeout 120 git clone --depth 1 https://github.com/camlab-ethz/GAOT.git "$upstream"
fi
if [[ "$(git -C "$upstream" rev-parse HEAD)" != "$revision" ]]; then
  timeout 120 git -C "$upstream" fetch --depth 1 origin "$revision"
  git -C "$upstream" checkout --detach "$revision"
fi
if [[ -n "$(git -C "$upstream" status --porcelain)" ]]; then
  echo "Refusing modified upstream checkout: $upstream" >&2
  exit 1
fi
if [[ ! -d "$here/.venv" ]]; then uv venv --python 3.12 "$here/.venv"; fi
# Reuse cached wheels by hardlinking when possible, important on this small disk.
export UV_LINK_MODE=hardlink
if [[ -f "$here/requirements.lock.txt" ]]; then
  timeout 600 uv pip install --python "$here/.venv/bin/python" \
    --find-links https://data.pyg.org/whl/torch-2.10.0+cu128.html -r "$here/requirements.lock.txt"
else
  timeout 600 uv pip install --python "$here/.venv/bin/python" -r "$here/requirements.txt"
  timeout 180 uv pip install --python "$here/.venv/bin/python" --no-index --no-deps \
    --find-links https://data.pyg.org/whl/torch-2.10.0+cu128.html \
    'torch-scatter==2.1.2+pt210cu128'
  uv pip freeze --python "$here/.venv/bin/python" > "$here/requirements.lock.txt"
fi
"$here/.venv/bin/python" -c \
  'import torch, torch_scatter; print("PyTorch", torch.__version__, "CUDA available:", torch.cuda.is_available())'
