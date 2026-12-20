"""Load the pinned, unmodified official GAOT checkout, not a reimplementation."""
import importlib
import subprocess
import sys
from functools import lru_cache
from pathlib import Path

REVISION = '549c5a5f7113e23ba5e91469f2f8bbb1567fae46'
UPSTREAM = Path(__file__).resolve().parent / 'third_party/GAOT'


@lru_cache(maxsize=1)
def modules():
    if not (UPSTREAM / '.git').exists():
        raise RuntimeError('Run operator_learning/bootstrap_gaot.sh first')
    revision = subprocess.check_output(['git', 'rev-parse', 'HEAD'], cwd=UPSTREAM, text=True).strip()
    dirty = subprocess.check_output(['git', 'status', '--porcelain'], cwd=UPSTREAM, text=True).strip()
    if revision != REVISION or dirty:
        raise RuntimeError('Expected the pinned, unmodified official GAOT checkout')
    sys.path.insert(0, str(UPSTREAM))
    return {name: importlib.import_module('src.model.' + name)
            for name in ['gaot', 'layers.magno', 'layers.attn', 'layers.utils.neighbor_search']}
