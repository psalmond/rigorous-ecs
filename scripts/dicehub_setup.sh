#!/usr/bin/env bash
# One-time setup + smoke tests on a fresh Ubuntu machine.  Usage: bash scripts/dicehub_setup.sh
set -euo pipefail
cd "$(dirname "$0")/.."
echo "== machine: $(nproc) cores, $(free -g | awk '/Mem:/{print $2}') GB RAM"
sudo apt-get update -qq && sudo apt-get install -y -qq python3-venv python3-dev build-essential libopenblas-dev git >/dev/null || true
python3 -m venv .venv
. .venv/bin/activate
pip install -q --upgrade pip
pip install -q -r requirements-lock.txt
python - <<'PY'
import numpy, scipy, flint, mpmath
print("numpy", numpy.__version__, "| scipy", scipy.__version__, "| python-flint", flint.__version__, "| mpmath", mpmath.__version__)
try:
    from threadpoolctl import threadpool_info
    for i in threadpool_info(): print("BLAS:", i.get("internal_api"), "threads", i.get("num_threads"))
except Exception as e:
    print("threadpoolctl not available:", e)
# rigorous-arithmetic smoke test
from flint import arb, arb_mat
A = arb_mat([[arb(1), arb(2)], [arb(3), arb(4)]]); print("arb_mat det", A.det())
PY
export OMP_NUM_THREADS=$(nproc) OPENBLAS_NUM_THREADS=$(nproc)
mkdir -p logs
echo "== gates (uniform solver)";  python scripts/run_gates.py         2>&1 | tail -n 8
echo "== gates (graded solver)";   python scripts/run_gates_mapped.py  2>&1 | tail -n 12
echo "== done. Expected: ALL PASS except M6 (registered fail, criterion issue)."
