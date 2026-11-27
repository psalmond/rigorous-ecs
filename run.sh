#!/usr/bin/env bash
# One command for a fresh Ubuntu 24.04 cloud VM (e.g. Hetzner CCX63):
#
#   bash run.sh           set up Python, run the self-tests (about 3 min), then start the target-A proof run
#                         detached and follow its log.  Ctrl-C only stops following; the run continues.
#   bash run.sh status    is it running, which stages have passed, last log lines
#   bash run.sh pack      collect the small result files into targetA_results_<date>.tar.gz (also done at the end)
#   bash run.sh stop      stop the run (finished stages are kept; `bash run.sh` resumes)
#   bash run.sh pilot     as the default, but stop after the pilot stage (about 1.5 h; sizes the full run)
#
# Target: CAP_TARGET=name (default targetA) selects results/cap_<name>/ (state files; Re from its scalars.json).
# Environment: CAP_WORKERS=n (default: all cores), CAP_BANDS="48,33,24;48,35,24", CAP_MARGIN=1.25,
#              CAP_RESIDUAL=arb|double (default arb: the residual E is also enclosed in 256-bit Arb, see cap/hires.py)
set -euo pipefail
cd "$(dirname "$0")"
T=${CAP_TARGET:-targetA}
LOG=logs/${T}_run.log
PIDF=run/${T}.pid
PY=.venv/bin/python
mkdir -p logs run

running() { [ -f "$PIDF" ] && kill -0 "$(cat "$PIDF")" 2>/dev/null; }

pack() {
  out="${T}_results_$(date -u +%F_%H%M).tar.gz"
  # which source was run (added 2026-11-26: the archive of the Re = 224 run carried no such record)
  mkdir -p run/$T
  { echo "git HEAD: $(git rev-parse HEAD 2>/dev/null || echo unavailable)"
    sha256sum run.sh requirements-lock.txt cap/*.py scripts/run_targetA.py scripts/targetA_polish.py scripts/targetA_state.py
  } > run/$T/SOURCE.txt 2>/dev/null || true
  files=$(ls $LOG logs/selftest.log logs/setup.log run/$T/result.json run/$T/certificates_*.npz \
             run/$T/columns_*.json run/$T/SOURCE.txt results/cap_$T/*.json 2>/dev/null || true)
  tar czf "$out" $files
  echo "packed: $(pwd)/$out  ($(du -h "$out" | cut -f1));  sha256 $(sha256sum "$out" | cut -d' ' -f1)"
}

case "${1:-run}" in
  status)
    if running; then echo "RUNNING (pid $(cat "$PIDF"))"; else echo "not running"; fi
    grep -E "STAGE|RESULT|about .* h left" "$LOG" 2>/dev/null | tail -n 12 || true
    echo "--- last lines of $LOG"; tail -n 5 "$LOG" 2>/dev/null || true
    exit 0 ;;
  pack) pack; exit 0 ;;
  stop)
    if running; then kill -TERM -- "-$(cat "$PIDF")" 2>/dev/null || kill -TERM "$(cat "$PIDF")"; echo "stopped"; else echo "not running"; fi
    exit 0 ;;
  run|pilot) ;;
  *) echo "usage: bash run.sh [run|pilot|status|pack|stop]"; exit 1 ;;
esac

if running; then
  echo "A run is already in progress (pid $(cat "$PIDF")). Following its log; Ctrl-C stops following only."
  exec tail -n 20 -f "$LOG"
fi

# ---------------------------------------------------------------------------------------------- 1. environment
{
echo "== $(date -u +%FT%TZ)  machine: $(nproc) cores, $(free -g | awk '/Mem:/{print $2}') GB RAM, $(df -BG --output=avail . | tail -1 | tr -d ' ') disk free"
if [ ! -x "$PY" ]; then
  SUDO=""; [ "$(id -u)" = 0 ] || SUDO=sudo
  if ! python3 -c 'import ensurepip, venv' 2>/dev/null; then
    $SUDO apt-get update -qq && $SUDO env DEBIAN_FRONTEND=noninteractive apt-get install -y -qq python3-venv python3-pip >/dev/null
  fi
  python3 -c 'import sys; assert sys.version_info[:2] >= (3, 12), "Python >= 3.12 needed (use Ubuntu 24.04): found %s" % sys.version.split()[0]'
  python3 -m venv .venv
  # packages: the pinned wheels shipped in vendor/wheels (Python 3.12, x86-64); PyPI only if they do not fit
  if ! $PY -m pip install -q --no-index --find-links vendor/wheels -r requirements-lock.txt 2>/dev/null; then
    echo "   (shipped wheels do not fit this Python; installing the pinned versions from PyPI)"
    $PY -m pip install -q -r requirements-lock.txt
  fi
fi
$PY - <<'PY'
import numpy, scipy, flint, mpmath, sys
print("   python", sys.version.split()[0], "| numpy", numpy.__version__, "| scipy", scipy.__version__, "| python-flint", flint.__version__, "| mpmath", mpmath.__version__)
from threadpoolctl import threadpool_info
for i in threadpool_info(): print("   BLAS:", i.get("internal_api"), i.get("version"), "threads", i.get("num_threads"))
PY
} 2>&1 | tee logs/setup.log

RAM=$(free -g | awk '/Mem:/{print $2}')
if [ "$RAM" -lt 100 ]; then
  echo "NOTE: this machine has $RAM GB RAM; the first solve band needs about 75 GB plus workers. The run will stop at stage 2 if it does not fit."
fi

# all cores for the BLAS steps of the main process (LU, matrix products); worker processes limit themselves to one
export OPENBLAS_NUM_THREADS=$(nproc) OMP_NUM_THREADS=$(nproc)

# ---------------------------------------------------------------------------------------------- 2. self-tests
echo "== self-tests (about 3 min)" | tee logs/selftest.log
{
  $PY tests/test_scale_basis.py | tail -n 1
  $PY tests/test_hires.py | tail -n 1
  rm -rf run/selftest
  $PY scripts/run_targetA.py --selftest | grep -E "STAGE|RESULT"
} 2>&1 | tee -a logs/selftest.log
grep -q "TEST scale_basis: PASS" logs/selftest.log && grep -q "TEST hires: PASS" logs/selftest.log \
  && grep -q "RESULT: SELFTEST PASSED" logs/selftest.log \
  || { echo "SELF-TEST FAILED: not starting the long run. See logs/selftest.log"; exit 1; }

# ---------------------------------------------------------------------------------------------- 3. the run
EXTRA=""; [ "${1:-run}" = pilot ] && EXTRA="--pilot-only"
echo "== $(date -u +%FT%TZ) starting $T (detached)" | tee -a "$LOG"
nohup setsid bash -c "echo \$\$ > $PIDF; $PY -u scripts/run_targetA.py --target $T --bands '${CAP_BANDS:-48,33,24;48,35,24}' --margin ${CAP_MARGIN:-1.25} --residual ${CAP_RESIDUAL:-arb} $EXTRA; bash run.sh pack" >> "$LOG" 2>&1 < /dev/null &
sleep 2
echo "Run started (pid $(cat "$PIDF")). Log: $LOG.  Safe to disconnect; check later with:  bash run.sh status"
exec tail -n 5 -f "$LOG"
