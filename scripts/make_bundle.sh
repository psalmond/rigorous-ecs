#!/usr/bin/env bash
# Package the repo (working tree + git history) as a versioned zip for archiving / GitHub.
# Usage: scripts/make_bundle.sh VERSION OUTDIR
set -euo pipefail
VERSION=${1:?version}
OUTDIR=${2:-..}
ROOT=$(cd "$(dirname "$0")/.." && pwd)
NAME="rigorous-ecs_v${VERSION}_$(date -u +%F)"
cd "$ROOT/.."
rm -f "$OUTDIR/$NAME.zip"
zip -qr "$OUTDIR/$NAME.zip" "$(basename "$ROOT")" -x "*/__pycache__/*" "*.pyc" "*/.venv/*" "*/run/*" "*/targetA_results_*.tar.gz"
( cd "$OUTDIR" && sha256sum "$NAME.zip" )
