#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
mkdir -p /tmp/mpl_cache rendered
export MPLCONFIGDIR=/tmp/mpl_cache
FN="${FIGNIMBLE_BIN:-$HOME/.local/bin/fignimble}"

echo "=== Running Fignimble preflight checks ==="
"$FN" check fig1.py fig2.py fig3.py fig4.py fig5.py || true

echo "=== Exporting 1:1 LaTeX vector PDFs and PNG previews ==="
for f in fig1 fig2 fig3 fig4 fig5; do
  "$FN" export "${f}.py" "rendered/${f}.pdf"
  "$FN" export "${f}.py" "rendered/${f}.png" --dpi 240
done
ls -lh rendered/
