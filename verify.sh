#!/usr/bin/env bash
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$ROOT"

export MPLBACKEND=Agg
export SOURCE_DATE_EPOCH=1766707200

echo "=== BrightBurrow Labs: Offline Deterministic Verification (Cis-Regulatory VUS) ==="

if command -v uv >/dev/null 2>&1; then
  RUN_PY=(uv run --with numpy --with pandas --with pyarrow --with scipy --with scikit-learn --with matplotlib python3 -P)
else
  RUN_PY=(python3)
fi

echo "[1/4] Recomputing Phase 1 calibration metrics, 1,000x bootstrap CIs, & Spielmann diagnostic..."
"${RUN_PY[@]}" scripts/recompute_calibration.py

echo "[2/4] Verifying 17-variant shortlist, GRCh38 REF alleles, motifs, cloning primers, & Atlas links..."
"${RUN_PY[@]}" scripts/verify_shortlist_integrity.py

echo "[3/4] Regenerating publication figures from frozen data/ snapshots..."
"${RUN_PY[@]}" scripts/generate_figures.py

echo "[4/4] Verifying SHA256SUMS.txt..."
if [ -f SHA256SUMS.txt ]; then
  if command -v shasum >/dev/null 2>&1; then
    shasum -a 256 -c SHA256SUMS.txt
  else
    sha256sum -c SHA256SUMS.txt
  fi
else
  echo "ERROR: SHA256SUMS.txt missing" >&2
  exit 1
fi

echo "=== ALL CHECKS PASSED ==="
