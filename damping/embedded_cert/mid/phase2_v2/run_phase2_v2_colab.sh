#!/bin/bash
# Colab production runner for Phase 2 v2 finite-cell sweep (save_npz=True across 4 shards: n1a, n1b, n2a, n2b).
# Usage: bash run_phase2_v2_colab.sh <CONFIG_JSON> [DONE_FLAG] [TAG]
set -u
CFG_JSON="${1:?Usage: bash run_phase2_v2_colab.sh <CONFIG_JSON> [DONE_FLAG] [TAG]}"
FLAG="${2:-/content/P2V2_DONE}"
TAG="${3:-p2v2}"
cd "$(dirname "$0")" || exit 1
rm -f "$FLAG"
mkdir -p logs records cache
ST="logs/${TAG}_colab_status.txt"
OUT_LOG="logs/${TAG}_sweep.out"
ERR_LOG="logs/${TAG}_sweep.err"
ARCHIVE="phase2_v2_results_${TAG}.tgz"
: > "$ST"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1

echo "=== [${TAG}] Verifying pinned bundle SHA-256 ===" >> "$ST"
(cd ../../../.. && sha256sum -c damping/embedded_cert/mid/phase2_v2/phase2_v2_bundle_sha256.txt) >> "$ST" 2>&1 || {
  echo "SOURCE HASH MISMATCH" >> "$ST"
  echo "FAIL: sha256" > "$FLAG"
  exit 1
}

echo "=== [${TAG}] Running Phase 2 v2 sweep $(date +%H:%M:%S) ===" >> "$ST"
if python3 -B phase2_sweep.py "$CFG_JSON" > "$OUT_LOG" 2> "$ERR_LOG" < /dev/null; then
  echo "sweep OK $(date +%H:%M:%S)" >> "$ST"
else
  echo "sweep FAILED $(date +%H:%M:%S)" >> "$ST"
  echo "FAIL: sweep" > "$FLAG"
  exit 1
fi

echo "=== [${TAG}] Archiving results to ${ARCHIVE} ===" >> "$ST"
if COPYFILE_DISABLE=1 tar czf "$ARCHIVE" records "$OUT_LOG" "$ERR_LOG" "$ST" >> "$ST" 2>&1; then
  echo "=== [${TAG}] DONE $(date +%H:%M:%S) ===" >> "$ST"
  echo "OK" > "$FLAG"
else
  echo "TAR FAILED $(date +%H:%M:%S)" >> "$ST"
  echo "FAIL: tar" > "$FLAG"
  exit 1
fi
