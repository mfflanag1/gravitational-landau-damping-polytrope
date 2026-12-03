#!/bin/bash
# Build clean reproducible Colab bundle for Phase 2 v2 sweep (COPYFILE_DISABLE=1 omits macOS ._* metadata).
set -euo pipefail
cd "$(dirname "$0")/../../../.."
OUT="damping/embedded_cert/mid/phase2_v2/phase2_v2_bundle.tgz"
PIN="damping/embedded_cert/mid/phase2_v2/phase2_v2_bundle_sha256.txt"

FILES=(
  damping/embedded_cert/mid/phase2_v2/nc_strip.py
  damping/embedded_cert/mid/phase2_v2/one_lambda_cell.py
  damping/embedded_cert/mid/phase2_v2/phase2_sweep.py
  damping/embedded_cert/mid/phase2_v2/verify_phase2_tiling.py
  damping/embedded_cert/mid/phase2_v2/run_phase2_v2_colab.sh
  damping/cert/ivl.py
  damping/cert/arbprep.py
  damping/cert/qeval.py
  damping/cert/kernel.py
  damping/cert/cache/arbprep_3_2_cc7ca1c912dfd09e.npz
  period/cert/qbounds.py
  cert3/steady.py
  cert/certify.py
  period/cert/edge_sup_points_2026-11-27.jsonl
)

shasum -a 256 "${FILES[@]}" > "$PIN"
COPYFILE_DISABLE=1 tar czf "$OUT" "$PIN" "${FILES[@]}"
shasum -a 256 "$OUT"
echo "Built $OUT ($(wc -c < "$OUT" | tr -d ' ') bytes) with $(wc -l < "$PIN" | tr -d ' ') pinned files."
