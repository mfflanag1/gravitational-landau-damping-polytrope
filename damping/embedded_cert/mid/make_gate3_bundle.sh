#!/bin/sh
# Build self-contained Gate 3 Colab tarball (v4-pinned step-1 + mid/ code + Arb cache)
set -e
cd "$(dirname "$0")/../../.."
FILES="
  damping/embedded_cert/mid/LEMMA_NC.md
  damping/embedded_cert/mid/nc_strip.py
  damping/embedded_cert/mid/boxwise_v2_mid.py
  damping/embedded_cert/mid/cell_sum_mid.py
  damping/embedded_cert/mid/validate_nc.py
  damping/embedded_cert/mid/run_gate3.sh
  damping/cert/ivl.py
  damping/cert/arbprep.py
  damping/cert/qeval.py
  damping/cert/kernel.py
  damping/cert/cache/arbprep_3_2_cc7ca1c912dfd09e.npz
  period/cert/qbounds.py
  cert3/steady.py
  cert/certify.py
  period/cert/edge_sup_points_2026-11-27.jsonl
"
shasum -a 256 $FILES > damping/embedded_cert/mid/gate3_sha256.txt
tar czf damping/embedded_cert/mid/mid_gate3_bundle.tgz $FILES damping/embedded_cert/mid/gate3_sha256.txt
ls -lh damping/embedded_cert/mid/mid_gate3_bundle.tgz
shasum -a 256 damping/embedded_cert/mid/mid_gate3_bundle.tgz
