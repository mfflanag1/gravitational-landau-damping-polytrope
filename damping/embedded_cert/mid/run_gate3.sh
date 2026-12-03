#!/bin/bash
# Gate 3 Colab runner: certifies A8 = ]1.2*Sigma, 1.225*Sigma] (crossing the 1.21*Sigma triple point)
# and A9 = ]1.225*Sigma, 1.25*Sigma] at L1024 (off-corner nr=512 ew + trace nr=256 n80 w=T0/800),
# then combines with exact-rational cell_sum_mid.py.
# Usage: bash run_gate3.sh [FLAG]
set -u
FLAG=${1:-/content/MID_GATE3_DONE}
cd "$(dirname "$0")" || exit 1
rm -f "$FLAG"
mkdir -p logs
ST=logs/gate3_status.txt
: > "$ST"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1

(cd ../../.. && sha256sum -c damping/embedded_cert/mid/gate3_sha256.txt) >> "$ST" 2>&1 || {
  echo "SOURCE HASH MISMATCH" >> "$ST"
  touch "$FLAG"
  exit 1
}

run_job() {
  local script="$1" tag="$2" cfg="$3"
  echo "$tag started $(date +%H:%M:%S)" >> "$ST"
  if python3 -B "$script" "$cfg" > "logs/g3_${tag}.jsonl" 2> "logs/g3_${tag}.err" < /dev/null; then
    echo "$tag ok $(date +%H:%M:%S)" >> "$ST"
  else
    echo "$tag FAILED $(date +%H:%M:%S)" >> "$ST"
    return 1
  fi
}

# Stage 1: A8 + A9 traces in parallel (2 cores) alongside A8 off-corner (4 procs = 6 cores total)
run_job nc_strip.py A8_trace '{"xi":"77/100","zeta":"3/25","eta_lo":"1/5","eta_hi":"9/40","w_over_T0":"1/800","n_lat":1024,"nr":256,"ncell":80,"out":"logs/records_mid_A8_trace_L1024_n80_w800.json"}' &
PID1=$!
run_job nc_strip.py A9_trace '{"xi":"77/100","zeta":"11/100","eta_lo":"9/40","eta_hi":"1/4","w_over_T0":"1/800","n_lat":1024,"nr":256,"ncell":80,"out":"logs/records_mid_A9_trace_L1024_n80_w800.json"}' &
PID2=$!
run_job boxwise_v2_mid.py A8_off '{"xi":"77/100","zeta":"3/25","eta_hi":"9/40","nlat":1024,"nr":512,"procs":4,"accum":"ew","out":"logs/records_mid_A8_off_L1024_nr512_ew.json"}' &
PID3=$!
wait $PID3
# Stage 2: A9 off-corner (4 procs) while traces finish
run_job boxwise_v2_mid.py A9_off '{"xi":"77/100","zeta":"11/100","eta_hi":"1/4","nlat":1024,"nr":512,"procs":4,"accum":"ew","out":"logs/records_mid_A9_off_L1024_nr512_ew.json"}' &
PID4=$!
wait $PID1 $PID2 $PID4

# Combine exact-rational totals
python3 -B cell_sum_mid.py logs/records_mid_A8_off_L1024_nr512_ew.json logs/records_mid_A8_trace_L1024_n80_w800.json logs/total_mid_A8_nr512.json >> "$ST" 2>&1 || echo "A8_sum FAILED" >> "$ST"
python3 -B cell_sum_mid.py logs/records_mid_A9_off_L1024_nr512_ew.json logs/records_mid_A9_trace_L1024_n80_w800.json logs/total_mid_A9_nr512.json >> "$ST" 2>&1 || echo "A9_sum FAILED" >> "$ST"

tar czf mid_gate3_results.tgz logs/records_mid_A8_* logs/records_mid_A9_* logs/total_mid_A8_nr512.json logs/total_mid_A9_nr512.json logs/g3_* logs/gate3_status.txt 2>/dev/null
touch "$FLAG"
echo "done" >> "$ST"
