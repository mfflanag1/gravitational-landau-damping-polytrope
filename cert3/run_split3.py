"""Finish unfinished cover chunks in parallel: the remaining range of each chunk is split into
pieces with exact rational split points; the first piece continues in the chunk's own file, the
others get their own files. Every piece uses the chunk's trial file and n, and is walked by
run_cover3.chunk, so the merged cover is contiguous exactly as before.

  python3 run_split3.py RECORDS_PER_PIECE CHUNKFILE...   (chunk file names as in cover/)
"""
import json
import os
import sys
from concurrent.futures import ProcessPoolExecutor, as_completed
from fractions import Fraction

from run_cover3 import chunk, HERE

if __name__ == "__main__":
    per, jobs = int(sys.argv[1]), []
    for name in sys.argv[2:]:
        path = os.path.join(HERE, "cover", name)
        recs = [json.loads(l) for l in open(path)]
        kind = name.split("_")[0]
        n = recs[-1]["n"]
        trial = os.path.join(HERE, "trials", recs[-1]["trial"])
        x = Fraction(recs[-1]["param_hi"])
        b = Fraction(name.split("_")[2]).limit_denominator(1000)     # chunk end (5 decimals, exact)
        w = Fraction(recs[-1]["param_hi"]) - Fraction(recs[-1]["param_lo"])
        pieces = max(1, round(float((b - x) / w) / per))
        cuts = [x] + [(x + (b - x) * i / pieces).limit_denominator(10 ** 5) for i in range(1, pieces)] + [b]
        for i, (lo, hi) in enumerate(zip(cuts, cuts[1:])):
            out = path if i == 0 else os.path.join(HERE, "cover", f"{kind}_{float(lo):.5f}_{float(hi):.5f}_n{n}.jsonl")
            jobs.append((kind, recs[0]["param_lo"] if i == 0 else lo, hi, trial, n, out))
    jobs = [(k, Fraction(lo), hi, t, n, out) for k, lo, hi, t, n, out in jobs]
    for j in jobs:
        print("job", j[0], j[1], j[2], os.path.basename(j[3]), j[4], os.path.basename(j[5]), flush=True)
    with ProcessPoolExecutor(max_workers=len(jobs)) as ex:
        futs = [ex.submit(chunk, j) for j in jobs]
        for f in as_completed(futs):
            out, status = f.result()
            print(os.path.basename(out), status, flush=True)
