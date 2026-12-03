"""Re-run the stored point certificates and the two negative controls (k = 1, 6/5) with
cert/certify.py, without writing bytecode into cert/. Output: JSON lines on stdout.
r_end for the points is taken from the stored records; for the controls from the review's
control run (review/rerun/logs/t08.txt)."""
import json, sys, os
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
CERT = os.path.join(HERE, "..", "..", "cert")
sys.path.insert(0, CERT)
from certify import certify  # noqa: E402
from concurrent.futures import ProcessPoolExecutor

def job(a):
    return certify(*a)

if __name__ == "__main__":
    jobs = []
    with open(os.path.join(CERT, "points_n200000_2026-11-26.jsonl")) as f:
        for l in f:
            d = json.loads(l)
            jobs.append((d["k_lo"], d["k_hi"], d["r_end"], d["n"]))
    jobs += [("1", "1", "0.7148", 200000), ("6/5", "6/5", "0.8386", 200000)]
    with ProcessPoolExecutor(max_workers=8) as ex:
        for r in ex.map(job, jobs):
            print(json.dumps(r), flush=True)
