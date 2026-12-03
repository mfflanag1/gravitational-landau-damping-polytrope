"""Re-run all 480 stored interval certificates with cert/certify.py (r_end from the stored
records), without writing bytecode into cert/, and compare with the stored records."""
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
    stored = [json.loads(l) for l in open(os.path.join(CERT, "cover_n200000_2026-11-26.jsonl"))]
    jobs = [(d["k_lo"], d["k_hi"], d["r_end"], d["n"]) for d in stored]
    out = open(os.path.join(HERE, "..", "data", "rerun_cover.jsonl"), "w")
    bad = 0
    with ProcessPoolExecutor(max_workers=8) as ex:
        for d, r in zip(stored, ex.map(job, jobs)):
            out.write(json.dumps(r) + "\n"); out.flush()
            if any(d[k] != r.get(k) for k in d if k != "seconds"):
                bad += 1
    print("records", len(stored), "mismatches", bad)
