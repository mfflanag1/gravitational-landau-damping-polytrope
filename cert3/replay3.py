"""Re-run, with the current code, every cover record that was written before the record hashes were
added (no "trial_sha"), and check that the result is identical.   python3 replay3.py WORKERS

Writes cover_replay/<chunk>.jsonl (the new records, same order) and prints one line per chunk.
Only the certified flag and the margin are compared; the new records carry the code hashes."""
import glob
import json
import os
import sys
from concurrent.futures import ProcessPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))


def one(r):
    from certify3 import run
    new = run(os.path.join(HERE, "trials", os.path.basename(r["trial"])), r["param_lo"], r["param_hi"], r["r_end"], r["n"])
    same = new["certified"] is r["certified"] and new["margin_T_percent"] == r["margin_T_percent"]
    return new, same


if __name__ == "__main__":
    os.makedirs(os.path.join(HERE, "cover_replay"), exist_ok=True)
    work = []
    for f in sorted(glob.glob(os.path.join(HERE, "cover", "*.jsonl"))):
        recs = [json.loads(l) for l in open(f)]
        if any("trial_sha" not in r for r in recs):
            work.append((f, recs))
    with ProcessPoolExecutor(max_workers=int(sys.argv[1])) as ex:
        futs = {f: [ex.submit(one, r) for r in recs] for f, recs in work}
        for f, fl in futs.items():
            out = [x.result() for x in fl]
            with open(os.path.join(HERE, "cover_replay", os.path.basename(f)), "w") as fh:
                for new, _ in out:
                    fh.write(json.dumps(new) + "\n")
            bad = sum(not s for _, s in out)
            print(os.path.basename(f), len(out), "identical" if not bad else f"{bad} DIFFER", flush=True)
