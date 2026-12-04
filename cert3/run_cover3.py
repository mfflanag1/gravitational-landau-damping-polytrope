"""Cover a parameter range by contiguous certified intervals (driver; floating point only chooses
r_end and the interval widths, every interval is certified by certify3.run).

  python3 run_cover3.py poly  LO HI N        -> k in [LO, HI]
  python3 run_cover3.py kings LO HI N        -> rescaled King models, kappa in [LO, HI]

The range is split into chunks around the anchor values for which a trial function is stored in
trials/; within a chunk the driver walks from left to right with adaptive widths.
"""
import glob
import json
import os
import sys
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "probe"))
TARGET, GROW = 0.35, 1.6          # aim for this certified margin (percent); cap on width growth


def r_end_for(kind, lo, hi):
    from probe_period import Model, rho_polytrope, rho_king
    if kind == "poly":
        R = max(Model(rho_polytrope(float(x)), 1.0).R for x in (lo, hi))
    else:
        f = lambda x: Model(rho_polytrope(1.0), 1.0).R if x == 0 else Model((lambda Y: rho_king(float(x) * Y) / float(x) ** 2.5), 1.0).R
        R = max(f(lo), f(hi))
    return f"{1.03 * R:.4f}"


def fs(fr):
    return str(fr.numerator) if fr.denominator == 1 else f"{fr.numerator}/{fr.denominator}"


def chunk(args):
    from certify3 import run
    kind, lo, hi, trial, n, out = args
    done = [json.loads(l) for l in open(out)] if os.path.exists(out) else []
    x = Fraction(done[-1]["param_hi"]) if done else lo
    width = Fraction(done[-1]["param_hi"]) - Fraction(done[-1]["param_lo"]) if done else (hi - lo) / 64
    slope = None                   # margin lost per unit width, estimated from the runs
    point = None                   # estimated margin of a zero-width interval at x
    with open(out, "a") as fh:
        while x < hi:
            b = min(x + width, hi)
            b = Fraction(b).limit_denominator(10 ** 7) if b != hi else hi
            if b <= x:
                b = hi
            res = run(trial, fs(x), fs(b), r_end_for(kind, x, b), n)
            m = res["margin_T_percent"]
            if res["certified"]:
                fh.write(json.dumps(res) + "\n"); fh.flush()
                if point is not None and b - x > 0:
                    slope = max((point - m) / float(b - x), 1e-9)
                if slope is None:
                    # first success in this chunk: one zero-width run fixes the slope
                    p0 = run(trial, fs(x), fs(x), r_end_for(kind, x, x), n)["margin_T_percent"]
                    slope = max((p0 - m) / float(b - x), 1e-9)
                point = m + slope * float(b - x)
                new = Fraction(max(point - TARGET, 0.05) / slope).limit_denominator(10 ** 7)
                width = min(new, (b - x) * Fraction(GROW)) if new > 0 else (b - x) / 2
                x = b
            else:
                width = (b - x) / 2
                if width < Fraction(1, 10 ** 7):
                    fh.write(json.dumps(dict(res, failed=True)) + "\n")
                    return out, "FAILED at " + fs(x)
    return out, "ok"


if __name__ == "__main__":
    # arguments: groups "KIND LO HI N" repeated; number of workers from the environment (default 10)
    args, jobs = sys.argv[1:], []
    for g in range(0, len(args), 4):
        kind, LO, HI, n = args[g], Fraction(args[g + 1]), Fraction(args[g + 2]), int(args[g + 3])
        anchors = sorted((Fraction(json.load(open(f))["param"]), f) for f in glob.glob(os.path.join(HERE, "trials", kind + "_*.json")))
        edges = [LO] + [(a + b) / 2 for (a, _), (b, _) in zip(anchors, anchors[1:]) if LO < (a + b) / 2 < HI] + [HI]
        for a, b in zip(edges, edges[1:]):
            mid = (a + b) / 2
            trial = min(anchors, key=lambda t: abs(t[0] - mid))[1]
            os.makedirs(os.path.join(HERE, "cover"), exist_ok=True)
            out = os.path.join(HERE, "cover", f"{kind}_{float(a):.5f}_{float(b):.5f}_n{n}.jsonl")
            jobs.append((kind, a, b, trial, n, out))
    jobs.sort(key=lambda j: (-j[4], -j[1]))                  # longest chains first
    with ProcessPoolExecutor(max_workers=int(os.environ.get("COVER_WORKERS", "10"))) as ex:
        futs = {ex.submit(chunk, j): j for j in jobs}
        from concurrent.futures import as_completed
        for f in as_completed(futs):
            out, status = f.result()
            print(os.path.basename(out), status, flush=True)
