"""Cover a range of rescaled King parameters by contiguous certified intervals (driver; floating point
only chooses r_end, the trial file and the interval widths; every interval is certified by
cert3/certify3.run, unchanged).  Adapted copy of cert3/run_cover3.py (chunk walk): explicit chunks
with their own trial file and grid size, a configurable target margin, an initial width, and extra
provenance fields in every record.

  python3 run_cover_ext.py LO HI TRIAL N [LO HI TRIAL N ...]

Each group is one chunk, walked from left to right; chunks run in parallel (env EXT_WORKERS,
default 6).  Env EXT_TARGET: target margin in percent (default 0.15); EXT_W0: initial width
(default 2e-5).  Records: king_ext/cover/kings_<lo>_<hi>_n<N>.jsonl (resumable).
"""
import hashlib
import json
import os
import sys
from concurrent.futures import ProcessPoolExecutor, as_completed
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
CERT3 = os.path.dirname(HERE)
sys.path.insert(0, CERT3)
TARGET = float(os.environ.get("EXT_TARGET", "0.1"))
SLOPE_PER_CANC = 175.0             # conservative: about 150 (percent per unit width) on the base cover
GROW = 1.6


def sha(path):
    return hashlib.sha256(open(path, "rb").read()).hexdigest()


def fs(fr):
    return str(fr.numerator) if fr.denominator == 1 else f"{fr.numerator}/{fr.denominator}"


def chunk(args):
    from certify3 import run
    from run_cover3 import r_end_for
    lo, hi, trial, n, out = args
    extra = dict(trial_path=os.path.relpath(os.path.abspath(trial), CERT3), trial_sha256=sha(trial),
                 driver="king_ext/run_cover_ext.py", driver_sha256=sha(os.path.abspath(__file__)), target=TARGET)
    done = [json.loads(l) for l in open(out)] if os.path.exists(out) else []
    done = [r for r in done if r.get("certified") is True]
    x = Fraction(done[-1]["param_hi"]) if done else lo
    slope = None                   # margin lost per unit width, estimated from the runs
    point = None                   # estimated margin of a zero-width interval at x
    with open(out, "a") as fh, open(out + ".log", "a") as lg:
        if x < hi:
            # zero-width run at the start: its margin and cancellation factor give the first width
            # (margin lost per unit width ~ SLOPE_PER_CANC * cancellation, measured on the base cover)
            p = run(trial, fs(x), fs(x), r_end_for("kings", x, x), n)
            lg.write(json.dumps(dict(lo=fs(x), hi=fs(x), point=True, certified=p["certified"], margin=p["margin_T_percent"],
                                     cancellation=p["cancellation"], seconds=p["seconds"])) + "\n"); lg.flush()
            guess = SLOPE_PER_CANC * p["cancellation"]
            width = Fraction(max(p["margin_T_percent"] - TARGET, 0.02) / guess).limit_denominator(10 ** 7)
            if done:
                width = min(width, (Fraction(done[-1]["param_hi"]) - Fraction(done[-1]["param_lo"])) * Fraction(GROW))
        while x < hi:
            b = min(x + width, hi)
            b = Fraction(b).limit_denominator(10 ** 7) if b != hi else hi
            if b <= x:
                b = hi
            res = run(trial, fs(x), fs(b), r_end_for("kings", x, b), n)
            res.update(extra)
            m = res["margin_T_percent"]
            lg.write(json.dumps(dict(lo=fs(x), hi=fs(b), certified=res["certified"], margin=m, seconds=res["seconds"])) + "\n"); lg.flush()
            if res["certified"]:
                fh.write(json.dumps(res) + "\n"); fh.flush()
                if point is not None and b - x > 0:
                    slope = max((point - m) / float(b - x), 1e-9)
                if slope is None:
                    # first success in this chunk: the zero-width run at x fixes the slope
                    slope = max((p["margin_T_percent"] - m) / float(b - x), 1e-9)
                point = m + slope * float(b - x)
                new = Fraction(max(point - TARGET, 0.02) / slope).limit_denominator(10 ** 7)
                width = min(new, (b - x) * Fraction(GROW)) if new > 0 else (b - x) / 2
                x = b
            else:
                width = (b - x) / 2
                if width < Fraction(1, 10 ** 7):
                    fh.write(json.dumps(dict(res, failed=True)) + "\n")
                    return out, "FAILED at " + fs(x)
    return out, "ok"


if __name__ == "__main__":
    args, jobs = sys.argv[1:], []
    os.makedirs(os.path.join(HERE, "cover"), exist_ok=True)
    for g in range(0, len(args), 4):
        a, b, trial, n = Fraction(args[g]), Fraction(args[g + 1]), os.path.abspath(args[g + 2]), int(args[g + 3])
        out = os.path.join(HERE, "cover", f"kings_{float(a):.5f}_{float(b):.5f}_n{n}.jsonl")
        jobs.append((a, b, trial, n, out))
    with ProcessPoolExecutor(max_workers=min(len(jobs), int(os.environ.get("EXT_WORKERS", "6")))) as ex:
        futs = {ex.submit(chunk, j): j for j in jobs}
        for f in as_completed(futs):
            out, status = f.result()
            print(os.path.basename(out), status, flush=True)
