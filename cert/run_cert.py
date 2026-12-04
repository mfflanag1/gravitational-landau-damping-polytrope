"""Driver for certify.py. Floating point is used only to choose r_end (the grid must pass the
surface); the certificate itself checks y_hi(r_end) < 0 rigorously.

  python3 run_cert.py points  N          -> k = 0.1, ..., 0.9
  python3 run_cert.py cover   N  SCHEDULE -> contiguous k-intervals from 0, widths per schedule
"""
import json
import sys
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction

sys.path.insert(0, "../probe")
from probe_period import Model, rho_polytrope  # noqa: E402
from certify import certify  # noqa: E402


def r_end_for(k_hi):
    R = Model(rho_polytrope(float(k_hi)), 1.0).R
    return f"{1.03 * R:.4f}"


def job(args):
    k_lo, k_hi, n = args
    return certify(k_lo, k_hi, r_end_for(Fraction(k_hi)), n)


def frac_str(fr):
    return str(fr.numerator) if fr.denominator == 1 else f"{fr.numerator}/{fr.denominator}"


if __name__ == "__main__":
    mode, n = sys.argv[1], int(sys.argv[2])
    if mode == "points":
        jobs = [(f"0.{d}", f"0.{d}", n) for d in range(1, 10)]
    else:
        # schedule "upto:width,upto:width,...", e.g. "1/2:1/200,7/10:1/400,9/10:1/4000"
        edges, x = [], Fraction(0)
        for part in sys.argv[3].split(","):
            upto, width = (Fraction(v) for v in part.split(":"))
            while x < upto:
                edges.append((x, min(x + width, upto)))
                x = min(x + width, upto)
        jobs = [(frac_str(a), frac_str(b), n) for a, b in edges]
    with ProcessPoolExecutor(max_workers=8) as ex:
        for res in ex.map(job, jobs):
            print(json.dumps(res), flush=True)
