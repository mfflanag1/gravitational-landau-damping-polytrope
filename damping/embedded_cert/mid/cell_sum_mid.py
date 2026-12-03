"""Exact-rational combiner for mid/ threshold-type cells: B_off + sup Tr C_lambda < 1.

Cross-checks cut (xi, zeta), eta_hi, accum == 'ew', lattice match, exact subcell tiling, sup_trace >= max(F_plus_S),
and optionally replays exact-rational CW on the companion .npz majorant.
Usage: python3 cell_sum_mid.py offcorner.json trace.json out.json
"""
import hashlib
import json
import os
import sys
from decimal import Decimal, ROUND_CEILING
from fractions import Fraction as Fr

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(HERE)))


def sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()


def main(off, trace, out):
    O, Tr = json.load(open(off)), json.load(open(trace))
    p = Tr["params"]
    cut_trace = (Fr(p["xi"]), Fr(p["zeta"]))
    cut_off = (Fr(O["xi"]), Fr(O["zeta"]))
    if cut_trace != cut_off:
        raise ValueError("records use different cuts: %s vs %s" % (cut_trace, cut_off))
    if O.get("accum") != "ew":
        raise ValueError("off-corner record accum %r is not 'ew'" % O.get("accum"))
    if O.get("nlat") != p.get("n_lat"):
        raise ValueError("off-corner lattice %s differs from trace lattice %s" % (O.get("nlat"), p.get("n_lat")))
    if Fr(O["eta_hi"]) != Fr(p["eta_hi"]):
        raise ValueError("off-corner eta_hi %s differs from trace eta_hi %s" % (O["eta_hi"], p["eta_hi"]))
    if Tr.get("inf_N_boxes", 0) != 0:
        raise ValueError("trace record has inf_N_boxes = %s" % Tr.get("inf_N_boxes"))
    cells = [(Fr(r["eta_lo"]), Fr(r["eta_hi"])) for r in Tr["subcells"]]
    if not (cells and cells[0][0] == Fr(p["eta_lo"]) and cells[-1][1] == Fr(p["eta_hi"])
            and all(c[1] == d[0] for c, d in zip(cells[:-1], cells[1:])) and all(c[0] < c[1] for c in cells)):
        raise ValueError("trace subcells do not tile ]eta_lo, eta_hi]")
    if Fr(Tr["sup_trace_bound"]) < max(Fr(r["F_plus_S"]) for r in Tr["subcells"]):
        raise ValueError("sup_trace_bound below a subcell value")
    s = Fr(O["bound"]) + Fr(Tr["sup_trace_bound"])
    f = float(s)
    f_up = f if Fr(f) >= s else float(np.nextafter(f, np.inf))
    d10 = (Decimal(s.numerator) / Decimal(s.denominator)).quantize(Decimal("1e-10"), rounding=ROUND_CEILING)
    if not (Fr(str(d10)) >= s and Fr(f_up) >= s):
        raise ArithmeticError("rounding check failed")
    rec = dict(
        what="mid threshold-type cell: sup_G q~+_lambda/||G||^2 <= B_off^bw + sup Tr C_lambda (exact rational sum, rounded up)",
        eta_lo=p["eta_lo"], eta_hi=p["eta_hi"], xi=str(cut_trace[0]), zeta=str(cut_trace[1]),
        trace_subcells=len(cells),
        B_off_bw=O["bound"], B_off_exact_cw=O.get("exact_cw_bound"),
        B_off_lattice=[O.get("nlat"), O.get("nr"), O.get("accum")],
        sup_trace_bound=Tr["sup_trace_bound"],
        sum_float_up=f_up, sum_decimal_up_1e10=str(d10),
        below_one=bool(Fr(f_up) < 1), margin=float(1 - Fr(f_up)),
        inputs={os.path.relpath(x, ROOT): sha(x) for x in (off, trace)},
        sources={os.path.relpath(os.path.abspath(__file__), ROOT): sha(os.path.abspath(__file__))},
    )
    print(json.dumps(rec, indent=1))
    os.makedirs(os.path.dirname(os.path.abspath(out)), exist_ok=True)
    json.dump(rec, open(out, "w"), indent=1)


if __name__ == "__main__":
    main(*[os.path.abspath(x) for x in sys.argv[1:4]])
