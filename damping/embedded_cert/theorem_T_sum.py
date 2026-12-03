"""Final sum of Theorem T (PENDING.md P10; REVIEW-STEP2 §8 minor 2): B_off + sup_lambda Tr C_lambda, rounded upward.

Reads the B_off row (rho/T0, eta) of the off-corner record and sup_trace_bound of the trace record, adds the two float
values exactly (fractions), and stores the smallest float >= the sum and a 10-digit decimal >= the sum.
Usage: python3 theorem_T_sum.py [offcorner.json] [trace.json] [out.json]
"""
import hashlib
import json
import os
import sys
from decimal import Decimal, ROUND_CEILING
from fractions import Fraction as Fr

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))


def sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()


def main(off=os.path.join(HERE, "records_threshold_offcorner_v3ew.json"),
         trace=os.path.join(HERE, "records_threshold_trace_L1024_v2.json"),
         out=os.path.join(HERE, "records_theorem_T.json")):
    O, Tr = json.load(open(off)), json.load(open(trace))
    rf, eta = Tr["params"]["rho_over_T0"], Tr["params"]["eta_max"]
    rows = [r for r in O["rows"] if r["rho_over_T0"] == rf and r["eta"] == eta]
    if len(rows) != 1:
        raise ValueError("no unique B_off row for (rho, eta) = (%s, %s)" % (rf, eta))
    b_off, tr = rows[0]["B_off"], Tr["sup_trace_bound"]
    s = Fr(b_off) + Fr(tr)                                 # exact sum of the two floats
    f = float(s)
    f_up = f if Fr(f) >= s else float(np.nextafter(f, np.inf))
    d_up = Decimal(s.numerator) / Decimal(s.denominator)
    d10 = (Decimal(s.numerator) / Decimal(s.denominator)).quantize(Decimal("1e-10"), rounding=ROUND_CEILING)
    if not (Fr(str(d10)) >= s and Fr(f_up) >= s):
        raise ArithmeticError("rounding check failed")
    rec = dict(what="Theorem T: sup_G q~+_lambda(G)/||G||^2 <= B_off + sup Tr C_lambda (upward-rounded sum)",
               rho_over_T0=rf, eta_max=eta, B_off=b_off, sup_trace_bound=tr, sum_float_up=f_up,
               sum_decimal_up_1e10=str(d10), below_one=bool(Fr(f_up) < 1), exact_sum_repr=str(d_up)[:40],
               inputs={os.path.relpath(p, ROOT): sha(p) for p in (off, trace)},
               sources={os.path.relpath(os.path.abspath(__file__), ROOT): sha(os.path.abspath(__file__))})
    print(json.dumps(rec, indent=1))
    if out:
        json.dump(rec, open(out, "w"), indent=1)


if __name__ == "__main__":
    a = [os.path.abspath(x) for x in sys.argv[1:]]
    main(*a)
