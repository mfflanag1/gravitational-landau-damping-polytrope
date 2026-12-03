#!/usr/bin/env python3
"""Compare a new record with an old one (not part of the proof): bounds, T0 enclosure, corner data, parameters, Arb hash,
and the stored step majorants (max relative entrywise difference of Ua, Ub, Uc, Ut; D and cell edges bit-identical?).
usage: python3 compare_records.py NEW.json OLD.json [NEW2.json OLD2.json ...]
"""
import json
import sys

import numpy as np

KEYS = ("bound", "bound_combined", "bound_ab_plus_HSct", "bound_ab_plus_opct", "lam_ab", "HS_ct", "op_ct")


def compare(new, old):
    A, B = json.load(open(new)), json.load(open(old))
    print("%s  vs  %s" % (new, old))
    print("  params equal: %s   Arb content %s / %s   certified %s / %s" % (
        A["params"] == B["params"], A["arbprep_cache_sha256"][:8], B["arbprep_cache_sha256"][:8], A["certified"], B["certified"]))
    for k in KEYS:
        x, y = A["result"][k], B["result"][k]
        print("  %-20s new %.16f  old %.16f  rel %+.2e" % (k, x, y, (x - y) / y))
    for k in ("T0_lo", "T0_hi"):
        print("  %-20s new %.16f  old %.16f  rel %+.2e" % (k, A[k], B[k], (A[k] - B[k]) / B[k]))
    print("  corner equal: %s   corner_choice %s / %s   boxes %s / %s" % (
        A["corner"] == B["corner"], A["stats"]["corner_choice"], B["stats"]["corner_choice"],
        A["stats"]["boxes"], B["stats"]["boxes"]))
    za, zb = np.load(new[:-5] + ".npz"), np.load(old[:-5] + ".npz")
    for k in ("Ua", "Ub", "Uc", "Ut"):
        x, y = za[k], zb[k]
        m = y > 0
        d = np.max(np.abs(x[m] - y[m]) / y[m]) if m.any() else 0.0
        print("  %s: max rel diff %.2e (signed max %+.2e, min %+.2e), zero pattern equal %s" % (
            k, d, np.max((x[m] - y[m]) / y[m]), np.min((x[m] - y[m]) / y[m]), bool(np.all((x > 0) == (y > 0)))))
    print("  D, E, rc_lo, rc_hi bit-identical: %s" % all(np.array_equal(za[k], zb[k]) for k in ("D", "E", "rc_lo", "rc_hi")))


args = sys.argv[1:]
for i in range(0, len(args), 2):
    compare(args[i], args[i + 1])
