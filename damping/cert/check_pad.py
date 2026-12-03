#!/usr/bin/env python3
"""Exact check of the qeval partial-cell pad on the Arb grids of k = 3/2, 7/4, 2 (cross-model audit; DESIGN.md Sect. 10.4).

The grid is t_j = (j r_end/n)^2 exactly (cert3/steady.solve: r_j = j r_end/n).  For every cell c it computes, in exact
rationals, the true width deficit  def_c = (t_{c+1} - t_c) - dL[c]  that the cap of the partial width at dL leaves out, and
  (old pad, v3)  def_c <= 4 spacing(tH[c+1]).  This suffices for every node pair (ia, ib) and every sigma grid
                 (MT = 256, 2048, 16384, 2^18; nphi = 512): the selected cell has c + 1 <= ib, so
                 spacing(max(s_hi, b_hi)) >= spacing(tH[ib]) >= spacing(tH[c+1]).
  (new pad, v4)  def_c <= up(dH - dL)[c] = qe.dD[c].
Also checks tL[j] <= t_j <= tH[j].   usage: nice -n 10 python3 check_pad.py
"""
import os
import sys
from fractions import Fraction as Fr

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import arbprep  # noqa: E402
from qeval import QE  # noqa: E402

ok_all = True
for k in ("3/2", "7/4", "2"):
    A, meta = arbprep.load(k, nphis=(512,), nTs=(256, 2048, 16384, 2 ** 18), N=16)
    qe = QE(A, meta)
    n, h = meta["n"], Fr(meta["r_end"]) / meta["n"]
    t = [(j * h) ** 2 for j in range(n + 1)]
    encl = all(Fr(float(qe.tL[j])) <= t[j] <= Fr(float(qe.tH[j])) for j in range(n + 1))
    old_r, old_c, new_ok, new_r = Fr(0), -1, True, Fr(10 ** 9)
    for c in range(n):
        de = (t[c + 1] - t[c]) - Fr(float(qe.dL[c]))
        r = de / Fr(float(np.spacing(qe.tH[c + 1])))
        if r > old_r:
            old_r, old_c = r, c
        new_ok &= de <= Fr(float(qe.dD[c]))
        if de > 0:
            new_r = min(new_r, Fr(float(qe.dD[c])) / de)
    ok = encl and old_r <= 4 and new_ok
    ok_all &= ok
    print("k=%-3s Arb content %s  n=%d r_end=%s  grid enclosed: %s" % (k, meta["cache_sha256"][:8], n, meta["r_end"], encl))
    print("      old pad: max_c deficit/spacing(tH[c+1]) = %.6f at c=%d  (allowance 4)  -> %s" % (
        float(old_r), old_c, "valid" if old_r <= 4 else "VIOLATED"))
    print("      new pad: deficit <= up(dH-dL) on every cell: %s  (min ratio up(dH-dL)/deficit = %.4f)" % (
        new_ok, float(new_r)))
print("ALL PASS" if ok_all else "FAILED")
sys.exit(0 if ok_all else 1)
