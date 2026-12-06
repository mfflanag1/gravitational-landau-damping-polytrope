"""Exact-rational recomputation of the final step from a run's .npz: A = D (Ua+Ub+Uc+Ut) D and the
Collatz-Wielandt bound max_i (A v)_i / v_i, with v the float Perron vector (any v > 0 is valid).
Also recomputes D from the cell edges (outward) and compares with the stored D.
usage: python3 exact_cw.py RUN.npz

Published 6 December 2026 from the internal review folder (review/gapcert_check/exact_cw.py), unchanged
apart from this paragraph. Its outputs for the v4 records are damping/cert/logs/exact_cw_v4_*.txt.
"""
import sys
from fractions import Fraction as Fr
import numpy as np

z = np.load(sys.argv[1])
Ua, Ub, Uc, Ut, D = z["Ua"], z["Ub"], z["Uc"], z["Ut"], z["D"]
rlo, rhi = z["rc_lo"], z["rc_hi"]
nr = Ua.shape[0]
assert np.all(Ua == Ua.T) and np.all(Ub == Ub.T) and np.all(Uc == Uc.T) and np.all(Ut == Ut.T)
assert np.all(Ua >= 0) and np.all(Ub >= 0) and np.all(Uc >= 0) and np.all(Ut >= 0)
# D check: D_0^2 >= rho_1, D_c^2 >= 1/rho_c - 1/rho_{c+1}
ok = Fr(float(D[0])) ** 2 >= Fr(float(rhi[1]))
for c in range(1, nr):
    ok &= Fr(float(D[c])) ** 2 >= 1 / Fr(float(rlo[c])) - 1 / Fr(float(rhi[c + 1]))
print("D outward:", ok)
Uf = Ua + Ub + Uc + Ut
Af = D[:, None] * Uf * D[None, :]
w, V = np.linalg.eigh(Af)
v = np.abs(V[:, -1])
v = np.maximum(v, 1e-12 * v.max())
for _ in range(5):
    v2 = Af @ v
    v = np.maximum(v2 / v2.max(), 1e-12)
Dq = [Fr(float(x)) for x in D]
vq = [Fr(float(x)) for x in v]
best = Fr(0)
for i in range(nr):
    s = Fr(0)
    for j in range(nr):
        u = Fr(float(Ua[i, j])) + Fr(float(Ub[i, j])) + Fr(float(Uc[i, j])) + Fr(float(Ut[i, j]))
        s += Dq[i] * u * Dq[j] * vq[j]
    rt = s / vq[i]
    if rt > best:
        best = rt
print("float lambda_max(DUD) = %.15f" % w[-1])
print("exact CW bound        = %.15f" % float(best))
for nm, U in (("a", Ua), ("b", Ub), ("c", Uc), ("t", Ut)):
    print("float lambda_max part %s = %.6f" % (nm, np.linalg.eigvalsh(D[:, None] * U * D[None, :])[-1]))
