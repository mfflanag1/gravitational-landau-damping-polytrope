"""Validation (floating point, not part of the proof) of the corner rows of part (b):
for every corner-region sub-box produced by Kernel.refine_b on the lattice boxes next to (a, b) = (0, R^2), the float
integral of the n = 1 density |phi'| T tau^2/(4 pi^2 (1 - tau^2)) (b-a) Q(a) Q(b)/2 over box ∩ D (graded Gauss
quadrature in a and b) must be <= the rigorous total Cb * tot.  Also checks T0 - T >= c1 a + c2' eps (b - a) there."""
import json
import os
import sys

import numpy as np
from numpy.polynomial.legendre import leggauss

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "rehearsal"))
import kernel  # noqa: E402
from rehearsal import Model  # noqa: E402

PI = np.pi


def graded(lo, hi, n=6, levels=14, toward="lo"):
    xg, wg = leggauss(n)
    xg, wg = 0.5 * (xg + 1), 0.5 * wg
    br = np.concatenate([[0.0], 2.0 ** -np.arange(levels, -1, -1)])
    if toward == "hi":
        br = 1 - br[::-1]
    x = np.concatenate([l0 + (l1 - l0) * xg for l0, l1 in zip(br[:-1], br[1:])])
    w = np.concatenate([(l1 - l0) * wg for l0, l1 in zip(br[:-1], br[1:])])
    return lo + (hi - lo) * x, (hi - lo) * w


def main(k_s="3/2", nlat=64, nr=32):
    K = kernel.Kernel(k_s, n_lat=nlat, nr=nr, nphi=512, wsub=1, gap_tol=0.1, refine_depth=6)
    m = Model(K.kf, qpanels=True, nT=400)
    qe = K.qe
    B = K.lattice_boxes(list(range(4)))
    S = K.box_weights({k: B[k].copy() for k in ("ia0", "ia1", "ib0", "ib1")} | {"parent": np.arange(B["ia0"].size)})
    rows = K.refine_b(S)
    mid = lambda i: 0.5 * (qe.tL[i] + qe.tH[i])  # noqa: E731
    worst, nbox, worst_slope = 0.0, 0, np.inf
    for kind, R, C in rows:
        if kind != "corner":
            continue
        for q in range(R["ia0"].size):
            a0, a1, b0, b1 = mid(R["ia0"][q]), mid(R["ia1"][q]), mid(R["ib0"][q]), mid(R["ib1e"][q])
            A_, wa = graded(a0, a1, toward="lo")
            Bb, wb = graded(b0, b1, toward="hi")
            a, b = np.meshgrid(A_, Bb, indexing="ij")
            w = np.outer(wa, wb)
            Fa, Fb = m.F(a), m.F(b)
            ins = Fb > Fa
            eps = np.where(ins, (Fb - Fa) / (2 * (b - a)), 0.0)
            T, dT = m.Tgap(a.ravel(), b.ravel())
            T, dT = T.reshape(a.shape), dT.reshape(a.shape)
            tau = T / m.T0
            gap = dT * (m.T0 + T) / m.T0 ** 2
            Qa, Qb = m.Q(a, a, b), m.Q(b, a, b)
            dens = np.where(ins, K.kf * eps ** (K.kf - 1) * (b - a) * Qa * Qb / 2 * T * tau ** 2 / (4 * PI ** 2 * np.maximum(gap, 1e-300)), 0.0)
            tot_f = float(np.sum(dens * w))
            tot_r = float(C["Cb"][q] * C["tot"][q])
            worst = max(worst, tot_f / tot_r)
            sl = np.where(ins & (a > 0), dT / (K.c1 * a + K.c2p * eps * (b - a)), np.inf)
            worst_slope = min(worst_slope, float(np.min(sl)))
            nbox += 1
    out = dict(k=k_s, nlat=nlat, corner_boxes=nbox, max_float_over_rigorous_total=worst,
               min_ratio_T0minusT_over_corner_majorant=worst_slope, choice=K.stats["corner_choice"])
    print(json.dumps(out))


if __name__ == "__main__":
    main(*(sys.argv[1:2] or ["3/2"]))
