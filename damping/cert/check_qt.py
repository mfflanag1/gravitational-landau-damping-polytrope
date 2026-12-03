"""Validation (floating point, not part of the proof): the rigorous Q and T enclosures of qeval.py contain the
rehearsal's floating-point values (damping/rehearsal/rehearsal.py Model, 90-node hat quadrature, nT = 400 Gauss)."""
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "rehearsal"))
import arbprep  # noqa: E402
import qeval  # noqa: E402
from rehearsal import Model  # noqa: E402


def main(k_s="3/2", npairs=60, seed=1):
    A, meta = arbprep.load(k_s)
    qe = qeval.QE(A, meta)
    m = Model(float(meta["kf"]), qpanels=True, nT=400)
    rng = np.random.default_rng(seed)
    J = meta["surf_lo"]
    ia = rng.integers(0, J // 2, npairs)
    ib = ia + 1 + (rng.random(npairs) * (J - 1 - ia)).astype(int)
    ia[:4] = [0, 0, 5, 3000]
    ib[:4] = [J, 100, 6, 3001]
    a = 0.5 * (qe.tL[ia] + qe.tH[ia])
    b = 0.5 * (qe.tL[ib] + qe.tH[ib])
    out = dict(k=k_s, npairs=int(npairs), float_T0=float(m.T0))
    Tf, _ = m.Tgap(a, b)
    for M in meta["nTs"]:
        t0 = time.time()
        Tl, Tu = qe.T_bounds(ia, ib, M)
        out["T_M%d" % M] = dict(violations=int(np.sum((Tf < Tl) | (Tf > Tu))), max_rel_width=float(np.max((Tu - Tl) / Tf)),
                               T0_bounds=[float(Tl[0]), float(Tu[0])], seconds=round(time.time() - t0, 1))
    sig = rng.random(npairs)
    viol, wid = 0, []
    for s in [sig, 0.0, 1.0, 1e-9, 1 - 1e-9, 0.5]:
        Qu = qe.Q(ia, ib, s, True)
        Ql = qe.Q(ia, ib, s, False)
        sv = np.broadcast_to(s, ia.shape)
        Qf = m.Q(a + sv * (b - a), a, b)
        viol += int(np.sum((Qf < Ql * (1 - 1e-10)) | (Qf > Qu * (1 + 1e-10))))
        wid.append(float(np.max((Qu - Ql) / Qf)))
    out["Q"] = dict(violations=viol, max_rel_width=max(wid))
    # theta profile check at a few pairs: that/T at nodes vs float orbit_t
    M = 512
    thL, thU, tbL, tbU = qe.profiles(ia[:10], ib[:10], M)
    tn, dn_, Tc = m.orbit_t(a[:10], b[:10], M, g=4)
    v = int(np.sum((tn < thL * (1 - 1e-9)) | (tn > thU * (1 + 1e-9))))
    tb = Tc[:, None] / 2 - tn
    v2 = int(np.sum((tb < tbL * (1 - 1e-9) - 1e-12) | (tb > tbU * (1 + 1e-9) + 1e-12)))
    out["profiles"] = dict(violations_that=v, violations_tbar=v2,
                           max_rel_width=float(np.max((thU[:, -1] - thL[:, -1]) / thL[:, -1])))
    print(json.dumps(out))
    return out


if __name__ == "__main__":
    main(*(sys.argv[1:2] or ["3/2"]))
