"""Lemma CE-d (PENDING2.md D1): closed-form lower bound of d_E T on DIAGONAL lattice boxes (b0 <= a1), i.e. boxes that
contain nearly circular orbits, where strip_cert.cE_boxes (which needs b0 > a1) does not apply.

For an orbit p = (a, b), a < b, in the box [a0, a1] x [b0, b1e]:
    d_E T >= 2 d_a T~/Q(a)                                   (paper Lemma dT(ii), Psi > 0 by Prop. mono2)
    d_a T~ = (1/2) int_0^pi Q_sigma^{-3/2} E_sigma[(1 - tau)|q'(t)|] dphi   (paper Lemma dT(i))
    Q_sigma <= q(a) <= q(a0)             (Q is a q-average over [a, b], q non-increasing)
    |q'(t)| >= |q'(b)| >= |q'(t_{ib1e})| >= BL_lo[ib1e]   (t <= b <= b1e; |q'| non-increasing, paper Lemma qprime)
    E_sigma[1 - tau] = (2 - sigma)/3,  int_0^pi (2 - sigma(phi))/3 dphi = pi/2   (sigma = (1 - cos phi)/2)
  hence  d_E T >= (pi/2) |q'|_lo q(a0)^{-5/2} =: cE_d(B).
q(a0) <= U_hi[ia0] (arbprep node upper bound, non-increasing).  All operations rounded downward.
Usage: python3 cE_diag.py '{"n_lat": 256, "nsamp": 8, "n_off": 400, "out": "logs/cE_diag_L256_v2.json"}'
       (prints the bound against float d_E T at random orbits of the diagonal boxes and of n_off random non-diagonal
        boxes; the validation is NOT rigorous)
"""
import os, sys, json
import numpy as np
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, ROOT + "/damping/cert")
sys.path.insert(0, HERE)
from ivl import up, dn  # noqa: E402


def cE_diag(K, ia0, ib1e):
    """rigorous lower bound of d_E T on boxes with lower a-node ia0 and upper (clipped) b-node ib1e"""
    A = K.A
    pi_lo = K.meta["pi_lo"]
    q0 = A["U_hi"][ia0]
    g = np.maximum(A["BL_lo"][np.minimum(ib1e, len(A["BL_lo"]) - 1)], 0.0)
    q52 = up(up(q0 * q0) * up(np.sqrt(q0)))
    return dn(dn(dn(pi_lo * 0.5) * g) / q52)


def main(n_lat=256, nr=128, nsamp=3, n_off=0, out=""):
    import kernel
    for p in ("/probe", "/damping/probe", "/damping/embedded"):
        sys.path.insert(0, ROOT + p)
    from orbits import Orbits
    K = kernel.Kernel("3/2", n_lat=n_lat, nr=nr, nphi=512, N=16, MT=(256, 2048, 16384), gap_tol=0.1, refine_depth=6,
                      log=lambda *a: None)
    B = K.lattice_boxes(range(K.n_lat))
    S = K.box_weights({k: B[k] for k in ("ia0", "ia1", "ib0", "ib1")} | {"parent": np.arange(B["ia0"].size)})
    diag = (~S["empty"]) & (S["ib0"] <= S["ia1"])
    nd = int(diag.sum())
    sel = np.where(diag)[0]
    if n_off:                       # the bound holds on every box: also check random non-diagonal boxes
        off = np.where((~S["empty"]) & (S["ib0"] > S["ia1"]))[0]
        sel = np.concatenate([sel, np.random.default_rng(7).choice(off, min(n_off, off.size), replace=False)])
    ia0, ia1, ib0, ib1e = S["ia0"][sel], S["ia1"][sel], S["ib0"][sel], S["ib1e"][sel]
    c = cE_diag(K, ia0, ib1e)
    o = Orbits(1.5)
    qe = K.qe
    # float d_E T at a few orbits per box (a < b inside the box)
    viol, ratios, isdiag = 0, [], []
    rng = np.random.default_rng(5)
    for i in range(ia0.size):
        a_lo, a_hi = qe.tH[ia0[i]], qe.tL[ia1[i]]
        b_lo, b_hi = qe.tH[ib0[i]], qe.tL[ib1e[i]]
        for _ in range(nsamp):
            a = a_lo + (a_hi - a_lo) * rng.random()
            b = max(b_lo, a) + (b_hi - max(b_lo, a)) * rng.random()
            if b <= a * (1 + 1e-6):
                continue
            Fa, Fb = o.Fs(a), o.Fs(b)
            e = (Fb - Fa) / (2 * (b - a))
            if e <= 1e-6:
                continue
            L = max((b * Fa - a * Fb) / (b - a), 0.0)
            ec = float(o.ecirc_of_L(np.array([L]))[0][0])
            if not e < ec * (1 - 1e-5):
                continue
            h = min(1e-7, (ec - e) * 0.1, e * 0.1)           # stay inside the line segment ]E_c(L), E0[
            d = (o.T(np.array([e - h]), np.array([L]))[0] - o.T(np.array([e + h]), np.array([L]))[0]) / (2 * h)
            ratios.append(c[i] / d)
            isdiag.append(i < nd)
            viol += int(c[i] > d)
    r, dg = np.array(ratios), np.array(isdiag, bool)
    res = dict(n_lat=n_lat, diagonal_boxes=nd, offdiag_boxes_checked=int(ia0.size - nd), cE_d_min=float(c[:nd].min()),
               cE_d_median=float(np.median(c[:nd])), checked=int(r.size), checked_diag=int(dg.sum()), violations=viol,
               ratio_min=float(r.min()), ratio_median=float(np.median(r)), ratio_q10=float(np.quantile(r, 0.1)),
               ratio_max=float(r.max()), diag_ratio_min=float(r[dg].min()), diag_ratio_max=float(r[dg].max()),
               note="float validation, NOT rigorous: ratio = rigorous c_E^d(B) / float d_E T at random orbits of B")
    if (~dg).any():
        res.update(off_ratio_min=float(r[~dg].min()), off_ratio_max=float(r[~dg].max()))
    import hashlib
    res["sources"] = {f: hashlib.sha256(open(os.path.join(HERE, f), "rb").read()).hexdigest() for f in ("cE_diag.py",)}
    print(json.dumps(res))
    if out:
        json.dump(res, open(os.path.join(HERE, out), "w"), indent=1)


if __name__ == "__main__":
    main(**(json.loads(sys.argv[1]) if len(sys.argv) > 1 else {}))
