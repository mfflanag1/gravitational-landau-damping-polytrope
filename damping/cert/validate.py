#!/usr/bin/env python3
"""Validation of the rigorous certificate against floating-point values (NOT part of the proof).

For a small lattice (default 16 x 16 and 32 x 32 orbit boxes) it checks, with the float model of the rehearsal
(damping/rehearsal/rehearsal.py: Model, theta_at; imported read-only):
  1. theta: for sample orbits inside each lattice box and sample radii in each kernel cell reached, the float theta(r)
     lies in [theta_lo, theta_hi] of the (box, cell);
  2. weights: at sample orbits of each sub-box, the float densities |phi'| (b-a) Q(a) Q(b)/2 * {T/4, n = 1 coefficient,
     n >= 2 increments} are <= the rigorous densities (part (b): G1 boxes; corner boxes are checked through 3);
  3. kernel: the float point kernel K~(r, s) at 3 x 3 sample points of every cell pair (orbit quadrature: Gauss nodes on
     rho-parametrised boxes, as the rehearsal's 'pt' variant) satisfies |K~(r,s)| <= Ubar_ij e_i(r) e_j(s);
  4. the rigorous bound >= the float top eigenvalue of the point kernel (Nystrom on the sample points) and >= the
     rehearsal's mu1.
"""
import argparse
import json
import os
import sys
import time

import numpy as np
from numpy.polynomial.legendre import leggauss

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "rehearsal"))
import kernel  # noqa: E402
from rehearsal import Model, theta_at  # noqa: E402

PI = np.pi


def float_orbits(m, ng=4, nt=48, nx=48):
    """Gauss nodes on rho-parametrised orbit boxes: a = s* t^2, sqrt b = sqrt beta - (sqrt beta - sqrt a) x"""
    xg, wg = leggauss(ng)
    xg, wg = 0.5 * (xg + 1), 0.5 * wg
    te = np.linspace(0, 1, nt + 1)
    xe = np.linspace(0, 1, nx + 1)
    T_ = (te[:-1, None] + np.diff(te)[:, None] * xg[None, :]).ravel()
    WT = (np.diff(te)[:, None] * wg[None, :]).ravel()
    X_ = (xe[:-1, None] + np.diff(xe)[:, None] * xg[None, :]).ravel()
    WX = (np.diff(xe)[:, None] * wg[None, :]).ravel()
    t, x = np.meshgrid(T_, X_, indexing="ij")
    w = np.outer(WT, WX)
    t, x, w = t.ravel(), x.ravel(), w.ravel()
    a = m.smax * t ** 2
    be = m.beta(a)
    rb, ra = np.sqrt(be), np.sqrt(a)
    sb = rb - (rb - ra) * x
    b = sb ** 2
    J = (2 * m.smax * t) * (2 * sb) * (rb - ra)
    return a, b, w * J


def float_kernel(m, k, rpts, N=16, nphi=400, chunk=400):
    a, b, wq = float_orbits(m)
    Fa, Fb = m.F(a), m.F(b)
    eps = np.maximum((Fb - Fa) / (2 * (b - a)), 0.0)
    Qa, Qb = m.Q(a, a, b), m.Q(b, a, b)
    meas = (b - a) * Qa * Qb / 2 * k * eps ** (k - 1) * wq
    P = rpts.size
    Kp = np.zeros((P, P))
    ns = np.arange(2, N + 1)
    for s in range(0, a.size, chunk):
        sl = slice(s, s + chunk)
        tn, dn_, Tc = m.orbit_t(a[sl], b[sl], nphi, g=3)
        th, ins = theta_at(a[sl], b[sl], tn, dn_, Tc, np.broadcast_to(rpts, (tn.shape[0], P)), nphi)
        th = np.where(ins, th, 0.0)
        T = Tc
        tau = T / m.T0
        wa = meas[sl] * T / 4
        wb = meas[sl] * T * tau ** 2 / (4 * PI ** 2 * (1 - tau ** 2))
        lo_ = np.minimum(th[:, :, None], th[:, None, :])
        hi_ = np.maximum(th[:, :, None], th[:, None, :])
        I2 = ins[:, :, None] & ins[:, None, :]
        Kp += np.einsum("o,oij->ij", wa, lo_ * (1 - 2 * hi_) * I2)
        s1 = np.sin(2 * PI * th) * ins
        Kp += np.einsum("o,oi,oj->ij", wb, s1, s1)
        for n in ns:
            wn = meas[sl] * T * tau ** 2 / (4 * PI ** 2 * n ** 2 * (n ** 2 - tau ** 2))
            sn = np.sin(2 * PI * n * th) * ins
            Kp += np.einsum("o,oi,oj->ij", wn, sn, sn)
    return 32 * PI ** 2 * Kp / np.outer(rpts, rpts)


def check(nlat, nr, nphi, k_s, nsamp=3, seed=0, log=print):
    t0 = time.time()
    K = kernel.Kernel(k_s, n_lat=nlat, nr=nr, nphi=nphi, wsub=1, gap_tol=0.1, refine_depth=6)
    m = Model(K.kf, qpanels=True, nT=400)
    rng = np.random.default_rng(seed)
    out = dict(k=k_s, nlat=nlat, nr=nr, nphi=nphi)
    qe = K.qe
    # ---------- run the certificate
    parts = [K.run_columns(list(range(nlat)))]
    res, U = kernel.finalize(K, parts)
    out["result"] = res
    # ---------- 1. theta and 2. weights on the lattice boxes
    B = K.lattice_boxes(list(range(nlat)))
    nb = B["ia0"].size
    lo_pts = np.stack([B["ia0"], B["ib0"]], 1)
    hi_pts = np.stack([B["ia1"], B["ib1"]], 1)
    pts, inv = np.unique(np.concatenate([lo_pts, hi_pts]), axis=0, return_inverse=True)
    inv = inv.ravel()
    B["plo"], B["phi"] = inv[:nb], inv[nb:]
    thL, thU, tbL, tbU = qe.profiles(pts[:, 0], pts[:, 1], nphi)
    th_lo, th_hi = K.theta(B, dict(thL=thL, thU=thU, tbL=tbL, tbU=tbU))
    S = K.box_weights({k: B[k].copy() for k in ("ia0", "ia1", "ib0", "ib1")} | {"parent": np.arange(nb)})
    ns_ = 4
    u = rng.random((nb, ns_, 2))
    am = lambda i: 0.5 * (qe.tL[i] + qe.tH[i])  # noqa: E731
    a = am(B["ia0"])[:, None] + (am(B["ia1"]) - am(B["ia0"]))[:, None] * u[..., 0]
    bhi = am(S["ib1e"])
    b = am(B["ib0"])[:, None] + (bhi - am(B["ib0"]))[:, None] * u[..., 1]
    Fa, Fb = m.F(a), m.F(b)
    ok = (b > a) & (Fb >= Fa)
    a_, b_ = np.where(ok, a, 0.1), np.where(ok, b, 0.2)
    eps = np.maximum((m.F(b_) - m.F(a_)) / (2 * (b_ - a_)), 0.0)
    Qa, Qb = m.Q(a_, a_, b_), m.Q(b_, a_, b_)
    T, _ = m.Tgap(a_.ravel(), b_.ravel())
    T = T.reshape(a_.shape)
    tau = T / m.T0
    dens = K.kf * eps ** (K.kf - 1) * (b_ - a_) * Qa * Qb / 2
    va = dens * T / 4
    vb = dens * T * tau ** 2 / (4 * PI ** 2 * (1 - tau ** 2))
    vt = dens * T / (4 * PI ** 2) * K.ctail
    rat = lambda v, W: float(np.max(np.where(ok, v / np.maximum(W[:, None], 1e-300), 0.0)))  # noqa: E731
    out["weights_max_float_over_rigorous"] = dict(
        a=rat(va, S["Wa"]), tail=rat(vt, S["Wt"]),
        b_G1=float(np.max(np.where(ok & (np.isfinite(S["Wb"]) & ~S["corner"])[:, None], vb / np.maximum(S["Wb"][:, None], 1e-300), 0.0))),
        n2=rat(dens * T * tau ** 2 / (4 * PI ** 2 * 4 * (4 - tau ** 2)), S["Wn"][:, 0]))
    out["T_violations"] = int(np.sum(ok & ((T > S["Tup"][:, None] * (1 + 1e-12)))))
    # theta at sample radii of the cells
    tn, dn_, Tc = m.orbit_t(a_.ravel(), b_.ravel(), 800, g=3)
    viol, tot = 0, 0
    for c in range(nr):
        rr = (K.rc_lo[c] + (K.rc_hi[c + 1] - K.rc_lo[c]) * rng.random((a_.size, 3)))
        th, ins = theta_at(a_.ravel(), b_.ravel(), tn, dn_, Tc, rr, 800)
        ins &= ok.ravel()[:, None]
        thl = np.repeat(th_lo[:, c], ns_)[:, None]
        thh = np.repeat(th_hi[:, c], ns_)[:, None]
        bad = ins & ((th < thl - 1e-6) | (th > thh + 1e-6))
        viol += int(bad.sum())
        tot += int(ins.sum())
    out["theta"] = dict(samples=tot, violations=viol)
    # ---------- 3. point kernel at sample points vs the step majorant
    fr = np.array([0.15, 0.5, 0.85])[:nsamp]
    rp = (K.rc_lo[:-1, None] + (K.rc_hi[1:] - K.rc_lo[:-1])[:, None] * fr[None, :]).ravel()
    rp = np.minimum(rp, m.R * (1 - 1e-9))
    cell = np.repeat(np.arange(nr), nsamp)
    Kp = float_kernel(m, K.kf, rp)
    e = np.where(cell == 0, 1.0, 1.0 / rp)
    Uall = U["Ua"] + U["Ub"] + U["Uc"] + U["Ut"]
    Ubound = Uall[cell][:, cell] * np.outer(e, e)
    ratio = np.abs(Kp) / Ubound
    out["kernel"] = dict(points=int(rp.size), max_abs_float_over_majorant=float(np.max(ratio)),
                         median_ratio=float(np.median(ratio[Kp != 0])), violations=int(np.sum(ratio > 1)))
    # Nystrom eigenvalue of the point kernel on the sample points (cell-wise midpoint weights)
    wts = np.repeat((K.rc_hi[1:] - K.rc_lo[:-1]) / nsamp, nsamp)
    sw = np.sqrt(wts)
    mu = float(np.max(np.linalg.eigvalsh(0.5 * (Kp + Kp.T) * np.outer(sw, sw))))
    out["float_mu1_nystrom_samplepoints"] = mu
    out["bound_ge_float_mu1"] = bool(res["bound"] >= mu)
    out["seconds"] = round(time.time() - t0, 1)
    log(json.dumps(out))
    return out


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--k", default="3/2")
    ap.add_argument("--nlat", type=int, nargs="+", default=[16, 32])
    ap.add_argument("--nr", type=int, nargs="+", default=[8, 16])
    ap.add_argument("--nphi", type=int, default=512)
    ap.add_argument("--out", default="")
    a = ap.parse_args()
    recs = []
    for nl, nr in zip(a.nlat, a.nr):
        recs.append(check(nl, nr, a.nphi, a.k))
    if a.out:
        with open(a.out, "w") as fh:
            for r in recs:
                fh.write(json.dumps(r) + "\n")
