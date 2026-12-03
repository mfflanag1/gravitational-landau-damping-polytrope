"""Arb layer (python-flint, 160 bits): every rigorous input of the vectorised certificate, rounded outward to float64.

Steady state: cert3/steady.solve (paper Lemma 8.5, second-order two-sided step) on r_j = j r_end/n, t_j = r_j^2.
q-bounds:     period/cert/qbounds.QBounds -> cell bounds qL[c] <= q <= qH[c] and q1L[c] <= |q'| on [t_c, t_{c+1}].
Piecewise-linear bounding functions of q (DESIGN.md Sect. 2.1; q is convex for k >= 1/2, PROOFS.md Sect. 9 ingr. 3):
  upper  q_U on cell c: chord through U_c >= q(t_c), U_{c+1} >= q(t_{c+1}),  U_j = min_{i <= j} qH[min(i, n-1)];
  lower  q_L on cell c: tangent at t_{c+1}: qL[c] + q1L[c] (t_{c+1} - t),
  both written as  q_X(t) = Al - B (t - t_c) = Ar + B (t_{c+1} - t),  B >= 0,
  with exact (Arb) prefix integrals P0X[j] = int_0^{t_j} q_X, P1X[j] = int_0^{t_j} t q_X.
F(s) = 2 s y(sqrt s): F_lo, F_hi at nodes; F'(t_j) <= 2 yH_j - mL_j / r_j; cell maxima by the tangent at the left node.
Also: T0 lower bound from the edge_sup record, R_lo, M_hi, sigma-node tables sin^2(m pi/(2n)), |sin(pi m/K)|, the tail
constant, and the certified corner constants (period/cert/edge_sup_points*.jsonl, rounded outward by two ulps).
"""
import hashlib
import json
import math
import os
import sys
import time
from fractions import Fraction

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "period", "cert"))
import qbounds  # noqa: E402  (also puts cert3 and cert on sys.path)
from flint import arb, ctx  # noqa: E402
from steady import Polytrope, solve, lo, hi, PI  # noqa: E402

SOURCES = [os.path.join(ROOT, p) for p in ("period/cert/qbounds.py", "cert3/steady.py", "cert/certify.py")]

RECORDS = {
    "3/2": (os.path.join(ROOT, "period/cert/edge_sup_points_2026-11-27.jsonl"), 32000),
    "7/4": (os.path.join(ROOT, "period/cert/edge_sup_points_ext_2026-11-28.jsonl"), 64000),
    "2": (os.path.join(ROOT, "period/cert/edge_sup_points_ext_2026-11-28.jsonl"), 128000),
}
DEFAULT_GRID = {"3/2": ("1.0727", 32000), "7/4": ("1.3325", 32000), "2": ("1.6836", 32000)}


def sha(path):
    return hashlib.sha256(open(path, "rb").read()).hexdigest()


def f_dn(x):
    return math.nextafter(float(lo(x)), -math.inf)


def f_up(x):
    return math.nextafter(float(hi(x)), math.inf)


def frac(s):
    fr = Fraction(s)
    return arb(fr.numerator) / arb(fr.denominator)


def ab(xs):
    """list of balls -> (lo, hi) float arrays"""
    return np.array([f_dn(x) for x in xs]), np.array([f_up(x) for x in xs])


def corner_constants(k_s, rec_path, rec_n):
    """certified edge_sup constants (part (3) of paper Prop. 9.3), outward rounded"""
    rec = None
    for line in open(rec_path):
        d = json.loads(line)
        if d["k"] == k_s and d["n"] == rec_n and d["certified"]:
            rec = d
    if rec is None:
        raise ValueError("no certified edge_sup record for k=%s n=%d" % (k_s, rec_n))
    o = lambda x, s: math.nextafter(math.nextafter(x, s * math.inf), s * math.inf)  # noqa: E731
    out = dict(record=os.path.basename(rec_path), rec_n=rec_n, rec_r_end=rec["r_end"],
               Ua=o(rec["Ua_upper"], 1), Lb=o(rec["Lb_lower"], -1), ell=o(rec["ell_lower"], -1),
               A=o(rec["A"], -1), T0_lower=o(rec["T0_lower"], -1), rec_sha=sha(rec_path))
    c1 = arb(out["Lb"]) * arb(out["ell"]) - arb(out["Ua"])
    out["c1"] = f_dn(c1)
    out["c2"] = out["Lb"]
    if not out["c1"] > 0:
        raise ArithmeticError("corner slope c1 not positive")
    return out


def build(k_s, r_end_s=None, n=None, nphis=(512,), nTs=(256, 2048, 16384), K=2 ** 15, N=16, log=print):
    t_start = time.time()
    if r_end_s is None:
        r_end_s, n = DEFAULT_GRID[k_s]
    k = frac(k_s)
    if not (k >= 1):
        raise ValueError("this certificate needs k >= 1 (|phi'| = k eps^(k-1) bounded); implemented: k = 3/2, 7/4, 2")
    model = Polytrope(k, k)
    r, yL, yH, mL, mH = solve(model, frac(r_end_s), n)
    if not (yH[n] < 0):
        raise ArithmeticError("grid does not pass the surface")
    log("steady state solved (%.1fs)" % (time.time() - t_start))
    qb = qbounds.QBounds(model, r, yL, yH, mL, mH)
    log("q bounds (%.1fs)" % (time.time() - t_start))
    t = qb.t
    out = {}
    out["r_lo"], out["r_hi"] = ab(r)
    out["t_lo"], out["t_hi"] = ab(t)
    # node upper bounds U_j (non-increasing) and lower bounds qn_lo[j] <= q(t_j) (j >= 1: qL[j-1])
    U = []
    cur = None
    for j in range(n + 1):
        v = arb(hi(qb.qH[min(j, n - 1)]))
        cur = v if (cur is None or v < cur) else cur
        U.append(cur)
    qn_lo = [arb(lo(qb.qL[0]))] + [arb(lo(qb.qL[j - 1])) for j in range(1, n + 1)]
    out["U_lo"], out["U_hi"] = ab(U)
    out["qn_lo"] = ab(qn_lo)[0]
    # cell data of q_U and q_L, exact prefix integrals
    PU0, PU1, PL0, PL1 = [arb(0)], [arb(0)], [arb(0)], [arb(0)]
    AlU, ArU, BU, AlL, ArL, BL = [], [], [], [], [], []
    for c in range(n):
        d = t[c + 1] - t[c]
        alu, aru = U[c], U[c + 1]
        bu = (alu - aru) / d
        arl = arb(lo(qb.qL[c]))
        bl = arb(lo(qb.q1L[c]))
        bl = bl if bl > 0 else arb(0)
        all_ = arl + bl * d
        AlU.append(alu); ArU.append(aru); BU.append(bu); AlL.append(all_); ArL.append(arl); BL.append(bl)
        for (P0, P1, al, ar) in ((PU0, PU1, alu, aru), (PL0, PL1, all_, arl)):
            P0.append(P0[-1] + (al + ar) * d / 2)
            P1.append(P1[-1] + d * (al * (2 * t[c] + t[c + 1]) + ar * (t[c] + 2 * t[c + 1])) / 6)
    for nm, v in (("AlU", AlU), ("ArU", ArU), ("BU", BU), ("AlL", AlL), ("ArL", ArL), ("BL", BL),
                  ("P0U", PU0), ("P1U", PU1), ("P0L", PL0), ("P1L", PL1)):
        out[nm + "_lo"], out[nm + "_hi"] = ab(v)
    log("bounding functions and prefix sums (%.1fs)" % (time.time() - t_start))
    # F, F'
    F_lo = [2 * t[j] * yL[j] for j in range(n + 1)]
    F_hi = [2 * t[j] * yH[j] for j in range(n + 1)]
    Fp_hi = [arb(2) * model.kappa] + [2 * yH[j] - mL[j] / r[j] for j in range(1, n + 1)]
    out["F_lo"] = ab(F_lo)[0]
    out["F_hi"] = ab(F_hi)[1]
    out["Fp_hi"] = ab(Fp_hi)[1]
    Fcell = [F_hi[c] + (arb(hi(Fp_hi[c])) if hi(Fp_hi[c]) > 0 else arb(0)) * (t[c + 1] - t[c]) for c in range(n)]
    out["Fcell_hi"] = ab(Fcell)[1]
    surf_lo = max(j for j in range(n + 1) if yL[j] > 0)
    surf_hi = min(j for j in range(n + 1) if yH[j] < 0)
    jarg = max(range(n + 1), key=lambda j: float(F_lo[j].mid()))
    jmax = jarg
    while jmax < n and not (Fp_hi[jmax] < 0):
        jmax += 1
    if not (Fp_hi[jmax] < 0):
        raise ArithmeticError("F'(t_jmax) < 0 not certified")
    R_lo = r[surf_lo]
    M_hi = arb(hi(mH[n]))
    # tables
    tabs = {}
    for m_ in sorted(set(nphis) | set(nTs)):
        sig = [arb(0)] + [((PI * j / (2 * m_)).sin()) ** 2 for j in range(1, m_)] + [arb(1)]
        s_lo, s_hi = ab(sig)
        s_lo[0], s_hi[0], s_lo[-1], s_hi[-1] = 0.0, 0.0, 1.0, 1.0
        tabs["sig%d_lo" % m_], tabs["sig%d_hi" % m_] = s_lo, s_hi
        tabs["dphi%d" % m_] = np.array([f_dn(PI / m_), f_up(PI / m_)])
    sinK = ab([(PI * j / K).sin() for j in range(K + 1)])[1]
    sinK = np.minimum(np.abs(sinK), 1.0)
    sinK[0] = 0.0
    sinK[K // 2] = 1.0
    sinK[K] = 0.0
    # tail: sum_{n > N} 1/(n^2 (n^2 - 1)) <= int_N^inf = -1/2 log((N-1)/(N+1)) - 1/N
    ctail = -(arb(N - 1) / (N + 1)).log() / 2 - arb(1) / N
    cc = corner_constants(k_s, *RECORDS[k_s])
    c2p = 2 * arb(cc["c2"]) * R_lo / M_hi
    scal = dict(k=k_s, kf=float(Fraction(k_s)), r_end=r_end_s, n=n, K=K, N=N, surf_lo=surf_lo, surf_hi=surf_hi,
                jmax=jmax, R_lo=f_dn(R_lo), M_hi=f_up(M_hi), pi_lo=f_dn(PI), pi_hi=f_up(PI),
                fourpi2_lo=f_dn(4 * PI * PI), fourpi2_hi=f_up(4 * PI * PI), F32pi2_hi=f_up(32 * PI * PI),
                ctail_hi=f_up(ctail), c2p=f_dn(c2p), q0_hi=float(out["U_hi"][0]),
                nphis=list(nphis), nTs=list(nTs), corner=cc, prec=ctx.prec,
                sources={os.path.relpath(p, ROOT): sha(p) for p in SOURCES + [os.path.abspath(__file__)]},
                seconds=round(time.time() - t_start, 1))
    out.update(tabs)
    out["sinK_hi"] = sinK
    log("tables done (%.1fs)" % (time.time() - t_start))
    return out, scal


def content_hash(arrs):
    """sha256 over the array contents (sorted keys), independent of the npz container"""
    h = hashlib.sha256()
    for k in sorted(arrs):
        h.update(k.encode())
        h.update(np.ascontiguousarray(arrs[k]).tobytes())
    return h.hexdigest()


def load(k_s, cache_dir=None, **kw):
    """build or load the cached npz (keyed by the parameters and the sha256 of the Arb-layer sources)"""
    cache_dir = cache_dir or os.path.join(HERE, "cache")
    os.makedirs(cache_dir, exist_ok=True)
    r_end_s, n = kw.pop("r_end_s", None), kw.pop("n", None)
    if r_end_s is None:
        r_end_s, n = DEFAULT_GRID[k_s]
    key = json.dumps(dict(k=k_s, r_end=r_end_s, n=n, **{a: list(b) if isinstance(b, tuple) else b for a, b in kw.items()},
                          src=[sha(p) for p in SOURCES + [os.path.abspath(__file__)]],
                          record=sha(RECORDS[k_s][0])), sort_keys=True)     # trusted edge_sup input is part of the key
    h = hashlib.sha256(key.encode()).hexdigest()[:16]
    path = os.path.join(cache_dir, "arbprep_%s_%s.npz" % (k_s.replace("/", "_"), h))
    if os.path.exists(path):
        z = np.load(path, allow_pickle=False)
        arrs = {f: z[f] for f in z.files if f != "meta"}
        meta = json.loads(str(z["meta"]))
        meta["cache_file"] = os.path.basename(path)
        meta["cache_sha256"] = content_hash(arrs)
        return arrs, meta
    arrs, meta = build(k_s, r_end_s, n, **kw)
    tmp = "%s.tmp%d.npz" % (path[:-4], os.getpid())
    np.savez(tmp, meta=json.dumps(meta), **arrs)
    os.replace(tmp, path)                         # atomic: concurrent builders never see a partial file
    meta["cache_file"] = os.path.basename(path)
    meta["cache_sha256"] = content_hash(arrs)
    return arrs, meta


if __name__ == "__main__":
    a, m = load(sys.argv[1] if len(sys.argv) > 1 else "3/2")
    print(json.dumps({k: v for k, v in m.items() if k != "sources"}, indent=1))
