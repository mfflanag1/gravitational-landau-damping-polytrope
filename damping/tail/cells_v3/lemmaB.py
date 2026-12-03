"""Box form of TAIL.md Lemma L for the window trace near the pole (TRACECELLS.md Lemmas B, D, X', O, Q0).  k = 3/2.

Hardened to v6 rigour:
  - Directed pairwise reductions (dir_ops.sum_dir) everywhere — zero BLAS @, zero inflate_up/dn, zero 2^-40 allowances;
  - Zero double roundings inside up()/dn()/sqrt_up()/sqrt_dn();
  - Corrected shell constants (pi^4/4 in shin and shout) and corrected shout denominator (d = B0 - A1, plus sin^2<=1 cap);
  - Sharper proved inner-turning global cap H = 2 sqrt(2) pi k1 + tk2 * nu (since sup_{alpha>0} F(alpha) < 1/2);
  - Explicit guards on underflow in f_I, out-of-range index in qprime_lo, and diagonal/degenerate boxes in Lemma D;
  - MF-1 mixed-box soundness fix (cells_v2): when both `has` (meeting lines M) and `Xpos` (missing lines X) hold on a
    box B, combine post-integration branch bounds via their outward-rounded sum `up(O_M + O_X)` rather than max(O_M, O_X),
    justified by int_{B cap M} f + int_{B cap X} f <= O_M + O_X;
  - S10 fail-closed guards (cells_v3): `log_up` maps non-positive/NaN -> +inf; zero-rounding positive-denominator guards
    on `w0`, `wo`, `U1`, `inv_A0`, shells, interior ratios, and `ptX`; NaN-to-int cast guards on `ub` and `ui`
    (selecting conservative index MS = Q1 and failing closed); and non-negativity / non-NaN output guards.
"""
import os
import sys
from fractions import Fraction as Fr

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import frozen_imports as FI  # noqa: E402,F401
from ivl import up, dn  # noqa: E402
import dir_ops  # noqa: E402
from dir_ops import fup, fdn, sqrt_up, sqrt_dn, sum_dir, SQRT2_HI, SQRT2_LO  # noqa: E402

# Exact IEEE binary64 outward enclosure of Euler's e = 2.71828182845904523536...
# Verified: Fr(E_LO) = 6121026514868073/2^51 = 2.71828182845904509079... < e < 2.71828182845904553488... = Fr(E_HI).
E_LO = 2.718281828459045
E_HI = float(np.nextafter(E_LO, np.inf))
MS = 16                                             # sigma cells for oscillation bounds / Q grid (power of 2)
JT = 32                                             # tau steps for oscillation bounds (power of 2)
C0237 = float(up(fup(Fr(2, 3)) / dn(2.0 * SQRT2_LO)))   # >= (2/3) 2^(-3/2) = 1/(3 sqrt(2))
_STEP = None
DEBUG = None                                        # set to {} to collect per-box pieces


def log_up(y):
    """Upper bound of log^+(y) for y > 0 via log(y) <= 64 (y^(1/64) - 1) with directed sqrt_up;
    0.0 for 0 < y <= 1; +inf for y <= 0 or NaN (S10 fail-closed guard)."""
    y = np.asarray(y, dtype=float)
    bad = np.isnan(y) | (y <= 0.0)
    z = np.where(y > 1.0, y, 1.0)
    for _ in range(6):
        z = sqrt_up(z)
    v = up(64.0 * up(z - 1.0))
    return np.where(bad, np.inf, np.where(y > 1.0, np.where(np.isfinite(v), v, np.inf), 0.0))


def step_masses():
    """P_up[m, j] >= P_{sigma_m}([tau_j, tau_{j+1}]),  P_lo[m, j] <= P_{sigma_{m+1}}(...),  sigma_m = m/MS, tau_j = j/JT
    (exact rationals via dir_ops.hat_cdf, then outward rounding)."""
    global _STEP
    if _STEP is None:
        hc = dir_ops.hat_cdf
        taus = [Fr(j, JT) for j in range(JT + 1)]
        Pu = np.zeros((MS, JT), dtype=float)
        Pl = np.zeros((MS, JT), dtype=float)
        for m in range(MS):
            Fu = [hc(Fr(m, MS), x) for x in taus]
            Fl = [hc(Fr(m + 1, MS), x) for x in taus]
            for j in range(JT):
                Pu[m, j] = fup(Fu[j + 1] - Fu[j])
                Pl[m, j] = fdn(Fl[j + 1] - Fl[j])
        _STEP = (Pu, Pl)
    return _STEP


def f_I(nu0, k, C, X):
    """sup_{0 < nu <= nu0} I(k nu^2, C, X)/nu,  I(K, C, X) = int_0^X min(K/x, C) dx  (TRACECELLS.md Lemma B(i))."""
    nu0, k, C, X = (np.asarray(v, dtype=float) for v in (nu0, k, C, X))
    pos = (nu0 > 0.0) & (k > 0.0) & (C > 0.0) & (X > 0.0)
    glob = up(2.0 * sqrt_up(up(up(up(k * C) * X) / E_LO)))
    k2u = up(k * up(nu0 * nu0))
    k2d = dn(k * dn(nu0 * nu0))
    inc = up(k2u * E_HI) <= dn(C * X)
    with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
        ratio = up(up(C * X) / np.where(k2d > 0.0, k2d, 1.0))
        val = up(up(k * nu0) * up(1.0 + log_up(ratio)))
    # If k*nu0^2 underflows to <= 0 while pos is True, fall back conservatively to glob (never 0.0);
    # any NaN input returns +inf conservatively (defense in depth).
    val = np.where(k2d > 0.0, val, glob)
    res = np.where(pos, np.where(inc, np.minimum(val, glob), glob), 0.0)
    bad = np.isnan(nu0) | np.isnan(k) | np.isnan(C) | np.isnan(X) | np.isnan(res)
    return np.where(bad, np.inf, res)


def qprime_up(ctx, t):
    """Upper bound of |q'(t')| for every t' >= t >= 0: |q'| non-increasing (paper Lemma qprime), left chord slope for
    c >= 1, and |q'(t')| <= |q'(0)| = (3/10) pi^6 (TRACECELLS.md Lemma Q0)."""
    A, tL, tH = ctx.K.A, ctx.tL, ctx.tH
    pi2 = up(ctx.pi_hi * ctx.pi_hi)
    pi6 = up(up(pi2 * pi2) * pi2)
    q0 = up(fup(Fr(3, 10)) * pi6)
    c = np.clip(np.searchsorted(tH, t, side="right") - 1, 0, ctx.qe.n)
    cc = np.maximum(c, 1)
    cm = cc - 1
    dt = dn(tL[cc] - tH[cm])
    ok = (c >= 1) & (dt > 0.0)
    with np.errstate(divide="ignore", invalid="ignore"):
        ch = up(up(A["U_hi"][cm] - A["qn_lo"][cc]) / np.where(ok, dt, 1.0))
    return np.where(ok, np.minimum(ch, q0), q0)


def qprime_lo(ctx, t):
    """Lower bound of |q'(t')| for every t' <= t: |q'(t')| >= |q'(t_{c+1})| >= BL_lo[c] when t_L[c] <= t < t_L[c+1],
    and 0.0 if t >= t_L[len(BL_lo)]."""
    A, tL = ctx.K.A, ctx.tL
    nbl = len(A["BL_lo"])
    c = np.searchsorted(tL, t, side="right") - 1
    in_rng = (c >= 0) & (c < nbl)
    cc = np.clip(c, 0, nbl - 1)
    return np.where(in_rng, np.maximum(A["BL_lo"][cc], 0.0), 0.0)


def Qlow(ctx, ia, ib, sig):
    """Lower bound of Q_sigma(a'', b'') for all a'' <= t_ia, b'' <= t_ib (Q non-increasing in a, b, sigma); for ib <= ia
    uses q(b'') >= q(t_ib) >= qn_lo[ib]."""
    ia, ib = np.broadcast_arrays(np.asarray(ia), np.asarray(ib))
    sig = np.asarray(sig, dtype=float)
    shp = np.broadcast_shapes(ia.shape, sig.shape)
    ia2, ib2, sg = np.broadcast_to(ia, shp), np.broadcast_to(ib, shp), np.broadcast_to(sig, shp)
    out = np.broadcast_to(ctx.K.A["qn_lo"][ib2], shp).copy()
    ok = ib2 > ia2
    if ok.any():
        out[ok] = np.maximum(ctx.qe.Q(ia2[ok], ib2[ok], sg[ok], False), out[ok])
    return out


def Qhigh(ctx, ia, ib, sig):
    """Upper bound of Q_sigma(a'', b'') for all a'' >= t_ia, b'' >= t_ib; for ib <= ia uses q(a'') <= U_hi[ia]."""
    ia, ib = np.broadcast_arrays(np.asarray(ia), np.asarray(ib))
    sig = np.asarray(sig, dtype=float)
    shp = np.broadcast_shapes(ia.shape, sig.shape)
    ia2, ib2, sg = np.broadcast_to(ia, shp), np.broadcast_to(ib, shp), np.broadcast_to(sig, shp)
    out = np.broadcast_to(ctx.K.A["U_hi"][ia2], shp).copy()
    ok = ib2 > ia2
    if ok.any():
        out[ok] = np.minimum(ctx.qe.Q(ia2[ok], ib2[ok], sg[ok], True), out[ok])
    return out


def osc(ctx, ja0, ja1, jb0, jb1):
    """o_a >= osc_sigma kappa_a, o_b >= osc_sigma kappa_b for every orbit (a'', b'') in [t_ja0, t_ja1] x [t_jb0, t_jb1]
    (TRACECELLS.md Lemma O). Uses directed pairwise sums (sum_dir) — zero BLAS @."""
    tL, tH = ctx.tL, ctx.tH
    Pu, Pl = step_masses()
    sm = np.arange(MS + 1) / MS                                         # exact dyadic floats (MS = 16)
    Qu = Qhigh(ctx, ja0[:, None], jb0[:, None], sm[None, :MS])           # Q(sigma_m) upper, min corner
    Ql = Qlow(ctx, ja1[:, None], jb1[:, None], sm[None, 1:])             # Q(sigma_{m+1}) lower, max corner
    tau = np.arange(JT + 1) / JT                                        # exact dyadic floats (JT = 32)
    t_lo_grid = tau[:JT]
    t_hi_grid = tau[1:]
    w_u = 1.0 - t_lo_grid                                               # exact dyadic
    w_l = 1.0 - t_hi_grid                                               # exact dyadic
    alo, blo = tL[ja0][:, None], tL[jb0][:, None]
    ahi, bhi = tH[ja1][:, None], tH[jb1][:, None]
    tmin = np.maximum(dn(dn(alo * w_u[None, :]) + dn(blo * t_lo_grid[None, :])), 0.0)
    tmax = up(up(ahi * w_l[None, :]) + up(bhi * t_hi_grid[None, :]))
    qu = qprime_up(ctx, tmin)                                            # (nb, JT)
    ql = qprime_lo(ctx, tmax)
    qu_w = up(qu * w_u[None, :])
    ql_w = dn(ql * w_l[None, :])
    nb = ja0.size
    Eau = np.empty((nb, MS), dtype=float)
    Eal = np.empty((nb, MS), dtype=float)
    Esu = np.empty((nb, MS), dtype=float)
    Esl = np.empty((nb, MS), dtype=float)
    for m in range(MS):
        Eau[:, m] = sum_dir(up(qu_w * Pu[m]), up)
        Eal[:, m] = sum_dir(dn(ql_w * Pl[m]), dn)
        Esu[:, m] = sum_dir(up(qu * Pu[m]), up)
        Esl[:, m] = sum_dir(dn(ql * Pl[m]), dn)
    with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
        kau = up(up(0.5 * Eau) / Ql)
        kal = np.maximum(dn(dn(0.5 * Eal) / Qu), 0.0)
        ksu = up(up(0.5 * Esu) / Ql)
        ksl = np.maximum(dn(dn(0.5 * Esl) / Qu), 0.0)
    oa = np.maximum(up(kau.max(1) - kal.min(1)), 0.0)
    os_ = np.maximum(up(ksu.max(1) - ksl.min(1)), 0.0)
    oa = np.where(np.isfinite(oa), oa, np.inf)
    os_ = np.where(np.isfinite(os_), os_, np.inf)
    ob = up(os_ + oa)
    return oa, ob


def bound(ctx, n, idx, tlo_n, thi_n, lam_lo, G, k0, k1, has, Xpos, NB, NP):
    """Per-box upper bound (without 32 pi^2) of the window-trace integral over box idx[i] for index n, valid for every
    lambda in the cell; inf where no bound applies.  Also returns diagnostics."""
    from trace_cell import RangeOp
    B, st = ctx.B, ctx.st
    tL, tH = ctx.tL, ctx.tH
    m = idx.size
    nf = float(n)
    out = np.full(m, np.inf, dtype=float)
    ia0, ia1, ib0, ib1e = B["ia0"][idx], B["ia1"][idx], B["ib0"][idx], B["ib1e"][idx]
    a0, a1, b0, b1 = tL[ia0], tH[ia1], tL[ib0], tH[ib1e]
    Tlo, Tup = B["Tlo"][idx], B["Tup"][idx]
    # ---- c_E on the band hull: every segment orbit of p in B has L in L(B) and T in [T_lo(B), thi_n]
    cE = np.empty(m, dtype=float)
    order = np.argsort(Tlo, kind="stable")
    for grp in np.array_split(order, min(32, m)):
        if grp.size == 0:
            continue
        Tb = float(Tlo[grp].min())
        band = np.where((B["Tup"] >= Tb) & (B["Tlo"] <= thi_n))[0]
        band = band[np.argsort(B["Llo"][band], kind="stable")]
        pm = np.maximum.accumulate(B["Lhi"][band])
        q1 = np.searchsorted(B["Llo"][band], B["Lhi"][idx[grp]], side="right")
        q0 = np.searchsorted(pm, B["Llo"][idx[grp]], side="left")
        if np.any(q1 <= q0):
            raise ArithmeticError("box outside its own band")
        cE[grp] = RangeOp(B["cE"][band], np.minimum)(q0, q1)
    cE = np.where((cE > 0.0) & np.isfinite(cE), cE, np.nan)
    kap = up(Tup / dn(lam_lo * dn(tlo_n + Tlo)))
    Dmax = np.maximum(up(thi_n - Tlo), 0.0)
    dEm = up(Dmax / cE)
    num = up(nf * dEm)
    meas = up(B["Wd0"][idx] * B["area"][idx])
    diag = dict(cE_min=float(np.nanmin(cE)) if np.isfinite(cE).any() else None)
    # ---- X-lines
    OX = np.zeros(m, dtype=float)
    xi = np.where(Xpos)[0]
    if xi.size:
        ell = np.maximum(up(B["ehi"][idx[xi]] - B["elo"][idx[xi]]), 0.0)
        dL = np.maximum(up(B["Lhi"][idx[xi]] - B["Llo"][idx[xi]]), 0.0)
        kN = up(up(1.5 * kap[xi]) * NB[xi])
        cEx = cE[xi]
        cEx_ok = np.isfinite(cEx) & (cEx > 0.0)
        with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
            lineX = np.where(cEx_ok, up(up(dL * kN) * up(up(2.0 * sqrt_up(ell)) / np.where(cEx_ok, cEx, 1.0))), np.inf)
            elo = B["elo"][idx[xi]]
            d_ptx = dn(np.where(cEx_ok, cEx, 1.0) * sqrt_dn(np.maximum(elo, 0.0)))
            ptx_ok = cEx_ok & (elo > 0.0) & (d_ptx > 0.0)
            ptX = np.where(ptx_ok,
                           up(up(up(B["Jup"][idx[xi]] * B["area"][idx[xi]]) * kN) / np.where(ptx_ok, d_ptx, 1.0)),
                           np.inf)
        OX_v = np.minimum(lineX, ptX)
        OX[xi] = np.where(np.isfinite(OX_v) & (OX_v >= 0.0), OX_v, np.inf)
    # ---- M-lines: partner hull
    OM = np.zeros(m, dtype=float)
    mi = np.where(has)[0]
    diag.update(M_boxes=int(mi.size), diag_boxes=0, narrow_boxes=0, fail_M=0)
    if mi.size:
        ia0G, ib1G = B["ia0"][G], B["ib1e"][G]
        ja0 = RangeOp(ia0G, np.minimum)(k0[mi], k1[mi])                 # a' >= t_ja0
        jb1 = RangeOp(ib1G, np.maximum)(k0[mi], k1[mi])                 # b' <= t_jb1
        jb1 = np.maximum(jb1, ib1e[mi])
        apl, bph = tL[ja0], tH[jb1]
        I = idx[mi]
        oa, ob = osc(ctx, ja0, ia1[mi], ib0[mi], jb1)
        sg = np.arange(MS + 1) / MS
        Qg = Qlow(ctx, ia1[mi][:, None], jb1[:, None], sg[None, :])     # Q_sigma lower at max corner on sigma grid
        Q0l, Q1l = Qg[:, 0], Qg[:, MS]
        Q0h = Qhigh(ctx, ja0, ib0[mi], np.zeros(mi.size))               # Q_0 upper at min corner (for |A~ - B~|)
        Q1h = Qhigh(ctx, ja0, ib0[mi], np.ones(mi.size))                # Q_1 upper at min corner (for |A~ - B~|)
        Tl = Tlo[mi]
        dlo = dn(b0[mi] - a1[mi])
        nondiag = dlo > 0.0
        OMm = np.full(mi.size, np.inf, dtype=float)
        # Caps per kernel cell (c >= 1): |s_n(p)| <= capB, |s_n(p')| <= capP (theta enclosures)
        kl = B["kl"][I][:, 1:].astype(np.int64)
        kh = B["kh"][I][:, 1:].astype(np.int64)
        capB = np.where(ctx.anyr[I][:, 1:], st.abs_sup(n * kl, n * kh), 0.0)
        aG = ctx.anyr[G][:, 1:]
        KL = RangeOp(np.where(aG, B["kl"][G][:, 1:], np.uint16(65535)), np.minimum)(k0[mi], k1[mi]).astype(np.int64)
        KH = RangeOp(np.where(aG, B["kh"][G][:, 1:], np.uint16(0)), np.maximum)(k0[mi], k1[mi]).astype(np.int64)
        okP = KL <= KH
        capP = np.where(okP, st.abs_sup(n * np.where(okP, KL, 0), n * np.where(okP, KH, 0)), 0.0)
        Cc = np.minimum(up(up(capB + capP) ** 2), 4.0)
        Ccap = 4.0
        nu = num[mi]
        pi_hi = ctx.pi_hi
        pi2 = up(pi_hi * pi_hi)
        pi4_4 = up(up(pi2 * pi2) * 0.25)                                # >= pi^4 / 4 (shell constant)
        fp2, ep2 = ctx.FP2_hi, ctx.EP2_hi                               # 4 pi^2, 8 pi^2 (upper)
        twop = up(2.0 * pi_hi)
        # ---------------- non-diagonal boxes: Lemma B
        j = np.where(nondiag)[0]
        if j.size:
            d = dlo[j]
            A1, B0, B1, A0 = a1[mi][j], b0[mi][j], b1[mi][j], a0[mi][j]
            ap, bp = apl[j], bph[j]
            T = Tl[j]
            Q0, Q1 = Q0l[j], Q1l[j]
            ah = up(2.0 / dn(d * Q0))                                   # alpha_E <= ah * a
            bh = up(up(2.0 * bp) / dn(d * Q1))                          # beta_E <= bh
            shp = up(up(oa[j] * up(ah * A1)) + up(ob[j] * bh))          # o_a alpha_E + o_b beta_E
            den1 = dn(2.0 * dn(T * d))                                  # 2 T delta (divisor: rounded down)
            sl, sh = ctx.sl, ctx.sh
            # Turning-region edges: c_in = first cell with lower edge > a1; c_out = last edge index with upper < b0
            cin = np.searchsorted(sl, A1, side="right")
            cout = np.searchsorted(sh, B0, side="left") - 1
            nr = ctx.nr
            cin = np.clip(cin, 1, nr)
            cout = np.clip(cout, 0, nr)
            narrow = cin > cout
            # Interior cells c in [cin, cout)
            cidx = np.arange(1, nr)[None, :]
            inter = (cidx >= cin[:, None]) & (cidx < cout[:, None])
            slo, shi = sl[None, 1:nr], sh[None, 2:nr + 1]
            with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
                ub = np.minimum(up(up(shi - ap[:, None]) / d[:, None]), 1.0)
                # S10 M3: guard NaN-to-int cast; non-finite ub conservatively selects index MS (smallest Q_1)
                ub_ok = np.isfinite(ub)
                g = np.where(ub_ok, np.clip(np.ceil(np.where(ub_ok, ub, 1.0) * MS).astype(int), 0, MS), MS)
                Qc = np.where(ub_ok, np.maximum(np.take_along_axis(Qg[j], g, 1), Q1[:, None]), 0.0)
                # Difference form for Term 1: (1 / (T'' delta''^2 sqrt(Q))) * |A~ - B~|
                #   A~ = (a''/Q_a) sqrt((b'' - s)/(s - a'')),  B~ = (b''/Q_b) sqrt((s - a'')/(b'' - s))
                #   (delta'' cancels inside |A~ - B~|, preserving exact cancellation in the interior!)
                d_sA = dn(slo - A1[:, None])
                d_Bs = dn(B0[:, None] - shi)
                rA_hi = np.where(d_sA > 0.0, sqrt_up(up(up(bp[:, None] - slo) / np.where(d_sA > 0.0, d_sA, 1.0))), np.inf)
                rB_hi = np.where(d_Bs > 0.0, sqrt_up(up(up(shi - ap[:, None]) / np.where(d_Bs > 0.0, d_Bs, 1.0))), np.inf)
                rA_lo = sqrt_dn(dn(np.maximum(dn(B0[:, None] - shi), 0.0) / up(shi - ap[:, None])))
                rB_lo = sqrt_dn(dn(np.maximum(dn(slo - A1[:, None]), 0.0) / up(bp[:, None] - slo)))
                At_hi = up(up(A1 / Q0)[:, None] * rA_hi)
                Bt_hi = up(up(bp / Q1)[:, None] * rB_hi)
                At_lo = dn(dn(ap / Q0h[j])[:, None] * rA_lo)
                Bt_lo = dn(dn(B0 / Q1h[j])[:, None] * rB_lo)
                diffAB = np.maximum(np.maximum(up(At_hi - Bt_lo), up(Bt_hi - At_lo)), 0.0)
                den_d2 = dn(dn(T * dn(d * d))[:, None] * sqrt_dn(Qc))
                T1 = np.where(den_d2 > 0.0, up(diffAB / np.where(den_d2 > 0.0, den_d2, 1.0)), np.inf)
                pT = up(pi_hi / dn(2.0 * T))[:, None]
                s1 = np.where(Qc > 0.0, sqrt_up(up(ub / np.where(Qc > 0.0, Qc, 1.0))), np.inf)
                s2 = sqrt_up(up(up(bp[:, None] - slo) / dn(d[:, None] * Q1[:, None])))
                T2 = up(np.minimum(0.25, up(pT * np.minimum(s1, s2))) * shp[:, None])
                Lam = up(T1 + T2)
                rc1 = up(nu[j][:, None] * up(fp2 * up(Lam * Lam)))
                rc2 = up(up(twop * Lam) * sqrt_up(Cc[j]))
                rc = up(ctx.D2[None, 1:] * np.minimum(rc1, rc2))
            rc = np.where(inter, rc, 0.0)
            rc = np.where((np.isfinite(rc) & (rc >= 0.0)) | ~inter, rc, np.inf)
            R = sum_dir(rc, up)
            # Inner turning region ]a, S*], S* = upper bound of edge cin
            Ss = sh[np.minimum(cin, nr)]
            with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
                ui = np.minimum(up(up(Ss - ap) / d), 1.0)
                # S10 M3: guard NaN-to-int cast; non-finite ui conservatively selects MS and fails closed
                ui_ok = np.isfinite(ui)
                gi = np.where(ui_ok, np.clip(np.ceil(np.where(ui_ok, ui, 1.0) * MS).astype(int), 0, MS), MS)
                Qin = np.where(ui_ok, np.maximum(Qg[j][np.arange(j.size), gi], Q1), 0.0)
                sQ = sqrt_dn(Qin)
                den_k1 = dn(den1 * sQ)
                k1 = np.where(den_k1 > 0.0, up(up(ah * sqrt_up(up(bp - A0))) / np.where(den_k1 > 0.0, den_k1, 1.0)), np.inf)
                d_BSs = dn(B0 - Ss)
                den_k2a = dn(den_k1 * sqrt_dn(np.maximum(d_BSs, 0.0)))
                k2a_ok = (d_BSs > 0.0) & (den_k2a > 0.0)
                den_k2b = sqrt_dn(dn(d * Qin))
                k2 = up(np.where(k2a_ok, up(bh / np.where(k2a_ok, den_k2a, 1.0)), np.inf) +
                        np.where(den_k2b > 0.0, up(up(up(pi_hi / dn(2.0 * T)) * shp) / np.where(den_k2b > 0.0, den_k2b, 1.0)), np.inf))
                k12 = up(k1 * k1)
                ep2k12 = up(ep2 * k12)
                sA1, sSs = sqrt_up(A1), sqrt_up(Ss)
                tk2 = up(up(ep2 * up(k2 * k2)) * sSs)                    # 8 pi^2 k2^2 sqrt(S*)
                # Global bound H: J(a)/nu <= 2 sqrt(2) pi k1 (TRACECELLS.md Lemma B(ii): sup_{alpha>0} F(alpha) < 1/2)
                H = up(up(up(up(SQRT2_HI * pi_hi) * k1) * 2.0) + up(tk2 * nu[j]))
                # G-regime: 8 pi^2 k1^2 a1 nu^2 e <= C (J/nu <= G(nu), increasing in nu, a, k1)
                reg = up(up(up(ep2k12 * A1) * up(nu[j] * nu[j])) * E_HI) <= Ccap
                gden = dn(dn(dn(ctx.FP2_lo * 2.0) * dn(dn(k1 * k1) * A1)) * dn(nu[j] * nu[j]))
                lg = log_up(up(Ccap / np.where(gden > 0.0, gden, 1.0)))
                Gv = up(up(up(ep2k12 * sA1) * nu[j]) * up(up(0.5 * up(1.0 + lg)) + C0237))
                Gv = up(Gv + up(tk2 * nu[j]))
                Gv = np.where(gden > 0.0, Gv, np.inf)
                rin = np.where(reg & (nu[j] > 0.0), np.minimum(H, Gv), H)
                # a0 > 0: weight 1/(2 a0^{3/2}) — S10 M2 zero-rounding guard prevents negative-huge w0
                X = np.maximum(up(Ss - A0), 0.0)
                d_w0 = dn(2.0 * dn(A0 * sqrt_dn(A0)))
                w0_ok = (A0 > 0.0) & (d_w0 > 0.0)
                w0 = np.where(w0_ok, up(1.0 / np.where(w0_ok, d_w0, 1.0)), np.inf)
                fi = f_I(nu[j], up(ep2k12 * up(A1 * A1)), Ccap, X)
                r0 = np.where(w0_ok, up(w0 * up(fi + up(up(up(ep2 * up(k2 * k2)) * up(Ss * X)) * nu[j]))), np.inf)
                rin = np.where(w0_ok, np.minimum(rin, r0), rin)
            rin = np.where(narrow, 0.0, np.where(np.isfinite(rin) & (rin >= 0.0), rin, np.inf))
            # Outer turning region [S**, b[, S** = lower bound of edge cout
            Sss = sl[np.clip(cout, 0, nr)]
            with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
                Xo = np.maximum(up(B1 - Sss), 0.0)
                den_o = dn(den1 * sqrt_dn(Q1))
                k1o = np.where(den_o > 0.0, up(up(bh * sqrt_up(up(B1 - ap))) / np.where(den_o > 0.0, den_o, 1.0)), np.inf)
                d_SssA = dn(Sss - A1)
                a_t = np.where(d_SssA > 0.0,
                               up(up(ah * A1) * sqrt_up(up(up(bp - Sss) / np.where(d_SssA > 0.0, d_SssA, 1.0)))),
                               np.inf)
                sh_t = up(np.minimum(0.25, up(up(pi_hi / dn(2.0 * T)) * sqrt_up(up(up(bp - Sss) / dn(d * Q1))))) * shp)
                k0o = up(np.where(den_o > 0.0, up(a_t / np.where(den_o > 0.0, den_o, 1.0)), np.inf) + sh_t)
                # S10 M2 zero-rounding guard prevents negative-huge wo when Sss <= 0 (cout == 0)
                d_wo = dn(2.0 * dn(Sss * sqrt_dn(Sss)))
                wo_ok = (Sss > 0.0) & (d_wo > 0.0)
                wo = np.where(wo_ok, up(1.0 / np.where(wo_ok, d_wo, 1.0)), np.inf)
                ro1 = np.where(wo_ok, up(wo * up(f_I(nu[j], up(ep2 * up(k1o * k1o)), Ccap, Xo) +
                                                 up(up(up(ep2 * up(k0o * k0o)) * Xo) * nu[j]))), np.inf)
                ro2 = np.where(wo_ok, up(up(up(twop * 2.0) * wo) * up(up(2.0 * up(k1o * sqrt_up(Xo))) + up(k0o * Xo))), np.inf)
                rout = np.minimum(ro1, ro2)
            rout = np.where(narrow, 0.0, np.where(np.isfinite(rout) & (rout >= 0.0), rout, np.inf))
            # Narrow boxes: one region ]a, b[, weight 1/(2 a0^{3/2}), needs a0 > 0
            rnar = np.zeros(j.size, dtype=float)
            if narrow.any():
                with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
                    Xn = np.maximum(up(B1 - A0), 0.0)
                    k1n = np.where(den_o > 0.0, up(up(ah * sqrt_up(up(bp - A0))) / np.where(den_o > 0.0, den_o, 1.0)), np.inf)
                    k0n = up(0.25 * shp)
                    # S10 M2 zero-rounding guard prevents negative-huge w0 for A0 <= 0
                    d_w0n = dn(2.0 * dn(A0 * sqrt_dn(A0)))
                    w0n_ok = (A0 > 0.0) & (d_w0n > 0.0)
                    w0 = np.where(w0n_ok, up(1.0 / np.where(w0n_ok, d_w0n, 1.0)), np.inf)
                    tp2 = up(3.0 * fp2)                                  # 12 pi^2
                    fa = f_I(nu[j], up(tp2 * up(up(k1n * k1n) * up(A1 * A1))), Ccap, Xn)
                    fb = f_I(nu[j], up(tp2 * up(k1o * k1o)), Ccap, Xn)
                    r1 = np.where(w0n_ok, up(w0 * up(up(fa + fb) + up(up(up(tp2 * up(k0n * k0n)) * Xn) * nu[j]))), np.inf)
                    r2_t1 = up(up(2.0 * up(k1n * A1)) * sqrt_up(Xn))
                    r2_t2 = up(up(2.0 * k1o) * sqrt_up(Xn))
                    r2_t3 = up(k0n * Xn)
                    r2 = np.where(w0n_ok, up(up(up(twop * 2.0) * w0) * up(up(r2_t1 + r2_t2) + r2_t3)), np.inf)
                    rnar = np.minimum(r1, r2)
                rnar = np.where(narrow & w0n_ok & np.isfinite(rnar) & (rnar >= 0.0), rnar, np.where(narrow, np.inf, 0.0))
                R = np.where(narrow, 0.0, R)
            # Shells: (2 pi n theta')^2 <= (pi^4 n^2 / (T^2 d Q1)) (s - a')
            # Exact integral int_{a'}^{a} (s - a')/(2 s^(3/2)) ds = (sqrt(a) - sqrt(a'))^2 / sqrt(a)
            #   <= (a - a')^2 / a^(3/2) <= ah^2 sqrt(A1) dE^2  for ALL a' in [0, a] (even a' = 0, any rho > 0!),
            #   giving shin_all = pi^4 ah^2 sqrt(A1) nu / (T^2 d Q1).
            # When rho < 1, also <= pi^4/4 ah^2 sqrt(A1) nu / (T^2 d Q1 (1 - rho)^(3/2)), and sin^2<=1 gives alt_in.
            with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
                rho = up(ah * dEm[mi][j])
                T2l = dn(T * T)
                pi4 = up(pi2 * pi2)
                omr = dn(1.0 - rho)
                den_sh = dn(dn(T2l * d) * Q1)
                shin_all = np.where(den_sh > 0.0, up(up(up(up(pi4 * up(ah * ah)) * sA1) / np.where(den_sh > 0.0, den_sh, 1.0)) * nu[j]), np.inf)
                den_sr = dn(den_sh * dn(omr * sqrt_dn(omr)))
                sr_ok = (rho < 1.0) & (omr > 0.0) & (den_sr > 0.0)
                shin_rho = np.where(sr_ok, up(up(up(up(pi4_4 * up(ah * ah)) * sA1) / np.where(sr_ok, den_sr, 1.0)) * nu[j]), np.inf)
                den_ai = dn(nf * dn(2.0 * dn(ap * sqrt_dn(ap))))
                ai_ok = (ap > 0.0) & (den_ai > 0.0)
                alt_in = np.where(ai_ok, up(up(ah * A1) / np.where(ai_ok, den_ai, 1.0)), np.inf)
                shin = np.where(sr_ok, np.minimum(shin_all, shin_rho), shin_all)
                shin = np.minimum(shin, alt_in)
                shin = np.where(A1 > 0.0, shin, 0.0)
                # Outer shell [b, b']: b' - a' >= b - a >= d (NOT B0 - ap), factor pi^4/4, plus sin^2<=1 cap
                den_so = dn(den_sh * dn(B0 * sqrt_dn(B0)))
                so_ok = (B0 > 0.0) & (den_so > 0.0)
                shout = np.where(so_ok, up(up(pi4_4 * up(bh * bh)) / np.where(so_ok, den_so, 1.0)), np.inf)
                shout = np.where(so_ok, up(shout * nu[j]), np.inf)
                den_ao = dn(nf * dn(2.0 * dn(B0 * sqrt_dn(B0))))
                ao_ok = (B0 > 0.0) & (den_ao > 0.0)
                alt_out = np.where(ao_ok, up(bh / np.where(ao_ok, den_ao, 1.0)), np.inf)
                shout = np.minimum(shout, alt_out)
            Rt = up(up(up(R + rin) + up(rout + rnar)) + up(shin + shout))
            if DEBUG is not None:
                DEBUG.update(j=j, R=R, rin=rin, rout=rout, rnar=rnar, shin=shin, shout=shout, nu=nu[j], cE=cE[mi][j],
                             kap=kap[mi][j], meas=meas[mi][j], narrow=narrow)
            Rt = np.where(np.isfinite(Rt) & (Rt >= 0.0) & (nu[j] >= 0.0), Rt, np.inf)
            OMm[j] = up(up(meas[mi][j] * up(up(kap[mi][j] * nf) / cE[mi][j])) * Rt)
            diag["narrow_boxes"] = int(narrow.sum())
        # ---------------- Lemma D (delta integrated; every box with a0 > 0, a'_lo > 0, B0 > 0; only bound on diagonal)
        jd = np.arange(mi.size)
        diag["diag_boxes"] = int(np.sum(~nondiag))
        if jd.size:
            A0, A1, B0, B1 = a0[mi][jd], a1[mi][jd], b0[mi][jd], b1[mi][jd]
            ap, bp = apl[jd], bph[jd]
            T = Tl[jd]
            Q0, Q1 = Q0l[jd], Q1l[jd]
            with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
                den_u3 = dn(T * sqrt_dn(Q1))
                U3 = np.where((den_u3 > 0.0) & (Q0 > 0.0) & (Q1 > 0.0),
                              up(up(2.0 / np.where(den_u3 > 0.0, den_u3, 1.0)) *
                                 up(up(up(A1 * sqrt_up(up(bp - A0))) / np.where(Q0 > 0.0, Q0, 1.0)) +
                                    up(up(bp * sqrt_up(up(B1 - ap))) / np.where(Q1 > 0.0, Q1, 1.0)))),
                              np.inf)
                U0 = np.where((Q0 > 0.0) & (Q1 > 0.0),
                              up(0.5 * up(up(up(oa[jd] * A1) / np.where(Q0 > 0.0, Q0, 1.0)) +
                                          up(up(ob[jd] * bp) / np.where(Q1 > 0.0, Q1, 1.0)))),
                              np.inf)
                # S10 M2 zero-rounding guard prevents negative-huge U1 when ap <= 0 or B0 <= 0
                d_u1a = dn(Q0 * dn(ap * sqrt_dn(ap)))
                d_u1b = dn(Q1 * dn(B0 * sqrt_dn(B0)))
                u1a_ok = (ap > 0.0) & (Q0 > 0.0) & (d_u1a > 0.0)
                u1b_ok = (B0 > 0.0) & (Q1 > 0.0) & (d_u1b > 0.0)
                U1a = np.where(u1a_ok, up(A1 / np.where(u1a_ok, d_u1a, 1.0)), np.inf)
                U1b = np.where(u1b_ok, up(bp / np.where(u1b_ok, d_u1b, 1.0)), np.inf)
                U1 = up(U1a + U1b)
                da, db, ba = up(A1 - A0), up(B1 - B0), up(B1 - A0)
                # int_{B cap {a < b}} (b - a)^(-1/2) da db:
                #   always <= 2 da sqrt(db) (since int_{max(B0,a)}^{B1} (b-a)^(-1/2) db <= 2 sqrt(B1 - B0));
                #   and for non-diagonal boxes (B0 > A1, d_lo = dn(B0 - A1) > 0), f(a)=sqrt(B1-a)-sqrt(B0-a)
                #   is increasing on [A0, A1], so <= 2 da db / (sqrt(B1 - A1) + sqrt(B0 - A1)).
                Im = up(up(2.0 * da) * sqrt_up(db))
                d_nd = dn(B0 - A1)
                b1a1 = dn(B1 - A1)
                den_nd = dn(sqrt_dn(b1a1) + sqrt_dn(d_nd))
                ok_nd = (d_nd > 0.0) & (b1a1 > 0.0) & (den_nd > 0.0)
                Im_nd = up(up(2.0 * up(da * db)) / np.where(ok_nd, den_nd, 1.0))
                Im = np.where(ok_nd, np.minimum(Im, Im_nd), Im)
                I1 = up(up(da * db) * ba)
                I0 = up(da * db)
                d_a0d = dn(A0 * sqrt_dn(A0))
                a0d_ok = (A0 > 0.0) & (d_a0d > 0.0)
                inv_a0d = np.where(a0d_ok, up(twop / np.where(a0d_ok, d_a0d, 1.0)), np.inf)
                inner = up(up(nf * inv_a0d) * up(up(U3 * Im) + up(U0 * I1)))
                inner = up(inner + up(U1 * I0))
                OD = up(up(B["MB"][I[jd]] * up(kap[mi][jd] / cE[mi][jd])) * inner)
            okD = a0d_ok & u1a_ok & u1b_ok & (Q0 > 0.0) & (Q1 > 0.0) & np.isfinite(OD) & (OD >= 0.0)
            OD = np.where(okD, OD, np.inf)
            diag["D_wins"] = int(np.sum(OD < OMm[jd]))
            if DEBUG is not None:
                DEBUG.update(idx=I, OB=OMm.copy(), OD=OD.copy())
            OMm[jd] = np.minimum(OMm[jd], OD)
        OMm = np.where(np.isfinite(OMm) & (OMm >= 0.0), OMm, np.inf)
        diag["fail_M"] = int(np.sum(~np.isfinite(OMm)))
        OM[mi] = OMm
    # MF-1 fix: O_M bounds int_{B cap M} f and O_X bounds int_{B cap X} f AFTER integration.
    # For mixed boxes (has & Xpos), int_B f = int_{B cap M} f + int_{B cap X} f <= up(O_M + O_X).
    # Single-branch boxes retain O_M (has & ~Xpos), O_X (~has & Xpos), or 0.0 (neither).
    out = np.where(has & Xpos, up(OM + OX), np.where(has, OM, np.where(Xpos, OX, 0.0)))
    out = np.where(np.isfinite(cE) & (cE > 0.0) & (out >= 0.0), out, np.inf)
    return out, diag
