"""Directed-rounding primitives and v6-grade box helpers for damping/tail/cells/.

Model: IEEE 754 binary64 round-to-nearest-even for +, -, *, / and sqrt, followed by one np.nextafter step (up / dn).
Every reduction uses a directed pairwise tree (sum_dir) or Hillis-Steele scan (cumsum_dir) — NO BLAS @, NO 1+2^-40
allowances, NO Higham inflation models.  Every box helper guards diagonal / degenerate cases explicitly.
"""
from fractions import Fraction as Fr
import numpy as np
from ivl import up, dn

SQRT2_HI = float(up(np.sqrt(2.0)))
SQRT2_LO = float(dn(np.sqrt(2.0)))


def fup(q):
    """exact rational q -> least float64 >= q"""
    q = Fr(q)
    f = float(q)
    return f if Fr(f) >= q else float(np.nextafter(f, np.inf))


def fdn(q):
    """exact rational q -> greatest float64 <= q"""
    q = Fr(q)
    f = float(q)
    return f if Fr(f) <= q else float(np.nextafter(f, -np.inf))


def sqrt_up(x):
    return up(np.sqrt(np.maximum(x, 0.0)))


def sqrt_dn(x):
    return np.maximum(dn(np.sqrt(np.maximum(x, 0.0))), 0.0)


def sum_dir(P, rnd):
    """Directed pairwise-tree sum over the last axis (v6 Codex-M1 standard).
    Every addition is rounded by rnd (up or dn); odd lengths are padded with 0.0.
    By induction over the tree, the root is >= (rnd=up) or <= (rnd=dn) the exact sum of the float entries.
    """
    P = np.asarray(P, dtype=float)
    if P.shape[-1] == 0:
        return np.zeros(P.shape[:-1], dtype=float)
    while P.shape[-1] > 1:
        if P.shape[-1] % 2:
            P = np.concatenate([P, np.zeros(P.shape[:-1] + (1,), dtype=float)], axis=-1)
        P = rnd(P[..., 0::2] + P[..., 1::2])
    return P[..., 0]


def cumsum_dir(x, rnd):
    """Directed prefix sums over the last axis (Hillis-Steele scan, v6 standard)."""
    x = np.array(x, dtype=float)
    k = 1
    while k < x.shape[-1]:
        x[..., k:] = rnd(x[..., k:] + x[..., :-k])
        k *= 2
    return x


def ceil_dec(q, digits=10):
    """Exact-rational outward decimal ceiling: string with `digits` places after '.', value >= q."""
    q = Fr(q)
    scale = 10 ** digits
    n = -((-q * scale) // 1)
    sign = "-" if n < 0 else ""
    a = abs(n)
    return "%s%d.%0*d" % (sign, a // scale, digits, a % scale)


def hat_cdf(s, x):
    """Exact CDF of the hat density on [0, 1] with mode s, evaluated at x (Fractions)."""
    if x <= 0:
        return Fr(0)
    if x >= 1:
        return Fr(1)
    if s == 0:
        return 1 - (1 - x) ** 2
    if s == 1:
        return x * x
    return x * x / s if x <= s else 1 - (1 - x) ** 2 / (1 - s)


def step_probs(K, Mphi=256, nstep=64):
    """P[m, j] <= P_{sig_hi[m+1]}([tau_j, tau_{j+1}]) (exact rationals rounded down; v6 strip_cert.step_probs)."""
    A = K.A
    sh = A["sig%d_hi" % Mphi]
    P = np.zeros((Mphi, nstep), dtype=float)
    taus = [Fr(j, nstep) for j in range(nstep + 1)]
    for m in range(Mphi):
        s = Fr(float(sh[m + 1]))
        F = [hat_cdf(s, x) for x in taus]
        P[m] = [fdn(F[j + 1] - F[j]) for j in range(nstep)]
    return P


def cE_boxes(K, ia0, ia1, ib0, ib1e, P, Mphi=256, nstep=64):
    """Rigorous c_E(B) <= inf_B d_E T on non-diagonal boxes (requires ib0 > ia1; v6 strip_cert.cE_boxes with sum_dir)."""
    if np.any(ib0 <= ia1):
        raise ArithmeticError("cE_boxes called on a diagonal box (ib0 <= ia1)")
    qe, A = K.qe, K.A
    sl = A["sig%d_lo" % Mphi]
    dph_lo = A["dphi%d" % Mphi][0]
    Qu = qe.Q(ia0[:, None], ib0[:, None], sl[None, :Mphi], True)
    Qu32 = up(Qu * sqrt_up(Qu))
    qu_ok = (Qu > 0.0) & (Qu32 > 0.0)
    Qm32 = np.where(qu_ok, dn(1.0 / np.where(qu_ok, Qu32, 1.0)), 0.0)
    # tau = (j+1)/nstep and 1 - tau are exact dyadic floats when nstep is a power of 2
    if nstep <= 0 or (nstep & (nstep - 1)) != 0:
        raise ValueError("nstep must be a power of 2")
    tau = (np.arange(1, nstep + 1) / nstep)[None, :]
    om_tau = 1.0 - tau
    a1h, b1h = qe.tH[ia1][:, None], qe.tH[ib1e][:, None]
    ts = up(a1h + up(up(b1h - qe.tL[ia1][:, None]) * tau))
    cell = np.searchsorted(qe.tL, ts, side="right") - 1
    in_rng = (cell >= 0) & (cell < len(A["BL_lo"]))
    cell_c = np.clip(cell, 0, len(A["BL_lo"]) - 1)
    g = np.where(in_rng, np.maximum(A["BL_lo"][cell_c], 0.0), 0.0)
    hstep = dn(g * om_tau)
    E = np.empty((ia0.size, Mphi), dtype=float)
    for m in range(Mphi):
        E[:, m] = sum_dir(dn(hstep * P[m]), dn)
    daT = dn(0.5 * dn(sum_dir(dn(Qm32 * E), dn) * dph_lo))
    Qa = qe.Qa_up(ia0, ib0)
    qa_ok = Qa > 0.0
    return np.where(qa_ok, np.maximum(dn(dn(2.0 * daT) / np.where(qa_ok, Qa, 1.0)), 0.0), 0.0)


def cE_diag(K, ia0, ib1e):
    """Lemma CE-d (v6): closed-form lower bound c_E^d(B) <= inf_B d_E T valid on EVERY box (including diagonal)."""
    A = K.A
    pi_lo = K.meta["pi_lo"]
    q0 = A["U_hi"][ia0]
    in_rng = ib1e < len(A["BL_lo"])
    idx = np.minimum(ib1e, len(A["BL_lo"]) - 1)
    g = np.where(in_rng, np.maximum(A["BL_lo"][idx], 0.0), 0.0)
    q52 = up(up(q0 * q0) * sqrt_up(q0))
    q_ok = (q0 > 0.0) & (q52 > 0.0)
    return np.where(q_ok, np.maximum(dn(dn(dn(pi_lo * 0.5) * g) / np.where(q_ok, q52, 1.0)), 0.0), 0.0)


def Lrange(K, ia, ib):
    """Rigorous interval [L_lo, L_hi] of L(a, b) = (b F(a) - a F(b))/(b - a) at node pair (t_ia, t_ib) with ib > ia.
    Guards ib <= ia and non-positive denominator explicitly.
    """
    A, qe = K.A, K.qe
    ia = np.asarray(ia)
    ib = np.asarray(ib)
    aL, aH, bL, bH = qe.tL[ia], qe.tH[ia], qe.tL[ib], qe.tH[ib]
    FaL, FaH, FbL, FbH = A["F_lo"][ia], A["F_hi"][ia], A["F_lo"][ib], A["F_hi"][ib]
    # Handle signed F bounds directly (no clamping of negative F_lo at surf_hi):
    #   b F(a) in [t_fa_lo, t_fa_hi],  a F(b) in [t_fb_lo, t_fb_hi]  (with 0 <= aL <= a <= aH, 0 <= bL <= b <= bH).
    t_fa_lo = np.where(FaL >= 0.0, dn(bL * FaL), dn(bH * FaL))
    t_fa_hi = np.where(FaH >= 0.0, up(bH * FaH), up(bL * FaH))
    t_fb_lo = np.where(FbL >= 0.0, dn(aL * FbL), dn(aH * FbL))
    t_fb_hi = np.where(FbH >= 0.0, up(aH * FbH), up(aL * FbH))
    num_lo = dn(t_fa_lo - t_fb_hi)
    num_hi = up(t_fa_hi - t_fb_lo)
    d_lo, d_hi = dn(bL - aH), up(bH - aL)
    ok = (ib > ia) & (d_lo > 0.0) & (d_hi > 0.0)
    with np.errstate(divide="ignore", invalid="ignore"):
        lo_pos = dn(num_lo / np.where(ok, d_hi, 1.0))
        lo_neg = dn(num_lo / np.where(ok, d_lo, 1.0))
        hi_pos = up(num_hi / np.where(ok, d_lo, 1.0))
        hi_neg = up(num_hi / np.where(ok, d_hi, 1.0))
    lo = np.where(ok, np.where(num_lo > 0.0, lo_pos, lo_neg), 0.0)
    lo = np.where(ia == 0, 0.0, np.maximum(lo, 0.0))
    hi = np.where(ok, np.where(num_hi > 0.0, hi_pos, hi_neg), np.inf)
    return lo, hi


def eps_range(K, ia0, ia1, ib0, ib1e, eps_box):
    """Rigorous interval [e_lo, e_hi] for eps = E_0 - E = (F(b) - F(a))/(2(b - a)) on box [a0, a1] x [b0, b1e].
    Handles diagonal boxes (ib0 <= ia0 or ib1e <= ia1) rigorously: chord slopes are only used when tL[ib] > tH[ia].
    """
    A, qe = K.A, K.qe
    # Upper bound: eps(a, b) <= eps_box (which includes F'(a0)/2), and if tL[ib0] > tH[ia0] also <= chord(a0, b0)
    a0H, b0L = qe.tH[ia0], qe.tL[ib0]
    d0_lo = dn(b0L - a0H)
    ok_hi = (ib0 > ia0) & (d0_lo > 0.0)
    num_hi = np.maximum(up(A["F_hi"][ib0] - A["F_lo"][ia0]), 0.0)
    with np.errstate(divide="ignore", invalid="ignore"):
        chord_hi = up(num_hi / dn(2.0 * np.where(ok_hi, d0_lo, 1.0)))
    e_hi = np.where(ok_hi, np.minimum(chord_hi, eps_box), eps_box)
    # Lower bound: if tL[ib1e] > tH[ia1], eps(a, b) >= chord(a1, b1e); always >= 0
    a1L, b1H = qe.tL[ia1], qe.tH[ib1e]
    d1_lo = dn(qe.tL[ib1e] - qe.tH[ia1])
    d1_hi = up(b1H - a1L)
    ok_lo = (ib1e > ia1) & (d1_lo > 0.0) & (d1_hi > 0.0)
    num_lo = np.maximum(dn(A["F_lo"][ib1e] - A["F_hi"][ia1]), 0.0)
    with np.errstate(divide="ignore", invalid="ignore"):
        e_lo = np.where(ok_lo, np.maximum(dn(num_lo / up(2.0 * np.where(ok_lo, d1_hi, 1.0))), 0.0), 0.0)
    if np.any(e_hi < 0.0) or np.any(e_lo > e_hi):
        raise ArithmeticError("invalid eps_range: e_lo > e_hi or e_hi < 0")
    return e_lo, e_hi


def cell0(K, ia0, ia1, ib0, ib1e, Tlo):
    """Rigorous bound on int_{cell 0} s_1(r; p)^2 dr/r^2 <= rho_1 (2 pi)^2 / (T_lo^2 (b0 - rho_1^2) Q_min).
    Explicitly guards diagonal boxes (ib0 <= ia1 or ib1e <= ia1) before calling qe.Q.
    """
    qe = K.qe
    tL, tH = qe.tL, qe.tH
    r1h, t1h = K.rc_hi[1], K.tc_hi[1]
    a0, a1, b0 = tL[ia0], tH[ia1], tL[ib0]
    reach = a0 < t1h
    nondiag = (ib0 > ia1) & (ib1e > ia1)
    gap_ab = dn(b0 - a1)
    gap_r1 = dn(b0 - t1h)
    with np.errstate(divide="ignore", invalid="ignore"):
        sig = np.where(nondiag & (gap_ab > 0.0),
                       np.clip(up(np.maximum(up(t1h - a0), 0.0) / np.where(gap_ab > 0.0, gap_ab, 1.0)), 0.0, 1.0),
                       1.0)
    ok = reach & nondiag & (gap_ab > 0.0) & (gap_r1 > 0.0) & (sig < 1.0)
    Qmin = np.zeros(ia0.size, dtype=float)
    if ok.any():
        Qmin[ok] = qe.Q(ia1[ok], ib1e[ok], sig[ok], False)
    num = up(r1h * K.meta["fourpi2_hi"])
    good = ok & (Qmin > 0.0) & (Tlo > 0.0)
    den = dn(dn(dn(Tlo * Tlo) * np.where(good, gap_r1, 1.0)) * np.where(good, Qmin, 1.0))
    good &= den > 0.0
    with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
        v = np.where(good, up(num / np.where(good, den, 1.0)), np.inf)
    return np.where(reach, v, 0.0)
