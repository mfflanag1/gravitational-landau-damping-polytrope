"""Box certificate (v3 S9 + S10 hardened unclamped shells, v6-grade interval arithmetic) of TAIL2_V3.md Lemma W'.

    sqrt(lambda/Sigma) tau_M <= 8 T0 int int |phi'| rho_Lambda dE dL,   lambda >= Lambda,
    rho_Lambda(p) = sup_{x in ]0,1]} sum_{k>=0} gamma_p(x+k) Dbar_p(x+k),
    gamma_p(u) = [1/(2u) - psi(p)/(2 beta)]_+,
    Dbar_p(u) = sup ||s_m(p) - s_m(p')||^2 over partners p' = P(T + Delta, L), 0 < Delta <= u h_Lambda.

SF-1 + S9 + S10 resolutions (independent audits 2026-12-02):
- SF-1: Completely removes `min(rho, 0.999999)` from all inner-shell bounds (`coeffs_pairs` and `set_dE`),
  using exact unclamped `rho` with strict positive-denominator guards.
- S9: Pins `damping/tail/v3/supm_cert.py` (importing frozen `damping/cert/src_v3/qeval.py`) and its verified
  Lemma M records in `damping/tail/v3/records/`.
- S10: Fail-closed NaN / non-positive / zero-rounding guards on `logp_up`, `_xsup` (NaN & empty guards +
  exact zero-skipping for `up(0.0)`), `X_binned` (empty-band raises RuntimeError), NaN-safe `min(cE, ...)`,
  positive-denominator guards on `W0`/`denL`/`WL`, NaN-to-int guards, and non-negativity checks on box contributions.

Usage: python3 bwp_cert.py '{"n_lat": 160, "nr": 32, "Lam": 800, "beta": 1.0, "grade": -2.0, "tag": "_v3_final"}'
"""
import os
import sys
import json
import time
from fractions import Fraction as Fr

import numpy as np

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import bw_cert  # noqa: E402
from tail_ops import (  # noqa: E402
    ROOT, INF, sha, log, up, dn, fup, fdn,
    sq_up, sq_dn, pow32_dn, pow32_up, pow52_dn, pow52_up, logp_up,
    I_up, I_rem, sum_dir, two_arcsin_sqrt_up, exact_harmonic_half_up,
    exact_tail_closure, SQRT2_UP, SQRT2_DN, SQRT12_UP, I_SQRT_UP,
    TWO_THIRDS_UP, TWO_THIRDS_DN, ONE_SIXTH_UP, ONE_TWELFTH_DN, TWO_FIFTHS_UP,
)
from bw_cert import BoxData, BWCert  # noqa: E402

SRC = bw_cert.SRC + [os.path.abspath(__file__)]
# Precomputed exact rational strip constants for Lemma Z
Z_J3_STRIP_UP = fup(Fr(13988, 10000))        # > (2/3)*(sqrt(3) + (sqrt(3) - 1)/2) = 1.398717...
Z_FOUR_THIRDS_UP = fup(Fr(4, 3))
# Weighted Cauchy-Schwarz pairs (1 + eps, 1 + 1/eps) in exact rationals rounded up
Z_WCS_PAIRS = [
    (fup(Fr(21, 20)), fup(Fr(21, 1))),       # eps = 1/20
    (fup(Fr(23, 20)), fup(Fr(23, 3))),       # eps = 3/20
    (fup(Fr(7, 5)), fup(Fr(7, 2))),          # eps = 2/5
]


def z_box_integrals(a0, a1, b0, b1):
    """Rigorous upper bounds on the 10 Lemma Z box integrals (I0, I1, J1..J8) over D_B = [a0,a1]x[b0,b1] cap {a <= b}."""
    da = float(up(a1 - a0))
    db = float(up(b1 - b0))
    dl = float(max(dn(b0 - a1), 0.0))
    dh = float(up(b1 - a0))
    au = min(a1, b1)
    bl = max(b0, a0)
    # Strip forms over S = {0 <= a <= b, b0 <= b <= b1}
    S32 = float(up(pow32_up(b1) - pow32_dn(b0)))
    S52 = float(up(pow52_up(b1) - pow52_dn(b0)))
    sJ1 = float(up(S32 * Z_FOUR_THIRDS_UP))
    sJ2 = float(up(S32 * TWO_THIRDS_UP))
    sJ3 = float(up(S32 * Z_J3_STRIP_UP))
    sJ4 = float(up(S52 * TWO_FIFTHS_UP))
    sJ5 = sJ2
    sJ7 = float(up(up(b1 * b1) - dn(b0 * b0)))
    sJ8 = float(up(2.0 * db))
    ra = float(up(sq_up(a1) - sq_dn(a0)))
    rb = float(up(sq_up(b1) - sq_dn(b0)))
    # Unconditional triangle bounds over D_B subset {a in [a0, au], b in [a, b1]} and {b in [bl, b1], a in [a0, b]}
    if au >= a0:
        ra_u = float(up(sq_up(au) - sq_dn(a0)))
        a32_d = float(dn(pow32_dn(au) - pow32_up(a0)))
        J1_tri = max(float(up(up(2.0 * up(b1 * ra_u)) - dn(a32_d * TWO_THIRDS_DN))), 0.0)
        da_u = float(up(au - a0))
        I0_tri = max(float(up(up(b1 * da_u) - dn(0.5 * dn(dn(au * au) - up(a0 * a0))))), 0.0)
        u0 = float(up(b1 - a0))
        u1_d = float(max(dn(b1 - au), 0.0))
        I1_tri = max(float(up(up(up(up(u0 * u0) * u0) - dn(dn(u1_d * u1_d) * u1_d)) * ONE_SIXTH_UP)), 0.0)
    else:
        J1_tri, I0_tri, I1_tri = 0.0, 0.0, 0.0
    if b1 >= bl:
        rb_l_d = float(max(dn(sq_dn(b1) - sq_up(bl)), 0.0))
        b32_u = float(up(pow32_up(b1) - pow32_dn(bl)))
        J2_tri = max(float(up(up(b32_u * TWO_THIRDS_UP) - dn(2.0 * dn(a0 * rb_l_d)))), 0.0)
    else:
        J2_tri = 0.0
    I0_rect = float(up(da * min(db, dh)))
    I0 = min(I0_tri, I0_rect)
    if dl > 0.0:
        d_avg = float(up(up(0.5 * up(b0 + b1)) - dn(0.5 * dn(a0 + a1))))
        I1_rect = float(up(up(da * db) * d_avg))
    else:
        wl = float(max(dn(dh - db), 0.0))
        I1_rect = float(up(da * up(up(up(dh * dh) - dn(wl * wl)) * 0.5)))
    I1 = min(I1_tri, I1_rect)
    J1 = min(sJ1, J1_tri, float(up(up(2.0 * ra) * db)))
    J2 = min(sJ2, J2_tri, float(up(up(2.0 * rb) * da)))
    inv = float(up(up(1.0 / sq_dn(a0)) - dn(1.0 / sq_up(a1)))) if a0 > 0.0 else INF
    J3r = INF
    if a0 > 0.0:
        J3r = float(up(up(b1 * db) * up(inv * 0.5)))
        if au >= a0:
            inv_u = float(up(up(1.0 / sq_dn(a0)) - dn(1.0 / sq_up(au))))
            a32_d = float(dn(pow32_dn(au) - pow32_up(a0)))
            J3_tri = max(float(up(up(up(b1 * b1) * up(inv_u * 0.25)) - dn(a32_d * ONE_TWELFTH_DN))), 0.0)
            J3r = min(J3r, J3_tri)
    if dl > 0.0:
        J3r = min(J3r, float(up(up(b1 * db) * up(up(2.0 * ra) / dl))))
    J3 = min(sJ3, J3r)
    J5r = float(up(db * min(float(up(2.0 * ra)), float(up(dh * inv)) if a0 > 0.0 else INF)))
    if a0 > 0.0 and au >= a0:
        inv_u = float(up(up(1.0 / sq_dn(a0)) - dn(1.0 / sq_up(au))))
        ra_ud = float(max(dn(sq_dn(au) - sq_up(a0)), 0.0))
        J5_tri = max(float(up(up(dh * 0.5) * up(up(b1 * inv_u) - ra_ud))), 0.0)
        J5r = min(J5r, J5_tri)
    J5 = min(sJ5, J5r)
    J4 = min(sJ4, float(up(b1 * J5)))
    J6 = min(sJ4, float(up(dh * J5)))
    J8 = min(sJ8, float(up(4.0 * up(ra * rb))))
    J7 = min(sJ7, float(up(dh * J8)))
    return dict(I0=I0, I1=I1, J1=J1, J2=J2, J3=J3, J4=J4, J5=J5, J6=J6, J7=J7, J8=J8)


class WPCert(BWCert):

    def __init__(self, bd, Lam, beta, Ku=8, Mgeo=44, vgrid=None, C=4.0, uq=8, um=16, useZ=True, useC=False):
        """uq > 1: smooth geometric u-cells with ratio 2^(1/uq) on [beta 2^-um, beta] (ratio 2 below)."""
        super().__init__(bd, Lam, beta, Ku=Ku, Mgeo=Mgeo, vgrid=vgrid, C=C)
        self.useZ = bool(useZ)
        self.useC = bool(useC)
        if uq > 1:
            coarse = [beta * 2.0 ** (-m) for m in range(Mgeo, um, -1)]
            fine = [beta * 2.0 ** (-k / float(uq)) for k in range(um * uq, -1, -1)]
            u = np.array(coarse + fine, dtype=float)
            u[-1] = float(beta)
            assert np.all(np.diff(u) > 0)
            self.u = u

    # -------------------------------------------------------------- Lemma LB for one window box vs partner boxes
    def coeffs_pairs(self, B, P, h, Lfold):
        """Coefficients of Psi-bar for window box B (scalar) against partner boxes P (array); hull scalars h."""
        bd, C, v = self.bd, self.C, self.v
        pi_hi, pi2, pi4 = bd.pi_hi, self.pi2, self.pi4
        J = v.size - 1
        n = P.size
        a0, a1, b0, b1 = (np.full(n, x) for x in (bd.a0[B], bd.a1[B], bd.b0[B], bd.b1[B]))
        dhi, Tlo, dlo = np.full(n, bd.dhi[B]), np.full(n, bd.Tlo[B]), np.full(n, bd.dlo[B])
        pa0, pb1, pT, pQ1 = bd.a0[P], bd.b1[P], bd.Tlo[P], bd.Q1lo[P]
        if "ab_box" in h:                      # TAIL2 Lemma LB (vi): p' in B+ = [a0 - alpha, a1] x [b0, b1 + omega]
            pa0 = np.maximum(pa0, h["ab_box"][0])
            pb1 = np.minimum(pb1, h["ab_box"][1])
            pT = np.maximum(pT, bd.Tlo[B])
        Q0h, Q1h, oah, obh = (np.broadcast_to(np.asarray(h[k_], float), (n,)) for k_ in ("Q0h", "Q1h", "oah", "obh"))
        Q0hh, Q1hh = (np.broadcast_to(np.asarray(h[k_], float), (n,)) for k_ in ("Q0hh", "Q1hh"))
        dEm = np.broadcast_to(np.asarray(h["dEmax"], float), (n,))
        co = {"nw": n}
        # Caps: ||s_m(q)||^2 <= 1/sqrt(a) - 1/sqrt(b) <= 1/sqrt(a0) - 1/sqrt(b1)
        a0_s = np.where(a0 > 0, a0, 1.0)
        pa0_s = np.where(pa0 > 0, pa0, 1.0)
        Nw = np.where(a0 > 0, np.maximum(up(up(1.0 / sq_dn(a0_s)) - dn(1.0 / sq_up(b1))), 0.0), 0.0)
        Np = np.where(pa0 > 0, np.maximum(up(up(1.0 / sq_dn(pa0_s)) - dn(1.0 / sq_up(pb1))), 0.0), 0.0)
        Lw = np.where(a0 > 0, 0.0, up(2.0 * SQRT2_UP))
        Lp = np.where(pa0 > 0, 0.0, up(2.0 * SQRT2_UP))
        cap_fin = up(2.0 * up(Nw + Np))
        cap_L = up(Lw + Lp)
        if Lfold > 0:
            cap_fin = up(cap_fin + up(cap_L / sq_dn(Lfold)))
            cap_L = np.zeros(n)
        co["cap_fin"], co["cap_L"] = cap_fin, cap_L
        lip = dlo > 0
        co["lip"] = lip
        if not lip.any():
            return co
        co["Li"] = np.arange(n)
        # Segment monotonicity: a_t/delta_t <= a/delta <= a1/dlo AND b_t/delta_t <= b/delta <= b1/dlo
        al_hat = up(up(2.0 * a1) / dn(dlo * Q0h))
        be_hat = up(up(2.0 * b1) / dn(dlo * Q1h))
        osc = up(up(oah * al_hat) + up(obh * be_hat))
        A, tLn, nn = bd.A, bd.qe.tL, bd.qe.n
        ia1_B = int(bd.idx["ia1"][B])
        eA_1d = up(up(al_hat * dEm) / dlo)
        eW_1d = up(up(be_hat * dEm) / dlo)
        # Map pb1 to node index ipb1 with tL[ipb1] >= pb1 (sentinel nn + 1 if pb1 > tL[nn])
        ipb1_raw = np.searchsorted(tLn, pb1, side="left")
        in_grid = ipb1_raw <= nn
        ipb1 = np.where(in_grid, ipb1_raw, nn)
        # Deduplicate ipb1 for fast exact qe.Q evaluation (using max eA per unique ipb1: conservative)
        u_ipb, inv_ipb = np.unique(ipb1, return_inverse=True)
        eA_u = np.zeros(u_ipb.size, dtype=float)
        np.maximum.at(eA_u, inv_ipb, eA_1d)

        def Qs_lo(u_hi_v):
            """Lower bound of Q_{u_t}(a_t, b_t) >= max(Q_{ub}(t_{ia1}, t_{ipb1}), Q1h) via exact qe.Q."""
            two = np.ndim(u_hi_v) == 2
            if two:
                ub = np.minimum(up(u_hi_v + eA_1d[:, None]), 1.0)
                ub_u = np.minimum(up(u_hi_v + eA_u[:, None]), 1.0)
                ia_u = np.broadcast_to(np.full((u_ipb.size, 1), ia1_B), ub_u.shape)
                ib_u = np.broadcast_to(u_ipb[:, None], ub_u.shape)
            else:
                ub = np.minimum(up(u_hi_v + eA_1d), 1.0)
                ub_u = np.minimum(up(u_hi_v + eA_u), 1.0)
                ia_u = np.full(u_ipb.size, ia1_B)
                ib_u = u_ipb
            ok_q = ib_u > ia_u
            ql_u = np.empty(ub_u.shape, dtype=float)
            if np.any(ok_q):
                ql_u[ok_q] = bd.qe.Q(ia_u[ok_q], ib_u[ok_q], ub_u[ok_q], False)
            if np.any(~ok_q):
                ql_u[~ok_q] = A["qn_lo"][ib_u[~ok_q]]
            ql = ql_u[inv_ipb]
            if two:
                ql = np.where(in_grid[:, None], ql, 0.0)
                return np.maximum(ql, Q1h[:, None]), ub
            ql = np.where(in_grid, ql, 0.0)
            return np.maximum(ql, Q1h), ub

        f4 = up(4.0 * pi2)
        f8 = up(8.0 * pi2)
        vj = v[None, 1:J - 1]
        vj1 = v[None, 2:J]
        A0, A1, B0_, B1_, DL, DH, TL = (x[:, None] for x in (a0, a1, b0, b1, dlo, dhi, Tlo))
        PA0, PB1 = pa0[:, None], pb1[:, None]
        eA, eW = eA_1d[:, None], eW_1d[:, None]
        b0_m_a0 = np.maximum(dn(B0_ - A0), 0.0)
        s_lo = dn(A0 + dn(b0_m_a0 * vj))
        Qs, ub = Qs_lo(vj1)
        P_ = up(1.0 / dn(dn(2.0 * dn(TL * DL)) * sq_dn(Qs)))
        # Same-orbit ratios (no cross-box smearing):
        #   (b_t - s)/(s - a_t) in [(1 - v)/(v + eA), (1 - v + eW)/v]
        #   (s - a_t)/(b_t - s) in [v/(1 - v + eW), (v + eA)/(1 - v)]
        om_vj_u = up(1.0 - vj)
        om_vj1_d = dn(1.0 - vj1)
        tA = up(al_hat[:, None] * sq_up(up(up(om_vj_u + eW) / vj)))
        tB = up(be_hat[:, None] * sq_up(up(up(vj1 + eA) / om_vj1_d)))
        dpm = up(PB1 - PA0)
        al_min = dn(dn(2.0 * PA0) / up(dpm * Q0hh[:, None]))
        be_min = dn(dn(2.0 * B0_) / up(dpm * Q1hh[:, None]))
        xlo = dn(al_min * sq_dn(dn(om_vj1_d / up(vj1 + eA))))
        ylo = dn(be_min * sq_dn(dn(vj / up(om_vj_u + eW))))
        diff = np.maximum(np.maximum(up(tA - ylo), up(tB - xlo)), 0.0)
        tsum = up(tA + tB)
        # Ratio form: Q_b/Q_a <= 1 (q decreasing) and >= max(Q1h/Q0hh, 1 - (pb1-pa0)*|q'|_hi/(3 Q0h))
        c_pa0 = np.clip(np.searchsorted(bd.qe.tH, pa0, side="right") - 1, 0, nn - 1)
        q1_hi = bd.q1up[c_pa0]
        qb_qa_lo = np.maximum(dn(Q1h / Q0hh), dn(1.0 - up(up(up(pb1 - pa0) * q1_hi) / dn(3.0 * Q0h))))
        r_lo = dn(dn(dn(PA0 / PB1) * qb_qa_lo[:, None]) * dn(om_vj1_d / up(vj1 + eA)))
        r_hi = up(up(A1 / B0_) * up(up(om_vj_u + eW) / vj))
        mY = np.maximum(up(r_hi - 1.0), up(1.0 - r_lo))
        r_lo_pos = r_lo > 0
        r_lo_s = np.where(r_lo_pos, r_lo, 1.0)
        r_hi_s = np.where(r_hi > 0, r_hi, 1.0)
        mX = np.where(r_lo_pos, np.maximum(up(up(1.0 / r_lo_s) - 1.0), up(1.0 - dn(1.0 / r_hi_s))), INF)
        rat = np.minimum(up(tB * mY), np.where(np.isfinite(mX), up(tA * mX), INF))
        tAB = np.minimum(np.minimum(diff, tsum), rat)
        ub_r = np.minimum(up(om_vj_u + eW), 1.0)
        phi_l = two_arcsin_sqrt_up(ub, pi_hi)
        phi_r = two_arcsin_sqrt_up(ub_r, pi_hi)
        thb = up(up(1.0 / dn(2.0 * TL)) * np.minimum(up(phi_l / sq_dn(Qs)), up(phi_r / sq_dn(Q1h[:, None]))))
        Lam_ = up(up(P_ * tAB) + up(np.minimum(thb, 0.25) * osc[:, None]))
        # Exact unimodal weight W_j(a0, d) = 1/sqrt(a0 + d vj) - 1/sqrt(a0 + d vj1)
        d0_a0 = b0_m_a0
        d1_a0 = up(B1_ - A0)
        A0_pos = A0 > 0
        A0_s = np.where(A0_pos, A0, 1.0)
        s_lo_pos = s_lo > 0
        s_lo_s = np.where(s_lo_pos, s_lo, 1.0)
        inc = up(d1_a0 * vj1) <= dn(2.0 * A0)
        dec = dn(d0_a0 * vj) >= up(2.0 * A0)
        W_inc = np.where(A0_pos, np.maximum(up(up(1.0 / sq_dn(dn(A0_s + dn(d1_a0 * vj)))) -
                                               dn(1.0 / sq_up(up(A0_s + up(d1_a0 * vj1))))), 0.0), INF)
        W_dec = np.where(A0_pos, np.maximum(up(up(1.0 / sq_dn(dn(A0_s + dn(d0_a0 * vj)))) -
                                               dn(1.0 / sq_up(up(A0_s + up(d0_a0 * vj1))))), 0.0), INF)
        W_peak_den = dn(3.0 * sq_dn(dn(3.0 * A0_s)))
        W_peak_ok = A0_pos & (W_peak_den > 0.0)
        W_peak = np.where(W_peak_ok, up(logp_up(up(vj1 / vj)) / np.where(W_peak_ok, W_peak_den, 1.0)), INF)
        dv_u = up(vj1 - vj)
        W_old_den = dn(2.0 * pow32_dn(s_lo_s))
        sq_slo = sq_dn(s_lo_s)
        W_old_ok = s_lo_pos & (W_old_den > 0.0) & (sq_slo > 0.0)
        W_old = np.where(W_old_ok, np.minimum(up(up(DH * dv_u) / np.where(W_old_ok, W_old_den, 1.0)),
                                              up(1.0 / np.where(W_old_ok, sq_slo, 1.0))), INF)
        W = np.minimum(np.where(inc, W_inc, np.where(dec, W_dec, np.minimum(W_peak, W_old))), W_old)
        co["int_c"] = up(f4 * up(Lam_ * Lam_))
        co["int_W"] = np.where(s_lo_pos, W, INF)
        # First cell (0, v1]
        v1 = float(v[1])
        s_hi1 = up(a1 + up(up(b1 - a1) * v1))
        Qs1, _ = Qs_lo(v1)
        P1 = up(1.0 / dn(dn(2.0 * dn(Tlo * dlo)) * sq_dn(Qs1)))
        KR = up(up(up(P1 * be_hat) / sq_dn(dn(dlo * dn(1.0 - v1)))) +
                up(up(pi_hi / dn(2.0 * Tlo)) * up(osc / sq_dn(dn(dlo * Qs1)))))
        co["lin_c"] = up(up(8.0 * SQRT2_UP) * up(pi_hi * KR))
        w0_den = dn(2.0 * pow32_dn(a0_s))
        sq_a0 = sq_dn(a0_s)
        w0_ok = (a0 > 0.0) & (w0_den > 0.0) & (sq_a0 > 0.0)
        co["W0"] = np.where(w0_ok, np.minimum(up(up(dhi * v1) / np.where(w0_ok, w0_den, 1.0)),
                                              up(1.0 / np.where(w0_ok, sq_a0, 1.0))), INF)
        co["cR"] = up(f8 * up(up(KR * KR) * s_hi1))
        k0_fac = up(2.0 / dn(dlo * Q0h))
        co["kt"] = up(f8 * up(up(P1 * P1) * up(up(k0_fac * k0_fac) * np.maximum(up(pb1 - a0), 0.0))))
        co["CX"] = up(C * up(dhi * v1))
        co["a0"], co["a1"] = a0, a1
        # Last cell [v_{J-1}, 1)
        vl = float(v[J - 1])
        s_loL = dn(a0 + dn(np.maximum(dn(b0 - a0), 0.0) * vl))
        QsL, _ = Qs_lo(1.0)
        PL = up(1.0 / dn(dn(2.0 * dn(Tlo * dlo)) * sq_dn(QsL)))
        co["kB"] = up(f8 * up(up(PL * PL) * up(up(be_hat * be_hat) * np.maximum(up(b1 - pa0), 0.0))))
        co["XB"] = up(dhi * up(1.0 - vl))
        s_loL_s = np.where(s_loL > 0.0, s_loL, 1.0)
        denL_raw = dn(2.0 * pow32_dn(s_loL_s))
        sq_sL = sq_dn(s_loL_s)
        denL_ok = (s_loL > 0.0) & (denL_raw > 0.0) & (sq_sL > 0.0)
        co["denL"] = np.where(denL_ok, denL_raw, 0.0)
        co["denL_ok"] = denL_ok
        om_vl_u = up(1.0 - vl)
        rest = up(PL * up(al_hat * sq_up(up(up(om_vl_u + eW_1d) / vl))))
        phi_rL = two_arcsin_sqrt_up(np.minimum(up(om_vl_u + eW_1d), 1.0), pi_hi)
        thbL = up(up(1.0 / dn(2.0 * Tlo)) * up(phi_rL / sq_dn(Q1h)))
        rest = up(rest + up(np.minimum(thbL, 0.25) * osc))
        co["WL"] = np.where(denL_ok, np.minimum(up(co["XB"] / np.where(denL_ok, denL_raw, 1.0)),
                                                up(1.0 / np.where(denL_ok, sq_sL, 1.0))), INF)
        co["cL"] = up(f8 * up(rest * rest))
        # Shells (unclamped rho with strict positive-denominator guards; quadratic + |sin|^2 <= 1 caps set in set_dE)
        rho = up(up(2.0 * dEm) / dn(dlo * Q0h))
        dl3 = pow32_dn(dn(dlo * dlo))
        pden = dn(dn(dn(pT * pT) * pQ1) * dl3)
        cin0_den = dn(pden * dn(Q0h * Q0h))
        b0_s = np.where(b0 > 0.0, b0, 1.0)
        cout_den = dn(dn(pden * dn(Q1h * Q1h)) * pow32_dn(b0_s))
        co["cin0"] = np.where(cin0_den > 0.0, up(up(pi4 * sq_up(a1)) / np.where(cin0_den > 0.0, cin0_den, 1.0)), INF)
        cout_ok = (cout_den > 0.0) & (b0 > 0.0)
        co["cout"] = np.where(cout_ok, up(up(pi4 * up(b1 * b1)) / np.where(cout_ok, cout_den, 1.0)), INF)
        om_rho = dn(1.0 - rho)
        om_ok = (rho < 1.0) & (om_rho > 0.0)
        om_s = np.where(om_ok, om_rho, 1.0)
        sq_om = sq_dn(om_s)
        cin_den = pow32_dn(om_s)
        cin_ok = om_ok & (sq_om > 0.0) & (cin_den > 0.0)
        co["cin"] = np.where(cin_ok, up(co["cin0"] / np.where(cin_ok, cin_den, 1.0)), INF)
        co["rho1"] = up(2.0 / dn(dlo * Q0h))
        co["be_hat"], co["al_hat"] = be_hat, al_hat
        co["b0"], co["pa0"], co["pb1"] = b0, pa0, pb1
        co["sin_cap"] = np.full(n, INF)
        co["sout_cap"] = np.full(n, INF)
        return co

    def set_dE(self, co, dEmax):
        """Update per-u-cell shell factor (1 - rho)^(-3/2) and |sin|^2 <= 1 shell integral caps (unclamped rho)."""
        if "cin0" not in co:
            return
        rho = up(co["rho1"] * dEmax)
        om_rho = dn(1.0 - rho)
        om_ok = (rho < 1.0) & (om_rho > 0.0)
        om_s = np.where(om_ok, om_rho, 1.0)
        sq_om = sq_dn(om_s)
        cin_den = pow32_dn(om_s)
        cin_ok = om_ok & (sq_om > 0.0) & (cin_den > 0.0)
        co["cin"] = np.where(cin_ok, up(co["cin0"] / np.where(cin_ok, cin_den, 1.0)), INF)
        # Outer shell cap: int_b^{b+om} ds/(2 s^{3/2}) = 1/sqrt(b) - 1/sqrt(b + om) <= 1/sqrt(b0) - 1/sqrt(b0 + om_hat)
        om_hat = np.minimum(up(co["be_hat"] * dEmax), np.maximum(up(co["pb1"] - co["b0"]), 0.0))
        b0_s = np.where(co["b0"] > 0.0, co["b0"], 1.0)
        co["sout_cap"] = np.where(
            co["b0"] > 0.0,
            np.maximum(up(up(1.0 / sq_dn(b0_s)) - dn(1.0 / sq_up(up(co["b0"] + om_hat)))), 0.0),
            INF,
        )
        # Inner shell cap (rigorous monotonicity over a in [a0, a1], unclamped rho with positive-denominator guards):
        #   g1(a) = (a*(1-rho))^(-1/2) - a^(-1/2) decreasing in a -> max at a0
        #   g2(a) = pa0^(-1/2) - a^(-1/2)          increasing in a -> max at a1
        #   S_in <= min(g1(a0), g2(a1))!
        a0 = co["a0"]
        a1 = co["a1"]
        pa0 = co["pa0"]
        a0_pos = a0 > 0.0
        a0_s = np.where(a0_pos, a0, 1.0)
        a_lo1 = dn(a0_s * om_s)
        sq_alo1 = sq_dn(np.where(a_lo1 > 0.0, a_lo1, 1.0))
        g1_ok = a0_pos & om_ok & (sq_om > 0.0) & (a_lo1 > 0.0) & (sq_alo1 > 0.0)
        g1 = np.where(g1_ok,
                      np.maximum(up(up(1.0 / np.where(g1_ok, sq_alo1, 1.0)) - dn(1.0 / sq_up(a0_s))), 0.0),
                      INF)
        pa0_pos = pa0 > 0.0
        pa0_s = np.where(pa0_pos, pa0, 1.0)
        sq_pa0 = sq_dn(pa0_s)
        g2_ok = pa0_pos & (a1 > 0.0) & (sq_pa0 > 0.0)
        g2 = np.where(g2_ok,
                      np.maximum(up(up(1.0 / np.where(g2_ok, sq_pa0, 1.0)) - dn(1.0 / sq_up(np.where(a1 > 0.0, a1, 1.0)))), 0.0),
                      INF)
        co["sin_cap"] = np.minimum(g1, g2)

    def psi_eval2(self, co, nu, nu0=None):
        """Psi-bar at per-pair scales nu (array) using directed pairwise tree sums (`sum_dir`)."""
        C = self.C
        nw = co["nw"]
        fin = co["cap_fin"].copy()
        Lco = co["cap_L"].copy()
        rem = np.full(nw, INF)
        co["_lipv"] = np.full(nw, INF)
        if "Li" not in co:
            return fin, Lco, rem
        nu = np.broadcast_to(np.asarray(nu, float), (nw,))
        nu2 = up(nu * nu)
        tot = sum_dir(up(np.minimum(up(co["int_c"] * nu2[:, None]), C) * co["int_W"]), up)
        tot = up(tot + np.minimum(up(co["lin_c"] * nu), up(np.minimum(up(co["cR"] * nu2), C) * co["W0"])))
        tot = up(tot + self._galpha(co, nu)[0])
        denL = co["denL"]
        denL_ok = co.get("denL_ok", denL > 0.0)
        denL_s = np.where(denL_ok, denL, 1.0)
        tot = up(tot + np.where(denL_ok, up(I_up(up(co["kB"] * nu2), co["XB"], C) / denL_s), INF))
        tot = up(tot + up(np.minimum(up(co["cL"] * nu2), C) * co["WL"]))
        cin_fin = np.isfinite(co["cin"])
        cout_fin = np.isfinite(co["cout"])
        s_in = np.minimum(np.where(cin_fin, up(np.where(cin_fin, co["cin"], 0.0) * nu2), INF), co["sin_cap"])
        s_out = np.minimum(np.where(cout_fin, up(np.where(cout_fin, co["cout"], 0.0) * nu2), INF), co["sout_cap"])
        tot = up(tot + up(s_in + s_out))
        co["_lipv"] = np.where(np.isfinite(tot) & (tot >= 0.0), tot, INF)
        if nu0 is not None:
            nu0 = np.broadcast_to(np.asarray(nu0, float), (nw,))
            n2 = up(nu0 * nu0)
            N0 = nu0[:, None]
            r = sum_dir(up(up(N0 * np.minimum(up(co["int_c"] * N0), sq_up(up(co["int_c"] * C)))) * co["int_W"]), up)
            r = up(r + np.minimum(up(co["lin_c"] * nu0),
                                  up(up(nu0 * np.minimum(up(co["cR"] * nu0), sq_up(up(co["cR"] * C)))) * co["W0"])))
            r = up(r + self._galpha(co, nu0)[1])
            r = up(r + np.where(denL_ok, up(I_rem(co["kB"], nu0, co["XB"], C) / denL_s), INF))
            r = up(r + up(up(nu0 * np.minimum(up(co["cL"] * nu0), sq_up(up(co["cL"] * C)))) * co["WL"]))
            cs_fin = cin_fin & cout_fin
            r = up(r + np.where(cs_fin, up(up(np.where(cs_fin, co["cin"], 0.0) + np.where(cs_fin, co["cout"], 0.0)) * n2), INF))
            rem = np.where(np.isfinite(r) & (r >= 0.0), r, INF)
        return fin, Lco, rem

    def restrict(self, B, H, D):
        """TAIL2 Lemma LB (vi): partner p' and segment lie in boxes meeting B+ = [a0 - alpha, a1] x [b0, b1 + omega].

        Uses exact monotonicity a_t/delta_t <= a1/dlo and b_t/delta_t <= b1/dlo along [p, p'].
        """
        bd = self.bd
        if not bd.dlo[B] > 0 or H.size == 0:
            return H, None
        Q0 = float(np.minimum(np.min(bd.Q0lo[H]), bd.Q0lo[B]))
        Q1 = float(np.minimum(np.min(bd.Q1lo[H]), bd.Q1lo[B]))
        c = float(np.minimum(np.min(bd.cE[H]), bd.cE[B]))
        if not (np.isfinite(Q0) and Q0 > 0.0 and np.isfinite(Q1) and Q1 > 0.0 and np.isfinite(c) and c > 0.0):
            return H, None
        dE = float(up(D / c))
        al = float(up(up(2.0 * up(bd.a1[B] * dE)) / dn(bd.dlo[B] * Q0)))
        om = float(up(up(2.0 * up(bd.b1[B] * dE)) / dn(bd.dlo[B] * Q1)))
        lo_a, hi_b = float(dn(bd.a0[B] - al)), float(up(bd.b1[B] + om))
        keep = (bd.a1[H] >= lo_a) & (bd.a0[H] <= bd.a1[B]) & (bd.b1[H] >= bd.b0[B]) & (bd.b0[H] <= hi_b)
        return H[keep], (lo_a, hi_b)

    def pair_hulls(self, B, H):
        """Per-pair segment hulls S(B, B') within H: boxes on lines common to B and B' with T in [T_lo(B), T_up(B')]."""
        bd = self.bd
        lo = np.maximum(bd.Llo[B], bd.Llo[H])
        hi = np.minimum(bd.Lhi[B], bd.Lhi[H])
        Msk = ((bd.Lhi[H][None, :] >= lo[:, None]) & (bd.Llo[H][None, :] <= hi[:, None]) &
               (bd.Tup[H][None, :] >= bd.Tlo[B]) & (bd.Tlo[H][None, :] <= bd.Tup[H][:, None]))
        np.fill_diagonal(Msk, True)

        def pmin(x):
            return np.min(np.where(Msk, x[H][None, :], INF), 1)

        def pmax(x):
            return np.max(np.where(Msk, x[H][None, :], -INF), 1)

        return dict(
            Q0h=np.minimum(pmin(bd.Q0lo), bd.Q0lo[B]),
            Q1h=np.minimum(pmin(bd.Q1lo), bd.Q1lo[B]),
            oah=np.maximum(pmax(bd.oa), bd.oa[B]),
            obh=np.maximum(pmax(bd.ob), bd.ob[B]),
            c=np.minimum(pmin(bd.cE), bd.cE[B]),
            Q0hh=np.maximum(pmax(bd.Qa), bd.Qa[B]),
            Q1hh=np.maximum(pmax(bd.Qb), bd.Qb[B]),
        )

    def hull_up(self, cand, B, D):
        bd = self.bd
        return cand[(bd.Tup[cand] >= bd.Tlo[B]) & (bd.Tlo[cand] <= up(bd.Tup[B] + D))]

    def hull_sc(self, H, D):
        bd = self.bd
        cmin = float(np.min(bd.cE[H]))
        h = dict(
            Q0h=float(np.min(bd.Q0lo[H])), Q1h=float(np.min(bd.Q1lo[H])),
            oah=float(np.max(bd.oa[H])), obh=float(np.max(bd.ob[H])),
            c=cmin, T=float(np.min(bd.Tlo[H])), bM=float(np.max(bd.b1[H])),
            aM=float(np.max(bd.a1[H])), amin=float(np.min(bd.a0[H])), dC=0.0,
            Q0hh=float(np.max(bd.Qa[H])), Q1hh=float(np.max(bd.Qb[H])),
        )
        if not (np.isfinite(cmin) and cmin > 0.0 and np.isfinite(h["Q0h"]) and h["Q0h"] > 0.0
                and np.isfinite(h["Q1h"]) and h["Q1h"] > 0.0 and np.isfinite(h["T"]) and h["T"] > 0.0):
            h["dEmax"] = INF
            h["kd"] = INF
            return h
        h["dEmax"] = float(up(D / cmin))
        h["kd"] = float(up(4.0 * up(up(h["bM"] / h["Q1h"]) + up(h["aM"] / h["Q0h"]))))
        return h

    # -------------------------------------------------------------- rho-bar for a non-diagonal window box
    def rho_window(self, B, cand):
        """Return (rho_fin, rho_L): rho_Lambda(p) <= rho_fin + rho_L L^(-1/2) for p in B."""
        bd, beta, hL, u = self.bd, self.beta, self.hL, self.u
        K = u.size - 1
        psiB = float(bd.psi[B])
        if not (np.isfinite(psiB) and psiB > 0.0):
            return INF, INF
        # Upper bound on support of gamma_p(u) = [1/(2u) - psi/(2 beta)]_+ (rounded UP: sound!)
        umax = float(np.minimum(float(beta), float(up(float(beta) / psiB))))
        if not (np.isfinite(umax) and umax > 0.0):
            return INF, INF
        K_act = int(np.searchsorted(u, umax, side="left"))
        K_act = min(max(K_act, 1), K)
        u_hi = u[1:K_act + 1]
        Dm = up(u_hi * hL)
        Hs, ABs = [], []
        for d in Dm:
            H_, ab_ = self.restrict(B, self.hull_up(cand, B, float(d)), float(d))
            Hs.append(H_)
            ABs.append(ab_)
        Lh, Lfold = float(bd.Lhi[B]), float(bd.Llo[B])
        Df = np.zeros(K)
        DL = np.zeros(K)
        r0 = INF
        dloB = float(bd.dlo[B])
        k = 0
        while k < K_act:
            H = Hs[k]
            k2 = k
            # Group consecutive u-cells sharing identical H when ab_box expands by <= 0.5% of dloB
            # (evaluating coeffs at k2 uses a wider ab_box and larger dEmax: strictly conservative)
            while (k > 0 and k2 + 1 < K_act and Hs[k2 + 1].size == H.size and np.array_equal(Hs[k2 + 1], H)):
                if ABs[k] is None and ABs[k2 + 1] is None:
                    k2 += 1
                elif ABs[k] is not None and ABs[k2 + 1] is not None:
                    if ((ABs[k][0] - ABs[k2 + 1][0]) <= 0.005 * dloB and
                            (ABs[k2 + 1][1] - ABs[k][1]) <= 0.005 * dloB):
                        k2 += 1
                    else:
                        break
                else:
                    break
            if H.size == 0:
                k = k2 + 1
                continue
            h = self.pair_hulls(B, H)
            h["dEmax"] = up(float(Dm[k2]) / h["c"])
            if ABs[k2] is not None:
                h["ab_box"] = ABs[k2]
            co = self.coeffs_pairs(B, H, h, Lfold)
            for kk in range(k, k2 + 1):
                uk, uk1 = float(u[kk]), float(u[kk + 1])
                self.set_dE(co, up(float(Dm[kk]) / h["c"]))
                nu = up(up(up(bd.Tup[B] + up(uk1 * hL)) * uk1) / h["c"])
                nu0 = up(up(up(bd.Tup[B] + up(uk * hL)) * uk) / h["c"]) if kk == 0 else None
                cf, cL, rem = self.psi_eval2(co, nu, nu0)
                lipv = co["_lipv"]
                m0 = cL == 0
                Dk = float(np.max(np.minimum(lipv[m0], cf[m0]))) if m0.any() else 0.0
                c1, c2 = 0.0, 0.0
                if (~m0).any():
                    Ak = float(np.max(lipv[~m0]))
                    Bk, Ck = float(np.max(cf[~m0])), float(np.max(cL[~m0]))
                    use_lip = Ak <= float(up(Bk + up(Ck / sq_dn(Lh)))) if Lh > 0 else np.isfinite(Ak)
                    c1, c2 = ((Ak, 0.0) if use_lip else (Bk, Ck))
                if not (np.isfinite(Dk) and np.isfinite(c1) and np.isfinite(c2) and Dk >= 0.0 and c1 >= 0.0 and c2 >= 0.0):
                    Df[kk], DL[kk] = INF, INF
                else:
                    Df[kk] = max(Dk, c1) if c2 == 0.0 else float(up(Dk + c1))
                    DL[kk] = c2
                if kk == 0:
                    r0 = float(np.max(rem)) if np.all(np.isfinite(rem) & (rem >= 0.0)) else INF
            k = k2 + 1
        if not np.isfinite(r0):
            self.flag("remainder_fail")
            return INF, INF
        return self._xsup(Df, DL, r0, psiB, K_act=K_act)

    def _xsup(self, Df, DL, r0, psiB, K_act=None):
        """Sup over x in ]0, 1] of sum_{j>=0} gamma(x+j) Dbar(x+j) on monotone x-cells (TAIL2 Sect. 5).

        S10 hardened: fail-closed (INF, INF) on any NaN, negative, non-finite, or empty input/accumulator,
        and exact zero-skipping for d1 == 0.0 / d2 == 0.0 (eliminates cosmetic up(0.0) denormals in rl).
        """
        u, beta = self.u, float(self.beta)
        Df_arr = np.asarray(Df, dtype=float)
        DL_arr = np.asarray(DL, dtype=float)
        K_act = int(Df_arr.size) if K_act is None else int(K_act)
        if (K_act <= 0 or Df_arr.size < K_act or DL_arr.size < K_act
                or not (np.isfinite(r0) and r0 >= 0.0)
                or not (np.isfinite(psiB) and psiB > 0.0)):
            return INF, INF
        Df_s = Df_arr[:K_act]
        DL_s = DL_arr[:K_act]
        if np.any(~(Df_s >= 0.0)) or np.any(~(DL_s >= 0.0)):
            return INF, INF
        Df_m = np.maximum.accumulate(Df_s)
        DL_m = np.maximum.accumulate(DL_s)
        umax = float(np.minimum(beta, float(up(beta / psiB))))
        if not (np.isfinite(umax) and umax >= 0.0):
            return INF, INF
        jmax = int(np.ceil(umax)) + 1
        psi_over_2b_dn = float(dn(psiB / up(2.0 * beta)))

        def gam(x):
            return max(float(up(up(0.5 / x) - psi_over_2b_dn)), 0.0) if x < umax else 0.0

        def Dat(x):                          # Dbar on (u_k, u_{k+1}], linear remainder below u_0
            if x <= u[0]:
                return float(up(up(x / u[0]) * r0)), 0.0
            k = min(max(int(np.searchsorted(u, x, side="left")) - 1, 0), K_act - 1)
            return float(Df_m[k]), float(DL_m[k])

        xs = set(float(x) for x in u if 0.0 < x <= 1.0)
        for j in range(1, jmax + 1):
            xs |= set(float(x - j) for x in u if 0.0 < x - j <= 1.0)
        xs.add(1.0)
        xs = np.array(sorted(xs))
        if xs.size == 0:
            return INF, INF
        best_f, best_L = 0.0, 0.0
        # First cell ]0, x0]: j = 0 term <= r0/(2 u0) (remainder scaling), j >= 1 at x0
        x0 = float(xs[0])
        sf = float(up(r0 / dn(2.0 * u[0]))) if x0 <= u[0] else INF
        sl = 0.0
        for j in range(1, jmax + 1):
            g = gam(float(j))
            if g > 0.0:
                d1, d2 = Dat(float(up(x0 + float(j))))
                if not (np.isfinite(d1) and d1 >= 0.0 and np.isfinite(d2) and d2 >= 0.0):
                    return INF, INF
                if d1 > 0.0:
                    sf = float(up(sf + up(g * d1)))
                if d2 > 0.0:
                    sl = float(up(sl + up(g * d2)))
        if not (np.isfinite(sf) and np.isfinite(sl)):
            return INF, INF
        best_f, best_L = max(best_f, sf), max(best_L, sl)
        for i in range(xs.size - 1):
            xl, xr = float(xs[i]), float(xs[i + 1])
            sf, sl = 0.0, 0.0
            for j in range(0, jmax + 1):
                xj_lo = xl if j == 0 else float(dn(xl + float(j)))
                g = gam(xj_lo)
                if g > 0.0:
                    xj_hi = xr if j == 0 else float(up(xr + float(j)))
                    d1, d2 = Dat(xj_hi)
                    if not (np.isfinite(d1) and d1 >= 0.0 and np.isfinite(d2) and d2 >= 0.0):
                        return INF, INF
                    if d1 > 0.0:
                        sf = float(up(sf + up(g * d1)))
                    if d2 > 0.0:
                        sl = float(up(sl + up(g * d2)))
            if not (np.isfinite(sf) and np.isfinite(sl)):
                return INF, INF
            best_f, best_L = max(best_f, sf), max(best_L, sl)
        return best_f, best_L

    # -------------------------------------------------------------- Lemma C' (hardened v6, optional)
    def int_diag(self, B, cand):
        """Upper bound of int_B |phi'| rho dEdL from TAIL2 Lemma C' (any window box with a0 > 0)."""
        bd, beta, hL, pi_hi = self.bd, float(self.beta), self.hL, self.bd.pi_hi
        a0, a1, b0, b1 = float(bd.a0[B]), float(bd.a1[B]), float(bd.b0[B]), float(bd.b1[B])
        if not a0 > 0.0:
            if bd.diag[B] and not self.useZ:
                self.flag("diag_origin_window")
            return INF
        umax_B = float(np.minimum(beta, float(up(beta / float(bd.psi[B])))))
        if not (np.isfinite(umax_B) and umax_B >= 0.0):
            return INF
        kmax = int(np.ceil(umax_B))
        Hk = exact_harmonic_half_up(kmax) if umax_B > 1.0 else 0.0
        capA = float(up(2.0 * np.maximum(up(up(1.0 / sq_dn(a0)) - dn(1.0 / sq_up(b1))), 0.0)))
        capL = float(up(2.0 * SQRT2_UP))
        da = float(up(a1 - a0))
        db = float(up(b1 - b0))
        w = float(up(b1 - a0))
        dl = float(max(dn(b0 - a1), 0.0))
        wl = float(max(dn(w - db), 0.0))
        I1 = float(up(da * up(up(up(w * w) - dn(wl * wl)) * 0.5)))
        Im = float(up(up(2.0 * da) * up(sq_up(up(dl + db)) - sq_dn(dl))))
        I0 = float(up(da * min(db, w)))
        fm = float(up(2.0 * up(sq_up(up(dl + db)) - sq_dn(dl))))
        f1 = float(up(up(up(w * w) - dn(wl * wl)) * 0.5))
        f0 = float(min(db, w))
        Ja = float(up(2.0 * up(up(1.0 / sq_dn(a0)) - dn(1.0 / sq_up(a1)))))
        qb = float(bd.A["qn_lo"][bd.idx["ib1e"][B]])
        if not qb > 0.0:
            return INF
        IabL = float(up(up(4.0 * up(up(sq_up(a1) - sq_dn(a0)) * up(sq_up(b1) - sq_dn(b0)))) / sq_dn(qb)))
        dens = float(up(up(bd.phip[B] * up(bd.Qa[B] * bd.Qb[B])) * 0.5))
        a32 = float(pow32_dn(a0))
        base = up(Hk * up(up(capA * I1) + up(up(capL * w) * IabL)))
        c4854 = float(up(2.0 * I_SQRT_UP))
        best = INF
        for u1 in [2.0 ** -j for j in range(40, -1, -1)]:
            D1 = float(up(u1 * hL))
            H = self.hull_up(cand, B, D1)
            if H.size == 0:
                raise RuntimeError("empty upward hull in int_diag for box %d" % B)
            h0 = self.hull_sc(H, D1)
            kd, Q0 = h0["kd"], h0["Q0h"]
            dhi_B = float(bd.dhi[B])
            dmax2 = float(up(up(dhi_B * dhi_B) + up(kd * up(D1 / h0["c"]))))
            bcap = float(up(a1 + sq_up(dmax2)))
            keep = (bd.a1[H] >= dn(a0 * 0.5)) & (bd.a0[H] <= a1) & (bd.b1[H] >= b0) & (bd.b0[H] <= bcap)
            H2 = H[keep] if keep.any() else H
            h = self.hull_sc(H2, D1)
            Qm = float(np.minimum(h["Q0h"], h["Q1h"]))
            bMe = float(np.minimum(h["bM"], bcap))
            c = h["c"]
            if not (np.isfinite(Qm) and Qm > 0.0 and np.isfinite(c) and c > 0.0 and np.isfinite(h["T"]) and h["T"] > 0.0
                    and np.isfinite(h0["c"]) and h0["c"] > 0.0 and np.isfinite(Q0) and Q0 > 0.0):
                continue
            K1 = float(up(bMe / dn(h["T"] * pow32_dn(Qm))))
            K2 = float(up(up(up(h["oah"] + h["obh"]) * bMe) / dn(2.0 * Qm)))
            TM = float(up(bd.Tup[B] + D1))
            pref = float(up(up(SQRT12_UP * pi_hi) * up(TM / c)))
            cB = float(up(up(pref * up(up(c4854 * K1) * float(sq_up(sq_up(dmax2))))) / dn(4.0 * a32)))
            cA = float(up(up(pref * up(2.0 * K2)) / dn(4.0 * a32)))
            cD = float(up(up(up(2.0 * SQRT2_UP) * up(kd * hL)) / dn(dn(4.0 * c) * a32)))
            crho = float(up(up(2.0 * hL) / dn(h0["c"] * Q0)))
            tA_ = up(up(up(cB * fm) + up(cA * f1)) + up(cD * f0))
            t = up(up(tA_ * a32) * Ja)
            t = up(t + up(crho * up(up(capA * I0) + up(capL * IabL))))
            c_u = 0.0 if u1 >= umax_B else float(up(0.5 / u1))
            t = up(t + up(c_u * up(up(capA * I1) + up(up(capL * w) * IabL))))
            val = float(up(dens * up(t + base)))
            if np.isfinite(val) and val >= 0.0 and val < best:
                best = val
        return best

    # -------------------------------------------------------------- Tightened Lemma Z (any box, incl. origin)
    def int_Z(self, B, cand):
        """Upper bound of int_B |phi'| rho dEdL from tightened TAIL2 Lemma Z (valid on EVERY box, incl. origin).

        Tightenings over TAIL2 Sect. 7.11 (all elementary & 100% rigorous):
        1. |X_a - X_b| <= max(X_a, X_b) => (|X_a - X_b| + Y)^2 <= w1 (X_a^2 + X_b^2) + w2 Y^2 for 1/w1 + 1/w2 = 1.
        2. On [m, b], m = (a+b)/2 >= mu_lo * b with mu_lo = max(1/2, (a0+b0)/(2 b1)) => factor 1/(sqrt(2) mu_lo^(3/2)).
        3. Unconditional triangle integrals over {a in [a0, min(a1, b1)], a <= b <= b1}, min'd with rectangle & strip.
        4. Hull cap N'_H = 1/sqrt(a'_min(H)) - 1/sqrt(b'_max(H)) in Regimes B & C/k>=1 whenever a'_min(H) > 0.
        5. Exact harmonic H_k (0 when beta/psi_B <= 1) and exact Regime-C cutoff when u* >= beta/psi_B.
        """
        bd, beta, hL = self.bd, float(self.beta), self.hL
        a0, a1, b0, b1 = float(bd.a0[B]), float(bd.a1[B]), float(bd.b0[B]), float(bd.b1[B])
        zi = z_box_integrals(a0, a1, b0, b1)
        I0, I1 = zi["I0"], zi["I1"]
        J1, J2, J3, J4, J5, J6, J7, J8 = (zi[k] for k in ("J1", "J2", "J3", "J4", "J5", "J6", "J7", "J8"))
        qs = float(bd.A["qn_lo"][bd.idx["ib1e"][B]])
        if not qs > 0.0:
            return INF
        cL = float(up(2.0 * sq_up(up(2.0 / qs))))
        psiB = float(bd.psi[B])
        if not (np.isfinite(psiB) and psiB > 0.0):
            return INF
        umax_B = float(np.minimum(beta, float(up(beta / psiB))))
        if not (np.isfinite(umax_B) and umax_B >= 0.0):
            return INF
        kmax = int(np.ceil(umax_B))
        Hk = exact_harmonic_half_up(kmax) if umax_B > 1.0 else 0.0
        psi_over_2b_dn = float(dn(psiB / up(2.0 * beta)))
        dens = float(up(up(bd.phip[B] * up(bd.Qa[B] * bd.Qb[B])) * 0.5))
        mu_lo = max(0.5, float(dn(dn(0.5 * dn(a0 + b0)) / b1)))
        fac_b = float(up(1.0 / dn(SQRT2_DN * pow32_dn(mu_lo))))
        pi_hi = bd.pi_hi
        # Full-range hull cap for Regime C and k >= 1
        Dfull = float(up(max(beta, 1.0) * hL))
        Hfull = self.hull_up(cand, B, Dfull)
        a_min_full = float(np.min(bd.a0[Hfull])) if Hfull.size else 0.0
        b_max_full = float(np.max(bd.b1[Hfull])) if Hfull.size else b1
        if a_min_full > 0.0:
            Np_full = max(float(up(up(1.0 / sq_dn(a_min_full)) - dn(1.0 / sq_up(b_max_full)))), 0.0)
            cap_p_u = min(float(up(cL * J7)), float(up(up(2.0 * Np_full) * I1)))
        else:
            cap_p_u = float(up(cL * J7))
        capJ_u = float(up(up(2.0 * J6) + cap_p_u))
        c4sq2 = float(up(4.0 * SQRT2_UP))
        c2sq2 = float(up(2.0 * SQRT2_UP))
        best = INF
        for us in [2.0 ** -j for j in range(40, -1, -1)]:
            D1 = float(up(us * hL))
            H = self.hull_up(cand, B, D1)
            if H.size == 0:
                raise RuntimeError("empty upward hull in int_Z for box %d" % B)
            h0 = self.hull_sc(H, D1)
            c0, Q00 = h0["c"], float(np.minimum(h0["Q0h"], h0["Q1h"]))
            a_min_H = float(np.min(bd.a0[H])) if H.size else 0.0
            b_max_H = float(np.max(bd.b1[H])) if H.size else b1
            if a_min_H > 0.0:
                Np_H = max(float(up(up(1.0 / sq_dn(a_min_H)) - dn(1.0 / sq_up(b_max_H)))), 0.0)
                cap_p_d = min(float(up(cL * J8)), float(up(up(2.0 * Np_H) * I0)))
            else:
                cap_p_d = float(up(cL * J8))
            capJ_d = float(up(up(2.0 * J5) + cap_p_d))
            keep = (bd.a1[H] >= dn(a0 * 0.5)) & (bd.a0[H] <= a1) & (bd.b1[H] >= b0) & (bd.b0[H] <= up(1.5 * b1))
            H2 = H[keep] if keep.any() else H
            h = self.hull_sc(H2, D1)
            Ts = float(np.maximum(h["T"], float(bd.Tlo[B])))
            Qs_ = float(np.minimum(h["Q0h"], h["Q1h"]))
            c = h["c"]
            if not (np.isfinite(c0) and c0 > 0.0 and np.isfinite(Q00) and Q00 > 0.0
                    and np.isfinite(Ts) and Ts > 0.0 and np.isfinite(Qs_) and Qs_ > 0.0
                    and np.isfinite(c) and c > 0.0):
                continue
            K = float(up(1.0 / dn(Ts * pow32_dn(Qs_))))
            K2 = float(up(up(h["oah"] + h["obh"]) / dn(2.0 * Qs_)))
            TM = float(up(bd.Tup[B] + D1))
            base_K = up(K * up(up(I_SQRT_UP * up(J1 + up(fac_b * J2))) + up(c4sq2 * J3)))
            base_Y = up(up(4.0 * K2) * J4)
            G1_best = INF
            for w1, w2 in Z_WCS_PAIRS:
                g1 = float(up(pi_hi * up(up(sq_up(w1) * base_K) + up(sq_up(w2) * base_Y))))
                if np.isfinite(g1) and g1 >= 0.0 and g1 < G1_best:
                    G1_best = g1
            tA = up(up(up(TM / dn(2.0 * c)) * G1_best) +
                    up(up(hL / dn(dn(2.0 * c) * Qs_)) * up(up(c2sq2 * J1) + J2)))
            c_u_fac = 0.0 if us >= umax_B else max(float(up(up(0.5 / us) - psi_over_2b_dn)), 0.0)
            tB = up(up(up(c_u_fac + Hk) * capJ_u) + up(up(up(2.0 * hL) / dn(c0 * Q00)) * capJ_d))
            val = float(up(dens * up(tA + tB)))
            if np.isfinite(val) and val >= 0.0 and val < best:
                best = val
        return best

    # -------------------------------------------------------------- driver
    def run_wp(self, nLbin=128, progress=500, chunk=None):
        """chunk = (i, n): compute only window boxes B with B % n == i (others get NaN; combine with merge())."""
        bd, beta, hL = self.bd, float(self.beta), self.hL
        t0 = time.time()
        order = np.argsort(bd.Llo)
        Llo_s = bd.Llo[order]
        D = float(up(max(beta, 1.0) * hL))
        contrib = np.zeros(bd.nb)
        rf = np.zeros(bd.nb)
        rl = np.zeros(bd.nb)
        who = np.zeros(bd.nb, dtype=np.int8)         # 1=sup, 2=C', 3=Z
        wins = range(bd.nb) if chunk is None else range(int(chunk[0]), bd.nb, int(chunk[1]))
        if chunk is not None:
            contrib[:] = np.nan
        for cnt, B in enumerate(wins):
            m = np.searchsorted(Llo_s, bd.Lhi[B], side="right")
            cand = order[:m]
            cand = cand[(bd.Lhi[cand] >= bd.Llo[B]) & (bd.Tup[cand] >= bd.Tlo[B]) &
                        (bd.Tlo[cand] <= up(bd.Tup[B] + D))]
            if bd.diag[B]:
                cZ = self.int_Z(B, cand) if self.useZ else INF
                cC = self.int_diag(B, cand) if (self.useC or not self.useZ) else INF
                if np.isnan(cZ):
                    cZ = INF
                if np.isnan(cC):
                    cC = INF
                if cZ < 0.0 or cC < 0.0:
                    raise AssertionError("negative diagonal box bound at B=%d" % B)
                if cZ <= cC:
                    contrib[B], who[B] = cZ, 3
                else:
                    contrib[B], who[B] = cC, 2
                continue
            # Evaluate Lemma Z on near-diagonal or a0 == 0 boxes (and always if requested)
            near_diag = (bd.a0[B] == 0.0) or (bd.dlo[B] <= 3.0 * ((bd.a1[B] - bd.a0[B]) + (bd.b1[B] - bd.b0[B])))
            cZ = self.int_Z(B, cand) if (self.useZ and near_diag) else INF
            cC = self.int_diag(B, cand) if (self.useC and bd.a0[B] > 0.0 and near_diag) else INF
            rf[B], rl[B] = self.rho_window(B, cand)
            # Exact integral of (b - a) over non-diagonal rectangle [a0, a1] x [b0, b1]
            da = float(up(bd.a1[B] - bd.a0[B]))
            db = float(up(bd.b1[B] - bd.b0[B]))
            d_avg = float(up(up(0.5 * up(bd.b0[B] + bd.b1[B])) - dn(0.5 * dn(bd.a0[B] + bd.a1[B]))))
            dens = float(up(up(bd.phip[B] * up(bd.Qa[B] * bd.Qb[B])) * 0.5))
            I_dEdL = float(up(dens * up(up(da * db) * d_avg)))
            c1 = float(up(I_dEdL * rf[B])) if np.isfinite(rf[B]) else INF
            c2 = 0.0
            if not np.isfinite(rl[B]):
                c2 = INF
            elif rl[B] > 0.0:
                qb = float(bd.A["qn_lo"][bd.idx["ib1e"][B]])
                if not (qb > 0.0 and sq_dn(qb) > 0.0):
                    c2 = INF
                else:
                    Iab = float(up(4.0 * up(up(sq_up(bd.a1[B]) - sq_dn(bd.a0[B])) *
                                            up(sq_up(bd.b1[B]) - sq_dn(bd.b0[B])))))
                    c2 = float(up(up(bd.Wd0[B] * up(Iab / sq_dn(qb))) * rl[B]))
            cS = float(up(c1 + c2)) if (np.isfinite(c1) and np.isfinite(c2)) else INF
            if np.isnan(cS):
                cS = INF
            if np.isnan(cC):
                cC = INF
            if np.isnan(cZ):
                cZ = INF
            if cS < 0.0 or cC < 0.0 or cZ < 0.0:
                raise AssertionError("negative box bound at B=%d" % B)
            if cS <= cC and cS <= cZ:
                contrib[B], who[B] = cS, 1
            elif cC <= cZ:
                contrib[B], who[B] = cC, 2
            else:
                contrib[B], who[B] = cZ, 3
            if progress and (cnt + 1) % progress == 0:
                log("  windows %d/%d  %.0fs  flags %s" % (cnt + 1, len(wins), time.time() - t0, self.flags))
        self.contrib, self.rf, self.rl, self.who = contrib, rf, rl, who
        if chunk is not None:
            X, ctops = self.X_binned(nLbin)
            done = ~np.isnan(contrib)
            return dict(
                Lam_over_Sigma=self.Lam, beta=beta, h_Lambda_upper=float(hL),
                chunk=[int(chunk[0]), int(chunk[1])], n_done=int(done.sum()),
                n_window_inf=int(np.sum(np.isinf(contrib[done]))), X=X,
                c_top_min=float(np.min(ctops)), flags=self.flags, seconds=round(time.time() - t0, 1),
            )
        X, ctops = self.X_binned(nLbin)
        cl = exact_tail_closure(contrib, bd.T0_hi, bd.A1, beta, X, self.Lam)
        fin = np.isfinite(contrib)
        res = dict(
            Lam_over_Sigma=self.Lam, beta=beta, h_Lambda_upper=float(hL),
            n_window_inf=int(np.sum(~fin)), c_top_min=float(np.min(ctops)),
            flags=self.flags, seconds=round(time.time() - t0, 1),
            u_cells=int(self.u.size - 1), v_cells=int(self.v.size - 1),
            by_who={str(k): round(8.0 * bd.T0_hi * float(contrib[fin & (who == k)].sum()), 4) for k in (1, 2, 3)},
            cnt_who={str(k): int(np.sum(fin & (who == k))) for k in (1, 2, 3)},
            diag_sum=round(8.0 * bd.T0_hi * float(contrib[fin & bd.diag].sum()), 4),
        )
        res.update(cl)
        return res

    def X_binned(self, nLbin):
        """TAIL.md Lemma X with per-L-bin c_top (directed rounding throughout; see TAIL2_V2.md Sect. 10.2)."""
        bd, beta, hL = self.bd, float(self.beta), self.hL
        Lmax = float(np.max(bd.Lhi))
        L1 = Lmax / float(nLbin)
        Le = np.unique(np.concatenate(([0.0], np.geomspace(1e-14 * Lmax, L1, 80), np.linspace(L1, Lmax, nLbin + 1))))
        Le[-1] = Lmax
        tot = 0.0
        ctops = []
        for i in range(Le.size - 1):
            meet = (bd.Llo <= Le[i + 1]) & (bd.Lhi >= Le[i])
            c = 30.0
            for _ in range(1000):
                band = meet & (bd.eps_lo <= up(up(beta * hL) / c))
                if not band.any():
                    raise RuntimeError("empty band in X_binned for L-bin %d [%g, %g]" % (i, Le[i], Le[i + 1]))
                cE_band = bd.cE[band]
                if not np.all(np.isfinite(cE_band) & (cE_band > 0.0)):
                    raise RuntimeError("non-finite or non-positive cE in X_binned for L-bin %d" % i)
                cc = float(np.min(cE_band))
                if cc >= c:
                    break
                c = cc
            else:
                raise RuntimeError("X_binned c_top fixed-point iteration did not converge")
            if not (np.isfinite(c) and c > 0.0):
                raise RuntimeError("non-positive or non-finite c_top in X_binned")
            ctops.append(c)
            le_lo, le_hi = Le[i], Le[i + 1]
            dsq = float(up(sq_up(le_hi) - sq_dn(le_lo)))
            IN = float(up(up(2.0 * SQRT2_UP) * dsq))
            tot = float(up(tot + up(IN / pow32_dn(c))))
        b_fac = float(up(sq_up(beta) * up(3.0 + up(up(9.0 * beta) / 8.0))))
        h32 = float(up(hL * sq_up(hL)))
        X = float(up(up(up(4.0 * bd.T0_hi) * h32) * up(b_fac * tot)))
        return X, np.array(ctops)


def merge(paths, out=None):
    """Combine chunk records (identical parameters & source hashes; exact partition of all boxes) via exact Fraction."""
    recs = [json.load(open(p)) for p in paths]
    keys = (
        "Lam_over_Sigma", "beta", "h_Lambda_upper", "n_lat", "nr", "grade", "nboxes",
        "uq", "um", "Mgeo", "ntau", "Mosc", "useZ", "useC",
        "sources", "arbprep_sha256", "mhat_sha256", "X", "A1_upper", "T0_hi",
    )
    for r in recs[1:]:
        for k in keys:
            if r.get(k) != recs[0].get(k):
                raise ValueError("chunk records differ in %s" % k)
    n = recs[0]["chunk"][1]
    if not (sorted(r["chunk"][0] for r in recs) == list(range(n)) and all(r["chunk"][1] == n for r in recs)):
        raise ValueError("chunk indices do not form 0..%d" % (n - 1))
    nb = recs[0]["nboxes"]
    contrib = np.full(nb, np.nan)
    who = np.zeros(nb, dtype=np.int8)
    extra = {}
    for p in paths:
        z = np.load(p.replace(".json", ".npz"))
        c = z["contrib"]
        m = ~np.isnan(c)
        if not np.all(np.isnan(contrib[m])):
            raise ValueError("a window box appears in more than one chunk")
        contrib[m] = c[m]
        if "who" in z:
            who[m] = z["who"][m]
        for k in ("Tlo", "Tup", "a0", "b1", "Llo", "Lhi", "diag"):
            extra[k] = z[k]
    if np.any(np.isnan(contrib)):
        raise ValueError("a window box is missing from the chunks")
    r0 = recs[0]
    fin = np.isfinite(contrib)
    cl = exact_tail_closure(contrib, r0["T0_hi"], r0["A1_upper"], r0["beta"], r0["X"], r0["Lam_over_Sigma"])
    flags = {}
    for r in recs:
        for k, v in r["flags"].items():
            flags[k] = flags.get(k, 0) + v
    res = dict(
        Lam_over_Sigma=r0["Lam_over_Sigma"], beta=r0["beta"], h_Lambda_upper=r0["h_Lambda_upper"],
        n_window_inf=int(np.sum(~fin)), c_top_min=r0["c_top_min"], flags=flags,
        seconds_sum=round(sum(r["seconds"] for r in recs), 1), chunks=n,
        by_who={str(k): round(8.0 * r0["T0_hi"] * float(contrib[fin & (who == k)].sum()), 4) for k in (1, 2, 3)},
        cnt_who={str(k): int(np.sum(fin & (who == k))) for k in (1, 2, 3)},
        diag_sum=round(8.0 * r0["T0_hi"] * float(contrib[fin & extra["diag"]].sum()), 4),
        **{k: r0[k] for k in ("n_lat", "nr", "grade", "nboxes", "ndiag", "uq", "um", "Mgeo", "ntau", "Mosc",
                              "useZ", "useC", "A1_record", "mhat_sha256", "arbprep_cache", "arbprep_sha256",
                              "sources", "lemma")},
        chunk_records={os.path.basename(p): sha(p) for p in paths},
    )
    res.update(cl)
    out = out or paths[0].replace("_c0of%d" % n, "_merged")
    with open(out, "w") as f:
        json.dump(res, f, indent=1)
    np.savez(out.replace(".json", ".npz"), contrib=contrib, who=who, **extra)
    print(json.dumps({k: v for k, v in res.items() if k not in ("sources", "chunk_records")}), flush=True)
    return res


def main(n_lat=128, nr=32, Lam=800, beta=1.0, Ku=8, Mgeo=44, nLbin=128, grade=-2.0, tag="", out_dir=None,
         chunk=None, merge_paths=None, uq=8, um=16, ntau=128, Mosc=32, useZ=True, useC=False, progress=1000):
    if merge_paths:
        return merge(merge_paths, out=out_dir)
    t0 = time.time()
    bd = BoxData(n_lat=n_lat, nr=nr, grade=grade, ntau=ntau, Mosc=Mosc)
    cert = WPCert(bd, Lam, beta, Ku=Ku, Mgeo=Mgeo, uq=uq, um=um, useZ=useZ, useC=useC)
    res = cert.run_wp(nLbin=nLbin, progress=progress, chunk=chunk)
    if chunk is not None:
        tag = tag + "_c%dof%d" % (int(chunk[0]), int(chunk[1]))
    res.update(
        uq=uq, um=um, Ku=Ku, Mgeo=Mgeo, ntau=ntau, Mosc=Mosc, useZ=useZ, useC=useC,
        n_lat=n_lat, nr=nr, grade=grade, nboxes=bd.nb, ndiag=int(bd.diag.sum()),
        n_nodes=int(bd.Lat.size), A1_upper=bd.A1, T0_hi=float(bd.T0_hi),
        A1_record="damping/tail/v3/records/records_supm_Ny400_Nv800_M16384.json", mhat_sha256=bd.mhat_sha,
        arbprep_cache=bd.meta.get("cache_file"), arbprep_sha256=bd.meta.get("cache_sha256"),
        sources={os.path.relpath(p, ROOT): sha(p) for p in SRC},
        wall=round(time.time() - t0, 1),
        lemma="TAIL2_V3.md Lemma W' + CE+ + tightened LB/Z (v3 S9+S10 hardened unclamped shells, v6-grade box certificate)",
    )
    od = out_dir or os.path.join(HERE, "records")
    os.makedirs(od, exist_ok=True)
    path = os.path.join(od, "bwp_L%d_Lam%g_b%g%s.json" % (n_lat, Lam, beta, tag))
    with open(path, "w") as f:
        json.dump(res, f, indent=1)
    np.savez(path.replace(".json", ".npz"), contrib=cert.contrib, rf=cert.rf, rl=cert.rl, who=cert.who,
             Tlo=bd.Tlo, Tup=bd.Tup, a0=bd.a0, b1=bd.b1, Llo=bd.Llo, Lhi=bd.Lhi, diag=bd.diag)
    print(json.dumps({k: v for k, v in res.items() if k != "sources"}), flush=True)
    return res


if __name__ == "__main__":
    kw = json.loads(sys.argv[1]) if len(sys.argv) > 1 else {}
    main(**kw)
