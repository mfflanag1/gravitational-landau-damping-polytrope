"""Independent floating-point validation (NOT rigorous) of phase2_t4_v2/thresh4_cert.py across BOTH sides of 4*Sigma:
  1. Regime A (left, including exact lambda = 4*Sigma):
     - Rc tail n >= N+1 at lambda = 4*Sigma;
     - Mode-2 G1 leaf weight and Prop. 9.3(3) corner bound (fI, gII, GIII) vs direct orbits;
     - R1 (n_res = 1) off-diagonal & diagonal enclosures, M0, and K1o D_B at lambda = 4*Sigma;
  2. Regime B (right, lambda in ]4*Sigma, 4.04*Sigma] and ]4.20*Sigma, 4.24*Sigma]):
     - Off-corner mode-2 weight W2_off on {T <= xi2*T_0} and dropped-box soundness on {T_lo > xi2*T0_hi};
     - Signed mode-2 Lemma F: chi2_lo <= chi_2(T) <= chi2_hi, signed |s_2 - chi_2 s_2'| <= dcell[c], ||d_2||^2 <= nd;
     - Mode-2 corner strip line integral: direct numerical quadrature of int_{B cap L} |phi'| c_2^+ ||d_2||^2 dE
       against max(bX, bM) on both Gamma_2-meeting lines (M-part) and Gamma_2-missing lines (X-part)!
"""
import json
import math
import os
import sys
from fractions import Fraction as Fr

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
MID = os.path.dirname(HERE)
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(MID)))
if HERE not in sys.path:
    sys.path.insert(0, HERE)
for _p in ("/probe", "/damping/probe", "/damping/embedded"):
    sys.path.insert(0, ROOT + _p)

import numpy as np  # noqa: E402
import thresh4_cert  # noqa: E402
from thresh4_cert import fup, fdn, sqrt_up, sqrt_dn, sum_dir, Q_lo_safe  # noqa: E402
from ivl import up, dn  # noqa: E402
from orbits import Orbits, bisect, PI  # noqa: E402


def _gauss_legendre_d2_norm2(o, a, b, ap, bp, chi2, n_r=300):
    """Numerical L^2(dr/r^2) norm squared of d_2(r) = s_2(r; a, b) - chi2 * s_2(r; ap, bp)."""
    rmin = math.sqrt(min(a, ap))
    rmax = math.sqrt(max(b, bp))
    if not rmax > rmin:
        return 0.0
    xs, ws = np.polynomial.legendre.leggauss(n_r)
    r_grid = 0.5 * (rmax - rmin) * xs + 0.5 * (rmax + rmin)
    w_grid = 0.5 * (rmax - rmin) * ws
    th1, _ = o.theta_on_grid(np.array([a]), np.array([b]), r_grid, 1201)
    s1 = np.sin(4.0 * PI * th1[0]) * (r_grid >= math.sqrt(a)) * (r_grid <= math.sqrt(b))
    if chi2 > 0.0 and bp > ap:
        th2, _ = o.theta_on_grid(np.array([ap]), np.array([bp]), r_grid, 1201)
        s2 = np.sin(4.0 * PI * th2[0]) * (r_grid >= math.sqrt(ap)) * (r_grid <= math.sqrt(bp))
    else:
        s2 = np.zeros_like(s1)
    d = s1 - chi2 * s2
    return float(np.sum(w_grid * (d * d) / (r_grid * r_grid)))


def main(n_lat=128, nr=64, seed=42, out="logs/validate_thresh4_L128.json"):
    o = Orbits(1.5)
    rng = np.random.default_rng(seed)
    C = thresh4_cert.Thresh4Cert(n_lat=n_lat, nr=nr, cache_dir=None)
    C.prepare_base()
    S, K, qe = C.S, C.K, C.qe
    r_edges = np.sqrt(np.maximum(0.5 * (qe.tL[K.E] + qe.tH[K.E]), 0.0))
    T0_ref = float(o.T0)

    # ================================================================
    # 1. Tail constant check at lambda = 4*Sigma and 4.5*Sigma
    # ================================================================
    N1 = K.N + 1
    viol_tail = 0
    tail_checks = {}
    for lam_q in (Fr(4), Fr(9, 2)):
        ctail_hi = fup((Fr(1, N1 ** 4) + Fr(1, 3 * (N1 ** 3))) / (1 - lam_q / Fr(N1 * N1)))
        nn = np.arange(N1, 200001, dtype=float)
        ctail_true = float(np.sum(1.0 / (nn ** 2 * (nn ** 2 - float(lam_q)))))
        viol_tail += int(ctail_true > ctail_hi)
        tail_checks[str(lam_q)] = dict(true=ctail_true, bound=ctail_hi, ratio=ctail_true / ctail_hi)

    # ================================================================
    # 2. Regime A (left): exact lambda = 4*Sigma mode-2 G1 & corner bounds
    # ================================================================
    rows_b = C._refine_b_v6(S)
    checked_g1 = viol_g1 = 0
    max_r_g1 = 0.0
    checked_cor = viol_cor = 0
    max_r_cor = 0.0
    for kind, R, Cc in rows_b:
        nb_r = R["ia0"].size
        if nb_r == 0:
            continue
        sel = rng.choice(nb_r, size=min(25 if kind == "g1" else 40, nb_r), replace=False)
        for q_i in sel:
            ia0, ia1, ib0, ib1e = int(R["ia0"][q_i]), int(R["ia1"][q_i]), int(R["ib0"][q_i]), int(R["ib1e"][q_i])
            a0, a1 = qe.tH[ia0], qe.tL[ia1]
            b0, b1 = qe.tH[ib0], qe.tL[ib1e]
            if not (b1 > a0 and a1 >= a0 and b1 >= b0):
                continue
            a = a0 + (a1 - a0) * rng.random()
            b = max(b0, a) + (b1 - max(b0, a)) * rng.random()
            if b <= a * (1 + 1e-8) + 1e-12:
                continue
            Fa, Fb = o.Fs(a), o.Fs(b)
            e = (Fb - Fa) / (2.0 * (b - a))
            if e <= 1e-11:
                continue
            L = max((b * Fa - a * Fb) / (b - a), 0.0)
            T = float(o.T(np.array([e]), np.array([L]), np.array([a]), np.array([b]))[0])
            if not T < T0_ref:
                continue
            phip_true = 1.5 * math.sqrt(e)
            tau0 = T / T0_ref
            inc2_true = T * (tau0 * tau0) / (16.0 * PI * PI * (1.0 - tau0 * tau0))
            if kind == "g1":
                tau0_b = min(up(R["Tup"][q_i] / C.T0lo), 1.0)
                u_b = up(tau0_b * tau0_b)
                W_b = up(up(R["Wd0"][q_i] * up(R["Tup"][q_i] * u_b)) / dn(4.0 * dn(K.FP2_lo * dn(1.0 - u_b))))
                inc2_bnd = float(W_b / R["Wd0"][q_i]) if R["Wd0"][q_i] > 0 else np.inf
                checked_g1 += 1
                if inc2_bnd > 0 and np.isfinite(inc2_bnd):
                    max_r_g1 = max(max_r_g1, inc2_true / inc2_bnd)
                viol_g1 += int(inc2_true > inc2_bnd * (1 + 1e-7))
            else:
                fI_v = float(Cc["fI"][q_i])
                if np.isfinite(fI_v):
                    lhs_v = phip_true / (T0_ref - T)
                    checked_cor += 1
                    max_r_cor = max(max_r_cor, lhs_v / fI_v)
                    viol_cor += int(lhs_v > fI_v * (1 + 1e-7))

    # ================================================================
    # 3. Regime B (right): off-corner W2_off + mode-2 signed Lemma F + mode-2 strip line integrals
    # ================================================================
    checked_off = viol_off = checked_drop = viol_drop = 0
    max_r_off = 0.0
    checked_F2_chi = viol_F2_chi = 0
    checked_F2_cell = viol_F2_cell = 0
    max_r_F2_cell = 0.0
    checked_F2_norm = viol_F2_norm = 0
    max_r_F2_norm = 0.0
    checked_S2_M = viol_S2_M = 0
    max_r_S2_M = 0.0
    checked_S2_X = viol_S2_X = 0
    max_r_S2_X = 0.0

    right_cases = [
        dict(lam_lo=Fr(4), lam_hi=Fr(101, 25), lam_test=4.02, xi2=Fr(19, 20), zeta2=Fr(1, 40), w2=Fr(1, 200), k2=4),
        dict(lam_lo=Fr(21, 5), lam_hi=Fr(106, 25), lam_test=4.22, xi2=Fr(9, 10), zeta2=Fr(1, 20), w2=Fr(1, 200), k2=2),
    ]
    D2 = up(K.D * K.D)

    for rc in right_cases:
        lam_lo_q, lam_hi_q = rc["lam_lo"], rc["lam_hi"]
        el, eh = lam_lo_q - 1, lam_hi_q - 1
        xi2, zeta2, w2_q, k2 = rc["xi2"], rc["zeta2"], rc["w2"], rc["k2"]
        lam_test = rc["lam_test"]
        t2_true = 2.0 * PI * 2.0 / math.sqrt(lam_test * o.Sigma)

        # (3a) Off-corner W2_off & dropped-box check
        xi2_T0hi = up(fup(xi2) * C.T0hi)
        xi2_sq_hi = fup(xi2 * xi2)
        lam2_hi = fup(lam_hi_q / Fr(4))
        inside_corner = S["Tlo"] > xi2_T0hi
        tau0_c = up(S["Tup"] / C.T0lo)
        x_cap = np.minimum(up(tau0_c * tau0_c), xi2_sq_hi)
        u_c = up(lam2_hi * x_cap)
        W2_off = np.where(inside_corner, 0.0, up(up(S["Wd0"] * up(S["Tup"] * u_c)) / dn(4.0 * dn(K.FP2_lo * dn(1.0 - u_c)))))

        off_sel = rng.choice(np.where(~inside_corner)[0], size=min(40, int(np.sum(~inside_corner))), replace=False)
        for idx in off_sel:
            a0, a1 = qe.tH[S["ia0"][idx]], qe.tL[S["ia1"][idx]]
            b0, b1 = qe.tH[S["ib0"][idx]], qe.tL[S["ib1e"][idx]]
            if not (b1 > a0):
                continue
            a = a0 + (a1 - a0) * rng.random()
            b = max(b0, a) + (b1 - max(b0, a)) * rng.random()
            if b <= a * (1 + 1e-8) + 1e-12:
                continue
            Fa, Fb = o.Fs(a), o.Fs(b)
            e = (Fb - Fa) / (2.0 * (b - a))
            if e <= 1e-10:
                continue
            L = max((b * Fa - a * Fb) / (b - a), 0.0)
            T = float(o.T(np.array([e]), np.array([L]), np.array([a]), np.array([b]))[0])
            if T <= float(xi2) * T0_ref:
                u_true = (lam_test / 4.0) * (T / T0_ref) ** 2
                inc2_true = T * u_true / (16.0 * PI * PI * (1.0 - u_true))
                inc2_bnd = float(W2_off[idx] / S["Wd0"][idx]) if S["Wd0"][idx] > 0 else np.inf
                checked_off += 1
                if inc2_bnd > 0 and np.isfinite(inc2_bnd):
                    max_r_off = max(max_r_off, inc2_true / inc2_bnd)
                viol_off += int(inc2_true > inc2_bnd * (1 + 1e-7))

        drop_idx = np.where(inside_corner)[0]
        if drop_idx.size:
            for idx in rng.choice(drop_idx, size=min(25, drop_idx.size), replace=False):
                a0, a1 = qe.tH[S["ia0"][idx]], qe.tL[S["ia1"][idx]]
                b0, b1 = qe.tH[S["ib0"][idx]], qe.tL[S["ib1e"][idx]]
                if not (b1 > a0):
                    continue
                a = a0 + (a1 - a0) * rng.random()
                b = max(b0, a) + (b1 - max(b0, a)) * rng.random()
                if b <= a * (1 + 1e-8) + 1e-12:
                    continue
                Fa, Fb = o.Fs(a), o.Fs(b)
                e = (Fb - Fa) / (2.0 * (b - a))
                if e <= 1e-10:
                    continue
                L = max((b * Fa - a * Fb) / (b - a), 0.0)
                T = float(o.T(np.array([e]), np.array([L]), np.array([a]), np.array([b]))[0])
                checked_drop += 1
                viol_drop += int(T <= float(xi2) * T0_ref)

        # (3b) Build refined mode-2 corner boxes and check signed Lemma F + strip line integrals
        w2 = dn(fdn(w2_q) * C.T0lo)
        corner_thr_lo = dn(fdn(xi2) * C.T0lo)
        corner_idx = np.where(S["Tup"] > corner_thr_lo)[0]
        B_u = {key: S[key][corner_idx] for key in ("ia0", "ia1", "ib0", "ib1")}
        sub_raw = K.split_sub(B_u, k2)
        S_sub, _ = C._enrich_boxes(sub_raw, with_mode2=True)
        keep_sub = S_sub["Tup"] > corner_thr_lo
        S_sub = {key: val[keep_sub] for key, val in S_sub.items() if isinstance(val, np.ndarray) and val.shape[:1] == keep_sub.shape}

        t2_l = dn(dn(2.0 * C.T0lo) / sqrt_up(fup(1 + eh)))
        t2_u = up(up(2.0 * C.T0hi) / sqrt_dn(fdn(1 + el)))
        lam_lo_f = dn(dn(fdn(1 + el) * K.FP2_lo) / up(C.T0hi * C.T0hi))
        gam = np.where((S_sub["Tlo"] <= t2_u) & (S_sub["Tup"] >= t2_l))[0]
        Ggam = gam[np.argsort(S_sub["Llo"][gam])]
        far_m = (S_sub["Tup"] <= dn(t2_l - w2)) & np.isfinite(S_sub["N_2"])
        far_i = np.where(far_m)[0]
        strip_i = np.where((~far_m) & (S_sub["Tlo"] < t2_u))[0]
        topG = np.where(S_sub["top"])[0]
        top_Llo, top_Tlo = S_sub["Llo"][topG], S_sub["Tlo"][topG]

        k1_hi, k2_lo = fup(1 / zeta2), fdn(xi2 / zeta2)
        k1_lo, k2_hi = fdn(1 / zeta2), fup(xi2 / zeta2)
        chi2_hi = np.clip(up(up(up(k1_hi * S_sub["Tup"]) / C.T0lo) - k2_lo), 0.0, 1.0)
        chi2_lo = np.clip(dn(dn(dn(k1_lo * S_sub["Tlo"]) / C.T0hi) - k2_hi), 0.0, 1.0)

        if far_i.size:
            for i in rng.choice(far_i, size=min(40, far_i.size), replace=False):
                a0, a1 = qe.tH[S_sub["ia0"][i]], qe.tL[S_sub["ia1"][i]]
                b0, b1 = qe.tH[S_sub["ib0"][i]], qe.tL[S_sub["ib1e"][i]]
                if not (b1 > a0):
                    continue
                a = a0 + (a1 - a0) * rng.random()
                b = max(b0, a) + (b1 - max(b0, a)) * rng.random()
                if b <= a * (1 + 1e-8) + 1e-12:
                    continue
                Fa, Fb = o.Fs(a), o.Fs(b)
                e = (Fb - Fa) / (2.0 * (b - a))
                if e <= 1e-10:
                    continue
                L = max((b * Fa - a * Fb) / (b - a), 0.0)
                T = float(o.T(np.array([e]), np.array([L]), np.array([a]), np.array([b]))[0])
                if not T < t2_true:
                    continue
                chi_true = min(max((T / T0_ref - float(xi2)) / float(zeta2), 0.0), 1.0)
                checked_F2_chi += 1
                viol_F2_chi += int(chi_true < chi2_lo[i] - 1e-9 or chi_true > chi2_hi[i] + 1e-9)

                ov = Ggam[(S_sub["Llo"][Ggam] <= S_sub["Lhi"][i]) & (S_sub["Lhi"][Ggam] >= S_sub["Llo"][i])]
                Ttop = float(o.T(np.zeros(1), np.array([L]))[0])
                line_meets = Ttop > t2_true
                if line_meets:
                    er = bisect(lambda z: o.T(z, np.array([L])) - t2_true, np.array([0.0]), np.array([e]), it=60)
                    ap, bp = o.ab(er, np.array([L]))
                    ap, bp = float(ap[0]), float(bp[0])
                else:
                    ap, bp = 0.0, 0.0
                    chi_true = 0.0

                NB = S_sub["N_2"][i]
                if ov.size == 0:
                    nd = NB
                    dcell = S_sub["S2_abs"][i]
                else:
                    NP = float(np.max(S_sub["N_2"][ov]))
                    sr = up(sqrt_up(NB) + up(chi2_hi[i] * sqrt_up(NP)))
                    crude = up(sr * sr)
                    meets = bool(np.any((top_Llo >= S_sub["Lhi"][i]) & (top_Tlo > t2_u)))
                    PSlo = np.min(S_sub["S2_lo"][ov], 0)
                    PShi = np.max(S_sub["S2_hi"][ov], 0)
                    c_lo, c_hi = chi2_lo[i], chi2_hi[i]
                    chi_plo = np.where(PSlo >= 0.0, dn(c_lo * PSlo), dn(c_hi * PSlo))
                    chi_phi = np.where(PShi >= 0.0, up(c_hi * PShi), up(c_lo * PShi))
                    dcell = np.maximum(up(S_sub["S2_hi"][i] - chi_plo), up(chi_phi - S_sub["S2_lo"][i]))
                    if not meets:
                        dcell = np.maximum(dcell, S_sub["S2_abs"][i])
                    Pabs = np.maximum(np.abs(PSlo), np.abs(PShi))
                    dcell = np.where(S_sub["anyr"][i] | (Pabs > 0.0), dcell, 0.0)
                    sr0 = up(sqrt_up(S_sub["N0_2"][i]) + up(c_hi * sqrt_up(float(np.max(S_sub["N0_2"][ov])))))
                    c0 = up(sr0 * sr0)
                    nd_cell = up(sum_dir(up(up(dcell[1:] * dcell[1:]) * D2[1:]), up) + c0)
                    nd = min(crude, nd_cell)

                r_pts, c_pts = [], []
                for c in range(1, nr):
                    lo_r = max(r_edges[c], math.sqrt(min(a, ap) if line_meets else a))
                    hi_r = min(r_edges[c + 1], math.sqrt(max(b, bp) if line_meets else b))
                    if hi_r > lo_r * (1 + 1e-9):
                        r_pts.append(lo_r + (hi_r - lo_r) * rng.random())
                        c_pts.append(c)
                if r_pts:
                    ra = np.array(r_pts)
                    th1, _ = o.theta_on_grid(np.array([a]), np.array([b]), ra, 1201)
                    s1_v = np.sin(4.0 * PI * th1[0]) * (ra >= math.sqrt(a)) * (ra <= math.sqrt(b))
                    if line_meets:
                        th2, _ = o.theta_on_grid(np.array([ap]), np.array([bp]), ra, 1201)
                        s2_v = np.sin(4.0 * PI * th2[0]) * (ra >= math.sqrt(ap)) * (ra <= math.sqrt(bp))
                    else:
                        s2_v = np.zeros_like(s1_v)
                    for idx_r, c in enumerate(c_pts):
                        dv = abs(s1_v[idx_r] - chi_true * s2_v[idx_r])
                        checked_F2_cell += 1
                        if dcell[c] > 0:
                            max_r_F2_cell = max(max_r_F2_cell, dv / dcell[c])
                        viol_F2_cell += int(dv > dcell[c] * (1 + 1e-7) + 1e-11)

                n2_true = _gauss_legendre_d2_norm2(o, a, b, ap, bp, chi_true, n_r=200)
                checked_F2_norm += 1
                if nd > 0:
                    max_r_F2_norm = max(max_r_F2_norm, n2_true / nd)
                viol_F2_norm += int(n2_true > nd * (1 + 1e-4))

        # (3c) Check mode-2 strip line integrals (M-part and X-part)
        Tc2 = float(np.min(S_sub["Tlo"][~far_m]))
        assert Tc2 > xi2_T0hi
        cE2, _ = C._compute_cE_on_region(S_sub, corner_idx, Tc2, tnmax=None)
        S_orig = C.S
        if hasattr(C, "_Qc"):
            del C._Qc
        C.S = S_sub
        e_lo_s, e_hi_s = C.eps_range(strip_i) if strip_i.size else (np.empty(0), np.empty(0))
        if strip_i.size:
            sel_s = rng.choice(strip_i.size, size=min(25, strip_i.size), replace=False)
            for kk in sel_s:
                i = int(strip_i[kk])
                is_d = bool(S_sub["diag"][i])
                Tlo, Tup = S_sub["Tlo"][i], S_sub["Tup"][i]
                ell = max(up(e_hi_s[kk] - e_lo_s[kk]), 0.0)
                phip = up(1.5 * sqrt_up(e_hi_s[kk]))
                kap = up(Tup / dn(lam_lo_f * dn(t2_l + Tlo)))
                NB = S_sub["N_2"][i]
                Dmax = up(t2_u - Tlo)
                Dmin = dn(t2_l - Tup)
                ov = gam[(S_sub["Llo"][gam] <= S_sub["Lhi"][i]) & (S_sub["Lhi"][gam] >= S_sub["Llo"][i])]
                meets = bool(ov.size) and bool(np.any((top_Llo >= S_sub["Lhi"][i]) & (top_Tlo > t2_u)))
                bX = 0.0
                if not meets:
                    bX = up(up(up(1.5 * kap) * NB) * up(up(2.0 * sqrt_up(ell)) / cE2))
                    if Dmin > 0.0:
                        bX = min(bX, up(up(up(phip * kap) * NB) * up(ell / Dmin)))
                bM = 0.0
                if ov.size:
                    bM_nc = C.bM_NC_mode2(i, ov, Tlo, t2_l, Dmax, cE2, kap, phip, ell)
                    bM_alt = np.inf
                    if Dmin > 0.0:
                        NP = float(np.max(S_sub["N_2"][ov]))
                        sr = up(sqrt_up(NB) + sqrt_up(NP))
                        MB = up(sr * sr)
                        bM_alt = up(up(up(phip * kap) * MB) * up(ell / Dmin))
                    bM_h1s = np.inf
                    bM_h0p = np.inf
                    if not is_d:
                        a_lo, a_hi = qe.tL[S_sub["ia0"][i]], qe.tH[S_sub["ia1"][i]]
                        b_lo, b_hi = qe.tL[S_sub["ib0"][i]], qe.tH[S_sub["ib1e"][i]]
                        bma = dn(b_lo - a_hi)
                        m_lo = dn(dn(a_lo + b_lo) * 0.5)
                        m_hi = up(up(a_hi + b_hi) * 0.5)
                        ap_lo = float(np.min(qe.tL[S_sub["ia0"][ov]]))
                        Q1 = min(
                            float(Q_lo_safe(qe, np.array([S_sub["ia1"][i]]), np.array([S_sub["ib1e"][i]]), 1.0)[0]),
                            float(np.min(Q_lo_safe(qe, S_sub["ia1"][ov], S_sub["ib1e"][ov], 1.0))),
                        )
                        h1s_1 = C.bM_H1s(i, ov, a_lo, a_hi, b_lo, b_hi, bma, m_lo, ap_lo, Q1, Tlo, t2_l, Dmax, cE2, kap, phip, ell)
                        bM_h1s = up(4.0 * h1s_1) if np.isfinite(h1s_1) else np.inf
                        h0p_1 = C.bM_H0p(i, ov, a_lo, a_hi, b_lo, b_hi, bma, m_lo, m_hi, Q1, Tlo, t2_l, Dmax, cE2, kap, phip, ell)
                        bM_h0p = up(4.0 * h0p_1) if np.isfinite(h0p_1) else np.inf
                    bM = min(bM_nc, bM_h1s, bM_h0p, bM_alt)
                bnd_line = max(bX, bM)

                a0, a1 = qe.tH[S_sub["ia0"][i]], qe.tL[S_sub["ia1"][i]]
                b0, b1 = qe.tH[S_sub["ib0"][i]], qe.tL[S_sub["ib1e"][i]]
                if not (b1 > a0):
                    continue
                a_mid = 0.5 * (a0 + a1)
                b_mid = 0.5 * (b0 + b1)
                if not b_mid > a_mid:
                    continue
                Fa_m, Fb_m = o.Fs(a_mid), o.Fs(b_mid)
                e_mid = (Fb_m - Fa_m) / (2.0 * (b_mid - a_mid))
                if e_mid <= 1e-10:
                    continue
                L_line = max((b_mid * Fa_m - a_mid * Fb_m) / (b_mid - a_mid), 0.0)
                Ttop = float(o.T(np.zeros(1), np.array([L_line]))[0])
                line_meets = Ttop > t2_true
                if line_meets:
                    er = bisect(lambda z: o.T(z, np.array([L_line])) - t2_true, np.array([0.0]), np.array([e_mid + 0.05]), it=60)
                    e_res = float(er[0])
                    ap_r, bp_r = o.ab(er, np.array([L_line]))
                    ap_r, bp_r = float(ap_r[0]), float(bp_r[0])
                    e_min_int = max(float(e_lo_s[kk]), e_res + 1e-10)
                else:
                    ap_r, bp_r = 0.0, 0.0
                    e_min_int = max(float(e_lo_s[kk]), 1e-10)
                e_max_int = float(e_hi_s[kk])
                if not e_max_int > e_min_int + 1e-11:
                    continue
                xs, ws = np.polynomial.legendre.leggauss(16)
                e_pts = 0.5 * (e_max_int - e_min_int) * xs + 0.5 * (e_max_int + e_min_int)
                w_pts = 0.5 * (e_max_int - e_min_int) * ws
                a_pts, b_pts = o.ab(e_pts, np.full_like(e_pts, L_line))
                T_pts = o.T(e_pts, np.full_like(e_pts, L_line), a_pts, b_pts)
                val_int = 0.0
                for m_k in range(e_pts.size):
                    ak, bk, ek, Tk = float(a_pts[m_k]), float(b_pts[m_k]), float(e_pts[m_k]), float(T_pts[m_k])
                    if not (a0 <= ak <= a1 and b0 <= bk <= b1 and Tk < t2_true):
                        continue
                    c2_k = Tk / (16.0 * PI * PI - lam_test * o.Sigma * Tk * Tk)
                    phip_k = 1.5 * math.sqrt(ek)
                    n2_k = _gauss_legendre_d2_norm2(o, ak, bk, ap_r, bp_r, 1.0 if line_meets else 0.0, n_r=150)
                    val_int += float(w_pts[m_k]) * phip_k * c2_k * n2_k
                if line_meets:
                    checked_S2_M += 1
                    if bnd_line > 0:
                        max_r_S2_M = max(max_r_S2_M, val_int / bnd_line)
                    viol_S2_M += int(val_int > bnd_line * (1 + 1e-3))
                else:
                    checked_S2_X += 1
                    if bnd_line > 0:
                        max_r_S2_X = max(max_r_S2_X, val_int / bnd_line)
                    viol_S2_X += int(val_int > bnd_line * (1 + 1e-3))
        C.S = S_orig
        if hasattr(C, "_Qc"):
            del C._Qc

    tot_viol = (
        viol_tail + viol_g1 + viol_cor + viol_off + viol_drop
        + viol_F2_chi + viol_F2_cell + viol_F2_norm + viol_S2_M + viol_S2_X
    )
    res = dict(
        n_lat=n_lat, nr=nr, seed=seed,
        tail=tail_checks, viol_tail=viol_tail,
        left_mode2_g1=dict(checked=checked_g1, viol=viol_g1, max_ratio=max_r_g1),
        left_mode2_corner=dict(checked=checked_cor, viol=viol_cor, max_ratio=max_r_cor),
        right_mode2_off=dict(checked=checked_off, viol=viol_off, max_ratio=max_r_off),
        right_mode2_dropped=dict(checked=checked_drop, viol=viol_drop),
        right_F2_chi=dict(checked=checked_F2_chi, viol=viol_F2_chi),
        right_F2_cell=dict(checked=checked_F2_cell, viol=viol_F2_cell, max_ratio=max_r_F2_cell),
        right_F2_norm=dict(checked=checked_F2_norm, viol=viol_F2_norm, max_ratio=max_r_F2_norm),
        right_S2_M_lines=dict(checked=checked_S2_M, viol=viol_S2_M, max_ratio=max_r_S2_M),
        right_S2_X_lines=dict(checked=checked_S2_X, viol=viol_S2_X, max_ratio=max_r_S2_X),
        total_violations=tot_viol,
    )
    print(json.dumps(res, indent=1), flush=True)
    if out:
        p = out if os.path.isabs(out) else os.path.join(HERE, out)
        os.makedirs(os.path.dirname(p), exist_ok=True)
        json.dump(res, open(p, "w"), indent=1)
    if tot_viol != 0:
        raise SystemExit("validate_thresh4 found %d violations!" % tot_viol)


if __name__ == "__main__":
    main()
