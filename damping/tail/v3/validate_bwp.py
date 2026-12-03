"""Independent floating-point validation (NOT part of any proof) of ALL TAIL2_V2.md / v2 unclamped tail lemmas:
  Lemma P   : |q'(s)| bounds (q1lo <= |q'| <= q1up <= 5 pi^6 / 16)
  Lemma O   : osc_sigma kappa_a <= oa, osc_sigma kappa_b <= ob
  Lemma CE+ : cE(B) <= d_E T(E, L) on both non-diagonal and diagonal boxes
  Lemma R/R': L >= a b q(b) and ||s_m(p)||^2 <= 1/sqrt(a) - 1/sqrt(b) <= sqrt(2/L)
  Lemma LB  : box Psi-bar(nu) (same-orbit tA/tB, b1/dlo, qe.Q, 2 arcsin, W_j, unclamped shells, r0) >= ||s_m(p) - s_m(p')||^2
  Lemma W'  : rho_window >= float rho_Lambda(p)
  Lemma C'  : int_diag >= float int_B |phi'| rho_Lambda dE dL (for a0 > 0)
  Lemma Z   : tightened int_Z >= float int_B |phi'| rho_Lambda dE dL (incl. diagonal & origin boxes!)
  Z ints    : all 10 z_box_integrals across all boxes
  _xsup     : adversarial unit tests at beta = 1.0, 1.5
  SF-1      : auditor counterexample regression test (a = 1, a' = 2^-21, rho = 1 - 2^-21) + boundary/underflow guards
  S10       : fail-closed NaN / non-positive / empty-band / zero-rounding / exact-0.0 unit tests

Writes logs/validate_bwp_v3.json.
Usage: python3 validate_bwp.py '{"n_lat": 64, "Lam": 800, "beta": 1.0, "seed": 42}'
"""
from fractions import Fraction as Fr
import json
import os
import sys
import time
import numpy as np

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(HERE)))
for _p in ("probe", "damping/probe", "damping/embedded", "damping/tail"):
    sys.path.insert(0, os.path.join(ROOT, _p))
sys.path.insert(0, HERE)

import bw_cert  # noqa: E402
import bwp_cert  # noqa: E402
import model_probe  # noqa: E402
from tail_ops import up, sha  # noqa: E402
from orbits import Orbits, PI  # noqa: E402

assert os.path.dirname(os.path.abspath(bwp_cert.__file__)) == HERE
assert os.path.dirname(os.path.abspath(bw_cert.__file__)) == HERE


def orbit_from_ab(o, a, b):
    Fa, Fb = float(o.st.F(a)), float(o.st.F(b))
    e = (Fb - Fa) / (2.0 * (b - a))
    L = (b * Fa - a * Fb) / (b - a)
    return e, max(L, 0.0)


def partner_at_T(o, L, e_lo, e_hi, T_target, iters=28):
    """Find e in (e_lo, e_hi) with T(e, L) = T_target (T is strictly decreasing in e = E0 - E)."""
    lo, hi = float(e_lo), float(e_hi)
    T_lo = float(o.T(np.array([lo]), np.array([L]))[0])
    if T_lo < T_target:
        return None
    for _ in range(iters):
        mid = 0.5 * (lo + hi)
        Tm = float(o.T(np.array([mid]), np.array([L]))[0])
        if Tm > T_target:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def float_D_pair(o, a, b, ap, bp, m_real, ntau=401, ns=140):
    """Float quadrature of ||s_m(p) - s_m(p')||^2_{L^2(dr/r^2)} for real m = (T + Delta)/h."""
    tot = 0.0
    for s0, s1, mode in ((ap, a, "in"), (a, b, "com"), (b, bp, "out")):
        if s1 <= s0 * (1.0 + 1e-13):
            continue
        t = np.linspace(1e-4, 1.0 - 1e-4, ns)
        u = 0.5 * (1.0 - np.cos(PI * t))
        s = s0 + (s1 - s0) * u
        ds = np.gradient(s)
        r = np.sqrt(s)
        w = ds / (2.0 * s ** 1.5)
        thp, _ = o.theta_on_grid(np.array([ap]), np.array([bp]), r, ntau)
        sp = np.sin(2.0 * PI * m_real * thp[0]) * (thp[0] > 0)
        if mode == "com":
            th, _ = o.theta_on_grid(np.array([a]), np.array([b]), r, ntau)
            sm = np.sin(2.0 * PI * m_real * th[0]) * (th[0] > 0)
            tot += float(np.sum((sm - sp) ** 2 * w))
        else:
            tot += float(np.sum(sp ** 2 * w))
    return tot


def float_rho_orbit(o, a, b, psiB, beta, hL, xs=None, hs_frac=(1.0, 0.5)):
    """Lower-estimate float rho_Lambda(p) using vectorized line interpolation + 2 secant steps."""
    e, L = orbit_from_ab(o, a, b)
    if e <= 1e-6:
        return 0.0
    e_top = min(1e-6, 0.1 * e)
    # Build quick 16-point T(e) table on [e_top, e] (1 vectorized call!)
    eg = np.linspace(e_top, e, 16)
    Tg = o.T(eg, np.full_like(eg, L))
    T = float(Tg[-1])
    T_top = float(Tg[0])
    if xs is None:
        xs = [1e-3, 4e-3, 1.5e-2, 5e-2, 0.15, 0.4, 0.75]
    umax = min(beta, beta / psiB)
    kmax = int(np.ceil(umax))
    # Collect all admissible (hf, x, k, Tp) and invert T(e) in batch via interpolation
    best = 0.0
    for hf in hs_frac:
        h = hf * hL
        for x in xs:
            s_val = 0.0
            for k in range(0, kmax + 1):
                u = x + k
                if u >= umax:
                    continue
                g = max(0.5 / u - psiB / (2.0 * beta), 0.0)
                if g <= 0.0:
                    continue
                Delta = u * h
                Tp = T + Delta
                if Tp >= T_top:
                    continue
                # Invert monotonic decreasing Tg(eg) via interp + 2 secant/Newton refinements
                ep = float(np.interp(Tp, Tg[::-1], eg[::-1]))
                for _ in range(2):
                    de_s = min(1e-5 * max(ep, 1e-6), 0.25 * min(ep - e_top, e - ep)) if (e_top < ep < e) else 0.0
                    if de_s <= 0:
                        break
                    T2 = o.T(np.array([ep - de_s, ep, ep + de_s]), np.full(3, L))
                    dTde = (T2[2] - T2[0]) / (2.0 * de_s)
                    if abs(dTde) > 1e-12:
                        ep = float(np.clip(ep - (T2[1] - Tp) / dTde, e_top, e))
                if ep >= e:
                    continue
                ap, bp = o.ab(np.array([ep]), np.array([L]))
                ap, bp = float(ap[0]), float(bp[0])
                # Use exact integer mode n = ceil(Tp / h) so h_eff = Tp / n <= h <= hL and sin(2 pi n * 1/2) = 0
                n_int = max(int(np.ceil(Tp / h)), 1)
                h_eff = Tp / float(n_int)
                u_eff = Delta / h_eff
                if u_eff >= umax:
                    continue
                g_eff = max(0.5 / u_eff - psiB / (2.0 * beta), 0.0)
                if g_eff <= 0.0:
                    continue
                D = float_D_pair(o, a, b, ap, bp, float(n_int), ntau=301, ns=100)
                s_val += g_eff * D
            if s_val > best:
                best = s_val
    return best


def quad_z_integrals(a0, a1, b0, b1, nq=24):
    """High-accuracy 2D Gauss-Legendre quadrature of the 10 Lemma Z integrals over D_B = [a0,a1]x[b0,b1] cap {a<=b}.

    Uses substitutions a = t^2 (da = 2 t dt) and b = u^2 (db = 2 u du) so EVERY integrand (including a^(-1/2),
    b^(-1/2), (ab)^(-1/2), N, and b*N_h/del) is completely nonsingular even when a0 == b0 == 0,
    and splits a at b0 (if a0 < b0 < au) so the lower u-limit sqrt(max(b0, a)) is piecewise smooth.
    """
    au = min(a1, b1)
    keys = ("I0", "I1", "J1", "J2", "J3", "J4", "J5", "J6", "J7", "J8")
    if au <= a0 or b1 <= max(b0, a0):
        return {k: 0.0 for k in keys}
    gx, gw = np.polynomial.legendre.leggauss(nq)
    tx, tw = 0.5 * (gx + 1.0), 0.5 * gw
    segs = []
    if a0 < b0 < au:
        segs.append((a0, b0))
        segs.append((b0, au))
    else:
        segs.append((a0, au))
    acc = {k: 0.0 for k in keys}
    sq2 = np.sqrt(2.0)
    u_hi = np.sqrt(b1)
    for s_lo, s_hi in segs:
        t0, t1 = np.sqrt(s_lo), np.sqrt(s_hi)
        t = t0 + (t1 - t0) * tx                       # (nq,)
        wt_t = (t1 - t0) * tw                         # dt
        u_lo = np.sqrt(np.maximum(b0, t * t))         # (nq,)
        uspan = np.maximum(u_hi - u_lo, 0.0)          # (nq,)
        u = u_lo[:, None] + uspan[:, None] * tx[None, :]  # (nq, nq)
        wt = wt_t[:, None] * (uspan[:, None] * tw[None, :])  # dt du
        t2 = t[:, None]
        a2 = t2 * t2
        b2 = u * u
        del_ = b2 - a2
        # Jacobian da db = 4 t u dt du
        jac = 4.0 * t2 * u
        w = wt * jac
        # Exact cancellation-free integrands * jac:
        #   a^(-1/2) * jac = 4 u,  b^(-1/2) * jac = 4 t,  N * jac = 4 (u - t),  (ab)^(-1/2) * jac = 4
        #   (b N_h / del) * jac = 4 u^3 / (sqrt(t^2+u^2) * (sqrt(t^2+u^2) + sqrt(2) t))
        r_tu = np.hypot(t2, u)
        j3_jac = 4.0 * (u * u * u) / (r_tu * (r_tu + sq2 * t2))
        acc["I0"] += float(np.sum(w))
        acc["I1"] += float(np.sum(w * del_))
        acc["J1"] += float(np.sum(wt * (4.0 * u)))
        acc["J2"] += float(np.sum(wt * (4.0 * t2)))
        acc["J3"] += float(np.sum(wt * j3_jac))
        acc["J4"] += float(np.sum(wt * (4.0 * b2 * (u - t2))))
        acc["J5"] += float(np.sum(wt * (4.0 * (u - t2))))
        acc["J6"] += float(np.sum(wt * (4.0 * del_ * (u - t2))))
        acc["J7"] += float(np.sum(wt * (4.0 * del_)))
        acc["J8"] += float(np.sum(wt * 4.0))
    return acc


def test_xsup_cases(bd, Lam):
    """Adversarial unit tests for WPCert._xsup at beta = 1.0 and beta = 1.5 (incl. non-monotone Df/DL & last-cell j>=1)."""
    viol = 0
    cases = []

    def eval_direct_sup(u, Df, DL, r0, psiB, beta, K_act):
        umax = min(beta, beta / psiB)
        jmax = int(np.ceil(umax)) + 1
        # Dense grid including all exact breakpoints u_k - j and +/- eps perturbations
        pts = set(np.linspace(1e-6, 1.0, 4000).tolist())
        pts.add(1.0)
        for j in range(0, jmax + 1):
            for uk in u[:K_act + 1]:
                x = float(uk - j)
                if 0.0 < x <= 1.0:
                    pts.add(x)
                    if x * (1.0 - 1e-12) > 0.0:
                        pts.add(x * (1.0 - 1e-12))
                    if x * (1.0 + 1e-12) <= 1.0:
                        pts.add(x * (1.0 + 1e-12))
        best_f, best_L = 0.0, 0.0
        for x in pts:
            sf, sl = 0.0, 0.0
            for j in range(0, jmax + 1):
                y = x + j
                if y >= umax:
                    continue
                g = max(0.5 / y - psiB / (2.0 * beta), 0.0)
                if g <= 0.0:
                    continue
                if y <= u[0]:
                    d1, d2 = (y / u[0]) * r0, 0.0
                else:
                    k = min(max(int(np.searchsorted(u, y, side="left")) - 1, 0), K_act - 1)
                    d1, d2 = float(Df[k]), float(DL[k])
                sf += g * d1
                sl += g * d2
            best_f = max(best_f, sf)
            best_L = max(best_L, sl)
        return best_f, best_L

    # Test suite: (label, beta, psiB, kind)
    for label, beta_t, psiB_t, kind in (
        ("b1_nonmono_first_cell", 1.0, 1.0, "first_peak"),
        ("b1_nonmono_multi_Kact_lt_K", 1.0, 2.0, "multi_peak"),
        ("b15_j1_hits_last_cell_K", 1.5, 1.0, "last_peak"),
        ("b15_j1_hits_Kact_lt_K", 1.5, 1.2, "last_peak"),
        ("b15_nonmono_mixed", 1.5, 1.05, "multi_peak"),
    ):
        c_t = bwp_cert.WPCert(bd, Lam, beta_t, uq=4, um=10, useZ=True)
        u = c_t.u
        K = u.size - 1
        umax = min(beta_t, float(up(beta_t / psiB_t)))
        K_act = min(max(int(np.searchsorted(u, umax, side="left")), 1), K)
        Df = np.zeros(K)
        DL = np.zeros(K)
        if kind == "first_peak":
            Df[:K_act] = 10.0
            DL[0] = 5.0
            r0 = 2.0
        elif kind == "last_peak":
            Df[:K_act] = np.linspace(1.0, 3.0, K_act)
            Df[K_act - 1] = 100.0
            DL[:K_act] = np.linspace(0.5, 2.0, K_act)
            DL[K_act - 1] = 80.0
            r0 = 0.5
        else:
            # Oscillatory non-monotone Df and DL with peaks at k=0, mid, and K_act-1
            idx = np.arange(K_act)
            Df[:K_act] = 5.0 + 4.0 * np.cos(0.7 * idx)
            DL[:K_act] = 3.0 + 2.5 * np.sin(0.9 * idx + 1.1)
            Df[0] = 20.0
            DL[0] = 15.0
            Df[K_act - 1] = 25.0
            DL[K_act - 1] = 18.0
            r0 = 3.0
        rf_b, rl_b = c_t._xsup(Df, DL, r0, psiB_t, K_act=K_act)
        rf_true, rl_true = eval_direct_sup(u, Df, DL, r0, psiB_t, beta_t, K_act)
        ok = (rf_b >= rf_true * (1.0 - 1e-12)) and (rl_b >= rl_true * (1.0 - 1e-12))
        if not ok:
            viol += 1
        cases.append(dict(
            label=label, beta=beta_t, psiB=psiB_t, K_act=K_act, K=K,
            rf_ratio=round(rf_true / max(rf_b, 1e-300), 6),
            rl_ratio=round(rl_true / max(rl_b, 1e-300), 6),
            ok=ok,
        ))
    return dict(checked=len(cases), violations=viol, cases=cases)


def test_sf1_unclamped_shell(cert):
    """Regression test for independent audit SF-1 (2026-12-02 AUDIT.md lines 41-43).

    Tests the exact auditor counterexample (a = 1, a' = 2^-21, rho = 1 - 2^-21) where the exact
    inner-shell integral int_{2^-21}^1 ds/(2 s^{3/2}) = 2^(21/2) - 1 = 1447.1546878700494...,
    verifying g1 >= 1447.1546878700494 and cin >= (1 - rho)^(-3/2) = 2^(63/2), plus strict
    positive-denominator guards at rho = 1 - 2^-53, rho = 1.0, rho > 1.0, rho = inf,
    subnormal a0 underflow, g2 fallback, and psi_eval2 at cin = inf with nu = 0.
    """
    viol = 0
    cases = []

    def make_co(a0, a1, pa0, cin0=1.0, rho1=1.0):
        return dict(
            nw=1,
            cin0=np.array([cin0], dtype=float),
            cout=np.array([1.0], dtype=float),
            rho1=np.array([rho1], dtype=float),
            be_hat=np.array([1.0], dtype=float),
            b0=np.array([2.0], dtype=float),
            pb1=np.array([2.0], dtype=float),
            a0=np.array([a0], dtype=float),
            a1=np.array([a1], dtype=float),
            pa0=np.array([pa0], dtype=float),
        )

    # Case 1: Auditor counterexample a = 1, a' = 2^-21, rho = 1 - 2^-21 (exact binary64)
    # Exact integral = sqrt(2^21) - 1; check exact rational square: (g1 + 1)^2 >= 2^21 and cin^2 >= 2^63.
    rho_aud = 1.0 - 2.0 ** (-21)
    co = make_co(a0=1.0, a1=1.0, pa0=0.0, cin0=1.0, rho1=1.0)
    cert.set_dE(co, rho_aud)
    g1_val = float(co["sin_cap"][0])
    cin_val = float(co["cin"][0])
    ok1 = bool(
        np.isfinite(g1_val)
        and (Fr(g1_val) + 1) ** 2 >= Fr(2 ** 21)
        and np.isfinite(cin_val)
        and Fr(cin_val) ** 2 >= Fr(2 ** 63)
    )
    if not ok1:
        viol += 1
    cases.append(dict(
        label="auditor_counterexample_rho_1_minus_2m21",
        rho=rho_aud, g1=g1_val, exact_integral_floor=1447.1546878700494,
        cin=cin_val, exact_cin_floor=3037000499.97605, ok=ok1,
    ))

    # Case 2a: Unclamped near-1 finite boundary: dEmax = 1 - 2^-52 => up(rho1*dEmax) = 1 - 2^-53 < 1
    # Exact integral at rho = 1 - 2^-53 is sqrt(2^53) - 1; exact cin = (2^53)^(3/2) => cin^2 >= 2^159.
    dE_52 = 1.0 - 2.0 ** (-52)
    co2 = make_co(a0=1.0, a1=1.0, pa0=0.0, cin0=1.0, rho1=1.0)
    cert.set_dE(co2, dE_52)
    g1_2 = float(co2["sin_cap"][0])
    cin_2 = float(co2["cin"][0])
    ok2 = bool(
        np.isfinite(g1_2)
        and (Fr(g1_2) + 1) ** 2 >= Fr(2 ** 53)
        and np.isfinite(cin_2)
        and Fr(cin_2) ** 2 >= Fr(2 ** 159)
    )
    if not ok2:
        viol += 1
    cases.append(dict(label="dE_1_minus_2m52_finite_unclamped", dEmax=dE_52, g1=g1_2, cin=cin_2, ok=ok2))

    # Case 2b: dEmax = 1 - 2^-53 => up(1.0 * dEmax) rounds up to 1.0, so positive-denominator guard MUST return inf
    dE_53 = 1.0 - 2.0 ** (-53)
    co2b = make_co(a0=1.0, a1=1.0, pa0=0.0, cin0=1.0, rho1=1.0)
    cert.set_dE(co2b, dE_53)
    ok2b = bool(np.isposinf(co2b["cin"][0]) and np.isposinf(co2b["sin_cap"][0]))
    if not ok2b:
        viol += 1
    cases.append(dict(
        label="dE_1_minus_2m53_rounds_to_1_guard",
        dEmax=dE_53, cin_is_inf=bool(np.isposinf(co2b["cin"][0])),
        sin_cap_is_inf=bool(np.isposinf(co2b["sin_cap"][0])), ok=ok2b,
    ))

    # Case 3: rho == 1.0, rho == 1.5, rho == inf must return inf (positive-denominator guard)
    for lbl, r_bad in (("rho_eq_1", 1.0), ("rho_gt_1", 1.5), ("rho_inf", float(np.inf))):
        co_b = make_co(a0=1.0, a1=1.0, pa0=0.0, cin0=1.0, rho1=1.0)
        cert.set_dE(co_b, r_bad)
        ok_b = bool(np.isposinf(co_b["cin"][0]) and np.isposinf(co_b["sin_cap"][0]))
        if not ok_b:
            viol += 1
        cases.append(dict(label=lbl, cin_is_inf=bool(np.isposinf(co_b["cin"][0])),
                          sin_cap_is_inf=bool(np.isposinf(co_b["sin_cap"][0])), ok=ok_b))

    # Case 4: Subnormal a0 underflow in a_lo1 = dn(a0 * om_rho) -> g1 must safely return inf (no NaN)
    co_u = make_co(a0=1e-320, a1=1e-320, pa0=0.0, cin0=1.0, rho1=1.0)
    cert.set_dE(co_u, rho_aud)
    ok_u = bool(np.isposinf(co_u["sin_cap"][0]) and not np.isnan(co_u["sin_cap"][0]))
    if not ok_u:
        viol += 1
    cases.append(dict(label="subnormal_a0_underflow_guard", sin_cap_is_inf=bool(np.isposinf(co_u["sin_cap"][0])), ok=ok_u))

    # Case 5: rho >= 1.0 with pa0 > 0 cleanly falls back to g2(a1) = 1/sqrt(pa0) - 1/sqrt(a1)
    co_fb = make_co(a0=0.5, a1=1.0, pa0=0.25, cin0=1.0, rho1=1.0)
    cert.set_dE(co_fb, 1.0)
    g2_val = float(co_fb["sin_cap"][0])
    ok_fb = bool(np.isposinf(co_fb["cin"][0]) and np.isfinite(g2_val) and Fr(g2_val) >= Fr(1))
    if not ok_fb:
        viol += 1
    cases.append(dict(label="rho_ge_1_fallback_to_g2", g2=g2_val, ok=ok_fb))

    # Case 6: psi_eval2 with cin = inf and nu = 0.0 must select sin_cap cleanly (zero NaN)
    J = cert.v.size - 1
    co_p = dict(
        nw=1, Li=np.array([0]),
        cap_fin=np.array([10.0]), cap_L=np.array([0.0]),
        int_c=np.zeros((1, J - 2)), int_W=np.zeros((1, J - 2)),
        lin_c=np.array([0.0]), cR=np.array([0.0]), W0=np.array([0.0]),
        kt=np.array([0.0]), a0=np.array([0.5]), a1=np.array([1.0]), CX=np.array([1.0]),
        kB=np.array([0.0]), XB=np.array([1.0]), denL=np.array([1.0]),
        cL=np.array([0.0]), WL=np.array([0.0]),
        cin=np.array([np.inf]), cout=np.array([0.0]),
        sin_cap=np.array([1.25]), sout_cap=np.array([0.0]),
    )
    _, _, rem_p = cert.psi_eval2(co_p, np.array([0.0]), np.array([0.0]))
    lip_p = float(co_p["_lipv"][0])
    ok_p = bool(np.isfinite(lip_p) and Fr(lip_p) >= Fr(5, 4) and np.isposinf(rem_p[0]))
    if not ok_p:
        viol += 1
    cases.append(dict(label="psi_eval2_inf_cin_nu0_no_nan", lipv=lip_p, rem_is_inf=bool(np.isposinf(rem_p[0])), ok=ok_p))

    return dict(checked=len(cases), violations=viol, cases=cases)


def test_s10_guards(bd, cert):
    """Explicit unit tests for EVERY S10 NaN, non-positive, empty-band, and zero-rounding guard in tail/v3."""
    import tail_ops
    viol = 0
    cases = []

    def rec(label, ok, **extra):
        nonlocal viol
        if not ok:
            viol += 1
        cases.append(dict(label=label, ok=bool(ok), **extra))

    # 1. logp_up: NaN, 0.0, -1.0, -inf -> +inf; (0, 1] -> 0.0; >1 -> finite upper bound; +inf -> +inf
    vals = tail_ops.logp_up(np.array([np.nan, 0.0, -1.0, -np.inf, 0.5, 1.0, 2.0, np.inf]))
    rec("logp_up_domain_and_nan",
        bool(np.isposinf(vals[0]) and np.isposinf(vals[1]) and np.isposinf(vals[2]) and np.isposinf(vals[3])
             and vals[4] == 0.0 and vals[5] == 0.0 and np.isfinite(vals[6]) and vals[6] > np.log(2.0)
             and np.isposinf(vals[7])))

    # 2. I_up and I_rem: NaN and negative inputs -> +inf; kappa=0 -> 0.0
    iu_nan = tail_ops.I_up(np.array([np.nan, -1.0, 0.0, 1.0]), np.array([1.0, 1.0, 1.0, np.nan]), 4.0)
    rec("I_up_nan_and_neg",
        bool(np.isposinf(iu_nan[0]) and np.isposinf(iu_nan[1]) and iu_nan[2] == 0.0 and np.isposinf(iu_nan[3])))
    ir_nan = tail_ops.I_rem(np.array([np.nan, -1.0, 1.0]), np.array([1.0, 1.0, np.nan]), np.array([1.0, 1.0, 1.0]), 4.0)
    rec("I_rem_nan_and_neg", bool(np.all(np.isposinf(ir_nan))))

    # 3. _galpha underflow & NaN guards (k*a0^2 underflow must never feed negative ratio into logp_up)
    co_ga = dict(
        kt=np.array([1e-200, np.nan]),
        a0=np.array([1e-200, 0.5]),
        a1=np.array([1e-199, 1.0]),
        CX=np.array([1.0, 1.0]),
    )
    g_val, g_max = cert._galpha(co_ga, np.array([1e-100, 1.0]))
    rec("galpha_underflow_and_nan",
        bool(np.isfinite(g_val[0]) and g_val[0] >= 0.0 and np.isposinf(g_val[1]) and np.isposinf(g_max[1])))

    # 4. _xsup NaN in Df, DL, r0, psiB, negative Df, and empty K_act -> (inf, inf)
    K = cert.u.size - 1
    Df_ok = np.ones(K)
    DL_zero = np.zeros(K)
    # 4a. Clean exact 0.0 in rl when DL == 0 (tail.md M-2: no up(0.0) denormals!)
    rf_z, rl_z = cert._xsup(Df_ok, DL_zero, 1.0, 1.0, K_act=K)
    rec("xsup_exact_zero_rl_no_denormal", bool(np.isfinite(rf_z) and rf_z > 0.0 and rl_z == 0.0), rl=rl_z)

    # 4b. NaN in Df -> (inf, inf)
    Df_nan = Df_ok.copy()
    Df_nan[5] = np.nan
    rf_n, rl_n = cert._xsup(Df_nan, DL_zero, 1.0, 1.0, K_act=K)
    rec("xsup_nan_Df_fail_closed", bool(np.isposinf(rf_n) and np.isposinf(rl_n)))

    # 4c. NaN in DL -> (inf, inf)
    DL_nan = DL_zero.copy()
    DL_nan[5] = np.nan
    rf_n2, rl_n2 = cert._xsup(Df_ok, DL_nan, 1.0, 1.0, K_act=K)
    rec("xsup_nan_DL_fail_closed", bool(np.isposinf(rf_n2) and np.isposinf(rl_n2)))

    # 4d. NaN r0 / negative Df / empty K_act -> (inf, inf)
    rf_r0, rl_r0 = cert._xsup(Df_ok, DL_zero, np.nan, 1.0, K_act=K)
    Df_neg = Df_ok.copy()
    Df_neg[3] = -0.1
    rf_ng, rl_ng = cert._xsup(Df_neg, DL_zero, 1.0, 1.0, K_act=K)
    rf_em, rl_em = cert._xsup(np.empty(0), np.empty(0), 1.0, 1.0, K_act=0)
    rec("xsup_nan_r0_neg_empty",
        bool(np.isposinf(rf_r0) and np.isposinf(rl_r0) and np.isposinf(rf_ng) and np.isposinf(rl_ng)
             and np.isposinf(rf_em) and np.isposinf(rl_em)))

    # 5. X_binned empty-band raises RuntimeError (tail.md M-4)
    class _DummyBD:
        Llo = np.array([0.0])
        Lhi = np.array([0.1])
        eps_lo = np.array([1e9])  # impossible to meet band eps_lo <= beta*hL/c
        cE = np.array([1.0])
        T0_hi = bd.T0_hi

    old_bd = cert.bd
    raised_empty = False
    try:
        cert.bd = _DummyBD()
        try:
            cert.X_binned(4)
        except RuntimeError:
            raised_empty = True
    finally:
        cert.bd = old_bd
    rec("X_binned_empty_band_raises", raised_empty)

    # 6. NaN-safe restrict min(cE, ...): NaN in bd.cE[B] must fall back to unrestricted (H, None)
    nd_idx = np.where(~bd.diag)[0]
    B_test = int(nd_idx[0])
    H_test = np.array([B_test, int(nd_idx[1])], dtype=int)
    orig_cE = float(bd.cE[B_test])
    try:
        bd.cE[B_test] = np.nan
        H_out, ab_out = cert.restrict(B_test, H_test, 0.01)
        ok_res = bool(ab_out is None and np.array_equal(H_out, H_test))
    finally:
        bd.cE[B_test] = orig_cE
    rec("restrict_nan_cE_fail_closed", ok_res)

    # 7. exact_tail_closure rejects negative box contribution
    raised_neg = False
    try:
        tail_ops.exact_tail_closure(np.array([1.0, -1e-9]), bd.T0_hi, bd.A1, 1.0, 0.1, 800)
    except AssertionError:
        raised_neg = True
    rec("exact_tail_closure_rejects_negative", raised_neg)

    # 8. psi_eval2 zero-denL guard returns inf (never negative-huge)
    J = cert.v.size - 1
    co_dl = dict(
        nw=1, Li=np.array([0]),
        cap_fin=np.array([10.0]), cap_L=np.array([0.0]),
        int_c=np.zeros((1, J - 2)), int_W=np.zeros((1, J - 2)),
        lin_c=np.array([0.0]), cR=np.array([0.0]), W0=np.array([0.0]),
        kt=np.array([0.0]), a0=np.array([0.5]), a1=np.array([1.0]), CX=np.array([1.0]),
        kB=np.array([1.0]), XB=np.array([1.0]), denL=np.array([0.0]), denL_ok=np.array([False]),
        cL=np.array([0.0]), WL=np.array([np.inf]),
        cin=np.array([0.0]), cout=np.array([0.0]),
        sin_cap=np.array([1.0]), sout_cap=np.array([1.0]),
    )
    _, _, rem_dl = cert.psi_eval2(co_dl, np.array([1.0]), np.array([1.0]))
    rec("psi_eval2_zero_denL_guard", bool(np.isposinf(co_dl["_lipv"][0]) and np.isposinf(rem_dl[0])))

    return dict(checked=len(cases), violations=viol, cases=cases)


def run(n_lat=64, nr=32, Lam=800, beta=1.0, grade=-2.0, seed=42):
    t0 = time.time()
    rng = np.random.default_rng(seed)
    bd = bw_cert.BoxData(n_lat=n_lat, nr=nr, grade=grade, ntau=128, Mosc=32)
    cert = bwp_cert.WPCert(bd, Lam, beta, uq=8, um=16, useZ=True, useC=True)
    # Separate instance with float-resolvable u_0 = beta * 2^-14 for remainder scaling test
    cert_rem = bwp_cert.WPCert(bd, Lam, beta, Mgeo=14, uq=4, um=14, useZ=True)
    o = Orbits(1.5)
    qp = o.st.q.derivative()
    R2 = o.R ** 2
    out = dict(n_lat=n_lat, nr=nr, Lam=Lam, beta=beta, grade=grade, seed=seed, nboxes=bd.nb)

    # 1. Lemma P: |q'(s)| bounds
    violP, maxrP, minrP = 0, 0.0, 1e9
    for _ in range(500):
        s = float(R2 * (rng.random() ** 2))
        val = abs(float(qp(s)))
        c = int(np.clip(np.searchsorted(bd.qe.tH, s, side="right") - 1, 0, bd.qe.n - 1))
        lo_c = int(np.clip(np.searchsorted(bd.qe.tL, s, side="right") - 1, 0, bd.qe.n - 1))
        up_b = float(bd.q1up[c])
        lo_b = float(bd.q1lo[lo_c])
        if val > up_b * (1.0 + 1e-12) or val < lo_b * (1.0 - 1e-12) or val > bd.q1max:
            violP += 1
        maxrP = max(maxrP, val / up_b)
        if val > 0:
            minrP = min(minrP, lo_b / val)
    out["lemma_P"] = dict(checked=500, violations=violP, max_true_over_up=round(maxrP, 6),
                          min_lo_over_true=round(minrP, 6), q1max=float(bd.q1max))
    print("Lemma P:", out["lemma_P"], file=sys.stderr, flush=True)

    # 2. Lemma O: osc kappa_a, osc kappa_b
    violO, max_ra, max_rb, chkO = 0, 0.0, 0.0, 0
    cand_O = rng.choice(bd.nb, min(200, bd.nb), replace=False)
    for B in cand_O:
        a = bd.a0[B] + (bd.a1[B] - bd.a0[B]) * rng.random()
        b_lo = max(bd.b0[B], a)
        if bd.b1[B] <= b_lo * (1.0 + 1e-6):
            continue
        b = b_lo + (bd.b1[B] - b_lo) * rng.random()
        oa_f, ob_f = model_probe.kappa_osc(o, qp, a, b)
        chkO += 1
        if oa_f > bd.oa[B] * (1.0 + 1e-12) or ob_f > bd.ob[B] * (1.0 + 1e-12):
            violO += 1
        max_ra = max(max_ra, oa_f / max(bd.oa[B], 1e-30))
        max_rb = max(max_rb, ob_f / max(bd.ob[B], 1e-30))
    out["lemma_O"] = dict(checked=chkO, violations=violO, max_oa_ratio=round(float(max_ra), 6),
                          max_ob_ratio=round(float(max_rb), 6))
    print("Lemma O:", out["lemma_O"], file=sys.stderr, flush=True)

    # 3. Lemma CE+: cE(B) <= d_E T on both non-diagonal and diagonal boxes
    violCE, maxrCE, chkCE, chkCE_d = 0, 0.0, 0, 0
    diag_idx = np.where(bd.diag)[0]
    nd_idx = np.where(~bd.diag)[0]
    selCE = np.concatenate([
        rng.choice(diag_idx, min(80, diag_idx.size), replace=False),
        rng.choice(nd_idx, min(220, nd_idx.size), replace=False),
    ])
    for B in selCE:
        a = bd.a0[B] + (bd.a1[B] - bd.a0[B]) * rng.random()
        b_lo = max(bd.b0[B], a)
        if bd.b1[B] <= b_lo * (1.0 + 1e-5):
            continue
        b = b_lo + (bd.b1[B] - b_lo) * rng.random()
        e, L = orbit_from_ab(o, a, b)
        if e <= 1e-5:
            continue
        ec = float(o.ecirc_of_L(np.array([L]))[0][0])
        if not e < ec * (1.0 - 1e-5):
            continue
        h_fd = min(1e-6, 0.05 * e, 0.05 * (ec - e))
        dET = float((o.T(np.array([e - h_fd]), np.array([L]))[0] -
                     o.T(np.array([e + h_fd]), np.array([L]))[0]) / (2.0 * h_fd))
        chkCE += 1
        if bd.diag[B]:
            chkCE_d += 1
        r = float(bd.cE[B]) / dET
        maxrCE = max(maxrCE, r)
        if bd.cE[B] > dET * (1.0 + 1e-9):
            violCE += 1
    out["lemma_CE_plus"] = dict(checked=chkCE, checked_diag=chkCE_d, violations=violCE,
                                max_cE_over_dET=round(float(maxrCE), 6))
    print("Lemma CE+:", out["lemma_CE_plus"], file=sys.stderr, flush=True)

    # 4. Lemma R / R': L >= a b q(b) and 1/sqrt(a) <= sqrt(2/L) and L in [Llo, Lhi]
    violR, maxrRp, maxrR = 0, 0.0, 0.0
    chkR = 0
    for B in selCE:
        # Stay strictly inside box interior (avoid 1e-12 spline vs Arb mismatch on degenerate corner)
        a_lo, a_hi = bd.qe.tH[bd.idx["ia0"][B]], bd.qe.tL[bd.idx["ia1"][B]]
        b_lo0, b_hi = bd.qe.tH[bd.idx["ib0"][B]], bd.qe.tL[bd.idx["ib1e"][B]]
        if a_hi <= a_lo or b_hi <= b_lo0:
            continue
        a = a_lo + (a_hi - a_lo) * rng.random()
        b_lo = max(b_lo0, a)
        if a <= 1e-6 or b_hi <= b_lo * (1.0 + 1e-5):
            continue
        b = b_lo + (b_hi - b_lo) * rng.random()
        e, L = orbit_from_ab(o, a, b)
        if e <= 1e-6 or L <= 1e-12:
            continue
        qb = float(o.st.q(b))
        chkR += 1
        rRp = (a * b * qb) / L
        maxrRp = max(maxrRp, rRp)
        # Allow 1e-7 float tolerance for cubic-spline F(s) vs Arb F(s)
        if a * b * qb > L * (1.0 + 1e-7) or bd.Llo[B] > L * (1.0 + 1e-7) or L > bd.Lhi[B] * (1.0 + 1e-7):
            violR += 1
        rR = (1.0 / np.sqrt(a)) / np.sqrt(2.0 / L)
        maxrR = max(maxrR, rR)
        if rR > 1.0 + 1e-7:
            violR += 1
    out["lemma_R_Rprime"] = dict(checked=chkR, violations=violR, max_abq_over_L=round(float(maxrRp), 6),
                                 max_invsra_over_sqrt2L=round(float(maxrR), 6))
    print("Lemma R/R':", out["lemma_R_Rprime"], file=sys.stderr, flush=True)

    order = np.argsort(bd.Llo)
    Llo_s = bd.Llo[order]
    Dfull = float(up(max(beta, 1.0) * cert.hL))

    def get_cand(B):
        m = np.searchsorted(Llo_s, bd.Lhi[B], side="right")
        c = order[:m]
        return c[(bd.Lhi[c] >= bd.Llo[B]) & (bd.Tup[c] >= bd.Tlo[B]) & (bd.Tlo[c] <= up(bd.Tup[B] + Dfull))]

    # 5. Lemma LB: box Psi-bar(nu) & remainder r0 (at float-resolvable u_0 = 2^-14) vs exact float ||s_m(p) - s_m(p')||^2
    violLB, violLB_rem, maxrLB, maxrRem, chkLB, chkRem = 0, 0, 0.0, 0.0, 0, 0
    selLB = rng.choice(nd_idx, min(150, nd_idx.size), replace=False)
    for B in selLB:
        a = bd.a0[B] + (bd.a1[B] - bd.a0[B]) * rng.random()
        b = bd.b0[B] + (bd.b1[B] - bd.b0[B]) * rng.random()
        e, L = orbit_from_ab(o, a, b)
        if e <= 1e-5:
            continue
        T = float(o.T(np.array([e]), np.array([L]))[0])
        e_top = min(1e-6, 0.1 * e)
        T_top = float(o.T(np.array([e_top]), np.array([L]))[0])
        cand = get_cand(B)
        umax = min(beta, beta / float(bd.psi[B]))
        u_test = float(10.0 ** rng.uniform(-3.0, np.log10(max(umax, 2e-3))))
        k = int(np.clip(np.searchsorted(cert.u, u_test, side="left") - 1, 0, cert.u.size - 2))
        uk, uk1 = float(cert.u[k]), float(cert.u[k + 1])
        u_actual = uk + (uk1 - uk) * rng.random()
        # Pick exact integer mode n >= ceil((T + u*hL) / hL) so h_actual = (T + Delta)/n <= hL and m = n in N!
        n_min = max(int(np.ceil(T / cert.hL)) + 1, 1)
        n_int = int(n_min + rng.integers(0, max(2 * n_min, 5)))
        # Solve Delta / ((T + Delta) / n_int) = u_actual => Delta = u_actual * T / (n_int - u_actual)
        if n_int <= u_actual:
            continue
        Delta = u_actual * T / (float(n_int) - u_actual)
        h_actual = (T + Delta) / float(n_int)
        if h_actual > cert.hL or T + Delta >= T_top:
            continue
        ep = partner_at_T(o, L, e_top, e, T + Delta, iters=28)
        if ep is None or ep >= e:
            continue
        ap, bp = o.ab(np.array([ep]), np.array([L]))
        ap, bp = float(ap[0]), float(bp[0])
        D_true = float_D_pair(o, a, b, ap, bp, float(n_int), ntau=401, ns=140)
        D_cell = float(up(uk1 * cert.hL))
        H_, ab_ = cert.restrict(B, cert.hull_up(cand, B, D_cell), D_cell)
        if H_.size == 0:
            violLB += 1
            continue
        h = cert.pair_hulls(B, H_)
        h["dEmax"] = up(D_cell / h["c"])
        if ab_ is not None:
            h["ab_box"] = ab_
        co = cert.coeffs_pairs(B, H_, h, float(bd.Llo[B]))
        cert.set_dE(co, h["dEmax"])
        nu = up(up(up(bd.Tup[B] + D_cell) * uk1) / h["c"])
        cf, cL, _ = cert.psi_eval2(co, nu, None)
        lipv = co["_lipv"]
        bound_p = np.minimum(lipv, cf + (cL / np.sqrt(L) if L > 0 else np.where(cL > 0, np.inf, 0.0)))
        D_bound = float(np.max(bound_p))
        chkLB += 1
        r = D_true / max(D_bound, 1e-300)
        maxrLB = max(maxrLB, r)
        if D_true > D_bound * (1.0 + 1e-6):
            violLB += 1
        # Remainder scaling check at float-resolvable u_0 = cert_rem.u[0] = beta * 2^-14 (with exact integer mode n in N!)
        if chkRem < 60:
            u0 = float(cert_rem.u[0])
            u_sub = u0 * float(rng.uniform(0.15, 0.95))
            n_t = max(int(np.ceil(T / cert_rem.hL)) + 1, 1)
            Delta_t = u_sub * T / (float(n_t) - u_sub)
            h_t = (T + Delta_t) / float(n_t)
            if h_t <= cert_rem.hL and T + Delta_t < T_top:
                ep_t = partner_at_T(o, L, e_top, e, T + Delta_t, iters=30)
                if ep_t is not None and ep_t < e:
                    ap_t, bp_t = o.ab(np.array([ep_t]), np.array([L]))
                    ap_t, bp_t = float(ap_t[0]), float(bp_t[0])
                    D_t = float_D_pair(o, a, b, ap_t, bp_t, float(n_t), ntau=401, ns=140)
                    D0 = float(up(float(cert_rem.u[1]) * cert_rem.hL))
                    H0, ab0 = cert_rem.restrict(B, cert_rem.hull_up(cand, B, D0), D0)
                    h0 = cert_rem.pair_hulls(B, H0)
                    h0["dEmax"] = up(D0 / h0["c"])
                    if ab0 is not None:
                        h0["ab_box"] = ab0
                    co0 = cert_rem.coeffs_pairs(B, H0, h0, float(bd.Llo[B]))
                    cert_rem.set_dE(co0, h0["dEmax"])
                    nu_hi = up(up(up(bd.Tup[B] + D0) * float(cert_rem.u[1])) / h0["c"])
                    nu0 = up(up(up(bd.Tup[B] + up(u0 * cert_rem.hL)) * u0) / h0["c"])
                    _, _, rem0 = cert_rem.psi_eval2(co0, nu_hi, nu0)
                    r0_val = float(np.max(rem0))
                    rem_bound = (u_sub / u0) * r0_val
                    chkRem += 1
                    maxrRem = max(maxrRem, D_t / max(rem_bound, 1e-300))
                    if D_t > rem_bound * (1.0 + 1e-5):
                        violLB_rem += 1
    out["lemma_LB"] = dict(checked_pairs=chkLB, violations_pairs=violLB, max_D_over_bound=round(float(maxrLB), 6),
                           checked_rem=chkRem, violations_rem=violLB_rem, max_rem_ratio=round(float(maxrRem), 6))
    print("Lemma LB:", out["lemma_LB"], file=sys.stderr, flush=True)

    # 6. Lemma W' (rho_window) vs float rho_Lambda(p)
    violWp, maxrWp, chkWp = 0, 0.0, 0
    selWp = rng.choice(nd_idx, min(35, nd_idx.size), replace=False)
    for B in selWp:
        cand = get_cand(B)
        rf, rl = cert.rho_window(B, cand)
        for _ in range(2):
            a = bd.a0[B] + (bd.a1[B] - bd.a0[B]) * rng.random()
            b = bd.b0[B] + (bd.b1[B] - bd.b0[B]) * rng.random()
            e, L = orbit_from_ab(o, a, b)
            if e <= 1e-5:
                continue
            rho_f = float_rho_orbit(o, a, b, float(bd.psi[B]), beta, cert.hL)
            rho_b = rf + (rl / np.sqrt(L) if (rl > 0 and L > 0) else 0.0)
            chkWp += 1
            r = rho_f / max(rho_b, 1e-300)
            maxrWp = max(maxrWp, r)
            if rho_f > rho_b * (1.0 + 1e-5):
                violWp += 1
    out["lemma_Wprime"] = dict(checked_orbits=chkWp, violations=violWp, max_float_over_box=round(float(maxrWp), 6))
    print("Lemma W':", out["lemma_Wprime"], file=sys.stderr, flush=True)

    # 7. Lemma C' (int_diag) and Tightened Lemma Z (int_Z) vs 2D quadrature over boxes (incl. diagonal & origin!)
    violC, violZ, maxrC, maxrZ, chkC, chkZ = 0, 0, 0.0, 0.0, 0, 0
    origin_idx = np.where(bd.diag & (bd.a0 == 0))[0]
    diag_pos = np.where(bd.diag & (bd.a0 > 0))[0]
    near_nd = np.where((~bd.diag) & (bd.dlo <= 2.0 * (bd.a1 - bd.a0 + bd.b1 - bd.b0)))[0]
    selCZ = np.unique(np.concatenate([
        origin_idx,
        rng.choice(diag_pos, min(16, diag_pos.size), replace=False),
        rng.choice(near_nd, min(16, near_nd.size), replace=False),
    ]))
    for B in selCZ:
        cand = get_cand(B)
        cZ = cert.int_Z(B, cand)
        cC = cert.int_diag(B, cand) if bd.a0[B] > 0 else np.inf
        a0, a1, b0, b1 = bd.a0[B], bd.a1[B], bd.b0[B], bd.b1[B]
        na, nb_g = 3, 3
        da_g, db_g = (a1 - a0) / na, (b1 - b0) / nb_g
        q_sum = 0.0
        for ia_g in range(na):
            a = a0 + (ia_g + 0.5) * da_g
            for ib_g in range(nb_g):
                b = b0 + (ib_g + 0.5) * db_g
                if b <= a * (1.0 + 1e-5):
                    continue
                e, L = orbit_from_ab(o, a, b)
                if e <= 1e-6:
                    continue
                Qa = float(o.st.Q(np.array([a]), np.array([a]), np.array([b]))[0])
                Qb = float(o.st.Q(np.array([b * (1.0 - 1e-12)]), np.array([a]), np.array([b]))[0])
                phip = 1.5 * np.sqrt(e)
                rho_f = float_rho_orbit(o, a, b, float(bd.psi[B]), beta, cert.hL,
                                        xs=[5e-4, 2e-3, 1e-2, 4e-2, 0.15, 0.5], hs_frac=(1.0, 0.4))
                q_sum += phip * 0.5 * (b - a) * Qa * Qb * rho_f * da_g * db_g
        chkZ += 1
        rZ = q_sum / max(cZ, 1e-300)
        maxrZ = max(maxrZ, rZ)
        if q_sum > cZ * (1.0 + 1e-5) or not np.isfinite(cZ):
            violZ += 1
        if bd.a0[B] > 0:
            chkC += 1
            rC = q_sum / max(cC, 1e-300)
            maxrC = max(maxrC, rC)
            if q_sum > cC * (1.0 + 1e-5) or not np.isfinite(cC):
                violC += 1
    out["lemma_Z"] = dict(checked_boxes=chkZ, origin_boxes_checked=int(origin_idx.size),
                          violations=violZ, max_quad_over_Z=round(float(maxrZ), 6))
    out["lemma_Cprime"] = dict(checked_boxes=chkC, violations=violC, max_quad_over_C=round(float(maxrC), 6))

    # 8. Per-integral Lemma Z unit check (I0, I1, J1..J8) across ALL boxes
    z_keys = ("I0", "I1", "J1", "J2", "J3", "J4", "J5", "J6", "J7", "J8")
    violZi = {k: 0 for k in z_keys}
    maxrZi = {k: 0.0 for k in z_keys}
    selZi = np.arange(bd.nb)
    for B in selZi:
        a0, a1, b0, b1 = float(bd.a0[B]), float(bd.a1[B]), float(bd.b0[B]), float(bd.b1[B])
        zi_b = bwp_cert.z_box_integrals(a0, a1, b0, b1)
        zi_q = quad_z_integrals(a0, a1, b0, b1, nq=24)
        for k in z_keys:
            q_v, b_v = zi_q[k], zi_b[k]
            if q_v > 0.0:
                r_k = q_v / max(b_v, 1e-300)
                maxrZi[k] = max(maxrZi[k], r_k)
                if q_v > b_v * (1.0 + 1e-9):
                    violZi[k] += 1
    violZi_tot = int(sum(violZi.values()))
    out["lemma_Z_integrals"] = dict(
        checked_boxes=int(selZi.size),
        violations=violZi_tot,
        per_integral_violations=violZi,
        max_quad_over_bound={k: round(float(maxrZi[k]), 6) for k in z_keys},
    )
    print("Lemma Z integrals:", out["lemma_Z_integrals"], file=sys.stderr, flush=True)

    # 9. Adversarial _xsup unit tests (beta=1.0 non-monotone & beta=1.5 last-cell j>=1)
    out["xsup_unit_tests"] = test_xsup_cases(bd, Lam)
    print("_xsup unit tests:", out["xsup_unit_tests"], file=sys.stderr, flush=True)

    # 10. SF-1 unclamped inner-shell regression tests (incl. auditor counterexample a=1, a'=2^-21, rho=1-2^-21)
    out["sf1_unclamped_shell_tests"] = test_sf1_unclamped_shell(cert)
    print("SF-1 unclamped shell tests:", out["sf1_unclamped_shell_tests"], file=sys.stderr, flush=True)

    # 11. S10 NaN / non-positive / empty-band / zero-rounding guard unit tests
    out["s10_guard_tests"] = test_s10_guards(bd, cert)
    print("S10 guard tests:", out["s10_guard_tests"], file=sys.stderr, flush=True)

    violXsup = int(out["xsup_unit_tests"]["violations"])
    violSF1 = int(out["sf1_unclamped_shell_tests"]["violations"])
    violS10 = int(out["s10_guard_tests"]["violations"])
    out["total_violations"] = int(
        violP + violO + violCE + violR + violLB + violLB_rem + violWp + violZ + violC + violZi_tot + violXsup + violSF1 + violS10
    )
    out["seconds"] = round(time.time() - t0, 1)
    out["sources"] = {os.path.relpath(p, ROOT): sha(p) for p in bwp_cert.SRC + [os.path.abspath(__file__)]}
    log_dir = os.path.join(HERE, "logs")
    os.makedirs(log_dir, exist_ok=True)
    out_path = os.path.join(log_dir, "validate_bwp_v3.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=1)
    print(json.dumps({k: v for k, v in out.items() if k != "sources"}, indent=1), flush=True)
    if out["total_violations"] > 0:
        sys.exit(2)


if __name__ == "__main__":
    kw = json.loads(sys.argv[1]) if len(sys.argv) > 1 else {}
    run(**kw)
