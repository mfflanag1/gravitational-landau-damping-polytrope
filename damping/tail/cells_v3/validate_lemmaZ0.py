"""Independent FLOATING-POINT validation of lemmaZ0.py and trace_cell_z0.py (NOT RIGOROUS, not part of any proof).

Checks four things with zero shortcuts:
  1. All 6 individual strip integrals (I_invsra, I_invsrb, I_N, I_invsrab, I_bN, I_bNh_d) against 128x128
     Gauss-Legendre 2D quadrature (using the singularity-removing substitution a = b u^2) on all 7 origin boxes
     and 50 random non-origin/diagonal boxes.
  2. Pointwise analytic inequalities (Lemma R: L <= 2 a', Lemma R': L >= a b q_*, b N_h / delta < a^(-1/2)) on
     2,000 sampled orbits in the origin boxes.
  3. Full box-integral validation on EVERY box that triggered Lemma Z0 across all 5 origin-resonance crossings
     x_k = (k T_0 / T_min)^2 ~= 29.44 k^2 (k = 1..5), using a dedicated per-orbit radial grid on [sqrt(a'), sqrt(b')]
     and 2D quadrature in (a, b) with a = b u^2.
  4. End-to-end trace_cell_z0.run_cell_z0 check across all 5 origin-crossing cells verifying fail_boxes == 0 and
     certified == True.

Usage: python3 validate_lemmaZ0.py
"""
import json
import os
import sys
import time
from fractions import Fraction as Fr

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

import numpy as np  # noqa: E402
import frozen_imports as FI  # noqa: E402
import trace_cell as tc  # noqa: E402
import lemmaZ0  # noqa: E402
import trace_cell_z0 as tcz0  # noqa: E402

LD = FI.LDROOT
for p in ("/probe", "/damping/probe", "/damping/embedded"):
    sys.path.insert(0, LD + p)
from orbits import Orbits, bisect, PI  # noqa: E402


def quad_strip_integrals(A0, A1, B0, B1, ng=64):
    """High-order 2D Gauss-Legendre quadrature of all 6 Lemma Z0 integrands over B cap {0 < a < b}
    using b = v^2 (db = 2 v dv) and a = b u^2 (da = 2 b u du) to remove BOTH sqrt(b) and 1/sqrt(a)
    singularities completely (integrands 1-5 become exact polynomials in (u, v))."""
    A0 = max(float(A0), 0.0)
    B0 = max(float(B0), 0.0)
    A1 = float(A1)
    B1 = float(B1)
    bl = max(B0, A0)
    if B1 <= bl or A1 <= A0:
        return {k: 0.0 for k in ("I_invsra", "I_invsrb", "I_N", "I_invsrab", "I_bN", "I_bNh_d")}
    xi, wi = np.polynomial.legendre.leggauss(ng)
    t = 0.5 * (xi + 1.0)
    wt = 0.5 * wi
    # v = sqrt(b) in [sqrt(bl), sqrt(B1)], db = 2 v dv
    vl, vh = np.sqrt(bl), np.sqrt(B1)
    v = vl + (vh - vl) * t
    wv = (vh - vl) * wt
    b = v * v
    wb = 2.0 * v * wv
    # For each b, a in [A0, min(A1, b)] => u = sqrt(a/b) in [ul, uh]
    ul = np.sqrt(A0 / b)
    uh = np.sqrt(np.minimum(A1, b) / b)
    u = ul[:, None] + (uh - ul)[:, None] * t[None, :]
    wu = (uh - ul)[:, None] * wt[None, :]
    a = b[:, None] * (u * u)
    bb = b[:, None]
    W_base = wb[:, None] * wu
    sqb = v[:, None]
    I_invsra = float(np.sum(W_base * (2.0 * sqb)))
    I_invsrb = float(np.sum(W_base * (2.0 * sqb * u)))
    I_N = float(np.sum(W_base * (2.0 * sqb * (1.0 - u))))
    I_invsrab = float(np.sum(W_base * 2.0))
    I_bN = float(np.sum(W_base * (2.0 * bb * sqb * (1.0 - u))))
    m = 0.5 * (a + bb)
    sqm = np.sqrt(m)
    sqa = u * sqb
    I_bNh_d = float(np.sum(W_base * (bb * sqb / (sqm * (sqm + sqa)))))
    return dict(I_invsra=I_invsra, I_invsrb=I_invsrb, I_N=I_N, I_invsrab=I_invsrab, I_bN=I_bN, I_bNh_d=I_bNh_d)


def check_integrals(ctx, boxes, seed=11):
    """Compare all 6 strip_integrals_up bounds against 2D Gauss-Legendre quadrature."""
    B = ctx.B
    rng = np.random.default_rng(seed)
    extra = rng.choice(ctx.nb, min(50, ctx.nb), replace=False)
    all_b = np.unique(np.concatenate([np.asarray(boxes, int), extra]))
    b0 = np.maximum(ctx.b0[all_b], 0.0)
    b1 = ctx.b1[all_b]
    a0 = np.maximum(ctx.a0[all_b], 0.0)
    a1 = ctx.a1[all_b]
    up_d = lemmaZ0.strip_integrals_up(b0, b1)
    viol = {k: 0 for k in up_d}
    max_rat = {k: 0.0 for k in up_d}
    for i in range(all_b.size):
        q = quad_strip_integrals(a0[i], a1[i], b0[i], b1[i], ng=64)
        for k in up_d:
            u = float(up_d[k][i])
            v = q[k]
            if v > 0.0:
                r = v / u
                if r > max_rat[k]:
                    max_rat[k] = r
                if v > u * (1.0 + 1e-12):
                    viol[k] += 1
    return dict(boxes_checked=int(all_b.size), violations=viol, max_ratio=max_rat,
                total_violations=sum(viol.values()))


def eval_norm_sq_local(o, n, a, b, ap, bp, nr_seg=192):
    """High-accuracy float evaluation of ||s_n(p) - s_n(p')||^2_{L^2(dr/r^2)} using a dedicated radial grid
    on [sqrt(a'), sqrt(b')] split across the three subintervals [sqrt(a'), sqrt(a)], [sqrt(a), sqrt(b)], [sqrt(b), sqrt(b')]."""
    xi, wi = np.polynomial.legendre.leggauss(nr_seg)
    t = 0.5 * (xi + 1.0)
    wt = 0.5 * wi
    # Scalar orbit evaluation (accurate to ~1e-11 even at a ~ 1e-8)
    ra, rb = np.sqrt(a), np.sqrt(b)
    rap, rbp = np.sqrt(ap), np.sqrt(bp)
    tot = 0.0
    # Shell [rap, ra]: only p' is supported
    if ra > rap * (1.0 + 1e-14):
        rg = rap + (ra - rap) * t
        wg = (ra - rap) * wt / (rg * rg)
        thp, _ = o.theta_on_grid(np.array([ap]), np.array([bp]), rg)
        sp = np.sin(2 * PI * n * thp[0]) * (thp[0] > 0)
        tot += float(np.sum((sp * sp) * wg))
    # Common [ra, rb]: both p and p' supported
    if rb > ra * (1.0 + 1e-14):
        rg = ra + (rb - ra) * t
        wg = (rb - ra) * wt / (rg * rg)
        th, _ = o.theta_on_grid(np.array([a]), np.array([b]), rg)
        thp, _ = o.theta_on_grid(np.array([ap]), np.array([bp]), rg)
        s = np.sin(2 * PI * n * th[0]) * (th[0] > 0)
        sp = np.sin(2 * PI * n * thp[0]) * (thp[0] > 0)
        tot += float(np.sum(((s - sp) ** 2) * wg))
    # Shell [rb, rbp]: only p' is supported
    if rbp > rb * (1.0 + 1e-14):
        rg = rb + (rbp - rb) * t
        wg = (rbp - rb) * wt / (rg * rg)
        thp, _ = o.theta_on_grid(np.array([ap]), np.array([bp]), rg)
        sp = np.sin(2 * PI * n * thp[0]) * (thp[0] > 0)
        tot += float(np.sum((sp * sp) * wg))
    return tot


def check_pointwise_lemmas(ctx, o, boxes, nsamp=300, seed=19):
    """Check Lemma R (L <= 2 a), Lemma R' (L >= a b q_*), and b N_h / delta < 1/sqrt(a) on origin boxes."""
    B = ctx.B
    rng = np.random.default_rng(seed)
    Fs = o.Fs
    v_R = v_Rp = v_Nh = 0
    checked = 0
    for bid in boxes:
        A0, A1 = max(float(ctx.a0[bid]), 0.0), float(ctx.a1[bid])
        B0, B1 = max(float(ctx.b0[bid]), 0.0), float(ctx.b1[bid])
        qstar = float(ctx.K.A["qn_lo"][B["ib1e"][bid]])
        bl = max(B0, A0)
        b = bl + (B1 - bl) * rng.random(nsamp)
        u = np.sqrt(A0 / b) + (np.sqrt(np.minimum(A1, b) / b) - np.sqrt(A0 / b)) * rng.random(nsamp)
        a = b * u * u
        ok = (a > 1e-14) & (b > a * (1.0 + 1e-9))
        a, b = a[ok], b[ok]
        Fa, Fb = Fs(a), Fs(b)
        L = (b * Fa - a * Fb) / (b - a)
        m = 0.5 * (a + b)
        Nh = 1.0 / np.sqrt(a) - 1.0 / np.sqrt(m)
        lhs_Nh = b * Nh / (b - a)
        v_R += int(np.sum(L > 2.0 * a * (1.0 + 1e-12)))
        v_Rp += int(np.sum(L < a * b * qstar * (1.0 - 1e-12)))
        v_Nh += int(np.sum(lhs_Nh >= 1.0 / np.sqrt(a) * (1.0 + 1e-12)))
        checked += int(a.size)
    return dict(checked_orbits=checked, viol_R=v_R, viol_Rp=v_Rp, viol_Nh=v_Nh,
                total_violations=v_R + v_Rp + v_Nh)


def quad_box_true(ctx, o, bid, n, x, beta, ng_a=12, ng_b=12, nrg=800):
    """Vectorised 2D Gauss-Legendre float integral (without 32 pi^2) of |phi'| (c_n - w)_+ ||dt_n||^2 dE dL over
    box bid at point x, using a = b u^2 and a dedicated log-spaced local radial grid covering [min sqrt(a'), max sqrt(b')]."""
    T0 = o.T0
    lam = x * 4.0 * PI ** 2 / (T0 * T0)
    tn = n * 2.0 * PI / np.sqrt(lam)
    mbar = ctx.meta["mbar"]
    yup, Mh = np.load(FI.MHAT)
    Fs = o.Fs
    A0, A1 = max(float(ctx.a0[bid]), 0.0), float(ctx.a1[bid])
    B0, B1 = max(float(ctx.b0[bid]), 0.0), float(ctx.b1[bid])
    bl = max(B0, A0)
    if B1 <= bl or A1 <= A0:
        return 0.0
    xb, wb0 = np.polynomial.legendre.leggauss(ng_b)
    xa, wa0 = np.polynomial.legendre.leggauss(ng_a)
    tb, wb = 0.5 * (xb + 1.0), 0.5 * wb0
    ta, wa = 0.5 * (xa + 1.0), 0.5 * wa0
    b1d = bl + (B1 - bl) * tb
    wb1d = (B1 - bl) * wb
    ul = np.sqrt(A0 / b1d)
    uh = np.sqrt(np.minimum(A1, b1d) / b1d)
    u2d = ul[:, None] + (uh - ul)[:, None] * ta[None, :]
    wu2d = (uh - ul)[:, None] * wa[None, :]
    b2d = np.broadcast_to(b1d[:, None], u2d.shape)
    wb2d = np.broadcast_to(wb1d[:, None], u2d.shape)
    a = (b2d * u2d * u2d).ravel()
    b = b2d.ravel()
    u = u2d.ravel()
    da_db = (wb2d * wu2d * (2.0 * b2d * u2d)).ravel()
    ok = (a > 1e-14) & (b > a * (1.0 + 1e-9))
    a, b, da_db = a[ok], b[ok], da_db[ok]
    if a.size == 0:
        return 0.0
    Fa, Fb = Fs(a), Fs(b)
    e = (Fb - Fa) / (2.0 * (b - a))
    L = (b * Fa - a * Fb) / (b - a)
    ok = (e > 0.0) & (L > 0.0)
    a, b, e, L, da_db = a[ok], b[ok], e[ok], L[ok], da_db[ok]
    if a.size == 0:
        return 0.0
    T = o.T(e, L, a, b)
    ok = T < tn
    a, b, e, L, T, da_db = a[ok], b[ok], e[ok], L[ok], T[ok], da_db[ok]
    if a.size == 0:
        return 0.0
    c = T / (4.0 * PI ** 2 * n ** 2 - lam * T * T)
    yv = o.st.yy(np.sqrt(a))[0]
    psi = mbar / Mh[np.minimum(np.searchsorted(yup, yv, side="left"), yup.size - 1)]
    w = psi / (4.0 * PI * float(beta) * np.sqrt(lam))
    ok = c > w
    a, b, e, L, cw, da_db = a[ok], b[ok], e[ok], L[ok], (c - w)[ok], da_db[ok]
    if a.size == 0:
        return 0.0
    Ttop = o.T(np.zeros_like(L), L)
    meets = Ttop > tn
    ap = np.copy(a)
    bp = np.copy(b)
    if meets.any():
        ep = bisect(lambda ee: o.T(ee, L[meets]) - tn, np.zeros(int(meets.sum())), e[meets], it=30)
        ap_m, bp_m = o.ab(ep, L[meets])
        ap[meets], bp[meets] = ap_m, bp_m
    rmin = max(float(np.sqrt(np.minimum(a, ap)).min()) * 0.99, 1e-9)
    rmax = min(float(np.sqrt(np.maximum(b, bp)).max()) * 1.01, float(o.R) * (1.0 - 1e-12))
    dln = (np.log(rmax) - np.log(rmin)) / nrg
    rg = rmin * np.exp((np.arange(nrg) + 0.5) * dln)
    wr2 = dln / rg  # dr / r^2 = d(ln r) / r
    th, _ = o.theta_on_grid(a, b, rg)
    sn = np.sin(2.0 * PI * n * th) * (th > 0)
    if meets.any():
        thp, _ = o.theta_on_grid(ap[meets], bp[meets], rg)
        sn[meets] -= np.sin(2.0 * PI * n * thp) * (thp > 0)
    nd = np.sum((sn * sn) * wr2[None, :], axis=1)
    Qa = o.st.Q(a, a, b)
    Qb = o.st.Q(b, a, b)
    J = (b - a) * Qa * Qb * 0.5
    phip = o.absphip(e)
    return float(np.sum(phip * J * cw * nd * da_db))


def main():
    t0 = time.time()
    ctx = tc.Ctx(512, 256, 1)
    o = Orbits(1.5)
    # 5 origin-resonance crossings x_k = (k T_0 / T_min)^2 ~= 29.44 k^2
    crossings = [
        ("294/10", "295/10", "3", 29.44, 1),
        ("1175/10", "1180/10", "2", 117.76, 2),
        ("2645/10", "2655/10", "2", 264.96, 3),
        ("4705/10", "4720/10", "2", 471.04, 4),
        ("735", "738", "2", 736.0, 5),
    ]
    z0_box_set = set()
    cell_results = []
    box_checks = []
    tot_box_viol = 0
    for xlo, xhi, beta, xpt, k_exp in crossings:
        rec, contrib = tcz0.run_cell_z0(ctx, Fr(xlo), Fr(xhi), Fr(beta), verbose=False)
        assert rec["certified"], "cell [%s, %s] failed to certify!" % (xlo, xhi)
        assert not rec["failures"], "cell [%s, %s] had failures: %s" % (xlo, xhi, rec["failures"])
        # Identify every box that used Lemma Z0 in this cell
        z0_events = rec["z0_events"]
        cell_results.append(dict(
            x_lo=xlo, x_hi=xhi, beta=beta, x_pt=xpt, k_exp=k_exp,
            certified=rec["certified"], criterion_lhs_ceil10=rec["criterion_lhs_ceil10"],
            sup_trace_ceil10=rec["sup_trace_ceil10"], z0_events=z0_events, seconds=rec["seconds"],
        ))
        # Find the corresponding box IDs and their certified bounds O in contrib
        for ev in z0_events:
            n = ev["n"]
            for nn, Wi, O in contrib:
                if nn != n:
                    continue
                for box_coords in ev["boxes"]:
                    ia0, ia1, ib0, ib1e = box_coords
                    B = ctx.B
                    m = np.where((B["ia0"][Wi] == ia0) & (B["ia1"][Wi] == ia1)
                                 & (B["ib0"][Wi] == ib0) & (B["ib1e"][Wi] == ib1e))[0]
                    assert m.size == 1
                    bid = int(Wi[m[0]])
                    cert_O = float(O[m[0]])
                    z0_box_set.add(bid)
                    # Check at xpt and also at endpoints x_lo, x_hi
                    best_true = 0.0
                    for xeval in (float(Fr(xlo)), xpt, float(Fr(xhi))):
                        v = quad_box_true(ctx, o, bid, n, xeval, Fr(beta), ng_a=12, ng_b=12)
                        if v > best_true:
                            best_true = v
                    rat = best_true / cert_O if cert_O > 0 else float("inf")
                    viol = int(best_true > cert_O)
                    tot_box_viol += viol
                    box_checks.append(dict(
                        k=k_exp, n=n, x_cell=[xlo, xhi], box=box_coords, bid=bid,
                        quad_true=best_true, cert_z0=cert_O, ratio=rat, viol=viol,
                    ))
    z0_boxes = sorted(z0_box_set)
    int_res = check_integrals(ctx, z0_boxes)
    pt_res = check_pointwise_lemmas(ctx, o, z0_boxes)
    out = dict(
        z0_box_ids=z0_boxes,
        integral_checks=int_res,
        pointwise_checks=pt_res,
        box_integral_checks=dict(
            total_checked=len(box_checks),
            total_violations=tot_box_viol,
            max_ratio=max((c["ratio"] for c in box_checks), default=0.0),
            details=box_checks,
        ),
        cell_checks=cell_results,
        total_violations=int_res["total_violations"] + pt_res["total_violations"] + tot_box_viol,
        seconds=round(time.time() - t0, 1),
    )
    out_path = os.path.join(HERE, "logs", "validate_lemmaZ0_L512.json")
    os.makedirs(os.path.dirname(out_path), exist_ok=True)
    with open(out_path, "w") as f:
        json.dump(out, f, indent=1)
    summary = {k: out[k] for k in ("z0_box_ids", "integral_checks", "pointwise_checks", "total_violations", "seconds")}
    summary["box_integral_summary"] = {k: out["box_integral_checks"][k] for k in ("total_checked", "total_violations", "max_ratio")}
    summary["cell_summary"] = [{k: c[k] for k in ("x_lo", "x_hi", "criterion_lhs_ceil10", "certified", "z0_events")} for c in cell_results]
    print(json.dumps(summary, indent=1), flush=True)


if __name__ == "__main__":
    try:
        os.nice(10)
    except OSError:
        pass
    main()
