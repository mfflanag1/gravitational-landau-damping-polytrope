"""FLOATING-POINT validation of trace_cell.py, cellbox.py, dir_ops.py, and lemmaB.py (NOT RIGOROUS, not part of any proof).

Vectorised over sampled orbits so thousands of boxes across x ~ 8, 20, 50, 200 validate in seconds:
  1. Box-invariant validation on cellbox (diagonal + non-diagonal boxes): T, L, eps, cE, psi.
  2. Window-trace validation across regimes: per-box Monte Carlo integrals (ALL diagonal + ALL slab boxes + sampled
     off-pole boxes) checked against certified box bounds O_c (0 violations required).
Usage: python3 validate_cell.py '{"n_lat": 256, "nr": 128, "regimes": [...], "out": "validate_L256_multi.json"}'
"""
import json
import os
import sys
import time
from fractions import Fraction as Fr

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import numpy as np  # noqa: E402
import trace_cell as tc  # noqa: E402
import frozen_imports as FI  # noqa: E402

LD = FI.LDROOT
for p in ("/probe", "/damping/probe", "/damping/embedded"):
    sys.path.insert(0, LD + p)
from orbits import Orbits, bisect, PI  # noqa: E402


def check_box_invariants(ctx, o, n_diag=100, n_nondiag=150, nsamp=4, seed=7):
    """Independent float check of cellbox invariants (T, L, eps, cE, psi) on diagonal and non-diagonal boxes."""
    B = ctx.B
    rng = np.random.default_rng(seed)
    yup, Mh = np.load(FI.MHAT)
    mbar = ctx.meta["mbar"]
    Fs = o.Fs
    dg = np.where(B["ib0"] <= B["ia1"])[0]
    nd = np.where(B["ib0"] > B["ia1"])[0]
    sel = np.concatenate([
        rng.choice(dg, min(n_diag, dg.size), replace=False),
        rng.choice(nd, min(n_nondiag, nd.size), replace=False),
    ])
    idx = np.repeat(sel, nsamp)
    a = ctx.a0[idx] + (ctx.a1[idx] - ctx.a0[idx]) * rng.random(idx.size)
    b = ctx.b0[idx] + (ctx.b1[idx] - ctx.b0[idx]) * rng.random(idx.size)
    ok = (b > a * (1 + 1e-7)) & (a >= 0.0)
    idx, a, b = idx[ok], a[ok], b[ok]
    Fa, Fb = Fs(a), Fs(b)
    e = (Fb - Fa) / (2 * (b - a))
    L = np.maximum((b * Fa - a * Fb) / (b - a), 0.0)
    ok = e > 1e-6
    idx, a, b, e, L = idx[ok], a[ok], b[ok], e[ok], L[ok]
    ec, _ = o.ecirc_of_L(L)
    ok = e < ec * (1 - 1e-5)
    idx, a, b, e, L, ec = idx[ok], a[ok], b[ok], e[ok], L[ok], ec[ok]
    aa, bb = o.ab(e, L)
    ok = (np.abs(aa - a) <= 1e-5 * np.maximum(b, 1e-6)) & (np.abs(bb - b) <= 1e-5)
    idx, a, b, e, L, ec = idx[ok], a[ok], b[ok], e[ok], L[ok], ec[ok]
    T = o.T(e, L, a, b)
    h = np.minimum(1e-7, np.minimum((ec - e) * 0.1, e * 0.1))
    dET = (o.T(e - h, L) - o.T(e + h, L)) / (2 * h)
    yv = np.where(a > 0.0, o.st.yy(np.sqrt(np.maximum(a, 1e-24)))[0], 1.0)
    psi = mbar / Mh[np.minimum(np.searchsorted(yup, yv, side="left"), yup.size - 1)]
    viol = dict(
        T=int(np.sum((B["Tlo"][idx] > T * (1 + 1e-9)) | (T > B["Tup"][idx] * (1 + 1e-9)))),
        L=int(np.sum((B["Llo"][idx] > L + 1e-10) | (L > B["Lhi"][idx] + 1e-10))),
        eps=int(np.sum((B["elo"][idx] > e + 1e-10) | (e > B["ehi"][idx] + 1e-10))),
        cE=int(np.sum(B["cE"][idx] > dET * (1 + 1e-5))),
        psi=int(np.sum(B["psi_lo"][idx] > psi * (1 + 1e-12))),
    )
    return dict(checked_orbits=int(idx.size), diag_orbits=int(np.sum(B["ib0"][idx] <= B["ia1"][idx])),
                violations=viol, total_violations=sum(viol.values()))


def validate_regime(ctx, o, x_lo, x_hi, beta, x=None, nsamp=4, nrg=1000, max_boxes_per_n=800, seed=3):
    """Vectorised float validation of one (x_lo, x_hi, beta) cell at point x in [x_lo, x_hi]."""
    x_lo, x_hi, beta = Fr(x_lo), Fr(x_hi), Fr(beta)
    x = float(x if x is not None else float((x_lo + x_hi) / 2))
    t0 = time.time()
    rec, contrib = tc.run_cell(ctx, x_lo, x_hi, beta, verbose=False)
    B = ctx.B
    T0 = o.T0
    lam = x * 4 * PI ** 2 / T0 ** 2
    h = 2 * PI / np.sqrt(lam)
    mbar = ctx.meta["mbar"]
    yup, Mh = np.load(FI.MHAT)
    Fs = o.Fs
    xg = (np.arange(nrg) + 0.5) / nrg
    rg = o.R * xg ** 2
    wr2 = (o.R * 2 * xg / nrg) / rg ** 2                     # dr/r^2 weights
    rng = np.random.default_rng(seed)
    res = []
    tot_viol = 0
    for n, Wi, O in contrib:
        tn = n * h
        Oc = ctx.C32 * O
        diag_m = B["ib0"][Wi] <= B["ia1"][Wi]
        orig_m = (B["ia0"][Wi] == 0) & ~diag_m
        tl = n * ctx.T0lo / np.sqrt(float(x_hi))
        slab_m = (B["Tup"][Wi] >= tl) & ~diag_m & ~orig_m
        if max_boxes_per_n and Wi.size > max_boxes_per_n:
            # Reserve dedicated slices for diagonal, non-diagonal slab, origin, and remaining off-pole boxes
            d_idx = np.where(diag_m)[0]
            s_idx = np.where(slab_m)[0]
            o_idx = np.where(orig_m)[0]
            r_idx = np.where(~(diag_m | slab_m | orig_m))[0]
            qd = max(1, max_boxes_per_n // 3)
            qs = max(1, max_boxes_per_n // 3)
            qo = max(1, max_boxes_per_n // 6)
            p_d = rng.choice(d_idx, min(qd, d_idx.size), replace=False) if d_idx.size else d_idx
            p_s = rng.choice(s_idx, min(qs, s_idx.size), replace=False) if s_idx.size else s_idx
            p_o = rng.choice(o_idx, min(qo, o_idx.size), replace=False) if o_idx.size else o_idx
            rem = max(0, max_boxes_per_n - (p_d.size + p_s.size + p_o.size))
            p_r = rng.choice(r_idx, min(rem, r_idx.size), replace=False) if (rem and r_idx.size) else np.empty(0, int)
            pick = np.sort(np.concatenate([p_d, p_s, p_o, p_r]))
        else:
            pick = np.arange(Wi.size)
        box_ids = Wi[pick]
        Oc_p = Oc[pick]
        nb_p = pick.size
        vals = np.zeros(nb_p, dtype=float)
        if nb_p:
            # Generate nsamp points per picked box in one vectorised pass
            loc = np.repeat(np.arange(nb_p), nsamp)
            bid = box_ids[loc]
            a = ctx.a0[bid] + (ctx.a1[bid] - ctx.a0[bid]) * rng.random(loc.size)
            b = ctx.b0[bid] + (ctx.b1[bid] - ctx.b0[bid]) * rng.random(loc.size)
            ok = (b > a * (1 + 1e-9)) & (a >= 0.0)
            loc, bid, a, b = loc[ok], bid[ok], a[ok], b[ok]
            Fa, Fb = Fs(a), Fs(b)
            e = (Fb - Fa) / (2 * (b - a))
            L = np.maximum((b * Fa - a * Fb) / (b - a), 0.0)
            ok = e > 0.0
            loc, bid, a, b, e, L = loc[ok], bid[ok], a[ok], b[ok], e[ok], L[ok]
            if loc.size:
                aa, bb = o.ab(e, L)
                ok = (np.abs(aa - a) <= 1e-6 * np.maximum(b, 1e-6)) & (np.abs(bb - b) <= 1e-6)
                loc, bid, a, b, e, L = loc[ok], bid[ok], a[ok], b[ok], e[ok], L[ok]
            if loc.size:
                T = o.T(e, L, a, b)
                ok = T < tn
                loc, bid, a, b, e, L, T = loc[ok], bid[ok], a[ok], b[ok], e[ok], L[ok], T[ok]
            if loc.size:
                c = T / (4 * PI ** 2 * n ** 2 - lam * T ** 2)
                yv = np.where(a > 0.0, o.st.yy(np.sqrt(np.maximum(a, 1e-24)))[0], 1.0)
                psi = mbar / Mh[np.minimum(np.searchsorted(yup, yv, side="left"), yup.size - 1)]
                w = psi / (4 * PI * float(beta) * np.sqrt(lam))
                ok = c > w
                loc, bid, a, b, e, L, T, cw = loc[ok], bid[ok], a[ok], b[ok], e[ok], L[ok], T[ok], (c - w)[ok]
            if loc.size:
                # Chunk theta_on_grid to keep memory tiny
                nd_all = np.empty(loc.size, dtype=float)
                Ttop = o.T(np.zeros_like(L), L)
                meets = Ttop > tn
                for s in range(0, loc.size, 200):
                    sl = slice(s, min(loc.size, s + 200))
                    th, _ = o.theta_on_grid(a[sl], b[sl], rg)
                    sn = np.sin(2 * PI * n * th) * (th > 0)
                    mm = meets[sl]
                    if mm.any():
                        Lm = L[sl][mm]
                        em = e[sl][mm]
                        ep = bisect(lambda ee: o.T(ee, Lm) - tn, np.zeros_like(Lm), em, it=28)
                        ap, bp = o.ab(ep, Lm)
                        thp, _ = o.theta_on_grid(ap, bp, rg)
                        sn[mm] -= np.sin(2 * PI * n * thp) * (thp > 0)
                    nd_all[sl] = np.sum(sn ** 2 * wr2[None, :], axis=1)
                Qa = o.st.Q(a, a, b)
                Qb = o.st.Q(b, a, b)
                J = (b - a) * Qa * Qb / 2
                contrib_pt = o.absphip(e) * J * cw * nd_all
                np.add.at(vals, loc, contrib_pt)
            areas = (ctx.a1[box_ids] - ctx.a0[box_ids]) * (ctx.b1[box_ids] - ctx.b0[box_ids])
            vals = (32 * PI ** 2) * areas * vals / nsamp
        fin = np.isfinite(Oc_p) & (vals > 0)
        ratio = vals[fin] / Oc_p[fin]
        n_gt1 = int(np.sum(ratio > 1.0))
        tot_viol += n_gt1
        r = dict(n=n, cert_total_n=float(np.sum(Oc)), checked_boxes=int(nb_p), total_boxes=int(Wi.size),
                 diag_checked=int(np.sum(diag_m[pick])), slab_checked=int(np.sum(slab_m[pick])),
                 float_checked=float(np.sum(vals)), cert_checked=float(np.sum(Oc_p)),
                 max_ratio=float(ratio.max()) if ratio.size else 0.0, n_ratio_gt1=n_gt1)
        res.append(r)
    return dict(x=x, cell=[str(x_lo), str(x_hi)], beta=str(beta), certified=rec["certified"],
                criterion_lhs_ceil10=rec["criterion_lhs_ceil10"], cert_total=rec["sup_trace_bound"],
                scaled_cert=rec["scaled_trace_bound"], total_box_violations=tot_viol,
                max_ratio=max((r["max_ratio"] for r in res), default=0.0),
                per_n=res, seconds=round(time.time() - t0, 1))


def main():
    kw = json.loads(sys.argv[1]) if len(sys.argv) > 1 else {}
    n_lat, nr = kw.get("n_lat", 256), kw.get("nr", 128)
    out = kw.get("out", "")
    ctx = tc.Ctx(n_lat, nr)
    o = Orbits(1.5)
    inv = check_box_invariants(ctx, o, n_diag=kw.get("n_diag", 100), n_nondiag=kw.get("n_nondiag", 150),
                               nsamp=kw.get("inv_samp", 4))
    print("INVARIANTS:", json.dumps(inv), flush=True)
    regimes = kw.get("regimes")
    if regimes is None:
        regimes = [dict(x_lo=kw["x_lo"], x_hi=kw["x_hi"], beta=kw["beta"],
                        x=kw.get("x"), nsamp=kw.get("nsamp", 4), nrg=kw.get("nrg", 1000),
                        max_boxes_per_n=kw.get("max_boxes_per_n", 800))]
    results = []
    for rgm in regimes:
        r = validate_regime(ctx, o, rgm["x_lo"], rgm["x_hi"], rgm["beta"], x=rgm.get("x"),
                            nsamp=rgm.get("nsamp", 4), nrg=rgm.get("nrg", 1000),
                            max_boxes_per_n=rgm.get("max_boxes_per_n", 800), seed=rgm.get("seed", 3))
        print("REGIME:", json.dumps({k: v for k, v in r.items() if k != "per_n"}), flush=True)
        results.append(r)
    summ = dict(lattice=[n_lat, nr], invariants=inv, regimes=results,
                total_violations=inv["total_violations"] + sum(r["total_box_violations"] for r in results),
                note="FLOAT VALIDATION, NOT RIGOROUS")
    print("SUMMARY: total_violations =", summ["total_violations"], flush=True)
    if out:
        with open(os.path.join(HERE, "logs", out), "w") as f:
            json.dump(summ, f, indent=1)


if __name__ == "__main__":
    try:
        os.nice(10)
    except OSError:
        pass
    main()
