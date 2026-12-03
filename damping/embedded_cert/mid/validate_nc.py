"""Independent floating-point validation (NOT part of any proof) of Tightened Lemma NC v2 (LEMMA_NC.md)
and S2 Q_lo_safe in damping/embedded_cert/mid/nc_strip.py.

Tests BOTH diagonal strip boxes AND non-diagonal strip boxes (specifically including boxes whose partner set ov
contains diagonal boxes with ib1e <= ia1!) on A8 crossing 1.21*Sigma.
Checks:
  (a) Width & shift: for x <= x_1(W'), W >= (1 - nu_1) W' and max(alpha, beta)/W' <= delta(x);
  (b) Pointwise decomposition: for x <= x_1(W'), ||d_1||^2 <= 4 pi^2 (1+eta) (sqrt(EA)+sqrt(EB))^2 + E_sh + G_D Delta^2;
  (c) Exact crude bound (n=1): for every x > 0, ||d_1||^2 <= Phi(W') = 1/sqrt(a_*) - 1/sqrt(a_* + W');
  (d) Per-line integral: float int_{B cap L} |phi'| c_1^+ ||d_1||^2 dE <= per-line bound (d);
  (e) Uniform box bound: per-line bound (d) <= b_NC(B) (e);
  (f) Q_lo_safe on diagonal partner boxes (ib1e <= ia1) and Lc_hi on ib1e <= ia1 boxes.

Usage:
  python3 validate_nc.py '{"xi": "77/100", "zeta": "3/25", "eta_lo": "1/5", "eta_hi": "9/40",
                           "w_over_T0": "1/800", "n_lat": 512, "ncell": 80, "out": "logs/validate_nc_A8_L512.json"}'
"""
import hashlib
import json
import math
import os
import sys
from fractions import Fraction as Fr

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import numpy as np  # noqa: E402
import nc_strip  # noqa: E402

ROOT = nc_strip.ROOT
for p in ("/probe", "/damping/probe", "/damping/embedded"):
    sys.path.insert(0, ROOT + p)
from orbits import Orbits, bisect, PI  # noqa: E402


def per_line_v2_float(c, Wp):
    """Lemma NC v2 (d) per-line bound at partner width Wp (float), using box constants from nc_consts."""
    nu1 = c["nu1"]
    d1 = c["d1"]
    Sab = c["Sab_hi"]
    Qs = c["Qs"]
    eta_cs = 0.05
    phi2_avg = 0.5 * (PI * PI - 4.0)
    aE_coeff = c["M1"] * Wp / (4.0 * c["Tlo"] * (Qs ** 1.5))
    IA = 0.5 * phi2_avg * c["ws_B"] * Wp * (aE_coeff ** 2) * (d1 ** 2)
    IB = c["ws_B"] * Wp * (c["LB"] ** 2) * (
        (146.0 / 21.0 + (4.0 / 3.0) * math.log(1.0 / d1)) * (d1 ** 2) + (128.0 / 21.0) * (d1 ** 3)
    )
    Ish = (32.0 / 3.0) * (PI ** 2) * (c["LB"] ** 2) * c["ws"] * Wp * (d1 ** 2)
    x1 = nu1 * (1.0 - nu1) * Qs * (Wp ** 2) / Sab
    Phi_Wp = 1.0 / math.sqrt(c["a_s"]) - 1.0 / math.sqrt(c["a_s"] + Wp)
    lg_full = max(math.log(c["xmax"] / x1), 0.0) if x1 > 0 else np.inf
    lg_ell = math.log(1.0 + c["ell"] / x1) if x1 > 0 else np.inf
    J_cr = Phi_Wp * min(lg_full, lg_ell)
    GD_Wp = 4.0 * (PI ** 2) * (1.0 + 1.0 / eta_cs) * phi2_avg * c["ws_B"] * Wp * (c["aD"] ** 2)
    I_lip = 4.0 * (PI ** 2) * (1.0 + eta_cs) * ((math.sqrt(IA) + math.sqrt(IB)) ** 2) + Ish
    return c["phip"] * c["kap"] * ((I_lip + J_cr) / c["cE"] + GD_Wp * c["Dmax"] * c["ell"])


def pointwise_lip_v2_float(c, x, Wp, D):
    """Lemma NC v2 (b) pointwise bound on ||d_1||^2 for 0 < x <= x_1(Wp) (float)."""
    nu1 = c["nu1"]
    Sab = c["Sab_hi"]
    Qs = c["Qs"]
    eta_cs = 0.05
    phi2_avg = 0.5 * (PI * PI - 4.0)
    x1 = nu1 * (1.0 - nu1) * Qs * (Wp ** 2) / Sab
    dx = c["d1"] * (x / x1)
    aE = c["M1"] * Wp * dx / (4.0 * c["Tlo"] * (Qs ** 1.5))
    EA = phi2_avg * c["ws_B"] * Wp * (aE ** 2)
    EB = c["ws_B"] * Wp * (c["LB"] ** 2) * (
        (88.0 / 7.0 + (8.0 / 3.0) * math.log(1.0 / dx)) * (dx ** 2) + (128.0 / 7.0) * (dx ** 3)
    )
    Esh = (64.0 / 3.0) * (PI ** 2) * (c["LB"] ** 2) * c["ws"] * Wp * (dx ** 2)
    ED = 4.0 * (PI ** 2) * (1.0 + 1.0 / eta_cs) * phi2_avg * c["ws_B"] * Wp * (c["aD"] ** 2) * (D ** 2)
    return 4.0 * (PI ** 2) * (1.0 + eta_cs) * ((math.sqrt(EA) + math.sqrt(EB)) ** 2) + Esh + ED


def main(xi="77/100", zeta="3/25", eta_lo="1/5", eta_hi="9/40", w_over_T0="1/800",
         n_lat=512, ncell=80, subcells=4, nbox_diag=40, nbox_nd=30, nsamp=3, nline=60, seed=17, out=""):
    el, eh = Fr(eta_lo), Fr(eta_hi)
    C = nc_strip.MidCert(xi, zeta, n_lat=n_lat, nr=n_lat // 4, w_over_T0=w_over_T0, eta_max=str(eh), ncell=ncell)
    S = C.boxes()
    cE, Tc, _, _ = C.compute_cE()
    o = Orbits(1.5)
    qe = C.qe
    rng = np.random.default_rng(seed)
    rg = np.concatenate([np.geomspace(1e-6, 1e-2, 300), np.linspace(1e-2, o.R, 6000)])
    wr = np.gradient(rg) / (rg ** 2)

    # Check (f): L_hi = Lc_hi and Q_lo_safe on all ib1e <= ia1 boxes
    badQ_boxes = np.where(S["ib1e"] <= S["ia1"])[0]
    viol_Lhi = 0
    checked_Lhi = 0
    for idx in badQ_boxes:
        a0, a1 = qe.tH[S["ia0"][idx]], qe.tL[S["ia1"][idx]]
        b0, b1 = qe.tH[S["ib0"][idx]], qe.tL[S["ib1e"][idx]]
        for _ in range(5):
            a = a0 + (a1 - a0) * rng.random()
            b = max(b0, a) + (b1 - max(b0, a)) * rng.random()
            if b <= a * (1 + 1e-9):
                continue
            Fa, Fb = o.Fs(a), o.Fs(b)
            L = max((b * Fa - a * Fb) / (b - a), 0.0)
            checked_Lhi += 1
            if L > S["Lhi"][idx] * (1 + 1e-12):
                viol_Lhi += 1

    res = dict(
        cE=cE, Tc=Tc, diag_strip_boxes_seen=0, badQ_partner_boxes_seen=0,
        checked_Lhi=checked_Lhi, viol_Lhi=viol_Lhi,
        checked_width=0, viol_width=0, checked_shift=0, viol_shift=0,
        checked_lip=0, viol_lip=0, checked_crude=0, viol_crude=0,
        lines=0, lines_diag=0, lines_nondiag=0, viol_line=0, viol_box=0,
    )
    r_lip, r_crude, r_line, r_box, Wps = [], [], [], [], []
    cuts = [el + (eh - el) * Fr(j, ncell) for j in range(ncell + 1)]

    def nd2(a, b, ar, br):
        th, _ = o.theta_on_grid(np.array([a, ar]), np.array([b, br]), rg, 4001)
        d = np.sin(2 * PI * th[0]) * (th[0] > 0) - np.sin(2 * PI * th[1]) * (th[1] > 0)
        return float(np.sum((d ** 2) * wr))

    for jc in np.linspace(0, ncell - 1, subcells).astype(int):
        e0, e1 = cuts[jc], cuts[jc + 1]
        C.nc_consts = {}
        r = C.strip_subcell(e0, e1, cE, record_consts=True)
        res["diag_strip_boxes_seen"] += r["diag_strip_boxes"]
        res["badQ_partner_boxes_seen"] += r["strip_with_badQ_partner"]
        all_boxes = list(C.nc_consts.keys())
        diag_boxes = [i for i in all_boxes if S["diag"][i]]
        nd_boxes = [i for i in all_boxes if not S["diag"][i]]
        sel = []
        if diag_boxes:
            sel.extend(rng.choice(diag_boxes, size=min(nbox_diag, len(diag_boxes)), replace=False).tolist())
        if nd_boxes:
            # Prefer near-circular non-diagonal boxes (smallest W_s) + random ones
            nd_sorted = sorted(nd_boxes, key=lambda idx: C.nc_consts[idx]["W_s"])
            half = min(nbox_nd // 2, len(nd_sorted))
            sel.extend(nd_sorted[:half])
            rem = nd_sorted[half:]
            if rem:
                sel.extend(rng.choice(rem, size=min(nbox_nd - half, len(rem)), replace=False).tolist())

        for i in sel:
            c = C.nc_consts[int(i)]
            is_d = bool(S["diag"][i])
            eta = float(e0 + (e1 - e0) * Fr(rng.random()))
            lam = o.Sigma * (1 + eta)
            t1 = 2 * PI / np.sqrt(lam)
            for _ in range(nsamp):
                a0, a1 = qe.tH[S["ia0"][i]], qe.tL[S["ia1"][i]]
                b0, b1 = qe.tH[S["ib0"][i]], qe.tL[S["ib1e"][i]]
                a = a0 + (a1 - a0) * rng.random()
                b = max(b0, a) + (b1 - max(b0, a)) * rng.random()
                if b <= a * (1 + 1e-9):
                    continue
                Fa, Fb = o.Fs(a), o.Fs(b)
                e = (Fb - Fa) / (2 * (b - a))
                if e <= 1e-9:
                    continue
                L = max((b * Fa - a * Fb) / (b - a), 0.0)
                T = o.T(np.array([e]), np.array([L]), np.array([a]), np.array([b]))[0]
                if T >= t1 or o.T(np.zeros(1), np.array([L]))[0] <= t1:
                    continue
                er = bisect(lambda z: o.T(z, np.array([L])) - t1, np.array([0.0]), np.array([e]), it=60)
                ar, br = o.ab(er, np.array([L]))
                ar, br = float(ar[0]), float(br[0])
                Wp, W, x, D = br - ar, b - a, e - float(er[0]), t1 - T
                al_t, be_t = a - ar, br - b
                Wps.append(Wp)
                v = nd2(a, b, ar, br)
                # (c) Exact crude bound
                Phi_Wp = 1.0 / math.sqrt(c["a_s"]) - 1.0 / math.sqrt(c["a_s"] + Wp)
                res["checked_crude"] += 1
                r_crude.append(v / Phi_Wp)
                res["viol_crude"] += int(v > Phi_Wp * (1 + 1e-9))

                x1 = c["nu1"] * (1.0 - c["nu1"]) * c["Qs"] * (Wp ** 2) / c["Sab_hi"]
                if x <= x1:
                    # (a) Width and shift
                    res["checked_width"] += 1
                    if W < (1.0 - c["nu1"]) * Wp * (1 - 1e-9):
                        res["viol_width"] += 1
                    dx = c["d1"] * (x / x1)
                    res["checked_shift"] += 1
                    if max(al_t, be_t) / Wp > dx * (1 + 1e-9):
                        res["viol_shift"] += 1
                    # (b) Pointwise Lipschitz
                    bnd = pointwise_lip_v2_float(c, x, Wp, D)
                    res["checked_lip"] += 1
                    r_lip.append(v / bnd)
                    res["viol_lip"] += int(v > bnd * (1 + 1e-9))

                # (d)-(e) Line integral over B cap L
                if len(r_line) < nline or (is_d and res["lines_diag"] < nline // 2):
                    xs = np.geomspace(1e-9 * c["xmax"], c["xmax"], 120)
                    vals = []
                    for xx in xs:
                        ee = float(er[0]) + xx
                        aa, bb = o.ab(np.array([ee]), np.array([L]))
                        inB = (qe.tL[S["ia0"][i]] <= aa[0] <= qe.tH[S["ia1"][i]]) and (qe.tL[S["ib0"][i]] <= bb[0] <= qe.tH[S["ib1e"][i]])
                        if not (np.isfinite(aa[0]) and bb[0] > aa[0] and inB):
                            vals.append(0.0)
                            continue
                        TT = o.T(np.array([ee]), np.array([L]), aa, bb)[0]
                        cp = max(TT / (4 * PI ** 2 - lam * TT ** 2), 0.0)
                        vals.append(float(o.absphip(np.array([ee]))[0]) * cp * nd2(float(aa[0]), float(bb[0]), ar, br) * xx)
                    I = float(np.trapezoid(vals, np.log(xs)) if hasattr(np, "trapezoid") else np.trapz(vals, np.log(xs)))
                    pl = per_line_v2_float(c, Wp)
                    res["lines"] += 1
                    if is_d:
                        res["lines_diag"] += 1
                    else:
                        res["lines_nondiag"] += 1
                    r_line.append(I / pl)
                    r_box.append(pl / c["b"])
                    res["viol_line"] += int(I > pl * (1 + 1e-9))
                    res["viol_box"] += int(pl > c["b"] * (1 + 1e-9))

    def st(v):
        v = np.array(v)
        return dict(n=int(v.size), max=float(v.max()), median=float(np.median(v))) if v.size else None

    res.update(
        params=dict(xi=xi, zeta=zeta, eta_lo=eta_lo, eta_hi=eta_hi, w_over_T0=w_over_T0, n_lat=n_lat, ncell=ncell),
        ratio_lipschitz=st(r_lip), ratio_crude=st(r_crude), ratio_line_integral=st(r_line),
        ratio_perline_over_box=st(r_box), partner_width=st(Wps),
        sources={f: hashlib.sha256(open(os.path.join(HERE, f), "rb").read()).hexdigest()[:16]
                 for f in ("validate_nc.py", "nc_strip.py")},
        note="float validation of Tightened Lemma NC v2 + S2 Q_lo_safe, NOT rigorous; every ratio should be <= 1",
    )
    print(json.dumps(res, indent=1))
    if out:
        out_path = out if os.path.isabs(out) else os.path.join(HERE, out)
        os.makedirs(os.path.dirname(out_path), exist_ok=True)
        json.dump(res, open(out_path, "w"), indent=1)


if __name__ == "__main__":
    main(**(json.loads(sys.argv[1]) if len(sys.argv) > 1 else {}))
