"""Thin companion runner adding the Lemma Z0 fallback ONLY on boxes where frozen lemmaB.bound returns inf.

Imports read-only from the frozen Gate-2 modules (trace_cell.py, lemmaB.py, sintab.py, cellbox.py, dir_ops.py,
frozen_imports.py) without modifying any frozen file. Produces cell records with the exact same schema as
trace_cell.py (fully compatible with trace_cell.verify_tiling), plus per-n z0_boxes / z0_part diagnostics and
full SHA-256 provenance including lemmaZ0.py and trace_cell_z0.py.

Usage: python3 trace_cell_z0.py '{"n_lat": 512, "nr": 256, "x_lo": "736/25", "x_hi": "30", "beta": "3", "out": "..."}'
"""
import json
import math
import os
import sys
import time
from fractions import Fraction as Fr

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

import frozen_imports as FI  # noqa: E402
import numpy as np  # noqa: E402
from ivl import up, dn  # noqa: E402
from dir_ops import fup, fdn, sqrt_up, sqrt_dn, ceil_dec  # noqa: E402
import lemmaB  # noqa: E402
import lemmaZ0  # noqa: E402
import trace_cell  # noqa: E402

CODE_Z0 = trace_cell.CODE + ["lemmaZ0.py", "trace_cell_z0.py"]


def run_cell_z0(ctx, x_lo, x_hi, beta, verbose=True, chunk=20000):
    """Identical to trace_cell.run_cell, except that on boxes where lemmaB.bound returns inf (and O1 is inf),
    lemmaZ0.bound_fallback is invoked as a rigorous fallback."""
    x_lo, x_hi, beta = Fr(x_lo), Fr(x_hi), Fr(beta)
    if not (x_lo > 0 and x_hi > x_lo and beta > 0):
        raise ValueError("need exact rationals 0 < x_lo < x_hi and beta > 0")
    t0 = time.time()
    B = ctx.B
    T0lo, T0hi = ctx.T0lo, ctx.T0hi
    xl, xh = fdn(x_lo), fup(x_hi)
    sxl, sxh = sqrt_dn(xl), sqrt_up(xh)
    if not (xl > 0.0 and sxl > 0.0):
        raise ValueError("x_lo underflowed")
    lam_lo = dn(dn(ctx.FP2_lo * xl) / up(T0hi * T0hi))
    wlo = dn(dn(B["psi_lo"] * T0lo) / up(up(ctx.EP2_hi * fup(beta)) * sxh))
    Tlo, Tup = B["Tlo"], B["Tup"]
    meas = up(B["Wd0"] * B["area"])
    top = np.where(B["top"])[0]
    topT = B["Tlo"][top]
    topL = B["Llo"][top]
    RangeOp = trace_cell.RangeOp
    rows = []
    total = 0.0
    contrib = []
    fail = []
    z0_events = []
    n = 1
    while True:
        if n * n >= (1 << 53):
            raise OverflowError("n^2 exceeds exact float64 integer range")
        nf = float(n)
        n2 = float(n * n)
        tlo_n = dn(dn(nf * T0lo) / sxh)
        thi_n = up(up(nf * T0hi) / sxl)
        if tlo_n > T0hi:
            q_top = up(xh * up(up(T0hi / T0lo) ** 2))
            den_top = dn(n2 - q_top)
            if den_top > 0.0:
                cmax = up(up(T0hi / ctx.FP2_lo) / den_top)
                if cmax <= float(wlo.min()):
                    break
        if thi_n <= ctx.Tmin:
            n += 1
            continue
        t_n = time.time()
        alive = Tlo < thi_n
        off = alive & (Tup < tlo_n)
        q = up(xh * up(up(Tup / T0lo) ** 2))
        den = dn(n2 - q)
        off &= den > 0.0
        cnup = np.where(off, up(up(Tup / ctx.FP2_lo) / np.where(den > 0.0, den, 1.0)), np.inf)
        omega = np.where(off, np.maximum(up(cnup - wlo), 0.0), np.inf)
        slab = alive & ~off
        win = (off & (omega > 0.0)) | slab
        Wi = np.where(win)[0]
        if Wi.size == 0:
            n += 1
            continue
        G = np.where((Tlo <= thi_n) & (Tup >= tlo_n))[0]
        G = G[np.argsort(B["Llo"][G], kind="stable")]
        nG = G.size
        Nn = ctx.N(n)
        if nG:
            pmax = np.maximum.accumulate(B["Lhi"][G])
            k1 = np.searchsorted(B["Llo"][G], B["Lhi"][Wi], side="right")
            k0 = np.searchsorted(pmax, B["Llo"][Wi], side="left")
            has = k1 > k0
        else:
            k0 = k1 = np.zeros(Wi.size, int)
            has = np.zeros(Wi.size, bool)
        sel = topT > thi_n
        Lmeet = float(topL[sel].max()) if sel.any() else -np.inf
        meets = B["Lhi"][Wi] <= Lmeet
        nul = meets & ~has
        Xpos = ~meets
        NB = Nn[Wi]
        NP = np.zeros(Wi.size, dtype=float)
        N0P = np.zeros(Wi.size, dtype=float)
        if nG and has.any():
            h = np.where(has)[0]
            NP[h] = RangeOp(Nn[G], np.maximum)(k0[h], k1[h])
            N0P[h] = RangeOp(B["N0_1"][G], np.maximum)(k0[h], k1[h])
        crude = np.where(has, up(up(sqrt_up(NB) + sqrt_up(NP)) ** 2), 0.0)
        crude = np.where(Xpos, np.maximum(crude, NB), crude)
        nd = crude.copy()
        offw = np.where(off[Wi])[0]
        if offw.size:
            nd[offw] = np.minimum(crude[offw], trace_cell.cellwise(ctx, n, Wi[offw], G, k0[offw], k1[offw],
                                                                   has[offw], Xpos[offw], NB[offw], N0P[offw], chunk))
        O1 = np.full(Wi.size, np.inf, dtype=float)
        O1[offw] = up(up(meas[Wi[offw]] * omega[Wi[offw]]) * nd[offw])
        if offw.size:
            Io = Wi[offw]
            cEo = B["cE"][Io]
            phipo = up(1.5 * sqrt_up(B["ehi"][Io]))
            dLo = np.maximum(up(B["Lhi"][Io] - B["Llo"][Io]), 0.0)
            kapo = up(Tup[Io] / dn(lam_lo * dn(tlo_n + Tlo[Io])))
            wloo = wlo[Io]
            gap_up = dn(tlo_n - Tup[Io])
            ok_i = (cEo > 0.0) & (gap_up > 0.0) & (wloo > 0.0) & np.isfinite(nd[offw])
            with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
                Tstar_lo = np.maximum(Tlo[Io], dn(tlo_n - up(kapo / np.where(ok_i, wloo, 1.0))))
                Tstar_hi = np.minimum(Tup[Io], np.maximum(Tlo[Io], up(tlo_n - dn(kapo / np.where(ok_i, wloo, 1.0)))))
                gap_lo = np.maximum(up(tlo_n - Tstar_lo), gap_up)
                rat = np.where(ok_i, up(gap_lo / np.where(ok_i, gap_up, 1.0)), 1.0)
                intT = np.maximum(up(up(kapo * lemmaB.log_up(rat)) - dn(wloo * np.maximum(dn(Tup[Io] - Tstar_hi), 0.0))), 0.0)
                O1_int = up(up(up(up(phipo * dLo) * nd[offw]) / np.where(ok_i, cEo, 1.0)) * intT)
            O1_int = np.where(ok_i & np.isfinite(O1_int) & (O1_int >= 0.0), O1_int, np.inf)
            O1[offw] = np.minimum(O1[offw], O1_int)
        nn = offw[~np.isfinite(NB[offw])]
        if nn.size:
            O1[nn] = trace_cell.lemmaN(ctx, n, Wi[nn], omega[Wi[nn]], has[nn], Xpos[nn], NP[nn])
        O2 = np.full(Wi.size, np.inf, dtype=float)
        cand = slab[Wi] | (O1 > 0.0)
        cidx = np.where(cand)[0]
        diag2 = {}
        if cidx.size:
            O2[cidx], diag2 = lemmaB.bound(ctx, n, Wi[cidx], tlo_n, thi_n, lam_lo, G, k0[cidx], k1[cidx], has[cidx],
                                           Xpos[cidx], NB[cidx], NP[cidx])
        # S10 fail-closed non-negativity & non-NaN guards on O1 and O2 before min(O1, O2)
        if not np.all(O1 >= 0.0):
            raise AssertionError("negative or NaN O1 at n=%d" % n)
        if not np.all(O2 >= 0.0):
            raise AssertionError("negative or NaN O2 at n=%d" % n)
        assert np.all(O1 >= 0.0) and np.all(O2 >= 0.0)
        # Lemma Z0 fallback: invoked ONLY on boxes where min(O1, O2) is still inf and ~nul
        O_pre = np.minimum(O1, O2)
        O_pre = np.where(nul, 0.0, O_pre)
        z0_mask = ~np.isfinite(O_pre)
        z0_idx = np.where(z0_mask)[0]
        z0_part = 0.0
        z0_diag = dict(z0_attempted=0, z0_finite=0)
        if z0_idx.size:
            OZ, z0_diag = lemmaZ0.bound_fallback(ctx, n, Wi[z0_idx], tlo_n, thi_n, lam_lo, G, k0[z0_idx], k1[z0_idx],
                                                 has[z0_idx], Xpos[z0_idx], NB[z0_idx])
            if not np.all(OZ >= 0.0):
                raise AssertionError("negative or NaN OZ at n=%d" % n)
            assert np.all(OZ >= 0.0)
            O2[z0_idx] = np.minimum(O2[z0_idx], OZ)
            z0_fin = np.isfinite(OZ)
            if z0_fin.any():
                z0_part = up(ctx.C32 * trace_cell.usum(OZ[z0_fin]))
                z0_events.append(dict(
                    n=n,
                    boxes=[[int(B["ia0"][Wi[j]]), int(B["ia1"][Wi[j]]), int(B["ib0"][Wi[j]]), int(B["ib1e"][Wi[j]])]
                           for j in z0_idx[z0_fin]],
                    z0_part=z0_part,
                ))
        if not np.all(O2 >= 0.0):
            raise AssertionError("negative or NaN O2 (post-Z0) at n=%d" % n)
        assert np.all(O1 >= 0.0) and np.all(O2 >= 0.0)
        O = np.minimum(O1, O2)
        O = np.where(nul, 0.0, O)
        if not np.all(O >= 0.0):
            raise AssertionError("negative or NaN O at n=%d" % n)
        bad = ~np.isfinite(O)
        if bad.any():
            fail.append(dict(n=n, boxes=int(bad.sum()), first=[[int(B["ia0"][Wi[j]]), int(B["ia1"][Wi[j]]),
                        int(B["ib0"][Wi[j]]), int(B["ib1e"][Wi[j]]), float(Tlo[Wi[j]]), float(Tup[Wi[j]])]
                        for j in np.where(bad)[0][:5]]))
        tot_n = up(ctx.C32 * trace_cell.usum(np.where(bad, 0.0, O)))
        if bad.any():
            tot_n = math.inf
        total = up(total + tot_n)
        use2 = O2 < O1
        r = dict(n=n, t_lo=tlo_n, t_hi=thi_n, window=int(Wi.size), slab=int(slab.sum()), gamma=int(nG),
                 Xpos=int(Xpos.sum()), bound=tot_n,
                 O1_part=float(ctx.C32 * np.sum(np.where(use2 | bad, 0.0, O))),
                 O2_part=float(ctx.C32 * np.sum(np.where(use2 & ~bad, O, 0.0))),
                 O2_boxes=int(use2.sum()), z0_boxes=int(z0_diag["z0_finite"]), z0_part=z0_part,
                 fail_boxes=int(bad.sum()), seconds=round(time.time() - t_n, 1))
        r.update({k: v for k, v in diag2.items()})
        rows.append(r)
        if verbose:
            trace_cell.log(json.dumps({k: (round(v, 6) if isinstance(v, float) else v) for k, v in r.items()}))
        contrib.append((n, Wi, O))
        n += 1
    A1_up = trace_cell.FI_A1()
    A_beta = up(A1_up / fdn(beta))
    lhs = up(up(A_beta / sxl) + total)
    scaled = up(total * sxh)
    if math.isfinite(total):
        lhs_exact = Fr(A1_up) / (beta * Fr(sxl)) + Fr(total)
        cert_ok = bool(lhs_exact < 1)
        lhs_ceil10 = ceil_dec(lhs_exact, 10)
        tot_ceil10 = ceil_dec(Fr(total), 10)
        scaled_ceil10 = ceil_dec(Fr(scaled), 10)
        margin_dn = float(fdn(1 - lhs_exact))
    else:
        cert_ok = False
        lhs_ceil10 = tot_ceil10 = scaled_ceil10 = "inf"
        margin_dn = -math.inf
    rec = dict(x_lo=str(x_lo), x_hi=str(x_hi), beta=str(beta), n_stop=n,
               sup_trace_bound=total, sup_trace_ceil10=tot_ceil10,
               scaled_trace_bound=scaled, scaled_trace_ceil10=scaled_ceil10,
               A1_upper=A1_up, A_beta=A_beta, criterion_lhs=lhs, criterion_lhs_ceil10=lhs_ceil10,
               certified=cert_ok, margin_dn=margin_dn,
               z0_events=z0_events, per_n=rows, failures=fail, seconds=round(time.time() - t0, 1))
    return rec, contrib


def main():
    kw = json.loads(sys.argv[1]) if len(sys.argv) > 1 else {}
    n_lat, nr, lev = kw.pop("n_lat", 512), kw.pop("nr", 256), kw.pop("lev", 1)
    out = kw.pop("out", "")
    cache_path = kw.pop("cache_path", None)
    ctx = trace_cell.Ctx(n_lat, nr, lev, cache_path=cache_path)
    rec, _ = run_cell_z0(ctx, Fr(kw["x_lo"]), Fr(kw["x_hi"]), Fr(kw["beta"]))
    rec.update(lattice=dict(n_lat=n_lat, nr=nr, lev=lev), cellbox=ctx.meta["cache_file"],
               cellbox_content_sha256=ctx.meta["content_sha256"], sources=FI.sources(CODE_Z0),
               arbprep_cache=ctx.K.meta["cache_file"], arbprep_cache_sha256=ctx.K.meta["cache_sha256"])
    print(json.dumps({k: rec[k] for k in ("x_lo", "x_hi", "beta", "sup_trace_ceil10", "scaled_trace_ceil10", "A_beta",
                                          "criterion_lhs_ceil10", "certified", "z0_events", "seconds")}), flush=True)
    if out:
        out_path = out if os.path.isabs(out) else os.path.join(HERE, "records", out)
        os.makedirs(os.path.dirname(out_path), exist_ok=True)
        with open(out_path, "w") as f:
            json.dump(rec, f, indent=1)


if __name__ == "__main__":
    try:
        os.nice(10)
    except OSError:
        pass
    main()
