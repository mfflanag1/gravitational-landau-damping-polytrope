"""Rigorous upper bound of sup_{lambda in cell} tau'_lambda, the window trace of TAIL.md Lemma S, on one lambda-cell
[x_lo Sigma, x_hi Sigma] (TRACECELLS.md Sect. 3).  k = 3/2, kappa = 1.

    tau'_lambda = 32 pi^2 sum_n int_{D0} |phi'| (c_n - w)_+ ||dt_n||^2 dE dL,   w = psi/(4 pi beta sqrt(lambda)),
    c_n = T/(4 pi^2 n^2 - lambda T^2),  dt_n = s_n(p) - s_n(P(t_n, L)) (line meets Gamma_n) or s_n(p) (misses),
    ||.||^2 = L^2(dr/r^2),  psi(p) = mbar/Mhat(y(r_-(p))) (TAIL.md Lemma Q', certified step envelope).
For every box B (cellbox.py) and every n the contribution is bounded by min(O1, O2) (TRACECELLS.md Lemmas O1, B, D, N).
Hardened to v6 rigour:
  - Directed pairwise reductions (dir_ops.sum_dir) everywhere — zero inflate_up, zero 2^-40 allowances;
  - Zero double roundings inside up()/dn()/sqrt_up()/sqrt_dn();
  - Explicit positive-denominator guard on the n-loop termination check;
  - Exact-rational admissibility, closure check (A_1 / (beta sqrt_dn(x_lo)) + total < 1), outward 10-digit decimal
    ceilings, and exact-rational cell-tiling verification.
Usage: python3 trace_cell.py '{"n_lat": 256, "nr": 128, "x_lo": "8", "x_hi": "8.08", "beta": "4"}'
"""
import json
import math
import os
import sys
import time
from fractions import Fraction as Fr

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import frozen_imports as FI  # noqa: E402
import numpy as np  # noqa: E402
from ivl import up, dn  # noqa: E402
from dir_ops import fup, fdn, sqrt_up, sqrt_dn, sum_dir, ceil_dec, SQRT2_HI  # noqa: E402
import cellbox  # noqa: E402
from sintab import SinTab  # noqa: E402
import lemmaB  # noqa: E402

CODE = ["trace_cell.py", "lemmaB.py", "sintab.py", "cellbox.py", "dir_ops.py", "frozen_imports.py"]


def log(*a):
    print(*a, file=sys.stderr, flush=True)


def usum(x):
    """Upper bound of the exact sum of floats via directed pairwise tree (v6 sum_dir)."""
    x = np.asarray(x, dtype=float).ravel()
    if x.size == 0:
        return 0.0
    if not np.all(np.isfinite(x)):
        return math.inf
    return float(sum_dir(x, up))


class RangeOp:
    """Sparse table: op over rows [k0, k1) of V (k1 > k0), op idempotent (min, max, or)."""

    def __init__(self, V, op):
        self.op = op
        self.t = [np.asarray(V)]
        k = 1
        while (1 << k) <= len(V):
            p = self.t[-1]
            h = 1 << (k - 1)
            self.t.append(op(p[:-h], p[h:]))
            k += 1

    def __call__(self, k0, k1):
        L = np.maximum(k1 - k0, 1)
        lev = np.floor(np.log2(L)).astype(int)
        lev = np.where((1 << (lev + 1)) <= L, lev + 1, lev)
        lev = np.where((1 << lev) > L, lev - 1, lev)
        out = None
        for l in np.unique(lev):
            m = lev == l
            tab = self.t[l]
            v = self.op(tab[k0[m]], tab[k1[m] - (1 << l)])
            if out is None:
                out = np.empty((k0.size,) + v.shape[1:], v.dtype)
            out[m] = v
        return out


class Ctx:
    """Lambda-independent data: boxes, tables, constants."""

    def __init__(self, n_lat, nr, lev=1, cache_path=None):
        t0 = time.time()
        self.K, self.B, self.meta = cellbox.load(n_lat, nr, lev, path=cache_path)
        K, B = self.K, self.B
        self.qe = K.qe
        self.tL, self.tH = K.qe.tL, K.qe.tH
        self.nb, self.nr = B["ia0"].size, nr
        self.T0lo, self.T0hi = self.meta["T0_lo"], self.meta["T0_hi"]
        self.Kt = self.meta["K"]
        self.st = SinTab(K.sinK, self.Kt)
        m = K.meta
        self.pi_lo, self.pi_hi = m["pi_lo"], m["pi_hi"]
        self.FP2_lo, self.FP2_hi = m["fourpi2_lo"], m["fourpi2_hi"]
        self.C32 = m["F32pi2_hi"]
        self.EP2_hi = up(2.0 * self.FP2_hi)                     # 8 pi^2 upper
        # Kernel cells: edges in r and s = r^2; D2[c] >= int_{C_c} dr/r^2 = 1/rho_c - 1/rho_{c+1} (c >= 1)
        rl, rh = K.rc_lo, K.rc_hi
        self.sl, self.sh = K.tc_lo, K.tc_hi                       # s-edges (lower / upper float bounds)
        D2 = np.full(nr, np.inf, dtype=float)
        D2[1:] = up(up(rh[2:] - rl[1:-1]) / dn(rl[1:-1] * rl[2:]))
        self.D2 = D2
        # Per-box geometry (node values)
        tL, tH = self.tL, self.tH
        self.a0, self.a1 = tL[B["ia0"]], tH[B["ia1"]]
        self.b0, self.b1 = tL[B["ib0"]], tH[B["ib1e"]]
        self.anyr = (self.a0[:, None] < self.sh[None, 1:]) & (self.b1[:, None] > self.sl[None, :-1])
        self.full = (self.a1[:, None] <= self.sl[None, :-1]) & (self.b0[:, None] >= self.sh[None, 1:])
        self.Tmin = float(B["Tlo"].min())
        self.Ncache = {}
        log("context %d boxes, nr %d (%.0fs)" % (self.nb, nr, time.time() - t0))

    def N(self, n):
        """N_n(B) >= ||s_n(.; p)||^2_{L^2(dr/r^2)} for p in B (cells c >= 1 via sum_dir, cell 0 by n^2 N0_1)."""
        if n in self.Ncache:
            return self.Ncache[n]
        if n * n >= (1 << 53):
            raise OverflowError("n^2 exceeds exact float64 integer range")
        n2 = float(n * n)
        B = self.B
        out = np.empty(self.nb, dtype=float)
        for s in range(0, self.nb, 20000):
            sl = slice(s, min(self.nb, s + 20000))
            kl = B["kl"][sl, 1:].astype(np.int64)
            kh = B["kh"][sl, 1:].astype(np.int64)
            S = np.where(self.anyr[sl, 1:], self.st.abs_sup(n * kl, n * kh), 0.0)
            out[sl] = sum_dir(up(up(S * S) * self.D2[None, 1:]), up)
        c0 = up(n2 * B["N0_1"])
        out = up(out + c0)
        self.Ncache[n] = out
        return out


def signed_range(st, n, kl, kh, anyr, zero):
    """Value range [lo, hi] of sin(2 pi n theta) for theta in [kl, kh]/(2K) where anyr, extended by 0 where zero;
    {0} where not anyr."""
    hi = st.sup(n * kl, n * kh)
    lo = st.inf(n * kl, n * kh)
    hi = np.where(anyr, np.where(zero, np.maximum(hi, 0.0), hi), 0.0)
    lo = np.where(anyr, np.where(zero, np.minimum(lo, 0.0), lo), 0.0)
    return lo, hi


def run_cell(ctx, x_lo, x_hi, beta, o2_margin=4.0, verbose=True, chunk=20000):
    """Rigorous bound of sup_{x in [x_lo, x_hi]} tau'_{x Sigma} (exact Fractions x_lo < x_hi, beta > 0)."""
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
    # w >= w_lo(B) = psi_lo T0_lo / (8 pi^2 beta sqrt(x_hi))
    wlo = dn(dn(B["psi_lo"] * T0lo) / up(up(ctx.EP2_hi * fup(beta)) * sxh))
    Tlo, Tup = B["Tlo"], B["Tup"]
    meas = up(B["Wd0"] * B["area"])                         # >= int_B |phi'| dE dL
    top = np.where(B["top"])[0]
    topT = B["Tlo"][top]
    topL = B["Llo"][top]
    rows = []
    total = 0.0
    contrib = []
    fail = []
    n = 1
    while True:
        if n * n >= (1 << 53):
            raise OverflowError("n^2 exceeds exact float64 integer range")
        nf = float(n)
        n2 = float(n * n)
        tlo_n = dn(dn(nf * T0lo) / sxh)                      # t_n = n T0/sqrt(x) in [tlo_n, thi_n]
        thi_n = up(up(nf * T0hi) / sxl)
        # Largest possible c_n over D_0 vs smallest budget: stop once c_n <= w_lo everywhere for all m >= n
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
        # Gamma-boxes and partner ranges (sorted by L_lo; prefix max of L_hi gives a contiguous superset)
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
        # Certified 'meets': non-diagonal top-edge box G with L_lo(G) >= L_hi(B), T_lo(G) > thi_n (A2(ii))
        sel = topT > thi_n
        Lmeet = float(topL[sel].max()) if sel.any() else -np.inf
        meets = B["Lhi"][Wi] <= Lmeet
        # meets & ~has => T >= t_n on every orbit of B (IVT along each line), so c_n <= 0 and contribution is 0
        nul = meets & ~has
        Xpos = ~meets
        NB = Nn[Wi]
        # Partner aggregates over [k0, k1)
        NP = np.zeros(Wi.size, dtype=float)
        N0P = np.zeros(Wi.size, dtype=float)
        if nG and has.any():
            h = np.where(has)[0]
            NP[h] = RangeOp(Nn[G], np.maximum)(k0[h], k1[h])
            N0P[h] = RangeOp(B["N0_1"][G], np.maximum)(k0[h], k1[h])
        crude = np.where(has, up(up(sqrt_up(NB) + sqrt_up(NP)) ** 2), 0.0)
        crude = np.where(Xpos, np.maximum(crude, NB), crude)
        # Cellwise bound (off boxes only)
        nd = crude.copy()
        offw = np.where(off[Wi])[0]
        if offw.size:
            nd[offw] = np.minimum(crude[offw], cellwise(ctx, n, Wi[offw], G, k0[offw], k1[offw], has[offw],
                                                        Xpos[offw], NB[offw], N0P[offw], chunk))
        O1 = np.full(Wi.size, np.inf, dtype=float)
        O1[offw] = up(up(meas[Wi[offw]] * omega[Wi[offw]]) * nd[offw])
        # Integrated-in-T O1 bound on off-pole boxes (uses d_E T >= cE(B) along lines L in [Llo, Lhi]):
        #   int_B |phi'| (c_n - w)_+ ||dt_n||^2 dE dL <= (phip_B * dL_B * nd_B / cE_B) *
        #     [ kap_B * log((tlo_n - T*_lo)/(tlo_n - Tup)) - wlo_B * (Tup - T*_hi)_+ ]_+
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
        # Lemma N: off boxes with infinite N_B (reaching kernel cell 0)
        nn = offw[~np.isfinite(NB[offw])]
        if nn.size:
            O1[nn] = lemmaN(ctx, n, Wi[nn], omega[Wi[nn]], has[nn], Xpos[nn], NP[nn])
        # O2: Lemma L in box form (slab and off boxes with O1 > 0)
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
        O = np.minimum(O1, O2)
        O = np.where(nul, 0.0, O)
        if not np.all(O >= 0.0):
            raise AssertionError("negative or NaN O at n=%d" % n)
        bad = ~np.isfinite(O)
        if bad.any():
            fail.append(dict(n=n, boxes=int(bad.sum()), first=[[int(B["ia0"][Wi[j]]), int(B["ia1"][Wi[j]]),
                        int(B["ib0"][Wi[j]]), int(B["ib1e"][Wi[j]]), float(Tlo[Wi[j]]), float(Tup[Wi[j]])]
                        for j in np.where(bad)[0][:5]]))
        tot_n = up(ctx.C32 * usum(np.where(bad, 0.0, O)))
        if bad.any():
            tot_n = math.inf
        total = up(total + tot_n)
        use2 = O2 < O1
        r = dict(n=n, t_lo=tlo_n, t_hi=thi_n, window=int(Wi.size), slab=int(slab.sum()), gamma=int(nG),
                 Xpos=int(Xpos.sum()), bound=tot_n,
                 O1_part=float(ctx.C32 * np.sum(np.where(use2 | bad, 0.0, O))),
                 O2_part=float(ctx.C32 * np.sum(np.where(use2 & ~bad, O, 0.0))),
                 O2_boxes=int(use2.sum()), fail_boxes=int(bad.sum()), seconds=round(time.time() - t_n, 1))
        r.update({k: v for k, v in diag2.items()})
        rows.append(r)
        if verbose:
            log(json.dumps({k: (round(v, 6) if isinstance(v, float) else v) for k, v in r.items()}))
        contrib.append((n, Wi, O))
        n += 1
    A1_up = FI_A1()
    A_beta = up(A1_up / fdn(beta))
    lhs = up(up(A_beta / sxl) + total)
    scaled = up(total * sxh)
    # Exact-rational closure check: Fr(A1_up) / (beta * Fr(sxl)) + Fr(total) < 1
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
               per_n=rows, failures=fail, seconds=round(time.time() - t0, 1))
    return rec, contrib


def FI_A1():
    return float(json.load(open(FI.MREC))["A1_upper"])


def cellwise(ctx, n, idx, G, k0, k1, has, Xpos, NB, N0P, chunk):
    """Cellwise bound of ||dt_n||^2 on boxes idx (TRACECELLS.md Lemma O1(c)): per kernel cell c >= 1 the range of
    s_n(r; p) - s_n(r; p') over theta enclosures of B and its partner union, summed via dir_ops.sum_dir; cell 0 by
    (sqrt(n^2 N0_1(B)) + sqrt(n^2 N0_P))^2."""
    B, st = ctx.B, ctx.st
    out = np.empty(idx.size, dtype=float)
    n2 = float(n * n)
    if G.size:
        aG = ctx.anyr[G][:, 1:]
        klG = np.where(aG, B["kl"][G][:, 1:], np.uint16(65535))
        khG = np.where(aG, B["kh"][G][:, 1:], np.uint16(0))
        zG = ~ctx.full[G][:, 1:]
        rmin = RangeOp(klG, np.minimum)
        rmax = RangeOp(khG, np.maximum)
        rany = RangeOp(zG, np.logical_or)
    for s in range(0, idx.size, chunk):
        j = slice(s, min(idx.size, s + chunk))
        I = idx[j]
        kl = B["kl"][I][:, 1:].astype(np.int64)
        kh = B["kh"][I][:, 1:].astype(np.int64)
        ar = ctx.anyr[I][:, 1:]
        zr = ~ctx.full[I][:, 1:]
        lo_B, hi_B = signed_range(st, n, kl, kh, ar, zr)
        m = idx[j].size
        lo_P = np.zeros((m, ctx.nr - 1), dtype=float)
        hi_P = np.zeros((m, ctx.nr - 1), dtype=float)
        hj = np.where(has[j])[0]
        if hj.size:
            KL = rmin(k0[j][hj], k1[j][hj]).astype(np.int64)
            KH = rmax(k0[j][hj], k1[j][hj]).astype(np.int64)
            Z = rany(k0[j][hj], k1[j][hj])
            aP = KL <= KH
            KL = np.where(aP, KL, 0)
            KH = np.where(aP, KH, 0)
            lo_P[hj], hi_P[hj] = signed_range(st, n, KL, KH, aP, Z)
        d = np.maximum(up(hi_B - lo_P), up(hi_P - lo_B))
        d = np.where(has[j][:, None], d, 0.0)
        xb = np.maximum(hi_B, -lo_B)
        d = np.where(Xpos[j][:, None], np.maximum(d, xb), d)
        d = np.minimum(d, 2.0)
        v = sum_dir(up(up(d * d) * ctx.D2[None, 1:]), up)
        c0B = up(n2 * B["N0_1"][I])
        c0 = np.where(has[j], up(up(sqrt_up(c0B) + sqrt_up(up(n2 * N0P[j]))) ** 2), 0.0)
        c0 = np.where(Xpos[j], np.maximum(c0, c0B), c0)
        out[j] = up(v + c0)
    return out


def lemmaN(ctx, n, I, om, has, Xpos, NP):
    """TRACECELLS.md Lemma N.  For an orbit (a, b), delta = b - a, m = (a + b)/2:
       delta ||s_n||^2 <= (pi^2 n^2/(Q_1 T^2)) (8 sqrt(m) + sqrt(2) sqrt(delta))."""
    B = ctx.B
    n2 = float(n * n)
    ia1, ib1e = B["ia1"][I], B["ib1e"][I]
    Q1 = lemmaB.Qlow(ctx, ia1, ib1e, np.ones(I.size))
    T = B["Tlo"][I]
    mh = up(0.5 * up(ctx.a1[I] + ctx.b1[I]))
    dh = np.maximum(up(ctx.b1[I] - ctx.a0[I]), 0.0)
    pi2 = up(ctx.pi_hi * ctx.pi_hi)
    with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
        coef = up(up(pi2 * n2) / dn(Q1 * dn(T * T)))
    IN = up(up(coef * up(up(8.0 * sqrt_up(mh)) + up(SQRT2_HI * sqrt_up(dh)))) * B["area"][I])
    MBI = up(B["MB"][I] * IN)
    meas = up(B["Wd0"][I] * B["area"][I])
    vM = up(om * up(up(2.0 * MBI) + up(2.0 * up(NP * meas))))
    vX = up(om * MBI)
    v = np.where(has, vM, 0.0)
    v = np.where(Xpos, np.maximum(v, vX), v)
    return np.where(np.isfinite(v) & (Q1 > 0.0), v, np.inf)


def verify_tiling(records, x_start, x_end, strict_disjoint=True):
    """Exact-rational contiguity, admissibility, and closure check across a sequence of cell records.

    When strict_disjoint=True (cells_v2 default, resolving Minor 4), enforces exact left/right endpoints
    and prev.x_hi == cur.x_lo for every consecutive pair (0 gaps AND 0 overlaps), plus 0 failures / 0 fail_boxes.
    """
    x_start, x_end = Fr(x_start), Fr(x_end)
    if not records:
        raise ValueError("empty record list")
    recs = sorted(records, key=lambda r: Fr(r["x_lo"]))
    if strict_disjoint:
        if Fr(recs[0]["x_lo"]) != x_start:
            raise ValueError("left endpoint mismatch: %s != %s" % (recs[0]["x_lo"], x_start))
        if Fr(recs[-1]["x_hi"]) != x_end:
            raise ValueError("right endpoint mismatch: %s != %s" % (recs[-1]["x_hi"], x_end))
    else:
        if Fr(recs[0]["x_lo"]) > x_start:
            raise ValueError("gap at left endpoint: %s > %s" % (recs[0]["x_lo"], x_start))
        if Fr(recs[-1]["x_hi"]) < x_end:
            raise ValueError("gap at right endpoint: %s < %s" % (recs[-1]["x_hi"], x_end))
    worst_lhs = Fr(0)
    for i, r in enumerate(recs):
        xl, xh, beta = Fr(r["x_lo"]), Fr(r["x_hi"]), Fr(r["beta"])
        if not (0 < xl < xh and beta > 0):
            raise ValueError("invalid cell %d: [%s, %s] beta=%s" % (i, xl, xh, beta))
        if i > 0:
            prev_hi = Fr(recs[i - 1]["x_hi"])
            if prev_hi < xl:
                raise ValueError("gap between cell %d (%s) and %d (%s)" % (i - 1, prev_hi, i, xl))
            if strict_disjoint and prev_hi != xl:
                raise ValueError("overlap between cell %d (%s) and %d (%s)" % (i - 1, prev_hi, i, xl))
        if not r.get("certified"):
            raise ValueError("cell %d [%s, %s] not certified" % (i, xl, xh))
        if r.get("failures"):
            raise ValueError("cell %d [%s, %s] has failures" % (i, xl, xh))
        if any(int(row.get("fail_boxes", 0)) != 0 for row in r.get("per_n", [])):
            raise ValueError("cell %d [%s, %s] has non-zero fail_boxes" % (i, xl, xh))
        # Re-verify exact rational closure from stored floats & pin A1_upper to Lemma M record
        if float(r["A1_upper"]) != FI_A1():
            raise ValueError("A1_upper mismatch on cell %d [%s, %s]: %r != %r" % (i, xl, xh, r["A1_upper"], FI_A1()))
        sxl = sqrt_dn(fdn(xl))
        lhs_q = Fr(r["A1_upper"]) / (beta * Fr(sxl)) + Fr(r["sup_trace_bound"])
        if not (lhs_q < 1):
            raise ValueError("exact rational closure failed on cell %d [%s, %s]: %s" % (i, xl, xh, float(lhs_q)))
        if lhs_q > worst_lhs:
            worst_lhs = lhs_q
    return dict(cells=len(recs), covered=[str(x_start), str(x_end)],
                strict_disjoint=bool(strict_disjoint),
                worst_lhs_ceil10=ceil_dec(worst_lhs, 10), ok=True)


def main():
    kw = json.loads(sys.argv[1]) if len(sys.argv) > 1 else {}
    n_lat, nr, lev = kw.pop("n_lat", 256), kw.pop("nr", 128), kw.pop("lev", 1)
    out = kw.pop("out", "")
    cache_path = kw.pop("cache_path", None)
    ctx = Ctx(n_lat, nr, lev, cache_path=cache_path)
    rec, _ = run_cell(ctx, Fr(kw["x_lo"]), Fr(kw["x_hi"]), Fr(kw["beta"]))
    rec.update(lattice=dict(n_lat=n_lat, nr=nr, lev=lev), cellbox=ctx.meta["cache_file"],
               cellbox_content_sha256=ctx.meta["content_sha256"], sources=FI.sources(CODE),
               arbprep_cache=ctx.K.meta["cache_file"], arbprep_cache_sha256=ctx.K.meta["cache_sha256"])
    print(json.dumps({k: rec[k] for k in ("x_lo", "x_hi", "beta", "sup_trace_ceil10", "scaled_trace_ceil10", "A_beta",
                                           "criterion_lhs_ceil10", "certified", "seconds")}), flush=True)
    if out:
        out_path = out if os.path.isabs(out) else os.path.join(HERE, "records", out)
        with open(out_path, "w") as f:
            json.dump(rec, f, indent=1)


if __name__ == "__main__":
    try:
        os.nice(10)
    except OSError:
        pass
    main()
