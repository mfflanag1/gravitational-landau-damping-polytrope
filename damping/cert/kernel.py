"""Rigorous non-negative step majorant of the symmetric Mathur kernel at lambda = Sigma (DESIGN.md).

    |K~(r, s)| <= sum_{i,j} Ubar_ij e_i(r) e_j(s),   e_0 = 1 on C_0,  e_c = 1/r on C_c (c >= 1),
    ||M_Sigma|| = ||K~|| <= lambda_max(D Ubar D),     D_c = ||e_c||_{L^2(C_c)}.

Orbits are boxes in the turning radii (r_-, r_+) on a lattice of steady-state nodes; kernel cells are unions of lattice
intervals.  For each orbit box B and cell pair i < j the contribution is bounded by
    32 pi^2 * W_B * angular_B(i, j) * alpha_B(i) * beta_B(j)
(weight density sup, angular sup, exact (a, b)-measure of the orbits reaching r in C_i and s in C_j), which is rank one
per box, so the sum over boxes is a non-negative matrix product.
"""
import json
import math
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import ivl  # noqa: E402
from ivl import up, dn  # noqa: E402
import arbprep  # noqa: E402
from qeval import QE  # noqa: E402


class SparseMax:
    """range maximum over cells [i, j) of a float array (exact: max is exact in floats)"""

    def __init__(self, v):
        self.t = [np.asarray(v, float)]
        k = 1
        while (1 << k) <= len(v):
            p = self.t[-1]
            h = 1 << (k - 1)
            self.t.append(np.maximum(p[:-h], p[h:]))
            k += 1

    def __call__(self, i, j):
        i, j = np.asarray(i), np.asarray(j)
        L = np.maximum(j - i, 1)
        k = np.floor(np.log2(L)).astype(int)
        k = np.where((1 << (k + 1)) <= L, k + 1, k)
        k = np.where((1 << k) > L, k - 1, k)
        out = np.empty(i.shape)
        for kk in np.unique(k):
            m = k == kk
            tab = self.t[kk]
            out[m] = np.maximum(tab[i[m]], tab[j[m] - (1 << kk)])
        return out


class Kernel:
    def __init__(self, k_s="3/2", n_lat=64, nr=32, nphi=512, wsub=1, N=16, MT=(256, 2048, 16384),
                 gap_tol=0.05, refine_depth=10, refine_gain=0.9, refine_gap=0.05, MT0=2 ** 18, log=None):
        self.t0 = time.time()
        self.log = log or (lambda *a: print(*a, file=sys.stderr, flush=True))
        self.k_s, self.n_lat, self.nr, self.nphi, self.wsub, self.N = k_s, n_lat, nr, nphi, wsub, N
        self.MT, self.gap_tol, self.refine_depth = list(MT), gap_tol, refine_depth
        self.refine_gain, self.refine_gap = refine_gain, refine_gap
        # soundness preconditions: wsub = 0 drops every orbit, N = 1 breaks the tail bound, refine_depth < 0 drops part (b)
        if not (n_lat >= 1 and nr >= 1 and nphi >= 1 and wsub >= 1 and N >= 2 and len(self.MT) >= 1
                and min(self.MT) >= 1 and refine_depth >= 0):
            raise ValueError("need n_lat, nr, nphi, wsub, every MT >= 1, N >= 2 and refine_depth >= 0")
        if n_lat % nr:
            raise ValueError("n_lat must be a multiple of nr")
        self.A, self.meta = arbprep.load(k_s, nphis=(nphi,), nTs=tuple(MT) + (MT0,), N=N)
        A, meta = self.A, self.meta
        self.kf = meta["kf"]
        if self.kf not in (1.5, 1.75, 2.0):
            raise ValueError("implemented exponents: k = 3/2, 7/4, 2")
        self.qe = QE(A, meta)
        qe = self.qe
        n = qe.n
        tL, tH = qe.tL, qe.tH
        self.rL, self.rH = A["r_lo"], A["r_hi"]
        J = meta["surf_hi"]
        self.Lat = np.array([int(round(i * J / n_lat)) for i in range(n_lat + 1)])
        if len(set(self.Lat.tolist())) != n_lat + 1:
            raise ValueError("lattice finer than the steady-state grid")
        self.E = self.Lat[::n_lat // nr]                          # kernel cell edges (node indices)
        # T0 bounds: own enclosure at the finest level, and the edge_sup record
        MT0 = max(meta["nTs"])
        Tl, _ = qe.T_bounds(np.array([0]), np.array([meta["surf_lo"]]), MT0)
        _, Tu = qe.T_bounds(np.array([0]), np.array([J]), MT0)
        self.T0_lo = max(float(Tl[0]), meta["corner"]["T0_lower"])
        self.T0_hi = float(Tu[0])
        self.log("T0 in [%.7f, %.7f] (own lower %.7f, record %.7f)  %.0fs" % (
            self.T0_lo, self.T0_hi, Tl[0], meta["corner"]["T0_lower"], time.time() - self.t0))
        # right-partner upper bounds: bbar[ia] = first node J' >= max(jmax, ia+1) whose running min of F_hi is
        # <= F_lo[ia]; then beta(t_ia) <= t_bbar (paper Lemma 5.1(i))
        jm = meta["jmax"]
        Fh = A["F_hi"]
        runmin = np.minimum.accumulate(Fh[jm:])
        idx = np.searchsorted(-runmin, -A["F_lo"], side="left") + jm
        # for ia < jmax the index found is >= jmax > ia (a valid partner bound); nodes ia >= jmax lie right of s*
        # and are left endpoints of no orbit: bbar = ia makes every box starting there empty
        self.bbar = np.where(np.arange(n + 1) < jm, np.minimum(idx, n), np.arange(n + 1))
        self.Fcell = SparseMax(A["Fcell_hi"])
        # corner region [0, A] x [B0', R^2], B0' = bbar(node <= A) >= beta(A) >= B0 (record)
        cc = meta["corner"]
        self.A_lo = cc["A"]
        self.iA = int(np.searchsorted(tH, self.A_lo, side="right") - 1)
        self.iB0 = int(self.bbar[self.iA])
        self.c1, self.c2p = cc["c1"], meta["c2p"]
        Fp_B0 = A["Fp_hi"][self.iB0]
        if not Fp_B0 < 0:
            raise ArithmeticError("F'(B0) < 0 not certified")
        self.absFpB0 = -Fp_B0                                      # |F'(b)| >= |F'(B0')| for b >= B0'
        self.log("corner: A=%.6g (node %d), B0'=%.6f (node %d), c1=%.4f, c2'=%.4f" % (
            self.A_lo, self.iA, tH[self.iB0], self.iB0, self.c1, self.c2p))
        # sin table
        self.sinK = A["sinK_hi"]
        self.K = meta["K"]
        # constants
        self.FP2_lo, self.FP2_hi = meta["fourpi2_lo"], meta["fourpi2_hi"]
        self.C32 = meta["F32pi2_hi"]
        self.ctail = meta["ctail_hi"]
        self.ns = np.arange(2, N + 1)
        # cell geometry
        E = self.E
        self.rc_lo, self.rc_hi = self.rL[E], self.rH[E]               # rho at cell edges
        self.tc_lo, self.tc_hi = tL[E], tH[E]                         # rho^2 at cell edges
        D2 = np.empty(nr)
        D2[0] = self.rc_hi[1]
        D2[1:] = up(up(self.rc_hi[2:] - self.rc_lo[1:-1]) / dn(self.rc_lo[1:-1] * self.rc_lo[2:]))
        self.D = up(np.sqrt(D2))
        self.stats = dict(boxes=0, subboxes=0, b_rows=0, corner_rows=0, refined=0, g1_fail_unresolved=0,
                          T_refined=0, corner_choice=[0, 0, 0])

    # ================================================================ weights
    def eps_hi(self, ia0, ia1, ib0, ib1e):
        """eps = (F(b) - F(a))/(2(b - a)) <= F'(a0)/2 and <= (max_[b0,b1] F - min_[a0,a1] F)/(2(b0 - a1))"""
        A, qe = self.A, self.qe
        e1 = up(A["Fp_hi"][ia0] * 0.5)
        Fmax = self.Fcell(ib0, np.maximum(ib1e, ib0 + 1))
        Fmin = np.minimum(A["F_lo"][ia0], A["F_lo"][ia1])
        sep = ib0 > ia1
        den = np.where(sep, dn(qe.tL[ib0] - qe.tH[ia1]), 1.0)
        e2 = np.where(sep & (den > 0), up(up(Fmax - Fmin) / (2 * den)), np.inf)       # 2*den is exact
        return np.minimum(e1, e2)

    def phip(self, e):
        """|phi'| = k eps^(k-1), upper bound for eps <= e (k = 3/2 or 2)"""
        e = np.maximum(e, 0.0)
        if self.kf == 1.5:
            return up(1.5 * up(np.sqrt(e)))
        if self.kf == 1.75:
            return up(1.75 * self.e34(e))
        return up(2.0 * e)

    @staticmethod
    def e34(e):
        """upper bound of e^(3/4) = sqrt(e) sqrt(sqrt(e)) (correctly rounded sqrt, rounded up after each op)"""
        s = up(np.sqrt(e))
        return up(s * up(np.sqrt(s)))

    def _T_level(self, ia, ib, li):
        """T bounds at phi level li, memoised per node pair (quadtree siblings share corners)"""
        cache = self._Tc.setdefault(li, {})
        keys = list(zip(ia.tolist(), ib.tolist()))
        miss = [i for i, kk in enumerate(keys) if kk not in cache]
        if miss:
            t_ = time.time()
            mi = np.array(miss, int)
            ul = list(dict.fromkeys(keys[i] for i in miss))
            ua = np.array([u[0] for u in ul], int)
            ub = np.array([u[1] for u in ul], int)
            a, b = self.qe.T_bounds(ua, ub, self.MT[li])
            for kk, x, y in zip(ul, a.tolist(), b.tolist()):
                cache[kk] = (x, y)
            self.stats["T_pairs"][li] += int(ua.size)
            self.stats["T_sec"][li] += time.time() - t_
        v = np.array([cache[kk] for kk in keys], float).reshape(-1, 2)
        return v[:, 0], v[:, 1]

    def T_up_pairs(self, ia, ib, need_precise=None):
        """upper bounds of T over boxes with upper corner (ia, ib) (also lower bounds at the same pair); refined to the
        finer phi levels where need_precise(T_lo, T_up) is True"""
        if not hasattr(self, "_Tc"):
            self._Tc = {}
        self.stats.setdefault("T_pairs", [0] * len(self.MT))
        self.stats.setdefault("T_sec", [0.0] * len(self.MT))
        ia, ib = np.asarray(ia).ravel(), np.asarray(ib).ravel()
        if ia.size == 0:
            return np.zeros(0), np.zeros(0), np.zeros(0, int)
        Tl, Tu = self._T_level(ia, ib, 0)
        lev = np.zeros(ia.shape, int)
        if need_precise is not None:
            for li in range(1, len(self.MT)):
                sel = np.where(need_precise(Tl, Tu))[0]
                if sel.size == 0:
                    break
                a, b = self._T_level(ia[sel], ib[sel], li)
                Tl[sel], Tu[sel] = np.maximum(Tl[sel], a), np.minimum(Tu[sel], b)
                lev[sel] = li
                self.stats["T_refined"] += int(sel.size)
        return Tl, Tu, lev

    def box_weights(self, S):
        """densities (per da db) of the parts a, c_n, tail and the n = 1 data for sub-boxes S (dict of index arrays)"""
        qe = self.qe
        tL, tH = qe.tL, qe.tH
        ia0, ia1, ib0, ib1 = S["ia0"], S["ia1"], S["ib0"], S["ib1"]
        ib1e = np.minimum(ib1, self.bbar[ia0])
        ib1e = np.maximum(ib1e, ib0)
        S["ib1e"] = ib1e
        eps = self.eps_hi(ia0, ia1, ib0, ib1e)
        empty = (eps <= 0) | (ib1e <= ib0) | (ib1e <= ia0)
        S["eps"] = eps
        bma = np.maximum(up(tH[ib1e] - tL[ia0]), 0.0)
        Qa = qe.Qa_up(ia0, ib0)
        Qb = qe.Qb_up(ia0, ib0)
        Wd0 = up(up(up(self.phip(eps) * bma) * up(Qa * Qb)) * 0.5)
        Wd0 = np.where(empty, 0.0, Wd0)
        # T: upper corner (a1, b1e); degenerate if b1e <= a1 (T <= pi/sqrt(q(b1e)), handled by T_bounds)
        T0lo = self.T0_lo

        def need(Tl, Tu):
            gapT = T0lo - Tu
            return (Tu - Tl > self.gap_tol * np.maximum(gapT, 0.0)) & (Tu > 0.5 * T0lo)
        Tl1, Tu1, lev = self.T_up_pairs(ia1, ib1e, need)
        Tup = np.minimum(Tu1, self.T0_hi)
        tau = np.minimum(up(Tup / self.T0_lo), 1.0)
        S["Tup"], S["Tup_raw"], S["tau"], S["Tlev"] = Tup, Tu1, tau, lev
        S["empty"] = empty
        S["Wa"] = up(Wd0 * up(Tup * 0.25))
        tau2 = up(tau * tau)
        base = up(up(Wd0 * up(Tup * tau2)) / self.FP2_lo)
        n2 = (self.ns ** 2).astype(float)
        S["Wn"] = up(base[:, None] / dn(n2[None, :] * dn(n2[None, :] - tau2[:, None])))
        S["Wt"] = up(up(Wd0 * Tup) * up(self.ctail / self.FP2_lo))
        # n = 1, G1:  T <= T~(a1, b1e) < T0_lo  =>  gap = 1 - T^2/T0^2 >= 1 - tau^2
        g1 = Tu1 < self.T0_lo
        gap = np.where(g1, dn(1.0 - tau2), 0.0)
        with np.errstate(divide="ignore"):
            S["Wb"] = np.where(empty, 0.0, np.where(g1 & (gap > 0), up(base / np.where(gap > 0, gap, 1.0)), np.inf))
        S["gap"] = gap
        S["Wd0"], S["bma"], S["Qa"], S["Qb"] = Wd0, bma, Qa, Qb
        S["corner"] = (tH[ia1] <= self.A_lo) & (ib0 >= self.iB0)
        S["corner_part"] = (tL[ia0] < self.A_lo) & (ib1 > self.iB0) & ~S["corner"]
        return S

    def corner_rows(self, S, sel):
        """part (b) on boxes inside the corner region: T0 - T >= c1 a + c2' eps (b - a) (paper Prop. 9.3(3) with
        beta(a) - b >= 2 eps (b - a) R/M).  Returns per-box Cb, the choice and the parameters of the a/b factors."""
        qe = self.qe
        tL, tH = qe.tL, qe.tH
        ia0, ia1, ib0, ib1e = S["ia0"][sel], S["ia1"][sel], S["ib0"][sel], S["ib1e"][sel]
        Tl0, _ = self._T_level(ia0, ib0, 0)
        Tup, tau = S["Tup"][sel], S["tau"][sel]
        eps = np.maximum(S["eps"][sel], 0.0)
        Cb = up(up(up(Tup * up(tau * tau)) * up(self.T0_hi * self.T0_hi)) * up(S["bma"][sel] * up(S["Qa"][sel] * S["Qb"][sel])))
        Cb = up(Cb / dn(2.0 * self.FP2_lo * dn(self.T0_lo + Tl0)))
        al = dn(self.c1 * tL[ia0])                                   # alpha = c1 a >= c1 a0
        be = dn(self.c2p * np.maximum(dn(tL[ib0] - tH[ia1]), 0.0))   # beta = c2' (b - a) >= c2' (b0 - a1)
        if not np.all(be > 0):
            raise ArithmeticError("corner box with b0 <= a1")
        da = np.maximum(up(tH[ia1] - tL[ia0]), 0.0)
        db = np.maximum(up(tH[ib1e] - tL[ib0]), 0.0)
        k = self.kf
        with np.errstate(divide="ignore", invalid="ignore"):
            if k == 1.5:
                se = up(np.sqrt(eps))
                estar = np.where(be > 0, dn(al / be), 0.0)                 # maximiser of e^(1/2)/(al + be e)
                f_edge = up(up(1.5 * se) / dn(al + dn(be * eps)))
                f_peak = up(0.75 / dn(np.sqrt(dn(al * be))))
                # f is increasing on [0, eps*]: sup = f(eps_hi) if eps_hi <= eps* (decided with a margin, since both
                # sides are rounded), otherwise the global maximum f(eps*) = (3/4)/sqrt(al be)
                fI = np.where(eps <= estar * (1 - 2.0 ** -40), f_edge, np.maximum(f_peak, f_edge))
                fI = np.where(al > 0, np.minimum(fI, np.maximum(f_peak, 0)), np.inf)
                gII = up(1.5 / dn(np.sqrt(dn(self.c1 * be))))              # int f_max da = gII (sqrt a1 - sqrt a0)
                GIII = up(up(2.0 * tH[ib1e] / self.absFpB0) * up(up(3.0 * se) / be))
            elif k == 1.75:
                # f = (7/4) e^(3/4)/(al + be e) increases on [0, e*], e* = 3 al/be, max f(e*) = (7/16)(3/be)^(3/4) al^(-1/4)
                e34 = self.e34(eps)
                estar = np.where(be > 0, dn(3.0 * dn(al / be)), 0.0)
                f_edge = up(up(1.75 * e34) / dn(al + dn(be * eps)))
                x = up(3.0 / be)
                f_peak = up(up(0.4375 * self.e34(x)) / dn(np.sqrt(dn(np.sqrt(al)))))
                fI = np.where(eps <= estar * (1 - 2.0 ** -40), f_edge, np.maximum(f_peak, f_edge))
                fI = np.where(al > 0, np.minimum(fI, np.maximum(f_peak, 0)), np.inf)
                gII = np.full(eps.shape, np.inf)                          # (II) not implemented for k = 7/4
                # (III): int_0^E (7/4) e^(3/4)/(be e) de = (7/3) E^(3/4)/be
                GIII = up(up(2.0 * tH[ib1e] / self.absFpB0) * up(up(up(7.0 * e34) / 3.0) / be))
            else:
                fI = np.minimum(up(2.0 * eps / dn(al + dn(be * eps))), up(2.0 / be))
                gII = np.full(eps.shape, np.inf)
                GIII = up(up(2.0 * tH[ib1e] / self.absFpB0) * up(2.0 * eps / be))
            totI = up(fI * up(da * db))
            totII = up(up(gII * up(self.rH[ia1] - self.rL[ia0])) * db)
            totII = np.where(ia0 == 0, np.inf, totII)
            totIII = up(da * GIII)
        choice = np.argmin(np.stack([totI, totII, totIII]), 0)
        for c in range(3):
            self.stats["corner_choice"][c] += int(np.sum(choice == c))
        return dict(Cb=Cb, choice=choice, fI=fI, gII=gII, GIII=GIII, tot=np.min(np.stack([totI, totII, totIII]), 0))

    # ================================================================ reach factors
    def reach(self, ia0, ia1, ib0, ib1e):
        """alpha(c) >= (min(r^2, a1) - a0)_+ / (r e_c(r)) sup over C_c (lower point), beta(c) for the upper point,
        alpha2_0 = sup over C_0 of (min(r^2,a1) - a0)_+ / r^2 (diagonal cell 0); see DESIGN.md Sect. 3"""
        qe = self.qe
        tL, tH = qe.tL, qe.tH
        a0l, a1h = tL[ia0][:, None], tH[ia1][:, None]
        b0l, b1h = tL[ib0][:, None], tH[ib1e][:, None]
        m = np.minimum(self.tc_hi[None, 1:], a1h)
        alpha = np.maximum(up(m - a0l), 0.0)                       # c >= 1 (index c): uses rho_{c+1}^2
        # cell 0: sup_{r <= rho_1} (min(r^2, a1) - a0)_+/r = (min(rho_1^2, a1) - a0)_+/min(rho_1, sqrt a1)
        rr = np.minimum(self.rc_lo[1], self.rL[ia1])[:, None]
        alpha0 = np.where(rr > 0, up(alpha[:, :1] / rr), 0.0)
        mm = np.minimum(self.tc_lo[1], tL[ia1])[:, None]
        alpha2 = np.where(mm > 0, np.minimum(up(alpha[:, :1] / mm), 1.0), 0.0)
        alpha = np.concatenate([alpha0, alpha[:, 1:]], 1)
        beta = np.maximum(up(b1h - np.maximum(self.tc_lo[None, :-1], b0l)), 0.0)
        beta[:, 0] = np.maximum(up(b1h[:, 0] - b0l[:, 0]), 0.0)
        return alpha, beta, alpha2[:, 0]

    # ================================================================ theta enclosures
    def theta(self, boxes, prof):
        """theta_lo, theta_hi on every kernel cell for the lattice boxes (DESIGN.md Sect. 2.4)"""
        qe = self.qe
        tL, tH = qe.tL, qe.tH
        M = self.nphi
        sl, sh = self.A["sig%d_lo" % M], self.A["sig%d_hi" % M]
        lo_i, hi_i = boxes["plo"], boxes["phi"]
        thL, tbU = prof["thL"][lo_i], prof["tbU"][hi_i]
        thU, tbL = prof["thU"][hi_i], prof["tbL"][lo_i]
        with np.errstate(divide="ignore", invalid="ignore"):
            tlo = dn(0.5 * thL[:, :M] / up(thL[:, :M] + tbU[:, :M]))
            thi = up(0.5 * thU[:, 1:] / dn(thU[:, 1:] + tbL[:, 1:]))
        tlo = np.clip(np.nan_to_num(tlo, nan=0.0), 0.0, 0.5)
        thi = np.clip(np.nan_to_num(thi, nan=0.5, posinf=0.5), 0.0, 0.5)
        tlo[:, 0] = 0.0
        thi[:, -1] = 0.5
        tlo = np.minimum.accumulate(tlo[:, ::-1], 1)[:, ::-1]     # suffix minimum (rigorous min over k >= kmin)
        thi = np.maximum.accumulate(thi, 1)                         # prefix maximum
        ia0, ia1, ib0, ib1 = boxes["ia0"], boxes["ia1"], boxes["ib0"], boxes["ib1"]
        nb, nr = ia0.size, self.nr
        # kmin(c): first phi-cell k with a1 + (b1 - a1) sigma_{k+1} >= rho_c^2
        x = dn(self.tc_lo[None, :-1] - tH[ia1][:, None])
        d1 = up(tH[ib1] - tL[ia1])[:, None]
        with np.errstate(divide="ignore", invalid="ignore"):
            thr = np.where((x > 0) & (ib1 > ia1)[:, None], dn(x / d1), -1.0)
        kmin = np.searchsorted(sh[1:M + 1], thr.ravel(), side="left").reshape(nb, nr)
        kmin = np.where(thr <= 0, 0, kmin)
        # kmax(c): last k with a0 + (b0 - a0) sigma_k <= rho_{c+1}^2
        y = up(self.tc_hi[None, 1:] - tL[ia0][:, None])
        d0 = dn(tL[ib0] - tH[ia0])[:, None]
        nondeg = (ib0 > ia0)[:, None] & (d0 > 0)
        with np.errstate(divide="ignore", invalid="ignore"):
            thr2 = np.where(nondeg, up(y / np.where(d0 > 0, d0, 1.0)), np.inf)
        kmax = np.searchsorted(sl[:M], np.where(np.isfinite(thr2), thr2, 2.0).ravel(), side="right").reshape(nb, nr) - 1
        kmax = np.where(y < 0, -1, np.minimum(kmax, M - 1))
        ok = kmin <= kmax
        kmn = np.clip(kmin, 0, M - 1)
        kmx = np.clip(kmax, 0, M - 1)
        th_lo = np.where(ok, np.take_along_axis(tlo, kmn, 1), 0.0)
        th_hi = np.where(ok, np.take_along_axis(thi, kmx, 1), 0.5)
        return th_lo, th_hi

    def sin_sup(self, lo, hi, n):
        """sup over theta in [lo, hi] of |sin(2 pi n theta)| from the Arb table |sin(pi m/K)|, m = 0..K"""
        K = self.K
        kl = np.floor(lo * (2 * K)).astype(np.int64)
        kh = np.ceil(hi * (2 * K)).astype(np.int64)
        xl, xh = n * kl, n * kh                     # sin(2 pi n theta) at theta = k/(2K) is sin(pi n k/K)
        half = K // 2
        # a peak (|sin| = 1) at x = K/2 + j K inside [xl, xh]?
        jlo = -((-(xl - half)) // K)                # ceil((xl - half)/K)
        jhi = (xh - half) // K
        peak = jlo <= jhi
        v = np.maximum(self.sinK[np.mod(xl, K)], self.sinK[np.mod(xh, K)])
        return np.where(peak, 1.0, v)

    def angular(self, th_lo, th_hi):
        """per (box, cell) angular factors: (a) u = theta_hi, v = 1 - 2 theta_lo, diag; (b) S1; (c) m_n"""
        ang = {}
        ang["a_u"] = th_hi
        ang["a_v"] = np.minimum(up(1.0 - 2.0 * th_lo), 1.0)
        g = np.maximum(up(th_lo * up(1.0 - 2.0 * th_lo)), up(th_hi * np.maximum(up(1.0 - 2.0 * th_hi), 0.0)))
        g = np.where((th_lo <= 0.25) & (th_hi >= 0.25), 0.125, g)
        ang["a_d"] = np.minimum(np.minimum(up(th_hi * ang["a_v"]), g), 0.125)
        ang["s1"] = self.sin_sup(th_lo, th_hi, 1)
        ang["m"] = np.stack([self.sin_sup(th_lo, th_hi, n) for n in self.ns], 0)
        return ang

    # ================================================================ one chunk of lattice columns
    def lattice_boxes(self, cols):
        Lat = self.Lat
        I, Jj = [], []
        for i in cols:
            for j in range(i, self.n_lat):
                I.append(i)
                Jj.append(j)
        I, Jj = np.array(I, int), np.array(Jj, int)
        B = dict(i=I, j=Jj, ia0=Lat[I], ia1=Lat[I + 1], ib0=Lat[Jj], ib1=Lat[Jj + 1])
        # quick domain filter on the whole box
        ib1e = np.maximum(np.minimum(B["ib1"], self.bbar[B["ia0"]]), B["ib0"])
        eps = self.eps_hi(B["ia0"], B["ia1"], B["ib0"], ib1e)
        keep = (eps > 0) & (ib1e > B["ib0"]) & (ib1e > B["ia0"])
        return {k: v[keep] for k, v in B.items()}

    def split_sub(self, B, w):
        """w x w sub-boxes of each lattice box (node index splits)"""
        out = {k: [] for k in ("ia0", "ia1", "ib0", "ib1", "parent")}
        for p in range(B["ia0"].size):
            a = np.unique(np.round(np.linspace(B["ia0"][p], B["ia1"][p], w + 1)).astype(int))
            b = np.unique(np.round(np.linspace(B["ib0"][p], B["ib1"][p], w + 1)).astype(int))
            for x0, x1 in zip(a[:-1], a[1:]):
                for y0, y1 in zip(b[:-1], b[1:]):
                    if y1 <= x0:
                        continue
                    out["ia0"].append(x0); out["ia1"].append(x1); out["ib0"].append(y0); out["ib1"].append(y1)
                    out["parent"].append(p)
        return {k: np.array(v, int) for k, v in out.items()}

    def _take(self, D, idx):
        n = D["ia0"].size
        return {k: v[idx] for k, v in D.items() if isinstance(v, np.ndarray) and v.shape[:1] == (n,)}

    def _children(self, D, sel):
        ch = {k: [] for k in ("ia0", "ia1", "ib0", "ib1", "parent", "sib")}
        for q in sel:
            a0, a1, b0, b1 = D["ia0"][q], D["ia1"][q], D["ib0"][q], D["ib1"][q]
            am = [a0, (a0 + a1) // 2, a1] if a1 - a0 >= 2 else [a0, a1]
            bm = [b0, (b0 + b1) // 2, b1] if b1 - b0 >= 2 else [b0, b1]
            for x0, x1 in zip(am[:-1], am[1:]):
                for y0, y1 in zip(bm[:-1], bm[1:]):
                    if y1 <= x0:
                        continue
                    ch["ia0"].append(x0); ch["ia1"].append(x1); ch["ib0"].append(y0); ch["ib1"].append(y1)
                    ch["parent"].append(D["parent"][q]); ch["sib"].append(q)
        return {k: np.array(v, int) for k, v in ch.items()}

    def _btot(self, D):
        """full-box total of the part (b) G1 bound (for refinement decisions only)"""
        qe = self.qe
        da = up(qe.tH[D["ia1"]] - qe.tL[D["ia0"]])
        db = up(qe.tH[D["ib1e"]] - qe.tL[D["ib0"]])
        t = np.where(np.isfinite(D["Wb"]), D["Wb"] * da * db, np.inf)
        return np.where(D["empty"], 0.0, t)

    def refine_b(self, S):
        """part (b) rows: G1 boxes with finite weight, and corner-region boxes (corner majorant).  Boxes that fail G1
        or straddle the corner region are split (quadtree in node indices); G1 boxes with gap < refine_gap are split
        when the children's total is below refine_gain times the parent's.  Returns [(kind, rows, corner_data)]."""
        rows = []
        cur = S
        for depth in range(self.refine_depth + 1):
            nb = cur["ia0"].size
            if nb == 0:
                break
            lv = self.stats.setdefault("refine_level_boxes", [])
            if len(lv) <= depth:
                lv.append(0)
            lv[depth] += int(nb)
            keep = ~cur["empty"]
            corner = cur["corner"] & keep
            must = keep & ~corner & ~np.isfinite(cur["Wb"])
            weak = keep & ~corner & ~must & (cur["gap"] < self.refine_gap)
            splittable = ((cur["ia1"] - cur["ia0"]) >= 2) | ((cur["ib1"] - cur["ib0"]) >= 2)
            cand = (must | weak) & splittable & (depth < self.refine_depth)
            unres = must & ~cand
            if unres.any():
                self.stats["g1_fail_unresolved"] += int(unres.sum())
                raise ArithmeticError("part (b): %d boxes fail G1 and cannot be split further" % int(unres.sum()))
            accept = must.copy()
            chw = None
            if cand.any():
                ch = self._children(cur, np.where(cand)[0])
                chw = self.box_weights({k: ch[k] for k in ("ia0", "ia1", "ib0", "ib1", "parent")})
                chw["sib"] = ch["sib"]
                wk = np.where(weak & cand)[0]
                if wk.size:
                    sums = np.zeros(nb)
                    np.add.at(sums, chw["sib"], self._btot(chw))
                    ptot = self._btot(cur)
                    accept[wk] = sums[wk] < self.refine_gain * ptot[wk]
            fin = keep & ~accept
            cs = np.where(fin & corner)[0]
            if cs.size:
                rows.append(("corner", self._take(cur, cs), self.corner_rows(cur, cs)))
            gs = np.where(fin & ~corner)[0]
            if gs.size:
                rows.append(("g1", self._take(cur, gs), None))
            if chw is None or not accept.any():
                break
            self.stats["refined"] += int(accept.sum())
            cur = self._take(chw, np.where(accept[chw["sib"]])[0])
        return rows

    def run_columns(self, cols, accum="blas"):
        t_c = time.time()
        qe = self.qe
        B = self.lattice_boxes(cols)
        nb = B["ia0"].size
        nr = self.nr
        out = dict(Ma=np.zeros((nr, nr)), Mb=np.zeros((nr, nr)), Mc=np.zeros((nr, nr)), Mt=np.zeros((nr, nr)),
                   da=np.zeros(nr), db=np.zeros(nr), dc=np.zeros(nr), dt=np.zeros(nr), nrows=0, nboxes=int(nb),
                   inf_rows=0)
        if nb == 0:
            return out
        self.stats["boxes"] += int(nb)
        # profiles at the lattice points used as lower and upper corners
        lo_pts = np.stack([B["ia0"], B["ib0"]], 1)
        hi_pts = np.stack([B["ia1"], B["ib1"]], 1)
        pts, inv = np.unique(np.concatenate([lo_pts, hi_pts]), axis=0, return_inverse=True)
        inv = inv.ravel()
        B["plo"], B["phi"] = inv[:nb], inv[nb:]
        thL, thU, tbL, tbU = qe.profiles(pts[:, 0], pts[:, 1], self.nphi)
        prof = dict(thL=thL, thU=thU, tbL=tbL, tbU=tbU)
        th_lo, th_hi = self.theta(B, prof)
        del prof, thL, thU, tbL, tbU
        ang = self.angular(th_lo, th_hi)
        B["th_lo"], B["th_hi"] = th_lo, th_hi
        t_th = time.time() - t_c
        # sub-boxes and weights
        S = self.split_sub(B, self.wsub)
        S = self.box_weights(S)
        ns = S["ia0"].size
        self.stats["subboxes"] += int(ns)
        alpha, beta, alpha2 = self.reach(S["ia0"], S["ia1"], S["ib0"], S["ib1e"])
        delta = alpha * beta
        delta[:, 0] = alpha2 * beta[:, 0]
        p = S["parent"]
        live = ~S["empty"]

        def acc(M, dvec, W, u, v, d):
            """M += sum_rows W u v^T (upper part used), dvec += sum_rows W d"""
            if not np.all(np.isfinite(W)):
                raise ArithmeticError("non-finite weight")
            Wu = up(W[:, None] * u)
            if accum == "blas":
                P = Wu.T @ v
            else:
                P = np.zeros((nr, nr))
                for s0 in range(0, Wu.shape[0], 256):
                    P += (Wu[s0:s0 + 256, :, None] * v[s0:s0 + 256, None, :]).sum(0)
            M[...] = up(M + ivl.inflate_up(P, Wu.shape[0] + 8))
            dvec[...] = up(dvec + ivl.inflate_up((up(W[:, None] * d)).sum(0), Wu.shape[0] + 8))

        Wa = np.where(live, S["Wa"], 0.0)
        acc(out["Ma"], out["da"], Wa, up(alpha * ang["a_u"][p]), up(beta * ang["a_v"][p]), up(delta * ang["a_d"][p]))
        Wt = np.where(live, S["Wt"], 0.0)
        acc(out["Mt"], out["dt"], Wt, alpha, beta, delta)
        for jn in range(len(self.ns)):
            Wn = np.where(live, S["Wn"][:, jn], 0.0)
            mm = ang["m"][jn][p]
            acc(out["Mc"], out["dc"], Wn, up(alpha * mm), up(beta * mm), up(delta * up(mm * mm)))
        t_w = time.time() - t_c - t_th
        # part (b) with refinement and corner majorant
        rows = self.refine_b(S)
        for kind, R, C in rows:
            if R["ia0"].size == 0:
                continue
            pp = R["parent"]
            s1 = ang["s1"][pp]
            al, bt, a2 = self.reach(R["ia0"], R["ia1"], R["ib0"], R["ib1e"])
            if kind == "g1":
                W = R["Wb"]
                self.stats["b_rows"] += int(W.size)
            else:
                W = C["Cb"]
                self.stats["corner_rows"] += int(W.size)
                ch = C["choice"]
                # (I): a-factor f_I (min(r^2,a1) - a0)_+ ; (II): g_II (min(r, rho_a1) - rho_a0)_+ ; (III): b-factor G_III
                tL, tH = qe.tL, qe.tH
                fI = np.where(ch == 0, C["fI"], 1.0)[:, None]
                al = np.where(ch[:, None] == 0, up(al * fI), al)
                a2 = np.where(ch == 0, up(a2 * fI[:, 0]), a2)
                if np.any(ch == 1):
                    r1 = self.rc_hi[1:]
                    mr = np.minimum(r1[None, :], self.rH[R["ia1"]][:, None])
                    aII = np.maximum(up(mr - self.rL[R["ia0"]][:, None]), 0.0)
                    rr = np.minimum(self.rc_lo[1], self.rL[R["ia1"]])
                    aII0 = np.where(rr > 0, up(aII[:, 0] / np.maximum(rr, 1e-300)), np.inf)
                    aII = np.concatenate([aII0[:, None], aII[:, 1:]], 1)
                    gII = np.where(np.isfinite(C["gII"]), C["gII"], 0.0)[:, None]
                    al = np.where(ch[:, None] == 1, up(aII * gII), al)
                    # diagonal cell 0 for (II): sup_{r <= rho_1} (min(r, rho_a1) - rho_a0)_+ / r^2
                    ra0 = self.rL[R["ia0"]]
                    m_ = np.minimum(self.rc_lo[1], self.rL[R["ia1"]])
                    mh = np.minimum(self.rc_hi[1], self.rH[R["ia1"]])
                    with np.errstate(divide="ignore", invalid="ignore"):
                        # g(r) = (r - c)/r^2 has global max 1/(4c) at r = 2c and increases on (c, 2c]: sup over
                        # (0, m] is g(m) <= (m_hi - c_lo)/m_lo^2 when m_hi <= 2 c_lo, and 1/(4c) always
                        v_peak = np.where(ra0 > 0, up(0.25 / ra0), np.inf)
                        v_end = np.where(m_ > 0, up(np.maximum(up(mh - ra0), 0.0) / dn(m_ * m_)), np.inf)
                    a2II = np.where(mh <= 2 * ra0, np.minimum(v_peak, np.maximum(v_end, 0.0)), v_peak)
                    a2II = np.where(np.maximum(up(self.rH[R["ia1"]]), 0) <= ra0, 0.0, a2II)
                    a2 = np.where(ch == 1, up(a2II * gII[:, 0]), a2)
                if np.any(ch == 2):
                    reachb = (dn(self.tc_lo[None, :-1]) < tH[R["ib1e"]][:, None]).astype(float)
                    bt = np.where(ch[:, None] == 2, up(reachb * C["GIII"][:, None]), bt)
            dl = up(al * bt)
            dl[:, 0] = up(a2 * bt[:, 0])
            if not np.all(np.isfinite(W)):
                out["inf_rows"] += int(np.sum(~np.isfinite(W)))
                W = np.where(np.isfinite(W), W, 0.0)
                raise ArithmeticError("part (b): unresolved box (infinite weight)")
            acc(out["Mb"], out["db"], W, up(al * s1), up(bt * s1), up(dl * up(s1 * s1)))
        out["nrows"] = int(ns)
        self.log("cols %d-%d: %d boxes, %d sub-boxes, theta %.0fs, weights %.0fs, total %.0fs (elapsed %.0fs)" % (
            cols[0], cols[-1], nb, ns, t_th, t_w, time.time() - t_c, time.time() - self.t0))
        return out


# ==================================================================== final bound
def matvec_up(A, v):
    """upper bound of A v for non-negative float A, v: every product and every partial sum rounded upward (no BLAS,
    no summation-order model; only correctly rounded * and + followed by nextafter)"""
    s = np.zeros(A.shape[0])
    for j in range(A.shape[1]):
        s = up(s + up(A[:, j] * v[j]))
    return s


def collatz_bound(A):
    """rigorous upper bound of lambda_max(S) for every symmetric S with 0 <= S <= A entrywise (A: float upper bounds,
    not necessarily symmetric).  eigh and the power steps only propose v > 0.  For v > 0, (S v)_i <= (A v)_i <=
    matvec_up(A, v)_i, and Collatz-Wielandt for S >= 0 gives lambda_max(S) = rho(S) <= max_i (S v)_i / v_i."""
    A = np.asarray(A, float)
    w, V = np.linalg.eigh(A)
    v = np.abs(V[:, -1])
    v = np.maximum(v, 1e-12 * v.max())
    for _ in range(3):                      # a few power steps sharpen the vector
        v2 = A @ v
        v = np.maximum(v2 / v2.max(), 1e-12)
    ratio = up(matvec_up(A, v) / v)
    return float(np.max(ratio)), float(w[-1])


def finalize(K, parts):
    nr = K.nr
    tot = {k: np.zeros((nr, nr)) for k in ("Ma", "Mb", "Mc", "Mt")}
    dg = {k: np.zeros(nr) for k in ("da", "db", "dc", "dt")}
    for P in parts:
        for k in tot:
            tot[k] = up(tot[k] + P[k])
        for k in dg:
            dg[k] = up(dg[k] + P[k])
    iu = np.triu_indices(nr, 1)

    def sym(M, d):
        U = np.zeros((nr, nr))
        U[iu] = M[iu]
        U = U + U.T
        U[np.diag_indices(nr)] = d
        return up(K.C32 * U)
    Ua, Ub, Uc, Ut = sym(tot["Ma"], dg["da"]), sym(tot["Mb"], dg["db"]), sym(tot["Mc"], dg["dc"]), sym(tot["Mt"], dg["dt"])
    Uab = up(Ua + Ub)
    Uct = up(Uc + Ut)
    Uall = up(Uab + Uct)
    D = K.D
    # A_ij = up(up(D_i U_ij) D_j) >= D_i U_ij D_j = S_ij (exact, symmetric since U is); A itself may be slightly
    # asymmetric (rounding order), which collatz_bound allows: it bounds lambda_max(S) through 0 <= S <= A
    scale = lambda U: up(up(D[:, None] * U) * D[None, :])  # noqa: E731
    Aall, Aab, Act = scale(Uall), scale(Uab), scale(Uct)
    lam_all, ev_all = collatz_bound(Aall)
    lam_ab, ev_ab = collatz_bound(Aab)
    lam_ct, _ = collatz_bound(Act)
    one = np.ones(nr)
    fro_ct = float(up(np.sqrt(matvec_up(matvec_up(up(Act * Act), one)[None, :], one)[0])))   # >= ||S_ct||_F
    res = dict(bound_combined=lam_all, bound_ab_plus_HSct=float(up(lam_ab + fro_ct)),
               bound_ab_plus_opct=float(up(lam_ab + lam_ct)), lam_ab=lam_ab, HS_ct=fro_ct, op_ct=lam_ct,
               float_eig_combined=ev_all, float_eig_ab=ev_ab)
    res["bound"] = min(res["bound_combined"], res["bound_ab_plus_HSct"], res["bound_ab_plus_opct"])
    # diagnostics: op norms of each part alone (float eigenvalues, not rigorous)
    for nm, U in (("a", Ua), ("b", Ub), ("c", Uc), ("t", Ut)):
        res["float_eig_part_" + nm] = float(np.linalg.eigvalsh(scale(U))[-1])
    return res, dict(Ua=Ua, Ub=Ub, Uc=Uc, Ut=Ut, D=D, E=K.E, rc_lo=K.rc_lo, rc_hi=K.rc_hi)
