"""Vectorised rigorous bounds of the hat averages Q_{a,b}(s), the phase functions t(phi), tbar(phi) and the period
T~(a, b) at node pairs (a, b) = (t_ia, t_ib) of the steady-state grid (DESIGN.md Sect. 2.2-2.3).

Q_{a,b}(s) = 2/(b-a) [left(s)/(s-a) + right(s)/(b-s)],  left(s) = int_a^s (t-a) q,  right(s) = int_s^b (b-t) q.
q is replaced by the piecewise-linear bounding functions q_L <= q <= q_U of arbprep.py; full cells use the exact prefix
integrals (P0, P1), the partial cell containing s uses the closed-form integral of the linear piece.  The upper value
integrates q_U over a superset of each region and the lower value q_L over a subset (cell choice below).  The partial
width is capped at the lower cell-width bound dL[c], so the upper value adds, per side, the pad q(0) (b-a)_hi up(dH-dL)[c]
of the selected cell c >= the integral of (t-a) q (or (b-t) q) over the true width minus dL (DESIGN.md Sect. 10.4).
Q is then intersected with q(b) <= Q <= q(a).
Monotonicity used (paper Lemma 4.2(ii)): Q_{a,b}(a + sigma (b-a)) is non-increasing in sigma, so with float bounds
sigma_lo <= sigma_m <= sigma_hi of the node sigma_m = sin^2(m pi/(2M)):  Q(sigma_m) <= Q(sigma_lo), >= Q(sigma_hi).
"""
import numpy as np

import ivl
from ivl import up, dn


class QE:
    def __init__(self, A, meta):
        self.A, self.meta = A, meta
        self.tL, self.tH = A["t_lo"], A["t_hi"]
        self.n = len(self.tL) - 1
        self.dL = np.maximum(dn(self.tL[1:] - self.tH[:-1]), 0.0)      # cell widths
        self.dH = up(self.tH[1:] - self.tL[:-1])
        self.dD = up(self.dH - self.dL)                                  # >= true width - dL (true width <= dH)
        self.U_hi = A["U_hi"]
        self.qn_lo = A["qn_lo"]
        self.q0 = float(self.U_hi[0])                                    # global max of q (q non-increasing)
        self.X = {}
        for X in "UL":
            self.X[X] = {nm: (A[nm + X + "_lo"], A[nm + X + "_hi"]) for nm in ("Al", "Ar", "B", "P0", "P1")}

    # ------------------------------------------------------------ partial-cell integrals
    @staticmethod
    def _lin_left(Al, B, w, d, upper):
        """int_{t_c}^{t_c + d} (t - a) q_X dt = w (Al d - B d^2/2) + (Al d^2/2 - B d^3/3), w = t_c - a >= 0"""
        if upper:
            Alh, Bl, wh, dh = Al[1], B[0], w[1], d[1]
            dl = d[0]
            I0 = up(up(Alh * dh) - dn(dn(Bl * dn(dl * dl)) * 0.5))
            J1 = up(up(up(Alh * up(dh * dh)) * 0.5) - dn(dn(Bl * dn(dl * dn(dl * dl))) / 3.0))
            return up(up(wh * np.maximum(I0, 0.0)) + np.maximum(J1, 0.0))
        All, Bh, wl, dl = Al[0], B[1], w[0], d[0]
        dh = d[1]
        I0 = np.maximum(dn(dn(All * dl) - up(up(Bh * up(dh * dh)) * 0.5)), 0.0)
        J1 = np.maximum(dn(dn(dn(All * dn(dl * dl)) * 0.5) - up(up(Bh * up(dh * up(dh * dh))) / 3.0)), 0.0)
        return np.maximum(dn(dn(wl * I0) + J1), 0.0)

    @staticmethod
    def _lin_right(Ar, B, w, e, upper):
        """int_{t_{c+1} - e}^{t_{c+1}} (b - t) q_X dt = w (Ar e + B e^2/2) + (Ar e^2/2 + B e^3/3), w = b - t_{c+1}"""
        if upper:
            Ar_, B_, w_, e_ = Ar[1], B[1], w[1], e[1]
            r = up
        else:
            Ar_, B_, w_, e_ = Ar[0], B[0], w[0], e[0]
            r = dn
        e2 = r(e_ * e_)
        I0 = r(r(Ar_ * e_) + r(r(B_ * e2) * 0.5))
        J1 = r(r(r(Ar_ * e2) * 0.5) + r(r(B_ * r(e2 * e_)) / 3.0))
        return r(r(w_ * I0) + J1)

    def _pre_left(self, X, ia, c, upper):
        """sum over full cells ia..c-1 of int (t - a) q_X = (P1[c]-P1[ia]) - a (P0[c]-P0[ia]); 0 if c == ia"""
        P0, P1 = self.X[X]["P0"], self.X[X]["P1"]
        if upper:
            d1 = up(P1[1][c] - P1[0][ia])
            d0 = np.maximum(dn(P0[0][c] - P0[1][ia]), 0.0)
            v = up(d1 - dn(self.tL[ia] * d0))
        else:
            d1 = dn(P1[0][c] - P1[1][ia])
            d0 = up(P0[1][c] - P0[0][ia])
            v = dn(d1 - up(self.tH[ia] * d0))
        return np.where(c > ia, np.maximum(v, 0.0), 0.0)

    def _pre_right(self, X, ib, c1, upper):
        """sum over full cells c1..ib-1 of int (b - t) q_X = b (P0[ib]-P0[c1]) - (P1[ib]-P1[c1]); 0 if c1 == ib"""
        P0, P1 = self.X[X]["P0"], self.X[X]["P1"]
        if upper:
            d0 = up(P0[1][ib] - P0[0][c1])
            d1 = np.maximum(dn(P1[0][ib] - P1[1][c1]), 0.0)
            v = up(up(self.tH[ib] * d0) - d1)
        else:
            d0 = np.maximum(dn(P0[0][ib] - P0[1][c1]), 0.0)
            d1 = up(P1[1][ib] - P1[0][c1])
            v = dn(dn(self.tL[ib] * d0) - d1)
        return np.where(ib > c1, np.maximum(v, 0.0), 0.0)

    # ------------------------------------------------------------ Q at (ia, ib, sigma)
    def Q(self, ia, ib, sig, upper):
        """upper (q_U) or lower (q_L) bound of Q_{a,b}(a + sig (b - a)) at the exact float sig in [0, 1];
        ia, ib, sig broadcast; requires ib > ia (degenerate pairs are handled by the callers)"""
        ia, ib, sig = np.broadcast_arrays(np.asarray(ia), np.asarray(ib), np.asarray(sig, float))
        X = "U" if upper else "L"
        tL, tH = self.tL, self.tH
        a_lo, a_hi, b_lo, b_hi = tL[ia], tH[ia], tL[ib], tH[ib]
        d_lo = np.maximum(dn(b_lo - a_hi), 0.0)
        d_hi = up(b_hi - a_lo)
        om = 1.0 - sig                                     # exact for sig in [0, 1] (Sterbenz / exact ops on [1/2, 1])
        om_lo, om_hi = dn(om), up(om)
        om_lo = np.where(sig == 0, 1.0, np.maximum(om_lo, 0.0))
        om_hi = np.where(sig == 0, 1.0, np.where(sig == 1, 0.0, om_hi))
        da = (dn(sig * d_lo), up(sig * d_hi))              # s - a
        eb = (dn(om_lo * d_lo), up(om_hi * d_hi))          # b - s
        s_lo = dn(a_lo + da[0])
        s_hi = up(a_hi + da[1])
        Xd = self.X[X]
        Al, Ar, B = Xd["Al"], Xd["Ar"], Xd["B"]
        n = self.n
        if upper:
            # left over a superset of [a, s]: cell from s_hi via tL;  right over a superset of [s, b]: cell from s_lo via tH
            cl = np.clip(np.searchsorted(tL, s_hi, side="right") - 1, ia, ib - 1)
            cr = np.clip(np.searchsorted(tH, s_lo, side="right") - 1, ia, ib - 1)
        else:
            # left over a subset: cell from s_lo via tH;  right over a subset: cell from s_hi via tL
            cl = np.clip(np.searchsorted(tH, s_lo, side="right") - 1, ia, ib - 1)
            cr = np.clip(np.searchsorted(tL, s_hi, side="right") - 1, ia, ib - 1)
        cl = np.clip(cl, 0, n - 1)
        cr = np.clip(cr, 0, n - 1)
        # ---- left
        dlt = (np.maximum(dn(s_lo - tH[cl]), 0.0), up(s_hi - tL[cl]))
        dlt = (np.where(cl == ia, da[0], dlt[0]), np.where(cl == ia, da[1], dlt[1]))
        wl = (np.maximum(dn(tL[cl] - a_hi), 0.0), np.maximum(up(tH[cl] - a_lo), 0.0))
        wl = (np.where(cl == ia, 0.0, wl[0]), np.where(cl == ia, 0.0, wl[1]))
        dlt = (np.minimum(dlt[0], self.dL[cl]), np.minimum(dlt[1], self.dL[cl]))
        Alc, Bc = (Al[0][cl], Al[1][cl]), (B[0][cl], B[1][cl])
        left = self._lin_left(Alc, Bc, wl, dlt, upper)
        left = (up(left + self._pre_left(X, ia, cl, True)) if upper else dn(left + self._pre_left(X, ia, cl, False)))
        # ---- right
        c1 = cr + 1
        e = (np.maximum(dn(tL[c1] - s_hi), 0.0), np.maximum(up(tH[c1] - s_lo), 0.0))
        e = (np.where(c1 == ib, eb[0], e[0]), np.where(c1 == ib, eb[1], e[1]))
        wr = (np.maximum(dn(b_lo - tH[c1]), 0.0), np.maximum(up(b_hi - tL[c1]), 0.0))
        wr = (np.where(c1 == ib, 0.0, wr[0]), np.where(c1 == ib, 0.0, wr[1]))
        e = (np.minimum(e[0], self.dL[cr]), np.minimum(e[1], self.dL[cr]))
        Arc, Bc = (Ar[0][cr], Ar[1][cr]), (B[0][cr], B[1][cr])
        right = self._lin_right(Arc, Bc, wr, e, upper)
        right = (up(right + self._pre_right(X, ib, c1, True)) if upper else dn(right + self._pre_right(X, ib, c1, False)))
        if upper:
            qd = up(self.q0 * d_hi)                        # q(0) (b - a) >= the integrand on the uncovered piece
            left, right = up(left + up(qd * self.dD[cl])), up(right + up(qd * self.dD[cr]))
            with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
                tl = np.where(sig == 0, 0.0, up(left / da[0]))
                tr = np.where(sig == 1, 0.0, up(right / eb[0]))
                q = up(up(2.0 * up(tl + tr)) / d_lo)
            q = np.where(np.isfinite(q), q, np.inf)
            return np.minimum(q, self.U_hi[ia])
        with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
            tl = np.where(sig == 0, 0.0, dn(left / da[1]))
            tr = np.where(sig == 1, 0.0, dn(right / eb[1]))
            q = dn(dn(2.0 * dn(tl + tr)) / d_hi)
        q = np.where(np.isfinite(q), q, 0.0)
        return np.maximum(q, self.qn_lo[ib])

    # ------------------------------------------------------------ Q at sigma = 0, 1 (Q(a), Q(b)) with degenerate handling
    def Qa_up(self, ia, ib):
        ia, ib = np.broadcast_arrays(np.asarray(ia), np.asarray(ib))
        ok = ib > ia
        v = np.full(ia.shape, np.inf)
        if ok.any():
            v[ok] = self.Q(ia[ok], ib[ok], 0.0, True)
        return np.where(ok, v, self.U_hi[ia])

    def Qb_up(self, ia, ib):
        ia, ib = np.broadcast_arrays(np.asarray(ia), np.asarray(ib))
        ok = ib > ia
        v = np.full(ia.shape, np.inf)
        if ok.any():
            v[ok] = self.Q(ia[ok], ib[ok], 1.0, True)
        return np.where(ok, v, self.U_hi[ia])

    # ------------------------------------------------------------ phase profiles at node pairs
    def terms(self, ia, ib, M, chunk=None):
        """lower terms tl_m <= (1/2) int_{phi_m}^{phi_{m+1}} Q^-1/2 and upper terms tu_m, m = 0..M-1, for all pairs;
        degenerate pairs (ib <= ia) get the circular-orbit bounds Q <= q(a), Q >= q(b)"""
        A = self.A
        s_lo, s_hi = A["sig%d_lo" % M], A["sig%d_hi" % M]
        dph = A["dphi%d" % M]
        ia, ib = np.asarray(ia).ravel(), np.asarray(ib).ravel()
        P = ia.size
        tl = np.empty((P, M))
        tu = np.empty((P, M))
        chunk = chunk or max(1, 2 ** 20 // M)
        for s in range(0, P, chunk):
            a_, b_ = ia[s:s + chunk, None], ib[s:s + chunk, None]
            ok = (b_ > a_)[:, 0]
            Qu = np.empty((a_.shape[0], M))
            Ql = np.empty((a_.shape[0], M))
            if ok.any():
                Qu[ok] = self.Q(a_[ok], b_[ok], s_lo[None, :M], True)
                Ql[ok] = self.Q(a_[ok], b_[ok], s_hi[None, 1:], False)
            if (~ok).any():
                Qu[~ok] = self.U_hi[a_[~ok]]
                Ql[~ok] = self.qn_lo[b_[~ok]]
            tl[s:s + chunk] = dn(dph[0] * 0.5 / up(np.sqrt(Qu)))
            with np.errstate(divide="ignore"):
                tu[s:s + chunk] = up(dph[1] * 0.5 / dn(np.sqrt(Ql)))
        return tl, tu

    def profiles(self, ia, ib, M):
        """that, tbar lower/upper bounds at the M+1 phi-nodes: (thL, thU, tbL, tbU), each (P, M+1)"""
        tl, tu = self.terms(ia, ib, M)
        m = M + 4
        z = np.zeros((tl.shape[0], 1))
        thL = ivl.inflate_dn(np.concatenate([z, np.cumsum(tl, 1)], 1), m)
        thU = ivl.inflate_up(np.concatenate([z, np.cumsum(tu, 1)], 1), m)
        tbL = ivl.inflate_dn(np.concatenate([np.cumsum(tl[:, ::-1], 1)[:, ::-1], z], 1), m)
        tbU = ivl.inflate_up(np.concatenate([np.cumsum(tu[:, ::-1], 1)[:, ::-1], z], 1), m)
        thL[:, 0] = 0.0
        tbL[:, -1] = 0.0
        thU[:, 0] = 0.0
        tbU[:, -1] = 0.0
        return thL, thU, tbL, tbU

    def T_bounds(self, ia, ib, M):
        """T~(t_ia, t_ib) in [T_lo, T_up]; degenerate pairs give the bounds of pi/sqrt(q) on [a, b]"""
        tl, tu = self.terms(ia, ib, M)
        m = M + 4
        return ivl.inflate_dn(2.0 * tl.sum(1), m), ivl.inflate_up(2.0 * tu.sum(1), m)
