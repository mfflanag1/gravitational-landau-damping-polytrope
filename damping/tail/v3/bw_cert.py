"""Box data and Lemma W / LB / O / P / CE+ infrastructure for damping/tail/v3/ (S9 + S10 release).

Every arithmetic operation uses directed rounding (ivl up/dn via tail_ops), directed pairwise tree sums
(`sum_dir` / `matvec_dir`, zero BLAS, zero `2^-40` allowances), and pinned reviewed read-only dependencies
from `damping/cert/` (v3/v4), `damping/embedded_cert/v6/`, and `damping/tail/v3/` (SHA-256 verified at import time).

Structure:
  BoxData    lattice boxes B = [a0, a1] x [b0, b1e] (exact Arb node values), with T-, L-, eps-ranges, |phi'|,
             c_E = max(CE, CE-d, CE+) (Lemma CE+), Q0/Q1 lower bounds, |q'|-oscillation bounds o_a, o_b (Lemma O),
             |q'| bounds (Lemma P), and certified budget psi_B (Lemma Q', reviewed Lemma M envelope M-hat);
  BWCert     base class holding u-grid, v-grid, h_Lambda, and piece helpers used by bwp_cert.WPCert.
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
import tail_ops  # noqa: E402
from tail_ops import (  # noqa: E402
    ROOT, INF, PINNED_SRCS, sha, log, up, dn, fup, fdn,
    sq_up, sq_dn, pow32_dn, pow32_up, p34_up, p14_up, exp_up, logp_up,
    I_up, I_rem, sum_dir, matvec_dir, strip_cert, cE_diag,
    SQRT2_UP, E34_LO, ONE_THIRD_UP,
)

SRC = PINNED_SRCS + [os.path.abspath(__file__)]


def make_lattice(K, n_lat, grade):
    """Build exact strictly increasing Arb node index lattice Lat with Lat[0] == 0 and Lat[-1] == surf_hi.

    grade == 1.0 : uniform step-1 lattice K.Lat;
    grade == 0.0 : hybrid lattice (uniform K.Lat plus geometric indices round(2^(j/2)) below K.Lat[2]);
    grade == -2.0: smooth core-graded lattice: w(u) = 0.22 u + 0.78 u^2.6 on [0, 1] plus geometric indices below first node;
    grade > 0    : power-graded lattice Jn * (i / n_lat)^grade.
    """
    Jn = int(K.meta["surf_hi"])
    if grade == 1.0:
        Lat = np.array(K.Lat, dtype=int)
    elif grade == 0.0:
        Lat0 = np.array(K.Lat, dtype=int)
        geo, j = [], 0
        while round(2.0 ** (j / 2.0)) < Lat0[2]:
            geo.append(int(round(2.0 ** (j / 2.0))))
            j += 1
        Lat = np.unique(np.concatenate((Lat0, np.array(geo, dtype=int))))
    elif grade == -2.0:
        u = np.arange(n_lat + 1, dtype=float) / float(n_lat)
        w = 0.22 * u + 0.78 * (u ** 2.6)
        base = np.round(Jn * w).astype(int)
        base[0] = 0
        base[-1] = Jn
        first_pos = int(base[base > 0][0])
        geo, j = [0], 0
        while round(2.0 ** (j / 2.0)) < first_pos:
            geo.append(int(round(2.0 ** (j / 2.0))))
            j += 1
        Lat = np.unique(np.clip(np.concatenate((base, np.array(geo, dtype=int))), 0, Jn))
    else:
        Lat = np.unique(np.round(Jn * (np.arange(n_lat + 1) / float(n_lat)) ** grade).astype(int))
    # Exact integer coverage invariants
    if not (Lat.size >= 2 and Lat[0] == 0 and Lat[-1] == Jn and np.all(np.diff(Lat) > 0)):
        raise ValueError("invalid lattice Lat: must strictly span [0, %d]" % Jn)
    return Lat


def _exact_hat_density(s, x):
    """Exact Fraction value of the hat density of mode s in [0, 1] at x in [0, 1]."""
    if s == 0:
        return 2 * (1 - x)
    if s == 1:
        return 2 * x
    return (2 * x / s) if x <= s else (2 * (1 - x) / (1 - s))


class BoxData:
    """Lattice boxes with all lambda-independent rigorous data (TAIL2_V2.md Sect. 1, 7)."""

    def __init__(self, n_lat=64, nr=32, Tlevel=1, ntau=128, psi_max=50.0, mhat_path=None,
                 grade=-2.0, Mosc=32, use_cE_plus=True):
        t0 = time.time()
        # Step-2 v6 Strip builds pinned Step-1 v3 Kernel; nr only affects unused kernel r-grid
        self.ST = ST = strip_cert.Strip(n_lat=max(int(n_lat), 16), nr=max(int(nr), 16))
        K = self.K = ST.K
        qe = self.qe = K.qe
        A = self.A = K.A
        meta = self.meta = K.meta
        tL, tH = qe.tL, qe.tH
        self.T0_hi, self.T0_lo = K.T0_hi, K.T0_lo
        self.pi_lo, self.pi_hi = meta["pi_lo"], meta["pi_hi"]
        self.grade = float(grade)
        self.Lat = Lat = make_lattice(K, int(n_lat), float(grade))
        I, Jj = np.triu_indices(Lat.size - 1)
        B = dict(ia0=Lat[I], ia1=Lat[I + 1], ib0=Lat[Jj], ib1=Lat[Jj + 1])
        ib1e_ = np.maximum(np.minimum(B["ib1"], K.bbar[B["ia0"]]), B["ib0"])
        eps_ = K.eps_hi(B["ia0"], B["ia1"], B["ib0"], ib1e_)
        keep = (eps_ > 0) & (ib1e_ > B["ib0"]) & (ib1e_ > B["ia0"])
        B = {k: v[keep] for k, v in B.items()}
        S = K.box_weights({k: B[k] for k in ("ia0", "ia1", "ib0", "ib1")} | {"parent": np.arange(B["ia0"].size)})
        live = ~S["empty"]
        S = {k: v[live] for k, v in S.items() if isinstance(v, np.ndarray) and v.shape[:1] == live.shape}
        ia0, ia1, ib0, ib1e = S["ia0"], S["ia1"], S["ib0"], S["ib1e"]
        nb = ia0.size
        self.nb = nb
        self.a0 = np.maximum(tL[ia0], 0.0)
        self.a1 = tH[ia1]
        self.b0 = np.maximum(tL[ib0], 0.0)
        self.b1 = tH[ib1e]
        # T range: lower at (a0, b0), upper at (a1, b1e) (T~ non-decreasing in a, b)
        Tl, _ = K._T_level(ia0, ib0, Tlevel)
        _, Tu = K._T_level(ia1, ib1e, Tlevel)
        self.Tlo = np.maximum(Tl, 0.0)
        self.Tup = np.minimum(np.minimum(Tu, S["Tup"]), self.T0_hi)
        # L range (F concave => L(a, b) non-decreasing in a and b)
        self.Llo, _ = self._Lrange(ia0, ib0)
        _, self.Lhi = self._Lrange(ia1, ib1e)
        # TAIL2 Lemma R': L(a, b) >= a b q(b) (|(F/s)'| >= q(s))
        self.Llo = np.maximum(self.Llo, dn(dn(self.a0 * np.maximum(self.a0, self.b0)) * A["qn_lo"][ib1e]))
        # eps range
        self.eps_hi = S["eps"]
        self.eps_lo = self._eps(ia1, ib1e)
        # eps = (F(b) - F(a))/(2(b - a)) >= F'(b)/2 >= (right chord slope at b)/2 (F concave)
        n_ = qe.n
        kk = np.minimum(ib1e + 64, n_)
        with np.errstate(divide="ignore", invalid="ignore"):
            ch_num = dn(A["F_lo"][kk] - A["F_hi"][ib1e])
            ch_den = up(tH[kk] - tL[ib1e])
            ch = np.where((kk > ib1e) & (ch_den > 0), dn(ch_num / np.where(ch_den > 0, ch_den, 1.0)), 0.0)
        self.eps_lo = np.maximum(self.eps_lo, np.maximum(dn(0.5 * ch), 0.0))
        self.phip = K.phip(self.eps_hi)
        # delta = b - a range
        self.diag = ib0 <= ia1
        self.dlo = np.where(self.diag, 0.0, np.maximum(dn(self.b0 - self.a1), 0.0))
        self.dhi = up(self.b1 - self.a0)
        # Q lower bounds at sigma = 0, 1 on the box (at upper corner), Q(a) upper (at lower corner)
        Q0lo = np.empty(nb)
        Q1lo = np.empty(nb)
        ok = ib1e > ia1
        if ok.any():
            Q0lo[ok] = qe.Q(ia1[ok], ib1e[ok], 0.0, False)
            Q1lo[ok] = qe.Q(ia1[ok], ib1e[ok], 1.0, False)
        if (~ok).any():
            Q0lo[~ok] = A["qn_lo"][ib1e[~ok]]
            Q1lo[~ok] = A["qn_lo"][ib1e[~ok]]
        self.Q0lo = np.maximum(Q0lo, A["qn_lo"][ib1e])
        self.Q1lo = np.maximum(Q1lo, A["qn_lo"][ib1e])
        self.Q0hi = qe.Qa_up(ia0, ib0)
        # |q'| bounds per steady-state cell (TAIL2 Lemma P): upper by left chords, q1max = (5/16) pi^6 on cell 0
        n = qe.n
        p6 = self.pi_hi
        for _ in range(5):
            p6 = up(p6 * self.pi_hi)
        self.q1max = up(up(5.0 * p6) / 16.0)
        q1up = np.full(n, self.q1max)
        cidx = np.arange(1, n)
        for kstep in (1, 2, 4, 8, 16, 32, 64, 128):
            okc = cidx - kstep >= 0
            ci = cidx[okc]
            cl_idx = ci - kstep
            num = up(A["U_hi"][cl_idx] - A["qn_lo"][ci])
            den = dn(tL[ci] - tH[cl_idx])
            with np.errstate(divide="ignore", invalid="ignore"):
                v = np.where(den > 0, up(np.maximum(num, 0.0) / np.where(den > 0, den, 1.0)), INF)
            q1up[ci] = np.minimum(q1up[ci], v)
        self.q1up = q1up
        self.q1lo = np.maximum(A["BL_lo"], 0.0)
        self.idx = S
        # c_E: max(Lemma CE (v6), Lemma CE-d (v6), Lemma CE+ (directed pairwise sums))
        cE = np.zeros(nb)
        ST.S = {"ia0": ia0, "ib0": ib0, "ia1": ia1, "ib1e": ib1e}
        nd = np.where(~self.diag)[0]
        for s in range(0, nd.size, 4096):
            idx = nd[s:s + 4096]
            cE[idx] = ST.cE_boxes(idx)
        cE = np.maximum(cE, cE_diag(K, ia0, ib1e))
        if use_cE_plus:
            cE = np.maximum(cE, self._cE_plus())
        if not np.all(np.isfinite(cE) & (cE > 0.0)):
            raise ArithmeticError("non-finite or non-positive cE in BoxData")
        self.cE = cE
        # Lemma O oscillation bounds o_a, o_b (directed pairwise sums, zero BLAS)
        self._osc(ntau, M=Mosc)
        # Budget psi_B (Lemma Q' with v3 S9-pinned certified envelope M-hat of TAIL.md Lemma M)
        mp = mhat_path or os.path.join(HERE, "records", "records_supm_Ny400_Nv800_M16384_Mhat.npy")
        mrec = json.load(open(mp.replace("_Mhat.npy", ".json")))
        self.mbar = mrec["sup_m_upper"]
        ysu, Mhat = np.load(mp)
        tL_safe = np.where(ia0 == 0, 1.0, tL[ia0])
        yhi = np.where(ia0 == 0, 1.0, up(A["F_hi"][ia0] / dn(2.0 * tL_safe)))
        j = np.clip(np.searchsorted(ysu, yhi, side="left"), 0, ysu.size - 1)
        H = np.where(yhi >= 1.0, Mhat[-1], Mhat[j])
        self.psi = np.clip(dn(self.mbar / H), 1.0, psi_max)
        if not np.all(np.isfinite(self.psi) & (self.psi >= 1.0)):
            raise ArithmeticError("invalid psi in BoxData")
        self.mhat_sha = sha(mp)
        self.A1 = mrec["A1_upper"]
        self.Wd0 = S["Wd0"]
        self.Qa, self.Qb = S["Qa"], S["Qb"]
        self.sqrt2_ = SQRT2_UP
        log("boxes: %d (%d diag, %d nodes, grade=%g), T0 in [%.7f, %.7f], c_E min %.4f, psi in [%.2f, %.2f]  %.1fs" % (
            nb, int(self.diag.sum()), Lat.size, self.grade, self.T0_lo, self.T0_hi,
            cE.min(), self.psi.min(), self.psi.max(), time.time() - t0))

    def _Lrange(self, ia, ib):
        A, qe = self.A, self.qe
        aL, aH, bL, bH = qe.tL[ia], qe.tH[ia], qe.tL[ib], qe.tH[ib]
        FaL, FaH, FbL, FbH = A["F_lo"][ia], A["F_hi"][ia], A["F_lo"][ib], A["F_hi"][ib]
        aL_p, aH_p = np.maximum(aL, 0.0), np.maximum(aH, 0.0)
        bL_p, bH_p = np.maximum(bL, 0.0), np.maximum(bH, 0.0)
        bFa_lo = np.where(FaL >= 0.0, dn(bL_p * FaL), dn(bH_p * FaL))
        bFa_hi = np.where(FaH >= 0.0, up(bH_p * FaH), up(bL_p * FaH))
        aFb_lo = np.where(FbL >= 0.0, dn(aL_p * FbL), dn(aH_p * FbL))
        aFb_hi = np.where(FbH >= 0.0, up(aH_p * FbH), up(aL_p * FbH))
        num_lo = dn(bFa_lo - aFb_hi)
        num_hi = up(bFa_hi - aFb_lo)
        d_lo, d_hi = dn(bL - aH), up(bH - aL)
        d_lo_s = np.where(d_lo > 0.0, d_lo, 1.0)
        d_hi_s = np.where(d_lo > 0.0, d_hi, 1.0)
        with np.errstate(divide="ignore", invalid="ignore"):
            lo = np.where(d_lo > 0.0, np.where(num_lo > 0.0, dn(num_lo / d_hi_s), dn(num_lo / d_lo_s)), -INF)
            hi = np.where(d_lo > 0.0, np.where(num_hi > 0.0, up(num_hi / d_lo_s), up(num_hi / d_hi_s)), INF)
        lo = np.where(ia == 0, 0.0, np.maximum(lo, 0.0))
        return lo, np.minimum(hi, up(float(np.max(A["F_hi"]))))

    def _eps(self, ia, ib):
        """Lower bound of eps = (F(b) - F(a))/(2(b - a)) at the upper corner (non-increasing in a and b)."""
        A, qe = self.A, self.qe
        aL, bH = qe.tL[ia], qe.tH[ib]
        num = dn(A["F_lo"][ib] - A["F_hi"][ia])
        return np.maximum(dn(np.maximum(num, 0.0) / up(2.0 * up(bH - aL))), 0.0)

    def _cE_plus(self, J=64):
        """Lemma CE+: d_E T = 2 d_b T~/Q_b + (2 a/(b-a)) Psi >= 2 (d_b T~_lo/Q_b_hi) + (2 a0/d_hi) (d_b T~_lo/Q_b_hi - d_a T~_hi/Q_0_lo)_+.

        Valid on EVERY box (diagonal and non-diagonal) by Lemma dT(ii) and A2 (Psi = d_b T~/Q_b - d_a T~/Q_a > 0).
        All sums use directed pairwise trees (`matvec_dir`, `sum_dir`): zero BLAS, zero 2^-40 allowances.
        """
        qe, A = self.qe, self.A
        tL, tH, n = qe.tL, qe.tH, qe.n
        ia0, ia1, ib0, ib1e = self.idx["ia0"], self.idx["ia1"], self.idx["ib0"], self.idx["ib1e"]
        nb = self.nb
        M = 256 if "sig256_lo" in A else 64
        sl, sh = A["sig%d_lo" % M], A["sig%d_hi" % M]
        dph_lo, dph_hi = float(A["dphi%d" % M][0]), float(A["dphi%d" % M][1])
        taus = [Fr(j, J) for j in range(J + 1)]
        Pmin = np.zeros((M, J))
        Pup_a = np.zeros((M, J))
        for m in range(M):
            s0, s1 = Fr(float(sl[m])), Fr(float(sh[m + 1]))
            F0 = [strip_cert.hat_cdf(s0, x) for x in taus]
            F1 = [strip_cert.hat_cdf(s1, x) for x in taus]
            for j in range(J):
                t0_, t1_ = taus[j], taus[j + 1]
                Pup_a[m, j] = fup(F0[j + 1] - F0[j])
                if t1_ <= s0:
                    Pmin[m, j] = fdn(F1[j + 1] - F1[j])
                elif t0_ >= s1:
                    Pmin[m, j] = fdn(F0[j + 1] - F0[j])
                else:
                    mv = min(_exact_hat_density(s0, t0_), _exact_hat_density(s0, t1_),
                             _exact_hat_density(s1, t0_), _exact_hat_density(s1, t1_))
                    Pmin[m, j] = fdn(mv * (t1_ - t0_))
        # J = 64 is a power of two so tau_j = j/J and 1 - tau_j are exact binary64 floats
        assert (J & (J - 1)) == 0
        tau_lo = (np.arange(J) / float(J))[None, :]
        tau_hi = (np.arange(1, J + 1) / float(J))[None, :]
        a1h, b1h = tH[ia1][:, None], tH[ib1e][:, None]
        ts_hi = up(a1h + up(up(b1h - tL[ia1][:, None]) * tau_hi))
        cell_hi = np.clip(np.searchsorted(tL, ts_hi, side="right") - 1, 0, n - 1)
        g_lo = np.maximum(A["BL_lo"][cell_hi], 0.0)
        hb_lo = dn(g_lo * tau_lo)
        a0l, b0l = self.a0[:, None], self.b0[:, None]
        ts_lo = dn(a0l + dn(np.maximum(dn(b0l - a0l), 0.0) * tau_lo))
        cell_lo = np.clip(np.searchsorted(tH, ts_lo, side="right") - 1, 0, n - 1)
        g_hi = self.q1up[cell_lo]
        om_tau = 1.0 - tau_lo                                    # exact binary64 since J is power of 2
        ha_hi = up(g_hi * om_tau)
        okU = ib0 > ia0
        okL = ib1e > ia1
        Qb_up = np.empty(nb)
        if okU.any():
            Qb_up[okU] = qe.Q(ia0[okU], ib0[okU], 1.0, True)
        if (~okU).any():
            Qb_up[~okU] = qe.U_hi[ia0[~okU]]
        Qb_up = np.minimum(Qb_up, qe.U_hi[ia0])
        dbT_Q = np.zeros(nb)
        daT_Q = np.full(nb, INF)
        for s in range(0, nb, 512):
            e = min(s + 512, nb)
            slc = slice(s, e)
            Qu = np.empty((e - s, M))
            ok_u = okU[slc]
            if ok_u.any():
                Qu[ok_u] = qe.Q(ia0[slc][ok_u][:, None], ib0[slc][ok_u][:, None], sl[None, :M], True)
            if (~ok_u).any():
                Qu[~ok_u] = qe.U_hi[ia0[slc][~ok_u]][:, None]
            Qu = np.minimum(Qu, qe.U_hi[ia0[slc]][:, None])
            Qm32_lo = dn(1.0 / pow32_up(Qu))
            Eb_lo = matvec_dir(hb_lo[slc], Pmin, dn, chunk=256)
            dbT = dn(0.5 * dn(sum_dir(dn(Qm32_lo * Eb_lo), dn) * dph_lo))
            dbT_Q[slc] = dn(dbT / Qb_up[slc])
            Ql = np.empty((e - s, M))
            ok_l = okL[slc]
            if ok_l.any():
                Ql[ok_l] = qe.Q(ia1[slc][ok_l][:, None], ib1e[slc][ok_l][:, None], sh[None, 1:M + 1], False)
            if (~ok_l).any():
                Ql[~ok_l] = A["qn_lo"][ib1e[slc][~ok_l]][:, None]
            Ql = np.maximum(Ql, A["qn_lo"][ib1e[slc]][:, None])
            Qm32_hi = up(1.0 / pow32_dn(Ql))
            Ea_hi = matvec_dir(ha_hi[slc], Pup_a, up, chunk=256)
            daT = up(0.5 * up(sum_dir(up(Qm32_hi * Ea_hi), up) * dph_hi))
            daT_Q[slc] = up(daT / self.Q0lo[slc])
        psi_lo = np.maximum(dn(dbT_Q - daT_Q), 0.0)
        return dn(dn(2.0 * dbT_Q) + dn(dn(2.0 * self.a0) * dn(psi_lo / self.dhi)))

    def _osc(self, J, M=32):
        """o_a >= osc_sigma kappa_a and o_b >= osc_sigma kappa_b on each box (TAIL2 Lemma O).

        Uses exact Fraction step probabilities and directed pairwise tree products (`matvec_dir`),
        with zero BLAS and zero 2^-40 allowances. Requires J and M to be powers of two with J % M == 0.
        """
        assert J % M == 0 and (J & (J - 1)) == 0 and (M & (M - 1)) == 0
        qe = self.qe
        tL, tH = qe.tL, qe.tH
        nb = self.nb
        tau = np.arange(J + 1) / float(J)                        # exact binary64 floats
        sig = np.arange(M + 1) / float(M)                        # exact binary64 floats
        taus = [Fr(j, J) for j in range(J + 1)]
        Pu = np.zeros((M + 1, J))
        Pd = np.zeros((M + 1, J))
        for m in range(M + 1):
            sm = Fr(m, M)
            F = [strip_cert.hat_cdf(sm, x) for x in taus]
            for j in range(J):
                d = F[j + 1] - F[j]
                Pu[m, j] = fup(d)
                Pd[m, j] = fdn(d)
        Pmin = np.zeros((M, J))
        Pmax = np.zeros((M, J))
        for m in range(M):
            s0, s1 = Fr(m, M), Fr(m + 1, M)
            for j in range(J):
                t0_, t1_ = taus[j], taus[j + 1]
                if t1_ <= s0:
                    Pmax[m, j], Pmin[m, j] = Pu[m, j], Pd[m + 1, j]
                elif t0_ >= s1:
                    Pmax[m, j], Pmin[m, j] = Pu[m + 1, j], Pd[m, j]
                else:
                    mv = min(_exact_hat_density(s0, t0_), _exact_hat_density(s0, t1_),
                             _exact_hat_density(s1, t0_), _exact_hat_density(s1, t1_))
                    Pmax[m, j] = fup(Fr(2, J))
                    Pmin[m, j] = fdn(mv * (t1_ - t0_))
        a0, b0, a1, b1 = self.a0[:, None], self.b0[:, None], self.a1[:, None], self.b1[:, None]
        xl = dn(a0 + dn(np.maximum(dn(b0 - a0), 0.0) * tau[None, :-1]))
        cl = np.clip(np.searchsorted(tH, xl, side="right") - 1, 0, qe.n - 1)
        gup = self.q1up[cl]
        xh = up(a1 + up(up(b1 - a1) * tau[None, 1:]))
        ch = np.clip(np.searchsorted(tL, xh, side="right") - 1, 0, qe.n - 1)
        glo = self.q1lo[ch]
        om_tau0 = 1.0 - tau[None, :-1]                           # exact binary64
        om_tau1 = 1.0 - tau[None, 1:]                            # exact binary64
        ha_up = up(gup * om_tau0)
        ha_lo = dn(glo * om_tau1)
        hb_up = up(gup * tau[None, 1:])
        hb_lo = dn(glo * tau[None, :-1])
        ia0, ia1, ib0, ib1e = self.idx["ia0"], self.idx["ia1"], self.idx["ib0"], self.idx["ib1e"]
        Qu = np.empty((nb, M + 1))
        Ql = np.empty((nb, M + 1))
        okU = ib0 > ia0
        okL = ib1e > ia1
        for m in range(M + 1):
            if okU.any():
                Qu[okU, m] = qe.Q(ia0[okU], ib0[okU], sig[m], True)
            if okL.any():
                Ql[okL, m] = qe.Q(ia1[okL], ib1e[okL], sig[m], False)
        if (~okU).any():
            Qu[~okU, :] = qe.U_hi[ia0[~okU]][:, None]
        if (~okL).any():
            Ql[~okL, :] = self.A["qn_lo"][ib1e[~okL]][:, None]
        Ql = np.maximum(Ql, self.A["qn_lo"][ib1e][:, None])
        Qu = np.minimum(Qu, qe.U_hi[ia0][:, None])
        # Directed pairwise matrix-vector products (zero BLAS, zero 2^-40)
        Ea_hi = matvec_dir(ha_up, Pu, up, chunk=512)
        Ea_lo = matvec_dir(ha_lo, Pd, dn, chunk=512)
        ka_up = up(0.5 * up(Ea_hi[:, :-1] / Ql[:, 1:]))
        ka_lo = dn(0.5 * dn(Ea_lo[:, 1:] / Qu[:, :-1]))
        self.oa = np.maximum(up(np.max(ka_up, 1) - np.min(ka_lo, 1)), 0.0)
        Eb_hi = matvec_dir(hb_up, Pmax, up, chunk=512)
        Eb_lo = matvec_dir(hb_lo, Pmin, dn, chunk=512)
        kb_up = up(0.5 * up(Eb_hi / Ql[:, 1:]))
        kb_lo = dn(0.5 * dn(Eb_lo / Qu[:, :-1]))
        self.ob = np.maximum(up(np.max(kb_up, 1) - np.min(kb_lo, 1)), 0.0)


class BWCert:
    """Base class holding u-grid, v-grid, h_Lambda, and Lemma LB piece helpers for WPCert."""

    def __init__(self, bd, Lam, beta, Ku=8, Mgeo=44, vgrid=None, C=4.0):
        self.bd, self.Lam, self.beta, self.C = bd, Lam, beta, C
        self.hL = float(up(bd.T0_hi / sq_dn(float(Lam))))
        geo = [beta * 2.0 ** (-m) for m in range(Mgeo, 2, -1)]
        lin = list(np.linspace(beta / 4.0, beta, Ku + 1))
        self.u = np.array(geo + [beta / 4.0] + lin[1:], dtype=float)
        self.u[-1] = beta
        assert np.all(np.diff(self.u) > 0)
        if vgrid is None:
            vgrid = [0.0, 1e-4, 3e-4, 1e-3, 3e-3, 0.01, 0.02, 0.035, 0.05, 0.075, 0.1,
                     0.13, 0.16, 0.20, 0.24, 0.28, 0.32, 0.36, 0.40, 0.45, 0.50,
                     0.55, 0.60, 0.65, 0.70, 0.75, 0.80, 0.85, 0.89, 0.925, 0.95,
                     0.97, 0.985, 0.993, 0.997, 0.999, 0.9997, 0.9999, 1.0]
        self.v = np.array(vgrid, dtype=float)
        self.flags = {}
        self.pi2 = float(up(bd.pi_hi * bd.pi_hi))
        self.pi4 = float(up(self.pi2 * self.pi2))
        self.sqrt2 = SQRT2_UP

    def flag(self, k, n=1):
        self.flags[k] = self.flags.get(k, 0) + n

    def _galpha(self, co, nu):
        """Alpha piece (TAIL2 Lemma LB (ii)): sup over a in [a0, a1] of I(kt nu^2 a^2, X)/(2 a^(3/2)); and gmax.
        Includes S10 positive-denominator and NaN guards."""
        a0, a1, CX = co["a0"], co["a1"], co["CX"]
        k = up(co["kt"] * up(nu * nu))
        gmax = up(up(2.0 * p34_up(k)) * up(p14_up(CX) / E34_LO))
        gmax = np.where(np.isfinite(gmax) & (gmax >= 0.0), gmax, INF)
        pos = a0 > 0.0
        aa = np.where(pos, a0, 1.0)
        den_k = dn(k * dn(aa * aa))
        gmono_ok = pos & (den_k > 0.0) & (CX > 0.0)
        den_c = dn(2.0 * pow32_dn(aa))
        gcap_ok = pos & (den_c > 0.0)
        with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
            rat_k = np.where(gmono_ok, up(CX / np.where(gmono_ok, den_k, 1.0)), 1.0)
            gmono = np.where(gmono_ok, up(up(0.5 * up(k * sq_up(a1))) * up(1.0 + logp_up(rat_k))), INF)
            gcap = np.where(gcap_ok, up(CX / np.where(gcap_ok, den_c, 1.0)), INF)
        gmono = np.where(np.isfinite(gmono) & (gmono >= 0.0), gmono, INF)
        gcap = np.where(np.isfinite(gcap) & (gcap >= 0.0), gcap, INF)
        bad_in = np.isnan(nu) | np.isnan(co["kt"]) | np.isnan(a0) | np.isnan(a1) | np.isnan(CX)
        res = np.minimum(np.minimum(gmax, gmono), gcap)
        return np.where(bad_in, INF, res), np.where(bad_in, INF, gmax)
