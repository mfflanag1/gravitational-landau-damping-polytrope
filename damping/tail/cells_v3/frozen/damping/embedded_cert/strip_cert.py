"""Interval bounds for the STRIP part S_lambda of the corner trace (PENDING.md P3, P4) and the local lower bound
c_E <= d_E T it needs (REQ_dET.md).  k = 3/2.  Builds on corner_cert.Corner (same boxes, enclosures, subcells).

(1) c_E(B) <= inf_B d_E T.  Paper Lemma dT(ii): d_E T = 2 b Psi/(b - a) + 2 d_a T~ / Q(a) with Psi = -(b-a) d_L T > 0
    (Prop. mono2, cert5).  Hence d_E T >= 2 d_a T~/Q(a),  d_a T~ = (1/2) int_0^pi Q_sigma^(-3/2) E_sigma[(1-tau)|q'(t)|] dphi,
    t = a + (b-a) tau, E_sigma = expectation under the hat density kappa_sigma (paper Lemma Ttilde(i)).  On a box:
      Q_sigma(a, b) <= Q_U(sigma_m) at (a0, b0) on the phi-cell [phi_m, phi_{m+1}] (Q non-increasing in a, b, sigma);
      E_sigma[h] for h(tau) = (1-tau)|q'(a + (b-a) tau)| non-increasing in tau is non-increasing in sigma
        (kappa_sigma is stochastically increasing in sigma), so E_sigma >= E_{sigma_{m+1}, hi};
      h(tau) >= (1 - tau_{j+1}) |q'(t*_{j+1})| on [tau_j, tau_{j+1}] with t*_{j+1} = a1 + (b1e - a1) tau_{j+1}
        (|q'| non-increasing, paper Lemma qprime; t increasing in a, b), and |q'(t*)| >= BL_lo[cell of t*_hi]
        (arbprep: BL = lower cell bound q1L of |q'|);
      the step probabilities P_sigma([tau_j, tau_{j+1}]) are computed exactly in rationals (F_sigma piecewise quadratic)
        and rounded down;  Q(a) <= Qa_up(a0, b0).
(2) S_lambda <= sum over strip boxes of 32 pi^2 * (line integral bound), lines meeting Gamma_1 (M) or missing it (X):
      c_1^+ <= kappa/(t_1 - T), kappa = T/(lambda(t_1 + T)) <= T_up/(lambda_lo (t1min + T_lo));
      (M) t_1 - T >= c_E dE (dE = E_1(L) - E), ||d_1||^2 <= H0 <= h1 sqrt(dE) + h2 dE + h3 dE^2 + h4 Delta^2 (PENDING P3);
      (X) t_1 - T >= T(E0, L) - T(E, L) >= c_E e,  ||d_1||^2 = ||s_1||^2 <= N_B,  |phi'| = (3/2) e^(1/2) integrated;
      per line the E-extent within B is <= ell_B = eps(a0, b0)_hi - eps(a1, b1e)_lo (eps = chord slope of F / 2,
      non-increasing in a and b), the L-extent of B is <= Lhi - Llo;  alternatively, if Delta >= Delta_min > 0 on B,
      c_1^+ ||d||^2 <= kappa (sqrt N_B + sqrt N_P)^2 / Delta_min.  The smaller bound is used.
Hypotheses used beyond corner_cert.py: Lemma dT(ii) and Prop. mono2 (Psi > 0), Lemma H0 (PENDING P3).
"""
import os
import sys
import json
import time
from fractions import Fraction as Fr

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import numpy as np  # noqa: E402
import corner_cert  # noqa: E402
from corner_cert import up, dn, fup, fdn, sqrt_up, sqrt_dn, log  # noqa: E402


def hat_cdf(s, x):
    """exact CDF of the hat density on [0, 1] with mode s, at x (Fractions)"""
    if x <= 0:
        return Fr(0)
    if x >= 1:
        return Fr(1)
    if s == 0:
        return 1 - (1 - x) ** 2
    if s == 1:
        return x * x
    return x * x / s if x <= s else 1 - (1 - x) ** 2 / (1 - s)


class Strip(corner_cert.Corner):
    def __init__(self, nstep=64, Mphi=256, **kw):
        super().__init__(**kw)
        self.nstep, self.Mphi = nstep, Mphi

    # ---------------------------------------------------------------- (1) c_E
    def step_probs(self):
        """P[m, j] <= P_sigma([tau_j, tau_{j+1}]) at sigma = sig_hi[m+1] (float, rounded down from exact rationals)"""
        A, M, J = self.K.A, self.Mphi, self.nstep
        sh = A["sig%d_hi" % M]
        P = np.zeros((M, J))
        taus = [Fr(j, J) for j in range(J + 1)]
        for m in range(M):
            s = Fr(float(sh[m + 1]))
            F = [hat_cdf(s, x) for x in taus]
            P[m] = [fdn(F[j + 1] - F[j]) for j in range(J)]
        return P

    def cE_boxes(self, idx):
        """rigorous c_E(B) <= inf_B d_E T on boxes idx (requires b0 > a1)"""
        S, qe, A, K = self.S, self.qe, self.K.A, self.K
        M, J = self.Mphi, self.nstep
        if not hasattr(self, "_P"):
            self._P = self.step_probs()
        P = self._P
        sl = A["sig%d_lo" % M]
        dph_lo = A["dphi%d" % M][0]
        ia0, ib0, ia1, ib1e = S["ia0"][idx], S["ib0"][idx], S["ia1"][idx], S["ib1e"][idx]
        # Q upper on phi-cells at (a0, b0): Q(sigma) <= Q_U(sig_lo[m])
        Qu = qe.Q(ia0[:, None], ib0[:, None], sl[None, :M], True)                     # (nb, M)
        Qm32 = dn(1.0 / up(Qu * up(np.sqrt(Qu))))                                        # lower bound of Q^-3/2
        # |q'| lower bounds at t*_{j+1} = a1 + (b1e - a1) tau_{j+1}, tau_{j+1} = (j+1)/J (exact float)
        tau = (np.arange(1, J + 1) / J)[None, :]
        a1h, b1h = qe.tH[ia1][:, None], qe.tH[ib1e][:, None]
        ts = up(a1h + up(up(b1h - qe.tL[ia1][:, None]) * tau))
        cell = np.clip(np.searchsorted(qe.tL, ts, side="right") - 1, 0, qe.n - 1)
        g = np.maximum(A["BL_lo"][cell], 0.0)
        hstep = dn(g * dn(1.0 - tau))                                                    # (nb, J), 1 - tau exact
        E = dn(hstep @ P.T * (1 - 2.0 ** -40))                                           # (nb, M) lower of E_sigma[h]
        daT = dn(0.5 * dn(dn(np.sum(dn(Qm32 * E), 1) * (1 - 2.0 ** -40)) * dph_lo))
        Qa = qe.Qa_up(ia0, ib0)
        return dn(2.0 * daT / Qa)

    # ---------------------------------------------------------------- (2) strip
    def eps_range(self, idx):
        A, qe = self.K.A, self.qe
        S = self.S

        def eps(ia, ib, upper):
            aL, aH, bL, bH = qe.tL[ia], qe.tH[ia], qe.tL[ib], qe.tH[ib]
            if upper:
                num = up(A["F_hi"][ib] - A["F_lo"][ia])
                return up(num / dn(2.0 * dn(bL - aH))) if np.all(num > 0) else up(np.maximum(num, 0) / dn(2.0 * dn(bL - aH)))
            num = dn(A["F_lo"][ib] - A["F_hi"][ia])
            return np.maximum(dn(np.maximum(num, 0.0) / up(2.0 * up(bH - aL))), 0.0)
        e_hi = eps(S["ia0"][idx], S["ib0"][idx], True)
        e_lo = eps(S["ia1"][idx], S["ib1e"][idx], False)
        return e_lo, np.minimum(e_hi, S["eps"][idx])

    def strip_subcell(self, e0, e1, cE):
        S, K, qe = self.S, self.K, self.qe
        pi_hi = K.meta["pi_hi"]
        t1min = dn(self.T0lo / sqrt_up(fup(1 + e1)))
        t1max = up(self.T0hi / sqrt_dn(fdn(1 + e0)))
        lam_lo = dn(dn(fdn(1 + e0) * K.FP2_lo) / up(self.T0hi * self.T0hi))
        gam = np.where((S["Tlo"] <= t1max) & (S["Tup"] >= t1min))[0]
        far = (S["Tup"] <= dn(t1min - self.w)) & np.isfinite(S["N"])
        strip = np.where((~far) & (S["Tlo"] < t1max))[0]
        topG = np.where(S["top"])[0]
        k1, k2 = fup(1 / self.rf), fdn((1 - 2 * self.rf) / self.rf)
        chi_lo = np.clip(dn(dn(fdn(1 / self.rf) * S["Tlo"] / self.T0hi) - fup((1 - 2 * self.rf) / self.rf)), 0.0, 1.0)
        if np.any(chi_lo[strip] < 1.0):
            raise ArithmeticError("strip box with chi < 1: H0 not applicable")
        e_lo, e_hi = self.eps_range(strip)
        tot = 0.0
        diag = dict(X=0.0, M_h1=0.0, M_h2=0.0, M_h3=0.0, M_h4=0.0, M_alt=0.0)
        worst = []
        nM = nX = 0
        self.consts = {}
        for kk, i in enumerate(strip):
            Tlo, Tup = S["Tlo"][i], S["Tup"][i]
            ell = max(up(e_hi[kk] - e_lo[kk]), 0.0)
            dL = max(up(S["Lhi"][i] - S["Llo"][i]), 0.0)
            phip = up(1.5 * sqrt_up(e_hi[kk]))
            kap = up(Tup / dn(lam_lo * dn(t1min + Tlo)))
            NB = S["N"][i]
            Dmax = up(t1max - Tlo)
            Dmin = dn(t1min - Tup)
            ov = gam[(S["Llo"][gam] <= S["Lhi"][i]) & (S["Lhi"][gam] >= S["Llo"][i])]
            meets = bool(ov.size) and bool(np.any((S["Llo"][topG] >= S["Lhi"][i]) & (S["Tlo"][topG] > t1max)))
            # (X): lines missing Gamma_1 (possible unless 'meets' is certified)
            bX = 0.0
            if not meets:
                nX += 1
                bX = up(up(up(1.5 * kap) * NB) * up(2.0 * sqrt_up(ell) / cE))
                if Dmin > 0:
                    bX = min(bX, up(up(up(phip * kap) * NB) * up(ell / Dmin)))
            # (M): lines meeting Gamma_1, Lemma H0
            bM = 0.0
            if ov.size:
                nM += 1
                a_lo, a_hi = qe.tL[S["ia0"][i]], qe.tH[S["ia1"][i]]
                b_lo, b_hi = qe.tL[S["ib0"][i]], qe.tH[S["ib1e"][i]]
                bma = dn(b_lo - a_hi)
                m_lo, m_hi = dn(dn(a_lo + b_lo) * 0.5), up(up(a_hi + b_hi) * 0.5)
                ap_lo = np.min(qe.tL[S["ia0"][ov]])
                ap_hi = np.max(qe.tH[S["ia1"][ov]])
                bp_lo = max(b_lo, np.min(qe.tL[S["ib0"][ov]]))
                bp_hi = np.max(qe.tH[S["ib1e"][ov]])
                Qh = float(qe.Q(np.array([S["ia1"][i]]), np.array([S["ib1e"][i]]), 0.5, False)[0])
                sig = min(up(up(m_hi - ap_lo) / dn(bp_lo - ap_hi)), 1.0) if bp_lo > ap_hi else 1.0
                Qm = float(np.min(qe.Q(S["ia1"][ov], S["ib1e"][ov], sig, False)))
                Q1 = min(float(qe.Q(np.array([S["ia1"][i]]), np.array([S["ib1e"][i]]), 1.0, False)[0]),
                         float(np.min(qe.Q(S["ia1"][ov], S["ib1e"][ov], 1.0, False))))
                bpm = dn(bp_lo - m_hi)
                if not (bma > 0 and bpm > 0 and Qh > 0 and Qm > 0 and Q1 > 0):
                    raise ArithmeticError("H0 data degenerate on box %d" % i)
                c = dn(dn(bma * min(Qh, Qm)) * 0.5)
                k = up(2 * pi_hi / Tlo)
                B1 = up(2 * pi_hi * up(up(1.0 / dn(Tlo * sqrt_dn(dn(dn(bma * 0.5) * Qh)))) + up(1.0 / dn(t1min * sqrt_dn(dn(bpm * Qm))))))
                gp = up(1.0 / dn(t1min * sqrt_dn(dn(bpm * Qm))))
                CR = up(up(4.0 * sqrt_up(b_hi)) / dn(bma * Q1))      # = 2 sqrt(b_hi)/c_R, c_R = bma Q1/2
                h1 = up(up(up(up(4.0 * sqrt_up(2.0)) * up(B1 * k)) * sqrt_up(a_hi)) / c)
                h2 = up(up(up(2.0 * up(k * k)) * up(CR * CR)) / sqrt_dn(m_lo))
                h3 = up(up(up(4.0 * up(k * k)) * sqrt_up(m_hi)) / dn(c * dn(c * c)))
                h4 = up(up(up(4.0 * up(k * k)) * up(sqrt_up(m_hi) * up(gp * gp))) + up(up(k * k) / dn(2.0 * sqrt_dn(m_lo))))
                dEm = up(Dmax / cE)                                    # Delta E <= Delta/c_E <= Dmax/c_E
                k2 = up(k * k)
                # (H0', left) int_{a'} min(P, B1^2 s)/(2 s^{3/2}) <= P/sqrt(a'), P = 8 k^2 dE a/c^2, a' >= a0 - 2 dE a1/(bma Qm)
                ap_low = dn(a_lo - up(up(2.0 * up(dEm * a_hi)) / dn(bma * Qm)))
                h1p = up(up(up(8.0 * k2) * a_hi) / dn(dn(c * c) * sqrt_dn(ap_low))) if ap_low > 0 else np.inf
                Lint = min(up(up(h1 / cE) * up(2.0 * sqrt_up(ell))), up(up(h1p / cE) * ell))
                # (H0', right half) min of the old pointwise Hoelder bound (h2) and the split
                #   |tau - tau'| <= min(A + B/sqrt(b - s), C_R sqrt dE), A = alpha + beta sqrt m, B = dE b c_R^{-3/2}
                cR = dn(dn(bma * Q1) * 0.5)
                bmm = up(b_hi - m_lo)
                # K = (b - m) C_R^2 c_R^3/(2 b_hi^2) = 2 (b - m) c_R/b_hi with the constants c_R, C_R = 2 sqrt(b_hi)/c_R used
                Ku = up(up(up(2.0 * bmm) * cR) / b_hi)
                y = up(Ku / dEm) if dEm > 0 else np.inf
                if y > 1.0:                                            # log y <= 64 (y^(1/64) - 1), sqrt rounded up
                    z = y
                    for _ in range(6):
                        z = sqrt_up(z)
                    lg = up(64.0 * up(z - 1.0))
                else:
                    lg = 0.0
                JdE = up(up(up(2.0 * up(dEm * up(b_hi * b_hi))) / dn(cR * dn(cR * cR))) * up(1.0 + lg))
                Rc = up(up(up(4.0 * bmm) * up(up(4.0 * a_hi / dn(c * c)) + up(dEm * m_hi / dn(c * dn(c * c))))) + JdE)
                Rc = up(Rc + up(up(up(CR * CR) * up(dEm * b_hi)) / dn(bma * Q1)))
                Rc = up(up(k2 / dn(m_lo * sqrt_dn(m_lo))) * Rc)
                Rint = up(up(min(h2, Rc) / cE) * ell)
                inner = up(up(Lint + Rint) + up(ell * up(up(h3 * Dmax / dn(cE * cE)) + up(h4 * Dmax))))
                bM = up(up(phip * kap) * inner)
                self.consts[int(i)] = dict(h1=h1, h1p=h1p, h2=min(h2, Rc), h3=h3, h4=h4, kap=kap, t1min=t1min, t1max=t1max)
                pk = K.C32 * dL * phip * kap
                parts = dict(M_h1=pk * Lint, M_h2=pk * Rint, M_h3=pk * ell * h3 * Dmax / cE ** 2,
                             M_h4=pk * ell * h4 * Dmax)
                if Dmin > 0:
                    NP = float(np.max(S["N"][ov]))
                    MB = up(up(sqrt_up(NB) + sqrt_up(NP)) ** 2)
                    bM = min(bM, up(up(up(phip * kap) * MB) * up(ell / Dmin)))
            sB = up(K.C32 * up(dL * max(bX, bM)))
            if bX >= bM:
                diag["X"] += K.C32 * dL * bX
            elif ov.size:
                full = sum(parts.values())
                if K.C32 * dL * bM < 0.999 * full:
                    diag["M_alt"] += K.C32 * dL * bM
                else:
                    for kk2, v in parts.items():
                        diag[kk2] += v
            tot = up(tot + sB)
            worst.append((sB, int(i), bool(meets)))
        worst.sort(reverse=True)
        return dict(eta_lo=str(e0), eta_hi=str(e1), strip_boxes=int(strip.size), boxes_with_M=nM, boxes_with_X=nX,
                    S_bound=tot, S_parts=diag, S_top=[[w[0], int(S["ia0"][w[1]]), int(S["ib0"][w[1]]), w[2]] for w in worst[:5]])


def main():
    kw = json.loads(sys.argv[1]) if len(sys.argv) > 1 else {}
    out = kw.pop("out", "")
    C = Strip(**kw)
    S = C.boxes()
    em = C.eta_max
    cuts = [Fr(0)] + [em * Fr(j, C.ncell) for j in range(1, C.ncell + 1)]
    # c_E on the region {T_up >= T_c}, T_c = min T_lo over all strip boxes of all subcells
    t1min_all = dn(C.T0lo / sqrt_up(fup(1 + em)))
    far_all = (S["Tup"] <= dn(t1min_all - C.w))
    Tc = float(np.min(S["Tlo"][~far_all]))
    reg = np.where(S["Tup"] >= Tc)[0]
    t_ = time.time()
    cEb = C.cE_boxes(reg)
    cE = float(np.min(cEb))
    log("c_E on %d boxes (T_up >= %.6f): min %.4f, median %.4f  %.0fs" % (reg.size, Tc, cE, np.median(cEb), time.time() - t_))
    if not cE > 0:
        raise ArithmeticError("c_E not positive")
    rows = []
    for e0, e1 in zip(cuts[:-1], cuts[1:]):
        rF = C.subcell(e0, e1)
        rS = C.strip_subcell(e0, e1, cE)
        r = dict(rF, **rS, F_plus_S=up(rF["F_bound"] + rS["S_bound"]))
        rows.append(r)
        print(json.dumps({k: r[k] for k in ("eta_lo", "eta_hi", "F_bound", "S_bound", "F_plus_S", "strip_boxes",
                                             "boxes_with_M", "boxes_with_X", "S_parts")}), flush=True)
    srcs = [os.path.abspath(__file__), os.path.join(HERE, "corner_cert.py")] + \
        [corner_cert.ROOT + "/damping/cert/" + f for f in ("ivl.py", "arbprep.py", "qeval.py", "kernel.py")]
    rec = dict(what="rigorous upper bounds of F_lambda + S_lambda = Tr C_lambda (Lemma 9.3) per eta-subcell of ]0, eta_max]",
               params=dict(n_lat=C.n_lat, nr=C.nr, w_over_T0=str(C.wf), eta_max=str(C.eta_max), rho_over_T0=str(C.rf),
                           ncell=C.ncell, nstep=C.nstep, Mphi=C.Mphi),
               T0_lo=C.T0lo, T0_hi=C.T0hi, w=C.w, corner_boxes=int(S["ia0"].size),
               inf_N_boxes=int(np.sum(~np.isfinite(S["N"]))), cE_region_Tc=Tc,
               cE_boxes=int(reg.size), cE_min=cE, cE_median=float(np.median(cEb)),
               sup_trace_bound=max(r["F_plus_S"] for r in rows), subcells=rows,
               sources={os.path.relpath(p, corner_cert.ROOT): corner_cert.sha(p) for p in srcs},
               arbprep_cache=C.K.meta["cache_file"], arbprep_cache_sha256=C.K.meta["cache_sha256"],
               seconds=round(time.time() - C.t0, 1))
    print(json.dumps(dict(cE_min=cE, sup_trace_bound=rec["sup_trace_bound"], seconds=rec["seconds"])), flush=True)
    if out:
        json.dump(rec, open(os.path.join(HERE, out), "w"), indent=1)
        np.save(os.path.join(HERE, "logs", out.replace(".json", "_cE.npy")), np.stack([reg, cEb]))


if __name__ == "__main__":
    main()
