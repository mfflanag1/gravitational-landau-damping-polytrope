"""Interval bound for the FAR part of the corner trace in the threshold cell ]Sigma, Sigma(1 + eta_max)]
(EMBEDDED.md Lemma 9.3; PENDING.md P2, P3).  k = 3/2, kappa = 1.

For lambda = Sigma(1+eta), rho = T0/40, chi_1 = clip((T - T0 + 2 rho)/rho, 0, 1), the corner operator is
    C_lambda = 32 pi^2 int_{T > T0 - 2 rho} |phi'| c_1^+(lambda) |d_1/r^2><d_1/r^2| dE dL,  d_1 = s_1 - chi_1 s_1(p'),
p' = (E_1(L), L) the orbit of Gamma_1(lambda) on the same line (d_1 = s_1 on lines missing Gamma_1).  Split
    Tr C_lambda = F_lambda + S_lambda,  F: orbits with T < t_1 - w (far),  S: t_1 - w <= T < t_1 (strip).
This program bounds sup_{eta in ]0, eta_max]} F_lambda RIGOROUSLY (directed rounding, Arb sine table, step-1 enclosures),
box by box on the step-1 lattice:
    F <= 32 pi^2 sum_B  W_B |B| c_1(T_up(B); lambda_hi) min(N_d(B), (sqrt N_B + chi_hi sqrt N_P)^2),
where W_B (|phi'| times the Jacobian, per da db), T bounds and theta enclosures are those of damping/cert/kernel.py
(imported read-only), N_B >= ||s_1(.;p)||^2_{L^2(dr/r^2)} for p in B, N_P the same over the partner set P(B), and N_d a
cell-wise bound of ||d_1||^2 that keeps the cancellation s_1 - s_1(p') where the subtraction is certified to apply.
The strip part S is NOT bounded here (it needs Lemma H and a lower bound of d_E T, PENDING.md P3); its floating-point
value is printed by corner_split.py.

Ingredients used (all proved in the text cited, or below):
 * T <= T~(a1, b1e) (G1, paper Lemma 4.2(iii)), T >= T~(a0, b0), T <= T0 (Thm 1.3(a)), T0 in [T0_lo, T0_hi];
 * theta enclosures (kernel.theta, DESIGN Sect. 2.4), sup of sin from the Arb table (kernel.sin_sup), and
   inf of sin(2 pi theta) over [lo, hi] in [0, 1/2] >= min of the lower values at the outward-rounded grid points
   (sin(2 pi theta) is concave on [0, 1/2]).  The lower table is sinlo = max(dn(dn(sinK_hi)), 0): the cache stores only
   sinK_hi = nextafter(float(upper endpoint), +inf) of a 160-bit Arb ball of |sin(pi m/K)| (arbprep), so
   sinK_hi - |sin| <= 1.5 ulp + 2 radius with radius < 2^-150, and two nextafter steps down give a value <= |sin|
   (at a power of two the lower spacing is half the upper one and the bound is <= 0.75 ulp, still covered).  The entries
   m = 0, K/2, K are set exactly (0, 1, 0).  check_sinlo.py verifies sinlo <= f_dn(lower endpoint) of a fresh 200-bit
   Arb table for every m (REVIEW-STEP2 Sect. 8 minor 3);
 * near r = 0: s_1(r; p) <= 2 pi r / (T sqrt((b - r^2) Q_min)), Q_min = min of Q_{a,b} on [a, r^2] (from
   tau(s) = (1/2) int_a^s ds'/sqrt(h), h = (s - a)(b - s) Q_{a,b}(s), paper Lemma Ttilde), used on kernel cell 0;
 * L(a, b) = (b F(a) - a F(b))/(b - a) is non-decreasing in a and in b (F concave), so a box has L in
   [L(a0, b0), L(a1, b1e)];
 * the partner set P(B) = Gamma-boxes (T_lo <= t_1max, T_up >= t_1min) whose L-range meets that of B;
 * a line L meets Gamma_1(lambda) for every lambda in the cell if T(E0, L) > t_1max; T(E0, .) is non-increasing by
   hypothesis A2(ii) of PENDING.md P10: d_L T < 0 on D0 at k = 3/2 (Thm 1.3(b), Prop. mono2, cert5 cover
   cover_k3_2_SA64), and T is continuous on the closure (Thm 1.3(a)), so T(E0, .) is the limit of the non-increasing
   T(E0 - e, .).  (Prop. 9.3 is NOT enough: its g' < 0 covers only the corner range a in [0, A], A ~ 9.1e-4, while the
   test is used up to a ~ 0.04; REVIEW-STEP2 Sect. 8 T2.)  So this bound on F depends on cert5 as well.  It suffices
   that some top-edge box G (F_hi(b1) <= F_lo(a1), F_lo(b0) >= F_hi(a0)) has L_lo(G) >= L_hi(B) and T_lo(G) > t_1max
   (PENDING.md P8 step 5).
Usage: python3 corner_cert.py '{"n_lat": 1024, "nr": 256, "w_over_T0": "1/100", "eta_max": "1/50", "ncell": 8}'
"""
import os
import sys
import json
import time
import hashlib
from fractions import Fraction as Fr

sys.dont_write_bytecode = True
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ.setdefault(_v, "1")
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, ROOT + "/damping/cert")
import numpy as np  # noqa: E402
import kernel  # noqa: E402  (read-only)
from ivl import up, dn  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))


def log(*a):
    print(*a, file=sys.stderr, flush=True)


def sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()


def fup(q):
    f = float(q)
    return f if Fr(f) >= q else float(np.nextafter(f, np.inf))


def fdn(q):
    f = float(q)
    return f if Fr(f) <= q else float(np.nextafter(f, -np.inf))


def sqrt_up(x):
    return up(np.sqrt(x))


def sqrt_dn(x):
    return dn(np.sqrt(x))


class Corner:
    def __init__(self, n_lat=1024, nr=256, w_over_T0="1/100", eta_max="1/50", rho_over_T0="1/40", ncell=8):
        self.t0 = time.time()
        K = self.K = kernel.Kernel("3/2", n_lat=n_lat, nr=nr, nphi=512, N=16, MT=(256, 2048, 16384), gap_tol=0.1,
                                   refine_depth=6, log=log)
        self.n_lat, self.nr, self.ncell = n_lat, nr, ncell
        self.wf, self.eta_max, self.rf = Fr(w_over_T0), Fr(eta_max), Fr(rho_over_T0)
        self.qe = K.qe
        self.T0lo, self.T0hi = K.T0_lo, K.T0_hi
        # lambda-independent admissibility of Lemma 9.3: T0 - t_1 < rho for eta <= eta_max, (1+eta) x < 1
        x = (1 - 2 * self.rf) ** 2
        if not ((1 + self.eta_max) * (1 - self.rf) ** 2 < 1 and (1 + self.eta_max) * x < 1):
            raise ValueError("Lemma 9.3 not applicable for these (rho, eta_max)")
        self.w = dn(fdn(self.wf) * self.T0lo)          # strip half-width in T (a fixed number <= w_frac T0)
        self.sinlo = np.maximum(dn(dn(K.sinK)), 0.0)    # Arb lower values of |sin(pi m/K)|

    # ---------------------------------------------------------------- data on boxes
    def boxes(self):
        K, qe = self.K, self.qe
        tL, tH = qe.tL, qe.tH
        B = K.lattice_boxes(range(K.n_lat))
        S = K.box_weights({k: B[k] for k in ("ia0", "ia1", "ib0", "ib1")} | {"parent": np.arange(B["ia0"].size)})
        live = ~S["empty"]
        keep = live & (S["Tup"] > dn(fdn(1 - 2 * self.rf) * self.T0lo))        # superset of {T > T0 - 2 rho}
        S = {k: v[keep] for k, v in S.items() if isinstance(v, np.ndarray) and v.shape[:1] == keep.shape}
        nb = S["ia0"].size
        # finest-level T bounds: upper at (a1, b1e), lower at (a0, b0)
        _, Tu = K._T_level(S["ia1"], S["ib1e"], 2)
        Tl, _ = K._T_level(S["ia0"], S["ib0"], 2)
        S["Tup"] = np.minimum(np.minimum(S["Tup"], Tu), self.T0hi)
        S["Tlo"] = Tl
        if np.any(S["ib0"] <= S["ia1"]):
            raise ArithmeticError("corner box with b0 <= a1")
        # theta enclosures
        lo_pts = np.stack([S["ia0"], S["ib0"]], 1)
        hi_pts = np.stack([S["ia1"], S["ib1"]], 1)
        pts, inv = np.unique(np.concatenate([lo_pts, hi_pts]), axis=0, return_inverse=True)
        inv = inv.ravel()
        S["plo"], S["phi"] = inv[:nb], inv[nb:]
        thL, thU, tbL, tbU = qe.profiles(pts[:, 0], pts[:, 1], K.nphi)
        th_lo, th_hi = K.theta(S, dict(thL=thL, thU=thU, tbL=tbL, tbU=tbU))
        a0, a1 = tL[S["ia0"]][:, None], tH[S["ia1"]][:, None]
        b0, b1 = tL[S["ib0"]][:, None], tH[S["ib1e"]][:, None]
        anyr = (a0 < K.tc_hi[None, 1:]) & (b1 > K.tc_lo[None, :-1])
        full = (a1 <= K.tc_lo[None, :-1]) & (b0 >= K.tc_hi[None, 1:])
        S["Shi"] = np.where(anyr, K.sin_sup(th_lo, th_hi, 1), 0.0)
        S["Slo"] = np.where(full, self.sin_inf(th_lo, th_hi), 0.0)
        S["anyr"] = anyr
        # ||s_1||^2 bound: cells c >= 1 with D_c^2 = 1/rho_c - 1/rho_{c+1}; cell 0 by the r-linear bound
        D2 = up(K.D * K.D)
        S["N0"] = self.cell0(S, 0)
        S["N"] = up(up(up(up(S["Shi"][:, 1:] ** 2) @ D2[1:]) * (1 + 2 ** -40)) + S["N0"])
        # L-ranges (F concave => L non-decreasing in a and b)
        S["Llo"], _ = self.Lrange(S["ia0"], S["ib0"])
        _, S["Lhi"] = self.Lrange(S["ia1"], S["ib1e"])
        # top-edge boxes
        A = K.A
        S["top"] = ((A["F_hi"][S["ib1"]] <= A["F_lo"][S["ia1"]]) & (A["F_lo"][S["ib0"]] >= A["F_hi"][S["ia0"]])
                    & (S["ib1"] > K.meta["jmax"]))          # b1 right of the maximiser s* of F
        self.S = S
        log("%d corner boxes (%d top-edge)  %.0fs" % (nb, int(S["top"].sum()), time.time() - self.t0))
        return S

    def sin_inf(self, lo, hi):
        """lower bound of inf of sin(2 pi theta) over [lo, hi] in [0, 1/2] (concave there: min at the endpoints;
        outward rounding to the grid k/(2K) only lowers the min)"""
        Kk = self.K.K
        kl = np.clip(np.floor(lo * (2 * Kk)).astype(np.int64), 0, Kk)
        kh = np.clip(np.ceil(hi * (2 * Kk)).astype(np.int64), 0, Kk)
        return np.minimum(self.sinlo[kl], self.sinlo[kh])

    def cell0(self, S, _):
        """int over kernel cell 0 of s_1^2/r^2 <= rho_1 (2 pi)^2 / (T_lo^2 (b0 - rho_1^2) Q_min)"""
        K, qe = self.K, self.qe
        tL, tH = qe.tL, qe.tH
        r1h, t1h = K.rc_hi[1], K.tc_hi[1]
        a0, a1, b0 = tL[S["ia0"]], tH[S["ia1"]], tL[S["ib0"]]
        reach = a0 < t1h
        den = np.maximum(dn(b0 - a1), 1e-300)
        sig = np.clip(up(np.maximum(up(t1h - a0), 0.0) / den), 0.0, 1.0)          # >= sigma of rho_1 for every orbit
        ok = (sig < 1.0) & (b0 > t1h)
        Qmin = np.where(ok, qe.Q(S["ia1"], S["ib1e"], np.where(ok, sig, 0.5), False), 0.0)   # Q non-incr. in a, b, sigma
        gap = dn(b0 - t1h)
        with np.errstate(divide="ignore"):
            v = up(up(r1h * up(4 * self.K.meta["pi_hi"] ** 2)) / dn(dn(dn(S["Tlo"] * S["Tlo"]) * np.maximum(gap, 0)) * Qmin))
        v = np.where(ok & (Qmin > 0) & (gap > 0), v, np.inf)
        return np.where(reach, v, 0.0)

    def Lrange(self, ia, ib):
        """interval of L(a, b) = (b F(a) - a F(b))/(b - a) at node pair (t_ia, t_ib), b > a"""
        A, qe = self.K.A, self.qe
        aL, aH, bL, bH = qe.tL[ia], qe.tH[ia], qe.tL[ib], qe.tH[ib]
        FaL, FaH, FbL, FbH = A["F_lo"][ia], A["F_hi"][ia], A["F_lo"][ib], A["F_hi"][ib]
        num_lo = dn(dn(bL * np.maximum(FaL, 0)) - up(aH * FbH))
        num_hi = up(up(bH * FaH) - dn(aL * np.maximum(FbL, 0)))
        d_lo, d_hi = dn(bL - aH), up(bH - aL)
        lo = np.where(num_lo > 0, dn(num_lo / d_hi), np.where(d_lo > 0, dn(num_lo / d_lo), -np.inf))
        hi = np.where(num_hi > 0, up(num_hi / d_lo), up(num_hi / d_hi))
        lo = np.where(ia == 0, 0.0, np.maximum(lo, 0.0))
        return lo, hi

    # ---------------------------------------------------------------- one lambda-subcell
    def subcell(self, e0, e1):
        """sup of F over eta in [e0, e1] (exact rationals), 0 <= e0 < e1 <= eta_max"""
        S, K = self.S, self.K
        nb, nr = S["ia0"].size, self.nr
        pi_hi = K.meta["pi_hi"]
        # t_1 = T0 / sqrt(1 + eta):  t1min <= t_1 <= t1max for all T0, eta in the subcell
        t1min = dn(self.T0lo / sqrt_up(fup(1 + e1)))
        t1max = up(self.T0hi / sqrt_dn(fdn(1 + e0)))
        gam = np.where((S["Tlo"] <= t1max) & (S["Tup"] >= t1min))[0]
        far = (S["Tup"] <= dn(t1min - self.w)) & np.isfinite(S["N"])
        strip = (~far) & (S["Tlo"] < t1max)
        # c_1 = (T/4 pi^2)/(1 - (1+eta) T^2/T0^2) <= at T_up, eta = e1, T0 = T0_lo  (far boxes: T_up < t1min)
        Tup = S["Tup"]
        q = up(up(fup(1 + e1) * up(Tup * Tup)) / dn(self.T0lo * self.T0lo))
        c1 = np.where(far, up(up(Tup / K.FP2_lo) / np.maximum(dn(1.0 - q), 1e-300)), 0.0)
        if np.any(far & (q >= 1)):
            raise ArithmeticError("far box with c_1 pole")
        # chi on the box: clip(T/T0 * 40 - 38) with rho = T0/40
        k1, k2 = fup(1 / self.rf), fdn((1 - 2 * self.rf) / self.rf)
        chi_hi = np.clip(up(up(k1 * Tup / self.T0lo) - k2), 0.0, 1.0)
        chi_lo = np.clip(dn(dn(fdn(1 / self.rf) * S["Tlo"] / self.T0hi) - fup((1 - 2 * self.rf) / self.rf)), 0.0, 1.0)
        # partner data: union over Gamma-boxes with overlapping L-range
        Ggam = gam[np.argsort(S["Llo"][gam])]
        topG = np.where(S["top"])[0]
        D2 = up(K.D * K.D)
        Fb = np.zeros(nb)
        ND = np.zeros(nb)
        for i in np.where(far)[0]:
            ov = Ggam[(S["Llo"][Ggam] <= S["Lhi"][i]) & (S["Lhi"][Ggam] >= S["Llo"][i])]
            NB = S["N"][i]
            if ov.size == 0:
                nd = NB                                      # no partner possible: d_1 = s_1
            else:
                NP = np.max(S["N"][ov])
                crude = up(up(sqrt_up(NB) + up(chi_hi[i] * sqrt_up(NP))) ** 2)
                # is the subtraction certain on every line of B and every lambda of the subcell?
                cand = topG[(S["Llo"][topG] >= S["Lhi"][i]) & (S["Tlo"][topG] > t1max)]
                meets = cand.size > 0
                PSlo = np.min(S["Slo"][ov], 0)
                PShi = np.max(S["Shi"][ov], 0)
                dcell = np.maximum(up(S["Shi"][i] - dn(chi_lo[i] * PSlo)), up(up(chi_hi[i] * PShi) - S["Slo"][i]))
                if not meets:
                    dcell = np.maximum(dcell, S["Shi"][i])
                dcell = np.where(S["anyr"][i] | (PShi > 0), dcell, 0.0)
                c0 = up(up(sqrt_up(S["N0"][i]) + up(chi_hi[i] * sqrt_up(np.max(S["N0"][ov])))) ** 2)
                nd_cell = up(up(up(dcell[1:] ** 2) @ D2[1:]) * (1 + 2 ** -40)) + c0
                nd = min(crude, nd_cell)
            area = up(up(self.qe.tH[S["ia1"][i]] - self.qe.tL[S["ia0"][i]]) * up(self.qe.tH[S["ib1e"][i]] - self.qe.tL[S["ib0"][i]]))
            Fb[i] = up(up(up(S["Wd0"][i] * area) * c1[i]) * nd)
            ND[i] = nd
        self.last = dict(far=far, c1=c1, nd=ND, chi_hi=chi_hi, chi_lo=chi_lo)
        total = up(K.C32 * up(np.sum(Fb) * (1 + 2 ** -40)))
        # boxes that pass the far T-test but have N = inf are routed to the strip (counted; REVIEW-STEP2 Sect. 8 minor 4)
        far_inf = int(np.sum((S["Tup"] <= dn(t1min - self.w)) & ~np.isfinite(S["N"])))
        return dict(eta_lo=str(e0), eta_hi=str(e1), t1min=t1min, t1max=t1max, gamma_boxes=int(gam.size),
                    far_boxes=int(far.sum()), strip_boxes=int(strip.sum()), far_inf_N_to_strip=far_inf, F_bound=total,
                    F_top_boxes=[[int(S["ia0"][j]), int(S["ib0"][j]), float(K.C32 * Fb[j])] for j in np.argsort(-Fb)[:5]])


def main():
    kw = json.loads(sys.argv[1]) if len(sys.argv) > 1 else {}
    out = kw.pop("out", "")
    C = Corner(**kw)
    C.boxes()
    em = C.eta_max
    cuts = [Fr(0)] + [em * Fr(j, C.ncell) for j in range(1, C.ncell + 1)]
    rows = []
    for e0, e1 in zip(cuts[:-1], cuts[1:]):
        r = C.subcell(e0, e1)
        rows.append(r)
        print(json.dumps(r), flush=True)
    srcs = [os.path.abspath(__file__)] + [ROOT + "/damping/cert/" + f for f in ("ivl.py", "arbprep.py", "qeval.py", "kernel.py")]
    rec = dict(what="rigorous upper bound of sup_{eta in ]0, eta_max]} F_lambda (far part of Tr C_lambda, Lemma 9.3)",
               params=dict(n_lat=C.n_lat, nr=C.nr, w_over_T0=str(C.wf), eta_max=str(C.eta_max), rho_over_T0=str(C.rf),
                           ncell=C.ncell),
               T0_lo=C.T0lo, T0_hi=C.T0hi, w=C.w, corner_boxes=int(C.S["ia0"].size),
               inf_N_boxes=int(np.sum(~np.isfinite(C.S["N"]))),
               sup_F_bound=max(r["F_bound"] for r in rows), subcells=rows,
               sources={os.path.relpath(p, ROOT): sha(p) for p in srcs},
               arbprep_cache=C.K.meta["cache_file"], arbprep_cache_sha256=C.K.meta["cache_sha256"],
               seconds=round(time.time() - C.t0, 1))
    print(json.dumps(dict(sup_F_bound=rec["sup_F_bound"], seconds=rec["seconds"])), flush=True)
    if out:
        json.dump(rec, open(os.path.join(HERE, out), "w"), indent=1)


if __name__ == "__main__":
    main()
