"""Self-contained rigorous corner + strip trace certifier with Tightened Lemma NC v2, S2/S5/S10 guards.

Phase 2 v2 copy (`damping/embedded_cert/mid/phase2_v2/nc_strip.py`):
  * Pins the reviewed Track A v4 step-1 modules (damping/cert/{ivl,arbprep,qeval,kernel}.py) by exact SHA-256;
  * S5 fix: explicitly asserts Tc > up(xi * T0_hi) before applying the filtered c_E region in compute_cE();
  * S10 fix: NaN-safe log1p_up, sin_inf, fmin_safe/fmax_safe, finite c_E checks, and zero-division guards;
  * M2 consistency fix: signed Lrange with internal d_lo > 0 gate.
"""
import hashlib
import json
import math
import os
import sys
import time
from fractions import Fraction as Fr

sys.dont_write_bytecode = True
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ.setdefault(_v, "1")

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(HERE))))

# Reviewed Track A v4 step-1 sources (exact per-cell qeval pad; BLAS-free matvec_up CW)
PINNED_V4 = {
    "damping/cert/ivl.py": "1f9de5e6e73e9047cb51752aada01552381235029103644d8080f1012871ba6a",
    "damping/cert/arbprep.py": "df484fa74bcd2c22cd8e41e8aaa6b2f547c30917b4e28f6535311c99c494563a",
    "damping/cert/qeval.py": "d27a501173bf7d2226a1dc5b635039aa34da1a33244b238685f3ad6bbdbd012a",
    "damping/cert/kernel.py": "126251eeb27d4ff9a3ae394558d3843341866e5e2b5d112a723ee0ca191515a9",
}
PINNED_SRCS = [os.path.join(ROOT, _p) for _p in PINNED_V4]
sys.path.insert(0, os.path.join(ROOT, "damping", "cert"))

import numpy as np  # noqa: E402
import ivl  # noqa: E402
import arbprep  # noqa: E402
import qeval  # noqa: E402
import kernel  # noqa: E402
from ivl import up, dn  # noqa: E402

for _m in (ivl, arbprep, qeval, kernel):
    _p = os.path.relpath(os.path.abspath(_m.__file__), ROOT)
    if PINNED_V4.get(_p) != hashlib.sha256(open(_m.__file__, "rb").read()).hexdigest():
        raise ImportError("step-1 module %s is not the pinned v4 source" % _p)


def log(*a):
    print(*a, file=sys.stderr, flush=True)


def sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()


def fmin_safe(a, b):
    """NaN-safe scalar minimum: fails closed if either operand is NaN (Claude S10)."""
    af, bf = float(a), float(b)
    if math.isnan(af) or math.isnan(bf):
        raise ArithmeticError("NaN encountered in fmin_safe")
    return af if af <= bf else bf


def fmax_safe(a, b):
    """NaN-safe scalar maximum: fails closed if either operand is NaN (Claude S10)."""
    af, bf = float(a), float(b)
    if math.isnan(af) or math.isnan(bf):
        raise ArithmeticError("NaN encountered in fmax_safe")
    return af if af >= bf else bf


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


def p32_up(x):
    return up(x * sqrt_up(x))


def p32_dn(x):
    return dn(x * sqrt_dn(x))


def log1p_up(y):
    """upper bound of max(log y, 0) via log y <= 64 (y^(1/64) - 1), square roots rounded up (NaN-safe, S10)"""
    yf = float(y)
    if math.isnan(yf):
        raise ArithmeticError("NaN passed to log1p_up")
    if not (yf > 1.0):
        return 0.0
    z = yf
    for _ in range(6):
        z = sqrt_up(z)
    return up(64.0 * up(z - 1.0))


def sum_dir(P, rnd):
    """directed pairwise tree sum over the last axis (exact induction, no error model, no BLAS)"""
    P = np.asarray(P, dtype=float)
    if P.shape[-1] == 0:
        return np.zeros(P.shape[:-1], dtype=float)
    while P.shape[-1] > 1:
        if P.shape[-1] % 2:
            P = np.concatenate([P, np.zeros(P.shape[:-1] + (1,))], axis=-1)
        P = rnd(P[..., 0::2] + P[..., 1::2])
    return P[..., 0]


def cumsum_dir(x, rnd):
    """directed Hillis-Steele prefix sums over the last axis"""
    x = np.array(x, dtype=float)
    k = 1
    while k < x.shape[-1]:
        x[..., k:] = rnd(x[..., k:] + x[..., :-k])
        k *= 2
    return x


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


def Q_lo_safe(qe, ia, ib, sig):
    """Rigorous lower bound of Q_{a,b}(sigma) fixing REVIEW-BATCH4 S2:
    calls qe.Q only where ib > ia; uses circular-orbit lower bound qn_lo[ib] where ib <= ia."""
    ia_b, ib_b, sig_b = np.broadcast_arrays(np.asarray(ia), np.asarray(ib), np.asarray(sig, dtype=float))
    out = np.empty(ia_b.shape, dtype=float)
    ok = ib_b > ia_b
    if np.any(ok):
        out[ok] = qe.Q(ia_b[ok], ib_b[ok], sig_b[ok], False)
    if np.any(~ok):
        out[~ok] = qe.qn_lo[ib_b[~ok]]
    return out


def cE_diag(K, ia0, ib1e):
    """Lemma CE-d: rigorous lower bound of d_E T on boxes with lower a-node ia0 and upper b-node ib1e"""
    A = K.A
    pi_lo = K.meta["pi_lo"]
    q0 = A["U_hi"][ia0]
    g = np.maximum(A["BL_lo"][np.minimum(ib1e, len(A["BL_lo"]) - 1)], 0.0)
    q52 = up(up(q0 * q0) * sqrt_up(q0))
    return dn(dn(dn(pi_lo * 0.5) * g) / q52)


# Explicit rational / outward-rounded constants for Tightened Lemma NC v2 (LEMMA_NC.md)
E_LO = fdn(Fr(2718281828, 10 ** 9))
E_HI = fup(Fr(2718281829, 10 ** 9))
U0_HI = fup(Fr(392156, 10 ** 5))        # > unique root u_0 in (3.92155, 3.92156) of log(1+u) = 2u/(1+u)
CH_HI = fup(Fr(80475, 10 ** 5))         # > log(1+u_0)/sqrt(u_0) = 2 sqrt(u_0)/(1+u_0) ~ 0.804742
C_B0 = fup(Fr(146, 21))                 # >= 44/7 + 2/3
C_BL = fup(Fr(4, 3))
C_B3 = fup(Fr(128, 21))
C_SH = fup(Fr(32, 3))
ETA_CS_Q = Fr(1, 20)
CS1_HI = fup(1 + ETA_CS_Q)              # >= 1 + eta_cs = 21/20
CS2_HI = fup(1 + 1 / ETA_CS_Q)          # = 21.0 (exact)
SQRT2_HI = fup(Fr(14142135623730952, 10 ** 16))   # > sqrt(2)
TWOTHIRDS_HI = fup(Fr(2, 3))
NU_GRID_Q = (
    Fr(1, 8), Fr(1, 12), Fr(1, 16), Fr(1, 24), Fr(1, 32),
    Fr(1, 48), Fr(1, 64), Fr(1, 96), Fr(1, 128), Fr(1, 256),
)
NU_GRID = [(fup(q), fdn(q * (1 - q))) for q in NU_GRID_Q]


class MidCert:
    M_PHI = 256
    J_TAU = 64

    def __init__(self, xi, zeta, n_lat=1024, nr=256, w_over_T0="1/800", eta_max="9/40", ncell=80, nstep=64, Mphi=256):
        self.t0 = time.time()
        self.K = kernel.Kernel(
            "3/2", n_lat=n_lat, nr=nr, nphi=512, N=16, MT=(256, 2048, 16384),
            gap_tol=0.1, refine_depth=6, log=log
        )
        self.n_lat, self.nr, self.ncell = n_lat, nr, ncell
        self.wf, self.eta_max = Fr(w_over_T0), Fr(eta_max)
        self.xi, self.zeta = Fr(xi), Fr(zeta)
        self.qe = self.K.qe
        self.T0lo, self.T0hi = self.K.T0_lo, self.K.T0_hi
        if not (0 < self.xi < 1 and self.zeta > 0 and (1 + self.eta_max) * (self.xi + self.zeta) ** 2 < 1):
            raise ValueError("cut-off not admissible: need (1 + eta_hi)(xi + zeta)^2 < 1")
        self.w = dn(fdn(self.wf) * self.T0lo)
        self.sinlo = np.maximum(dn(dn(self.K.sinK)), 0.0)
        self.nstep, self.Mphi = nstep, Mphi
        self.nc_consts = {}
        self.h1_consts = {}

    # ---------------------------------------------------------------- boxes and enclosures
    def sin_inf(self, lo, hi):
        lo = np.asarray(lo, dtype=float)
        hi = np.asarray(hi, dtype=float)
        if not (np.all(np.isfinite(lo)) and np.all(np.isfinite(hi))):
            raise ArithmeticError("non-finite theta in sin_inf")
        Kk = self.K.K
        kl = np.clip(np.floor(lo * (2 * Kk)).astype(np.int64), 0, Kk)
        kh = np.clip(np.ceil(hi * (2 * Kk)).astype(np.int64), 0, Kk)
        return np.minimum(self.sinlo[kl], self.sinlo[kh])

    def cell0(self, S):
        K, qe = self.K, self.qe
        tL, tH = qe.tL, qe.tH
        r1h, t1h = K.rc_hi[1], K.tc_hi[1]
        a0, a1, b0 = tL[S["ia0"]], tH[S["ia1"]], tL[S["ib0"]]
        reach = a0 < t1h
        den = np.maximum(dn(b0 - a1), 1e-300)
        sig = np.clip(up(np.maximum(up(t1h - a0), 0.0) / den), 0.0, 1.0)
        ok = (sig < 1.0) & (b0 > t1h)
        Qmin = np.where(ok, Q_lo_safe(qe, S["ia1"], S["ib1e"], np.where(ok, sig, 0.5)), 0.0)
        gap = dn(b0 - t1h)
        pi2 = up(K.meta["pi_hi"] * K.meta["pi_hi"])
        num = up(r1h * up(4.0 * pi2))
        with np.errstate(divide="ignore", over="ignore"):
            v = up(num / dn(dn(dn(S["Tlo"] * S["Tlo"]) * np.maximum(gap, 0.0)) * Qmin))
        v = np.where(ok & (Qmin > 0) & (gap > 0), v, np.inf)
        return np.where(reach, v, 0.0)

    def Lrange(self, ia, ib):
        """Signed rigorous enclosure of L(a, b) = (b F(a) - a F(b)) / (b - a) with internal d_lo > 0 gate."""
        A, qe = self.K.A, self.qe
        aL, aH, bL, bH = qe.tL[ia], qe.tH[ia], qe.tL[ib], qe.tH[ib]
        FaL, FaH, FbL, FbH = A["F_lo"][ia], A["F_hi"][ia], A["F_lo"][ib], A["F_hi"][ib]
        bFa_lo = np.where(FaL >= 0.0, dn(bL * FaL), dn(bH * FaL))
        bFa_hi = np.where(FaH >= 0.0, up(bH * FaH), up(bL * FaH))
        aFb_lo = np.where(FbL >= 0.0, dn(aL * FbL), dn(aH * FbL))
        aFb_hi = np.where(FbH >= 0.0, up(aH * FbH), up(aL * FbH))
        num_lo = dn(bFa_lo - aFb_hi)
        num_hi = up(bFa_hi - aFb_lo)
        d_lo, d_hi = dn(bL - aH), up(bH - aL)
        sep = d_lo > 0.0
        d_lo_s = np.where(sep, d_lo, 1.0)
        d_hi_s = np.where(d_hi > 0.0, d_hi, 1.0)
        lo = np.where(sep, np.where(num_lo >= 0.0, dn(num_lo / d_hi_s), dn(num_lo / d_lo_s)), -np.inf)
        hi = np.where(sep, np.where(num_hi >= 0.0, up(num_hi / d_lo_s), up(num_hi / d_hi_s)), np.inf)
        lo = np.where(ia == 0, 0.0, np.maximum(lo, 0.0))
        return lo, hi

    def Lc_lo(self, ia):
        """lower bound of L_c(a) = F(a) - a F'(a) at node ia, clamped at 0"""
        A, qe = self.K.A, self.qe
        Fp = A["Fp_hi"][ia]
        aF = np.where(Fp >= 0, up(qe.tH[ia] * Fp), up(qe.tL[ia] * Fp))
        return np.maximum(dn(A["F_lo"][ia] - aF), 0.0)

    def Lc_hi(self, ic):
        """upper bound of L_c(t_c) = F(t_c) - t_c F'(t_c), using F'(t_c) >= chord slope on [t_c, t_{c+1}]"""
        A, qe = self.K.A, self.qe
        c1 = np.minimum(ic + 1, qe.tH.size - 1)
        num_lo = dn(A["F_lo"][c1] - A["F_hi"][ic])
        d_lo, d_hi = dn(qe.tL[c1] - qe.tH[ic]), up(qe.tH[c1] - qe.tL[ic])
        with np.errstate(divide="ignore", invalid="ignore"):
            slope_lo = np.where(num_lo >= 0, dn(num_lo / d_hi), dn(num_lo / d_lo))
            negtf = np.where(slope_lo >= 0, -dn(qe.tL[ic] * slope_lo), up(qe.tH[ic] * (-slope_lo)))
            v = up(A["F_hi"][ic] + negtf)
        return np.where((c1 > ic) & (d_lo > 0) & np.isfinite(v), v, np.inf)

    def boxes(self):
        K, qe = self.K, self.qe
        tL, tH = qe.tL, qe.tH
        B = K.lattice_boxes(range(K.n_lat))
        S = K.box_weights({k: B[k] for k in ("ia0", "ia1", "ib0", "ib1")} | {"parent": np.arange(B["ia0"].size)})
        live = ~S["empty"]
        keep = live & (S["Tup"] > dn(fdn(self.xi) * self.T0lo))
        S = {k: v[keep] for k, v in S.items() if isinstance(v, np.ndarray) and v.shape[:1] == keep.shape}
        nb = S["ia0"].size
        _, Tu = K._T_level(S["ia1"], S["ib1e"], 2)
        Tl, _ = K._T_level(S["ia0"], S["ib0"], 2)
        S["Tup"] = np.minimum(np.minimum(S["Tup"], Tu), self.T0hi)
        S["Tlo"] = Tl
        S["diag"] = S["ib0"] <= S["ia1"]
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
        D2 = up(K.D * K.D)
        S["N0"] = self.cell0(S)
        S["N"] = up(sum_dir(up(up(S["Shi"][:, 1:] * S["Shi"][:, 1:]) * D2[1:]), up) + S["N0"])
        S["Llo"], _ = self.Lrange(S["ia0"], S["ib0"])
        S["Llo"] = np.where(S["diag"], np.maximum(S["Llo"], self.Lc_lo(S["ia0"])), S["Llo"])
        _, S["Lhi"] = self.Lrange(S["ia1"], S["ib1e"])
        need = S["ib1e"] <= S["ia1"]
        S["Lhi"] = np.where(need, self.Lc_hi(S["ib1e"]), S["Lhi"])
        A = K.A
        S["top"] = (
            (A["F_hi"][S["ib1"]] <= A["F_lo"][S["ia1"]])
            & (A["F_lo"][S["ib0"]] >= A["F_hi"][S["ia0"]])
            & (S["ib1"] > K.meta["jmax"])
        )
        self.S = S
        log("%d corner boxes (%d top-edge, %d diag, %d ib1e<=ia1)  %.0fs" % (
            nb, int(S["top"].sum()), int(S["diag"].sum()), int(need.sum()), time.time() - self.t0
        ))
        return S

    # ---------------------------------------------------------------- c_E
    def step_probs(self):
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
        S, qe, A = self.S, self.qe, self.K.A
        M, J = self.Mphi, self.nstep
        if not hasattr(self, "_P"):
            self._P = self.step_probs()
        P = self._P
        sl = A["sig%d_lo" % M]
        dph_lo = A["dphi%d" % M][0]
        ia0, ib0, ia1, ib1e = S["ia0"][idx], S["ib0"][idx], S["ia1"][idx], S["ib1e"][idx]
        if np.any(ib0 <= ia0):
            raise ArithmeticError("cE_boxes requires ib0 > ia0")
        Qu = qe.Q(ia0[:, None], ib0[:, None], sl[None, :M], True)
        Qm32 = dn(1.0 / up(Qu * sqrt_up(Qu)))
        tau = (np.arange(1, J + 1) / J)[None, :]
        a1h, b1h = qe.tH[ia1][:, None], qe.tH[ib1e][:, None]
        ts = up(a1h + up(up(b1h - qe.tL[ia1][:, None]) * tau))
        cell = np.clip(np.searchsorted(qe.tL, ts, side="right") - 1, 0, qe.n - 1)
        g = np.maximum(A["BL_lo"][cell], 0.0)
        hstep = dn(g * dn(1.0 - tau))
        E = np.empty((len(idx), M))
        for m in range(M):
            E[:, m] = sum_dir(dn(hstep * P[m]), dn)
        daT = dn(0.5 * dn(sum_dir(dn(Qm32 * E), dn) * dph_lo))
        Qa = qe.Qa_up(ia0, ib0)
        res = dn(dn(2.0 * daT) / Qa)
        if not np.all(np.isfinite(res)):
            raise ArithmeticError("non-finite value in cE_boxes")
        return res

    def compute_cE(self):
        S = self.S
        t1min_all = dn(self.T0lo / sqrt_up(fup(1 + self.eta_max)))
        far_all = (S["Tup"] <= dn(t1min_all - self.w)) & np.isfinite(S["N"])
        if not np.any(~far_all):
            raise ArithmeticError("empty non-far region in compute_cE")
        Tc = float(np.min(S["Tlo"][~far_all]))
        # Claude S5 fix: c_E is evaluated over the corner-filtered box set {Tup > xi * T0_lo},
        # so {T >= Tc} is completely covered iff Tc > xi * T0 (enforced conservatively via Tc > up(xi * T0_hi)).
        xi_T0_hi = up(fup(self.xi) * self.T0hi)
        if not (math.isfinite(Tc) and Tc > xi_T0_hi):
            raise ArithmeticError("c_E corner coverage precondition failed: Tc=%r <= xi*T0_hi=%r" % (Tc, xi_T0_hi))
        assert Tc > xi_T0_hi
        reg = np.where(S["Tup"] >= Tc)[0]
        if reg.size == 0:
            raise ArithmeticError("empty c_E region in compute_cE")
        rd = S["diag"][reg]
        cEb = np.empty(reg.size)
        if (~rd).any():
            cEb[~rd] = self.cE_boxes(reg[~rd])
        if rd.any():
            cEb[rd] = cE_diag(self.K, S["ia0"][reg[rd]], S["ib1e"][reg[rd]])
        if not np.all(np.isfinite(cEb)):
            raise ArithmeticError("non-finite c_E box value in compute_cE")
        cE = float(np.min(cEb))
        log("c_E on %d boxes (%d diagonal; T_up >= %.6f > xi*T0_hi=%.6f): min %.4f" % (
            reg.size, int(rd.sum()), Tc, xi_T0_hi, cE
        ))
        if not (math.isfinite(cE) and cE > 0.0):
            raise ArithmeticError("c_E not positive")
        return cE, Tc, int(reg.size), int(rd.sum())

    # ---------------------------------------------------------------- tables for H1-s and NC
    def mu_table(self):
        if hasattr(self, "_mu"):
            return self._mu
        A, qe = self.K.A, self.qe
        n = qe.tH.size
        mu = np.full(n, np.inf)
        c = np.arange(n)
        for e in range(13):
            k = 2 ** e
            ok = c >= k
            ck = np.where(ok, c - k, 0)
            with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
                v = up(up(A["U_hi"][ck] - A["qn_lo"][c]) / dn(qe.tL[c] - qe.tH[ck]))
            mu = np.where(ok & (v < mu), v, mu)
        mu[0] = np.inf
        self._mu = mu
        return mu

    def sig_tables(self):
        if hasattr(self, "_sigt"):
            return self._sigt
        A, M, J = self.K.A, self.M_PHI, self.J_TAU
        sl, sh = A["sig%d_lo" % M], A["sig%d_hi" % M]
        dph = float(A["dphi%d" % M][1])
        Pbar = np.zeros((M, J))
        taus = [Fr(j, J) for j in range(J + 1)]
        for m in range(M):
            s0, s1 = Fr(float(sl[m])), Fr(float(sh[m + 1]))
            for j in range(J):
                x0, x1 = taus[j], taus[j + 1]
                tot = Fr(0)
                lo, hi = x0, min(x1, s0)
                if s0 > 0 and hi > lo:
                    tot += (hi * hi - lo * lo) / s0
                lo, hi = max(x0, s0), min(x1, s1)
                if hi > lo:
                    tot += 2 * (hi - lo)
                lo, hi = max(x0, s1), x1
                if s1 < 1 and hi > lo:
                    tot += ((1 - lo) ** 2 - (1 - hi) ** 2) / (1 - s1)
                Pbar[m, j] = fup(tot)
        self._sigt = dict(sl=sl, sh=sh, dph=dph, Pbar=Pbar)
        return self._sigt

    def Qcell(self, idx):
        """Lower bounds of Q_{a,b}(sigma) on every phi-cell, using Q_lo_safe (fixes REVIEW-BATCH4 S2)."""
        if not hasattr(self, "_Qc"):
            self._Qc = {}
        S, qe = self.S, self.qe
        miss = [int(i) for i in idx if int(i) not in self._Qc]
        if miss:
            t = self.sig_tables()
            mi = np.array(miss)
            Q = Q_lo_safe(qe, S["ia1"][mi][:, None], S["ib1e"][mi][:, None], t["sh"][None, 1:])
            for k, i in enumerate(miss):
                self._Qc[i] = np.maximum(Q[k], 0.0)
        return np.array([self._Qc[int(i)] for i in idx])

    def eps_range(self, idx):
        A, qe, S = self.K.A, self.qe, self.S

        def eps(ia, ib, upper):
            aL, aH, bL, bH = qe.tL[ia], qe.tH[ia], qe.tL[ib], qe.tH[ib]
            if upper:
                num = up(A["F_hi"][ib] - A["F_lo"][ia])
                return up(np.maximum(num, 0.0) / dn(2.0 * dn(bL - aH)))
            num = dn(A["F_lo"][ib] - A["F_hi"][ia])
            return np.maximum(dn(np.maximum(num, 0.0) / up(2.0 * up(bH - aL))), 0.0)

        with np.errstate(divide="ignore", invalid="ignore"):
            e_hi = eps(S["ia0"][idx], S["ib0"][idx], True)
            e_lo = eps(S["ia1"][idx], S["ib1e"][idx], False)
        sep = dn(qe.tL[S["ib0"][idx]] - qe.tH[S["ia0"][idx]]) > 0
        e_hi = np.where(sep, np.minimum(e_hi, S["eps"][idx]), S["eps"][idx])
        e_lo = np.where(dn(qe.tH[S["ib1e"][idx]] - qe.tL[S["ia1"][idx]]) > 0, e_lo, 0.0)
        return e_lo, e_hi

    # ---------------------------------------------------------------- far subcell (Lemma F)
    def subcell(self, e0, e1):
        S, K = self.S, self.K
        nb = S["ia0"].size
        t1min = dn(self.T0lo / sqrt_up(fup(1 + e1)))
        t1max = up(self.T0hi / sqrt_dn(fdn(1 + e0)))
        gam = np.where((S["Tlo"] <= t1max) & (S["Tup"] >= t1min))[0]
        far = (S["Tup"] <= dn(t1min - self.w)) & np.isfinite(S["N"])
        strip = (~far) & (S["Tlo"] < t1max)
        Tup = S["Tup"]
        q = up(up(fup(1 + e1) * up(Tup * Tup)) / dn(self.T0lo * self.T0lo))
        c1 = np.where(far, up(up(Tup / K.FP2_lo) / np.maximum(dn(1.0 - q), 1e-300)), 0.0)
        if np.any(far & (q >= 1)):
            raise ArithmeticError("far box with c_1 pole")
        k1, k2 = fup(1 / self.zeta), fdn(self.xi / self.zeta)
        chi_hi = np.clip(up(up(up(k1 * Tup) / self.T0lo) - k2), 0.0, 1.0)
        chi_lo = np.clip(dn(dn(dn(fdn(1 / self.zeta) * S["Tlo"]) / self.T0hi) - fup(self.xi / self.zeta)), 0.0, 1.0)
        Ggam = gam[np.argsort(S["Llo"][gam])]
        topG = np.where(S["top"])[0]
        D2 = up(K.D * K.D)
        Fb = np.zeros(nb)
        for i in np.where(far)[0]:
            ov = Ggam[(S["Llo"][Ggam] <= S["Lhi"][i]) & (S["Lhi"][Ggam] >= S["Llo"][i])]
            NB = S["N"][i]
            if ov.size == 0:
                nd = NB
            else:
                NP = float(np.max(S["N"][ov]))
                sr = up(sqrt_up(NB) + up(chi_hi[i] * sqrt_up(NP)))
                crude = up(sr * sr)
                cand = topG[(S["Llo"][topG] >= S["Lhi"][i]) & (S["Tlo"][topG] > t1max)]
                meets = cand.size > 0
                PSlo = np.min(S["Slo"][ov], 0)
                PShi = np.max(S["Shi"][ov], 0)
                dcell = np.maximum(up(S["Shi"][i] - dn(chi_lo[i] * PSlo)), up(up(chi_hi[i] * PShi) - S["Slo"][i]))
                if not meets:
                    dcell = np.maximum(dcell, S["Shi"][i])
                dcell = np.where(S["anyr"][i] | (PShi > 0), dcell, 0.0)
                sr0 = up(sqrt_up(S["N0"][i]) + up(chi_hi[i] * sqrt_up(float(np.max(S["N0"][ov])))))
                c0 = up(sr0 * sr0)
                nd_cell = up(sum_dir(up(up(dcell[1:] * dcell[1:]) * D2[1:]), up) + c0)
                nd = fmin_safe(crude, nd_cell)
            area = up(up(self.qe.tH[S["ia1"][i]] - self.qe.tL[S["ia0"][i]]) * up(self.qe.tH[S["ib1e"][i]] - self.qe.tL[S["ib0"][i]]))
            Fb[i] = up(up(up(S["Wd0"][i] * area) * c1[i]) * nd)
        total = up(K.C32 * sum_dir(Fb, up))
        far_inf = int(np.count_nonzero((S["Tup"] <= dn(t1min - self.w)) & ~np.isfinite(S["N"])))
        return dict(
            eta_lo=str(e0), eta_hi=str(e1), t1min=t1min, t1max=t1max, gamma_boxes=int(gam.size),
            far_boxes=int(far.sum()), strip_boxes=int(strip.sum()), far_inf_N_to_strip=far_inf, F_bound=total
        )

    # ---------------------------------------------------------------- M-part bounds
    def bM_H0p(self, i, ov, a_lo, a_hi, b_lo, b_hi, bma, m_lo, m_hi, Q1, Tlo, t1min, Dmax, cE, kap, phip, ell):
        """Lemma H0' on non-diagonal box i, with S2-safe Q_lo_safe; returns inf if H0 data are degenerate."""
        S, qe = self.S, self.qe
        pi_hi = self.K.meta["pi_hi"]
        ap_lo = float(np.min(qe.tL[S["ia0"][ov]]))
        ap_hi = float(np.max(qe.tH[S["ia1"][ov]]))
        bp_lo = fmax_safe(b_lo, float(np.min(qe.tL[S["ib0"][ov]])))
        Qh = float(Q_lo_safe(qe, np.array([S["ia1"][i]]), np.array([S["ib1e"][i]]), 0.5)[0])
        sig = fmin_safe(up(up(m_hi - ap_lo) / dn(bp_lo - ap_hi)), 1.0) if bp_lo > ap_hi else 1.0
        Qm = float(np.min(Q_lo_safe(qe, S["ia1"][ov], S["ib1e"][ov], sig)))
        bpm = dn(bp_lo - m_hi)
        if not (bma > 0 and bpm > 0 and m_lo > 0 and Qh > 0 and Qm > 0 and Q1 > 0 and cE > 0):
            return np.inf
        c = dn(dn(bma * fmin_safe(Qh, Qm)) * 0.5)
        if not c > 0:
            return np.inf
        k = up(up(2.0 * pi_hi) / Tlo)
        k2 = up(k * k)
        B1 = up(up(2.0 * pi_hi) * up(
            up(1.0 / dn(Tlo * sqrt_dn(dn(dn(bma * 0.5) * Qh))))
            + up(1.0 / dn(t1min * sqrt_dn(dn(bpm * Qm))))
        ))
        gp = up(1.0 / dn(t1min * sqrt_dn(dn(bpm * Qm))))
        CR = up(up(4.0 * sqrt_up(b_hi)) / dn(bma * Q1))
        h1 = up(up(up(up(4.0 * SQRT2_HI) * up(B1 * k)) * sqrt_up(a_hi)) / c)
        h2 = up(up(up(2.0 * k2) * up(CR * CR)) / sqrt_dn(m_lo))
        c3 = dn(c * dn(c * c))
        if not c3 > 0:
            return np.inf
        h3 = up(up(up(4.0 * k2) * sqrt_up(m_hi)) / c3)
        h4 = up(up(up(4.0 * k2) * up(sqrt_up(m_hi) * up(gp * gp))) + up(k2 / dn(2.0 * sqrt_dn(m_lo))))
        dEm = up(Dmax / cE)
        ap_low = dn(a_lo - up(up(2.0 * up(dEm * a_hi)) / dn(bma * Qm)))
        h1p = up(up(up(8.0 * k2) * a_hi) / dn(dn(c * c) * sqrt_dn(ap_low))) if ap_low > 0 else np.inf
        Lint = fmin_safe(up(up(h1 / cE) * up(2.0 * sqrt_up(ell))), up(up(h1p / cE) * ell))
        cR = dn(dn(bma * Q1) * 0.5)
        cR3 = dn(cR * dn(cR * cR))
        if not cR3 > 0:
            return np.inf
        bmm = up(b_hi - m_lo)
        Ku = up(up(up(2.0 * bmm) * cR) / b_hi)
        if dEm > 0.0:
            y = up(Ku / dEm)
            lg = log1p_up(y)
            JdE = up(up(up(2.0 * up(dEm * up(b_hi * b_hi))) / cR3) * up(1.0 + lg))
        else:
            JdE = 0.0
        Rc_a = up(up(4.0 * a_hi) / dn(c * c))
        Rc_b = up(up(dEm * m_hi) / c3)
        Rc = up(up(up(4.0 * bmm) * up(Rc_a + Rc_b)) + JdE)
        Rc = up(Rc + up(up(up(CR * CR) * up(dEm * b_hi)) / dn(bma * Q1)))
        Rc = up(up(k2 / p32_dn(m_lo)) * Rc)
        Rint = up(up(fmin_safe(h2, Rc) / cE) * ell)
        inner = up(up(Lint + Rint) + up(ell * up(up(up(h3 * Dmax) / dn(cE * cE)) + up(h4 * Dmax))))
        b = up(up(phip * kap) * inner)
        if math.isnan(float(b)):
            raise ArithmeticError("NaN in bM_H0p on box %d" % int(i))
        return b

    def bM_H1s(self, i, ov, a_lo, a_hi, b_lo, b_hi, bma, m_lo, ap_lo, Q1, Tlo, t1min, Dmax, cE, kap, phip, ell):
        """Lemma H1-s on non-diagonal box i, with S2-safe Qcell, zero double roundings, and S10 NaN guards."""
        qe = self.qe
        pi_hi = self.K.meta["pi_hi"]
        if not (a_lo > 0 and bma > 0 and Q1 > 0 and m_lo > 0 and b_lo > 0 and cE > 0 and len(ov)):
            return np.inf
        dEm = up(Dmax / cE)
        if not (dEm > 0.0):
            return np.inf
        cab = up(up(2.0 * dEm) / dn(bma * Q1))
        if not (cab > 0.0 and cab < 0.5):
            return np.inf
        al, be = up(cab * a_hi), up(cab * b_hi)
        apl = fmax_safe(dn(a_lo * dn(1.0 - cab)), ap_lo)
        mu = self.mu_table()
        J = self.J_TAU
        tj = np.arange(J) / J
        xs = dn(apl + dn(bma * tj))
        cs = np.searchsorted(qe.tH, xs, side="right") - 1
        if np.any(cs < 1):
            return np.inf
        Mq = mu[cs]
        if not np.all(np.isfinite(Mq)):
            return np.inf
        t = self.sig_tables()
        Qlo = np.min(self.Qcell(np.concatenate([[i], np.asarray(ov)])), axis=0)
        if not np.all(Qlo > 0):
            return np.inf
        Pb = t["Pbar"]
        om_tj = 1.0 - tj                                # exact dyadics (J = 64)
        tp_tj = (np.arange(1, J + 1)) / J               # exact dyadics (J = 64)
        E1 = sum_dir(up(Pb * up(Mq * om_tj)), up)
        E2 = sum_dir(up(Pb * up(Mq * tp_tj)), up)
        Qm32 = up(1.0 / dn(Qlo * sqrt_dn(Qlo)))
        Qm12 = up(1.0 / sqrt_dn(Qlo))
        dA = up(up(up(0.25 * t["dph"]) * Qm32) * up(up(al * E1) + up(be * E2)))
        DA = cumsum_dir(dA, up)
        tpu = cumsum_dir(up(up(0.5 * t["dph"]) * Qm12), up)
        AE = up(DA / Tlo)
        AD = up(tpu / dn(Tlo * t1min))
        sl, sh = t["sl"], t["sh"]
        bmah = up(b_hi - a_lo)
        W = up(up(bmah * up(sh[1:] - sl[:-1])) / dn(2.0 * p32_dn(dn(a_lo + dn(bma * sl[:-1])))))
        SAE = sum_dir(up(up(AE * AE) * W), up)
        SAD = sum_dir(up(up(AD * AD) * W), up)
        LB = up(1.0 / dn(2.0 * dn(t1min * sqrt_dn(Q1))))
        pi2 = up(pi_hi * pi_hi)
        pi4 = up(pi2 * pi2)
        sqa = sqrt_up(a_hi)
        bma2 = dn(bma * bma)
        Dp = up(up(up(up(cab * b_hi) / bma) + cab) / bma)
        bmah_Dp = dn(bmah * Dp)
        if not (bmah_Dp > 0.0):
            return np.inf
        I1a = up(up(up(up(bmah * sqa) * up(Dp * Dp)) * up(1.0 + log1p_up(up(1.0 / bmah_Dp)))) * 0.5)
        I1b = up(
            up(up(SQRT2_HI * up(be * be)) / dn(sqrt_dn(bma) * bma2))
            + up(up(up(TWOTHIRDS_HI * up(cab * cab)) * sqa) / bma)
        )
        db = up(up(up(0.5 * al) + be) / bma)
        two_db = dn(2.0 * db)
        if not (two_db > 0.0):
            return np.inf
        wR = fmax_safe(up(up(1.0 / sqrt_dn(m_lo)) - dn(1.0 / sqrt_up(b_hi))), 0.0)
        I2b = up(up(2.0 * up(up(db * db) * up(1.0 + log1p_up(up(1.0 / two_db))))) * wR)
        dmx = up(up(al + be) / bma)
        if not dmx <= 0.25:
            return np.inf
        I2a = up(up(up(8.0 * up(dmx * dmx)) * up(2.0 * dmx)) * up(4.0 / sqrt_dn(bma)))
        LB2 = up(LB * LB)
        Sp = up(up(up(pi4 * LB2) * up(up(cab * cab) * sqa)) / dn(bma * p32_dn(dn(1.0 - cab))))
        Sa = up(up(up(pi4 * LB2) * up(be * be)) / dn(bma * p32_dn(b_lo)))
        twelve_pi2 = up(12.0 * pi2)
        GE = up(up(twelve_pi2 * up(SAE + up(8.0 * up(LB2 * up(up(I1a + I1b) + up(up(2.0 * I2a) + I2b)))))) + up(Sp + Sa))
        Ghat = up(GE / dEm)
        GD = up(twelve_pi2 * SAD)
        b = up(up(phip * kap) * up(ell * up(up(Ghat / cE) + up(GD * Dmax))))
        if math.isnan(float(b)):
            raise ArithmeticError("NaN in bM_H1s on box %d" % int(i))
        self.h1_consts[i] = dict(Ghat=Ghat, GD=GD, dEm=dEm, GE=GE, b=b)
        return b

    def bM_NC(self, i, ov, Tlo, t1min, Dmax, cE, kap, phip, ell, record_consts=False):
        """Tightened Lemma NC v2 (LEMMA_NC.md §2): rigorous per-line bound of the M-part on any strip box i."""
        S, qe, A = self.S, self.qe, self.K.A
        pi_hi = self.K.meta["pi_hi"]
        a_lo_B = float(qe.tL[S["ia0"][i]])
        a_hi_B = float(qe.tH[S["ia1"][i]])
        b_lo_B = float(qe.tL[S["ib0"][i]])
        b1e_B = float(qe.tH[S["ib1e"][i]])
        a_s = fmin_safe(a_lo_B, float(np.min(qe.tL[S["ia0"][ov]])))
        b_s = fmax_safe(b1e_B, float(np.max(qe.tH[S["ib1e"][ov]])))
        a_eff = fmin_safe(a_hi_B, b1e_B)
        W_s = float(np.max(up(qe.tH[S["ib1e"][ov]] - qe.tL[S["ia0"][ov]])))
        W_min = fmax_safe(
            fmax_safe(0.0, dn(b_lo_B - a_hi_B)),
            float(np.min(dn(qe.tL[S["ib0"][ov]] - qe.tH[S["ia1"][ov]]))),
        )
        if not (a_s > 0 and a_lo_B > 0 and W_s > 0 and b_s > 0 and cE > 0):
            return np.inf
        cq = int(np.searchsorted(qe.tL, b_s, side="left"))
        if cq >= qe.tL.size:
            return np.inf
        Qs = float(A["qn_lo"][cq])
        cm = int(np.searchsorted(qe.tH, a_s, side="right")) - 1
        if not (Qs > 0 and cm >= 1):
            return np.inf
        M1 = float(self.mu_table()[cm])
        if not np.isfinite(M1):
            return np.inf

        ws = up(1.0 / dn(2.0 * p32_dn(a_s)))
        ws_B = up(1.0 / dn(2.0 * p32_dn(a_lo_B)))
        Phi_s = fmax_safe(up(up(1.0 / sqrt_dn(a_s)) - dn(1.0 / sqrt_up(up(a_s + W_s)))), 0.0)
        W_c = up(Phi_s / ws)
        W_c2_lo = dn(W_c * W_c)
        W_c2_hi = up(W_c * W_c)
        sQ = sqrt_dn(Qs)
        LB = up(1.0 / dn(2.0 * dn(t1min * sQ)))
        LB2 = up(LB * LB)
        aD = up(1.0 / dn(2.0 * dn(dn(Tlo * t1min) * sQ)))
        Sab_hi = up(2.0 * up(a_eff + b_s))
        rho_d = up(up(2.0 * b_s) / Sab_hi)
        xmax = up(Dmax / cE)
        pi2 = up(pi_hi * pi_hi)
        phi2_avg = up(up(pi2 - 4.0) * 0.5)
        four_pi2 = up(4.0 * pi2)
        four_pi2_cs1 = up(four_pi2 * CS1_HI)

        # W'-monotone prefactors at W' = W*
        aE_coeff = up(up(M1 * W_s) / dn(4.0 * dn(Tlo * p32_dn(Qs))))
        IA_pre = up(up(up(0.5 * phi2_avg) * up(ws_B * W_s)) * up(aE_coeff * aE_coeff))
        IB_pre = up(up(ws_B * W_s) * LB2)
        Ish_pre = up(up(up(C_SH * pi2) * LB2) * up(ws * W_s))
        GD = up(up(up(up(four_pi2 * CS2_HI) * phi2_avg) * up(ws_B * W_s)) * up(aD * aD))
        I_del = up(up(GD * Dmax) * ell)
        W_min2_lo = dn(W_min * W_min) if W_min > 0 else 0.0
        ew_c = up(E_HI * W_c)
        ew_c2 = up(ew_c * ew_c)
        u0_wc2 = up(U0_HI * W_c2_hi)

        best = np.inf
        best_meta = None
        for nu1_hi, nu1_prod_lo in NU_GRID:
            d1 = up(rho_d * nu1_hi)
            if not (nu1_hi <= 0.125 and d1 <= 0.0625 and d1 > 0):
                continue
            denom_K = dn(nu1_prod_lo * Qs)
            if not (denom_K > 0.0):
                continue
            d1_2 = up(d1 * d1)
            d1_3 = up(d1_2 * d1)
            IA = up(IA_pre * d1_2)
            lg_d1 = log1p_up(up(1.0 / d1))
            IB_fac = up(up(up(C_B0 + up(C_BL * lg_d1)) * d1_2) + up(C_B3 * d1_3))
            IB = up(IB_pre * IB_fac)
            Ish = up(Ish_pre * d1_2)
            sAB = up(sqrt_up(IA) + sqrt_up(IB))
            I_lip_num = up(up(four_pi2_cs1 * up(sAB * sAB)) + Ish)

            K_full = up(up(Sab_hi * xmax) / denom_K)
            K_ell = up(up(Sab_hi * ell) / denom_K)

            if ew_c2 <= K_full and W_c2_lo > 0:
                g1 = up(W_c * log1p_up(up(K_full / W_c2_lo)))
            else:
                g1 = up(up(2.0 * sqrt_up(K_full)) / E_LO)
            cr_best = up(ws * g1)

            if u0_wc2 <= K_ell and W_c2_lo > 0:
                g2 = up(W_c * log1p_up(up(1.0 + up(K_ell / W_c2_lo))))
            else:
                g2 = up(CH_HI * sqrt_up(K_ell))
            cr_best = fmin_safe(cr_best, up(ws * g2))

            if W_min2_lo > 0:
                arg1 = up(K_full / W_min2_lo)
                arg2 = up(1.0 + up(K_ell / W_min2_lo))
                cr3 = up(Phi_s * log1p_up(fmin_safe(arg1, arg2)))
                cr_best = fmin_safe(cr_best, cr3)

            tot_line = up(up(up(I_lip_num + cr_best) / cE) + I_del)
            b = up(up(phip * kap) * tot_line)
            if math.isnan(float(b)):
                raise ArithmeticError("NaN in bM_NC on box %d" % int(i))
            if b < best:
                best = b
                if record_consts:
                    best_meta = dict(
                        a_s=a_s, a_lo_B=a_lo_B, a_eff=a_eff, b_s=b_s, W_s=W_s, W_min=W_min, W_c=W_c,
                        Qs=Qs, M1=M1, ws=ws, ws_B=ws_B, Phi_s=Phi_s, LB=LB, aD=aD, Sab_hi=Sab_hi,
                        rho_d=rho_d, nu1=nu1_hi, nu1_prod_lo=nu1_prod_lo, d1=d1, Tlo=float(Tlo),
                        t1min=float(t1min), xmax=xmax, K_full=K_full, K_ell=K_ell, IA=IA, IB=IB,
                        Ish=Ish, I_lip_num=I_lip_num, cr_best=cr_best, GD=GD, I_del=I_del,
                        cE=cE, kap=kap, phip=phip, ell=ell, Dmax=float(Dmax), b=b,
                    )
        if record_consts and best_meta is not None:
            self.nc_consts[int(i)] = best_meta
        return best

    # ---------------------------------------------------------------- unified strip subcell
    def strip_subcell(self, e0, e1, cE, record_consts=False):
        """Unified rigorous strip bound on subcell ]e0, e1]:
        - Diagonal boxes: min(bM_NC, Delta_min alt)
        - Non-diagonal boxes: min(bM_NC, bM_H1s, bM_H0p, Delta_min alt), all with S2-safe Q_lo_safe
        """
        S, K, qe = self.S, self.K, self.qe
        t1min = dn(self.T0lo / sqrt_up(fup(1 + e1)))
        t1max = up(self.T0hi / sqrt_dn(fdn(1 + e0)))
        lam_lo = dn(dn(fdn(1 + e0) * K.FP2_lo) / up(self.T0hi * self.T0hi))
        gam = np.where((S["Tlo"] <= t1max) & (S["Tup"] >= t1min))[0]
        far = (S["Tup"] <= dn(t1min - self.w)) & np.isfinite(S["N"])
        strip = np.where((~far) & (S["Tlo"] < t1max))[0]
        topG = np.where(S["top"])[0]
        chi_lo = np.clip(dn(dn(dn(fdn(1 / self.zeta) * S["Tlo"]) / self.T0hi) - fup(self.xi / self.zeta)), 0.0, 1.0)
        if np.any(chi_lo[strip] < 1.0):
            raise ArithmeticError("strip box with chi < 1: strip lemma not applicable")
        e_lo, e_hi = self.eps_range(strip) if strip.size else (np.empty(0), np.empty(0))

        s_arr = np.zeros(strip.size)
        s_diag_arr = np.zeros(strip.size)
        nM = nX = n_diag = n_gam_badQ = 0
        wins = dict(X=0, H1s=0, NC=0, H0p=0, ALT=0)
        worst = []
        gam_badQ_total = int(np.count_nonzero(S["ib1e"][gam] <= S["ia1"][gam]))

        for kk, i in enumerate(strip):
            is_d = bool(S["diag"][i])
            if is_d:
                n_diag += 1
            Tlo, Tup = S["Tlo"][i], S["Tup"][i]
            ell = fmax_safe(up(e_hi[kk] - e_lo[kk]), 0.0)
            dL = fmax_safe(up(S["Lhi"][i] - S["Llo"][i]), 0.0)
            phip = up(1.5 * sqrt_up(e_hi[kk]))
            kap = up(Tup / dn(lam_lo * dn(t1min + Tlo)))
            NB = S["N"][i]
            Dmax = up(t1max - Tlo)
            Dmin = dn(t1min - Tup)
            ov = gam[(S["Llo"][gam] <= S["Lhi"][i]) & (S["Lhi"][gam] >= S["Llo"][i])]
            meets = bool(ov.size) and bool(np.any((S["Llo"][topG] >= S["Lhi"][i]) & (S["Tlo"][topG] > t1max)))

            bX = 0.0
            if not meets:
                nX += 1
                bX = up(up(up(1.5 * kap) * NB) * up(up(2.0 * sqrt_up(ell)) / cE))
                if Dmin > 0:
                    bX = fmin_safe(bX, up(up(up(phip * kap) * NB) * up(ell / Dmin)))

            bM = 0.0
            winner = "X"
            if ov.size:
                nM += 1
                if np.any(S["ib1e"][ov] <= S["ia1"][ov]):
                    n_gam_badQ += 1
                bM_nc = self.bM_NC(int(i), ov, Tlo, t1min, Dmax, cE, kap, phip, ell, record_consts=record_consts)
                bM_alt = np.inf
                if Dmin > 0:
                    NP = float(np.max(S["N"][ov]))
                    sr = up(sqrt_up(NB) + sqrt_up(NP))
                    MB = up(sr * sr)
                    bM_alt = up(up(up(phip * kap) * MB) * up(ell / Dmin))
                bM_h1s = np.inf
                bM_h0p = np.inf
                if not is_d:
                    a_lo, a_hi = qe.tL[S["ia0"][i]], qe.tH[S["ia1"][i]]
                    b_lo, b_hi = qe.tL[S["ib0"][i]], qe.tH[S["ib1e"][i]]
                    bma = dn(b_lo - a_hi)
                    m_lo = dn(dn(a_lo + b_lo) * 0.5)
                    m_hi = up(up(a_hi + b_hi) * 0.5)
                    ap_lo = float(np.min(qe.tL[S["ia0"][ov]]))
                    Q1 = fmin_safe(
                        float(Q_lo_safe(qe, np.array([S["ia1"][i]]), np.array([S["ib1e"][i]]), 1.0)[0]),
                        float(np.min(Q_lo_safe(qe, S["ia1"][ov], S["ib1e"][ov], 1.0))),
                    )
                    bM_h1s = self.bM_H1s(int(i), ov, a_lo, a_hi, b_lo, b_hi, bma, m_lo, ap_lo, Q1, Tlo, t1min, Dmax, cE, kap, phip, ell)
                    bM_h0p = self.bM_H0p(int(i), ov, a_lo, a_hi, b_lo, b_hi, bma, m_lo, m_hi, Q1, Tlo, t1min, Dmax, cE, kap, phip, ell)
                bM = fmin_safe(fmin_safe(bM_nc, bM_h1s), fmin_safe(bM_h0p, bM_alt))
                if not np.isfinite(bM):
                    raise ArithmeticError("infinite M-part on strip box %d (diag=%s)" % (int(i), is_d))
                if bX >= bM:
                    winner = "X"
                elif bM == bM_h1s:
                    winner = "H1s"
                elif bM == bM_nc:
                    winner = "NC"
                elif bM == bM_alt:
                    winner = "ALT"
                else:
                    winner = "H0p"
            wins[winner] += 1
            sB = up(K.C32 * up(dL * fmax_safe(bX, bM)))
            if not math.isfinite(float(sB)):
                raise ArithmeticError("non-finite strip bound sB on box %d" % int(i))
            s_arr[kk] = sB
            if is_d:
                s_diag_arr[kk] = sB
            worst.append((float(sB), int(i), is_d, winner, bool(meets)))

        tot = float(sum_dir(s_arr, up)) if strip.size else 0.0
        tot_diag = float(sum_dir(s_diag_arr, up)) if strip.size else 0.0
        worst.sort(reverse=True)
        return dict(
            S_bound=tot, S_diag=tot_diag, strip_boxes=int(strip.size), diag_strip_boxes=n_diag,
            gam_badQ_boxes=gam_badQ_total, strip_with_badQ_partner=n_gam_badQ,
            boxes_with_M=nM, boxes_with_X=nX, wins=wins,
            S_top=[[w[0], int(S["ia0"][w[1]]), int(S["ib0"][w[1]]), w[2], w[3], w[4]] for w in worst[:5]],
        )


def main():
    kw = json.loads(sys.argv[1]) if len(sys.argv) > 1 else {}
    out = kw.pop("out", "")
    el, eh = Fr(kw.pop("eta_lo")), Fr(kw.pop("eta_hi"))
    xi, zeta = kw.pop("xi"), kw.pop("zeta")
    C = MidCert(xi, zeta, eta_max=str(eh), **kw)
    S = C.boxes()
    cE, Tc, n_reg, n_rd = C.compute_cE()
    cuts = [el + (eh - el) * Fr(j, C.ncell) for j in range(C.ncell + 1)]
    rows = []
    for e0, e1 in zip(cuts[:-1], cuts[1:]):
        rF = C.subcell(e0, e1)
        rS = C.strip_subcell(e0, e1, cE)
        fps = up(rF["F_bound"] + rS["S_bound"])
        if not np.isfinite(fps):
            raise ArithmeticError("non-finite F_plus_S on subcell ]%s, %s]" % (e0, e1))
        r = dict(rF, **rS, F_plus_S=fps)
        rows.append(r)
        print(json.dumps({
            k: r[k] for k in ("eta_lo", "eta_hi", "F_bound", "S_bound", "S_diag", "F_plus_S",
                              "far_boxes", "strip_boxes", "diag_strip_boxes", "strip_with_badQ_partner", "wins")
        }), flush=True)
    srcs = [os.path.abspath(__file__)] + PINNED_SRCS
    rec = dict(
        what="rigorous sup over eta in ]eta_lo, eta_hi] of Tr C_lambda (mid v4-pinned; Tightened Lemma NC v2 + H1-s + S2/S5/S10 guards)",
        params=dict(
            n_lat=C.n_lat, nr=C.nr, w_over_T0=str(C.wf), eta_lo=str(el), eta_hi=str(eh),
            xi=str(C.xi), zeta=str(C.zeta), ncell=C.ncell, nstep=C.nstep, Mphi=C.Mphi,
        ),
        T0_lo=C.T0lo, T0_hi=C.T0hi, w=C.w, corner_boxes=int(S["ia0"].size),
        diagonal_boxes=int(S["diag"].sum()), inf_N_boxes=int(np.count_nonzero(~np.isfinite(S["N"]))),
        cE_region_Tc=Tc, cE_boxes=n_reg, cE_diag_boxes=n_rd, cE_min=cE,
        sup_trace_bound=max(r["F_plus_S"] for r in rows), subcells=rows,
        sources={os.path.relpath(p, ROOT): sha(p) for p in srcs},
        arbprep_cache_sha256=C.K.meta["cache_sha256"], seconds=round(time.time() - C.t0, 1),
    )
    print(json.dumps(dict(cE_min=cE, sup_trace_bound=rec["sup_trace_bound"], seconds=rec["seconds"])), flush=True)
    if out:
        out_path = out if os.path.isabs(out) else os.path.join(HERE, out)
        os.makedirs(os.path.dirname(out_path), exist_ok=True)
        json.dump(rec, open(out_path, "w"), indent=1)


if __name__ == "__main__":
    main()
