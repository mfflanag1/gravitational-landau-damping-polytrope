"""Production Phase 2 v2 finite-cell operator-majorant certifier for ]1.25*Sigma, 8*Sigma].

Resolves independent review items Claude S4, S5, and S10:
  * S4: `save_npz=True` by default, storing exact operator matrices (`U_R1`, `U_Rc`, `U_K_sum`,
        `U_K1`..`U_Kn`, `D`) and `npz_sha256` for every cell so exact-Fraction Collatz-Wielandt
        can be independently replayed from disk;
  * S5: self-contained pinning to `phase2_v2/nc_strip.py` (which enforces `Tc > up(xi * T0_hi)`);
  * S10: NaN-safe `fmin_safe`/`fmax_safe` (replacing Python `min(cE, ...)` and all bound min/max),
        explicit `np.isfinite` checks on `cEb`/`cEbo`/strip bounds, NaN-safe `log1p_up`, and
        zero-division / NaN-to-int guards.

Full Track A v6 / Gate 3 rigour:
  * Exact 64-hex SHA-256 pinning at import time to reviewed Step-1 v4 modules
    (`damping/cert/{ivl,arbprep,qeval,kernel}.py`) AND `phase2_v2/nc_strip.py`;
  * Signed Lrange with internal d_lo > 0 guard and defensive guards in M0_box, eps_range, mu_table, sin_range_n;
  * Disk-cached lambda-independent coarse boxes + R1 matrix per (n_lat, nr, n_res, N),
    content-hashed and provenance-verified on load;
  * Zero double roundings, zero 2^-40 allowances, zero BLAS '@' operators, dual independent
    Collatz-Wielandt bounds (v4 BLAS-free kernel.collatz_bound AND exact-Fraction CW).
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
if HERE not in sys.path:
    sys.path.insert(0, HERE)

import numpy as np  # noqa: E402
import nc_strip  # noqa: E402  (pins & asserts all 4 Step-1 v4 modules at import)
import kernel  # noqa: E402
from ivl import up, dn  # noqa: E402
from nc_strip import (  # noqa: E402
    fup, fdn, sqrt_up, sqrt_dn, p32_dn, log1p_up, sum_dir,
    fmin_safe, fmax_safe,
    Q_lo_safe, cE_diag, log, sha, ROOT, PINNED_V4, PINNED_SRCS,
    E_LO, E_HI, U0_HI, CH_HI, C_B0, C_BL, C_B3, C_SH, CS1_HI, CS2_HI,
    NU_GRID,
)

# Pin self-contained phase2_v2/nc_strip.py (S5 + S10 + M2 fixes)
PINNED_NC_STRIP_SHA256 = "930a18af185c53d2832f26877642bd06227a5b826a49c36faed23b8c31efee7b"
_NC_PATH = os.path.abspath(nc_strip.__file__)
if _NC_PATH != os.path.join(HERE, "nc_strip.py"):
    raise ImportError("nc_strip.py must resolve to local phase2_v2/nc_strip.py, got %s" % _NC_PATH)
if sha(_NC_PATH) != PINNED_NC_STRIP_SHA256:
    raise ImportError("phase2_v2/nc_strip.py does not match pinned SHA-256")

ALL_PINNED_FILES = [os.path.abspath(__file__), _NC_PATH] + list(PINNED_SRCS)

CACHE_ARRAY_KEYS = (
    "ia0", "ia1", "ib0", "ib1", "ib1e", "Wd0", "Tup", "Tlo", "diag",
    "M0", "N0", "th_lo", "th_hi", "anyr", "full",
    "alpha", "beta", "alpha2", "Llo", "Lhi", "top", "eps",
    "M_R1", "d_R1", "U_R1",
)


def ceil_dec10(q):
    """Exact rational Fraction q rounded UP to 10 decimal places via exact integer arithmetic."""
    scale = 10 ** 10
    c = -((-(q.numerator * scale)) // q.denominator)
    s = "%d.%010d" % (c // scale, c % scale) if c >= 0 else "-%d.%010d" % ((-c) // scale, (-c) % scale)
    if Fr(s) < q:
        raise ArithmeticError("ceil_dec10 failed soundness check")
    return s


def _rank1_chunk_up(W, U, V, chunk=64):
    """BLAS-free directed upper bound of sum_b W[b] * U[b, i] * V[b, j] (shape nr x nr) using sum_dir."""
    nb, nr = U.shape
    M = np.zeros((nr, nr), dtype=float)
    for c0 in range(0, nb, chunk):
        sl = slice(c0, min(c0 + chunk, nb))
        wu = up(W[sl, None] * U[sl])
        prod = up(wu[:, :, None] * V[sl, None, :])
        csum = sum_dir(np.moveaxis(prod, 0, -1), up)
        M = up(M + csum)
    return M


def _diag_chunk_up(W, vec, chunk=256):
    """BLAS-free directed upper bound of sum_b W[b] * vec[b, i] (shape nr) using sum_dir."""
    nb, nr = vec.shape
    d = np.zeros(nr, dtype=float)
    for c0 in range(0, nb, chunk):
        sl = slice(c0, min(c0 + chunk, nb))
        prod = up(W[sl, None] * vec[sl])
        csum = sum_dir(prod.T, up)
        d = up(d + csum)
    return d


def sin_range_n(sinK, sinlo, Kgrid, lo, hi, n):
    """Rigorous signed interval [s_lo, s_hi] enclosing sin(2*pi*n*theta) for theta in [lo, hi] subset [0, 1/2].

    Uses exact Arb tables sinlo[m] <= |sin(pi*m/K)| <= sinK[m] for m = 0..K (K = Kgrid, power of 2).
    """
    n_int = int(n)
    if n_int < 1:
        raise ValueError("sin_range_n requires n >= 1")
    lo = np.asarray(lo, dtype=float)
    hi = np.asarray(hi, dtype=float)
    if not (np.all(np.isfinite(lo)) and np.all(np.isfinite(hi)) and np.all(lo <= hi) and np.all(lo >= 0.0) and np.all(hi <= 0.5)):
        raise ValueError("sin_range_n requires finite 0 <= lo <= hi <= 1/2")
    twoK = 2 * Kgrid
    halfK = Kgrid // 2
    threehalfK = 3 * halfK
    n_f = float(n_int)
    ml_f = np.floor(dn(dn(n_f * lo) * float(twoK)))
    mh_f = np.ceil(up(up(n_f * hi) * float(twoK)))
    if not (np.all(np.isfinite(ml_f)) and np.all(np.isfinite(mh_f))):
        raise ArithmeticError("non-finite index in sin_range_n")
    ml = ml_f.astype(np.int64)
    mh = mh_f.astype(np.int64)

    def pt_bounds(m):
        q = np.mod(m, twoK)
        pos = (q > 0) & (q < Kgrid)
        neg = q > Kgrid
        idx_p = np.where(pos, q, 0)
        idx_n = np.where(neg, q - Kgrid, 0)
        lo_v = np.where(pos, sinlo[idx_p], np.where(neg, -sinK[idx_n], 0.0))
        hi_v = np.where(pos, sinK[idx_p], np.where(neg, -sinlo[idx_n], 0.0))
        return lo_v, hi_v

    l0, h0 = pt_bounds(ml)
    l1, h1 = pt_bounds(mh)
    jlo_p = -((-(ml - halfK)) // twoK)
    jhi_p = (mh - halfK) // twoK
    has_peak = jlo_p <= jhi_p
    jlo_t = -((-(ml - threehalfK)) // twoK)
    jhi_t = (mh - threehalfK) // twoK
    has_trough = jlo_t <= jhi_t

    s_hi = np.where(has_peak, 1.0, np.maximum(h0, h1))
    s_lo = np.where(has_trough, -1.0, np.minimum(l0, l1))
    return s_lo, s_hi


def _signed_mul_ivl(u0, u1, v0, v1):
    """Rigorous outward-rounded interval product [u0, u1] * [v0, v1]."""
    p00_l, p00_h = dn(u0 * v0), up(u0 * v0)
    p01_l, p01_h = dn(u0 * v1), up(u0 * v1)
    p10_l, p10_h = dn(u1 * v0), up(u1 * v0)
    p11_l, p11_h = dn(u1 * v1), up(u1 * v1)
    lo = np.minimum(np.minimum(p00_l, p01_l), np.minimum(p10_l, p11_l))
    hi = np.maximum(np.maximum(p00_h, p01_h), np.maximum(p10_h, p11_h))
    return lo, hi


def _div_pos_ivl(lo, hi, d_lo, d_hi):
    """Rigorous outward-rounded division of signed [lo, hi] by positive [d_lo, d_hi]."""
    r_lo = np.where(lo >= 0.0, dn(lo / d_hi), dn(lo / d_lo))
    r_hi = np.where(hi >= 0.0, up(hi / d_lo), up(hi / d_hi))
    return r_lo, r_hi


def exact_cw_from_matrix(A):
    """Exact-rational Collatz-Wielandt upper bound of symmetric non-negative matrix A.

    Zero BLAS '@' operators: proposes a positive trial vector v via eigh + 5 matvec_up steps,
    then evaluates max_i (sum_j Fr(A[i,j]) * Fr(v[j])) / Fr(v[i]) in exact Python Fractions.
    Returns (max_ratio_Fr, float_up).
    """
    if not (np.all(np.isfinite(A)) and np.all(A >= 0.0)):
        raise ArithmeticError("non-finite or negative majorant entry in exact_cw_from_matrix")
    sym = up(0.5 * up(A + A.T))
    _, V = np.linalg.eigh(sym)
    v = np.maximum(np.abs(V[:, -1]), 1e-12)
    vm = float(np.max(v))
    v = np.where(vm > 0.0, up(v / vm), 1.0)
    for _ in range(5):
        v2 = kernel.matvec_up(A, v)
        vm2 = float(np.max(v2))
        if not (vm2 > 0.0 and np.isfinite(vm2)):
            break
        v = np.maximum(up(v2 / vm2), 1e-12)
    nr = A.shape[0]
    v_q = [Fr(float(x)) for x in v]
    if not all(x > 0 for x in v_q):
        raise ArithmeticError("non-positive trial vector in exact_cw_from_matrix")
    max_ratio = Fr(0)
    for i in range(nr):
        s = Fr(0)
        row = A[i]
        for j in range(nr):
            a = float(row[j])
            if a != 0.0:
                s += Fr(a) * v_q[j]
        r = s / v_q[i]
        if r > max_ratio:
            max_ratio = r
    return max_ratio, fup(max_ratio)


def _content_sha256(arrays_dict):
    """Deterministic SHA-256 over sorted (key, shape, dtype, raw bytes) of numeric cache arrays."""
    h = hashlib.sha256()
    for k in sorted(arrays_dict):
        arr = np.ascontiguousarray(arrays_dict[k])
        h.update(k.encode("ascii"))
        h.update(str(arr.shape).encode("ascii"))
        h.update(str(arr.dtype).encode("ascii"))
        h.update(arr.tobytes())
    return h.hexdigest()


def _source_hashes():
    return {os.path.relpath(p, ROOT): sha(p) for p in ALL_PINNED_FILES}


class Phase2Engine(nc_strip.MidCert):
    """Reusable Phase 2 finite-cell engine for a fixed (n_lat, nr, n_res, N).

    Builds or loads the lambda-independent coarse box table S and R1 matrix once, then
    certifies arbitrary closed cells [x_lo * Sigma, x_hi * Sigma] inside ]n_res^2, (n_res+1)^2[.
    """

    def __init__(self, n_res=1, n_lat=256, nr=128, N=16, nstep=64, Mphi=256, cache_dir=None):
        self.t0 = time.time()
        self.n_res = int(n_res)
        if self.n_res not in (1, 2):
            raise ValueError("Phase2Engine supports n_res in {1, 2}")
        self.n_lat = int(n_lat)
        self.nr = int(nr)
        self.N = int(N)
        self.K = kernel.Kernel(
            "3/2", n_lat=self.n_lat, nr=self.nr, nphi=512, N=self.N,
            MT=(256, 2048, 16384), gap_tol=0.1, refine_depth=6, log=log,
        )
        self.qe = self.K.qe
        self.T0lo, self.T0hi = self.K.T0_lo, self.K.T0_hi
        self.sinlo = np.maximum(dn(dn(self.K.sinK)), 0.0)
        self.nstep, self.Mphi = nstep, Mphi
        self.nc_consts = {}
        self.h1_consts = {}
        self.cache_dir = cache_dir
        self.r1_cache_content_sha256 = None
        self.S = None
        self.M_R1 = None
        self.d_R1 = None
        self.U_R1 = None

    # ---- Signed Lrange & defensive overrides (fixing Gate-3 Minor M-1 and M-2) ----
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

    def M0_box(self, S):
        """Rigorous upper bound on sup_{r in [0, rho_1]} |s_1(r; p)| / r for p in box S (Minor M-2 guard)."""
        K, qe = self.K, self.qe
        tL, tH = qe.tL, qe.tH
        t1h = K.tc_hi[1]
        a0, a1, b0 = tL[S["ia0"]], tH[S["ia1"]], tL[S["ib0"]]
        reach = a0 < t1h
        d_ba = dn(b0 - a1)
        sep = d_ba > 0.0
        sig = np.where(sep, np.clip(up(np.maximum(up(t1h - a0), 0.0) / np.where(sep, d_ba, 1.0)), 0.0, 1.0), 1.0)
        gap = dn(b0 - t1h)
        ok = sep & (sig < 1.0) & (gap > 0.0)
        Qmin = np.where(ok, Q_lo_safe(qe, S["ia1"], S["ib1e"], np.where(ok, sig, 0.5)), 0.0)
        two_pi = up(2.0 * K.meta["pi_hi"])
        den_q = dn(np.maximum(gap, 0.0) * Qmin)
        den = dn(S["Tlo"] * sqrt_dn(np.maximum(den_q, 0.0)))
        valid = ok & (Qmin > 0.0) & (den > 0.0)
        v = np.where(valid, up(two_pi / np.where(valid, den, 1.0)), np.inf)
        return np.where(reach, v, 0.0)

    def eps_range(self, idx):
        """Rigorous [e_lo, e_hi] enclosing eps = -E on boxes idx (Minor M-2 ib1e > ia1 guard)."""
        A, qe, S = self.K.A, self.qe, self.S

        def eps_bound(ia, ib, upper):
            aL, aH, bL, bH = qe.tL[ia], qe.tH[ia], qe.tL[ib], qe.tH[ib]
            if upper:
                d_lo = dn(bL - aH)
                ok = d_lo > 0.0
                num = np.maximum(up(A["F_hi"][ib] - A["F_lo"][ia]), 0.0)
                return np.where(ok, up(num / np.where(ok, dn(2.0 * d_lo), 1.0)), np.inf)
            d_hi = up(bH - aL)
            ok = (ib > ia) & (dn(bL - aH) > 0.0) & (d_hi > 0.0)
            num = np.maximum(dn(A["F_lo"][ib] - A["F_hi"][ia]), 0.0)
            return np.where(ok, np.maximum(dn(num / np.where(ok, up(2.0 * d_hi), 1.0)), 0.0), 0.0)

        e_hi = np.minimum(eps_bound(S["ia0"][idx], S["ib0"][idx], True), S["eps"][idx])
        e_lo = eps_bound(S["ia1"][idx], S["ib1e"][idx], False)
        return e_lo, e_hi

    def mu_table(self):
        """Chord-slope upper bound on |q'(t)| with explicit positive denominator assertion (Minor M-2)."""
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
            denom = dn(qe.tL[c] - qe.tH[ck])
            if not np.all(denom[ok] > 0.0):
                raise ArithmeticError("non-positive grid separation in mu_table")
            num = up(A["U_hi"][ck] - A["qn_lo"][c])
            v = np.where(ok, up(num / np.where(ok, denom, 1.0)), np.inf)
            mu = np.where(ok & (v < mu), v, mu)
        mu[0] = np.inf
        self._mu = mu
        return mu

    # ---- Box enrichment ----
    def _attach_modes(self, S, modes):
        """Attach signed sine enclosures Sn_lo/hi/abs and M0_n/N0_n/N_n for requested modes."""
        K = self.K
        th_lo, th_hi = S["th_lo"], S["th_hi"]
        anyr, full = S["anyr"], S["full"]
        D2 = up(K.D * K.D)
        S["Sn_lo"] = {}
        S["Sn_hi"] = {}
        S["Sn_abs"] = {}
        S["M0_n"] = {}
        S["N0_n"] = {}
        S["N_n"] = {}
        for n in modes:
            slo, shi = sin_range_n(K.sinK, self.sinlo, K.K, th_lo, th_hi, n)
            slo = np.where(anyr, np.where(full, slo, np.minimum(slo, 0.0)), 0.0)
            shi = np.where(anyr, np.where(full, shi, np.maximum(shi, 0.0)), 0.0)
            sabs = np.maximum(np.abs(slo), np.abs(shi))
            S["Sn_lo"][n] = slo
            S["Sn_hi"][n] = shi
            S["Sn_abs"][n] = sabs
            m0n = up(float(n) * S["M0"]) if n > 1 else S["M0"]
            n0n = np.where(np.isfinite(m0n), up(K.rc_hi[1] * up(m0n * m0n)), np.inf)
            S["M0_n"][n] = m0n
            S["N0_n"][n] = n0n
            S["N_n"][n] = up(sum_dir(up(up(sabs[:, 1:] * sabs[:, 1:]) * D2[1:]), up) + n0n)
        if 1 in modes:
            S["Shi"] = S["Sn_abs"][1]
            S["Slo"] = np.maximum(S["Sn_lo"][1], 0.0)
            S["N"] = S["N_n"][1]
        return S

    def _enrich_boxes_n(self, B_raw, modes=None):
        """Compute rigorous box weights, finest T, diag, theta, reach, L-ranges, M0, and mode-n data."""
        K, qe = self.K, self.qe
        tL, tH = qe.tL, qe.tH
        nb_all = B_raw["ia0"].size
        S = K.box_weights({k: B_raw[k] for k in ("ia0", "ia1", "ib0", "ib1")} | {"parent": np.arange(nb_all)})
        live = ~S["empty"]
        S = {k: v[live] for k, v in S.items() if isinstance(v, np.ndarray) and v.shape[:1] == live.shape}
        nb = S["ia0"].size
        _, Tu = K._T_level(S["ia1"], S["ib1e"], 2)
        Tl, _ = K._T_level(S["ia0"], S["ib0"], 2)
        S["Tup"] = np.minimum(np.minimum(S["Tup"], Tu), self.T0hi)
        S["Tlo"] = Tl
        S["diag"] = S["ib0"] <= S["ia1"]
        S["M0"] = self.M0_box(S)
        S["N0"] = np.where(np.isfinite(S["M0"]), up(K.rc_hi[1] * up(S["M0"] * S["M0"])), np.inf)
        lo_pts = np.stack([S["ia0"], S["ib0"]], 1)
        hi_pts = np.stack([S["ia1"], S["ib1"]], 1)
        pts, inv = np.unique(np.concatenate([lo_pts, hi_pts]), axis=0, return_inverse=True)
        inv = inv.ravel()
        S["plo"], S["phi"] = inv[:nb], inv[nb:]
        thL, thU, tbL, tbU = qe.profiles(pts[:, 0], pts[:, 1], K.nphi)
        th_lo, th_hi = K.theta(S, dict(thL=thL, thU=thU, tbL=tbL, tbU=tbU))
        S["th_lo"], S["th_hi"] = th_lo, th_hi
        a0, a1 = tL[S["ia0"]][:, None], tH[S["ia1"]][:, None]
        b0, b1 = tL[S["ib0"]][:, None], tH[S["ib1e"]][:, None]
        anyr = (a0 < K.tc_hi[None, 1:]) & (b1 > K.tc_lo[None, :-1])
        full = (a1 <= K.tc_lo[None, :-1]) & (b0 >= K.tc_hi[None, 1:])
        S["anyr"], S["full"] = anyr, full
        alpha, beta, alpha2 = K.reach(S["ia0"], S["ia1"], S["ib0"], S["ib1e"])
        S["alpha"], S["beta"], S["alpha2"] = alpha, beta, alpha2
        S["Llo"], _ = self.Lrange(S["ia0"], S["ib0"])
        S["Llo"] = np.where(S["diag"], np.maximum(S["Llo"], self.Lc_lo(S["ia0"])), S["Llo"])
        _, S["Lhi"] = self.Lrange(S["ia1"], S["ib1e"])
        need = S["ib1e"] <= S["ia1"]
        S["Lhi"] = np.where(need, self.Lc_hi(S["ib1e"]), S["Lhi"])
        if not np.all(S["Llo"] <= S["Lhi"]):
            raise ArithmeticError("Llo > Lhi detected after Lrange")
        A = K.A
        S["top"] = (
            (A["F_hi"][S["ib1"]] <= A["F_lo"][S["ia1"]])
            & (A["F_lo"][S["ib0"]] >= A["F_hi"][S["ia0"]])
            & (S["ib1"] > K.meta["jmax"])
        )
        req_modes = tuple(range(1, self.n_res + 1)) if modes is None else tuple(modes)
        self._attach_modes(S, req_modes)
        return S, live

    def sym_scale(self, M, d):
        nr = self.nr
        iu = np.triu_indices(nr, 1)
        X = np.zeros((nr, nr), dtype=float)
        X[iu] = M[iu]
        X = X + X.T
        X[np.diag_indices(nr)] = d
        return up(self.K.C32 * X)

    # ---- Lambda-independent R1 build & verified disk cache ----
    def _build_R1_only(self, S):
        """Rigorous lambda-independent rest kernel R1 subtracting resonant modes n = 1..n_res."""
        K = self.K
        nb, nr = S["ia0"].size, self.nr
        pi_lo, pi_hi = K.meta["pi_lo"], K.meta["pi_hi"]
        pi2_lo, pi2_hi = dn(pi_lo * pi_lo), up(pi_hi * pi_hi)
        th_lo, th_hi = S["th_lo"], S["th_hi"]
        anyr = S["anyr"]
        alpha, beta, alpha2 = S["alpha"], S["beta"], S["alpha2"]
        delta = up(alpha * beta)
        delta[:, 0] = up(alpha2 * beta[:, 0])
        Wd0, Tup = S["Wd0"], S["Tup"]

        W1 = up(Wd0 * up(Tup * 0.25))
        M_R1 = np.zeros((nr, nr), dtype=float)
        chunk = 64
        for c0 in range(0, nb, chunk):
            sl = slice(c0, min(c0 + chunk, nb))
            x0, x1 = th_lo[sl, :, None], th_hi[sl, :, None]
            y0, y1 = th_lo[sl, None, :], th_hi[sl, None, :]
            om2y0_hi = np.maximum(up(1.0 - dn(2.0 * y0)), 0.0)
            om2y1_lo = np.maximum(dn(1.0 - up(2.0 * y1)), 0.0)
            g_hi = up(x1 * om2y0_hi)
            g_lo = dn(x0 * om2y1_lo)
            sum_ss_lo = np.zeros_like(g_lo)
            sum_ss_hi = np.zeros_like(g_hi)
            for n in range(1, self.n_res + 1):
                n2 = float(n * n)
                u0, u1 = S["Sn_lo"][n][sl, :, None], S["Sn_hi"][n][sl, :, None]
                v0, v1 = S["Sn_lo"][n][sl, None, :], S["Sn_hi"][n][sl, None, :]
                pl, ph = _signed_mul_ivl(u0, u1, v0, v1)
                sl_n, sh_n = _div_pos_ivl(pl, ph, dn(n2 * pi2_lo), up(n2 * pi2_hi))
                sum_ss_lo = dn(sum_ss_lo + sl_n)
                sum_ss_hi = up(sum_ss_hi + sh_n)
            upb = up(g_hi - sum_ss_lo)
            neg_lob = up(sum_ss_hi - g_lo)
            Aij = np.maximum(np.maximum(upb, neg_lob), 0.0)
            both = anyr[sl, :, None] & anyr[sl, None, :]
            Aij = np.where(both, Aij, 0.0)
            wa = up(W1[sl, None] * alpha[sl])
            w_ab = up(wa[:, :, None] * beta[sl, None, :])
            prod = up(w_ab * Aij)
            csum = sum_dir(np.moveaxis(prod, 0, -1), up)
            M_R1 = up(M_R1 + csum)

        g_e0 = up(th_lo * np.maximum(up(1.0 - dn(2.0 * th_lo)), 0.0))
        g_e1 = up(th_hi * np.maximum(up(1.0 - dn(2.0 * th_hi)), 0.0))
        g_max = np.minimum(np.where((th_lo <= 0.25) & (th_hi >= 0.25), 0.125, np.maximum(g_e0, g_e1)), 0.125)
        g_min = dn(th_lo * np.maximum(dn(1.0 - up(2.0 * th_hi)), 0.0))
        sum_ssd_lo = np.zeros_like(g_min)
        sum_ssd_hi = np.zeros_like(g_max)
        for n in range(1, self.n_res + 1):
            n2 = float(n * n)
            u0, u1 = S["Sn_lo"][n], S["Sn_hi"][n]
            pl, ph = _signed_mul_ivl(u0, u1, u0, u1)
            sl_n, sh_n = _div_pos_ivl(pl, ph, dn(n2 * pi2_lo), up(n2 * pi2_hi))
            sum_ssd_lo = dn(sum_ssd_lo + sl_n)
            sum_ssd_hi = up(sum_ssd_hi + sh_n)
        Ad = np.maximum(np.maximum(up(g_max - sum_ssd_lo), up(sum_ssd_hi - g_min)), 0.0)
        Ad = np.where(anyr, Ad, 0.0)
        d_R1 = _diag_chunk_up(W1, up(delta * Ad))
        U_R1 = self.sym_scale(M_R1, d_R1)
        return M_R1, d_R1, U_R1

    def cache_path(self):
        if not self.cache_dir:
            return None
        cdir = self.cache_dir if os.path.isabs(self.cache_dir) else os.path.join(HERE, self.cache_dir)
        return os.path.join(cdir, "r1cache_L%d_nr%d_nres%d_N%d.npz" % (self.n_lat, self.nr, self.n_res, self.N))

    def prepare_base(self, force_rebuild=False):
        """Load verified lambda-independent (S, M_R1, d_R1, U_R1) cache or build & save it."""
        cpath = self.cache_path()
        live_srcs = _source_hashes()
        expected_meta = dict(
            n_lat=self.n_lat, nr=self.nr, n_res=self.n_res, N=self.N,
            arbprep_cache_sha256=self.K.meta["cache_sha256"],
            T0_lo=self.T0lo, T0_hi=self.T0hi,
            sources=live_srcs,
        )
        if cpath and (not force_rebuild) and os.path.exists(cpath):
            z = np.load(cpath, allow_pickle=False)
            meta = json.loads(str(z["meta_json"]))
            ok = all(meta.get(k) == expected_meta[k] for k in expected_meta)
            if ok:
                arrs = {k: z[k] for k in CACHE_ARRAY_KEYS}
                csha = _content_sha256(arrs)
                if csha != meta.get("content_sha256"):
                    raise ValueError("R1 cache content_sha256 mismatch on %s" % cpath)
                S = {k: arrs[k] for k in CACHE_ARRAY_KEYS if k not in ("M_R1", "d_R1", "U_R1")}
                self._attach_modes(S, tuple(range(1, self.n_res + 1)))
                self.S = S
                self.M_R1, self.d_R1, self.U_R1 = arrs["M_R1"], arrs["d_R1"], arrs["U_R1"]
                self.r1_cache_content_sha256 = csha
                log("loaded verified R1 cache %s (sha=%s, %d boxes)  %.1fs" % (
                    os.path.basename(cpath), csha[:12], S["ia0"].size, time.time() - self.t0
                ))
                return
            log("R1 cache %s provenance mismatch; rebuilding..." % os.path.basename(cpath))

        B = self.K.lattice_boxes(range(self.K.n_lat))
        S, _ = self._enrich_boxes_n(B, modes=tuple(range(1, self.n_res + 1)))
        log("%d live boxes (%d diag, %d top-edge, n_res=%d)  %.1fs" % (
            S["ia0"].size, int(S["diag"].sum()), int(S["top"].sum()), self.n_res, time.time() - self.t0
        ))
        M_R1, d_R1, U_R1 = self._build_R1_only(S)
        log("built lambda-independent R1 (n_res=%d)  %.1fs" % (self.n_res, time.time() - self.t0))
        arrs = {k: S[k] for k in CACHE_ARRAY_KEYS if k not in ("M_R1", "d_R1", "U_R1")}
        arrs["M_R1"], arrs["d_R1"], arrs["U_R1"] = M_R1, d_R1, U_R1
        csha = _content_sha256(arrs)
        self.S = S
        self.M_R1, self.d_R1, self.U_R1 = M_R1, d_R1, U_R1
        self.r1_cache_content_sha256 = csha
        if cpath:
            os.makedirs(os.path.dirname(cpath), exist_ok=True)
            meta = dict(expected_meta, content_sha256=csha)
            tmp = cpath + ".tmp.%d.npz" % os.getpid()
            np.savez(tmp, meta_json=np.array(json.dumps(meta, sort_keys=True)), **arrs)
            os.replace(tmp, cpath)
            log("saved verified R1 cache %s (sha=%s)  %.1fs" % (
                os.path.basename(cpath), csha[:12], time.time() - self.t0
            ))

    # ---- Per-cell Rc (mode-by-mode low-memory build) ----
    def build_Rc(self, x_hi):
        """Rigorous non-resonant modes n = n_res + 1 .. N plus rational integral tail for lambda <= x_hi * Sigma."""
        S, K = self.S, self.K
        nr = self.nr
        anyr = S["anyr"]
        alpha, beta, alpha2 = S["alpha"], S["beta"], S["alpha2"]
        delta = up(alpha * beta)
        delta[:, 0] = up(alpha2 * beta[:, 0])
        Wd0, Tup = S["Wd0"], S["Tup"]
        t1min_all = dn(self.T0lo / sqrt_up(fup(x_hi)))
        tau = up(Tup / t1min_all)
        tau2 = up(tau * tau)
        M_Rc = np.zeros((nr, nr), dtype=float)
        d_Rc = np.zeros(nr, dtype=float)
        base = up(up(Wd0 * up(Tup * tau2)) / K.FP2_lo)
        for n in range(self.n_res + 1, K.N + 1):
            n2 = float(n * n)
            den = dn(n2 * dn(n2 - tau2))
            if np.any(den <= 0.0):
                raise ArithmeticError("non-resonant denominator <= 0 at mode %d for x_hi=%s" % (n, x_hi))
            Wn = up(base / den)
            mm = np.where(anyr, K.sin_sup(S["th_lo"], S["th_hi"], n), 0.0)
            M_Rc = up(M_Rc + _rank1_chunk_up(Wn, up(alpha * mm), up(beta * mm)))
            d_Rc = up(d_Rc + _diag_chunk_up(Wn, up(delta * up(mm * mm))))

        N1 = K.N + 1
        c_tail_q = (Fr(1, N1 ** 4) + Fr(1, 3 * (N1 ** 3))) / (1 - x_hi / Fr(N1 * N1))
        ctail_hi = fup(c_tail_q)
        Wt = up(base * ctail_hi)
        M_Rc = up(M_Rc + _rank1_chunk_up(Wt, alpha, beta))
        d_Rc = up(d_Rc + _diag_chunk_up(Wt, delta))
        return M_Rc, d_Rc

    # ---- Per-mode off-strip subtracted rows (exact Fubini cell-0) ----
    def _accum_Kno_from(self, n, x_hi, S_src, off_idx, S_gam, gam_idx, top_Llo, top_Tlo, tnmax):
        """Accumulate mode-n off-strip subtracted rows (zero sampling, exact Fubini cell-0)."""
        K, qe = self.K, self.qe
        nr = self.nr
        if off_idx.size == 0:
            return np.zeros((nr, nr), dtype=float), np.zeros(nr, dtype=float)
        n2 = float(n * n)
        Tup = S_src["Tup"][off_idx]
        q = up(up(fup(x_hi) * up(Tup * Tup)) / dn(n2 * dn(self.T0lo * self.T0lo)))
        if np.any(q >= 1.0):
            raise ArithmeticError("off-strip box with c_%d pole" % n)
        cn_off = up(up(Tup / dn(n2 * K.FP2_lo)) / dn(1.0 - q))
        Wk = up(S_src["Wd0"][off_idx] * cn_off)

        U_mat = np.zeros((off_idx.size, nr), dtype=float)
        V_mat = np.zeros((off_idx.size, nr), dtype=float)
        diag0 = np.zeros(off_idx.size, dtype=float)
        da_off = np.maximum(up(qe.tH[S_src["ia1"][off_idx]] - qe.tL[S_src["ia0"][off_idx]]), 0.0)
        db_off = np.maximum(up(qe.tH[S_src["ib1e"][off_idx]] - qe.tL[S_src["ib0"][off_idx]]), 0.0)
        al0_off = S_src["alpha"][off_idx, 0]
        al2_off = S_src["alpha2"][off_idx]
        Sn_lo_s, Sn_hi_s, Sn_abs_s = S_src["Sn_lo"][n], S_src["Sn_hi"][n], S_src["Sn_abs"][n]
        Sn_lo_g, Sn_hi_g = S_gam["Sn_lo"][n], S_gam["Sn_hi"][n]
        M0_s, M0_g = S_src["M0_n"][n], S_gam["M0_n"][n]

        Ggam = gam_idx[np.argsort(S_gam["Llo"][gam_idx])]
        for kk, idx in enumerate(off_idx):
            ov = Ggam[(S_gam["Llo"][Ggam] <= S_src["Lhi"][idx]) & (S_gam["Lhi"][Ggam] >= S_src["Llo"][idx])]
            da, db = da_off[kk], db_off[kk]
            sn_0 = Sn_abs_s[idx, 0]
            if ov.size == 0:
                D = Sn_abs_s[idx]
                u0 = up(al0_off[kk] * sn_0)
                if np.isfinite(M0_s[idx]):
                    u0 = fmin_safe(u0, up(da * M0_s[idx]))
                d0 = up(db * up(al2_off[kk] * up(sn_0 * sn_0)))
                if np.isfinite(M0_s[idx]):
                    d0 = fmin_safe(d0, up(up(da * db) * up(M0_s[idx] * M0_s[idx])))
            else:
                meets = bool(np.any((top_Llo >= S_src["Lhi"][idx]) & (top_Tlo > tnmax)))
                PSlo = np.min(Sn_lo_g[ov], 0)
                PShi = np.max(Sn_hi_g[ov], 0)
                D = np.maximum(up(Sn_hi_s[idx] - PSlo), up(PShi - Sn_lo_s[idx]))
                if not meets:
                    D = np.maximum(D, Sn_abs_s[idx])
                Pabs = np.maximum(np.abs(PSlo), np.abs(PShi))
                D = np.where(S_src["anyr"][idx] | (Pabs > 0.0), D, 0.0)
                M0_ov = float(np.max(M0_g[ov]))
                if not np.isfinite(M0_ov):
                    raise ArithmeticError("infinite M0_%d on Gamma_%d partner box for box %d" % (n, n, int(idx)))
                u0_fub = up(up(al0_off[kk] * sn_0) + up(da * M0_ov))
                if np.isfinite(M0_s[idx]):
                    u0 = fmin_safe(u0_fub, up(da * up(M0_s[idx] + M0_ov)))
                else:
                    u0 = u0_fub
                t_a = up(al2_off[kk] * up(sn_0 * sn_0))
                t_b = up(2.0 * up(up(al0_off[kk] * sn_0) * M0_ov))
                t_c = up(da * up(M0_ov * M0_ov))
                d0_fub = up(db * up(up(t_a + t_b) + t_c))
                if np.isfinite(M0_s[idx]):
                    m_sum = up(M0_s[idx] + M0_ov)
                    d0 = fmin_safe(d0_fub, up(up(da * db) * up(m_sum * m_sum)))
                else:
                    d0 = d0_fub
            U_mat[kk, 0] = u0
            U_mat[kk, 1:] = up(da * D[1:])
            V_mat[kk, 0] = db
            V_mat[kk, 1:] = up(db * D[1:])
            diag0[kk] = d0

        M_K = _rank1_chunk_up(Wk, U_mat, V_mat)
        d_vec = up(U_mat * V_mat)
        d_vec[:, 0] = diag0
        d_K = _diag_chunk_up(Wk, d_vec)
        return M_K, d_K

    # ---- Mode-n Tightened Lemma NC v2 ----
    def bM_NC_n(self, n, i, ov, Tlo, tnmin, Dmax, cE, kap, phip, ell):
        """Mode-n Tightened Lemma NC v2 (PHASE2.md / LEMMA_NC.md) with S10 NaN guards."""
        S, qe, A = self.S, self.qe, self.K.A
        pi_hi = self.K.meta["pi_hi"]
        n2_f = float(n * n)
        c_cr = 1.0 if n == 1 else 4.0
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
        if not (a_s > 0.0 and a_lo_B > 0.0 and W_s > 0.0 and b_s > 0.0 and cE > 0.0):
            return np.inf
        cq = int(np.searchsorted(qe.tL, b_s, side="left"))
        if cq >= qe.tL.size:
            return np.inf
        Qs = float(A["qn_lo"][cq])
        cm = int(np.searchsorted(qe.tH, a_s, side="right")) - 1
        if not (Qs > 0.0 and cm >= 1):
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
        LB = up(1.0 / dn(2.0 * dn(tnmin * sQ)))
        LB2 = up(LB * LB)
        aD = up(1.0 / dn(2.0 * dn(dn(Tlo * tnmin) * sQ)))
        Sab_hi = up(2.0 * up(a_eff + b_s))
        rho_d = up(up(2.0 * b_s) / Sab_hi)
        xmax = up(Dmax / cE)
        pi2 = up(pi_hi * pi_hi)
        phi2_avg = up(up(pi2 - 4.0) * 0.5)
        four_pi2_n2 = up(up(4.0 * pi2) * n2_f)
        four_pi2_n2_cs1 = up(four_pi2_n2 * CS1_HI)

        aE_coeff = up(up(M1 * W_s) / dn(4.0 * dn(Tlo * p32_dn(Qs))))
        IA_pre = up(up(up(0.5 * phi2_avg) * up(ws_B * W_s)) * up(aE_coeff * aE_coeff))
        IB_pre = up(up(ws_B * W_s) * LB2)
        Ish_pre = up(up(up(up(C_SH * pi2) * n2_f) * LB2) * up(ws * W_s))
        GD = up(up(up(up(four_pi2_n2 * CS2_HI) * phi2_avg) * up(ws_B * W_s)) * up(aD * aD))
        I_del = up(up(GD * Dmax) * ell)
        W_min2_lo = dn(W_min * W_min) if W_min > 0.0 else 0.0
        ew_c = up(E_HI * W_c)
        ew_c2 = up(ew_c * ew_c)
        u0_wc2 = up(U0_HI * W_c2_hi)

        best = np.inf
        for nu1_hi, nu1_prod_lo in NU_GRID:
            d1 = up(rho_d * nu1_hi)
            if not (nu1_hi <= 0.125 and d1 <= 0.0625 and d1 > 0.0):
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
            I_lip_num = up(up(four_pi2_n2_cs1 * up(sAB * sAB)) + Ish)

            K_full = up(up(Sab_hi * xmax) / denom_K)
            K_ell = up(up(Sab_hi * ell) / denom_K)

            if ew_c2 <= K_full and W_c2_lo > 0.0:
                g1 = up(W_c * log1p_up(up(K_full / W_c2_lo)))
            else:
                g1 = up(up(2.0 * sqrt_up(K_full)) / E_LO)
            cr_best = up(ws * g1)

            if u0_wc2 <= K_ell and W_c2_lo > 0.0:
                g2 = up(W_c * log1p_up(up(1.0 + up(K_ell / W_c2_lo))))
            else:
                g2 = up(CH_HI * sqrt_up(K_ell))
            cr_best = fmin_safe(cr_best, up(ws * g2))

            if W_min2_lo > 0.0:
                arg1 = up(K_full / W_min2_lo)
                arg2 = up(1.0 + up(K_ell / W_min2_lo))
                cr3 = up(Phi_s * log1p_up(fmin_safe(arg1, arg2)))
                cr_best = fmin_safe(cr_best, cr3)

            cr_scaled = up(c_cr * cr_best)
            tot_line = up(up(up(I_lip_num + cr_scaled) / cE) + I_del)
            b = up(up(phip * kap) * tot_line)
            if math.isnan(float(b)):
                raise ArithmeticError("NaN in bM_NC_n(mode=%d) on box %d" % (n, int(i)))
            if b < best:
                best = b
        return best

    # ---- Per-mode K_{n,o} + adaptive thin strip over subcells ----
    def build_mode_n(self, n, x_lo, x_hi, cuts, w_q, w_fine_q, k_ref):
        """Build U_{Kn,o} and per-subcell strip trace rows for resonant mode n on [x_lo, x_hi]."""
        S_c, K, qe = self.S, self.K, self.qe
        k = int(k_ref)
        if k < 1:
            raise ValueError("strip_refine must be >= 1")
        n_f = float(n)
        w = dn(fdn(w_q) * self.T0lo)
        w_fine = dn(fdn(w_fine_q) * self.T0lo)
        wn = dn(n_f * w)
        wn_fine = dn(n_f * w_fine)
        tnmin = dn(dn(n_f * self.T0lo) / sqrt_up(fup(x_hi)))
        tnmax = up(up(n_f * self.T0hi) / sqrt_dn(fdn(x_lo)))
        topG = np.where(S_c["top"])[0]
        top_Llo, top_Tlo = S_c["Llo"][topG], S_c["Tlo"][topG]

        gam_c = np.where((S_c["Tlo"] <= tnmax) & (S_c["Tup"] >= tnmin))[0]
        off_c = np.where(S_c["Tup"] <= dn(tnmin - wn))[0]
        band_c = np.where((S_c["Tup"] > dn(tnmin - wn)) & (S_c["Tlo"] < tnmax))[0]

        union_idx = np.unique(np.concatenate([band_c, gam_c]))
        if k == 1 or union_idx.size == 0:
            S_sub = {key: (S_c[key][union_idx] if isinstance(S_c[key], np.ndarray)
                           else {m: v[union_idx] for m, v in S_c[key].items()}) for key in S_c}
            from_band = np.isin(union_idx, band_c)
        else:
            B_u = {key: S_c[key][union_idx] for key in ("ia0", "ia1", "ib0", "ib1")}
            sub_raw = K.split_sub(B_u, k)
            band_mask_u = np.isin(union_idx, band_c)
            from_band_all = band_mask_u[sub_raw["parent"]]
            S_sub, live = self._enrich_boxes_n(sub_raw, modes=(n,))
            from_band = from_band_all[live]

        gam_sub = np.where((S_sub["Tlo"] <= tnmax) & (S_sub["Tup"] >= tnmin))[0]
        off_sub = np.where(from_band & (S_sub["Tup"] <= dn(tnmin - wn_fine)) & np.isfinite(S_sub["N_n"][n]))[0]
        strip_sub_mask = (
            from_band
            & ~((S_sub["Tup"] <= dn(tnmin - wn_fine)) & np.isfinite(S_sub["N_n"][n]))
            & (S_sub["Tlo"] < tnmax)
        )

        M1, d1 = self._accum_Kno_from(n, x_hi, S_c, off_c, S_sub, gam_sub, top_Llo, top_Tlo, tnmax)
        M2, d2 = self._accum_Kno_from(n, x_hi, S_sub, off_sub, S_sub, gam_sub, top_Llo, top_Tlo, tnmax)
        M_Kno, d_Kno = up(M1 + M2), up(d1 + d2)

        S_orig = self.S
        if hasattr(self, "_Qc"):
            del self._Qc

        cE = np.inf
        Tc = tnmax
        cE_boxes_cnt = 0
        if strip_sub_mask.any():
            Tc = float(np.min(S_sub["Tlo"][strip_sub_mask]))
            if not math.isfinite(Tc):
                raise ArithmeticError("non-finite Tc on mode %d strip" % n)
            reg_sub = np.where((S_sub["Tup"] >= Tc) & (S_sub["Tlo"] <= tnmax))[0]
            if reg_sub.size == 0:
                raise ArithmeticError("empty reg_sub on mode %d strip" % n)
            self.S = S_sub
            rd = S_sub["diag"][reg_sub]
            cEb = np.empty(reg_sub.size)
            if (~rd).any():
                cEb[~rd] = self.cE_boxes(reg_sub[~rd])
            if rd.any():
                cEb[rd] = cE_diag(K, S_sub["ia0"][reg_sub[rd]], S_sub["ib1e"][reg_sub[rd]])
            if not np.all(np.isfinite(cEb)):
                raise ArithmeticError("non-finite cEb on mode %d strip" % n)
            cE = float(np.min(cEb))
            out_mask = np.ones(S_orig["ia0"].size, dtype=bool)
            out_mask[union_idx] = False
            reg_out = np.where(out_mask & (S_orig["Tup"] >= Tc) & (S_orig["Tlo"] <= tnmax))[0]
            cE_boxes_cnt = int(reg_sub.size + reg_out.size)
            if reg_out.size:
                self.S = S_orig
                rdo = S_orig["diag"][reg_out]
                cEbo = np.empty(reg_out.size)
                if (~rdo).any():
                    cEbo[~rdo] = self.cE_boxes(reg_out[~rdo])
                if rdo.any():
                    cEbo[rdo] = cE_diag(K, S_orig["ia0"][reg_out[rdo]], S_orig["ib1e"][reg_out[rdo]])
                if not np.all(np.isfinite(cEbo)):
                    raise ArithmeticError("non-finite cEbo on mode %d strip" % n)
                cE_out = float(np.min(cEbo))
                # Claude S10 fix: NaN-safe minimum (fails closed on NaN instead of Python min dropping NaN)
                cE = fmin_safe(cE, cE_out)
                self.S = S_sub
            if not (math.isfinite(cE) and cE > 0.0):
                raise ArithmeticError("c_E not finite positive on mode %d strip" % n)
        else:
            self.S = S_sub

        rows = []
        n2_f = float(n * n)
        D2 = up(K.D * K.D)
        for x0, x1 in zip(cuts[:-1], cuts[1:]):
            tn_l = dn(dn(n_f * self.T0lo) / sqrt_up(fup(x1)))
            tn_u = up(up(n_f * self.T0hi) / sqrt_dn(fdn(x0)))
            lam_lo = dn(dn(fdn(x0) * K.FP2_lo) / up(self.T0hi * self.T0hi))
            gam = np.where((S_sub["Tlo"] <= tn_u) & (S_sub["Tup"] >= tn_l))[0]
            Ggam = gam[np.argsort(S_sub["Llo"][gam])]
            far_m = strip_sub_mask & (S_sub["Tup"] <= dn(tn_l - wn_fine)) & np.isfinite(S_sub["N_n"][n])
            far_i = np.where(far_m)[0]
            strip_i = np.where(strip_sub_mask & (~far_m) & (S_sub["Tlo"] < tn_u))[0]

            F_sub = 0.0
            if far_i.size:
                Tup_f = S_sub["Tup"][far_i]
                qf = up(up(fup(x1) * up(Tup_f * Tup_f)) / dn(n2_f * dn(self.T0lo * self.T0lo)))
                if np.any(qf >= 1.0):
                    raise ArithmeticError("far sub-box with c_%d pole" % n)
                cn_f = up(up(Tup_f / dn(n2_f * K.FP2_lo)) / dn(1.0 - qf))
                Fb = np.zeros(far_i.size, dtype=float)
                for kk, i in enumerate(far_i):
                    ov = Ggam[(S_sub["Llo"][Ggam] <= S_sub["Lhi"][i]) & (S_sub["Lhi"][Ggam] >= S_sub["Llo"][i])]
                    NB = S_sub["N_n"][n][i]
                    if ov.size == 0:
                        nd = NB
                    else:
                        NP = float(np.max(S_sub["N_n"][n][ov]))
                        sr = up(sqrt_up(NB) + sqrt_up(NP))
                        crude = up(sr * sr)
                        meets = bool(np.any((top_Llo >= S_sub["Lhi"][i]) & (top_Tlo > tn_u)))
                        PSlo = np.min(S_sub["Sn_lo"][n][ov], 0)
                        PShi = np.max(S_sub["Sn_hi"][n][ov], 0)
                        dcell = np.maximum(up(S_sub["Sn_hi"][n][i] - PSlo), up(PShi - S_sub["Sn_lo"][n][i]))
                        if not meets:
                            dcell = np.maximum(dcell, S_sub["Sn_abs"][n][i])
                        Pabs = np.maximum(np.abs(PSlo), np.abs(PShi))
                        dcell = np.where(S_sub["anyr"][i] | (Pabs > 0.0), dcell, 0.0)
                        sr0 = up(sqrt_up(S_sub["N0_n"][n][i]) + sqrt_up(float(np.max(S_sub["N0_n"][n][ov]))))
                        c0 = up(sr0 * sr0)
                        nd_cell = up(sum_dir(up(up(dcell[1:] * dcell[1:]) * D2[1:]), up) + c0)
                        nd = fmin_safe(crude, nd_cell)
                    area = up(
                        up(qe.tH[S_sub["ia1"][i]] - qe.tL[S_sub["ia0"][i]])
                        * up(qe.tH[S_sub["ib1e"][i]] - qe.tL[S_sub["ib0"][i]])
                    )
                    Fb[kk] = up(up(up(S_sub["Wd0"][i] * area) * cn_f[kk]) * nd)
                F_sub = float(up(K.C32 * sum_dir(Fb, up)))
                if not math.isfinite(F_sub):
                    raise ArithmeticError("non-finite F_sub on mode %d subcell [%s, %s]" % (n, x0, x1))

            e_lo, e_hi = self.eps_range(strip_i) if strip_i.size else (np.empty(0), np.empty(0))
            s_arr = np.zeros(strip_i.size)
            s_diag_arr = np.zeros(strip_i.size)
            wins = dict(X=0, H1s=0, NC=0, H0p=0, ALT=0)
            for kk, i in enumerate(strip_i):
                is_d = bool(S_sub["diag"][i])
                Tlo, Tup = S_sub["Tlo"][i], S_sub["Tup"][i]
                ell = fmax_safe(up(e_hi[kk] - e_lo[kk]), 0.0)
                dL = fmax_safe(up(S_sub["Lhi"][i] - S_sub["Llo"][i]), 0.0)
                phip = up(1.5 * sqrt_up(e_hi[kk]))
                kap = up(Tup / dn(lam_lo * dn(tn_l + Tlo)))
                NB = S_sub["N_n"][n][i]
                Dmax = up(tn_u - Tlo)
                Dmin = dn(tn_l - Tup)
                ov = gam[(S_sub["Llo"][gam] <= S_sub["Lhi"][i]) & (S_sub["Lhi"][gam] >= S_sub["Llo"][i])]
                meets = bool(ov.size) and bool(np.any((top_Llo >= S_sub["Lhi"][i]) & (top_Tlo > tn_u)))
                bX = 0.0
                if not meets:
                    bX = up(up(up(1.5 * kap) * NB) * up(up(2.0 * sqrt_up(ell)) / cE))
                    if Dmin > 0.0:
                        bX = fmin_safe(bX, up(up(up(phip * kap) * NB) * up(ell / Dmin)))
                bM = 0.0
                winner = "X"
                if ov.size:
                    bM_nc = self.bM_NC_n(n, int(i), ov, Tlo, tn_l, Dmax, cE, kap, phip, ell)
                    bM_alt = np.inf
                    if Dmin > 0.0:
                        NP = float(np.max(S_sub["N_n"][n][ov]))
                        sr = up(sqrt_up(NB) + sqrt_up(NP))
                        MB = up(sr * sr)
                        bM_alt = up(up(up(phip * kap) * MB) * up(ell / Dmin))
                    bM_h1s = np.inf
                    bM_h0p = np.inf
                    if not is_d:
                        a_lo, a_hi = qe.tL[S_sub["ia0"][i]], qe.tH[S_sub["ia1"][i]]
                        b_lo, b_hi = qe.tL[S_sub["ib0"][i]], qe.tH[S_sub["ib1e"][i]]
                        bma = dn(b_lo - a_hi)
                        m_lo = dn(dn(a_lo + b_lo) * 0.5)
                        m_hi = up(up(a_hi + b_hi) * 0.5)
                        ap_lo = float(np.min(qe.tL[S_sub["ia0"][ov]]))
                        Q1 = fmin_safe(
                            float(Q_lo_safe(qe, np.array([S_sub["ia1"][i]]), np.array([S_sub["ib1e"][i]]), 1.0)[0]),
                            float(np.min(Q_lo_safe(qe, S_sub["ia1"][ov], S_sub["ib1e"][ov], 1.0))),
                        )
                        h1s_1 = self.bM_H1s(
                            int(i), ov, a_lo, a_hi, b_lo, b_hi, bma, m_lo, ap_lo, Q1,
                            Tlo, tn_l, Dmax, cE, kap, phip, ell,
                        )
                        if math.isnan(float(h1s_1)):
                            raise ArithmeticError("NaN in bM_H1s on mode %d box %d" % (n, int(i)))
                        bM_h1s = up(n2_f * h1s_1) if np.isfinite(h1s_1) else np.inf
                        h0p_1 = self.bM_H0p(
                            int(i), ov, a_lo, a_hi, b_lo, b_hi, bma, m_lo, m_hi, Q1,
                            Tlo, tn_l, Dmax, cE, kap, phip, ell,
                        )
                        if math.isnan(float(h0p_1)):
                            raise ArithmeticError("NaN in bM_H0p on mode %d box %d" % (n, int(i)))
                        bM_h0p = up(n2_f * h0p_1) if np.isfinite(h0p_1) else np.inf
                    bM = fmin_safe(fmin_safe(bM_nc, bM_h1s), fmin_safe(bM_h0p, bM_alt))
                    if not np.isfinite(bM):
                        raise ArithmeticError("infinite mode-%d M-part on box %d" % (n, int(i)))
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
                    raise ArithmeticError("non-finite mode-%d sB on box %d" % (n, int(i)))
                s_arr[kk] = sB
                if is_d:
                    s_diag_arr[kk] = sB
            S_thin = float(sum_dir(s_arr, up)) if strip_i.size else 0.0
            S_diag = float(sum_dir(s_diag_arr, up)) if strip_i.size else 0.0
            S_strip_val = float(up(F_sub + S_thin))
            if not (math.isfinite(S_thin) and math.isfinite(S_strip_val)):
                raise ArithmeticError("non-finite S_strip on mode %d subcell [%s, %s]" % (n, x0, x1))
            rows.append(dict(
                x_lo=str(x0), x_hi=str(x1), eta_lo=str(x0 - 1), eta_hi=str(x1 - 1),
                F_sub=F_sub, S_thin=S_thin, S_strip=S_strip_val, S_diag=S_diag,
                far_subboxes=int(far_i.size), strip_subboxes=int(strip_i.size), wins=wins,
            ))

        self.S = S_orig
        if hasattr(self, "_Qc"):
            del self._Qc
        meta = dict(
            cE_min=cE, Tc=Tc, cE_boxes=cE_boxes_cnt,
            k_off_coarse=int(off_c.size), k_off_refined=int(off_sub.size),
            k_strip_thin=int(strip_sub_mask.sum()), gamma_refined=int(gam_sub.size),
            strip_refine=k, w_over_T0=str(w_q), w_fine_over_T0=str(w_fine_q),
        )
        return M_Kno, d_Kno, rows, meta

    # ---- Full finite-cell certification ----
    def certify_cell(self, x_lo, x_hi, w_over_T0="1/400", w_fine_over_T0="1/3200",
                     strip_refine=8, ncell=16, save_npz=True, out_path=""):
        """Certify closed interval [x_lo * Sigma, x_hi * Sigma] inside ]n_res^2, (n_res+1)^2[."""
        if self.S is None:
            self.prepare_base()
        t_c = time.time()
        xl, xh = Fr(x_lo), Fr(x_hi)
        if not (xl > self.n_res ** 2 and xl <= xh and xh < (self.n_res + 1) ** 2):
            raise ValueError("need n_res^2 < x_lo <= x_hi < (n_res + 1)^2, got [%s, %s] for n_res=%d" % (
                xl, xh, self.n_res
            ))
        ncell = int(ncell)
        if ncell < 1:
            raise ValueError("ncell must be >= 1")
        if xl == xh:
            cuts = [xl, xh]
        else:
            cuts = [xl + (xh - xl) * Fr(j, ncell) for j in range(ncell + 1)]

        def _per_mode(val, conv):
            if isinstance(val, (list, tuple)):
                if len(val) != self.n_res:
                    raise ValueError("per-mode parameter length %d != n_res=%d" % (len(val), self.n_res))
                return [conv(v) for v in val]
            return [conv(val)] * self.n_res

        w_list = _per_mode(w_over_T0, Fr)
        wf_list = _per_mode(w_fine_over_T0, Fr)
        k_list = _per_mode(strip_refine, int)

        M_Rc, d_Rc = self.build_Rc(xh)
        U_Rc = self.sym_scale(M_Rc, d_Rc)
        U_R1 = self.U_R1
        U_K_sum = np.zeros_like(U_R1)
        U_K_modes = {}
        mode_meta = {}
        mode_rows = {}
        D = self.K.D

        for n in range(1, self.n_res + 1):
            M_Kn, d_Kn, rows, meta = self.build_mode_n(
                n, xl, xh, cuts, w_list[n - 1], wf_list[n - 1], k_list[n - 1]
            )
            U_Kn = self.sym_scale(M_Kn, d_Kn)
            U_K_modes["U_K%d" % n] = U_Kn
            U_K_sum = up(U_K_sum + U_Kn)
            A_Kn = up(up(D[:, None] * U_Kn) * D[None, :])
            cw_Kn, _ = kernel.collatz_bound(A_Kn)
            sup_n = max(r["S_strip"] for r in rows)
            mode_meta["n%d" % n] = dict(cw_Ko=cw_Kn, sup_S_strip=sup_n, **meta)
            mode_rows["n%d" % n] = rows

        # Combine per-subcell strip traces across modes in exact Fraction arithmetic
        n_sub = len(cuts) - 1
        combined_subcells = []
        sup_strip_q = Fr(0)
        for j in range(n_sub):
            s_q = Fr(0)
            s_fl = 0.0
            by_m = {}
            for n in range(1, self.n_res + 1):
                rv = mode_rows["n%d" % n][j]["S_strip"]
                by_m["n%d" % n] = rv
                s_q += Fr(rv)
                s_fl = up(s_fl + rv)
            if Fr(s_fl) < s_q:
                raise ArithmeticError("subcell strip sum rounding error")
            if s_q > sup_strip_q:
                sup_strip_q = s_q
            combined_subcells.append(dict(
                x_lo=str(cuts[j]), x_hi=str(cuts[j + 1]),
                S_strip_by_mode=by_m, S_strip_sum_up=s_fl,
            ))
        sup_strip_fl = fup(sup_strip_q)

        U_rest = up(U_R1 + U_Rc)
        U_all = up(U_rest + U_K_sum)
        A_all = up(up(D[:, None] * U_all) * D[None, :])
        A_rest = up(up(D[:, None] * U_rest) * D[None, :])
        A_R1 = up(up(D[:, None] * U_R1) * D[None, :])
        A_Rc = up(up(D[:, None] * U_Rc) * D[None, :])

        cw_all, ev_all = kernel.collatz_bound(A_all)
        cw_rest, _ = kernel.collatz_bound(A_rest)
        cw_R1, _ = kernel.collatz_bound(A_R1)
        cw_Rc, _ = kernel.collatz_bound(A_Rc)
        exact_cw_q, exact_cw_fl = exact_cw_from_matrix(A_all)

        # Conservative exact-rational criterion: max(exact_cw, matvec_up_cw) + sup_strip_exact
        cw_cert_q = max(exact_cw_q, Fr(cw_all))
        tot_exact_q = cw_cert_q + sup_strip_q
        tot_up = fup(tot_exact_q)
        d10 = ceil_dec10(tot_exact_q)
        tot_exact_cw_only_q = exact_cw_q + sup_strip_q
        certified = bool(tot_exact_q < 1 and tot_exact_cw_only_q < 1 and Fr(tot_up) < 1)

        rec = dict(
            what="Phase 2 v2 rigorous finite-cell operator majorant (S4 npz + S5 + S10; v4-pinned, BLAS-free, exact-Fr CW)",
            x_lo=str(xl), x_hi=str(xh),
            eta_lo=str(xl - 1), eta_hi=str(xh - 1),
            lam_lo_over_Sigma=float(xl), lam_hi_over_Sigma=float(xh),
            params=dict(
                n_res=self.n_res, n_lat=self.n_lat, nr=self.nr, N=self.N,
                w_over_T0=[str(x) for x in w_list],
                w_fine_over_T0=[str(x) for x in wf_list],
                strip_refine=k_list, ncell=n_sub,
            ),
            modes=mode_meta,
            cw_R1=cw_R1, cw_Rc=cw_Rc, cw_rest=cw_rest,
            cw_op_all=cw_all, exact_cw_op_all=exact_cw_fl,
            float_eig_op_all=ev_all,
            sup_S_strip_total=sup_strip_fl,
            total_float_up=tot_up,
            total_decimal_up_1e10=d10,
            certified=certified,
            below_one=certified,
            margin=float(1 - tot_exact_q),
            combined_subcells=combined_subcells,
            mode_subcells=mode_rows,
            arbprep_cache_sha256=self.K.meta["cache_sha256"],
            r1_cache_content_sha256=self.r1_cache_content_sha256,
            T0_lo=self.T0lo, T0_hi=self.T0hi,
            sources=_source_hashes(),
            cell_seconds=round(time.time() - t_c, 1),
        )
        if out_path:
            p = out_path if os.path.isabs(out_path) else os.path.join(HERE, out_path)
            os.makedirs(os.path.dirname(p), exist_ok=True)
            if save_npz:
                npz_p = p[:-5] + ".npz" if p.endswith(".json") else p + ".npz"
                np.savez(npz_p, U_R1=U_R1, U_Rc=U_Rc, U_K_sum=U_K_sum, D=D, **U_K_modes)
                rec["npz_path"] = os.path.relpath(npz_p, ROOT)
                rec["npz_sha256"] = sha(npz_p)
            json.dump(rec, open(p, "w"), indent=1)
        return rec


def main():
    kw = json.loads(sys.argv[1]) if len(sys.argv) > 1 else {}
    out = kw.pop("out", "")
    save_npz = bool(kw.pop("save_npz", True))
    cache_dir = kw.pop("cache_dir", "cache")
    force_rebuild = bool(kw.pop("force_rebuild", False))
    n_res = kw.pop("n_res", 1)
    n_lat = kw.pop("n_lat", 256)
    nr = kw.pop("nr", 128)
    N = kw.pop("N", 16)
    eng = Phase2Engine(n_res=n_res, n_lat=n_lat, nr=nr, N=N, cache_dir=cache_dir)
    eng.prepare_base(force_rebuild=force_rebuild)
    rec = eng.certify_cell(save_npz=save_npz, out_path=out, **kw)
    summary = {k: rec[k] for k in (
        "x_lo", "x_hi", "params", "cw_R1", "cw_Rc", "cw_op_all", "exact_cw_op_all",
        "sup_S_strip_total", "total_float_up", "total_decimal_up_1e10",
        "certified", "margin", "cell_seconds",
    )}
    if "npz_path" in rec:
        summary["npz_path"] = rec["npz_path"]
        summary["npz_sha256"] = rec["npz_sha256"]
    print(json.dumps(summary, indent=1), flush=True)


if __name__ == "__main__":
    main()
