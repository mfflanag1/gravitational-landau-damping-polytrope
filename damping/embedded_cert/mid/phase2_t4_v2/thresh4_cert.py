"""Rigorous 4*Sigma mode-2 continuum threshold bridge certifier (Track B, Phase 2, v2).

Bridges lambda in [x_-*Sigma, x_+*Sigma] straddling the mode-2 threshold lambda = 4*Sigma = (2*omega_min)^2
using two exact-rational, v4-pinned, BLAS-free regimes that meet at exact lambda = 4*Sigma:

  * Regime A ("left", 1 < lam_lo <= lam_hi <= 4, INCLUDING exact lambda = 4*Sigma):
      Mode n = 1 resonant (chi_1 = 1, adaptive k1 x k1 near-Gamma_1 refinement + thin strip);
      Mode n = 2 NON-RESONANT (Gamma_2 = empty on D_0): lambda=0 term stays in R1 (exact cancellation),
      increment inc_2(p; lam) <= (lam_hi/(4*Sigma)) * inc_1(p; Sigma)/4 bounded in the operator matrix U_Rc
      via v6-clean quadtree refinement + Step-1 Prop. 9.3(3) corner majorant (ZERO extra trace term!);
      Modes n >= 3 + exact rational tail in U_Rc.

  * Regime B ("right", 4 <= lam_lo < lam_hi < 9 with (lam_hi/4)*(xi_2 + zeta_2)^2 < 1):
      Mode n = 1 resonant (chi_1 = 1, identical to Regime A);
      Mode n = 2 uses Lemma 9.3 corner cut-off chi_2(T) = clip((T/T_0 - xi_2)/zeta_2, 0, 1):
        - Off-corner {T <= xi_2*T_0}: chi_2 = 0, lambda=0 term stays in R1, inc_2(lam_hi) in U_Rc;
        - Corner {T > xi_2*T_0}: keeping +T/(16*pi^2)*(S_2 G)^2 >= 0 in R1, the mode-2 corner operator
          C_{lam,2} is bounded by its scalar trace Tr C_{lam,2} on k2 x k2 refined corner sub-boxes
          (signed mode-2 Lemma F with N_2 < inf + mode-2 Tightened Lemma NC v2 / H1-s / H0' / ALT + S2 Q_lo_safe).
      Modes n >= 3 + exact rational tail in U_Rc.

v2 audit resolutions (Claude S4, S5, S10 + REVIEW-THRESH4 Minors M-1..M-7):
  - S4 / M-1: save_npz=True exports exact (U_R1, U_Rc, U_K1o, D, cw_v) with npz_sha256 for independent
    exact-Fraction Collatz-Wielandt replay in verify_thresh4_tiling.py --replay-npz.
  - S5 / M-7: explicit fail-closed runtime assertions Tc2 > up(xi2 * T0_hi) & Tc2 > corner_thr_lo
    (and Tc > up(xi * T0_hi) in phase2_t4_v2/nc_strip.py), plus explicit N_2 < inf check on far boxes.
  - S10: NaN-safe safe_min/safe_max, finite assertions on cE/cE2/sin_range_n/subcells, NaN-safe log1p_up.
  - M-2..M-6: dn(2.0 * ra0) on Choice-II a2II, exact integer decimal_ceil10, fail-closed verify_pinned_mid
    to self-contained phase2_t4_v2/nc_strip.py (unused boxwise_v2_mid removed), signed Lrange, _Qc cleanup.
  - Verified disk cache for lambda-independent (S, M_R1, d_R1, U_R1) with content_sha256 + source pinning.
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
MID = os.path.dirname(HERE)
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(MID)))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

import numpy as np  # noqa: E402
import nc_strip  # noqa: E402  (self-contained phase2_t4_v2/nc_strip.py; pins frozen Step-1 v4)
import kernel  # noqa: E402
from ivl import up, dn  # noqa: E402
from nc_strip import (  # noqa: E402
    fup, fdn, sqrt_up, sqrt_dn, p32_dn, log1p_up, sum_dir, cumsum_dir,
    safe_min, safe_max, Q_lo_safe, cE_diag, log, sha, PINNED_SRCS,
    E_LO, E_HI, U0_HI, CH_HI, C_B0, C_BL, C_B3, C_SH, CS1_HI, CS2_HI,
    NU_GRID,
)

# Fail-closed 64-hex pin to self-contained phase2_t4_v2/nc_strip.py (fixes REVIEW-THRESH4 M-4)
PINNED_MID = {
    "damping/embedded_cert/mid/phase2_t4_v2/nc_strip.py": "4f5304f747bd50bfe9e49f200d594827487e45d895c4f589d18b12bc546d394c",
}
_PINNED_MID_CHECKED = False


def verify_pinned_mid():
    """Fail-closed SHA-256 verification of pinned local nc_strip module."""
    global _PINNED_MID_CHECKED
    if _PINNED_MID_CHECKED:
        return
    for mod in (nc_strip,):
        rel = os.path.relpath(os.path.abspath(mod.__file__), ROOT)
        got = sha(mod.__file__)
        exp = PINNED_MID.get(rel)
        if exp is None or got != exp:
            raise ImportError("pinned local module %s hash mismatch: got %s expected %s" % (rel, got, exp))
    _PINNED_MID_CHECKED = True


verify_pinned_mid()

CACHE_S_KEYS = (
    "ia0", "ia1", "ib0", "ib1", "ib1e", "eps", "Tup", "Tup_raw", "tau",
    "empty", "Wb", "gap", "Wd0", "bma", "Qa", "Qb", "corner", "corner_part",
    "Tlo", "diag", "M0", "N0", "th_lo", "th_hi", "anyr", "full",
    "Shi", "Slo", "N", "alpha", "beta", "alpha2", "Llo", "Lhi", "top",
)
CACHE_ARRAY_KEYS = CACHE_S_KEYS + ("M_R1", "d_R1", "U_R1")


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
    srcs = [
        os.path.abspath(__file__),
        os.path.abspath(nc_strip.__file__),
    ] + PINNED_SRCS
    return {os.path.relpath(p, ROOT): sha(p) for p in srcs}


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
    """Rigorous signed interval [s_lo, s_hi] enclosing sin(2*pi*n*theta) for theta in [lo, hi] subset [0, 1/2]."""
    if not (np.all(np.isfinite(lo)) and np.all(np.isfinite(hi))):
        raise ArithmeticError("non-finite theta in sin_range_n")
    twoK = 2 * Kgrid
    halfK = Kgrid // 2
    threehalfK = 3 * halfK
    n_f = float(n)
    ml = np.floor(dn(dn(n_f * lo) * float(twoK))).astype(np.int64)
    mh = np.ceil(up(up(n_f * hi) * float(twoK))).astype(np.int64)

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


def exact_cw_fraction(U_list, D):
    """Exact-Fraction Collatz-Wielandt upper bound of A = D * (sum_k U_k) * D.
    Heuristic eigenvector v > 0 is computed in float; the actual bound max_i (A v)_i / v_i
    is evaluated in 100% exact Fraction arithmetic (zero BLAS in rigorous path).
    Returns (max_ratio_Fr, A, v)."""
    Uall = np.zeros_like(U_list[0])
    for U in U_list:
        if not (np.all(np.isfinite(U)) and np.all(U >= 0.0)):
            raise ArithmeticError("non-finite or negative U matrix")
        Uall = up(Uall + U)
    if not (np.all(np.isfinite(D)) and np.all(D >= 0.0)):
        raise ArithmeticError("non-finite or negative D vector")
    A = up(up(D[:, None] * Uall) * D[None, :])
    if not (np.all(np.isfinite(A)) and np.all(A >= 0.0)):
        raise ArithmeticError("non-finite or negative majorant entry")
    # Heuristic positive test vector (any strictly positive vector yields a valid CW upper bound)
    _, V = np.linalg.eigh(up(0.5 * up(A + A.T)))
    v = np.maximum(np.abs(V[:, -1]), 1e-12)
    v = v / float(np.max(v))
    for _ in range(5):
        v2 = kernel.matvec_up(A, v)
        v = np.maximum(v2 / float(np.max(v2)), 1e-12)
    nr = A.shape[0]
    v_q = [Fr(float(x)) for x in v]
    if not all(x > 0 for x in v_q):
        raise ArithmeticError("CW test vector not strictly positive")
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
    return max_ratio, A, v


def decimal_ceil10(q):
    """Exact integer 10-decimal ceiling of non-negative Fraction q (fixes REVIEW-THRESH4 M-3)."""
    if q < 0:
        raise ValueError("decimal_ceil10 requires non-negative Fraction")
    scale = 10 ** 10
    n_int = (q.numerator * scale + q.denominator - 1) // q.denominator
    return "%d.%010d" % (n_int // scale, n_int % scale)


class Thresh4Cert(nc_strip.MidCert):
    """Unified rigorous certifier for the 4*Sigma mode-2 threshold bridge (both Regime A and Regime B)."""

    def __init__(self, n_lat=256, nr=128, nstep=64, Mphi=256, N=16, cache_dir="cache"):
        verify_pinned_mid()
        self.t0 = time.time()
        self.K = kernel.Kernel(
            "3/2", n_lat=n_lat, nr=nr, nphi=512, N=N, MT=(256, 2048, 16384),
            gap_tol=0.1, refine_depth=6, log=log,
        )
        self.n_lat, self.nr, self.N = int(n_lat), int(nr), int(N)
        self.qe = self.K.qe
        self.T0lo, self.T0hi = self.K.T0_lo, self.K.T0_hi
        self.sinlo = np.maximum(dn(dn(self.K.sinK)), 0.0)
        self.nstep, self.Mphi = nstep, Mphi
        self.cache_dir = cache_dir
        self.r1_cache_content_sha256 = None
        self.nc_consts = {}
        self.h1_consts = {}
        self.S = None
        self._ang = None
        self._R1_cache = None
        self._refine_b_cache = None

    # ---------------------------------------------------------------- box enrichment
    def M0_box(self, S):
        K, qe = self.K, self.qe
        tL, tH = qe.tL, qe.tH
        t1h = K.tc_hi[1]
        a0, a1, b0 = tL[S["ia0"]], tH[S["ia1"]], tL[S["ib0"]]
        reach = a0 < t1h
        den = np.maximum(dn(b0 - a1), 1e-300)
        sig = np.clip(up(np.maximum(up(t1h - a0), 0.0) / den), 0.0, 1.0)
        ok = (sig < 1.0) & (b0 > t1h)
        Qmin = np.where(ok, Q_lo_safe(qe, S["ia1"], S["ib1e"], np.where(ok, sig, 0.5)), 0.0)
        gap = dn(b0 - t1h)
        two_pi = up(2.0 * K.meta["pi_hi"])
        with np.errstate(divide="ignore", over="ignore"):
            v = up(two_pi / dn(S["Tlo"] * sqrt_dn(np.maximum(dn(np.maximum(gap, 0.0) * Qmin), 0.0))))
        v = np.where(ok & (Qmin > 0) & (gap > 0), v, np.inf)
        return np.where(reach, v, 0.0)

    def _enrich_boxes(self, B_raw, with_mode2=False):
        """Compute rigorous box weights, finest T, diag, theta, reach, L-ranges, M0, N (and optional mode-2 data)."""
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
        S["Shi"] = np.where(anyr, K.sin_sup(th_lo, th_hi, 1), 0.0)
        S["Slo"] = np.where(full, self.sin_inf(th_lo, th_hi), 0.0)
        D2 = up(K.D * K.D)
        S["N"] = up(sum_dir(up(up(S["Shi"][:, 1:] * S["Shi"][:, 1:]) * D2[1:]), up) + S["N0"])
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
        if with_mode2:
            s2l, s2h = sin_range_n(K.sinK, self.sinlo, K.K, th_lo, th_hi, 2)
            s2l = np.where(anyr, np.where(full, s2l, np.minimum(s2l, 0.0)), 0.0)
            s2h = np.where(anyr, np.where(full, s2h, np.maximum(s2h, 0.0)), 0.0)
            s2abs = np.maximum(np.abs(s2l), np.abs(s2h))
            S["S2_lo"], S["S2_hi"], S["S2_abs"] = s2l, s2h, s2abs
            m0_2 = up(2.0 * S["M0"])
            n0_2 = np.where(np.isfinite(m0_2), up(K.rc_hi[1] * up(m0_2 * m0_2)), np.inf)
            S["M0_2"], S["N0_2"] = m0_2, n0_2
            S["N_2"] = up(sum_dir(up(up(s2abs[:, 1:] * s2abs[:, 1:]) * D2[1:]), up) + n0_2)
        return S, live

    def cache_path(self):
        if not self.cache_dir:
            return None
        cdir = self.cache_dir if os.path.isabs(self.cache_dir) else os.path.join(HERE, self.cache_dir)
        return os.path.join(cdir, "r1cache_thresh4_L%d_nr%d_N%d.npz" % (self.n_lat, self.nr, self.N))

    def prepare_base(self, force_rebuild=False):
        """Load verified lambda-independent (S, M_R1, d_R1, U_R1) cache or build & save it."""
        verify_pinned_mid()
        if (not force_rebuild) and self.S is not None and self._R1_cache is not None:
            return
        cpath = self.cache_path()
        live_srcs = _source_hashes()
        expected_meta = dict(
            n_lat=self.n_lat, nr=self.nr, N=self.N,
            arbprep_cache_sha256=self.K.meta["cache_sha256"],
            T0_lo=self.T0lo, T0_hi=self.T0hi,
            sources=live_srcs,
        )
        if cpath and (not force_rebuild) and os.path.exists(cpath):
            z = np.load(cpath, allow_pickle=False)
            meta = json.loads(str(z["meta_json"]))
            if all(meta.get(k) == expected_meta[k] for k in expected_meta):
                arrs = {k: z[k] for k in CACHE_ARRAY_KEYS}
                csha = _content_sha256(arrs)
                if csha != meta.get("content_sha256"):
                    raise ValueError("R1 cache content_sha256 mismatch on %s" % cpath)
                S = {k: arrs[k] for k in CACHE_S_KEYS}
                self.S = S
                self._ang = self.K.angular(S["th_lo"], S["th_hi"])
                self._R1_cache = (arrs["M_R1"], arrs["d_R1"], arrs["U_R1"])
                self.r1_cache_content_sha256 = csha
                log("loaded verified R1 cache %s (sha=%s, %d boxes)  %.1fs" % (
                    os.path.basename(cpath), csha[:12], S["ia0"].size, time.time() - self.t0
                ))
                return
            log("R1 cache %s provenance mismatch; rebuilding..." % os.path.basename(cpath))

        B = self.K.lattice_boxes(range(self.K.n_lat))
        S, _ = self._enrich_boxes(B, with_mode2=False)
        self.S = S
        self._ang = self.K.angular(S["th_lo"], S["th_hi"])
        log("%d live coarse boxes (%d diag, %d top-edge)  %.1fs" % (
            S["ia0"].size, int(S["diag"].sum()), int(S["top"].sum()), time.time() - self.t0
        ))
        M_R1, d_R1 = self._build_R1()
        U_R1 = self.sym_scale(M_R1, d_R1)
        self._R1_cache = (M_R1, d_R1, U_R1)
        arrs = {k: S[k] for k in CACHE_S_KEYS}
        arrs["M_R1"], arrs["d_R1"], arrs["U_R1"] = M_R1, d_R1, U_R1
        csha = _content_sha256(arrs)
        self.r1_cache_content_sha256 = csha
        log("built lambda-independent R1 (n_res=1, sha=%s)  %.1fs" % (csha[:12], time.time() - self.t0))
        if cpath:
            os.makedirs(os.path.dirname(cpath), exist_ok=True)
            meta = dict(expected_meta, content_sha256=csha)
            tmp = cpath + ".tmp.%d.npz" % os.getpid()
            np.savez(tmp, meta_json=np.array(json.dumps(meta, sort_keys=True)), **arrs)
            os.replace(tmp, cpath)
            log("saved verified R1 cache %s (sha=%s)  %.1fs" % (
                os.path.basename(cpath), csha[:12], time.time() - self.t0
            ))

    def sym_scale(self, M, d):
        nr = self.nr
        iu = np.triu_indices(nr, 1)
        X = np.zeros((nr, nr), dtype=float)
        X[iu] = M[iu]
        X = X + X.T
        X[np.diag_indices(nr)] = d
        return up(self.K.C32 * X)

    def _build_R1(self):
        """Rigorous interval enclosure of (T/4)|theta_<(1 - 2 theta_>) - s_1 s_1 / pi^2| on all live coarse boxes."""
        S, K = self.S, self.K
        nb, nr = S["ia0"].size, self.nr
        pi_lo, pi_hi = K.meta["pi_lo"], K.meta["pi_hi"]
        pi2_lo, pi2_hi = dn(pi_lo * pi_lo), up(pi_hi * pi_hi)
        th_lo, th_hi = S["th_lo"], S["th_hi"]
        S1lo, S1hi = S["Slo"], S["Shi"]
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
            ss_lo = dn(dn(S1lo[sl, :, None] * S1lo[sl, None, :]) / pi2_hi)
            ss_hi = up(up(S1hi[sl, :, None] * S1hi[sl, None, :]) / pi2_lo)
            upb = up(g_hi - ss_lo)
            neg_lob = up(ss_hi - g_lo)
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
        g_max = np.maximum(g_e0, g_e1)
        g_max = np.where((th_lo <= 0.25) & (th_hi >= 0.25), 0.125, g_max)
        g_max = np.minimum(g_max, 0.125)
        g_min = dn(th_lo * np.maximum(dn(1.0 - up(2.0 * th_hi)), 0.0))
        ssd_lo = dn(dn(S1lo * S1lo) / pi2_hi)
        ssd_hi = up(up(S1hi * S1hi) / pi2_lo)
        Ad = np.maximum(np.maximum(up(g_max - ssd_lo), up(ssd_hi - g_min)), 0.0)
        Ad = np.where(anyr, Ad, 0.0)
        d_R1 = _diag_chunk_up(W1, up(delta * Ad))
        return M_R1, d_R1

    # ---------------------------------------------------------------- v6-clean corner majorant for Regime A (n=2, lam<=4S)
    def _corner_rows_v6(self, cur, sel):
        """v6-clean Step-1 Prop. 9.3(3) corner rows (k = 3/2): zero 2^-40 allowances, zero double roundings."""
        K, qe = self.K, self.qe
        tL, tH = qe.tL, qe.tH
        ia0, ia1, ib0, ib1e = cur["ia0"][sel], cur["ia1"][sel], cur["ib0"][sel], cur["ib1e"][sel]
        Tl0, _ = K._T_level(ia0, ib0, 0)
        Tup, tau = cur["Tup"][sel], cur["tau"][sel]
        eps = np.maximum(cur["eps"][sel], 0.0)
        T0hi2 = up(self.T0hi * self.T0hi)
        tau2 = up(tau * tau)
        num_c = up(up(up(Tup * tau2) * T0hi2) * up(cur["bma"][sel] * up(cur["Qa"][sel] * cur["Qb"][sel])))
        den_c = dn(dn(2.0 * K.FP2_lo) * dn(self.T0lo + Tl0))
        Cb = up(num_c / den_c)
        al = dn(K.c1 * tL[ia0])
        be = dn(K.c2p * np.maximum(dn(tL[ib0] - tH[ia1]), 0.0))
        if not np.all(be > 0.0):
            raise ArithmeticError("corner box with b0 <= a1")
        da = np.maximum(up(tH[ia1] - tL[ia0]), 0.0)
        db = np.maximum(up(tH[ib1e] - tL[ib0]), 0.0)
        se = sqrt_up(eps)
        with np.errstate(divide="ignore", invalid="ignore"):
            estar_lo = np.where(be > 0.0, dn(al / be), 0.0)
            f_edge = up(up(1.5 * se) / dn(al + dn(be * eps)))
            f_peak = up(0.75 / sqrt_dn(dn(al * be)))
            # Directed test: eps <= estar_lo <= al/be guarantees f(eps') <= f(eps) <= f_edge on [0, eps]
            fI = np.where(eps <= estar_lo, f_edge, np.maximum(f_peak, f_edge))
            fI = np.where(al > 0.0, np.minimum(fI, np.maximum(f_peak, 0.0)), np.inf)
            gII = up(1.5 / sqrt_dn(dn(K.c1 * be)))
            GIII = up(up(up(2.0 * tH[ib1e]) / K.absFpB0) * up(up(3.0 * se) / be))
            totI = up(fI * up(da * db))
            totII = up(up(gII * up(K.rH[ia1] - K.rL[ia0])) * db)
            totII = np.where(ia0 == 0, np.inf, totII)
            totIII = up(da * GIII)
        choice = np.argmin(np.stack([totI, totII, totIII]), 0)
        return dict(Cb=Cb, choice=choice, fI=fI, gII=gII, GIII=GIII)

    def _refine_b_v6(self, S_base):
        """v6-clean quadtree refinement for mode-2 corner at lambda <= 4*Sigma (mirrors kernel.refine_b)."""
        K = self.K
        rows = []
        cur = {k: S_base[k] for k in ("ia0", "ia1", "ib0", "ib1", "ib1e", "eps", "Tup", "Tup_raw", "tau",
                                      "empty", "Wb", "gap", "Wd0", "bma", "Qa", "Qb", "corner", "corner_part")}
        cur["parent"] = np.arange(S_base["ia0"].size, dtype=int)
        for depth in range(K.refine_depth + 1):
            nb = cur["ia0"].size
            if nb == 0:
                break
            keep = ~cur["empty"]
            corner = cur["corner"] & keep
            must = keep & ~corner & ~np.isfinite(cur["Wb"])
            weak = keep & ~corner & ~must & (cur["gap"] < K.refine_gap)
            splittable = ((cur["ia1"] - cur["ia0"]) >= 2) | ((cur["ib1"] - cur["ib0"]) >= 2)
            cand = (must | weak) & splittable & (depth < K.refine_depth)
            unres = must & ~cand
            if unres.any():
                raise ArithmeticError("mode-2 corner: %d boxes fail G1 and cannot be split" % int(unres.sum()))
            accept = must.copy()
            chw = None
            if cand.any():
                ch = K._children(cur, np.where(cand)[0])
                chw = K.box_weights({k: ch[k] for k in ("ia0", "ia1", "ib0", "ib1", "parent")})
                chw["sib"] = ch["sib"]
                wk = np.where(weak & cand)[0]
                if wk.size:
                    sums = np.zeros(nb)
                    np.add.at(sums, chw["sib"], K._btot(chw))
                    ptot = K._btot(cur)
                    accept[wk] = sums[wk] < K.refine_gain * ptot[wk]
            fin = keep & ~accept
            cs = np.where(fin & corner)[0]
            if cs.size:
                rows.append(("corner", K._take(cur, cs), self._corner_rows_v6(cur, cs)))
            gs = np.where(fin & ~corner)[0]
            if gs.size:
                rows.append(("g1", K._take(cur, gs), None))
            if chw is None or not accept.any():
                break
            cur = K._take(chw, np.where(accept[chw["sib"]])[0])
        return rows

    def _build_Rc_n3plus(self, eh):
        """Modes n = 3..N + exact rational tail on all live coarse boxes for lambda <= (1 + eh)*Sigma < 9*Sigma."""
        S, K = self.S, self.K
        nr = self.nr
        anyr = S["anyr"]
        alpha, beta, alpha2 = S["alpha"], S["beta"], S["alpha2"]
        delta = up(alpha * beta)
        delta[:, 0] = up(alpha2 * beta[:, 0])
        Wd0, Tup = S["Wd0"], S["Tup"]
        t1min_all = dn(self.T0lo / sqrt_up(fup(1 + eh)))
        tau = up(Tup / t1min_all)
        tau2 = up(tau * tau)
        ang = self._ang
        M_Rc = np.zeros((nr, nr), dtype=float)
        d_Rc = np.zeros(nr, dtype=float)
        base = up(up(Wd0 * up(Tup * tau2)) / K.FP2_lo)
        for jn, n in enumerate(K.ns):
            if int(n) <= 2:
                continue
            n2 = float(n * n)
            den = dn(n2 * dn(n2 - tau2))
            if np.any(den <= 0.0):
                raise ArithmeticError("non-resonant denominator <= 0 at mode %d" % int(n))
            Wn = up(base / den)
            mm = np.where(anyr, ang["m"][jn], 0.0)
            M_Rc = up(M_Rc + _rank1_chunk_up(Wn, up(alpha * mm), up(beta * mm)))
            d_Rc = up(d_Rc + _diag_chunk_up(Wn, up(delta * up(mm * mm))))

        N1 = K.N + 1
        lam_q = 1 + eh
        c_tail_q = (Fr(1, N1 ** 4) + Fr(1, 3 * (N1 ** 3))) / (1 - lam_q / Fr(N1 * N1))
        ctail_hi = fup(c_tail_q)
        Wt = up(base * ctail_hi)
        M_Rc = up(M_Rc + _rank1_chunk_up(Wt, alpha, beta))
        d_Rc = up(d_Rc + _diag_chunk_up(Wt, delta))
        return M_Rc, d_Rc

    def _build_Rc_left(self, eh):
        """Regime A (1 < lam_hi <= 4): modes n >= 3 + tail PLUS exact refined mode-2 increment (inc_2 <= (lam_hi/4)*inc_1/4)."""
        K, qe, S = self.K, self.qe, self.S
        lam_hi = 1 + eh
        if not (lam_hi <= 4):
            raise ValueError("Regime A requires 1 + eh <= 4")
        M_Rc, d_Rc = self._build_Rc_n3plus(eh)
        # Mode n = 2 via v6-clean quadtree refinement + Prop. 9.3(3) corner majorant
        lam2_q = lam_hi / Fr(4)
        lam2_hi = fup(lam2_q)
        scale_c = fup(lam2_q / Fr(4))  # <= 1/4, exact 0.25 at lam_hi = 4
        s2_all = np.where(S["anyr"], self._ang["m"][0], 0.0)
        if self._refine_b_cache is None:
            self._refine_b_cache = self._refine_b_v6(S)
        rows = self._refine_b_cache
        n_g1 = n_cor = 0
        tL, tH = qe.tL, qe.tH
        for kind, R, C in rows:
            if R["ia0"].size == 0:
                continue
            pp = R["parent"]
            s2 = s2_all[pp]
            al, bt, a2 = K.reach(R["ia0"], R["ia1"], R["ib0"], R["ib1e"])
            if kind == "g1":
                n_g1 += int(R["ia0"].size)
                # Tighter exact mode-2 weight on G1 leaves: inc_2(lam_hi) = T * (lam2 * tau0^2) / (16 pi^2 (1 - lam2 * tau0^2))
                tau0 = np.minimum(up(R["Tup"] / self.T0lo), 1.0)
                u = up(lam2_hi * up(tau0 * tau0))
                gap_u = dn(1.0 - u)
                if np.any(gap_u <= 0.0):
                    raise ArithmeticError("G1 leaf with non-positive mode-2 gap")
                W = up(up(R["Wd0"] * up(R["Tup"] * u)) / dn(4.0 * dn(K.FP2_lo * gap_u)))
            else:
                n_cor += int(R["ia0"].size)
                W = up(scale_c * C["Cb"])
                ch = C["choice"]
                fI = np.where(ch == 0, C["fI"], 1.0)[:, None]
                al = np.where(ch[:, None] == 0, up(al * fI), al)
                a2 = np.where(ch == 0, up(a2 * fI[:, 0]), a2)
                if np.any(ch == 1):
                    r1 = K.rc_hi[1:]
                    mr = np.minimum(r1[None, :], K.rH[R["ia1"]][:, None])
                    aII = np.maximum(up(mr - K.rL[R["ia0"]][:, None]), 0.0)
                    rr = np.minimum(K.rc_lo[1], K.rL[R["ia1"]])
                    aII0 = np.where(rr > 0.0, up(aII[:, 0] / np.maximum(rr, 1e-300)), np.inf)
                    aII = np.concatenate([aII0[:, None], aII[:, 1:]], 1)
                    gII = np.where(np.isfinite(C["gII"]), C["gII"], 0.0)[:, None]
                    al = np.where(ch[:, None] == 1, up(aII * gII), al)
                    ra0 = K.rL[R["ia0"]]
                    m_ = np.minimum(K.rc_lo[1], K.rL[R["ia1"]])
                    mh = np.minimum(K.rc_hi[1], K.rH[R["ia1"]])
                    with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
                        v_peak = np.where(ra0 > 0.0, up(0.25 / ra0), np.inf)
                        v_end = np.where(m_ > 0.0, up(np.maximum(up(mh - ra0), 0.0) / dn(m_ * m_)), np.inf)
                    # Directed test (REVIEW-THRESH4 M-2): mh <= dn(2.0 * ra0) guarantees monotonicity on [ra0, mh]
                    a2II = np.where(mh <= dn(2.0 * ra0), np.minimum(v_peak, np.maximum(v_end, 0.0)), v_peak)
                    a2II = np.where(K.rH[R["ia1"]] <= ra0, 0.0, a2II)
                    a2 = np.where(ch == 1, up(a2II * gII[:, 0]), a2)
                if np.any(ch == 2):
                    reachb = (K.tc_lo[None, :-1] < tH[R["ib1e"]][:, None]).astype(float)
                    bt = np.where(ch[:, None] == 2, up(reachb * C["GIII"][:, None]), bt)
            if not np.all(np.isfinite(W)):
                raise ArithmeticError("non-finite mode-2 weight in Regime A")
            dl = up(al * bt)
            dl[:, 0] = up(a2 * bt[:, 0])
            M_Rc = up(M_Rc + _rank1_chunk_up(W, up(al * s2), up(bt * s2)))
            d_Rc = up(d_Rc + _diag_chunk_up(W, up(dl * up(s2 * s2))))
        log("built Rc_left (mode-2 G1=%d, corner=%d)  %.1fs" % (n_g1, n_cor, time.time() - self.t0))
        return M_Rc, d_Rc, dict(mode2_g1_leaves=n_g1, mode2_corner_leaves=n_cor)

    def _build_Rc_right(self, eh, xi2, zeta2):
        """Regime B (4 < lam_hi < 9): modes n >= 3 + tail PLUS off-corner mode-2 increment on {T <= xi2 * T_0}."""
        S, K = self.S, self.K
        lam_hi = 1 + eh
        lam2_q = lam_hi / Fr(4)
        if not (0 < xi2 < 1 and zeta2 > 0 and lam2_q * (xi2 + zeta2) ** 2 < 1):
            raise ValueError("mode-2 cut-off not admissible: need (lam_hi/4)*(xi2 + zeta2)^2 < 1")
        M_Rc, d_Rc = self._build_Rc_n3plus(eh)
        alpha, beta, alpha2 = S["alpha"], S["beta"], S["alpha2"]
        delta = up(alpha * beta)
        delta[:, 0] = up(alpha2 * beta[:, 0])
        Wd0, Tup = S["Wd0"], S["Tup"]
        xi2_T0hi = up(fup(xi2) * self.T0hi)
        xi2_sq_hi = fup(xi2 * xi2)
        lam2_hi = fup(lam2_q)
        inside_corner = S["Tlo"] > xi2_T0hi
        tau0 = up(Tup / self.T0lo)
        x_cap = np.minimum(up(tau0 * tau0), xi2_sq_hi)
        u = up(lam2_hi * x_cap)
        gap_u = dn(1.0 - u)
        if np.any((~inside_corner) & (gap_u <= 0.0)):
            raise ArithmeticError("off-corner mode-2 denominator <= 0")
        W2_off = np.where(inside_corner, 0.0, up(up(Wd0 * up(Tup * u)) / dn(4.0 * dn(K.FP2_lo * np.maximum(gap_u, 1e-300)))))
        s2 = np.where(S["anyr"], self._ang["m"][0], 0.0)
        M_Rc = up(M_Rc + _rank1_chunk_up(W2_off, up(alpha * s2), up(beta * s2)))
        d_Rc = up(d_Rc + _diag_chunk_up(W2_off, up(delta * up(s2 * s2))))
        log("built Rc_right (off-corner mode-2 boxes=%d / %d)  %.1fs" % (
            int(np.sum(~inside_corner)), S["ia0"].size, time.time() - self.t0
        ))
        return M_Rc, d_Rc, dict(mode2_off_boxes=int(np.sum(~inside_corner)), mode2_dropped_boxes=int(np.sum(inside_corner)))

    # ---------------------------------------------------------------- Mode-1 K1o + thin strip (identical to one_lambda)
    def _accum_K1o_from(self, S_src, off_idx, S_gam, gam_idx, top_Llo, top_Tlo, t1max, eh):
        K, qe = self.K, self.qe
        nr = self.nr
        if off_idx.size == 0:
            return np.zeros((nr, nr), dtype=float), np.zeros(nr, dtype=float)
        Tup = S_src["Tup"][off_idx]
        q = up(up(fup(1 + eh) * up(Tup * Tup)) / dn(self.T0lo * self.T0lo))
        if np.any(q >= 1.0):
            raise ArithmeticError("off-strip box with c_1 pole")
        c1_off = up(up(Tup / K.FP2_lo) / dn(1.0 - q))
        Wk = up(S_src["Wd0"][off_idx] * c1_off)

        U_mat = np.zeros((off_idx.size, nr), dtype=float)
        V_mat = np.zeros((off_idx.size, nr), dtype=float)
        diag0 = np.zeros(off_idx.size, dtype=float)
        da_off = np.maximum(up(qe.tH[S_src["ia1"][off_idx]] - qe.tL[S_src["ia0"][off_idx]]), 0.0)
        db_off = np.maximum(up(qe.tH[S_src["ib1e"][off_idx]] - qe.tL[S_src["ib0"][off_idx]]), 0.0)
        al0_off = S_src["alpha"][off_idx, 0]
        al2_off = S_src["alpha2"][off_idx]

        Ggam = gam_idx[np.argsort(S_gam["Llo"][gam_idx])]
        for kk, idx in enumerate(off_idx):
            ov = Ggam[(S_gam["Llo"][Ggam] <= S_src["Lhi"][idx]) & (S_gam["Lhi"][Ggam] >= S_src["Llo"][idx])]
            da, db = da_off[kk], db_off[kk]
            s1hi_0 = S_src["Shi"][idx, 0]
            if ov.size == 0:
                D = S_src["Shi"][idx]
                u0 = up(al0_off[kk] * s1hi_0)
                if np.isfinite(S_src["M0"][idx]):
                    u0 = safe_min(u0, up(da * S_src["M0"][idx]))
                d0 = up(db * up(al2_off[kk] * up(s1hi_0 * s1hi_0)))
                if np.isfinite(S_src["M0"][idx]):
                    d0 = safe_min(d0, up(up(da * db) * up(S_src["M0"][idx] * S_src["M0"][idx])))
            else:
                meets = bool(np.any((top_Llo >= S_src["Lhi"][idx]) & (top_Tlo > t1max)))
                PSlo = np.min(S_gam["Slo"][ov], 0)
                PShi = np.max(S_gam["Shi"][ov], 0)
                D = np.maximum(up(S_src["Shi"][idx] - PSlo), up(PShi - S_src["Slo"][idx]))
                if not meets:
                    D = np.maximum(D, S_src["Shi"][idx])
                D = np.where(S_src["anyr"][idx] | (PShi > 0.0), D, 0.0)
                M0_ov = float(np.max(S_gam["M0"][ov]))
                if not np.isfinite(M0_ov):
                    raise ArithmeticError("infinite M0 on Gamma_1 partner box for off-strip box %d" % int(idx))
                u0_fub = up(up(al0_off[kk] * s1hi_0) + up(da * M0_ov))
                if np.isfinite(S_src["M0"][idx]):
                    u0 = safe_min(u0_fub, up(da * up(S_src["M0"][idx] + M0_ov)))
                else:
                    u0 = u0_fub
                t_a = up(al2_off[kk] * up(s1hi_0 * s1hi_0))
                t_b = up(2.0 * up(up(al0_off[kk] * s1hi_0) * M0_ov))
                t_c = up(da * up(M0_ov * M0_ov))
                d0_fub = up(db * up(up(t_a + t_b) + t_c))
                if np.isfinite(S_src["M0"][idx]):
                    m_sum = up(S_src["M0"][idx] + M0_ov)
                    d0 = safe_min(d0_fub, up(up(da * db) * up(m_sum * m_sum)))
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

    def _compute_cE_on_region(self, S_sub, union_idx, Tc, tnmax=None):
        """Rigorous NaN-safe lower bound of d_E T on all boxes with Tup >= Tc (and optionally Tlo <= tnmax)."""
        if not math.isfinite(float(Tc)):
            raise ArithmeticError("non-finite Tc in _compute_cE_on_region")
        S_orig = self.S
        if hasattr(self, "_Qc"):
            del self._Qc
        try:
            self.S = S_sub
            if tnmax is None:
                reg_sub = np.where(S_sub["Tup"] >= Tc)[0]
            else:
                reg_sub = np.where((S_sub["Tup"] >= Tc) & (S_sub["Tlo"] <= tnmax))[0]
            if reg_sub.size == 0:
                raise ArithmeticError("empty refined c_E region")
            rd = S_sub["diag"][reg_sub]
            cEb = np.empty(reg_sub.size)
            if (~rd).any():
                cEb[~rd] = self.cE_boxes(reg_sub[~rd])
            if rd.any():
                cEb[rd] = cE_diag(self.K, S_sub["ia0"][reg_sub[rd]], S_sub["ib1e"][reg_sub[rd]])
            if not np.all(np.isfinite(cEb)):
                raise ArithmeticError("non-finite c_E on refined region")
            cE = float(np.min(cEb))
            out_mask = np.ones(S_orig["ia0"].size, dtype=bool)
            out_mask[union_idx] = False
            if tnmax is None:
                reg_out = np.where(out_mask & (S_orig["Tup"] >= Tc))[0]
            else:
                reg_out = np.where(out_mask & (S_orig["Tup"] >= Tc) & (S_orig["Tlo"] <= tnmax))[0]
            if reg_out.size:
                self.S = S_orig
                rdo = S_orig["diag"][reg_out]
                cEbo = np.empty(reg_out.size)
                if (~rdo).any():
                    cEbo[~rdo] = self.cE_boxes(reg_out[~rdo])
                if rdo.any():
                    cEbo[rdo] = cE_diag(self.K, S_orig["ia0"][reg_out[rdo]], S_orig["ib1e"][reg_out[rdo]])
                if not np.all(np.isfinite(cEbo)):
                    raise ArithmeticError("non-finite c_E on outside region")
                cE_out = float(np.min(cEbo))
                # Claude S10: explicit NaN-safe minimum (never drops NaN)
                cE = safe_min(cE, cE_out)
        finally:
            self.S = S_orig
            if hasattr(self, "_Qc"):
                del self._Qc
        if not (math.isfinite(cE) and cE > 0.0):
            raise ArithmeticError("c_E not positive finite")
        return cE, int(reg_sub.size + reg_out.size)

    def _build_mode1(self, el, eh, cuts, w1_frac, w1_fine_frac, k1):
        """Mode-1 U_{K1o} + per-subcell strip trace over cuts = [e_0, e_1, ..., e_m]."""
        S_c, K, qe = self.S, self.K, self.qe
        w1 = dn(fdn(w1_frac) * self.T0lo)
        w1_fine = dn(fdn(w1_fine_frac) * self.T0lo)
        t1min = dn(self.T0lo / sqrt_up(fup(1 + eh)))
        t1max = up(self.T0hi / sqrt_dn(fdn(1 + el)))
        topG = np.where(S_c["top"])[0]
        top_Llo, top_Tlo = S_c["Llo"][topG], S_c["Tlo"][topG]

        gam_c = np.where((S_c["Tlo"] <= t1max) & (S_c["Tup"] >= t1min))[0]
        off_c = np.where(S_c["Tup"] <= dn(t1min - w1))[0]
        band_c = np.where((S_c["Tup"] > dn(t1min - w1)) & (S_c["Tlo"] < t1max))[0]

        union_idx = np.unique(np.concatenate([band_c, gam_c]))
        if k1 == 1:
            S_sub = {key: S_c[key][union_idx] for key in S_c}
            from_band = np.isin(union_idx, band_c)
        else:
            B_u = {key: S_c[key][union_idx] for key in ("ia0", "ia1", "ib0", "ib1")}
            sub_raw = K.split_sub(B_u, k1)
            band_mask_u = np.isin(union_idx, band_c)
            from_band_all = band_mask_u[sub_raw["parent"]]
            S_sub, live = self._enrich_boxes(sub_raw, with_mode2=False)
            from_band = from_band_all[live]

        gam_sub = np.where((S_sub["Tlo"] <= t1max) & (S_sub["Tup"] >= t1min))[0]
        off_sub = np.where(from_band & (S_sub["Tup"] <= dn(t1min - w1_fine)) & np.isfinite(S_sub["N"]))[0]
        strip_sub_mask = from_band & ~((S_sub["Tup"] <= dn(t1min - w1_fine)) & np.isfinite(S_sub["N"])) & (S_sub["Tlo"] < t1max)

        M1, d1 = self._accum_K1o_from(S_c, off_c, S_sub, gam_sub, top_Llo, top_Tlo, t1max, eh)
        M2, d2 = self._accum_K1o_from(S_sub, off_sub, S_sub, gam_sub, top_Llo, top_Tlo, t1max, eh)
        M_K1o, d_K1o = up(M1 + M2), up(d1 + d2)

        if not np.any(strip_sub_mask):
            raise ArithmeticError("empty mode-1 strip mask")
        Tc = float(np.min(S_sub["Tlo"][strip_sub_mask]))
        cE, n_cE = self._compute_cE_on_region(S_sub, union_idx, Tc, tnmax=t1max)

        S_orig = self.S
        if hasattr(self, "_Qc"):
            del self._Qc
        rows = []
        try:
            self.S = S_sub
            D2 = up(K.D * K.D)
            for e0, e1 in zip(cuts[:-1], cuts[1:]):
                t1_l = dn(self.T0lo / sqrt_up(fup(1 + e1)))
                t1_u = up(self.T0hi / sqrt_dn(fdn(1 + e0)))
                lam_lo = dn(dn(fdn(1 + e0) * K.FP2_lo) / up(self.T0hi * self.T0hi))
                gam = np.where((S_sub["Tlo"] <= t1_u) & (S_sub["Tup"] >= t1_l))[0]
                Ggam = gam[np.argsort(S_sub["Llo"][gam])]
                far_m = strip_sub_mask & (S_sub["Tup"] <= dn(t1_l - w1_fine)) & np.isfinite(S_sub["N"])
                far_i = np.where(far_m)[0]
                strip_i = np.where(strip_sub_mask & (~far_m) & (S_sub["Tlo"] < t1_u))[0]

                F_sub = 0.0
                if far_i.size:
                    if not np.all(np.isfinite(S_sub["N"][far_i])):
                        raise ArithmeticError("non-finite N on mode-1 far sub-box")
                    Tup_f = S_sub["Tup"][far_i]
                    qf = up(up(fup(1 + e1) * up(Tup_f * Tup_f)) / dn(self.T0lo * self.T0lo))
                    if np.any(qf >= 1.0):
                        raise ArithmeticError("far sub-box with c_1 pole")
                    c1_f = up(up(Tup_f / K.FP2_lo) / dn(1.0 - qf))
                    Fb = np.zeros(far_i.size, dtype=float)
                    for kk, i in enumerate(far_i):
                        ov = Ggam[(S_sub["Llo"][Ggam] <= S_sub["Lhi"][i]) & (S_sub["Lhi"][Ggam] >= S_sub["Llo"][i])]
                        NB = S_sub["N"][i]
                        if ov.size == 0:
                            nd = NB
                        else:
                            NP = float(np.max(S_sub["N"][ov]))
                            sr = up(sqrt_up(NB) + sqrt_up(NP))
                            crude = up(sr * sr)
                            meets = bool(np.any((top_Llo >= S_sub["Lhi"][i]) & (top_Tlo > t1_u)))
                            PSlo = np.min(S_sub["Slo"][ov], 0)
                            PShi = np.max(S_sub["Shi"][ov], 0)
                            dcell = np.maximum(up(S_sub["Shi"][i] - PSlo), up(PShi - S_sub["Slo"][i]))
                            if not meets:
                                dcell = np.maximum(dcell, S_sub["Shi"][i])
                            dcell = np.where(S_sub["anyr"][i] | (PShi > 0.0), dcell, 0.0)
                            sr0 = up(sqrt_up(S_sub["N0"][i]) + sqrt_up(float(np.max(S_sub["N0"][ov]))))
                            c0 = up(sr0 * sr0)
                            nd_cell = up(sum_dir(up(up(dcell[1:] * dcell[1:]) * D2[1:]), up) + c0)
                            nd = safe_min(crude, nd_cell)
                        area = up(up(qe.tH[S_sub["ia1"][i]] - qe.tL[S_sub["ia0"][i]]) * up(qe.tH[S_sub["ib1e"][i]] - qe.tL[S_sub["ib0"][i]]))
                        Fb[kk] = up(up(up(S_sub["Wd0"][i] * area) * c1_f[kk]) * nd)
                    F_sub = float(up(K.C32 * sum_dir(Fb, up)))

                e_lo, e_hi = self.eps_range(strip_i) if strip_i.size else (np.empty(0), np.empty(0))
                s_arr = np.zeros(strip_i.size)
                for kk, i in enumerate(strip_i):
                    is_d = bool(S_sub["diag"][i])
                    Tlo, Tup = S_sub["Tlo"][i], S_sub["Tup"][i]
                    ell = safe_max(up(e_hi[kk] - e_lo[kk]), 0.0)
                    dL = safe_max(up(S_sub["Lhi"][i] - S_sub["Llo"][i]), 0.0)
                    phip = up(1.5 * sqrt_up(e_hi[kk]))
                    kap = up(Tup / dn(lam_lo * dn(t1_l + Tlo)))
                    NB = S_sub["N"][i]
                    Dmax = up(t1_u - Tlo)
                    Dmin = dn(t1_l - Tup)
                    ov = gam[(S_sub["Llo"][gam] <= S_sub["Lhi"][i]) & (S_sub["Lhi"][gam] >= S_sub["Llo"][i])]
                    meets = bool(ov.size) and bool(np.any((top_Llo >= S_sub["Lhi"][i]) & (top_Tlo > t1_u)))
                    bX = 0.0
                    if not meets:
                        bX = up(up(up(1.5 * kap) * NB) * up(up(2.0 * sqrt_up(ell)) / cE))
                        if Dmin > 0.0:
                            bX = safe_min(bX, up(up(up(phip * kap) * NB) * up(ell / Dmin)))
                    bM = 0.0
                    if ov.size:
                        bM_nc = self.bM_NC(int(i), ov, Tlo, t1_l, Dmax, cE, kap, phip, ell)
                        bM_alt = np.inf
                        if Dmin > 0.0:
                            NP = float(np.max(S_sub["N"][ov]))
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
                            Q1 = safe_min(
                                float(Q_lo_safe(qe, np.array([S_sub["ia1"][i]]), np.array([S_sub["ib1e"][i]]), 1.0)[0]),
                                float(np.min(Q_lo_safe(qe, S_sub["ia1"][ov], S_sub["ib1e"][ov], 1.0))),
                            )
                            bM_h1s = self.bM_H1s(int(i), ov, a_lo, a_hi, b_lo, b_hi, bma, m_lo, ap_lo, Q1, Tlo, t1_l, Dmax, cE, kap, phip, ell)
                            bM_h0p = self.bM_H0p(int(i), ov, a_lo, a_hi, b_lo, b_hi, bma, m_lo, m_hi, Q1, Tlo, t1_l, Dmax, cE, kap, phip, ell)
                        bM = safe_min(bM_nc, bM_h1s, bM_h0p, bM_alt)
                        if not np.isfinite(bM):
                            raise ArithmeticError("infinite mode-1 M-part on thin strip box %d" % int(i))
                    sB = up(K.C32 * up(dL * safe_max(bX, bM)))
                    if not math.isfinite(float(sB)):
                        raise ArithmeticError("non-finite mode-1 strip box bound on box %d" % int(i))
                    s_arr[kk] = sB
                S_thin = float(sum_dir(s_arr, up)) if strip_i.size else 0.0
                s_strip = float(up(F_sub + S_thin))
                if not (math.isfinite(F_sub) and math.isfinite(S_thin) and math.isfinite(s_strip)):
                    raise ArithmeticError("non-finite mode-1 subcell trace")
                rows.append(dict(
                    eta_lo=str(e0), eta_hi=str(e1), F_sub=F_sub, S_thin=S_thin,
                    S_strip=s_strip, far_subboxes=int(far_i.size), strip_subboxes=int(strip_i.size),
                ))
        finally:
            self.S = S_orig
            if hasattr(self, "_Qc"):
                del self._Qc
        meta = dict(
            cE_min=cE, cE_boxes=n_cE, Tc=Tc,
            off_coarse=int(off_c.size), off_refined=int(off_sub.size),
            thin_strip_boxes=int(strip_sub_mask.sum()), gamma_refined=int(gam_sub.size),
        )
        log("built mode-1 (k1=%d, cE=%.3f, sup_S1=%.5f)  %.1fs" % (
            k1, cE, max(r["S_strip"] for r in rows), time.time() - self.t0
        ))
        return M_K1o, d_K1o, rows, meta

    # ---------------------------------------------------------------- Mode-2 corner trace (Regime B)
    def bM_NC_mode2(self, i, ov, Tlo, t2min, Dmax, cE, kap, phip, ell):
        """Mode-2 Tightened Lemma NC v2 (n = 2: Lipschitz/shells/Delta scale by n^2 = 4, crude c_cr = 4)."""
        S, qe, A = self.S, self.qe, self.K.A
        pi_hi = self.K.meta["pi_hi"]
        a_lo_B = float(qe.tL[S["ia0"][i]])
        a_hi_B = float(qe.tH[S["ia1"][i]])
        b_lo_B = float(qe.tL[S["ib0"][i]])
        b1e_B = float(qe.tH[S["ib1e"][i]])
        a_s = float(safe_min(a_lo_B, float(np.min(qe.tL[S["ia0"][ov]]))))
        b_s = float(safe_max(b1e_B, float(np.max(qe.tH[S["ib1e"][ov]]))))
        a_eff = safe_min(a_hi_B, b1e_B)
        W_s = float(np.max(up(qe.tH[S["ib1e"][ov]] - qe.tL[S["ia0"][ov]])))
        W_min = safe_max(0.0, dn(b_lo_B - a_hi_B), float(np.min(dn(qe.tL[S["ib0"][ov]] - qe.tH[S["ia1"][ov]]))))
        if not (a_s > 0.0 and a_lo_B > 0.0 and W_s > 0.0 and b_s > 0.0):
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
        Phi_s = safe_max(up(up(1.0 / sqrt_dn(a_s)) - dn(1.0 / sqrt_up(up(a_s + W_s)))), 0.0)
        W_c = up(Phi_s / ws)
        W_c2_lo = dn(W_c * W_c)
        W_c2_hi = up(W_c * W_c)
        sQ = sqrt_dn(Qs)
        LB = up(1.0 / dn(2.0 * dn(t2min * sQ)))
        LB2 = up(LB * LB)
        aD = up(1.0 / dn(2.0 * dn(dn(Tlo * t2min) * sQ)))
        Sab_hi = up(2.0 * up(a_eff + b_s))
        rho_d = up(up(2.0 * b_s) / Sab_hi)
        xmax = up(Dmax / cE)
        pi2 = up(pi_hi * pi_hi)
        phi2_avg = up(up(pi2 - 4.0) * 0.5)
        sixteen_pi2 = up(16.0 * pi2)
        sixteen_pi2_cs1 = up(sixteen_pi2 * CS1_HI)

        aE_coeff = up(up(M1 * W_s) / dn(4.0 * dn(Tlo * p32_dn(Qs))))
        IA_pre = up(up(up(0.5 * phi2_avg) * up(ws_B * W_s)) * up(aE_coeff * aE_coeff))
        IB_pre = up(up(ws_B * W_s) * LB2)
        Ish_pre = up(up(up(up(C_SH * pi2) * 4.0) * LB2) * up(ws * W_s))
        GD = up(up(up(up(sixteen_pi2 * CS2_HI) * phi2_avg) * up(ws_B * W_s)) * up(aD * aD))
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
            d1_2 = up(d1 * d1)
            d1_3 = up(d1_2 * d1)
            IA = up(IA_pre * d1_2)
            lg_d1 = log1p_up(up(1.0 / d1))
            IB_fac = up(up(up(C_B0 + up(C_BL * lg_d1)) * d1_2) + up(C_B3 * d1_3))
            IB = up(IB_pre * IB_fac)
            Ish = up(Ish_pre * d1_2)
            sAB = up(sqrt_up(IA) + sqrt_up(IB))
            I_lip_num = up(up(sixteen_pi2_cs1 * up(sAB * sAB)) + Ish)

            denom_K = dn(nu1_prod_lo * Qs)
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
            cr_best = safe_min(cr_best, up(ws * g2))

            if W_min2_lo > 0.0:
                arg1 = up(K_full / W_min2_lo)
                arg2 = up(1.0 + up(K_ell / W_min2_lo))
                cr3 = up(Phi_s * log1p_up(safe_min(arg1, arg2)))
                cr_best = safe_min(cr_best, cr3)

            cr_scaled = up(4.0 * cr_best)
            tot_line = up(up(up(I_lip_num + cr_scaled) / cE) + I_del)
            b = up(up(phip * kap) * tot_line)
            if math.isnan(float(b)):
                raise ArithmeticError("NaN in bM_NC_mode2")
            if b < best:
                best = b
        return best

    def _build_mode2_corner_trace(self, el, eh, cuts, xi2, zeta2, w2_frac, k2):
        """Rigorous mode-2 corner trace Tr C_{lam,2} on {T > xi2 * T_0} with k2 x k2 corner refinement."""
        S_c, K, qe = self.S, self.K, self.qe
        w2 = dn(fdn(w2_frac) * self.T0lo)
        corner_thr_lo = dn(fdn(xi2) * self.T0lo)
        corner_idx = np.where(S_c["Tup"] > corner_thr_lo)[0]
        if corner_idx.size == 0:
            raise ArithmeticError("empty mode-2 corner box set")

        if k2 == 1:
            B_u = {key: S_c[key][corner_idx] for key in ("ia0", "ia1", "ib0", "ib1")}
            S_sub, _ = self._enrich_boxes(B_u, with_mode2=True)
        else:
            B_u = {key: S_c[key][corner_idx] for key in ("ia0", "ia1", "ib0", "ib1")}
            sub_raw = K.split_sub(B_u, k2)
            S_sub, _ = self._enrich_boxes(sub_raw, with_mode2=True)
        # Keep only refined sub-boxes intersecting {T > xi2 * T_0}
        keep_sub = S_sub["Tup"] > corner_thr_lo
        S_sub = {key: val[keep_sub] for key, val in S_sub.items() if isinstance(val, np.ndarray) and val.shape[:1] == keep_sub.shape}

        t2min_all = dn(dn(2.0 * self.T0lo) / sqrt_up(fup(1 + eh)))
        far_all = (S_sub["Tup"] <= dn(t2min_all - w2)) & np.isfinite(S_sub["N_2"])
        if not np.any(~far_all):
            raise ArithmeticError("empty non-far mode-2 region in _build_mode2_corner_trace")
        Tc2 = float(np.min(S_sub["Tlo"][~far_all]))
        # Claude S5: refined sub-boxes with Tup <= corner_thr_lo were dropped above and are excluded
        # from reg_out (parents are in corner_idx). Thus cE2 covers {T >= Tc2} iff Tc2 > xi2 * T0
        # (enforced strictly against up(xi2 * T0hi) >= corner_thr_lo).
        xi2_T0hi = up(fup(xi2) * self.T0hi)
        if not (math.isfinite(Tc2) and Tc2 > xi2_T0hi and Tc2 > corner_thr_lo):
            raise ArithmeticError(
                "mode-2 c_E coverage precondition violated: Tc2=%r <= max(up(xi2*T0hi)=%r, corner_thr_lo=%r)"
                % (Tc2, xi2_T0hi, corner_thr_lo)
            )
        assert Tc2 > xi2_T0hi and Tc2 > corner_thr_lo
        # Compute c_E on ALL boxes with Tup >= Tc2 (all the way to T_0, covering X-part lines up to E_0)
        cE2, n_cE2 = self._compute_cE_on_region(S_sub, corner_idx, Tc2, tnmax=None)

        k1_hi, k2_lo = fup(1 / zeta2), fdn(xi2 / zeta2)
        k1_lo, k2_hi = fdn(1 / zeta2), fup(xi2 / zeta2)
        chi2_hi = np.clip(up(up(up(k1_hi * S_sub["Tup"]) / self.T0lo) - k2_lo), 0.0, 1.0)
        chi2_lo = np.clip(dn(dn(dn(k1_lo * S_sub["Tlo"]) / self.T0hi) - k2_hi), 0.0, 1.0)

        S_orig = self.S
        if hasattr(self, "_Qc"):
            del self._Qc
        rows = []
        try:
            self.S = S_sub
            topG = np.where(S_sub["top"])[0]
            top_Llo, top_Tlo = S_sub["Llo"][topG], S_sub["Tlo"][topG]
            D2 = up(K.D * K.D)

            for e0, e1 in zip(cuts[:-1], cuts[1:]):
                t2_l = dn(dn(2.0 * self.T0lo) / sqrt_up(fup(1 + e1)))
                t2_u = up(up(2.0 * self.T0hi) / sqrt_dn(fdn(1 + e0)))
                lam_lo = dn(dn(fdn(1 + e0) * K.FP2_lo) / up(self.T0hi * self.T0hi))
                gam = np.where((S_sub["Tlo"] <= t2_u) & (S_sub["Tup"] >= t2_l))[0]
                Ggam = gam[np.argsort(S_sub["Llo"][gam])]
                far_m = (S_sub["Tup"] <= dn(t2_l - w2)) & np.isfinite(S_sub["N_2"])
                far_inf_n2 = int(np.sum((S_sub["Tup"] <= dn(t2_l - w2)) & ~np.isfinite(S_sub["N_2"])))
                far_i = np.where(far_m)[0]
                strip_i = np.where((~far_m) & (S_sub["Tlo"] < t2_u))[0]

                if strip_i.size and np.any(chi2_lo[strip_i] < 1.0):
                    raise ArithmeticError("mode-2 strip box with chi_2 < 1 (tighten w2 or xi2+zeta2)")

                # ---- (1) Mode-2 Far corner trace (signed Lemma F with chi2_lo, chi2_hi; explicit N_2 < inf)
                F2 = 0.0
                if far_i.size:
                    if not np.all(np.isfinite(S_sub["N_2"][far_i])):
                        raise ArithmeticError("non-finite N_2 on mode-2 far corner box")
                    Tup_f = S_sub["Tup"][far_i]
                    qf = up(up(fup(1 + e1) * up(Tup_f * Tup_f)) / dn(4.0 * dn(self.T0lo * self.T0lo)))
                    if np.any(qf >= 1.0):
                        raise ArithmeticError("mode-2 far corner box with c_2 pole")
                    c2_f = up(up(Tup_f / dn(4.0 * K.FP2_lo)) / dn(1.0 - qf))
                    Fb = np.zeros(far_i.size, dtype=float)
                    for kk, i in enumerate(far_i):
                        ov = Ggam[(S_sub["Llo"][Ggam] <= S_sub["Lhi"][i]) & (S_sub["Lhi"][Ggam] >= S_sub["Llo"][i])]
                        NB = S_sub["N_2"][i]
                        if ov.size == 0:
                            nd = NB
                        else:
                            NP = float(np.max(S_sub["N_2"][ov]))
                            sr = up(sqrt_up(NB) + up(chi2_hi[i] * sqrt_up(NP)))
                            crude = up(sr * sr)
                            meets = bool(np.any((top_Llo >= S_sub["Lhi"][i]) & (top_Tlo > t2_u)))
                            PSlo = np.min(S_sub["S2_lo"][ov], 0)
                            PShi = np.max(S_sub["S2_hi"][ov], 0)
                            # Exact signed interval enclosure of chi_2 * [PSlo, PShi] for chi_2 in [chi2_lo, chi2_hi] subset [0, 1]
                            c_lo = chi2_lo[i]
                            c_hi = chi2_hi[i]
                            chi_plo = np.where(PSlo >= 0.0, dn(c_lo * PSlo), dn(c_hi * PSlo))
                            chi_phi = np.where(PShi >= 0.0, up(c_hi * PShi), up(c_lo * PShi))
                            dcell = np.maximum(up(S_sub["S2_hi"][i] - chi_plo), up(chi_phi - S_sub["S2_lo"][i]))
                            if not meets:
                                dcell = np.maximum(dcell, S_sub["S2_abs"][i])
                            Pabs = np.maximum(np.abs(PSlo), np.abs(PShi))
                            dcell = np.where(S_sub["anyr"][i] | (Pabs > 0.0), dcell, 0.0)
                            sr0 = up(sqrt_up(S_sub["N0_2"][i]) + up(c_hi * sqrt_up(float(np.max(S_sub["N0_2"][ov])))))
                            c0 = up(sr0 * sr0)
                            nd_cell = up(sum_dir(up(up(dcell[1:] * dcell[1:]) * D2[1:]), up) + c0)
                            nd = safe_min(crude, nd_cell)
                        area = up(up(qe.tH[S_sub["ia1"][i]] - qe.tL[S_sub["ia0"][i]]) * up(qe.tH[S_sub["ib1e"][i]] - qe.tL[S_sub["ib0"][i]]))
                        Fb[kk] = up(up(up(S_sub["Wd0"][i] * area) * c2_f[kk]) * nd)
                    F2 = float(up(K.C32 * sum_dir(Fb, up)))

                # ---- (2) Mode-2 Strip corner trace (chi2 == 1)
                e_lo, e_hi = self.eps_range(strip_i) if strip_i.size else (np.empty(0), np.empty(0))
                s_arr = np.zeros(strip_i.size)
                for kk, i in enumerate(strip_i):
                    is_d = bool(S_sub["diag"][i])
                    Tlo, Tup = S_sub["Tlo"][i], S_sub["Tup"][i]
                    ell = safe_max(up(e_hi[kk] - e_lo[kk]), 0.0)
                    dL = safe_max(up(S_sub["Lhi"][i] - S_sub["Llo"][i]), 0.0)
                    phip = up(1.5 * sqrt_up(e_hi[kk]))
                    kap = up(Tup / dn(lam_lo * dn(t2_l + Tlo)))
                    NB = S_sub["N_2"][i]
                    Dmax = up(t2_u - Tlo)
                    Dmin = dn(t2_l - Tup)
                    ov = gam[(S_sub["Llo"][gam] <= S_sub["Lhi"][i]) & (S_sub["Lhi"][gam] >= S_sub["Llo"][i])]
                    meets = bool(ov.size) and bool(np.any((top_Llo >= S_sub["Lhi"][i]) & (top_Tlo > t2_u)))
                    bX = 0.0
                    if not meets:
                        bX = up(up(up(1.5 * kap) * NB) * up(up(2.0 * sqrt_up(ell)) / cE2))
                        if Dmin > 0.0:
                            bX = safe_min(bX, up(up(up(phip * kap) * NB) * up(ell / Dmin)))
                    bM = 0.0
                    if ov.size:
                        bM_nc = self.bM_NC_mode2(int(i), ov, Tlo, t2_l, Dmax, cE2, kap, phip, ell)
                        bM_alt = np.inf
                        if Dmin > 0.0:
                            NP = float(np.max(S_sub["N_2"][ov]))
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
                            Q1 = safe_min(
                                float(Q_lo_safe(qe, np.array([S_sub["ia1"][i]]), np.array([S_sub["ib1e"][i]]), 1.0)[0]),
                                float(np.min(Q_lo_safe(qe, S_sub["ia1"][ov], S_sub["ib1e"][ov], 1.0))),
                            )
                            h1s_1 = self.bM_H1s(int(i), ov, a_lo, a_hi, b_lo, b_hi, bma, m_lo, ap_lo, Q1, Tlo, t2_l, Dmax, cE2, kap, phip, ell)
                            bM_h1s = up(4.0 * h1s_1) if np.isfinite(h1s_1) else np.inf
                            h0p_1 = self.bM_H0p(int(i), ov, a_lo, a_hi, b_lo, b_hi, bma, m_lo, m_hi, Q1, Tlo, t2_l, Dmax, cE2, kap, phip, ell)
                            bM_h0p = up(4.0 * h0p_1) if np.isfinite(h0p_1) else np.inf
                        bM = safe_min(bM_nc, bM_h1s, bM_h0p, bM_alt)
                        if not np.isfinite(bM):
                            raise ArithmeticError("infinite mode-2 M-part on corner strip box %d" % int(i))
                    sB = up(K.C32 * up(dL * safe_max(bX, bM)))
                    if not math.isfinite(float(sB)):
                        raise ArithmeticError("non-finite mode-2 strip box bound on box %d" % int(i))
                    s_arr[kk] = sB
                S2 = float(sum_dir(s_arr, up)) if strip_i.size else 0.0
                tr_c2 = float(up(F2 + S2))
                if not (math.isfinite(F2) and math.isfinite(S2) and math.isfinite(tr_c2)):
                    raise ArithmeticError("non-finite mode-2 subcell trace")
                rows.append(dict(
                    eta_lo=str(e0), eta_hi=str(e1), F2=F2, S2=S2, Tr_C2=tr_c2,
                    far_boxes=int(far_i.size), strip_boxes=int(strip_i.size), gamma_boxes=int(gam.size),
                    far_inf_N2_to_strip=far_inf_n2,
                ))
        finally:
            self.S = S_orig
            if hasattr(self, "_Qc"):
                del self._Qc
        meta = dict(
            xi2=str(xi2), zeta2=str(zeta2), w2_over_T0=str(w2_frac), k2=int(k2),
            corner_coarse=int(corner_idx.size), corner_refined=int(S_sub["ia0"].size),
            corner_diag=int(S_sub["diag"].sum()), cE2_min=cE2, cE2_boxes=n_cE2, Tc2=Tc2,
            xi2_T0hi=xi2_T0hi, corner_thr_lo=corner_thr_lo, Tc2_gt_xi2_T0hi=bool(Tc2 > xi2_T0hi),
            far_inf_N2_max=max(r["far_inf_N2_to_strip"] for r in rows),
        )
        log("built mode-2 corner trace (k2=%d, boxes=%d, diag=%d, cE2=%.3f, Tc2=%.5f > %.5f, sup_C2=%.5f)  %.1fs" % (
            k2, S_sub["ia0"].size, int(S_sub["diag"].sum()), cE2, Tc2, xi2_T0hi,
            max(r["Tr_C2"] for r in rows), time.time() - self.t0
        ))
        return rows, meta

    # ---------------------------------------------------------------- top-level cell certification
    def certify_cell(self, regime, lam_lo, lam_hi, ncell=8, w1_over_T0="1/400", w1_fine_over_T0="1/3200",
                     k1=8, xi2="19/20", zeta2="1/40", w2_over_T0="1/400", k2=4,
                     save_npz=True, out_path=""):
        """Certify one lambda-cell [lam_lo*Sigma, lam_hi*Sigma] (regime='left') or ]lam_lo*Sigma, lam_hi*Sigma] (regime='right')."""
        verify_pinned_mid()
        if save_npz and not out_path:
            raise ValueError("save_npz=True requires non-empty out_path")
        t_c = time.time()
        self.prepare_base()
        lam_lo_q, lam_hi_q = Fr(lam_lo), Fr(lam_hi)
        el, eh = lam_lo_q - 1, lam_hi_q - 1
        if not (el > 0 and el <= eh):
            raise ValueError("need 1 < lam_lo <= lam_hi")
        cuts = [el, eh] if el == eh else [el + (eh - el) * Fr(j, ncell) for j in range(ncell + 1)]

        _, _, U_R1 = self._R1_cache
        if regime == "left":
            if not (lam_hi_q <= 4):
                raise ValueError("Regime A ('left') requires lam_hi <= 4")
            M_Rc, d_Rc, rc_meta = self._build_Rc_left(eh)
            c2_rows = None
            c2_meta = None
        elif regime == "right":
            if not (4 <= lam_lo_q < lam_hi_q < 9):
                raise ValueError("Regime B ('right') requires 4 <= lam_lo < lam_hi < 9")
            xi2_q, zeta2_q = Fr(xi2), Fr(zeta2)
            M_Rc, d_Rc, rc_meta = self._build_Rc_right(eh, xi2_q, zeta2_q)
            c2_rows, c2_meta = self._build_mode2_corner_trace(el, eh, cuts, xi2_q, zeta2_q, Fr(w2_over_T0), int(k2))
        else:
            raise ValueError("regime must be 'left' or 'right'")

        M_K1o, d_K1o, s1_rows, m1_meta = self._build_mode1(el, eh, cuts, Fr(w1_over_T0), Fr(w1_fine_over_T0), int(k1))

        U_Rc = self.sym_scale(M_Rc, d_Rc)
        U_K1o = self.sym_scale(M_K1o, d_K1o)
        D = self.K.D
        cw_exact_q, A_all, cw_v = exact_cw_fraction([U_R1, U_Rc, U_K1o], D)
        cw_matvec, ev_all = kernel.collatz_bound(A_all)
        cw_exact_fup = fup(cw_exact_q)

        # Combine subcell traces in exact Fractions (per-subcell pairing for tightest rigorous supremum)
        subcell_totals = []
        sup_trace_q = Fr(0)
        sup_s1_f = 0.0
        sup_c2_f = 0.0
        for idx_s, r1 in enumerate(s1_rows):
            s1_v = r1["S_strip"]
            c2_v = c2_rows[idx_s]["Tr_C2"] if c2_rows is not None else 0.0
            sup_s1_f = safe_max(sup_s1_f, s1_v)
            sup_c2_f = safe_max(sup_c2_f, c2_v)
            tr_q = Fr(s1_v) + Fr(c2_v)
            if tr_q > sup_trace_q:
                sup_trace_q = tr_q
            subcell_totals.append(dict(
                lam_lo=str(1 + Fr(r1["eta_lo"])), lam_hi=str(1 + Fr(r1["eta_hi"])),
                S1_strip=s1_v, F1_sub=r1["F_sub"], S1_thin=r1["S_thin"],
                Tr_C2=c2_v,
                F2=c2_rows[idx_s]["F2"] if c2_rows is not None else 0.0,
                S2=c2_rows[idx_s]["S2"] if c2_rows is not None else 0.0,
                trace_sum_up=fup(tr_q),
            ))

        # Use the exact-Fraction CW bound (and also check matvec_up agreement)
        total_q = cw_exact_q + sup_trace_q
        tot_up = fup(total_q)
        d10 = decimal_ceil10(total_q)
        rec = dict(
            what="rigorous 4*Sigma mode-2 threshold bridge cell v2 (%s regime, v4-pinned, BLAS-free, exact-Fr CW, .npz archived)" % regime,
            regime=regime,
            params=dict(
                lam_lo=str(lam_lo_q), lam_hi=str(lam_hi_q),
                lam_lo_float=float(lam_lo_q), lam_hi_float=float(lam_hi_q),
                n_lat=self.n_lat, nr=self.nr, ncell=len(s1_rows),
                w1_over_T0=str(w1_over_T0), w1_fine_over_T0=str(w1_fine_over_T0), k1=int(k1),
                xi2=str(xi2) if regime == "right" else None,
                zeta2=str(zeta2) if regime == "right" else None,
                w2_over_T0=str(w2_over_T0) if regime == "right" else None,
                k2=int(k2) if regime == "right" else None,
            ),
            rc_meta=rc_meta,
            mode1_meta=m1_meta,
            mode2_meta=c2_meta,
            cw_exact_up=cw_exact_fup,
            cw_matvec_up=cw_matvec,
            float_eig_op_all=ev_all,
            sup_S1_strip=sup_s1_f,
            sup_Tr_C2=sup_c2_f,
            sup_trace_paired_up=fup(sup_trace_q),
            total_float_up=tot_up,
            total_decimal_up_1e10=d10,
            below_one=bool(total_q < 1),
            margin=float(1 - total_q),
            subcells=subcell_totals,
            arbprep_cache_sha256=self.K.meta["cache_sha256"],
            r1_cache_content_sha256=self.r1_cache_content_sha256,
            T0_lo=self.T0lo, T0_hi=self.T0hi,
            sources=_source_hashes(),
            npz_path=None,
            npz_sha256=None,
            cell_seconds=round(time.time() - t_c, 1),
        )
        if out_path:
            p = out_path if os.path.isabs(out_path) else os.path.join(HERE, out_path)
            os.makedirs(os.path.dirname(p), exist_ok=True)
            if save_npz:
                npz_p = p[:-5] + ".npz" if p.endswith(".json") else p + ".npz"
                np.savez(npz_p, U_R1=U_R1, U_Rc=U_Rc, U_K1o=U_K1o, D=D, cw_v=cw_v)
                rec["npz_path"] = os.path.relpath(npz_p, ROOT)
                rec["npz_sha256"] = sha(npz_p)
            json.dump(rec, open(p, "w"), indent=1)
        return rec


def main():
    kw = json.loads(sys.argv[1]) if len(sys.argv) > 1 else {}
    out = kw.pop("out", "")
    save_npz = bool(kw.pop("save_npz", bool(out)))
    cache_dir = kw.pop("cache_dir", "cache")
    force_rebuild = bool(kw.pop("force_rebuild", False))
    build_cache_only = bool(kw.pop("build_cache_only", False))
    n_lat = kw.pop("n_lat", 256)
    nr = kw.pop("nr", 128)
    C = Thresh4Cert(n_lat=n_lat, nr=nr, cache_dir=cache_dir)
    C.prepare_base(force_rebuild=force_rebuild)
    if build_cache_only:
        print(json.dumps(dict(
            ok=True, n_lat=C.n_lat, nr=C.nr,
            r1_cache_path=os.path.relpath(C.cache_path(), ROOT) if C.cache_path() else None,
            r1_cache_content_sha256=C.r1_cache_content_sha256,
            seconds=round(time.time() - C.t0, 1),
        ), indent=1), flush=True)
        return
    rec = C.certify_cell(save_npz=save_npz, out_path=out, **kw)
    summary = {k: rec[k] for k in (
        "regime", "params", "cw_exact_up", "cw_matvec_up", "sup_S1_strip", "sup_Tr_C2",
        "sup_trace_paired_up", "total_float_up", "total_decimal_up_1e10", "below_one",
        "margin", "npz_path", "npz_sha256", "cell_seconds",
    )}
    print(json.dumps(summary, indent=1), flush=True)


if __name__ == "__main__":
    main()
