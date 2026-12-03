"""Clean v4-pinned box-wise off-corner majorant (Lemma 9.3-bw0) with BLAS-free matvec_up CW bound and exact-rational CW replay.

Pins reviewed Track A v4 step-1 sources (damping/cert/{ivl,arbprep,qeval,kernel}.py) by exact SHA-256.
Usage:
  python3 boxwise_v2_mid.py '{"xi": "77/100", "zeta": "3/25", "eta_hi": "9/40", "nlat": 1024, "nr": 512,
                              "procs": 1, "accum": "ew", "out": "logs/records_boxwise_v2_A8_L1024_nr512_ew.json"}'
"""
import hashlib
import json
import os
import sys
import time
from fractions import Fraction as Fr

sys.dont_write_bytecode = True
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ.setdefault(_v, "1")

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import numpy as np  # noqa: E402
import nc_strip  # noqa: E402  (pins v4 step-1 sources on sys.path)
import kernel  # noqa: E402
from ivl import up, dn  # noqa: E402

ROOT = nc_strip.ROOT


class KernelV2(kernel.Kernel):
    def __init__(self, xi, zeta, eta_hi, **kw):
        self.xi, self.zeta, self.eh = Fr(xi), Fr(zeta), Fr(eta_hi)
        if not (0 < self.xi < 1 and self.zeta > 0 and (1 + self.eh) * (self.xi + self.zeta) ** 2 < 1 and self.eh < 3):
            raise ValueError("cut-off not admissible: need (1 + eta_hi)(xi + zeta)^2 < 1")
        self.x_up = nc_strip.fup(self.xi ** 2)
        self.e1 = nc_strip.fup(1 + self.eh)
        super().__init__(**kw)
        self.corner_thr = up(self.T0_hi * nc_strip.fup(self.xi))

    def _fac(self, t2, n2):
        num = up(self.e1 * up(n2 - t2))
        den = dn(n2 - up(self.e1 * t2))
        if np.any(den <= 0):
            raise ArithmeticError("factor denominator <= 0")
        return up(num / den)

    def box_weights(self, S):
        S = super().box_weights(S)
        tau2 = up(S["tau"] * S["tau"])
        Tl, _ = self._T_level(S["ia0"], S["ib0"], 0)
        inside = Tl > self.corner_thr
        fb = np.where(inside, 0.0, self._fac(np.minimum(tau2, self.x_up), 1.0))
        S["fb"] = fb
        if np.any((fb == 0) & ~inside):
            raise ArithmeticError("zero n = 1 factor on a box outside the corner")
        with np.errstate(invalid="ignore"):
            S["Wb"] = np.where(inside, 0.0, np.where(np.isfinite(S["Wb"]), up(S["Wb"] * fb), S["Wb"]))
        if np.any(np.isnan(S["Wb"])):
            raise ArithmeticError("NaN in the scaled n = 1 weights")
        for jn, n in enumerate(self.ns):
            fn2 = float(n * n)
            S["Wn"][:, jn] = up(S["Wn"][:, jn] * self._fac(tau2, fn2))
        ft2 = float((self.N + 1) ** 2)
        S["Wt"] = up(S["Wt"] * self._fac(tau2, ft2))
        return S

    def corner_rows(self, S, sel):
        C = super().corner_rows(S, sel)
        C["Cb"] = up(C["Cb"] * S["fb"][sel])
        return C


_G = {}


def _work(cols):
    K = _G["K"]
    P = {k: np.zeros((K.nr, K.nr)) for k in ("Ma", "Mb", "Mc", "Mt")}
    P.update({k: np.zeros(K.nr) for k in ("da", "db", "dc", "dt")})
    for c0 in range(0, len(cols), 4):
        out = K.run_columns(cols[c0:c0 + 4], accum=_G["accum"])
        for k in P:
            P[k] = up(P[k] + out[k])
    return P


def exact_cw_replay(U):
    """Exact-rational Collatz-Wielandt upper bound of S = D (Ua + Ub + Uc + Ut) D (independent of matvec_up)."""
    Uall = up(up(U["Ua"] + U["Ub"]) + up(U["Uc"] + U["Ut"]))
    D = U["D"]
    A = up(up(D[:, None] * Uall) * D[None, :])
    if not (np.all(np.isfinite(A)) and np.all(A >= 0)):
        raise ArithmeticError("non-finite or negative majorant entry")
    _, V = np.linalg.eigh(0.5 * (A + A.T))
    v = np.maximum(np.abs(V[:, -1]), 1e-12)
    v = v / v.max()
    for _ in range(5):
        v2 = A @ v
        v = np.maximum(v2 / v2.max(), 1e-12)
    # Exact rational matvec using integer mantissa scaling or Fractions directly on float entries
    nr = A.shape[0]
    v_q = [Fr(float(x)) for x in v]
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
    return nc_strip.fup(max_ratio)


def main():
    kw = json.loads(sys.argv[1]) if len(sys.argv) > 1 else {}
    t0 = time.time()
    nlat, nr, procs = kw.get("nlat", 256), kw.get("nr", 128), kw.get("procs", 1)
    accum, out = kw.get("accum", "ew"), kw.get("out", "")
    K = KernelV2(
        kw["xi"], kw["zeta"], kw["eta_hi"], k_s="3/2", n_lat=nlat, nr=nr, nphi=512, wsub=1, N=16,
        MT=(256, 2048, 16384), gap_tol=0.1, refine_depth=6, refine_gain=0.9, refine_gap=0.05,
        log=lambda *a: None,
    )
    _G.update(K=K, accum=accum)
    blocks = [list(range(c, min(c + 4, nlat))) for c in range(0, nlat, 4)]
    parts = [sum(blocks[i::procs], []) for i in range(procs)]
    if procs > 1:
        import multiprocessing as mp
        with mp.get_context("fork").Pool(procs) as pool:
            res = pool.map(_work, parts)
    else:
        res = [_work(p) for p in parts]
    r, U = kernel.finalize(K, res)
    exact_cw = exact_cw_replay(U)
    srcs = [os.path.abspath(__file__), os.path.join(HERE, "nc_strip.py")] + nc_strip.PINNED_SRCS
    rec = dict(
        what="rigorous CW bound of off-corner majorant (mid v4-pinned, BLAS-free matvec_up + exact CW replay; Lemma 9.3-bw0)",
        xi=str(K.xi), zeta=str(K.zeta), eta_hi=str(K.eh), nlat=nlat, nr=nr, accum=accum,
        bound=r["bound"], exact_cw_bound=exact_cw, result=r,
        sources={os.path.relpath(p, ROOT): nc_strip.sha(p) for p in srcs},
        arbprep_cache_sha256=K.meta["cache_sha256"], T0_lo=K.T0_lo, T0_hi=K.T0_hi,
        seconds=round(time.time() - t0, 1),
    )
    print(json.dumps(dict(
        xi=str(K.xi), zeta=str(K.zeta), eta_hi=str(K.eh), nlat=nlat, nr=nr, accum=accum,
        bound=r["bound"], exact_cw_bound=exact_cw, seconds=rec["seconds"],
    )), flush=True)
    if out:
        out_path = out if os.path.isabs(out) else os.path.join(HERE, out)
        os.makedirs(os.path.dirname(out_path), exist_ok=True)
        json.dump(rec, open(out_path, "w"), indent=1)
        npz_path = out_path[:-5] + ".npz" if out_path.endswith(".json") else out_path + ".npz"
        np.savez(npz_path, **{k: U[k] for k in ("Ua", "Ub", "Uc", "Ut", "D")})


if __name__ == "__main__":
    main()
