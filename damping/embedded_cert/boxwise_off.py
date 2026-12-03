"""Box-wise off-corner bound for a threshold-type cell ]Sigma(1+eta_lo), Sigma(1+eta_hi)] (PENDING2.md D2).

Lemma 9.3 (EMBEDDED §9.6) with corner cut rho: K~+_lambda <= M^(eta, rho) + C_lambda, where M^(eta, rho) has the
step-1 kernel with c_n(Sigma) replaced by c_n(lambda) (n >= 2 everywhere, n = 1 on {T <= T0 - 2 rho}).  Instead of the
uniform factors of threshold_cell.py, the step-1 majorant is RECOMPUTED (damping/cert/kernel.py, read-only, subclassed
here) with the increment weights of every box multiplied by box-wise factors (eta = eta_hi, tau = T/T0 <= tau_up(B)):
    n = 1 : f_b = (1+eta)(1 - t)/(1 - (1+eta) t),  t = min(tau_up^2, x), x = (1 - 2 rho/T0)^2;
            f_b = 1 on boxes with T_lo(B) > T0_hi (1 - 2 rho/T0) (all orbits in the corner, c_1(Sigma) kept);
    n >= 2: f_n = (1+eta)(n^2 - tau_up^2)/(n^2 - (1+eta) tau_up^2);   tail n > N: f_{N+1}.
Each f is non-decreasing in tau^2, so evaluating at the box's upper tau is an upper bound; the lambda = 0 part (a) is
unchanged.  Corner rows (kernel.corner_rows) are scaled by the same f_b.  Rounding upward.  The Collatz-Wielandt bound of
the result is rigorous (as step 1) given that the subclass changes only these weights.
Usage: python3 boxwise_off.py '{"rho_over_T0": "1/20", "eta_hi": "1/20", "nlat": 256, "nr": 128, "procs": 3,
                                "accum": "blas", "out": "records_boxwise_off_....json"}'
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
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, ROOT + "/damping/cert")
import numpy as np  # noqa: E402
import kernel  # noqa: E402  (read-only)
from ivl import up, dn  # noqa: E402


def fup(q):
    f = float(q)
    return f if Fr(f) >= q else float(np.nextafter(f, np.inf))


class KernelLam(kernel.Kernel):
    def __init__(self, rho_over_T0, eta_hi, **kw):
        self.rf, self.eh = Fr(rho_over_T0), Fr(eta_hi)
        x = (1 - 2 * self.rf) ** 2
        if not ((1 + self.eh) * (1 - self.rf) ** 2 < 1 and (1 + self.eh) * x < 1 and self.eh < 3):
            raise ValueError("Lemma 9.3 not applicable")
        self.x_up = fup(x)
        self.e1 = fup(1 + self.eh)
        super().__init__(**kw)
        self.corner_thr = up(self.T0_hi * fup(1 - 2 * self.rf))

    def _fac(self, t2, n2):
        """upper bound of (1+eta)(n2 - t)/(n2 - (1+eta) t) at t = t2 (non-decreasing in t)"""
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
        fb = np.where(inside, 1.0, self._fac(np.minimum(tau2, self.x_up), 1.0))
        S["fb"] = fb
        S["Wb"] = np.where(np.isfinite(S["Wb"]), up(S["Wb"] * fb), S["Wb"])
        for jn, n in enumerate(self.ns):
            S["Wn"][:, jn] = up(S["Wn"][:, jn] * self._fac(tau2, float(n * n)))
        S["Wt"] = up(S["Wt"] * self._fac(tau2, float((self.N + 1) ** 2)))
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


def sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()


def main():
    kw = json.loads(sys.argv[1]) if len(sys.argv) > 1 else {}
    t0 = time.time()
    nlat, nr, procs = kw.get("nlat", 256), kw.get("nr", 128), kw.get("procs", 1)
    accum, out = kw.get("accum", "blas"), kw.get("out", "")
    K = KernelLam(kw["rho_over_T0"], kw["eta_hi"], k_s="3/2", n_lat=nlat, nr=nr, nphi=512, wsub=1, N=16,
                  MT=(256, 2048, 16384), gap_tol=0.1, refine_depth=6, refine_gain=0.9, refine_gap=0.05,
                  log=lambda *a: None)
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
    srcs = [os.path.abspath(__file__)] + [ROOT + "/damping/cert/" + f for f in ("ivl.py", "arbprep.py", "qeval.py", "kernel.py")]
    rec = dict(what="rigorous CW bound of ||M^(eta, rho)|| with box-wise increment factors (Lemma 9.3)",
               rho_over_T0=str(K.rf), eta_hi=str(K.eh), nlat=nlat, nr=nr, accum=accum, bound=r["bound"], result=r,
               sources={os.path.relpath(p, ROOT): sha(p) for p in srcs}, arbprep_cache_sha256=K.meta["cache_sha256"],
               T0_lo=K.T0_lo, T0_hi=K.T0_hi, seconds=round(time.time() - t0, 1))
    print(json.dumps(dict(rho_over_T0=str(K.rf), eta_hi=str(K.eh), nlat=nlat, nr=nr, accum=accum, bound=r["bound"],
                          parts={k: r[k] for k in r if k.startswith("float_eig_part")}, seconds=rec["seconds"])), flush=True)
    if out:
        json.dump(rec, open(os.path.join(HERE, out), "w"), indent=1)
        np.savez(os.path.join(HERE, out[:-5] + ".npz") if out.endswith(".json") else os.path.join(HERE, out + ".npz"),
                 **{k: U[k] for k in ("Ua", "Ub", "Uc", "Ut", "D")})      # step majorants, for an exact-rational CW replay


if __name__ == "__main__":
    main()
