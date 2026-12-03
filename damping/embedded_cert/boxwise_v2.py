"""Box-wise off-corner bound, version 2: the n = 1 increment rows of boxes INSIDE the corner get factor 0
(PENDING2.md D2, Lemma 9.3-bw0; not reviewed).

In the corner {T > xi T0} the whole n = 1 term of q~+_lambda is <G, C_lambda G>.  The remaining form is
    (a) - 1_corner base_1 S_1^2 + sum_{n>=2} inc_n(lambda) S_n^2 + 1_off inc_1(lambda) S_1^2,   base_1 = T/(4 pi^2),
and -1_corner base_1 S_1^2 <= 0, so it is bounded by the step-1 form with part (a) unchanged, the n >= 2 increments
scaled as in boxwise_off.py, the n = 1 increment scaled by f(min(tau_up^2, xi^2); 1) on boxes that meet the
off-corner region, and the n = 1 increment DROPPED (factor 0) on boxes with T_lo > xi T0_hi.  (boxwise_off.py /
boxwise_dec.py keep factor 1 there, as Lemma 9.3 adds back the full c_1(Sigma) term; that is valid but not needed.)
Everything else is boxwise_dec.KernelDec / boxwise_off.KernelLam / damping/cert/kernel.py unchanged.
Usage: python3 boxwise_v2.py '{"xi": "23/25", "zeta": "1/25", "eta_hi": "1/20", "nlat": 256, "nr": 128,
                               "procs": 2, "accum": "blas", "out": "logs/....json"}'
"""
import os
import sys
import json
import time

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import numpy as np  # noqa: E402
import boxwise_off  # noqa: E402  (KernelLam, _work, sha; puts damping/cert on sys.path)
import boxwise_dec  # noqa: E402  (KernelDec)
import kernel  # noqa: E402  (read-only)
from ivl import up  # noqa: E402

ROOT = boxwise_off.ROOT


class KernelV2(boxwise_dec.KernelDec):
    def box_weights(self, S):
        S = kernel.Kernel.box_weights(self, S)              # step-1 weights, unscaled
        tau2 = up(S["tau"] * S["tau"])
        Tl, _ = self._T_level(S["ia0"], S["ib0"], 0)
        inside = Tl > self.corner_thr                       # every orbit of the box has T > xi T0
        fb = np.where(inside, 0.0, self._fac(np.minimum(tau2, self.x_up), 1.0))
        S["fb"] = fb
        with np.errstate(invalid="ignore"):                  # inf * 0 occurs only in the branch not selected
            S["Wb"] = np.where(inside, 0.0, np.where(np.isfinite(S["Wb"]), up(S["Wb"] * fb), S["Wb"]))
        for jn, n in enumerate(self.ns):
            S["Wn"][:, jn] = up(S["Wn"][:, jn] * self._fac(tau2, float(n * n)))
        S["Wt"] = up(S["Wt"] * self._fac(tau2, float((self.N + 1) ** 2)))
        return S
    # corner_rows: inherited from KernelLam (multiplies Cb by S["fb"], i.e. by 0 inside the corner)


def main():
    kw = json.loads(sys.argv[1]) if len(sys.argv) > 1 else {}
    t0 = time.time()
    nlat, nr, procs = kw.get("nlat", 256), kw.get("nr", 128), kw.get("procs", 1)
    accum, out = kw.get("accum", "blas"), kw.get("out", "")
    K = KernelV2(kw["xi"], kw["zeta"], kw["eta_hi"], k_s="3/2", n_lat=nlat, nr=nr, nphi=512, wsub=1, N=16,
                 MT=(256, 2048, 16384), gap_tol=0.1, refine_depth=6, refine_gain=0.9, refine_gap=0.05,
                 log=lambda *a: None)
    boxwise_off._G.update(K=K, accum=accum)
    blocks = [list(range(c, min(c + 4, nlat))) for c in range(0, nlat, 4)]
    parts = [sum(blocks[i::procs], []) for i in range(procs)]
    if procs > 1:
        import multiprocessing as mp
        with mp.get_context("fork").Pool(procs) as pool:
            res = pool.map(boxwise_off._work, parts)
    else:
        res = [boxwise_off._work(p) for p in parts]
    r, U = kernel.finalize(K, res)
    srcs = [os.path.abspath(__file__), os.path.join(HERE, "boxwise_dec.py"), os.path.join(HERE, "boxwise_off.py")] + \
        [ROOT + "/damping/cert/" + f for f in ("ivl.py", "arbprep.py", "qeval.py", "kernel.py")]
    rec = dict(what="rigorous CW bound of the off-corner majorant, box-wise factors, n = 1 increment dropped inside "
                    "the corner (Lemma 9.3-bw0)",
               xi=str(K.xi), zeta=str(K.zeta), eta_hi=str(K.eh), nlat=nlat, nr=nr, accum=accum, bound=r["bound"],
               result=r, sources={os.path.relpath(p, ROOT): boxwise_off.sha(p) for p in srcs},
               arbprep_cache_sha256=K.meta["cache_sha256"], T0_lo=K.T0_lo, T0_hi=K.T0_hi,
               seconds=round(time.time() - t0, 1))
    print(json.dumps(dict(xi=str(K.xi), zeta=str(K.zeta), eta_hi=str(K.eh), nlat=nlat, nr=nr, accum=accum,
                          bound=r["bound"], parts={k: r[k] for k in r if k.startswith("float_eig_part")},
                          seconds=rec["seconds"])), flush=True)
    if out:
        json.dump(rec, open(os.path.join(HERE, out), "w"), indent=1)
        np.savez(os.path.join(HERE, out[:-5] + ".npz") if out.endswith(".json") else os.path.join(HERE, out + ".npz"),
                 **{k: U[k] for k in ("Ua", "Ub", "Uc", "Ut", "D")})


if __name__ == "__main__":
    main()
