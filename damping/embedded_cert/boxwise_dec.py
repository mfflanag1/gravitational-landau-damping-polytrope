"""Box-wise off-corner bound with a corner cut DECOUPLED from T0 (PENDING2.md D4, Lemma 9.3-dec; not reviewed).

Same as boxwise_off.py (Lemma 9.3-bw, PENDING2.md D2) except that the corner region is {T > xi T0} and the cut-off is
chi_1 = clip((T - xi T0)/(zeta T0), 0, 1).  Admissible on ]Sigma(1+eta_lo), Sigma(1+eta_hi)] iff
(1 + eta_hi)(xi + zeta)^2 < 1 (chi_1 = 1 on Gamma_1); the off-corner factor of the n = 1 increment is
f(min(tau_up^2, xi^2); 1), and boxes with T_lo > xi T0_hi keep the factor 1.  Lemma 9.3 is xi = 1 - 2r, zeta = r.
Usage: python3 boxwise_dec.py '{"xi": "23/25", "zeta": "1/25", "eta_hi": "1/20", "nlat": 256, "nr": 128,
                                "procs": 2, "accum": "blas", "out": "logs/....json"}'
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
import boxwise_off  # noqa: E402  (KernelLam, _work, sha; puts damping/cert on sys.path)
import kernel  # noqa: E402  (read-only)
from ivl import up  # noqa: E402

ROOT = boxwise_off.ROOT


class KernelDec(boxwise_off.KernelLam):
    def __init__(self, xi, zeta, eta_hi, **kw):
        self.xi, self.zeta, self.eh = Fr(xi), Fr(zeta), Fr(eta_hi)
        self.rf = None
        if not (0 < self.xi < 1 and self.zeta > 0 and (1 + self.eh) * (self.xi + self.zeta) ** 2 < 1 and self.eh < 3):
            raise ValueError("cut-off not admissible: need (1 + eta_hi)(xi + zeta)^2 < 1")
        self.x_up = boxwise_off.fup(self.xi ** 2)
        self.e1 = boxwise_off.fup(1 + self.eh)
        kernel.Kernel.__init__(self, **kw)
        self.corner_thr = up(self.T0_hi * boxwise_off.fup(self.xi))      # T_lo > corner_thr  =>  T > xi T0


def main():
    kw = json.loads(sys.argv[1]) if len(sys.argv) > 1 else {}
    t0 = time.time()
    nlat, nr, procs = kw.get("nlat", 256), kw.get("nr", 128), kw.get("procs", 1)
    accum, out = kw.get("accum", "blas"), kw.get("out", "")
    K = KernelDec(kw["xi"], kw["zeta"], kw["eta_hi"], k_s="3/2", n_lat=nlat, nr=nr, nphi=512, wsub=1, N=16,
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
    srcs = [os.path.abspath(__file__), os.path.join(HERE, "boxwise_off.py")] + \
        [ROOT + "/damping/cert/" + f for f in ("ivl.py", "arbprep.py", "qeval.py", "kernel.py")]
    rec = dict(what="rigorous CW bound of the off-corner majorant with box-wise factors, decoupled cut (Lemma 9.3-dec)",
               xi=str(K.xi), zeta=str(K.zeta), eta_hi=str(K.eh), nlat=nlat, nr=nr, accum=accum, bound=r["bound"], result=r,
               sources={os.path.relpath(p, ROOT): boxwise_off.sha(p) for p in srcs},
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
