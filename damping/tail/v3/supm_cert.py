"""Rigorous upper bound of sup_r m(r), m = rho0 Tbar (TAIL.md Lemma M), k = 3/2, kappa = 1.  Interval arithmetic.

S9 resolution (independent review 2026-12-02):
- Explicitly pins full 64-hex SHA-256 digests of frozen Step-1 dependencies, including
  `damping/cert/src_v3/qeval.py` (NOT live `damping/cert/qeval.py` v4), `damping/cert/arbprep.py`,
  and `damping/cert/ivl.py`, and verifies each imported module's path and digest at import time.

Lemma M (TAIL.md Sect. 4).  With y = y(r) = E0 - U0(r) in ]0, 1] and A2 (dT/dL < 0, so T(E, L) <= T(E, 0)):
    m(r) <= M(y) := c y^3 <T_rad>_y,   c = pi^2/(2 sqrt 2),
    <T_rad>_y = (16/pi) int_0^1 v^(1/2) (1-v)^(3/2) T_rad(y v) dv,   T_rad(e) = T~(0, b(e)),  y(sqrt b(e)) = e.
T_rad is non-increasing in e (T~(0, b) is non-decreasing in b, paper Lemma 4.2(ii); b(e) is decreasing).  Hence, on a
grid y_j and v_i = sin^2 phi_i (phi_i = i pi/(2 Nv)):
    sup_{y in [y_j, y_{j+1}]} M(y) <= c y_{j+1}^3 (16/pi) sum_i W_i T_rad(y_j v_i),   W_i = G(phi_{i+1}) - G(phi_i),
    G(phi) = phi/8 - sin(4 phi)/32 + sin^3(2 phi)/24   (antiderivative of 2 sin^2 cos^4; G(pi/2) = pi/16 = B(3/2,5/2)),
and T_rad(e) <= T_up(0, k(e)) with k(e) = min{ j : y_hi(t_j) <= e },  y_hi(t_j) = F_hi[j] / (2 t_lo[j]).
Inputs: arbprep (Arb steady state, F bounds; damping/cert, pinned read-only) and frozen v3 qeval T bounds at (0, k).
The record also stores the non-increasing envelope Mhat(y) = max_{j' : y_{j'} <= y} (cell bound), used by Lemma Q'.
Usage: python3 supm_cert.py '{"Ny": 400, "Nv": 800, "MT": 16384}'
"""
import os
import sys
import json
import time
import hashlib

sys.dont_write_bytecode = True
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ.setdefault(_v, "1")

import numpy as np  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(HERE)))          # .../landau-damping

# Full 64-hex SHA-256 pins of frozen Step-1 dependencies (S9 fix: pins damping/cert/src_v3/qeval.py)
PINNED = {
    "damping/cert/ivl.py": "1f9de5e6e73e9047cb51752aada01552381235029103644d8080f1012871ba6a",
    "damping/cert/arbprep.py": "df484fa74bcd2c22cd8e41e8aaa6b2f547c30917b4e28f6535311c99c494563a",
    "damping/cert/src_v3/qeval.py": "643b6577a3f7ae0002d676ae149366fc5ef482ef986f31813598b7961f8422a3",
}


def sha(p):
    with open(p, "rb") as f:
        return hashlib.sha256(f.read()).hexdigest()


for _rel, _exp in PINNED.items():
    _got = sha(os.path.join(ROOT, _rel))
    if _got != _exp:
        raise ImportError("pinned dependency %s has sha256 %s, expected %s" % (_rel, _got, _exp))

sys.path.insert(0, os.path.join(ROOT, "damping", "cert"))
import arbprep  # noqa: E402
import ivl  # noqa: E402
from ivl import up, dn  # noqa: E402

sys.path.insert(0, os.path.join(ROOT, "damping", "cert", "src_v3"))
import qeval  # noqa: E402
from qeval import QE  # noqa: E402
from flint import arb, ctx  # noqa: E402

for _m in (ivl, arbprep, qeval):
    _rel = os.path.relpath(os.path.abspath(_m.__file__), ROOT)
    if PINNED.get(_rel) != sha(_m.__file__):
        raise ImportError("module %s loaded from %s is not the pinned v3 source" % (_m.__name__, _rel))

ctx.prec = 160


def G(phi):
    return phi / 8 - (4 * phi).sin() / 32 + (2 * phi).sin() ** 3 / 24


def lo(x):
    return arbprep.f_dn(x)


def hi(x):
    return arbprep.f_up(x)


def run(Ny=400, Nv=800, MT=16384, ygrade=3.0):
    t0 = time.time()
    A, meta = arbprep.load("3/2", cache_dir=os.path.join(ROOT, "damping", "cert", "cache"), nphis=(512,),
                           nTs=(256, 2048, 16384, 2 ** 18), N=16)
    qe = QE(A, meta)
    n = qe.n
    tL, tH = qe.tL, qe.tH
    J = meta["surf_hi"]
    # y bounds at nodes (j >= 1); y(0) = kappa = 1 exactly
    yhi = np.empty(n + 1)
    yhi[0] = 1.0
    with np.errstate(divide="ignore"):
        yhi[1:] = up(A["F_hi"][1:] / dn(2.0 * tL[1:]))
    # sanity: the surface node has y_hi < 0
    if not yhi[J] < 0:
        raise ArithmeticError("y_hi(t_J) < 0 not certified at the surface node")
    # running max from the right so that k(e) = min{j : y_hi[j] <= e} is monotone (use suffix maximum)
    suf = np.maximum.accumulate(yhi[::-1])[::-1]        # suf[j] = max_{j' >= j} y_hi[j']
    # k(e) = first j with suf[j] <= e  (then y_hi[j'] <= e for all j' >= j, in particular at j)

    def kidx(e):
        # suf is non-increasing; searchsorted on -suf (non-decreasing)
        k = np.searchsorted(-suf, -e, side="left")
        return np.minimum(k, J)
    # grids (Arb)
    PI = arb.pi()
    phis = [PI * i / (2 * Nv) for i in range(Nv + 1)]
    Gv = [G(p) for p in phis]
    W_hi = np.array([hi(Gv[i + 1] - Gv[i]) for i in range(Nv)])
    v_lo = np.array([lo(phis[i].sin() ** 2) for i in range(Nv)])
    v_lo[0] = 0.0
    c_hi = hi(PI ** 2 / (2 * arb(2).sqrt()))
    sixteen_over_pi_hi = hi(16 / PI)
    # y grid on ]0, 1], graded towards y = 1 (r = 0, where the sup sits): y_j = 1 - (1 - j/Ny)^ygrade
    ys = 1.0 - (1.0 - np.arange(Ny + 1) / Ny) ** ygrade
    ys[0] = 0.0
    ys[-1] = 1.0
    # all e-values needed: e = y_j v_i (rounded down), j = 0..Ny-1
    E = dn(ys[:-1, None] * v_lo[None, :])
    K = kidx(E)
    uk = np.unique(K)
    t_ = time.time()
    _, Tu = qe.T_bounds(np.zeros(uk.size, int), uk, MT)
    T_of = dict(zip(uk.tolist(), Tu.tolist()))
    secT = time.time() - t_
    Tup = np.vectorize(T_of.get)(K)
    # e = 0 (v_0 = 0): T_rad(0) = T0 <= T~(0, t_J) upper bound; K picks J there since suf[J] = y_hi[J] < 0 <= 0
    avg = ivl.inflate_up(np.sum(up(W_hi[None, :] * Tup), 1), Nv + 2)
    avg = up(sixteen_over_pi_hi * avg)
    y3 = up(up(ys[1:] * ys[1:]) * ys[1:])                     # y^3 rounded up (ys are exact doubles)
    Mcell = up(c_hi * up(y3 * avg))
    supm = float(Mcell.max())
    jarg = int(np.argmax(Mcell))
    Mhat = np.maximum.accumulate(Mcell)                       # non-decreasing in y  <=> non-increasing in r
    rec = dict(lemma="TAIL.md Lemma M (v3 pinned src_v3/qeval.py, S9 fix)", k="3/2", kappa=1,
               Ny=Ny, Nv=Nv, MT=MT, ygrade=ygrade,
               sup_m_upper=supm, attained_cell=[float(ys[jarg]), float(ys[jarg + 1])],
               M_cell_first_last=[float(Mcell[0]), float(Mcell[-1])],
               T_pairs=int(uk.size), seconds_T=round(secT, 1), seconds=round(time.time() - t0, 1),
               arbprep_cache=meta["cache_file"], arbprep_sha256=meta["cache_sha256"],
               sources={os.path.relpath(p, ROOT): sha(p) for p in
                        [os.path.abspath(__file__), os.path.join(ROOT, "damping/cert/arbprep.py"),
                         os.path.join(ROOT, "damping/cert/src_v3/qeval.py"), os.path.join(ROOT, "damping/cert/ivl.py")]})
    # A_beta = T0 sup m / (2 pi beta): T0 upper bound at the finest level, pi lower bound
    _, T0u = qe.T_bounds(np.array([0]), np.array([J]), 2 ** 18)
    T0_hi = float(T0u[0])
    A1 = up(up(T0_hi * supm) / dn(2.0 * meta["pi_lo"]))
    rec["A1_upper"] = float(A1)
    rec["T0_hi"] = T0_hi
    rec["Mhat_y"] = [[float(ys[j + 1]), float(Mhat[j])] for j in range(0, Ny, max(1, Ny // 50))] + [[1.0, float(Mhat[-1])]]
    out = os.path.join(HERE, "records", "records_supm_Ny%d_Nv%d_M%d.json" % (Ny, Nv, MT))
    os.makedirs(os.path.dirname(out), exist_ok=True)
    np.save(out.replace(".json", "_Mhat.npy"), np.stack([ys[1:], Mhat]))
    with open(out, "w") as f:
        json.dump(rec, f, indent=1)
    print(json.dumps({k: v for k, v in rec.items() if k not in ("Mhat_y", "sources")}), flush=True)


if __name__ == "__main__":
    try:
        os.nice(10)
    except OSError:
        pass
    kw = json.loads(sys.argv[1]) if len(sys.argv) > 1 else {}
    run(**kw)
