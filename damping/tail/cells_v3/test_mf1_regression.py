"""MF-1 regression test for damping/tail/cells_v2 (box 43942 witness, [241/25, 242/25] replay & split, lemmaZ0 mixed test).

Checks:
  1. Box 43942 at x = 2411/250, n = 3 (L512/nr256) is flagged has=True & Xpos=True with OM > 0 and OX > 0, and
     cells_v2/lemmaB.bound returns exact up(OM + OX) > max(OM, OX), plus single-branch cases return exact OM, OX, 0.0.
  2. cells_v2/lemmaZ0.bound_fallback returns exact up(OM + OX) when has & Xpos hold, and single-branch OM, OX, 0.0 otherwise.
  3. Full replay of [241/25, 242/25] (beta=5) gives criterion_lhs_ceil10 == "1.0005358703" (matching AUDIT.md, fails < 1).
  4. Split [241/25, 483/50] (beta=5) gives "0.9772431482" (< 1) and [483/50, 242/25] (beta=5) gives "0.9796120680" (< 1),
     matching HANDOFF.md, with fail_boxes == 0 and strict_disjoint verify_tiling ok.
"""
import json
import os
import sys
from fractions import Fraction as Fr

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

import numpy as np  # noqa: E402
import frozen_imports as FI  # noqa: E402
from ivl import up, dn  # noqa: E402
from dir_ops import fup, fdn, sqrt_up, sqrt_dn  # noqa: E402
import lemmaB  # noqa: E402
import lemmaZ0  # noqa: E402
import trace_cell as tc  # noqa: E402


def check_box_43942(ctx):
    B = ctx.B
    box = 43942
    n = 3
    x = Fr(2411, 250)
    xl, xh = fdn(x), fup(x)
    sxl, sxh = sqrt_dn(xl), sqrt_up(xh)
    lam_lo = dn(dn(ctx.FP2_lo * xl) / up(ctx.T0hi * ctx.T0hi))
    tlo_n = dn(dn(float(n) * ctx.T0lo) / sxh)
    thi_n = up(up(float(n) * ctx.T0hi) / sxl)
    Tlo, Tup = B["Tlo"], B["Tup"]
    G = np.where((Tlo <= thi_n) & (Tup >= tlo_n))[0]
    G = G[np.argsort(B["Llo"][G], kind="stable")]
    pmax = np.maximum.accumulate(B["Lhi"][G])
    Wi = np.array([box], dtype=int)
    k1 = np.searchsorted(B["Llo"][G], B["Lhi"][Wi], side="right")
    k0 = np.searchsorted(pmax, B["Llo"][Wi], side="left")
    has = k1 > k0
    top = np.where(B["top"])[0]
    sel = B["Tlo"][top] > thi_n
    Lmeet = float(B["Llo"][top][sel].max()) if sel.any() else -np.inf
    Xpos = ~(B["Lhi"][Wi] <= Lmeet)
    assert bool(has[0]) and bool(Xpos[0]), "box 43942 must be flagged mixed (has & Xpos)"
    Nn = ctx.N(n)
    NB = Nn[Wi]
    NP = np.array([float(Nn[G[k0[0]:k1[0]]].max())])

    # Evaluate M-only, X-only, neither, and mixed (has & Xpos) via lemmaB.bound
    O_M, _ = lemmaB.bound(ctx, n, Wi, tlo_n, thi_n, lam_lo, G, k0, k1, np.array([True]), np.array([False]), NB, NP)
    O_X, _ = lemmaB.bound(ctx, n, Wi, tlo_n, thi_n, lam_lo, G, k0, k1, np.array([False]), np.array([True]), NB, NP)
    O_0, _ = lemmaB.bound(ctx, n, Wi, tlo_n, thi_n, lam_lo, G, k0, k1, np.array([False]), np.array([False]), NB, NP)
    O_both, _ = lemmaB.bound(ctx, n, Wi, tlo_n, thi_n, lam_lo, G, k0, k1, has, Xpos, NB, NP)
    assert O_0[0] == 0.0
    assert O_M[0] > 0.0 and O_X[0] > 0.0 and np.isfinite(O_M[0]) and np.isfinite(O_X[0])
    assert O_both[0] == float(up(O_M[0] + O_X[0])), "lemmaB mixed mismatch: %r != %r" % (O_both[0], up(O_M[0] + O_X[0]))
    assert O_both[0] > max(O_M[0], O_X[0])

    # Same 4-case test for lemmaZ0.bound_fallback on the same box
    Z_M, _ = lemmaZ0.bound_fallback(ctx, n, Wi, tlo_n, thi_n, lam_lo, G, k0, k1, np.array([True]), np.array([False]), NB)
    Z_X, _ = lemmaZ0.bound_fallback(ctx, n, Wi, tlo_n, thi_n, lam_lo, G, k0, k1, np.array([False]), np.array([True]), NB)
    Z_0, _ = lemmaZ0.bound_fallback(ctx, n, Wi, tlo_n, thi_n, lam_lo, G, k0, k1, np.array([False]), np.array([False]), NB)
    Z_both, _ = lemmaZ0.bound_fallback(ctx, n, Wi, tlo_n, thi_n, lam_lo, G, k0, k1, has, Xpos, NB)
    assert Z_0[0] == 0.0
    assert Z_M[0] > 0.0 and Z_X[0] > 0.0 and np.isfinite(Z_M[0]) and np.isfinite(Z_X[0])
    assert Z_both[0] == float(up(Z_M[0] + Z_X[0])), "lemmaZ0 mixed mismatch"
    assert Z_both[0] > max(Z_M[0], Z_X[0])
    return dict(
        box=box, x=str(x), n=n,
        nodes=[int(B[k][box]) for k in ("ia0", "ia1", "ib0", "ib1e")],
        lemmaB=dict(O_M=float(O_M[0]), O_X=float(O_X[0]), O_both=float(O_both[0]), O_0=float(O_0[0])),
        lemmaZ0=dict(O_M=float(Z_M[0]), O_X=float(Z_X[0]), O_both=float(Z_both[0]), O_0=float(Z_0[0])),
    )


def main():
    ctx = tc.Ctx(512, 256, 1)
    assert ctx.meta["content_sha256"].startswith("5f5efad0"), ctx.meta["content_sha256"]
    assert ctx.K.meta["cache_sha256"].startswith("7d7f04a2"), ctx.K.meta["cache_sha256"]

    w = check_box_43942(ctx)

    rec_parent, _ = tc.run_cell(ctx, Fr(241, 25), Fr(242, 25), Fr(5), verbose=False)
    rec_left, _ = tc.run_cell(ctx, Fr(241, 25), Fr(483, 50), Fr(5), verbose=False)
    rec_right, _ = tc.run_cell(ctx, Fr(483, 50), Fr(242, 25), Fr(5), verbose=False)

    assert rec_parent["criterion_lhs_ceil10"] == "1.0005358703", rec_parent["criterion_lhs_ceil10"]
    assert not rec_parent["certified"]
    assert rec_left["criterion_lhs_ceil10"] == "0.9772431482", rec_left["criterion_lhs_ceil10"]
    assert rec_left["certified"]
    assert rec_right["criterion_lhs_ceil10"] == "0.9796120680", rec_right["criterion_lhs_ceil10"]
    assert rec_right["certified"]

    til = tc.verify_tiling([rec_left, rec_right], Fr(241, 25), Fr(242, 25), strict_disjoint=True)
    assert til["ok"] and til["strict_disjoint"]

    out = dict(
        ok=True,
        cellbox_content_sha256=ctx.meta["content_sha256"],
        arbprep_cache_sha256=ctx.K.meta["cache_sha256"],
        witness_box_43942=w,
        parent=dict(x_lo=rec_parent["x_lo"], x_hi=rec_parent["x_hi"], beta=rec_parent["beta"],
                    lhs_ceil10=rec_parent["criterion_lhs_ceil10"], certified=rec_parent["certified"]),
        split_left=dict(x_lo=rec_left["x_lo"], x_hi=rec_left["x_hi"], beta=rec_left["beta"],
                        lhs_ceil10=rec_left["criterion_lhs_ceil10"], certified=rec_left["certified"]),
        split_right=dict(x_lo=rec_right["x_lo"], x_hi=rec_right["x_hi"], beta=rec_right["beta"],
                         lhs_ceil10=rec_right["criterion_lhs_ceil10"], certified=rec_right["certified"]),
        tiling=til,
    )
    out_path = os.path.join(HERE, "logs", "mf1_regression.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=1)
    print(json.dumps(out, indent=1), flush=True)


if __name__ == "__main__":
    try:
        os.nice(10)
    except OSError:
        pass
    main()
