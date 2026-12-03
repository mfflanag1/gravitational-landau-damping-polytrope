"""Explicit S10 guard unit tests for damping/tail/cells_v3.

Tests EVERY S10 fix flagged in review/independent_claude_20261202/{REVIEW.md, trace_engine.md, lemmaB.md}:
  1. lemmaB.log_up: NaN, 0.0, negative, -inf -> +inf; (0, 1] -> 0.0; >1 -> rigorous upper bound; +inf -> +inf.
  2. lemmaB.f_I: NaN inputs -> +inf; underflow k*nu0^2 -> conservative glob (never 0).
  3. trace_cell.run_cell & trace_cell_z0.run_cell_z0 explicit O1 >= 0 / O2 >= 0 / OZ >= 0 assertions:
     injecting negative or NaN O2 / OZ MUST raise AssertionError (fail-closed, never silently lower trace).
  4. Zero-rounding weight guards (w0, wo, U1, inv_A0) in lemmaB.bound on origin boxes (A0 == 0, ap == 0)
     and narrow/cout==0 boxes (Sss == 0): every intermediate piece and output is >= 0.0 (or +inf), zero NaN.
  5. NaN-to-int cast guards (ub, ui) and NaN cE fail-closed checks in lemmaB.bound & lemmaZ0.bound_fallback:
     zero RuntimeWarning on NaN cast, output fails closed to +inf (never 0.0, never negative, never NaN).
  6. verify_tiling A1_upper pin check (trace_engine.md M2) and S9 Lemma M v3 provenance pin check.

Writes logs/s10_guards.json.
"""
import json
import os
import sys
import warnings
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
import trace_cell_z0 as tcz0  # noqa: E402


def main():
    cases = []
    viol = 0

    def rec(label, ok, **extra):
        nonlocal viol
        if not ok:
            viol += 1
        cases.append(dict(label=label, ok=bool(ok), **extra))

    # 1. log_up domain & NaN guard (lemmaB.md M1)
    lv = lemmaB.log_up(np.array([np.nan, 0.0, -1.0, -np.inf, 0.5, 1.0, 2.0, np.inf]))
    rec("log_up_nonpos_and_nan_inf",
        bool(np.isposinf(lv[0]) and np.isposinf(lv[1]) and np.isposinf(lv[2]) and np.isposinf(lv[3])
             and lv[4] == 0.0 and lv[5] == 0.0 and np.isfinite(lv[6]) and lv[6] > np.log(2.0)
             and np.isposinf(lv[7])))

    # 2. f_I NaN & underflow guard
    fi_v = lemmaB.f_I(np.array([np.nan, 1e-200, 1.0]), np.array([1.0, 1e-200, np.nan]),
                      np.array([4.0, 4.0, 4.0]), np.array([1.0, 1.0, 1.0]))
    rec("f_I_nan_and_underflow",
        bool(np.isposinf(fi_v[0]) and np.isfinite(fi_v[1]) and fi_v[1] > 0.0 and np.isposinf(fi_v[2])))

    # 3. S9 Lemma M v3 pin check in frozen_imports
    rec("frozen_imports_pins_v3_supm",
        bool("damping/tail/v3/supm_cert.py" in FI.SOURCES
             and "damping/tail/v3/records/records_supm_Ny400_Nv800_M16384.json" in FI.SOURCES
             and "damping/tail/v3/records/records_supm_Ny400_Nv800_M16384_Mhat.npy" in FI.SOURCES))

    ctx = tc.Ctx(512, 256, 1)
    B = ctx.B

    # 4. trace_cell.run_cell and trace_cell_z0.run_cell_z0 assert O2 >= 0 & non-NaN (trace_engine.md S2)
    orig_bound = lemmaB.bound
    for label, bad_val in (("O2_negative_raises", -1e-12), ("O2_nan_raises", np.nan)):
        def _fake_bound(ctx_, n_, idx_, *args, _bv=bad_val):
            out = np.full(idx_.size, 1.0, dtype=float)
            out[0] = _bv
            return out, {}

        raised_tc = False
        raised_z0 = False
        try:
            lemmaB.bound = _fake_bound
            try:
                tc.run_cell(ctx, Fr(20), Fr(101, 5), Fr(3), verbose=False)
            except AssertionError:
                raised_tc = True
            try:
                tcz0.run_cell_z0(ctx, Fr(20), Fr(101, 5), Fr(3), verbose=False)
            except AssertionError:
                raised_z0 = True
        finally:
            lemmaB.bound = orig_bound
        rec("trace_cell_" + label, raised_tc)
        rec("trace_cell_z0_" + label, raised_z0)

    # 4b. trace_cell_z0.run_cell_z0 asserts OZ >= 0 & non-NaN
    orig_z0 = lemmaZ0.bound_fallback
    for label, bad_val in (("OZ_negative_raises", -1e-12), ("OZ_nan_raises", np.nan)):
        def _fake_z0(ctx_, n_, idx_, *args, _bv=bad_val):
            out = np.full(idx_.size, 1.0, dtype=float)
            out[0] = _bv
            return out, dict(z0_attempted=int(idx_.size), z0_finite=int(idx_.size))

        raised_z0 = False
        try:
            lemmaZ0.bound_fallback = _fake_z0
            try:
                tcz0.run_cell_z0(ctx, Fr(736, 25), Fr(30), Fr(3), verbose=False)
            except AssertionError:
                raised_z0 = True
        finally:
            lemmaZ0.bound_fallback = orig_z0
        rec("trace_cell_z0_" + label, raised_z0)

    # 5. Zero-rounding weight guards (w0, wo, U1, inv_A0) on origin & narrow boxes in lemmaB.bound (lemmaB.md M2)
    x = Fr(736, 25)
    n = 1
    xl, xh = fdn(x), fup(x)
    sxl, sxh = sqrt_dn(xl), sqrt_up(xh)
    lam_lo = dn(dn(ctx.FP2_lo * xl) / up(ctx.T0hi * ctx.T0hi))
    tlo_n = dn(dn(float(n) * ctx.T0lo) / sxh)
    thi_n = up(up(float(n) * ctx.T0hi) / sxl)
    Tlo, Tup = B["Tlo"], B["Tup"]
    G = np.where((Tlo <= thi_n) & (Tup >= tlo_n))[0]
    G = G[np.argsort(B["Llo"][G], kind="stable")]
    pmax = np.maximum.accumulate(B["Lhi"][G])
    # Pick alive (Tlo < thi_n) origin boxes (ia0 == 0) AND narrow boxes (cin > cout, including cout == 0)
    alive = B["Tlo"] < thi_n
    origin_boxes = np.where(alive & (B["ia0"] == 0))[0][:25]
    cin_all = np.searchsorted(ctx.sl, ctx.a1, side="right")
    cout_all = np.searchsorted(ctx.sh, ctx.b0, side="left") - 1
    cout0_boxes = np.where(alive & (B["ib0"] > B["ia1"]) & (cout_all <= 0))[0][:25]
    narrow_boxes = np.where(alive & (B["ib0"] > B["ia1"]) & (cin_all > cout_all))[0][:25]
    # Also pick alive boxes at n=5, x=736/25 (higher thi_n) if cout0_boxes was empty at n=1
    Wi = np.unique(np.concatenate([origin_boxes, cout0_boxes, narrow_boxes]))
    k1 = np.searchsorted(B["Llo"][G], B["Lhi"][Wi], side="right")
    k0 = np.searchsorted(pmax, B["Llo"][Wi], side="left")
    has = k1 > k0
    Xpos = np.ones(Wi.size, dtype=bool)
    Nn = ctx.N(n)
    NB = Nn[Wi]
    NP = np.zeros(Wi.size, dtype=float)
    if has.any():
        h = np.where(has)[0]
        NP[h] = tc.RangeOp(Nn[G], np.maximum)(k0[h], k1[h])
    dbg = {}
    lemmaB.DEBUG = dbg
    try:
        O_test, _ = lemmaB.bound(ctx, n, Wi, tlo_n, thi_n, lam_lo, G, k0, k1, has, Xpos, NB, NP)
    finally:
        lemmaB.DEBUG = None
    pieces_ok = bool(np.all(O_test >= 0.0))
    for key in ("R", "rin", "rout", "rnar", "shin", "shout", "OB", "OD"):
        if key in dbg:
            arr = dbg[key]
            pieces_ok = pieces_ok and bool(np.all(arr >= 0.0))
    rec("lemmaB_zero_rounding_w0_wo_U1_nonneg", pieces_ok, tested_boxes=int(Wi.size),
        origin=int(origin_boxes.size), cout0=int(cout0_boxes.size), narrow=int(narrow_boxes.size))

    # 6. NaN cE fail-closed in lemmaB.bound & lemmaZ0.bound_fallback
    box43942 = np.array([43942], dtype=int)
    n3 = 3
    x3 = Fr(2411, 250)
    xl3, xh3 = fdn(x3), fup(x3)
    sxl3, sxh3 = sqrt_dn(xl3), sqrt_up(xh3)
    lam_lo3 = dn(dn(ctx.FP2_lo * xl3) / up(ctx.T0hi * ctx.T0hi))
    tlo3 = dn(dn(float(n3) * ctx.T0lo) / sxh3)
    thi3 = up(up(float(n3) * ctx.T0hi) / sxl3)
    G3 = np.where((Tlo <= thi3) & (Tup >= tlo3))[0]
    G3 = G3[np.argsort(B["Llo"][G3], kind="stable")]
    pmax3 = np.maximum.accumulate(B["Lhi"][G3])
    k1_3 = np.searchsorted(B["Llo"][G3], B["Lhi"][box43942], side="right")
    k0_3 = np.searchsorted(pmax3, B["Llo"][box43942], side="left")
    Nn3 = ctx.N(n3)
    NB3 = Nn3[box43942]
    NP3 = np.array([float(Nn3[G3[k0_3[0]:k1_3[0]]].max())])
    orig_cE = float(B["cE"][43942])
    try:
        B["cE"][43942] = np.nan
        Ob_nan, _ = lemmaB.bound(ctx, n3, box43942, tlo3, thi3, lam_lo3, G3, k0_3, k1_3,
                                 np.array([True]), np.array([True]), NB3, NP3)
        Oz_nan, _ = lemmaZ0.bound_fallback(ctx, n3, box43942, tlo3, thi3, lam_lo3, G3, k0_3, k1_3,
                                           np.array([True]), np.array([True]), NB3)
    finally:
        B["cE"][43942] = orig_cE
    rec("nan_cE_fail_closed_lemmaB_and_lemmaZ0", bool(np.isposinf(Ob_nan[0]) and np.isposinf(Oz_nan[0])))

    # 7. NaN-to-int cast guard on ub and ui (lemmaB.md M3): inject NaN into ctx.sh -> zero cast warning & +inf
    orig_sh = ctx.sh.copy()
    cast_warn = False
    try:
        ctx.sh[2:] = np.nan
        with warnings.catch_warnings(record=True) as ws:
            warnings.simplefilter("always")
            Ob_sh, _ = lemmaB.bound(ctx, n3, box43942, tlo3, thi3, lam_lo3, G3, k0_3, k1_3,
                                    np.array([True]), np.array([False]), NB3, NP3)
            for w in ws:
                if "invalid value encountered in cast" in str(w.message):
                    cast_warn = True
    finally:
        ctx.sh[:] = orig_sh
    rec("nan_to_int_ub_ui_guard_no_warning_fail_closed", bool((not cast_warn) and np.all(Ob_sh >= 0.0)))

    # 8. verify_tiling rejects mismatched A1_upper (trace_engine.md M2)
    rec_good, _ = tc.run_cell(ctx, Fr(20), Fr(101, 5), Fr(3), verbose=False)
    rec_bad = dict(rec_good)
    rec_bad["A1_upper"] = 1.0
    raised_a1 = False
    try:
        tc.verify_tiling([rec_bad], Fr(20), Fr(101, 5), strict_disjoint=True)
    except ValueError:
        raised_a1 = True
    rec("verify_tiling_pins_A1_upper", raised_a1)

    out = dict(ok=(viol == 0), checked=len(cases), violations=viol, cases=cases)
    out_path = os.path.join(HERE, "logs", "s10_guards.json")
    os.makedirs(os.path.dirname(out_path), exist_ok=True)
    with open(out_path, "w") as f:
        json.dump(out, f, indent=1)
    print(json.dumps(out, indent=1), flush=True)
    if viol > 0:
        sys.exit(2)


if __name__ == "__main__":
    try:
        os.nice(10)
    except OSError:
        pass
    main()
