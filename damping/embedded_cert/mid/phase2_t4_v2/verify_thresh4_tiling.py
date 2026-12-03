"""Exact-Fraction tiling, provenance, and .npz CW replay verifier for the 4*Sigma bridge (v2).

Verifies:
  1. Every record JSON is certified (below_one == True, exact Fraction total < 1, exact integer 10-decimal ceiling < 1),
     all trace/CW components are finite & non-negative, per-subcell F+S <= S_strip and F2+S2 <= Tr_C2,
     cosmetic summary fields match or bound exact subcell maxima (M-5), Regime-B S5 precondition
     Tc2 > up(xi2 * T0_hi) holds, and every record matches the exact 64-hex SHA-256 of
     phase2_t4_v2/thresh4_cert.py, phase2_t4_v2/nc_strip.py, all 4 pinned Step-1 v4 modules,
     AND pinned arbprep_cache_sha256 (fail-closed);
  2. When replay_npz=True (--replay-npz): EVERY cell MUST have companion .npz with matching 64-hex npz_sha256,
     containing finite non-negative (U_R1, U_Rc, U_K1o, D) and strictly positive cw_v of exact shape nr,
     and independently recomputes exact-Fraction Collatz-Wielandt max_i (A v)_i / v_i directly from
     (U_R1, U_Rc, U_K1o, D, cw_v) with zero BLAS, checking cw_replayed_q + sup_tr_q < 1;
  3. Regime A ("left") covers [x_-, 4] (closed, INCLUDING exact lambda = 4*Sigma) with zero gaps & zero overlaps;
  4. Regime B ("right") covers ]4, x_+] with zero gaps & zero overlaps and meets Regime A at exact rational 4;
  5. Combined exact-Fraction STRICT DISJOINT-INTERIOR tiling covers ALL of [x_-, x_+] with global worst < 1.

Usage:
  python3 verify_thresh4_tiling.py --replay-npz --pattern 'records/thresh4_L512_*.json' \\
      --target-lo 79/20 --target-hi 9/2 --out logs/tiling_verified_L512.json
"""
import argparse
import glob
import hashlib
import json
import math
import os
import sys
from fractions import Fraction as Fr

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
MID = os.path.dirname(HERE)
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(MID)))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

import numpy as np  # noqa: E402
import thresh4_cert  # noqa: E402
import nc_strip  # noqa: E402
from ivl import up, dn  # noqa: E402
from nc_strip import fup, fdn  # noqa: E402

PINNED_ARBPREP_CACHE_SHA256 = "7d7f04a27a5f82c206b47a59e0e74d70a509a45d1ce2e68929fe3f3f31139663"


def sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()


def _is_hex64(s):
    return isinstance(s, str) and len(s) == 64 and all(c in "0123456789abcdef" for c in s)


def _check_nonneg_finite(fn, name, val):
    if not (isinstance(val, (int, float)) and not isinstance(val, bool) and math.isfinite(val) and val >= 0.0):
        raise AssertionError("%s: invalid %s = %r" % (fn, name, val))


def _exact_ceil10(q):
    if q < 0:
        raise AssertionError("negative Fraction in _exact_ceil10")
    scale = 10 ** 10
    n_int = (q.numerator * scale + q.denominator - 1) // q.denominator
    return "%d.%010d" % (n_int // scale, n_int % scale)


def _replay_exact_cw_npz(fn, rec, nr):
    """Independently load companion .npz, verify SHA-256 & arrays, and compute exact-Fraction CW (zero BLAS)."""
    npz_rel = rec.get("npz_path")
    npz_sha = rec.get("npz_sha256")
    if not npz_rel or not _is_hex64(npz_sha):
        raise AssertionError("%s: missing or invalid npz_path/npz_sha256 under --replay-npz" % fn)
    npz_abs = npz_rel if os.path.isabs(npz_rel) else os.path.join(ROOT, npz_rel)
    if not os.path.exists(npz_abs):
        raise AssertionError("%s: companion .npz not found at %s" % (fn, npz_abs))
    got_sha = sha(npz_abs)
    if got_sha != npz_sha:
        raise AssertionError("%s: npz_sha256 mismatch (got %s, exp %s)" % (fn, got_sha, npz_sha))

    z = np.load(npz_abs, allow_pickle=False)
    for k in ("U_R1", "U_Rc", "U_K1o"):
        if k not in z:
            raise AssertionError("%s: missing matrix %s in %s" % (fn, k, npz_rel))
        arr = z[k]
        if arr.shape != (nr, nr) or arr.dtype != np.float64:
            raise AssertionError("%s: bad shape/dtype for %s: %r %r" % (fn, k, arr.shape, arr.dtype))
        if not (np.all(np.isfinite(arr)) and np.all(arr >= 0.0)):
            raise AssertionError("%s: non-finite or negative entry in %s" % (fn, k))
    if "D" not in z:
        raise AssertionError("%s: missing D in %s" % (fn, npz_rel))
    D = z["D"]
    if D.shape != (nr,) or D.dtype != np.float64 or not (np.all(np.isfinite(D)) and np.all(D >= 0.0)):
        raise AssertionError("%s: invalid D in %s" % (fn, npz_rel))
    if "cw_v" not in z:
        raise AssertionError("%s: missing cw_v in %s" % (fn, npz_rel))
    v = z["cw_v"]
    if v.shape != (nr,) or v.dtype != np.float64 or not (np.all(np.isfinite(v)) and np.all(v > 0.0)):
        raise AssertionError("%s: invalid or non-positive cw_v in %s" % (fn, npz_rel))

    U_all = up(up(z["U_R1"] + z["U_Rc"]) + z["U_K1o"])
    A_all = up(up(D[:, None] * U_all) * D[None, :])
    if not (np.all(np.isfinite(A_all)) and np.all(A_all >= 0.0)):
        raise AssertionError("%s: non-finite or negative A_all from .npz" % fn)

    v_q = [Fr(float(x)) for x in v]
    if not all(x > 0 for x in v_q):
        raise AssertionError("%s: non-positive exact Fraction cw_v" % fn)
    max_ratio = Fr(0)
    for i in range(nr):
        s = Fr(0)
        row = A_all[i]
        for j in range(nr):
            a = float(row[j])
            if a != 0.0:
                s += Fr(a) * v_q[j]
        r = s / v_q[i]
        if r > max_ratio:
            max_ratio = r
    return max_ratio, npz_rel, npz_sha


def verify(pattern, target_lo, target_hi, out="", expected_arb_sha=PINNED_ARBPREP_CACHE_SHA256,
           replay_npz=False, strict_disjoint=True):
    if not _is_hex64(expected_arb_sha):
        raise AssertionError("expected_arb_sha must be a 64-hex SHA-256 string, got %r" % (expected_arb_sha,))

    pat_abs = pattern if os.path.isabs(pattern) else os.path.join(HERE, pattern)
    files = sorted(glob.glob(pat_abs))
    if not files:
        raise SystemExit("No record files matched %s" % pat_abs)

    expected_src = {
        os.path.relpath(os.path.join(HERE, "thresh4_cert.py"), ROOT): sha(os.path.join(HERE, "thresh4_cert.py")),
    }
    expected_src.update(thresh4_cert.PINNED_MID)
    expected_src.update(nc_strip.PINNED_V4)
    for rel, h in expected_src.items():
        if not _is_hex64(h):
            raise AssertionError("pinned hash for %s is not 64-hex" % rel)
        live = sha(os.path.join(ROOT, rel))
        if live != h:
            raise AssertionError("live source %s hash mismatch: got %s expected %s" % (rel, live, h))

    rows = []
    for fn in files:
        rec = json.load(open(fn))
        p = rec["params"]
        lo = Fr(p["lam_lo"])
        hi = Fr(p["lam_hi"])
        nr = int(p["nr"])
        regime = rec["regime"]
        if regime == "left":
            if not (1 < lo <= hi <= 4):
                raise AssertionError("%s: invalid left bounds [%s, %s]" % (fn, lo, hi))
        elif regime == "right":
            if not (4 <= lo < hi < 9):
                raise AssertionError("%s: invalid right bounds ]%s, %s]" % (fn, lo, hi))
            xi2, zeta2 = Fr(p["xi2"]), Fr(p["zeta2"])
            if not (0 < xi2 < 1 and zeta2 > 0 and (hi / Fr(4)) * (xi2 + zeta2) ** 2 < 1):
                raise AssertionError("%s: inadmissible mode-2 cut-off" % fn)
            # Claude S5 check in verifier: Tc2 > up(xi2 * T0_hi)
            m2 = rec.get("mode2_meta") or {}
            Tc2 = m2.get("Tc2")
            _check_nonneg_finite(fn, "mode2_meta.Tc2", Tc2)
            T0_hi = rec.get("T0_hi")
            T0_lo = rec.get("T0_lo")
            _check_nonneg_finite(fn, "T0_hi", T0_hi)
            _check_nonneg_finite(fn, "T0_lo", T0_lo)
            xi2_T0hi = up(fup(xi2) * T0_hi)
            corner_thr_lo = dn(fdn(xi2) * T0_lo)
            if not (Tc2 > xi2_T0hi and Tc2 > corner_thr_lo):
                raise AssertionError("%s: S5 precondition violated: Tc2=%r <= max(%r, %r)" % (
                    fn, Tc2, xi2_T0hi, corner_thr_lo
                ))
        else:
            raise AssertionError("%s: unknown regime %s" % (fn, regime))

        # Provenance: exact 64-hex match on all pinned sources + arbprep cache
        srcs = rec.get("sources", {})
        for k, v in expected_src.items():
            if srcs.get(k) != v:
                raise AssertionError("%s: source hash mismatch for %s (got %s, exp %s)" % (fn, k, srcs.get(k), v))
        arb_sha = rec.get("arbprep_cache_sha256", "")
        if arb_sha != expected_arb_sha:
            raise AssertionError("%s: arbprep_cache_sha256 mismatch (got %r, exp %s)" % (fn, arb_sha, expected_arb_sha))

        # Non-negativity & finiteness of CW and trace fields
        for k in ("cw_exact_up", "cw_matvec_up", "float_eig_op_all", "sup_S1_strip",
                  "sup_Tr_C2", "sup_trace_paired_up", "total_float_up"):
            _check_nonneg_finite(fn, k, rec[k])
        if Fr(rec["cw_exact_up"]) < Fr(rec["float_eig_op_all"]) - Fr(1, 2 ** 48):
            raise AssertionError("%s: cw_exact_up < float_eig_op_all" % fn)
        if Fr(rec["cw_matvec_up"]) < Fr(rec["float_eig_op_all"]) - Fr(1, 2 ** 48):
            raise AssertionError("%s: cw_matvec_up < float_eig_op_all" % fn)

        # Recompute exact-Fraction total from cw_exact_up and per-subcell traces
        subcells = rec["subcells"]
        if not subcells:
            raise AssertionError("%s: empty subcells" % fn)
        cur = lo
        sup_tr_q = Fr(0)
        max_s1_q = Fr(0)
        max_c2_q = Fr(0)
        for sc in subcells:
            slo, shi = Fr(sc["lam_lo"]), Fr(sc["lam_hi"])
            if slo != cur or not (shi >= slo):
                raise AssertionError("%s: subcell gap or non-increasing [%s, %s] at cur=%s" % (fn, slo, shi, cur))
            if hi > lo and not (shi > slo):
                raise AssertionError("%s: zero-width subcell in non-degenerate cell" % fn)
            cur = shi
            for fld in ("S1_strip", "F1_sub", "S1_thin", "Tr_C2", "F2", "S2", "trace_sum_up"):
                _check_nonneg_finite(fn, fld, sc[fld])
            if Fr(sc["F1_sub"]) + Fr(sc["S1_thin"]) > Fr(sc["S1_strip"]):
                raise AssertionError("%s: F1_sub + S1_thin > S1_strip" % fn)
            if Fr(sc["F2"]) + Fr(sc["S2"]) > Fr(sc["Tr_C2"]):
                raise AssertionError("%s: F2 + S2 > Tr_C2" % fn)
            if regime == "left" and Fr(sc["Tr_C2"]) != 0:
                raise AssertionError("%s: non-zero Tr_C2 in left regime" % fn)
            s1_q = Fr(sc["S1_strip"])
            c2_q = Fr(sc["Tr_C2"])
            if s1_q > max_s1_q:
                max_s1_q = s1_q
            if c2_q > max_c2_q:
                max_c2_q = c2_q
            tq = s1_q + c2_q
            if Fr(sc["trace_sum_up"]) < tq:
                raise AssertionError("%s: trace_sum_up < S1_strip + Tr_C2" % fn)
            if tq > sup_tr_q:
                sup_tr_q = tq
        if cur != hi:
            raise AssertionError("%s: subcells end at %s != %s" % (fn, cur, hi))
        if Fr(rec["sup_trace_paired_up"]) < sup_tr_q:
            raise AssertionError("%s: sup_trace_paired_up < recomputed sup_tr_q" % fn)
        # REVIEW-THRESH4 M-5 cosmetic metadata cross-checks
        if Fr(rec["sup_S1_strip"]) < max_s1_q:
            raise AssertionError("%s: sup_S1_strip < max subcell S1_strip" % fn)
        if Fr(rec["sup_Tr_C2"]) < max_c2_q:
            raise AssertionError("%s: sup_Tr_C2 < max subcell Tr_C2" % fn)

        # Optional (required under --replay-npz) independent exact-Fraction CW replay from companion .npz
        cw_replayed_up = None
        npz_rel = rec.get("npz_path")
        npz_sha = rec.get("npz_sha256")
        if replay_npz:
            cw_rep_q, npz_rel, npz_sha = _replay_exact_cw_npz(fn, rec, nr)
            cw_replayed_up = fup(cw_rep_q)
            if cw_replayed_up != rec["cw_exact_up"]:
                raise AssertionError("%s: replayed exact-Fr CW (%r) != stored cw_exact_up (%r)" % (
                    fn, cw_replayed_up, rec["cw_exact_up"]
                ))
            cw_q = cw_rep_q
        else:
            cw_q = Fr(rec["cw_exact_up"])

        tot_q = cw_q + sup_tr_q
        if abs(tot_q - Fr(rec["total_float_up"])) > Fr(1, 2 ** 50):
            raise AssertionError("%s: total_float_up inconsistent with cw + sup_tr_q" % fn)
        if Fr(rec["total_float_up"]) < tot_q:
            raise AssertionError("%s: total_float_up < exact total" % fn)
        tot_d10 = _exact_ceil10(tot_q)
        if Fr(rec["total_decimal_up_1e10"]) < tot_q:
            raise AssertionError("%s: total_decimal_up_1e10 < exact total" % fn)
        if not (tot_q < 1 and Fr(rec["total_float_up"]) < 1 and Fr(tot_d10) < 1 and Fr(rec["total_decimal_up_1e10"]) < 1 and rec.get("below_one") is True):
            raise AssertionError("%s: NOT certified < 1 (tot=%s, d10=%s)" % (fn, float(tot_q), tot_d10))

        rows.append(dict(
            file=os.path.relpath(fn, HERE), regime=regime,
            lo=lo, hi=hi, cw_up=rec["cw_exact_up"],
            cw_replayed_up=cw_replayed_up,
            npz_path=npz_rel, npz_sha256=npz_sha,
            S1=rec["sup_S1_strip"], C2=rec["sup_Tr_C2"],
            tot_q=tot_q, tot_d10=tot_d10,
            n_lat=p["n_lat"], nr=nr,
        ))

    rows.sort(key=lambda r: (r["lo"], r["hi"]))
    tlo, thi = Fr(target_lo), Fr(target_hi)
    if rows[0]["lo"] > tlo:
        raise AssertionError("left endpoint not covered: first=%s > target=%s" % (rows[0]["lo"], tlo))
    if strict_disjoint and rows[0]["lo"] != tlo:
        raise AssertionError("strict disjoint tiling requires first=%s == target_lo=%s" % (rows[0]["lo"], tlo))
    cur = rows[0]["lo"]
    covers_4_left = False
    covers_4_right = False
    for r in rows:
        if r["lo"] > cur:
            raise AssertionError("GAP between %s and %s (%s)" % (cur, r["lo"], r["file"]))
        if strict_disjoint and r["lo"] < cur:
            raise AssertionError("OVERLAP between %s and %s (%s)" % (cur, r["lo"], r["file"]))
        if r["hi"] > cur:
            cur = r["hi"]
        if r["regime"] == "left" and r["lo"] <= 4 <= r["hi"]:
            covers_4_left = True
        if r["regime"] == "right" and r["lo"] == 4 and r["hi"] > 4:
            covers_4_right = True
    if cur < thi:
        raise AssertionError("right endpoint not covered: last=%s < target=%s" % (cur, thi))
    if strict_disjoint and cur != thi:
        raise AssertionError("strict disjoint tiling requires last=%s == target_hi=%s" % (cur, thi))
    if not (covers_4_left and covers_4_right):
        raise AssertionError("exact lambda = 4*Sigma seam not covered on both sides (left=%s, right=%s)" % (covers_4_left, covers_4_right))

    worst = max(rows, key=lambda r: r["tot_q"])
    summary = dict(
        ok=True,
        target_lo=str(tlo), target_hi=str(thi),
        covered_lo=str(rows[0]["lo"]), covered_hi=str(cur),
        strict_disjoint=bool(strict_disjoint),
        covers_exact_4Sigma=True,
        replay_npz=bool(replay_npz),
        npz_replayed_count=sum(1 for r in rows if r["cw_replayed_up"] is not None),
        n_cells=len(rows),
        n_left=sum(1 for r in rows if r["regime"] == "left"),
        n_right=sum(1 for r in rows if r["regime"] == "right"),
        worst_cell=worst["file"],
        worst_interval="[%s, %s]" % (worst["lo"], worst["hi"]),
        worst_total_ceil10=worst["tot_d10"],
        worst_margin=float(1 - worst["tot_q"]),
        arbprep_cache_sha256=expected_arb_sha,
        pinned_sources=expected_src,
        cells=[
            dict(file=r["file"], regime=r["regime"], lam_lo=str(r["lo"]), lam_hi=str(r["hi"]),
                 n_lat=r["n_lat"], nr=r["nr"], cw_up=r["cw_up"], cw_replayed_up=r["cw_replayed_up"],
                 npz_path=r["npz_path"], npz_sha256=r["npz_sha256"],
                 S1=r["S1"], C2=r["C2"], total_ceil10=r["tot_d10"])
            for r in rows
        ],
    )
    print(json.dumps(summary, indent=1), flush=True)
    if out:
        p = out if os.path.isabs(out) else os.path.join(HERE, out)
        os.makedirs(os.path.dirname(p), exist_ok=True)
        json.dump(summary, open(p, "w"), indent=1)
    return summary


def main():
    if len(sys.argv) == 2 and sys.argv[1].lstrip().startswith("{"):
        kw = json.loads(sys.argv[1])
        verify(**kw)
        return
    ap = argparse.ArgumentParser(description="Verify 4*Sigma bridge cells, exact tiling, and .npz CW replay.")
    ap.add_argument("--pattern", default="records/thresh4_L512_*.json", help="Glob pattern of cell JSON records")
    ap.add_argument("--target-lo", default="79/20", help="Exact rational start (default 79/20)")
    ap.add_argument("--target-hi", default="9/2", help="Exact rational end (default 9/2)")
    ap.add_argument("--out", default="", help="Optional output summary JSON path")
    ap.add_argument("--expected-arb-sha", default=PINNED_ARBPREP_CACHE_SHA256, help="Expected 64-hex arbprep cache SHA-256")
    ap.add_argument("--replay-npz", action="store_true", help="Independently replay exact-Fraction CW from companion .npz")
    args = ap.parse_args()
    verify(
        pattern=args.pattern, target_lo=args.target_lo, target_hi=args.target_hi,
        out=args.out, expected_arb_sha=args.expected_arb_sha, replay_npz=args.replay_npz,
    )


if __name__ == "__main__":
    main()
