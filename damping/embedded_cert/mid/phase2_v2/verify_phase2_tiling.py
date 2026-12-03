"""Independent exact-Fraction tiling, provenance, and .npz CW replay verifier for Phase 2 v2 cells.

Verifies any collection of Phase 2 v2 finite-cell JSON records produced by `phase2_v2/one_lambda_cell.py`:
  1. Exact 64-hex SHA-256 provenance of all 6 pinned source files (`phase2_v2/one_lambda_cell.py`,
     `phase2_v2/nc_strip.py`, and all 4 reviewed Step-1 v4 modules `ivl.py`, `arbprep.py`, `qeval.py`,
     `kernel.py`) AND exact pinned `arbprep_cache_sha256` (`7d7f04a2...`, enforced by default);
  2. Internal subcell tiling, cross-mode endpoint alignment, non-negativity, and exact-Fraction checks:
       * mode_subcells[n] tiles [Fr(x_lo), Fr(x_hi)] contiguously with zero gaps;
       * combined_subcells tiles [Fr(x_lo), Fr(x_hi)] contiguously with exact per-subcell endpoint match;
       * exact sum of mode strip bounds <= S_strip_sum_up <= sup_S_strip_total;
       * exact total = max(Fr(exact_cw_op_all), Fr(cw_op_all)) + exact_sup_strip < 1;
       * stored total_float_up >= exact total and stored total_decimal_up_1e10 >= exact total and < 1;
  3. Independent exact-Fraction Collatz-Wielandt replay directly from companion `.npz` files
     (Claude S4: when `--replay-npz` is passed, FAILS CLOSED if ANY cell lacks `npz_path`/`npz_sha256`,
     verifies `npz_sha256`, non-negativity, `U_K_sum >= sum_n U_Kn`, and `replayed_cw + exact_sup_strip < 1`);
  4. Exact-Fraction contiguous minimal tiling covering `[x_start, x_end]` with zero gaps!
"""
import argparse
import glob
import json
import os
import sys
from fractions import Fraction as Fr

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

import numpy as np  # noqa: E402
import one_lambda_cell as olc  # noqa: E402
from ivl import up  # noqa: E402
from nc_strip import ROOT, sha  # noqa: E402

# Pinned arbprep_3_2_cc7ca1c912dfd09e.npz content hash (verified in Step-1 v4 & Gate-3)
PINNED_ARBPREP_CACHE_SHA256 = "7d7f04a27a5f82c206b47a59e0e74d70a509a45d1ce2e68929fe3f3f31139663"


def verify_single_cell(rec, live_sources, expected_arb_sha=PINNED_ARBPREP_CACHE_SHA256, replay_npz=False):
    """Verify all exact-Fraction invariants and provenance on a single Phase 2 v2 cell record."""
    errors = []
    if not (isinstance(expected_arb_sha, str) and len(expected_arb_sha) == 64):
        errors.append("invalid expected_arb_sha configuration")
    xl, xh = Fr(rec["x_lo"]), Fr(rec["x_hi"])
    params = rec.get("params", {})
    n_res = int(params.get("n_res", 0))
    if n_res not in (1, 2):
        errors.append("invalid n_res=%r" % (n_res,))
    if not (xl > n_res ** 2 and xl <= xh and xh < (n_res + 1) ** 2):
        errors.append("interval [%s, %s] outside ]%d, %d[" % (xl, xh, n_res ** 2, (n_res + 1) ** 2))
    if Fr(rec["eta_lo"]) != xl - 1 or Fr(rec["eta_hi"]) != xh - 1:
        errors.append("eta_lo/eta_hi inconsistent with x_lo/x_hi")
    if not (rec.get("certified") is True and rec.get("below_one") is True):
        errors.append("cell not marked certified=True and below_one=True")

    # Source & Arb cache provenance (always enforced)
    srcs = rec.get("sources", {})
    for k, v in live_sources.items():
        if srcs.get(k) != v:
            errors.append("source hash mismatch for %s: record=%s live=%s" % (k, srcs.get(k), v))
    if rec.get("arbprep_cache_sha256") != expected_arb_sha:
        errors.append("arbprep_cache_sha256 mismatch: record=%s expected=%s" % (
            rec.get("arbprep_cache_sha256"), expected_arb_sha
        ))

    # Per-mode subcell tiling & strip bounds
    mode_rows = rec.get("mode_subcells", {})
    modes_meta = rec.get("modes", {})
    n_sub = None
    for n in range(1, n_res + 1):
        mk = "n%d" % n
        rows = mode_rows.get(mk, [])
        if not rows:
            errors.append("missing mode_subcells[%s]" % mk)
            continue
        if n_sub is None:
            n_sub = len(rows)
        elif len(rows) != n_sub:
            errors.append("mode %s subcell count %d != %d" % (mk, len(rows), n_sub))
        if Fr(rows[0]["x_lo"]) != xl or Fr(rows[-1]["x_hi"]) != xh:
            errors.append("mode %s subcells do not match endpoints [%s, %s]" % (mk, xl, xh))
        for j, r in enumerate(rows):
            a, b = Fr(r["x_lo"]), Fr(r["x_hi"])
            if xl < xh and not (a < b):
                errors.append("mode %s subcell %d non-positive width" % (mk, j))
            if j > 0 and Fr(rows[j - 1]["x_hi"]) != a:
                errors.append("mode %s gap between subcell %d and %d" % (mk, j - 1, j))
            f_q, s_q_th, s_q_tot = Fr(r["F_sub"]), Fr(r["S_thin"]), Fr(r["S_strip"])
            if f_q < 0 or s_q_th < 0 or s_q_tot < 0:
                errors.append("mode %s subcell %d negative strip entry" % (mk, j))
            if s_q_tot < f_q + s_q_th:
                errors.append("mode %s subcell %d S_strip < F_sub + S_thin" % (mk, j))
        sup_m = max(Fr(r["S_strip"]) for r in rows)
        if Fr(modes_meta[mk]["sup_S_strip"]) < sup_m:
            errors.append("mode %s sup_S_strip below subcell max" % mk)

    # Combined subcells, cross-mode endpoint alignment, & exact total strip supremum
    comb = rec.get("combined_subcells", [])
    if n_sub is not None and len(comb) != n_sub:
        errors.append("combined_subcells length %d != %d" % (len(comb), n_sub))
    exact_sup_strip = Fr(0)
    if comb:
        if Fr(comb[0]["x_lo"]) != xl or Fr(comb[-1]["x_hi"]) != xh:
            errors.append("combined_subcells endpoints mismatch")
        for j, c in enumerate(comb):
            c_xl, c_xh = Fr(c["x_lo"]), Fr(c["x_hi"])
            if j > 0 and Fr(comb[j - 1]["x_hi"]) != c_xl:
                errors.append("combined_subcells gap at %d" % j)
            s_q = Fr(0)
            for n in range(1, n_res + 1):
                mk = "n%d" % n
                mr = mode_rows[mk][j]
                if Fr(mr["x_lo"]) != c_xl or Fr(mr["x_hi"]) != c_xh:
                    errors.append("combined_subcells[%d] interval [%s,%s] misaligned with mode %s [%s,%s]" % (
                        j, c_xl, c_xh, mk, mr["x_lo"], mr["x_hi"]
                    ))
                rv = Fr(mr["S_strip"])
                if Fr(c["S_strip_by_mode"][mk]) != rv:
                    errors.append("combined_subcells[%d] mismatch with mode %s" % (j, mk))
                s_q += rv
            if Fr(c["S_strip_sum_up"]) < s_q:
                errors.append("combined_subcells[%d] S_strip_sum_up < exact sum" % j)
            if s_q > exact_sup_strip:
                exact_sup_strip = s_q

    if Fr(rec["sup_S_strip_total"]) < exact_sup_strip:
        errors.append("sup_S_strip_total < exact_sup_strip")

    cw_op_q = Fr(rec["cw_op_all"])
    exact_cw_q = Fr(rec["exact_cw_op_all"])
    if cw_op_q < 0 or exact_cw_q < 0:
        errors.append("negative CW bound")
    tot_exact = max(cw_op_q, exact_cw_q) + exact_sup_strip
    tot_fl = Fr(rec["total_float_up"])
    tot_d10 = Fr(rec["total_decimal_up_1e10"])
    if tot_fl < tot_exact:
        errors.append("total_float_up < exact total")
    if tot_d10 < tot_exact:
        errors.append("total_decimal_up_1e10 < exact total")
    if not (tot_exact < 1 and tot_fl < 1 and tot_d10 < 1):
        errors.append("total >= 1 (exact=%f)" % float(tot_exact))

    # Independent .npz exact-Fraction CW replay (S4: fail closed if requested and missing!)
    replayed_cw = None
    replayed_total_ceil10 = None
    if replay_npz:
        if not rec.get("npz_path"):
            errors.append("replay_npz requested but record lacks npz_path")
        else:
            npz_abs = os.path.join(ROOT, rec["npz_path"])
            if not os.path.exists(npz_abs):
                errors.append("missing companion npz %s" % rec["npz_path"])
            else:
                if not rec.get("npz_sha256"):
                    errors.append("missing npz_sha256 for %s" % rec["npz_path"])
                elif sha(npz_abs) != rec["npz_sha256"]:
                    errors.append("npz_sha256 mismatch on %s" % rec["npz_path"])
                z = np.load(npz_abs, allow_pickle=False)
                for req_k in ("U_R1", "U_Rc", "U_K_sum", "D") + tuple("U_K%d" % n for n in range(1, n_res + 1)):
                    if req_k not in z:
                        errors.append("missing array %s in %s" % (req_k, rec["npz_path"]))
                    elif not (np.all(np.isfinite(z[req_k])) and np.all(z[req_k] >= 0.0)):
                        errors.append("non-finite or negative array %s in %s" % (req_k, rec["npz_path"]))
                if not errors:
                    uk_chk = np.zeros_like(z["U_R1"])
                    for n in range(1, n_res + 1):
                        uk_chk = up(uk_chk + z["U_K%d" % n])
                    if not np.all(z["U_K_sum"] >= uk_chk):
                        errors.append("U_K_sum < directed sum of U_Kn in %s" % rec["npz_path"])
                    U_all = up(up(z["U_R1"] + z["U_Rc"]) + z["U_K_sum"])
                    D = z["D"]
                    A_all = up(up(D[:, None] * U_all) * D[None, :])
                    cw_r_q, cw_r_fl = olc.exact_cw_from_matrix(A_all)
                    replayed_cw = cw_r_fl
                    replayed_tot_q = cw_r_q + exact_sup_strip
                    replayed_total_ceil10 = olc.ceil_dec10(replayed_tot_q)
                    if not (replayed_tot_q < 1):
                        errors.append("replayed exact-Fr CW + strip >= 1 (%f)" % float(replayed_tot_q))
                    if cw_r_q > cw_op_q + Fr(1, 10 ** 10):
                        errors.append("replayed exact-Fr CW exceeds stored cw_op_all by > 1e-10")

    return dict(
        ok=(len(errors) == 0), errors=errors, x_lo=str(xl), x_hi=str(xh),
        n_res=n_res, exact_total_ceil10=olc.ceil_dec10(tot_exact),
        exact_margin=float(1 - tot_exact), exact_total_q=tot_exact,
        replayed_cw=replayed_cw, replayed_total_ceil10=replayed_total_ceil10,
    )


def select_minimal_cover(items, x_start, x_end):
    """Greedy exact-Fraction minimal contiguous cover of [x_start, x_end]."""
    xs, xe = Fr(x_start), Fr(x_end)
    parsed = [(Fr(rec["x_lo"]), Fr(rec["x_hi"]), path, rec, vres) for path, rec, vres in items]
    parsed.sort(key=lambda t: (t[0], -t[1], t[2]))
    chosen = []
    cur = xs
    while cur < xe:
        cands = [t for t in parsed if t[0] <= cur and t[1] > cur]
        if not cands:
            raise ValueError("GAP in Phase 2 cover at exact rational x = %s (%f)!" % (cur, float(cur)))
        best = max(cands, key=lambda t: (t[0] == cur, t[1]))
        chosen.append(best)
        cur = best[1]
    return chosen


def main():
    ap = argparse.ArgumentParser(description="Verify Phase 2 v2 cell records and exact-Fraction interval tiling.")
    ap.add_argument("--x-start", required=True, help="Exact rational start of target interval (e.g. 5/4)")
    ap.add_argument("--x-end", required=True, help="Exact rational end of target interval (e.g. 79/20)")
    ap.add_argument(
        "--expected-arb-sha", default=PINNED_ARBPREP_CACHE_SHA256,
        help="Expected 64-hex arbprep_cache_sha256 (default: pinned k=3/2 Arb cache hash)",
    )
    ap.add_argument("--replay-npz", action="store_true", help="Replay exact-Fraction CW from companion .npz files (fails closed if missing)")
    ap.add_argument("--out", default="", help="Optional output summary JSON path")
    ap.add_argument("patterns", nargs="+", help="Cell JSON files or glob patterns")
    args = ap.parse_args()

    paths = []
    for pat in args.patterns:
        m = sorted(glob.glob(pat))
        paths.extend(m if m else ([pat] if os.path.exists(pat) else []))
    paths = sorted(set(os.path.abspath(p) for p in paths))
    if not paths:
        raise SystemExit("No cell JSON files matched!")

    live_sources = olc._source_hashes()
    valid_items = []
    rejected = []
    for p in paths:
        rec = json.load(open(p))
        vres = verify_single_cell(
            rec, live_sources, expected_arb_sha=args.expected_arb_sha, replay_npz=args.replay_npz
        )
        if vres["ok"]:
            valid_items.append((os.path.relpath(p, ROOT), rec, vres))
        else:
            rejected.append(dict(path=os.path.relpath(p, ROOT), errors=vres["errors"]))

    if rejected:
        print("WARNING: %d rejected records:" % len(rejected), file=sys.stderr)
        for r in rejected[:10]:
            print("  ", r, file=sys.stderr)

    chosen = select_minimal_cover(valid_items, args.x_start, args.x_end)
    replayed_cnt = sum(1 for t in chosen if t[4]["replayed_cw"] is not None)
    if args.replay_npz and replayed_cnt != len(chosen):
        raise SystemExit("ERROR: replay_npz requested but only %d/%d cells replayed" % (replayed_cnt, len(chosen)))
    worst_q = max(t[4]["exact_total_q"] for t in chosen)
    worst_rec = max(chosen, key=lambda t: t[4]["exact_total_q"])
    summary = dict(
        ok=True,
        x_start=str(Fr(args.x_start)), x_end=str(Fr(args.x_end)),
        expected_arbprep_cache_sha256=args.expected_arb_sha,
        candidate_files=len(paths), valid_candidates=len(valid_items), rejected_candidates=len(rejected),
        chosen_cells=len(chosen),
        replay_npz=args.replay_npz,
        npz_replayed_count=replayed_cnt,
        worst_total_decimal_up_1e10=olc.ceil_dec10(worst_q),
        worst_cell=[str(worst_rec[0]), str(worst_rec[1]), worst_rec[2]],
        min_exact_margin=float(1 - worst_q),
        provenance_sources=live_sources,
        cells=[
            dict(
                x_lo=str(xl), x_hi=str(xh), n_res=vres["n_res"],
                n_lat=rec["params"]["n_lat"], nr=rec["params"]["nr"],
                total_decimal_up_1e10=vres["exact_total_ceil10"],
                margin=vres["exact_margin"],
                replayed_cw=vres["replayed_cw"],
                replayed_total_decimal_up_1e10=vres["replayed_total_ceil10"],
                npz_path=rec.get("npz_path"),
                npz_sha256=rec.get("npz_sha256"),
                path=relp,
            )
            for xl, xh, relp, rec, vres in chosen
        ],
    )
    print(json.dumps({k: summary[k] for k in (
        "ok", "x_start", "x_end", "chosen_cells", "rejected_candidates",
        "npz_replayed_count", "worst_total_decimal_up_1e10", "worst_cell", "min_exact_margin",
    )}, indent=1))
    if args.out:
        out_p = args.out if os.path.isabs(args.out) else os.path.join(HERE, args.out)
        os.makedirs(os.path.dirname(out_p), exist_ok=True)
        json.dump(summary, open(out_p, "w"), indent=1)


if __name__ == "__main__":
    main()
