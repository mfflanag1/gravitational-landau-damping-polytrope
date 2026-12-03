"""Production Phase 2 v2 finite-cell sweep runner with shared R1 cache, per-cell specs, and save_npz=True.

Supports:
  1. Explicit per-cell spec list (`cells` of dicts `{"x_lo", "x_hi", "strip_refine", "w_over_T0",
     "w_fine_over_T0", "ncell"}` or 2-tuples `[x_lo, x_hi]`): builds/loads the verified R1 cache once
     in the parent process, then forks `procs` workers (copy-on-write shared R1 cache) to certify cells.
  2. Adaptive bisection mode (`adaptive=true`): sweeps `[x_start, x_end]` starting at exact rational width
     `dx_init`, halving any uncertified cell down to `dx_min` until every sub-interval certifies `< 1`.
"""
import json
import multiprocessing as mp
import os
import sys
import time
from fractions import Fraction as Fr

sys.dont_write_bytecode = True
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ.setdefault(_v, "1")

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

import one_lambda_cell as olc  # noqa: E402
from nc_strip import log, sha  # noqa: E402

_G = {}


def _fmt_frac_tag(q):
    q = Fr(q)
    return "%d" % q.numerator if q.denominator == 1 else "%d_%d" % (q.numerator, q.denominator)


def cell_filename(out_dir, n_res, x_lo, x_hi):
    return os.path.join(out_dir, "cell_n%d_%s_to_%s.json" % (n_res, _fmt_frac_tag(x_lo), _fmt_frac_tag(x_hi)))


def _is_valid_cached_cell(path, expected_sources, expected_r1_sha, expected_arb_sha, x_lo, x_hi, n_res, need_npz=True):
    if not os.path.exists(path):
        return None
    try:
        rec = json.load(open(path))
    except Exception:
        return None
    if not (rec.get("certified") and rec.get("below_one")):
        return None
    if Fr(rec["x_lo"]) != Fr(x_lo) or Fr(rec["x_hi"]) != Fr(x_hi):
        return None
    if rec.get("params", {}).get("n_res") != n_res:
        return None
    if rec.get("sources") != expected_sources:
        return None
    if rec.get("arbprep_cache_sha256") != expected_arb_sha:
        return None
    if expected_r1_sha and rec.get("r1_cache_content_sha256") != expected_r1_sha:
        return None
    if need_npz:
        npz_p = path[:-5] + ".npz" if path.endswith(".json") else path + ".npz"
        if not (rec.get("npz_path") and rec.get("npz_sha256") and os.path.exists(npz_p)):
            return None
        if sha(npz_p) != rec.get("npz_sha256"):
            return None
    return rec


def _unpack_task(task, cfg):
    if isinstance(task, dict):
        xl_s = str(Fr(task["x_lo"]))
        xh_s = str(Fr(task["x_hi"]))
        w_over_T0 = task.get("w_over_T0", cfg["w_over_T0"])
        w_fine_over_T0 = task.get("w_fine_over_T0", cfg["w_fine_over_T0"])
        strip_refine = task.get("strip_refine", cfg["strip_refine"])
        ncell = int(task.get("ncell", cfg["ncell"]))
    else:
        xl_s, xh_s = str(Fr(task[0])), str(Fr(task[1]))
        w_over_T0 = cfg["w_over_T0"]
        w_fine_over_T0 = cfg["w_fine_over_T0"]
        strip_refine = cfg["strip_refine"]
        ncell = int(cfg["ncell"])
    return xl_s, xh_s, w_over_T0, w_fine_over_T0, strip_refine, ncell


def _worker_certify(task):
    eng = _G["eng"]
    cfg = _G["cfg"]
    xl_s, xh_s, w_over_T0, w_fine_over_T0, strip_refine, ncell = _unpack_task(task, cfg)
    out_dir = cfg["out_dir"]
    p = cell_filename(out_dir, eng.n_res, xl_s, xh_s)
    cached = _is_valid_cached_cell(
        p, _G["sources"], eng.r1_cache_content_sha256, eng.K.meta["cache_sha256"],
        xl_s, xh_s, eng.n_res, need_npz=cfg["save_npz"],
    )
    if cached is not None:
        log("SKIP (cached OK) [%s, %s] total=%s" % (xl_s, xh_s, cached["total_decimal_up_1e10"]))
        return dict(
            x_lo=xl_s, x_hi=xh_s, certified=True, total_decimal_up_1e10=cached["total_decimal_up_1e10"],
            margin=cached["margin"], path=os.path.relpath(p, HERE), skipped=True,
            npz_sha256=cached.get("npz_sha256"),
        )
    rec = eng.certify_cell(
        x_lo=xl_s, x_hi=xh_s,
        w_over_T0=w_over_T0,
        w_fine_over_T0=w_fine_over_T0,
        strip_refine=strip_refine,
        ncell=ncell,
        save_npz=cfg["save_npz"],
        out_path=p,
    )
    log("CELL [%s, %s] (%.4f..%.4f): cw=%.4f strip=%.4f total=%s (%s) npz=%s  %.1fs" % (
        xl_s, xh_s, float(Fr(xl_s)), float(Fr(xh_s)),
        rec["cw_op_all"], rec["sup_S_strip_total"], rec["total_decimal_up_1e10"],
        "OK < 1" if rec["certified"] else "FAIL >= 1",
        (rec.get("npz_sha256") or "none")[:12],
        rec["cell_seconds"],
    ))
    return dict(
        x_lo=xl_s, x_hi=xh_s, certified=rec["certified"],
        cw_op_all=rec["cw_op_all"], exact_cw_op_all=rec["exact_cw_op_all"],
        sup_S_strip_total=rec["sup_S_strip_total"],
        total_decimal_up_1e10=rec["total_decimal_up_1e10"],
        margin=rec["margin"], cell_seconds=rec["cell_seconds"],
        path=os.path.relpath(p, HERE), skipped=False,
        npz_sha256=rec.get("npz_sha256"),
    )


def _worker_adaptive_interval(task):
    """Adaptively tile [a, b] using exact-Fraction bisection down to dx_min."""
    eng = _G["eng"]
    cfg = _G["cfg"]
    a_s, b_s, w_over_T0, w_fine_over_T0, strip_refine, ncell = _unpack_task(task, cfg)
    dx_min = Fr(cfg["dx_min"])
    stack = [(Fr(a_s), Fr(b_s))]
    done = []
    failed = []
    while stack:
        xl, xh = stack.pop()
        sub_task = dict(
            x_lo=str(xl), x_hi=str(xh),
            w_over_T0=w_over_T0, w_fine_over_T0=w_fine_over_T0,
            strip_refine=strip_refine, ncell=ncell,
        )
        res = _worker_certify(sub_task)
        if res["certified"]:
            done.append(res)
        else:
            width = xh - xl
            if width / 2 < dx_min:
                log("UNRESOLVED [%s, %s]: width/2 < dx_min=%s" % (xl, xh, dx_min))
                failed.append(res)
            else:
                fail_p = cell_filename(cfg["out_dir"], eng.n_res, str(xl), str(xh))
                if os.path.exists(fail_p):
                    fail_dir = os.path.join(cfg["out_dir"], "bisected_parents")
                    os.makedirs(fail_dir, exist_ok=True)
                    os.replace(fail_p, os.path.join(fail_dir, os.path.basename(fail_p)))
                    npz_p = fail_p[:-5] + ".npz"
                    if os.path.exists(npz_p):
                        os.replace(npz_p, os.path.join(fail_dir, os.path.basename(npz_p)))
                xm = (xl + xh) / 2
                log("BISECT [%s, %s] -> [%s, %s] + [%s, %s]" % (xl, xh, xl, xm, xm, xh))
                stack.append((xm, xh))
                stack.append((xl, xm))
    return dict(done=done, failed=failed)


def build_initial_cells(x_start, x_end, dx_init, explicit_cells=None):
    if explicit_cells:
        out = []
        for item in explicit_cells:
            if isinstance(item, dict):
                d = dict(item)
                d["x_lo"] = str(Fr(d["x_lo"]))
                d["x_hi"] = str(Fr(d["x_hi"]))
                out.append(d)
            else:
                out.append((str(Fr(item[0])), str(Fr(item[1]))))
        return out
    xs, xe, dx = Fr(x_start), Fr(x_end), Fr(dx_init)
    if not (xs < xe and dx > 0):
        raise ValueError("need x_start < x_end and dx_init > 0")
    cells = []
    cur = xs
    while cur < xe:
        nxt = min(cur + dx, xe)
        cells.append((str(cur), str(nxt)))
        cur = nxt
    return cells


def run_sweep(cfg):
    t0 = time.time()
    n_res = int(cfg.get("n_res", 1))
    n_lat = int(cfg.get("n_lat", 256))
    nr = int(cfg.get("nr", 128))
    N = int(cfg.get("N", 16))
    procs = int(cfg.get("procs", 1))
    adaptive = bool(cfg.get("adaptive", False))
    out_dir = cfg.get("out_dir", "records/sweep_n%d_L%d" % (n_res, n_lat))
    if not os.path.isabs(out_dir):
        out_dir = os.path.join(HERE, out_dir)
    os.makedirs(out_dir, exist_ok=True)
    cache_dir = cfg.get("cache_dir", "cache")

    eng = olc.Phase2Engine(n_res=n_res, n_lat=n_lat, nr=nr, N=N, cache_dir=cache_dir)
    eng.prepare_base(force_rebuild=bool(cfg.get("force_rebuild", False)))

    run_cfg = dict(
        out_dir=out_dir,
        w_over_T0=cfg.get("w_over_T0", "1/400"),
        w_fine_over_T0=cfg.get("w_fine_over_T0", "1/3200"),
        strip_refine=cfg.get("strip_refine", 4),
        ncell=int(cfg.get("ncell", 16)),
        save_npz=bool(cfg.get("save_npz", True)),
        dx_min=str(Fr(cfg.get("dx_min", "1/200"))),
    )
    tasks = build_initial_cells(
        cfg.get("x_start", "5/4"), cfg.get("x_end", "133/100"),
        cfg.get("dx_init", "1/25"), cfg.get("cells"),
    )
    _G["eng"] = eng
    _G["cfg"] = run_cfg
    _G["sources"] = olc._source_hashes()

    fn = _worker_adaptive_interval if adaptive else _worker_certify
    if procs > 1 and len(tasks) > 1:
        with mp.get_context("fork").Pool(min(procs, len(tasks))) as pool:
            raw = pool.map(fn, tasks, chunksize=1)
    else:
        raw = [fn(t) for t in tasks]

    if adaptive:
        done = [item for r in raw for item in r["done"]]
        failed = [item for r in raw for item in r["failed"]]
    else:
        done = [r for r in raw if r["certified"]]
        failed = [r for r in raw if not r["certified"]]

    done.sort(key=lambda r: (Fr(r["x_lo"]), Fr(r["x_hi"])))
    summary = dict(
        n_res=n_res, n_lat=n_lat, nr=nr, N=N, procs=procs, adaptive=adaptive,
        save_npz=run_cfg["save_npz"],
        shard_tag=cfg.get("shard_tag", ""),
        x_start=cfg.get("x_start"), x_end=cfg.get("x_end"),
        r1_cache_content_sha256=eng.r1_cache_content_sha256,
        arbprep_cache_sha256=eng.K.meta["cache_sha256"],
        certified_count=len(done), failed_count=len(failed),
        worst_total_decimal_up_1e10=max((r["total_decimal_up_1e10"] for r in done), default=None),
        min_margin=min((r["margin"] for r in done), default=None),
        cells=done, failed=failed,
        total_seconds=round(time.time() - t0, 1),
    )
    tag = cfg.get("shard_tag", "")
    sum_name = "shard_summary_%s.json" % tag if tag else "shard_summary.json"
    sum_path = os.path.join(out_dir, sum_name)
    json.dump(summary, open(sum_path, "w"), indent=1)
    return summary


def main():
    cfg = json.loads(sys.argv[1]) if len(sys.argv) > 1 else {}
    summary = run_sweep(cfg)
    print(json.dumps({k: summary[k] for k in (
        "n_res", "n_lat", "nr", "shard_tag", "save_npz", "certified_count", "failed_count",
        "worst_total_decimal_up_1e10", "min_margin", "total_seconds",
    )}, indent=1), flush=True)
    if summary["failed_count"] > 0:
        sys.exit(2)


if __name__ == "__main__":
    main()
