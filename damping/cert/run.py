#!/usr/bin/env python3
"""Driver for the interval kernel-majorant certificate ||M_Sigma|| < 1 (DESIGN.md).

Single machine (all columns, then the bound):
    nice -n 10 python3 run.py --k 3/2 --nlat 64 --nr 32 --nphi 512 --wsub 1 --N 16 --out OUT
Chunked (columns of the orbit lattice, independent processes / machines), then combine:
    python3 run.py ... --cols 0:16  --part OUT.p0.npz
    python3 run.py ... --cols 16:64 --part OUT.p1.npz
    python3 run.py ... --combine OUT.p0.npz OUT.p1.npz --out OUT
--jobs J runs J column chunks in parallel processes (each single-threaded) and combines them.
Outputs: OUT.json (record: parameters, source sha256, bound, diagnostics), OUT.npz (step majorants, D, cell edges).
"""
import argparse
import hashlib
import json
import math
import os
import sys
import time

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import numpy as np  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import kernel  # noqa: E402
import arbprep  # noqa: E402

CODE = ["ivl.py", "arbprep.py", "qeval.py", "kernel.py", "run.py"]


def sources():
    out = {f: hashlib.sha256(open(os.path.join(HERE, f), "rb").read()).hexdigest() for f in CODE}
    for p in arbprep.SOURCES + sorted({v[0] for v in arbprep.RECORDS.values()}):
        out[os.path.relpath(p, arbprep.ROOT)] = arbprep.sha(p)        # includes the trusted edge_sup records
    return out


def arb_fingerprint(meta):
    """sha256 of the Arb inputs: the array content hash (arbprep.content_hash) and every metadata entry except
    timings and cache names (corner constants, T0 record bound, R, M, surf/jmax indices, tables, Arb-layer sources)"""
    m = {k: v for k, v in meta.items() if k not in ("seconds", "cache_file", "cache_sha256")}
    return hashlib.sha256((meta["cache_sha256"] + json.dumps(m, sort_keys=True)).encode()).hexdigest()


def params(a):
    return dict(k=a.k, nlat=a.nlat, nr=a.nr, nphi=a.nphi, wsub=a.wsub, N=a.N, MT=a.MT, gap_tol=a.gap_tol,
                refine_depth=a.refine_depth, refine_gain=a.refine_gain, refine_gap=a.refine_gap, accum=a.accum)


def make_kernel(a):
    return kernel.Kernel(a.k, n_lat=a.nlat, nr=a.nr, nphi=a.nphi, wsub=a.wsub, N=a.N, MT=tuple(a.MT),
                         gap_tol=a.gap_tol, refine_depth=a.refine_depth, refine_gain=a.refine_gain,
                         refine_gap=a.refine_gap)


def run_cols(a, cols, part_path, K=None):
    t0 = time.time()
    src0 = sources()
    K = K or make_kernel(a)
    P = {k: np.zeros((a.nr, a.nr)) for k in ("Ma", "Mb", "Mc", "Mt")}
    P.update({k: np.zeros(a.nr) for k in ("da", "db", "dc", "dt")})
    nb = 0
    step = max(1, a.colstep)
    for (r0, r1) in cols:
        for c0 in range(r0, r1, step):
            cc = list(range(c0, min(c0 + step, r1)))
            out = K.run_columns(cc, accum=a.accum)
            for k in ("Ma", "Mb", "Mc", "Mt", "da", "db", "dc", "dt"):
                P[k] = kernel.up(P[k] + out[k])
            nb += out["nboxes"]
            K.log("part progress: columns up to %d done, %d boxes" % (cc[-1], nb))
    if sources() != src0:
        raise RuntimeError("source files changed during the run")
    meta = dict(params=params(a), cols=list(cols), sources=src0, arbprep=K.meta.get("cache_sha256"),
                arbprep_fp=arb_fingerprint(K.meta), T0=[K.T0_lo, K.T0_hi], stats=K.stats, nboxes=nb, seconds=round(time.time() - t0, 1))
    if part_path:
        np.savez(part_path, meta=json.dumps(meta), **P)
    return P, meta, K


def col_split(nlat, parts, step):
    """round-robin assignment of blocks of `step` columns to `parts` parts (balances the costly small-r_- columns)"""
    blocks = [[c, min(c + step, nlat)] for c in range(0, nlat, step)]
    out = [[] for _ in range(parts)]
    for i, b in enumerate(blocks):
        out[i % parts].append(b)
    return [o for o in out if o]


def _worker(args):
    a, cols, path = args
    run_cols(a, cols, path)
    return path


def combine(a, part_paths, K=None):
    parts, metas = [], []
    for p in part_paths:
        z = np.load(p, allow_pickle=False)
        metas.append(json.loads(str(z["meta"])))
        parts.append({k: z[k] for k in z.files if k != "meta"})
    # every part must have been made by THIS invocation's parameters, sources and Arb inputs (cross-model audit M1):
    # parameters and sources before the kernel is built, the Arb fingerprint of the kernel before finalize uses it
    live_p, live_s = params(a), sources()
    for p, m in zip(part_paths, metas):
        if m["params"] != live_p:
            raise ValueError("%s: part parameters %s differ from this invocation's %s" % (p, m["params"], live_p))
        if m["sources"] != live_s:
            raise ValueError("%s: part source sha256 differ from the current sources" % p)
    cov = np.zeros(a.nlat, int)
    for m in metas:
        for c0, c1 in m["cols"]:
            cov[c0:c1] += 1
    if not np.all(cov == 1):
        raise ValueError("columns not covered exactly once: %s" % cov.tolist())
    K = K or make_kernel(a)
    fp = arb_fingerprint(K.meta)
    for p, m in zip(part_paths, metas):
        if m["arbprep"] != K.meta["cache_sha256"] or m.get("arbprep_fp") != fp:
            raise ValueError("%s: part Arb inputs differ from this invocation's" % p)
    res, U = kernel.finalize(K, parts)
    stats = {}
    for m in metas:
        for k, v in m["stats"].items():
            if isinstance(v, list):
                stats[k] = [x + y for x, y in zip(stats.get(k, [0] * len(v)), v)]
            else:
                stats[k] = stats.get(k, 0) + v
    return res, U, metas, stats, K


def check_args(ap, a):
    """numerical preconditions of the certificate and of the driver (cross-model audit M2); exits via ap.error"""
    bad = ["--%s must be >= 1" % nm for nm in ("nlat", "nr", "nphi", "wsub", "colstep", "jobs", "machines", "procs")
           if getattr(a, nm) < 1]
    if a.nr >= 1 and a.nlat % a.nr:
        bad.append("--nlat must be a multiple of --nr")
    if a.N < 2:
        bad.append("--N must be >= 2 (tail bound)")
    if min(a.MT) < 1:
        bad.append("--MT phase counts must be >= 1")
    if a.refine_depth < 0:
        bad.append("--refine_depth must be >= 0")
    bad += ["--%s must be finite and >= 0" % nm for nm in ("gap_tol", "refine_gain", "refine_gap")
            if not (math.isfinite(getattr(a, nm)) and getattr(a, nm) >= 0)]
    if a.machine >= a.machines:
        bad.append("--machine must be < --machines")
    if bad:
        ap.error("; ".join(bad))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--k", default="3/2", choices=sorted(arbprep.RECORDS))
    ap.add_argument("--nlat", type=int, default=64)
    ap.add_argument("--nr", type=int, default=32)
    ap.add_argument("--nphi", type=int, default=512)
    ap.add_argument("--wsub", type=int, default=1)
    ap.add_argument("--N", type=int, default=16)
    ap.add_argument("--MT", type=int, nargs="+", default=[256, 2048, 16384])
    ap.add_argument("--gap_tol", type=float, default=0.05)
    ap.add_argument("--refine_depth", type=int, default=8)
    ap.add_argument("--refine_gain", type=float, default=0.9)
    ap.add_argument("--refine_gap", type=float, default=0.05)
    ap.add_argument("--accum", default="blas", choices=["blas", "ew"])
    ap.add_argument("--cols", default="")
    ap.add_argument("--colstep", type=int, default=4)
    ap.add_argument("--part", default="")
    ap.add_argument("--combine", nargs="*", default=None)
    ap.add_argument("--jobs", type=int, default=1)
    ap.add_argument("--out", default="")
    ap.add_argument("--machine", type=int, default=-1, help="multi-machine mode: index of this machine")
    ap.add_argument("--machines", type=int, default=1)
    ap.add_argument("--procs", type=int, default=8, help="processes per machine")
    ap.add_argument("--partdir", default="parts")
    a = ap.parse_args()
    check_args(ap, a)
    t0 = time.time()
    if a.machine >= 0:                              # run this machine's share of the parts, then exit
        splits = col_split(a.nlat, a.machines * a.procs, a.colstep)
        mine = [(i, s) for i, s in enumerate(splits) if i // a.procs == a.machine]
        os.makedirs(a.partdir, exist_ok=True)
        jobs = [(a, s, os.path.join(a.partdir, "part%03d.npz" % i)) for i, s in mine]
        from concurrent.futures import ProcessPoolExecutor
        with ProcessPoolExecutor(max_workers=a.procs) as ex:
            done = list(ex.map(_worker, jobs))
        print(json.dumps(dict(machine=a.machine, parts=done, seconds=round(time.time() - t0, 1))))
        return
    if a.cols:                                      # one part only: --cols 0:8,40:48 (ranges of lattice columns)
        rngs = [tuple(int(x) for x in r.split(":")) for r in a.cols.split(",")]
        if not all(len(r) == 2 and 0 <= r[0] < r[1] <= a.nlat for r in rngs):
            ap.error("--cols: ranges c0:c1 with 0 <= c0 < c1 <= nlat")
        _, meta, _ = run_cols(a, [list(r) for r in rngs], a.part or (a.out + ".part_%s.npz" % a.cols.replace(":", "-").replace(",", "_")))
        print(json.dumps(dict(part=a.part, cols=rngs, seconds=meta["seconds"], stats=meta["stats"])))
        return
    if a.combine is not None and len(a.combine):
        paths = a.combine
    else:
        paths = []
        jobs = [(a, rr, "%s.part%d.npz" % (a.out, i)) for i, rr in enumerate(col_split(a.nlat, max(1, a.jobs), a.colstep))]
        if a.jobs > 1:
            from concurrent.futures import ProcessPoolExecutor
            with ProcessPoolExecutor(max_workers=a.jobs) as ex:
                paths = list(ex.map(_worker, jobs))
        else:
            paths = [_worker(j) for j in jobs]
    res, U, metas, stats, K = combine(a, paths)
    rec = dict(params=params(a), sources=metas[0]["sources"], arbprep_cache_sha256=metas[0]["arbprep"],
               arbprep_fingerprint=metas[0]["arbprep_fp"], arbprep_meta={k: v for k, v in K.meta.items() if k not in ("sources",)},
               T0_lo=K.T0_lo, T0_hi=K.T0_hi, corner=dict(A=K.A_lo, iA=K.iA, iB0=K.iB0, c1=K.c1, c2p=K.c2p),
               parts=[dict(file=os.path.basename(p), cols=m["cols"], seconds=m["seconds"], nboxes=m["nboxes"]) for p, m in zip(paths, metas)],
               stats=stats, result=res, certified=bool(res["bound"] < 1),
               seconds_total=round(time.time() - t0, 1),
               note="bound >= ||M_Sigma|| (rigorous, DESIGN.md); G1-only (no use of Thm 1.3(b))")
    if a.out:
        with open(a.out + ".json", "w") as fh:
            json.dump(rec, fh, indent=1)
        np.savez(a.out + ".npz", **{k: v for k, v in U.items()})
    print(json.dumps(dict(bound=res["bound"], combined=res["bound_combined"], ab_plus_HS=res["bound_ab_plus_HSct"],
                          lam_ab=res["lam_ab"], HS_ct=res["HS_ct"], certified=rec["certified"],
                          seconds=rec["seconds_total"])))


if __name__ == "__main__":
    main()
