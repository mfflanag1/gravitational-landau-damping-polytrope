"""Native local ARM64 recertification driver for [34/5, 800] ([6.8 Sigma, 800 Sigma]) under cells_v3 (S9 + S10).

Reads the exact 980 strictly-disjoint certified intervals from damping/tail/cells_v2/records/cells_v2_verified.json
(zero bisections needed; every cell passes on pass 1!) and recertifies all 980 cells natively under cells_v3
sources (S9 v3 Lemma M pin + S10 fail-closed NaN / O2 >= 0 / zero-rounding guards) using the archived local
ARM64 L512/nr256 (`5f5efad0...`) and L1024/nr512 (`87d8e4bb...`) caches.

Shards:
  - L1024 : the 4 L1024/nr512 cells on [357/40, 183/20]
  - S0..S5: 6 balanced round-robin shards partitioning the 976 L512/nr256 cells (~163 cells each)
  - all   : all 980 cells
  - plan  : print shard summary
"""
import argparse
import glob
import json
import os
import sys
import time
from fractions import Fraction as Fr

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

import frozen_imports as FI  # noqa: E402
import trace_cell as tc  # noqa: E402
import trace_cell_z0 as tcz0  # noqa: E402

V2_VERIFIED = os.path.abspath(os.path.join(HERE, "..", "cells_v2", "records", "cells_v2_verified.json"))
OUT_DIR = os.path.join(HERE, "records", "cells")


def build_schedule():
    """Load the exact 980 strictly-disjoint cells covering [34/5, 800] from accepted cells_v2_verified.json."""
    v2 = json.load(open(V2_VERIFIED))
    sched = []
    for c in v2["cells"]:
        sched.append(dict(
            x_lo=Fr(c["x_lo"]),
            x_hi=Fr(c["x_hi"]),
            beta=Fr(c["beta"]),
            n_lat=int(c["n_lat"]),
            nr=int(c["nr"]),
            use_z0=bool(c.get("z0_runner", False) or c.get("used_z0", False)),
        ))
    sched.sort(key=lambda d: (d["x_lo"], d["x_hi"]))
    assert len(sched) == 980, "expected 980 cells, got %d" % len(sched)
    assert sched[0]["x_lo"] == Fr(34, 5)
    assert sched[-1]["x_hi"] == Fr(800)
    for i in range(1, len(sched)):
        assert sched[i - 1]["x_hi"] == sched[i]["x_lo"], (
            "non-exact join at %d: %s != %s" % (i, sched[i - 1]["x_hi"], sched[i]["x_lo"])
        )
    return sched


def cell_filename(x_lo, x_hi):
    xl_s = str(Fr(x_lo)).replace("/", "_")
    xh_s = str(Fr(x_hi)).replace("/", "_")
    return os.path.join(OUT_DIR, "cell_%s_to_%s.json" % (xl_s, xh_s))


def save_atomic(path, obj):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    tmp = path + ".tmp%d" % os.getpid()
    with open(tmp, "w") as f:
        json.dump(obj, f, indent=1)
    os.replace(tmp, path)


def scan_existing_cells(srcs_std, srcs_z0):
    """Scan OUT_DIR for valid certified leaves matching current cells_v3 sources."""
    done = set()
    if not os.path.isdir(OUT_DIR):
        return done
    for p in glob.glob(os.path.join(OUT_DIR, "cell_*.json")):
        try:
            rec = json.load(open(p))
        except Exception:
            continue
        if not rec.get("certified") or rec.get("failures"):
            continue
        if any(int(r.get("fail_boxes", 0)) != 0 for r in rec.get("per_n", [])):
            continue
        srcs = rec.get("sources", {})
        if srcs != srcs_std and srcs != srcs_z0:
            continue
        done.add((Fr(rec["x_lo"]), Fr(rec["x_hi"])))
    return done


def stamp_record(rec, ctx, srcs):
    rec.update(
        lattice=dict(n_lat=ctx.meta["n_lat"], nr=ctx.meta["nr"], lev=ctx.meta["lev"]),
        cellbox=ctx.meta["cache_file"],
        cellbox_content_sha256=ctx.meta["content_sha256"],
        sources=srcs,
        arbprep_cache=ctx.K.meta["cache_file"],
        arbprep_cache_sha256=ctx.K.meta["cache_sha256"],
    )
    return rec


def certify_cell(ctx, c, srcs_std, srcs_z0):
    x_lo, x_hi, beta, use_z0 = c["x_lo"], c["x_hi"], c["beta"], c["use_z0"]
    if use_z0:
        rec, _ = tcz0.run_cell_z0(ctx, x_lo, x_hi, beta, verbose=False)
        srcs = srcs_z0
    else:
        rec, _ = tc.run_cell(ctx, x_lo, x_hi, beta, verbose=False)
        srcs = srcs_std
    ok = (
        bool(rec.get("certified"))
        and not rec.get("failures")
        and all(int(r.get("fail_boxes", 0)) == 0 for r in rec.get("per_n", []))
    )
    if not ok:
        raise RuntimeError(
            "Cell [%s, %s] beta=%s failed to certify on pass 1! lhs=%s fail=%s"
            % (x_lo, x_hi, beta, rec.get("criterion_lhs_ceil10"), rec.get("failures"))
        )
    stamp_record(rec, ctx, srcs)
    save_atomic(cell_filename(x_lo, x_hi), rec)
    return rec


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--shard", choices=["S0", "S1", "S2", "S3", "S4", "S5", "L1024", "all", "plan"], required=True)
    args = ap.parse_args()

    sched = build_schedule()
    l512_all = [c for c in sched if c["n_lat"] == 512]
    l1024_all = [c for c in sched if c["n_lat"] == 1024]
    s_shards = {"S%d" % k: [c for i, c in enumerate(l512_all) if i % 6 == k] for k in range(6)}
    assert sum(len(v) for v in s_shards.values()) + len(l1024_all) == 980

    if args.shard == "plan":
        print(json.dumps(dict(
            total=len(sched),
            l512=len(l512_all),
            l1024=len(l1024_all),
            z0=sum(1 for c in sched if c["use_z0"]),
            shards={k: len(v) for k, v in s_shards.items()},
        ), indent=2))
        return

    shard_map = dict(L1024=l1024_all, all=sched, **s_shards)
    tasks = shard_map[args.shard]
    srcs_std = FI.sources(tc.CODE)
    srcs_z0 = FI.sources(tcz0.CODE_Z0)
    existing = scan_existing_cells(srcs_std, srcs_z0)
    print("Shard %s: %d tasks (%d already certified on disk)" % (args.shard, len(tasks), len(existing)), flush=True)

    t0 = time.time()
    n_done = 0
    n_skipped = 0
    for lat in (512, 1024):
        sub = [c for c in tasks if c["n_lat"] == lat]
        if not sub:
            continue
        todo = [c for c in sub if (c["x_lo"], c["x_hi"]) not in existing]
        n_skipped += len(sub) - len(todo)
        if not todo:
            print("Shard %s L%d: all %d tasks already certified on disk." % (args.shard, lat, len(sub)), flush=True)
            continue
        nr = 512 if lat == 1024 else 256
        ctx = tc.Ctx(lat, nr, 1)
        print(
            "Shard %s loaded L%d/nr%d (content_sha=%s, %d todo / %d total)"
            % (args.shard, lat, nr, ctx.meta["content_sha256"][:16], len(todo), len(sub)),
            flush=True,
        )
        for i, c in enumerate(todo):
            rec = certify_cell(ctx, c, srcs_std, srcs_z0)
            n_done += 1
            if (i + 1) % 20 == 0 or lat == 1024 or c["use_z0"] or (i + 1) == len(todo):
                print(
                    "[Shard %s L%d %d/%d] [%s, %s] lhs=%s elapsed=%.0fs"
                    % (args.shard, lat, i + 1, len(todo), c["x_lo"], c["x_hi"], rec["criterion_lhs_ceil10"], time.time() - t0),
                    flush=True,
                )
        del ctx

    print(
        "SHARD %s COMPLETE: done=%d skipped=%d total_elapsed=%.1fs"
        % (args.shard, n_done, n_skipped, time.time() - t0),
        flush=True,
    )


if __name__ == "__main__":
    try:
        os.nice(10)
    except OSError:
        pass
    main()
