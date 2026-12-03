"""Production local sweep certifying the entire 4*Sigma mode-2 threshold bridge [79/20, 9/2] = [3.95*Sigma, 4.50*Sigma] (v2).

Builds/caches lambda-independent boxes_all() + R1(n_res=1) ONCE on L512/nr256, certifies all 6 exact-rational cells
with save_npz=True (1 Regime-A left cell covering [79/20, 4] including exact 4*Sigma, and 5 Regime-B right cells
covering ]4, 9/2]), and runs exact-Fraction strict-disjoint tiling + provenance + .npz CW replay verification
via verify_thresh4_tiling.py --replay-npz.

Supports optional {"tags": ["c1_3p95_4p00", ...]} or {"build_cache_only": true} for parallel wave execution
(at most 3 concurrent nice -n 10 processes).
"""
import json
import os
import sys
import time

sys.dont_write_bytecode = True
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ.setdefault(_v, "1")

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

import thresh4_cert  # noqa: E402
import verify_thresh4_tiling  # noqa: E402


DEFAULT_CELLS = [
    dict(
        tag="c1_3p95_4p00", regime="left", lam_lo="79/20", lam_hi="4",
        ncell=24, w1_over_T0="1/400", w1_fine_over_T0="1/3200", k1=4,
    ),
    dict(
        tag="c2_4p00_4p08", regime="right", lam_lo="4", lam_hi="102/25",
        ncell=32, w1_over_T0="1/400", w1_fine_over_T0="1/3200", k1=4,
        xi2="19/20", zeta2="1/40", w2_over_T0="1/400", k2=2,
    ),
    dict(
        tag="c3_4p08_4p20", regime="right", lam_lo="102/25", lam_hi="21/5",
        ncell=32, w1_over_T0="1/400", w1_fine_over_T0="1/3200", k1=4,
        xi2="23/25", zeta2="1/25", w2_over_T0="1/400", k2=2,
    ),
    dict(
        tag="c4_4p20_4p30", regime="right", lam_lo="21/5", lam_hi="43/10",
        ncell=32, w1_over_T0="1/400", w1_fine_over_T0="1/3200", k1=4,
        xi2="9/10", zeta2="1/25", w2_over_T0="1/400", k2=2,
    ),
    dict(
        tag="c5_4p30_4p40", regime="right", lam_lo="43/10", lam_hi="22/5",
        ncell=32, w1_over_T0="1/400", w1_fine_over_T0="1/3200", k1=4,
        xi2="22/25", zeta2="1/20", w2_over_T0="1/400", k2=2,
    ),
    dict(
        tag="c6_4p40_4p50", regime="right", lam_lo="22/5", lam_hi="9/2",
        ncell=32, w1_over_T0="1/400", w1_fine_over_T0="1/3200", k1=4,
        xi2="17/20", zeta2="3/50", w2_over_T0="1/400", k2=2,
    ),
]


def main():
    kw = json.loads(sys.argv[1]) if len(sys.argv) > 1 else {}
    n_lat = kw.get("n_lat", 512)
    nr = kw.get("nr", 256)
    cache_dir = kw.get("cache_dir", "cache")
    build_cache_only = bool(kw.get("build_cache_only", False))
    save_npz = bool(kw.get("save_npz", True))
    run_verify = bool(kw.get("verify", True))
    tags = kw.get("tags", None)
    cells = kw.get("cells", DEFAULT_CELLS)
    if tags is not None:
        tag_set = set(tags)
        cells = [c for c in cells if c["tag"] in tag_set]
        if len(cells) != len(tag_set):
            raise ValueError("unknown cell tag(s) requested: %r" % (tags,))
        run_verify = bool(kw.get("verify", False))

    rec_dir = os.path.join(HERE, kw.get("records_dir", "records"))
    os.makedirs(rec_dir, exist_ok=True)
    t0 = time.time()

    C = thresh4_cert.Thresh4Cert(n_lat=n_lat, nr=nr, cache_dir=cache_dir)
    C.prepare_base(force_rebuild=bool(kw.get("force_rebuild", False)))
    if build_cache_only:
        print("R1 CACHE READY (L%d/nr%d, sha=%s) in %.1fs" % (
            n_lat, nr, C.r1_cache_content_sha256, time.time() - t0
        ), flush=True)
        return

    for spec in cells:
        s = dict(spec)
        tag = s.pop("tag")
        out_path = os.path.join(rec_dir, "thresh4_L%d_%s.json" % (n_lat, tag))
        rec = C.certify_cell(save_npz=save_npz, out_path=out_path, **s)
        print(
            "CELL %-14s [%s, %s] (%s): cw=%.5f S1=%.5f C2=%.5f tot=%s (<1:%s, margin=%.5f, npz=%s) %.1fs" % (
                tag, rec["params"]["lam_lo"], rec["params"]["lam_hi"], rec["regime"],
                rec["cw_exact_up"], rec["sup_S1_strip"], rec["sup_Tr_C2"],
                rec["total_decimal_up_1e10"], rec["below_one"], rec["margin"],
                (rec["npz_sha256"] or "none")[:12], rec["cell_seconds"],
            ),
            flush=True,
        )
        if not rec["below_one"]:
            raise RuntimeError("Cell %s failed to certify < 1: total=%s" % (tag, rec["total_decimal_up_1e10"]))

    if run_verify:
        print("=== Running exact-Fraction tiling, provenance & .npz CW replay verifier ===", flush=True)
        pattern = os.path.join(rec_dir, "thresh4_L%d_*.json" % n_lat)
        verify_thresh4_tiling.verify(
            pattern=pattern,
            target_lo=kw.get("target_lo", "79/20"),
            target_hi=kw.get("target_hi", "9/2"),
            out=os.path.join(HERE, "logs", "tiling_verified_L%d.json" % n_lat),
            replay_npz=save_npz,
        )
    print("TOTAL WALLTIME: %.1fs" % (time.time() - t0), flush=True)


if __name__ == "__main__":
    main()
