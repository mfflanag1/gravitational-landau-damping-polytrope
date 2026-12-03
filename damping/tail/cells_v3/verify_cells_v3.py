"""Complete exact-rational tiling, soundness, and provenance verifier for damping/tail/cells_v3 ([34/5, 800]).

Verifies all audit resolutions simultaneously:
  - MF-1: Mixed-box additive bound up(O_M + O_X) in lemmaB.py & lemmaZ0.py.
  - S9: Exact 64-hex pin to damping/tail/v3/supm_cert.py (importing frozen damping/cert/src_v3/qeval.py)
    and its archived verified Lemma M records in damping/tail/v3/records/.
  - S10: Live cells_v3 sources with explicit O1/O2/OZ >= 0 assertions, fail-closed log_up, zero-rounding
    weight guards (w0/wo/U1), and NaN-to-int cast guards.
  - SF-3: Every cell record's arbprep_cache_sha256 AND cellbox_content_sha256 strictly match the single-platform
    local ARM64 caches archived in damping/tail/cells_v3/cache/ (independently re-hashed on every run).
  - Minor 4: Strictly disjoint-interior tiling covering [34/5, 800] (exact Fraction prev.x_hi == cur.x_lo for
    every consecutive pair, 0 gaps AND 0 overlaps), every cell certified with exact rational lhs < 1,
    failures == [], and fail_boxes == 0.

Writes damping/tail/cells_v3/records/cells_v3_verified.json.
"""
import glob
import hashlib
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
import trace_cell as tc  # noqa: E402
import trace_cell_z0 as tcz0  # noqa: E402
from dir_ops import ceil_dec, fdn, sqrt_dn  # noqa: E402

EXPECTED_ARBPREP_SHA256 = "7d7f04a27a5f82c206b47a59e0e74d70a509a45d1ce2e68929fe3f3f31139663"
EXPECTED_CACHES = {
    512: dict(
        filename="cellbox_L512_nr256_lev1.npz",
        nr=256,
        lev=1,
        file_sha256="738407d2170a4fb24efa4897dbfef7ad596e01981bd8121cd03b849f01ad7969",
        content_sha256="5f5efad089d4114db28c2d8669140bd185011f7b607f687aed82e00843236aae",
    ),
    1024: dict(
        filename="cellbox_L1024_nr512_lev1.npz",
        nr=512,
        lev=1,
        file_sha256="8b1e3a304e1322673a63c5b2672a4c24ae781b916d88c3c3b1866715fa82b5df",
        content_sha256="87d8e4bb1ebee023fa27e4a23d164727feba06f577b4115e829749930d20989f",
    ),
}


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def verify_archived_caches():
    """Independently hash both archived local ARM64 cellbox caches (file SHA-256 and array content SHA-256)."""
    verified = {}
    for n_lat, spec in EXPECTED_CACHES.items():
        path = os.path.join(HERE, "cache", spec["filename"])
        if not os.path.isfile(path):
            raise FileNotFoundError("Missing archived local cache: %s" % path)
        fsha = sha256_file(path)
        if fsha != spec["file_sha256"]:
            raise ValueError("Cache file SHA mismatch on %s: %s != %s" % (spec["filename"], fsha, spec["file_sha256"]))
        z = np.load(path, allow_pickle=False)
        arrs = {f: z[f] for f in z.files if f != "meta"}
        meta = json.loads(str(z["meta"]))
        if meta.get("arbprep_cache_sha256") != EXPECTED_ARBPREP_SHA256:
            raise ValueError("Cache %s arbprep mismatch: %s" % (spec["filename"], meta.get("arbprep_cache_sha256")))
        h = hashlib.sha256()
        for k in sorted(arrs):
            h.update(k.encode())
            h.update(np.ascontiguousarray(arrs[k]).tobytes())
        csha = h.hexdigest()
        if csha != spec["content_sha256"]:
            raise ValueError("Cache content SHA mismatch on %s: %s != %s" % (spec["filename"], csha, spec["content_sha256"]))
        verified[n_lat] = dict(
            file=os.path.relpath(path, HERE),
            file_sha256=fsha,
            content_sha256=csha,
            arbprep_cache_sha256=meta["arbprep_cache_sha256"],
            nb=int(meta["nb"]),
        )
    return verified


def main():
    caches = verify_archived_caches()
    live_std = FI.sources(tc.CODE)
    live_z0 = FI.sources(tcz0.CODE_Z0)
    expected_A1 = tc.FI_A1()

    cells_dir = os.path.join(HERE, "records", "cells")
    paths = sorted(glob.glob(os.path.join(cells_dir, "cell_*.json")))
    if not paths:
        raise SystemExit("No certified cell records found in %s" % cells_dir)

    items = []
    for p in paths:
        rec = json.load(open(p))
        items.append((os.path.relpath(p, HERE), rec))
    items.sort(key=lambda t: (Fr(t[1]["x_lo"]), Fr(t[1]["x_hi"])))
    recs = [r for _, r in items]

    # 1. Exact strictly-disjoint tiling check on [34/5, 800] (0 gaps AND 0 overlaps)
    tiling = tc.verify_tiling(recs, Fr(34, 5), Fr(800), strict_disjoint=True)
    assert tiling["ok"] and tiling["strict_disjoint"]
    assert len(recs) == 980, "expected 980 cells, got %d" % len(recs)
    assert Fr(recs[0]["x_lo"]) == Fr(34, 5)
    assert Fr(recs[-1]["x_hi"]) == Fr(800)
    for i in range(1, len(recs)):
        assert Fr(recs[i - 1]["x_hi"]) == Fr(recs[i]["x_lo"]), (
            "Seam mismatch at index %d: %s != %s" % (i, recs[i - 1]["x_hi"], recs[i]["x_lo"])
        )

    # 2. Per-cell soundness, exact arithmetic, and full 64-hex provenance check
    n_std = 0
    n_z0 = 0
    n_l512 = 0
    n_l1024 = 0
    total_fail_boxes = 0
    worst_lhs = Fr(0)
    worst_cell = None
    min_margin = Fr(1)
    cell_index = []

    for relp, rec in items:
        if not rec.get("certified"):
            raise ValueError("Uncertified cell: %s" % relp)
        if rec.get("failures"):
            raise ValueError("Non-empty failures on %s: %s" % (relp, rec["failures"]))
        per_n = rec.get("per_n", [])
        if not per_n:
            raise ValueError("Empty per_n on %s" % relp)
        fb = sum(int(row.get("fail_boxes", 0)) for row in per_n)
        total_fail_boxes += fb
        if fb != 0:
            raise ValueError("Non-zero fail_boxes (%d) on %s" % (fb, relp))

        # Source provenance check (exact 64-hex key-for-key equality)
        srcs = rec.get("sources", {})
        is_z0 = "damping/tail/cells_v3/lemmaZ0.py" in srcs
        if is_z0:
            n_z0 += 1
            if srcs != live_z0:
                raise ValueError("Source SHA mismatch (Z0) on %s" % relp)
        else:
            n_std += 1
            if srcs != live_std:
                raise ValueError("Source SHA mismatch (std) on %s" % relp)

        # Lattice & archived local cache content SHA-256 check
        lat = rec.get("lattice", {})
        n_lat = int(lat.get("n_lat", -1))
        if n_lat not in EXPECTED_CACHES:
            raise ValueError("Unexpected lattice %s on %s" % (lat, relp))
        spec = EXPECTED_CACHES[n_lat]
        if lat != dict(n_lat=n_lat, nr=spec["nr"], lev=spec["lev"]):
            raise ValueError("Lattice spec mismatch %s on %s" % (lat, relp))
        if rec.get("cellbox") != spec["filename"]:
            raise ValueError("Cellbox filename mismatch on %s: %s" % (relp, rec.get("cellbox")))
        if rec.get("cellbox_content_sha256") != spec["content_sha256"]:
            raise ValueError(
                "cellbox_content_sha256 mismatch on %s: %s != %s"
                % (relp, rec.get("cellbox_content_sha256"), spec["content_sha256"])
            )
        if rec.get("arbprep_cache_sha256") != EXPECTED_ARBPREP_SHA256:
            raise ValueError(
                "arbprep_cache_sha256 mismatch on %s: %s != %s"
                % (relp, rec.get("arbprep_cache_sha256"), EXPECTED_ARBPREP_SHA256)
            )
        if n_lat == 512:
            n_l512 += 1
        else:
            n_l1024 += 1

        # Exact-rational mode sum & closure check
        xl, xh, beta = Fr(rec["x_lo"]), Fr(rec["x_hi"]), Fr(rec["beta"])
        assert float(rec["A1_upper"]) == expected_A1, "A1_upper mismatch on %s" % relp
        sup_tr = Fr(rec["sup_trace_bound"])
        mode_sum = sum(Fr(row["bound"]) for row in per_n)
        if sup_tr < mode_sum:
            raise ValueError("sup_trace_bound < sum(per_n.bound) on %s" % relp)
        sxl = sqrt_dn(fdn(xl))
        assert sxl > 0.0 and Fr(sxl) * Fr(sxl) <= xl
        lhs_q = Fr(rec["A1_upper"]) / (beta * Fr(sxl)) + sup_tr
        if not (lhs_q < 1):
            raise ValueError("Exact rational closure failed on %s: lhs=%s" % (relp, float(lhs_q)))
        lhs_c10 = ceil_dec(lhs_q, 10)
        if rec.get("criterion_lhs_ceil10") != lhs_c10:
            raise ValueError("criterion_lhs_ceil10 mismatch on %s: %s != %s" % (relp, rec.get("criterion_lhs_ceil10"), lhs_c10))

        if lhs_q > worst_lhs:
            worst_lhs = lhs_q
            worst_cell = dict(
                file=relp, x_lo=str(xl), x_hi=str(xh), beta=str(beta),
                n_lat=n_lat, used_z0=bool(rec.get("z0_events")),
                lhs_ceil10=lhs_c10,
            )
        if 1 - lhs_q < min_margin:
            min_margin = 1 - lhs_q

        cell_index.append(dict(
            file=relp,
            x_lo=str(xl),
            x_hi=str(xh),
            beta=str(beta),
            n_lat=n_lat,
            nr=spec["nr"],
            lev=spec["lev"],
            used_z0=bool(rec.get("z0_events")),
            z0_runner=is_z0,
            lhs_ceil10=lhs_c10,
            sup_trace_ceil10=rec["sup_trace_ceil10"],
            cellbox_content_sha256=rec["cellbox_content_sha256"],
            arbprep_cache_sha256=rec["arbprep_cache_sha256"],
            sha256=sha256_file(os.path.join(HERE, relp)),
        ))

    summary = dict(
        ok=True,
        covered=["34/5", "800"],
        strict_disjoint_zero_gap_zero_overlap=True,
        tiling=tiling,
        total_cells=len(recs),
        standard_runner_cells=n_std,
        z0_runner_cells=n_z0,
        z0_triggered_cells=sum(1 for c in cell_index if c["used_z0"]),
        l512_cells=n_l512,
        l1024_cells=n_l1024,
        total_fail_boxes=total_fail_boxes,
        worst_lhs_ceil10=ceil_dec(worst_lhs, 10),
        min_margin_floor=str(float(fdn(min_margin))),
        worst_cell=worst_cell,
        provenance_verified=True,
        arbprep_cache_sha256=EXPECTED_ARBPREP_SHA256,
        archived_local_caches=caches,
        live_std_sources=live_std,
        live_z0_sources=live_z0,
        cells=cell_index,
    )
    out_path = os.path.join(HERE, "records", "cells_v3_verified.json")
    tmp = out_path + ".tmp%d" % os.getpid()
    with open(tmp, "w") as f:
        json.dump(summary, f, indent=1)
    os.replace(tmp, out_path)
    print(json.dumps({k: summary[k] for k in summary if k != "cells"}, indent=1), flush=True)


if __name__ == "__main__":
    main()
