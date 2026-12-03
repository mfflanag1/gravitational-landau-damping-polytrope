#!/usr/bin/env python3
"""Master exact-Fraction & SHA-256 verifier covering ]0, inf[ for the k = 3/2 polytrope.

Checks (fast fail-closed audit of frozen artifacts, NOT full recomputation of cell bounds
from scratch):
  - every hard-pinned frozen Track A + Track B + Step 3 manifest (7/7 manifests, exact
    entry count AND exact 64-hex SHA-256 digest; 1,307 verified entries + RAGE.md),
  - independent exact-Fraction Collatz-Wielandt replay (zero BLAS) directly from archived
    .npz operator matrices for ALL 42 mid-range/bridge cells (36 phase2_v2 + 6 phase2_t4_v2),
  - independent re-hashing of both archived local ARM64 cellbox caches (L512 and L1024)
    in damping/tail/cells_v3/cache/ and exact cellbox_content_sha256 match on all 980 cells,
  - v6 threshold cell T source row equality at (rho/T0 = 1/40, eta = 1/50),
  - c_E-region coverage preconditions T_c > xi*T0_hi (Step 2 v6 T..A7 & Gate 3 A8/A9)
    and T_c2 > xi2*T0_hi (4*Sigma right bridge c2..c6),
  - direct frozen src_v3/qeval.py provenance of damping/tail/v3/supm_cert.py & Lemma M,
  - strict disjoint-interior exact-Fraction tiling (0 gaps AND 0 overlaps, prev.x_hi == cur.x_lo
    on every consecutive cell) across the complete seam chain:

        0 -> 1 -> 6/5 -> 5/4 -> 79/20 -> 9/2 -> 34/5 -> 800 -> inf

    with all 1,034 stored cells strictly < 1, exact arbprep_cache_sha256 provenance,
    live source SHA-256 verification (zero LIVE_EXCEPTIONS), and exact-Fraction outer
    closure directly from damping/tail/v3/records/bwp_L160_Lam800_b1_v3_final.npz.

This script FAILS CLOSED on any missing, unpinned, truncated, or modified manifest,
cache, source, .npz matrix, or record.

Usage (from paper_full/ or repo root):
  nice -n 10 python3 -I paper_full/scripts/verify_all_0_inf.py [--out REPORT.json]
"""
import argparse
import hashlib
import json
import math
import os
import sys
from fractions import Fraction as Fr

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, "..", ".."))

PINNED_ARBPREP_CONTENT_SHA256 = (
    "7d7f04a27a5f82c206b47a59e0e74d70a509a45d1ce2e68929fe3f3f31139663"
)
PINNED_RAGE_MD_SHA256 = (
    "8f2cb29af2a98ffd9dfe92756b5acff374518cc569f5f6423a8e2fdfb226c7ad"
)
PINNED_LEMMA_M_JSON = "damping/tail/v3/records/records_supm_Ny400_Nv800_M16384.json"
PINNED_LEMMA_M_A1_FR = Fr(4.545780128773522)

# Archived single-platform local ARM64 orbit-box caches (SF-3, cells_v3).
# Independently hashed (file SHA-256 + sorted array names & bytes content SHA-256) on every run.
PINNED_CELLBOX_CACHES = {
    512: {
        "rel": "damping/tail/cells_v3/cache/cellbox_L512_nr256_lev1.npz",
        "filename": "cellbox_L512_nr256_lev1.npz",
        "nr": 256,
        "lev": 1,
        "file_sha256": "738407d2170a4fb24efa4897dbfef7ad596e01981bd8121cd03b849f01ad7969",
        "content_sha256": "5f5efad089d4114db28c2d8669140bd185011f7b607f687aed82e00843236aae",
    },
    1024: {
        "rel": "damping/tail/cells_v3/cache/cellbox_L1024_nr512_lev1.npz",
        "filename": "cellbox_L1024_nr512_lev1.npz",
        "nr": 512,
        "lev": 1,
        "file_sha256": "8b1e3a304e1322673a63c5b2672a4c24ae781b916d88c3c3b1866715fa82b5df",
        "content_sha256": "87d8e4bb1ebee023fa27e4a23d164727feba06f577b4115e829749930d20989f",
    },
}

# Exact rational seam chain for ]0, inf[ (8 contiguous regimes)
SEAMS = [
    ("0", Fr(0)),
    ("1", Fr(1)),
    ("6/5", Fr(6, 5)),
    ("5/4", Fr(5, 4)),
    ("79/20", Fr(79, 20)),
    ("9/2", Fr(9, 2)),
    ("34/5", Fr(34, 5)),
    ("800", Fr(800)),
]

# Hard-pinned frozen manifests: (name, manifest_rel, base_rel, expected_count, expected_sha256) (SF-2).
MANIFEST_SPECS = [
    (
        "v4",
        "damping/cert/FREEZE_v4_MANIFEST.sha256",
        "damping/cert",
        34,
        "96b9ba56b6c9a6231574df647dbe401435168bfe50d04789d920c62d77c5101d",
    ),
    (
        "v6",
        "damping/embedded_cert/v6/FREEZE_v6_MANIFEST.sha256",
        "damping/embedded_cert/v6",
        67,
        "e2181c1a5f91ad5d4d9f8f7117beac07db114f336bbeb8d8b43023ca00784dc1",
    ),
    (
        "GATE3",
        "damping/embedded_cert/mid/FREEZE_GATE3_MANIFEST.sha256",
        "damping/embedded_cert/mid",
        30,
        "1928d1c4a197928aaaf87c47151461efed1b8866171edc4d24f7b45e91181602",
    ),
    (
        "PHASE2_V2",
        "damping/embedded_cert/mid/phase2_v2/FREEZE_PHASE2_V2_MANIFEST.sha256",
        ".",
        106,
        "0d1a4f04632b3a46254c88e2c4f3a603724f2295f17b232c52a0d296b3c7630c",
    ),
    (
        "THRESH4_V2",
        "damping/embedded_cert/mid/phase2_t4_v2/FREEZE_THRESH4_V2_MANIFEST.sha256",
        ".",
        25,
        "42fe453048f1aeeda8b5dd800ce8809dff5497b4c0c1f4a1da27acab9995d3eb",
    ),
    (
        "CELLS_V3",
        "damping/tail/cells_v3/FREEZE_CELLS_V3_MANIFEST.sha256",
        ".",
        1019,
        "5fec305092e7d8d673513ba82b921a9c1ab803c26edf66bf5e7b2596912d1551",
    ),
    (
        "TAIL_V3",
        "damping/tail/v3/FREEZE_TAIL_V3_MANIFEST.sha256",
        ".",
        26,
        "991c2948e000c6829117ef76098078deb82eaa42a2932ac59c70cc978fe2caa5",
    ),
]

_SHA_CACHE = {}


def rpath(rel):
    return os.path.join(ROOT, rel)


def sha256_file(path):
    ap = os.path.abspath(path)
    if ap not in _SHA_CACHE:
        h = hashlib.sha256()
        with open(ap, "rb") as f:
            for chunk in iter(lambda: f.read(1 << 20), b""):
                h.update(chunk)
        _SHA_CACHE[ap] = h.hexdigest()
    return _SHA_CACHE[ap]


def _is_hex64(s):
    return isinstance(s, str) and len(s) == 64 and all(c in "0123456789abcdef" for c in s)


def load_json(rel):
    with open(rpath(rel), "r", encoding="utf-8") as f:
        return json.load(f)


def ceil_dec(q, d=10):
    q = Fr(q)
    scale = 10 ** d
    n = -((-q.numerator * scale) // q.denominator)
    assert Fr(n, scale) >= q
    sign, n = ("-" if n < 0 else ""), abs(n)
    if d == 0:
        return sign + str(n)
    return "%s%d.%0*d" % (sign, n // scale, d, n % scale)


def floor_dec(q, d=10):
    q = Fr(q)
    scale = 10 ** d
    n = (q.numerator * scale) // q.denominator
    assert Fr(n, scale) <= q
    sign, n = ("-" if n < 0 else ""), abs(n)
    if d == 0:
        return sign + str(n)
    return "%s%d.%0*d" % (sign, n // scale, d, n % scale)


def sqrt_dn_exact_bound(x_q):
    """Return a binary64 lower bound s such that Fr(s)^2 <= x_q (strictly verified in Fr)."""
    x_q = Fr(x_q)
    assert x_q > 0
    s = math.sqrt(float(x_q))
    while Fr(s) * Fr(s) > x_q:
        s = math.nextafter(s, 0.0)
    assert Fr(s) > 0 and Fr(s) * Fr(s) <= x_q
    return s


def _up(x):
    return np.nextafter(x, np.inf)


def _sum_dir_axis1_up(X):
    """BLAS-free directed upward pairwise summation along axis 1."""
    a = np.asarray(X, dtype=np.float64)
    while a.shape[1] > 1:
        k = a.shape[1]
        half = k // 2
        s = _up(a[:, : 2 * half : 2] + a[:, 1 : 2 * half : 2])
        if k & 1:
            a = np.concatenate([s, a[:, -1:]], axis=1)
        else:
            a = s
    return a[:, 0]


def _matvec_up(A, v):
    """BLAS-free directed upward matrix-vector product (zero '@' operators)."""
    return _sum_dir_axis1_up(_up(A * v[None, :]))


def _exact_cw_from_matrix(A, v=None):
    """Exact-Fraction Collatz-Wielandt upper bound max_i (A v)_i / v_i (zero BLAS).

    If `v` is provided (thresh4_v2), verifies `v > 0` and uses it directly.
    If `v` is None (phase2_v2), proposes a positive trial vector via eigh + 5 BLAS-free
    `_matvec_up` steps (sound for any strictly positive trial vector since the final
    Collatz-Wielandt ratio is evaluated in exact Python Fractions).
    """
    if A.ndim != 2 or A.shape[0] != A.shape[1] or A.dtype != np.float64:
        raise ValueError("invalid matrix shape/dtype for exact CW: %r %r" % (A.shape, A.dtype))
    if not (np.all(np.isfinite(A)) and np.all(A >= 0.0)):
        raise ValueError("non-finite or negative entry in matrix for exact CW")
    # Symmetry is NOT required of A here. The callers check that every stored U matrix is exactly
    # symmetric, so B = D U D is symmetric and lambda_max(B) = rho(B); A is the entrywise upward
    # rounding of B (0 <= B <= A; A itself is not bit-symmetric because of the rounding order),
    # hence rho(B) <= rho(A) <= max_i (A v)_i / v_i for any v > 0.
    nr = A.shape[0]
    if v is None:
        sym = _up(0.5 * _up(A + A.T))
        _, V = np.linalg.eigh(sym)
        v = np.maximum(np.abs(V[:, -1]), 1e-12)
        vm = float(np.max(v))
        v = np.where(vm > 0.0, _up(v / vm), 1.0)
        for _ in range(5):
            v2 = _matvec_up(A, v)
            vm2 = float(np.max(v2))
            if not (vm2 > 0.0 and np.isfinite(vm2)):
                break
            v = np.maximum(_up(v2 / vm2), 1e-12)
    else:
        if v.shape != (nr,) or v.dtype != np.float64 or not (np.all(np.isfinite(v)) and np.all(v > 0.0)):
            raise ValueError("invalid trial vector cw_v for exact CW")
    v_q = [Fr(float(x)) for x in v]
    if not all(x > 0 for x in v_q):
        raise ValueError("non-positive exact Fraction trial vector")
    max_ratio = Fr(0)
    for i in range(nr):
        row = A[i]
        s = Fr(0)
        for j in np.flatnonzero(row):
            s += Fr(float(row[j])) * v_q[j]
        r = s / v_q[i]
        if r > max_ratio:
            max_ratio = r
    return max_ratio


def verify_manifest(
    name,
    manifest_rel,
    base_rel=None,
    expected_count=None,
    expected_sha256=None,
    require_pin=True,
):
    """Verify every line of a sha256sum manifest file AND check hard-pinned digest & entry count (SF-2)."""
    m_abs = rpath(manifest_rel)
    if not os.path.exists(m_abs):
        return {
            "name": name,
            "path": manifest_rel,
            "exists": False,
            "ok": False,
            "sha256": None,
            "expected_sha256": expected_sha256,
            "expected_count": expected_count,
            "pinned": (expected_count is not None and expected_sha256 is not None),
            "files_ok": 0,
            "files_total": 0,
            "errors": ["manifest file missing: %s" % manifest_rel],
            "entries": [],
        }
    m_sha = sha256_file(m_abs)
    raw_lines = [l.strip() for l in open(m_abs, "r", encoding="utf-8") if l.strip()]
    if not raw_lines:
        return {
            "name": name,
            "path": manifest_rel,
            "exists": True,
            "ok": False,
            "sha256": m_sha,
            "expected_sha256": expected_sha256,
            "expected_count": expected_count,
            "pinned": (expected_count is not None and expected_sha256 is not None),
            "files_ok": 0,
            "files_total": 0,
            "errors": ["manifest is empty"],
            "entries": [],
        }

    errors = []
    if require_pin:
        if expected_sha256 is None or expected_count is None:
            errors.append(
                "FAIL-CLOSED: manifest %s has no hard-pinned expected sha256/count" % name
            )
        else:
            if not _is_hex64(expected_sha256):
                errors.append("invalid pinned sha256 for %s" % name)
            elif m_sha != expected_sha256:
                errors.append(
                    "manifest sha256 mismatch for %s (exp=%s act=%s)"
                    % (name, expected_sha256[:12], m_sha[:12])
                )
            if len(raw_lines) != expected_count:
                errors.append(
                    "manifest entry count mismatch for %s (exp=%d act=%d)"
                    % (name, expected_count, len(raw_lines))
                )
    else:
        if expected_sha256 is not None and m_sha != expected_sha256:
            errors.append(
                "manifest sha256 mismatch for %s (exp=%s act=%s)"
                % (name, expected_sha256[:12], m_sha[:12])
            )
        if expected_count is not None and len(raw_lines) != expected_count:
            errors.append(
                "manifest entry count mismatch for %s (exp=%d act=%d)"
                % (name, expected_count, len(raw_lines))
            )

    if base_rel is None:
        first_fn = raw_lines[0].split(None, 1)[1].lstrip("*")
        mdir = os.path.dirname(m_abs)
        if os.path.exists(os.path.join(ROOT, first_fn)):
            base_abs = ROOT
        elif os.path.exists(os.path.join(mdir, first_fn)):
            base_abs = mdir
        else:
            base_abs = mdir
    else:
        base_abs = ROOT if base_rel == "." else rpath(base_rel)

    ok_cnt = 0
    entries = []
    for line in raw_lines:
        parts = line.split(None, 1)
        if len(parts) != 2:
            errors.append("malformed line: %r" % (line,))
            continue
        h_exp, fn = parts[0], parts[1].lstrip("*")
        fp = os.path.join(base_abs, fn)
        rel_root = os.path.relpath(fp, ROOT)
        entries.append((rel_root, h_exp))
        if not os.path.exists(fp):
            errors.append("missing file %s" % rel_root)
            continue
        h_act = sha256_file(fp)
        if h_act != h_exp:
            errors.append("hash mismatch %s (exp=%s act=%s)" % (rel_root, h_exp[:12], h_act[:12]))
        else:
            ok_cnt += 1

    return {
        "name": name,
        "path": manifest_rel,
        "base": os.path.relpath(base_abs, ROOT),
        "exists": True,
        "ok": (len(errors) == 0 and ok_cnt == len(raw_lines)),
        "sha256": m_sha,
        "expected_sha256": expected_sha256,
        "expected_count": expected_count,
        "pinned": (expected_count is not None and expected_sha256 is not None),
        "files_ok": ok_cnt,
        "files_total": len(raw_lines),
        "errors": errors,
        "entries": entries,
    }


def check_live_sources(srcs_dict, base_prefix="", allow_prefix_map=None):
    """Verify every file in a record's sources dict matches the live file on disk (0 LIVE_EXCEPTIONS)."""
    errors = []
    for key, h_exp in srcs_dict.items():
        if not _is_hex64(h_exp):
            errors.append("non-64-hex hash for %s: %r" % (key, h_exp))
            continue
        candidates = []
        if allow_prefix_map and key in allow_prefix_map:
            candidates.append(allow_prefix_map[key])
        if "/" in key:
            candidates.append(key)
        if base_prefix:
            candidates.append(os.path.join(base_prefix, key))
        matched = False
        found_path = None
        for cand in candidates:
            fp = rpath(cand)
            if os.path.exists(fp):
                found_path = cand
                if sha256_file(fp) == h_exp:
                    matched = True
                    break
        if not matched:
            if found_path is None:
                errors.append("source file not found for key %s (tried %s)" % (key, candidates))
            else:
                errors.append(
                    "source hash mismatch for %s at %s (rec=%s live=%s)"
                    % (key, found_path, h_exp[:12], sha256_file(rpath(found_path))[:12])
                )
    return errors


def strict_disjoint_tiling(intervals, x_start, x_end, label):
    """Verify exact-Fraction strictly disjoint-interior tiling of [x_start, x_end] (0 gaps & 0 overlaps)."""
    xs, xe = Fr(x_start), Fr(x_end)
    if not intervals:
        raise ValueError("EMPTY interval list for %s" % label)
    ordered = sorted(intervals, key=lambda t: (Fr(t[0]), Fr(t[1])))
    if Fr(ordered[0][0]) != xs:
        raise ValueError(
            "LEFT ENDPOINT mismatch in %s: got %s expected %s" % (label, ordered[0][0], xs)
        )
    if Fr(ordered[-1][1]) != xe:
        raise ValueError(
            "RIGHT ENDPOINT mismatch in %s: got %s expected %s" % (label, ordered[-1][1], xe)
        )
    for i, (xl, xh, _payload) in enumerate(ordered):
        xl, xh = Fr(xl), Fr(xh)
        if not (xl < xh):
            raise ValueError("DEGENERATE cell %d in %s: [%s, %s]" % (i, label, xl, xh))
        if i > 0:
            prev_hi = Fr(ordered[i - 1][1])
            if prev_hi < xl:
                raise ValueError(
                    "GAP in %s between cell %d (%s) and cell %d (%s)"
                    % (label, i - 1, prev_hi, i, xl)
                )
            if prev_hi > xl:
                raise ValueError(
                    "OVERLAP in %s between cell %d (%s) and cell %d (%s)"
                    % (label, i - 1, prev_hi, i, xl)
                )
    return ordered


def verify_cellbox_caches():
    """Independently hash both archived local ARM64 cellbox caches (file SHA-256 + array content SHA-256) (SF-3)."""
    errors = []
    verified = {}
    for n_lat, spec in sorted(PINNED_CELLBOX_CACHES.items()):
        fp = rpath(spec["rel"])
        if not os.path.isfile(fp):
            errors.append("missing archived local cellbox cache: %s" % spec["rel"])
            continue
        fsha = sha256_file(fp)
        if fsha != spec["file_sha256"]:
            errors.append(
                "cellbox file sha256 mismatch on %s (exp=%s act=%s)"
                % (spec["filename"], spec["file_sha256"][:12], fsha[:12])
            )
        z = np.load(fp, allow_pickle=False)
        arrs = {f: z[f] for f in z.files if f != "meta"}
        meta = json.loads(str(z["meta"]))
        if meta.get("arbprep_cache_sha256") != PINNED_ARBPREP_CONTENT_SHA256:
            errors.append(
                "cellbox %s arbprep_cache_sha256 mismatch: %s"
                % (spec["filename"], meta.get("arbprep_cache_sha256"))
            )
        if (
            int(meta.get("n_lat", -1)) != n_lat
            or int(meta.get("nr", -1)) != spec["nr"]
            or int(meta.get("lev", -1)) != spec["lev"]
        ):
            errors.append("cellbox %s meta lattice mismatch: %s" % (spec["filename"], meta))
        h = hashlib.sha256()
        for k in sorted(arrs):
            a_c = np.ascontiguousarray(arrs[k])
            # NaN is never a valid bound.  +inf is legitimate in upper-bound arrays (N0_1 = +inf means
            # "cell-0 bound does not apply"), so only NaN is rejected here.
            if np.issubdtype(a_c.dtype, np.floating) and np.any(np.isnan(a_c)):
                errors.append("cellbox %s array %s contains NaN" % (spec["filename"], k))
            h.update(k.encode())
            h.update(a_c.tobytes())
        csha = h.hexdigest()
        if csha != spec["content_sha256"]:
            errors.append(
                "cellbox content sha256 mismatch on %s (exp=%s act=%s)"
                % (spec["filename"], spec["content_sha256"][:12], csha[:12])
            )
        verified[n_lat] = {
            "rel": spec["rel"],
            "filename": spec["filename"],
            "nr": spec["nr"],
            "lev": spec["lev"],
            "nb": int(meta["nb"]),
            "file_sha256": fsha,
            "content_sha256": csha,
            "arbprep_cache_sha256": meta.get("arbprep_cache_sha256"),
        }
    return {"ok": len(errors) == 0 and len(verified) == len(PINNED_CELLBOX_CACHES), "errors": errors, "caches": verified}


# ---------------------------------------------------------------------- Regime verifiers
def verify_step1_v4():
    """Regime 1: ]0, 1] (Step 1 v4 gap + endpoint lambda = Sigma, k = 3/2)."""
    rec_rel = "damping/cert/runs/v4_k3_2_L1024_nr512_ew.json"
    d = load_json(rec_rel)
    errors = []
    if not (d.get("certified") is True and d["params"]["k"] == "3/2" and d["params"]["accum"] == "ew"):
        errors.append("v4 record flags invalid")
    if d["stats"]["g1_fail_unresolved"] != 0:
        errors.append("g1_fail_unresolved != 0")
    if d.get("arbprep_cache_sha256") != PINNED_ARBPREP_CONTENT_SHA256:
        errors.append("v4 arbprep_cache_sha256 mismatch")
    errors.extend(check_live_sources(d["sources"], base_prefix="damping/cert"))
    b_q = Fr(d["result"]["bound"])
    if b_q != Fr(d["result"]["bound_combined"]) or not (b_q < 1):
        errors.append("v4 bound invalid or >= 1")
    return {
        "regime": "step1_v4",
        "interval": ["0", "1"],
        "closed_left": False,
        "closed_right": True,
        "ok": len(errors) == 0,
        "errors": errors,
        "cells": 1,
        "cell_intervals": [(Fr(0), Fr(1), "step1_v4")],
        "record": rec_rel,
        "record_sha256": sha256_file(rpath(rec_rel)),
        "T0_lo": d["T0_lo"],
        "T0_hi": d["T0_hi"],
        "worst_bound_exact": b_q,
        "worst_bound_ceil10": ceil_dec(b_q, 10),
        "min_margin_exact": Fr(1) - b_q,
        "min_margin_floor10": floor_dec(Fr(1) - b_q, 10),
        "provenance": "Colab x86_64 (8 split parts locally re-combined <= 5e-16, exact-Fr CW verified)",
    }


def verify_step2_v6(t0_hi_ref=None):
    """Regime 2: ]1, 6/5] (Step 2 v6, 8 cells T..A7), including explicit T row-equality & T_c coverage checks."""
    V6 = "damping/embedded_cert/v6/totals/"
    CELLS = [
        ("T", V6 + "total_v6_T.json"),
        ("Tp", V6 + "total_v6_Tp_nr256.json"),
        ("A2d", V6 + "total_v6_A2d_nr256.json"),
        ("A3", V6 + "total_v6_A3_nr256.json"),
        ("A4", V6 + "total_v6_A4_nr256.json"),
        ("A5", V6 + "total_v6_A5_band2_nr512.json"),
        ("A6", V6 + "total_v6_A6_band2_n160_nr512.json"),
        ("A7", V6 + "total_v6_A7_band4_n80_nr512.json"),
    ]
    errors = []
    eta_prev = Fr(0)
    worst_q = Fr(0)
    worst_name = None
    cell_rows = []
    cell_intervals = []
    t_row_verified = False
    for name, rel in CELLS:
        tot = load_json(rel)
        for inp_p, inp_h in tot["inputs"].items():
            if not os.path.exists(rpath(inp_p)) or sha256_file(rpath(inp_p)) != inp_h:
                errors.append("%s input mismatch: %s" % (name, inp_p))
        off_p = [p for p in tot["inputs"] if "offcorner" in p or "boxwise" in p][0]
        tr_p = [p for p in tot["inputs"] if p != off_p][0]
        off = load_json(off_p)
        tr = load_json(tr_p)
        if name == "T":
            rho = Fr(tot["rho_over_T0"])
            xi, zeta = 1 - 2 * rho, rho
            eta_lo, eta_hi = Fr(0), Fr(tot["eta_max"])
            B_q = Fr(tot["B_off"])
            # Explicit Theorem 1.8 row-equality check (AUDIT.md line 72)
            if rho != Fr(1, 40) or eta_hi != Fr(1, 50):
                errors.append("T expected (rho/T0, eta_max)=(1/40, 1/50), got (%s, %s)" % (rho, eta_hi))
            tr_params = tr.get("params", {})
            if Fr(tr_params.get("rho_over_T0", -1)) != rho or Fr(tr_params.get("eta_max", -1)) != eta_hi:
                errors.append(
                    "T trace record params mismatch: (%s, %s) != (%s, %s)"
                    % (tr_params.get("rho_over_T0"), tr_params.get("eta_max"), rho, eta_hi)
                )
            matching_rows = [
                r
                for r in off.get("rows", [])
                if Fr(r["rho_over_T0"]) == rho and Fr(r["eta"]) == eta_hi
            ]
            if len(matching_rows) != 1:
                errors.append(
                    "T off-corner source row lookup failed: found %d rows for rho/T0=%s, eta=%s"
                    % (len(matching_rows), rho, eta_hi)
                )
            else:
                mrow = matching_rows[0]
                if mrow.get("admissible") is not True:
                    errors.append("T off-corner source row not marked admissible")
                elif Fr(mrow["B_off"]) != B_q:
                    errors.append(
                        "T B_off mismatch vs source row at (1/40, 1/50): tot=%s row=%s"
                        % (B_q, Fr(mrow["B_off"]))
                    )
                else:
                    t_row_verified = True
        else:
            eta_lo, eta_hi = Fr(tot["eta_lo"]), Fr(tot["eta_hi"])
            xi, zeta = Fr(tot["xi"]), Fr(tot["zeta"])
            B_q = Fr(tot["B_off_bw"])
            if B_q != Fr(off["bound"]):
                errors.append("%s B_off_bw != off.bound" % name)
        if eta_lo != eta_prev:
            errors.append("%s seam gap/overlap: expected %s got %s" % (name, eta_prev, eta_lo))
        if not (eta_lo < eta_hi):
            errors.append("%s degenerate eta range [%s, %s]" % (name, eta_lo, eta_hi))
        eta_prev = eta_hi
        adm = (1 + eta_hi) * (xi + zeta) ** 2
        if not (adm < 1):
            errors.append("%s admissibility failed: %s" % (name, adm))
        if tr.get("inf_N_boxes", 0) != 0:
            errors.append("%s inf_N_boxes != 0" % name)
        # S5 coverage precondition: c_E region inside {T_up > xi * T0} requires T_c > xi * T0_hi
        t0_hi_val = tr.get("T0_hi", t0_hi_ref)
        if "cE_region_Tc" not in tr or t0_hi_val is None:
            errors.append("%s missing cE_region_Tc or T0_hi" % name)
        elif not (Fr(tr["cE_region_Tc"]) > xi * Fr(t0_hi_val)):
            errors.append(
                "%s cE coverage precondition failed: Tc=%s <= xi*T0_hi=%s"
                % (name, tr["cE_region_Tc"], float(xi * Fr(t0_hi_val)))
            )
        subs = [(Fr(s["eta_lo"]), Fr(s["eta_hi"])) for s in tr["subcells"]]
        if subs[0][0] != eta_lo or subs[-1][1] != eta_hi or any(
            subs[i][1] != subs[i + 1][0] for i in range(len(subs) - 1)
        ):
            errors.append("%s subcell tiling gap/overlap" % name)
        tr_q = Fr(tot["sup_trace_bound"])
        if tr_q != Fr(tr["sup_trace_bound"]):
            errors.append("%s sup_trace_bound mismatch" % name)
        exact_q = B_q + tr_q
        if not (exact_q <= Fr(tot["sum_decimal_up_1e10"]) < 1 and tot.get("below_one") is True):
            errors.append("%s closure failed: %s" % (name, exact_q))
        if exact_q > worst_q:
            worst_q = exact_q
            worst_name = name
        cell_intervals.append((1 + eta_lo, 1 + eta_hi, "v6:" + name))
        cell_rows.append({
            "name": name,
            "x_lo": str(1 + eta_lo),
            "x_hi": str(1 + eta_hi),
            "total_ceil10": ceil_dec(exact_q, 10),
            "margin_floor10": floor_dec(Fr(1) - exact_q, 10),
            "total_record": rel,
        })
    if 1 + eta_prev != Fr(6, 5):
        errors.append("v6 end %s != 6/5" % (1 + eta_prev))
    try:
        strict_disjoint_tiling(cell_intervals, Fr(1), Fr(6, 5), "step2_v6 [1, 6/5]")
    except Exception as exc:
        errors.append(str(exc))
    return {
        "regime": "step2_v6",
        "interval": ["1", "6/5"],
        "closed_left": False,
        "closed_right": True,
        "ok": len(errors) == 0 and t_row_verified,
        "t_row_verified": t_row_verified,
        "errors": errors,
        "cells": len(CELLS),
        "cell_intervals": cell_intervals,
        "worst_cell": worst_name,
        "worst_bound_exact": worst_q,
        "worst_bound_ceil10": ceil_dec(worst_q, 10),
        "min_margin_exact": Fr(1) - worst_q,
        "min_margin_floor10": floor_dec(Fr(1) - worst_q, 10),
        "rows": cell_rows,
        "provenance": "Colab v6 traces + off-corner (local replays T/Tp/A2d <= 2.5e-14, exact-Fr CW verified)",
    }


def verify_gate3():
    """Regime 3: ]6/5, 5/4] (Gate 3 A8 + A9, Lemma NC v2 + S2)."""
    MID = "damping/embedded_cert/mid/logs/colab_mid1/"
    SPECS = [
        ("A8", MID + "total_mid_A8_nr512.json", Fr(1, 5), Fr(9, 40)),
        ("A9", MID + "total_mid_A9_nr512.json", Fr(9, 40), Fr(1, 4)),
    ]
    errors = []
    worst_q = Fr(0)
    worst_name = None
    rows = []
    cell_intervals = []
    for name, rel, exp_elo, exp_ehi in SPECS:
        tot = load_json(rel)
        eta_lo, eta_hi = Fr(tot["eta_lo"]), Fr(tot["eta_hi"])
        xi, zeta = Fr(tot["xi"]), Fr(tot["zeta"])
        if eta_lo != exp_elo or eta_hi != exp_ehi:
            errors.append("%s eta range mismatch" % name)
        adm = (1 + eta_hi) * (xi + zeta) ** 2
        if not (adm < 1):
            errors.append("%s admissibility failed" % name)
        off = tr = None
        off_rel = tr_rel = None
        for inp_k, inp_h in tot["inputs"].items():
            cand = inp_k if os.path.exists(rpath(inp_k)) else os.path.join(os.path.dirname(rel), os.path.basename(inp_k))
            if not os.path.exists(rpath(cand)) or sha256_file(rpath(cand)) != inp_h:
                errors.append("%s input mismatch: %s" % (name, inp_k))
                continue
            if "_off_" in os.path.basename(cand):
                off = load_json(cand)
                off_rel = cand
            else:
                tr = load_json(cand)
                tr_rel = cand
        if off is None or tr is None:
            errors.append("%s missing off or trace record" % name)
            continue
        errors.extend(check_live_sources(tot["sources"]))
        errors.extend(check_live_sources(off["sources"], base_prefix="damping/cert"))
        errors.extend(check_live_sources(tr["sources"], base_prefix="damping/cert"))
        if off.get("arbprep_cache_sha256") != PINNED_ARBPREP_CONTENT_SHA256:
            errors.append("%s off arbprep_cache_sha256 mismatch" % name)
        if tr.get("arbprep_cache_sha256") != PINNED_ARBPREP_CONTENT_SHA256:
            errors.append("%s trace arbprep_cache_sha256 mismatch" % name)
        if tr.get("inf_N_boxes", 0) != 0:
            errors.append("%s inf_N_boxes != 0" % name)
        # S5 coverage precondition: c_E region inside {T_up > xi * T0} requires T_c > xi * T0_hi
        if "cE_region_Tc" not in tr or "T0_hi" not in tr:
            errors.append("%s missing cE_region_Tc or T0_hi" % name)
        elif not (Fr(tr["cE_region_Tc"]) > xi * Fr(tr["T0_hi"])):
            errors.append(
                "%s cE coverage precondition failed: Tc=%s <= xi*T0_hi=%s"
                % (name, tr["cE_region_Tc"], float(xi * Fr(tr["T0_hi"])))
            )
        subs = [(Fr(s["eta_lo"]), Fr(s["eta_hi"])) for s in tr["subcells"]]
        if subs[0][0] != eta_lo or subs[-1][1] != eta_hi or any(
            subs[i][1] != subs[i + 1][0] for i in range(len(subs) - 1)
        ):
            errors.append("%s subcell tiling gap/overlap" % name)
        if max(Fr(s["F_plus_S"]) for s in tr["subcells"]) > Fr(tr["sup_trace_bound"]):
            errors.append("%s sup_trace_bound < max F_plus_S" % name)
        B_q = Fr(tot["B_off_bw"])
        if B_q != Fr(off["bound"]):
            errors.append("%s B_off_bw != off.bound" % name)
        tr_q = Fr(tot["sup_trace_bound"])
        if tr_q != Fr(tr["sup_trace_bound"]):
            errors.append("%s sup_trace_bound != trace" % name)
        exact_q = B_q + tr_q
        if not (exact_q <= Fr(tot["sum_decimal_up_1e10"]) < 1 and tot.get("below_one") is True):
            errors.append("%s exact closure failed: %s" % (name, exact_q))
        if exact_q > worst_q:
            worst_q = exact_q
            worst_name = name
        cell_intervals.append((1 + eta_lo, 1 + eta_hi, "gate3:" + name))
        rows.append({
            "name": name,
            "x_lo": str(1 + eta_lo),
            "x_hi": str(1 + eta_hi),
            "xi": str(xi),
            "zeta": str(zeta),
            "adm_exact": adm,
            "adm_ceil4": ceil_dec(adm, 4),
            "B_off_exact": B_q,
            "B_off_ceil10": ceil_dec(B_q, 10),
            "trace_exact": tr_q,
            "trace_ceil10": ceil_dec(tr_q, 10),
            "total_exact": exact_q,
            "total_ceil10": ceil_dec(exact_q, 10),
            "margin_exact": Fr(1) - exact_q,
            "margin_floor10": floor_dec(Fr(1) - exact_q, 10),
            "cE_min": tr["cE_min"],
            "subcells": len(tr["subcells"]),
            "w_over_T0": str(tr["params"]["w_over_T0"]),
            "total_record": rel,
            "total_sha256": sha256_file(rpath(rel)),
            "off_record": off_rel,
            "trace_record": tr_rel,
        })
    try:
        strict_disjoint_tiling(cell_intervals, Fr(6, 5), Fr(5, 4), "gate3 [6/5, 5/4]")
    except Exception as exc:
        errors.append(str(exc))
    return {
        "regime": "gate3",
        "interval": ["6/5", "5/4"],
        "closed_left": False,
        "closed_right": True,
        "ok": len(errors) == 0,
        "errors": errors,
        "cells": len(SPECS),
        "cell_intervals": cell_intervals,
        "worst_cell": worst_name,
        "worst_bound_exact": worst_q,
        "worst_bound_ceil10": ceil_dec(worst_q, 10),
        "min_margin_exact": Fr(1) - worst_q,
        "min_margin_floor10": floor_dec(Fr(1) - worst_q, 10),
        "rows": rows,
        "provenance": "Colab L1024/nr512 (exact-Fr CW on stored .npz + local bit-exact subcell replays)",
    }


def _verify_single_phase2_v2_cell(rel, expected_n_res=None):
    """Exact-Fraction, provenance, and fail-closed .npz CW replay check for a Phase 2 v2 cell (Claude S4/S5/S10)."""
    rec = load_json(rel)
    errors = []
    xl, xh = Fr(rec["x_lo"]), Fr(rec["x_hi"])
    params = rec.get("params", {})
    n_res = int(params.get("n_res", 0))
    nr = int(params.get("nr", 0))
    if expected_n_res is not None and n_res != expected_n_res:
        errors.append("n_res=%d != expected %d" % (n_res, expected_n_res))
    if n_res not in (1, 2):
        errors.append("invalid n_res=%r" % (n_res,))
    elif not (xl > n_res ** 2 and xl < xh and xh < (n_res + 1) ** 2):
        errors.append("interval [%s,%s] outside ]%d,%d[" % (xl, xh, n_res ** 2, (n_res + 1) ** 2))
    if Fr(rec["eta_lo"]) != xl - 1 or Fr(rec["eta_hi"]) != xh - 1:
        errors.append("eta_lo/eta_hi mismatch")
    if not (rec.get("certified") is True and rec.get("below_one") is True):
        errors.append("not marked certified & below_one")
    if rec.get("arbprep_cache_sha256") != PINNED_ARBPREP_CONTENT_SHA256:
        errors.append("arbprep_cache_sha256 mismatch")

    srcs = rec.get("sources", {})
    for req_src in (
        "damping/embedded_cert/mid/phase2_v2/one_lambda_cell.py",
        "damping/embedded_cert/mid/phase2_v2/nc_strip.py",
    ):
        if req_src not in srcs:
            errors.append("record missing phase2_v2 source %s" % req_src)
    errors.extend(check_live_sources(srcs))

    mode_rows = rec.get("mode_subcells", {})
    modes_meta = rec.get("modes", {})
    comb = rec.get("combined_subcells", [])
    n_sub = len(comb)
    if n_sub == 0:
        errors.append("empty combined_subcells")
    exact_sup_strip = Fr(0)
    for n in range(1, n_res + 1):
        mk = "n%d" % n
        mrows = mode_rows.get(mk, [])
        if len(mrows) != n_sub:
            errors.append("mode %s subcell len %d != %d" % (mk, len(mrows), n_sub))
            continue
        if Fr(mrows[0]["x_lo"]) != xl or Fr(mrows[-1]["x_hi"]) != xh:
            errors.append("mode %s endpoints mismatch" % mk)
        for j, r in enumerate(mrows):
            if j > 0 and Fr(mrows[j - 1]["x_hi"]) != Fr(r["x_lo"]):
                errors.append("mode %s subcell gap/overlap at %d" % (mk, j))
            fq, sq, stq = Fr(r["F_sub"]), Fr(r["S_thin"]), Fr(r["S_strip"])
            if fq < 0 or sq < 0 or stq < 0 or stq < fq + sq:
                errors.append("mode %s subcell %d invalid strip values" % (mk, j))
        if Fr(modes_meta[mk]["sup_S_strip"]) < max(Fr(r["S_strip"]) for r in mrows):
            errors.append("mode %s sup_S_strip < max" % mk)

    if comb and not errors:
        if Fr(comb[0]["x_lo"]) != xl or Fr(comb[-1]["x_hi"]) != xh:
            errors.append("combined_subcells endpoints mismatch")
        for j, c in enumerate(comb):
            c_xl, c_xh = Fr(c["x_lo"]), Fr(c["x_hi"])
            if j > 0 and Fr(comb[j - 1]["x_hi"]) != c_xl:
                errors.append("combined_subcells gap/overlap at %d" % j)
            s_q = Fr(0)
            for n in range(1, n_res + 1):
                mk = "n%d" % n
                mr = mode_rows[mk][j]
                if Fr(mr["x_lo"]) != c_xl or Fr(mr["x_hi"]) != c_xh:
                    errors.append("cross-mode subcell endpoint mismatch at %d (%s)" % (j, mk))
                rv = Fr(mr["S_strip"])
                if Fr(c["S_strip_by_mode"][mk]) != rv:
                    errors.append("combined_subcells[%d] strip mismatch (%s)" % (j, mk))
                s_q += rv
            if Fr(c["S_strip_sum_up"]) < s_q:
                errors.append("combined_subcells[%d] S_strip_sum_up < exact sum" % j)
            if s_q > exact_sup_strip:
                exact_sup_strip = s_q

    cw_op_q = Fr(rec["cw_op_all"])
    exact_cw_q = Fr(rec["exact_cw_op_all"])
    if cw_op_q < 0 or exact_cw_q < 0:
        errors.append("negative CW bound")
    if Fr(rec["sup_S_strip_total"]) < exact_sup_strip:
        errors.append("sup_S_strip_total < exact_sup_strip")

    # Independent fail-closed exact-Fraction CW replay directly from archived .npz (Claude S4)
    cw_rep_q = None
    npz_rel = rec.get("npz_path")
    npz_sha = rec.get("npz_sha256")
    if not npz_rel or not _is_hex64(npz_sha):
        errors.append("missing or invalid npz_path/npz_sha256")
    else:
        npz_abs = rpath(npz_rel)
        if not os.path.isfile(npz_abs):
            errors.append("missing archived npz %s" % npz_rel)
        elif sha256_file(npz_abs) != npz_sha:
            errors.append("npz_sha256 mismatch on %s" % npz_rel)
        else:
            z = np.load(npz_abs, allow_pickle=False)
            req_mat = ("U_R1", "U_Rc", "U_K_sum") + tuple("U_K%d" % n for n in range(1, n_res + 1))
            npz_ok = True
            for k in req_mat:
                if k not in z:
                    errors.append("missing array %s in %s" % (k, npz_rel))
                    npz_ok = False
                else:
                    arr = z[k]
                    if arr.shape != (nr, nr) or arr.dtype != np.float64 or not (np.all(np.isfinite(arr)) and np.all(arr >= 0.0)):
                        errors.append("invalid matrix %s in %s" % (k, npz_rel))
                        npz_ok = False
                    elif not np.array_equal(arr, arr.T):
                        errors.append("non-symmetric matrix %s in %s" % (k, npz_rel))
                        npz_ok = False
            if "D" not in z:
                errors.append("missing D in %s" % npz_rel)
                npz_ok = False
            else:
                D = z["D"]
                if D.shape != (nr,) or D.dtype != np.float64 or not (np.all(np.isfinite(D)) and np.all(D >= 0.0)):
                    errors.append("invalid D in %s" % npz_rel)
                    npz_ok = False
            if npz_ok:
                uk_chk = np.zeros((nr, nr), dtype=np.float64)
                for n in range(1, n_res + 1):
                    uk_chk = _up(uk_chk + z["U_K%d" % n])
                if not np.all(z["U_K_sum"] >= uk_chk):
                    errors.append("U_K_sum < directed sum of U_Kn in %s" % npz_rel)
                else:
                    U_all = _up(_up(z["U_R1"] + z["U_Rc"]) + z["U_K_sum"])
                    A_all = _up(_up(D[:, None] * U_all) * D[None, :])
                    cw_rep_q = _exact_cw_from_matrix(A_all)
                    if not (cw_rep_q + exact_sup_strip < 1):
                        errors.append("replayed exact-Fr CW + strip >= 1 (%s)" % ceil_dec(cw_rep_q + exact_sup_strip, 10))
                    if abs(cw_rep_q - cw_op_q) > Fr(1, 10 ** 10):
                        errors.append("replayed exact-Fr CW differs from stored cw_op_all by > 1e-10")

    cw_eff_q = max(cw_op_q, exact_cw_q, cw_rep_q) if cw_rep_q is not None else max(cw_op_q, exact_cw_q)
    tot_q = cw_eff_q + exact_sup_strip
    if Fr(rec["total_float_up"]) < max(cw_op_q, exact_cw_q) + exact_sup_strip or Fr(rec["total_decimal_up_1e10"]) < tot_q:
        errors.append("stored total < exact total")
    if not (tot_q < 1 and Fr(rec["total_decimal_up_1e10"]) < 1):
        errors.append("total >= 1 (%s)" % ceil_dec(tot_q, 10))
    return {
        "ok": len(errors) == 0,
        "errors": errors,
        "path": rel,
        "x_lo": xl,
        "x_hi": xh,
        "n_res": n_res,
        "n_lat": params.get("n_lat"),
        "nr": nr,
        "npz_path": npz_rel,
        "npz_sha256": npz_sha,
        "npz_replayed": cw_rep_q is not None,
        "cw_exact": cw_eff_q,
        "cw_replayed_exact": cw_rep_q,
        "strip_exact": exact_sup_strip,
        "total_exact": tot_q,
        "total_ceil10": ceil_dec(tot_q, 10),
        "margin_exact": Fr(1) - tot_q,
        "margin_floor10": floor_dec(Fr(1) - tot_q, 10),
    }


def verify_phase2_v2(p2_v2_manifest):
    """Regimes 4a ([5/4, 79/20], n_res=1) & 4b ([9/2, 34/5], n_res=2) with .npz CW replay & strict disjoint tiling."""
    errors = list(p2_v2_manifest["errors"])
    n1_cands, n2_cands = [], []
    for rel_p, _h in p2_v2_manifest["entries"]:
        if not rel_p.endswith(".json"):
            continue
        d = load_json(rel_p)
        if not (isinstance(d, dict) and "x_lo" in d and "x_hi" in d and "params" in d and "cw_op_all" in d):
            continue
        if not d.get("certified"):
            errors.append("%s not certified" % rel_p)
            continue
        res = _verify_single_phase2_v2_cell(rel_p)
        if not res["ok"]:
            errors.append("%s: %s" % (rel_p, "; ".join(res["errors"])))
            continue
        if res["n_res"] == 1:
            n1_cands.append((res["x_lo"], res["x_hi"], res))
        elif res["n_res"] == 2:
            n2_cands.append((res["x_lo"], res["x_hi"], res))

    def _summarize_band(cands, xs, xe, label, idx_rel):
        try:
            chosen = strict_disjoint_tiling(cands, xs, xe, label)
        except Exception as exc:
            errors.append(str(exc))
            return None
        replayed = sum(1 for t in chosen if t[2]["npz_replayed"])
        if replayed != len(chosen):
            errors.append("%s: only %d/%d cells had .npz CW replayed" % (label, replayed, len(chosen)))
        if os.path.isfile(rpath(idx_rel)):
            sv = load_json(idx_rel)
            idx_paths = sorted(c["path"] for c in sv.get("cells", []))
            got_paths = sorted(t[2]["path"] for t in chosen)
            if idx_paths != got_paths:
                errors.append("%s: cell list mismatch vs %s" % (label, idx_rel))
        worst = max(chosen, key=lambda t: t[2]["total_exact"])[2]
        return {
            "interval": [str(xs), str(xe)],
            "cells": len(chosen),
            "npz_replayed_count": replayed,
            "cell_intervals": [(t[0], t[1], "phase2_v2:" + os.path.basename(t[2]["path"])) for t in chosen],
            "worst_cell": [str(worst["x_lo"]), str(worst["x_hi"]), worst["path"]],
            "worst_bound_exact": worst["total_exact"],
            "worst_bound_ceil10": worst["total_ceil10"],
            "min_margin_exact": worst["margin_exact"],
            "min_margin_floor10": worst["margin_floor10"],
            "lattices": sorted(set((t[2]["n_lat"], t[2]["nr"]) for t in chosen)),
            "chosen": [t[2] for t in chosen],
        }

    b_n1 = _summarize_band(
        n1_cands, Fr(5, 4), Fr(79, 20), "phase2_v2_n1 [5/4, 79/20]",
        "damping/embedded_cert/mid/phase2_v2/records/verified_sweep_n1.json",
    )
    b_n2 = _summarize_band(
        n2_cands, Fr(9, 2), Fr(34, 5), "phase2_v2_n2 [9/2, 34/5]",
        "damping/embedded_cert/mid/phase2_v2/records/verified_sweep_n2.json",
    )
    npz_total = (b_n1["npz_replayed_count"] if b_n1 else 0) + (b_n2["npz_replayed_count"] if b_n2 else 0)
    return {
        "status": "certified" if (len(errors) == 0 and b_n1 and b_n2) else "failed",
        "ok": (len(errors) == 0 and b_n1 is not None and b_n2 is not None),
        "errors": errors,
        "npz_replayed_count": npz_total,
        "n1": b_n1,
        "n2": b_n2,
        "provenance": "Colab L512/nr256 sweep + 36/36 local exact-Fr .npz CW replay (zero BLAS)",
    }


def verify_thresh4_v2():
    """Regime 5: [79/20, 9/2] (4*Sigma bridge v2, 6 strictly disjoint cells + 6/6 exact-Fr .npz CW replay)."""
    T4_DIR = "damping/embedded_cert/mid/phase2_t4_v2/records/"
    FILES = [
        ("c1", T4_DIR + "thresh4_L512_c1_3p95_4p00.json", "left", Fr(79, 20), Fr(4)),
        ("c2", T4_DIR + "thresh4_L512_c2_4p00_4p08.json", "right", Fr(4), Fr(102, 25)),
        ("c3", T4_DIR + "thresh4_L512_c3_4p08_4p20.json", "right", Fr(102, 25), Fr(21, 5)),
        ("c4", T4_DIR + "thresh4_L512_c4_4p20_4p30.json", "right", Fr(21, 5), Fr(43, 10)),
        ("c5", T4_DIR + "thresh4_L512_c5_4p30_4p40.json", "right", Fr(43, 10), Fr(22, 5)),
        ("c6", T4_DIR + "thresh4_L512_c6_4p40_4p50.json", "right", Fr(22, 5), Fr(9, 2)),
    ]
    errors = []
    worst_q = Fr(0)
    worst_name = None
    rows = []
    cell_intervals = []
    covers_4_left = False
    covers_4_right = False
    npz_replayed = 0
    for name, rel, exp_reg, exp_lo, exp_hi in FILES:
        rec = load_json(rel)
        p = rec["params"]
        lo, hi = Fr(p["lam_lo"]), Fr(p["lam_hi"])
        nr = int(p["nr"])
        if rec.get("regime") != exp_reg or lo != exp_lo or hi != exp_hi:
            errors.append("%s regime/endpoint mismatch" % name)
        if rec.get("arbprep_cache_sha256") != PINNED_ARBPREP_CONTENT_SHA256:
            errors.append("%s arbprep_cache_sha256 mismatch" % name)
        srcs = rec.get("sources", {})
        for req_src in (
            "damping/embedded_cert/mid/phase2_t4_v2/thresh4_cert.py",
            "damping/embedded_cert/mid/phase2_t4_v2/nc_strip.py",
        ):
            if req_src not in srcs:
                errors.append("%s missing phase2_t4_v2 source %s" % (name, req_src))
        errors.extend(check_live_sources(srcs))
        if exp_reg == "left" and hi == Fr(4):
            covers_4_left = True
        if exp_reg == "right" and lo == Fr(4):
            covers_4_right = True
        if exp_reg == "right":
            xi2, zeta2 = Fr(p["xi2"]), Fr(p["zeta2"])
            if not ((hi / Fr(4)) * (xi2 + zeta2) ** 2 < 1):
                errors.append("%s mode-2 admissibility failed" % name)
            # Claude S5 coverage precondition: Tc2 > xi2 * T0_hi and Tc2 > xi2 * T0_lo
            m2 = rec.get("mode2_meta") or {}
            if "Tc2" not in m2 or "T0_hi" not in rec or "T0_lo" not in rec:
                errors.append("%s missing mode2_meta.Tc2 or T0_lo/T0_hi" % name)
            else:
                tc2_q = Fr(m2["Tc2"])
                if not (tc2_q > xi2 * Fr(rec["T0_hi"]) and tc2_q > xi2 * Fr(rec["T0_lo"])):
                    errors.append(
                        "%s mode-2 cE coverage precondition failed: Tc2=%s <= xi2*T0_hi=%s"
                        % (name, m2["Tc2"], float(xi2 * Fr(rec["T0_hi"])))
                    )
        else:
            xi2 = zeta2 = None
        subs = rec.get("subcells", [])
        if not subs or Fr(subs[0]["lam_lo"]) != lo or Fr(subs[-1]["lam_hi"]) != hi:
            errors.append("%s subcell endpoints mismatch" % name)
        exact_sup_paired = Fr(0)
        for j, sc in enumerate(subs):
            if j > 0 and Fr(subs[j - 1]["lam_hi"]) != Fr(sc["lam_lo"]):
                errors.append("%s subcell gap/overlap at %d" % (name, j))
            s1, tr2 = Fr(sc["S1_strip"]), Fr(sc["Tr_C2"])
            if s1 < 0 or tr2 < 0:
                errors.append("%s negative trace at subcell %d" % (name, j))
            if exp_reg == "left" and tr2 != 0:
                errors.append("%s nonzero Tr_C2 in left regime" % name)
            if s1 + tr2 > exact_sup_paired:
                exact_sup_paired = s1 + tr2
        if subs:
            if Fr(rec["sup_S1_strip"]) < max(Fr(sc["S1_strip"]) for sc in subs):
                errors.append("%s sup_S1_strip < max subcell S1_strip" % name)
            if Fr(rec["sup_Tr_C2"]) < max(Fr(sc["Tr_C2"]) for sc in subs):
                errors.append("%s sup_Tr_C2 < max subcell Tr_C2" % name)

        # Independent fail-closed exact-Fraction CW replay from archived .npz (Claude S4)
        cw_q = Fr(rec["cw_exact_up"])
        npz_rel = rec.get("npz_path")
        npz_sha = rec.get("npz_sha256")
        cw_rep_q = None
        if not npz_rel or not _is_hex64(npz_sha):
            errors.append("%s missing or invalid npz_path/npz_sha256" % name)
        else:
            npz_abs = rpath(npz_rel)
            if not os.path.isfile(npz_abs):
                errors.append("%s missing companion .npz %s" % (name, npz_rel))
            elif sha256_file(npz_abs) != npz_sha:
                errors.append("%s npz_sha256 mismatch" % name)
            else:
                z = np.load(npz_abs, allow_pickle=False)
                npz_ok = True
                for k in ("U_R1", "U_Rc", "U_K1o"):
                    if k not in z:
                        errors.append("%s missing %s in %s" % (name, k, npz_rel))
                        npz_ok = False
                    else:
                        arr = z[k]
                        if arr.shape != (nr, nr) or arr.dtype != np.float64 or not (np.all(np.isfinite(arr)) and np.all(arr >= 0.0)):
                            errors.append("%s invalid matrix %s in %s" % (name, k, npz_rel))
                            npz_ok = False
                        elif not np.array_equal(arr, arr.T):
                            errors.append("%s non-symmetric matrix %s in %s" % (name, k, npz_rel))
                            npz_ok = False
                for k, pos_strict in (("D", False), ("cw_v", True)):
                    if k not in z:
                        errors.append("%s missing %s in %s" % (name, k, npz_rel))
                        npz_ok = False
                    else:
                        vec = z[k]
                        ok_sign = np.all(vec > 0.0) if pos_strict else np.all(vec >= 0.0)
                        if vec.shape != (nr,) or vec.dtype != np.float64 or not (np.all(np.isfinite(vec)) and ok_sign):
                            errors.append("%s invalid vector %s in %s" % (name, k, npz_rel))
                            npz_ok = False
                if npz_ok:
                    U_all = _up(_up(z["U_R1"] + z["U_Rc"]) + z["U_K1o"])
                    D = z["D"]
                    A_all = _up(_up(D[:, None] * U_all) * D[None, :])
                    cw_rep_q = _exact_cw_from_matrix(A_all, v=z["cw_v"])
                    npz_replayed += 1
                    if cw_rep_q > cw_q or abs(cw_rep_q - cw_q) > Fr(1, 2 ** 50):
                        errors.append(
                            "%s replayed exact-Fr CW inconsistent with cw_exact_up (%r vs %r)"
                            % (name, float(cw_rep_q), float(cw_q))
                        )
                    cw_q = max(cw_q, cw_rep_q)

        tot_q = cw_q + exact_sup_paired
        if not (tot_q < 1 and Fr(rec["total_decimal_up_1e10"]) >= tot_q and rec.get("below_one") is True):
            errors.append("%s closure failed: %s" % (name, tot_q))
        if tot_q > worst_q:
            worst_q = tot_q
            worst_name = name
        cell_intervals.append((lo, hi, "thresh4_v2:" + name))
        rows.append({
            "name": name,
            "regime": exp_reg,
            "x_lo": str(lo),
            "x_hi": str(hi),
            "xi2": str(xi2) if xi2 is not None else None,
            "zeta2": str(zeta2) if zeta2 is not None else None,
            "ncell": len(subs),
            "cw_exact": cw_q,
            "cw_ceil10": ceil_dec(cw_q, 10),
            "cw_replayed": cw_rep_q is not None,
            "npz_path": npz_rel,
            "npz_sha256": npz_sha,
            "sup_S1_exact": Fr(rec["sup_S1_strip"]),
            "sup_S1_ceil10": ceil_dec(Fr(rec["sup_S1_strip"]), 10),
            "sup_TrC2_exact": Fr(rec["sup_Tr_C2"]),
            "sup_TrC2_ceil10": ceil_dec(Fr(rec["sup_Tr_C2"]), 10),
            "total_exact": tot_q,
            "total_ceil10": ceil_dec(tot_q, 10),
            "margin_exact": Fr(1) - tot_q,
            "margin_floor10": floor_dec(Fr(1) - tot_q, 10),
            "record": rel,
            "record_sha256": sha256_file(rpath(rel)),
        })
    if not (covers_4_left and covers_4_right):
        errors.append("exact 4*Sigma not bridged from both sides")
    if npz_replayed != len(FILES):
        errors.append("thresh4_v2: only %d/%d .npz matrices replayed" % (npz_replayed, len(FILES)))
    try:
        strict_disjoint_tiling(cell_intervals, Fr(79, 20), Fr(9, 2), "thresh4_v2 [79/20, 9/2]")
    except Exception as exc:
        errors.append(str(exc))
    return {
        "regime": "thresh4_v2",
        "interval": ["79/20", "9/2"],
        "closed_left": True,
        "closed_right": True,
        "covers_exact_4Sigma": covers_4_left and covers_4_right,
        "ok": len(errors) == 0,
        "errors": errors,
        "cells": len(FILES),
        "npz_replayed_count": npz_replayed,
        "cell_intervals": cell_intervals,
        "worst_cell": worst_name,
        "worst_bound_exact": worst_q,
        "worst_bound_ceil10": ceil_dec(worst_q, 10),
        "min_margin_exact": Fr(1) - worst_q,
        "min_margin_floor10": floor_dec(Fr(1) - worst_q, 10),
        "rows": rows,
        "provenance": "100% local Mac ARM64 (L512/nr256, 6/6 exact-Fr .npz CW replayed, zero BLAS)",
    }


def verify_cells_v3(mres):
    """Regime 6: [34/5, 800] — unified strictly-disjoint local ARM64 scalar-trace tiling (cells_v3).

    Enforces MF-1 (additive mixed-box bound), S9 (tail/v3/supm_cert.py pinned to src_v3/qeval.py),
    S10 (O1/O2/OZ >= 0 assertions & NaN/zero-rounding guards), SF-2 (hard-pinned manifest),
    SF-3 (archived local L512 & L1024 cache hashes), and Minor 4 (strict disjoint-interior tiling).
    """
    cache_res = verify_cellbox_caches()
    errors = list(cache_res["errors"]) + list(mres["errors"])
    if not mres["exists"]:
        return {
            "regime": "cells_v3",
            "status": "missing",
            "interval": ["34/5", "800"],
            "closed_left": True,
            "closed_right": True,
            "ok": False,
            "errors": errors,
            "caches": cache_res,
            "manifest": mres,
            "total_cells": 0,
            "cell_intervals": [],
        }

    verified_caches = cache_res["caches"]
    lm = load_json(PINNED_LEMMA_M_JSON)
    a1_q = Fr(lm["A1_upper"])
    if a1_q != PINNED_LEMMA_M_A1_FR:
        errors.append("Lemma M A1_upper mismatch")

    cells_base = "damping/tail/cells_v3"
    live_src_cache = {}
    allowed_csha_by_nlat = {n_lat: c["content_sha256"] for n_lat, c in verified_caches.items()}

    cell_paths = [
        rel
        for rel, _h in mres["entries"]
        if rel.endswith(".json")
        and "/records/cells/" in rel.replace("\\", "/")
        and os.path.basename(rel).startswith("cell_")
    ]
    if not cell_paths:
        errors.append("no cell_*.json records found in FREEZE_CELLS_V3_MANIFEST.sha256")

    items = []
    for rel_root in cell_paths:
        rec = load_json(rel_root)
        errs = []
        xl, xh = Fr(rec["x_lo"]), Fr(rec["x_hi"])
        beta = Fr(rec["beta"])
        if not (xl < xh and beta > 0):
            errs.append("invalid [x_lo, x_hi] or beta")
        if rec.get("certified") is not True or rec.get("failures") != []:
            errs.append("not certified or nonempty failures")
        if rec.get("arbprep_cache_sha256") != PINNED_ARBPREP_CONTENT_SHA256:
            errs.append("arbprep_cache_sha256 mismatch")
        if Fr(rec["A1_upper"]) != a1_q:
            errs.append("A1_upper mismatch")

        # Strict local archived cellbox cache verification (SF-3)
        lat = rec.get("lattice", {})
        n_lat = int(lat.get("n_lat", -1))
        if n_lat not in verified_caches:
            errs.append("unexpected lattice n_lat=%r" % (n_lat,))
        else:
            cspec = verified_caches[n_lat]
            if int(lat.get("nr", -1)) != cspec["nr"] or int(lat.get("lev", -1)) != cspec["lev"]:
                errs.append("lattice spec mismatch: %r" % (lat,))
            if rec.get("cellbox") != cspec["filename"]:
                errs.append("cellbox filename mismatch: %r != %r" % (rec.get("cellbox"), cspec["filename"]))
            if rec.get("cellbox_content_sha256") != allowed_csha_by_nlat[n_lat]:
                errs.append(
                    "cellbox_content_sha256 mismatch: rec=%s archived=%s"
                    % (rec.get("cellbox_content_sha256"), allowed_csha_by_nlat[n_lat])
                )

        # Live sources check (enforcing cells_v3 code + tail/v3 Lemma M pin!)
        srcs = rec.get("sources", {})
        for req_src in (
            "damping/tail/cells_v3/lemmaB.py",
            "damping/tail/v3/supm_cert.py",
            PINNED_LEMMA_M_JSON,
        ):
            if req_src not in srcs:
                errs.append("record missing required v3 source %s" % req_src)
        for sk, sh in srcs.items():
            if sk not in live_src_cache:
                cand = sk if os.path.exists(rpath(sk)) else os.path.join(cells_base, sk)
                live_src_cache[sk] = sha256_file(rpath(cand)) if os.path.exists(rpath(cand)) else None
            if live_src_cache[sk] != sh:
                errs.append("source hash mismatch: %s" % sk)

        per_n = rec.get("per_n", [])
        if not per_n:
            errs.append("empty per_n")
        for row in per_n:
            if int(row.get("fail_boxes", 0)) != 0:
                errs.append("fail_boxes != 0 for n=%s" % row.get("n"))
            if Fr(row["bound"]) < 0:
                errs.append("negative bound for n=%s" % row.get("n"))

        sxl = sqrt_dn_exact_bound(xl)
        sup_tr_q = Fr(rec["sup_trace_bound"])
        sum_per_n_q = sum((Fr(row["bound"]) for row in per_n), Fr(0))
        if sup_tr_q < sum_per_n_q:
            errs.append("sup_trace_bound < sum(per_n)")
        lhs_q = a1_q / (beta * Fr(sxl)) + sup_tr_q
        if not (lhs_q < 1):
            errs.append("exact lhs >= 1 (%s)" % ceil_dec(lhs_q, 10))
        c10 = ceil_dec(lhs_q, 10)
        if Fr(rec["criterion_lhs_ceil10"]) < lhs_q or Fr(rec["criterion_lhs"]) < lhs_q:
            errs.append("stored criterion_lhs below exact lhs")

        z0_events = rec.get("z0_events", [])
        z0_boxes = sum(len(ev.get("boxes", [])) for ev in z0_events)
        z0_part = sum((Fr(ev.get("z0_part", 0.0)) for ev in z0_events), Fr(0))
        z0_modes = [int(ev["n"]) for ev in z0_events]
        if errs:
            errors.append("cells_v3 %s: %s" % (rel_root, "; ".join(errs)))
        else:
            items.append((
                xl,
                xh,
                {
                    "path": rel_root,
                    "x_lo": xl,
                    "x_hi": xh,
                    "beta": str(beta),
                    "n_lat": n_lat,
                    "nr": int(lat["nr"]),
                    "used_z0": z0_boxes > 0,
                    "z0_runner": "damping/tail/cells_v3/lemmaZ0.py" in srcs,
                    "z0_boxes": z0_boxes,
                    "z0_part_exact": z0_part,
                    "z0_part_ceil6": ceil_dec(z0_part, 6),
                    "z0_modes": z0_modes,
                    "cellbox_content_sha256": rec["cellbox_content_sha256"],
                    "sup_trace_exact": sup_tr_q,
                    "lhs_exact": lhs_q,
                    "lhs_ceil10": c10,
                    "margin_exact": Fr(1) - lhs_q,
                    "margin_floor10": floor_dec(Fr(1) - lhs_q, 10),
                },
            ))

    idx_rel = "damping/tail/cells_v3/records/cells_v3_verified.json"
    if os.path.exists(rpath(idx_rel)):
        sv = load_json(idx_rel)
        idx_files = sorted(os.path.join(cells_base, c["file"]) for c in sv.get("cells", []))
        if idx_files != sorted(cell_paths):
            errors.append(
                "cells_v3_verified.json cell list (%d) != manifest cell list (%d)"
                % (len(idx_files), len(cell_paths))
            )

    chosen = []
    try:
        chosen = strict_disjoint_tiling(items, Fr(34, 5), Fr(800), "cells_v3 [34/5, 800]")
    except Exception as exc:
        errors.append(str(exc))

    if not chosen:
        return {
            "regime": "cells_v3",
            "status": "failed",
            "interval": ["34/5", "800"],
            "closed_left": True,
            "closed_right": True,
            "ok": False,
            "errors": errors,
            "caches": cache_res,
            "manifest": mres,
            "total_cells": 0,
            "cell_intervals": [],
        }

    worst = max(chosen, key=lambda t: t[2]["lhs_exact"])[2]
    z0_cells = [t[2] for t in chosen if t[2]["used_z0"]]
    l1024_cells = [t[2] for t in chosen if t[2]["n_lat"] == 1024]
    l512_cells = [t[2] for t in chosen if t[2]["n_lat"] == 512]
    cell_intervals = [(t[0], t[1], "cells_v3:" + os.path.basename(t[2]["path"])) for t in chosen]

    return {
        "regime": "cells_v3",
        "status": "certified" if len(errors) == 0 else "failed",
        "interval": ["34/5", "800"],
        "closed_left": True,
        "closed_right": True,
        "strict_disjoint": True,
        "ok": len(errors) == 0,
        "errors": errors,
        "caches": cache_res,
        "manifest": mres,
        "total_cells": len(chosen),
        "gate2_cells": len(chosen) - len(z0_cells),
        "z0_cells": len(z0_cells),
        "l512_cells": len(l512_cells),
        "l1024_cells": len(l1024_cells),
        "z0_rows": z0_cells,
        "l1024_rows": l1024_cells,
        "cell_intervals": cell_intervals,
        "worst_cell": [str(worst["x_lo"]), str(worst["x_hi"]), worst["path"]],
        "worst_bound_exact": worst["lhs_exact"],
        "worst_bound_ceil10": worst["lhs_ceil10"],
        "min_margin_exact": worst["margin_exact"],
        "min_margin_floor10": worst["margin_floor10"],
        "provenance": "100%% local Mac ARM64 (%d L512 + %d L1024; %d Lemma Z0; archived caches verified)"
        % (len(l512_cells), len(l1024_cells), len(z0_cells)),
    }


def verify_tail_v3():
    """Regime 7: [800, inf[ (S9+S10 hardened Uniform tail v3: unclamped shells + pinned src_v3 Lemma M)."""
    rec_rel = "damping/tail/v3/records/bwp_L160_Lam800_b1_v3_final.json"
    npz_rel = "damping/tail/v3/records/bwp_L160_Lam800_b1_v3_final.npz"
    d = load_json(rec_rel)
    lm = load_json(PINNED_LEMMA_M_JSON)
    errors = []
    if d.get("Lam_over_Sigma") != 800 or d.get("closes") is not True:
        errors.append("tail_v3 Lam_over_Sigma != 800 or closes != True")
    if d.get("n_window_inf") != 0 or d.get("flags") != {}:
        errors.append("tail_v3 n_window_inf != 0 or nonempty flags")
    if d.get("arbprep_sha256") != PINNED_ARBPREP_CONTENT_SHA256:
        errors.append("tail_v3 arbprep_sha256 mismatch")
    if lm.get("arbprep_sha256") != PINNED_ARBPREP_CONTENT_SHA256:
        errors.append("Lemma M arbprep_sha256 mismatch")
    for req_src in (
        "damping/tail/v3/bwp_cert.py",
        "damping/tail/v3/supm_cert.py",
        "damping/cert/src_v3/qeval.py",
    ):
        if req_src not in d.get("sources", {}):
            errors.append("tail_v3 record missing %s source" % req_src)
    errors.extend(check_live_sources(d["sources"]))
    # S9 direct provenance check: tail/v3/supm_cert.py directly imports & pins frozen src_v3/qeval.py
    v3_qeval_sha = sha256_file(rpath("damping/cert/src_v3/qeval.py"))
    if lm.get("sources", {}).get("damping/cert/src_v3/qeval.py") != v3_qeval_sha:
        errors.append(
            "Lemma M v3 qeval.py provenance mismatch vs frozen damping/cert/src_v3/qeval.py (%s != %s)"
            % (lm.get("sources", {}).get("damping/cert/src_v3/qeval.py"), v3_qeval_sha)
        )
    if "damping/tail/v3/supm_cert.py" not in lm.get("sources", {}):
        errors.append("Lemma M v3 record missing damping/tail/v3/supm_cert.py source")
    errors.extend(check_live_sources(lm["sources"]))

    # Independent exact-Fraction sum directly from .npz contrib array
    z = np.load(rpath(npz_rel), allow_pickle=False)
    contrib = z["contrib"]
    if not (np.all(np.isfinite(contrib)) and np.all(contrib >= 0.0) and contrib.size == d["nboxes"]):
        errors.append("tail_v3 npz contrib invalid")
        sum_c_q = Fr(0)
        bw_npz_q = Fr(0)
    else:
        sum_c_q = sum((Fr(float(x)) for x in contrib), Fr(0))
        bw_npz_q = Fr(8) * Fr(d["T0_hi"]) * sum_c_q
    bw_json_q = Fr(d["B_Wprime"])
    if bw_json_q < bw_npz_q:
        errors.append("json B_Wprime below exact npz sum")
    a1_q = Fr(d["A_beta"])
    if a1_q != Fr(lm["A1_upper"]):
        errors.append("tail_v3 A_beta != Lemma M A1_upper")
    if Fr(d["beta"]) != 1:
        errors.append("tail_v3 beta != 1 (A_beta = A_1 requires beta = 1)")
    if Fr(d["T0_hi"]) != Fr(lm["T0_hi"]):
        errors.append("tail_v3 T0_hi != Lemma M T0_hi")
    x_q = Fr(d["X"])
    tot_q = a1_q + max(bw_npz_q, bw_json_q) + x_q
    lam_q = Fr(d["Lam_over_Sigma"])
    if not (tot_q * tot_q < lam_q):
        errors.append("tail_v3 exact total^2 >= 800")
    sqrt_lam_dn = Fr(sqrt_dn_exact_bound(lam_q))
    margin_q = sqrt_lam_dn - tot_q
    headroom_q = lam_q - tot_q * tot_q
    ratio_q = tot_q / sqrt_lam_dn
    if not (ratio_q < 1):
        errors.append("tail_v3 ratio >= 1")
    return {
        "regime": "tail_v3",
        "interval": ["800", "inf"],
        "closed_left": True,
        "closed_right": False,
        "ok": len(errors) == 0,
        "errors": errors,
        "cells": 1,
        "n_lat": d["n_lat"],
        "n_nodes": d["n_nodes"],
        "nboxes": d["nboxes"],
        "ndiag": d["ndiag"],
        "sup_m_exact": Fr(lm["sup_m_upper"]),
        "sup_m_bin64": repr(float(lm["sup_m_upper"])),
        "sup_m_ceil10": ceil_dec(Fr(lm["sup_m_upper"]), 10),
        "A1_exact": a1_q,
        "A1_bin64": repr(float(lm["A1_upper"])),
        "A1_ceil10": ceil_dec(a1_q, 10),
        "BWp_exact": max(bw_npz_q, bw_json_q),
        "BWp_ceil10": ceil_dec(max(bw_npz_q, bw_json_q), 10),
        "X_exact": x_q,
        "X_ceil10": ceil_dec(x_q, 10),
        "c_top_min": d["c_top_min"],
        "total_exact": tot_q,
        "total_ceil10": ceil_dec(tot_q, 10),
        "sqrt_Lam_dn": sqrt_lam_dn,
        "sqrt_Lam_floor10": floor_dec(sqrt_lam_dn, 10),
        "margin_exact": margin_q,
        "margin_floor10": floor_dec(margin_q, 10),
        "headroom_exact": headroom_q,
        "headroom_floor10": floor_dec(headroom_q, 10),
        "ratio_exact": ratio_q,
        "ratio_ceil10": ceil_dec(ratio_q, 10),
        "record": rec_rel,
        "record_sha256": sha256_file(rpath(rec_rel)),
        "npz_sha256": sha256_file(rpath(npz_rel)),
        "lemma_m_record": PINNED_LEMMA_M_JSON,
        "lemma_m_sha256": sha256_file(rpath(PINNED_LEMMA_M_JSON)),
        "provenance": "100% local Mac ARM64 (v3 S9+S10 hardened unclamped shells, n_lat=160, exact-Fr .npz closure verified)",
    }


def verify_rage():
    """Step 3: RAGE decay without point mass (analytic proof)."""
    rel = "damping/rage/RAGE.md"
    fp = rpath(rel)
    errors = []
    h = sha256_file(fp) if os.path.exists(fp) else None
    if h != PINNED_RAGE_MD_SHA256:
        errors.append("RAGE.md sha256 mismatch: got %s expected %s" % (h, PINNED_RAGE_MD_SHA256))
    return {
        "regime": "rage_step3",
        "ok": len(errors) == 0,
        "errors": errors,
        "path": rel,
        "sha256": h,
        "provenance": "Pure analytic proof (0 computer assistance; reviewed ACCEPT)",
    }


def run_all_checks():
    """Run every manifest, cache, provenance, .npz CW replay, and strict disjoint-tiling check across ]0, inf[."""
    manifests = {}
    all_errors = []
    for name, rel, base, exp_cnt, exp_sha in MANIFEST_SPECS:
        m = verify_manifest(
            name,
            rel,
            base_rel=base,
            expected_count=exp_cnt,
            expected_sha256=exp_sha,
            require_pin=True,
        )
        manifests[name] = m
        if not m["ok"]:
            all_errors.extend(["manifest %s: %s" % (name, e) for e in m["errors"]])

    step1 = verify_step1_v4()
    step2 = verify_step2_v6(t0_hi_ref=step1["T0_hi"])
    gate3 = verify_gate3()
    phase2 = verify_phase2_v2(manifests["PHASE2_V2"])
    thresh4 = verify_thresh4_v2()
    cells_v3 = verify_cells_v3(manifests["CELLS_V3"])
    tail_v3 = verify_tail_v3()
    rage = verify_rage()

    for name, obj in [
        ("step1_v4", step1),
        ("step2_v6", step2),
        ("gate3", gate3),
        ("phase2_v2", phase2),
        ("thresh4_v2", thresh4),
        ("cells_v3", cells_v3),
        ("tail_v3", tail_v3),
        ("rage_step3", rage),
    ]:
        if not obj["ok"]:
            all_errors.extend(["%s: %s" % (name, e) for e in obj["errors"]])

    # Global exact-Fraction seam verification across ]0, inf[ (8 contiguous regimes)
    seam_links = [
        ("step1_v4", Fr(0), Fr(1), step1["ok"]),
        ("step2_v6", Fr(1), Fr(6, 5), step2["ok"]),
        ("gate3", Fr(6, 5), Fr(5, 4), gate3["ok"]),
        ("phase2_v2_n1", Fr(5, 4), Fr(79, 20), phase2["ok"] and phase2["n1"] is not None),
        ("thresh4_v2", Fr(79, 20), Fr(9, 2), thresh4["ok"] and thresh4["covers_exact_4Sigma"]),
        ("phase2_v2_n2", Fr(9, 2), Fr(34, 5), phase2["ok"] and phase2["n2"] is not None),
        ("cells_v3", Fr(34, 5), Fr(800), cells_v3["status"] == "certified" and cells_v3["ok"]),
        ("tail_v3", Fr(800), None, tail_v3["ok"]),
    ]
    for i in range(len(seam_links) - 1):
        if seam_links[i][2] != seam_links[i + 1][1]:
            all_errors.append(
                "SEAM MISMATCH between %s (%s) and %s (%s)"
                % (seam_links[i][0], seam_links[i][2], seam_links[i + 1][0], seam_links[i + 1][1])
            )

    # Global strict disjoint-interior tiling check across every individual cell (Minor 4)
    total_bounded_cells = 0
    if step1["ok"] and step2["ok"] and gate3["ok"] and phase2["ok"] and thresh4["ok"] and cells_v3["ok"]:
        all_bounded_cells = (
            step1["cell_intervals"]
            + step2["cell_intervals"]
            + gate3["cell_intervals"]
            + phase2["n1"]["cell_intervals"]
            + thresh4["cell_intervals"]
            + phase2["n2"]["cell_intervals"]
            + cells_v3["cell_intervals"]
        )
        total_bounded_cells = len(all_bounded_cells)
        try:
            strict_disjoint_tiling(all_bounded_cells, Fr(0), Fr(800), "global [0, 800]")
        except Exception as exc:
            all_errors.append("GLOBAL TILING [0, 800]: %s" % exc)

    npz_cw_replayed_total = phase2["npz_replayed_count"] + thresh4["npz_replayed_count"]
    full_0_inf_certified = all(x[3] for x in seam_links) and len(all_errors) == 0 and rage["ok"]

    return {
        "ok": full_0_inf_certified,
        "full_0_inf_certified": full_0_inf_certified,
        "cells_v3_status": cells_v3["status"],
        "strict_disjoint_enforced": True,
        "npz_cw_replayed_total": npz_cw_replayed_total,
        "total_cells_0_inf": total_bounded_cells + tail_v3["cells"],
        "errors": all_errors,
        "seams": [s for s, _ in SEAMS] + ["inf"],
        "manifests": manifests,
        "step1_v4": step1,
        "step2_v6": step2,
        "gate3": gate3,
        "phase2_v2": phase2,
        "thresh4_v2": thresh4,
        "cells_v3": cells_v3,
        "tail_v3": tail_v3,
        "rage": rage,
    }


def _json_safe(obj):
    if isinstance(obj, Fr):
        return str(obj)
    if isinstance(obj, dict):
        return {k: _json_safe(v) for k, v in obj.items() if k not in ("entries", "cell_intervals")}
    if isinstance(obj, list):
        return [_json_safe(x) for x in obj]
    if isinstance(obj, tuple):
        return [_json_safe(x) for x in obj]
    return obj


def main():
    ap = argparse.ArgumentParser(description="Verify all frozen ]0, inf[ certificates and hard-pinned manifests.")
    ap.add_argument("--out", default="", help="Optional path to write JSON verification report.")
    args = ap.parse_args()

    res = run_all_checks()

    print("=== HARD-PINNED MANIFEST INTEGRITY (SF-2: 7/7 MANIFESTS) ===")
    for name, m in res["manifests"].items():
        if m["exists"]:
            st = "OK" if m["ok"] else "FAIL"
            pin_s = "PINNED" if m["pinned"] else "UNPINNED"
            print(
                "  %-14s %4d/%-4d %-6s %-8s sha256=%s"
                % (name, m["files_ok"], m["files_total"], st, pin_s, m["sha256"][:12])
            )
        else:
            print("  %-14s    -      MISSING (FAIL)" % (name,))

    print("\n=== ARCHIVED LOCAL ARM64 CELLBOX CACHES (SF-3: cells_v3) ===")
    for n_lat, c in sorted(res["cells_v3"]["caches"]["caches"].items()):
        print(
            "  L%-4d nr=%-3d  file=%s  content=%s  nb=%d"
            % (n_lat, c["nr"], c["file_sha256"][:12], c["content_sha256"][:12], c["nb"])
        )

    print("\n=== ]0, inf[ STRICT DISJOINT-INTERIOR EXACT-FRACTION COVERAGE (8 REGIMES) ===")
    print("  ]0, 1]         step1_v4   : %s (1 rec, <= %s)" % (
        "OK" if res["step1_v4"]["ok"] else "FAIL", res["step1_v4"]["worst_bound_ceil10"]))
    print("  ]1, 6/5]       step2_v6   : %s (%d cells, T-row=%s, worst <= %s)" % (
        "OK" if res["step2_v6"]["ok"] else "FAIL",
        res["step2_v6"]["cells"],
        res["step2_v6"]["t_row_verified"],
        res["step2_v6"]["worst_bound_ceil10"]))
    print("  ]6/5, 5/4]     gate3      : %s (%d cells, worst <= %s)" % (
        "OK" if res["gate3"]["ok"] else "FAIL", res["gate3"]["cells"], res["gate3"]["worst_bound_ceil10"]))
    if res["phase2_v2"]["ok"]:
        print("  [5/4, 79/20]   phase2_n1  : OK (%d cells, %d/%d .npz CW replayed, worst <= %s)" % (
            res["phase2_v2"]["n1"]["cells"],
            res["phase2_v2"]["n1"]["npz_replayed_count"],
            res["phase2_v2"]["n1"]["cells"],
            res["phase2_v2"]["n1"]["worst_bound_ceil10"]))
    else:
        print("  [5/4, 79/20]   phase2_n1  : FAIL")
    print("  [79/20, 9/2]   thresh4_v2 : %s (%d cells, %d/%d .npz CW replayed, exact 4Sigma=%s, worst <= %s)" % (
        "OK" if res["thresh4_v2"]["ok"] else "FAIL",
        res["thresh4_v2"]["cells"],
        res["thresh4_v2"]["npz_replayed_count"],
        res["thresh4_v2"]["cells"],
        res["thresh4_v2"]["covers_exact_4Sigma"],
        res["thresh4_v2"]["worst_bound_ceil10"]))
    if res["phase2_v2"]["ok"]:
        print("  [9/2, 34/5]    phase2_n2  : OK (%d cells, %d/%d .npz CW replayed, worst <= %s)" % (
            res["phase2_v2"]["n2"]["cells"],
            res["phase2_v2"]["n2"]["npz_replayed_count"],
            res["phase2_v2"]["n2"]["cells"],
            res["phase2_v2"]["n2"]["worst_bound_ceil10"]))
    else:
        print("  [9/2, 34/5]    phase2_n2  : FAIL")
    if res["cells_v3"]["status"] == "certified":
        cv = res["cells_v3"]
        print("  [34/5, 800]    cells_v3   : %s (%d cells = %d L512 + %d L1024, %d Z0, 0 overlaps, worst <= %s)" % (
            "OK" if cv["ok"] else "FAIL",
            cv["total_cells"], cv["l512_cells"], cv["l1024_cells"], cv["z0_cells"], cv["worst_bound_ceil10"]))
    else:
        print("  [34/5, 800]    cells_v3   : %s (archived local L512 & L1024 caches %s)" % (
            res["cells_v3"]["status"].upper(),
            "OK" if res["cells_v3"]["caches"]["ok"] else "FAIL"))
    print("  [800, inf[     tail_v3    : %s (12,571 boxes, total <= %s < %s, margin >= %s)" % (
        "OK" if res["tail_v3"]["ok"] else "FAIL",
        res["tail_v3"]["total_ceil10"], res["tail_v3"]["sqrt_Lam_floor10"], res["tail_v3"]["margin_floor10"]))
    print("  Step 3         RAGE.md    : %s (sha256=%s)" % (
        "OK" if res["rage"]["ok"] else "FAIL", (res["rage"]["sha256"] or "")[:12]))

    if res["errors"]:
        print("\nERRORS (%d):" % len(res["errors"]), file=sys.stderr)
        for e in res["errors"][:30]:
            print("  -", e, file=sys.stderr)

    if args.out:
        out_p = args.out if os.path.isabs(args.out) else os.path.join(os.getcwd(), args.out)
        os.makedirs(os.path.dirname(out_p) or ".", exist_ok=True)
        with open(out_p, "w", encoding="utf-8") as f:
            json.dump(_json_safe(res), f, indent=2)

    print("\nFINAL STATUS: full_0_inf_certified=%s, npz_cw_replayed=%d/42, total_cells=%d, ok=%s" % (
        res["full_0_inf_certified"], res["npz_cw_replayed_total"], res["total_cells_0_inf"], res["ok"]
    ))
    sys.exit(0 if res["ok"] else 1)


if __name__ == "__main__":
    main()
