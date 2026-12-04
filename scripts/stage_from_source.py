#!/usr/bin/env python3
"""Stage the clean standalone repository from the working landau-damping tree.

Read-only on SOURCE_ROOT: copies ONLY manifested / required files into this repo,
splitting compact text/code/JSON files into the Git working tree and large binary
artifacts (> BINARY_EXTS / large JSONLs) into SHA-256-pinned tarballs in
`release_dist/` for GitHub Releases and Zenodo archival.

Usage:
  python3 scripts/stage_from_source.py \
      --source /Users/maxf/projects/astrophysics-open-problems/theory-stretch/landau-damping

NOTE (4 December 2026). Since pull requests #1 and #2 this repository is AHEAD of the working
tree for paper_full/, README.md, KNOWN_ISSUES.md, damping/rage/RAGE.md, cert5/READ_LOG.md and
scripts/. Running this script copies the working-tree versions over them and rewrites
scripts/artifact_manifest.json. Copy those files back into the working tree first, and check
`git diff` afterwards.
"""
import argparse
import fnmatch
import hashlib
import json
import os
import shutil
import tarfile

REPO_ROOT = os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))

# Exact 7 hard-pinned certificate manifests (plus paper_full manifest)
MANIFESTS = [
    ("v4", "damping/cert/FREEZE_v4_MANIFEST.sha256", "damping/cert"),
    ("v6", "damping/embedded_cert/v6/FREEZE_v6_MANIFEST.sha256", "damping/embedded_cert/v6"),
    ("GATE3", "damping/embedded_cert/mid/FREEZE_GATE3_MANIFEST.sha256", "damping/embedded_cert/mid"),
    ("PHASE2_V2", "damping/embedded_cert/mid/phase2_v2/FREEZE_PHASE2_V2_MANIFEST.sha256", "."),
    ("THRESH4_V2", "damping/embedded_cert/mid/phase2_t4_v2/FREEZE_THRESH4_V2_MANIFEST.sha256", "."),
    ("CELLS_V3", "damping/tail/cells_v3/FREEZE_CELLS_V3_MANIFEST.sha256", "."),
    ("TAIL_V3", "damping/tail/v3/FREEZE_TAIL_V3_MANIFEST.sha256", "."),
    ("PAPER_FULL", "paper_full/FREEZE_PAPER_FULL_MANIFEST.sha256", "."),
]

# Additional standalone proof / period-monotonicity / transitive-input files
EXTRA_GIT_FILES = [
    "damping/rage/RAGE.md",
    "period/PROOFS.md",
    "period/cert/edge_sup_points_ext_2026-11-28.jsonl",
    "damping/cert/src_v3/qeval.py",
    "damping/cert/src_v3/arbprep.py",
    "damping/cert/src_v3/ivl.py",
    "damping/cert/src_v3/kernel.py",
    "damping/cert/src_v3/run.py",
    # Cited by hash in the paper's Tables 16-18 (or by path in Section 10) but listed in no manifest
    "damping/embedded_cert/boxwise_dec.py",
    "damping/embedded_cert/boxwise_off.py",
    "damping/embedded_cert/boxwise_v2.py",
    "damping/embedded_cert/threshold_cell.py",
    "damping/embedded_cert/theorem_T_sum.py",
    "damping/embedded_cert/logs/colab_emb3/records_boxwise_dec_A2d_L1024_nr512_ew.json",
    "damping/embedded_cert/logs/colab_emb3/records_boxwise_dec_A3_L1024_nr512_ew.json",
    "damping/cert/runs/v3_k3_2_L1024_nr512_ew.npz",  # binary: goes to the artifact tarball
    "damping/probe/out_grade_poly_a.jsonl",
    "damping/probe/out_grade_poly_b.jsonl",
    "damping/probe/out_grade_poly_c.jsonl",
]

# Programs and records of Sections 6, 8 and 9 of the paper (Theorems 1.4, 1.6 and 1.7), cited
# there by path, with the local modules they import. cert5/READ_LOG.md is published too but is
# not staged from here: the published copy has one absolute local path shortened.
EARLIER_CERT_FILES = [
    "cert/cover_n200000_2026-11-26.jsonl",
    "cert/points_n200000_2026-11-26.jsonl",
    "cert/run_cert.py",
    "cert2/cert2.py",
    "cert2/runs_point.jsonl",
    "cert3/algebra.py",
    "cert3/certify3.py",
    "cert3/cover_kings.jsonl",
    "cert3/cover_poly.jsonl",
    "cert3/king_ext/assemble_cover.py",
    "cert3/king_ext/launch_cover.py",
    "cert3/king_ext/merge_ext.py",
    "cert3/king_ext/records/cover_ext.jsonl",
    "cert3/king_ext/records/points_k1_probe.jsonl",
    "cert3/king_ext/run_cover_ext.py",
    "cert3/merge_cover3.py",
    "cert3/points3_2026-11-27.jsonl",
    "cert3/replay3.py",
    "cert3/run_cover3.py",
    "cert3/run_split3.py",
    "cert4/cert4.py",
    "cert4/results_n20000.jsonl",
    "cert5/README.md",
    "cert5/core.py",
    "cert5/cover.py",
    "cert5/logs/check_k1_1_postMF1.log",
    "cert5/logs/check_k1_2_postMF1.log",
    "cert5/logs/check_k3_2_SA64.log",
    "cert5/logs/check_k3_4_postMF1.log",
    "cert5/logs/check_k5_4_postMF1.log",
    "cert5/logs/check_k7_4_SA72.log",
    "cert5/records/cover_k1_1_summary.json",
    "cert5/records/cover_k1_2_summary.json",
    "cert5/records/cover_k3_2_SA64_summary.json",
    "cert5/records/cover_k3_4_summary.json",
    "cert5/records/cover_k5_4_summary.json",
    "cert5/records/cover_k7_4_SA72_summary.json",
    "cert5/steady.py",
    "period/cert/box_bracket.py",
    "period/cert/box_norm.py",
    "period/cert/check_cover_A2.py",
    "period/cert/check_cover_A2_k1_2026-11-28.log",
    "period/cert/check_cover_A2_k1_2_2026-11-28.log",
    "period/cert/check_cover_A2_k3_4_2026-11-28.log",
    "period/cert/check_cover_A2_k5_4_2026-11-28.log",
    "period/cert/corner.py",
    "period/cert/corner_2026-11-28.jsonl",
    "period/cert/corner_ext_2026-11-28.jsonl",
    "period/cert/cover_A2.py",
    "period/cert/cover_A2_k1_2026-11-28.log",
    "period/cert/cover_A2_k1_2_2026-11-28.log",
    "period/cert/cover_A2_k3_4_2026-11-28.log",
    "period/cert/cover_A2_k5_4_2026-11-28.log",
    "period/cert/edge_sup.py",
    "period/cert/edge_sup_k2_fail_2026-11-27.json",
    "period/cert/far.py",
    "probe/probe_output_2026-11-26.txt",
    "probe/probe_period.py",
    "cert5/records/cover_k1_1_A.jsonl",
    "cert5/records/cover_k1_1_B.jsonl",
    "cert5/records/cover_k1_2_A.jsonl",
    "cert5/records/cover_k1_2_B.jsonl",
    "cert5/records/cover_k3_2_SA64_A.jsonl",
    "cert5/records/cover_k3_2_SA64_B.jsonl",
    "cert5/records/cover_k3_4_A.jsonl",
    "cert5/records/cover_k3_4_B.jsonl",
    "cert5/records/cover_k5_4_A.jsonl",
    "cert5/records/cover_k5_4_B.jsonl",
    "cert5/records/cover_k7_4_SA72_A.jsonl",
    "cert5/records/cover_k7_4_SA72_B.jsonl",
    "period/cert/cover_A2_k1_2026-11-28.jsonl",
    "period/cert/cover_A2_k1_2_2026-11-28.jsonl",
    "period/cert/cover_A2_k3_4_2026-11-28.jsonl",
    "period/cert/cover_A2_k5_4_2026-11-28.jsonl",
    # trial polynomials named (with their hashes) by the cert3 and cert4 records
    "cert3/king_ext/trials/kings_0.75_d3222_w0.001.json",
    "cert3/king_ext/trials/kings_0.775_d3222_w0.001.json",
    "cert3/king_ext/trials/kings_0.825_d3222_w0.001.json",
    "cert3/king_ext/trials/kings_0.85_d3222_w0.001.json",
    "cert3/king_ext/trials/kings_0.875_d3222_w0.001.json",
    "cert3/king_ext/trials/kings_0.8_d3222_w0.001.json",
    "cert3/king_ext/trials/kings_0.925_d3222_w0.0007.json",
    "cert3/king_ext/trials/kings_0.95_d3222_w0.0005.json",
    "cert3/king_ext/trials/kings_0.975_d3222_w0.0005.json",
    "cert3/king_ext/trials/kings_0.9_d3222_w0.001.json",
    "cert3/king_ext/trials/kings_1_d3222_w0.0001.json",
    "cert3/king_ext/trials/kings_1_d3222_w0.0002.json",
    "cert3/king_ext/trials/kings_1_d3222_w0.0003.json",
    "cert3/king_ext/trials/kings_1_d3222_w0.0005.json",
    "cert3/trials/kings_0.02.json",
    "cert3/trials/kings_0.05.json",
    "cert3/trials/kings_0.1.json",
    "cert3/trials/kings_0.15.json",
    "cert3/trials/kings_0.2.json",
    "cert3/trials/kings_0.25.json",
    "cert3/trials/kings_0.3.json",
    "cert3/trials/kings_0.35.json",
    "cert3/trials/kings_0.4.json",
    "cert3/trials/kings_0.45.json",
    "cert3/trials/kings_0.5.json",
    "cert3/trials/kings_0.55.json",
    "cert3/trials/kings_0.6.json",
    "cert3/trials/kings_0.65.json",
    "cert3/trials/kings_0.7.json",
    "cert3/trials/kings_0.75.json",
    "cert3/trials/kings_0.8.json",
    "cert3/trials/poly_0.9.json",
    "cert3/trials/poly_0.91.json",
    "cert3/trials/poly_0.92.json",
    "cert3/trials/poly_0.93.json",
    "cert3/trials/poly_0.94.json",
    "cert3/trials/poly_0.95.json",
    "cert3/trials/poly_0.96.json",
    "cert3/trials/poly_0.97.json",
    "cert3/trials/poly_0.98.json",
    "cert3/trials/poly_0.99.json",
    "cert3/trials/poly_1.01.json",
    "cert3/trials/poly_1.02.json",
    "cert3/trials/poly_1.03.json",
    "cert3/trials/poly_1.04.json",
    "cert3/trials/poly_1.05.json",
    "cert3/trials/poly_1.06.json",
    "cert3/trials/poly_1.07.json",
    "cert3/trials/poly_1.08.json",
    "cert3/trials/poly_1.09.json",
    "cert3/trials/poly_1.1.json",
    "cert3/trials/poly_1.json",
]

V6_TOTAL_JSONS = [
    "damping/embedded_cert/v6/totals/total_v6_T.json",
    "damping/embedded_cert/v6/totals/total_v6_Tp_nr256.json",
    "damping/embedded_cert/v6/totals/total_v6_A2d_nr256.json",
    "damping/embedded_cert/v6/totals/total_v6_A3_nr256.json",
    "damping/embedded_cert/v6/totals/total_v6_A4_nr256.json",
    "damping/embedded_cert/v6/totals/total_v6_A5_band2_nr512.json",
    "damping/embedded_cert/v6/totals/total_v6_A6_band2_n160_nr512.json",
    "damping/embedded_cert/v6/totals/total_v6_A7_band4_n80_nr512.json",
]

BINARY_EXTS = (".npz", ".npy", ".tgz")
# Cover records go to the period-covers tarball whatever their size (mirrors .gitignore)
TARBALL_GLOBS = ("period/cert/cover_*.jsonl", "cert5/records/cover_*.jsonl")
RELEASE_TAG = "v1.0.0-rc2"
GIT_SIZE_LIMIT_BYTES = 25 * 1024 * 1024  # keep every Git-tracked file < 25 MB


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def parse_manifest(src_root, man_rel, base_rel):
    man_path = os.path.join(src_root, man_rel)
    out = [man_rel]
    with open(man_path, "r", encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            _, rel = line.split(None, 1)
            rel = rel.lstrip("*").strip()
            full_rel = os.path.normpath(os.path.join(base_rel, rel)) if base_rel != "." else os.path.normpath(rel)
            out.append(full_rel)
    return out


def classify_tarball(rel):
    if rel.startswith("damping/tail/cells_v3/cache/"):
        return "artifacts-cells-v3-caches.tar.gz"
    if rel.endswith(".tgz"):
        return "artifacts-colab-raw.tar.gz"
    if rel.startswith("period/") or rel.startswith("cert5/"):
        return "artifacts-period-covers.tar.gz"
    return "artifacts-midrange-and-cert-binaries.tar.gz"


def main():
    ap = argparse.ArgumentParser(description="Stage clean standalone GitHub + Zenodo repo.")
    ap.add_argument("--source", required=True, help="Path to source landau-damping directory (read-only).")
    ap.add_argument("--include-period-certs", action="store_true",
                    help="Also archive large period/cert/colab_n64000 and cert5 JSONLs into artifacts-period-covers.tar.gz.")
    args = ap.parse_args()
    src_root = os.path.abspath(args.source)

    all_rels = []
    seen = set()
    for _, man_rel, base_rel in MANIFESTS:
        for rel in parse_manifest(src_root, man_rel, base_rel):
            if rel not in seen:
                seen.add(rel)
                all_rels.append(rel)
    for rel in EXTRA_GIT_FILES + EARLIER_CERT_FILES:
        if os.path.isfile(os.path.join(src_root, rel)) and rel not in seen:
            seen.add(rel)
            all_rels.append(rel)

    # Pull all transitive inputs referenced by v6 total_v6_*.json (e.g. off-corner/boxwise records)
    for tot_rel in V6_TOTAL_JSONS:
        tot_p = os.path.join(src_root, tot_rel)
        if os.path.isfile(tot_p):
            with open(tot_p, "r", encoding="utf-8") as f:
                td = json.load(f)
            for inp_rel in td.get("inputs", {}):
                nrel = os.path.normpath(inp_rel)
                if nrel not in seen and os.path.isfile(os.path.join(src_root, nrel)):
                    seen.add(nrel)
                    all_rels.append(nrel)

    if args.include_period_certs:
        for rel in [
            "period/cert/colab_n64000/cover_A2_k3_2_n64000_colab.jsonl",
            "period/cert/colab_n64000/cover_A2_k3_2_n64000_colab.log",
            "period/cert/colab_n64000/check_cover_A2_k3_2_n64000_colab.log",
            "cert5/check_cover.py",
        ]:
            if os.path.isfile(os.path.join(src_root, rel)) and rel not in seen:
                seen.add(rel)
                all_rels.append(rel)

    git_files = []
    tar_groups = {}
    git_bytes = 0
    bin_bytes = 0

    for rel in sorted(all_rels):
        src = os.path.join(src_root, rel)
        if not os.path.isfile(src):
            raise FileNotFoundError(f"Missing manifested source file: {src}")
        sz = os.path.getsize(src)
        is_bin = (rel.endswith(BINARY_EXTS) or sz >= GIT_SIZE_LIMIT_BYTES
                  or any(fnmatch.fnmatch(rel, g) for g in TARBALL_GLOBS))
        if is_bin:
            tb = classify_tarball(rel)
            tar_groups.setdefault(tb, []).append(rel)
            bin_bytes += sz
        else:
            dst = os.path.join(REPO_ROOT, rel)
            os.makedirs(os.path.dirname(dst), exist_ok=True)
            shutil.copy2(src, dst)
            git_files.append((rel, sz))
            git_bytes += sz

    dist_dir = os.path.join(REPO_ROOT, "release_dist")
    os.makedirs(dist_dir, exist_ok=True)
    artifact_manifest = {"version": RELEASE_TAG.lstrip("v"), "tarballs": []}

    for tb_name in sorted(tar_groups):
        tb_path = os.path.join(dist_dir, tb_name)
        members = sorted(tar_groups[tb_name])
        with tarfile.open(tb_path, "w:gz") as tf:
            for rel in members:
                tf.add(os.path.join(src_root, rel), arcname=rel)
        tb_sha = sha256_file(tb_path)
        tb_sz = os.path.getsize(tb_path)
        artifact_manifest["tarballs"].append({
            "filename": tb_name,
            "sha256": tb_sha,
            "size_bytes": tb_sz,
            "file_count": len(members),
            "url": f"https://github.com/mfflanag1/gravitational-landau-damping-polytrope/releases/download/{RELEASE_TAG}/{tb_name}",
        })
        print(f"Packed {tb_name}: {len(members)} files, {tb_sz / (1 << 20):.1f} MiB, sha256={tb_sha[:12]}...")

    am_path = os.path.join(REPO_ROOT, "scripts", "artifact_manifest.json")
    with open(am_path, "w", encoding="utf-8") as f:
        json.dump(artifact_manifest, f, indent=2)
        f.write("\n")

    print(f"\nStaged {len(git_files)} Git-tracked files ({git_bytes / (1 << 20):.1f} MiB total).")
    print(f"Archived {sum(len(v) for v in tar_groups.values())} binary files ({bin_bytes / (1 << 20):.1f} MiB raw) into {len(tar_groups)} release tarballs.")
    print(f"Wrote {am_path}.")


if __name__ == "__main__":
    main()
