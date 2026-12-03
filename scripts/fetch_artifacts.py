#!/usr/bin/env python3
"""Download and SHA-256-verify binary certificate archives into exact manifest paths.

Usage:
  # From published GitHub Release / Zenodo URLs (default):
  python3 scripts/fetch_artifacts.py

  # Offline clean-room test from local release_dist/ directory:
  python3 scripts/fetch_artifacts.py --from-local release_dist
"""
import argparse
import hashlib
import json
import os
import sys
import tarfile
import urllib.request

REPO_ROOT = os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
MANIFEST_PATH = os.path.join(REPO_ROOT, "scripts", "artifact_manifest.json")


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def safe_extract(tar_path, dest_root):
    dest_real = os.path.realpath(dest_root)
    with tarfile.open(tar_path, "r:gz") as tf:
        for member in tf.getmembers():
            if member.issym() or member.islnk() or os.path.isabs(member.name):
                raise ValueError(f"Unsafe tar member: {member.name}")
            target = os.path.realpath(os.path.join(dest_real, member.name))
            if not (target == dest_real or target.startswith(dest_real + os.sep)):
                raise ValueError(f"Tar path traversal detected: {member.name}")
        tf.extractall(dest_real)


def main():
    ap = argparse.ArgumentParser(description="Fetch and verify binary release artifacts.")
    ap.add_argument("--from-local", default=None, help="Directory containing release tarballs (offline mode).")
    ap.add_argument("--base-url", default=None, help="Override base URL prefix for release tarballs.")
    args = ap.parse_args()

    if not os.path.isfile(MANIFEST_PATH):
        print(f"ERROR: {MANIFEST_PATH} not found. Run scripts/stage_from_source.py first.", file=sys.stderr)
        sys.exit(1)

    with open(MANIFEST_PATH, "r", encoding="utf-8") as f:
        manifest = json.load(f)

    cache_dir = os.path.join(REPO_ROOT, "release_dist")
    os.makedirs(cache_dir, exist_ok=True)

    for entry in manifest["tarballs"]:
        fname = entry["filename"]
        expected_sha = entry["sha256"]
        if args.from_local:
            tb_path = os.path.join(args.from_local, fname)
            if not os.path.isfile(tb_path):
                raise FileNotFoundError(f"Missing local tarball: {tb_path}")
        else:
            tb_path = os.path.join(cache_dir, fname)
            if not (os.path.isfile(tb_path) and sha256_file(tb_path) == expected_sha):
                url = f"{args.base_url.rstrip('/')}/{fname}" if args.base_url else entry["url"]
                if "[" in url or "]" in url:
                    raise RuntimeError(f"Placeholder URL in artifact_manifest.json: {url}")
                print(f"Downloading {url} ...")
                urllib.request.urlretrieve(url, tb_path)

        got_sha = sha256_file(tb_path)
        if got_sha != expected_sha:
            raise RuntimeError(f"SHA-256 mismatch for {fname}: got {got_sha}, expected {expected_sha}")
        print(f"Verified {fname} ({got_sha[:12]}...) — extracting {entry['file_count']} files...")
        safe_extract(tb_path, REPO_ROOT)

    print("All binary artifacts verified and restored. Run: python3 -I paper_full/scripts/verify_all_0_inf.py")


if __name__ == "__main__":
    main()
