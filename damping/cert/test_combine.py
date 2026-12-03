#!/usr/bin/env python3
"""Rejection tests of the run.py driver (cross-model audit M1, M2; not part of the proof).

  nice -n 10 python3 test_combine.py            (about 1-2 min; writes nothing outside a temporary directory)

1. CLI validation: every invalid numerical parameter exits with status 2 before any work.
2. Combine: tiny k = 2 parts (16 x 16 lattice, nr 8) combine under the same arguments, and are rejected
   (a) under --k 7/4 with identical lattice dimensions, (b) under a different --nphi, (c) with a tampered source sha256,
   (d) with a tampered Arb fingerprint.
"""
import json
import os
import subprocess
import sys
import tempfile

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
RUN = [sys.executable, os.path.join(HERE, "run.py")]
BASE = ["--nlat", "16", "--nr", "8"]
fails = []


def call(args):
    p = subprocess.run(RUN + args, capture_output=True, text=True, cwd=HERE)
    return p.returncode, p.stdout + p.stderr


def expect(name, args, code, text):
    rc, out = call(args)
    ok = (rc == code if code == 0 else rc != 0 and (code is None or rc == code)) and text in out
    print("%-46s rc=%d %s" % (name, rc, "ok" if ok else "FAIL\n" + out[-2000:]), flush=True)
    if not ok:
        fails.append(name)
    return out


def tamper(src, dst, edit):
    z = np.load(src, allow_pickle=False)
    meta = json.loads(str(z["meta"]))
    edit(meta)
    np.savez(dst, meta=json.dumps(meta), **{k: z[k] for k in z.files if k != "meta"})


# ---------------------------------------------------------------- 1. CLI validation
for name, extra, text in [
        ("wsub 0", ["--wsub", "0"], "--wsub must be >= 1"),
        ("N 1", ["--N", "1"], "--N must be >= 2"),
        ("nphi 0", ["--nphi", "0"], "--nphi must be >= 1"),
        ("MT 0", ["--MT", "256", "0"], "--MT phase counts"),
        ("refine_depth -1", ["--refine_depth", "-1"], "--refine_depth must be >= 0"),
        ("nr 0", ["--nr", "0"], "--nr must be >= 1"),
        ("nlat not a multiple of nr", ["--nr", "5"], "multiple of --nr"),
        ("colstep 0", ["--colstep", "0"], "--colstep must be >= 1"),
        ("gap_tol nan", ["--gap_tol", "nan"], "--gap_tol must be finite"),
        ("cols out of range", ["--cols", "0:17"], "--cols"),
        ("k not implemented", ["--k", "5/3"], "invalid choice")]:
    expect("cli: " + name, BASE + extra, 2, text)                 # a later --nr overrides BASE's

# ---------------------------------------------------------------- 2. combine
with tempfile.TemporaryDirectory() as d:
    part = os.path.join(d, "k2.npz")
    expect("make k = 2 part (16 x 16, nr 8)", ["--k", "2"] + BASE + ["--cols", "0:16", "--part", part], 0, "seconds")
    out = expect("combine k = 2 parts under --k 2", ["--k", "2"] + BASE + ["--combine", part, "--out", os.path.join(d, "ok")],
                 0, "bound")
    rec = json.load(open(os.path.join(d, "ok.json")))
    print("   record: k=%s bound=%.6f arbprep_fingerprint=%s" % (rec["params"]["k"], rec["result"]["bound"],
                                                                rec["arbprep_fingerprint"][:16]))
    expect("REJECT k = 2 parts under --k 7/4", ["--k", "7/4"] + BASE + ["--combine", part, "--out", os.path.join(d, "x")],
           None, "differ from this invocation")
    expect("REJECT k = 2 parts under --nphi 256", ["--k", "2", "--nphi", "256"] + BASE + ["--combine", part],
           None, "differ from this invocation")
    bad_s = os.path.join(d, "bad_sources.npz")
    tamper(part, bad_s, lambda m: m["sources"].__setitem__("kernel.py", "0" * 64))
    expect("REJECT tampered source sha256", ["--k", "2"] + BASE + ["--combine", bad_s], None, "source sha256 differ")
    bad_a = os.path.join(d, "bad_arb.npz")
    tamper(part, bad_a, lambda m: m.__setitem__("arbprep_fp", "0" * 64))
    expect("REJECT tampered Arb fingerprint", ["--k", "2"] + BASE + ["--combine", bad_a], None, "Arb inputs differ")
    for f in ("x.json", "x.npz"):
        if os.path.exists(os.path.join(d, f)):
            fails.append("rejected combine wrote " + f)

print("ALL PASS" if not fails else "FAILED: %s" % fails)
sys.exit(1 if fails else 0)
