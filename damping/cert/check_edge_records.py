#!/usr/bin/env python3
"""Uniqueness of the trusted edge_sup record lines used by arbprep.corner_constants (QA of the cross-model audit;
not part of the proof; DESIGN.md Sect. 10.8).

corner_constants(k, file, n) takes the LAST line with (k, n, certified).  This script shows that, in the record files
with the sha256 hashed into every run's `sources`, each (k, n, certified) used by arbprep.RECORDS occurs exactly once,
so "last matching line" = "the unique matching line", and that the constants in every v4 record equal that line
rounded outward by 2 ulps.   usage: python3 check_edge_records.py
"""
import glob
import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import arbprep  # noqa: E402

ok = True
uniq = {}
for k, (path, n) in sorted(arbprep.RECORDS.items()):
    lines = [(i + 1, json.loads(s)) for i, s in enumerate(open(path))]
    hits = [(i, d) for i, d in lines if d["k"] == k and d["n"] == n and d["certified"]]
    dup = [(i, d["k"], d["n"]) for i, d in lines if sum(1 for _, e in lines if (e["k"], e["n"], e["certified"]) ==
                                                         (d["k"], d["n"], d["certified"])) > 1]
    ok &= len(hits) == 1
    uniq[k] = hits[0][1] if len(hits) == 1 else None
    print("k=%-3s %s sha256 %s: %d line(s) with (k, n=%d, certified): %s; duplicate (k, n, certified) anywhere in file: %s"
          % (k, os.path.basename(path), arbprep.sha(path)[:8], len(hits), n, [i for i, _ in hits], dup or "none"))

o = lambda x, s: math.nextafter(math.nextafter(x, s * math.inf), s * math.inf)  # noqa: E731
for f in sorted(glob.glob(os.path.join(HERE, "runs", "v4_*_ew.json"))):
    rec = json.load(open(f))
    k, cc = rec["params"]["k"], rec["arbprep_meta"]["corner"]
    d = uniq[k]
    same = (cc["Ua"] == o(d["Ua_upper"], 1) and cc["Lb"] == o(d["Lb_lower"], -1) and cc["ell"] == o(d["ell_lower"], -1)
            and cc["A"] == o(d["A"], -1) and cc["T0_lower"] == o(d["T0_lower"], -1) and cc["rec_n"] == d["n"]
            and cc["rec_sha"] == rec["sources"][os.path.relpath(arbprep.RECORDS[k][0], arbprep.ROOT)])
    ok &= same
    print("%-32s corner constants = unique line (outward 2 ulps), record sha pinned: %s" % (os.path.basename(f), same))
print("ALL PASS" if ok else "FAILED")
sys.exit(0 if ok else 1)
