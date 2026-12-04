"""Assemble the King extension cover from several copies of cover/ (local and Colab VMs).

  python3 assemble_cover.py OUTDIR SRC_DIR [SRC_DIR ...]

Each SRC_DIR holds kings_<lo>_<hi>_n<N>.jsonl chunk files (plus .jsonl.log run logs). The chunk walk is
deterministic only within one uninterrupted run: a resumed chunk restarts its width estimate with a fresh
zero-width run, so copies resumed from a snapshot can diverge after the snapshot point (different but equally
valid interval endpoints). For every chunk this script therefore writes ONE copy (and its log) to OUTDIR: a
complete copy (contiguous certified records from the chunk's lo to its hi) if one exists, preferring the
longest and then the first source listed; otherwise the longest copy. Divergent copies are reported, and
incomplete chunks are listed. merge_ext.py then checks the assembled cover independently. Sources are not changed.
"""
import json
import os
import re
from fractions import Fraction
import shutil
import sys

VOLATILE = {"seconds"}


def key(r):
    return json.dumps({k: v for k, v in r.items() if k not in VOLATILE}, sort_keys=True)


def main():
    out, srcs = sys.argv[1], sys.argv[2:]
    os.makedirs(out, exist_ok=True)
    names = sorted({f for s in srcs for f in os.listdir(s) if f.endswith(".jsonl")})
    bad, report, incomplete = [], [], []
    for name in names:
        vers = []
        for s in srcs:
            p = os.path.join(s, name)
            if os.path.exists(p):
                rows = [json.loads(l) for l in open(p) if l.strip()]
                vers.append((s, p, rows))
        m = re.match(r"kings_([0-9.]+)_([0-9.]+)_n", name)
        lo, hi = Fraction(round(float(m.group(1)) * 400), 400), Fraction(round(float(m.group(2)) * 400), 400)

        def complete(rows):
            rows = [r for r in rows if r.get("certified") is True and not r.get("failed")]
            if not rows or Fraction(rows[0]["param_lo"]) != lo or Fraction(rows[-1]["param_hi"]) != hi:
                return False
            return all(Fraction(a["param_hi"]) == Fraction(b["param_lo"]) for a, b in zip(rows, rows[1:]))
        full = [v for v in vers if complete(v[2])]
        best = max(full or vers, key=lambda v: (len(v[2]), -vers.index(v)))
        if not full:
            incomplete.append(name)
        kb = [key(r) for r in best[2]]
        for s, p, rows in vers:
            kr = [key(r) for r in rows]
            if kr != kb[:len(kr)]:
                bad.append(f"{name}: {s} diverges from {best[0]} (lengths {len(kr)} vs {len(kb)})")
        if True:
            shutil.copy2(best[1], os.path.join(out, name))
            if os.path.exists(best[1] + ".log"):
                shutil.copy2(best[1] + ".log", os.path.join(out, name + ".log"))
        report.append((name, [len(v[2]) for v in vers], len(best[2]), best[0]))
    for name, lens, n, src in report:
        print(f"{name}  copies={lens}  chosen={n}  from={src}")
    print(json.dumps(dict(chunks=len(names), divergent_copies=len(bad), incomplete=len(incomplete))))
    for b in bad:
        print("DIVERGENT", b)
    for n in incomplete:
        print("INCOMPLETE", n)
    sys.exit(1 if incomplete else 0)


if __name__ == "__main__":
    main()
