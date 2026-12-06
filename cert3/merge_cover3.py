"""Merge the chunk files of a cover and check it: every record certified, intervals contiguous
with exactly equal rational endpoints, from LO to HI.   python3 merge_cover3.py KIND LO HI OUT"""
import glob
import json
import os
import sys
from fractions import Fraction

kind, LO, HI, out = sys.argv[1], Fraction(sys.argv[2]), Fraction(sys.argv[3]), sys.argv[4]
rows = []
for f in glob.glob(os.path.join(os.path.dirname(os.path.abspath(__file__)), "cover", kind + "_*.jsonl")):
    rows += [json.loads(l) for l in open(f)]
rows = [r for r in rows if LO <= Fraction(r["param_lo"]) and Fraction(r["param_hi"]) <= HI]
rows.sort(key=lambda r: Fraction(r["param_lo"]))
problems = []
if not rows or Fraction(rows[0]["param_lo"]) != LO or Fraction(rows[-1]["param_hi"]) != HI:
    problems.append("cover does not run from LO to HI")
for a, b in zip(rows, rows[1:]):
    if Fraction(a["param_hi"]) != Fraction(b["param_lo"]):
        problems.append(f"gap or overlap at {a['param_hi']} / {b['param_lo']}")
for r in rows:
    if r.get("failed") or r["certified"] is not True or r["model"] != kind:
        problems.append(f"uncertified record [{r['param_lo']}, {r['param_hi']}]")
if problems:
    # Fail closed: never overwrite OUT (in the documented commands, the archived cover) with a failed merge.
    print(json.dumps(dict(kind=kind, lo=str(LO), hi=str(HI), intervals=len(rows), ok=False, problems=problems[:5],
                          note="OUT not written")))
    sys.exit(1)
with open(out, "w") as fh:
    for r in rows:
        fh.write(json.dumps(r) + "\n")
worst = min(rows, key=lambda r: r["margin_T_percent"]) if rows else None
print(json.dumps(dict(kind=kind, lo=str(LO), hi=str(HI), intervals=len(rows), ok=not problems, problems=problems[:5],
                      min_margin_percent=worst and worst["margin_T_percent"],
                      min_margin_at=worst and [worst["param_lo"], worst["param_hi"]],
                      n_values=sorted({r["n"] for r in rows}))))
