"""Merge the chunk files of the King extension cover and check it (adapted copy of cert3/merge_cover3.py).

  python3 merge_ext.py LO HI OUT [BASE]

Checks: every record certified, model 'kings', intervals contiguous with exactly equal rational
endpoints from LO to HI, every trial hash matches the trial file on disk, and the program hashes
of every record equal the current hashes of cert3/algebra.py, steady.py, certify3.py and
cert/certify.py.  With BASE (e.g. ../cover_kings.jsonl) it also checks that BASE is itself a
contiguous certified cover ending exactly at LO, with the same program hashes, and reports the
combined range.
"""
import glob
import hashlib
import json
import os
import sys
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
CERT3 = os.path.dirname(HERE)


def sha16(path):
    return hashlib.sha256(open(path, "rb").read()).hexdigest()[:16]


CODE = {f: sha16(os.path.join(CERT3, f)) for f in ("algebra.py", "steady.py", "certify3.py", os.path.join("..", "cert", "certify.py"))}


def check(rows, LO, HI, ext):
    problems = []
    rows.sort(key=lambda r: Fraction(r["param_lo"]))
    if not rows or Fraction(rows[0]["param_lo"]) != LO or Fraction(rows[-1]["param_hi"]) != HI:
        problems.append("cover does not run from LO to HI")
    for a, b in zip(rows, rows[1:]):
        if Fraction(a["param_hi"]) != Fraction(b["param_lo"]):
            problems.append(f"gap or overlap at {a['param_hi']} / {b['param_lo']}")
    for r in rows:
        if r.get("failed") or r["certified"] is not True or r["model"] != "kings" or Fraction(r["param_lo"]) > Fraction(r["param_hi"]):
            problems.append(f"uncertified record [{r['param_lo']}, {r['param_hi']}]")
        if r.get("code_sha") != CODE:
            problems.append(f"program hash mismatch [{r['param_lo']}, {r['param_hi']}]")
        if ext:
            t = os.path.join(CERT3, r["trial_path"])
            if not os.path.exists(t) or sha16(t) != r["trial_sha"] or hashlib.sha256(open(t, "rb").read()).hexdigest() != r["trial_sha256"]:
                problems.append(f"trial hash mismatch [{r['param_lo']}, {r['param_hi']}]")
    return problems


if __name__ == "__main__":
    LO, HI, out = Fraction(sys.argv[1]), Fraction(sys.argv[2]), sys.argv[3]
    rows = []
    for f in glob.glob(os.path.join(HERE, "cover", "kings_*.jsonl")):
        rows += [json.loads(l) for l in open(f)]
    rows = [r for r in rows if not r.get("failed") and LO <= Fraction(r["param_lo"]) and Fraction(r["param_hi"]) <= HI]
    problems = check(rows, LO, HI, True)
    if problems:
        # Fail closed: never overwrite OUT (in the documented command, the archived cover) with a failed merge.
        print(json.dumps(dict(kind="kings", lo=str(LO), hi=str(HI), intervals=len(rows), ok=False,
                              problems=problems[:5], note="OUT not written")))
        sys.exit(1)
    with open(out, "w") as fh:
        for r in rows:
            fh.write(json.dumps(r) + "\n")
    worst = min(rows, key=lambda r: r["margin_T_percent"]) if rows else None
    res = dict(kind="kings", lo=str(LO), hi=str(HI), intervals=len(rows), ok=not problems, problems=problems[:5],
               min_margin_percent=worst and worst["margin_T_percent"],
               min_margin_at=worst and [worst["param_lo"], worst["param_hi"]],
               n_values=sorted({r["n"] for r in rows}), trials=sorted({r["trial_path"] for r in rows}),
               seconds_total=round(sum(r["seconds"] for r in rows), 1), code_sha=CODE,
               out_sha256=hashlib.sha256(open(out, "rb").read()).hexdigest())
    if len(sys.argv) > 4:
        base = [json.loads(l) for l in open(sys.argv[4])]
        b0 = Fraction(min(base, key=lambda r: Fraction(r["param_lo"]))["param_lo"])
        bp = check(base, b0, LO, False)
        res.update(base=sys.argv[4], base_sha256=hashlib.sha256(open(sys.argv[4], "rb").read()).hexdigest(),
                   base_intervals=len(base), base_ok=not bp, base_problems=bp[:5],
                   combined_range=[str(b0), str(HI)], combined_ok=not bp and not problems,
                   combined_intervals=len(base) + len(rows))
    print(json.dumps(res))
