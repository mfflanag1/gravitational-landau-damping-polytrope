"""Independent check of a cover_A2.py output (coverage and exclusions; the per-box certificates are replayed by
re-running cover_A2.py).
  python3 check_cover_A2.py K R_END N OUT.jsonl
Checks:
  1. every final box is ok (status "ok") or "outside"; none FAILED;
  2. the final boxes cover every index cell [t_i, t_i+1] x [t_j, t_j+1] with j >= i (the cells meeting b > a),
     0 <= i < a_top, 0 <= j < surf, where a_top, surf are recomputed here (rasterised count, 2-D difference array);
  3. every "outside" box satisfies b0 > t_jmax, F^H(t_b0) < F^L(t_a0), with F'(t_jmax) < 0 certified (F unimodal), so
     F(b) < F(a) for all its pairs;
  4. a_top > j_max (so t_atop > s_max) and F^H(t_surf) < 0.
"""
import json
import os
import sys
from fractions import Fraction

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "cert3"))
from flint import arb  # noqa: E402
from steady import Polytrope, solve  # noqa: E402

k_s, r_end_s, n, path = sys.argv[1], sys.argv[2], int(sys.argv[3]), sys.argv[4]
k = Fraction(k_s)
re = Fraction(r_end_s)
r, yL, yH, mL, mH = solve(Polytrope(arb(k.numerator) / k.denominator, arb(k.numerator) / k.denominator),
                          arb(re.numerator) / arb(re.denominator), n)
t = [x * x for x in r]
FL = [2 * t[j] * yL[j] for j in range(n + 1)]
FH = [2 * t[j] * yH[j] for j in range(n + 1)]
jm = max(range(n + 1), key=lambda j: float(FL[j].mid()))
while jm < n and not (2 * yH[jm] - mL[jm] / r[jm] < 0):
    jm += 1
assert 2 * yH[jm] - mL[jm] / r[jm] < 0, "F'(t_jmax) < 0 not certified"
surf = min(j for j in range(n + 1) if FH[j] < 0)
a_top = min(jm + 5, n)
assert a_top > jm
recs = [json.loads(l) for l in open(path)]
bad = [x for x in recs if x["status"] not in ("ok", "outside")]
assert not bad, "failed boxes: %d" % len(bad)
nout = 0
for x in recs:
    if x["status"] == "outside":
        ia0, ia1, ib0, ib1 = x["box"]
        assert ib1 <= ia0 or (ib0 > jm and FH[ib0] < FL[ia0]), x
        nout += 1
# rasterised coverage
cov = np.zeros((a_top + 1, surf + 1), dtype=np.int16)
for x in recs:
    ia0, ia1, ib0, ib1 = x["box"]
    ia1, ib1 = min(ia1, a_top), min(ib1, surf)
    if ia1 <= ia0 or ib1 <= ib0:
        continue
    cov[ia0, ib0] += 1; cov[ia1, ib0] -= 1; cov[ia0, ib1] -= 1; cov[ia1, ib1] += 1
np.cumsum(cov, axis=0, dtype=np.int16, out=cov)
np.cumsum(cov, axis=1, dtype=np.int16, out=cov)
cov = cov[:a_top, :surf]
need = np.triu(np.ones((a_top, surf), dtype=bool))         # j >= i
miss = int((need & (cov < 1)).sum())
over = int((cov > 1).sum())
import hashlib
sha = lambda f: hashlib.sha256(open(f, "rb").read()).hexdigest()
print(json.dumps(dict(jsonl_sha256=sha(path), checker_sha=sha(os.path.abspath(__file__))[:16], boxes=len(recs), ok=len(recs) - nout, outside=nout, j_max=jm, a_top=a_top, surf=surf,
                      s_max_below=float(t[jm].mid()), t_atop=float(t[a_top].mid()), t_surf=float(t[surf].mid()),
                      missing_cells=miss, overlapping_cells=over, coverage_ok=miss == 0)))
