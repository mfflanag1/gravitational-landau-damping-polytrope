"""Print the chunk arguments for run_cover_ext.py covering [3/4, 1]: chunks [j/400, (j+1)/400],
each with the trial of the nearest anchor 0.75, 0.775, ..., 1 (robustness weight w chosen per
anchor in floating point, see README) and N = 32000, or 48000 for kappa > 0.9625.

  python3 run_cover_ext.py $(python3 launch_cover.py)
"""
from fractions import Fraction

W = {"0.75": "0.001", "0.775": "0.001", "0.8": "0.001", "0.825": "0.001", "0.85": "0.001", "0.875": "0.001",
     "0.9": "0.001", "0.925": "0.0007", "0.95": "0.0005", "0.975": "0.0005", "1": "0.0005"}
anchors = [Fraction(3, 4) + Fraction(j, 40) for j in range(11)]
args = []
for j in range(300, 400):
    a, b = Fraction(j, 400), Fraction(j + 1, 400)
    anc = min(anchors, key=lambda t: abs(t - (a + b) / 2))
    name = f"{float(anc):g}"
    n = 48000 if a >= Fraction(385, 400) else 32000
    args += [f"{j}/400", f"{j + 1}/400", f"trials/kings_{name}_d3222_w{W[name]}.json", str(n)]
print(" ".join(args))
