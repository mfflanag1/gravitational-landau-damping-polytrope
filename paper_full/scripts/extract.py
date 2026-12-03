"""Extract every certificate number quoted in the paper from the stored JSONL files and write
LaTeX fragments into paper/generated/. Nothing here is rigorous by itself: the rigorous object
is the boolean `certified`, decided in Arb by cert/certify.py. Printed upper bounds are rounded
up and printed lower bounds rounded down at the printed precision; margins (informational) are
rounded down.

Usage (from paper/):  python3 -I scripts/extract.py
"""
import json
import math
import os
import re
import sys
from decimal import Decimal, ROUND_CEILING, ROUND_FLOOR
from fractions import Fraction as F

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, "..", ".."))
GEN = os.path.join(HERE, "..", "generated")
os.makedirs(GEN, exist_ok=True)


def load(path):
    with open(os.path.join(ROOT, path)) as f:
        return [json.loads(l) for l in f if l.strip()]


def up(x, d):
    return str(Decimal(repr(x)).quantize(Decimal(1).scaleb(-d), rounding=ROUND_CEILING))


def dn(x, d):
    return str(Decimal(repr(x)).quantize(Decimal(1).scaleb(-d), rounding=ROUND_FLOOR))


def frac_tex(s):
    fr = F(s)
    if fr.denominator == 1:
        return str(fr.numerator)
    return r"\tfrac{%d}{%d}" % (fr.numerator, fr.denominator)


def period_margin(prod):
    """(2 pi / sqrt(B^2 |W|/I)) - 1 in percent, from an upper bound of the product."""
    return 100 * (2 * math.pi / math.sqrt(prod) - 1)


macros = {}
pts = load("cert/points_n200000_2026-11-26.jsonl")
cov = load("cert/cover_n200000_2026-11-26.jsonl")
c2p = load("cert2/runs_point.jsonl")
c2k = load("cert2/runs_kintervals.jsonl")

# ---------------------------------------------------------------- point table (cert/ and cert2/)
assert len(pts) == 9 and all(d["certified"] and d["n"] == 200000 and d["prec"] == 160 for d in pts)
c2map = {F(d["k_lo"]): d for d in c2p if d["k_lo"] == d["k_hi"]}
rows = []
for d in pts:
    k = F(d["k_lo"])
    assert F(d["k_hi"]) == k
    e = c2map[k]
    assert e["certified"]
    m2 = period_margin(e["product_upper"])
    rows.append(r"%s & [%s, %s] & [%s, %s] & %s & %s & %s & %s & %s & %s \\" % (
        d["k_lo"],
        dn(d["R_in"][0], 4), up(d["R_in"][1], 4),
        dn(d["M_in"][0], 4), up(d["M_in"][1], 4),
        up(d["supT_upper"], 4), up(d["W_over_I_upper"], 3), up(d["lhs_B2_W_over_I"], 3),
        dn(d["margin_T_percent"], 2),
        up(e["supT_upper"], 4), dn(m2, 2)))
with open(os.path.join(GEN, "points_table.tex"), "w") as f:
    f.write("\n".join(rows) + "\n")
macros["PtMarginFirst"] = dn(pts[0]["margin_T_percent"], 1)
macros["PtMarginLast"] = dn(pts[-1]["margin_T_percent"], 2)
macros["PtRatioMax"] = up(max(d["lhs_B2_W_over_I"] / d["rhs_4pi2"] for d in pts), 4)
macros["FourPiSqLower"] = dn(pts[0]["rhs_4pi2"], 4)

# ---------------------------------------------------------------- cover (cert/)
assert len(cov) == 480
k = F(0)
for d in cov:
    assert d["certified"] and d["n"] == 200000 and d["prec"] == 160
    assert F(d["k_lo"]) == k and F(d["k_hi"]) > k
    k = F(d["k_hi"])
assert k == F(9, 10)
worst = min(cov, key=lambda d: d["margin_T_percent"])
macros["CovN"] = str(len(cov))
macros["CovMinMargin"] = dn(worst["margin_T_percent"], 2)
macros["CovMinLo"] = frac_tex(worst["k_lo"])
macros["CovMinHi"] = frac_tex(worst["k_hi"])
macros["CovMinB"] = up(worst["supT_upper"], 4)
macros["CovMinWI"] = up(worst["W_over_I_upper"], 4)
macros["CovRatioMax"] = up(max(d["lhs_B2_W_over_I"] / d["rhs_4pi2"] for d in cov), 4)
macros["CovTail"] = str(sum(1 for d in cov if d["supT_where"][0] == "tail"))
tails = [d for d in cov if d["supT_where"][0] == "tail"]
macros["CovTailFirst"] = frac_tex(min(tails, key=lambda d: F(d["k_lo"]))["k_lo"])
macros["CovTailLast"] = frac_tex(max(tails, key=lambda d: F(d["k_hi"]))["k_hi"])
macros["CovSeconds"] = str(int(round(sum(d["seconds"] for d in cov))))

ranges = [(F(0), F(1, 2)), (F(1, 2), F(7, 10)), (F(7, 10), F(4, 5)), (F(4, 5), F(9, 10))]
rows = []
for a, b in ranges:
    sub = [d for d in cov if a <= F(d["k_lo"]) and F(d["k_hi"]) <= b]
    widths = {F(d["k_hi"]) - F(d["k_lo"]) for d in sub}
    assert len(widths) == 1
    w = widths.pop()
    wm = min(sub, key=lambda d: d["margin_T_percent"])
    rows.append(r"$[%s, %s]$ & $%s$ & %d & %s & $[%s, %s]$ & %s & %d \\" % (
        frac_tex(str(a)), frac_tex(str(b)), frac_tex(str(w)), len(sub),
        dn(wm["margin_T_percent"], 2), frac_tex(wm["k_lo"]), frac_tex(wm["k_hi"]),
        up(max(d["supT_upper"] for d in sub), 4),
        sum(1 for d in sub if d["supT_where"][0] == "tail")))
with open(os.path.join(GEN, "cover_table.tex"), "w") as f:
    f.write("\n".join(rows) + "\n")

# ---------------------------------------------------------------- cert2 summary
assert all(d["certified"] for d in c2p if F(d["k_lo"]) <= F(9, 10))
ctrl2 = [d for d in c2p if F(d["k_lo"]) > F(9, 10)]
k = F(0)
for d in c2k:
    assert d["certified"] and F(d["k_lo"]) == k
    k = F(d["k_hi"])
assert k == F(9, 10)
w2 = min(c2k, key=lambda d: d["margin_rel"])
macros["CtwoKN"] = str(len(c2k))
macros["CtwoKMinMargin"] = dn(period_margin(w2["product_upper"]), 2)
macros["CtwoKMinLo"] = frac_tex(w2["k_lo"])
macros["CtwoKMinHi"] = frac_tex(w2["k_hi"])
macros["CtwoKGridN"] = ",".join(sorted({str(d["N"]) for d in c2k}))
macros["CtwoPGridN"] = ",".join(sorted({str(d["N"]) for d in c2p}))
macros["CtwoPrec"] = "128"
for d in ctrl2:
    tag = {F(1): "One", F(6, 5): "SixFifths"}[F(d["k_lo"])]
    assert not d["certified"]
    macros["CtwoCtrl" + tag] = dn(period_margin(d["product_upper"]), 1)
pt9 = c2map[F(9, 10)]
macros["CtwoNineMargin"] = dn(period_margin(pt9["product_upper"]), 2)
macros["CtwoOneMargin"] = dn(period_margin(c2map[F(1, 10)]["product_upper"]), 1)
# agreement between the two implementations at the nine points: relative gap of the B's
gaps = [abs(d["supT_upper"] - c2map[F(d["k_lo"])]["supT_upper"]) / d["supT_upper"] for d in pts]
macros["BGapMax"] = up(100 * max(gaps), 2)

# ---------------------------------------------------------------- controls (re-run under paper/data)
ctrl_path = os.path.join(HERE, "..", "data", "rerun_points_and_controls.jsonl")
ctrl = [json.loads(l) for l in open(ctrl_path)]
same = all(all(a[k] == b[k] for k in a if k != "seconds") for a, b in zip(pts, ctrl[:9]))
macros["PointsReproduced"] = "yes" if same else "NO"
for d in ctrl[9:]:
    tag = {F(1): "One", F(6, 5): "SixFifths"}[F(d["k_lo"])]
    assert not d["certified"]
    macros["Ctrl" + tag] = dn(d["margin_T_percent"], 1)
    macros["Ctrl" + tag + "B"] = up(d["supT_upper"], 4)

cov_rerun = os.path.join(HERE, "..", "data", "rerun_cover.jsonl")
if os.path.exists(cov_rerun):
    rr = [json.loads(l) for l in open(cov_rerun)]
    ok = len(rr) == 480 and all(all(a[k] == b[k] for k in a if k != "seconds") for a, b in zip(cov, rr))
    macros["CoverReproduced"] = "yes" if ok else "NO (%d records)" % len(rr)
else:
    macros["CoverReproduced"] = "NOT RUN"

# ---------------------------------------------------------------- probe (floating point only)
txt = open(os.path.join(ROOT, "probe/probe_output_2026-11-26.txt")).read()
red = open(os.path.join(ROOT, "probe/probe_reduction_output_2026-11-26.txt")).read()
seen = set()
prow = []
pat = re.compile(r"^polytrope k=(\S+)\s+LHS_Kunze=\s*(\S+) \|W\|/I=\s*(\S+) RHS=4pi\^2/supT\^2=\s*(\S+) "
                 r"supT=(\S+) .*Kunze \w+ \(need T<(\S+), margin ([-+]\S+)%\) \| virial \w+ \(need T<(\S+), margin ([-+]\S+)%\)", re.M)
for m in pat.finditer(txt):
    if m.group(1) in seen:
        continue
    seen.add(m.group(1))
    prow.append(m.groups())
extra = {}
for m in re.finditer(r"^k=(\S+)\s+sup T=(\S+)\s+virial threshold=(\S+)\s+margin=([-+]\S+)%", txt + red, re.M):
    extra[m.group(1)] = m.groups()
keep = ["0", "0.01", "0.03", "0.1", "0.25", "0.5", "0.75", "1", "1.1", "1.2", "1.25", "1.3", "1.5", "2"]
lines = []
for g in prow:
    if g[0] in keep:
        lines.append(r"%s & %s & %s & %s & %s\%% & %s\%% \\" % (g[0], g[4], g[7], g[5], g[8].replace("+", "$+$").replace("-", "$-$"), g[6].replace("+", "$+$").replace("-", "$-$")))
with open(os.path.join(GEN, "probe_table.tex"), "w") as f:
    f.write("\n".join(lines) + "\n")
names = {"0.8": "EightTenths", "0.85": "EightyFive", "0.9": "NineTenths", "0.93": "NinetyThree",
         "0.95": "NinetyFive", "0.97": "NinetySeven", "0.98": "NinetyEight"}
for kk, nm in names.items():
    g = extra[kk]
    macros["ProbeMargin" + nm] = g[3].lstrip("+")
macros["ProbeMarginOne"] = [g for g in prow if g[0] == "1"][0][8].lstrip("-")
# certified B against the floating-point sup T of probe/ (k = 0.1, 0.5 from the main table,
# k = 0.9 from the margin section)
fl = {g[0]: float(g[4]) for g in prow}
fl["0.9"] = float(extra["0.9"][1])
ptmap = {d["k_lo"]: d for d in pts}
for kk, nm in [("0.1", "OneTenth"), ("0.5", "Half"), ("0.9", "NineTenths")]:
    assert ptmap[kk]["supT_upper"] > fl[kk]
    macros["BoverFloat" + nm] = "%.2f" % (100 * (ptmap[kk]["supT_upper"] / fl[kk] - 1))
kings = []
for m in re.finditer(r"^King kappa=(\S+)\s+.*virial \w+ \(need T<(\S+), margin ([-+]\S+)%\)", txt, re.M):
    kings.append(m.groups())
macros["KingQuarter"] = [g for g in kings if g[0] == "0.25"][0][2].lstrip("-")
macros["KingHalf"] = [g for g in kings if g[0] == "0.5"][0][2].lstrip("-")
macros["KingOne"] = [g for g in kings if g[0] == "1"][0][2].lstrip("-")
macros["KingThreeHalves"] = [g for g in kings if g[0] == "1.5"][0][2].lstrip("-")
m = re.search(r"k=0\.0: .*?max rel\. diff Ttilde vs direct period over 16 orbits: (\S+)", red, re.S)
macros["ProbeTtildeDiffZero"] = m.group(1)
m = re.search(r"crude bound Ttilde\(s_c\(E0\), R\^2\) = (\S+);\s+virial threshold 2pi sqrt\(I/\|W\|\) = (\S+);", red)
macros["CrudeZero"], macros["CrudeZeroThr"] = m.group(1), m.group(2)

# Straub's simulated period at k = 1 (R = 1): rescale our float values; T scales like R^(5/3)
sys.path.insert(0, os.path.join(ROOT, "probe"))
sys.dont_write_bytecode = True
try:
    from probe_period import Model, rho_polytrope
    R1 = Model(rho_polytrope(1.0), 1.0).R
    g1 = [g for g in prow if g[0] == "1"][0]
    fac = (1 / R1) ** (5 / 3)
    macros["KOneVirialRone"] = "%.3f" % (float(g1[7]) * fac)
    macros["KOneSupTRone"] = "%.3f" % (float(g1[4]) * fac)
    macros["KOneR"] = "%.4f" % R1
except Exception as exc:  # pragma: no cover
    print("probe import failed:", exc)
    macros["KOneVirialRone"] = macros["KOneSupTRone"] = macros["KOneR"] = "??"

# ---------------------------------------------------------------- Section 8 (cert3/, cert4/)
def kind_tex(kind):
    return {"poly": "polytrope", "kings": "King (rescaled)"}[kind]


def par_tex(kind):
    return {"poly": "k", "kings": r"\kappa"}[kind]


p3 = load("cert3/points3_2026-11-27.jsonl")
c4 = load("cert4/results_n20000.jsonl")
assert len(p3) == 7 and all(d["certified"] and d["prec"] == 160 and d["param_lo"] == d["param_hi"] for d in p3)
c4pt = {(d["model"], F(d["p_lo"])): d for d in c4 if d["p_lo"] == d["p_hi"]}
rows = []
for d in p3:
    e = c4pt[(d["model"], F(d["param_lo"]))]
    assert e["certified"]
    rows.append(r"%s & $%s=%s$ & %s & [%s, %s] & [%s, %s] & %s & %s & %s \\" % (
        kind_tex(d["model"]), par_tex(d["model"]), frac_tex(d["param_lo"]), "{:,}".format(d["n"]),
        dn(d["R_in"][0], 4), up(d["R_in"][1], 4), dn(d["rayleigh_in"][0], 3), up(d["rayleigh_in"][1], 3),
        up(d["supT_upper"], 4), dn(d["margin_T_percent"], 2), dn(100 * e["margin"], 2)))
with open(os.path.join(GEN, "points2_table.tex"), "w") as f:
    f.write("\n".join(rows) + "\n")
k1 = [d for d in p3 if d["model"] == "poly" and F(d["param_lo"]) == 1][0]
macros["PtwoRayKOneLo"] = dn(k1["rayleigh_in"][0], 3)
macros["PtwoRayKOneHi"] = up(k1["rayleigh_in"][1], 3)
e1 = c4pt[("poly", F(1))]
macros["PtwoCfourRayLo"] = dn(e1["rayleigh_enclosure"][0], 6)
macros["PtwoCfourRayHi"] = up(e1["rayleigh_enclosure"][1], 6)
c4int = {(d["model"], F(d["p_lo"])): d for d in c4 if d["p_lo"] != d["p_hi"]}
assert all(d["certified"] for d in c4int.values())
macros["PtwoCfourIntK"] = dn(100 * c4int[("poly", F(1))]["margin"], 2)
macros["PtwoCfourIntKappa"] = dn(100 * c4int[("kings", F(1, 2))]["margin"], 2)
# Theorem 1.2 at k = 1: certified lower bound for the period of min sigma(A_odd), rescaled to R = 1
# (T scales like R^(5/3) at k = 1; the upper end of the R enclosure gives the smaller value)
macros["KOnePeriodLowerRone"] = dn(2 * math.pi / math.sqrt(k1["rayleigh_in"][1]) * (1 / k1["R_in"][1]) ** (5 / 3), 3)

covs = {"poly": load("cert3/cover_poly.jsonl"), "kings": load("cert3/cover_kings.jsonl")}
ends = {"poly": (F(9, 10), F(11, 10)), "kings": (F(0), F(3, 4))}
splits = {"poly": F(21, 20), "kings": F(19, 40)}
rows, secs = [], 0.0
for kind, recs in covs.items():
    x = ends[kind][0]
    for d in recs:
        assert d["certified"] is True and not d.get("failed") and d["model"] == kind and d["prec"] == 160
        assert "trial_sha" in d and F(d["param_lo"]) == x and F(d["param_hi"]) >= x
        x = F(d["param_hi"])
        secs += d["seconds"]
    assert x == ends[kind][1]
    worst = min(recs, key=lambda d: d["margin_T_percent"])
    macros["Ptwo%sN" % {"poly": "Poly", "kings": "King"}[kind]] = str(len(recs))
    macros["Ptwo%sMin" % {"poly": "Poly", "kings": "King"}[kind]] = dn(worst["margin_T_percent"], 3)
    for a, b in [(ends[kind][0], splits[kind]), (splits[kind], ends[kind][1])]:
        sub = [d for d in recs if a <= F(d["param_lo"]) and F(d["param_hi"]) <= b]
        ns = {d["n"] for d in sub}
        assert len(ns) == 1 and sum(F(d["param_hi"]) - F(d["param_lo"]) for d in sub) == b - a
        ws = [float(F(d["param_hi"]) - F(d["param_lo"])) for d in sub]
        wm = min(sub, key=lambda d: d["margin_T_percent"])
        rows.append(r"%s & $[%s, %s]$ & %s & %d & %s--%s & %s & $[%s, %s]$ & %s \\" % (
            kind_tex(kind), frac_tex(str(a)), frac_tex(str(b)), "{:,}".format(ns.pop()), len(sub),
            "%.1e" % min(ws), "%.1e" % max(ws), dn(wm["margin_T_percent"], 3),
            frac_tex(wm["param_lo"]), frac_tex(wm["param_hi"]), up(max(d["supT_upper"] for d in sub), 4)))
with open(os.path.join(GEN, "cover2_table.tex"), "w") as f:
    f.write("\n".join(rows) + "\n")
macros["PtwoHours"] = "%.0f" % (secs / 3600)
allrecs = covs["poly"] + covs["kings"]
macros["PtwoCancMin"] = dn(min(d["cancellation"] for d in allrecs), 0)
macros["PtwoCancMax"] = up(max(d["cancellation"] for d in allrecs), 0)
used = sorted({d["trial"] for d in allrecs})
nterms = [sum(1 for tm in json.load(open(os.path.join(ROOT, "cert3", "trials", u)))["terms"] if F(tm[0]) != 0) for u in used]
macros["PtwoTermsMin"], macros["PtwoTermsMax"] = str(min(nterms)), str(max(nterms))
print("trial files used:", used)

# records computed before the hashes were added, re-run with the final program (cert3/replay3.py)
pre = []
for fn in sorted(os.listdir(os.path.join(ROOT, "cert3", "cover_prehash"))):
    pre += load(os.path.join("cert3", "cover_prehash", fn))
now = {(d["param_lo"], d["param_hi"]): d for d in covs["poly"]}
same = all(now[(d["param_lo"], d["param_hi"])][k] == d[k] for d in pre for k in d if k not in ("seconds", "trial"))
macros["PtwoReplayN"] = str(len(pre))
macros["PtwoReplayResult"] = ("In every record, all stored fields except the running time and the form of the trial-file name (a full path in the old records) were identical."
                              if same else "THE RE-RUN DIFFERS.")

# floating-point Mathur probe (probe/probe_mathur.py), not rigorous
mt = open(os.path.join(ROOT, "probe/probe_mathur_output_2026-11-26.txt")).read()
mu = {(m.group(1), m.group(2)): m.group(3) for m in re.finditer(r"^(poly|king) (\S+)\s+supT=.*?mu\(Sigma\)=\s*(\S+)", mt, re.M)}
macros["MathurPolyTwelve"], macros["MathurPolyTwentyFive"] = mu[("poly", "1.2")], mu[("poly", "1.25")]
macros["MathurKingTwo"], macros["MathurKingTwoFive"] = mu[("king", "2.0")], mu[("king", "2.5")]
m = re.search(r"^poly 1\.0 .*eigenvalue: period\s+(\S+),\s+\+(\S+)% above supT", mt, re.M)
macros["MathurKOneAbove"] = m.group(2)
try:
    macros["MathurKOnePeriodRone"] = "%.2f" % (float(m.group(1)) * (1 / R1) ** (5 / 3))
except NameError:
    macros["MathurKOnePeriodRone"] = "??"

with open(os.path.join(GEN, "macros.tex"), "w") as f:
    for k_, v in macros.items():
        f.write("\\newcommand{\\%s}{%s}\n" % (k_, v))
for k_, v in macros.items():
    print(k_, "=", v)
