"""Extract every number of Sections 10 and 11 (no eigenvalue in the principal gap; no eigenvalue
in ]Sigma, Lambda_end Sigma]) from the stored records and write LaTeX fragments into
paper/generated/:

  damping_macros.tex     macros used in the text
  gap_table.tex          rows of Table tab:gap (records of damping/cert/runs/)
  cells_table.tex        rows of Table tab:cells (the lambda-cells of Theorem 1.5)
  records_gap_table.tex, records_cells_table.tex
                         rows of Tables tab:records and tab:records2 (cited records, sha256 prefixes)
  sources_table.tex      rows of Table tab:sources (program files and their sha256 prefixes)

Nothing here is rigorous by itself. The rigorous objects are the stored bounds, which the
certificate programs computed with directed rounding. This script only reads them, checks that
the records fit together (input hashes, contiguity of the cells, matching cut parameters,
admissibility, exact sums), and prints them rounded outward: upper bounds up, lower bounds and
margins down, at the printed digit. Floating-point values (marked as such in the text) are
rounded to nearest.

Usage (from paper/):  python3 -I scripts/extract_damping.py
"""
import hashlib
import json
import os
from fractions import Fraction as F

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, "..", ".."))
GEN = os.path.join(HERE, "..", "generated")
os.makedirs(GEN, exist_ok=True)


def path(p):
    return os.path.join(ROOT, p)


def load(p):
    with open(path(p)) as f:
        return json.load(f)


def sha(p):
    h = hashlib.sha256()
    with open(path(p), "rb") as f:
        h.update(f.read())
    return h.hexdigest()


# Rounding convention: a stored bound is the binary64 value in the record (JSON round-trips binary64 exactly), and
# it is converted to the exact rational Fraction(x). Printing rounds that rational outward with integer floor/ceiling.
def _fmt(n, d):
    """The decimal string of n / 10^d for an integer n, with exactly d digits after the point."""
    sign, n = ("-" if n < 0 else ""), abs(n)
    if d == 0:
        return sign + str(n)
    return "%s%d.%0*d" % (sign, n // 10 ** d, d, n % 10 ** d)


def up_frac(q, d):
    """Round an exact rational up to d decimals."""
    q = F(q)
    n = -((-q.numerator * 10 ** d) // q.denominator)        # ceiling
    assert F(n, 10 ** d) >= q
    return _fmt(n, d)


def dn_frac(q, d):
    """Round an exact rational down to d decimals."""
    q = F(q)
    n = (q.numerator * 10 ** d) // q.denominator             # floor
    assert F(n, 10 ** d) <= q
    return _fmt(n, d)


def up(x, d):
    """Round the exact value of the binary64 number x up to d decimals."""
    return up_frac(F(float(x)), d)


def dn(x, d):
    """Round the exact value of the binary64 number x down to d decimals."""
    return dn_frac(F(float(x)), d)


def exact_decimal(q):
    """The terminating decimal expansion of a rational whose denominator has no prime factors other than 2 and 5."""
    q = F(q)
    d = 0
    while (q * 10 ** d).denominator != 1:
        d += 1
        assert d < 40, q
    return _fmt((q * 10 ** d).numerator, d)


def frac_tex(s):
    fr = F(s)
    if fr.denominator == 1:
        return str(fr.numerator)
    return r"\tfrac{%d}{%d}" % (fr.numerator, fr.denominator)


def tt(p):
    """A file path for \\texttt{}, with underscores escaped and break points after slashes."""
    return p.replace("_", r"\_").replace("/", r"/\allowbreak ")


def thousands(n):
    return "{:,}".format(n).replace(",", "{,}")


macros = {}
records = []      # (section, role, path) for tab:records
sources = {}      # program -> {sha prefix: set of record labels}


def note_sources(label, srcs):
    """Record the program hashes of a record, with paths relative to the repository root. Step-1 v4 records
    point to damping/cert/; the v3 kernel/qeval used by the step-2 off-corner and v6 trace records are shown
    at their pinned copies in damping/cert/src_v3/."""
    for prog, h in srcs.items():
        if "/" not in prog:                   # the step-1 records name damping/cert/ files bare
            prog = "damping/cert/" + prog
        name = prog[len("damping/cert/"):] if prog.startswith("damping/cert/") else None
        if name in ("qeval.py", "kernel.py") and h[:8] == V3[name]:
            prog = "damping/cert/src_v3/" + name
        elif name in V4:
            assert h[:8] == V4[name], (label, prog, h)
        sources.setdefault(prog, {}).setdefault(h[:8], set()).add(label)


def lam(e):
    """lambda/Sigma = 1 + eta as a terminating decimal."""
    q = 1 + e
    return exact_decimal(q)


# ====================================================================== Section 10: the gap
GAP_RUNS = {
    "3/2": ["damping/cert/runs/v4_k3_2_L256_nr128_ew.json", "damping/cert/runs/v4_k3_2_L1024_nr512_ew.json"],
    "7/4": ["damping/cert/runs/v4_k7_4_L512_nr256_ew.json", "damping/cert/runs/v4_k7_4_L1024_nr256_ew.json"],
    "2": ["damping/cert/runs/v4_k2_L256_nr128_ew.json", "damping/cert/runs/v4_k2_L1024_nr256_ew.json"],
}
GAP_CITED = {"3/2": "damping/cert/runs/v4_k3_2_L1024_nr512_ew.json",
             "7/4": "damping/cert/runs/v4_k7_4_L1024_nr256_ew.json",
             "2": "damping/cert/runs/v4_k2_L1024_nr256_ew.json"}
# reviewed post-Codex-audit (v4) step-1 sources, REVIEW-FIXES-2026-11-29
V4 = {"ivl.py": "1f9de5e6", "arbprep.py": "df484fa7", "qeval.py": "d27a5011", "kernel.py": "126251ee", "run.py": "f4ed0370"}
# pinned step-1 v3 sources used by the step-2 off-corner records and v6 traces (damping/cert/src_v3/)
V3 = {"ivl.py": "1f9de5e6", "arbprep.py": "df484fa7", "qeval.py": "643b6577", "kernel.py": "dd47cb23", "run.py": "c6169051"}
KNAME = {"3/2": "ThreeHalves", "7/4": "SevenFourths", "2": "Two"}

rows = []
for k, runs in GAP_RUNS.items():
    for p in runs:
        d = load(p)
        assert d["certified"] is True and d["params"]["k"] == k and d["params"]["accum"] == "ew"
        assert d["stats"]["g1_fail_unresolved"] == 0
        assert d["result"]["bound"] == d["result"]["bound_combined"] < 1
        assert all(d["sources"][f][:8] == h for f, h in V4.items()), p
        # B0' (node iB0) lies below the last node r_{surf_lo} < R, so the corner region contains a neighbourhood
        # of the corner (E0, 0) (Section 10.2, Fubini step)
        assert d["corner"]["iB0"] < d["arbprep_meta"]["surf_lo"], p
        cited = p == GAP_CITED[k]
        b = up(d["result"]["bound"], 5)
        rows.append(r"$%s$ & $%d^2$ & %d & %s & [%s, %s] & %s & %s & %s \\" % (
            frac_tex(k), d["params"]["nlat"], d["params"]["nr"], thousands(d["stats"]["boxes"]),
            dn(d["T0_lo"], 5), up(d["T0_hi"], 5),
            dn(d["arbprep_meta"]["corner"]["c1"], 3), dn(d["corner"]["c2p"], 2),
            (r"\textbf{%s}" % b) if cited else b))
        if cited:
            nm = KNAME[k]
            macros["GapBound" + nm] = up(d["result"]["bound"], 4)
            macros["GapTzeroLo" + nm] = dn(d["T0_lo"], 5)
            macros["GapTzeroHi" + nm] = up(d["T0_hi"], 5)
            macros["GapCone" + nm] = dn(d["arbprep_meta"]["corner"]["c1"], 3)
            macros["GapCache" + nm] = d["arbprep_cache_sha256"][:8]
            macros["GapEdgeN" + nm] = thousands(d["arbprep_meta"]["corner"]["rec_n"])
            macros["GapNr" + nm] = str(d["params"]["nr"])
            macros["GapBoxes" + nm] = thousands(d["stats"]["boxes"])
            records.append(("gap", r"$k=%s$" % frac_tex(k), p))
            note_sources(r"gap $k=%s$" % frac_tex(k), d["sources"])
    rows.append(r"\addlinespace")
rows.pop()
with open(os.path.join(GEN, "gap_table.tex"), "w") as f:
    f.write("\n".join(rows) + "\n")
d2 = load(GAP_CITED["2"])
assert d2["arbprep_meta"]["corner"]["rec_n"] == 128000          # the confirmation line of Prop. sup
for k in GAP_CITED:
    p = load(GAP_CITED[k])
    assert p["params"]["N"] == 16 and p["params"]["nphi"] == 512 and p["params"]["refine_depth"] == 6
# edge_sup records (Prop. sup) that supply T0^- and the corner constants; hashes as stored in every gap record
for p, use in [("period/cert/edge_sup_points_2026-11-27.jsonl", r"corner constants, $k=\tfrac32$"),
               ("period/cert/edge_sup_points_ext_2026-11-28.jsonl", r"corner constants, $k=\tfrac74,2$")]:
    for k in GAP_CITED:
        assert load(GAP_CITED[k])["sources"][p] == sha(p)
    records.append(("gap", use, p))
steady_n = {load(GAP_CITED[k])["arbprep_meta"]["n"] for k in GAP_CITED}
assert len(steady_n) == 1, steady_n          # one steady-state grid for all three exponents
macros["GapSteadyN"] = thousands(steady_n.pop())
R_END = {"3/2": "1.0727", "7/4": "1.3325", "2": "1.6836"}   # the r_end column of Table tab:sup
for k in GAP_CITED:
    assert load(GAP_CITED[k])["arbprep_meta"]["r_end"] == R_END[k]
macros["GapModes"] = "16"
macros["GapNphi"] = "512"

# floating-point (non-rigorous) Nystrom values of ||M_Sigma||, graded grid (damping/probe/, SCOPE Table B)
flt = {}
for fn in ["out_grade_poly_a.jsonl", "out_grade_poly_b.jsonl", "out_grade_poly_c.jsonl"]:
    for line in open(path("damping/probe/" + fn)):
        if line.strip():
            e = json.loads(line)
            if e["kind"] == "poly" and e["lam_frac"] == 1.0 and e["kappa"] == 1.0:
                flt[F(e["par"]).limit_denominator(8)] = e["nys_top"][0]
macros["GapFloatThreeHalves"] = "%.2f" % flt[F(3, 2)]
macros["GapFloatSevenFourths"] = "%.2f" % flt[F(7, 4)]
macros["GapFloatTwo"] = "%.2f" % flt[F(2)]

# ====================================================================== Section 11: the cells
E = "damping/embedded_cert/"
V6 = E + "v6/"
# Theorem T (the threshold cell) has its own total record; the others come from v6/cell_sum.py.
# All trace records and totals are the post-Codex-audit v6 replays (REVIEW-FIXES-2026-11-29).
CELLS = [
    dict(name="T", total=V6 + "totals/total_v6_T.json", variant="uniform", strip="H0p"),
    dict(name="Tp", total=V6 + "totals/total_v6_Tp_nr256.json", variant="1", strip="H0p"),
    dict(name="Ad", total=V6 + "totals/total_v6_A2d_nr256.json", variant="0", strip="H0p"),
    dict(name="Ath", total=V6 + "totals/total_v6_A3_nr256.json", variant="0", strip="H0p"),
    dict(name="Afo", total=V6 + "totals/total_v6_A4_nr256.json", variant="0", strip="H0p"),
    dict(name="Afi", total=V6 + "totals/total_v6_A5_band2_nr512.json", variant="0", strip="H0p"),
    dict(name="Asi", total=V6 + "totals/total_v6_A6_band2_n160_nr512.json", variant="0", strip="H0p"),
    dict(name="Ase", total=V6 + "totals/total_v6_A7_band4_n80_nr512.json", variant="0", strip="H1s"),
]
# Second certificates that need Lemma dec only (factor 1 inside the corner): REVIEW-CHAIN 11.2, REVIEW-BATCH3 3.2, REVIEW-FIXES
FALLBACK = {"Ad": V6 + "totals/total_v6_A2d_dec_nr512.json", "Ath": V6 + "totals/total_v6_A3_dec_nr512.json"}
# Strengthened H1-s v6 totals for A5 and A6 (REVIEW-BATCH4, REVIEW-FIXES)
H1S_EXTRA = {"Afi": V6 + "totals/total_v6_A5_band4_nr512.json", "Asi": V6 + "totals/total_v6_A6_band4_n80_nr512.json"}

rows = []
eta_prev = F(0)
min_margin = None
for c in CELLS:
    tot = load(c["total"])
    ins = list(tot["inputs"].items())
    for p, h in ins:
        assert sha(p) == h, (c["name"], p)
    off_p = [p for p, _ in ins if "offcorner" in p or "boxwise" in p]
    tr_p = [p for p, _ in ins if p not in off_p]
    assert len(ins) == 2 and len(off_p) == 1 and len(tr_p) == 1
    off, tr = load(off_p[0]), load(tr_p[0])
    assert "sup_trace_bound" in tr and V6 + "strip_cert.py" in tr["sources"]
    if c["name"] == "T":
        rho = F(tot["rho_over_T0"])
        xi, zeta = 1 - 2 * rho, rho
        eta_lo, eta_hi = F(0), F(tot["eta_max"])
        B = tot["B_off"]
        row = [r for r in off["rows"] if F(r["rho_over_T0"]) == rho and F(r["eta"]) == eta_hi]
        assert len(row) == 1 and row[0]["B_off"] == B and row[0]["admissible"]
        assert F(tr["params"]["rho_over_T0"]) == rho and F(tr["params"]["eta_max"]) == eta_hi
        assert off["record"] == "damping/cert/runs/v3_k3_2_L1024_nr512_ew.npz"
        jrec = off["record"][:-len(".npz")] + ".json"
        jd = load(jrec)
        assert jrec == "damping/cert/runs/v3_k3_2_L1024_nr512_ew.json" and jd["certified"] is True and jd["params"]["accum"] == "ew"
        assert all(jd["sources"][f][:8] == h for f, h in V3.items())
        assert off["sources"][jrec] == sha(jrec)
        assert off["record_bound"] == jd["result"]["bound"]
        assert sha(off["record"]) == off["sources"][off["record"]]
        records.append(("gap", r"$k=\tfrac32$, stored v3 majorant (input of $]1,1.02]$)", off["record"]))
        nr = jd["params"]["nr"]
        nsub = tr["params"]["ncell"]
        note_sources(r"$]%s,%s]$" % (lam(eta_lo), lam(eta_hi)), off["sources"])
        macros["EmbTEpsB"] = up(row[0]["eps_b"], 4)
        macros["EmbTEpsC"] = up(row[0]["eps_c"], 4)
        macros["EmbTFmax"] = up(max(s["F_bound"] for s in tr["subcells"]), 4)
        macros["EmbTSmax"] = up(max(s["S_bound"] for s in tr["subcells"]), 4)
    else:
        eta_lo, eta_hi = F(tot["eta_lo"]), F(tot["eta_hi"])
        xi, zeta = F(tot["xi"]), F(tot["zeta"])
        B = tot["B_off_bw"]
        assert off["bound"] == B and F(off["eta_hi"]) == eta_hi and off["accum"] == "ew" and off["nlat"] == 1024
        if "rho_over_T0" in off:              # coupled cut of Lemma 9.3-bw
            assert 1 - 2 * F(off["rho_over_T0"]) == xi and F(off["rho_over_T0"]) == zeta
            assert F(tr["params"]["rho_over_T0"]) == zeta
        else:
            assert F(off["xi"]) == xi and F(off["zeta"]) == zeta
            assert F(tr["params"]["xi"]) == xi and F(tr["params"]["zeta"]) == zeta
        assert F(tr["params"]["eta_lo"]) == eta_lo and F(tr["params"]["eta_hi"]) == eta_hi
        assert tr["params"]["ncell"] == tot["trace_subcells"]
        assert list(tot["B_off_lattice"]) == [1024, off["nr"], "ew"]
        nr = off["nr"]
        nsub = tr["params"]["ncell"]
        note_sources(r"$]%s,%s]$" % (lam(eta_lo), lam(eta_hi)), off["sources"])
    assert tr["sup_trace_bound"] == tot["sup_trace_bound"]
    assert tr["inf_N_boxes"] == 0                           # no box with N = infinity
    t1mins = [sc["t1min"] for sc in tr["subcells"]]
    assert all(t1mins[i] >= t1mins[-1] for i in range(len(t1mins))), c["name"]   # the last subcell has the smallest t_1min
    assert all(s.get("far_inf_N_to_strip", 0) == 0 for s in tr["subcells"])
    # the c_E region {T_up >= T_c} lies in the corner: T_c > xi * T0_hi
    assert F(tr["cE_region_Tc"]) > xi * F(tr.get("T0_hi", off.get("T0_hi", load(GAP_CITED["3/2"])["T0_hi"])))
    assert max(s["F_plus_S"] for s in tr["subcells"]) <= tr["sup_trace_bound"]
    # subcells tile ]eta_lo, eta_hi]
    sub = [(F(s["eta_lo"]), F(s["eta_hi"])) for s in tr["subcells"]]
    assert sub[0][0] == eta_lo and sub[-1][1] == eta_hi and all(sub[i][1] == sub[i + 1][0] for i in range(len(sub) - 1))
    # contiguity of the chain
    assert eta_lo == eta_prev, c["name"]
    eta_prev = eta_hi
    # admissibility (1 + eta_hi)(xi + zeta)^2 < 1, exactly
    adm = (1 + eta_hi) * (xi + zeta) ** 2
    assert adm < 1
    # exact sum and the stored rounded-up total
    exact = F(B) + F(tot["sup_trace_bound"])
    assert exact <= F(tot["sum_decimal_up_1e10"]) and tot["below_one"] is True and exact < 1
    margin = 1 - exact
    min_margin = margin if min_margin is None else min(min_margin, margin)
    w = F(tr["params"]["w_over_T0"])
    assert tr["cE_min"] > 0                                 # c_E of Lemma cE is positive on the whole region
    # the factor inside the corner, read off the program that made the off-corner record
    srcs = off["sources"]
    if E + "threshold_cell.py" in srcs:
        derived = "uniform"
    elif E + "boxwise_v2.py" in srcs:
        derived = "0"
    elif E + "boxwise_off.py" in srcs and E + "boxwise_dec.py" not in srcs:
        derived = "1"
    else:
        raise AssertionError("unknown off-corner program for " + c["name"])
    assert derived == c["variant"], (c["name"], derived)
    inside = {"uniform": "--", "1": "1", "0": "0"}[derived]
    rows.append(r"$]%s,%s]$ & $(%s,\,%s)$ & %s & %s & %s & %d & $%s$ & %s & %s & %s & %s \\" % (
        lam(eta_lo), lam(eta_hi), frac_tex(str(xi)), frac_tex(str(zeta)), up_frac(adm, 4),
        inside, nr, nsub, frac_tex(str(w)), dn(tr["cE_min"], 2),
        up(B, 4), up(tot["sup_trace_bound"], 4), up_frac(exact, 4)))
    nm = c["name"]
    macros["Emb%sTotal" % nm] = up_frac(exact, 4)
    macros["Emb%sTotalTen" % nm] = tot["sum_decimal_up_1e10"]
    macros["Emb%sBoff" % nm] = up(B, 4)
    macros["Emb%sTrace" % nm] = up(tot["sup_trace_bound"], 4)
    macros["Emb%sMargin" % nm] = dn_frac(margin, 3)
    macros["Emb%sCE" % nm] = dn(tr["cE_min"], 2)
    macros["Emb%sLo" % nm] = lam(eta_lo)
    macros["Emb%sHi" % nm] = lam(eta_hi)
    if "diagonal_boxes" in tr:
        macros["Emb%sDiag" % nm] = str(tr["diagonal_boxes"])
        macros["Emb%sCEDiag" % nm] = str(tr["cE_diag_boxes"])
        if nm in ("Afi", "Asi"):
            # Every box that is not far lies in the c_E region; cE_diag_boxes = 0 implies every diagonal box is far.
            assert tr["cE_diag_boxes"] == 0
        else:
            # Ase (]1.175, 1.2]): 2 diagonal boxes in the c_E region (bounded by Lemma CE-d); v6/strip_cert.py
            # unconditionally aborts if any diagonal box enters the strip of any subcell.
            assert nm == "Ase" and tr["cE_diag_boxes"] == 2 and V6 + "band_cert4.py" in tr["sources"]
    else:
        # band_cert / corner_cert abort on a diagonal corner box, so the corner had none
        assert "cE_diag_boxes" not in tr
        macros["Emb%sDiag" % nm] = "0"
        macros["Emb%sCEDiag" % nm] = "0"
    label = r"$]%s,%s]$" % (lam(eta_lo), lam(eta_hi))
    records.append(("cell", label + " off-corner", off_p[0]))
    records.append(("cell", label + " trace", tr_p[0]))
    records.append(("cell", label + " total", c["total"]))
    note_sources(label, tr["sources"])
    note_sources(label, tot["sources"])
    if nm in FALLBACK:
        fb = load(FALLBACK[nm])
        for p, h in fb["inputs"].items():
            assert sha(p) == h
        # the second certificate uses the same trace record (same file, same hash) as the primary one
        trfb = [(p, h) for p, h in fb["inputs"].items() if "boxwise" not in p]
        assert trfb == [(tr_p[0], tot["inputs"][tr_p[0]])], (nm, trfb)
        assert F(fb["eta_lo"]) == eta_lo and F(fb["eta_hi"]) == eta_hi and F(fb["xi"]) == xi and F(fb["zeta"]) == zeta
        fexact = F(fb["B_off_bw"]) + F(fb["sup_trace_bound"])
        assert fexact <= F(fb["sum_decimal_up_1e10"]) < 1 and fb["sup_trace_bound"] == tot["sup_trace_bound"]
        offfb = [p for p in fb["inputs"] if "boxwise_dec" in p]
        assert len(offfb) == 1 and load(offfb[0])["bound"] == fb["B_off_bw"]
        assert load(offfb[0])["accum"] == "ew" and E + "boxwise_v2.py" not in load(offfb[0])["sources"]  # factor 1
        macros["Emb%sDecTotal" % nm] = up_frac(fexact, 4)
        macros["Emb%sDecBoff" % nm] = up(fb["B_off_bw"], 4)
        records.append(("cell", label + " off-corner, factor 1", offfb[0]))
        records.append(("cell", label + " total, factor 1", FALLBACK[nm]))
        note_sources(label, load(offfb[0])["sources"])
    if nm in H1S_EXTRA:
        hx = load(H1S_EXTRA[nm])
        for p, h in hx["inputs"].items():
            assert sha(p) == h
        hexact = F(hx["B_off_bw"]) + F(hx["sup_trace_bound"])
        assert hexact <= F(hx["sum_decimal_up_1e10"]) < 1 and hx["below_one"] is True
        macros["Emb%sHoneTotal" % nm] = up_frac(hexact, 4)

with open(os.path.join(GEN, "cells_table.tex"), "w") as f:
    f.write("\n".join(rows) + "\n")
end = 1 + eta_prev
macros["EmbEnd"] = exact_decimal(end)
macros["EmbEndFrac"] = frac_tex(str(end))
macros["EmbNCells"] = str(len(CELLS))
macros["EmbMinMargin"] = dn_frac(min_margin, 3)

# ---------------------------------------------------------------- record and source tables
lines = {"gap": [], "cell": []}
for sec, role, p in records:
    shown = p[len(E):] if sec == "cell" else p      # cell records: path relative to damping/embedded_cert/
    assert sec == "gap" or p.startswith(E)
    lines[sec].append(r"%s & \texttt{%s} & \texttt{%s} \\" % (role, tt(shown), sha(p)[:8]))
with open(os.path.join(GEN, "records_gap_table.tex"), "w") as f:
    f.write("\n".join(lines["gap"]) + "\n")
with open(os.path.join(GEN, "records_cells_table.tex"), "w") as f:
    f.write("\n".join(lines["cell"]) + "\n")
lines = []
# Every program in Table tab:sources matches the live repository file at its recorded hash (no exceptions).
for prog in sorted(sources):
    if prog.endswith((".json", ".jsonl", ".npz")):      # records, listed in tab:records
        continue
    live = sha(prog)[:8]
    assert live in sources[prog], (prog, live, sorted(sources[prog]))
    hs = ", ".join(sorted(sources[prog]))
    lines.append(r"\texttt{%s} & \texttt{%s} \\" % (tt(prog), hs))
with open(os.path.join(GEN, "sources_table.tex"), "w") as f:
    f.write("\n".join(lines) + "\n")

# ====================================================================== King cover counts (abstract, Section 8)
kings = [json.loads(l) for l in open(path("cert3/cover_kings.jsonl")) if l.strip()]
kext = [json.loads(l) for l in open(path("cert3/king_ext/records/cover_ext.jsonl")) if l.strip()]
x = F(0)
for d in kings + kext:
    assert d["certified"] is True and d["model"] == "kings" and F(d["param_lo"]) == x and F(d["param_hi"]) >= x
    x = F(d["param_hi"])
assert F(kings[-1]["param_hi"]) == F(3, 4) and x == 1
macros["KingCoverN"] = str(len(kings) + len(kext))
macros["KingCoverNsep"] = thousands(len(kings) + len(kext))
macros["KingExtNsep"] = thousands(len(kext))

es = load(GAP_CITED["3/2"])["sources"]
macros["ShaEdgeSup"] = es["period/cert/edge_sup_points_2026-11-27.jsonl"][:8]
macros["ShaEdgeSupExt"] = es["period/cert/edge_sup_points_ext_2026-11-28.jsonl"][:8]
for f_, h in V4.items():
    macros["Sha" + f_.split(".")[0].capitalize()] = h
macros["ShaKernelVthree"] = V3["kernel.py"]
macros["ShaQevalVthree"] = V3["qeval.py"]

with open(os.path.join(GEN, "damping_macros.tex"), "w") as f:
    for k_, v in macros.items():
        f.write("\\newcommand{\\%s}{%s}\n" % (k_, v))
for k_, v in macros.items():
    print(k_, "=", v)
