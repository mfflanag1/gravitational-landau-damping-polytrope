#!/usr/bin/env python3
"""Extract all verified Track B + Step 3 + master ]0, inf[ numbers into paper_full/generated/.

Runs `verify_all_0_inf.run_all_checks()` first (strictly fail-closed across all 7
hard-pinned manifests, 42 exact-Fraction .npz CW replays, and all 1,034 strictly
disjoint-interior cells on ]0, inf[) and writes:
  - paper_full/generated/full_numbers.tex       (all LaTeX macros; verified outward rounding)
  - paper_full/generated/full_summary.json      (machine-readable summary of ]0, inf[)
  - paper_full/generated/gate3_table.tex        (Gate 3 A8 & A9 table rows)
  - paper_full/generated/thresh4_table.tex      (4*Sigma bridge v2 c1..c6 table rows)
  - paper_full/generated/phase2_table.tex       (Phase 2 v2 bulk summary rows)
  - paper_full/generated/tracecells_z0_table.tex (L1024 x=9 + Lemma Z0 crossing rows)
  - paper_full/generated/master_regime_table.tex (Master ]0, inf[ 8-regime spectral roadmap rows)
  - paper_full/generated/manifests_table.tex    (All 7 hard-pinned SHA-256 manifests + RAGE.md)

Every printed upper bound is rounded UP in exact Fraction arithmetic; every printed lower
bound or margin is rounded DOWN in exact Fraction arithmetic.

Usage:
  nice -n 10 python3 -I paper_full/scripts/extract_full.py
"""
import argparse
import json
import os
import sys
from fractions import Fraction as Fr

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)
GEN = os.path.normpath(os.path.join(HERE, "..", "generated"))
os.makedirs(GEN, exist_ok=True)

import verify_all_0_inf as V  # noqa: E402


def thousands(n):
    return "{:,}".format(int(n)).replace(",", "{,}")


def frac_tex(s):
    q = Fr(s)
    if q.denominator == 1:
        return str(q.numerator)
    return r"\tfrac{%d}{%d}" % (q.numerator, q.denominator)


def dec_exact(s):
    q = Fr(s)
    d = 0
    while (q * 10 ** d).denominator != 1:
        d += 1
        if d > 20:
            return frac_tex(s)
    n = (q * 10 ** d).numerator
    if d == 0:
        return str(n)
    return "%d.%0*d" % (n // 10 ** d, d, n % 10 ** d)


def tt(p):
    return (
        p.replace("_", r"\_\allowbreak ")
        .replace("/", r"/\allowbreak ")
        .replace("-", r"-\allowbreak ")
    )


def sci_dn(q, sig=2):
    """Outward downward rounding for a small positive rational in scientific notation (e.g. 3.4e-5)."""
    q = Fr(q)
    assert q > 0
    exp = 0
    val = q
    while val < 1:
        val *= 10
        exp -= 1
    while val >= 10:
        val /= 10
        exp += 1
    mant = V.floor_dec(val, sig)
    return r"%s\cdot 10^{%d}" % (mant, exp)


def main():
    ap = argparse.ArgumentParser(description="Extract all verified ]0, inf[ numbers for paper_full.")
    ap.parse_args()

    res = V.run_all_checks()
    if not (res["ok"] and res["full_0_inf_certified"]):
        print("ABORTING extract_full.py: verification failed:", file=sys.stderr)
        for e in res["errors"]:
            print("  -", e, file=sys.stderr)
        sys.exit(1)

    m = {}  # LaTeX macro name -> string value

    # ------------------------------------------------------------------ Shared constants & archived caches
    m["FullArbCacheSha"] = V.PINNED_ARBPREP_CONTENT_SHA256[:8]
    m["FullRageSha"] = res["rage"]["sha256"][:8]
    caches = res["cells_v3"]["caches"]["caches"]
    m["CellboxFiveSha"] = caches[512]["content_sha256"][:8]
    m["CellboxTenSha"] = caches[1024]["content_sha256"][:8]
    m["CellboxFiveFileSha"] = caches[512]["file_sha256"][:8]
    m["CellboxTenFileSha"] = caches[1024]["file_sha256"][:8]

    m["FullStepOneBoundTen"] = res["step1_v4"]["worst_bound_ceil10"]
    m["FullStepOneMargin"] = V.floor_dec(res["step1_v4"]["min_margin_exact"], 4)
    m["FullStepTwoWorstTen"] = res["step2_v6"]["worst_bound_ceil10"]
    m["FullStepTwoMargin"] = V.floor_dec(res["step2_v6"]["min_margin_exact"], 4)

    # ------------------------------------------------------------------ Gate 3 (]6/5, 5/4])
    g3_rows = res["gate3"]["rows"]
    a8, a9 = g3_rows[0], g3_rows[1]
    m["GateThreeNCells"] = str(res["gate3"]["cells"])
    m["GateThreeAeightOff"] = V.ceil_dec(a8["B_off_exact"], 4)
    m["GateThreeAeightOffTen"] = a8["B_off_ceil10"]
    m["GateThreeAeightTrace"] = V.ceil_dec(a8["trace_exact"], 4)
    m["GateThreeAeightTraceTen"] = a8["trace_ceil10"]
    m["GateThreeAeightTotal"] = V.ceil_dec(a8["total_exact"], 4)
    m["GateThreeAeightTotalTen"] = a8["total_ceil10"]
    m["GateThreeAeightMargin"] = V.floor_dec(a8["margin_exact"], 4)
    m["GateThreeAeightCE"] = V.floor_dec(Fr(a8["cE_min"]), 2)
    m["GateThreeAeightSha"] = a8["total_sha256"][:8]

    m["GateThreeAnineOff"] = V.ceil_dec(a9["B_off_exact"], 4)
    m["GateThreeAnineOffTen"] = a9["B_off_ceil10"]
    m["GateThreeAnineTrace"] = V.ceil_dec(a9["trace_exact"], 4)
    m["GateThreeAnineTraceTen"] = a9["trace_ceil10"]
    m["GateThreeAnineTotal"] = V.ceil_dec(a9["total_exact"], 4)
    m["GateThreeAnineTotalTen"] = a9["total_ceil10"]
    m["GateThreeAnineMargin"] = V.floor_dec(a9["margin_exact"], 4)
    m["GateThreeAnineCE"] = V.floor_dec(Fr(a9["cE_min"]), 2)
    m["GateThreeAnineSha"] = a9["total_sha256"][:8]
    m["GateThreeWorstTotal"] = V.ceil_dec(res["gate3"]["worst_bound_exact"], 4)
    m["GateThreeWorstTotalTen"] = res["gate3"]["worst_bound_ceil10"]
    m["GateThreeMinMargin"] = V.floor_dec(res["gate3"]["min_margin_exact"], 4)

    g3_tex = []
    for r in g3_rows:
        g3_tex.append(
            r"\texttt{%s} & $]%s,%s]$ & $(%s,\,%s)$ & %s & %d & $%s$ & %s & %s & %s & %s & %s \\"
            % (
                r["name"],
                dec_exact(r["x_lo"]),
                dec_exact(r["x_hi"]),
                frac_tex(r["xi"]),
                frac_tex(r["zeta"]),
                r["adm_ceil4"],
                r["subcells"],
                frac_tex(r["w_over_T0"]),
                V.floor_dec(Fr(r["cE_min"]), 2),
                V.ceil_dec(r["B_off_exact"], 4),
                V.ceil_dec(r["trace_exact"], 4),
                r["total_ceil10"],
                V.floor_dec(r["margin_exact"], 4),
            )
        )
    with open(os.path.join(GEN, "gate3_table.tex"), "w", encoding="utf-8") as f:
        f.write("\n".join(g3_tex) + "\n")

    # ------------------------------------------------------------------ 4*Sigma Bridge v2 ([79/20, 9/2])
    t4 = res["thresh4_v2"]
    m["ThreshFourNCells"] = str(t4["cells"])
    m["NpzReplayedThreshFour"] = str(t4["npz_replayed_count"])
    m["ThreshFourWorstCell"] = t4["worst_cell"]
    m["ThreshFourWorstTotal"] = V.ceil_dec(t4["worst_bound_exact"], 4)
    m["ThreshFourWorstTotalTen"] = t4["worst_bound_ceil10"]
    m["ThreshFourMinMargin"] = V.floor_dec(t4["min_margin_exact"], 4)
    m["ThreshFourConeTotalTen"] = t4["rows"][0]["total_ceil10"]
    m["ThreshFourConeMargin"] = V.floor_dec(t4["rows"][0]["margin_exact"], 4)

    t4_tex = []
    for r in t4["rows"]:
        bracket_l = "[" if r["regime"] == "left" else "]"
        cut_s = "--" if r["xi2"] is None else r"$(%s,\,%s)$" % (frac_tex(r["xi2"]), frac_tex(r["zeta2"]))
        t4_tex.append(
            r"\texttt{%s} & $%s%s,%s]$ & %s & %s & %d & %s & %s & %s & %s & %s \\"
            % (
                r["name"],
                bracket_l,
                dec_exact(r["x_lo"]),
                dec_exact(r["x_hi"]),
                r["regime"],
                cut_s,
                r["ncell"],
                V.ceil_dec(r["cw_exact"], 4),
                V.ceil_dec(r["sup_S1_exact"], 4),
                V.ceil_dec(r["sup_TrC2_exact"], 4),
                r["total_ceil10"],
                V.floor_dec(r["margin_exact"], 4),
            )
        )
    with open(os.path.join(GEN, "thresh4_table.tex"), "w", encoding="utf-8") as f:
        f.write("\n".join(t4_tex) + "\n")

    # ------------------------------------------------------------------ Phase 2 v2 Bulk ([5/4, 79/20] & [9/2, 34/5])
    p2 = res["phase2_v2"]
    b1, b2 = p2["n1"], p2["n2"]
    m["PhaseTwoStatus"] = "certified"
    m["NpzReplayedPhaseTwo"] = str(p2["npz_replayed_count"])
    m["NpzReplayedTotal"] = str(res["npz_cw_replayed_total"])
    m["PhaseTwoNoneNCells"] = str(b1["cells"])
    m["PhaseTwoNoneWorstCell"] = r"[%s,\,%s]" % (
        frac_tex(b1["worst_cell"][0]),
        frac_tex(b1["worst_cell"][1]),
    )
    m["PhaseTwoNoneWorstTotal"] = V.ceil_dec(b1["worst_bound_exact"], 4)
    m["PhaseTwoNoneWorstTotalTen"] = b1["worst_bound_ceil10"]
    m["PhaseTwoNoneMinMargin"] = V.floor_dec(b1["min_margin_exact"], 6)
    m["PhaseTwoNoneMinMarginSci"] = sci_dn(b1["min_margin_exact"], 2)
    m["PhaseTwoNtwoNCells"] = str(b2["cells"])
    m["PhaseTwoNtwoWorstCell"] = r"[%s,\,%s]" % (
        frac_tex(b2["worst_cell"][0]),
        frac_tex(b2["worst_cell"][1]),
    )
    m["PhaseTwoNtwoWorstTotal"] = V.ceil_dec(b2["worst_bound_exact"], 4)
    m["PhaseTwoNtwoWorstTotalTen"] = b2["worst_bound_ceil10"]
    m["PhaseTwoNtwoMinMargin"] = V.floor_dec(b2["min_margin_exact"], 4)
    m["PhaseTwoTotalNCells"] = str(b1["cells"] + b2["cells"])
    w_p2 = max(b1["worst_bound_exact"], b2["worst_bound_exact"])
    m["PhaseTwoWorstTotal"] = V.ceil_dec(w_p2, 4)
    m["PhaseTwoWorstTotalTen"] = V.ceil_dec(w_p2, 10)
    m["PhaseTwoMinMargin"] = V.floor_dec(Fr(1) - w_p2, 6)
    m["PhaseTwoMinMarginSci"] = sci_dn(Fr(1) - w_p2, 2)

    p2_tex = []
    for label, n_res, b, wc_tex, mgn_tex in [
        (r"$[5/4,\,79/20]$", 1, b1, m["PhaseTwoNoneWorstCell"], r"$%s$" % m["PhaseTwoNoneMinMarginSci"]),
        (r"$[9/2,\,34/5]$", 2, b2, m["PhaseTwoNtwoWorstCell"], m["PhaseTwoNtwoMinMargin"]),
    ]:
        lat_s = ", ".join("$%d^2/%d$" % (nl, nr) for nl, nr in b["lattices"])
        p2_tex.append(
            r"%s & $n_{\mathrm{res}}=%d$ & %s & %d & $%s$ & %s & %s \\"
            % (label, n_res, lat_s, b["cells"], wc_tex, b["worst_bound_ceil10"], mgn_tex)
        )
    with open(os.path.join(GEN, "phase2_table.tex"), "w", encoding="utf-8") as f:
        f.write("\n".join(p2_tex) + "\n")

    # ------------------------------------------------------------------ Scalar Trace Cells v3 ([34/5, 800])
    cv = res["cells_v3"]
    m["CellsVthreeStatus"] = "certified"
    m["TraceTotalNCells"] = str(cv["total_cells"])
    m["TraceTotalNCellsSep"] = thousands(cv["total_cells"])
    m["TraceGateTwoCells"] = str(cv["gate2_cells"])
    m["TraceZzeroCells"] = str(cv["z0_cells"])
    m["TraceLfiveCells"] = str(cv["l512_cells"])
    m["TraceLtenCells"] = str(cv["l1024_cells"])
    m["TraceWorstCell"] = r"[%s,\,%s]" % (
        frac_tex(cv["worst_cell"][0]),
        frac_tex(cv["worst_cell"][1]),
    )
    m["TraceWorstLhs"] = V.ceil_dec(cv["worst_bound_exact"], 5)
    m["TraceWorstLhsTen"] = cv["worst_bound_ceil10"]
    m["TraceMinMarginSci"] = sci_dn(cv["min_margin_exact"], 2)
    z0_parts = [r["z0_part_exact"] for r in cv["z0_rows"]]
    m["ZzeroPartMax"] = V.ceil_dec(max(z0_parts), 4)
    m["ZzeroPartMin"] = V.ceil_dec(min(z0_parts), 4)

    z0_tex = []
    for r in cv["l1024_rows"]:
        z0_tex.append(
            r"%s & $[%s,\,%s]$ & $%d^2/%d$ & %s & -- & %s & %s \\"
            % (
                # Only the cell containing x = 9 is a crossing; the others are its L1024 neighbours.
                r"$x=9$ crossing" if Fr(r["x_lo"]) <= 9 <= Fr(r["x_hi"]) else r"$1024^2$ near $x=9$",
                frac_tex(r["x_lo"]),
                frac_tex(r["x_hi"]),
                r["n_lat"],
                r["nr"],
                r["beta"],
                r["lhs_ceil10"],
                V.floor_dec(r["margin_exact"], 4),
            )
        )
    z0_tex.append(r"\midrule")
    for r in cv["z0_rows"]:
        modes_s = ",".join(str(k) for k in r["z0_modes"])
        z0_tex.append(
            r"Lemma~Z0 ($n=%s$) & $[%s,\,%s]$ & $%d^2/%d$ & %s & %d (%s) & %s & %s \\"
            % (
                modes_s,
                frac_tex(r["x_lo"]),
                frac_tex(r["x_hi"]),
                r["n_lat"],
                r["nr"],
                r["beta"],
                r["z0_boxes"],
                V.ceil_dec(r["z0_part_exact"], 4),
                r["lhs_ceil10"],
                V.floor_dec(r["margin_exact"], 4),
            )
        )
    with open(os.path.join(GEN, "tracecells_z0_table.tex"), "w", encoding="utf-8") as f:
        f.write("\n".join(z0_tex) + "\n")

    # ------------------------------------------------------------------ Uniform Tail v3 ([800, inf[)
    tl = res["tail_v3"]
    m["TailLam"] = "800"
    m["TailNLat"] = str(tl["n_lat"])
    m["TailNNodes"] = str(tl["n_nodes"])
    m["TailNBoxes"] = thousands(tl["nboxes"])
    m["TailNDiag"] = str(tl["ndiag"])
    m["TailSupM"] = V.ceil_dec(tl["sup_m_exact"], 6)
    m["TailSupMTen"] = tl["sup_m_ceil10"]
    m["TailSupMBin"] = tl["sup_m_bin64"]
    m["TailAone"] = V.ceil_dec(tl["A1_exact"], 4)
    m["TailAoneTen"] = tl["A1_ceil10"]
    m["TailAoneBin"] = tl["A1_bin64"]
    m["TailBWp"] = V.ceil_dec(tl["BWp_exact"], 4)
    m["TailBWpTen"] = tl["BWp_ceil10"]
    m["TailX"] = V.ceil_dec(tl["X_exact"], 4)
    m["TailXTen"] = tl["X_ceil10"]
    m["TailCtopMin"] = V.floor_dec(Fr(tl["c_top_min"]), 3)
    m["TailTotal"] = V.ceil_dec(tl["total_exact"], 4)
    m["TailTotalTen"] = tl["total_ceil10"]
    m["TailSqrtLam"] = V.floor_dec(tl["sqrt_Lam_dn"], 4)
    m["TailSqrtLamTen"] = tl["sqrt_Lam_floor10"]
    m["TailMargin"] = V.floor_dec(tl["margin_exact"], 4)
    m["TailMarginTen"] = tl["margin_floor10"]
    m["TailHeadroom"] = V.floor_dec(tl["headroom_exact"], 2)
    m["TailRatio"] = V.ceil_dec(tl["ratio_exact"], 4)
    m["TailRecordSha"] = tl["record_sha256"][:8]
    m["TailNpzSha"] = tl["npz_sha256"][:8]
    m["TailLemmaMSha"] = tl["lemma_m_sha256"][:8]

    # ------------------------------------------------------------------ Hard-Pinned Manifest Hashes & Totals (7 manifests)
    m_name_map = {
        "v4": "Vfour",
        "v6": "Vsix",
        "GATE3": "GateThree",
        "PHASE2_V2": "PhaseTwo",
        "THRESH4_V2": "ThreshFour",
        "CELLS_V3": "CellsVthree",
        "TAIL_V3": "Tail",
    }
    total_manifest_files = 0
    for k, camel in m_name_map.items():
        mi = res["manifests"][k]
        assert mi["exists"] and mi["pinned"] and mi["ok"], "manifest %s not verified" % k
        m["ShaManifest" + camel] = mi["sha256"][:8]
        m["FilesManifest" + camel] = str(mi["files_total"])
        total_manifest_files += mi["files_total"]
    m["TotalFrozenManifestFiles"] = thousands(total_manifest_files)

    # Global cell count
    full_cells = (
        res["step1_v4"]["cells"]
        + res["step2_v6"]["cells"]
        + res["gate3"]["cells"]
        + p2["n1"]["cells"]
        + res["thresh4_v2"]["cells"]
        + p2["n2"]["cells"]
        + cv["total_cells"]
        + res["tail_v3"]["cells"]
    )
    m["FullTotalCells"] = thousands(full_cells)

    # ------------------------------------------------------------------ Master ]0, inf[ Roadmap Table (8 regimes)
    master_rows = [
        (r"$]0,1]$", r"Gap + $\lambda=\Sigma$ (v4)", "1",
         res["step1_v4"]["worst_bound_ceil10"], m["FullStepOneMargin"],
         r"Colab + local CW", m["ShaManifestVfour"]),
        (r"$]1,\tfrac65]$", r"Cells \texttt{T}--\texttt{A7} (v6)", str(res["step2_v6"]["cells"]),
         res["step2_v6"]["worst_bound_ceil10"], m["FullStepTwoMargin"],
         r"Colab + local repl.", m["ShaManifestVsix"]),
        (r"$]\tfrac65,\tfrac54]$", r"Gate~3 \texttt{A8}--\texttt{A9} (NC~v2)", str(res["gate3"]["cells"]),
         res["gate3"]["worst_bound_ceil10"], m["GateThreeMinMargin"],
         r"Colab + local CW", m["ShaManifestGateThree"]),
        (r"$[\tfrac54,\tfrac{79}{20}]$", r"Phase~2~v2 ($n_{\mathrm{res}}=1$)", str(b1["cells"]),
         b1["worst_bound_ceil10"], r"$%s$" % m["PhaseTwoNoneMinMarginSci"],
         r"Colab + local CW", m["ShaManifestPhaseTwo"]),
        (r"$[\tfrac{79}{20},\tfrac92]$", r"$4\Sigma$ bridge~v2 (\texttt{c1}--\texttt{c6})", str(t4["cells"]),
         t4["worst_bound_ceil10"], m["ThreshFourMinMargin"],
         r"Local ARM64 + CW", m["ShaManifestThreshFour"]),
        (r"$[\tfrac92,\tfrac{34}{5}]$", r"Phase~2~v2 ($n_{\mathrm{res}}=2$)", str(b2["cells"]),
         b2["worst_bound_ceil10"], m["PhaseTwoNtwoMinMargin"],
         r"Colab + local CW", m["ShaManifestPhaseTwo"]),
        (r"$[\tfrac{34}{5},800]$", r"Trace cells v3 + Z0", thousands(cv["total_cells"]),
         cv["worst_bound_ceil10"], r"$%s$" % m["TraceMinMarginSci"],
         r"100\% local ARM64", m["ShaManifestCellsVthree"]),
        (r"$[800,\infty[$", r"Uniform tail v3 (W$'$+Z)", "1",
         r"$%s/\sqrt{800}$" % tl["total_ceil10"], r"$%s/\sqrt{800}$" % m["TailMargin"],
         r"100\% local ARM64", m["ShaManifestTail"]),
    ]
    with open(os.path.join(GEN, "master_regime_table.tex"), "w", encoding="utf-8") as f:
        for row in master_rows:
            f.write(
                r"%s & %s & %s & %s & %s & %s & \texttt{%s} \\" % row + "\n"
            )

    # ------------------------------------------------------------------ Manifests Table (7 hard-pinned manifests + RAGE.md)
    manifest_meta = [
        ("v4", r"Step~1 gap ($]0,\Sigma]$)", r"internal reviews; cross-model audits (2~Dec)"),
        ("v6", r"Step~2 near-threshold ($]\Sigma,1.2\Sigma]$)", r"internal reviews; cross-model audits (2~Dec)"),
        ("GATE3", r"Gate~3 ($]1.2\Sigma,1.25\Sigma]$)", r"internal reviews; cross-model audits (2~Dec)"),
        ("PHASE2_V2", r"Phase~2~v2 ($[5/4,79/20]\cup[9/2,34/5]$)", r"re-audit (3~Dec): 36/36 exact replays; no cell recomputed"),
        ("THRESH4_V2", r"$4\Sigma$ bridge~v2 ($[79/20,9/2]$)", r"re-audit (3~Dec): 6/6 exact replays; cell \texttt{c3} recomputed"),
        ("CELLS_V3", r"Scalar trace v3 + Z0 ($[34/5,800]$)", r"re-audit (3~Dec): 980/980 cells recomputed bit for bit"),
        ("TAIL_V3", r"Uniform tail v3 ($[800,\infty[$)", r"re-audit (3~Dec): full rerun, bit for bit"),
    ]
    man_tex = []
    for key, desc, rev in manifest_meta:
        mi = res["manifests"][key]
        man_tex.append(
            r"%s & \texttt{%s} & %s & \texttt{%s} & %s \\"
            % (desc, tt(mi["path"]), str(mi["files_total"]), mi["sha256"][:8], rev)
        )
    man_tex.append(
        r"Step~3 RAGE note & \texttt{%s} & 1 & \texttt{%s} & revised 3~Dec to agree with \S\ref{sec:rage} \\"
        % (tt("damping/rage/RAGE.md"), m["FullRageSha"])
    )
    with open(os.path.join(GEN, "manifests_table.tex"), "w", encoding="utf-8") as f:
        f.write("\n".join(man_tex) + "\n")

    # ------------------------------------------------------------------ Write macros & JSON summary
    with open(os.path.join(GEN, "full_numbers.tex"), "w", encoding="utf-8") as f:
        f.write("% Auto-generated by paper_full/scripts/extract_full.py — DO NOT EDIT BY HAND.\n")
        for k in sorted(m):
            f.write("\\newcommand{\\%s}{%s}\n" % (k, m[k]))

    summary = {
        "full_0_inf_certified": res["full_0_inf_certified"],
        "cells_v3_status": res["cells_v3_status"],
        "npz_cw_replayed_total": res["npz_cw_replayed_total"],
        "strict_disjoint_enforced": res["strict_disjoint_enforced"],
        "seams": res["seams"],
        "macros": m,
        "verification": V._json_safe(res),
    }
    with open(os.path.join(GEN, "full_summary.json"), "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2)

    print("Wrote %d macros to paper_full/generated/full_numbers.tex" % len(m))
    print("Wrote full_summary.json and 6 LaTeX table fragments.")
    print(
        "full_0_inf_certified =",
        res["full_0_inf_certified"],
        "| npz_cw_replayed =",
        res["npz_cw_replayed_total"],
        "| total_cells =",
        res["total_cells_0_inf"],
    )


if __name__ == "__main__":
    main()
