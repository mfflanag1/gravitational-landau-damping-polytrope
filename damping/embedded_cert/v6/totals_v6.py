"""Totals of the v6 replays (FIXES-codex.md §4): the SAME off-corner records as the cited totals, the v6 trace records,
and the summation code v6/cell_sum.py (../cell_sum.py + the lattice/accum assertions) and ../theorem_T_sum.py
(exact rationals, rounded up).  Prints old vs new.
Usage: python3 totals_v6.py   (skips totals whose v6 trace record is not there yet)
"""
import json
import os
import sys
from fractions import Fraction as Fr

HERE = os.path.dirname(os.path.abspath(__file__))
P = os.path.dirname(HERE)
sys.path.insert(0, HERE)
sys.path.append(P)
import cell_sum  # noqa: E402  (v6 copy: also asserts accum = ew and equal lattices)
import theorem_T_sum  # noqa: E402

# (name, off-corner record, v6 trace record, old total record, old trace record)
TOT = [
    ("T", "records_threshold_offcorner_v3ew.json", "T", "records_theorem_T.json", "records_threshold_trace_L1024_v2.json"),
    ("Tp_nr256", "records_boxwise_off_r25_e5_L1024_nr256_ew.json", "Tp", "records_cell_1p02_1p05_total_nr256.json", None),
    ("Tp_nr512", "logs/colab_emb2/records_boxwise_off_r25_e5_L1024_nr512_ew.json", "Tp", "records_cell_1p02_1p05_total_nr512.json", None),
    ("Tp_A1_bw0_nr512", "logs/colab_emb4/records_boxwise_v2_A1_L1024_nr512_ew.json", "Tp", "extra_certs/total_A1_bw0_nr512.json", None),
    ("A2d_nr256", "records_boxwise_v2_A2d_L1024_nr256_ew.json", "A2d", "records_cell_1p05_1p075_total_nr256.json", None),
    ("A2d_bw0_nr512", "logs/colab_emb4/records_boxwise_v2_A2d_L1024_nr512_ew.json", "A2d", "extra_certs/total_A2d_bw0_nr512.json", None),
    ("A2d_dec_nr512", "logs/colab_emb3/records_boxwise_dec_A2d_L1024_nr512_ew.json", "A2d", "extra_certs/total_A2d_dec_nr512.json", None),
    ("A3_nr256", "records_boxwise_v2_A3_L1024_nr256_ew.json", "A3", "records_cell_1p075_1p1_total_nr256.json", None),
    ("A3_bw0_nr512", "logs/colab_emb4/records_boxwise_v2_A3_L1024_nr512_ew.json", "A3", "extra_certs/total_A3_bw0_nr512.json", None),
    ("A3_dec_nr512", "logs/colab_emb3/records_boxwise_dec_A3_L1024_nr512_ew.json", "A3", "extra_certs/total_A3_dec_nr512.json", None),
    ("A4_nr256", "records_boxwise_v2_A4_L1024_nr256_ew.json", "A4", "records_cell_1p1_1p125_total_nr256.json", None),
    ("A4b_bw0_nr512", "logs/colab_emb5/records_boxwise_v2_A4b_L1024_nr512_ew.json", "A4", "extra_certs/total_A4b_bw0_nr512.json", None),
    ("A4x_bw0_nr512", "logs/colab_emb4/records_boxwise_v2_A4_L1024_nr512_ew.json", "A4x_band2", "extra_certs/total_A4x_bw0_nr512.json", None),
    ("A5_band2_nr256", "records_boxwise_v2_A5_L1024_nr256_ew.json", "A5_band2_n40", "records_cell_1p125_1p15_total_nr256.json", None),
    ("A5_band2_nr512", "logs/colab_emb5/records_boxwise_v2_A5_L1024_nr512_ew.json", "A5_band2_n40", "records_cell_1p125_1p15_total_nr512.json", None),
    ("A5_band4_nr512", "logs/colab_emb5/records_boxwise_v2_A5_L1024_nr512_ew.json", "A5_band4_n40", "extra_certs/total_A5_band4_nr512.json", None),
    ("A6_band2_n160_nr512", "logs/colab_emb5/records_boxwise_v2_A6_L1024_nr512_ew.json", "A6_band2_n160", "records_cell_1p15_1p175_total_nr512.json", None),
    ("A6_band4_n80_nr512", "logs/colab_emb5/records_boxwise_v2_A6_L1024_nr512_ew.json", "A6_band4_n80", "extra_certs/total_A6_band4_n80_nr512.json", None),
    ("A6_band3_n160_nr512", "logs/colab_emb5/records_boxwise_v2_A6_L1024_nr512_ew.json", "A6_band3_n160", "extra_certs/total_A6_band3_n160_nr512.json", None),
    ("A6_band2_n80_nr512", "logs/colab_emb5/records_boxwise_v2_A6_L1024_nr512_ew.json", "A6_band2_n80", "extra_certs/total_A6_n80_nr512.json", None),
    ("A7_band4_n80_nr512", "logs/colab_emb5/records_boxwise_v2_A7_L1024_nr512_ew.json", "A7_band4_n80", "records_cell_1p175_1p2_total_nr512.json", None),
]


def find(tag):
    for d in ("", "logs/colab_emb9a", "logs/colab_emb9b"):
        p = os.path.join(HERE, d, "records_v6_%s.json" % tag)
        if os.path.exists(p):
            return p
    return None


def main():
    rows = []
    for name, off, tag, old, _ in TOT:
        tr = find(tag)
        if tr is None:
            print("%-22s v6 trace %s not yet there" % (name, tag))
            continue
        out = os.path.join(HERE, "totals", "total_v6_%s.json" % name)
        import contextlib
        import io
        with contextlib.redirect_stdout(io.StringIO()):
            if name == "T":
                theorem_T_sum.main(os.path.join(P, off), tr, out)
            else:
                cell_sum.main(os.path.join(P, off), tr, out)
        n, o = json.load(open(out)), json.load(open(os.path.join(P, old)))
        tn, to = n["sup_trace_bound"], o["sup_trace_bound"]
        rows.append(dict(name=name, old_trace=to, new_trace=tn, rel_trace=float((Fr(tn) - Fr(to)) / Fr(to)),
                         old_total=o["sum_float_up"], new_total=n["sum_float_up"],
                         rel_total=float((Fr(n["sum_float_up"]) - Fr(o["sum_float_up"])) / Fr(o["sum_float_up"])),
                         below_one=n["below_one"], new_total_dec=n["sum_decimal_up_1e10"], file=os.path.relpath(out, HERE)))
    for r in rows:
        print("%-22s trace %.13f -> %.13f (%+.2e)  total %.12f -> %.12f (%+.2e)  <1: %s  %s" % (
            r["name"], r["old_trace"], r["new_trace"], r["rel_trace"], r["old_total"], r["new_total"], r["rel_total"],
            r["below_one"], r["new_total_dec"]))
    json.dump(rows, open(os.path.join(HERE, "totals", "summary_v6.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
