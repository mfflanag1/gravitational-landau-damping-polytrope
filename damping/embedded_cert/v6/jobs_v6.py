"""Job list of the v6 replays: one job per cited trace record, with the record's own parameters (read from the record).

Writes jobs_v6.tsv: group, script, tag, json-args.  Groups: 'loc' (cheap, run locally), 'a' and 'b' (Colab VMs).
Usage: python3 jobs_v6.py
"""
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
P = os.path.dirname(HERE)
# (group, tag, original record, script that made it)
JOBS = [
    ("loc", "T", "records_threshold_trace_L1024_v2.json", "strip_cert.py"),
    ("loc", "Tp", "records_cell_1p02_1p05_trace_r25_L1024.json", "cell_trace.py"),
    ("loc", "A2d", "records_band_1p05_1p075_trace_L1024_n20_w200.json", "band_cert.py"),
    ("loc", "A3", "records_band_1p075_1p1_trace_L1024_n20_w200.json", "band_cert.py"),
    ("loc", "A4", "records_band_A4_trace_L1024_n40_w400.json", "band_cert.py"),
    ("a", "A4x_band2", "logs/colab_emb6/records_band2_A4x_trace_L1024_n40_w400.json", "band_cert2.py"),
    ("a", "A6_band4_n80", "records_band4_A6_trace_L1024_n80_w800.json", "band_cert4.py"),
    ("a", "A6_band2_n160", "logs/colab_emb6/records_band2_A6_trace_L1024_n160_w1600.json", "band_cert2.py"),
    ("a", "A6_band3_n160", "logs/colab_emb7/records_band3_A6_trace_L1024_n160_w1600.json", "band_cert3.py"),
    ("b", "A7_band4_n80", "logs/colab_emb8/records_band4_A7_trace_L1024_n80_w800.json", "band_cert4.py"),
    ("b", "A5_band2_n40", "records_band2_A5_trace_L1024_n40_w400.json", "band_cert2.py"),
    ("b", "A5_band4_n40", "logs/colab_emb8/records_band4_A5_trace_L1024_n40_w400.json", "band_cert4.py"),
]
KEYS = {"strip_cert.py": ("n_lat", "nr", "w_over_T0", "eta_max", "rho_over_T0", "ncell", "nstep", "Mphi"),
        "cell_trace.py": ("n_lat", "nr", "w_over_T0", "eta_lo", "eta_hi", "rho_over_T0", "ncell"),
        "band": ("n_lat", "nr", "w_over_T0", "eta_lo", "eta_hi", "xi", "zeta", "ncell", "nstep", "Mphi")}


def jobs():
    for grp, tag, rec, script in JOBS:
        d = json.load(open(os.path.join(P, rec)))
        made_by = [k for k in d["sources"] if k.startswith("damping/embedded_cert/")][0].split("/")[-1]
        if made_by != script:
            raise RuntimeError("%s was made by %s, not %s" % (rec, made_by, script))
        keys = KEYS.get(script, KEYS["band"])
        kw = {k: d["params"][k] for k in keys}
        kw["out"] = "records_v6_%s.json" % tag
        yield grp, script, tag, kw, rec


def main():
    with open(os.path.join(HERE, "jobs_v6.tsv"), "w") as f:
        for grp, script, tag, kw, rec in jobs():
            f.write("%s\t%s\t%s\t%s\n" % (grp, script, tag, json.dumps(kw)))
    print(open(os.path.join(HERE, "jobs_v6.tsv")).read())


if __name__ == "__main__":
    main()
