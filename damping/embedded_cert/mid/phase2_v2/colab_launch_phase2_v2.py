"""Colab launch helper for Phase 2 v2 4-VM production run (36 exact winning cells with save_npz=True).

Shards (4 high-RAM 8-vCPU/50GiB Colab VMs, procs=6, save_npz=True):
  * n1a (ld-p2v2-n1a): first 10 cells of [5/4, 79/20], done flag /content/P2V2_N1A_DONE
  * n1b (ld-p2v2-n1b): last  10 cells of [5/4, 79/20], done flag /content/P2V2_N1B_DONE
  * n2a (ld-p2v2-n2a): first  8 cells of [9/2, 34/5],  done flag /content/P2V2_N2A_DONE
  * n2b (ld-p2v2-n2b): last   8 cells of [9/2, 34/5],  done flag /content/P2V2_N2B_DONE

Cells within each shard are ordered longest-first to minimize parallel makespan with procs=6.
"""
import hashlib
import json
import os
import subprocess
import sys

BUNDLE = os.environ.get("PHASE2_V2_BUNDLE", "/content/phase2_v2_bundle.tgz")
PINNED_BUNDLE_SHA256 = "8cd2b02f570dd4acea89f08543d187d7fafa69e4514e7e00f31e7ff80e221e7b"
EXPECTED_SHA = os.environ.get("PHASE2_V2_BUNDLE_SHA256", PINNED_BUNDLE_SHA256)
_PROCS = int(os.environ.get("PHASE2_V2_PROCS", "6"))


def _c1(xl, xh, k, wf, ncell):
    return dict(x_lo=xl, x_hi=xh, strip_refine=[k], w_over_T0=["1/400"], w_fine_over_T0=[wf], ncell=ncell)


def _c2(xl, xh, k, wf, ncell):
    return dict(x_lo=xl, x_hi=xh, strip_refine=k, w_over_T0=["1/400", "1/400"], w_fine_over_T0=wf, ncell=ncell)


SHARD_CFGS = {
    "n1a": dict(
        n_res=1, n_lat=512, nr=256, N=16,
        x_start="5/4", x_end="13/5",
        shard_tag="n1a", procs=_PROCS, adaptive=False, save_npz=True,
        cache_dir="cache", out_dir="records/sweep_n1_L512",
        cells=[
            _c1("2", "43/20", 4, "1/3200", 16),
            _c1("43/20", "23/10", 4, "1/3200", 16),
            _c1("23/10", "49/20", 4, "1/3200", 16),
            _c1("49/20", "13/5", 4, "1/3200", 16),
            _c1("37/25", "161/100", 3, "1/2400", 16),
            _c1("27/20", "37/25", 3, "1/2400", 16),
            _c1("87/50", "187/100", 3, "1/2400", 16),
            _c1("187/100", "2", 3, "1/2400", 16),
            _c1("161/100", "87/50", 3, "1/2400", 16),
            _c1("5/4", "27/20", 2, "1/1600", 12),
        ],
    ),
    "n1b": dict(
        n_res=1, n_lat=512, nr=256, N=16,
        x_start="13/5", x_end="79/20",
        shard_tag="n1b", procs=_PROCS, adaptive=False, save_npz=True,
        cache_dir="cache", out_dir="records/sweep_n1_L512",
        cells=[
            _c1("13/5", "11/4", 4, "1/3200", 16),
            _c1("29/10", "61/20", 4, "1/3200", 16),
            _c1("61/20", "16/5", 4, "1/3200", 16),
            _c1("16/5", "67/20", 4, "1/3200", 16),
            _c1("67/20", "7/2", 4, "1/3200", 16),
            _c1("7/2", "73/20", 4, "1/3200", 16),
            _c1("73/20", "19/5", 4, "1/3200", 16),
            _c1("11/4", "29/10", 4, "1/3200", 16),
            _c1("31/8", "79/20", 4, "1/3200", 16),
            _c1("19/5", "31/8", 4, "1/3200", 16),
        ],
    ),
    "n2a": dict(
        n_res=2, n_lat=512, nr=256, N=16,
        x_start="9/2", x_end="229/40",
        shard_tag="n2a", procs=_PROCS, adaptive=False, save_npz=True,
        cache_dir="cache", out_dir="records/sweep_n2_L512",
        cells=[
            _c2("39/8", "1009/200", [5, 3], ["1/4000", "1/3200"], 20),
            _c2("1009/200", "1043/200", [5, 3], ["1/4000", "1/3200"], 20),
            _c2("1043/200", "1077/200", [5, 3], ["1/4000", "1/3200"], 20),
            _c2("1077/200", "1111/200", [5, 3], ["1/4000", "1/3200"], 20),
            _c2("1111/200", "229/40", [5, 3], ["1/4000", "1/3200"], 20),
            _c2("37/8", "19/4", [4, 2], ["1/3200", "1/2400"], 16),
            _c2("19/4", "39/8", [4, 2], ["1/3200", "1/2400"], 16),
            _c2("9/2", "37/8", [4, 2], ["1/3200", "1/2400"], 16),
        ],
    ),
    "n2b": dict(
        n_res=2, n_lat=512, nr=256, N=16,
        x_start="229/40", x_end="34/5",
        shard_tag="n2b", procs=_PROCS, adaptive=False, save_npz=True,
        cache_dir="cache", out_dir="records/sweep_n2_L512",
        cells=[
            _c2("229/40", "1179/200", [5, 3], ["1/4000", "1/3200"], 20),
            _c2("1179/200", "1213/200", [5, 3], ["1/4000", "1/3200"], 20),
            _c2("1213/200", "1247/200", [5, 3], ["1/4000", "1/3200"], 20),
            _c2("1247/200", "1281/200", [5, 3], ["1/4000", "1/3200"], 20),
            _c2("1281/200", "263/40", [5, 3], ["1/4000", "1/3200"], 20),
            _c2("1349/200", "34/5", [5, 3], ["1/4000", "1/3200"], 20),
            _c2("263/40", "333/50", [5, 3], ["1/4000", "1/3200"], 20),
            _c2("333/50", "1349/200", [5, 3], ["1/4000", "1/3200"], 20),
        ],
    ),
}


def main():
    shard = sys.argv[1] if len(sys.argv) > 1 else ""
    if shard not in SHARD_CFGS:
        raise ValueError("Invalid shard %r: expected one of %s" % (shard, sorted(SHARD_CFGS)))
    if not (isinstance(EXPECTED_SHA, str) and len(EXPECTED_SHA) == 64):
        raise RuntimeError("Invalid EXPECTED_SHA %r: must be a 64-hex SHA-256 digest" % (EXPECTED_SHA,))
    cfg = SHARD_CFGS[shard]
    actual = hashlib.sha256(open(BUNDLE, "rb").read()).hexdigest()
    print("bundle sha256:", actual, "match:", actual == EXPECTED_SHA)
    if actual != EXPECTED_SHA:
        raise RuntimeError("bundle sha256 mismatch: expected %s got %s" % (EXPECTED_SHA, actual))
    subprocess.run(
        "cd /content && tar xzf %s && pip -q install numpy scipy python-flint==0.9.0" % BUNDLE,
        shell=True, check=True,
    )
    subprocess.run(
        "cd /content && sha256sum -c damping/embedded_cert/mid/phase2_v2/phase2_v2_bundle_sha256.txt",
        shell=True, check=True,
    )
    flag = "/content/P2V2_%s_DONE" % shard.upper()
    out_log = "/content/p2v2_%s.out" % shard
    subprocess.Popen(
        [
            "bash",
            "/content/damping/embedded_cert/mid/phase2_v2/run_phase2_v2_colab.sh",
            json.dumps(cfg),
            flag,
            shard,
        ],
        stdout=open(out_log, "w"),
        stderr=subprocess.STDOUT,
        stdin=subprocess.DEVNULL,
        start_new_session=True,
    )
    print("started Phase 2 v2 (%s, %d cells, procs=%d, save_npz=True) detached with flag %s" % (
        shard, len(cfg["cells"]), cfg["procs"], flag
    ))


if __name__ == "__main__":
    main()
