"""Import the reviewed Step-1 infrastructure from the frozen copy cells/frozen/ (byte-identical to damping/cert/src_v3/,
pinned and reviewed in FREEZE_v4_MANIFEST.sha256 and FREEZE_v6_MANIFEST.sha256), after verifying every SHA-256 hash.
No pre-v6 embedded_cert modules (corner_cert / strip_cert) are imported: all directed reductions and guarded box helpers
live in dir_ops.py and are AST-audited to v6 rigour.
"""
import hashlib
import os
import sys

sys.dont_write_bytecode = True
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ.setdefault(_v, "1")
HERE = os.path.dirname(os.path.abspath(__file__))
FROZEN = os.path.join(HERE, "frozen")
LDROOT = os.path.abspath(os.path.join(HERE, "..", "..", ".."))

# Full 64-hex SHA-256 hashes of the reviewed Step-1 v3 sources (verified against FREEZE_v4_MANIFEST & FREEZE_v6_MANIFEST)
REVIEWED = {
    "damping/cert/ivl.py": "1f9de5e6e73e9047cb51752aada01552381235029103644d8080f1012871ba6a",
    "damping/cert/arbprep.py": "df484fa74bcd2c22cd8e41e8aaa6b2f547c30917b4e28f6535311c99c494563a",
    "damping/cert/qeval.py": "643b6577a3f7ae0002d676ae149366fc5ef482ef986f31813598b7961f8422a3",
    "damping/cert/kernel.py": "dd47cb2339f1884700626ae8cd7ceff27bb00a971808dee8694d7d8ce6870b6c",
    "damping/cert/cache/arbprep_3_2_cc7ca1c912dfd09e.npz": "77da3c448a8e7befd86165decfc020668126cd6d7422aa95b7e557931a27d7d7",
    "period/cert/qbounds.py": "f53c4e8b967f170a5d810c44f230cc4af311feefa6db5413e4413d510495fdb2",
    "cert3/steady.py": "ead4237447e7377d62e7deb793fc7c5e452441bbf51777f81018b81a154de868",
    "cert/certify.py": "39531f1edf5640177fc63b00cacda4be740b112eb353aefd4becef4900559a1b",
    "period/cert/edge_sup_points_2026-11-27.jsonl": "a99fa3885394f9739b5b9d9cc538adfa823d5f84eff3bf0ef67075504779b075",
}
# Reviewed TAIL.md Lemma M certificate (v3 S9-pinned src_v3/qeval.py; full 64-hex SHA-256)
RECORDS = {
    "damping/tail/v3/supm_cert.py": "fd80869ca531ba8cca645d7175f687717239a651dc49bc6848c6d4d57baf8fc8",
    "damping/tail/v3/records/records_supm_Ny400_Nv800_M16384.json": "ca93bad07bee77db20ff0627c2666c0ea2e0aefb04565174c2f3e1a93ffeba60",
    "damping/tail/v3/records/records_supm_Ny400_Nv800_M16384_Mhat.npy": "4f376a5db369b76216108a5f85f7b0c2c6bc6d8e33722d2c1fa58d6207577919",
}


def sha(p):
    with open(p, "rb") as f:
        return hashlib.sha256(f.read()).hexdigest()


def _record_path(rel):
    """Locate a Lemma M record either inside a standalone bundle (HERE/records_ext/) or in LDROOT."""
    local = os.path.join(HERE, "records_ext", os.path.basename(rel))
    if os.path.isfile(local):
        return local
    return os.path.join(LDROOT, rel)


def check():
    out = {}
    for rel, exp in REVIEWED.items():
        h = sha(os.path.join(FROZEN, rel))
        if h != exp:
            raise RuntimeError("frozen source %s has sha %s, expected %s" % (rel, h, exp))
        out["frozen/" + rel] = h
    for rel, exp in RECORDS.items():
        h = sha(_record_path(rel))
        if h != exp:
            raise RuntimeError("record %s has sha %s, expected %s" % (rel, h, exp))
        out[rel] = h
    return out


SOURCES = check()
sys.path.insert(0, os.path.join(FROZEN, "damping", "cert"))
import ivl  # noqa: E402,F401
import arbprep  # noqa: E402,F401
import qeval  # noqa: E402,F401
import kernel  # noqa: E402
for _m in (ivl, arbprep, qeval, kernel):
    if not os.path.abspath(_m.__file__).startswith(FROZEN):
        raise RuntimeError("module %s imported from %s, not from the frozen tree" % (_m.__name__, _m.__file__))
MHAT = _record_path("damping/tail/v3/records/records_supm_Ny400_Nv800_M16384_Mhat.npy")
MREC = _record_path("damping/tail/v3/records/records_supm_Ny400_Nv800_M16384.json")


def sources(files=()):
    """SHA-256 of all frozen Step-1 sources, v3 Lemma M source + records, and the given damping/tail/cells_v3/ files."""
    out = dict(SOURCES)
    for f in files:
        out["damping/tail/cells_v3/" + f] = sha(os.path.join(HERE, f))
    return out
