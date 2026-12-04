"""Corner certificate: Psi(0, R^2) > 0, i.e. dT/dL(E0, 0) < 0 (PROOFS.md Section 10), for an isotropic polytrope.
  python3 corner.py K R_END N M
R^2 is bracketed by nodes: F^L(t_ib0) > 0 > F^H(t_ib1) (F(R^2) = 0, F decreasing beyond s_max), so (0, R^2) lies in the
box a in [t_0, t_1], b in [t_ib0, t_ib1]. far.box_psi encloses Psi on the box by corner monotonicity; it uses only the
cell bounds of q and |q'| (valid for every k > 0), not those of q''. Prints one JSON line.
"""
import hashlib
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import box_bracket as BB  # noqa: E402
import far as FAR  # noqa: E402

G = BB.G


def sha(f):
    return hashlib.sha256(open(os.path.join(HERE, f), "rb").read()).hexdigest()[:16]


if __name__ == "__main__":
    k_s, r_end_s, n, M = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
    files = ["corner.py", "box_bracket.py", "far.py", "qbounds.py", os.path.join("..", "..", "cert3", "steady.py")]
    sha0 = {f: sha(f) for f in files}
    BB.init(k_s, r_end_s, n)
    FAR.build_S1()                      # far.init is not called: its legacy q'' check is not needed by box_psi
    FL, FH, t = G["F_lo"], G["F_hi"], G["t"]
    ib1 = min(j for j in range(n + 1) if FH[j] < 0)
    ib0 = max(j for j in range(ib1) if FL[j] > 0)
    assert ib0 > G["j_max"] and FL[ib0] > 0 and FH[ib1] < 0
    P = FAR.box_psi((0, 1, ib0, ib1), M)
    print(json.dumps(dict(k=k_s, r_end=r_end_s, n=n, M=M, box=[0, 1, ib0, ib1], t1=float(t[1].mid()),
                          R2_in=[float(t[ib0].lower()), float(t[ib1].upper())], psi_lower_rounded=float(P.lower()),
                          certified=bool(P > 0), code_sha=sha0, code_unchanged={f: sha(f) for f in files} == sha0)))
