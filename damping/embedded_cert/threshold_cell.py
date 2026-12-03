"""Off-corner part of the threshold cell ]Sigma, Sigma(1 + eta)] (NOTES.md Sect. 3.2, EMBEDDED.md Lemma 9.3).

Lemma 9.3 with the step-1 split M_Sigma = (a) + (b) + (c) + tail: for lambda = Sigma(1 + eta') with 0 < eta' <= eta,
    K~+_lambda <= M^(eta, rho) + C_lambda,   M^(eta, rho) has the step-1 kernel with
    (b) (n = 1 increment) multiplied by at most 1 + eps_b,  eps_b = (1+eta)(1-x)/(1-(1+eta)x) - 1,  x = (1 - 2 rho/T0)^2,
    (c), tail (n >= 2 increments) by at most 1 + eps_c,     eps_c = 3(1+eta)/(3-eta) - 1,
    (a) (lambda = 0 Green function) unchanged.
So ||M^(eta, rho)|| <= CW(D [Ua + (1+eps_b) Ub + (1+eps_c)(Uc + Ut)] D) with the CERTIFIED step majorants of
damping/cert/runs/v3_k3_2_L1024_nr512_ew.npz (read-only; any certified step-1 .npz can be passed).  eps_b, eps_c are computed exactly (fractions) and rounded up, all
float operations are rounded upward (damping/cert/ivl.py) and the Collatz-Wielandt bound is kernel.collatz_bound, so the
printed B_off is rigorous GIVEN that record.  The corner term Tr C_lambda is NOT certified here (corner_trace.py gives
floating-point values).  Conditions checked exactly: T0 - t_1 < rho, i.e. 1 - (1+eta)^(-1/2) < rho/T0, and (1+eta) x < 1.
Usage: python3 threshold_cell.py
"""
import os
import sys
import json
from fractions import Fraction as Fr

sys.dont_write_bytecode = True
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, ROOT + "/damping/cert")
import numpy as np  # noqa: E402
import kernel  # noqa: E402  (read-only)
from ivl import up  # noqa: E402

REC = ROOT + "/damping/cert/runs/v3_k3_2_L1024_nr512_ew.npz"     # post-review sources, BLAS-free accumulation
import hashlib  # noqa: E402


def sha(path):
    return hashlib.sha256(open(path, "rb").read()).hexdigest()


def frac_up(q):
    """float >= the rational q"""
    f = float(q)
    return f if Fr(f) >= q else float(np.nextafter(f, np.inf))


def main(rec=REC, out=None, cases=((Fr(1, 40), Fr(1, 1000)), (Fr(1, 40), Fr(3, 1000)), (Fr(1, 40), Fr(1, 100)), (Fr(1, 40), Fr(2, 100)),
                (Fr(1, 20), Fr(3, 1000)), (Fr(1, 20), Fr(1, 100)), (Fr(1, 20), Fr(2, 100)))):
    z = np.load(rec)
    recj = rec[:-4] + ".json"
    meta = json.load(open(recj))
    if not meta.get("certified"):
        raise ValueError("step-1 record not certified")
    rows = []
    D = z["D"]
    Ua, Ub, Uc, Ut = z["Ua"], z["Ub"], z["Uc"], z["Ut"]
    sc = lambda U: up(up(D[:, None] * U) * D[None, :])  # noqa: E731
    base, _ = kernel.collatz_bound(sc(up(up(Ua + Ub) + up(Uc + Ut))))
    head = dict(record=os.path.relpath(rec, ROOT), record_bound=meta["result"]["bound"], CW_Msigma_recomputed=base,
                record_sources={k: v for k, v in meta["sources"].items()},
                sources={os.path.relpath(f, ROOT): sha(f) for f in (os.path.abspath(__file__), ROOT + "/damping/cert/ivl.py",
                                                                     ROOT + "/damping/cert/kernel.py", rec, recj)})
    print(json.dumps(head))
    for rf, eta in cases:
        x = (1 - 2 * rf) ** 2
        # T0 - t1 < rho  <=>  1 - (1+eta)^(-1/2) < rf  <=>  (1+eta) (1-rf)^2 < 1
        ok = (1 + eta) * (1 - rf) ** 2 < 1 and (1 + eta) * x < 1
        if not ok:
            print(json.dumps(dict(rho_over_T0=float(rf), eta=float(eta), admissible=False)))
            continue
        eb = (1 + eta) * (1 - x) / (1 - (1 + eta) * x) - 1
        ec = 3 * (1 + eta) / (3 - eta) - 1
        fb, fc = frac_up(1 + eb), frac_up(1 + ec)
        U = up(up(Ua + up(fb * Ub)) + up(fc * up(Uc + Ut)))
        cw, ev = kernel.collatz_bound(sc(U))
        row = dict(rho_over_T0=str(rf), eta=str(eta), admissible=True, eps_b=float(eb), eps_c=float(ec), B_off=cw,
                   float_eig=ev)
        rows.append(row)
        print(json.dumps(row))
    if out:
        json.dump(dict(head, rows=rows, note="B_off rigorous given the step-1 record (upward rounding, CW)"),
                  open(out, "w"), indent=1)


if __name__ == "__main__":
    a = sys.argv[1:]
    main(rec=os.path.abspath(a[0]) if a else REC, out=a[1] if len(a) > 1 else None)
