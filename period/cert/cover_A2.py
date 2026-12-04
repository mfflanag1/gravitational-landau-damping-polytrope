"""Cover of the turning-point region {0 <= a < b, F(b) >= F(a)} by boxes on which dT/dL < 0 is certified
(isotropic polytrope, central value 1):
  * boxes touching the diagonal or with d_max <= D_NORM: box_norm.bracket (normalised symmetrised form, Bn > 0);
  * other boxes: far.box_psi (corner monotonicity, Psi > 0); if one method fails the other is tried;
  * failing boxes are split (longer side in s) up to DEPTH levels;
  * boxes with F(b) < F(a) everywhere (E > E0) are skipped (BB.in_domain).
  python3 cover_A2.py K R_END N MN MF DEPTH WORKERS OUT.jsonl   [env NA, NB: initial grid; D_NORM]
Writes one JSON line per final box and a summary; 'certified' iff no box failed.
"""
import json
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import box_bracket as BB  # noqa: E402
import box_norm as BN  # noqa: E402
import far as FAR  # noqa: E402
from flint import arb  # noqa: E402

G = BB.G
D_NORM = float(os.environ.get("D_NORM", "0.012"))


def code_sha():
    """sha256 (first 16 hex digits) of the certificate sources used by the cover."""
    import hashlib
    files = ["cover_A2.py", "box_norm.py", "box_bracket.py", "far.py", "qbounds.py", "check_cover_A2.py",
             os.path.join("..", "..", "cert3", "steady.py"), os.path.join("..", "..", "cert", "certify.py")]
    return {f: hashlib.sha256(open(os.path.join(HERE, f), "rb").read()).hexdigest()[:16] for f in files}


def init(k_s, r_end_s, n):
    BN.init(k_s, r_end_s, n)
    qb = G["qb"]
    surf = min(j for j in range(n + 1) if G["F_hi"][j] < 0)
    if not all(x > 0 for x in qb.q2L[:surf]):        # cells below t_surf (the cover uses no other cells)
        raise ArithmeticError("q'' lower bound not positive on some cell")


def try_norm(bx, MN):
    try:
        Bn = BN.bracket(bx, MN, MN)
        return bool(Bn > 0), float(Bn.lower())
    except ArithmeticError:
        return False, None


def try_far(bx, MF):
    if not (bx[1] < bx[2]):
        return False, None
    try:
        P = FAR.box_psi(bx, MF)
        return bool(P > 0), float(P.lower())
    except ArithmeticError:
        return False, None


def work(args):
    box, MN, MF, depth = args
    t = G["t"]
    out, stack = [], [(box, 0)]
    while stack:
        bx, dep = stack.pop()
        if not BB.in_domain(bx):
            out.append(dict(box=list(bx), status="outside"))
            continue
        ia0, ia1, ib0, ib1 = bx
        dmax = float(((t[ib1] - t[ia0]) / 2).mid())
        near = ib0 <= ia1 or dmax <= D_NORM
        first, second = (("norm", try_norm, MN), ("far", try_far, MF)) if near else (("far", try_far, MF), ("norm", try_norm, MN))
        ok, val = first[1](bx, first[2])
        meth = first[0]
        if not ok:
            ok2, val2 = second[1](bx, second[2])
            if ok2:
                ok, val, meth = ok2, val2, second[0]
        if ok:
            out.append(dict(box=list(bx), status="ok", method=meth, lower=val))
            continue
        if dep >= depth or (ia1 - ia0 <= 1 and ib1 - ib0 <= 1):
            out.append(dict(box=list(bx), status="FAILED"))
            continue
        if float((t[ia1] - t[ia0]).mid()) >= float((t[ib1] - t[ib0]).mid()) and ia1 - ia0 > 1:
            m = (ia0 + ia1) // 2
            stack += [((ia0, m, ib0, ib1), dep + 1), ((m, ia1, ib0, ib1), dep + 1)]
        elif ib1 - ib0 > 1:
            m = (ib0 + ib1) // 2
            stack += [((ia0, ia1, ib0, m), dep + 1), ((ia0, ia1, m, ib1), dep + 1)]
        else:
            m = (ia0 + ia1) // 2
            stack += [((ia0, m, ib0, ib1), dep + 1), ((m, ia1, ib0, ib1), dep + 1)]
    return out


if __name__ == "__main__":
    k_s, r_end_s, n, MN, MF, depth, workers, outp = (sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]),
                                                    int(sys.argv[5]), int(sys.argv[6]), int(sys.argv[7]), sys.argv[8])
    t0 = time.time()
    sha0 = code_sha()                           # hashed at start (and compared at the end)
    init(k_s, r_end_s, n)
    surf = min(j for j in range(n + 1) if G["F_hi"][j] < 0)
    jm = G["j_max"]
    a_top = min(jm + 5, n)
    na, nb = int(os.environ.get("NA", "32")), int(os.environ.get("NB", "64"))
    a_idx = sorted(set([0] + [int(a_top * x / na) for x in range(1, na + 1)]))
    b_idx = sorted(set([0] + [int(surf * x / nb) for x in range(1, nb + 1)]))
    boxes = [(a_idx[i], a_idx[i + 1], b_idx[j], b_idx[j + 1]) for i in range(len(a_idx) - 1) for j in range(len(b_idx) - 1)
             if b_idx[j + 1] > a_idx[i]]
    # tile check of the initial boxes: they cover [0, t_a_top] x [0, t_surf] restricted to b >= a
    recs = []
    with open(outp, "w") as fh, ProcessPoolExecutor(max_workers=workers, initializer=init,
                                                     initargs=(k_s, r_end_s, n)) as ex:
        futs = [ex.submit(work, (b, MN, MF, depth)) for b in boxes]
        for f in as_completed(futs):             # streamed: one JSON line per final box as each initial box finishes
            out = f.result()
            recs += out
            for r_ in out:
                fh.write(json.dumps(r_) + "\n")
            fh.flush()
    nf = sum(1 for r_ in recs if r_["status"] == "FAILED")
    print(json.dumps(dict(k=k_s, n=n, MN=MN, MF=MF, depth=depth, D_NORM=D_NORM, a_top=a_top, surf=surf, j_max=jm,
                          boxes=len(recs), ok=sum(1 for r_ in recs if r_["status"] == "ok"),
                          ok_norm=sum(1 for r_ in recs if r_.get("method") == "norm"),
                          ok_far=sum(1 for r_ in recs if r_.get("method") == "far"),
                          outside=sum(1 for r_ in recs if r_["status"] == "outside"), failed=nf, certified=nf == 0,
                          NA=na, NB=nb, initial_boxes=len(boxes), code_sha=sha0, code_unchanged=code_sha() == sha0,
                          seconds=round(time.time() - t0, 1))))
