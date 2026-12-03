"""Box data shared by all lambda-cells of the per-lambda window-trace certificate (TRACECELLS.md Sect. 2).  k = 3/2, kappa = 1.

Everything here is lambda-independent and rigorous (directed rounding, Arb inputs), built ONLY from the frozen reviewed
Step-1 routines (cells/frozen/, verified against FREEZE_v4_MANIFEST / FREEZE_v6_MANIFEST) and our AST-audited v6-grade
directed helpers in dir_ops.py:
  damping/cert/kernel.py      lattice boxes, eps_hi, |phi'|, Q bounds (qeval), T bounds, theta enclosures, sine tables;
  dir_ops.py                  sum_dir, Lrange (guarded), eps_range (diagonal-safe), cE_boxes (v6 sum_dir), cE_diag, cell0;
  tail/records/..._Mhat.npy   certified step envelope M^ of TAIL.md Lemma M (step function, never interpolated).

Per live lattice box B = [a0, a1] x [b0, b1e] (node indices; b1e = min(b1, bbar(a0)), as in kernel.box_weights):
  Wd0   >= sup_B |phi'| (b - a) Q(a) Q(b) / 2   (density of dE dL per da db; kernel.box_weights formula)
  MB    >= sup_B |phi'| Q(a) Q(b) / 2           (Wd0 without the factor (b - a); used for diagonal boxes)
  Jup   >= sup_B (b - a) Q(a) Q(b) / 2          (Jacobian without |phi'|)
  area  >= (a1 - a0)(b1e - b0)
  Tlo <= T <= Tup on B (T~ non-decreasing in a, b; Tup also <= T0_hi by Thm 1.3(a))
  Llo <= L <= Lhi,  0 <= elo <= E0 - E <= ehi (diagonal-safe eps_range),  cE <= d_E T on B (max of CE, CE-d)
  psi_lo <= psi(p) := mbar / Mhat(y(r_-(p))) on B   (TAIL.md Lemma Q'; Mhat read as a step function)
  kl, kh  (uint16): theta(r; p) in [kl/(2K), kh/(2K)] for p in B, r in kernel cell c (K = 2^15, exact scaling by 2K)
  N0_1  >= int_{cell 0} s_1(r; p)^2 dr/r^2 (dir_ops.cell0, diagonal-guarded; int_{cell 0} s_n^2 dr/r^2 <= n^2 N0_1)
  top   : non-diagonal box certified to contain a point of the top edge E = E_0 inside [a0, a1] x [b0, b1e]
Saved to cells/cache/cellbox_L<n_lat>_nr<nr>_lev<lev>.npz with full source SHA-256s.
"""
import hashlib
import json
import os
import sys
import time

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import frozen_imports as FI  # noqa: E402
import numpy as np  # noqa: E402
from frozen_imports import kernel  # noqa: E402
from ivl import up, dn  # noqa: E402
import dir_ops  # noqa: E402

MHAT, MREC = FI.MHAT, FI.MREC


def log(*a):
    print(*a, file=sys.stderr, flush=True)


def sha(p):
    with open(p, "rb") as f:
        return hashlib.sha256(f.read()).hexdigest()


def sources(extra=()):
    return FI.sources(["cellbox.py", "dir_ops.py", "frozen_imports.py"] + list(extra))


def build(n_lat=256, nr=128, lev=1, chunk=20000, out=None):
    t0 = time.time()
    K = kernel.Kernel("3/2", n_lat=n_lat, nr=nr, nphi=512, N=16, MT=(256, 2048, 16384), gap_tol=0.1, refine_depth=6,
                      log=log)
    qe, A = K.qe, K.A
    tL, tH = qe.tL, qe.tH
    B = K.lattice_boxes(range(K.n_lat))
    ia0, ia1, ib0, ib1 = B["ia0"], B["ia1"], B["ib0"], B["ib1"]
    ib1e = np.maximum(np.minimum(ib1, K.bbar[ia0]), ib0)
    eps = K.eps_hi(ia0, ia1, ib0, ib1e)
    empty = (eps <= 0.0) | (ib1e <= ib0) | (ib1e <= ia0)
    keep = ~empty
    ia0, ia1, ib0, ib1, ib1e, eps = ia0[keep], ia1[keep], ib0[keep], ib1[keep], ib1e[keep], eps[keep]
    nb = ia0.size
    log("%d live boxes (%.0fs)" % (nb, time.time() - t0))
    # ---- weights (the kernel.box_weights formulas)
    bma = np.maximum(up(tH[ib1e] - tL[ia0]), 0.0)
    Qa = qe.Qa_up(ia0, ib0)
    Qb = qe.Qb_up(ia0, ib0)
    phip = K.phip(eps)
    QQ = up(Qa * Qb)
    Wd0 = up(up(up(phip * bma) * QQ) * 0.5)
    MB = up(up(phip * QQ) * 0.5)
    Jup = up(up(bma * QQ) * 0.5)
    area = up(up(tH[ia1] - tL[ia0]) * up(tH[ib1e] - tL[ib0]))
    K._Tc = {}
    K.stats.setdefault("T_pairs", [0] * len(K.MT))
    K.stats.setdefault("T_sec", [0.0] * len(K.MT))
    # ---- T bounds at phi level lev: lower at (a0, b0), upper at (a1, b1e), capped by T0_hi
    Tl, _ = K._T_level(ia0, ib0, lev)
    _, Tu = K._T_level(ia1, ib1e, lev)
    Tu = np.minimum(Tu, K.T0_hi)
    log("T bounds level %d (%.0fs)" % (lev, time.time() - t0))
    # ---- L ranges (guarded for ib > ia, plus Lemma F-d / Lemma Lr on diagonal boxes)
    Llo, _ = dir_ops.Lrange(K, ia0, ib0)
    _, Lhi = dir_ops.Lrange(K, ia1, ib1e)
    # Diagonal boxes (ib0 <= ia1): Lemma F-d for lower bound L >= L_c(a0) >= F_lo[ia0] - U_, U_ >= t_{ia0} F'(t_{ia0}).
    # Codex S3'/Q1 fix: when Fp < 0, t_{ia0} F'(t_{ia0}) <= t_L[ia0] Fp <= up(t_L[ia0] * Fp).
    dg = ib0 <= ia1
    Fp = A["Fp_hi"][ia0]
    U_ = np.where(Fp >= 0.0, up(tH[ia0] * Fp), up(tL[ia0] * Fp))
    Lc_lo = np.maximum(dn(A["F_lo"][ia0] - U_), 0.0)
    Llo = np.where(dg, np.maximum(Llo, Lc_lo), Llo)
    # Upper bound on degenerate boxes (ib1e <= ia1): for a < b <= t_{ib1e} < t_{ib1e+1}, L(a,b) <= L(t_{ib1e}, t_{ib1e+1}).
    deg = ib1e <= ia1
    if deg.any():
        nxt = np.minimum(ib1e[deg] + 1, qe.n)
        _, Lh2 = dir_ops.Lrange(K, ib1e[deg], nxt)
        Lhi = Lhi.copy()
        Lhi[deg] = np.where(nxt > ib1e[deg], Lh2, np.inf)
    if np.any(~(Llo <= Lhi)):
        raise ArithmeticError("empty L-range")
    # ---- diagonal-safe eps ranges and top-edge flag (non-diagonal, clipped box contains a point with F(a) = F(b), a < b)
    elo, ehi = dir_ops.eps_range(K, ia0, ia1, ib0, ib1e, eps)
    top = ((A["F_hi"][ib1e] <= A["F_lo"][ia1]) & (A["F_lo"][ib0] >= A["F_hi"][ia0])
           & (ib0 > ia1) & (ib1e > K.meta["jmax"]))
    # ---- c_E: Lemma CE-d (every box) and v6 Lemma CE (non-diagonal boxes ib0 > ia1, using sum_dir)
    cEd = dir_ops.cE_diag(K, ia0, ib1e)
    cE = cEd.copy()
    P_ce = dir_ops.step_probs(K, Mphi=256, nstep=64)
    idx = np.where(ib0 > ia1)[0]
    for s in range(0, idx.size, 4096):
        j = idx[s:s + 4096]
        cE[j] = np.maximum(cE[j], dir_ops.cE_boxes(K, ia0[j], ia1[j], ib0[j], ib1e[j], P_ce, Mphi=256, nstep=64))
    log("c_E (%.0fs): min %.4g median %.4g" % (time.time() - t0, cE.min(), np.median(cE)))
    # ---- psi lower bound: psi(p) = mbar/Mhat(y(r_-)) >= mbar/Mhat_step(y_hi(a0)) (Mhat non-decreasing step function)
    mrec = json.load(open(MREC))
    mbar = float(mrec["sup_m_upper"])
    yup, Mh = np.load(MHAT)
    if not (yup.size == Mh.size and yup.size >= 1 and float(yup[-1]) == 1.0
            and np.all(np.diff(yup) > 0.0) and np.all(np.diff(Mh) >= 0.0) and float(Mh[-1]) == mbar):
        raise ValueError("Mhat step-envelope invariant failed")
    yhi = np.empty(qe.n + 1, dtype=float)
    yhi[0] = 1.0
    with np.errstate(divide="ignore"):
        yhi[1:] = up(np.maximum(A["F_hi"][1:], 0.0) / dn(2.0 * tL[1:]))
    yh = np.minimum(yhi[ia0], 1.0)
    jy = np.clip(np.searchsorted(yup, yh, side="left"), 0, yup.size - 1)   # first cell upper edge >= y_hi
    psi_lo = np.maximum(dn(mbar / Mh[jy]), 1.0)
    psi_lo = np.where(Mh[jy] >= mbar, 1.0, psi_lo)
    # ---- theta enclosures, chunked
    Kt = int(K.K)
    if Kt <= 0 or (Kt & (Kt - 1)) != 0:
        raise ValueError("K must be a power of 2 for exact scaling by 2K")
    scale2K = float(2 * Kt)
    kl = np.zeros((nb, nr), np.uint16)
    kh = np.zeros((nb, nr), np.uint16)
    for s in range(0, nb, chunk):
        sl = slice(s, min(nb, s + chunk))
        bx = dict(ia0=ia0[sl], ia1=ia1[sl], ib0=ib0[sl], ib1=ib1[sl])
        m = bx["ia0"].size
        lo_pts = np.stack([bx["ia0"], bx["ib0"]], 1)
        hi_pts = np.stack([bx["ia1"], bx["ib1"]], 1)
        pts, inv = np.unique(np.concatenate([lo_pts, hi_pts]), axis=0, return_inverse=True)
        inv = inv.ravel()
        bx["plo"], bx["phi"] = inv[:m], inv[m:]
        thL, thU, tbL, tbU = qe.profiles(pts[:, 0], pts[:, 1], K.nphi)
        th_lo, th_hi = K.theta(bx, dict(thL=thL, thU=thU, tbL=tbL, tbU=tbU))
        del thL, thU, tbL, tbU
        kl[sl] = np.clip(np.floor(th_lo * scale2K), 0, Kt).astype(np.uint16)
        kh[sl] = np.clip(np.ceil(th_hi * scale2K), 0, Kt).astype(np.uint16)
        log("theta %d/%d (%.0fs)" % (sl.stop, nb, time.time() - t0))
    # ---- cell-0 bound of ||s_1||^2 (diagonal-guarded)
    N0_1 = dir_ops.cell0(K, ia0, ia1, ib0, ib1e, Tl)
    arrs = dict(ia0=ia0, ia1=ia1, ib0=ib0, ib1=ib1, ib1e=ib1e, eps=eps, Wd0=Wd0, MB=MB, Jup=Jup, area=area, bma=bma,
                Qa=Qa, Qb=Qb, Tlo=Tl, Tup=Tu, Llo=Llo, Lhi=Lhi, elo=elo, ehi=ehi, top=top, cE=cE, cEd=cEd,
                psi_lo=psi_lo, kl=kl, kh=kh, N0_1=N0_1)
    meta = dict(n_lat=n_lat, nr=nr, lev=lev, MT=K.MT[lev], nb=int(nb), T0_lo=K.T0_lo, T0_hi=K.T0_hi, mbar=mbar,
                A1=float(mrec["A1_upper"]), K=Kt, arbprep_cache=K.meta["cache_file"],
                arbprep_cache_sha256=K.meta["cache_sha256"], sources=sources(), seconds=round(time.time() - t0, 1))
    out = out or os.path.join(HERE, "cache", "cellbox_L%d_nr%d_lev%d.npz" % (n_lat, nr, lev))
    tmp = out[:-4] + ".tmp%d.npz" % os.getpid()
    np.savez(tmp, meta=json.dumps(meta), **arrs)
    os.replace(tmp, out)
    log("saved %s (%.0fs)" % (out, time.time() - t0))
    return K, arrs, meta


def load(n_lat, nr, lev=1, K=None, path=None):
    """Load the cached box data; returns (K, arrs, meta). Verifies critical box invariants on load."""
    path = path or os.path.join(HERE, "cache", "cellbox_L%d_nr%d_lev%d.npz" % (n_lat, nr, lev))
    z = np.load(path, allow_pickle=False)
    arrs = {f: z[f] for f in z.files if f != "meta"}
    meta = json.loads(str(z["meta"]))
    # Sanity-check that we are not loading a stale pre-hardening cache (e.g. negative ehi on diagonal boxes)
    if np.any(arrs["ehi"] < 0.0) or np.any(arrs["elo"] > arrs["ehi"]):
        raise ValueError("stale or invalid cellbox cache (negative ehi or elo > ehi): rebuild with cellbox.py")
    if np.any(arrs["top"] & (arrs["ib0"] <= arrs["ia1"])):
        raise ValueError("stale cellbox cache (diagonal box marked top): rebuild with cellbox.py")
    h = hashlib.sha256()
    for k in sorted(arrs):
        h.update(k.encode())
        h.update(np.ascontiguousarray(arrs[k]).tobytes())
    meta["content_sha256"] = h.hexdigest()
    meta["cache_file"] = os.path.basename(path)
    if K is None:
        K = kernel.Kernel("3/2", n_lat=n_lat, nr=nr, nphi=512, N=16, MT=(256, 2048, 16384), gap_tol=0.1,
                          refine_depth=6, log=lambda *a: None)
    return K, arrs, meta


if __name__ == "__main__":
    try:
        os.nice(10)
    except OSError:
        pass
    kw = json.loads(sys.argv[1]) if len(sys.argv) > 1 else {}
    build(**kw)
