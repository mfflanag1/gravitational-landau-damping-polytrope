"""Normalised box certificate of dT/dL < 0 for an isotropic polytrope (central value 1).

Notation as in box_bracket.py: c = (a+b)/2, d = (b-a)/2, t = c + d u, hat density k_p(u) on [-1, 1], p = -cos(phi),
    Bk = Psi/d = X1/Q(b) + Tt_a Y/(Q(a) Q(b)) = -2 dT/dL.
Multiply by the positive factor q(c)^(7/2)/q'(c)^2 and write every ingredient as a ratio to its value at c:
    Bn := Bk q(c)^(7/2)/q'(c)^2 = X1n/Qbn + Tan Yn/(Qan Qbn),
    Qpn = Q_p/q(c) = int k_p(u) rq(u) du,                 rq(u) = q(c+du)/q(c) = exp(int_c^{c+du} q'/q)
    Tan = Tt_a q(c)^(3/2)/|q'(c)| = 1/2 int Qpn^(-3/2) int k_p (1-u)/2 r1(u) du dphi,  r1(u) = |q'(c+du)|/|q'(c)| = exp(int q''/q')
    Yn  = Y/|q'(c)| = 2 int_0^1 u^2 r1(xi3) du
    X1n = 1/2 int dphi int k_p (1+u)/2 [ Qpn^(-3/2) (-2u) rr(xi1) + (-3/2) zn^(-5/2) Vpn r1(-u) ] du,
    rr(xi) = q''(xi) q(c)/q'(c)^2 = R(xi) [q(c)/q(xi)] [q'(xi)/q'(c)]^2,  R = q q''/q'^2,
    Vpn = V_p/|q'(c)| = -int k_p(v) 2 v r1(xi2) dv,   zn between Qpn and Q_{-p}n,
with xi1, xi2, xi3 in [c - d|u|, c + d|u|].  The log-derivatives lam = q'/q, mu = q''/q' and R are bounded on each
s-cell from the cell bounds of q, |q'|, q'' (qbounds.py); a ratio exp(int_c^t g) lies in exp((t - c) [min g, max g]) with
the extremes of g over the cells between c and t.  Common factors cancel exactly, so the box enclosure is not
decorrelated in c.  Also the direct form  Bn = (q(c)/|q'(c)|) (Tbn/Qbn - Tan/Qan)/d  is used when d0 > 0.
Bn > 0 on every box covering {0 <= a < b, F(b) >= F(a)} gives dT/dL < 0 (and dT/dE > 0, Corollary A3) on D0.

  python3 box_norm.py K R_END N M P DEPTH WORKERS OUT.jsonl
"""
import json
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import box_bracket as BB  # noqa: E402  (init, RMQ, cell_range, mass, min_, max_, Qcorner helpers, G)
from flint import arb  # noqa: E402
from steady import lo, hi, PI, ZERO  # noqa: E402

G = BB.G


def init(k_s, r_end_s, n):
    BB.init(k_s, r_end_s, n)
    qb = G["qb"]
    lamL, lamH, muL, muH, RL, RH = [], [], [], [], [], []
    for i in range(n):
        qL, qH, a1, b1, a2, b2 = qb.qL[i], qb.qH[i], qb.q1L[i], qb.q1H[i], qb.q2L[i], qb.q2H[i]
        if not (qL > 0 and a1 > 0):
            raise ArithmeticError("q or |q'| lower bound not positive on cell %d" % i)
        lamL.append(lo(-b1 / qL)); lamH.append(hi(-a1 / qH))          # q'/q = -|q'|/q
        muL.append(lo(-b2 / a1)); muH.append(hi(-a2 / b1))            # q''/q' = -q''/|q'|
        RL.append(lo(qL * a2 / b1 ** 2)); RH.append(hi(qH * b2 / a1 ** 2))
    R = G["rmq"]
    R.update(lamL=BB.RMQ(lamL, False), lamH=BB.RMQ(lamH, True), muL=BB.RMQ(muL, False), muH=BB.RMQ(muH, True),
             RL=BB.RMQ(RL, False), RH=BB.RMQ(RH, True))


def rng(nl, nh, x0, x1):
    i0, i1 = BB.cell_range(x0, x1)
    R = G["rmq"]
    return arb(R[nl].query(i0, i1)).union(arb(R[nh].query(i0, i1)))


def ratio(nl, nh, c0, c1, d0, d1, u0, u1):
    """Range of exp(int_c^{c + d u} g) over c in [c0, c1], d in [d0, d1], u in [u0, u1], with g in [min, max] of the
    named log-derivative over the cells between c and c + d u."""
    tl = BB.min_((c0 + d1 * u0, c0 + d0 * u0, c0 + d1 * u1, c0 + d0 * u1, c0))
    th = BB.max_((c1 + d1 * u0, c1 + d0 * u0, c1 + d1 * u1, c1 + d0 * u1, c1))
    g = rng(nl, nh, tl, th)
    du = (d0 * u0).union(d1 * u0).union(d0 * u1).union(d1 * u1)       # the displacement t - c
    return (du * g).exp()


def ratio_sym(nl, nh, c0, c1, d1, umax):
    """Range of exp(int_c^xi g) for xi in [c - d|u|, c + d|u|], |u| <= umax."""
    tl, th = BB.min_((c0 - d1 * umax,)), BB.max_((c1 + d1 * umax,))
    g = rng(nl, nh, tl, th)
    disp = (-d1 * umax).union(d1 * umax)
    return (disp * g).exp()


def phi1(z):
    """(e^z - 1)/z for a ball z (also when z contains 0): Taylor polynomial sum_{k<N} z^k/(k+1)! plus the remainder
    bound |z|^N e^|z| / (N+1)!, with N chosen from |z|; the closed form when z is bounded away from 0."""
    if not z.contains(0) and abs(z) >= 1:
        return (z.exp() - 1) / z
    Z = arb(abs(z).upper())
    N = 20 + 4 * int(float(Z.mid()) + 1)
    acc, term = arb(0), arb(1)
    for k in range(N):
        acc += term
        term = term * z / (k + 2)
    rad = Z ** N * Z.exp() / arb(N + 2).gamma()
    return acc + arb(0).union(rad).union(-rad)


def sym_avg(gl, gh, D):
    """Range of the average over w in [-D, D] of exp(int_0^w g) when g in [gl, gh] and D >= 0 (a ball):
    between 1/2 (phi1(D gl) + phi1(-D gh)) and 1/2 (phi1(D gh) + phi1(-D gl))."""
    lo_ = (phi1(D * gl) + phi1(-D * gh)) / 2
    hi_ = (phi1(D * gh) + phi1(-D * gl)) / 2
    return arb(lo(lo_.union(hi_))).union(arb(hi(lo_.union(hi_))))


def divdiff32(x, y):
    """Divided difference of x^(-3/2) at x, y > 0:  -(x + sqrt(xy) + y) / ((sqrt x + sqrt y) x^(3/2) y^(3/2))."""
    sx, sy = x.sqrt(), y.sqrt()
    return -(x + sx * sy + y) / ((sx + sy) * x * sx * y * sy)


def bracket(box, M, P):
    """Bn over the box, as exact circular-orbit base values plus enclosed deviations (see module docstring):
       Qpn = 1 + int k_p (rq - 1),  Qan = 1 + int (1-u)/2 (rq - 1),  Qbn = 1 + int (1+u)/2 (rq - 1),
       Tan = pi/4 + 1/2 int int k_p (1-u)/2 (Qpn^(-3/2) r1 - 1),   Tbn = pi/4 + 1/2 int int k_p (1+u)/2 (Qpn^(-3/2) r1 - 1),
       Yn  = 2/3 + 2 int_0^1 u^2 (r1s - 1),     Vpn = V0 + dV,  V0 = -2p/3,  dV = -int k_p 2v (r1s - 1),
       X1n = (pi/24 - R_c pi/8) + 1/2 int dphi int k_p (1+u)/2 [ -2u ( R(xi)(Qpn^(-3/2) A - 1) + (R(xi) - R_c) )
                                     + (-3/2) ( V0 (zn^(-5/2) r1m - 1) + zn^(-5/2) r1m dV ) ] du,
       where rr = R(xi) A, A = (q(c)/q(xi)) (q'(xi)/q'(c))^2, and R_c = R(c).
    The base values are the exact integrals at d = 0 (E_p[u] = p/3, E_p[u^2] = (1+p^2)/6, int_0^pi p^2 dphi = pi/2)."""
    ia0, ia1, ib0, ib1 = box
    t = G["t"]
    a0, a1, b0, b1 = t[ia0], t[ia1], t[ib0], t[ib1]
    c0, c1 = (a0 + b0) / 2, (a1 + b1) / 2
    d0 = (b0 - a1) / 2
    d0 = d0 if d0 > 0 else ZERO
    d1 = (b1 - a0) / 2
    phis = [PI * j / M for j in range(M + 1)]
    sig = [arb(0)] + [(1 - x.cos()) / 2 for x in phis[1:-1]] + [arb(1)]
    if P % 2:
        P += 1
    us = [arb(-1) + arb(2) * j / P for j in range(P + 1)]
    Rc = rng("RL", "RH", c0, c1)
    rq1, r1d, r1md, r1sd, Rx, Am = [], [], [], [], [], []
    for kk in range(P):
        u0, u1 = us[kk], us[kk + 1]
        um = BB.max_((abs(u0), abs(u1)))
        rq1.append(ratio("lamL", "lamH", c0, c1, d0, d1, u0, u1) - 1)
        r1d.append(ratio("muL", "muH", c0, c1, d0, d1, u0, u1))
        r1md.append(ratio("muL", "muH", c0, c1, d0, d1, -u1, -u0))
        # symmetric averages over w in [-d|u|, d|u|] around c (second order in d):
        #   avg r1 = avg exp(int_0^w mu),   avg A = avg exp(int_0^w (2 mu - lam))   (A = q(c)/q(c+w) (q'(c+w)/q'(c))^2)
        sl_, sh_ = BB.min_((c0 - d1 * um,)), BB.max_((c1 + d1 * um,))
        mu_r = rng("muL", "muH", sl_, sh_)
        lam_r = rng("lamL", "lamH", sl_, sh_)
        g2 = 2 * mu_r - lam_r
        Dk = arb(0).union(d1 * um)
        r1sd.append(sym_avg(arb(mu_r.lower()), arb(mu_r.upper()), Dk) - 1)
        Rx.append(rng("RL", "RH", sl_, sh_))
        Am.append(sym_avg(arb(g2.lower()), arb(g2.upper()), Dk))
    Qan, Qbn = arb(1), arb(1)
    for kk in range(P):
        u0, u1 = us[kk], us[kk + 1]
        Qan += ((1 - u0) + (1 - u1)) / 4 * (u1 - u0) * rq1[kk]
        Qbn += ((1 + u0) + (1 + u1)) / 4 * (u1 - u0) * rq1[kk]
    dTa, dTb, dX = ZERO, ZERO, ZERO
    for j in range(M):
        s1, s2 = sig[j], sig[j + 1]
        p1, p2 = 2 * s1 - 1, 2 * s2 - 1
        pb = p1.union(p2)
        dphi = phis[j + 1] - phis[j]
        masses = [BB.mass(p1, p2, us[kk], us[kk + 1]) for kk in range(P)]
        masses_m = [BB.mass(-p2, -p1, us[kk], us[kk + 1]) for kk in range(P)]
        Qpn = 1 + sum((masses[kk] * rq1[kk] for kk in range(P)), ZERO)
        Qmn = 1 + sum((masses_m[kk] * rq1[kk] for kk in range(P)), ZERO)
        if not (Qpn > 0 and Qmn > 0):
            raise ArithmeticError("Q not positive")
        fdd = divdiff32(Qpn, Qmn)                       # (Qpn^(-3/2) - Qmn^(-3/2))/(Qpn - Qmn), -3/2 at d = 0
        w = Qpn ** (arb(-3) / 2)
        V0 = -2 * pb / 3
        dV = ZERO
        for kk in range(P):
            dV += masses[kk] * (-2) * us[kk].union(us[kk + 1]) * r1sd[kk]
        IA, IB, IX = ZERO, ZERO, ZERO
        for kk in range(P):
            u0, u1 = us[kk], us[kk + 1]
            Mk, U = masses[kk], u0.union(u1)
            devT = w * r1d[kk] - 1
            IA += Mk * (1 - U) / 2 * devT
            IB += Mk * (1 + U) / 2 * devT
            term1 = -2 * U * (Rx[kk] * (w * Am[kk] - 1) + (Rx[kk] - Rc))     # Qpn^(-3/2) avg(R A) - R_c
            term2 = V0 * (fdd * r1md[kk] + arb(3) / 2) + fdd * r1md[kk] * dV
            IX += Mk * (1 + U) / 2 * (term1 + term2)
        dTa += dphi * IA / 2
        dTb += dphi * IB / 2
        dX += dphi * IX / 2
    Tan, Tbn = PI / 4 + dTa, PI / 4 + dTb
    X1n = PI / 24 - Rc * PI / 8 + dX
    Yn = arb(2) / 3
    for kk in range(P // 2, P):
        u0, u1 = us[kk], us[kk + 1]
        Yn += 2 * u0.union(u1) ** 2 * r1sd[kk] * (u1 - u0)
    Bn = X1n / Qbn + Tan * Yn / (Qan * Qbn)
    if d0 > 0:
        lamc = rng("lamL", "lamH", c0, c1)
        Bd = (Tbn / Qbn - Tan / Qan) / (-lamc) / (arb(lo(d0)).union(arb(hi(d1))))
        if Bd.overlaps(Bn):
            l_ = Bn.lower() if Bn.lower() > Bd.lower() else Bd.lower()
            h_ = Bn.upper() if Bn.upper() < Bd.upper() else Bd.upper()
            Bn = arb(l_).union(arb(h_))
        else:
            raise ArithmeticError("the two enclosures do not overlap")
    return Bn


def work(args):
    box, M, P, depth = args
    out, stack = [], [(box, 0)]
    while stack:
        bx, dep = stack.pop()
        if not BB.in_domain(bx):
            out.append(dict(box=list(bx), status="outside"))
            continue
        try:
            Bn = bracket(bx, M, P)
            ok = Bn > 0
        except ArithmeticError:
            ok, Bn = False, None
        if ok:
            out.append(dict(box=list(bx), status="ok", Bn_lower=float(Bn.lower())))
            continue
        ia0, ia1, ib0, ib1 = bx
        if dep >= depth or (ia1 - ia0 <= 1 and ib1 - ib0 <= 1):
            out.append(dict(box=list(bx), status="FAILED", Bn=None if Bn is None else [float(Bn.lower()), float(Bn.upper())]))
            continue
        t = G["t"]
        if float((t[ia1] - t[ia0]).mid()) >= float((t[ib1] - t[ib0]).mid()) and ia1 - ia0 > 1:
            m = (ia0 + ia1) // 2
            stack += [((ia0, m, ib0, ib1), dep + 1), ((m, ia1, ib0, ib1), dep + 1)]
        else:
            m = (ib0 + ib1) // 2
            stack += [((ia0, ia1, ib0, m), dep + 1), ((ia0, ia1, m, ib1), dep + 1)]
    return out


if __name__ == "__main__":
    k_s, r_end_s, n, M, P, depth, workers, outp = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6]), int(sys.argv[7]), sys.argv[8]
    t0 = time.time()
    init(k_s, r_end_s, n)
    surf = min(j for j in range(n + 1) if G["F_hi"][j] < 0)
    jm = G["j_max"]
    a_top = min(jm + 5, n)
    na, nb = int(os.environ.get("NA", "16")), int(os.environ.get("NB", "32"))
    a_idx = sorted(set([0] + [int(a_top * x / na) for x in range(1, na + 1)]))
    b_idx = sorted(set([0] + [int(surf * x / nb) for x in range(1, nb + 1)]))
    boxes = [(a_idx[i], a_idx[i + 1], b_idx[j], b_idx[j + 1]) for i in range(len(a_idx) - 1) for j in range(len(b_idx) - 1)
             if b_idx[j + 1] > a_idx[i]]
    recs = []
    with ProcessPoolExecutor(max_workers=workers, initializer=init, initargs=(k_s, r_end_s, n)) as ex:
        for out in ex.map(work, [(b, M, P, depth) for b in boxes]):
            recs += out
    with open(outp, "w") as fh:
        for r_ in recs:
            fh.write(json.dumps(r_) + "\n")
    print(json.dumps(dict(k=k_s, n=n, M=M, P=P, depth=depth, boxes=len(recs), ok=sum(1 for r_ in recs if r_["status"] == "ok"),
                          outside=sum(1 for r_ in recs if r_["status"] == "outside"),
                          failed=sum(1 for r_ in recs if r_["status"] == "FAILED"),
                          min_Bn_lower=min((r_["Bn_lower"] for r_ in recs if r_["status"] == "ok"), default=None),
                          seconds=round(time.time() - t0, 1))))
