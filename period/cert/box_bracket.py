"""Certificate (Arb, 160 bits) of dT/dL < 0 on D0 for an isotropic polytrope (central value 1), by boxes in the
turning-point variables (a, b) = (r_-^2, r_+^2), 0 <= a < b, F(b) >= F(a).

With c = (a+b)/2, d = (b-a)/2, u = 2 tau - 1 in [-1, 1], t = c + d u, p = -cos(phi) and the hat density
k_p(u) = (1+u)/(1+p) (u <= p), (1-u)/(1-p) (u >= p) on [-1, 1]:
    Q_p = int k_p(u) q(c + d u) du,   Q(a) = int (1-u)/2 q du,   Q(b) = int (1+u)/2 q du,
    Tt_a = 1/2 int_0^pi Q_p^(-3/2) int k_p (1-u)/2 |q'(c+du)| du dphi,   Tt_b likewise with (1+u)/2,
    Psi := Tt_b/Q(b) - Tt_a/Q(a) = -(b - a) dT/dL           (period/PROOFS.md, Lemma A2).
Symmetrising phi -> pi - phi (p -> -p) together with u -> -u, and using the mean value theorem,
    Psi = d * Bk,   Bk = X1/Q(b) + Tt_a Y/(Q(a) Q(b)),
    X1 = 1/2 int dphi int k_p (1+u)/2 [ Q_p^(-3/2) (-2u) q''(xi1) + (-3/2) zeta^(-5/2) V_p |q'(c - d u)| ] du,
    V_p = (Q_p - Q_{-p})/d = int k_p(v) 2 v q'(xi2) dv,   Y = (Q(a) - Q(b))/d = 2 int_0^1 u^2 |q'(xi3)| du,
with xi1, xi2, xi3 in [c - d|u|, c + d|u|] and zeta between Q_p and Q_{-p}.  Bk > 0 on a box gives dT/dL < 0 there
(d > 0).  [The mean-value points are, in the code, averages over [c - d|u|, c + d|u|].  This module's own bracket()/work()
are an earlier unnormalised version, too coarse and not used; the certificate is box_norm.bracket (normalised form) and
far.box_psi, driven by cover_A2.py.  This module supplies init, H, RMQ, mass, node and domain helpers.]  All quantities are enclosed over the box from cell bounds of q, |q'|, q'' (qbounds.py) and the
monotonicity of Q_{a,b}(a + sigma (b-a)) in a, b and sigma (paper Lemma 4.2(ii)).

  python3 box_bracket.py K R_END N M P DEPTH WORKERS OUT.jsonl
"""
import json
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import qbounds  # noqa: E402,F401  (sets the cert3 path)
from flint import arb, ctx  # noqa: E402
from steady import Polytrope, solve, lo, hi, PI, ZERO  # noqa: E402
from qbounds import QBounds  # noqa: E402

G = {}   # per-process state


class RMQ:
    """Sparse table of min (or max) of Arb lower (upper) endpoints over index ranges."""

    def __init__(self, vals, is_max):
        self.is_max = is_max
        f = [float(v.upper() if is_max else v.lower()) for v in vals]       # floats only pick the index ...
        self.vals = vals
        self.tab = [list(range(len(vals)))]
        k = 1
        while (1 << k) <= len(vals):
            prev, half = self.tab[-1], 1 << (k - 1)
            row = []
            for i in range(len(vals) - (1 << k) + 1):
                a, b = prev[i], prev[i + half]
                row.append(a if ((f[a] >= f[b]) if is_max else (f[a] <= f[b])) else b)
            self.tab.append(row)
            k += 1
        self.f = f

    def query(self, i, j):
        """Extreme over cells i..j.  The candidate index is chosen in floating point; since floats of exact-endpoint
        values differ from the true values by at most 2^-53 relatively, the returned bound is widened by 2^-50
        relatively (plus a tiny absolute amount), which makes it a rigorous min (max) over the range."""
        k = (j - i + 1).bit_length() - 1
        a, b = self.tab[k][i], self.tab[k][j - (1 << k) + 1]
        v = self.vals[a].union(self.vals[b])
        eps = arb(2) ** -50
        if self.is_max:
            x = arb(hi(v))
            return hi(x + abs(x) * eps + arb(2) ** -1000)
        x = arb(lo(v))
        return lo(x - abs(x) * eps - arb(2) ** -1000)


def init(k_s, r_end_s, n):
    k = arb(Fraction(k_s).numerator) / arb(Fraction(k_s).denominator)
    model = Polytrope(k, k)
    re = Fraction(r_end_s)
    r, yL, yH, mL, mH = solve(model, arb(re.numerator) / arb(re.denominator), n)
    if not (yH[n] < 0):
        raise ArithmeticError("grid does not pass the surface")
    qb = QBounds(model, r, yL, yH, mL, mH)
    t = qb.t
    # step bounds of q on cells -> prefix sums for hat averages at nodes
    P0l, P1l, P0h, P1h = [ZERO], [ZERO], [ZERO], [ZERO]
    for i in range(n):
        dt, dt2 = t[i + 1] - t[i], (t[i + 1] ** 2 - t[i] ** 2) / 2
        P0l.append(P0l[-1] + qb.qL[i] * dt); P1l.append(P1l[-1] + qb.qL[i] * dt2)
        P0h.append(P0h[-1] + qb.qH[i] * dt); P1h.append(P1h[-1] + qb.qH[i] * dt2)
    F_lo_ = [2 * t[j] * yL[j] for j in range(n + 1)]
    G.update(j_max=max(range(n + 1), key=lambda j: float(F_lo_[j].mid())))
    # F'(s) = 2 y - m/r is strictly decreasing in r (derivative -m/r^2 - 4 pi rho r), so F is unimodal; a certified
    # F'(t_jmax) < 0 puts the maximiser s_max below t_jmax (used by in_domain and for a_top > s_max)
    jm = G["j_max"]
    while jm < n and not (2 * yH[jm] - mL[jm] / r[jm] < 0):       # move right to the first certified F' < 0
        jm += 1
    if not (2 * yH[jm] - mL[jm] / r[jm] < 0) or jm > G["j_max"] + 3:
        raise ArithmeticError("F'(t_jmax) < 0 not certified")
    G["j_max"] = jm
    G.update(n=n, t=t, tf=[float(x.mid()) for x in t], qb=qb, P=(P0l, P1l, P0h, P1h),
             F_lo=[2 * t[j] * yL[j] for j in range(n + 1)], F_hi=[2 * t[j] * yH[j] for j in range(n + 1)],
             rmq=dict(qL=RMQ(qb.qL, False), qH=RMQ(qb.qH, True), q1L=RMQ(qb.q1L, False), q1H=RMQ(qb.q1H, True),
                      q2L=RMQ(qb.q2L, False), q2H=RMQ(qb.q2H, True)))


def H(ia, js, ib, upper):
    """Bound of the hat average Q_{t_ia, t_ib}(t_js) from the step bounds (lower or upper)."""
    t = G["t"]
    P0l, P1l, P0h, P1h = G["P"]
    P0, P1 = (P0h, P1h) if upper else (P0l, P1l)
    a, s, b = t[ia], t[js], t[ib]
    left = (P1[js] - P1[ia]) - a * (P0[js] - P0[ia])
    right = b * (P0[ib] - P0[js]) - (P1[ib] - P1[js])
    if js == ia:
        return 2 * right / (b - a) ** 2
    if js == ib:
        return 2 * left / (b - a) ** 2
    return 2 * (left / (s - a) + right / (b - s)) / (b - a)


def node_ge(s):
    import bisect
    t, tf, n = G["t"], G["tf"], G["n"]
    j = bisect.bisect_left(tf, float(s.mid()))
    while j <= n and not (t[j] >= s):
        j += 1
    if j > n:
        raise ArithmeticError("node_ge")
    return j


def node_le(s):
    import bisect
    t, tf = G["t"], G["tf"]
    j = bisect.bisect_right(tf, float(s.mid())) - 1
    while j >= 0 and not (t[j] <= s):
        j -= 1
    if j < 0:
        raise ArithmeticError("node_le")
    return j


def cell_range(lo_s, hi_s):
    """Indices of s-cells covering [lo_s, hi_s] (clipped to [0, t_n])."""
    import bisect
    t, tf, n = G["t"], G["tf"], G["n"]
    lo_s = lo_s if lo_s > 0 else ZERO
    i0 = max(0, bisect.bisect_right(tf, float(lo_s.mid())) - 2)
    i1 = min(n - 1, bisect.bisect_left(tf, float(hi_s.mid())) + 1)
    if not (t[i0] <= lo_s and (t[i1 + 1] >= hi_s or i1 == n - 1)):
        raise ArithmeticError("cell range")
    return i0, i1


def rng(name_lo, name_hi, lo_s, hi_s):
    i0, i1 = cell_range(lo_s, hi_s)
    R = G["rmq"]
    return arb(R[name_lo].query(i0, i1)).union(arb(R[name_hi].query(i0, i1)))


def Qcorner(ia, ib, sig, upper):
    """Bound of Q_{t_ia,t_ib}(t_ia + sig (t_ib - t_ia)): lower -> node at or above the point, upper -> at or below.
    Q is an average of q over [t_ia, t_ib], so q(t_ib) <= Q <= q(t_ia); these bounds are used for degenerate corners."""
    t = G["t"]
    qb = G["qb"]
    if ib <= ia:
        if upper:
            return qb.qH[min(ia, G["n"] - 1)]            # q(a) <= upper bound on the cell starting at t_ia
        return qb.qL[max(ib - 1, 0)]                    # q(b) >= lower bound on the cell ending at t_ib
    if sig == 0:
        return H(ia, ia, ib, upper)
    if sig == 1:
        return H(ia, ib, ib, upper)
    s = t[ia] + sig * (t[ib] - t[ia])
    # the true point lies in [t_ia, t_ib]; if the ball of s straddles an end, that end node is a valid choice
    try:
        js = node_le(s) if upper else node_ge(s)
    except ArithmeticError:
        js = ia if upper else ib
    js = min(max(js, ia), ib)
    return H(ia, js, ib, upper)


def mass(p1, p2, u0, u1):
    """Interval [int K_low, int K_bar] over [u0, u1] of the min/max over p in [p1, p2] of the hat density k_p(u):
    K_bar(u) = (1+u)/(1+p1) (u <= p1), 1 (p1 <= u <= p2), (1-u)/(1-p2) (u >= p2);
    K_low(u) = (1+u)/(1+p2) (u <= p1), (1-u)/(1-p1) (u >= p2), min of the two (p1 <= u <= p2).
    Both are piecewise linear; the integrals are computed exactly on the pieces."""
    def integ(f, x0, x1, nsub=1):
        # exact for linear f: trapezoid
        return (f(x0) + f(x1)) * (x1 - x0) / 2
    def pieces(x0, x1, cuts):
        pts = [x0] + sorted([c for c in cuts if x0 < c < x1], key=lambda v: float(v.mid())) + [x1]
        return list(zip(pts, pts[1:]))
    one = arb(1)
    def kbar(u):
        if u <= p1:
            return (1 + u) / (1 + p1) if p1 > -1 else one
        if u >= p2:
            return (1 - u) / (1 - p2) if p2 < 1 else one
        return one
    def klow(u):
        A = (1 + u) / (1 + p2) if p2 > -1 else one
        B = (1 - u) / (1 - p1) if p1 < 1 else one
        if u <= p1:
            return A
        if u >= p2:
            return B
        return A if A < B else (B if B < A else A.union(B))
    # crossing of the two branches of K_low: (1+u)/(1+p2) = (1-u)/(1-p1)  <=>  u = (p1 + p2)/(2 + p2 - p1)
    cross = (p1 + p2) / (2 + p2 - p1)
    hiI = sum((integ(kbar, x0, x1) for x0, x1 in pieces(u0, u1, [p1, p2])), ZERO)
    loI = sum((integ(klow, x0, x1) for x0, x1 in pieces(u0, u1, [p1, p2, cross])), ZERO)
    # a cut within ball radius of a u-node is not inserted and the branch test is then undecided; the error of the
    # trapezoid is then of the order of the ball radii (~2^-160), covered by a 2^-150 widening
    eps = arb(2) ** -150
    return arb(lo(loI - eps)).union(arb(hi(hiI + eps)))


def bracket(box, M, P):
    """Enclosure of Bk over the box (ia0, ia1, ib0, ib1) of node indices: intersection of the mean-value form and,
    when d0 > 0, of the direct form Psi/d."""
    ia0, ia1, ib0, ib1 = box
    t = G["t"]
    a0, a1, b0, b1 = t[ia0], t[ia1], t[ib0], t[ib1]
    c0, c1 = (a0 + b0) / 2, (a1 + b1) / 2
    d0 = (b0 - a1) / 2
    d0 = d0 if d0 > 0 else ZERO
    d1 = (b1 - a0) / 2
    phis = [PI * j / M for j in range(M + 1)]
    sig = [arb(0)] + [(1 - x.cos()) / 2 for x in phis[1:-1]] + [arb(1)]   # exact at the ends (p = -1, 1)
    if P % 2:
        P += 1                                                          # u = 0 is a node
    us = [arb(-1) + arb(2) * j / P for j in range(P + 1)]

    def seg(u0, u1, sign):
        lo_ = min_((c0 + sign * d1 * u0, c0 + sign * d0 * u0, c0 + sign * d1 * u1, c0 + sign * d0 * u1))
        hi_ = max_((c1 + sign * d1 * u0, c1 + sign * d0 * u0, c1 + sign * d1 * u1, c1 + sign * d0 * u1))
        return lo_, hi_

    def sym(u0, u1):
        m = max_((abs(u0), abs(u1)))
        return min_((c0 - d1 * m,)), max_((c1 + d1 * m,))

    Ta, Tb, X1 = ZERO, ZERO, ZERO
    for j in range(M):
        s1, s2 = sig[j], sig[j + 1]
        p1, p2 = 2 * s1 - 1, 2 * s2 - 1
        dphi = phis[j + 1] - phis[j]
        Qp = arb(lo(Qcorner(ia1, ib1, s2, False))).union(arb(hi(Qcorner(ia0, ib0, s1, True))))
        Qm = arb(lo(Qcorner(ia1, ib1, 1 - s1, False))).union(arb(hi(Qcorner(ia0, ib0, 1 - s2, True))))
        if not (Qp > 0 and Qm > 0):
            raise ArithmeticError("Q bound not positive")
        zeta = Qp.union(Qm)
        Vp, IA, IBd, IB1, IB2 = ZERO, ZERO, ZERO, ZERO, ZERO
        for kk in range(P):
            u0, u1 = us[kk], us[kk + 1]
            Mk = mass(p1, p2, u0, u1)
            U = u0.union(u1)
            x2lo, x2hi = sym(u0, u1)
            sl, sh = seg(u0, u1, 1)
            ml, mh = seg(u0, u1, -1)
            qa = rng("q1L", "q1H", sl, sh)                  # |q'(c + d u)|
            Vp += Mk * 2 * U * (-rng("q1L", "q1H", x2lo, x2hi))
            IA += Mk * (1 - U) / 2 * qa
            IBd += Mk * (1 + U) / 2 * qa
            IB1 += Mk * (1 + U) / 2 * (-2 * U) * rng("q2L", "q2H", x2lo, x2hi)
            IB2 += Mk * (1 + U) / 2 * rng("q1L", "q1H", ml, mh)
        w = Qp ** (arb(-3) / 2)
        Ta += dphi * w * IA / 2
        Tb += dphi * w * IBd / 2
        X1 += dphi * (w * IB1 + (arb(-3) / 2) * zeta ** (arb(-5) / 2) * Vp * IB2) / 2
    Y = ZERO
    for kk in range(P // 2):
        u0, u1 = arb(kk) * 2 / P, arb(kk + 1) * 2 / P
        x3lo, x3hi = sym(u0, u1)
        Y += 2 * u0.union(u1) ** 2 * rng("q1L", "q1H", x3lo, x3hi) * (u1 - u0)
    Qa = arb(lo(Qcorner(ia1, ib1, 0, False))).union(arb(hi(Qcorner(ia0, ib0, 0, True))))
    Qb = arb(lo(Qcorner(ia1, ib1, 1, False))).union(arb(hi(Qcorner(ia0, ib0, 1, True))))
    Bk = X1 / Qb + Ta * Y / (Qa * Qb)
    if d0 > 0:
        Bd = (Tb / Qb - Ta / Qa) / (arb(lo(d0)).union(arb(hi(d1))))
        if Bd.overlaps(Bk):
            lo_ = Bk.lower() if Bk.lower() > Bd.lower() else Bd.lower()
            hi_ = Bk.upper() if Bk.upper() < Bd.upper() else Bd.upper()
            Bk = arb(lo_).union(arb(hi_))
        else:
            raise ArithmeticError("the two enclosures do not overlap")
    return Bk


def kern(p, u):
    """k_p(u) at a point (balls allowed)."""
    if u <= p:
        return (1 + u) / (1 + p) if p > -1 else arb(1)
    if u >= p:
        return (1 - u) / (1 - p) if p < 1 else arb(1)
    return ((1 + u) / (1 + p)).union((1 - u) / (1 - p))


def min_(xs):
    m = xs[0]
    for x in xs[1:]:
        m = arb(lo(m.union(x)))
    return arb(lo(m))


def max_(xs):
    m = xs[0]
    for x in xs[1:]:
        m = arb(hi(m.union(x)))
    return arb(hi(m))


def in_domain(box):
    """False if every pair of the box has F(b) < F(a) (E > E0) or b <= a."""
    ia0, ia1, ib0, ib1 = box
    if ib1 <= ia0:
        return False
    F_lo, F_hi = G["F_lo"], G["F_hi"]
    # outside if b >= b0 >= s_max and F(b0) < F(a0) <= F(a): need b0 right of the maximum of F
    j_max = G["j_max"]
    return not (ib0 > j_max and F_hi[ib0] < F_lo[ia0])


def work(args):
    box, M, P, depth = args
    out, stack = [], [(box, 0)]
    while stack:
        bx, dep = stack.pop()
        if not in_domain(bx):
            out.append(dict(box=list(bx), status="outside"))
            continue
        try:
            Bk = bracket(bx, M, P)
            ok = Bk > 0
        except ArithmeticError as e:
            ok, Bk = False, None
        if ok:
            out.append(dict(box=list(bx), status="ok", Bk_lower=float(Bk.lower())))
            continue
        ia0, ia1, ib0, ib1 = bx
        if dep >= depth or (ia1 - ia0 <= 1 and ib1 - ib0 <= 1):
            out.append(dict(box=list(bx), status="FAILED", Bk=None if Bk is None else [float(Bk.lower()), float(Bk.upper())]))
            continue
        # split the longer side (in s)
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
    t = G["t"]
    surf = min(j for j in range(n + 1) if G["F_hi"][j] < 0)          # F_hi < 0 beyond R^2
    # initial boxes: a-nodes and b-nodes on a geometric/uniform grid in index space
    import math
    jm = max(range(n + 1), key=lambda j: float(G["F_lo"][j].mid()))
    a_top = min(jm + 5, n)                                          # a ranges past s_max (a > s_max is outside D0)
    a_idx = sorted(set([0] + [int(a_top * x / 16) for x in range(1, 17)]))
    b_idx = sorted(set([0] + [int(surf * x / 32) for x in range(1, 33)]))
    boxes = [(a_idx[i], a_idx[i + 1], b_idx[j], b_idx[j + 1]) for i in range(len(a_idx) - 1) for j in range(len(b_idx) - 1)
             if b_idx[j + 1] > a_idx[i]]
    recs = []
    with ProcessPoolExecutor(max_workers=workers, initializer=init, initargs=(k_s, r_end_s, n)) as ex:
        for out in ex.map(work, [(b, M, P, depth) for b in boxes]):
            recs += out
    with open(outp, "w") as fh:
        for r_ in recs:
            fh.write(json.dumps(r_) + "\n")
    nf = sum(1 for r_ in recs if r_["status"] == "FAILED")
    print(json.dumps(dict(k=k_s, n=n, M=M, P=P, depth=depth, boxes=len(recs), ok=sum(1 for r_ in recs if r_["status"] == "ok"),
                          outside=sum(1 for r_ in recs if r_["status"] == "outside"), failed=nf,
                          min_Bk_lower=min((r_["Bk_lower"] for r_ in recs if r_["status"] == "ok"), default=None),
                          seconds=round(time.time() - t0, 1))))
