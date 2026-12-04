"""Far-from-circular orbits: certificate of Psi(a, b) = Tt_b/Q(b) - Tt_a/Q(a) > 0 (i.e. dT/dL < 0) on boxes of
(a, b).  The certificate used by cover_A2.py is box_psi (corner monotonicity, see its docstring); C and A at nodes are
the intersection of the by-parts form below (CA_parts, from the q bounds) and CA_direct (from the |q'| bounds).
[point_psi is a diagnostic; grad_bound/box_check (gradient bound below) are an earlier, too crude method, not used.]

Point evaluation at nodes a = t_i, b = t_j (period/PROOFS.md Lemma A1, integrated by parts in tau):
  with s = a + sigma (b - a),
    C(sigma) := E_sigma[|q'(t)|] = 2 (<q>_[a,s] - <q>_[s,b]) / (b - a),
    A(sigma) := E_sigma[(1-tau)|q'(t)|] = (1/(b-a)) int_0^1 q(t) d/dtau[K_sigma(tau)(1-tau)] dtau,
       d/dtau[K(1-tau)] = (2/sigma)(1 - 2 tau) on (0, sigma),  -(4/(1-sigma))(1 - tau) on (sigma, 1),
    B = C - A,   Tt_a = 1/2 int_0^pi Q^(-3/2) A dphi,  Tt_b = 1/2 int Q^(-3/2) B dphi.
  q'' > 0 (certified cell lower bounds) makes |q'| decreasing, so A and C are non-increasing in sigma (the hat law
  increases stochastically with sigma); Q is non-increasing in sigma.  On a phi-cell, Q, A, C are bracketed by their
  values at nodes s_lo <= s(sigma_1), s_hi >= s(sigma_2); the integrals of q against (piecewise) linear weights are
  bounded with the step bounds of q on cells (sign-split weights) via prefix sums.
Gradient bound over a box (all terms one-signed; sup/inf over the cells meeting [a0, b1]):
    d_a Q_sigma = -A,  d_b Q_sigma = -B,  |d_a A| <= E[(1-tau)^2 q''],  |d_b A|, |d_a B| <= E[tau(1-tau) q''],
    |d_b B| <= E[tau^2 q''],  and the chain rule for Tt_a/Q(a), Tt_b/Q(b) with Q(a) = E_0[q], Q(b) = E_1[q].
"""
import os
import sys
import json
import time
from concurrent.futures import ProcessPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import box_bracket as BB  # noqa: E402
from flint import arb  # noqa: E402
from steady import lo, hi, PI, ZERO  # noqa: E402

G = BB.G


def init(k_s, r_end_s, n):
    BB.init(k_s, r_end_s, n)
    qb = G["qb"]
    if not all(x > 0 for x in qb.q2L):
        raise ArithmeticError("q'' lower bound not positive on some cell (|q'| monotonicity needed)")
    build_S1()


def build_S1():
    """Prefix sums of the cell bounds of |q'| against t^k (k = 0, 1, 2), with exact cell integrals of t^k."""
    qb, t = G["qb"], G["t"]
    S = {}
    for nm, vals in (("l", qb.q1L), ("h", qb.q1H)):
        for k in range(3):
            acc, out = ZERO, [ZERO]
            for c in range(G["n"]):
                acc = acc + vals[c] * (t[c + 1] ** (k + 1) - t[c] ** (k + 1)) / (k + 1)
                out.append(acc)
            S[nm, k] = out
    G["S1"] = S


def q1int(i0, i1, w0, w1, w2, upper):
    """Bound of int_{t_i0}^{t_i1} |q'(t)| (w0 + w1 t + w2 t^2) dt for a weight that is >= 0 on [t_i0, t_i1] (callers
    guarantee this analytically), from the cell bounds of |q'|: sum_c q1_c int_c w = w0 S0 + w1 S1 + w2 S2."""
    if i1 <= i0:
        return ZERO
    if "S1" not in G:
        build_S1()
    S = G["S1"]
    nm = "h" if upper else "l"
    return sum((wk * (S[nm, k][i1] - S[nm, k][i0]) for k, wk in enumerate((w0, w1, w2))), ZERO)


def CA_direct(ia, js, ib, upper):
    """C and A at the node t_js on [t_ia, t_ib] directly from |q'| (no division of q-widths by L):
       C = (1/L) [ 2/(s-a) int_a^s (t-a)|q'| + 2/(b-s) int_s^b (b-t)|q'| ],
       A = (1/L^2) [ 2/(s-a) int_a^s (t-a)(b-t)|q'| + 2/(b-s) int_s^b (b-t)^2 |q'| ],
       sigma = 0: C = (2/L^2) int (b-t)|q'|, A = (2/L^3) int (b-t)^2|q'|;  sigma = 1: C = (2/L^2) int (t-a)|q'|,
       A = (2/L^3) int (t-a)(b-t)|q'|.  All weights are >= 0 on their intervals."""
    t = G["t"]
    a, s, b = t[ia], t[js], t[ib]
    L = b - a
    f = lambda i0, i1, w: q1int(i0, i1, w[0], w[1], w[2], upper)
    wl1, wl2 = (-a, arb(1), ZERO), (-a * b, a + b, arb(-1))          # (t - a), (t - a)(b - t)
    wr1, wr2 = (b, arb(-1), ZERO), (b * b, -2 * b, arb(1))           # (b - t), (b - t)^2
    if js == ia:
        Cv, Av = 2 * f(ia, ib, wr1) / L ** 2, 2 * f(ia, ib, wr2) / L ** 3
    elif js == ib:
        Cv, Av = 2 * f(ia, ib, wl1) / L ** 2, 2 * f(ia, ib, wl2) / L ** 3
    else:
        Cv = (2 / (s - a) * f(ia, js, wl1) + 2 / (b - s) * f(js, ib, wr1)) / L
        Av = (2 / (s - a) * f(ia, js, wl2) + 2 / (b - s) * f(js, ib, wr2)) / L ** 2
    return arb(hi(Cv)) if upper else arb(lo(Cv)), arb(hi(Av)) if upper else arb(lo(Av))


def qint(i0, i1, wa, wb, upper, sign=None):
    """Bound of int_{t_i0}^{t_i1} q(t) (wa + wb t) dt with the cell step bounds of q; the weight must not change sign
    on any cell (callers split at a node); lower bound uses qL where w >= 0 and qH where w <= 0 (upper: reversed)."""
    t = G["t"]
    P0l, P1l, P0h, P1h = G["P"]
    if i1 <= i0:
        return ZERO
    # sign of the weight on [t_i0, t_i1]: given by the caller when known analytically, else checked at both ends
    w0, w1 = wa + wb * t[i0], wa + wb * t[i1]
    if sign == 1 or (sign is None and w0 >= 0 and w1 >= 0):
        P0, P1 = (P0h, P1h) if upper else (P0l, P1l)
    elif sign == -1 or (sign is None and w0 <= 0 and w1 <= 0):
        P0, P1 = (P0l, P1l) if upper else (P0h, P1h)
    else:
        raise ArithmeticError("weight changes sign")
    return wa * (P0[i1] - P0[i0]) + wb * (P1[i1] - P1[i0])


def qint_split(i0, i1, wa, wb, upper):
    """As qint, splitting at the node nearest to the zero of the weight; the cell containing the zero is handled
    with an interval product."""
    t, tf = G["t"], G["tf"]
    qb = G["qb"]
    if i1 <= i0:
        return ZERO
    w0, w1 = wa + wb * t[i0], wa + wb * t[i1]
    if (w0 >= 0 and w1 >= 0) or (w0 <= 0 and w1 <= 0):
        return qint(i0, i1, wa, wb, upper)
    z = float((-wa / wb).mid())
    import bisect
    m = min(max(bisect.bisect_left(tf, z), i0 + 1), i1)
    # cells [m-1, m] may contain the zero: handle cell m-1 by interval product, the rest by qint
    left = qint(i0, m - 1, wa, wb, upper) if m - 1 > i0 else ZERO
    right = qint(m, i1, wa, wb, upper) if i1 > m else ZERO
    tc0, tc1 = t[m - 1], t[m]
    cellq = qb.qL[m - 1].union(qb.qH[m - 1])
    # |int q w| over the cell <= sup q * int |w|; use the interval product of q-range and w-range times length
    wr = (wa + wb * tc0).union(wa + wb * tc1)
    mid = cellq * wr * (tc1 - tc0)
    v = mid
    return left + right + (arb(hi(v)) if upper else arb(lo(v)))


def CA(ia, js, ib, upper):
    """Bounds of C and A at the node t_js on the segment [t_ia, t_ib] (sigma = (t_js - t_ia)/(t_ib - t_ia)):
    the intersection of the by-parts form (CA_parts, from the q bounds) and the direct form (CA_direct, from the |q'|
    bounds); the direct form alone when the by-parts form cannot certify the sign of a weight."""
    Cd, Ad = CA_direct(ia, js, ib, upper)
    try:
        Cv, Av = CA_parts(ia, js, ib, upper)
    except ArithmeticError:
        return Cd, Ad
    if upper:
        return min_hi(Cv, Cd), min_hi(Av, Ad)
    return max_lo(Cv, Cd), max_lo(Av, Ad)


def CA_parts(ia, js, ib, upper):
    """C and A by integration by parts in tau, from the cell bounds of q."""
    t = G["t"]
    a, s, b = t[ia], t[js], t[ib]
    L = b - a
    # C = 2 (<q>_[a,s] - <q>_[s,b]) / L
    def mean(i0, i1, up):
        return qint(i0, i1, arb(1), arb(0), up, sign=1) / (t[i1] - t[i0])
    if 0 < js - ia and js < ib:
        Cv = 2 * (mean(ia, js, upper) - mean(js, ib, not upper)) / L
    elif js == ia:    # sigma = 0: C = E_0|q'| = int 2(1-tau)|q'|: by parts = 2(q(a) - <q>_[a,b])/L ... use limit form
        Cv = 2 * (arb(G["qb"].qH[ia] if upper else G["qb"].qL[ia]) - mean(ia, ib, not upper)) / L
    else:             # sigma = 1
        Cv = 2 * (mean(ia, ib, upper) - arb(G["qb"].qL[ib - 1] if upper else G["qb"].qH[ib - 1])) / L
    # A = (1/L) [ (2/sigma) int_0^sigma q (1 - 2 tau) dtau - (4/(1-sigma)) int_sigma^1 q (1 - tau) dtau ],  dtau = dt/L
    # tau = (t - a)/L:  1 - 2 tau = (L - 2(t - a))/L = (L + 2a - 2t)/L,  1 - tau = (b - t)/L
    sig = (s - a) / L
    if 0 < js - ia and js < ib:
        I1 = qint_split(ia, js, (L + 2 * a) / L, -2 / L, upper)          # int_a^s q (1 - 2 tau) dt
        I2 = qint(js, ib, b / L, -1 / L, not upper, sign=1)               # int_s^b q (1 - tau) dt  (weight >= 0)
        Av = ((2 / sig) * I1 - (4 / (1 - sig)) * I2) / L ** 2
    elif js == ia:    # sigma = 0: K_0 (1-tau) = 2(1-tau)^2; by parts A = 2 q(a)/L - (4/L^2) int_a^b q (1 - tau) dt  (>= 0)
        I2 = qint(ia, ib, b / L, -1 / L, not upper, sign=1)
        qa = arb(G["qb"].qH[ia] if upper else G["qb"].qL[ia])
        Av = 2 * qa / L - 4 * I2 / L ** 2
    else:             # sigma = 1: K_1(tau) = 2 tau: A = E[2 tau (1-tau) |q'|] = (2/L^2) int_a^b q (1 - 2 tau) dt
        I1 = qint_split(ia, ib, (L + 2 * a) / L, -2 / L, upper)
        Av = 2 * I1 / L ** 2
    return arb(hi(Cv)) if upper else arb(lo(Cv)), arb(hi(Av)) if upper else arb(lo(Av))


def min_hi(x, y):
    x, y = arb(x), arb(y)
    return x if x.upper() < y.upper() else y


def max_lo(x, y):
    x, y = arb(x), arb(y)
    return x if x.lower() > y.lower() else y


def node_for(ia, ib, sig, above):
    """Node index js in [ia, ib] at or above (below) the point t_ia + sig (t_ib - t_ia)."""
    t = G["t"]
    if sig == 0:
        return ia
    if sig == 1:
        return ib
    sp = t[ia] + sig * (t[ib] - t[ia])
    try:
        js = BB.node_ge(sp) if above else BB.node_le(sp)
    except ArithmeticError:
        js = ib if above else ia
    return min(max(js, ia), ib)


def point_psi(ia, ib, M):
    """Enclosure of (Psi, Tt_a, Tt_b, Q(a), Q(b)) at the node pair (t_ia, t_ib)."""
    phis = [PI * j / M for j in range(M + 1)]
    sig = [arb(0)] + [(1 - x.cos()) / 2 for x in phis[1:-1]] + [arb(1)]
    # values at the nodes bracketing each sigma_j
    lo_nodes = [node_for(ia, ib, sg, False) for sg in sig]
    hi_nodes = [node_for(ia, ib, sg, True) for sg in sig]
    cache = {}

    def at(js, up):
        key = (js, up)
        if key not in cache:
            Q = BB.H(ia, js, ib, up)
            C, A = CA(ia, js, ib, up)
            cache[key] = (Q, C, A)
        return cache[key]
    Ta, Tb = ZERO, ZERO
    for j in range(M):
        dphi = phis[j + 1] - phis[j]
        jl, jh = lo_nodes[j], hi_nodes[j + 1]        # s(sigma_j) >= t_jl, s(sigma_{j+1}) <= t_jh
        # Q, C, A non-increasing in s: on the cell, values between those at t_jh (lower) and t_jl (upper)
        Qlo, Clo, Alo = at(jh, False)
        Qhi, Chi, Ahi = at(jl, True)
        Qr = arb(lo(Qlo)).union(arb(hi(Qhi)))
        Ar = arb(lo(Alo)).union(arb(hi(Ahi)))
        Br = arb(lo(Clo - Ahi)).union(arb(hi(Chi - Alo)))
        if not (Qr > 0):
            raise ArithmeticError("Q not positive")
        w = Qr ** (arb(-3) / 2)
        Ta += dphi * w * Ar / 2
        Tb += dphi * w * Br / 2
    Qa = arb(lo(BB.H(ia, ia, ib, False))).union(arb(hi(BB.H(ia, ia, ib, True))))
    Qb = arb(lo(BB.H(ia, ib, ib, False))).union(arb(hi(BB.H(ia, ib, ib, True))))
    return Tb / Qb - Ta / Qa, Ta, Tb, Qa, Qb


def grad_bound(box, Mg):
    """Upper bounds (Ga, Gb) of |d_a Psi| and |d_b Psi| over the box (ia0, ia1, ib0, ib1), from one-signed terms:
       Psi = Tt_b/Q(b) - Tt_a/Q(a);  |d(Tt/Qx)| <= |dTt|/Qx + Tt |dQx|/Qx^2.
       Tt_a = 1/2 int Q^(-3/2) A,  d_a Tt_a = 1/2 int [ (3/2) Q^(-5/2) A^2 - Q^(-3/2) E[(1-tau)^2 q''] ],
       d_b Tt_a = 1/2 int [ (3/2) Q^(-5/2) A B - Q^(-3/2) E[tau(1-tau) q''] ],  likewise for Tt_b (A <-> B, weights tau^2).
       Bounds: Q >= min over the box (corner (a1, b1), sigma -> s monotone), A, B <= sup|q'| (times E[1-tau], E[tau]),
       E[w q''] <= sup q'' E[w];  Q(a) = E_0[q], Q(b) = E_1[q],  |d_a Q(a)| <= sup|q'| E_0[1-tau] = (2/3) sup|q'| etc."""
    ia0, ia1, ib0, ib1 = box
    t = G["t"]
    R = G["rmq"]
    i0, i1 = ia0, ib1 - 1
    q1max = arb(R["q1H"].query(i0, i1))
    q2max = arb(R["q2H"].query(i0, i1))
    # Tt_a, Tt_b upper bounds and the phi-integrals of Q^(-3/2), Q^(-5/2) with Q >= Q_{a1,b1}(sigma) (non-increasing in a, b)
    phis = [PI * j / Mg for j in range(Mg + 1)]
    sig = [arb(0)] + [(1 - x.cos()) / 2 for x in phis[1:-1]] + [arb(1)]
    I32a, I32b, I52aa, I52ab, I52bb, I32w = ZERO, ZERO, ZERO, ZERO, ZERO, ZERO
    for j in range(Mg):
        dphi = phis[j + 1] - phis[j]
        Qmin = BB.Qcorner(ia1, ib1, sig[j + 1], False)
        if not (Qmin > 0):
            raise ArithmeticError("Q not positive")
        s1, s2 = sig[j], sig[j + 1]
        Ea_hi = (2 - s1) / 3          # E_sigma[1 - tau] = (2 - sigma)/3, max on the cell at sigma_1
        Eb_hi = (1 + s2) / 3          # E_sigma[tau] = (1 + sigma)/3
        w32, w52 = Qmin ** (arb(-3) / 2), Qmin ** (arb(-5) / 2)
        A_hi, B_hi = q1max * Ea_hi, q1max * Eb_hi
        I32a += dphi * w32 * A_hi
        I32b += dphi * w32 * B_hi
        I52aa += dphi * w52 * A_hi * A_hi
        I52ab += dphi * w52 * A_hi * B_hi
        I52bb += dphi * w52 * B_hi * B_hi
        I32w += dphi * w32                 # E[w q''] <= q2max E[w] <= q2max (weights <= 1)
    Ta_hi, Tb_hi = I32a / 2, I32b / 2
    dTa_a = (arb(3) / 2 * I52aa + q2max * I32w) / 2
    dTa_b = (arb(3) / 2 * I52ab + q2max * I32w) / 2
    dTb_a = dTa_b
    dTb_b = (arb(3) / 2 * I52bb + q2max * I32w) / 2
    Qa_lo = BB.Qcorner(ia1, ib1, 0, False)
    Qb_lo = BB.Qcorner(ia1, ib1, 1, False)
    dQa_a, dQa_b = q1max * 2 / 3, q1max / 3          # Q(a) = int 2(1-tau) q:  d_a -> int 2(1-tau)^2 |q'| etc.
    dQb_a, dQb_b = q1max / 3, q1max * 2 / 3
    Ga = dTb_a / Qb_lo + Tb_hi * dQb_a / Qb_lo ** 2 + dTa_a / Qa_lo + Ta_hi * dQa_a / Qa_lo ** 2
    Gb = dTb_b / Qb_lo + Tb_hi * dQb_b / Qb_lo ** 2 + dTa_b / Qa_lo + Ta_hi * dQa_b / Qa_lo ** 2
    return arb(hi(Ga)), arb(hi(Gb))


def box_check(box, M, Mg):
    """Psi > 0 on the box: Psi(centre) - Ga ha - Gb hb > 0, centre = node pair (mid indices)."""
    ia0, ia1, ib0, ib1 = box
    t = G["t"]
    ic, jc = (ia0 + ia1) // 2, (ib0 + ib1) // 2
    if not (jc > ic):
        raise ArithmeticError("centre not above the diagonal")
    psi = point_psi(ic, jc, M)[0]
    Ga, Gb = grad_bound(box, Mg)
    ha = BB.max_((t[ic] - t[ia0], t[ia1] - t[ic]))
    hb = BB.max_((t[jc] - t[ib0], t[ib1] - t[jc]))
    lower = psi - Ga * ha - Gb * hb
    return lower, psi, Ga, Gb


def box_psi(box, M):
    """Enclosure of Psi over the box a in [t_ia0, t_ia1], b in [t_ib0, t_ib1] (ia1 < ib0 or at least ia1 < ib1 with the
    centre above the diagonal), using monotonicity: with |q'| decreasing (q'' > 0) and t = (1-tau) a + tau b increasing
    in a and b, the functions Q_sigma, A_sigma = E_sigma[(1-tau)|q'(t)|], C_sigma = E_sigma[|q'(t)|] and
    B_sigma = E_sigma[tau |q'(t)|] are non-increasing in a and in b (and Q, A, C in sigma).  So on a phi-cell
    [sigma_1, sigma_2]: lower bounds from the corner (a1, b1) at the node above s(sigma_2), upper bounds from (a0, b0)
    at the node below s(sigma_1); B in [C - A] with the same corners."""
    ia0, ia1, ib0, ib1 = box
    if not (ia1 < ib0):
        raise ArithmeticError("box touches the diagonal")
    phis = [PI * j / M for j in range(M + 1)]
    sig = [arb(0)] + [(1 - x.cos()) / 2 for x in phis[1:-1]] + [arb(1)]
    lo_nodes = [node_for(ia0, ib0, sg, False) for sg in sig]     # upper bounds: corner (a0, b0), node below
    hi_nodes = [node_for(ia1, ib1, sg, True) for sg in sig]      # lower bounds: corner (a1, b1), node above
    cache = {}

    def at(ia, ib, js, up):
        key = (ia, ib, js, up)
        if key not in cache:
            cache[key] = (BB.H(ia, js, ib, up),) + CA(ia, js, ib, up)
        return cache[key]
    Ta_lo, Ta_hi, Tb_lo, Tb_hi = ZERO, ZERO, ZERO, ZERO
    for j in range(M):
        dphi = phis[j + 1] - phis[j]
        Qlo, Clo, Alo = at(ia1, ib1, hi_nodes[j + 1], False)
        Qhi, Chi, Ahi = at(ia0, ib0, lo_nodes[j], True)
        if not (Qlo > 0):
            raise ArithmeticError("Q not positive")
        Blo, Bhi = Clo - Ahi, Chi - Alo
        Blo = Blo if Blo > 0 else ZERO                   # B >= 0
        wl, wh = Qhi ** (arb(-3) / 2), Qlo ** (arb(-3) / 2)
        Ta_lo += dphi * wl * (Alo if Alo > 0 else ZERO) / 2
        Ta_hi += dphi * wh * Ahi / 2
        Tb_lo += dphi * wl * Blo / 2
        Tb_hi += dphi * wh * Bhi / 2
    Qa_lo, Qa_hi = BB.H(ia1, ia1, ib1, False), BB.H(ia0, ia0, ib0, True)
    Qb_lo, Qb_hi = BB.H(ia1, ib1, ib1, False), BB.H(ia0, ib0, ib0, True)
    psi_lo = lo(Tb_lo / Qb_hi - Ta_hi / Qa_lo)
    psi_hi = hi(Tb_hi / Qb_lo - Ta_lo / Qa_hi)
    return arb(psi_lo).union(arb(psi_hi))
