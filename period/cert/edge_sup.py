"""Certificate (Arb, 160 bits): for the isotropic polytrope with exponent k (central value 1),
    T~(a, beta(a)) < T~(0, R^2)   for every 0 < a < s_max,
where beta(a) > s_max is the partner of a with F(beta(a)) = F(a) (edge pairs, paper Lemma 4.3). Together with
paper Lemma 4.4 (T(E, L) <= T~(a, beta(a)) for the left turning point a of (E, L)) this gives
    T(E, L) < T~(0, R^2) = lim_{(E,L) -> (E0, 0)} T(E, L)   on D0,  i.e.  sup_{D0} T = T(E0, 0).

Three parts:
 (1) T0_lo <= T~(0, R^2):  T~ is non-decreasing in b, so T~(0, R^2) >= T~(0, t_jL) for a node t_jL < R^2; and
     on [phi_i, phi_{i+1}], Q(s(phi)) <= Q(s(phi_i)) <= hat average of the step majorant q <= q_hi[j] on [t_j, t_{j+1}].
 (2) a in [t_i0, s_max): the covering of cert/certify.py (PeriodBound.sup_bound, here started at i0): every pair with
     a in [t_i, t_next] has T~ <= Ttilde_upper(next, J); tail bound pi/sqrt(q_lo[J]).  All bounds must be < T0_lo.
 (3) a in (0, t_i0]:  g(a) = T~(a, beta(a)) has g' = d_a T~ + d_b T~ beta'(a), beta' = F'(a)/F'(beta(a)) < 0.  With
     U_a >= sup d_a T~ and L_b <= inf d_b T~ over the box a in [0, A], b in [B0, B1] (A = t_i0, B0 <= beta(A), B1 >= R^2)
     and ell <= F'(A)/(M/R) <= |beta'|, the check U_a < L_b ell gives g' < 0, so g(a) < g(0+) = T~(0, R^2).
     d_a T~ = 1/2 int Q^(-3/2) E_sigma[(1-tau)|q'(t)|] dphi,  d_b T~ = 1/2 int Q^(-3/2) E_sigma[tau |q'(t)|] dphi
     (period/PROOFS.md Lemma A1), t = (1-tau) a + tau b in [tau B0, (1-tau) A + tau B1].
     |q'| = |q_r|/(2r), |q_r| = pi rho'(y) m/r^2 + 3 Delta/(4r) (both terms >= 0), Delta = m/r^3 - (4pi/3) rho_0 enclosed
     from d(r^3 Delta)/dr = (4pi/3) r rho'(y) m.

  python3 edge_sup.py K R_END N A0_FRACTION_OF_SMAX PHI_CELLS TAU_CELLS
"""
import json
import os
import sys
import time
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "cert3"))
from flint import arb, ctx  # noqa: E402
from steady import Polytrope, solve, rho_bounds, drho_bounds, lo, hi, PI, FOURPI, ZERO  # noqa: E402
from certify3 import Period, _RhoLower  # noqa: E402


def frac(x):
    return arb(x.numerator) / arb(x.denominator)


def main(k_s, r_end_s, n, a0_frac, M, P):
    t0 = time.time()
    k = frac(Fraction(k_s))
    model = Polytrope(k, k)
    r, yL, yH, mL, mH = solve(model, frac(Fraction(r_end_s)), n)
    if not (yH[n] < 0):
        raise ArithmeticError("grid does not pass the surface")
    pb = Period(_RhoLower(model), r, yL, yH, mL)
    t = pb.t
    surf_lo = max(j for j in range(n + 1) if yL[j] > 0)        # r_surf_lo < R
    surf_hi = min(j for j in range(n + 1) if yH[j] < 0)        # R < r_surf_hi
    # ---- step majorant of q and its prefix sums
    q_hi = [hi(FOURPI / 3 * rho_bounds(model, yH[0])[1])] + \
           [hi((FOURPI * rho_bounds(model, yH[j])[1] + mH[j] / r[j] ** 3) / 4) for j in range(1, n + 1)]
    P0h, P1h = [ZERO], [ZERO]
    for j in range(n):
        P0h.append(P0h[-1] + q_hi[j] * (t[j + 1] - t[j]))
        P1h.append(P1h[-1] + q_hi[j] * (t[j + 1] ** 2 - t[j] ** 2) / 2)

    def H_upper(ia, js, ib):
        a, s, b = t[ia], t[js], t[ib]
        left = (P1h[js] - P1h[ia]) - a * (P0h[js] - P0h[ia])
        right = b * (P0h[ib] - P0h[js]) - (P1h[ib] - P1h[js])
        if js == ia:
            return 2 * right / (b - a) ** 2
        if js == ib:
            return 2 * left / (b - a) ** 2
        return 2 * (left / (s - a) + right / (b - s)) / (b - a)

    # ---- (1) lower bound of T~(0, R^2) via T~(0, t_jL), jL = surf_lo
    jL, nodes = surf_lo, 4000
    idx = sorted({0, jL} | {round(jL * i / nodes) for i in range(1, nodes)})
    T0 = ZERO
    for js_prev, js in zip(idx, idx[1:]):
        phi_prev = (1 - 2 * t[js_prev] / t[jL]).acos() if js_prev else ZERO
        phi = PI if js == jL else (1 - 2 * t[js] / t[jL]).acos()
        H = H_upper(0, js_prev, jL)
        T0 += (phi - phi_prev) / H.sqrt()
    T0_lo = lo(T0)

    # ---- (2) covering for a >= t_i0
    # s_max side: index of the maximum of F is not needed; b_index searches to the right of i
    Fmax_idx = max(range(n + 1), key=lambda j: float(pb.F_lo[j].mid()))
    s_max_f = float(t[Fmax_idx].mid())
    i0 = max(j for j in range(n + 1) if float(t[j].mid()) <= a0_frac * s_max_f)

    def b_index(i, start):
        if not (start > i and pb.F_hi[start] <= pb.F_lo[i]):
            return None
        J = start
        while J - 1 > i and pb.F_hi[J - 1] <= pb.F_lo[i]:
            J -= 1
        return J

    stride = max(1, n // 400)
    i, J = i0, b_index(i0, n)
    if J is None:
        raise ArithmeticError("no right partner for i0")
    best, cells, part2_ok = ZERO, 0, True
    while True:
        tail = hi(PI / pb.q_lo[J].sqrt())          # all pairs with a >= t_i have b <= t_J: T~ <= pi/sqrt(q(t_J))
        if tail < T0_lo:
            best = tail if tail > best else best
            break
        # a-steps proportional to a (t_i ~ i^2, so Delta a / a ~ 2 step / i): the gap T0 - T~ also grows like a
        step, nxt = max(1, min(stride, i // 40)), None
        while step >= 1:
            Jn = b_index(i + step, J) if i + step < J else None
            if Jn is not None:
                nxt = (i + step, Jn)
                break
            step //= 2
        if nxt is None:
            if not (tail < T0_lo):
                part2_ok = False
            best = tail if tail > best else best
            break
        cell = pb.Ttilde_upper(nxt[0], J)
        cells += 1
        if cell > best:
            best = cell
        if not (cell < T0_lo):
            part2_ok = False
            break
        i, J = nxt
    cover_upper = hi(best)

    # ---- (3) box near (0, R^2)
    A_idx = i0
    A = t[A_idx]
    # B0 <= beta(A): a node right of s_max with F_lo >= F_hi(A)
    B0_idx = max(j for j in range(Fmax_idx, n + 1) if pb.F_lo[j] >= pb.F_hi[A_idx])
    B1_idx = surf_hi
    B0, B1 = t[B0_idx], t[B1_idx]
    # Delta enclosure D_j ~ r_j^3 Delta(r_j) (lower/upper sums), then |q_s| bounds on s-cells
    D_lo, D_hi = [ZERO], [ZERO]
    for j in range(n):
        w = (r[j + 1] ** 2 - r[j] ** 2) / 2
        D_lo.append(D_lo[-1] + FOURPI / 3 * drho_bounds(model, yL[j + 1])[0] * mL[j] * w)
        D_hi.append(D_hi[-1] + FOURPI / 3 * drho_bounds(model, yH[j])[1] * mH[j + 1] * w)
    rho_c, drho_c = rho_bounds(model, yH[0])[1], drho_bounds(model, yH[0])[1]
    # global bound, valid for every r > 0: |q_s| = pi rho' m/(2 r^3) + 3 Delta/(8 r^2) with m/r^3 <= (4pi/3) rho(kappa)
    # and Delta/r^2 <= (16 pi^2/45) rho'(kappa) rho(kappa) (from r^3 Delta = (4pi/3) int u rho' m du)
    G_glob = hi(PI * drho_c * FOURPI / 3 * rho_c / 2 + 3 * (16 * PI * PI / 45) * drho_c * rho_c / 8)
    G_hi, G_lo = [], []
    for j in range(n):
        if j == 0:
            G_hi.append(G_glob)
            G_lo.append(ZERO)
            continue
        r0_, r1_ = r[j], r[j + 1]
        dl, dh = drho_bounds(model, yL[j + 1])[0], drho_bounds(model, yH[j])[1]
        ml_, mh_ = mL[j], mH[j + 1]
        Dl, Dh = D_lo[j] / r1_ ** 3, D_hi[j + 1] / r0_ ** 3
        qr_hi = PI * dh * mh_ / r0_ ** 2 + 3 * Dh / (4 * r0_)
        qr_lo = PI * dl * ml_ / r1_ ** 2 + 3 * Dl / (4 * r1_)
        gh = hi(qr_hi / (2 * r0_))
        G_hi.append(gh if gh < G_glob else G_glob)
        G_lo.append(lo(qr_lo / (2 * r1_)) if lo(qr_lo / (2 * r1_)) > 0 else ZERO)
    tf = [float(x.mid()) for x in t]

    import bisect

    def G_range(alpha, beta, upper):
        """max (upper) or min (lower) of the |q'| cell bounds over s-cells meeting [alpha, beta] (floats only choose
        the index range; it is widened by one cell on each side)."""
        j0 = max(0, bisect.bisect_right(tf, float(alpha.mid())) - 2)
        j1 = min(n - 1, bisect.bisect_left(tf, float(beta.mid())) + 1)
        if not (t[j0] <= alpha and t[j1 + 1] >= beta):
            raise ArithmeticError("index range does not contain the t-range")
        vals = G_hi[j0:j1 + 1] if upper else G_lo[j0:j1 + 1]
        out = vals[0]
        for v in vals[1:]:
            out = (v if v > out else out) if upper else (v if v < out else out)
        return out

    def node_at_or_above(s):
        jj = bisect.bisect_left(tf, float(s.mid()))
        while jj <= n and not (t[jj] >= s):
            jj += 1
        if jj > n:
            raise ArithmeticError("no node at or above the point")
        return jj

    def node_at_or_below(s):
        jj = bisect.bisect_right(tf, float(s.mid())) - 1
        while jj >= 0 and not (t[jj] <= s):
            jj -= 1
        if jj < 0:
            raise ArithmeticError("no node at or below the point")
        return jj

    phis = [PI * j / M for j in range(M + 1)]
    sig = [(1 - p.cos()) / 2 for p in phis]
    taus = [arb(kk) / P for kk in range(P + 1)]
    Ua, Lb = ZERO, ZERO
    for j in range(M):
        s1, s2 = sig[j], sig[j + 1]
        dphi = phis[j + 1] - phis[j]
        # Q lower at corner (A, B1), at sigma = s2 (Q non-increasing in sigma): node at or above the point
        sA = A + s2 * (B1 - A)
        ja = node_at_or_above(sA) if j + 1 < M else B1_idx
        if not (A_idx <= ja <= B1_idx):
            raise ArithmeticError("node outside [A, B1]")
        Qlo = pb.H_lower(A_idx, ja, B1_idx)
        # Q upper at corner (0, B0), at sigma = s1: node at or below the point
        sB = s1 * B0
        jb = node_at_or_below(sB) if j > 0 else 0
        if not (0 <= jb <= B0_idx):
            raise ArithmeticError("node outside [0, B0]")
        Qhi = H_upper(0, jb, B0_idx)
        if not (Qlo > 0 and Qhi > 0):
            raise ArithmeticError("Q bound not positive")
        accA, accB = ZERO, ZERO
        for kk in range(P):
            ta, tb = taus[kk], taus[kk + 1]
            alpha, beta = ta * B0, (1 - tb) * A + tb * B1
            gU, gL = G_range(alpha, beta, True), G_range(alpha, beta, False)
            # sup of K_bar(tau)(1 - tau) and inf of K_low(tau) tau over the tau-cell, from endpoints and breakpoints
            half = arb(1) / 2
            pts = [ta, tb] + [x for x in (s1, s2) if ta < x < tb] + ([half] if ta < half < tb else [])

            def Kbar(x):
                if x <= s1:
                    return 2 * x / s1 if s1 > 0 else arb(2)
                if x >= s2:
                    return 2 * (1 - x) / (1 - s2) if s2 < 1 else arb(2)
                return arb(2)

            def Klow(x):
                if x <= s1:
                    return 2 * x / s2
                if x >= s2:
                    return 2 * (1 - x) / (1 - s1)
                c1 = 2 * x / s2
                c2 = 2 * (1 - x) / (1 - s1)
                return arb(lo(c1)) if c1.lower() <= c2.lower() else arb(lo(c2))   # a lower bound of the minimum

            ka = arb(hi(max((Kbar(x) * (1 - x)).upper() for x in pts)))
            kb = arb(lo(min((Klow(x) * x).lower() for x in pts)))
            # On each piece Kbar(x)(1-x) is 2x(1-x)/s1 (concave, max at an end or at 1/2), 2(1-x) or 2(1-x)^2/(1-s2)
            # (decreasing); Klow(x) x is 2x^2/s2 (increasing) or 2x(1-x)/(1-s1) (concave), and on the middle piece the
            # minimum of the two; so sup/inf over the cell are attained at the listed points.
            accA += ka * gU * (tb - ta)
            accB += (kb if kb > 0 else ZERO) * gL * (tb - ta)
        Ua += dphi * accA / Qlo ** (arb(3) / 2)
        Lb += dphi * accB / Qhi ** (arb(3) / 2)
    Ua, Lb = hi(Ua / 2), lo(Lb / 2)
    # ell <= |beta'(a)| on (0, A]: F'(a) >= F'(A) >= 2 y_lo(A) - m_hi(A)/r(A);  |F'(b)| <= M/R <= m_hi(n)/r(surf_lo)
    FpA = lo(2 * yL[A_idx] - mH[A_idx] / r[A_idx])
    FpR = hi(mH[n] / r[surf_lo])
    ell = lo(FpA / FpR)
    part3_ok = bool(FpA > 0 and Ua < Lb * ell)
    import hashlib
    sha = lambda f: hashlib.sha256(open(f, "rb").read()).hexdigest()[:16]
    code = {f: sha(os.path.join(HERE, f)) for f in ("edge_sup.py", "../../cert3/steady.py", "../../cert3/certify3.py", "../../cert/certify.py")}
    return dict(k=k_s, r_end=r_end_s, n=n, a0_over_smax=a0_frac, phi_cells=M, tau_cells=P, code_sha=code, A=float(A.mid()), s_max=s_max_f,
                T0_lower=float(T0_lo.lower()), cover_upper=float(cover_upper.upper()), cover_cells=cells,
                part2_cover_below_T0=part2_ok, Ua_upper=float(Ua.upper()), Lb_lower=float(Lb.lower()),
                ell_lower=float(ell.lower()), part3_derivative_negative=part3_ok,
                certified=bool(part2_ok and part3_ok), prec=ctx.prec, seconds=round(time.time() - t0, 1))


if __name__ == "__main__":
    k_s, r_end_s, n, a0, M, P = sys.argv[1], sys.argv[2], int(sys.argv[3]), float(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6])
    print(json.dumps(main(k_s, r_end_s, n, a0, M, P)))
