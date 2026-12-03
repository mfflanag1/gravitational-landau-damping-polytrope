"""Interval-arithmetic certificate for the refined eigenvalue criterion (STATEMENT.md, C1-C5).

For isotropic polytropes f0 = (E0 - E)_+^k, kappa = 1, with k in [k_lo, k_hi], certify

    B^2 * (|W| / I)  <  4 pi^2 ,        B >= sup_{D0} T ,

which by PROOFS.md gives an eigenvalue of the linearised operator in the principal gap.

Everything rests on PROOFS.md, Sections 4-6. In brief:
  * y = E0 - U0 solves y'' + (2/r) y' = -4 pi rho(y), y(0) = 1; y decreasing, m = -r^2 y' increasing.
  * rho_k(y) = 4 pi sqrt2 B(3/2, k+1) y_+^(k+3/2) is decreasing in k for 0 <= y <= 1.
  * Two-sided Euler: lower/upper bounds for y and m on a grid, using only monotonicity.
  * q = (4 pi rho + m/r^3)/4 is non-increasing in s = r^2; F(s) = 2 s y(sqrt s) is concave.
  * T = Ttilde(a, b) = int_0^pi dphi / sqrt(H(s(phi))), H = hat average of q; Ttilde is
    non-decreasing in a and b; H is non-increasing in the peak position s; Ttilde <= pi/sqrt(q(b)).

Arithmetic: Arb balls (python-flint). The bounds y_lo, y_hi, m_lo, m_hi, q_lo, |W|_hi, I_lo and
the final period bounds are exact ball endpoints. Grid nodes, prefix sums and F bounds are
ordinary balls that contain a real number which is a valid bound of the quantity named.
Comparisons of balls are True only if they hold for every pair of points; a comparison with
a non-finite ball is False, so non-finite bounds are rejected explicitly.
Floating point is used only to choose r_end (in run_cert.py) and the phi-nodes.
"""
import json
import math
import sys
import time
from fractions import Fraction

import flint
from flint import arb, ctx

ctx.prec = 160
PI = arb.pi()
FOURPI = 4 * PI
ZERO = arb(0)


def lo(x):
    return x.lower()


def hi(x):
    return x.upper()


def f_up(x):
    """A float that is >= every point of the ball x."""
    return math.nextafter(float(hi(x)), math.inf)


def f_dn(x):
    """A float that is <= every point of the ball x."""
    return math.nextafter(float(lo(x)), -math.inf)


def exact(q):
    """Ball containing the rational that Fraction(q) parses from a string such as '0.1' or '1/3'.
    The same Fraction parse is used for input validation, so the two cannot disagree."""
    fr = Fraction(q)
    return arb(fr.numerator) / arb(fr.denominator)


def rho_coeff(k):
    """4 pi sqrt2 B(3/2, k+1) as a ball."""
    return FOURPI * arb(2).sqrt() * (arb(3) / 2).gamma() * (k + 1).gamma() / (k + arb(5) / 2).gamma()


class Rho:
    """rho_lo(y) <= rho_k(y) <= rho_hi(y) for all k in [k_lo, k_hi] and 0 <= y <= 1."""

    def __init__(self, k_lo, k_hi):
        self.c_hi = hi(rho_coeff(k_lo))   # B(3/2, k+1) decreasing in k
        self.c_lo = lo(rho_coeff(k_hi))
        self.p_hi = k_lo + arb(3) / 2     # y^p decreasing in p for 0 <= y <= 1
        self.p_lo = k_hi + arb(3) / 2

    def upper(self, y):                   # y: exact upper bound of the true y, y <= 1
        return ZERO if not (y > 0) else hi(self.c_hi * y ** self.p_hi)

    def lower(self, y):                   # y: exact lower bound of the true y
        return ZERO if not (y > 0) else lo(self.c_lo * y ** self.p_lo)


def integrate(rho, r_end, n):
    """Two-sided Euler on r_j = j * r_end / n. Returns grid data and bounds on |W|, I."""
    dr = r_end / n
    r = [dr * j for j in range(n + 1)]
    yL, yH, mL, mH = [arb(1)], [arb(1)], [ZERO], [ZERO]
    # first cell [0, r_1]: m(s) <= (4pi/3) rho(1) s^3, and m(s) >= (4pi/3) rho(y(r_1)) s^3
    r1 = r[1]
    mH1 = hi(FOURPI / 3 * rho.upper(arb(1)) * r1 ** 3)
    yL1 = lo(1 - FOURPI / 6 * rho.upper(arb(1)) * r1 ** 2)
    mL1 = lo(FOURPI / 3 * rho.lower(yL1) * r1 ** 3)
    yH1 = hi(1 - FOURPI / 6 * rho.lower(yL1) * r1 ** 2)
    yL.append(yL1), yH.append(yH1), mL.append(mL1), mH.append(mH1)
    W_hi = hi(FOURPI * mH1 * rho.upper(arb(1)) * r1 ** 2 / 2)
    I_lo = lo(FOURPI * rho.lower(yL1) * r1 ** 5 / 5)
    for j in range(1, n):
        a, b = r[j], r[j + 1]
        c = 1 / a - 1 / b
        vol = (b ** 3 - a ** 3) / 3
        rho_up = rho.upper(yH[j])                       # rho(y(s)) <= rho(y(a)) on [a, b]
        mH_next = hi(mH[j] + FOURPI * rho_up * vol)
        yL_next = lo(yL[j] - mH_next * c)               # m(s) <= m(b) <= mH_next
        yH_next = hi(yH[j] - mL[j] * c)                 # m(s) >= m(a) >= mL[j]
        rho_dn = rho.lower(yL_next)                     # rho(y(s)) >= rho(y(b)) on [a, b]
        mL_next = lo(mL[j] + FOURPI * rho_dn * vol)
        if not (yL_next <= yH_next and mL_next <= mH_next):
            raise ArithmeticError("enclosure inverted: lower bound above upper bound")
        yL.append(yL_next), yH.append(yH_next), mL.append(mL_next), mH.append(mH_next)
        W_hi = hi(W_hi + FOURPI * mH_next * rho_up * (b ** 2 - a ** 2) / 2)
        I_lo = lo(I_lo + FOURPI * rho_dn * (b ** 5 - a ** 5) / 5)
    return r, yL, yH, mL, mH, W_hi, I_lo


class PeriodBound:
    def __init__(self, rho, r, yL, yH, mL):
        n = len(r) - 1
        self.n = n
        self.t = [x * x for x in r]                     # s-grid, t_j = r_j^2
        # q_lo[j] <= q(t_j), j >= 1; q non-increasing, so q >= q_lo[j+1] on [t_j, t_{j+1}]
        self.q_lo = [None] + [lo((FOURPI * rho.lower(yL[j]) + mL[j] / r[j] ** 3) / 4) for j in range(1, n + 1)]
        self.P0, self.P1 = [ZERO], [ZERO]               # prefix integrals of the step minorant
        for j in range(n):
            qj = self.q_lo[j + 1]
            self.P0.append(self.P0[-1] + qj * (self.t[j + 1] - self.t[j]))
            self.P1.append(self.P1[-1] + qj * (self.t[j + 1] ** 2 - self.t[j] ** 2) / 2)
        self.F_lo = [2 * self.t[j] * yL[j] for j in range(n + 1)]
        self.F_hi = [2 * self.t[j] * yH[j] for j in range(n + 1)]

    def H_lower(self, ia, js, ib):
        """Lower bound of the hat average of q with nodes t[ia] <= t[js] <= t[ib], ia < ib."""
        a, s, b = self.t[ia], self.t[js], self.t[ib]
        left = (self.P1[js] - self.P1[ia]) - a * (self.P0[js] - self.P0[ia])      # int_a^s (t-a) q
        right = b * (self.P0[ib] - self.P0[js]) - (self.P1[ib] - self.P1[js])     # int_s^b (b-t) q
        if js == ia:
            return 2 * right / (b - a) ** 2
        if js == ib:
            return 2 * left / (b - a) ** 2
        return 2 * (left / (s - a) + right / (b - s)) / (b - a)

    def Ttilde_upper(self, ia, ib, nodes=300):
        """Upper bound of Ttilde(t[ia], t[ib]): sum over cells of dphi / sqrt(H at right node)."""
        a, b = self.t[ia], self.t[ib]
        idx = sorted({ia, ib} | {ia + round((ib - ia) * j / nodes) for j in range(1, nodes)})
        total, phi_prev = ZERO, ZERO
        for js in idx[1:]:
            phi = PI if js == ib else (1 - 2 * (self.t[js] - a) / (b - a)).acos()
            H = self.H_lower(ia, js, ib)
            if not (H > 0):
                raise ArithmeticError("H lower bound not positive")
            total += (phi - phi_prev) / H.sqrt()
            phi_prev = phi
        return hi(total)

    def sup_bound(self, cells=400):
        """Upper bound for sup over all pairs a < b with F(a) = F(b), F(s) = 2 s y(sqrt s)."""
        n = self.n
        stride = max(1, n // cells)
        J = n
        if not (self.F_hi[n] < 0):
            raise ArithmeticError("grid does not pass the surface: y_hi(r_end) >= 0")
        best, where = ZERO, None

        def b_index(i, start):
            """Leftmost J in the block ending at `start` with J > i and F_hi[J] <= F_lo[i], or None.
            Any such J has t[J] >= b(t[i]) by concavity of F (PROOFS.md, Lemma 8(i))."""
            if not (start > i and self.F_hi[start] <= self.F_lo[i]):
                return None
            J = start
            while J - 1 > i and self.F_hi[J - 1] <= self.F_lo[i]:
                J -= 1
            return J

        i, J = 0, b_index(0, n)                          # F_lo[0] = 0 and F_hi[n] < 0
        while True:
            # invariant: all pairs with a <= t[i] are bounded by `best`; t[J] >= b(t[i])
            tail = hi(PI / self.q_lo[J].sqrt())          # all pairs with a >= t[i]: T <= pi/sqrt(q(b))
            if not tail.is_finite():
                raise ArithmeticError("tail bound is not finite")
            if tail <= best:
                return best, where
            step, nxt = stride, None
            while step >= 1:                             # largest admissible step to the next a-node
                J_next = b_index(i + step, J) if i + step < J else None
                if J_next is not None:
                    nxt = (i + step, J_next)
                    break
                step //= 2
            if nxt is None:
                return tail, ("tail", i, J)
            cell = self.Ttilde_upper(nxt[0], J)          # pairs with a in [t_i, t_next]: b <= t[J]
            if not cell.is_finite():
                raise ArithmeticError("cell bound is not finite")
            if cell > best:
                best, where = cell, ("cell", i, J)
            i, J = nxt


def certify(k_lo_s, k_hi_s, r_end_s, n, cells=400):
    t0 = time.time()
    if not (Fraction(0) <= Fraction(k_lo_s) <= Fraction(k_hi_s) < Fraction(7, 2)):
        raise ValueError("need 0 <= k_lo <= k_hi < 7/2")
    if not (Fraction(r_end_s) > 0 and n >= 2):
        raise ValueError("need r_end > 0 and n >= 2")
    k_lo, k_hi = exact(k_lo_s), exact(k_hi_s)
    rho = Rho(k_lo, k_hi)
    r, yL, yH, mL, mH, W_hi, I_lo = integrate(rho, exact(r_end_s), n)
    if not (yH[n] < 0):
        raise ArithmeticError("grid does not pass the surface: y_hi(r_end) >= 0")
    surf_lo = max(j for j in range(n + 1) if yL[j] > 0)
    surf_hi = min(j for j in range(n + 1) if yH[j] < 0)
    pb = PeriodBound(rho, r, yL, yH, mL)
    B, where = pb.sup_bound(cells)
    ratio = hi(W_hi / I_lo)
    lhs = hi(B * B * ratio)
    rhs = lo(4 * PI * PI)
    ok = bool(lhs < rhs)
    # Reported floats are rounded outward (upper bounds up, lower bounds down); `certified` is
    # decided in Arb above and does not depend on them. margin_T_percent is informational.
    return dict(k_lo=k_lo_s, k_hi=k_hi_s, r_end=r_end_s, n=n, cells=cells, prec=ctx.prec,
                python_flint=flint.__version__,
                R_in=[f_dn(r[surf_lo]), f_up(r[surf_hi])],
                M_in=[f_dn(mL[n]), f_up(mH[n])],
                supT_upper=f_up(B), supT_where=list(where),
                W_over_I_upper=f_up(ratio), lhs_B2_W_over_I=f_up(lhs), rhs_4pi2=f_dn(rhs),
                certified=ok, margin_T_percent=100 * (float((rhs / ratio).sqrt()) / float(B) - 1),
                seconds=round(time.time() - t0, 1))


if __name__ == "__main__":
    k_lo_s, k_hi_s, r_end_s, n = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4])
    print(json.dumps(certify(k_lo_s, k_hi_s, r_end_s, n)))
