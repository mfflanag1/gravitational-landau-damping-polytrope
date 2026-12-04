"""Exact (rational) algebra for polynomial trial functions, PROOFS2.md Section 2.

Trial function  g = |phi'(E)| p,  p = sum_i c_i (X/R0)^m (s/R0^2)^a (1 - s/R0^2)^a' e^c,
X = x.v, s = r^2, e = E0 - E, m odd.  With nu = r U0'(r) = m(r)/r:

    D s = 2X,   D X = |v|^2 - nu,   D e = 0.

Velocity moments at a point with y = E0 - U0(r) > 0  (n, j, c >= 0 integers):

    int |phi'(E)| X^(2n) |v|^(2j) e^c dv = r^(2n) * 4 pi/(2n+1) * W_{n+j,c}(y),
    W_{N,c}(y) = int_0^y (2(y - e))^(N+1/2) |phi'|(e) e^c de.

Result (hats: rational-coefficient radial integrals, dx = 4 pi r^2 dr):

    ||g||^2      = 16 pi^2 Nhat,   Nhat = int sum_G P_G(r) W_G(y) dr
    ||Dg||^2     = 16 pi^2 Khat,   Khat = int sum_G P_G(r) nu^gam W_G(y) dr
    <Bg, g>      = 4 pi ||j_g||^2 = 256 pi^4 Bhat,   Bhat = int sum_G P_G(r) W_G1(y) W_G2(y) dr
    <Ag, g>/||g||^2 = (Khat - 16 pi^2 Bhat) / Nhat.

Polynomials are dicts {power of r: Fraction}.
"""
from collections import defaultdict
from fractions import Fraction
from math import comb


def trial_poly(terms, R0):
    """terms: iterable of (coef, m, a, a2, c).  Returns {(m, a, c): Fraction} in unscaled X, s."""
    R0 = Fraction(R0)
    p = defaultdict(Fraction)
    for coef, m, a, a2, c in terms:
        if not all(type(t) is int for t in (m, a, a2, c)) or m % 2 != 1 or min(m, a, a2, c) < 0:
            raise ValueError("need integer exponents, m odd, all non-negative")
        for t in range(a2 + 1):
            p[(m, a + t, c)] += Fraction(coef) * comb(a2, t) * (-1) ** t / R0 ** (m + 2 * a + 2 * t)
    return {k: v for k, v in p.items() if v != 0}


def D(p):
    """Dp as {(mu, a, j, gam, c): Fraction}: monomials X^mu s^a |v|^(2j) nu^gam e^c."""
    out = defaultdict(Fraction)
    for (m, a, c), co in p.items():
        out[(m - 1, a, 1, 0, c)] += m * co
        out[(m - 1, a, 0, 1, c)] -= m * co
        if a:
            out[(m + 1, a - 1, 0, 0, c)] += 2 * a * co
    return {k: v for k, v in out.items() if v != 0}


def forms(p):
    """Groups for Nhat, Khat, Bhat.
    N: {(N, c): poly},  K: {(gam, N, c): poly},  B: {((N1, c1), (N2, c2)): poly}."""
    Nf, Kf, Bf = defaultdict(lambda: defaultdict(Fraction)), defaultdict(lambda: defaultdict(Fraction)), defaultdict(lambda: defaultdict(Fraction))
    items = list(p.items())
    for (m1, a1, c1), u in items:
        for (m2, a2, c2), v in items:
            n = (m1 + m2) // 2
            Nf[(n, c1 + c2)][2 + 2 * n + 2 * (a1 + a2)] += u * v / (2 * n + 1)
    dp = list(D(p).items())
    for (mu1, a1, j1, g1, c1), u in dp:
        for (mu2, a2, j2, g2, c2), v in dp:
            n = (mu1 + mu2) // 2
            Kf[(g1 + g2, n + j1 + j2, c1 + c2)][2 + 2 * n + 2 * (a1 + a2)] += u * v / (2 * n + 1)
    jh = [(((m + 1) // 2, c), 2 * a + m, co / (m + 2)) for (m, a, c), co in items]   # jhat = sum co r^pw W_key
    for k1, pw1, u in jh:
        for k2, pw2, v in jh:
            Bf[tuple(sorted((k1, k2)))][2 + pw1 + pw2] += u * v
    clean = lambda F: {G: {pw: co for pw, co in P.items() if co != 0} for G, P in F.items() if any(co != 0 for co in P.values())}
    return clean(Nf), clean(Kf), clean(Bf)
