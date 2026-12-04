#!/usr/bin/env python3
"""
cert4: independent second implementation of the Phase 2 certificate (PROOFS2.md Section 6)

    B^2 (Khat^+ - 16 pi^2 Bhat^-) < 4 pi^2 Nhat^-,   Nhat^- > 0,   B >= sup T,

for a family of isotropic models with central value 1:
  * 'poly'  : omega(e) = k e^(k-1),  k in [k_lo, k_hi]   (we require 1/2 < k_lo, k_hi < 7/2)
  * 'kings' : omega(e) = exp(kappa e), kappa in [kappa_lo, kappa_hi], kappa_lo >= 0
              (rescaled King model of PROOFS2.md Section 5; kappa = 0 is poly k = 1).

All rigorous arithmetic is Arb ball arithmetic (python-flint).  All rational inputs are parsed
with fractions.Fraction and validated on Fractions.  Floating point is used only to pick
r_end, the phi-nodes of the period bound and the covering cells; every such choice is
re-verified in Arb.  Stored bounds are exact Arb numbers (zero radius) obtained as
.lower()/.upper() of balls, so that comparisons between them are decided.

---------------------------------------------------------------------------------------------
(M) Moment functions.  W_{N,c}(y) = int_0^y (2(y-e))^(N+1/2) omega(e) e^c de, N >= 0, and we
    also use N = -1 (exponent -1/2, integrable).  Closed forms (derived independently):
      poly : W_{N,c}(y) = k 2^(N+1/2) B(N+3/2, k+c) y^(k+c+N+1/2)            (e = y t)
      kings: W_{N,c}(y) = 2^(N+1/2) B(N+3/2, c+1) y^(N+c+3/2) 1F1(c+1; N+c+5/2; kappa y)
             (expand exp(kappa e) and use B(N+3/2,c+l+1) = B(N+3/2,c+1)(c+1)_l/(N+c+5/2)_l).
    W = 0 for y <= 0.  Facts used:
      (M1) W_{N,c} is non-decreasing in y for N >= 0 (integrand and domain grow); for N = -1 it
           is non-decreasing too: poly needs k + c >= 1/2 (true, k > 1/2), kings is y^(c+1/2)
           times a series with non-negative coefficients.
      (M2) W_{N,c}' = (2N+1) W_{N-1,c} for N >= 0, y > 0 (termwise from the closed forms; checked
           symbolically for N = 0 and numerically in sanity.py).  At y = 0, W_{N,c} with
           N >= 0 is C^1 (exponent k+c+N+1/2 > 1 for poly with k > 1/2, N+c+3/2 > 1 for kings),
           so t -> W_{N,c}(y(t)) is C^1 on [0, oo) with derivative (2N+1) W_{N-1,c}(y) y'.
      (M3) Uniformity over the family.  poly: W is evaluated with k as an Arb ball containing
           [k_lo, k_hi]; Arb's inclusion property gives an enclosure valid for every k.
           kings: W is non-decreasing in kappa for y >= 0 (power series in kappa y with
           non-negative coefficients), so lower bounds are taken at kappa_lo and upper at
           kappa_hi.  rho = (4 pi/3) W_{1,0}, rho' = 4 pi W_{0,0} (Lemma 14(ii)).

(S1) Steady state (y, m on the uniform grid r_j = j h, h dyadic): the second-order two-sided
    scheme of my Phase 1 code cert2 (identical in content to PROOFS2 Lemma 18; see the proof
    there and in cert2.py).  The monotonicity condition 4 pi V2 rho'^H(yH) <= 1 is checked at
    every step.  Requirement: yH(r_n) < 0, so R < r_end.

(S2) Radial integrals (DIFFERENT from PROOFS2 Lemma 19).  Each form is
         sum_G int_0^{r_end} P_G(r) f_G(r) dr,
    P_G an even polynomial with rational coefficients (exact algebra below), f_G =
    nu^gamma W_{N,c}(y) or W_{N,c}(y) W_{N',c'}(y); f_G = 0 beyond R, so the integral over
    [0, r_end] equals the integral over [0, R].  On a cell [r_j, r_{j+1}], f_G is continuous and
    differentiable on the open cell, so by the mean value theorem
         f(u) = f(r_j) + (u - r_j) phi(u),   phi(u) in { f'(xi) : xi in (r_j, u) } subset F'_j,
    where F'_j is an Arb ball enclosing f' on the cell (built from boxes for y, m/u^2, nu, nu'
    on the cell, below).  Writing F'_j = mid +/- rad,
         int P f = f(r_j) I0 + mid I1 + E,   |E| <= rad int |P| (u - r_j) <= rad S h^2 / 2,
    with I0 = int P, I1 = int P (u - r_j) (exact antiderivatives at exact nodes),
    S = sum_e |p_e| r_{j+1}^e >= sup_cell |P| (r >= 0).  f(r_j) is enclosed from the node bounds
    of y and m.  No sign of P has to be decided.  The scheme is second order (cell error
    O(h^3) from rad = O(h)), versus first order for Lemma 19.
    Cell boxes (u in the open cell, j >= 1; y non-increasing, m non-decreasing):
         y(u) in [yL_{j+1}, yH_j],  m(u) in [mL_j, mH_{j+1}],
         m/u^2 in [mL_j/r_{j+1}^2, mH_{j+1}/r_j^2],   nu = m/u in [mL_j/r_{j+1}, mH_{j+1}/r_j],
         nu' = m'/u - m/u^2 = 4 pi u rho(y) - m/u^2 in [4 pi r_j rho^L(yL_{j+1}) - mu^+,
                                                      4 pi r_{j+1} rho^H(yH_j) - mu^-],
         y' = -m/u^2.
    First cell: m(u) <= (4 pi/3) rho(1) u^3 gives m/u^2 in [0, (4pi/3) rho^H(1) r_1],
         nu in [0, (4pi/3) rho^H(1) r_1^2]; nu(0) = 0.
    Derivatives: (nu^g W_N)' = g nu^(g-1) nu' W_N + nu^g (2N+1) W_{N-1} y',
                 (W_A W_B)' = ((2N_A+1) W_{A-1} W_B + (2N_B+1) W_A W_{B-1}) y'.
    W(y(u)) on the cell is enclosed by [W^L(yL_{j+1}), W^H(yH_j)] by (M1).

(S3) Period: the Phase 1 covering (PROOFS Lemmas 5-8, 11, 12) exactly as in cert2.py (q-step
    minorant on the s = r^2 grid, hat averages by prefix sums, upper Riemann sum in phi), with
    rho^L, rho^H from (M3).  Lemmas 5-8, 12 need only that rho is non-decreasing in y.

(A) Algebra (exact, Fractions).  p = sum p_{m,a,c} X^m s^a e^c after binomial expansion of
    (1 - s/R0^2)^a2 and division by R0^(m+2a).  D s = 2X, D X = |v|^2 - nu, D e = 0, so
      Dp = sum p [ m X^(m-1) s^a e^c |v|^2 - m X^(m-1) s^a e^c nu + 2a X^(m+1) s^(a-1) e^c ].
    Velocity moments: int omega X^(2n) |v|^(2j) e^c dv = r^(2n) 4pi/(2n+1) W_{n+j,c}(y), odd
    powers of X give 0.  With dx = 4 pi r^2 dr:
      ||g||^2  = 16 pi^2 Nhat,  Nhat = int sum p p' r^(2+2n+2(a+a')) W_{n,c+c'} / (2n+1)
      ||Dg||^2 = 16 pi^2 Khat,  Khat = int sum d d' r^(2+2n+2(a+a')) nu^(g+g') W_{n+j+j',c+c'}/(2n+1)
      j_g = int (X/r) omega p dv = 4 pi jhat, jhat = sum p r^(m+2a) W_{(m+1)/2,c} / (m+2),
      4 pi int j_g^2 dx = 4 pi * 16 pi^2 * 4 pi int r^2 jhat^2 dr = 256 pi^4 Bhat.
    So <Ag,g>/||g||^2 = (Khat - 16 pi^2 Bhat)/Nhat, as in PROOFS2 Lemma 17.

Conclusion (PROOFS2 Section 6 / (F4)): if Nhat^- > 0 and B^2 (Khat^+ - 16pi^2 Bhat^-) <
4 pi^2 Nhat^-, then for every model of the family <Ag,g>/||g||^2 < 4 pi^2/B^2 <= Sigma (if the
numerator is negative the quotient is negative, hence also below Sigma).
"""
import argparse, json, math, sys, time, bisect
from fractions import Fraction
from math import comb
from flint import arb, arb_mat, ctx, fmpq

ctx.prec = 128
PI = arb.pi()
ZERO = arb(0)
ONE = arb(1)
FOUR_PI = 4 * PI


def A(q):
    q = Fraction(q)
    return arb(fmpq(q.numerator, q.denominator))


def lo(x):
    v = x.lower()
    if not (v.is_finite()):
        raise ValueError(x)
    return v


def hi(x):
    v = x.upper()
    if not (v.is_finite()):
        raise ValueError(x)
    return v


def fup(x):
    """float >= every point of the ball x (reporting only)"""
    f = float(hi(x).mid())
    while not (arb(f) >= x):
        f = math.nextafter(f, math.inf)
    return f


def fdn(x):
    """float <= every point of the ball x (reporting only)"""
    f = float(lo(x).mid())
    while not (arb(f) <= x):
        f = math.nextafter(f, -math.inf)
    return f


def amax(a, b):
    return a if a >= b else b


def amin(a, b):
    return a if a <= b else b


def ivl(a, b):
    """ball containing the real interval between the exact numbers a and b"""
    return arb(a).union(arb(b))


def pm(e):
    """ball [-e, e], e >= 0 exact"""
    return arb(-e).union(arb(e))


# ============================================================================ (M) model
class Model:
    def __init__(self, kind, plo, phi):
        plo, phi = Fraction(plo), Fraction(phi)
        if not (plo <= phi):
            raise ValueError("check failed: plo <= phi")
        if kind == "poly":
            if not (Fraction(1, 2) < plo and phi < Fraction(7, 2)):
                raise ValueError("check failed: Fraction(1, 2) < plo and phi < Fraction(7, 2)")
        elif kind == "kings":
            if not (plo >= 0):
                raise ValueError("check failed: plo >= 0")
        else:
            raise ValueError(kind)
        self.kind, self.plo, self.phi = kind, plo, phi
        self.Plo, self.Phi = A(plo), A(phi)
        self.P = self.Plo.union(self.Phi)        # ball containing [plo, phi]
        self._c = {}

    def _const(self, N, c):
        key = (N, c)
        if key not in self._c:
            h = arb(N) + arb(1) / 2               # N + 1/2
            if self.kind == "poly":
                K = self.P
                C = K * arb(2) ** h * (h + 1).gamma() * (K + c).gamma() / (K + c + h + 1).gamma()
                self._c[key] = (C, K + c + h)
            else:
                C = arb(2) ** h * (h + 1).gamma() * arb(c + 1).gamma() / (h + c + 2).gamma()
                self._c[key] = (C, h + c + 1)
        return self._c[key]

    def W(self, N, c, y):
        """exact (lower, upper) with lower <= W_{N,c}(y) <= upper for every model; y exact"""
        if not (N >= -1 and c >= 0):
            raise ValueError("check failed: N >= -1 and c >= 0")
        if not (y > 0):
            return ZERO, ZERO
        C, E = self._const(N, c)
        if self.kind == "poly":
            v = C * y ** E
            return amax(lo(v), ZERO), hi(v)
        base = C * y ** E
        a, b = arb(c + 1), arb(N) + arb(c) + arb(5) / 2
        vl = base * (self.Plo * y).hypgeom_1f1(a, b)
        vh = vl if self.plo == self.phi else base * (self.Phi * y).hypgeom_1f1(a, b)
        return amax(lo(vl), ZERO), hi(vh)

    def rho(self, y):
        l, h = self.W(1, 0, y)
        return lo(FOUR_PI / 3 * l), hi(FOUR_PI / 3 * h)

    def drho(self, y):
        l, h = self.W(0, 0, y)
        return lo(FOUR_PI * l), hi(FOUR_PI * h)

    # float guidance only
    def rho_float(self, y):
        from scipy.special import beta, hyp1f1
        if y <= 0:
            return 0.0
        if self.kind == "poly":
            k = float(self.plo)
            return 4 * math.pi / 3 * k * 2 ** 1.5 * beta(2.5, k) * y ** (k + 1.5)
        kap = float(self.plo)
        return 4 * math.pi / 3 * 2 ** 1.5 * 0.4 * y ** 2.5 * hyp1f1(1, 3.5, kap * y)


def float_radius(model):
    from scipy.integrate import solve_ivp
    r0 = 1e-6
    rc = model.rho_float(1.0)
    z0 = [1 - 2 * math.pi / 3 * rc * r0 ** 2, 4 * math.pi / 3 * rc * r0 ** 3]
    f = lambda r, z: [-z[1] / r ** 2, 4 * math.pi * r ** 2 * model.rho_float(z[0])]
    ev = lambda r, z: z[0]
    ev.terminal = True
    sol = solve_ivp(f, [r0, 20], z0, events=ev, rtol=1e-11, atol=1e-13)
    return float(sol.t_events[0][0])


# ============================================================================ (S1) steady state
def solve(model, n, h):
    yL, yH, mL, mH = [ONE], [ONE], [ZERO], [ZERO]
    for j in range(n):
        r0 = h * j; r1 = h * (j + 1); d = h
        V = r0 * r0 * d + r0 * d * d + d ** 3 / 3
        W1 = r0 * r0 * d * d / 2 + 2 * r0 * d ** 3 / 3 + d ** 4 / 4
        V2 = (r0 * d * d / 2 + d ** 3 / 6) / r1
        W2 = (r0 * d ** 3 / 6 + d ** 4 / 12) / r1
        yl, yh, ml, mh = yL[-1], yH[-1], mL[-1], mH[-1]
        rl_yl, rh_yl = model.rho(yl)
        rl_yh, rh_yh = model.rho(yh)
        Mc = hi(mh + FOUR_PI / 3 * rh_yh * (r1 ** 3 - r0 ** 3))
        if j == 0:
            Ylo = lo(ONE - 2 * PI / 3 * rh_yh * r1 * r1)
            mu_lo, mu_hi = ZERO, hi(FOUR_PI / 3 * rh_yh * r1)
        else:
            c = d / (r0 * r1)
            Ylo = lo(yl - Mc * c)
            mu_lo, mu_hi = lo(ml / (r1 * r1)), hi(Mc / (r0 * r0))
        dpl, _ = model.drho(Ylo)
        _, dph = model.drho(yh)
        Dlo, Dhi = lo(-dph * mu_hi), hi(-dpl * mu_lo)
        if not (Dhi <= 0):
            raise ValueError("check failed: Dhi <= 0")
        mH_new = amin(hi(mh + FOUR_PI * (rh_yh * V + Dhi * W1)), Mc)
        mL_new = amax(lo(ml + FOUR_PI * (rl_yl * V + Dlo * W1)), ml)
        if j == 0:
            yH_new = hi(ONE - FOUR_PI * (V2 * rl_yh + Dlo * W2))
            yL_new = lo(ONE - FOUR_PI * (V2 * rh_yl + Dhi * W2))
        else:
            if not (FOUR_PI * V2 * dph <= 1):
                raise RuntimeError("monotonicity check failed at step %d" % j)
            yH_new = hi(yh - FOUR_PI * V2 * rl_yh - ml * c - FOUR_PI * Dlo * W2)
            yL_new = lo(yl - FOUR_PI * V2 * rh_yl - mh * c - FOUR_PI * Dhi * W2)
        yH_new = amin(yH_new, yh)
        yL_new = amax(yL_new, Ylo)
        if not (yL_new <= yH_new and mL_new <= mH_new):
            raise RuntimeError("crossed bounds at step %d" % j)
        yL.append(yL_new); yH.append(yH_new); mL.append(mL_new); mH.append(mH_new)
    if not (yH[n] < 0):
        raise RuntimeError("grid does not pass the surface: yH(r_end) = %s" % yH[n])
    q = min(i for i in range(n + 1) if yH[i] <= 0)
    p = max(i for i in range(q) if yL[i] > 0)
    return dict(h=h, n=n, yL=yL, yH=yH, mL=mL, mH=mH, p=p, q=q)


# ============================================================================ (S3) period (cert2)
class Period:
    def __init__(self, sol, model):
        h, q = sol["h"], sol["n"]
        self.n = q
        self.t = [(h * j) ** 2 for j in range(q + 1)]
        self.tf = [float(x.mid()) for x in self.t]
        yL, mL, yH = sol["yL"], sol["mL"], sol["yH"]
        qL = []
        for j in range(q + 1):
            rl, _ = model.rho(yL[j])
            b1 = lo(FOUR_PI / 3 * rl)                 # m/r^3 >= (4pi/3) rho(r)
            if j == 0:
                qL.append(b1)
            else:
                r = h * j
                qL.append(amax(lo((FOUR_PI * rl + mL[j] / r ** 3) / 4), b1))
        self.qL = qL
        S0, S1 = [ZERO], [ZERO]
        for m in range(q):
            Q = qL[m + 1]
            S0.append(S0[-1] + Q * (self.t[m + 1] - self.t[m]))
            S1.append(S1[-1] + Q * (self.t[m + 1] ** 2 - self.t[m] ** 2) / 2)
        self.S0, self.S1 = S0, S1
        self.FL = [lo(2 * self.t[j] * yL[j]) for j in range(q + 1)]
        self.FH = [hi(2 * self.t[j] * yH[j]) for j in range(q + 1)]
        self.Ff = [float(((self.FL[j] + self.FH[j]) / 2).mid()) for j in range(q + 1)]
        self.jstar = max(range(q + 1), key=lambda j: self.Ff[j])

    def HL(self, i, j, l):
        t, S0, S1 = self.t, self.S0, self.S1
        a, s, b = t[i], t[j], t[l]
        val = ZERO
        if j > i:
            val = val + 2 * ((S1[j] - S1[i]) - a * (S0[j] - S0[i])) / ((s - a) * (b - a))
        if j < l:
            val = val + 2 * (b * (S0[l] - S0[j]) - (S1[l] - S1[j])) / ((b - s) * (b - a))
        return lo(val)

    def Tup(self, i, l, nphi):
        tf = self.tf
        af, bf = tf[i], tf[l]
        idx = []
        for m in range(1, nphi):
            s = af + (bf - af) * (1 - math.cos(math.pi * m / nphi)) / 2
            j = bisect.bisect_left(tf, s, i + 1, l)
            if i < j < l and (not idx or j > idx[-1]):
                idx.append(j)
        idx.append(l)
        a, b = self.t[i], self.t[l]
        tot = ZERO
        phi_prev = ZERO
        for j in idx:
            phi = PI if j == l else (1 - 2 * (self.t[j] - a) / (b - a)).acos()
            H = self.HL(i, j, l)
            if not (H > 0):
                return None
            tot = tot + (phi - phi_prev) / H.sqrt()
            phi_prev = phi
        return hi(tot)

    def beta_idx(self, i):
        FL_i = self.FL[i]
        lo_ = max(i + 1, self.jstar)
        hi_ = self.n
        if not (self.FH[hi_] <= FL_i):
            return None
        while hi_ - lo_ > 0:
            mid = (lo_ + hi_) // 2
            if self.FH[mid] <= FL_i:
                hi_ = mid
            else:
                lo_ = mid + 1
        l = hi_
        if not (l > i and self.FH[l] <= FL_i):
            raise ValueError("check failed: l > i and self.FH[l] <= FL_i")
        return l

    def cell_bound(self, i, i2, nphi):
        l = self.beta_idx(i)
        if l is None:
            return None, None
        best = hi(PI / self.qL[l].sqrt())
        if i2 < l:
            T = self.Tup(i2, l, nphi)
            if T is not None:
                best = amin(best, T)
        return best, l

    def end_index(self):
        p = self.jstar
        for e in range(p + 1, self.n + 1):
            if self.FL[p] > self.FH[e]:
                return e, p
        raise RuntimeError("cannot certify the circular-orbit radius")

    def cover(self, nphi, tol):
        e, p = self.end_index()
        cells = []
        B0, l0 = self.cell_bound(0, 1, nphi)
        cells.append((0, 1, l0, B0))
        target = hi(B0 * (1 + arb(tol)))
        i, step = 1, 1
        while i < e:
            i2 = min(i + step, e)
            U, l = self.cell_bound(i, i2, nphi)
            if U is not None and U <= target:
                cells.append((i, i2, l, U)); i = i2; step *= 2
            elif i2 - i > 1:
                step = max(1, (i2 - i) // 4)
            else:
                if U is None:
                    raise RuntimeError("cell %d has no certified bound" % i)
                cells.append((i, i2, l, U)); i = i2
        B = cells[0][3]
        for c in cells:
            B = amax(B, c[3])
        return B, cells


# ============================================================================ (A) exact algebra
def load_trial(path):
    d = json.load(open(path))
    R0 = Fraction(d["R0"])
    if not (R0 > 0):
        raise ValueError("check failed: R0 > 0")
    p = {}
    for coef, m, a, a2, c in d["terms"]:
        coef = Fraction(coef)
        if not (all(isinstance(x, int) and x >= 0 for x in (m, a, a2, c)) and m % 2 == 1):
            raise ValueError("check failed: all(isinstance(x, int) and x >= 0 for x in (m, a, a2, c)) and m % 2 == 1")
        for i in range(a2 + 1):
            key = (m, a + i, c)
            p[key] = p.get(key, Fraction(0)) + coef * comb(a2, i) * (-1) ** i / R0 ** (m + 2 * (a + i))
    p = {k: v for k, v in p.items() if v != 0}
    return d, p


def Dp_terms(p):
    """Dp = sum d X^mu s^a |v|^(2j) nu^g e^c : dict (mu, a, j, g, c) -> d"""
    out = {}
    def add(k, v):
        out[k] = out.get(k, Fraction(0)) + v
    for (m, a, c), P in p.items():
        add((m - 1, a, 1, 0, c), m * P)
        add((m - 1, a, 0, 1, c), -m * P)
        if a >= 1:
            add((m + 1, a - 1, 0, 0, c), 2 * a * P)
    return {k: v for k, v in out.items() if v != 0}


def addpoly(G, key, e, v):
    G.setdefault(key, {})
    G[key][e] = G[key].get(e, Fraction(0)) + v


def forms(p):
    """groups: Nhat {('W',N,c,0): poly}, Khat {('W',N,c,g): poly}, Bhat {('WW',A,B): poly}"""
    Ng, Kg, Bg = {}, {}, {}
    items = list(p.items())
    for (m, a, c), P in items:
        for (m2, a2, c2), P2 in items:
            n = (m + m2) // 2
            addpoly(Ng, ("W", n, c + c2, 0), 2 + 2 * n + 2 * (a + a2), P * P2 / (2 * n + 1))
    dt = list(Dp_terms(p).items())
    for (mu, a, j, g, c), d in dt:
        for (mu2, a2, j2, g2, c2), d2 in dt:
            n = (mu + mu2) // 2
            addpoly(Kg, ("W", n + j + j2, c + c2, g + g2), 2 + 2 * n + 2 * (a + a2), d * d2 / (2 * n + 1))
    jt = [(((m + 1) // 2, c), m + 2 * a, P / (m + 2)) for (m, a, c), P in items]
    for A1, e1, v1 in jt:
        for A2, e2, v2 in jt:
            key = ("WW",) + tuple(sorted([A1, A2]))
            addpoly(Bg, key, 2 + e1 + e2, v1 * v2)
    clean = lambda G: {k: {e: v for e, v in P.items() if v != 0} for k, P in G.items()}
    return clean(Ng), clean(Kg), clean(Bg)


# ============================================================================ (S2) radial integrals
class Radial:
    def __init__(self, model, sol):
        self.model, self.sol = model, sol
        h, n = sol["h"], sol["n"]
        self.h, self.n = h, n
        self.r = [h * j for j in range(n + 1)]
        yL, yH, mL, mH = sol["yL"], sol["yH"], sol["mL"], sol["mH"]
        _, rhoH1 = model.rho(ONE)
        self.box_mu, self.box_nu, self.box_dnu, self.node_nu = [], [], [], [ZERO]
        for j in range(n):
            r0, r1 = self.r[j], self.r[j + 1]
            if j == 0:
                mu_lo, mu_hi = ZERO, hi(FOUR_PI / 3 * rhoH1 * r1)
                nu = ivl(ZERO, hi(FOUR_PI / 3 * rhoH1 * r1 * r1))
            else:
                mu_lo, mu_hi = lo(mL[j] / (r1 * r1)), hi(mH[j + 1] / (r0 * r0))
                nu = ivl(lo(mL[j] / r1), hi(mH[j + 1] / r0))
            rl, _ = model.rho(yL[j + 1])
            _, rh = model.rho(yH[j])
            self.box_mu.append(ivl(mu_lo, mu_hi))
            self.box_nu.append(nu)
            self.box_dnu.append(ivl(lo(FOUR_PI * r0 * rl - mu_hi), hi(FOUR_PI * r1 * rh - mu_lo)))
            if j >= 1:
                self.node_nu.append(ivl(mL[j], mH[j]) / r0)
        self._W = {}

    def Warr(self, N, c):
        """(WL[j] = W^L(yL_j), WH[j] = W^H(yH_j)) for j = 0..n"""
        if (N, c) not in self._W:
            yL, yH = self.sol["yL"], self.sol["yH"]
            WL = [self.model.W(N, c, y)[0] for y in yL]
            WH = [self.model.W(N, c, y)[1] for y in yH]
            node = [ivl(WL[j], WH[j]) for j in range(self.n)]
            box = [ivl(WL[j + 1], WH[j]) for j in range(self.n)]
            self._W[(N, c)] = (node, box)
        return self._W[(N, c)]

    def node_W(self, N, c, j):
        return self.Warr(N, c)[0][j]

    def box_W(self, N, c, j):
        return self.Warr(N, c)[1][j]

    def f_arrays(self, key):
        """per cell: (F_j ball for f(r_j), F'_j ball for f' on the open cell)"""
        F, D = [], []
        if key[0] == "W":
            _, N, c, g = key
            for j in range(self.n):
                Wn = self.node_W(N, c, j)
                nu_n = self.node_nu[j]
                F.append(Wn if g == 0 else nu_n ** g * Wn)
                Wb = self.box_W(N, c, j)
                dW = (2 * N + 1) * self.box_W(N - 1, c, j) * (-self.box_mu[j])
                nu = self.box_nu[j]
                if g == 0:
                    D.append(dW)
                else:
                    D.append(g * nu ** (g - 1) * self.box_dnu[j] * Wb + nu ** g * dW)
        else:
            _, (N1, c1), (N2, c2) = key
            for j in range(self.n):
                F.append(self.node_W(N1, c1, j) * self.node_W(N2, c2, j))
                dy = -self.box_mu[j]
                d1 = (2 * N1 + 1) * self.box_W(N1 - 1, c1, j) * self.box_W(N2, c2, j)
                d2 = (2 * N2 + 1) * self.box_W(N1, c1, j) * self.box_W(N2 - 1, c2, j)
                D.append((d1 + d2) * dy)
        return F, D

    def integrate(self, groups):
        """ball enclosing sum_G int_0^{r_end} P_G f_G dr"""
        keys = list(groups)
        exps = sorted({e for P in groups.values() for e in P})
        E, G, n = len(exps), len(keys), self.n
        emax = exps[-1] + 2
        # cell matrices (exact nodes; balls only from rounding)
        D0 = arb_mat(n, E); D1 = arb_mat(n, E); SA = arb_mat(n, E)
        pw_prev = [ONE] + [ZERO] * emax           # powers of r_0 = 0
        for j in range(n):
            r0, r1 = self.r[j], self.r[j + 1]
            pw = [ONE]
            for _ in range(emax):
                pw.append(pw[-1] * r1)
            for i, e in enumerate(exps):
                i0 = (pw[e + 1] - pw_prev[e + 1]) / (e + 1)
                D0[j, i] = i0
                D1[j, i] = (pw[e + 2] - pw_prev[e + 2]) / (e + 2) - r0 * i0
                SA[j, i] = pw[e]
            pw_prev = pw
        C = arb_mat(E, G); Cabs = arb_mat(E, G)
        for g, k in enumerate(keys):
            for i, e in enumerate(exps):
                v = groups[k].get(e, Fraction(0))
                C[i, g] = A(v); Cabs[i, g] = A(abs(v))
        I0, I1, S = D0 * C, D1 * C, SA * Cabs
        half_h2 = self.h * self.h / 2
        total = ZERO
        for g, k in enumerate(keys):
            F, D = self.f_arrays(k)
            acc = ZERO
            for j in range(n):
                Dj = D[j]
                err = hi(Dj.rad() * S[j, g] * half_h2)
                acc = acc + F[j] * I0[j, g] + arb(Dj.mid()) * I1[j, g] + pm(err)
            total = total + acc
        return total


# ============================================================================ driver
def run(kind, plo, phi, trial_path, n, nphi=1500, tol=2e-4, r_end_factor=1.03):
    t0 = time.time()
    model = Model(kind, plo, phi)
    d, p = load_trial(trial_path)
    if not (d["model"] == kind):
        raise ValueError("trial file is for model %s" % d["model"])
    Rf = float_radius(model)
    hq = Fraction(round(Rf * r_end_factor / n * 2 ** 40), 2 ** 40)   # dyadic step
    h = A(hq)
    if not (h.is_exact()):
        raise ValueError("check failed: h.is_exact()")
    sol = solve(model, n, h)
    t1 = time.time()
    per = Period(sol, model)
    B, cells = per.cover(nphi, tol)
    t2 = time.time()
    Ng, Kg, Bg = forms(p)
    rad = Radial(model, sol)
    Nh, Kh, Bh = rad.integrate(Ng), rad.integrate(Kg), rad.integrate(Bg)
    t3 = time.time()
    N_lo, K_hi, B_lo = lo(Nh), hi(Kh), lo(Bh)
    S16 = 16 * PI * PI
    num_hi = hi(K_hi - S16 * B_lo)
    num_ball = Kh - S16 * Bh
    lam_ball = num_ball / Nh
    fps = 4 * PI * PI
    certified = bool(N_lo > 0 and B * B * num_hi < fps * N_lo)
    lam_hi = hi(num_hi / N_lo) if N_lo > 0 else None
    margin = None
    if lam_hi is not None and lam_hi > 0:
        margin = float((2 * PI / lam_hi.sqrt() / B - 1).mid())
    R_lo, R_hi = h * sol["p"], h * sol["q"]          # y(r_p) > 0 >= y(r_q)
    M_lo, M_hi = sol["mL"][sol["p"]], sol["mH"][sol["q"]]
    return dict(
        model=kind, p_lo=str(plo), p_hi=str(phi), trial=trial_path.split("/")[-1], n=n,
        r_end=float((h * n).mid()), yH_r_end=fup(sol["yH"][n]),
        certified=certified,
        rayleigh_enclosure=[fdn(lam_ball), fup(lam_ball)],
        rayleigh_upper=fup(lam_hi) if lam_hi is not None else None,
        Nhat=[fdn(Nh), fup(Nh)], Khat=[fdn(Kh), fup(Kh)], Bhat=[fdn(Bh), fup(Bh)],
        supT_upper=fup(B), margin=margin,
        lhs_upper=fup(B * B * num_hi), rhs_lower=fdn(fps * N_lo),
        R_enclosure=[fdn(R_lo), fup(R_hi)], M_enclosure=[fdn(M_lo), fup(M_hi)],
        n_groups=[len(Ng), len(Kg), len(Bg)], n_cover_cells=len(cells),
        time_ode=round(t1 - t0, 1), time_period=round(t2 - t1, 1), time_integrals=round(t3 - t2, 1),
    )


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--model", required=True, choices=["poly", "kings"])
    ap.add_argument("--lo", required=True)
    ap.add_argument("--hi")
    ap.add_argument("--trial", required=True)
    ap.add_argument("--n", type=int, default=20000)
    ap.add_argument("--nphi", type=int, default=1500)
    ap.add_argument("--out")
    a = ap.parse_args()
    plo = Fraction(a.lo); phi = Fraction(a.hi) if a.hi else plo
    res = run(a.model, plo, phi, a.trial, a.n, a.nphi)
    line = json.dumps(res)
    print(line, flush=True)
    if a.out:
        with open(a.out, "a") as f:
            f.write(line + "\n")


if __name__ == "__main__":
    main()
