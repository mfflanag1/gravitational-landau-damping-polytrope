"""Second-order two-sided enclosure of an isotropic steady state (PROOFS2.md, Section 3).

Models provide W(N, c, y) -> (lower, upper) for exact 0 < y <= kappa, where
    W_{N,c}(y) = int_0^y (2(y-e))^(N+1/2) |phi'|(e) e^c de      (N >= -1 allowed when the integral converges)
is non-decreasing in y.  Then rho = (4 pi/3) W_{1,0},  rho' = 4 pi W_{0,0}  (both non-decreasing in y).
"""
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "cert"))
from flint import arb  # noqa: E402
from certify import lo, hi, PI, FOURPI, ZERO  # noqa: E402  (sets ctx.prec = 160)

HALF = arb(1) / 2


class Polytrope:
    """f0 = (E0 - E)_+^k, kappa = 1, uniformly for k in [k_lo, k_hi] (exact balls), k_lo > 0."""

    def __init__(self, k_lo, k_hi):
        # the caller validates 0 < k_lo <= k_hi on exact rationals (certify3.run)
        self.K = k_lo.union(k_hi)
        self.kappa = arb(1)
        self._coef, self._y, self._yk = {}, None, None

    def coef(self, N, c):
        """k 2^(N+1/2) B(N+3/2, k+c) as a ball over k in K."""
        if (N, c) not in self._coef:
            K = self.K
            g = (K + 1).gamma() if c == 0 else K * (K + c).gamma()
            self._coef[(N, c)] = arb(2) ** (N + HALF) * (N + 3 * HALF).gamma() * g / (K + c + N + 3 * HALF).gamma()
        return self._coef[(N, c)]

    def W(self, N, c, y):
        if not (y > 0):
            return ZERO, ZERO
        if self._y is None or not (self._y == y):
            self._y, self._yk = y, y ** (self.K + HALF)
        v = self.coef(N, c) * self._yk * y ** (c + N)
        return lo(v), hi(v)


class King:
    """f0 = (exp(E0 - E) - 1)_+ with E0 - U0(0) = kappa in [kappa_lo, kappa_hi]; |phi'|(e) = exp(e)."""

    def __init__(self, kappa_lo, kappa_hi):
        # the caller validates 0 < kappa_lo <= kappa_hi on exact rationals (certify3.run)
        self.kappa_lo, self.kappa = kappa_lo, kappa_hi
        self._coef = {}

    def coef(self, N, c):
        if (N, c) not in self._coef:
            self._coef[(N, c)] = arb(2) ** (N + HALF) * (N + 3 * HALF).gamma() * arb(c + 1).gamma() / (N + c + 5 * HALF).gamma()
        return self._coef[(N, c)]

    def W(self, N, c, y):
        if not (y > 0):
            return ZERO, ZERO
        v = self.coef(N, c) * y ** (N + c + 3 * HALF) * y.hypgeom_1f1(arb(c + 1), N + c + 5 * HALF)
        return lo(v), hi(v)


class KingScaled:
    """King model with parameter kappa in [kappa_lo, kappa_hi], kappa_lo >= 0, in the rescaled variables of
    PROOFS2.md Section 5: Y(0) = 1 and |phi'|(e) = exp(kappa e), so that
        W_{N,c}(Y) = 2^(N+1/2) B(N+3/2, c+1) Y^(N+c+3/2) 1F1(c+1; N+c+5/2; kappa Y),
    which is non-decreasing in kappa (positive power series).  kappa = 0 is the polytrope k = 1."""

    def __init__(self, kappa_lo, kappa_hi):
        # the caller validates 0 <= kappa_lo <= kappa_hi on exact rationals (certify3.run)
        self.k_lo, self.k_hi = kappa_lo, kappa_hi
        self.kappa = arb(1)
        self._coef = {}

    coef = King.coef

    def W(self, N, c, y):
        if not (y > 0):
            return ZERO, ZERO
        base = self.coef(N, c) * y ** (N + c + 3 * HALF)
        a, b = arb(c + 1), N + c + 5 * HALF
        return lo(base * (self.k_lo * y).hypgeom_1f1(a, b)), hi(base * (self.k_hi * y).hypgeom_1f1(a, b))


def rho_bounds(model, y):
    l, h = model.W(1, 0, y)
    return lo(FOURPI / 3 * l), hi(FOURPI / 3 * h)


def drho_bounds(model, y):
    l, h = model.W(0, 0, y)
    return lo(FOURPI * l), hi(FOURPI * h)


def solve(model, r_end, n):
    """Grid r_j = j r_end/n.  Returns r, yL, yH, mL, mH with yL_j <= y(r_j) <= yH_j, mL_j <= m(r_j) <= mH_j."""
    h = r_end / n
    r = [h * j for j in range(n + 1)]
    k_lo = getattr(model, "kappa_lo", model.kappa)
    yL, yH, mL, mH = [lo(k_lo)], [hi(model.kappa)], [ZERO], [ZERO]
    for j in range(n):
        r0, r1 = r[j], r[j + 1]
        d = r1 - r0
        V = (r1 ** 3 - r0 ** 3) / 3                               # int u^2
        W1 = (r1 ** 4 - r0 ** 4) / 4 - r0 * V                     # int u^2 (u - r0)
        V2 = (r0 * d * d / 2 + d ** 3 / 6) / r1                   # int u (1 - u/r1)
        W2 = (r0 * d ** 3 / 6 + d ** 4 / 12) / r1                 # int u (1 - u/r1)(u - r0)
        yl, yh, ml, mh = yL[j], yH[j], mL[j], mH[j]
        rl_yl, rh_yl = rho_bounds(model, yl)
        rl_yh, rh_yh = rho_bounds(model, yh)
        Mc = hi(mh + FOURPI * rh_yh * V)                          # >= m on the cell
        if j == 0:
            Ylo = lo(yl - 2 * PI / 3 * rh_yh * r1 * r1)
            mu_lo, mu_hi = ZERO, hi(FOURPI / 3 * rh_yh * r1)      # bounds for m(u)/u^2 on the cell
            c = None
        else:
            c = 1 / r0 - 1 / r1
            Ylo = lo(yl - Mc * c)
            mu_lo, mu_hi = lo(ml / (r1 * r1)), hi(Mc / (r0 * r0))
        dl, _ = drho_bounds(model, Ylo)
        _, dh = drho_bounds(model, yh)
        Dlo, Dhi = lo(-dh * mu_hi), hi(-dl * mu_lo)               # bounds for (rho o y)' on the cell
        mH_new = hi(mh + FOURPI * (rh_yh * V + Dhi * W1))
        mL_new = lo(ml + FOURPI * (rl_yl * V + Dlo * W1))
        if not (FOURPI * V2 * dh <= 1):
            raise ArithmeticError("monotonicity check failed")
        mc_lo = ZERO if j == 0 else ml * c
        mc_hi = ZERO if j == 0 else mh * c
        yH_new = hi(yh - FOURPI * V2 * rl_yh - mc_lo - FOURPI * Dlo * W2)
        yL_new = lo(yl - FOURPI * V2 * rh_yl - mc_hi - FOURPI * Dhi * W2)
        if mH_new > Mc:
            mH_new = Mc
        if mL_new < ml:
            mL_new = ml
        if yH_new > yh:
            yH_new = yh
        if yL_new < Ylo:
            yL_new = Ylo
        if not (yL_new <= yH_new and mL_new <= mH_new):
            raise ArithmeticError("enclosure inverted")
        yL.append(yL_new), yH.append(yH_new), mL.append(mL_new), mH.append(mH_new)
    return r, yL, yH, mL, mH
