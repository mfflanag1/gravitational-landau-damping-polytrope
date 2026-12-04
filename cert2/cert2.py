#!/usr/bin/env python3
"""
Independent second certificate for  B^2 * |W|/I < 4 pi^2  (isotropic polytrope, kappa = 1).

All rigorous arithmetic is Arb ball arithmetic (python-flint).  Floating point is used
only to choose the grid length, the phi-nodes and the covering cells; every such choice
is re-verified in Arb.  Every stored bound is an exact Arb number (zero radius) obtained
as .lower() / .upper() of a ball, so each stored bound is a true inequality.

Mathematical scheme (differs from PROOFS.md Section 6; proofs in the PROOFS block below):

 (S1) ODE enclosure: second-order two-sided scheme from the exact integral identities
        m(r1) = m(r0) + 4 pi [ rho(y(r0)) V  +  int u^2 (rho(y(u)) - rho(y(r0))) du ]
        y(r1) = y(r0) - m(r0) c - 4 pi [ rho(y(r0)) V2 + int w2(u)(rho(y(u)) - rho(y(r0))) du ]
      with w2(u) = u (1 - u/r1) >= 0, c = 1/r0 - 1/r1, and the mean-value remainder
        rho(y(u)) - rho(y(r0)) in (u - r0) [Dlo, Dhi],  Dlo <= (rho o y)' = -rho'(y) m/u^2 <= Dhi <= 0
      where Dlo, Dhi come from an a-priori (first-order, monotone) box on the cell.
      The map y0 -> y0 - 4 pi V2 rho(y0) is verified non-decreasing (4 pi V2 rho' <= 1),
      so the upper bound for y(r1) uses yH both in y0 and in rho(y0).
 (S2) |W| through the virial (pressure) identity |W| = 12 pi int_0^R r^2 P(y) dr,
      P(y) = int_0^y rho = c_k y^(k+5/2)/(k+5/2), again with a mean-value remainder.
      I = 4 pi int r^4 rho dr with a mean-value remainder.
 (S3) q-step minorant on the s = r^2 grid; hat averages by prefix sums; T~ by an upper
      Riemann sum in phi (Lemma 6(ii)).
 (S4) Covering of edge pairs by left-endpoint cells [t_i, t_i2] with a right-endpoint
      bound t_l certified by F^H(t_l) <= F^L(t_i) (Lemma 8(i)); cell bound
      min(T~(t_i2, t_l), pi/sqrt(q^L(t_l))); cells must reach t_e with F^L(t_p) > F^H(t_e)
      for some p < e, which certifies s* < t_e (concavity).
 (S5) k-intervals: rho_{k+} <= rho_k <= rho_{k-}, P likewise, on 0 <= y <= 1 (Lemma 10);
      rho'_k enclosed by evaluating with k as an Arb ball.

PROOFS (facts used: y non-increasing, y <= 1, m non-decreasing, y' = -m/r^2,
m' = 4 pi r^2 rho(y), rho_k and rho'_k non-decreasing in y, rho_k in C^1 since k+3/2 > 1).

 (S1) Fubini: int_{r0}^{r1} s^-2 int_{r0}^s G(u) du ds = int G(u)(1/u - 1/r1) du, which with
      G = 4 pi u^2 rho gives the y-identity; the m-identity is m' integrated.  On the cell,
      y(u) in [Ylo, Yhi] := [yL - Mc c, yH] with Mc := mH + (4pi/3) rho^H(yH)(r1^3 - r0^3) >= m(r1),
      and m(u)/u^2 in [mL/r1^2, Mc/r0^2]  (first cell: [0, (4pi/3) rho^H(1) r1], since
      m(u) <= (4pi/3) rho(1) u^3).  Hence (rho o y)' = -rho'(y) m/u^2 in [Dlo, Dhi] and
      rho(y(u)) - rho(y(r0)) = int_{r0}^u (rho o y)' in (u - r0)[Dlo, Dhi]; multiply by the
      non-negative weights u^2 and w2(u) and integrate.  For the y-bounds, g(y0) = y0 - 4 pi V2 rho_k(y0)
      is non-decreasing on [yL, yH] when 4 pi V2 rho'^H(yH) <= 1 (checked every step), so
      g(yL) <= g(y(r0)) <= g(yH); m(r0) enters with coefficient -c < 0.  Clamps used:
      y(r1) <= y(r0) <= yH, y(r1) >= Ylo, m(r1) >= m(r0) >= mL, m(r1) <= Mc.
 (S2) d/dr P(y(r)) = rho(y) y' = -rho m/r^2, so 4 pi int_0^R r^3 (P o y)' dr = -4 pi int r m rho dr = -|W|;
      integrating by parts with P(y(R)) = 0 gives |W| = 12 pi int_0^R r^2 P(y) dr.  On a cell
      (P o y)' in [Elo, Ehi] with Elo = -rho^H(Yhi) Mc/r0^2, Ehi = -rho^L(Ylo) mL/r1^2 (= 0 if Ylo <= 0).
      Lower bounds also use the monotone bound P(y(u)) >= P(y(r1)); the max of two valid bounds is taken.
      Sums run over all cells up to the first node r_q with yH <= 0, so R <= r_q.
 (S3) q(t) >= q(t_{m+1}) >= qL[m+1] on [t_m, t_{m+1}];  qL_j = max((4pi rho^L(yL_j) + mL_j/r_j^3)/4,
      (4pi/3) rho^L(yL_j)) since m/r^3 >= (4pi/3) rho(r).  H_{a,b}(s) >= hat average of the step
      minorant (kernel >= 0).  H non-increasing in s (Lemma 6(ii)) gives the upper Riemann sum.
 (S4) If t_i < s* (else the cell holds no left endpoint): beta(a) <= beta(t_i) <= t_l for a in
      [t_i, t_i2], so T~(a, beta(a)) <= T~(t_i2, t_l) (monotone in b, then in a; needs t_i2 < t_l)
      and <= pi/sqrt(q(t_l)) (Lemma 6(iv)).  Completeness: F concave with F(t_p) > F(t_e), p < e,
      forces s* < t_e, so cells covering [0, t_e] cover every left endpoint.
"""
import argparse, json, math, sys, time, bisect
from fractions import Fraction
from flint import arb, ctx, fmpq

ctx.prec = 128
PI = arb.pi()
ZERO = arb(0)
ONE = arb(1)


def lo(x):
    v = x.lower()
    assert v.is_finite(), x
    return v


def hi(x):
    v = x.upper()
    assert v.is_finite(), x
    return v


def fup(x):
    """float >= exact x (for reporting upper bounds)."""
    f = float(x.mid())
    while not (arb(f) >= x):
        f = math.nextafter(f, math.inf)
    return f


def fdn(x):
    """float <= exact x (for reporting lower bounds)."""
    f = float(x.mid())
    while not (arb(f) <= x):
        f = math.nextafter(f, -math.inf)
    return f


def amax(a, b):
    return a if a >= b else b   # both exact numbers: comparison is decided


def amin(a, b):
    return a if a <= b else b


class Rho:
    """Rigorous bounds on rho_k, P_k, rho'_k uniformly for k in [klo, khi], 0 <= y <= 1."""

    def __init__(self, klo, khi):
        self.klo = arb(fmpq(klo.numerator, klo.denominator))
        self.khi = arb(fmpq(khi.numerator, khi.denominator))
        self.K = self.klo.union(self.khi)
        self.point = (klo == khi)

        def c(k):
            # c_k = 4 pi sqrt2 B(3/2, k+1)
            return 4 * PI * arb(2).sqrt() * arb(1.5).gamma() * (k + 1).gamma() / (k + arb(2.5)).gamma()
        self.c_lo, self.c_hi, self.c_K = c(self.klo), c(self.khi), c(self.K)
        self.e_lo, self.e_hi = self.klo + arb(1.5), self.khi + arb(1.5)

    def rho(self, y):
        """(lower, upper) exact bounds of rho_k(y) over k; y exact, y <= 1."""
        if y <= 0:
            return ZERO, ZERO
        assert y <= 1
        # rho_k(y) non-increasing in k (Lemma 10): lower at khi, upper at klo
        return lo(self.c_hi * y ** self.e_hi), hi(self.c_lo * y ** self.e_lo)

    def P(self, y):
        if y <= 0:
            return ZERO, ZERO
        assert y <= 1
        e_lo, e_hi = self.e_lo + 1, self.e_hi + 1
        return lo(self.c_hi * y ** e_hi / e_hi), hi(self.c_lo * y ** e_lo / e_lo)

    def drho(self, y):
        """bounds of rho'_k(y) = c_k (k+3/2) y^(k+1/2), k ranging over the Arb ball K."""
        if y <= 0:
            return ZERO, ZERO
        assert y <= 1
        v = self.c_K * (self.K + arb(1.5)) * y ** (self.K + arb(0.5))
        return amax(lo(v), ZERO), hi(v)


# ---------------------------------------------------------------- float guidance
def float_radius(k):
    import numpy as np
    from scipy.integrate import solve_ivp
    from scipy.special import beta
    c = 4 * math.pi * math.sqrt(2) * beta(1.5, k + 1)
    r0 = 1e-6
    y0 = 1 - 2 * math.pi / 3 * c * r0 ** 2
    m0 = 4 * math.pi / 3 * c * r0 ** 3

    def f(r, z):
        return [-z[1] / r ** 2, 4 * math.pi * r ** 2 * c * max(z[0], 0) ** (k + 1.5)]
    ev = lambda r, z: z[0]
    ev.terminal = True
    sol = solve_ivp(f, [r0, 10], [y0, m0], events=ev, rtol=1e-12, atol=1e-14)
    return float(sol.t_events[0][0])


# ---------------------------------------------------------------- (S1)+(S2) ODE and functionals
def solve(rh, N, Rf, maxextra=None):
    h = arb(Rf * (1 + 4.0 / N) / N)           # exact dyadic step
    assert h.is_exact()
    yL, yH, mL, mH = [ONE], [ONE], [ZERO], [ZERO]
    Wup = ZERO; Wlo = ZERO; Ilo = ZERO; Iup = ZERO
    four_pi = 4 * PI
    j = 0
    rhoL1, rhoH1 = rh.rho(ONE)
    while True:
        r0 = h * j; r1 = h * (j + 1); d = h
        V = r0 * r0 * d + r0 * d * d + d ** 3 / 3            # int u^2
        W1 = r0 * r0 * d * d / 2 + 2 * r0 * d ** 3 / 3 + d ** 4 / 4   # int u^2 (u-r0)
        V2 = (r0 * d * d / 2 + d ** 3 / 6) / r1             # int u (1-u/r1)
        W2 = (r0 * d ** 3 / 6 + d ** 4 / 12) / r1           # int u (1-u/r1)(u-r0)
        V4 = (r1 ** 5 - r0 ** 5) / 5                        # int u^4
        W4 = (r1 ** 6 - r0 ** 6) / 6 - r0 * V4              # int u^4 (u-r0)
        yl, yh, ml, mh = yL[-1], yH[-1], mL[-1], mH[-1]
        rl_yl, rh_yl = rh.rho(yl)
        rl_yh, rh_yh = rh.rho(yh)
        # a-priori box on the cell (first-order, monotone)
        Mc = hi(mh + four_pi / 3 * rh_yh * (r1 ** 3 - r0 ** 3))
        if j == 0:
            Ylo = lo(ONE - 2 * PI / 3 * rh_yh * r1 * r1)
            mu_lo, mu_hi = ZERO, hi(four_pi / 3 * rh_yh * r1)          # bounds on m(u)/u^2
        else:
            c = d / (r0 * r1)
            Ylo = lo(yl - Mc * c)
            mu_lo, mu_hi = lo(ml / (r1 * r1)), hi(Mc / (r0 * r0))
        Yhi = yh
        dpl, _ = rh.drho(Ylo)
        _, dph = rh.drho(Yhi)
        rl_Ylo, _ = rh.rho(Ylo)
        _, rh_Yhi = rh.rho(Yhi)
        Dlo, Dhi = lo(-dph * mu_hi), hi(-dpl * mu_lo)      # (rho o y)'
        Elo, Ehi = lo(-rh_Yhi * mu_hi), hi(-rl_Ylo * mu_lo)  # (P o y)'
        assert Dhi <= 0 and Ehi <= 0
        # mass
        mH_new = amin(hi(mh + four_pi * (rh_yh * V + Dhi * W1)), Mc)
        mL_new = amax(lo(ml + four_pi * (rl_yl * V + Dlo * W1)), ml)
        # potential
        if j == 0:
            yH_new = hi(ONE - four_pi * (V2 * rl_yh + Dlo * W2))
            yL_new = lo(ONE - four_pi * (V2 * rh_yl + Dhi * W2))
        else:
            # monotonicity of y0 -> y0 - 4 pi V2 rho_k(y0) on [yl, yh]
            if not (four_pi * V2 * dph <= 1):
                raise RuntimeError("monotonicity check failed at step %d" % j)
            yH_new = hi(yh - four_pi * V2 * rl_yh - ml * c - four_pi * Dlo * W2)
            yL_new = lo(yl - four_pi * V2 * rh_yl - mh * c - four_pi * Dhi * W2)
        yH_new = amin(yH_new, yh)
        yL_new = amax(yL_new, Ylo)
        if not (yL_new <= yH_new and mL_new <= mH_new):
            raise RuntimeError("crossed bounds at step %d" % j)
        # functionals on the cell
        Pl_yl, _ = rh.P(yl); _, Ph_yh = rh.P(yh); Pl_ynew, _ = rh.P(yL_new)
        rl_ynew, _ = rh.rho(yL_new)
        _, rh_yHnew = rh.rho(yH_new)
        _, Ph_yHnew = rh.P(yH_new)
        Wup = Wup + hi(Ph_yh * V + Ehi * W1)
        Wlo = Wlo + amax(amax(lo(Pl_yl * V + Elo * W1), lo(Pl_ynew * V)), ZERO)
        Ilo = Ilo + amax(amax(lo(rl_yl * V4 + Dlo * W4), lo(rl_ynew * V4)), ZERO)
        Iup = Iup + hi(rh_yh * V4 + Dhi * W4)
        yL.append(yL_new); yH.append(yH_new); mL.append(mL_new); mH.append(mH_new)
        j += 1
        if yH_new <= 0:
            break
        if j > 3 * N:
            raise RuntimeError("no certified zero of y")
    q = j
    p = max(i for i in range(q + 1) if yL[i] > 0)
    assert all(yL[i] > 0 for i in range(p + 1))
    return dict(h=h, yL=yL, yH=yH, mL=mL, mH=mH, q=q, p=p,
                W_up=hi(12 * PI * Wup), W_lo=lo(12 * PI * Wlo),
                I_lo=lo(4 * PI * Ilo), I_up=hi(4 * PI * Iup))


# ---------------------------------------------------------------- (S3) q minorant, hat averages, T~
class Period:
    def __init__(self, sol, rh):
        h, q = sol["h"], sol["q"]
        self.n = q
        self.t = [(h * j) ** 2 for j in range(q + 1)]            # exact
        self.tf = [float(x.mid()) for x in self.t]
        yL, mL, yH = sol["yL"], sol["mL"], sol["yH"]
        qL = []
        for j in range(q + 1):
            rl, _ = rh.rho(yL[j])
            b1 = lo(4 * PI / 3 * rl)                              # m/r^3 >= (4pi/3) rho(r)
            if j == 0:
                qL.append(b1)                                     # q(0) = (4pi/3) rho(1)
            else:
                r = h * j
                qL.append(amax(lo((4 * PI * rl + mL[j] / r ** 3) / 4), b1))
        self.qL = qL
        # step minorant on [t_m, t_{m+1}] is qL[m+1]; prefix sums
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
        """rigorous lower bound (exact) of H_{t_i,t_l}(t_j), i <= j <= l, i < l."""
        t, S0, S1 = self.t, self.S0, self.S1
        a, s, b = t[i], t[j], t[l]
        val = ZERO
        if j > i:
            val = val + 2 * ((S1[j] - S1[i]) - a * (S0[j] - S0[i])) / ((s - a) * (b - a))
        if j < l:
            val = val + 2 * (b * (S0[l] - S0[j]) - (S1[l] - S1[j])) / ((b - s) * (b - a))
        return lo(val)

    def Tup(self, i, l, nphi):
        """rigorous upper bound of T~(t_i, t_l) by the upper Riemann sum in phi."""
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
            if j == l:
                phi = PI
            else:
                phi = (1 - 2 * (self.t[j] - a) / (b - a)).acos()
            H = self.HL(i, j, l)
            if not (H > 0):
                return None
            tot = tot + (phi - phi_prev) / H.sqrt()
            phi_prev = phi
        return hi(tot)

    # ------------------------------------------------------------ (S4) covering
    def beta_idx(self, i):
        """an index l > i with F^H(t_l) <= F^L(t_i) (certified), close to minimal."""
        FL_i = self.FL[i]
        lo_ = max(i + 1, self.jstar)
        hi_ = self.n
        if not (self.FH[hi_] <= FL_i):
            return None
        while hi_ - lo_ > 0:            # bisection on an (approximately) monotone predicate
            mid = (lo_ + hi_) // 2
            if self.FH[mid] <= FL_i:
                hi_ = mid
            else:
                lo_ = mid + 1
        l = hi_
        assert l > i and self.FH[l] <= FL_i
        return l

    def cell_bound(self, i, i2, nphi):
        l = self.beta_idx(i)
        if l is None:
            return None, None
        best = hi(PI / self.qL[l].sqrt())                     # Lemma 8(iii)
        if i2 < l:                                            # Lemma 8(ii), needs t_i2 < t_l
            T = self.Tup(i2, l, nphi)
            if T is not None:
                best = amin(best, T)
        return best, l

    def end_index(self):
        """e with F^L(t_p) > F^H(t_e) for p = jstar < e: then s* < t_e."""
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
        return B, cells, e, p


# ---------------------------------------------------------------- driver
def run(klo, khi, N, nphi, tol, kguide=None):
    t0 = time.time()
    rh = Rho(klo, khi)
    Rf = float_radius(float(kguide if kguide is not None else klo))
    sol = solve(rh, N, Rf)
    per = Period(sol, rh)
    B, cells, e, p = per.cover(nphi, tol)
    WI = hi(sol["W_up"] / sol["I_lo"])
    prod = B * B * WI
    fps = 4 * PI * PI
    certified = bool(prod < fps)
    h = sol["h"]
    R_lo, R_hi = h * sol["p"], h * sol["q"]
    M_lo, M_hi = sol["mL"][sol["p"]], sol["mH"][sol["q"]]
    out = dict(
        k_lo=str(klo), k_hi=str(khi), k_lo_float=float(klo), k_hi_float=float(khi),
        N=N, nphi=nphi, cover_tol=tol,
        supT_upper=fup(B),
        W_over_I_upper=fup(WI),
        product_upper=fup(hi(prod)), four_pi_sq=float(fps.mid()),
        margin_rel=float(((fps - hi(prod)) / fps).mid()),
        certified=certified,
        R_enclosure=[fdn(R_lo), fup(R_hi)],
        M_enclosure=[fdn(M_lo), fup(M_hi)],
        W_enclosure=[fdn(sol["W_lo"]), fup(sol["W_up"])],
        I_enclosure=[fdn(sol["I_lo"]), fup(sol["I_up"])],
        n_cells=len(cells), q_index=sol["q"], s_star_upper_node=e,
        runtime_s=round(time.time() - t0, 2),
    )
    if klo == khi:
        # sanity: Betti-Ritter |W| = 3 M^2 / ((5-n) R), n = k + 3/2 (not used for the certificate)
        kk = arb(fmpq(klo.numerator, klo.denominator))
        br_lo = lo(3 * M_lo ** 2 / ((arb(3.5) - kk) * R_hi))
        br_hi = hi(3 * M_hi ** 2 / ((arb(3.5) - kk) * R_lo))
        out["betti_ritter_W_enclosure"] = [fdn(br_lo), fup(br_hi)]
        out["betti_ritter_consistent"] = bool(br_lo <= sol["W_up"] and sol["W_lo"] <= br_hi)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--klo", required=True)
    ap.add_argument("--khi")
    ap.add_argument("--N", type=int, default=20000)
    ap.add_argument("--nphi", type=int, default=1500)
    ap.add_argument("--tol", type=float, default=2e-4)
    ap.add_argument("--out")
    a = ap.parse_args()
    klo = Fraction(a.klo); khi = Fraction(a.khi) if a.khi else klo
    res = run(klo, khi, a.N, a.nphi, a.tol)
    line = json.dumps(res)
    print(line)
    if a.out:
        with open(a.out, "a") as f:
            f.write(line + "\n")


if __name__ == "__main__":
    main()
