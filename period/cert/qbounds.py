"""Cancellation-free cell bounds for q, q' = dq/ds and q'' = d^2q/ds^2 on the s-cells [t_j, t_{j+1}] = [r_j^2, r_{j+1}^2]
of a steady-state enclosure (cert3/steady.solve), for an isotropic model with rho in C^2 on the support.

Identities (period/PROOFS.md, Lemma A6 and Lemma A8), with rho_0(s) = rho(y(sqrt s)), Delta = m/r^3 - (4pi/3) rho_0 >= 0:
    rho_0'(s)  = -rho'(y) m / (2 r^3)                                   <= 0
    rho_0''(s) = rho''(y) (m/(2 r^3))^2 + rho'(y) 3 Delta / (4 r^2)     >= 0
    q(s) = pi [rho_0(s) + int_0^1 rho_0(s t^2) t^2 dt],  so
    q^(j)(s) = pi [rho_0^(j)(s) + I_j(s)],   I_j(s) = int_0^1 rho_0^(j)(s t^2) t^(2j+2) dt = (2 s^(j+3/2))^(-1) int_0^s rho_0^(j)(v) v^(j+1/2) dv.
Bounds per cell: y in [yL_{j+1}, yH_j], m in [mL_j, mH_{j+1}], r in [r_j, r_{j+1}], r^3 Delta in [D_j, D_{j+1}] (increasing),
rho^(i) non-decreasing in y; also the global upper bounds m/r^3 <= (4pi/3) rho(kappa), Delta/r^2 <= (16 pi^2/45) rho'(kappa) rho(kappa)
and the pointwise lower bounds m/r^3 >= (4pi/3) rho_0(r), Delta/r^2 >= (16 pi^2/45) rho'(y(r)) rho(y(r)) (from m(u) >= (4pi/3) rho_0(r) u^3
and rho'(y(u)) >= rho'(y(r)) for u <= r).
The integrals I_j are bounded by prefix sums of the cell bounds of rho_0^(j) (constant sign) times exact integrals of v^(j+1/2);
for s in a cell the prefix up to the cell's right end (upper) or left end (lower) is used, and s^(-(j+3/2)) at the other end.
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "cert3"))
from flint import arb  # noqa: E402
from steady import rho_bounds, drho_bounds, lo, hi, PI, FOURPI, ZERO  # noqa: E402


def d2rho_bounds(model, y):
    """rho'' = 4 pi W_{-1,0}(y) (non-decreasing); zero for y <= 0."""
    if not (y > 0):
        return ZERO, ZERO
    l, h = model.W(-1, 0, y)
    return lo(FOURPI * l), hi(FOURPI * h)


class QBounds:
    def __init__(self, model, r, yL, yH, mL, mH):
        n = len(r) - 1
        self.n, self.r = n, r
        self.t = [x * x for x in r]
        t = self.t
        # r^3 Delta at the nodes (lower and upper sums of the positive integrand (4pi/3) u rho'(y) m)
        D_lo, D_hi = [ZERO], [ZERO]
        for j in range(n):
            w = (r[j + 1] ** 2 - r[j] ** 2) / 2
            D_lo.append(lo(D_lo[-1] + FOURPI / 3 * drho_bounds(model, yL[j + 1])[0] * mL[j] * w))
            D_hi.append(hi(D_hi[-1] + FOURPI / 3 * drho_bounds(model, yH[j])[1] * mH[j + 1] * w))
        rho_c = rho_bounds(model, yH[0])[1]
        d1_c = drho_bounds(model, yH[0])[1]
        d2_c = d2rho_bounds(model, yH[0])[1]
        mr3_glob = FOURPI / 3 * rho_c                       # m/r^3 <= (4pi/3) rho(kappa)
        Dr2_glob = 16 * PI * PI / 45 * d1_c * rho_c          # Delta/r^2 <= (16pi^2/45) rho'(kappa) rho(kappa)
        # cell bounds of rho_0, rho_0' (as |rho_0'| >= 0) and rho_0''
        R0L, R0H, R1L, R1H, R2L, R2H = [], [], [], [], [], []
        for j in range(n):
            r0, r1 = r[j], r[j + 1]
            yl, yh = yL[j + 1], yH[j]
            pl, ph = rho_bounds(model, yl)[0], rho_bounds(model, yh)[1]
            p1l, p1h = drho_bounds(model, yl)[0], drho_bounds(model, yh)[1]
            p2l, p2h = d2rho_bounds(model, yl)[0], d2rho_bounds(model, yh)[1]
            # pointwise lower bounds valid on every cell (rho_0 non-increasing, rho' non-decreasing in y):
            #   m/r^3 >= (4pi/3) rho_0(r),   Delta/r^2 >= (16 pi^2/45) rho'(y(r)) rho(y(r))
            mr3_pt = lo(FOURPI / 3 * pl)
            Dr2_pt = lo(16 * PI * PI / 45 * p1l * pl)
            if j == 0:
                mr3_l, mr3_h = mr3_pt, mr3_glob
                Dr2_l, Dr2_h = Dr2_pt, Dr2_glob
            else:
                # m/r^3 = 4 pi int_0^1 rho_0(r u) u^2 du is non-increasing in r: node values at the cell ends
                mr3_l, mr3_h = lo(mL[j + 1] / r1 ** 3), hi(mH[j] / r0 ** 3)
                mr3_l = mr3_l if mr3_l > mr3_pt else mr3_pt
                mr3_h = mr3_h if mr3_h < mr3_glob else mr3_glob
                Dr2_l, Dr2_h = lo(D_lo[j] / r1 ** 5), hi(D_hi[j + 1] / r0 ** 5)
                Dr2_l = Dr2_l if Dr2_l > Dr2_pt else Dr2_pt
                Dr2_h = Dr2_h if Dr2_h < Dr2_glob else Dr2_glob
            R0L.append(pl); R0H.append(ph)
            R1L.append(lo(p1l * mr3_l / 2)); R1H.append(hi(p1h * mr3_h / 2))
            R2L.append(lo(p2l * (mr3_l / 2) ** 2 + p1l * 3 * Dr2_l / 4))
            R2H.append(hi(p2h * (mr3_h / 2) ** 2 + p1h * 3 * Dr2_h / 4))
        self.cells = (R0L, R0H, R1L, R1H, R2L, R2H)
        # prefix sums of int rho_0^(j)(v) v^(j+1/2) dv with cell bounds (j = 0, 1, 2)
        def prefix(L, H, j):
            pl, ph = [ZERO], [ZERO]
            e = arb(j) + arb(3) / 2
            for i in range(n):
                w = (t[i + 1] ** e - t[i] ** e) / e if i > 0 else t[1] ** e / e
                pl.append(lo(pl[-1] + L[i] * w)); ph.append(hi(ph[-1] + H[i] * w))
            return pl, ph
        self.pre = [prefix(R0L, R0H, 0), prefix(R1L, R1H, 1), prefix(R2L, R2H, 2)]
        # running min of lower and max of upper cell bounds (cells 0..i)
        runmin, runmax = [], []
        for L, H in ((R0L, R0H), (R1L, R1H), (R2L, R2H)):
            mn, mx, a_, b_ = [], [], L[0], H[0]
            for i in range(n):
                a_ = L[i] if L[i] < a_ else a_
                b_ = H[i] if H[i] > b_ else b_
                mn.append(arb(lo(a_))); mx.append(arb(hi(b_)))
            runmin.append(mn); runmax.append(mx)
        # cell bounds of q, |q'|, q''
        self.qL, self.qH, self.q1L, self.q1H, self.q2L, self.q2H = [], [], [], [], [], []
        for i in range(n):
            out = []
            for jj, (L, H) in enumerate(((R0L, R0H), (R1L, R1H), (R2L, R2H))):
                pl, ph = self.pre[jj]
                e = arb(jj) + arb(3) / 2
                # I_j(s) for s in [t_i, t_{i+1}]: (2 s^e)^(-1) int_0^s; int_0^s in [pl_i, ph_{i+1}] (integrand >= 0)
                # (i) I_j(s) = int_0^1 rho_0^(j)(s t^2) t^(2j+2) dt with s t^2 in [0, t_{i+1}]: running min/max of the cell
                #     bounds over cells 0..i, divided by 2j+3;  (ii) the prefix-integral form.  Intersect.
                Il, Ih = runmin[jj][i] / (2 * jj + 3), runmax[jj][i] / (2 * jj + 3)
                if i > 0:
                    Il2 = pl[i] / (2 * self.t[i + 1] ** e)
                    Ih2 = ph[i + 1] / (2 * self.t[i] ** e)
                    Il = Il if Il > Il2 else Il2
                    Ih = Ih if Ih < Ih2 else Ih2
                    # (iii) j = 0, 1: rho_0 and |rho_0'| are non-increasing in s, hence so is I_j(s); on the cell
                    #       I_j lies between its node values, I_j(t) = (2 t^e)^(-1) int_0^t, enclosed by the prefixes
                    if jj < 2:
                        Il3 = pl[i + 1] / (2 * self.t[i + 1] ** e)
                        Ih3 = ph[i] / (2 * self.t[i] ** e)
                        Il = Il if Il > Il3 else Il3
                        Ih = Ih if Ih < Ih3 else Ih3
                out.append((lo(PI * (L[i] + Il)), hi(PI * (H[i] + Ih))))
            (a0, b0), (a1, b1), (a2, b2) = out
            self.qL.append(a0); self.qH.append(b0)
            self.q1L.append(a1); self.q1H.append(b1)       # bounds of |q'| (q' <= 0)
            self.q2L.append(a2); self.q2H.append(b2)
