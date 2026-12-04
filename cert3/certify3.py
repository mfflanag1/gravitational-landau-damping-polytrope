"""Phase 2 certificate: eigenvalue of A in the principal gap from a polynomial trial function.

Certifies   B^2 (Khat_hi - 16 pi^2 Bhat_lo) < 4 pi^2 Nhat_lo,   B >= sup_{D0} T,
where (Khat - 16 pi^2 Bhat)/Nhat is the Rayleigh quotient of the trial function (algebra.py) and
B is the Phase 1 bound for the period (cert/certify.py, valid for every isotropic steady state).

Radial integrals: each form is  int sum_G P_G(r) f_G(r) dr  with P_G a rational polynomial and
f_G = nu^gam * (product of one or two moment functions of y) >= 0.  On a grid cell, f_G lies between
its values at the tube bounds (y non-increasing, W non-decreasing in y, nu = m/r with m non-decreasing).
If P_G has one sign on the cell, int P_G f_G lies between f_lo int P_G and f_hi int P_G, and int P_G is
exact; otherwise |int P_G f_G| <= f_hi sup|P_G| (cell length).
"""
import hashlib
import json
import os
import sys
import time
from fractions import Fraction

import flint
from flint import arb

import algebra
from steady import solve, Polytrope, King, KingScaled, rho_bounds, lo, hi, PI, FOURPI, ZERO
from certify import exact, f_up, f_dn, PeriodBound


class _RhoLower:
    def __init__(self, model):
        self.model = model

    def lower(self, y):
        return rho_bounds(self.model, y)[0]


class Period(PeriodBound):
    def Ttilde_upper(self, ia, ib, nodes=1200):
        return super().Ttilde_upper(ia, ib, nodes)


def frac(x):
    return arb(x.numerator) / arb(x.denominator)


class Group:
    """P(r) = sum c_i r^(2i) (even powers only) with antiderivative r * sum c_i s^i/(2i+1), s = r^2."""

    def __init__(self, poly, kind, key):
        if any(pw % 2 for pw in poly):
            raise ValueError("odd power of r")
        deg = max(poly) // 2
        self.A = [frac(poly.get(2 * i, Fraction(0))) for i in range(deg + 1)]
        self.Aint = [frac(poly.get(2 * i, Fraction(0)) / (2 * i + 1)) for i in range(deg + 1)]
        self.kind, self.key = kind, key
        self.lo, self.hi, self.absint = ZERO, ZERO, ZERO
        self.prim_prev = ZERO                                   # antiderivative at r = 0

    @staticmethod
    def horner(co, s):
        v = co[-1]
        for a in reversed(co[:-1]):
            v = v * s + a
        return v

    def add_cell(self, r1, s1, sball, d, flo, fhi):
        prim = r1 * self.horner(self.Aint, s1)
        ip = prim - self.prim_prev
        self.prim_prev = prim
        if not (flo.is_finite() and fhi.is_finite() and flo >= 0 and flo <= fhi):
            raise ArithmeticError("need finite 0 <= f_lo <= f_hi")
        if not (fhi > 0):
            return
        pb = self.horner(self.A, sball)
        if pb >= 0:
            self.lo += flo * lo(ip); self.hi += fhi * hi(ip); self.absint += fhi * hi(ip)
        elif pb <= 0:
            self.lo += fhi * lo(ip); self.hi += flo * hi(ip); self.absint -= fhi * lo(ip)
        else:
            m = hi(abs(pb)) * d * fhi
            self.lo -= m; self.hi += m; self.absint += m


def certify(model, r_end, n, trial, cells=400):
    t0 = time.time()
    p = algebra.trial_poly([(Fraction(co), m, a, a2, c) for co, m, a, a2, c in trial["terms"]], Fraction(trial["R0"]))
    Nf, Kf, Bf = algebra.forms(p)
    groups = ([Group(P, "N", G) for G, P in Nf.items()] + [Group(P, "K", G) for G, P in Kf.items()]
              + [Group(P, "B", G) for G, P in Bf.items()])
    keys = sorted({G for G in Nf} | {(N, c) for (_, N, c) in Kf} | {k for G in Bf for k in G})
    r, yL, yH, mL, mH = solve(model, r_end, n)
    if not (yH[n] < 0):
        raise ArithmeticError("grid does not pass the surface: y_hi(r_end) >= 0")
    rho_c = rho_bounds(model, yH[0])[1]
    s = [x * x for x in r]
    for j in range(n):
        d = r[j + 1] - r[j]
        sball = s[j].union(s[j + 1])
        Whi = {k: model.W(k[0], k[1], yH[j])[1] for k in keys}
        Wlo = {k: model.W(k[0], k[1], yL[j + 1])[0] for k in keys}
        if j == 0:
            nlo, nhi = ZERO, hi(FOURPI / 3 * rho_c * s[1])      # nu = m/r <= (4 pi/3) rho(kappa) r^2
        else:
            nlo, nhi = lo(mL[j] / r[j + 1]), hi(mH[j + 1] / r[j])
        npl, nph = (arb(1), nlo, nlo * nlo), (arb(1), nhi, nhi * nhi)
        for g in groups:
            if g.kind == "N":
                flo, fhi = Wlo[g.key], Whi[g.key]
            elif g.kind == "K":
                gam, N, c = g.key
                flo, fhi = npl[gam] * Wlo[(N, c)], nph[gam] * Whi[(N, c)]
            else:
                flo, fhi = Wlo[g.key[0]] * Wlo[g.key[1]], Whi[g.key[0]] * Whi[g.key[1]]
            g.add_cell(r[j + 1], s[j + 1], sball, d, lo(flo), hi(fhi))
    tot = {kind: (lo(sum((g.lo for g in groups if g.kind == kind), ZERO)), hi(sum((g.hi for g in groups if g.kind == kind), ZERO)))
           for kind in "NKB"}
    canc = sum((g.absint for g in groups if g.kind == "K"), ZERO) + 16 * PI * PI * sum((g.absint for g in groups if g.kind == "B"), ZERO)
    pb = Period(_RhoLower(model), r, yL, yH, mL)
    B, where = pb.sup_bound(cells)
    num_hi = hi(tot["K"][1] - 16 * PI * PI * tot["B"][0])       # upper bound of Khat - 16 pi^2 Bhat
    num_lo = lo(tot["K"][0] - 16 * PI * PI * tot["B"][1])
    den_lo, den_hi = tot["N"]
    ok = bool(den_lo > 0 and num_hi > 0 and B * B * num_hi < 4 * PI * PI * den_lo)
    lam_hi = hi(num_hi / den_lo) if den_lo > 0 else None
    surf_lo = max(j for j in range(n + 1) if yL[j] > 0)
    surf_hi = min(j for j in range(n + 1) if yH[j] < 0)
    return dict(n=n, cells=cells, groups=len(groups), R_in=[f_dn(r[surf_lo]), f_up(r[surf_hi])],
                M_in=[f_dn(mL[n]), f_up(mH[n])], supT_upper=f_up(B),
                Nhat=[f_dn(den_lo), f_up(den_hi)], Khat=[f_dn(tot["K"][0]), f_up(tot["K"][1])],
                Bhat=[f_dn(tot["B"][0]), f_up(tot["B"][1])],
                rayleigh_in=[f_dn(num_lo / den_hi), f_up(lam_hi)] if lam_hi is not None else None,
                cancellation=float(canc / num_hi) if num_hi > 0 else None,
                certified=ok,
                margin_T_percent=100 * (float((4 * PI * PI / lam_hi).sqrt()) / float(B) - 1) if lam_hi is not None and lam_hi > 0 else None,
                seconds=round(time.time() - t0, 1))


def _sha(path):
    return hashlib.sha256(open(path, "rb").read()).hexdigest()[:16]


def run(trial_path, lo_s, hi_s, r_end_s, n):
    trial = json.load(open(trial_path))
    if type(n) is not int or n < 4 or not (Fraction(r_end_s) > 0):
        raise ValueError("need an integer n >= 4 and r_end > 0")
    kind = trial["model"]
    if not (Fraction(0) <= Fraction(lo_s) <= Fraction(hi_s)) or (kind != "kings" and Fraction(lo_s) == 0):
        raise ValueError("need 0 < lo <= hi (0 <= lo for rescaled King models)")
    if kind == "poly":
        if not Fraction(hi_s) < Fraction(7, 2):
            raise ValueError("need k < 7/2")
        model = Polytrope(exact(lo_s), exact(hi_s))
    elif kind == "kings":
        model = KingScaled(exact(lo_s), exact(hi_s))
    elif kind == "king":
        model = King(exact(lo_s), exact(hi_s))
    else:
        raise ValueError("unknown model")
    res = certify(model, exact(r_end_s), n, trial)
    here = os.path.dirname(os.path.abspath(__file__))
    code = {f: _sha(os.path.join(here, f)) for f in ("algebra.py", "steady.py", "certify3.py", os.path.join("..", "cert", "certify.py"))}
    return dict(model=kind, param_lo=lo_s, param_hi=hi_s, r_end=r_end_s, trial=os.path.basename(trial_path),
                trial_sha=_sha(trial_path), code_sha=code, python_flint=flint.__version__, prec=flint.ctx.prec, **res)


if __name__ == "__main__":
    print(json.dumps(run(sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4], int(sys.argv[5]))))
