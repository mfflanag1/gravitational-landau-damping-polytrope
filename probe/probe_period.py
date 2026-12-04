"""Non-rigorous feasibility probe (floating point) for the gravitational Vlasov-Poisson
eigenvalue criteria around isotropic steady states f0 = phi(E), units G = 1.

  y(r) = E0 - U0(r),  y'' + (2/r) y' = -4 pi rho(y),  y(0) = kappa,  y'(0) = 0
  radial period  T(E, L) = int ds / sqrt( 2 s (y(sqrt s) - e) - L ),  s = r^2, e = E0 - E
  Kunze criterion (thesis Lemma 4.5.19):   (4 pi / 3) rho(kappa) < 4 pi^2 / sup T^2
  Rayleigh-quotient ("virial") version:    |W| / I              < 4 pi^2 / sup T^2
    where |W| = int (m/r) dm, I = int r^2 dm  (exact quotient of the same test function)
"""
import sys
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq, minimize_scalar
from scipy.special import beta, erf

FOURPI = 4.0 * np.pi


def rho_polytrope(k):
    c = FOURPI * np.sqrt(2.0) * beta(1.5, k + 1.0)
    return lambda y: c * np.maximum(y, 0.0) ** (k + 1.5)


def rho_king(y):
    y = np.maximum(y, 0.0)
    return FOURPI * (np.exp(y) * np.sqrt(np.pi / 2) * erf(np.sqrt(y)) - np.sqrt(2 * y) - (2 * y) ** 1.5 / 3.0)


class Model:
    def __init__(self, rho, kappa):
        self.rho, self.kappa = rho, kappa
        rc = float(rho(kappa))
        self.rho_c = rc
        r0 = 1e-6 / np.sqrt(rc)
        y0 = kappa - (2 * np.pi / 3) * rc * r0 ** 2
        yp0 = -(4 * np.pi / 3) * rc * r0

        # state: y, y', W-integral (int r m rho dr), I-integral (int r^4 rho dr); m = -r^2 y'
        def rhs(r, u):
            y, yp = u[0], u[1]
            d = float(rho(y))
            return [yp, -FOURPI * d - 2 * yp / r, r * (-r * r * yp) * d, r ** 4 * d]

        def surface(r, u):
            return u[0]
        surface.terminal, surface.direction = True, -1
        sol = solve_ivp(rhs, [r0, 1e6], [y0, yp0, 0.0, 0.0], method="DOP853", rtol=1e-12, atol=1e-15,
                        events=surface, dense_output=True, max_step=0.05 / np.sqrt(rc))
        self.sol = sol.sol
        self.R = sol.t_events[0][0]
        yR = sol.y_events[0][0]
        self.M = -self.R ** 2 * yR[1]
        self.W_over_I = yR[2] / yR[3]
        self.omega0_sq = (FOURPI / 3) * rc

    def y(self, r):
        return self.sol(np.clip(r, 1e-12, self.R))[0]

    def h(self, s, e, L):
        return 2 * s * (self.y(np.sqrt(s)) - e) - L

    def period(self, e, lam, n=400):
        """T at binding depth e = E0 - E in (0, kappa) and L = lam * Lmax(e), lam in [0, 1)."""
        r_e = brentq(lambda r: self.y(r) - e, 1e-9, self.R) if e > 0 else self.R
        s_e = r_e ** 2
        res = minimize_scalar(lambda s: -float(self.h(s, e, 0.0)), bounds=(0.0, s_e), method="bounded",
                              options={"xatol": 1e-14 * s_e})
        s_m, Lmax = res.x, -res.fun
        L = lam * Lmax
        if lam == 0.0:
            s_lo, s_hi = 0.0, s_e
        else:
            s_lo = brentq(lambda s: float(self.h(s, e, L)), 0.0, s_m, xtol=1e-15 * s_e)
            s_hi = brentq(lambda s: float(self.h(s, e, L)), s_m, s_e, xtol=1e-15 * s_e)
        phi = (np.arange(n) + 0.5) * np.pi / n
        s = 0.5 * (s_lo + s_hi) - 0.5 * (s_hi - s_lo) * np.cos(phi)
        H = self.h(s, e, L) / ((s - s_lo) * (s_hi - s))
        return float(np.sum(1.0 / np.sqrt(H)) * np.pi / n), L, Lmax


def scan(model, ne=40, lams=(0.0, 1e-4, 1e-3, 1e-2, 0.03, 0.1, 0.2, 0.35, 0.5, 0.65, 0.8, 0.9, 0.97, 0.995)):
    kap = model.kappa
    es = np.concatenate(([0.0, 1e-4, 1e-3, 3e-3], np.linspace(0.01, 0.99, ne))) * kap
    best = (-1.0, None, None)
    grid = np.zeros((len(es), len(lams)))
    for i, e in enumerate(es):
        for j, lam in enumerate(lams):
            T, L, Lmax = model.period(e, lam)
            grid[i, j] = T
            if T > best[0]:
                best = (T, e / kap, lam)
    return best, es, lams, grid


def report(name, model, do_scan=True):
    T00, _, _ = model.period(0.0, 0.0)
    out = dict(name=name, R=model.R, M=model.M, lhs_kunze=model.omega0_sq, virial=model.W_over_I, T_E0_L0=T00)
    if do_scan:
        (Tmax, e_at, lam_at), es, lams, grid = scan(model)
        out.update(Tmax=Tmax, e_at=e_at, lam_at=lam_at, grid=grid, es=es, lams=lams)
    else:
        out.update(Tmax=T00, e_at=0.0, lam_at=0.0)
    rhs = 4 * np.pi ** 2 / out["Tmax"] ** 2
    out.update(rhs=rhs, kunze_ok=model.omega0_sq < rhs, virial_ok=model.W_over_I < rhs,
               T_needed_kunze=2 * np.pi / np.sqrt(model.omega0_sq), T_needed_virial=2 * np.pi / np.sqrt(model.W_over_I))
    return out


def line(o):
    return (f"{o['name']:<16} LHS_Kunze={o['lhs_kunze']:9.4f} |W|/I={o['virial']:9.4f} RHS=4pi^2/supT^2={o['rhs']:9.4f} "
            f"supT={o['Tmax']:.5f} at (e/kappa={o['e_at']:.4f}, L/Lmax={o['lam_at']:.4f}) T(E0,0)={o['T_E0_L0']:.5f} | "
            f"Kunze {'HOLDS' if o['kunze_ok'] else 'fails'} (need T<{o['T_needed_kunze']:.4f}, margin {100*(o['T_needed_kunze']/o['Tmax']-1):+.1f}%) | "
            f"virial {'HOLDS' if o['virial_ok'] else 'fails'} (need T<{o['T_needed_virial']:.4f}, margin {100*(o['T_needed_virial']/o['Tmax']-1):+.1f}%)")


if __name__ == "__main__":
    which = sys.argv[1] if len(sys.argv) > 1 else "all"
    if which in ("k0", "all"):
        m = Model(rho_polytrope(0.0), 1.0)
        o = report("polytrope k=0", m)
        print(line(o))
        print(f"  R={o['R']:.6f} M={o['M']:.6f}  proven bound 2pi*sqrt(R^3/M)={2*np.pi*np.sqrt(o['R']**3/o['M']):.4f}  "
              f"central radial period pi/omega0={np.pi/np.sqrt(o['lhs_kunze']):.4f}")
        g = o["grid"]
        print("  T(e, L/Lmax) landscape for k=0 (rows e/kappa, cols L/Lmax = " + ", ".join(f"{x:g}" for x in o["lams"]) + ")")
        for i in list(range(0, 6)) + list(range(8, len(o["es"]), 6)):
            print(f"   e/kappa={o['es'][i]:.4f}: " + " ".join(f"{t:.4f}" for t in g[i]))
    if which in ("poly", "all"):
        print("\n== isotropic polytropes, kappa = 1 ==")
        for k in (0.0, 0.01, 0.02, 0.03, 0.05, 0.1, 0.25, 0.5, 0.75, 1.0, 1.1, 1.2, 1.25, 1.3, 1.5, 2.0, 2.5, 3.0):
            print(line(report(f"polytrope k={k:g}", Model(rho_polytrope(k), 1.0))))
    if which in ("king", "all"):
        print("\n== King models ==")
        for kap in (0.25, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 4.0, 5.0, 7.0):
            print(line(report(f"King kappa={kap:g}", Model(rho_king, kap))))
