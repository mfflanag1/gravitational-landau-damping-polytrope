"""Validated enclosure of the isotropic polytrope steady state, kappa = 1 (cert5).

Independent variable s = r^2.  State Z = (y, m, D, J) with
    y = E0 - U0,  m = enclosed mass,
    D = m - (4 pi/3) rho0 r^3 = (8 pi/3) int_0^r sig^4 |rho0'(sig^2)| dsig  (>= 0),
    J = int_0^r rho0''(sig^2) sig^6 dsig,
    dy/ds = -m s^{-3/2}/2,          dm/ds = 2 pi s^{1/2} rho(y),
    dD/ds = (2 pi/3) rho'(y) m,     dJ/ds = rho''(y) m^2 s^{-1/2}/8 + (3/8) rho'(y) D,
where rho(y) = c_k y^{k+3/2}.  Then (s = r^2)
    q   = pi rho(y) + m s^{-3/2}/4                                  (= -F''/2),
    g   = |q'| = (pi/2) rho'(y) m s^{-3/2} + (3/8) D s^{-5/2},
    h   = q''  = pi [ rho''(y) m^2 s^{-3}/4 + (3/4) rho'(y) D s^{-5/2} + J s^{-7/2} ],
    F   = 2 s y,   F' = 2 y - m s^{-1/2}.

Method (own design, not the paper's Euler/second-order scheme): a validated Taylor
(Moore) integrator in Arb.  Each step s0 -> s0 + h:
  1. a priori enclosure B of the state on [s0, s0+h] from the Picard inclusion
     Z0 + [0,h] f([s0,s0+h], B) subset B;
  2. Taylor polynomial of degree P at s0 (coefficients by automatic differentiation,
     power series of y^alpha by the recurrence y P' = alpha y' P), plus the Lagrange
     remainder: coefficient P+1 evaluated at (s in [s0,s0+h], Z in B), times h^{P+1}.
Start at s_eps = 2^-30 with crude two-sided monotone bounds (relative width O(s_eps)).
Nodes t_j = j H, H = 2^-HEXP.  Integration stops at the last node with y >= Y_STOP;
beyond it the tail is bounded analytically (see tail()).
"""
import sys, json, hashlib, time
from flint import arb, ctx

PREC = 128
P_ORD = 12
S_EPS_EXP = 30
Y_STOP = arb(3) / 1000


def consts(knum, kden):
    k = arb(knum) / kden
    a0 = k + arb(3) / 2
    a1 = k + arb(1) / 2
    a2 = k - arb(1) / 2
    ck = 4 * arb.pi() * arb(2).sqrt() * (arb(3) / 2).gamma() * (k + 1).gamma() / (k + arb(5) / 2).gamma()
    return dict(k=k, a0=a0, a1=a1, a2=a2, c0=ck, c1=ck * a0, c2=ck * a0 * a1)


def rho_all(C, y):
    """rho, rho', rho'' at y (y must be a ball with positive lower bound)."""
    if not (y > 0):
        raise ValueError("y not certified positive")
    ly = y.log()
    return C['c0'] * (C['a0'] * ly).exp(), C['c1'] * (C['a1'] * ly).exp(), C['c2'] * (C['a2'] * ly).exp()


def spow_series(s0, beta, N):
    """coefficients of (s0+e)^beta, e^0..e^N."""
    out = []
    b = arb(1)
    base = s0 ** beta
    inv = 1 / s0
    p = base
    for n in range(N + 1):
        out.append(b * p)
        b = b * (beta - n) / (n + 1)
        p = p * inv
    return out


def pow_coeff(yc, Pc, alpha, n, c):
    """next coefficient P_n of c*Y^alpha given y coeffs yc[0..n] and Pc[0..n-1]."""
    if n == 0:
        return c * (alpha * yc[0].log()).exp()
    acc = arb(0)
    for j in range(1, n + 1):
        acc += (alpha * j - (n - j)) * yc[j] * Pc[n - j]
    return acc / (n * yc[0])


def conv(a, b, n):
    acc = arb(0)
    for i in range(n + 1):
        acc += a[i] * b[n - i]
    return acc


def taylor(C, s0, Z0, N):
    """Taylor coefficients 0..N of the solution through Z0 at s0 (balls allowed)."""
    if not (Z0[0] > 0):
        raise ValueError("y not positive in taylor()")
    y, m, D, J = [Z0[0]], [Z0[1]], [Z0[2]], [Z0[3]]
    Sm32 = spow_series(s0, arb(-3) / 2, N)
    S12 = spow_series(s0, arb(1) / 2, N)
    Sm12 = spow_series(s0, arb(-1) / 2, N)
    P0, P1, P2, mm, mmS = [], [], [], [], []
    two_pi = 2 * arb.pi()
    for n in range(N):
        P0.append(pow_coeff(y, P0, C['a0'], n, C['c0']))
        P1.append(pow_coeff(y, P1, C['a1'], n, C['c1']))
        P2.append(pow_coeff(y, P2, C['a2'], n, C['c2']))
        mm.append(conv(m, m, n))
        mmS.append(conv(mm, Sm12, n))
        ys = -conv(m, Sm32, n) / 2
        ms = two_pi * conv(S12, P0, n)
        Ds = two_pi / 3 * conv(P1, m, n)
        Js = conv(P2, mmS, n) / 8 + 3 * conv(P1, D, n) / 8
        y.append(ys / (n + 1)); m.append(ms / (n + 1)); D.append(Ds / (n + 1)); J.append(Js / (n + 1))
    return [y, m, D, J]


def rhs(C, s, Z):
    y, m, D, J = Z
    r0, r1, r2 = rho_all(C, y)
    two_pi = 2 * arb.pi()
    return [-m * s ** (arb(-3) / 2) / 2, two_pi * s.sqrt() * r0, two_pi / 3 * r1 * m,
            r2 * m * m / (8 * s.sqrt()) + 3 * r1 * D / 8]


def hull(a, b):
    return a.union(b)


def inflate(x, fac):
    return arb(x.mid(), x.rad() * fac + abs(x.mid()) * arb(2) ** -100 + arb(2) ** -200)


def step(C, s0, Z0, h, P=P_ORD):
    s1 = s0 + h
    S = hull(s0, s1)
    H01 = arb(0).union(h)
    # a priori enclosure by Picard inclusion
    f0 = rhs(C, S, Z0)
    B = [inflate(Z0[i] + H01 * f0[i], 3) for i in range(4)]
    ok = False
    for it in range(30):
        if not (B[0] > 0):
            raise ValueError("a priori enclosure reaches y<=0 at s0=%s" % s0)
        fB = rhs(C, S, B)
        T = [Z0[i] + H01 * fB[i] for i in range(4)]
        if all(B[i].contains(T[i]) for i in range(4)):
            ok = True
            break
        B = [inflate(hull(B[i], T[i]), 2) for i in range(4)]
    if not ok:
        raise ValueError("Picard inclusion failed at s0=%s" % s0)
    co = taylor(C, s0, Z0, P)
    rem = taylor(C, S, B, P + 1)
    hp = h ** (P + 1)
    Z1 = []
    for i in range(4):
        acc = co[i][P]
        for n in range(P - 1, -1, -1):
            acc = acc * h + co[i][n]
        Z1.append(acc + rem[i][P + 1] * hp)
    return Z1, B


def derived(C, s, Z):
    y, m, D, J = Z
    r0, r1, r2 = rho_all(C, y)
    pi = arb.pi()
    sm12 = 1 / s.sqrt()
    sm32 = sm12 / s
    sm52 = sm32 / s
    q = pi * r0 + m * sm32 / 4
    g = pi / 2 * r1 * m * sm32 + 3 * D * sm52 / 8
    hq = pi * (r2 * m * m * sm32 * sm32 / 4 + 3 * r1 * D * sm52 / 4 + J * sm52 / s)
    F = 2 * s * y
    Fp = 2 * y - m * sm12
    return q, g, hq, F, Fp


def node0(C):
    """exact limits at s = 0."""
    pi = arb.pi()
    c0, r1, r2 = C['c0'], C['c1'], C['c2']        # rho(1), rho'(1), rho''(1)
    q = 4 * pi / 3 * c0
    g = 4 * pi ** 2 / 5 * c0 * r1
    rho0pp = 4 * pi ** 2 / 9 * c0 ** 2 * r2 + 4 * pi ** 2 / 15 * c0 * r1 ** 2
    hq = 8 * pi / 7 * rho0pp
    return q, g, hq, arb(0), arb(2)


def start(C, s):
    """crude rigorous enclosure at small s (monotone two-sided bounds)."""
    pi = arb.pi()
    r0_1, r1_1, r2_1 = rho_all(C, arb(1))
    ylo = 1 - 2 * pi / 3 * r0_1 * s
    r0_l, r1_l, r2_l = rho_all(C, ylo)
    yhi = 1 - 2 * pi / 3 * r0_l * s
    y = ylo.union(yhi)
    s32 = s * s.sqrt()
    m = (4 * pi / 3 * s32) * r0_l.union(r0_1)
    D = (4 * pi / 3) ** 2 * s32 * s / 5 * (r1_l * r0_l).union(r1_1 * r0_1)
    # J' (in r) = rho'' m^2/4 + (3/4) r rho' D  <= r^6 [ ... ]  ->  J = r^7/7 * [...]
    lo = r2_l * (4 * pi / 3 * r0_l) ** 2 / 4 + 3 * r1_l * (4 * pi / 3) ** 2 * r1_l * r0_l / 20
    hi = r2_1 * (4 * pi / 3 * r0_1) ** 2 / 4 + 3 * r1_1 * (4 * pi / 3) ** 2 * r1_1 * r0_1 / 20
    J = s32 * s * s / 7 * lo.union(hi)        # r^7/7 = s^(7/2)/7 (fixed 2026-11-28, review MF1: was s^3)
    return [y, m, D, J]


def tail(C, tK, ZK):
    """Bounds beyond the last node r_K: M, R, and a dyadic B_top > R^2."""
    yK, mK = ZK[0], ZK[1]
    rK = tK.sqrt()
    pi = arb.pi()
    # y(r) <= yK - mK (1/rK - 1/r)  =>  R <= r_star
    r_star = 1 / (1 / rK - yK.upper() / mK.lower())
    if not (r_star > 0):
        raise ValueError("tail bound failed")
    r0K, _, _ = rho_all(C, yK)
    M_hi = (mK + 4 * pi / 3 * r0K * (r_star ** 3 - rK ** 3)).upper()
    M_lo = mK.lower()
    return dict(M_lo=M_lo, M_hi=M_hi, R2_hi=(r_star ** 2).upper(), R2_lo=tK)


def ser(x):
    m = x.mid().man_exp()
    r = x.rad().man_exp()
    return [str(m[0]), str(m[1]), str(r[0]), str(r[1])]


def deser(v):
    from flint import fmpz
    mid = arb(fmpz(v[0])) * arb(2) ** int(v[1])
    rad = arb(fmpz(v[2])) * arb(2) ** int(v[3])
    return arb(mid, rad)


def run(knum, kden, HEXP, out):
    ctx.prec = PREC
    C = consts(knum, kden)
    H = arb(2) ** (-HEXP)
    t0 = time.time()
    nodes = [dict(j=0, Z=None, d=node0(C))]
    s = arb(2) ** (-S_EPS_EXP)
    Z = start(C, s)
    # geometric phase: doubling blocks of 4 substeps until s = 8H; nodes hit exactly
    while not (s >= 8 * H):
        h = s / 4
        for i in range(4):
            Z, _ = step(C, s, Z, h, P=24)
            s = s + h
            # record if s is a multiple of H (s exact dyadic)
            if s >= H:
                q = s / H
                if q.is_exact() and q.is_integer():
                    j = int(q.unique_fmpz())
                    nodes.append(dict(j=j, Z=Z, d=derived(C, s, Z)))
    j = int((s / H).unique_fmpz())
    while True:
        Znew, B = step(C, s, Z, H)
        if not (Znew[0].lower() >= Y_STOP):
            break
        s = s + H; Z = Znew; j += 1
        nodes.append(dict(j=j, Z=Z, d=derived(C, s, Z)))
        if j % 1000 == 0:
            print("node", j, "s", s.mid(), "y", Z[0].mid(), "rad y", Z[0].rad(), "t", round(time.time() - t0, 1), flush=True)
    nodes.sort(key=lambda n: n['j'])
    js = [n['j'] for n in nodes]
    assert js == list(range(len(js))), "missing nodes"
    K = js[-1]
    tK = K * H
    T = tail(C, tK, nodes[-1]['Z'])
    rec = dict(k=[knum, kden], HEXP=HEXP, PREC=PREC, P_ORD=P_ORD, S_EPS_EXP=S_EPS_EXP, K=K,
               Y_STOP=ser(Y_STOP),
               tail={kk: ser(v) for kk, v in T.items()},
               nodes=[dict(j=n['j'], Z=[ser(z) for z in n['Z']] if n['Z'] else None,
                           q=ser(n['d'][0]), g=ser(n['d'][1]), h=ser(n['d'][2]),
                           F=ser(n['d'][3]), Fp=ser(n['d'][4])) for n in nodes])
    with open(out, 'w') as f:
        json.dump(rec, f)
    last = nodes[-1]
    print("done K=%d tK=%s y_K=%s q_K rad=%s R2_hi=%s M=[%s,%s] time %.1fs" % (
        K, tK.mid(), last['Z'][0], last['d'][0].rad(), T['R2_hi'], T['M_lo'], T['M_hi'], time.time() - t0), flush=True)


def load(path):
    ctx.prec = PREC
    with open(path) as f:
        rec = json.load(f)
    rec['tail'] = {kk: deser(v) for kk, v in rec['tail'].items()}
    for n in rec['nodes']:
        for kk in ('q', 'g', 'h', 'F', 'Fp'):
            n[kk] = deser(n[kk])
        if n['Z'] is not None:
            n['Z'] = [deser(z) for z in n['Z']]
    return rec


if __name__ == "__main__":
    knum, kden, HEXP, out = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
    run(knum, kden, HEXP, out)
