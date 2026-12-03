"""Pinned reviewed imports and v6-grade directed-rounding helpers for damping/tail/v3/ (S9 + S10 release).

Rigour rules (Codex v6 + Claude S9/S10 audit standard):
- Every external dependency (Step-1 v3/v4, Step-2 v6, v3 Lemma M source + record) is SHA-256 verified at import time.
- Every reduction uses directed pairwise trees (`sum_dir`) or exact Python `Fraction` arithmetic.
- Zero `1 + 2^-40` / `1 + 1e-12` / `1 + 1e-15` accumulation allowances; zero BLAS `@` in rigorous paths.
- Zero double roundings inside `up(...)` / `dn(...)` (verified by `scan_tail_ast.py` and `v6/scan_rn_ops.py`).
- Fail-closed NaN / non-positive domain guards on `logp_up`, `I_up`, `I_rem`, and `exact_tail_closure` (S10).
"""
import hashlib
import os
import sys
from decimal import Decimal, ROUND_CEILING, ROUND_FLOOR
from fractions import Fraction as Fr

sys.dont_write_bytecode = True
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ.setdefault(_v, "1")

import numpy as np  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(HERE)))

# Full 64-hex SHA-256 hashes of all reviewed read-only dependencies (verified against FREEZE_v4 & FREEZE_v6 & REVIEW-TAIL)
PINNED = {
    "damping/cert/ivl.py": "1f9de5e6e73e9047cb51752aada01552381235029103644d8080f1012871ba6a",
    "damping/cert/arbprep.py": "df484fa74bcd2c22cd8e41e8aaa6b2f547c30917b4e28f6535311c99c494563a",
    "damping/cert/src_v3/qeval.py": "643b6577a3f7ae0002d676ae149366fc5ef482ef986f31813598b7961f8422a3",
    "damping/cert/src_v3/kernel.py": "dd47cb2339f1884700626ae8cd7ceff27bb00a971808dee8694d7d8ce6870b6c",
    "damping/embedded_cert/v6/corner_cert.py": "e3265b9cc0e1db30f27bff6b857f8189c2dea0d75163d4d18c82bb990096cf6b",
    "damping/embedded_cert/v6/strip_cert.py": "e5a6ec610a4f4f2ed845c36fc5a001e69b937a536a8b39a6dd72b37fe10e83ea",
    "damping/embedded_cert/v6/cE_diag.py": "8424278a9f7ed20373f105aa0ce9f8822f7bd5c560fbc28595115bd0deb0fa14",
    "damping/tail/v3/supm_cert.py": "fd80869ca531ba8cca645d7175f687717239a651dc49bc6848c6d4d57baf8fc8",
    "damping/tail/v3/records/records_supm_Ny400_Nv800_M16384.json": "ca93bad07bee77db20ff0627c2666c0ea2e0aefb04565174c2f3e1a93ffeba60",
    "damping/tail/v3/records/records_supm_Ny400_Nv800_M16384_Mhat.npy": "4f376a5db369b76216108a5f85f7b0c2c6bc6d8e33722d2c1fa58d6207577919",
}


def sha(path):
    with open(path, "rb") as f:
        return hashlib.sha256(f.read()).hexdigest()


def verify_pinned():
    for rel, exp in PINNED.items():
        p = os.path.join(ROOT, rel)
        got = sha(p)
        if got != exp:
            raise ImportError("pinned dependency %s has sha256 %s, expected %s" % (rel, got, exp))


verify_pinned()

# Import v6 strip_cert & cE_diag (which themselves pin ivl, arbprep, src_v3/qeval, src_v3/kernel)
sys.path.insert(0, os.path.join(ROOT, "damping", "embedded_cert", "v6"))
import corner_cert  # noqa: E402
import strip_cert  # noqa: E402
from cE_diag import cE_diag  # noqa: E402
from ivl import up, dn  # noqa: E402

INF = np.inf
PINNED_SRCS = [os.path.join(ROOT, rel) for rel in PINNED] + [os.path.abspath(__file__)]


def fup(q):
    """Smallest float64 >= exact Fraction q."""
    f = float(q)
    return f if Fr(f) >= q else float(np.nextafter(f, INF))


def fdn(q):
    """Largest float64 <= exact Fraction q."""
    f = float(q)
    return f if Fr(f) <= q else float(np.nextafter(f, -INF))


# Exact outward-rounded irrational and rational constants (derived via Fraction / hardware sqrt)
SQRT2_UP = float(up(np.sqrt(2.0)))
SQRT2_DN = float(dn(np.sqrt(2.0)))
SQRT3_UP = float(up(np.sqrt(3.0)))
SQRT12_UP = float(up(np.sqrt(12.0)))
E_LO = 2.718281828459045          # < e = 2.71828182845904523536...
E_HI = 2.7182818284590455         # > e
E34_LO = 2.117                    # < e^(3/4) = 2.117000016612675...
I_SQRT_UP = 2.426122638850534     # > 4/sqrt(e) = 2.4261226388505336... (checked below)
ONE_THIRD_UP = float(up(1.0 / 3.0))
ONE_THIRD_DN = float(dn(1.0 / 3.0))
TWO_THIRDS_UP = float(up(2.0 / 3.0))
TWO_THIRDS_DN = float(dn(2.0 / 3.0))
ONE_SIXTH_UP = float(up(1.0 / 6.0))
ONE_TWELFTH_DN = float(dn(1.0 / 12.0))
THREE_20_UP = fup(Fr(3, 20))
FIVE_28_UP = float(up(5.0 / 28.0))
FOUR_FIFTHS_UP = fup(Fr(4, 5))
TWO_FIFTHS_UP = float(up(2.0 / 5.0))


def log(*a):
    print(*a, file=sys.stderr, flush=True)


# Verify transcendental bounds against exact rational squares / powers at import time
assert Fr(E_LO) < Fr(E_HI)
assert Fr(I_SQRT_UP) ** 2 * Fr(E_LO) > Fr(16), "I_SQRT_UP check failed"
assert Fr(E34_LO) ** 4 < Fr(E_LO) ** 3, "E34_LO check failed"
assert Fr(THREE_20_UP) >= Fr(3, 20), "THREE_20_UP check failed"
assert Fr(FOUR_FIFTHS_UP) >= Fr(4, 5), "FOUR_FIFTHS_UP check failed"


def sq_up(x):
    return up(np.sqrt(np.maximum(x, 0.0)))


def sq_dn(x):
    return dn(np.sqrt(np.maximum(x, 0.0)))


def pow32_dn(x):
    """Lower bound of x^(3/2) for x >= 0."""
    xp = np.maximum(x, 0.0)
    return dn(xp * sq_dn(xp))


def pow32_up(x):
    """Upper bound of x^(3/2) for x >= 0."""
    xp = np.maximum(x, 0.0)
    return up(xp * sq_up(xp))


def pow52_dn(x):
    xp = np.maximum(x, 0.0)
    return dn(dn(xp * xp) * sq_dn(xp))


def pow52_up(x):
    xp = np.maximum(x, 0.0)
    return up(up(xp * xp) * sq_up(xp))


def root64_up(y):
    """Upper bound of y^(1/64) for y >= 0 (six directed square roots)."""
    r = np.asarray(y, float)
    for _ in range(6):
        r = sq_up(r)
    return r


def p34_up(x):
    s = sq_up(x)
    return up(s * sq_up(s))


def p14_up(x):
    return sq_up(sq_up(x))


def exp_up(x):
    """Upper bound of e^x for x < 64: e^y <= 1/(1 - y) (y < 1), e^x = (e^(x/64))^64."""
    y = up(x / 64.0)
    if y <= 0.0:
        return 1.0
    if not y < 1.0:
        return INF
    r = up(1.0 / dn(1.0 - y))
    for _ in range(6):
        r = up(r * r)
    return r


def logp_up(y):
    """Upper bound of log^+(y) = max(log y, 0) for y > 0: log y <= 64 (y^(1/64) - 1).
    Non-positive (y <= 0) or NaN inputs return +inf (S10 fail-closed guard)."""
    y = np.asarray(y, float)
    bad = np.isnan(y) | (y <= 0.0)
    ys = np.where(y > 1.0, y, 1.0)
    with np.errstate(invalid="ignore"):
        v = up(64.0 * up(root64_up(ys) - 1.0))
    return np.where(bad, INF, np.where(y > 1.0, np.where(np.isfinite(v), v, INF), 0.0))


def I_up(kappa, X, C):
    """Upper bound of int_0^X min(kappa/x, C) dx = kappa (1 + log(C X/kappa)) if C X > kappa, else C X.
    Any NaN or negative input returns +inf (S10 fail-closed guard)."""
    kappa, X, C = np.broadcast_arrays(np.asarray(kappa, float), np.asarray(X, float), np.asarray(C, float))
    bad = np.isnan(kappa) | np.isnan(X) | np.isnan(C) | (kappa < 0.0) | (X < 0.0) | (C < 0.0)
    CX = up(C * X)
    kap_s = np.where(kappa > 0.0, kappa, 1.0)
    with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
        rat = np.where((kappa > 0.0) & (CX > kappa), up(CX / kap_s), 1.0)
        v = up(kappa * up(1.0 + logp_up(rat)))
    res = np.where(kappa == 0.0, 0.0, np.minimum(np.where(CX > kappa, v, CX), CX))
    return np.where(bad | np.isnan(res), INF, res)


def I_rem(k, nu0, X, C):
    """Linear-in-nu remainder coefficient for I(k nu^2, X): I(k nu^2, X) <= (nu/nu0) I_rem(k, nu0, X, C).
    Any NaN or negative input returns +inf (S10 fail-closed guard)."""
    k, nu0, X, C = np.broadcast_arrays(
        np.asarray(k, float), np.asarray(nu0, float), np.asarray(X, float), np.asarray(C, float)
    )
    bad = np.isnan(k) | np.isnan(nu0) | np.isnan(X) | np.isnan(C) | (k < 0.0) | (nu0 < 0.0) | (X < 0.0) | (C < 0.0)
    kn = up(k * up(nu0 * nu0))
    CX_dn = dn(C * X)
    CX_up = up(C * X)
    good = up(E_HI * kn) <= CX_dn
    a = I_up(kn, X, C)
    b = up(2.0 * up(nu0 * sq_up(up(up(k * CX_up) / E_LO))))
    res = np.where(good, np.minimum(a, b), b)
    return np.where(bad | np.isnan(res), INF, res)


def two_arcsin_sqrt_up(u, pi_hi):
    """Rigorous upper bound of 2 arcsin(sqrt(u)) for u in [0, 1].

    For u in [0, 1/2]: 2 arcsin(sqrt(u)) = sqrt(u) * (2 + u/3 + (3/20) u^2 + sum_{k>=3} c_k u^k),
    where c_3 = 5/56 and c_{k+1}/c_k = (2k+1)^2 / (2(k+1)(2k+3)) < 1, so tail <= (5/56) u^3 / (1 - u) <= (5/28) u^3.
    Also always <= min(pi_hi * sqrt(u), pi_hi).
    """
    u = np.clip(np.asarray(u, float), 0.0, 1.0)
    su = sq_up(u)
    u2 = up(u * u)
    u3 = up(u2 * u)
    t1 = up(u * ONE_THIRD_UP)
    t2 = up(u2 * THREE_20_UP)
    t3 = up(u3 * FIVE_28_UP)
    poly = up(up(up(2.0 + t1) + t2) + t3)
    small = up(su * poly)
    return np.minimum(np.where(u <= 0.5, small, pi_hi), np.minimum(up(pi_hi * su), pi_hi))


def sum_dir(P, rnd):
    """Directed pairwise tree sum over the last axis (Codex v6 standard; zero BLAS, zero 2^-40)."""
    P = np.asarray(P, dtype=float)
    if P.shape[-1] == 0:
        return np.zeros(P.shape[:-1], dtype=float)
    while P.shape[-1] > 1:
        if P.shape[-1] % 2:
            P = np.concatenate([P, np.zeros(P.shape[:-1] + (1,))], axis=-1)
        P = rnd(P[..., 0::2] + P[..., 1::2])
    return P[..., 0]


def matvec_dir(A, B, rnd, chunk=256):
    """Directed matrix product A @ B.T (shape (N, K) x (M, K) -> (N, M)) using pairwise tree sums.

    Every elementwise product and every tree addition is rounded by `rnd` (`up` or `dn`).
    Zero BLAS, zero `1 + 2^-40` allowances.
    """
    A = np.asarray(A, dtype=float)
    B = np.asarray(B, dtype=float)
    N, K = A.shape
    M, K2 = B.shape
    assert K == K2
    out = np.empty((N, M), dtype=float)
    for s in range(0, N, chunk):
        e = min(s + chunk, N)
        # (e - s, M, K)
        prod = rnd(A[s:e, None, :] * B[None, :, :])
        out[s:e] = sum_dir(prod, rnd)
    return out


def exact_sum_fr(arr):
    """Exact rational sum of a finite 1-D float array."""
    s = Fr(0)
    for x in np.asarray(arr, dtype=float).ravel():
        fx = float(x)
        if not np.isfinite(fx):
            return None
        s += Fr(fx)
    return s


def exact_harmonic_half_up(kmax):
    """Smallest float64 >= sum_{k=1}^{kmax} 1/(2k) (exact Fraction)."""
    s = Fr(0)
    for k in range(1, int(kmax) + 1):
        s += Fr(1, 2 * k)
    return fup(s)


def dec_up(q, places=10):
    """Outward-rounded decimal string >= exact Fraction q, with `places` digits after the decimal point."""
    fmt = Decimal(10) ** (-places)
    # Use high precision Decimal division via exact numerator/denominator
    from decimal import localcontext
    with localcontext() as ctx:
        ctx.prec = max(60, places + 40)
        d = (Decimal(q.numerator) / Decimal(q.denominator)).quantize(fmt, rounding=ROUND_CEILING)
    if Fr(str(d)) < q:
        raise ArithmeticError("outward decimal rounding check failed")
    return str(d)


def dec_dn(q, places=10):
    """Inward-rounded decimal string <= exact Fraction q."""
    fmt = Decimal(10) ** (-places)
    from decimal import localcontext
    with localcontext() as ctx:
        ctx.prec = max(60, places + 40)
        d = (Decimal(q.numerator) / Decimal(q.denominator)).quantize(fmt, rounding=ROUND_FLOOR)
    if Fr(str(d)) > q:
        raise ArithmeticError("inward decimal rounding check failed")
    return str(d)


def exact_tail_closure(contrib, T0_hi, A1_upper, beta, X, Lam):
    """Exact-rational outer verification of A_beta + B_W' + X < sqrt(Lam/Sigma).

    Every input float is converted to its exact rational value Fr(x); `B_W' = 8 * T0_hi * sum(contrib)`,
    `A_beta = A1_upper / beta`, `total = A_beta + B_W' + X`, and closure is certified in exact rationals by
    `total^2 < Lam` (with `total > 0`, `Lam > 0`).
    """
    contrib = np.asarray(contrib, dtype=float)
    fin = np.isfinite(contrib)
    if np.any(contrib[fin] < 0.0):
        raise AssertionError("negative box contribution passed to exact_tail_closure")
    if not (np.isfinite(X) and float(X) >= 0.0):
        raise AssertionError("non-finite or negative X passed to exact_tail_closure")
    sum_fin = exact_sum_fr(contrib[fin])
    fT0 = Fr(float(T0_hi))
    fA1 = Fr(float(A1_upper))
    fbeta = Fr(str(beta)) if isinstance(beta, (int, str)) else Fr(float(beta))
    fX = Fr(float(X))
    fLam = Fr(str(Lam)) if isinstance(Lam, (int, str)) else Fr(float(Lam))
    fA = fA1 / fbeta
    fBMp_fin = Fr(8) * fT0 * sum_fin
    all_fin = bool(fin.all())
    if all_fin:
        fBMp = fBMp_fin
        ftot = fA + fBMp + fX
        closes = bool(ftot > 0 and ftot * ftot < fLam)
        BMp_f = fup(fBMp)
        tot_f = fup(ftot)
        BMp_dec = dec_up(fBMp, 10)
        tot_dec = dec_up(ftot, 10)
    else:
        BMp_f = INF
        tot_f = INF
        closes = False
        BMp_dec = "inf"
        tot_dec = "inf"
    sqrt_Lam_dn = float(dn(np.sqrt(float(fLam))))
    if Fr(sqrt_Lam_dn) ** 2 > fLam:
        sqrt_Lam_dn = float(dn(sqrt_Lam_dn))
    assert Fr(sqrt_Lam_dn) ** 2 <= fLam
    return dict(
        A_beta=fup(fA),
        A_beta_dec_up=dec_up(fA, 10),
        B_Wprime=BMp_f,
        B_Wprime_dec_up=BMp_dec,
        B_Wprime_finite_part=fup(fBMp_fin),
        X=float(X),
        X_dec_up=dec_up(fX, 10),
        total=tot_f,
        total_dec_up=tot_dec,
        sqrt_Lam=sqrt_Lam_dn,
        closes=closes,
        margin_lower=float(dn(sqrt_Lam_dn - tot_f)) if all_fin else -INF,
    )
