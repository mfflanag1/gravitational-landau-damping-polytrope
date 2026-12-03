"""Directed-rounding float64 helpers (vectorised numpy).

Model: IEEE 754 binary64, round-to-nearest-even, for +, -, *, / and sqrt (numpy dispatches these to the hardware
instructions, which are correctly rounded).  For such an op the computed value differs from the exact real result of
the op on the same float inputs by at most half an ulp, so np.nextafter(fl(x op y), +inf) is >= the exact result and
np.nextafter(fl(x op y), -inf) is <= it.  No transcendental function of numpy is used anywhere in the rigorous layer:
all transcendental values (pi, sin, cos, sqrt of non-floats, Gamma, ...) come from Arb and are rounded outward.

Intervals are pairs (lo, hi) of float arrays with lo <= true value <= hi.

Accumulations of many NON-NEGATIVE terms (prefix sums, matrix products of non-negative matrices) are done in plain
round-to-nearest and then inflated: if every term and every partial sum is non-negative, the float result of any
evaluation order (any summation tree, blocked/SIMD BLAS, with or without FMA, but not Strassen-type algorithms)
satisfies |fl - exact| <= gamma_m * exact with gamma_m = m u/(1 - m u), u = 2^-53, where m bounds the number of
roundings along any path (Higham, Accuracy and Stability, Sect. 3.1 and 3.5).  Hence exact <= fl * (1 + 2 gamma_m)
and exact >= fl * (1 - 2 gamma_m) for m u < 1/4.  inflate_up / inflate_dn implement this (plus one nextafter and an
absolute 2^-1000 for underflow of tiny products).
"""
import numpy as np

INF = np.inf
U53 = 2.0 ** -53
TINY = 2.0 ** -1000


def up(x):
    return np.nextafter(x, INF)


def dn(x):
    return np.nextafter(x, -INF)


def gamma(m):
    m = float(m)
    if m * U53 >= 0.25:
        raise ValueError("too many roundings for the gamma bound")
    return m * U53 / (1 - m * U53)


def inflate_up(x, m):
    """upper bound of an exact non-negative sum/product whose round-to-nearest value is x (m roundings per path)"""
    g = gamma(m)
    return up(up(np.asarray(x, float) * (1 + 2 * g)) + TINY)


def inflate_dn(x, m):
    g = gamma(m)
    return np.maximum(dn(dn(np.asarray(x, float) * (1 - 2 * g)) - TINY), 0.0)


# ---------------------------------------------------------------- elementary interval ops
def add(a, b):
    return dn(a[0] + b[0]), up(a[1] + b[1])


def sub(a, b):
    return dn(a[0] - b[1]), up(a[1] - b[0])


def mul(a, b):
    """general interval product"""
    p = (a[0] * b[0], a[0] * b[1], a[1] * b[0], a[1] * b[1])
    lo = np.minimum(np.minimum(p[0], p[1]), np.minimum(p[2], p[3]))
    hi = np.maximum(np.maximum(p[0], p[1]), np.maximum(p[2], p[3]))
    return dn(lo), up(hi)


def mulp(a, b):
    """product of non-negative intervals"""
    return dn(a[0] * b[0]), up(a[1] * b[1])


def divp(a, b):
    """quotient of a non-negative interval by a positive interval (b lo > 0)"""
    return dn(a[0] / b[1]), up(a[1] / b[0])


def sqrtp(a):
    return dn(np.sqrt(np.maximum(a[0], 0.0))), up(np.sqrt(a[1]))


def scal(c, a):
    """c (non-negative float interval) times a non-negative interval"""
    return mulp(c, a)


def const(lo, hi, shape=None):
    if shape is None:
        return np.asarray(lo, float), np.asarray(hi, float)
    return np.full(shape, lo, float), np.full(shape, hi, float)


def clip0(a):
    """intersect with [0, inf) (caller knows the true value is >= 0)"""
    return np.maximum(a[0], 0.0), np.maximum(a[1], 0.0)


def mul_up(x, y):
    return up(x * y)


def div_up(x, y):
    return up(x / y)
