"""Rigorous signed sine bounds from the reviewed Arb tables (kernel.sinK = upper values of |sin(pi m/K)|, m = 0..K, and
the lower table sinlo = max(dn(dn(sinK)), 0), justified in corner_cert and verified by embedded_cert/check_sinlo.py).

For integers ml <= mh, x in [pi ml/K, pi mh/K]:  sin x <= sup(ml, mh),  sin x >= inf(ml, mh).
sin(pi m/K) with j = m mod 2K is  +|sin(pi j/K)| (j <= K)  or  -|sin(pi (j-K)/K)| (j > K).  On an interval that contains no
point pi/2 + 2 pi i (resp. 3 pi/2 + 2 pi i) the maximum (resp. minimum) of sin is attained at an endpoint.
The grid: theta in [kl/(2K), kh/(2K)] gives 2 pi n theta in [pi n kl/K, pi n kh/K], i.e. ml = n kl, mh = n kh.
"""
import numpy as np


class SinTab:
    def __init__(self, sinK_hi, K):
        self.K = int(K)
        if self.K <= 0 or (self.K % 2) != 0:
            raise ValueError("K must be a positive even integer")
        self.hi = np.asarray(sinK_hi, dtype=float).copy()           # >= |sin(pi j/K)|
        if self.hi.shape != (self.K + 1,):
            raise ValueError("sinK_hi shape mismatch")
        self.lo = np.maximum(np.nextafter(np.nextafter(self.hi, -np.inf), -np.inf), 0.0)   # <= |sin(pi j/K)|
        self.lo[0], self.lo[self.K // 2], self.lo[self.K] = 0.0, 1.0, 0.0
        self.hi[0], self.hi[self.K // 2], self.hi[self.K] = 0.0, 1.0, 0.0

    def _U(self, m):
        K = self.K
        j = np.mod(m, 2 * K)
        return np.where(j <= K, self.hi[np.minimum(j, K)], -self.lo[np.clip(j - K, 0, K)])

    def _L(self, m):
        K = self.K
        j = np.mod(m, 2 * K)
        return np.where(j <= K, self.lo[np.minimum(j, K)], -self.hi[np.clip(j - K, 0, K)])

    @staticmethod
    def _hit(ml, mh, r, P):
        """True iff there exists an integer i with r + P i in [ml, mh]."""
        return -((-(ml - r)) // P) <= (mh - r) // P

    def sup(self, ml, mh):
        K = self.K
        ml, mh = np.asarray(ml, np.int64), np.asarray(mh, np.int64)
        if np.any(ml > mh):
            raise ValueError("SinTab.sup: ml > mh")
        v = np.maximum(self._U(ml), self._U(mh))
        return np.where(self._hit(ml, mh, K // 2, 2 * K), 1.0, v)

    def inf(self, ml, mh):
        K = self.K
        ml, mh = np.asarray(ml, np.int64), np.asarray(mh, np.int64)
        if np.any(ml > mh):
            raise ValueError("SinTab.inf: ml > mh")
        v = np.minimum(self._L(ml), self._L(mh))
        return np.where(self._hit(ml, mh, 3 * K // 2, 2 * K), -1.0, v)

    def abs_sup(self, ml, mh):
        """sup |sin| on [pi ml/K, pi mh/K]."""
        return np.maximum(self.sup(ml, mh), -self.inf(ml, mh))
