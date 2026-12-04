"""Envelopes of q, g=|q'|, h=q'' and rigorous segment averages (cert5).

Facts used (all proved in README.md, Sec. "Monotonicity and convexity"):
  q > 0 non-increasing and convex  (q'' >= 0),
  g = -q' > 0 non-increasing and convex (g' = -q'' is non-decreasing),
  h = q'' >= 0 non-increasing (needs k >= 1/2).
Hence on a cell [t_j, t_{j+1}]:
  q, g lie below the chord through the node upper bounds, and above the tangent
  lines at t_j (used on the left half) and at t_{j+1} (right half), with slopes taken
  at the safe endpoint of the derivative enclosure;  h lies in [h(t_{j+1}), h(t_j)].
All envelope coefficients are exact endpoints (radius 0) so that cancellation in the
prefix moments cannot amplify the data radii.

Segment averages: for a weight w(t)=sum_k w_k t^k >= 0 on [0,1] and f in {q,g,h},
   I_w f (x0, s) = int_0^1 w(t) f(x0 + t (s - x0)) dt.
Since x0 + t(s-x0) is non-decreasing in x0 and in s and f is non-increasing,
I_w f is non-increasing in x0 and in s.  It is evaluated with prefix moments
P_m(x) = int_0^x u^m E(u) du of the envelope E (m <= 3):
   I = (1/delta) sum_m c_m (P_m(s) - P_m(x0)),  delta = s - x0.
Points are integers n in units NU = H / 2^LEV.
"""
from flint import arb, ctx
import math
import steady

LEV = 4
PREC_COVER = 192

W = {  # weights t^k (1-t)^l as coefficient lists in t
    '1': [1], 't': [0, 1], 'tt': [0, 0, 1],
    '1mt': [1, -1], 't1mt': [0, 1, -1], 'tt1mt': [0, 0, 1, -1],
}


def binom(n, k):
    return math.comb(n, k)


class Data:
    def __init__(self, path, initial_side_exp):
        rec = steady.load(path)
        ctx.prec = PREC_COVER
        self.rec = rec
        self.k = rec['k']
        self.HEXP = rec['HEXP']
        self.H = arb(2) ** (-self.HEXP)
        self.K = rec['K']
        self.NU_EXP = self.HEXP + LEV
        self.NU = arb(2) ** (-self.NU_EXP)
        self.cell = 2 ** LEV                 # node spacing in NU units
        self.half = 2 ** (LEV - 1)
        nodes = rec['nodes']
        self.q = [n['q'] for n in nodes]
        self.g = [n['g'] for n in nodes]
        self.h = [n['h'] for n in nodes]
        self.F = [n['F'] for n in nodes]
        self.Fp = [n['Fp'] for n in nodes]
        T = rec['tail']
        self.M_lo, self.M_hi, self.R2_hi = T['M_lo'], T['M_hi'], T['R2_hi']
        # top of envelope domain: multiple of the initial box side, >= R2_hi + H
        side = 2 ** (self.NU_EXP - initial_side_exp)   # in NU units
        self.side = side
        n_top = int(((self.R2_hi + self.H) / self.NU).upper().ceil().unique_fmpz()) + 1
        n_top = ((n_top + side - 1) // side) * side
        self.n_btop = n_top
        self.Btop = n_top * self.NU
        self.nK = self.K * self.cell
        assert self.n_btop > self.nK
        B = self.Btop
        M = self.M_lo.union(self.M_hi)
        self.qB = M / (4 * B ** (arb(3) / 2))
        self.gB = 3 * M / (8 * B ** (arb(5) / 2))
        self.hB = 15 * M / (16 * B ** (arb(7) / 2))
        self._build()
        self.cache = {}

    # ---------------------------------------------------------------- envelopes
    def _pieces(self):
        """list of piece boundaries (NU units) and, per envelope, (anchor, alpha, beta)."""
        K, c, hf = self.K, self.cell, self.half
        bnd = [i * hf for i in range(2 * K + 1)]
        mid_tail = (self.nK + self.n_btop) // 2
        assert (self.nK + self.n_btop) % 2 == 0
        bnd += [mid_tail, self.n_btop]
        env = {e: [] for e in ('q_lo', 'q_hi', 'g_lo', 'g_hi', 'h_lo', 'h_hi')}
        NU = self.NU

        def cellenv(ta, tb, L, fa, fb, dfa, dfb, name):
            # f convex non-increasing on [ta,tb]; fa,fb values; dfa,dfb derivative balls
            lo, hi = name + '_lo', name + '_hi'
            env[lo].append((ta, fa.lower(), dfa.lower()))
            env[lo].append((tb, fb.lower(), dfb.upper()))
            slope = (fb.upper() - fa.upper()) / L
            env[hi].append((ta, fa.upper(), slope))
            env[hi].append((ta, fa.upper(), slope))

        for j in range(K):
            ta, tb = j * self.H, (j + 1) * self.H
            cellenv(ta, tb, self.H, self.q[j], self.q[j + 1], -self.g[j], -self.g[j + 1], 'q')
            cellenv(ta, tb, self.H, self.g[j], self.g[j + 1], -self.h[j], -self.h[j + 1], 'g')
            env['h_lo'] += [(ta, self.h[j + 1].lower(), arb(0))] * 2
            env['h_hi'] += [(ta, self.h[j].upper(), arb(0))] * 2
        ta, tb = self.nK * NU, self.Btop
        L = tb - ta
        cellenv(ta, tb, L, self.q[K], self.qB, -self.g[K], -self.gB, 'q')
        cellenv(ta, tb, L, self.g[K], self.gB, -self.h[K], -self.hB, 'g')
        env['h_lo'] += [(ta, self.hB.lower(), arb(0))] * 2
        env['h_hi'] += [(ta, self.h[K].upper(), arb(0))] * 2
        return bnd, env

    def _build(self):
        bnd, env = self._pieces()
        self.bnd = bnd
        self.env = env
        NU = self.NU
        self.P = {}
        for e, pcs in env.items():
            P = [[arb(0)] for m in range(4)]
            for i, (a, al, be) in enumerate(pcs):
                u0, u1 = bnd[i] * NU, bnd[i + 1] * NU
                for m in range(4):
                    P[m].append(P[m][-1] + self._pint(u0, u1, a, al, be, m))
            self.P[e] = P

    @staticmethod
    def _pint(u0, u1, a, al, be, m):
        return (al - be * a) * (u1 ** (m + 1) - u0 ** (m + 1)) / (m + 1) + be * (u1 ** (m + 2) - u0 ** (m + 2)) / (m + 2)

    def piece(self, n):
        """index of a piece containing point n (NU units), 0 <= n <= n_btop."""
        if n < 0 or n > self.n_btop:
            raise ValueError("point outside envelope domain")
        if n < self.nK:
            return n // self.half
        return 2 * self.K if n < self.bnd[2 * self.K + 1] else 2 * self.K + 1

    def M(self, e, m, n):
        key = (e, m, n)
        v = self.cache.get(key)
        if v is not None:
            return v
        i = min(self.piece(n), len(self.env[e]) - 1)
        a, al, be = self.env[e][i]
        x = n * self.NU
        v = self.P[e][m][i] + self._pint(self.bnd[i] * self.NU, x, a, al, be, m)
        if len(self.cache) > 2_000_000:
            self.cache.clear()
        self.cache[key] = v
        return v

    def Eval(self, e, n):
        i = min(self.piece(n), len(self.env[e]) - 1)
        a, al, be = self.env[e][i]
        return al + be * (n * self.NU - a)

    def avg(self, e, w, n0, ns):
        """enclosure of int_0^1 w(t) E(x0 + t(s-x0)) dt for envelope e."""
        wk = W[w]
        if n0 == ns:
            return self.Eval(e, n0) * sum(arb(c) / (i + 1) for i, c in enumerate(wk))
        x0 = n0 * self.NU
        d = (ns - n0) * self.NU
        tot = arb(0)
        for m in range(len(wk)):
            cm = arb(0)
            for kk in range(m, len(wk)):
                if wk[kk]:
                    cm += wk[kk] * binom(kk, m) * (-x0) ** (kk - m) / d ** kk
            if not cm.is_zero():
                tot += cm * (self.M(e, m, ns) - self.M(e, m, n0))
        return tot / d

    # ------------------------------------------------------------ box enclosures
    def box_avgs(self, n0a, n0b, nsa, nsb):
        """intervals of I_q[1], I_q[1-t], I_g[t], I_g[t(1-t)], I_h[t^2], I_h[t^2(1-t)]
        over the box [n0a,n0b] x [nsa,nsb] (monotone: min at (n0b,nsb), max at (n0a,nsa))."""
        out = {}
        for f, ws in (('q', ('1', '1mt')), ('g', ('t', 't1mt')), ('h', ('tt', 'tt1mt'))):
            for w in ws:
                lo = self.avg(f + '_lo', w, n0b, nsb)
                hi = self.avg(f + '_hi', w, n0a, nsa)
                out[f + w] = arb(lo.lower()).union(arb(hi.upper()))
        return out


def N2_num(I):
    """numerator of N'' times A1^4: A1(A2'' A1 - 4 A2' A1' - 2 A2 A1'') + 6 A2 A1'^2,
    with A1=Iq1, A2=Iq1mt, A1'=-Igt, A2'=-Igt1mt, A1''=Ihtt, A2''=Ihtt1mt."""
    A1, A2, G1, G2, B1, B2 = I['q1'], I['q1mt'], I['gt'], I['gt1mt'], I['htt'], I['htt1mt']
    return A1 * (B2 * A1 - 4 * G2 * G1 - 2 * A2 * B1) + 6 * A2 * G1 * G1


def N2_num_mono(I):
    """Lower bound of the numerator using certified signs of its partial derivatives
    on the box (falls back to the naive interval value if a sign is not certified)."""
    A1, A2, G1, G2, B1, B2 = I['q1'], I['q1mt'], I['gt'], I['gt1mt'], I['htt'], I['htt1mt']
    dA1 = 2 * B2 * A1 - 4 * G2 * G1 - 2 * A2 * B1
    dA2 = -2 * A1 * B1 + 6 * G1 * G1
    dG1 = -4 * A1 * G2 + 12 * A2 * G1
    dG2 = -4 * A1 * G1
    dB1 = -2 * A1 * A2
    dB2 = A1 * A1
    pick = {}
    for name, X, dX in (('q1', A1, dA1), ('q1mt', A2, dA2), ('gt', G1, dG1), ('gt1mt', G2, dG2),
                        ('htt', B1, dB1), ('htt1mt', B2, dB2)):
        if dX > 0:
            pick[name] = arb(X.lower())
        elif dX < 0:
            pick[name] = arb(X.upper())
        else:
            return N2_num(I), False
    return N2_num(pick), True


def N1_parts(I):
    """N' = (2 A2 G1 - G2 A1) / A1^3 (as a ball)."""
    A1, A2, G1, G2 = I['q1'], I['q1mt'], I['gt'], I['gt1mt']
    return (2 * A2 * G1 - G2 * A1) / A1 ** 3


def V_lo_right(D, n0a, n0b, nsa, nsb):
    """lower bound of V_{x0}(s) = (s-x0)^2 I_q[1-t](x0,s) for s >= x0 on the box (nsa >= n0b)."""
    assert nsa >= n0b
    lo = D.avg('q_lo', '1mt', n0b, nsb)
    return ((nsa - n0b) * D.NU) ** 2 * arb(lo.lower())


def V_hi_left(D, n0a, n0b, n):
    """upper bound of V_{x0}(a) for a = n*NU <= x0, x0 in [n0a,n0b]."""
    assert n <= n0a
    hi = D.avg('q_hi', '1mt', n0a, n)
    return ((n0b - n) * D.NU) ** 2 * arb(hi.upper())
