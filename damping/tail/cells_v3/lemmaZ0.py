"""Companion Lemma Z0 fallback for origin and near-origin slab boxes (damping/tail/cells/LEMMA_Z0.md).

Invoked ONLY on boxes where the frozen Gate-2 engine (lemmaB.bound) returns inf (specifically the 7 origin /
near-origin boxes entering the n = k slab at the origin-resonance thresholds x_k = (k T_0 / T_min)^2 ~= 29.44 k^2,
k = 1..5). Leaves all non-origin cells bit-for-bit identical to the frozen Gate-2 bundle.

Hardened to full v6 rigour:
  - Read-only imports from frozen Gate-2 modules (dir_ops, lemmaB, trace_cell);
  - Zero double roundings inside up()/dn()/sqrt_up()/sqrt_dn() (verified by scan_cells_ast.py and v6/scan_rn_ops.py);
  - Zero BLAS @, zero 2^-40 / inflation allowances;
  - Explicit positivity guards on every denominator (cE, T_*, Q_*, q_*, K_den, den_S2);
  - MF-1 mixed-box soundness fix (cells_v2): when both `has` (meeting lines M) and `Xpos` (missing lines X) hold on a
    box B, combine post-integration branch bounds via their outward-rounded sum `up(O_M + O_X)` rather than max(O_M, O_X),
    justified by int_{B cap M} f + int_{B cap X} f <= O_M + O_X.
"""
import os
import sys
from fractions import Fraction as Fr

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

import frozen_imports as FI  # noqa: E402, F401
import numpy as np  # noqa: E402
from ivl import up, dn  # noqa: E402
from dir_ops import fup, sqrt_up, sqrt_dn, SQRT2_HI  # noqa: E402
import lemmaB  # noqa: E402

# Outward-rounded scalar constants (all single-rounded or exact Fraction ceilings)
SQRT3_HI = sqrt_up(3.0)
SQRT6_HI = sqrt_up(6.0)
TWO_SQRT2_HI = up(2.0 * SQRT2_HI)
INV_SQRTE_HI = up(1.0 / sqrt_dn(lemmaB.E_LO))
C4_SQRT3_HI = up(4.0 * SQRT3_HI)
C4_SQRT6_HI = up(4.0 * SQRT6_HI)
C4_SQRT3_SQRTE_HI = up(C4_SQRT3_HI * INV_SQRTE_HI)
C8_SQRT3_SQRTE_HI = up(2.0 * C4_SQRT3_SQRTE_HI)
FOUR_3_HI = fup(Fr(4, 3))
TWO_3_HI = fup(Fr(2, 3))
TWO_5_HI = fup(Fr(2, 5))
SIXTEEN_3_HI = fup(Fr(16, 3))
SIXTEEN_SQRT2_HI = up(16.0 * SQRT2_HI)


def strip_moments(b0_in, b1_in):
    """Upper bounds (S2, S3, S5) on B1 - B0, B1^(3/2) - B0^(3/2), B1^(5/2) - B0^(5/2) for 0 <= B0 <= B1."""
    B0 = np.maximum(np.asarray(b0_in, dtype=float), 0.0)
    B1 = np.asarray(b1_in, dtype=float)
    S2 = np.maximum(up(B1 - B0), 0.0)
    B1_32 = up(B1 * sqrt_up(B1))
    B0_32 = dn(B0 * sqrt_dn(B0))
    S3 = np.maximum(up(B1_32 - B0_32), 0.0)
    B1_52 = up(up(B1 * B1) * sqrt_up(B1))
    B0_52 = dn(dn(B0 * B0) * sqrt_dn(B0))
    S5 = np.maximum(up(B1_52 - B0_52), 0.0)
    return S2, S3, S5


def strip_integrals_up(b0_in, b1_in):
    """Individual rigorous upper bounds for the 6 strip integrals over S = {0 <= a <= b, B0 <= b <= B1}:
      I_invsra   >= int_S a^(-1/2) da db          = (4/3) S3
      I_invsrb   >= int_S b^(-1/2) da db          = (2/3) S3
      I_N        >= int_S (a^(-1/2) - b^(-1/2))   = (2/3) S3
      I_invsrab  >= int_S (ab)^(-1/2) da db       = 2 S2
      I_bN       >= int_S b (a^(-1/2) - b^(-1/2)) = (2/5) S5
      I_bNh_d    >= int_S b N_h / delta da db     <= (4/3) S3   (since b N_h / delta < a^(-1/2) for 0 < a < b)
    """
    S2, S3, S5 = strip_moments(b0_in, b1_in)
    return dict(
        I_invsra=up(FOUR_3_HI * S3),
        I_invsrb=up(TWO_3_HI * S3),
        I_N=up(TWO_3_HI * S3),
        I_invsrab=up(2.0 * S2),
        I_bN=up(TWO_5_HI * S5),
        I_bNh_d=up(FOUR_3_HI * S3),
    )


def bound_fallback(ctx, n, idx, tlo_n, thi_n, lam_lo, G, k0, k1, has, Xpos, NB):
    """Lemma Z0 per-box upper bound (without 32 pi^2) on boxes `idx` where lemmaB.bound returned inf.

    Splits Delta E > delta Q_*/4 (Case 1: triangle cap ||s_n(p)||^2 <= N, ||s_n(p')||^2 <= sqrt(2/(a b q_*)))
    versus Delta E <= delta Q_*/4 (Case 2: local segment a' >= a/2, b' <= 3b/2, |d_E theta_t| <= X_a + X_b + Y,
    shells bounded by |s_n(p')| <= 1, and b N_h / delta < a^(-1/2)), then integrates against the Jacobian
    |phi'| (delta Q_a Q_b / 2) <= M_B delta over the strip S = {0 <= a <= b, B0 <= b <= B1} superset of B cap {a < b}.
    """
    from trace_cell import RangeOp
    B = ctx.B
    tL, tH = ctx.tL, ctx.tH
    idx = np.asarray(idx, dtype=int)
    m = idx.size
    if m == 0:
        return np.empty(0, dtype=float), dict(z0_attempted=0, z0_finite=0)
    if n * n >= (1 << 53):
        raise OverflowError("n^2 exceeds exact float64 integer range")
    nf = float(n)
    ia0, ia1, ib0, ib1e = B["ia0"][idx], B["ia1"][idx], B["ib0"][idx], B["ib1e"][idx]
    b0, b1 = tL[ib0], tH[ib1e]
    Tlo, Tup = B["Tlo"][idx], B["Tup"][idx]
    # ---- c_E on the band hull (identical construction to lemmaB.bound)
    cE = np.empty(m, dtype=float)
    order = np.argsort(Tlo, kind="stable")
    for grp in np.array_split(order, min(32, m)):
        if grp.size == 0:
            continue
        Tb = float(Tlo[grp].min())
        band = np.where((B["Tup"] >= Tb) & (B["Tlo"] <= thi_n))[0]
        band = band[np.argsort(B["Llo"][band], kind="stable")]
        pm = np.maximum.accumulate(B["Lhi"][band])
        q1 = np.searchsorted(B["Llo"][band], B["Lhi"][idx[grp]], side="right")
        q0 = np.searchsorted(pm, B["Llo"][idx[grp]], side="left")
        if np.any(q1 <= q0):
            raise ArithmeticError("box outside its own band")
        cE[grp] = RangeOp(B["cE"][band], np.minimum)(q0, q1)
    cE = np.where((cE > 0.0) & np.isfinite(cE), cE, np.nan)
    kap = up(Tup / dn(lam_lo * dn(tlo_n + Tlo)))
    # ---- X-lines (identical to lemmaB.bound, with S10 positive-denominator guards)
    OX = np.zeros(m, dtype=float)
    xi = np.where(Xpos)[0]
    if xi.size:
        ell = np.maximum(up(B["ehi"][idx[xi]] - B["elo"][idx[xi]]), 0.0)
        dL = np.maximum(up(B["Lhi"][idx[xi]] - B["Llo"][idx[xi]]), 0.0)
        kN = up(up(1.5 * kap[xi]) * NB[xi])
        cEx = cE[xi]
        cEx_ok = np.isfinite(cEx) & (cEx > 0.0)
        with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
            lineX = np.where(cEx_ok, up(up(dL * kN) * up(up(2.0 * sqrt_up(ell)) / np.where(cEx_ok, cEx, 1.0))), np.inf)
            elo = B["elo"][idx[xi]]
            d_ptx = dn(np.where(cEx_ok, cEx, 1.0) * sqrt_dn(np.maximum(elo, 0.0)))
            ptx_ok = cEx_ok & (elo > 0.0) & (d_ptx > 0.0)
            ptX = np.where(ptx_ok,
                           up(up(up(B["Jup"][idx[xi]] * B["area"][idx[xi]]) * kN) / np.where(ptx_ok, d_ptx, 1.0)),
                           np.inf)
        OX_v = np.minimum(lineX, ptX)
        OX[xi] = np.where(np.isfinite(OX_v) & (OX_v >= 0.0), OX_v, np.inf)
    # ---- M-lines via Lemma Z0
    OM = np.zeros(m, dtype=float)
    mi = np.where(has)[0]
    if mi.size:
        ia0G, ib1G = B["ia0"][G], B["ib1e"][G]
        ja0 = RangeOp(ia0G, np.minimum)(k0[mi], k1[mi])
        ja0 = np.minimum(ja0, ia0[mi])
        jb1 = RangeOp(ib1G, np.maximum)(k0[mi], k1[mi])
        jb1 = np.maximum(jb1, ib1e[mi])
        oa, ob = lemmaB.osc(ctx, ja0, ia1[mi], ib0[mi], jb1)
        Qs = lemmaB.Qlow(ctx, ia1[mi], jb1, np.ones(mi.size))
        qstar = ctx.K.A["qn_lo"][ib1e[mi]]
        Ts = Tlo[mi]
        B0 = np.maximum(b0[mi], 0.0)
        B1 = b1[mi]
        cEm = cE[mi]
        kapm = kap[mi]
        ok = ((cEm > 0.0) & np.isfinite(cEm) & (Ts > 0.0) & (Qs > 0.0) & (qstar > 0.0)
              & (B1 > 0.0) & (B1 >= B0) & np.isfinite(oa) & np.isfinite(ob)
              & (oa >= 0.0) & (ob >= 0.0) & np.isfinite(kapm) & (kapm >= 0.0))
        Qs_s = np.where(ok, Qs, 1.0)
        Ts_s = np.where(ok, Ts, 1.0)
        qs_s = np.where(ok, qstar, 1.0)
        cE_s = np.where(ok, cEm, 1.0)
        with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
            Q32_lo = dn(Qs_s * sqrt_dn(Qs_s))
            K_den = dn(Ts_s * Q32_lo)
            K = up(1.0 / np.where(K_den > 0.0, K_den, 1.0))
            K2 = up(up(oa + ob) / dn(2.0 * Qs_s))
            nK = up(nf * K)
            nK2 = up(nf * K2)
            pi_nK = up(ctx.pi_hi * nK)
            pi_nK2 = up(ctx.pi_hi * nK2)
            Ca = up(up(C4_SQRT3_SQRTE_HI * pi_nK) + up(TWO_SQRT2_HI / Qs_s))
            Cb = up(up(C8_SQRT3_SQRTE_HI * pi_nK) + up(1.0 / Qs_s))
            Ch = up(C4_SQRT6_HI * pi_nK)
            Cy = up(C4_SQRT3_HI * pi_nK2)
            S2, S3, S5 = strip_moments(B0, B1)
            c_S3 = up(up(up(SIXTEEN_3_HI / Qs_s) + up(FOUR_3_HI * up(Ca + Ch))) + up(TWO_3_HI * Cb))
            term_S3 = up(c_S3 * S3)
            den_S2 = dn(Qs_s * sqrt_dn(qs_s))
            c_S2 = up(SIXTEEN_SQRT2_HI / np.where(den_S2 > 0.0, den_S2, 1.0))
            term_S2 = up(c_S2 * S2)
            term_S5 = up(up(TWO_5_HI * Cy) * S5)
            I_tot = up(up(term_S3 + term_S2) + term_S5)
            pref = up(B["MB"][idx[mi]] * up(kapm / cE_s))
            OZ = up(pref * I_tot)
        ok_fin = ok & (K_den > 0.0) & (den_S2 > 0.0) & np.isfinite(OZ) & (OZ >= 0.0)
        OM[mi] = np.where(ok_fin, OZ, np.inf)
    # MF-1 fix: O_M bounds int_{B cap M} f and O_X bounds int_{B cap X} f AFTER integration.
    # For mixed boxes (has & Xpos), int_B f = int_{B cap M} f + int_{B cap X} f <= up(O_M + O_X).
    # Single-branch boxes retain O_M (has & ~Xpos), O_X (~has & Xpos), or 0.0 (neither).
    out = np.where(has & Xpos, up(OM + OX), np.where(has, OM, np.where(Xpos, OX, 0.0)))
    out = np.where(np.isfinite(cE) & (cE > 0.0) & (out >= 0.0), out, np.inf)
    diag = dict(z0_attempted=int(m), z0_finite=int(np.isfinite(out).sum()))
    return out, diag
