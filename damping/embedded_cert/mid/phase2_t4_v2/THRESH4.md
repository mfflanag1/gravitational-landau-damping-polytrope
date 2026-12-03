# Bridging the $4\Sigma$ Mode-2 Continuum Threshold ($k = 3/2$ Polytrope, v2)

**Scope.** This document gives the self-contained mathematical specification and audit-hardened v2 certification record of the rigorous bridge across the $n = 2$ continuum threshold $\lambda = 4\Sigma = (2\omega_{\min})^2$ (where $\Sigma = 4\pi^2/T_0^2$, $T_0 = \sup_{D_0} T$), implemented in `damping/embedded_cert/mid/phase2_t4_v2/` with full `v6` rigour and resolving Claude review findings **S4**, **S5**, and **S10** as well as `REVIEW-THRESH4` Minors **M-1..M-7**.

---

## 1. v2 Audit Hardening Summary (Relative to Frozen `phase2_t4`)

1. **Claude S4 & `REVIEW-THRESH4` M-1 (Archived `.npz` Operator Matrices + Zero-BLAS Exact-`Fraction` CW Replay):**
   - `thresh4_cert.certify_cell(..., save_npz=True)` archives `(U_R1, U_Rc, U_K1o, D, cw_v)` alongside every cell JSON and records `npz_path` (relative to `ROOT`) and `npz_sha256` (64-hex SHA-256).
   - `verify_thresh4_tiling.py --replay-npz` independently checks each `.npz` SHA-256, verifies finite non-negative `(U_R1, U_Rc, U_K1o, D)` and strictly positive `cw_v` of exact shape `nr`, constructs $A = \mathrm{up}(\mathrm{up}(D[:, \mathrm{None}] \cdot U_{\mathrm{all}}) \cdot D[\mathrm{None}, :])$ with zero BLAS, and evaluates $\max_i (A v)_i / v_i$ in 100% pure exact Python `Fraction` arithmetic directly from disk (`6/6` bit-exact agreement with stored `cw_exact_up`).
2. **Claude S5 & `REVIEW-THRESH4` M-7 (Explicit Fail-Closed $c_E$ Coverage Preconditions & $N_2 < \infty$):**
   - `phase2_t4_v2/nc_strip.py` (`compute_cE`) enforces fail-closed `Tc > up(fup(xi) * T0_hi)` (both `raise ArithmeticError` and `assert`).
   - `phase2_t4_v2/thresh4_cert.py` (`_build_mode2_corner_trace`) enforces fail-closed `Tc2 > up(fup(xi2) * T0_hi)` and `Tc2 > corner_thr_lo` (both `raise ArithmeticError` and `assert`), verifies `np.all(np.isfinite(S_sub["N_2"][far_i]))` on every far mode-2 box, records `xi2_T0hi`, `corner_thr_lo`, `Tc2_gt_xi2_T0hi`, and `far_inf_N2_max` in `mode2_meta`, and enforces strict `4 <= lam_lo_q < lam_hi_q < 9` for Regime B.
   - `verify_thresh4_tiling.py` independently re-verifies `Tc2 > up(fup(xi2) * T0_hi)` on every Regime-B record.
3. **Claude S10 (NaN-Safe Bounds & Guards):**
   - Added fail-closed `safe_min` / `safe_max` and NaN-guarded `log1p_up` in `phase2_t4_v2/nc_strip.py`; eliminated the latent `min(cE, float(np.min(cEbo)))` NaN-dropping path in `_compute_cE_on_region` with explicit `np.all(np.isfinite(...))` assertions on both refined and outside regions; guarded `sin_inf` and `sin_range_n` against NaN-to-`int64` casts; guarded `dEm == 0` in `bM_H0p`/`bM_H1s` against `0 * inf = NaN`.
4. **`REVIEW-THRESH4` Minors M-2..M-6:**
   - **M-2:** Choice-II `a2II` uses directed `mh <= dn(2.0 * ra0)`.
   - **M-3:** `decimal_ceil10` uses exact integer ceiling `(q.numerator * 10**10 + q.denominator - 1) // q.denominator`.
   - **M-4:** Fail-closed `verify_pinned_mid()` (`if exp is None or got != exp: raise`) pinning self-contained `damping/embedded_cert/mid/phase2_t4_v2/nc_strip.py` (unused `boxwise_v2_mid` removed).
   - **M-5:** `verify_thresh4_tiling.py` enforces `sup_S1_strip >= max(S1_strip)`, `sup_Tr_C2 >= max(Tr_C2)`, `total_decimal_up_1e10 >= tot_q`, and strict disjoint-interior tiling (`prev.hi == cur.lo`, 0 gaps and 0 overlaps).
   - **M-6:** Signed `Lrange` ported to `phase2_t4_v2/nc_strip.py` with `Llo <= Lhi` assertion, and `self._Qc` cleared in `finally` blocks.

---

## 2. Two-Regime Decomposition Across $\lambda = 4\Sigma$

Identical mathematical structure to frozen `phase2_t4/THRESH4.md`:
- **Regime A (`left`, $[\lambda_0, \lambda_1] \subseteq ]1.25\Sigma, 4\Sigma]$, including exact $\lambda = 4\Sigma$):** Mode $n = 2$ is non-resonant ($\Gamma_2 = \emptyset$ since $T < T_0$ on $D_0$), with $\mathrm{inc}_2(p; \lambda) \le \frac{\lambda_1}{16\Sigma}\,\mathrm{inc}_1(p; \Sigma)$ bounded in $U_{Rc}$ via `_refine_b_v6` + Step-1 Prop. 9.3(3) corner majorant (`_corner_rows_v6`), leaving zero mode-2 trace term.
- **Regime B (`right`, $]\lambda_0, \lambda_1] \subseteq ]4\Sigma, 9\Sigma[$ with $\frac{\lambda_1}{4\Sigma}(\xi_2 + \zeta_2)^2 < 1$):** Mode $n = 2$ uses the corner cut-off $\chi_2(T) = \mathrm{clip}((T/T_0 - \xi_2)/\zeta_2, 0, 1)$; off-corner $\{T \le \xi_2 T_0\}$ enters $U_{Rc}$, and corner $\{T > \xi_2 T_0\}$ enters the scalar trace $\mathrm{Tr}\,C_{\lambda, 2}$ on $k_2 \times k_2$ refined boxes (signed mode-2 Lemma F on far boxes with $N_2 < \infty$, mode-2 strip trace with $\chi_{2,\mathrm{lo}} = 1$ and $T_{c,2} > \xi_2 T_{0,\mathrm{hi}}$).
- Both regimes share the identical $\lambda$-independent rest kernel $U_{R1}$ (`n_res = 1`) and mode-1 operator/strip decomposition ($U_{K1o} + S_{\lambda, 1}^{\mathrm{strip}}$).

---

## 3. Certified `L512/nr256` v2 Tiling of `[79/20, 9/2]` (`[3.95Σ, 4.50Σ]`)

All 6 exact-rational cells were recertified locally (`nice -n 10`, shared verified `R1` cache `5a52b853697c...` built once in `1080.7s`, then 3 concurrent processes `[c1,c4]`, `[c2,c5]`, `[c3,c6]` with `save_npz=True`, zero Colab) and verified by `verify_thresh4_tiling.py --replay-npz` (`logs/tiling_verified_L512.json`: `ok: true`, `strict_disjoint: true`, `covers_exact_4Sigma: true`, `npz_replayed_count: 6`):

| Cell | Interval ($\lambda/\Sigma$) | Regime | $(\xi_2, \zeta_2)$ | $T_{c,2} > \xi_2 T_{0,\mathrm{hi}}$ | `cw_replayed_up` (exact-Fr `.npz`) | `sup_S1` | `sup_Tr_C2` | **Total (ceil 10dp)** | Margin | `.npz` SHA-256 (prefix) |
| :--- | :--- | :--- | :--- | :--- | ---: | ---: | ---: | ---: | ---: | :--- |
| `c1` | **`[79/20, 4]`** | `left` | — | — | `0.7499026815` | `0.1336654385` | `0.0000000000` | **`0.8835681200 < 1`** | `0.11643` | `f9fae3434f41` |
| `c2` | **`]4, 102/25]`** | `right` | `(19/20, 1/40)` | `4.39598 > 4.23868` | `0.7482489021` | `0.1438631666` | `0.0173233583` | **`0.9091003903 < 1`** | `0.09090` | `017ad6a09aba` |
| `c3` | **`]102/25, 21/5]`** | `right` | `(23/25, 1/25)` | `4.33152 > 4.10483` | `0.7505333718` | `0.1617556090` | `0.0268196731` | **`0.9390855758 < 1`** | `0.06091` | `b9bdd2368bc9` |
| `c4` | **`]21/5, 43/10]`** | `right` | `(9/10, 1/25)` | `4.27966 > 4.01560` | `0.7433586371` | `0.1553731692` | `0.0290416505` | **`0.9275141889 < 1`** | `0.07249` | `5e67b5031638` |
| `c5` | **`]43/10, 22/5]`** | `right` | `(22/25, 1/20)` | `4.23017 > 3.92636` | `0.7392206818` | `0.1562456144` | `0.0313539570` | **`0.9262718375 < 1`** | `0.07373` | `a3d43156a522` |
| `c6` | **`]22/5, 9/2]`** | `right` | `(17/20, 3/50)` | `4.18215 > 3.79251` | `0.7309059850` | `0.1576168502` | `0.0353105876` | **`0.9230600333 < 1`** | `0.07694` | `da87a89e2692` |

- **Global worst cell:** `records/thresh4_L512_c3_4p08_4p20.json` (`]102/25, 21/5]`), **`total <= 0.9390855758 < 1`** (margin `>= 0.0609144`).
- **Bit-exact agreement with frozen `phase2_t4`:** Every `cw_exact_up`, `sup_S1_strip`, `sup_Tr_C2`, and `total_decimal_up_1e10` matches frozen `phase2_t4` across all 6 cells, now backed by archived `.npz` matrices and zero-BLAS exact-`Fraction` CW replay.

---

## 4. AST Scans, Validation, Tamper Suite & Provenance

- **AST Scans (`v6/scan_rn_ops.py`, `v6/scan_rn_undirected.py`):** **0** double roundings inside `up()`/`dn()`, **0** undirected float bounds across `nc_strip.py`, `thresh4_cert.py`, and `verify_thresh4_tiling.py`.
- **Independent Float Validation (`validate_thresh4.py`, `logs/validate_thresh4_L128.json`):** **0 / 4,283 violations** across all Regime-A and Regime-B checks.
- **Unit & Adversarial Tamper Suite (`verify_thresh4_tiling.py --replay-npz`):** **11 / 11 tampers rejected** (`bogus_arbprep_sha`, `bogus_source_sha`, `cell_gap`, `cell_overlap`, `missing_4Sigma`, `negative_F2`, `subcell_gap`, `S5_Tc2_violated`, `missing_npz`, `npz_sha_mismatch`, and `npz_matrix_tampered_cw_replay` where `U_R1[0,0] += 1e-3` with re-hashed `npz_sha256` is caught directly by exact-`Fraction` CW replay).
- **Exact 64-hex Source & Cache Pins:**
  - `damping/embedded_cert/mid/phase2_t4_v2/thresh4_cert.py`: `4dd7b643d1af2a0bfd53a48129f69f3acbad0fc02f25c3236a9bb3d6594d1ffc`
  - `damping/embedded_cert/mid/phase2_t4_v2/nc_strip.py`: `4f5304f747bd50bfe9e49f200d594827487e45d895c4f589d18b12bc546d394c`
  - `damping/cert/{ivl,arbprep,qeval,kernel}.py`: exact match to frozen Step-1 `v4` (`FREEZE_v4_MANIFEST.sha256`)
  - `arbprep_cache_sha256`: `7d7f04a27a5f82c206b47a59e0e74d70a509a45d1ce2e68929fe3f3f31139663`
  - `r1_cache_content_sha256`: `5a52b853697c27f571f1147b628891d294f3ee11cfb85baec0a8fdb529b4d938`
