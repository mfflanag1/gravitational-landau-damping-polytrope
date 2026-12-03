# FIXES-codex.md: fixes for the Codex audit of the step-2 chain, and the v6 replays (2026-11-29; not reviewed)

The audit is cross-model run 20261129-173125-aa3c37f2. Its result is in `~/.local/state/cross-model/landau-damping-971343c00370/20261129-173125-aa3c37f2/result.md`. The coordinator's verification is in `review/xmodel/VERIFY-codex-step2-2026-11-29.md`.

**Status.** The v6 code, text fixes, all 12 trace replays (`jobs_v6.tsv`), and all 20 totals (`totals_v6.py`) are complete and hash-frozen (`v6/FREEZE_v6_MANIFEST.sha256`). Pending independent review (`review/REVIEW-FIXES-2026-11-29.md`). The reviewed code, records and texts are unchanged. Everything new lives in `v6/` and in this file. EMBEDDED.md §9 is edited in place only where the audit asks; the pre-edit copy is `v6/EMBEDDED_before_codex_fix_0c2b21d2.md`.

## 1. The v6 code

`v6/` holds copies of the eight trace files that keep their module names: `corner_cert`, `strip_cert`, `band_cert`, `band_cert2`, `band_cert3`, `band_cert4`, `cE_diag` and `cell_trace`.
- **How they are made.** `v6/make_v6.py` builds them from the frozen files. It checks each frozen file's sha256 prefix, and applies literal replacements that must each occur exactly once.
- **Full diff.** `v6/v6_vs_frozen.diff` is the unified diff against the frozen files (153 changed lines, including the QA and REVIEW-MEGA1 copies below).
- **Off-corner programs pinned too (REVIEW-MEGA1 M2).** `v6/boxwise_off.py`, `v6/boxwise_dec.py`, `v6/boxwise_v2.py` and `v6/threshold_cell.py` import the same pinned v3 modules, with asserted hashes. The frozen ones put the live damping/cert (v4) on sys.path.
  - **Bit-identity check:** `v6/threshold_cell.py` rerun on `damping/cert/runs/v3_k3_2_L1024_nr512_ew.npz` (ca6aabf2) gives `v6/logs/repro_threshold_offcorner_v6.json`. It is **bit-identical** to the cited `records_threshold_offcorner_v3ew.json` (CW of M_Σ 0.8508960798484834 and all 7 B_off rows equal).
  - A lattice-building off-corner rerun (`v6/boxwise_off.py` on the T′ nr256 record, 1115 s on Colab) is in Colab request 10.
- **Step-1 pin.** v6 is pinned to the step-1 **v3** sources:
  - `damping/cert/ivl.py` (1f9de5e6) and `arbprep.py` (df484fa7), both unchanged in v4;
  - `damping/cert/src_v3/qeval.py` (643b6577) and `src_v3/kernel.py` (dd47cb23).

  `v6/corner_cert.py` imports these four modules explicitly and asserts each one's path and sha256. Every record lists them under `sources`. The arbprep cache is the same file as before (`arbprep_3_2_cc7ca1c912dfd09e.npz`, content 7d7f04a2).
- **band_cert5.py has no v6 copy.** Its guard is now inside `strip_cert.strip_subcell` (fix S3), so the v6 `band_cert4` includes it.

| id | audit item | where (frozen line) | frozen | v6 |
|---|---|---|---|---|
| M2 | cut-off: one directed step after two RN operations | corner_cert:207 | `up(up(k1 * Tup / self.T0lo) - k2)` | `up(up(up(k1 * Tup) / self.T0lo) - k2)` |
| M2 | (lower analogue) | corner_cert:208, strip_cert:121, band_cert OLD_C/NEW_C | `dn(dn(fdn(1/r) * S["Tlo"] / self.T0hi) - …)` | `dn(dn(dn(fdn(1/r) * S["Tlo"]) / self.T0hi) - …)`; the band_cert patch strings use 1/ζ, ξ/ζ |
| M2′ | the same defect, found by the AST scan (§3) and not listed by Codex | strip_cert:198 | `up(dEm * m_hi / dn(c * dn(c * c)))` | `up(up(dEm * m_hi) / dn(…))` |
| M2′ | 〃 | strip_cert:202 | `up(h3 * Dmax / dn(cE * cE))` | `up(up(h3 * Dmax) / dn(cE * cE))` |
| M2′ | 〃 | band_cert3:143, band_cert4:170 (I1b) | `up(X * sqa / bma)` | `up(up(X * sqa) / bma)` |
| M2′ | the final addition is not rounded | corner_cert:233 | `nd_cell = up(…) + c0` | `nd_cell = up(… + c0)` |
| M2′ | `* 0.5` outside up (exact unless subnormal) | band_cert3:142, band_cert4:169 (I1a) | `up(…) * 0.5` | `up(up(…) * 0.5)` |
| M1 | reductions: `@`, `np.sum`, `np.cumsum` with the 2^-40 allowance | corner_cert:137 (N_B), :233 (nd_cell), :239 (F total); strip_cert:89–90 (E_σ, ∂_aT̃); band_cert3:127–128 (M1E, M2E); band_cert4:66, 71 (`_ub_sum`, `_ub_cumsum`), :148–149 (E1, E2) | `up(up(X @ w) * (1 + 2**-40))` etc. | elementwise directed products, then `sum_dir` (pairwise tree) or `cumsum_dir` (scan), with every addition directed (§2). The allowance is gone. |
| S4 | the threshold driver's far predicate | strip_cert:238 (main) | `far_all = (Tup <= dn(t1min_all - w))` | `… & np.isfinite(S["N"])`, the classifier's test |
| S3 | the diagonal-strip guard was conditional | strip_cert:124 (strip_subcell) | abort only inside the partner branch | unconditional `raise` if any strip box has b0 ≤ a1, before `eps_range` (the band_cert5 guard) |
| S3′ | Lc_lo for negative F′ | band_cert2:52 | `dn(tL * Fp)` | `up(tL * Fp)`, an upper bound of a·F′(a) for F′ ≤ Fp < 0 |
| pin | v4 heads-up | corner_cert:51–55 and the source lists | `damping/cert` | v3, pinned and asserted (above) |

**QA items** (the addendum of `review/xmodel/VERIFY-codex-step2-2026-11-29.md`):
- **Q1. Lc_lo, negative-F′ branch.** Fixed (S3′ above).
  - The branch is unreachable on every kept box in the cited records. kernel.eps_hi gives eps ≤ up(Fp_hi[ia0]·0.5), and a box with eps ≤ 0 is empty (`box_weights`), so a kept box has up(Fp_hi[ia0]·0.5) > 0.
  - In the arbprep cache that every cited record uses (`arbprep_3_2_cc7ca1c912dfd09e.npz`), all 15559 negative Fp_hi values are ≤ −3.58e-5. Then Fp_hi·0.5 < 0, and up() of it stays negative. Hence Fp_hi[ia0] > 0 on every kept box, so the old `dn` branch was never selected and the cited L_lo values are unaffected.
- **Q2. boxwise_v2.box_weights.** `v6/boxwise_v2.py` replaces the inf·0 comment with assertions: no box outside the corner has the factor fb = 0, and the scaled Wb contains no NaN.
  - For the cited off-corner records the invariant holds by construction. fb = 0 exactly on `inside`. Elsewhere fb = _fac(·, 1) > 0, because num = up(e1·up(1 − t)) > 0 for t ≤ x_up < 1, and den > 0 is checked. So inf·fb is computed as inf, never NaN, in the selected branch.
  - Boxes with Wb = inf outside the corner are G1 failures; the step-1 kernel refines them or aborts (`refine_b`).
- **Q3. cell_sum.** `v6/cell_sum.py` additionally asserts that the off-corner record has accum = "ew" and the same lattice (nlat = n_lat) as the trace record.
  - All v6 totals are computed with it (`v6/totals_v6.py`), and all of them pass.
  - The radial nr may differ: the off-corner and trace bounds are separate discretisations, each rigorous.
  - theorem_T_sum.py (Theorem T) reads the threshold off-corner record, which comes from the BLAS-free step-1 `v3_k3_2_L1024_nr512_ew` majorants.
- **Q4. The reduction that needed an error bound.** It is the `np.sum(Fb)` over the box count (6k–60k terms); the `@` products are over n_r − 1 = 255 cells. In v6 every one of them is a directed tree (§2), so neither needs an error model.
- The copies `v6/boxwise_off.py`, `v6/boxwise_dec.py` and `v6/boxwise_v2.py` are pinned to v3 like the rest of v6. They are for new off-band runs; the cited off-corner records are not rerun.

**Platform note.** The band5 A7 guard rerun on the Mac is not bit-identical to the Colab band4 A7 record: 0.12384234177718535 vs 0.12384234177718076, 3.7e-14 relative. The sources and the arbprep cache are identical. T0_lo differs by 1 ulp (4.4611870258304345 on the Mac, …435 on Linux), because the step-1 T0 bound uses libm. Both values are rigorous.

**Not affected.** The off-corner records (`boxwise_off.py`, `boxwise_dec.py`, `boxwise_v2.py`, `threshold_cell.py`) contain no cut-off expression. The scan finds no defect in them: its only hits, `up(W * _fac(tau2, float(n * n)))`, are integer arithmetic inside `float()`. They accumulate through step-1's `kernel.run_columns` in `ew` mode, which Codex says governs them; the v4 fixer verified that the v3 pad is valid. `cell_sum.py` and `theorem_T_sum.py` add exact rationals and round up. The A7 band5 guard rerun (`records_band5_A7_…`) is superseded by the v6 A7 replay.

## 2. Why the v6 reductions are rigorous (M1)

`sum_dir(P, rnd)` adds neighbours pairwise, padding with 0, and rounds every addition with `rnd` = up or dn (`np.nextafter` of the round-to-nearest result). Suppose a ≥ A and b ≥ B, where A and B are exact partial sums. Then up(a + b) ≥ a + b ≥ A + B. By induction over the tree, the root is ≥ the exact sum of the leaves, and the mirror argument holds for dn. The argument uses no error model and no sign condition. It does not depend on BLAS, FMA, threading or numpy's reduction order.

The leaves are directed products, for example `up(up(Shi**2) * D2)` elementwise. IEEE multiplication is correctly rounded, and the one nextafter step covers subnormal results too.

`cumsum_dir` is a Hillis–Steele scan. After the step with offset k, entry i is the directed sum of two directed partial sums over the disjoint ranges ]i − 2k, i − k] and ]i − k, i]. The same induction applies.

The frozen allowance (1 + 2^-40) was sufficient in practice, as the coordinator checked: inner dimensions are ≤ 255 and np.sum is pairwise. It was not proved for the actual execution path, and v6 no longer needs it.

## 3. The rounding scan

`v6/scan_rn_ops.py` walks the AST of each file and lists every `up(…)` or `dn(…)` whose argument holds two or more inexact arithmetic operations outside a nested directed call. Products by 2, 0.5, 4, 8 and 64 count as exact. `v6/scan_rn_undirected.py` lists arithmetic outside any directed call. The outputs for the frozen and the v6 files are in `v6/logs/scan_rn_ops.txt`.

On the frozen files, the hits are:
- the Codex lines (M1, M2);
- the four further double roundings in the table (M2′);
- false positives:
  - the constant `1 + 2**-40`;
  - `(2.0 / J)` with J = 64;
  - `1.0 - tj` and `tj + 1.0 / J` with tj = j/64, which are exact;
  - `up(2.0 / 3.0 + 1e-16)`, which is ≥ 2/3;
  - the integer `n * n` in boxwise.

On v6, only these false positives remain. The undirected scan found the `+ c0` and `* 0.5` lines; everything else it lists is diagnostics (the non-rigorous `S_parts`), index arithmetic or Fractions. The patched sources that band_cert builds from the v6 files (inspect + exact replacement) pass the same scan.

## 4. Replays (old vs v6)

All 12 v6 trace replays in `v6/jobs_v6.tsv` finished on Colab VM `ld-emb9` (`v6/logs/colab_emb9/logs/v6_{a,b,loc}_status.txt` all `ok`, all 14 source/cache SHA-256 hashes verified; unpacked to `v6/logs/colab_emb9b/`). `T`, `Tp` and `A2d` also ran locally on the Mac (`v6/records_v6_{T,Tp,A2d}.json`), and `totals_v6.py` uses those three local records plus the nine Colab records in `v6/logs/colab_emb9b/` (the unused coarse `A6_band2_n80` variant was not in `jobs_v6.tsv`).

**Local vs Colab cross-platform check (`T`, `Tp`, `A2d`):** identical `sources`, 1-ulp Mac vs Linux `libm` difference in `T0_lo`/`T0_hi` (`4.4611870258304345` vs `4.461187025830435`), both rigorous:
- `T`: local `0.04446725025672463` vs Colab `0.04446725025672353` (rel. diff `-2.47e-14`);
- `Tp`: local `0.0734462126306569` vs Colab `0.07344621263065569` (rel. diff `-1.65e-14`);
- `A2d`: local `0.06399331059409417` vs Colab `0.06399331059409273` (rel. diff `-2.25e-14`).

Rel. change = `(v6 − old)/old`. The totals use the same off-corner records, `v6/cell_sum.py` (which also asserts `accum == "ew"` and equal lattices) and `../theorem_T_sum.py` (exact rationals, rounded up). Every v6 trace is lower by `1.76e-12` to `2.30e-12` relative (removal of the `2^-40` allowance), every total is `< 1`, and every 10-digit rounded-up total (`sum_decimal_up_1e10`) is **identical** to the old record (`v6/totals/summary_v6.json`):

| Total | Old trace | v6 trace | Rel. trace | Old total | v6 total | Rel. total | 10-digit ceil | `< 1` |
|---|---:|---:|---:|---:|---:|---:|---:|:---:|
| `T` | 0.0444672502568 | 0.0444672502567 | `-1.76e-12` | 0.955253033827 | 0.955253033827 | `-8.17e-14` | 0.9552530339 | yes |
| `Tp_nr256` | 0.0734462126308 | 0.0734462126307 | `-1.81e-12` | 0.966674545287 | 0.966674545287 | `-1.37e-13` | 0.9666745453 | yes |
| `Tp_nr512` | 0.0734462126308 | 0.0734462126307 | `-1.81e-12` | 0.952001246923 | 0.952001246923 | `-1.39e-13` | 0.9520012470 | yes |
| `Tp_A1_bw0_nr512` | 0.0734462126308 | 0.0734462126307 | `-1.81e-12` | 0.922079697198 | 0.922079697197 | `-1.44e-13` | 0.9220796972 | yes |
| `A2d_nr256` | 0.0639933105942 | 0.0639933105941 | `-1.92e-12` | 0.943930161156 | 0.943930161156 | `-1.30e-13` | 0.9439301612 | yes |
| `A2d_bw0_nr512` | 0.0639933105942 | 0.0639933105941 | `-1.92e-12` | 0.929293966712 | 0.929293966712 | `-1.32e-13` | 0.9292939668 | yes |
| `A2d_dec_nr512` | 0.0639933105942 | 0.0639933105941 | `-1.92e-12` | 0.959946759405 | 0.959946759405 | `-1.28e-13` | 0.9599467595 | yes |
| `A3_nr256` | 0.0691184482317 | 0.0691184482315 | `-2.00e-12` | 0.971734173570 | 0.971734173570 | `-1.42e-13` | 0.9717341736 | yes |
| `A3_bw0_nr512` | 0.0691184482317 | 0.0691184482315 | `-2.00e-12` | 0.956971723105 | 0.956971723105 | `-1.44e-13` | 0.9569717232 | yes |
| `A3_dec_nr512` | 0.0691184482317 | 0.0691184482315 | `-2.00e-12` | 0.987879285686 | 0.987879285686 | `-1.40e-13` | 0.9878792857 | yes |
| `A4_nr256` | 0.0739686999820 | 0.0739686999819 | `-1.99e-12` | 0.988784668380 | 0.988784668380 | `-1.49e-13` | 0.9887846684 | yes |
| `A4b_bw0_nr512` | 0.0739686999820 | 0.0739686999819 | `-1.99e-12` | 0.973932319318 | 0.973932319317 | `-1.51e-13` | 0.9739323194 | yes |
| `A4x_bw0_nr512` | 0.0731242011135 | 0.0731242011134 | `-1.96e-12` | 0.970044657914 | 0.970044657914 | `-1.48e-13` | 0.9700446580 | yes |
| `A5_band2_nr256` | 0.1228981337882 | 0.1228981337879 | `-1.94e-12` | 0.982989242129 | 0.982989242129 | `-2.42e-13` | 0.9829892422 | yes |
| `A5_band2_nr512` | 0.1228981337882 | 0.1228981337879 | `-1.94e-12` | 0.968313334683 | 0.968313334683 | `-2.46e-13` | 0.9683133347 | yes |
| `A5_band4_nr512` | 0.0952370116445 | 0.0952370116443 | `-1.94e-12` | 0.940652212539 | 0.940652212539 | `-1.96e-13` | 0.9406522126 | yes |
| `A6_band2_n160_nr512` | 0.1260594995112 | 0.1260594995110 | `-1.90e-12` | 0.968530830827 | 0.968530830827 | `-2.47e-13` | 0.9685308309 | yes |
| `A6_band4_n80_nr512` | 0.0956446533925 | 0.0956446533923 | `-1.96e-12` | 0.938115984709 | 0.938115984708 | `-2.00e-13` | 0.9381159848 | yes |
| `A6_band3_n160_nr512` | 0.0984830849971 | 0.0984830849969 | `-2.07e-12` | 0.940954416313 | 0.940954416313 | `-2.16e-13` | 0.9409544164 | yes |
| `A7_band4_n80_nr512` | 0.1238423417772 | 0.1238423417769 | `-2.30e-12` | 0.962789744255 | 0.962789744254 | `-2.96e-13` | 0.9627897443 | yes |

## 5. Text fixes

**T1. Lemma H0/H0′: the constant c.** PENDING.md is frozen, so this is an erratum to PENDING.md P3; H0′ (P6) inherits the setting of P3.
- **Setting.** Replace "c = (b − a)Q_h/2" by **c = (b − a)·min(Q_h, Q′_m)/2**.
- **Step 2, first bullet.** "h_p ≥ cx, using Q_{a,b}(σ) ≥ Q_h ≥ min(Q_h, Q′_m) for σ ≤ ½."
- **Step 2, I2 bullet.** Replace the last three sentences with:

  > I2 ≤ √((a − a′)/((b′ − a)Q′_m)) ≤ √(2ΔE·a)/((b − a)Q′_m) ≤ α, because α = 4√(ΔE·a)/((b − a)·min(Q_h, Q′_m)) ≥ 4√(ΔE·a)/((b − a)Q′_m).

- **Code.** strip_cert already uses this c: `c = dn(dn(bma * min(Qh, Qm)) * 0.5)`.
- **Paper.** paper/main.tex:1606 already states c := (b − a)min(Q_h, Q′_m)/2.

**T2. Criterion B, the ±n pairing (EMBEDDED.md §9.2 MF4a and MF4b, §9.5).** Edited in place, as the audit asks. The pre-edit file is `v6/EMBEDDED_before_codex_fix_0c2b21d2.md`.

- **Why.** A single mode gives T f̂(n)conj(Û_f(n)) = −TnΩ|φ′||Û_f(n)|²/(nΩ − ω). Only the ±n sum has the denominator n²Ω² − λ.
- **Check of the constant.** The −n equation gives f̂(−n) = −nΩ|φ′|Û_f(n)/(nΩ + ω). The pair is then −2T n²Ω²|φ′||Û_f(n)|²/(n²Ω² − λ). With |Û_f(n)|² = (S_nG)²/(π²n²) and n²Ω² − λ = (4π²n² − λT²)/T², this equals −8|φ′|c_n(S_nG)².
- **Check of MF4b.** Likewise f̂(n) + f̂(−n) = −8πi n|φ′|c_nS_nG/T, so |φ′|c_nS_nG = (iT/(8πn))(f̂(n) + f̂(−n)).
- **Paper.** paper/main.tex:1505 has the same unpaired sentence ("Each term is a constant multiple of T f̂(n)conj(Û_f(n))"). I have not edited the paper; this is for the paper-integrator.

New text of §9.2, MF4a (verbatim):

> *Absolute convergence (MF4a; ±n pairing corrected after the Codex audit of 2026-11-29).* A single mode is **not** proportional to |φ′|c_n(S_nG)²: the equation gives T f̂(n)conj(Û_f(n)) = −TnΩ|φ′||Û_f(n)|²/(nΩ − ω), with the one-sided denominator nΩ − ω. The −n equation, (nΩ + ω)f̂(−n) = −nΩ|φ′|Û_f(n) (by Û_f(−n) = Û_f(n)), supplies 1/(nΩ + ω), and the pair has the denominator n²Ω² − λ. With |Û_f(n)|² = (S_nG)²/(π²n²) and n²Ω² − λ = (4π²n² − λT²)/T², for n ≥ 1
>
>   |φ′|c_n(S_nG)² = −(1/8)[T f̂(n)conj(Û_f(n)) + T f̂(−n)conj(Û_f(−n))].
>
> Hence ∫|φ′||c_n|(S_nG)² ≤ (1/8)∫T(|f̂(n)||Û_f(n)| + |f̂(−n)||Û_f(−n)|) for each n ≥ 1, and Σ_{n≥1}∫|φ′||c_n|(S_nG)² ≤ (1/8)Σ_{n≠0}∫T|f̂(n)||Û_f(n)| ≤ (1/8)‖f‖_{L²(dxdv)}‖U_f‖_{L²(supp)}/4π² (f ∈ H ⊂ L² since |φ′| is bounded for k ≥ 1). So each n-term and the sum converge absolutely. This is the correct reason; it does not use (II).

New text of §9.2, MF4b (verbatim):

> *The full equation (MF4b).* G(r) = (32π²/r²) Σ_{n≥1} ∫ |φ′| c_n s_n(r;E,L) S_nG(E,L) dE dL, s_n(r;E,L) = sin(2πnθ(r,E,L))·1_{[r−,r+]}(r), where S_nG is integrated first. The (E,L)-integral converges absolutely because, by the same ±n pairing, |φ′|c_nS_nG = (iT/(8πn))(f̂(n) + f̂(−n)) and T(f̂(n) + f̂(−n)) ∈ L¹(dE dL). A single f̂(n) carries the denominator nΩ − ω and is not proportional to c_nS_nG. The kernel ∫|φ′||c_n||s_n(r)s_n(σ)| dEdL itself is **not** absolutely convergent at embedded λ.

New text of §9.5, the compression sentence (verbatim):

> The §4.1 compression statement stands as an equality of compressed forms: 𝒩_λ = ker Im K(λ+i0), and ⟨H, Re K(λ+i0)G⟩ = ⟨H, K̃G⟩ for G, H ∈ 𝒩_λ. Polarized, the corrections are Σ∫|φ′|c_n[D_nG·S_nH(e_n) + D_nH·S_nG(e_n)] + Σ∫S_nG(e_n)S_nH(e_n)PV∫|φ′|c_n dE. They vanish when both arguments lie in 𝒩_λ, but the mixed term survives when only one does, so Re K(λ+i0)G ≠ K̃G for G ∈ 𝒩_λ in general (Codex audit 2026-11-29).
