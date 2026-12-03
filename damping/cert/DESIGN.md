# Interval kernel-majorant certificate: no eigenvalue of A_odd in ]0, Σ[

Date: 2026-11-29. Model: f0 = (E0 − E)_+^k with κ = 1, k ∈ {3/2, 7/4, 2} (`--k`). All κ follow by scaling (§1, item 5). Notation: paper `paper/main.tex`, SCOPE `damping/SCOPE.md`, rehearsal `damping/rehearsal/REHEARSAL.md`.

**Status.** Certified, G1 only, no use of Theorem 1.3(b), with `--accum ew` on the post-cross-model sources v4 (§10). In v4 with `--accum ew`, the rigorous path makes no BLAS or LAPACK call; `eigh` and the power steps only propose the CW vector. Sums of non-negative terms in the accumulation and in the phase profiles use the summation-order-independent Higham γ_m bound (`ivl.py`), and the final CW quotient and Frobenius bound use directed rounding only (§10.3).
- k = 3/2: ‖M_Σ‖ ≤ 0.85090 (1024², nr = 512; `runs/v4_k3_2_L1024_nr512_ew.json`, 0.8508960785693342);
- k = 7/4: ‖M_Σ‖ ≤ 0.76301 (1024², nr = 256; `runs/v4_k7_4_L1024_nr256_ew.json`, 0.7630036642683782);
- k = 2: ‖M_Σ‖ ≤ 0.71477 (1024², nr = 256; `runs/v4_k2_L1024_nr256_ew.json`, 0.7147613748249585).
Every run from 256²/nr = 128 up certifies. The v4 records are in §10.7. The v3 records of §9 (including the earlier k = 7/4 figures 0.7859 at 512² and 0.76301 at 1024² from Colab) remain valid upper bounds. v4 is lower than v3 by 2e-10 to 1.5e-9 relative (§10.6).

**Review.** The independent adversarial review `review/REVIEW-GAPCERT-2026-11-29.md` checked the sources ivl 1f9de5e6, arbprep 7fd8f8ae, qeval 3adc6f34, kernel 659a9d42 and run 261d9149. It found no mathematical error and reproduced k = 2 L256 bit for bit. It also re-derived the kernel normalisation (§1) and ran an independent kernel check (0 violations, max ratio 0.90). Its should-fix items S1–S6 are applied in the current sources (§9). The headline records were rerun with them and `--accum ew` (§9). A cross-model (Codex) source audit on 2026-11-29 found two code paths that could emit an invalid certificate: the combiner did not check the command line against the parts, and wsub = 0 was accepted. It also found two unstated rigour preconditions: the BLAS `A @ v` in the CW quotient and the 4-ulp pad. None affects a cited record. All four are fixed in v4 (§10).

**Provenance (review M1).** `runs/k3_2_L256_nr128.json` (v1) and `runs/k3_2_L64_nr32.json`, `runs/k3_2_L128_nr64.json` were made with an earlier kernel.py (146ce1f4…). They are **superseded** and appear below only as convergence data; they must not be cited.

### Results (records `runs/*.json`; bound = rigorous upper bound of ‖M_Σ‖; float targets 0.80 at k = 3/2 and 0.645 at k = 2)

| k | lattice | nr | bound | λ_max(DŪ_abD) | ‖(c)+tail‖_HS | float λ of part (a) / (b) | boxes / (b) rows / corner rows | wall time (load 190–270, 14 cores shared) |
|---|---|---|---|---|---|---|---|---|
| 3/2 | 16² | 8 | 8.633 | 8.486 | 0.153 | 6.45 / 2.62 | 85 / 1805 / 13 | ~100 s, 1 proc |
| 3/2 | 32² | 16 | 3.041 | 2.982 | 0.061 | 2.36 / 0.97 | (validation runs) | — |
| 3/2 | 64² | 32 | 1.592 (superseded sources) | 1.559 | 0.035 | 1.20 / 0.53 | 1211 / 6542 / 120 | 279 s, 1 proc |
| 3/2 | 128² | 64 | 1.142 (superseded sources) | 1.118 | 0.025 | 0.85 / 0.38 | 4745 / 13512 / 120 | 203 s, 3 procs |
| **3/2** | **256²** | **128** | **0.96608** | 0.94587 | 0.0207 | 0.714 / 0.325 | 18793 / 33403 / 153 | 705 s, 2 procs (v2; v1 superseded) |
| 3/2 | 256² | 128 | 0.96608 (`--accum ew`, no BLAS) | — | — | — | same | 801 s, 1 proc |
| **2** | **256²** | **128** | **0.84304** | 0.83387 | 0.0106 | 0.773 / 0.110 | 17832 / 48136 / 9 | 567 s, 2 procs |
| **3/2** | **512²** | **256** | **0.88794** | 0.86958 | 0.0188 | 0.655 / 0.299 | 74773 / 98626 / 153 | 1018 s, 1 proc |
| **2** | **512²** | **256** | **0.74150** | 0.73329 | 0.0094 | 0.677 / 0.100 | 70929 / 124170 / 53 | 737 s, 2 procs |
| **3/2** | **1024²** | **256** | **0.86539** | 0.84754 | 0.0183 | 0.639 / 0.290 | 298331 / 321246 / 181 | 596 s, 2 procs |
| **3/2** | **1024²** | **512** | **0.85090** | 0.83341 | 0.0179 | 0.627 / 0.287 | 298331 / 321246 / 181 | 720 s, 2 procs |
| **2** | **1024²** | **256** | **0.71476** | 0.70682 | 0.0090 | 0.652 / 0.096 | 282962 / 334869 / 117 | 1455 s, 1 proc |

All rows use nphi = 512, N = 16, wsub = 1, φ levels (256, 2048, 16384) for box periods and 2^18 for T0, gap_tol = 0.1, refine_depth = 6. T0 ∈ [4.461187, 4.461773] at k = 3/2 and [8.366433, 8.367974] at k = 2.

Records made with the final sources (all with the same source sha256):
- k = 3/2: `runs/k3_2_L1024_nr512.json` (best), `runs/k3_2_L1024_nr256.json`, `runs/k3_2_L512_nr256.json`, `runs/k3_2_L256_nr128_v2.json`, and `runs/k3_2_L256_nr128_ew.json`. The `_ew` record is the same certificate with elementwise accumulation instead of BLAS, and agrees with v2 to 1e-14.
- k = 2: `runs/k2_L1024_nr256.json` (best), `runs/k2_L512_nr256.json`, `runs/k2_L256_nr128.json`.

`runs/k3_2_L256_nr128.json` (v1) and the 64²/128² records were made with kernel.py 146ce1f4, before the last rounding fixes of §5 (≤ 1e-14 effect). They are superseded (review M1) and kept for the convergence table only. Wall times are on a shared Mac whose load average was 170–270 on 14 cores, so each process got roughly 10–40 % of a core.

### Validation (floating point, not part of the proof; `logs/`)
- `check_qt.py` (`logs/check_qt_k3_2.txt`): 60 random node pairs. Float T, Q (at random σ, σ = 0, 1, 1e-9, 1 − 1e-9, ½), t(φ) and t̄(φ) all lie in the rigorous enclosures (0 violations).
- `validate.py` (`logs/validate_k3_2_final.jsonl`, final code), 16² and 32² lattices:
  - θ: 0 violations in 22,157 samples (random orbits in every box × random r in every reached cell).
  - Box densities: every float value is ≤ the rigorous one. The max float/rigorous ratio is 0.71 at 16², 0.87 at 32² for part (a), and 0.56 / 0.75 for part (b) on G1 boxes.
  - T: 0 violations.
  - Kernel: |float point kernel| ≤ Ū_ij e_i e_j at 3 × 3 points of every cell pair. The max ratio is 0.24 at 16² and 0.46 at 32², i.e. 0 violations.
  - The rigorous bound is ≥ the float μ1 (0.80).
- `check_corner.py` (`logs/check_corner_*.txt`): corner rows. The float integral of the n = 1 density over each corner sub-box is ≤ the rigorous total, and T0 − T ≥ c1 a + c2'ε(b−a) holds at the quadrature points. On the 64² lattice: k = 3/2, 120 corner boxes, max float/rigorous = 0.880, min (T0 − T)/(c1a + c2'ε(b−a)) = 1.066; k = 2, 8 corner boxes, 0.902 and 1.049.

---

## 0. What is certified

Let K̃(r,σ) be the symmetric L²(dr) Mathur kernel at λ = Σ = 4π²/T0² (SCOPE §1, §3.4):

  K̃(r,σ) = (32π²/(rσ)) ∫ |φ'(E)| Σ_{n≥1} c_n(T) sin(2πnθ(r)) sin(2πnθ(σ)) 1{r,σ ∈ [r−,r+]} dE dL,  c_n = T/(4π²n² − ΣT²).

The programme produces a non-negative step kernel Ū on r-cells C_0,…,C_{nr−1} and weights e_0 = 1 on C_0, e_c = 1/r on C_c (c ≥ 1), such that

  |K̃(r,σ)| ≤ Ū_ij e_i(r) e_j(σ)  for r ∈ C_i, σ ∈ C_j (a.e.).  (0.1)

Then, by Cauchy–Schwarz on each cell, |⟨f, K̃g⟩| ≤ Σ_ij Ū_ij D_i‖f‖_{C_i} D_j‖g‖_{C_j}, with D_c = ‖e_c‖_{L²(C_c)}: D_0 = √ρ_1 and D_c² = 1/ρ_c − 1/ρ_{c+1}. Hence

  ‖K̃‖ ≤ λ_max(D Ū D) ≤ max_i (D Ū D v)_i / v_i  for any v > 0  (Collatz–Wielandt; D Ū D is symmetric and ≥ 0).  (0.2)

The record reports three rigorous upper bounds of ‖K̃‖ and certifies with the smallest:
- `bound_combined` = CW bound of D(Ū_a + Ū_b + Ū_c + Ū_tail)D;
- `bound_ab_plus_HSct` = CW(D(Ū_a+Ū_b)D) + ‖D(Ū_c+Ū_tail)D‖_F (the form the lead asked for: op norm of the non-negative part plus HS norm of the signed part);
- `bound_ab_plus_opct` = CW(D(Ū_a+Ū_b)D) + CW(D(Ū_c+Ū_tail)D).
All three are valid because |K̃| ≤ (a) + (b) + |(c)| + |tail| pointwise and each Ū_x majorises its part in the sense (0.1).

---

## 1. Functional-analytic argument (from ‖K̃_Σ‖ < 1 to "no eigenvalue in G")

References: HRS22 = arXiv:2102.11672v2; thesis = Straub's thesis (see SCOPE §1).

1. *Reduction.* If λ ∈ G = ]0, Σ[ is an eigenvalue of A_odd, then 1 is an eigenvalue of Q_λ (HRS22 Lemma 8.1; λ ∉ σ_ess(A) since inf σ_ess = Σ, paper (F2)), hence of M_λ (HRS22 Lemma 8.10, same non-zero eigenvalues). So ‖M_λ‖ ≥ 1. We show ‖M_λ‖ ≤ ‖K̃_Σ‖ < 1 for every λ ∈ G, which excludes eigenvalues in G. (A_odd ≥ λ_1 > 0 by paper (F3), so λ ≤ 0 does not occur.) Only this easy direction of HRS22 Thm 8.11(a) / thesis Thm 5.3.1 is used.
2. *Termwise monotonicity.* On D0, T < T0 (Theorem 1.3(a), certified at k = 3/2 and k = 2), so 4π²n² − ΣT² > 0 for all n ≥ 1, and for 0 < λ < Σ: 0 < c_n(λ) := T/(4π²n² − λT²) ≤ c_n(Σ). The quadratic form of M_λ is (HRS22 (8.34), Rem. 8.12)
   ⟨G, M_λG⟩_{F1} = 32π² Σ_n ∫ |φ'| c_n(λ) (∫ sin(2πnθ) G̃/r dr)² d(E,L),  G̃ = rG ∈ L²(dr).
   Each term is non-negative and increasing in λ, so ⟨G, M_λG⟩ ≤ q_Σ(G), the same expression with c_n(Σ). No limit λ ↑ Σ is needed; the comparison is termwise at each λ < Σ.
3. *q_Σ is the form of K̃.* For G̃ ∈ C_c^∞(]0,R[) the function |G̃(r)|/r is bounded, and
   Σ_n ∫ |φ'| c_n(Σ) d(E,L) ≤ ∫ |φ'| [c_1(Σ) + T/(4π²) Σ_{n≥2} 1/(n²−1)] d(E,L) < ∞.
   The n = 1 term is finite by the corner analysis of §4.2: the integral of |φ'| T/(4π²(1 − T²/T0²)) over every orbit box is bounded by the quantities computed in `kernel.corner_rows` and `box_weights`, which are finite. Hence the triple integral (orbits × r × σ) converges absolutely, and Fubini gives q_Σ(G) = ⟨G̃, K̃G̃⟩_{L²(dr)}.
4. *Conclusion.* By (0.1)–(0.2), q_Σ(G) ≤ B‖G̃‖² = B‖G‖²_{F1} on the dense set C_c^∞, where B is the certified bound. M_λ is bounded, self-adjoint and non-negative (HRS22 Lemma 8.8, Rem. 8.12), so ‖M_λ‖ = sup ⟨G, M_λG⟩/‖G‖² over a dense set ≤ B. If B < 1, A_odd has no eigenvalue in ]0, Σ[.

This removes the need for thesis Thm 5.3.3 (eigenvalue count via HS²) and for any monotone-convergence statement about M_λ as λ ↑ Σ.

**Normalisation.** The kernel normalisation was re-derived independently from the proof of HRS22 Prop. 8.6 ((8.12), (8.16)–(8.18), Rem. 8.12 (8.34)). The derivation covers the factor 32π², d(E,L) as Lebesgue measure in (E, L = |x×v|²), the Jacobian dE dL = (b−a)Q(a)Q(b)/2 da db, θ measured from r−, and |φ'| = kε^{k−1} consistent with `steady.py`; see `review/REVIEW-GAPCERT-2026-11-29.md` §1. An independent Nyström computation (review §4.5) reproduces the probe's traces to 4 digits.

5. *All κ (review S1).* Paper Lemma `lem:rescale` (main.tex §8, with c_ω = κ^{k−1} for polytropes) shows that g ↦ g̃(ax, v/b) multiplies ‖g‖² by c_ω(b/a)³, and multiplies both ‖Dg‖² and the coupling form by (ab)²c_ω(b/a)³. It also gives T = T̃/(ab). Hence A_κ is unitarily equivalent to (ab)²A_1 on the odd subspace, and Σ_κ = 4π²/sup²T = (ab)²Σ_1. The statement "A_odd has no eigenvalue in ]0, Σ[" is therefore independent of κ, and κ = 1 suffices.

---

## 2. Rigorous ingredients

### 2.1 Steady state and q (Arb, `arbprep.py`)
- y, m on r_j = j r_end/n: `cert3/steady.solve` (paper Lemma 8.5). k = 3/2: n = 32,000, r_end = 1.0727 (the edge_sup grid). k = 2: n = 32,000, r_end = 1.6836.
- Cell bounds qL[c] ≤ q ≤ qH[c] and q1L[c] ≤ |q'| on [t_c, t_{c+1}], t = r²: `period/cert/qbounds.QBounds` (PROOFS.md §9 ingredient 2; Lemma A11 for |q'|).
- *Convexity* of q (|q'| non-increasing, paper Lemma `lem:qprime`, every polytrope) gives second-order bounding functions:
  - upper q_U = chord through U_c ≥ q(t_c), U_{c+1} ≥ q(t_{c+1}) (a convex function lies below its chords), U_j = min_{i≤j} qH[i] (q is non-increasing);
  - lower q_L = tangent at t_{c+1}: q(t) ≥ q(t_{c+1}) + |q'(t_{c+1})|(t_{c+1} − t) ≥ qL[c] + q1L[c](t_{c+1} − t).
  Prefix integrals P0 = ∫_0^{t_j} q_X and P1 = ∫_0^{t_j} t q_X are exact in Arb (the pieces are linear).
- F(s) = 2s y(√s): F_lo, F_hi at nodes; F'(t_j) = 2y − m/r ≤ 2yH_j − mL_j/r_j; concavity gives max_{cell} F ≤ F_hi(t_c) + max(F'(t_c), 0)Δt_c.
- R ≥ r_{surf_lo}, M ≤ mH[n]. All Arb values are rounded outward to float64 (`f_dn`, `f_up`).

### 2.2 Q_{a,b}(s) at node pairs (`qeval.QE.Q`)
Q = 2/(b−a)·[left/(s−a) + right/(b−s)] with left = ∫_a^s (t−a)q, right = ∫_s^b (b−t)q (paper Lemma 4.2(i)). Full cells use the prefix sums; the cell containing s uses the closed-form integral of the linear piece. Upper bounds integrate q_U over a superset of each region, lower bounds q_L over a subset; the cell index is chosen from s_hi or s_lo accordingly. The partial width is capped at the lower cell-width bound dL, so the upper value adds a pad: v3 used q(0)·(b−a)·4 ulp, v4 uses q(0)·(b−a)·up(dH − dL) of the selected cell (§10.4). The result is intersected with q(b) ≤ Q ≤ q(a). Monotonicity in σ (Lemma 4.2(ii)) turns float bounds σ_lo ≤ σ_m ≤ σ_hi of σ_m = sin²(mπ/2M) (Arb) into Q(σ_m) ≤ Q_U(σ_lo) and Q(σ_m) ≥ Q_L(σ_hi).

Float layer: IEEE round-to-nearest for + − × / √, with `np.nextafter` after each operation in the needed direction (`ivl.py`). No numpy transcendental is used. Sums of many non-negative terms are inflated by 1 + 2γ_m (Higham §3.1, valid for any summation order, blocked BLAS and FMA, not Strassen).

### 2.3 Phase functions and the period (`qeval.QE.profiles`, `T_bounds`)
t(φ) = ½∫_0^φ Q^{-1/2}, t̄(φ) = ½∫_φ^π Q^{-1/2}, T = 2(t + t̄) = T̃(a,b). On the φ-cell [φ_m, φ_{m+1}] (uniform, M cells), Q(σ_{m+1}) ≤ Q ≤ Q(σ_m), so ½Δφ/√Q_U(σ_m) ≤ ∫ ≤ ½Δφ/√Q_L(σ_{m+1}). Cumulative sums from both ends give t_L, t_U, t̄_L, t̄_U at the nodes; T ∈ [2Σ lower, 2Σ upper]. Degenerate pairs (b ≤ a) use Q ∈ [q(b), q(a)]. The rectangle error is Δφ·(f(π) − f(0)), f = Q^{-1/2}, so the T bound is first order in 1/M. M is chosen adaptively per box (256 → 2048 → 16,384) where the gap needs it, and M = 2^18 for T0.

- **T0.** T0 = T̃(0,R²) ∈ [T̃_L(0, t_{surf_lo}), T̃_U(0, t_{surf_hi})] (Lemma 4.2(iii)), intersected with the edge_sup record's T0⁻.
- **Validation** (`check_qt.py`, 60 random node pairs, k = 3/2): no violation of float T, Q, t, t̄. At M = 16,384 the T bounds have relative width ≤ 1.5e-4.

### 2.4 θ enclosures on (orbit box, r-cell) (`Kernel.theta`)
For fixed φ, t(φ) and t̄(φ) are non-decreasing in a and b (Lemma 4.2(ii)), and θ = t/T = ½ t/(t + t̄) is increasing in t and decreasing in t̄. For a box with lower corner P0 = (a0,b0) and upper corner P1 = (a1,b1) and φ ∈ [φ_k, φ_{k+1}]:

  θ ≥ ½ t_L(φ_k;P0)/(t_L(φ_k;P0) + t̄_U(φ_k;P1)),  θ ≤ ½ t_U(φ_{k+1};P1)/(t_U(φ_{k+1};P1) + t̄_L(φ_{k+1};P0)).

This is sharper than both one-sided forms of the rehearsal, t_L/T_U and ½ − t̄_U/T_L (proof: with x = t_L, y = t̄_L ≤ z = t̄_U, ½x/(x+z) − (x+y−z)/(2(x+y)) = z(z−y)/(2(x+z)(x+y)) ≥ 0, and t_L + t̄_U ≤ T_U/2). r² = a(1−σ) + bσ is increasing in a, b and σ, so the φ-cells that can meet C_c form an interval [k_min, k_max], found by searchsorted on the σ-tables. θ on (box, cell) is [suffix-min θ_lo at k_min, prefix-max θ_hi at k_max]. The suffix-min and prefix-max make this rigorous without relying on monotonicity of the rounded values in k.

### 2.5 Angular factors
- (a) θ_<(1 − 2θ_>) ≤ θ_hi(i)(1 − 2θ_lo(j)) for i < j (rank one). On diagonal cells: min(θ_hi(1−2θ_lo), max_{[θ_lo,θ_hi]} x(1−2x), 1/8).
- (b) sin(2πθ) ≥ 0 on [0, ½]. sup over [θ_lo, θ_hi] from an Arb table of |sin(πm/K)|, K = 2^15. The interval is rounded outward to the grid k/(2K) (exact float ops), a peak inside is detected by integer arithmetic, and otherwise the maximum is at an endpoint, since |sin| has no interior maximum between peaks.
- (c) |sin(2πnθ)| by the same table (index n·k mod K). Tail n > N: |sin sin| ≤ 1, Σ_{n>N} 1/(n²(n²−1)) ≤ −½ log((N−1)/(N+1)) − 1/N.

---

## 3. Orbit boxes, measure and the 1/(rσ) factor (`Kernel.reach`)

Boxes are rectangles in (a, b) = (r−², r+²) with corners on a lattice ρ_0 = 0 < ρ_1 < … < ρ_nlat = r_{surf_hi} of steady-state nodes (nearly uniform in r). Kernel cells are unions of n_lat/nr lattice intervals, so orbit-box edges and cell edges coincide. The domain D = {a < b ≤ β(a)} is not resolved by the lattice. Each box is clipped to b ≤ β̄(a0), where β̄(a) is the first node t_J > a with F_hi(t_J) ≤ F_lo(a); then β(a) ≤ β(a0) ≤ β̄(a0) (paper Lemma 5.1(i)). Boxes with ε_hi ≤ 0 are discarded.

d(E,L) = (b−a)Q(a)Q(b)/2 da db (Jacobian from paper Lemma dT(ii); checked in SCOPE §2.5). For r < σ (r ∈ C_i, σ ∈ C_j, i < j) an orbit contributes iff a ≤ r² and b ≥ σ², so the box contributes at most

  W_B · A_B(i,j) · (min(r², a1) − a0)_+ · (b1 − max(σ², b0))_+ / (rσ),

with W_B = sup of the density over the box and A_B the angular sup. With e_c = 1/r (c ≥ 1): α_B(i) = (min(ρ_{i+1}², a1) − a0)_+ and β_B(j) = (b1 − max(ρ_j², b0))_+. On C_0 (e_0 = 1): α_B(0) = sup_{r≤ρ_1}(min(r²,a1) − a0)_+/r = (min(ρ_1²,a1) − a0)_+/min(ρ_1, √a1). Diagonal cells: δ_B(c) = α_B(c)β_B(c) (c ≥ 1), and δ_B(0) = [(min(ρ_1²,a1) − a0)_+/min(ρ_1², a1)]·(b1 − b0), using 1/σ ≤ 1/r. The factor 1/(rσ) is therefore exact through D, with no r → 0 analysis. Cell 0 is bounded because the a-measure of orbits reaching r is ≤ r² (the rehearsal's measure fractions, here exact). Each box is rank one, so Σ_B is a matrix product of non-negative matrices.

---

## 4. Weights (`Kernel.box_weights`, `corner_rows`)

Densities per da db, all upper bounds over the (sub)box [a0,a1] × [b0,b1e], b1e = min(b1, β̄(a0)):
- ε = (F(b) − F(a))/(2(b−a)) ≤ min(F'(a0)/2, (max_{[b0,b1e]}F − min(F(a0),F(a1)))/(2(b0 − a1))). The first holds because ε is half the mean of F' over [a,b] and F' is decreasing.
- |φ'| = k ε^{k−1}: (3/2)√ε, (7/4)√ε·√√ε or 2ε, using only correctly rounded sqrt. k ≥ 1 is needed. Other k are rejected, because no pow is allowed in the float layer.
- (b−a) ≤ b1e − a0; Q(a) ≤ Q_{a0,b0}(a0), Q(b) ≤ Q_{a0,b0}(b0) (non-increasing in a, b).
- T ≤ T_U := min(T̃_U(a1, b1e), T0_U) (**G1**: Lemma 4.2(iii); T ≤ T0 is Theorem 1.3(a)); τ = T/T0 ≤ min(T_U/T0_L, 1).
- (a): W_a = W_0 T_U/4. (c)_n: W_0 T_U τ²/(4π²n²(n² − τ²)). Tail: W_0 T_U c_tail/(4π²). W_0 = |φ'|(b−a)Q(a)Q(b)/2.
- (b), G1 boxes: gap = 1 − T²/T0² ≥ 1 − τ_U² > 0 if T̃_U(a1,b1e) < T0_L. Then W_b = W_0 T_U τ_U²/(4π² gap).

### 4.1 Refinement of part (b)
Boxes where G1 fails (along the top-energy edge near the corner) are split into four in node indices, up to depth `refine_depth`. G1 boxes with gap < `refine_gap` are split when the children's total is below `refine_gain` × the parent's. Children inherit the parent's θ-bounds (subsets). A box that fails G1 and cannot be split, or is still failing at maximum depth, aborts the run, which then certifies nothing.

### 4.2 Corner majorant (paper Prop. 9.3(3))
Certified constants (edge_sup records, rounded outward by two ulps): on [0,A] × [B0,B1], B1 ≥ R², ∂_aT̃ ≤ U_a, ∂_bT̃ ≥ L_b, |β'| ≥ ℓ, so g(a) = T̃(a,β(a)) ≤ T0 − c1 a with c1 = L_bℓ − U_a, and T̃(a,b) ≤ g(a) − L_b(β(a) − b). Also F(b) − F(β(a)) = 2ε(b−a) and |F'| ≤ M/R on [b, β(a)] ⊂ [s*, R²] (F concave, F'(R²) = −M/R), so β(a) − b ≥ 2ε(b−a)R/M. Hence on the corner region

  T0 − T ≥ c1 a + c2' ε (b−a),  c2' = 2 L_b R/M,  1/(1−τ²) ≤ T0_U²/((T0 − T)(T0_L + T_L)).

The corner region used is [0, A_lo] × [B0', R²] with B0' = β̄(node ≤ A) ≥ β(A) ≥ B0 (the record's B0 is a node ≤ β(A)), so it lies inside the certified box.

*Containment in the certified derivative rectangle (QA addendum 2026-11-29).* The rectangle comes from `period/cert/edge_sup.py:127–132`: A = t[i0], B0 = t[B0_idx] with B0_idx the last node right of s_max with F_lo ≥ F_hi(A), and B1 = t[surf_hi]. These satisfy:
- B0 ≤ β(A), since F(t_{B0_idx}) ≥ F_lo ≥ F_hi(A) ≥ F(A) = F(β(A)) and F decreases right of s*;
- B1 ≥ R², since surf_hi is a node with yH < 0.

The kernel defines i_A = max{i : tH[i] ≤ A_lo} with A_lo ≤ A (the record's A rounded down), and B0' = t_H[β̄(i_A)]. Here β̄(i) is a node with β(t_i) ≤ t_{β̄(i)} (paper Lemma 5.1(i), `Kernel.bbar`). β is decreasing, so

  B0' ≥ β(t_{i_A}) ≥ β(A) ≥ B0.

A corner box (`tH[ia1] ≤ A_lo`, `ib0 ≥ iB0`) contains only orbits with 0 ≤ a ≤ A and B0' ≤ b ≤ β(a) ≤ β(0) = R² ≤ B1. The two paths along which the derivative bounds are integrated therefore lie in [0, A] × [B0, B1]:
- the vertical segment {a} × [b, β(a)] ⊂ [0, A] × [B0', R²], which gives T̃(a, b) ≤ g(a) − L_b(β(a) − b);
- the edge {(a', β(a')) : 0 ≤ a' ≤ a} ⊂ [0, A] × [β(A), R²], which gives g(a) ≤ g(0) − c1 a with g(0) = T̃(0, R²) = T0.

Also [b, β(a)] ⊂ [B0', R²] ⊂ [s*, R²], because β̄ ≥ jmax > s* (F'(t_jmax) < 0 certified), so the bound |F'| ≤ M/R used for β(a) − b ≥ 2ε(b − a)R/M applies.

The n = 1 density is then ≤ C_b · f, with f = kε^{k−1}/(c1 a + c2'ε(b−a)) and C_b collecting the smooth factors. Three rank-one bounds of ∫∫ f over the orbits reaching (r, σ) are computed, and the one with the smallest box total is used:
- (I) sup over the box: f ≤ sup_{0≤ε≤ε_hi} kε^{k−1}/(α_lo + β_lo ε), α_lo = c1 a0, β_lo = c2'(b0 − a1). For k = 3/2 the maximiser is ε* = α/β with value (3/4)/√(αβ). For k = 2, f ≤ min(2ε_hi/(α + βε_hi), 2/β).
- (II) (k = 3/2 only) ∫_{a0}^{x} (3/4)(c1 a β_lo)^{-1/2} da = (3/2)(√x − √a0)/√(c1β_lo), x = min(r², a1). Not used when a0 = 0.
- k = 7/4: f is increasing up to ε* = 3α/β, and f(ε*) = (7/16)(3/β)^{3/4}α^{-1/4}. (I) uses these. (III) gives ∫_0^E (7/4)ε^{3/4}/(βε) dε = (7/3)E^{3/4}/β. (II) is not implemented.
- (III) change of variables b → ε. For b ≥ B0' > s*, dε/db = (F'(b) − 2ε)/(2(b−a)) ≤ −|F'(B0')|/(2 b1e), so ∫ f db ≤ (2b1e/|F'(B0')|) ∫_0^{ε_hi} kε^{k−1}/(β_lo ε) dε = (2b1e/|F'(B0')|)·3√ε_hi/β_lo (k = 3/2), or 2ε_hi/β_lo (k = 2). This bound is finite at a = 0, so it handles the corner box itself and shows that the n = 1 integral is finite (§1 item 3).

---

## 5. Accumulation and the final bound
For each part, Σ_rows W u ⊗ v (u = α·angular(lower), v = β·angular(upper)) is one float matrix product of non-negative matrices, inflated by 1 + 2γ_{rows+8}; every further addition of non-negative floats is rounded upward. Diagonals are summed separately. Chunks are combined with upward rounding. Ū = 32π² × (strict upper part + diagonal), symmetrised. A = DŪD is computed with upward rounding. The CW vector is the float Perron vector after three power steps. The bound is max_i (Av)_i/v_i, where v3 inflated a BLAS `A @ v` and v4 uses an upward-rounded dot product (§10.3). `--accum ew` replaces BLAS by explicit elementwise sums for an assumption-free accumulation.

---

## 6. What is conditional / not done
- **Trusted inputs (review S4).** T0 and the corner constants are inputs. T0 is enclosed by `qeval` (M = 2^18) and intersected with the edge_sup record's T0⁻. U_a, L_b, ℓ and A are read from the certified edge_sup records of paper Prop. 9.3 (`period/cert/edge_sup_points*.jsonl`, `certified: true`, rounded outward by 2 ulps). The kernel run does not re-derive them. Their correctness is that of the paper's certificate of Prop. 9.3 (Theorem 1.3(a)). The review's perturbation test shows the dependence: lowering T0 by 0.1 % makes the run abort, but a 5e-5 relative error would go undetected. The record files' sha256 are now part of the Arb cache key and of each run's `sources`. The records used: k = 3/2 `edge_sup_points_2026-11-27.jsonl` (n = 32,000); k = 7/4 `edge_sup_points_ext_2026-11-28.jsonl` line 1 (n = 64,000); k = 2 the same file, line 3 (n = 128,000, the confirmation run of Prop. 9.3; the n = 64,000 line 2 also certifies, with c1 = 0.83).
- **G1 only.** No use of Theorem 1.3(b) (∂_E T > 0, ∂_L T < 0), which is still being certified at k = 3/2. The rehearsal's G2 bound T ≤ T(E_hi, L_lo) is not implemented. G1 plus refinement replaces it.
- k = 3/2 uses Theorem 1.3(a) (certified: edge_sup record 2026-11-27; corner constants from the same record). k = 2 uses the n = 128,000 line of `edge_sup_points_ext_2026-11-28.jsonl` (U_a = 19.79, L_bℓ = 21.39).
- The BLAS accumulation assumes a conventional (non-Strassen) dgemm. `--accum ew` avoids that assumption.
- float64 IEEE semantics of numpy's basic ops on the machine used. Validated, not proved, for the hardware.
- Convexity of q (needed for the chord/tangent bounding functions): |q'| is non-increasing for every polytrope (paper Lemma `lem:qprime`), i.e. q is convex. It is not re-checked numerically here.
- Points a reviewer should check first: the θ formula of §2.4 (monotonicity of t and t̄ in (a,b) at fixed φ); the reach factors and cell-0 weights of §3; the three corner bounds of §4.2, especially (III)'s change of variables; and the use of the record's B0 through B0' ≥ β(A).

## 7. Running elsewhere (Colab / several 8-core machines)

`sh make_bundle.sh` writes `cert_bundle.tgz`. It holds the five sources, DESIGN.md, `period/cert/qbounds.py`, `cert3/steady.py`, `cert/certify.py` and the two edge_sup records, at their relative paths. Each machine needs Python 3 with `pip install python-flint==0.9.0 numpy`. On machine M (M = 0..3 for 4 machines of 8 cores):

```
mkdir ld && cd ld && tar xzf /path/to/cert_bundle.tgz && cd damping/cert
python3 -c "import arbprep; arbprep.load('3/2', nphis=(512,), nTs=(256,2048,16384,262144), N=16)"   # Arb inputs, ~1 min
python3 run.py --k 3/2 --nlat 1024 --nr 256 --nphi 512 --gap_tol 0.1 --refine_depth 6 --colstep 2 \
    --machine M --machines 4 --procs 8 --partdir parts_k3_2_L1024
```
Collect every `parts_k3_2_L1024/part*.npz` on one machine and run
```
python3 run.py --k 3/2 --nlat 1024 --nr 256 --nphi 512 --gap_tol 0.1 --refine_depth 6 --colstep 2 \
    --combine parts_k3_2_L1024/part*.npz --out k3_2_L1024_nr256
```
The combine step does three things:
- it checks that every part was made with the parameters, the source sha256 and the Arb fingerprint of the combine invocation itself (v4, §10.1; v3 only compared the parts with each other);
- the lattice columns are covered exactly once;
- the bound is recomputed and written to `.json` (record) and `.npz` (Ū, D, cell edges).
For k = 2 replace `3/2` by `2` everywhere. `--accum ew` gives the BLAS-free accumulation, about 2× slower. A single machine can instead run `python3 run.py ... --jobs 8 --out NAME`.

Cost: L512/nr256 took 1,018 s on one process of this shared Mac. The work is about 4× per doubling of the lattice; nr enters only through the matrix products.

## 8. Files
- `arbprep.py`: Arb layer, cached in `cache/arbprep_*.npz` (key = parameters + sha256 of the Arb sources).
- `ivl.py`: directed rounding. `qeval.py`: Q, phase profiles, T. `kernel.py`: boxes, θ, weights, corner, accumulation, final bound. `run.py`: driver (chunked by lattice columns, combine step, JSON record with sha256 of all sources).
- `check_qt.py`, `validate.py`, `check_corner.py`: floating-point validation (not part of the proof); outputs in `logs/`.
- `make_bundle.sh`: tarball for remote runs. `runs/`: JSON records, step majorants (`.npz`) and the per-part accumulators of every run quoted above.

## 9. Post-review sources (v3, 2026-11-29) and certified records

Sources after applying the review's should-fix items (sha256 prefixes): ivl 1f9de5e6 (unchanged), arbprep df484fa7, qeval 643b6577, kernel dd47cb23, run c6169051; validate 28c5a6f4 (unchanged). Dependencies unchanged: qbounds f53c4e8b, steady ead42374, certify 39531f1e. The Arb content hashes are unchanged: k = 3/2 7d7f04a2, k = 2 326c2ce6 (the reviewer's value). New: k = 7/4 00fce10a.

Diff against the reviewed snapshot (`review/gapcert_check/src_snapshot/`), for a focused re-check:
- **S2, rounding-direction slips:**
  - kernel `eps_hi`: denominator `2*den` (exact) instead of `up(2*den)`.
  - kernel corner (I)/(III), k = 3/2: `up(up(1.5*se)/…)` and `up(up(3*se)/be)`.
  - kernel corner (II), diagonal cell 0: sup over (0, m] of (r − c)/r² is bounded by (m_hi − c_lo)/m_lo² only when m_hi ≤ 2c_lo, and by the global max 1/(4c) otherwise.
  - arbprep `Fcell`: uses hi(F') in the branch and in the product.
  - qeval pad: every product rounded up.
- **S4:** arbprep cache key includes the sha256 of the edge_sup record. run.py `sources()` also hashes the record files.
- **k = 7/4 (new branch):**
  - RECORDS and DEFAULT_GRID entries (r_end 1.3325, n = 32,000; corner constants from `edge_sup_points_ext_2026-11-28.jsonl` line 1, n = 64,000).
  - |φ'| = (7/4)·e34(ε) with e34(ε) = up(up(√ε)·up(√up(√ε))).
  - Corner (I): ε* = 3α/β, f(ε*) = (7/16)(3/β)^{3/4}α^{-1/4}.
  - Corner (III): (7/3)E^{3/4}/β.
  - (II) is disabled for k = 7/4.
- No other change. The L256 and L512 bounds at k = 3/2 and 2 agree with the reviewed-code records to ≤ 1e-14, and validate.py at 16², 32² reproduces the old numbers.

Validation on v3 (`logs/validate_k3_2_v3.jsonl`, `logs/validate_k7_4_v3.jsonl`, `logs/check_corner_k7_4.txt`):
- k = 3/2 and k = 7/4 at 16² and 32²: 0 violations of θ, T and the kernel majorant. Max kernel ratio 0.46 at k = 3/2 and 0.42 at k = 7/4. All weight ratios < 1. Bound ≥ float μ1 (0.80 and 0.70).
- k = 7/4 corner check: float/rigorous ≤ 0.916, and (T0 − T)/(c1a + c2'ε(b−a)) ≥ 1.051.

### Certified records (every `runs/*.json`; bound = rigorous upper bound of ‖M_Σ‖)

| k | lattice | nr | accum | bound | certified | sources | record | Arb content | sha ivl/arbprep/qeval/kernel/run | wall s |
|---|---|---|---|---|---|---|---|---|---|---|
| 2 | 256² | 128 | ew | 0.843036 | yes | v3 | `v3_k2_L256_nr128_ew.json` | 326c2ce6 | 1f9de5e6/df484fa7/643b6577/dd47cb23/c6169051 | 348 |
| 2 | 512² | 256 | ew | 0.741502 | yes | v3 | `v3_k2_L512_nr256_ew.json` | 326c2ce6 | 1f9de5e6/df484fa7/643b6577/dd47cb23/c6169051 | 927 |
| 2 | 1024² | 256 | ew | 0.714761 | yes | v3 | `v3_k2_L1024_nr256_ew.json` | 326c2ce6 | 1f9de5e6/df484fa7/643b6577/dd47cb23/c6169051 | 1728 |
| 7/4 | 256² | 128 | ew | 0.870019 | yes | v3 | `v3_k7_4_L256_nr128_ew.json` | 00fce10a | 1f9de5e6/df484fa7/643b6577/dd47cb23/c6169051 | 294 |
| 7/4 | 512² | 256 | ew | 0.785901 | yes | v3 | `v3_k7_4_L512_nr256_ew.json` | 00fce10a | 1f9de5e6/df484fa7/643b6577/dd47cb23/c6169051 | 776 |
| 3/2 | 256² | 128 | ew | 0.966073 | yes | v3 | `v3_k3_2_L256_nr128_ew.json` | 7d7f04a2 | 1f9de5e6/df484fa7/643b6577/dd47cb23/c6169051 | 237 |
| 3/2 | 512² | 256 | ew | 0.887944 | yes | v3 | `v3_k3_2_L512_nr256_ew.json` | 7d7f04a2 | 1f9de5e6/df484fa7/643b6577/dd47cb23/c6169051 | 640 |
| 3/2 | 1024² | 256 | ew | 0.865387 | yes | v3 | `v3_k3_2_L1024_nr256_ew.json` | 7d7f04a2 | 1f9de5e6/df484fa7/643b6577/dd47cb23/c6169051 | 461 |
| 3/2 | 1024² | 512 | ew | 0.850896 | yes | v3 | `v3_k3_2_L1024_nr512_ew.json` | 7d7f04a2 | 1f9de5e6/df484fa7/643b6577/dd47cb23/c6169051 | 1700 |
| 2 | 256² | 128 | blas | 0.843036 | yes | reviewed (659a9d42) | `k2_L256_nr128.json` | 326c2ce6 | 1f9de5e6/7fd8f8ae/3adc6f34/659a9d42/261d9149 | 567 |
| 2 | 512² | 256 | blas | 0.741502 | yes | reviewed (659a9d42) | `k2_L512_nr256.json` | 326c2ce6 | 1f9de5e6/7fd8f8ae/3adc6f34/659a9d42/261d9149 | 737 |
| 2 | 1024² | 256 | blas | 0.714761 | yes | reviewed (659a9d42) | `k2_L1024_nr256.json` | 326c2ce6 | 1f9de5e6/7fd8f8ae/3adc6f34/659a9d42/261d9149 | 1455 |
| 3/2 | 64² | 32 | blas | 1.592285 | no | SUPERSEDED (146ce1f4) | `k3_2_L64_nr32.json` | d3c9ba0f | 1f9de5e6/b7f50038/3adc6f34/146ce1f4/f64cc44e | 279 |
| 3/2 | 128² | 64 | blas | 1.142019 | no | SUPERSEDED (146ce1f4) | `k3_2_L128_nr64.json` | 7d7f04a2 | 1f9de5e6/7fd8f8ae/3adc6f34/146ce1f4/261d9149 | 203 |
| 3/2 | 256² | 128 | blas | 0.966073 | yes | SUPERSEDED (146ce1f4) | `k3_2_L256_nr128.json` | 7d7f04a2 | 1f9de5e6/7fd8f8ae/3adc6f34/146ce1f4/261d9149 | 436 |
| 3/2 | 256² | 128 | blas | 0.966073 | yes | reviewed (659a9d42) | `k3_2_L256_nr128_v2.json` | 7d7f04a2 | 1f9de5e6/7fd8f8ae/3adc6f34/659a9d42/261d9149 | 705 |
| 3/2 | 256² | 128 | ew | 0.966073 | yes | reviewed (659a9d42) | `k3_2_L256_nr128_ew.json` | 7d7f04a2 | 1f9de5e6/7fd8f8ae/3adc6f34/659a9d42/261d9149 | 801 |
| 3/2 | 512² | 256 | blas | 0.887944 | yes | reviewed (659a9d42) | `k3_2_L512_nr256.json` | 7d7f04a2 | 1f9de5e6/7fd8f8ae/3adc6f34/659a9d42/261d9149 | 1018 |
| 3/2 | 1024² | 256 | blas | 0.865387 | yes | reviewed (659a9d42) | `k3_2_L1024_nr256.json` | 7d7f04a2 | 1f9de5e6/7fd8f8ae/3adc6f34/659a9d42/261d9149 | 596 |
| 3/2 | 1024² | 512 | blas | 0.850896 | yes | reviewed (659a9d42) | `k3_2_L1024_nr512.json` | 7d7f04a2 | 1f9de5e6/7fd8f8ae/3adc6f34/659a9d42/261d9149 | 720 |

Cite the v3 `--accum ew` records (no BLAS assumption). Reviewed-source records (659a9d42) agree with them to ≤ 1e-14. Records marked SUPERSEDED (kernel 146ce1f4) must not be cited (review M1). **Superseded for citation by the v4 records of §10.** The v3 records remain valid upper bounds (§10.3, §10.4).

## 10. Post-cross-model fixes (v4, 2026-11-29)

Source: the Codex audit (cross-model run 20261129-173125-7b86c94d, `~/.local/state/cross-model/landau-damping-971343c00370/…/result.md`) and the coordinator's verification `review/xmodel/VERIFY-codex-step1-2026-11-29.md`. The v3 sources are kept in `src_v3/` (identical to `review/gapcert_check/src_post_freeze/`). `diff -u src_v3/X.py X.py` shows every change.

v4 sources (sha256 prefixes): ivl 1f9de5e6 (unchanged), arbprep df484fa7 (unchanged), qeval d27a5011, kernel 126251ee, run f4ed0370. Dependencies and edge_sup records unchanged (qbounds f53c4e8b, steady ead42374, certify 39531f1e, records a99fa388 / c25060f4). Since arbprep.py is unchanged, the Arb caches and content hashes are unchanged: k = 3/2 7d7f04a2, k = 7/4 00fce10a, k = 2 326c2ce6. New files (not part of the proof, not hashed): `test_combine.py`, `check_pad.py`, `check_edge_records.py`, `compare_records.py`, `colab_v4/run_v4_colab.sh`.

### 10.1 Combiner (audit M1)
v3 `combine()` checked that the parts agree with each other, then built the kernel from the command line. Nothing tied the command line to the parts. For example, k = 2 parts combined under `--k 7/4` with the same lattice would have produced a "k = 7/4" record from k = 2 accumulators and k = 7/4 cell data.

In v4, before the kernel is built, every part's `params` must equal `params(a)` of the combine invocation, and its `sources` must equal the live `sources()`. After the kernel is built and before `finalize` uses it, every part's Arb content hash must equal the kernel's, and so must its Arb fingerprint. Equality with the live invocation implies equality among the parts.

The Arb fingerprint (`run.arb_fingerprint`) is the sha256 of the array content hash together with all Arb metadata except timings and cache names. The metadata covers the corner constants (U_a, L_b, ℓ, A, c1, c2'), the record's T0⁻, R_lo, M_hi, surf_lo/surf_hi/jmax, π and 4π² bounds, the tail constant, the table sizes and the Arb-layer source hashes. The content hash covered only the arrays. Each part stores the fingerprint (`arbprep_fp`), and each record stores it as `arbprep_fingerprint`.

Test: `test_combine.py` (`logs/test_combine.txt`). It makes a k = 2 part at 16², nr = 8, and checks that it:
- combines under `--k 2`;
- is rejected under `--k 7/4` with identical lattice dimensions;
- is rejected under a different `--nphi`;
- is rejected with a tampered source sha256;
- is rejected with a tampered Arb fingerprint.
A rejected combine writes no record.

No v3 record is affected (VERIFY note M1: parts checked by script; the Colab k = 7/4 L1024 record came from a single `--jobs 8 --out` invocation).

### 10.2 CLI validation (audit M2)
With `--wsub 0`, `split_sub` gave each orbit box one endpoint per axis and hence no sub-box. The driver still recorded full column coverage, and the rounding pads alone could leave a tiny matrix below 1. `--refine_depth -1` (not in the audit) would have dropped part (b) entirely, and `--N 1` breaks the tail formula.

v4 `run.check_args` rejects all of the following before any work, with exit status 2 (`argparse` error):
- nlat, nr, nphi, wsub, colstep, jobs, machines or procs < 1;
- nlat not a multiple of nr;
- N < 2;
- any MT < 1;
- refine_depth < 0;
- gap_tol, refine_gain or refine_gap not finite or negative;
- machine ≥ machines;
- `--cols` ranges outside 0 ≤ c0 < c1 ≤ nlat;
- `--k` outside {3/2, 7/4, 2}.

`kernel.Kernel` also raises ValueError on the soundness preconditions: n_lat, nr, nphi, wsub, MT ≥ 1, N ≥ 2 and refine_depth ≥ 0. This protects `validate.py` and the step-2 code that imports the kernel. Every cited record has wsub = 1, N = 16 and refine_depth = 6.

### 10.3 Collatz–Wielandt quotient without BLAS (audit should-fix)
v3 `collatz_bound` inflated a BLAS `A @ v` by 1 + 2γ_{n+4}. **Re-grade (QA addendum): this was rigorous.** For a dot product of non-negative terms, Higham's γ_m bound holds for any summation order and with or without FMA, and dgemv is never Strassen-type. The finding is about claim scope: with `--accum ew` this was the one remaining BLAS call in the rigorous path, so "no BLAS assumption" was not literally true for v3. v4 makes it true by replacing the final matvec. In v4, `kernel.matvec_up(A, v)` computes every product and every partial sum with a correctly rounded `*` or `+` followed by `nextafter(·, +∞)`. It needs no summation-order model and no BLAS. The Frobenius bound of the (c)+tail part uses the same upward sums in place of `np.sum`. `eigh` and the three power steps only propose v, and any v > 0 gives a valid bound.

**Symmetrisation (audit should-fix).** Let S_ij = D_i Ū_ij D_j in exact arithmetic. Ū is exactly symmetric (`sym()` mirrors the strict upper part, and rounding up a symmetric matrix entrywise keeps it symmetric), so S is symmetric and non-negative, and ‖S‖₂ = λ_max(S) = ρ(S). The float matrix A_ij = up(up(D_i Ū_ij) D_j) can be slightly asymmetric, because A_ij and A_ji round their products in different orders. Both satisfy A_ij ≥ S_ij ≥ 0. For the proposed v > 0:

  ρ(S) ≤ max_i (Sv)_i/v_i ≤ max_i (Av)_i/v_i ≤ max_i up(matvec_up(A,v)_i / v_i).

The first step is Collatz–Wielandt for S ≥ 0, and the second is entrywise comparison with v > 0. Symmetry of A is never used. Likewise ‖S_ct‖_F² = Σ S_ij² ≤ Σ A_ij². The exact-rational replay (`review/gapcert_check/exact_cw.py`) recomputes max_i (Sv)_i/v_i from the stored Ū and D. It is an independent check of the same inequality chain, and its values for the v4 records are in §10.6.

### 10.4 Partial-cell pad in `qeval.Q` (audit should-fix)
The upper value of left(s) = ∫_a^s (t−a)q integrates the linear piece q_U of the selected cell c over a partial width capped at the lower cell-width bound dL[c] = dn(tL[c+1] − tH[c]). The true partial width is at most the true cell width w_c = t_{c+1} − t_c. If it exceeds dL[c], the uncovered piece has length ≤ w_c − dL[c], and on it (t − a)q(t) ≤ (b − a)q(0). Hence the upper value is valid once it adds

  pad_c ≥ q(0)·(b − a)·(w_c − dL[c]).

The same holds for right(s), with the integrand (b − t)q and the cell c = cr. The lower values integrate over a subset and need no pad.

- **v3 pad:** q(0)·(b−a)_hi·4·spacing(max(s_hi, b_hi)). The selected cell satisfies c + 1 ≤ ib, so spacing(max(s_hi, b_hi)) ≥ spacing(tH[ib]) ≥ spacing(tH[c+1]). The per-cell inequality w_c − dL[c] ≤ 4·spacing(tH[c+1]) therefore suffices for every node pair, every σ-grid (MT = 256, 2048, 16384, 2^18 and nphi = 512) and both sides.
  - **Exact check** (`check_pad.py`, `logs/check_pad.txt`). The grid is t_j = (j·r_end/n)² exactly (`steady.solve`), so w_c − dL[c] is an exact rational. The maximum over the 32,000 cells of (w_c − dL[c])/spacing(tH[c+1]) is **2.987** at k = 3/2, **3.466** at k = 7/4 and **2.991** at k = 2. All are below 4, so **the v3 pad was valid and the v3 records stay rigorous.** The weaker sufficient test dH − dL ≤ 4·spacing fails on almost every cell (dH − dL ≈ 4.0001–5 ulps), because dH − dL overestimates the true deficit; that test was not the precondition.
- **v4 pad:** per side, up(up(q(0)·(b−a)_hi)·dD[c]) with dD = up(dH − dL) of the selected cell (`qeval.QE.dD`). Since w_c ≤ dH[c], w_c − dL[c] ≤ dH[c] − dL[c] ≤ dD[c], so the pad holds by construction, with no grid check. `check_pad.py` also confirms dD[c] ≥ w_c − dL[c] on every cell; the minimum ratio is 1.34. The v4 pad is slightly larger than v3 on cells near b and smaller on cells far below b.

### 10.5 Not changed here
- Audit M3 (corner inequality in `damping/paper_draft.tex`) and the two functional-analytic text items are text fixes in the draft, outside `damping/cert/`. §4.2 above already states the inequality as the code uses it: T0 − T ≥ c1 a + c2'ε(b − a) with c2' = 2L_bR/M, via β(a) − b ≥ 2ε(b − a)R/M.
- `damping/embedded_cert/` (step 2) imports `kernel.py` and `qeval.py` read-only and records their sha256. Its new local runs pick up the v4 code and hashes.

### 10.6 Effect on the bounds: larger than 1e-12, every change a tightening
The v4 bounds are **lower** than v3 by about 1e-10 to 2e-9 relative, which is more than the expected 1e-12. The whole change comes from the pad of §10.4, mostly through T0_lo.

- **Mechanism.** The v3 pad scaled with the ulp at b. v4 scales with the deficit of the selected cell, which for small σ is the cell near a. For the T0 orbit (a = 0, b = R², M = 2^18), the first σ-node has s − a ≈ sin²(π/2^19)·R² ≈ 3.6e-11·R². The selected cell is then near t = 0, where the v4 deficit is about 1e-20. The v3 pad divided by (s − a) inflated Q_U at the first nodes by up to 3.6e-4 relative: at k = 3/2, Q_U(σ_0..σ_5) = 1.84388, 1.84455, 1.84405, 1.84396, … in v3, against 1.8438832739, …2734, …2720, … in v4. The v3 values are not even monotone in σ. A larger Q_U means a smaller lower bound of the period. T0_lo (the own enclosure, which is above the record's T0⁻) therefore rises in v4: by 5.9e-10 relative at k = 3/2 (4.4611870258304 → 4.4611870284532) and by 7.6e-10 at k = 2 (8.3664331533483 → 8.3664331597339). T0_lo enters τ = T/T0_lo and the gap 1 − τ² of part (b). That makes Ub the most sensitive entry, at up to 1.1e-7 relative in the k = 2 L256 run.
- **Decomposition at 16², k = 3/2.**
  - v3: 8.6327398581828.
  - v4 kernel with v3 qeval (CW change only): 8.6327398581827, −1.6e-15.
  - v3 kernel with v4 qeval (pad change only): 8.6327398410482, equal to full v4 (8.6327398410481) to 1e-15.
  - Full v4 with T0_lo pinned to its v3 value: 8.6327398581814, −1.6e-13 from v3.
- **v4 is a valid bound wherever v3 was.** The v4 pad is rigorous on its own terms, by construction (§10.4: dD[c] ≥ w_c − dL[c] holds on every cell of every grid, checked exactly by `check_pad.py`). It does not rely on the v3 pad. Float validation of the tighter enclosures with `check_qt.py` (`logs/check_qt_k{3_2,7_4,2}_v4.txt`; 60 pairs including (0, J); Q at random σ and at σ = 0, 1, 1e-9, 1 − 1e-9, ½; t and t̄ profiles) finds 0 violations at all three k. The maximum relative Q width moves both ways: 0.000384848 in v4 against 0.000384841 in v3 at k = 3/2, because the v4 pad is slightly larger on cells near b. The float T0 sits well above v4's T0_lo: by 3.8e-4 (k = 3/2: 4.4615649 vs 4.4611870), 3.9e-4 (k = 7/4: 6.0259673 vs 6.0255753) and 8.1e-4 (k = 2: 8.3672446 vs 8.3664332). These margins are about 10⁵ times the v4 shift of 2.6e-9 to 6.4e-9.
- **Direction.** In the k = 2 L256 comparison, every positive entry of Ua, Ub, Uc and Ut is ≤ its v3 value: the largest signed relative changes are −1.1e-14, −2.1e-9, −1.0e-9 and −3.8e-15. D and the cell edges are bit-identical, the zero patterns are equal, and the corner data and box counts are equal. Both pads are rigorous (§10.4), so both sets of records are valid, and v4 is slightly tighter.

### 10.7 v4 records and checks
All records use `--accum ew`, nphi = 512, wsub = 1, N = 16, MT = (256, 2048, 16384), gap_tol = 0.1, refine_depth = 6, refine_gain = 0.9 and refine_gap = 0.05. Every one certifies with g1_fail_unresolved = 0. Colab rows ran on an 8-vCPU VM (x86_64, Python 3.13, numpy 2.4.6, python-flint 0.9.0) with `--jobs 8`, using `colab_v4/run_v4_colab.sh` and bundle `colab_v4/cert_bundle_v4.tgz` (sha256 c73dfdea…). The Colab results are kept in `runs/colab_v4/`, the records were copied to `runs/`, and the Colab logs are in `logs/colab_v4/`. Mac rows ran on 1 process at load 140–180. "Exact CW" is `review/gapcert_check/exact_cw.py` on the record's .npz (D outward in every case). "old" is the record the v4 run replaces.

| k | lattice | nr | v4 bound | exact CW | old record | old bound | rel. change | machine | wall s |
|---|---|---|---|---|---|---|---|---|---|
| 3/2 | 1024² | 512 | **0.8508960785693342** | 0.850896078569265 | `v3_k3_2_L1024_nr512_ew` | 0.8508960798484834 | −1.50e-9 | Colab | 870 |
| 7/4 | 1024² | 256 | **0.7630036642683782** | 0.763003664268344 | `colab/colab_k7_4_L1024_nr256_ew` | 0.7630036645833806 | −4.13e-10 | Colab | 395 |
| 2 | 1024² | 256 | **0.7147613748249585** | 0.714761374824926 | `v3_k2_L1024_nr256_ew` | 0.7147613749982008 | −2.42e-10 | Colab | 455 |
| 7/4 | 512² | 256 | 0.7859005862785363 | 0.785900586278500 | `v3_k7_4_L512_nr256_ew` | 0.7859005866078225 | −4.19e-10 | Colab | 240 |
| 2 | 256² | 128 | 0.8430362090341035 | 0.843036209034083 | `v3_k2_L256_nr128_ew` | 0.8430362092301632 | −2.33e-10 | Mac | 832 |
| 3/2 | 256² | 128 | 0.9660728022171037 | 0.966072802217083 | `v3_k3_2_L256_nr128_ew` | 0.9660728036990037 | −1.53e-9 | Mac | 1131 |

Record files: `runs/v4_k3_2_L1024_nr512_ew.json`, `runs/v4_k7_4_L1024_nr256_ew.json`, `runs/v4_k2_L1024_nr256_ew.json`, `runs/v4_k7_4_L512_nr256_ew.json`, `runs/v4_k2_L256_nr128_ew.json`, `runs/v4_k3_2_L256_nr128_ew.json`, with `.npz` and `.part*.npz` alongside. Their sha256 are in `logs/v4_records_sha256.txt`.

Checks (`logs/compare_v4_colab_vs_old.txt`, `logs/recombine_v4_colab_local.txt`, `logs/exact_cw_v4_*.txt`):
- **Against the old records.**
  - Equal: parameters, Arb content hash, corner data and corner choice, box counts, zero patterns of Ū, and D and the cell edges (bit-identical).
  - Every bound is lower (table), and T0_lo rises by 4.7e-10 (k = 7/4), 5.9e-10 (k = 3/2) and 7.6e-10 (k = 2) relative (§10.6).
  - Same platform (v4 Colab vs v3 Colab at k = 7/4, v4 Mac vs v3 Mac at L256): every positive entry of Ua, Ub, Uc and Ut decreases. Across platforms (v4 Colab vs v3 Mac), Ua and Ut also show entries up to +2e-13. That is the known Colab/Mac summation-order difference (review §6: about 1e-13).
- **Colab Arb inputs.** On the VM, the Arb content hashes and the full Arb fingerprints (metadata included) equal the local ones: k = 3/2 7d7f04a2 / 4643d7ae, k = 7/4 00fce10a / c66da1f7, k = 2 326c2ce6 / 16d0ed05 (`logs/arb_fingerprints_local_v4.txt`, `logs/colab_v4/arb.txt`). The VM's source check passed for all 10 hashed files.
- **Local re-combine of the Colab parts** with the v4 combiner (live parameters, sources and Arb fingerprint checked against all 8 parts of each record). Every check passes, and the bounds reproduce the Colab bounds to ≤ 5e-16 relative: 0.8508960785693339, 0.763003664268378, 0.7147613748249587 and 0.7859005862785359.
- **Exact-rational CW.** For each record, exact CW ≤ record bound, with a gap of at most 7e-14.
- **Tests.** `test_combine.py`: ALL PASS (11 CLI rejections and 4 combine rejections, plus the accepted combine). `check_pad.py`: ALL PASS.
- **Validation v4** (`logs/validate_k3_2_v4.jsonl`, `logs/validate_k7_4_v4.jsonl`, `logs/validate_k2_v4.jsonl`, 16² and 32²): 0 violations of θ, T and the kernel majorant; all weight ratios < 1; bound ≥ float μ1.
  - k = 3/2: bounds 8.6327398410 and 3.0408670329 (v3: 8.6327398582 and 3.0408670378); max kernel ratio 0.240 and 0.463; μ1 0.808 and 0.802.
  - k = 7/4: bounds 10.914929211 and 3.4993546339 (v3: 10.914929216 and 3.4993546351); max kernel ratio 0.191 and 0.415; μ1 0.712 and 0.702.
  - k = 2: bounds 16.006825338 and 4.6202353606 (new: no v3 validate run at k = 2); max kernel ratio 0.200 and 0.405; μ1 0.666 and 0.649.

### 10.8 QA addendum (second-model QA of the audit, `review/xmodel/VERIFY-codex-step1-2026-11-29.md`)
1. **Uniqueness of the edge_sup record line.** `arbprep.corner_constants` takes the last line matching (k, n, certified) and does not check uniqueness.
   - **Check, without changing any hashed source** (`check_edge_records.py`, `logs/check_edge_records.txt`). In the record files pinned by sha256 in every run's `sources` (a99fa388, c25060f4), each (k, n, certified) used occurs exactly once: k = 3/2 n = 32,000 at line 7, k = 7/4 n = 64,000 at line 1, k = 2 n = 128,000 at line 3. No (k, n, certified) is duplicated anywhere in either file. The corner constants in all six v4 records equal that unique line rounded outward by 2 ulps. Since the files are hash-pinned, "last matching line" is "the unique matching line" for every v3 and v4 record. **ALL PASS.**
   - **In-code guard, deferred.** Any edit to arbprep.py, run.py or kernel.py changes `sources()`. Every v4 record would then no longer match the current sources and would have to be regenerated; an arbprep.py edit also changes the Arb cache key. The guard below is therefore queued for the next source revision, which will need a full rerun anyway:
     ```python
     hits = [d for d in map(json.loads, open(rec_path)) if d["k"] == k_s and d["n"] == rec_n and d["certified"]]
     if len(hits) != 1:
         raise ValueError("need exactly one certified edge_sup record for k=%s n=%d, found %d" % (k_s, rec_n, len(hits)))
     rec = hits[0]
     ```
2. **Corner region inside the derivative rectangle.** Now written out in §4.2: B0' = t_H[β̄(i_A)] ≥ β(t_{i_A}) ≥ β(A) ≥ B0 and b ≤ β(a) ≤ R² ≤ B1, so the vertical segment {a} × [b, β(a)] and the edge {(a', β(a')) : a' ≤ a} lie in [0, A] × [B0, B1].
3. **CW re-grade.** v3's inflated `A @ v` was rigorous under the order-independent Higham bound (§10.3). v4 replaces the final matvec, and the Frobenius sum, with directed-rounding dot products. Accurate claim for v4 `--accum ew`: the rigorous path makes no BLAS or LAPACK call. Sums of non-negative terms in the accumulation and in the phase profiles still use the order-independent γ_m bound, and the final CW quotient and Frobenius bound use directed rounding only (Status block). For v3 records, "no BLAS assumption" should be read as "BLAS only in the final matvec, covered by the γ_m bound".
