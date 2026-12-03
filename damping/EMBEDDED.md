# Step 2: no eigenvalue of A_odd embedded in σ_ess, isotropic polytropes without point mass (k = 3/2, 2)

Date: 2026-11-29. Status: scoping study. **Every number in this file is a floating-point value without error control (non-rigorous) unless it is called a proof.** The analytic statements in §1.3 and §3.2 (the subtracted-operator criterion) are new, checked once by me, and not independently reviewed.

> **Update 2026-11-29 (after review).** Criterion B was reviewed independently (`review/REVIEW-CRITB-2026-11-29.md`, verdict "correct with fixes"). **§9 is the corrected statement and supersedes §1.3, §3.2 and §3.3 wherever they differ.** Superseded sentences below are marked "[superseded: §9.x]" and left in place.

Notation is that of `SCOPE.md` and `paper/main.tex`: G = 1, L = |x×v|², e = E0 − E, T(E,L) the full radial period, θ ∈ [0,1/2] the radial phase from r_− to r_+, T0 = T(E0,0) = sup T, Σ = 4π²/T0², ω0² = 4πρ0(0)/3. "Thesis" is Straub's thesis PDF (printed page numbers; PDF page = printed + 10). HRSS = arXiv:2301.07662v1 (Hadžić–Rein–Schrecker–Straub, ARMA 2025). Note: `dl/2405.01235` is **not** HRSS; it is Straub's numerical paper (Numerical experiments on stationary, oscillating, and damped spherical galaxy models).

Scripts and outputs: `damping/embedded/` (§8). All runs used `nice -n 10`, at most 2 processes.

---

## 0. Bottom line

| question | answer |
|---|---|
| Q1 eigenvalue equation | §1: (nΩ − ω) f̂(n) = −nΩ|φ'|Û_f(n). In Mathur form: ‖G‖² = ⟨G,M_λG⟩ (I) plus S_nG = 0 on Γ_n = {T = 2πn/√λ} (II), G = U_f'. For polytropes T ranges over [π/ω0, T0] [superseded: §9.7, the range is ]π/ω0, T0[ ] with **T0/T_min = 5.43 (k = 3/2), 8.97 (k = 2)**, so σ_ess = [Σ,∞) has no gap and ≈ 0.8√(λ/Σ) values of n resonate at each λ. |
| Q2 C_final at ε = 1 | **Not remotely near 1.** One of its three pieces, made explicit with best constants, gives **C_final ≥ 750 (k = 3/2), ≥ 3100 (k = 2) at m = 1**, and ≥ 4.8·10³ and 2.7·10⁴ over m ≤ 100. The losses are identified (§2.3): pointwise weights ≥ 50×, the δ-split 13–320×, sign-blindness, integration by parts. |
| Q3 high frequency | Rem. 6.5.7 needs m0 ≥ C_final² ≈ 2·10⁷ (k = 3/2). **But "no embedded eigenvalue at λ" does reduce to a norm bound < 1 on an explicit operator:** the *subtracted Mathur operator* K̃⁺_λ (§3.2, criterion B), which builds (II) into the kernel. It is Hilbert–Schmidt (heuristic, §3.3), in the same class as M_Σ. **Floating point, k = 3/2: λ_max(K̃⁺_λ) ≤ 0.76 at every sampled λ in [1.003Σ, 120Σ], with no constraints imposed**; it tends to ‖M_Σ‖ = 0.80 as λ ↓ Σ (so the supremum over ]Σ,∞[ is ≈ 0.80) [superseded: §9.6, an extrapolation, not shown] and decays like ≈ 1.3(λ/Σ)^{−1/2}. k = 2: λ_max(K̃⁺_λ) ≤ 0.53 on [1.01Σ, 80Σ] (→ ‖M_Σ‖ = 0.645 at the threshold), 0.29 at 80Σ with χ ≡ 1. |
| Q4 alternatives | Limiting absorption (Weder) and Mourre: harder, ≲ 3 % each. §3.2 is the self-adjoint compression of the limiting-absorption operator to ker Im K (§4.1). |
| Q5 literature | Nothing excludes embedded eigenvalues without point mass (as of 2026-11-29). Hadžić–Moreno 2412.07025 (BGK waves) is the only other exclusion, and it is perturbative. |
| odds | Step 2 at k = 3/2 via §3: **~20 %** (SCOPE said ~10 %). The hard parts are uniformity in λ (~500 cells) and an operator-level tail bound for λ > Λ, not a missing small parameter. |
| first step | §7: floating-point λ-cell rehearsal at λ ∈ [3Σ, 3.03Σ] on the step-1 partition. |

---

## 1. The eigenvalue equation at an embedded λ

### 1.1 Action–angle form (thesis Lemma 6.5.2, p. 164; HRSS Lemma 4.1, p. 21)
[superseded: §9.2. The thesis lemma assumes ε < ε0 and L ≥ L0; without a point mass the derivation goes through HRS22 Lemma 5.2 and (5.2), as in HRSS Lemma 4.1.] Let λ ∈ σ_ess(A_odd) be an eigenvalue with eigenfunction g ∈ D(A), g odd in v. Write λ = ω², ω > 0. The thesis parametrises ω = 2πm/T_m with m ∈ ℕ, T_m ∈ [T_min, T_max] (thesis (4.5.3)). This m is not unique (thesis footnote 163, p. 172), and for the polytropes below it is not a useful label (§1.2). Put
  f := g + (1/(iω)) 𝒯g   (thesis: f = g + (T_m/2πim) 𝒯g).
Then f ∈ D(𝒯), U_f = (1/(iω)) U_{𝒯g} ≢ 0, f̂(0,E,L) = 0, and for every n ∈ ℤ* = ℤ∖{0} and a.e. (E,L) ∈ D0:
  (n/T − ω/2π) f̂(n,E,L) = −(n/T)|φ'(E)| Û_f(n,E,L)      (thesis (6.5.9)–(6.5.10), HRSS (4.4)–(4.5)),
equivalently, with Ω := 2π/T(E,L) the radial frequency,
  (nΩ − ω) f̂(n) = −nΩ |φ'| Û_f(n),   f̂(n) = −T_m|φ'|Û_f(n)/(T_m − (m/n)T)   (thesis (6.5.6)).
Fourier coefficients are in θ, Û(n) = ∫_{S¹} U(r(θ,E,L)) e^{−2πinθ} dθ.

### 1.2 Resonance sets
The denominator vanishes on
  Γ_n(λ) := {(E,L) ∈ D0 : nΩ(E,L) = ω} = {T(E,L) = t_n}, t_n := 2πn/√λ,  n ≥ 1
(n ≤ −1 never resonates). Γ_n ≠ ∅ iff T_min < t_n < T0, i.e. n ∈ ]√λ T_min/2π, √λ T0/2π[.

- [superseded: §9.7, the infimum is not attained; `period_k*.json` sets T_min = π/ω0 by definition] For isotropic polytropes T_min := inf T = π/ω0 exactly: Q_{a,b} is an average of q ≤ q(0) = ω0² (paper Lemma Ttilde), and T → π/ω0 at the centre. The supremum is T0 (Theorem 1.3(a)).
- Floating point (`period_k*.json`): k = 3/2: T_min = 0.8217, T0 = 4.4616, **T0/T_min = 5.43**. k = 2: T_min = 0.9328, T0 = 8.3672, **T0/T_min = 8.97** (κ = 1; ratios are scale-free).
- Consequently the bands [n²Σ, n²·4π²/T_min²] overlap from n = 1 on: **σ_ess(A_odd) = [Σ, ∞) with no gap above Σ.** At a given λ the number of resonant n is ≈ (√λ/2π)(T0 − T_min) = 0.82 √(λ/Σ) at k = 3/2 (0.89 √(λ/Σ) at k = 2). Band "m" of the thesis is therefore not a single-resonance problem: λ = 29Σ (near the top of thesis band 1) already has n = 1,…,5 resonant.
- Shape: with ∂_E T > 0 on D0 (Theorem 1.3(b), certified at k = 3/2 [§9.8: by Prop. mono2 (`cert5`) only; the first certificate `cover_A2` does not close at k = 3/2]; k = 2 not certified) each Γ_n is a graph E = E_n(L) over an L-interval. In floating point T_min(L) := T(circular orbit at L) increases from π/ω0 at L = 0 to 4.05 at L → L_max (k = 3/2), and ∂_LT < 0 (Thm 1.3(b)). So Γ_n starts on the radial edge L = 0. Along the top edge, T(E0,L) decreases from T0 to T(E0,L_max) = T_min(L_max) ≈ 4.05. Γ_n therefore ends on the top edge E = E0 if t_n > 4.05, and on the circular-orbit edge E = E_L^min (where T = T_min(L)) otherwise (k = 3/2 values). For t_n near T0, Γ_n is a small arc around the corner (E0,0); for t_n near T_min, a small arc around the centre.
- Floating point, k = 3/2: ∂_E T ∈ [0.56, 21.3] on the sampled grid, smallest at the centre (the anharmonic limit, not 0), largest near E0; |∂_E²T| ≤ 198. k = 2: ∂_E T ∈ [0.74, 60.7], |∂_E²T| ≤ 770.

### 1.3 The same equation in Mathur form (new bookkeeping; this is what the probes use)
Put G := U_f' ∈ F1 = L²([0,R], r²dr) [superseded: §9.2 (MF1). U_f' is purely imaginary; the real field is G := U_{𝒯g}'/ω], so ‖G‖² = ‖∇U_f‖²/4π, and S_nG(E,L) := ∫_{r−}^{r+} sin(2πnθ(r,E,L)) G(r) dr. Integration by parts in θ and evenness of r(θ) give Û_f(n) = −S_nG/(πn). Pairing ±n in the energy identity (thesis (6.5.22), HRSS (2.6)),
  ‖∇U_f‖²/16π³ = T_m Σ_{n∈ℤ*} ∫ |φ'| T/(T_m − (m/n)T) |Û_f(n)|² dEdL,
becomes
  **(I)  ‖G‖² = ⟨G, M_λ G⟩ := 32π² Σ_{n≥1} ∫_{D0} |φ'(E)| c_n(E,L) (S_nG(E,L))² dE dL,  c_n = T/(4π²n² − λT²).**
This is exactly the Mathur quadratic form of HRS22 (8.34) (SCOPE §1), now at λ inside σ_ess, where c_n changes sign across Γ_n and has a simple pole there. In addition:
  **(II) S_nG = 0 on Γ_n(λ) for every resonant n.**
Proof of (II) [superseded: §9.2 (SF2). The divergence uses the upper bound |nΩ − ω| ≤ C|E − E_n(L)|, i.e. T locally Lipschitz in E, and only continuity of Û_f(n)]: f̂(n,·) ∈ L²(D0) and f̂(n) = −nΩ|φ'|Û_f(n)/(nΩ − ω). Since ∂_ET > 0, nΩ − ω vanishes linearly across the graph Γ_n, so ∫|f̂(n)|² < ∞ forces Û_f(n) = 0 on Γ_n wherever φ' ≠ 0, for a.e. L, hence for all L by continuity of Û_f(n,·) (thesis uses exactly this, p. 168: "U_f(n, E_n(L), L) = 0 by (6.5.10)"). Because of (II) the integral in (I) converges absolutely, so (I) needs no principal value. [superseded: §9.2 (MF4a). The integral converges absolutely because f̂(n) ∈ L²_{T/|φ'|}, not because of (II).]
(I) is only the diagonal of the full equation: G = M_λG holds as an identity of functions, with the absolutely convergent kernel of SCOPE §1. [superseded: §9.2 (MF4b). At embedded λ the kernel is not absolutely convergent; the identity holds with S_nG integrated first.] The thesis proof uses only (I) and (II). [superseded: §9.2 (SF1). The thesis also uses C¹ regularity of Û in E (Lemma 6.3.2), (6.3.20) and (6.5.19).]

### 1.4 What the energy-identity argument (thesis Thm 6.5.5, p. 166–172) needs at Γ_n
Step 1 splits ℤ* into the non-resonant set ℤ*∖L^δ_m and the δ-resonant set L^δ_m = R_m ∪ P^δ_m ∪ N^δ_m (Lemma 6.5.3, (6.5.11)–(6.5.16), p. 165), δ = T_min/4. It drops N^δ_m (negative terms) and the negative side of every resonant n. On the positive side of n ∈ R_m it writes the singular factor as ∂_E of p_{m,n}(T) = −(n/m)log(T_m − (m/n)T) + C_p (Lemma 6.5.4, (6.5.18)) divided by ∂_ET, and integrates by parts in E along each line L = const ((6.5.27)–(6.5.36)). Requirements:
1. **T(·,L) strictly increasing with ∂_ET ≥ c > 0 uniformly on D0** (Lemma 6.5.1, (6.2.49)): makes Γ_n a graph, gives (6.5.49) T_m − (m/n)T ≥ (E_n(L) − E)/C, and puts 1/∂_ET into A_n, B_n. Without point mass: Thm 1.3(b) gives ∂_ET > 0 at k = 3/2; a *quantitative* lower bound ∂_E T ≥ c is not certified yet (float min 0.56, at the centre).
2. **T_min(L) increasing in L** (Lemma 6.5.1; thesis footnote 165 says smallness is used exactly here) to describe {T < t_n} as {L < L+(t_n), E < E_n(L)} ((6.5.31)–(6.5.33)). Float: true at k = 3/2 and 2; not certified.
3. **Boundary terms of the integration by parts.** At E = E_n(L) they vanish because of (II) and the log bound (6.5.19); at E = E0 they vanish because φ'(E0) = 0, i.e. **k > 1** ((6.5.20)); at E = E_L^min they must have a sign ((6.2.49) again).
4. **Weights δE_L = E − E_L^min** to compensate |∂_E r(θ,E,L)| ≤ C δE_L^{−1/2} at circular orbits ((6.3.20), (6.5.38)–(6.5.45)). Without point mass the circular-orbit edge reaches the centre (L → 0), where r(θ,E,0) ≈ √(2δE)/ω0·|sin πθ| has the same δE^{−1/2} behaviour; a uniform constant down to L = 0 has to be checked, it is not in the thesis.
5. **Uniform bounds** on T_min^{−1}, T_max, ∂_ET_max, ∂_E²T_max ((6.5.12), Step 3) and a bound for |φ''| integrals ((6.5.55), needs k > 1).
6. **Smallness**: every term is finally bounded by C·ε‖∇U_f‖², ε = sup|φ'| scale (the thesis's ε multiplies φ, (6.2.6)). This is the only place where the point mass enters essentially. Without it, ε is fixed by the self-consistency of the polytrope (dimensionless: ρ0(0)T0² = 69.5 at k = 3/2, 189.6 at k = 2).

---

## 2. Remark 6.5.6: C_final at ε = 1

### 2.1 There is no explicit formula; what can be made explicit
The thesis writes C_final only as "C" collected through (6.5.26), (6.5.53), (6.5.56), and says it is "in principle explicitly computable" in terms of k, ℓ, L0, κ, R_min, R_max, T_min, T_max, ∂_ET_min, ∂_ET_max, ∂_E²T_max (Rem. 6.5.6, p. 172). C_final is a **sum of non-negative pieces**: C_final/√m = C_(6.5.26) + T_m·C_(6.5.53) + T_m·C_(6.5.56). So any one piece, with each of its inequalities taken with its *best* constant, is a lower bound for what the written proof can deliver. I made the Step 1 non-resonant piece fully explicit. With N := ‖∇U_f‖²/16π³:

- **Sharp form of (6.3.21).** ∂_θU = U'(r)∂_θr, ∂_θr = T w, and ∫_{S¹}|∂_θU|²dθ = 2T∫_{r−}^{r+}|U'|²|w|dr. In (r,E,L) variables ∫_{D0(r)}|φ'||w| dEdL = r²ρ0(r)/2π (from ∫|φ'|w² dv = ρ0, dv = (2π/r²)dEdL/|w|). Hence
  ∫|φ'||Û(n)|² dEdL ≤ (1/4π²n²)∫|φ'|∫|∂_θU|² ≤ **(T_max ρ0(0)/(π n²)) · N.**
  The thesis's version (6.3.24) has an unspecified C and uses ‖ρ0‖_∞ ≤ Cε (6.2.8).
- **(B0), the best pointwise-weight bound.** For any weights W_n(E,L): Σ_n∫|φ'|W_n|Û(n)|² ≤ (ρ0(0)/π)·sup_{n,E,L}[W_n T/n²]·N.
- **lit(m,T_m)**: (6.5.26) exactly as written: 1/|T_m − (m/n)T| ≤ δ^{−1/2}(c25|n|/m)^{1/2} (δ = T_min/4, c25 the best constant in (6.5.25)), then sharp (6.3.21) and Σ_{n∉L^δ_m}|n|^{−3/2}. The piece is lit(m,T_m)·N, and C_final ≥ sup_{T_m} lit·√m.
- **B0(m,T_m)**: the same non-resonant piece, but bounded by (B0) with W_n = T_mT/|T_m − (m/n)T|. Still sign-blind (it bounds |·|), but otherwise sharp per step.
- **B0_{−1}**: only the n = −1 term, T_mT/(T_m + mT) ≥ 0. It is never resonant and is the most harmless term of all.

### 2.2 Numbers (floating point, `embedded/cfinal.py`, outputs `cfinal_k1.5.json`, `cfinal_k2.json`; sup over 41 values of T_m ∈ [T_min,T0])

| k | m | lit·√m (lower bound for C_final) | B0 non-resonant piece | B0, n = −1 term alone |
|---|---|---|---|---|
| 3/2 | 1 | 749 | 59.4 | 11.05 |
| 3/2 | 2 | 1064 | 36.7 | 7.37 |
| 3/2 | 3 | 1539 | 17.0 | 5.53 |
| 3/2 | 10 | 3547 | 3.50 | 2.01 |
| 3/2 | 30 | 3735 | 0.76 | 0.71 |
| 3/2 | 100 | 4769 | 0.22 | 0.22 |
| 2 | 1 | 3147 | 240 | 30.2 |
| 2 | 10 | 14270 | 10.9 | 5.49 |
| 2 | 30 | 19223 | 2.08 | 1.95 |
| 2 | 100 | 27257 | 0.61 | 0.60 |

So **C_final ≥ 750 at k = 3/2 and ≥ 3100 at k = 2 already at m = 1, from one of its three pieces; over m ≤ 100 the same piece forces C_final ≥ 4.8·10³ (k = 3/2) and 2.7·10⁴ (k = 2).** It is nowhere near 1. Remark 6.5.7 (no embedded eigenvalue once C_final/√m < 1) then gives at best **m0 ≥ C_final² ≈ 2.3·10⁷ (k = 3/2), 7.4·10⁸ (k = 2)**, and the true C_final (with A_n, B_n) is larger. Even the n = −1 term alone, which is positive and non-resonant, is bounded by 11 (k = 3/2) by the sharpest pointwise method.

The dimensionless quantity that plays the rôle of ε is ρ0(0)T0² (69.5 at k = 3/2, 189.6 at k = 2). It grows with k because T0/T_min grows (5.4, 9.0). Without point mass, the period spread is large and the weights in (B0) are evaluated at the worst orbit.

### 2.3 Where the proof loses, and how much
1. **Sign-blindness (6.5.26).** The non-resonant n > 0 with nΩ < ω everywhere are negative and are bounded in absolute value. Removing this costs nothing (they can be dropped).
2. **Pointwise weights and Parseval ((6.3.24), (B0)).** T ≤ T0, ρ0 ≤ ρ0(0), and all θ-Fourier mass of ∂_θU placed in the worst mode. Measured on the n < 0 part (all n ≤ N, an exact positive operator in the probe of §3, column "minus"): its top eigenvalue is 0.10–0.22 at k = 3/2 for λ ∈ [0.9Σ, 29Σ] (0.222 at λ = 0.9Σ, where no subtraction is involved), against the bound 11.05 for the single term n = −1 (m = 1). **Loss factor ≥ 50** (the operator contains all n < 0, the bound only n = −1).
3. **The δ-split and Σ|n|^{−3/2} (6.5.25)–(6.5.26)**: lit/B0 ≈ 13 at m = 1, ≈ 320 at m = 10. The geometric-mean trick also produces the m^{−1/2} decay; (B0) decays like m^{−1} (B0 ≈ 22/m at k = 3/2 for m ≥ 30).
4. **Integration by parts (A_n, B_n).** Cauchy–Schwarz with δE_L weights, C_p, (6.5.19) with α = 1/4 or α < min(1,k−1), #R_m ≤ Cm with C ≈ 2T0/T_min, 1/∂_ET_min ≈ 1.8, ∂_E²T_max ≈ 200 (k = 3/2). Not evaluated: they can only add to C_final.
5. **Discarding the full equation.** Only the diagonal identity (I) is used, not G = M_λG.

The *sharp* version of the whole argument (best constant of (I) on the constrained set (II), §3) is ≈ 0.3–0.4 at k = 3/2 (§3.4). So the written proof loses a factor of ≳ 2·10³ against what the identity actually contains. A sharper hand argument could gain items 1 and 3 easily (factor ~10–10³), but item 2 is intrinsic to any pointwise bound. **Closing the gap by hand estimates is not realistic; the identity has to be evaluated as an operator.** That is §3.

---

## 3. Remark 6.5.7, the finitely many bands, and a compact-operator criterion

### 3.1 m0 from Remark 6.5.7, made explicit
- Remark 6.5.7 (p. 172) excludes embedded eigenvalues 4π²m²/T_m² once C_final/√m < 1. By §2.2 this needs **m0 ≥ C_final² ≥ 2.3·10⁷ at k = 3/2** (7.4·10⁸ at k = 2). That is not "finitely many bands" in any useful sense.
- The non-resonant positive part alone, bounded by (B0), drops below 1 at m ≈ 30 (k = 3/2; B0(30) = 0.76) and m ≈ 60 (k = 2). That is the best any pointwise argument can do for that part. The resonant part still needs the integration by parts, which is where the large constants are.
- Since the bands overlap from m = 1 on (§1.2), "the remaining bands" means the continuum λ ∈ ]Σ, Λ] with up to 0.82√(Λ/Σ) resonant n at the top, not a list of separate bands.
- Conclusion: the honest version of "finitely many bands" is **a λ-interval ]Σ, Λ] treated by computer, plus an analytic tail for λ > Λ**. Both should use the operator form below, not the thesis bookkeeping.

### 3.2 The subtracted Mathur operator: a norm criterion at each embedded λ (new)
Fix λ > Σ. For each resonant n and each L for which the line {L = const} meets Γ_n, let e_n(L) be the crossing (e = E0 − E). Choose any bounded cut-off χ_n(e,L) (χ ≡ 1 on the whole line, or a window around e_n(L)) [superseded: §9.4 (MF2). χ_n must equal 1 on Γ_n at a Lipschitz rate; otherwise K̃⁺_λ is unbounded], and set
  D_nG(e,L) := S_nG(e,L) − χ_n(e,L)·S_nG(e_n(L),L)   (D_nG := S_nG for non-resonant n, or on lines not meeting Γ_n).
Define the symmetric operators on F1 by their quadratic forms
  ⟨G, K̃_λ G⟩ := 32π² Σ_n ∫|φ'| c_n (D_nG)² dEdL,  ⟨G, K̃⁺_λ G⟩ := same with c_n⁺ = max(c_n,0),
and K̃^th_λ (thesis-style: keeps the −n half T·nΩ/(nΩ+ω)|Û(n)|² everywhere and drops only the negative +n halves).

**Criterion B** [superseded: §9.3. "k > 1" is not used; "K̃_λ bounded" is neither proved nor needed (MF3); the corrected statement is Theorem 9.1]. Assume k > 1, ∂_ET > 0 on D0 (Thm 1.3(b) at k = 3/2), and that K̃_λ is bounded on F1 (§3.3). If λ is an eigenvalue of A_odd, then for every closed subspace V ⊇ 𝒩_λ := {G : (II)} with orthogonal projection P_V,
  λ_max(P_V K̃_λ P_V) ≥ 1, and likewise for K̃⁺_λ and K̃^th_λ.
Hence **λ_max(P_V K̃⁺_λ P_V) < 1 for one such V excludes the eigenvalue λ.** Admissible choices: V = F1 (no constraint), or V = V_J = {G : ℓ_j(G) = 0, j ≤ J} for finitely many constraint functionals ℓ_j(G) = S_{n_j}G(e_{n_j}(L_j), L_j), or any combinations of them.
*Proof.* The eigenfunction gives G ∈ 𝒩_λ, G ≠ 0, with (I). On 𝒩_λ, D_nG = S_nG, so ⟨G,K̃_λG⟩ = ⟨G,M_λG⟩ = ‖G‖². Since G ∈ V, λ_max(P_VK̃P_V) ≥ ⟨G,K̃G⟩/‖G‖² = 1. Dropping negative terms only increases the form. ∎
At λ = Σ itself, Γ_1 is the corner point, 𝒩 = F1 and K̃ = M_Σ: this is the step-1 certificate (‖M_Σ‖ < 1 also rules out Σ as an eigenvalue embedded at the threshold).

This is exactly the shape step 1 has: **a norm (top eigenvalue) bound < 1 on an explicit integral operator, one λ at a time.** The thesis argument is the special case where this form is bounded by hand, term by term.

### 3.3 Singularities: is K̃_λ still Hilbert–Schmidt?
Kernel (in L²(dr), as in SCOPE §3.4): K̃(r,σ) = (32π²/rσ) Σ_n ∫ |φ'| c_n d_n(r;E,L) d_n(σ;E,L) dEdL, with d_n(r;·) = s_n(r;E,L) − χ_n s_n(r;E_n(L),L) and s_n(r;E,L) = sin(2πnθ(r,E,L))·1_{r∈[r−,r+]}.
- **Pole at Γ_n.** c_n = T/(4π²n² − λT²) has a simple pole, ~ 1/(2λT²∂_ET·(E − E_n(L))). For r inside both orbits, |d_n| ≤ |E − E_n|·2πn|∂_Eθ|, so c_n d_n(r)d_n(σ) = O(|E − E_n|): **the pole is cancelled.** For r in the shell between the turning points of the two orbits, d_n = −χ s_n(r;E_n) = O(n·√dist) and the shell has width O(|E − E_n|): bounded contribution.
- **Turning points.** ∂_Eθ(r,E,L) ~ (E − E_±(r))^{−1/2} where r = r_±(E,L). The product of two such factors, integrated in E, gives a logarithmic singularity of K̃ on the diagonal r = σ. This is square integrable. The same log singularity is present in M_Σ.
- **1/(rσ) at r → 0**: as for M_Σ (SCOPE §3.4 item 5). Probe values are bounded.
- **Corner and centre.** For λ just below n²Σ the n-th coefficient has the corner singularity of M_Σ, integrable as in step 1. For λ near 4n²ω0², the pole sits at the centre; ∫dEdL/(T − T_min) is finite there because the L-range at depth δ below the centre is O(δ²).
- **Large n.** c_n = T/4π²n² + O(n^{−4}): sum the λ = 0 part in closed form (Green's function θ_<(1 − 2θ_>)) and the rest to N.
- **Edges of the resonance arcs.** With χ ≡ 1 the subtraction switches on and off where Γ_n leaves through the edge E = E0: a bounded jump in L, harmless for HS. At the circular-orbit edge s_n(·;E_n) → 0, so it is continuous there.
So **K̃_λ is Hilbert–Schmidt (heuristically; the estimate above is not a proof), in the same class as M_Σ.** [superseded: §9.3, Lemma 9.2 (SF3). Boundedness of K̃⁺_λ follows from one scalar integral τ⁺_λ < ∞, which also bounds the norm; the claim is false for χ violating MF2.] The new ingredient compared with step 1 is the *difference* s_n(E) − s_n(E_n(L)) near Γ_n, i.e. enclosures of ∂_Eθ (or of θ at two energies on the same line) with the turning-point singularity.
Without the subtraction (the plain PV operator) the kernel diverges logarithmically for **every** (r,σ) whose orbits cross Γ_n. That is why Re K(λ+i0) is not bounded on L² (§4.1) and why the constraint (II) has to be built into the operator. [superseded: §9.5 (SF4). The log divergence is that of the absolute integral; the PV kernel exists and Re K(λ+i0) is (in the reviewer's estimate) bounded. The subtraction is needed because a positive dominating operator (c_n⁺) is incompatible with a principal value.]

### 3.4 Floating-point results (`embedded/embedded_probe.py`; all values non-rigorous)
Discretisation: Nyström on r = Rx² Gauss nodes (n_r); L = L_max(1 − cos πt)/2 with n_L Gauss nodes in t; on each line, e-panels split at every e_n(L), with n_e cos-clustered Gauss nodes per panel; n = 1..N explicit plus the λ = 0 part in closed form. Columns "full", "plus", "thesis", "minus" are λ_max of K̃_λ (signed), K̃⁺_λ, K̃^th_λ and of the −n halves alone, all with **V = F1 (no constraint)**. "P_J" columns are λ_max(P_J K̃ P_J) with all J sampled constraints ℓ_j (one per line and resonant n, orthonormalised by SVD).

Validation (k = 3/2): at λ = 0, trace 1.4447 (SCOPE Tr M_0 = 1.444) and top eigenvalue 0.595; ∫|φ'|dxdv from the (e,L) quadrature 1.960336 against the radial value 1.960337; at λ = 0.9Σ the top eigenvalue is 0.750 (< ‖M_Σ‖ = 0.800, as monotonicity requires).

| k | grid (n_L, n_e, n_r, N) | χ | λ/Σ | resonant n | full | plus | thesis | minus | J | P_J full | P_J plus | P_J thesis |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 1.5 | 40, 16, 160, 12 | ≡1 | 1.003 | 1 | 0.761 | 0.761 | 0.761 | 0.207 | 7 | 0.411 | 0.411 | 0.411 |
| 1.5 | 40, 16, 160, 12 | ≡1 | 1.01 | 1 | 0.670 | 0.670 | 0.670 | 0.182 | 10 | 0.410 | 0.410 | 0.410 |
| 1.5 | 40, 16, 160, 12 | ≡1 | 1.03 | 1 | 0.485 | 0.485 | 0.485 | 0.153 | 14 | 0.389 | 0.389 | 0.389 |
| 1.5 | 40, 16, 160, 12 | ≡1 | 1.1 | 1 | 0.449 | 0.449 | 0.449 | 0.150 | 21 | 0.331 | 0.331 | 0.331 |
| 1.5 | 24, 10, 100, 12 | ≡1 | 1.5 | 1 | 0.422 | 0.422 | 0.422 | 0.135 | 17 | 0.305 | 0.306 | 0.306 |
| 1.5 | 24, 10, 100, 12 | ≡1 | 2 | 1 | 0.392 | 0.394 | 0.394 | 0.121 | 15 | 0.282 | 0.288 | 0.288 |
| 1.5 | 40, 16, 160, 12 | ≡1 | 3 | 1 | 0.345 | 0.352 | 0.352 | 0.102 | 22 | 0.244 | 0.260 | 0.262 |
| 1.5 | 24, 10, 100, 12 | ≡1 | 5 | 1,2 | 0.275 | 0.324 | 0.333 | 0.084 | 31 | 0.051 | 0.057 | 0.057 |
| 1.5 | 40, 16, 160, 12 | ≡1 | 10 | 1,2,3 | 0.167 | 0.271 | 0.298 | 0.087 | 60 | 0.026 | 0.035 | 0.037 |
| 1.5 | 24, 10, 100, 12 | ≡1 | 20 | 1,…,4 | 0.130 | 0.234 | 0.283 | 0.106 | 51 | 0.006 | 0.008 | 0.015 |
| 1.5 | 40, 16, 160, 12 | ≡1 | 29 | 1,…,5 | 0.140 | 0.232 | 0.277 | 0.105 | 93 | 0.003 | 0.003 | 0.012 |
| 1.5 | 24, 10, 160, 20 | win 1 | 1.1 | 1 | 0.682 | 0.682 | 0.682 | 0.207 | 12 | 0.339 | 0.339 | 0.339 |
| 1.5 | 24, 10, 160, 20 | win 1 | 3 | 1 | 0.578 | 0.584 | 0.586 | 0.149 | 13 | 0.244 | 0.261 | 0.263 |
| 1.5 | 24, 10, 160, 20 | win 1 | 10 | 1,2,3 | 0.310 | 0.339 | 0.350 | 0.084 | 36 | 0.027 | 0.035 | 0.037 |
| 1.5 | 24, 10, 160, 20 | win 1 | 29 | 1,…,5 | 0.098 | 0.244 | 0.283 | 0.096 | 55 | 0.006 | 0.006 | 0.027 |
| 1.5 | 24, 10, 160, 20 | win 1 | 60 | 2,…,7 | 0.096 | 0.166 | 0.198 | 0.083 | 81 | 0.002 | 0.003 | 0.020 |
| 1.5 | 24, 10, 160, 20 | win 1 | 120 | 3,…,10 | 0.049 | 0.113 | 0.136 | 0.068 | 108 | 0.001 | 0.001 | 0.005 |
| 2 | 24, 10, 160, 16 | ≡1 | 0 | – | 0.588 | 0.588 | 0.588 | 0.294 | 0 | – | – | – |
| 2 | 24, 10, 160, 16 | ≡1 | 0.9 | – | 0.636 | 0.636 | 0.636 | 0.242 | 0 | – | – | – |
| 2 | 24, 10, 160, 16 | ≡1 | 1.01 | 1 | 0.534 | 0.534 | 0.534 | 0.203 | 6 | 0.463 | 0.463 | 0.463 |
| 2 | 24, 10, 160, 16 | ≡1 | 1.1 | 1 | 0.503 | 0.503 | 0.503 | 0.195 | 15 | 0.336 | 0.336 | 0.336 |
| 2 | 24, 10, 160, 16 | ≡1 | 1.5 | 1 | 0.485 | 0.485 | 0.485 | 0.181 | 17 | 0.325 | 0.326 | 0.326 |
| 2 | 24, 10, 160, 16 | ≡1 | 3 | 1 | 0.436 | 0.437 | 0.437 | 0.148 | 14 | 0.298 | 0.302 | 0.302 |
| 2 | 24, 10, 160, 16 | ≡1 | 10 | 1,2,3 | 0.361 | 0.409 | 0.418 | 0.115 | 41 | 0.024 | 0.027 | 0.028 |
| 2 | 24, 10, 160, 16 | ≡1 | 30 | 1,…,5 | 0.202 | 0.326 | 0.359 | 0.113 | 67 | 0.006 | 0.008 | 0.008 |
| 2 | 24, 10, 160, 16 | ≡1 | 80 | 1,…,8 | 0.180 | 0.287 | 0.335 | 0.123 | 95 | 0.003 | 0.003 | 0.007 |

(Full table including the coarse duplicates: `embedded/table_k1.5.md`. "win 1": χ_n = (1 − |T − t_n|/w_n)_+ with w_n = t_n/2n, half the spacing of neighbouring resonances.)

Grid checks (k = 3/2, χ ≡ 1, (24,10,100) against (40,16,160)): λ = 1.1Σ: 0.4492 / 0.4493; 3Σ: plus 0.353 / 0.352; 10Σ: plus 0.271 / 0.271; 29Σ: plus 0.232 / 0.232. Windowed, λ = 29Σ, grid (36,14,240), N = 24, n_tau = 1001: plus 0.243 (against 0.244 on (24,10,160)). k = 2 validation: trace at λ = 0 is 1.5092 (SCOPE Tr M_0 = 1.509); λ_max at 0.9Σ is 0.636 (‖M_Σ‖ = 0.645); ∫|φ'|dxdv 2.359799 orbit vs radial. Same grid at λ = 120Σ: plus 0.113 (against 0.113).

Reading:
1. **The unconstrained subtracted operator already satisfies the criterion everywhere sampled:** λ_max(K̃⁺_λ) ≤ 0.76 at the sampled λ ∈ [1.003Σ, 120Σ] at k = 3/2 (supremum ≈ 0.80, approached as λ ↓ Σ), with no constraint at all (V = F1). The maximum is at the threshold: as λ ↓ Σ the subtraction strip shrinks to the corner and K̃⁺_λ → M_Σ (‖M_Σ‖ = 0.800, SCOPE Table B). [superseded: §9.6 (SF5). Convergence to M_Σ is not proved and is not monotone; see §9.6 and `embedded_cert/NOTES.md` §3.] Away from the threshold it is 0.45 (1.1Σ), 0.35 (3Σ), 0.23–0.27 (10–29Σ, χ ≡ 1).
2. **With the constraints the best constant of the energy identity is small:** ≈ 0.41 just above Σ (a single corner constraint S_1G(E0,0) = 0 [§9.8: for λ > Σ the admissible constraint is at the L = 0 crossing (e_1(0), 0), not at the corner] removes the M_Σ top mode: J = 1 gives 0.413 at 1.003Σ), 0.33 at 1.1Σ, 0.26 at 3Σ, and ≤ 0.04 for λ ≥ 10Σ. P_J values with J comparable to n_r are indicative only (the discrete constraint set may over-constrain); they are upper bounds only in the continuum.
3. **Dropping the negative terms costs little** (plus vs full: ≤ 0.12), and keeping the −n halves as the thesis does costs little more (thesis vs plus ≤ 0.05). The large losses of §2 are entirely in the pointwise bookkeeping.
4. **High-frequency decay:** with the windowed subtraction, λ_max(K̃⁺_λ) = 0.244, 0.166, 0.113 at λ/Σ = 29, 60, 120, i.e. ≈ 1.3 (λ/Σ)^{−1/2}. With χ ≡ 1 it plateaus near 0.23: subtracting on the whole line costs a constant at high λ, so **the window is the right variant for the tail**, χ ≡ 1 the better one near threshold (0.45 vs 0.68 at 1.1Σ).
5. Compare §2: the identity that the thesis bounds by C_final/√m ≥ 750/√m contains a quantity ≤ 0.80.
6. **k = 2** behaves the same way with more margin: ≤ 0.53 at the sampled λ ∈ [1.01Σ, 80Σ] (χ ≡ 1, coarse grid only; supremum → ‖M_Σ‖ = 0.645 at the threshold), constrained values 0.46 → 0.003. The χ ≡ 1 plateau (0.29–0.33 at 30–80Σ) is again higher than the windowed variant would be (not run at k = 2).

### 3.5 What a certificate would need
Target theorem (k = 3/2): λ_max(K̃⁺_λ) < 1 (V = F1) for all λ ∈ ]Σ, ∞[. Together with step 1 (‖M_Σ‖ < 1, which also covers λ = Σ) this gives σ_p(A_odd) = ∅, and then RAGE (SCOPE §5).
1. **Kernel enclosures at one λ.** Same pipeline as step 1 (orbit boxes, kernel cells, Collatz–Wielandt on a dominating step kernel or an HS bound; SCOPE §3.4–3.4a), plus one new ingredient: enclosures of s_n(r;E,L) − s_n(r;E_n(L),L) with the pole factor c_n. In T as the coordinate along each line (valid since ∂_ET > 0), the pole sits at the fixed value T = t_n. The certificate needs |s_n(T) − s_n(t_n)| ≤ |T − t_n|·sup|∂_Ts_n| on a slab |T − t_n| ≤ w, and hence enclosures of ∂_Tθ = ∂_Eθ/∂_ET, which carry the (E − E_±(r))^{−1/2} turning-point singularity. It also needs a **certified lower bound ∂_ET ≥ c > 0** (Thm 1.3(b) gives only the sign). Margin at one λ: 0.24–0.65 in the norm (float 0.35–0.76), i.e. more than step 1 (0.20) away from the threshold.
2. **Uniformity in λ.** The resonance values t_n = 2πn/√λ move with λ. On a cell [λ_i, λ_{i+1}], c_n⁺ is monotone in λ off the slab, and on the slab one uses the derivative bound of item 1. With relative cell width ~1 % and margin ≥ 0.24, ~500 cells cover [1.01Σ, 120Σ] on a log scale. Each cell is one step-1-sized computation. The cost is CPU-weeks unless the cells share orbit and kernel data (they can: only c_n and the slab position depend on λ).
3. **Near threshold, λ ∈ ]Σ, (1+η)Σ].** K̃⁺_λ → M_Σ, with a margin of only 0.2. The subtraction strip near the corner has to be enclosed with the corner majorant of step 1 (T0 − T ≥ c1·a + c2·(β(a) − b), SCOPE §3.4 item 3). This is the same analysis as step 1, plus one moving arc. Alternatively use one constraint (J = 1, the corner functional), which drops the float value to 0.41.
4. **Tail λ > Λ.** An analytic lemma λ_max(K̃⁺_λ) ≤ C_tail (λ/Σ)^{−1/2} (float: C_tail ≈ 1.3 with the window) with an *explicit* C_tail. A pointwise proof loses ≥ 50× (§2.3), which would force Λ ≳ (50·1.3)²Σ ≈ 4·10³Σ, with ~50 resonant n at the top, too many for item 2. What is needed is an **operator-level tail bound**: dominate K̃⁺_λ for λ > Λ by a fixed, λ-independent compact operator times an explicit decaying factor (for example the n ≥ n_+(λ) part of M_0 and a windowed resonant majorant), certify the norm of the dominating operator once, and keep Λ ≈ 10²Σ. This is not designed yet; it is the main open point of the route.
5. **k = 2**: needs ∂_ET > 0 (Thm 1.3(b) not certified at k = 2) and a larger T-spread (T0/T_min = 9.0), so more resonant n at every λ. Do k = 3/2 first.

---

## 4. Alternative routes

**4.1 The criterion of §3 in limiting-absorption language (useful framing, same route).** Let K(λ ± i0) be the boundary values of the Mathur/Birman–Schwinger operator (Weder's BR0(γ ± i0), arXiv:2501.04175v2 §3, Thm 3.3–3.5, p. 17–28). Then Im K(λ + i0) = π·32π² Σ_n ∫_{Γ_n} |φ'|·(…)·|S_n·|² ≥ 0, and its kernel is exactly the constraint space 𝒩_λ of (II). An eigenvalue forces G ∈ ker(I − K(λ+i0)), hence ⟨G, Im K G⟩ = 0 (G ∈ 𝒩_λ, the "Fermi golden rule" vanishes) and ⟨G, Re K G⟩ = ‖G‖². §3 is the self-adjoint compression of this: the real part on the kernel of the imaginary part. It excludes eigenvalues only (not singular continuous spectrum), which is all RAGE needs (SCOPE §5).

**4.2 Full limiting absorption (Weder's route, spherical).** Prove 1 ∉ σ(K(λ+i0)) for all λ ∈ σ_ess. This would give purely absolutely continuous spectrum, stronger than needed. Obstacles: (i) Weder works in Hölder spaces Ĉ^α because Re K(λ+i0) (principal value) is **not** bounded on L² (log-divergent kernel at Γ_n) [superseded: §9.5; the boundedness claim is withdrawn, the Hölder setting remains Weder's]; a computer-assisted invertibility proof for a non-self-adjoint compact operator on a Hölder space has no "norm < 1" shortcut, since ‖K(λ+i0)‖ is not small. (ii) The paper does only plane symmetry; its introduction says the method applies to spherical symmetry but treats only the elliptic point of a one-degree-of-freedom Hamiltonian. The isotropic spherical case adds the radial-orbit edge L = 0 and the corner (E0,0), where the threshold n²Σ sits. (iii) Thm 3.5 gives only "eigenvalues ⊂ a closed null set N" qualitatively. Odds as a route to *exclusion*: ≲ 3 %.

**4.3 Mourre estimate with an explicit conjugate operator.** With ∂_ET ≥ c > 0, the free operator −𝒯² acts on mode n as multiplication by 4π²n²/T(E,L)², and the generator of E-translations A = ½(X∂_E + ∂_EX) gives a strictly positive commutator ([H0, iA] = 8π²n²X∂_ET/T³ on each mode). Two problems. (i) X has to vanish at the E-endpoints E_L^min and E0 (thresholds, the corner), so the Mourre estimate degenerates exactly where the thresholds n²Σ and 4n²ω0² sit. (ii) Mourre plus the virial theorem exclude eigenvalues only if the estimate holds **without** a compact error, i.e. if ‖[B,iA]‖ is below the free commutator. This is again a quantitative smallness of the response, now with an extra E-derivative on |φ'| (|φ''| ~ e^{k−2}, singular for k < 2) and on θ. It is no better than §2 and harder to evaluate than §3. MRV23 Thm 1.1 (p. 8, via Kato–Rosenblum) gives σ_ac = σ_ess but cannot exclude point spectrum. Odds: ≲ 3 %.

**4.4 Virial or energy identities specific to polytropes.** Scaling (homology) gives the linearised virial relation −ω²δI = 2(2δK + δW) for a mode, one scalar identity. The Kunze function |φ'|x·v satisfies Ag = (U0'/r)g but is not an eigenfunction. These give at most finitely many extra linear constraints, which can be added to P_J in §3 for free. They are not a route by themselves (≲ 1 %).

**4.5 Hadžić–Moreno, BGK waves (arXiv:2412.07025, Dec 2024).** It excludes embedded eigenvalues of the linearised 1D electrostatic Vlasov–Poisson operator around BGK waves by an energy method that handles elliptic and hyperbolic points and the resonant sums. It again uses a small parameter (the size of the trapped zone). Its treatment of the elliptic point is relevant to the centre of our D0, but it is not a route.

**4.6 Physics heuristic.** Polyachenko (arXiv:2311.05551, §1) states that neutral discrete modes of stable spherical systems "are only possible in the presence of gaps" in the frequency spectrum. For our polytropes the radial spectrum has no gap above Σ (§1.2). This is the expected answer, not a proof.

---

## 5. Literature check (2024–2026, public pages only)

Searches (2026-11-29): web search for embedded eigenvalues / Vlasov–Poisson / no point mass, and for the HRSS citation "[26] Damping versus oscillations around generic radial equilibria"; arXiv API queries `all:"embedded eigenvalues" AND all:Vlasov`, `abs:Vlasov AND abs:Poisson AND abs:Antonov`, `abs:gravitational AND abs:Vlasov AND abs:linearized AND abs:spectrum`, `au:Straub AND abs:Vlasov`, `au:Hadzic AND abs:Vlasov`, `abs:"linear Landau damping" AND abs:gravitational`, `abs:Vlasov AND abs:"period function"`, `abs:Vlasov AND abs:"Birman-Schwinger"`, `abs:"radial perturbations" AND abs:"stellar systems"` (sorted by date; the index contains items to 2026-09 and later). Only generic queries were sent.

- **No paper excludes embedded eigenvalues (or proves linear damping) for a self-gravitating steady state without a central point mass**, isotropic or not, as of 2026-11-29.
- Embedded-eigenvalue exclusions that exist: HRSS (point mass, ε ≪ 1, thesis §6.5); Hadžić–Moreno 2412.07025 (1D electrostatic BGK waves, small trapped zone). Both are perturbative.
- Weder 2501.04175v2 (2026-07): plane symmetric; embedded singular spectrum in a closed null set; decay on H_ac. HS25 2505.14856: point mass, quantitative. MRV23: σ_ac bands.
- Newer but different settings: Eo, arXiv:2609.13394 (2026-09), phase mixing for Einstein–Vlasov near Schwarzschild (matter on bounded geodesics, external field; the key input is again monotonicity of a period function). Polyachenko–Shukhman 2609.04012 and 2609.25308 (2026-09): basis sets for radial perturbations and Landau quasi-modes (numerical). Li–Nguyen–Xue 2610.26600 (SCOPE §6): different setting.
- The HRSS reference "[26] … generic radial equilibria, in preparation" is still not found on arXiv. It remains the main competition risk, as SCOPE §6 says.

---

## 6. Ranked routes and odds

| rank | route | what is new | odds (step 2 done at k = 3/2, ≲ 3 months) |
|---|---|---|---|
| 1 | **Subtracted Mathur operator (§3.2), certified λ_max(K̃⁺_λ) < 1 on ]Σ, Λ] + operator-level tail for λ > Λ** | criterion B; floats ≤ 0.80 (threshold limit) with no constraints; tail ~ λ^{−1/2} | **~20 %** overall. Sub-goals: one fixed λ away from thresholds (e.g. λ = 3Σ) certified: ~60 %; a λ-window such as [1.1Σ, 30Σ]: ~40 %; the tail lemma with Λ ≲ 10²Σ: ~35 % (not designed) |
| 1b | same with finitely many constraints P_J (the energy identity's sharp constant, 0.41 → 0.003) | needs rigorous Galerkin-type control of P_J K̃ P_J | fallback only, if the unconstrained margin is lost near the threshold |
| 2 | Thesis Rem. 6.5.6/6.5.7 sharpened by hand | — | **< 2 %**: C_final ≥ 750 (k = 3/2) from one piece; pointwise losses ≥ 50× |
| 3 | Limiting absorption in Hölder spaces (Weder, spherical) | invertibility of I − K(λ+i0) | ≲ 3 % (would prove more: purely a.c. spectrum) |
| 4 | Mourre estimate + virial theorem with E-dilation | strict Mourre without compact error | ≲ 3 % (same smallness as route 2 with an extra derivative) |
| 5 | Polytrope-specific virial identities | extra linear constraints | ≲ 1 % alone; free add-on to route 1b |

This revises SCOPE §8's "~10 %" for step 2 upwards to **~20 % at k = 3/2**. The reason is that the obstruction is not the absence of a small parameter: the sharp quantity is O(0.3–0.8) and below 1 in floating point. The obstruction is the cost of a λ-continuum certificate plus the tail. A (RAGE-type, time-averaged) linear damping theorem for f0 = (E0−E)_+^{3/2} needs step 1 (SCOPE: ~55 %) and step 2. Both use the same machinery, so the outcomes are correlated: **~15 %** near term. Quantitative decay: unchanged, ≲ 3 %.

---

## 7. First concrete computational step (route 1)

**A floating-point λ-cell rehearsal at k = 3/2, λ ∈ [3Σ, 3.03Σ] (one resonance, n = 1; float margin 0.65).** It is the analogue of `damping/rehearsal/rehearsal.py` for step 1:
1. Extend `embedded_probe.py` to carry, on the step-1 base partition (64² orbit boxes in (a,b), n_r = 64–128 kernel cells), the cell-sup of the subtracted kernel *uniformly over the λ-cell*: c_1⁺ evaluated at its λ-worst end off the slab |T − t_1| ≤ w; on the slab the bound |s_1(T) − s_1(t_1)| ≤ |T − t_1|·sup_box|∂_Ts_1|, with ∂_Ts_1 from θ at the two box-hull orbits on the same line. Then λ_max of the dominating step kernel by Collatz–Wielandt (SCOPE §3.4a).
2. Output: the overestimation factor (cell bound / point value 0.352) and the slab contribution as a function of w.
3. Decision rule: if the cell bound is < 0.8 at 1 % cell width, the λ-continuum on [1.1Σ, 30Σ] is ~300 such cells sharing all orbit data. Build the interval version, reusing `period/cert/` q-enclosures and the step-1 θ-enclosures. If it is > 1, try the window χ and J = 1–3 constraints before giving up.
Estimated cost: 1–2 days of code and a few CPU-hours (`nice -n 10`, 1 process).

In parallel, with no CPU needed: write the operator-level tail lemma of §3.5 item 4 and evaluate its constant in floating point with `embedded_probe.py` (windowed variant) up to λ ≈ 500Σ (N ≈ 32, n_r ≈ 320, n_tau ≈ 1500, a few CPU-hours).

---

## 8. Files (`damping/embedded/`)
- `orbits.py`: (e,L) orbit machinery (turning points, T, θ on a Nyström grid); reuses `damping/probe/trace_probe.py` (Steady, Q) unchanged.
- `period_data.py` → `period_k1.5.json`, `period_k2.json`: T0, T_min = π/ω0, band edges, ∂_ET and ∂_E²T ranges, T_min(L).
- `cfinal.py` → `cfinal_k1.5.json`, `cfinal_k2.json`: the C_final lower bounds of §2.
- `embedded_probe.py`: subtracted Mathur operator K̃_λ (variants full/plus/thesis/minus, χ ≡ 1 or windowed, projected P_J). Outputs: `val_small.jsonl` (λ ≤ 0.9Σ validation), `band1_small.jsonl`, `conv_k1.5_L40e16r160.jsonl`, `win_k1.5_L24e10r160.jsonl`, `win_k1.5_L36e14r240.jsonl` (resolution check), `k2_L24e10r160.jsonl`.
- `summarize.py` → `table_k1.5.md`, `table_k2.md`.
- `run_small.sh`, `run_conv.sh`, `run_hi.sh`, `run_hi_conv.sh`: exact invocations. `err_*.txt`: stderr (only the expected divide-by-zero warning at λ = 0).

---

## 9. Corrected Criterion B (after review)

Source of the corrections: `review/REVIEW-CRITB-2026-11-29.md` (cited as "review"; MF = must-fix, SF = should-fix, items as numbered there). This section is the statement a paper would make. It supersedes §1.3, §3.2 and §3.3 where they differ; the superseded sentences are marked in place. Everything in §9.1–§9.5 and §9.7 is analytic. §9.6 contains a reduction (Lemma 9.3) that is proved, and floating-point numbers that are **not rigorous** and are marked as such.

### 9.1 Setting and hypotheses actually used
f0 = (E0 − E)_+^k with k ≥ 1 (k = 3/2 in use), κ > 0, no point mass, U_ext ≡ 0. D0 is the open set of (E,L) of bound orbits in the support, L = |x × v|², θ ∈ [0,1/2] the radial phase from r_− to r_+, T(E,L) the full radial period, F1 = L²([0,R], r²dr), Σ = 4π²/T0², T0 = T(E0,0) = sup T (paper Thm 1.3(a)). For λ ≥ Σ put ω = √λ, t_n = 2πn/ω and Γ_n = {(E,L) ∈ D0 : T(E,L) = t_n}. The index n is *resonant* if Γ_n ≠ ∅.

| used for | hypothesis | status without a point mass (k = 3/2) |
|---|---|---|
| action–angle form of 𝒯, the measure dxdv = 4π²T dθ dE dL | HRS22 (5.2), Lemma 5.2 (general isotropic steady states; L = 0 is a null set) | holds (review §1, §2) |
| f̂-relation for a.e. (E,L); U_{𝒯g} ≢ 0 | level sets {T = t} are null in D0 | follows from ∂_ET > 0, Thm 1.3(b) via Prop. mono2 (`cert5`) |
| e_n(L) unique on each line {L = const} | ∂_ET > 0 | same |
| (II) | T locally Lipschitz in E near Γ_n; Û_f(n,·,·) continuous | holds (review §1) |
| boundedness of the certificate operator K̃⁺_λ | Lemma 9.2: τ⁺_λ < ∞; this uses a quantitative ∂_ET ≥ c > 0 near Γ_n | heuristic estimates finite in every configuration (review SF3); not certified |
| absolute convergence of (I) | f ∈ H = L²_{1/\|φ'\|}, n0 bounded | holds |

**Not used** (review §2): k > 1, ε small, shells L ≥ L0, monotonicity of T_min(L), thesis Lemma 6.3.2 (C¹ regularity of Û in E, which is not available near L = 0 and the centre without a point mass), and sup T = T0 (needed only to identify Σ).

### 9.2 The equation at an embedded eigenvalue (corrects §1.1, §1.3; MF1, MF4, SF1, SF2)
Let λ ≥ Σ be an eigenvalue of A_odd with eigenfunction g ∈ D(A), g real and odd in v (A_odd is real). Put f := g + (iω)^{-1}𝒯g. Then ρ_g = 0, so U_f = U_{𝒯g}/(iω), and the **real** radial field is

  G := U_{𝒯g}′/ω ∈ F1,  U_f′ = −iG,  |S_nU_f′|² = (S_nG)²,  S_nG(E,L) := ∫_{r−}^{r+} sin(2πnθ(r,E,L)) G(r) dr.   (MF1)

G ≠ 0, because U_{𝒯g} ≡ 0 would make g an eigenfunction of the free transport, and −𝒯² has no eigenvalues when the level sets of T are null. G(r) = 0 for r ≥ R, since ρ_f has total mass 0.

*Derivation (replaces the citation of thesis Lemma 6.5.2, whose hypotheses ε < ε0 and L ≥ L0 fail; SF1).* HRS22 Lemma 5.2 and (5.2) give the action–angle form; the first-order equation (1/T)∂_θ(f + |φ′|U_f) = iωf yields, for every n ∈ ℤ∖{0} and a.e. (E,L), (nΩ − ω)f̂(n) = −nΩ|φ′|Û_f(n) with Ω = 2π/T (thesis (6.5.9)–(6.5.10) and HRSS Lemma 4.1 have the same three lines). The energy identity ∫|∇U_f|² = −4π∫f conj(U_f) dxdv, evenness Û(−n) = Û(n), and Û(n) = −S_nU_f′/(πn) give, after dividing by 4π (review §1):

  **(I)** ‖G‖² = q_λ(G) := 32π² Σ_{n≥1} ∫_{D0} |φ′(E)| c_n(E,L) (S_nG)² dE dL,  c_n = T/(4π²n² − λT²).

*Absolute convergence (MF4a; ±n pairing corrected after the Codex audit of 2026-11-29).* A single mode is **not** proportional to |φ′|c_n(S_nG)²: the equation gives T f̂(n)conj(Û_f(n)) = −TnΩ|φ′||Û_f(n)|²/(nΩ − ω), with the one-sided denominator nΩ − ω. The −n equation, (nΩ + ω)f̂(−n) = −nΩ|φ′|Û_f(n) (by Û_f(−n) = Û_f(n)), supplies 1/(nΩ + ω), and the pair has the denominator n²Ω² − λ. With |Û_f(n)|² = (S_nG)²/(π²n²) and n²Ω² − λ = (4π²n² − λT²)/T², for n ≥ 1

  |φ′|c_n(S_nG)² = −(1/8)[T f̂(n)conj(Û_f(n)) + T f̂(−n)conj(Û_f(−n))].

Hence ∫|φ′||c_n|(S_nG)² ≤ (1/8)∫T(|f̂(n)||Û_f(n)| + |f̂(−n)||Û_f(−n)|) for each n ≥ 1, and Σ_{n≥1}∫|φ′||c_n|(S_nG)² ≤ (1/8)Σ_{n≠0}∫T|f̂(n)||Û_f(n)| ≤ (1/8)‖f‖_{L²(dxdv)}‖U_f‖_{L²(supp)}/4π² (f ∈ H ⊂ L² since |φ′| is bounded for k ≥ 1). So each n-term and the sum converge absolutely. This is the correct reason; it does not use (II).

*The full equation (MF4b).* G(r) = (32π²/r²) Σ_{n≥1} ∫ |φ′| c_n s_n(r;E,L) S_nG(E,L) dE dL, s_n(r;E,L) = sin(2πnθ(r,E,L))·1_{[r−,r+]}(r), where S_nG is integrated first. The (E,L)-integral converges absolutely because, by the same ±n pairing, |φ′|c_nS_nG = (iT/(8πn))(f̂(n) + f̂(−n)) and T(f̂(n) + f̂(−n)) ∈ L¹(dE dL). A single f̂(n) carries the denominator nΩ − ω and is not proportional to c_nS_nG. The kernel ∫|φ′||c_n||s_n(r)s_n(σ)| dEdL itself is **not** absolutely convergent at embedded λ.

  **(II)** For every resonant n and **every** L whose line meets Γ_n: S_nG(e_n(L), L) = 0.

*Proof of (II) (SF2).* By Fubini, for a.e. L, ∫ (nΩ)²|Û_f(n)|²/(nΩ − ω)² · (T/|φ′|) dE < ∞. Near the crossing E_n(L) < E0, |nΩ − ω| ≤ C|E − E_n(L)|; this upper bound needs only that T be locally Lipschitz in E. If Û_f(n,E_n(L),L) ≠ 0 and Û_f(n,·,L) is continuous there, the integral diverges like ∫dE/(E − E_n)². So (II) holds for a.e. L, and for all L by continuity of (E,L) ↦ Û_f(n,E,L) and of L ↦ E_n(L). Only continuity of Û_f is needed: the weight has a double pole. Continuity holds on the closure of D0, including L = 0, the centre and the corner, because ρ_f ∈ L² gives U_f ∈ H²_loc ⊂ C^{0,1/2}, U_f′ = M_f/r² is continuous on ]0,R] and O(r^{−1/2}) at 0, and r(θ,E,L) is continuous up to L = 0 and E = E0 (review §1). The sign ∂_ET > 0 is used only to make Γ_n a graph over L and the level sets null. ∎

At the edges: where Γ_n reaches E = E0, φ′(E_n(L)) > 0 before the endpoint, and continuity gives (II) at the endpoint; at the circular edge S_nG → 0 automatically; at λ = Σ, Γ_1 is the corner (E0,0) ∉ D0, so (II) is void.

### 9.3 Criterion B, corrected statement (review §7; MF2, MF3, SF3)
**Cut-offs (MF2).** For each resonant n and each L whose line meets Γ_n, let χ_n(·,L) be bounded and measurable with

  χ_n(e_n(L), L) = 1  and  |1 − χ_n(e,L)| ≤ C_χ |T(e,L) − t_n|  on that line, with C_χ independent of L.

[After REVIEW-STEP2 minor 5: C_χ is taken uniform in L. That is needed for τ⁺_λ < ∞ via the SF3 estimate, and it holds for every cut-off used here.]

Put D_nG := S_nG − χ_n·S_nG(e_n(L),L) on those lines and D_nG := S_nG otherwise; the kernel function is d_n(r;E,L) = s_n(r;E,L) − χ_n(E,L) s_n(r;E_n(L),L). Admissible examples: χ_n ≡ 1 on every line meeting Γ_n; the window χ_n = (1 − |T − t_n|/w_n)_+; any Lipschitz function of T equal to 1 at t_n (§9.6 uses one supported near the corner, NOTES §4 one-sided windows).

**Forms.** For G ∈ F1 define, with values in [0, ∞],

  q̃⁺_λ(G) := 32π² Σ_{n≥1} ∫ |φ′| c_n⁺ (D_nG)² dE dL,  c_n⁺ = max(c_n, 0),

and q̃^th_λ(G) (thesis variant): the same, but where c_n < 0 keep the −n half |φ′|·T/(8π²n(n + ωT/2π))·(D_nG)². Let

  𝒩_λ := {G ∈ F1 : S_nG(e_n(L),L) = 0 for every L whose line meets Γ_n, and every resonant n}.

[After REVIEW-STEP2 S5: "for every L" replaces "for a.e. L". 𝒩_λ is still closed (pointwise limits). It still contains the eigen-G, since (II) holds for every L (§9.2). It now lies in V_J trivially.]

𝒩_λ is closed: for each L, G ↦ S_nG(e_n(L),L) is a bounded functional on F1 with norm ‖s_n(·;e_n(L),L)‖_{L²(dr/r²)} < ∞ (finite for every L, including L = 0; it grows at the centre, review SF3), and an F1-limit of functions with a.e.-vanishing constraints has a.e.-vanishing constraints.

**Theorem 9.1 (Criterion B).** Assume §9.1. Let λ ≥ Σ.
(a) If λ is an eigenvalue of A_odd with real eigenfunction g, then G := U_{𝒯g}′/ω ∈ 𝒩_λ ∖ {0}, q_λ(G) converges absolutely, and q_λ(G) = ‖G‖².
(b) For every closed subspace V ⊇ 𝒩_λ (for example V = F1, or V_J = {G : ℓ_j(G) = 0, j ≤ J} with ℓ_j(G) = S_{n_j}G(e_{n_j}(L_j),L_j), or any closed subspace containing V_J):

  sup_{G∈V∖0} q̃^th_λ(G)/‖G‖² ≥ sup_{G∈V∖0} q̃⁺_λ(G)/‖G‖² ≥ 1.

(c) **Consequently**, if for one such V the middle supremum is < 1, then λ is not an eigenvalue of A_odd.

*Proof.* (a) is §9.2. (b) On 𝒩_λ, D_nG = S_nG for every n, so for the eigen-G the signed form q̃_λ(G) (c_n in place of c_n⁺) equals q_λ(G) = ‖G‖², as Lebesgue integrals. Pointwise in G, q̃_λ ≤ q̃⁺_λ ≤ q̃^th_λ (dropping negative terms, then restoring the non-negative −n halves; Û(−n) = Û(n) gives D_n = S_n on 𝒩_λ for both halves, review minor 5). Since G ∈ 𝒩_λ ⊆ V, the suprema are ≥ 1. ∎

The signed operator K̃_λ needs **no** boundedness hypothesis (MF3): it enters only through q̃_λ(G) = q_λ(G) for the eigen-G.

**Lemma 9.2 (trace bound; replaces the HS heuristic of §3.3, SF3).** Put

  τ⁺_λ := 32π² Σ_n ∫ |φ′| c_n⁺ ‖d_n(·;E,L)‖²_{L²(dr/r²)} dE dL ∈ [0, ∞].

If τ⁺_λ < ∞, then q̃⁺_λ is the form of the positive trace-class operator K̃⁺_λ = 32π² Σ_n ∫|φ′|c_n⁺ |d_n/r²⟩⟨d_n/r²| dE dL on F1, ‖K̃⁺_λ‖ ≤ Tr K̃⁺_λ = τ⁺_λ, and the middle supremum in (b) equals λ_max(P_V K̃⁺_λ P_V). (The same holds for K̃^th_λ with its trace.)

*Proof.* (D_nG)² = ⟨d_n/r², G⟩²_{F1} and ‖d_n/r²‖²_{F1} = ‖d_n‖²_{L²(dr/r²)}; a positive integral of rank-one operators with finite total trace is trace class with that trace, and its form is the integral of the rank-one forms (Fubini). ∎

**Why MF2 matters.** Near Γ_n, D_n = [S_n(e) − S_n(e_n)] + (1 − χ_n)S_n(e_n), and c_n⁺ ~ 1/|E − E_n(L)| is not integrable against a non-vanishing square. If (1 − χ_n) does not vanish linearly on Γ_n (e.g. χ_n ≡ 1/2), then q̃⁺_λ(G) = +∞ for every G with S_nG(e_n(L),L) ≠ 0 on a set of L of positive measure, K̃⁺_λ is unbounded, and (c) is vacuous. With MF2, the review's estimates give c_n⁺‖d_n‖² ≲ |ΔE| log(1/|ΔE|) near Γ_n (integrable), and finiteness at the centre, the corner, near-threshold λ and tangencies (review SF3). These estimates are heuristic. [Corrected after REVIEW-STEP2 S7:] For a certificate, τ⁺_λ < ∞ follows from a majorant only if that majorant bounds the per-orbit absolute kernel Σ∫|φ′|c_n⁺|d_n(r)||d_n(σ)|, or bounds the kernel pointwise including the diagonal. The step-1-style majorant does both. A signed-box-sum majorant (NOTES §1.4) does neither, so it needs a separate unsigned trace bound. At λ ∈ ]Σ, 1.02Σ] the bound of Lemma 9.3 is used directly, and Lemma 9.3 bounds the form, not an operator, so the question does not arise there.

**Extension from a dense set (REVIEW-STEP2 S6).** A bound q̃⁺_λ(G) ≤ B‖G‖² proved on a dense subspace (e.g. C_c^∞(]0,R[)) holds on all of F1. For fixed (E,L), each D_nG(E,L) is a bounded linear functional of G, so q̃⁺_λ is a sum and integral of non-negative continuous functions of G. Fatou's lemma makes it lower semicontinuous: q̃⁺_λ(G) ≤ lim inf q̃⁺_λ(G_k) ≤ B‖G‖² for G_k → G. The same applies to q_Σ and to the forms of Lemma 9.3.

**Corollary (what the certificate proves).** If, for every λ in a set Λ_c ⊂ [Σ, ∞[, a certified upper bound B(λ) ≥ ‖K̃⁺_λ‖ (V = F1) with B(λ) < 1 is available (and τ⁺_λ < ∞), then A_odd has no eigenvalue in Λ_c. At λ = Σ, 𝒩_Σ = F1 and K̃⁺_Σ = M_Σ. The step-1 bound q_Σ(G) ≤ 0.8509‖G‖² (`damping/cert`, k = 3/2, record `runs/v3_k3_2_L1024_nr512_ew`) therefore also excludes λ = Σ. That bound is proved on a dense set and extended to F1 by the sentence above.

*Projections (review minor 3).* The SVD-truncated projections P_J of `embedded_probe.py` are admissible: they project out the span of the leading right singular vectors of the sampled constraint matrix, a subspace of span{ℓ_j}, so the range V′ satisfies V′ ⊇ V_J ⊇ 𝒩_λ.

### 9.4 Admissible cut-offs in practice
- χ_n ≡ 1 on lines meeting Γ_n gives the smallest float values at moderate λ (0.352 at 3Σ against 0.584 for the half-spacing window; §3.4) and is the choice for the λ-cells (NOTES §2).
- Only the side T < t_n matters for q̃⁺_λ (c_n⁺ = 0 for T > t_n), so a one-sided Lipschitz cut-off is enough there; q̃^th_λ also sees T > t_n through the −n halves.
- Near the threshold the cut-off can be supported in a corner neighbourhood (§9.6), and in the tail in one-sided windows of width β·2π/√λ below each t_n (NOTES §4).

### 9.5 The principal-value operator (SF4)
The sentence "the kernel diverges logarithmically for every (r,σ) whose orbits cross Γ_n; Re K(λ+i0) is not bounded on L²" (§3.3, §4.2(i)) is withdrawn. The log divergence is that of the absolute integral ∫|φ′||c_n||s_n(r)s_n(σ)|. For r, σ strictly inside the orbit at E_n(L) the E-integrand of the PV kernel is smooth at E_n, so the PV exists pointwise, and at a turning point of that orbit the singularity is |E − E_n|^{−1/2}, integrable. For the form, PV∫|φ′|c_n(S_nG)²dE = ∫|φ′|c_n[(S_nG)² − (S_nG(e_n))²]dE + (S_nG(e_n))²·PV∫|φ′|c_n dE, and both terms are ≤ C‖G‖² by the almost-Lipschitz bound of review SF3 (the endpoint logs are killed by φ′(E0) = 0 for k > 1 and by ‖s_n‖ → 0 at the circular edge). So, in the reviewer's estimate (not proved here), Re K(λ+i0) is bounded, and Re K(λ+i0) = K̃(χ ≡ 1) + 2Σ∫|φ′|c_n(D_nG)S_nG(e_n) + Σ∫(S_nG(e_n))²PV∫|φ′|c_n dE, whose two correction terms vanish on 𝒩_λ. The §4.1 compression statement stands as an equality of compressed forms: 𝒩_λ = ker Im K(λ+i0), and ⟨H, Re K(λ+i0)G⟩ = ⟨H, K̃G⟩ for G, H ∈ 𝒩_λ. Polarized, the corrections are Σ∫|φ′|c_n[D_nG·S_nH(e_n) + D_nH·S_nG(e_n)] + Σ∫S_nG(e_n)S_nH(e_n)PV∫|φ′|c_n dE. They vanish when both arguments lie in 𝒩_λ, but the mixed term survives when only one does, so Re K(λ+i0)G ≠ K̃G for G ∈ 𝒩_λ in general (Codex audit 2026-11-29). **The reason for building (II) into the operator is that a positive dominating operator (c_n⁺, needed for a norm certificate) is incompatible with a principal value**, not unboundedness of the PV operator.

### 9.6 Near the threshold (SF5)
The claim "λ_max(K̃⁺_λ) → ‖M_Σ‖ as λ ↓ Σ, so the supremum over ]Σ,∞[ is ≈ 0.80" (§0, §3.4 reading 1) was an extrapolation. It is not monotone: on lines that miss Γ_1, c_1(λ) > c_1(Σ). Floating-point data (non-rigorous) support convergence from below: 0.7951, 0.7768, 0.7607 at λ/Σ = 1.0003, 1.001, 1.003 on (n_L = 40), and 0.7934, 0.7827, 0.7505 on (n_L = 64) (`review/critb_check/thr_L40.jsonl`, `thr_L64.jsonl`; REVIEW-CRITB §6 left these rows as placeholders), against ‖M_Σ‖ = 0.800 (float).

What is now available (proof in `embedded_cert/NOTES.md` §3):

**Lemma 9.3 (threshold reduction).** Let 0 < ρ < T0/2, λ = Σ(1 + η) with η > 0 and T0 − t_1 < ρ. Take χ_1 = 1 on {T ≥ T0 − ρ}, χ_1 = (T − T0 + 2ρ)/ρ on {T0 − 2ρ < T < T0 − ρ}, χ_1 = 0 on {T ≤ T0 − 2ρ} (admissible: MF2 holds with C_χ = 1/(ρ − T0 + t_1)), and χ_n as in §9.3 for n ≥ 2 (none is resonant when η < 3). Then, as operators on F1,

  0 ≤ K̃⁺_λ ≤ M_Σ^{(η,ρ)} + C_λ,  C_λ := 32π² ∫_{T > T0−2ρ} |φ′| c_1⁺(λ) |d_1/r²⟩⟨d_1/r²| dE dL,

where M_Σ^{(η,ρ)} is the Mathur operator M_Σ with the coefficients c_n(Σ) replaced by c_n(λ) for n ≥ 2 everywhere and for n = 1 on {T ≤ T0 − 2ρ} (c_1(Σ) is kept on {T > T0 − 2ρ}). In particular

  ‖K̃⁺_λ‖ ≤ (1 + ε)‖M_Σ‖ + Tr C_λ,  ε = max( ηx/(1 − (1+η)x), η/(3 − η) ),  x = (1 − 2ρ/T0)².

Here ‖M_Σ‖ denotes the best constant B in q_Σ(G) ≤ B‖G‖². It is finite by the step-1 certificate (DESIGN §1 item 4, extended to F1 as in §9.3); HRS22 Lemma 8.8 covers only λ ∈ ]0, Σ[ (REVIEW-STEP2 S2). Put η(ρ) := (1 − ρ/T0)^{−2} − 1, the largest η with T0 − t_1 ≤ ρ.

Consequently **lim sup_{λ↓Σ} ‖K̃⁺_λ‖ ≤ ‖M_Σ‖ + inf_{ρ} lim sup_{λ↓Σ} Tr C_λ(ρ)** (REVIEW-STEP2 S3: inf instead of lim_{ρ→0}, since existence of the limit is not shown). So lim sup_{λ↓Σ}‖K̃⁺_λ‖ ≤ ‖M_Σ‖ follows from the hypothesis

  (H) sup_{Σ<λ≤Σ(1+η(ρ))} Tr C_λ(ρ) → 0 as ρ → 0,

which is a statement about one scalar integral near the corner. (H) is **not proved**: it needs a bound ‖d_1(·;E,L)‖²_{L²(dr/r²)} ≤ C|T − t_1|^α (some α > 0) uniformly near the corner, plus the corner majorant of SCOPE §3.4 item 3 for c_1⁺ (heuristic count in NOTES §3.3: Tr C_λ(ρ) = O(ρ^{3/2} log(1/ρ)) uniformly in λ).

Floating point (non-rigorous; `embedded_cert/corner_trace.py`, `logs/corner_trace.jsonl`, k = 3/2): Tr C_λ ≈ 0.027 (ρ = 0.025T0), 0.074 (ρ = 0.05T0), 0.177 (ρ = 0.1T0), essentially independent of η ∈ [10⁻⁴, 10⁻²] and close to the corner part of Tr M_Σ. (The supremum over the cell is not exactly at η → 0: REVIEW-STEP2 finds η = 10⁻⁴ about 4·10⁻⁵ above η = 0. The certificate below bounds the whole cell.) With the certified ‖M_Σ‖ ≤ 0.8509, the right-hand side of Lemma 9.3 is ≈ 0.90 for (ρ, η) = (0.025T0, 0.003) and ≈ 0.93 for (0.05T0, 0.003) (float). So **a certificate for the whole threshold cell ]Σ, Σ(1 + η)] needs only the step-1 bound and a certified upper bound of one scalar corner integral**, not an operator norm at λ near Σ. The box-wise version (NOTES §3.2: the λ = 0 Green-function part of the step-1 majorant needs no inflation, only the n = 1 and n ≥ 2 increments do) gives, **rigorously given the step-1 record `damping/cert/runs/v3_k3_2_L1024_nr512_ew.json` (BLAS-free, post-review sources), ‖M_Σ^{(η,ρ)}‖ ≤ 0.9107857836 for (ρ, η) = (T0/40, 0.02)** (`embedded_cert/threshold_cell.py`; REVIEW-STEP2 reproduced 0.910785783570 in exact rationals from this record and from the BLAS record). Hence the cell ]Σ, 1.02Σ] is excluded as soon as sup_{λ∈]Σ,1.02Σ]} Tr C_λ(T0/40) ≤ 0.0892 is certified; the float value is 0.027.

**Update (after REVIEW-STEP2): the corner trace is now bounded in interval arithmetic.** `embedded_cert/strip_cert.py` (record `embedded_cert/records_threshold_trace_L1024.json`; method in embedded_cert/PENDING.md P3, P4, P6) gives **sup_{λ∈]Σ,1.02Σ]} Tr C_λ(T0/40) ≤ 0.04447**, hence sup q̃⁺_λ/‖G‖² ≤ 0.9108 + 0.0445 = 0.9553 < 1 on the whole cell. This bound is rigorous given:
- A1: Thm 1.3(a);
- A2: Thm 1.3(b) via Prop. mono2 (cert5); it gives ∂_ET > 0, ∂_LT < 0, and Ψ ≥ 0 in ∂_ET ≥ 2∂_aT̃/Q(a);
- A3: the step-1 record;
- the step-1 interval enclosures;
- Lemmas 9.3 and H0′ (PENDING P3, P6). The proof of H0′ is written but not yet reviewed.

Statement: Theorem T in PENDING P2.

### 9.7 The period range (SF6)
T > π/ω0 on D0 and T → π/ω0 at the centre: Q_{a,b} is a probability average of q (paper Lemma Ttilde(i)), q = πρ0 + m/(4r³) is strictly decreasing with q(0) = ω0² = 4πρ0(0)/3. So **T(D0) = ]π/ω0, T0[** at k = 3/2 (both ends approached, neither attained; T0 by Thm 1.3(a)). Floating point (non-rigorous): T − π/ω0 = 5.59·10⁻³, 5.55·10⁻⁴, 5.55·10⁻⁵ at depth 1 − e = 10⁻², 10⁻³, 10⁻⁴, linear with slope ∂_ET ≈ 0.56 at the centre. The value "T_min = 0.8217" in `period_k1.5.json` is π/ω0 by definition (`orbits.py:61`); the sampled minimum is 0.8245. Resonance therefore requires t_n ∈ ]π/ω0, T0[.

### 9.8 Minor corrections
1. §3.4 reading 2: for λ > Σ the corner is not on Γ_1 (T(corner) = T0 > t_1). The admissible single constraint is at the L = 0 crossing, ℓ(G) = S_1G(e_1(0), 0).
2. §1.2: Thm 1.3(b) at k = 3/2 is certified by Prop. mono2 (`cert5`) only; the first certificate (`cover_A2`) does not close at k = 3/2 (paper `main.tex:1127`, 175,337 failed boxes).
3. "k > 1" in the old statement of Criterion B is harmless but superfluous; k > 1 is used only by the thesis's boundary terms (6.5.20), (6.5.27), (6.5.34), and in §9.5 for the endpoint log of the PV.
4. §1.3 "the thesis proof uses only (I) and (II)" is too strong: it also uses C¹ regularity of Û in E (Lemma 6.3.2), (6.3.20) and (6.5.19).
5. Remark (review minor 4, not used): if {s_n(·;e_n(L),L)/r²}_L were complete in F1 for some λ, then 𝒩_λ = {0} and λ would be excluded without any norm bound. The rapid decay of the P_J values (0.003 at 29Σ, float) is consistent with 𝒩_λ being small. Nothing here is proved.

The computational programme for Theorem 9.1(c) on ]Σ, ∞[ (one-λ majorant, λ-cells, threshold cell, tail) is in `embedded_cert/NOTES.md`.
