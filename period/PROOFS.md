# Target A2: derivatives of the period function, non-monotonicity in L for King models, sup T = T(E₀, 0) for polytropes, monotonicity of T for polytropes k ∈ {1/2, 3/4, 1, 5/4}, and the corner (E₀, 0)

27 November 2026. Written by one model in one session; reviewed adversarially by a separate agent the same day (`../review/REVIEW-A2-2026-11-27.md`: no fatal error; its must-fix and minor items are applied in this version); Sections 7–8 were reviewed separately (`../review/REVIEW-A2-PART2-2026-11-27.md`: no fatal error; its items are applied). Section 9 (28 November 2026) was reviewed in its k = 1 form by a separate agent (`../review/REVIEW-A10-2026-11-28.md`: no fatal error; its items are applied). The extension to further k and the code changes made after that review are under re-check. Notation as in `../paper/main.tex`: Section 4 (h_{E,L}, q, Q_{a,b}, T̃, F, the edge pairs) and Section 8.1 (isotropic models, W_{ℓ,c}). Throughout, the model is isotropic with ρ ∈ C¹(ℝ); this holds for polytropes and King models (paper Lemma 8.1(ii)). s_max is the maximiser of F on [0, R²].

## 1. Preliminaries

(P1) For (E, L) ∈ D₀, put ε := E₀ − E > 0. Then h_{E,L}(s) = F(s) − L − 2εs, with turning points 0 < a < b < R²: h(0) = −L < 0, h(R²) = −L − 2εR² < 0 because F(R²) = 0, and h > 0 between the zeros (paper Lemma 4.2(i)).

(P2) Conversely, for 0 < a < b ≤ s_max (more generally, whenever F(b) > F(a)) put ε := (F(b) − F(a))/(2(b − a)) > 0 and L := F(a) − 2εa = (bF(a) − aF(b))/(b − a). L > 0 because F is strictly concave (F″ = −2q < 0) with F(0) = 0, so F(a)/a > F(b)/b. The line s ↦ L + 2εs meets F exactly at a and b, so (E₀ − ε, L) ∈ D₀ is the orbit with turning points a, b. On [0, s_max], F is strictly increasing, so every pair 0 < a < b ≤ s_max is an orbit in D₀.

(P3) q is C¹ on (0, R²) with q′ < 0 there. Indeed q = πρ₀ + m/(4r³) with ρ₀ = ρ∘y and m of class C¹ in r > 0. In r, dq/dr = πρ′(y)y′ + (1/4)(m/r³)′, where ρ′(y) = 4πW_{0,0}(y) > 0 and y′ = −m/r² < 0 on (0, R), and (m/r³)′ = (3/r)((4π/3)ρ₀(r) − m/r³) < 0 because ρ₀ is strictly decreasing on [0, r]. Hence dq/dr < 0, and q′(s) = (2r)⁻¹ dq/dr < 0.

## 2. Exact derivative formulas

Write Q_{a,b}(a + σ(b − a)) = ∫₀¹ K_σ(τ) q((1 − τ)a + τb) dτ, with K_σ the hat density on [0, 1] with peak σ (paper Lemma 4.2(ii)), σ(φ) = (1 − cos φ)/2, Q(a) := Q_{a,b}(a), Q(b) := Q_{a,b}(b).

**Lemma A1.** On {0 ≤ a < b < R²} (one-sided in a at a = 0), T̃ is C¹ with

  ∂_a T̃ = ½ ∫₀^π Q^(−3/2) ∫₀¹ K_σ(τ)(1 − τ)|q′((1 − τ)a + τb)| dτ dφ > 0,
  ∂_b T̃ = ½ ∫₀^π Q^(−3/2) ∫₀¹ K_σ(τ) τ |q′((1 − τ)a + τb)| dτ dφ > 0,

where Q = Q_{a,b}(s(φ)).

*Proof.* On a compact subset of the domain, q′ is continuous and bounded on the segments involved (q is C¹ on [0, R²) by (P3) and, at s = 0, by the integral representation of Lemma A6, which needs only ρ ∈ C¹), and Q ≥ q(b) > 0. Differentiate under both integral signs; then use q′ < 0 (P3). ∎

**Lemma A2.** The turning points a(E, L), b(E, L) are C¹ on D₀, and

  ∂_E T = (2/(b − a)) [ b ∂_bT̃/Q(b) − a ∂_aT̃/Q(a) ],   ∂_L T = (1/(b − a)) [ ∂_aT̃/Q(a) − ∂_bT̃/Q(b) ].

*Proof.* Differentiating h(s) = (s − a)(b − s)Q_{a,b}(s) at the zeros gives h′(a) = (b − a)Q(a) > 0 and h′(b) = −(b − a)Q(b) < 0. h is C¹ in (s, E, L) with ∂_E h = 2s and ∂_L h = −1. By the implicit function theorem, ∂_E a = −2a/h′(a), ∂_E b = −2b/h′(b), ∂_L a = 1/h′(a) and ∂_L b = 1/h′(b) (note h′(b) < 0). Then T = T̃(a, b) (paper Lemma 4.2(i)) and the chain rule give the formulas. ∎

**Corollary A3.** (i) ∂_E T = −2b ∂_L T + 2 ∂_aT̃/Q(a). In particular, ∂_L T ≤ 0 at a point of D₀ implies ∂_E T > 0 there.
(ii) (L → 0) If a → 0 then ∂_E T → 2 ∂_bT̃(0, b)/Q(b) > 0. This recovers the monotonicity of T(·, 0) (thesis Lemma A.3.23).

*Proof.* (i) is algebra from A2; the positivity is A1. (ii) Set a = 0 in A2. ∎

## 3. The circular-orbit limit

**Lemma A4** (in the variables of the thesis, this is Straub's Lemmas A.4.6 and A.4.8, eqs. (A.4.17) and (A.4.23), written in r with derivatives of Ψ_L; the thesis does not analyse the sign of these limits. It is also the classical coefficient 5g″² − 3g′g‴ of the oscillator p² + U(s), U′ = g, see Section 6). Let 0 < c < s_max and let q be C² on a neighbourhood of c. For small d > 0 let (E_d, L_d) ∈ D₀ be the orbit with turning points c ∓ d (P2). Then

  lim_{d→0} ∂_L T(E_d, L_d) = −(π/48) q(c)^(−7/2) [5 q′(c)² − 3 q(c) q″(c)] = −(3π/32) q(c)^(−5/6) (q^(−2/3))″(c),
  lim_{d→0} ∂_E T(E_d, L_d) = −2c lim ∂_L T − (π/2) q′(c) q(c)^(−5/2).

*Proof.* Write t = c + d(2τ − 1) for the argument (1 − τ)a + τb. The hat-kernel moments are E_σ[τ] = (1 + σ)/3 and E_σ[τ²] = (1 + σ + σ²)/6. Hence E_σ[2τ − 1] = (2σ − 1)/3 = −cos φ/3 and E_σ[(2τ − 1)²] = (1 + cos²φ)/6. The case σ = 0 gives Q(a), and σ = 1 gives Q(b). All o(d) below are uniform in φ and τ because q″ is uniformly continuous near c. Write q, q′, q″ for their values at c.

- Q = q − q′ d cos φ/3 + o(d), so Q^(−3/2) = q^(−3/2)(1 + (q′/(2q)) d cos φ) + o(d).
- Q(a) = q − q′d/3 + o(d) and Q(b) = q + q′d/3 + o(d), so 1/Q(b) − 1/Q(a) = −(2/3) q′ d/q² + o(d).
- |q′(t)| = −q′ − q″ d(2τ − 1) + o(d).

Hence, using ∫₀^π cos φ dφ = 0, ∫₀^π cos²φ dφ = π/2 and ∫₀^π (1 + cos²φ) dφ = 3π/2:

  ∂_bT̃ − ∂_aT̃ = ½ ∫ Q^(−3/2) E_σ[(2τ − 1)|q′(t)|] dφ = (π/2) q^(−3/2) d [q′²/(12q) − q″/4] + o(d),
  ∂_aT̃ = (π/4)|q′| q^(−3/2) + O(d),   ∂_bT̃ = (π/4)|q′| q^(−3/2) + O(d)

(for ∂_aT̃: E_σ[1 − τ] = (2 − σ)/3, and ∫₀^π (2 − σ)/3 dφ = π/2). Then

  ∂_bT̃/Q(b) − ∂_aT̃/Q(a) = (∂_bT̃ − ∂_aT̃)/Q(b) + ∂_aT̃ (1/Q(b) − 1/Q(a)) = (π/24) q^(−7/2) d [5q′² − 3qq″] + o(d).

Dividing by b − a = 2d gives the first limit (A2). The identity (q^(−2/3))″ = (2/9) q^(−8/3)(5q′² − 3qq″) gives the second form. The limit of ∂_E T follows from A3(i) with b → c and ∂_aT̃/Q(a) → (π/4)|q′|q^(−5/2). ∎

The new content here is the form in terms of q and its reformulation as convexity of q^(−2/3), which makes the condition one-dimensional and independent of E. The review checked that the ∂_E limit equals thesis (A.4.17) to 12 digits on a test potential. Numerical checks: the limit matches the exact ∂_L T at d = 10⁻³ s_max to 6 digits for k = 1, k = 2 and King κ = 1 at three centres each; it matches at d = 0.05c for King κ = 5, 6.5, 7, 9 near the centre (probe outputs in `probe/`).

**Corollary A5 (necessary condition).** If 5q′(c)² − 3q(c)q″(c) < 0 for some 0 < c < s_max, then ∂_L T > 0 on a non-empty open subset of D₀. In particular, T is then not non-increasing in L on D₀: the monotonicity ∂_L T ≤ 0 expected in [HRS22] fails.

*Proof.* By A4, ∂_L T(E_d, L_d) > 0 for some small d. ∂_L T is continuous on D₀ (A1, A2). ∎

## 4. Regularity at the centre and Taylor coefficients

**Lemma A6.** Suppose ρ is C² on a neighbourhood of [y(√δ), κ] for some δ > 0. Then Y(s) := y(√s) is C³ on [0, δ], q is C² on [0, δ], and with P = ρ(κ), P₁ = ρ′(κ), P₂ = ρ″(κ):

  5q′(0)² − 3q(0)q″(0) = (16π⁴/315) P² (39 P₁² − 40 P P₂).

*Proof.* From y′ = −m/r² and m(r) = 4πr³ ∫₀¹ ρ(y(rt)) t² dt we get

  Y′(s) = −2π ∫₀¹ ρ(Y(st²)) t² dt,

and similarly m/r³ = 4π∫₀¹ ρ₀(st²)t² dt, so q(s) = π[ρ(Y(s)) + ∫₀¹ ρ(Y(st²)) t² dt].

Bootstrap. Y is continuous, so the right-hand side is continuous and Y ∈ C¹. Then ρ∘Y ∈ C¹, so the right-hand side is C¹ (differentiate under the integral) and Y ∈ C²; then ρ∘Y ∈ C² (ρ ∈ C²), the right-hand side is C² and Y ∈ C³. Hence q ∈ C² on [0, δ].

At s = 0: Y(0) = κ, Y′(0) = −(2π/3)P and Y″(0) = −2π ∫₀¹ ρ′(κ)Y′(0)t⁴ dt = (4π²/15)P P₁. With ρ₀ = ρ∘Y: ρ₀′(0) = P₁Y′(0) and ρ₀″(0) = P₂Y′(0)² + P₁Y″(0). From the integral form, q^(j)(0) = π ρ₀^(j)(0)(1 + 1/(2j + 3)), so

  q(0) = (4π/3)P,   q′(0) = (6π/5)ρ₀′(0),   q″(0) = (8π/7)ρ₀″(0).

Substituting:
- 5q′(0)² = (36π²/5)(4π²/9)P²P₁² = (16π⁴/5)P²P₁²;
- 3q(0)q″(0) = (32π²/7)P[(4π²/9)P²P₂ + (4π²/15)P P₁²] = π⁴P²[(128/63)P P₂ + (128/105)P₁²].

The difference is π⁴P²[(208/105)P₁² − (128/63)P P₂] = (16π⁴/315)P²(39P₁² − 40PP₂). ∎

For polytropes, ρ = c y^n with n = k + 3/2, so 39P₁² − 40PP₂ = c²κ^(2n−2) n (40 − n) > 0: the circular-orbit condition always holds at the centre. (The review compared the series formula with cancellation-free values of q, q′, q″ from the ODE: agreement to 4–5 digits.)

## 5. Theorem: the period function of deep King models is not monotone in L

**Theorem A7.** Let f₀ = (e^(E₀−E) − 1)₊ be the King model with κ = E₀ − U₀(0) ∈ [23/4, 20]. Then ∂_L T > 0 on a non-empty open subset of D₀, consisting of near-circular orbits close to the centre. In particular the monotonicity ∂_L T ≤ 0 on D₀ fails. (That ∂_L T < 0 elsewhere, e.g. near circular orbits close to s_max, holds in floating point but is not certified here; with it, T would be non-monotone in L. ∂_E T > 0 on every orbit where ∂_L T ≤ 0, by Corollary A3.)

*Proof.* For King models ρ = (4π/3)W_{1,0}, ρ′ = 4πW_{0,0} and ρ″ = 4πW_{−1,0}. Here W_{−1,0}(y) := ∫₀^y (2(y − e))^(−1/2) e^e de. For King models every W_{ℓ,0}, ℓ ≥ −1, is the power series Σ_j 2^(ℓ+1/2) B(ℓ+3/2, j+1) y^(ℓ+j+3/2)/j! (expand e^e and integrate termwise). Differentiating termwise, which is legitimate for y > 0 by local uniform convergence of the differentiated series, and using (ℓ + j + 3/2)B(ℓ + 3/2, j + 1) = (ℓ + 1/2)B(ℓ + 1/2, j + 1), gives W_{ℓ,0}′ = (2ℓ + 1)W_{ℓ−1,0}, in particular W_{0,0}′ = W_{−1,0}. The closed forms are W_{ℓ,0}(y) = 2^(ℓ+1/2)(ℓ + 3/2)⁻¹ y^(ℓ+3/2) ₁F₁(1; ℓ + 5/2; y) for ℓ = −1, 0, 1, by the series argument of Lemma 8.1(iii). ρ is smooth for y > 0, so Lemma A6 applies.

The certificate `cert/king_centre.py` (Arb, 160 bits) shows D(κ) := 39ρ′(κ)² − 40ρ(κ)ρ″(κ) < 0 for every κ ∈ [23/4, 20]. It covers the interval adaptively by 2,488 subintervals [α, β]. On each it uses D ≤ 39ρ′(β)² − 40ρ(α)ρ″(α), valid because every W_{ℓ,0} is non-decreasing (a power series with non-negative coefficients times a power of y), and evaluates only at exact rational points.

By Lemma A6, 5q′(0)² − 3q(0)q″(0) < 0. Since q ∈ C²[0, δ], the same holds on [0, δ′] for some δ′ > 0. Take c ∈ (0, min(δ′, s_max)) and apply Corollary A5. ∎

The certificate also gives D(5.74) > 0 > D(5.75): κ_c ≈ 5.7454, the root of 117 W_{0,0}² = 40 W_{1,0} W_{−1,0}, is the threshold of the **centre** criterion only. It is not the onset of non-monotonicity. In floating point (review), 5q′² − 3qq″ already becomes negative at κ = 5.2 in a thin band s/s_max ≈ 0.015–0.05 slightly away from the centre (positive everywhere on (0, s_max] at κ = 5.0 and 5.1), and direct quadrature confirms ∂_L T > 0 at κ = 5.2, 5.3 and 5.6. Corollary A5 with an interval certificate of q, q′, q″ at one interior point would push the theorem down to about κ = 5.2. Straub's thesis, Observation 8.2.6, reports in floating point that King models are decreasing in L up to κ ≈ 5.5 and not monotone above; the theorem makes the failure of L-monotonicity rigorous for 23/4 ≤ κ ≤ 20 and locates it at near-circular low-energy orbits. Physically, King models with W₀ = κ of about 5.75 to 20 (covering many globular-cluster fits) have radial periods that increase with angular momentum for some low-energy, nearly circular orbits.

## 6. What did not work (Route I of the statement)

- **Schaaf's criterion.** At fixed E, T as a function of the level −L is the period function of the oscillator p² + U(s), U = −F + 2(E₀ − E)s, with U″ = 2q independent of E. Schaaf's criterion (as quoted in Chouikha, Applicationes Math. 32 (2005), p. 309, criterion (C3)) asks for 5g″² − 3g′g‴ > 0 with g = U′, i.e. 5q′² − 3qq″ > 0 on the interval swept by the orbits. It holds on an inner part of the support only: for k = 1 it fails for s ≳ 0.6R², and for the orbits near (E₀, 0) the swept interval reaches R². So it does not give ∂_L T < 0 on all of D₀. It would give ∂_L T < 0 for orbits with r₊² inside the region where the condition holds, but the original hypotheses of Schaaf (1985) were not read, so this is not used.
- **Chicone's criterion** ((G/g²)″ ≥ 0 at each energy level). In floating point it holds at intermediate energies but fails for E near E₀ in the outer part of the well (k = 1, King κ = 1, k = 2; `probe/chicone_output_2026-11-27.txt`). The negative values there at the deepest energies lie near the well centre and are probably artifacts of the finite differences.
- **The direct computation** still indicates (floating point) ∂_L T < 0 on all of D₀ for k = 1, 2.2 and King κ = 1, 5, with no violation on 841-orbit grids. The positive statement (A2a) therefore needs Route II, a two-dimensional certificate of the sign of ∂_aT̃/Q(a) − ∂_bT̃/Q(b), or a sharper criterion.

## 7. Strengthened King result: both signs of ∂_L T

**Corollary A5′.** If 5q′(c)² − 3q(c)q″(c) > 0 for some 0 < c < s_max with q ∈ C² near c, then ∂_L T < 0 on a non-empty open subset of D₀. (Proof as for A5.)

**Lemma A8 (pointwise form in r).** With r = √s, q_r = dq/dr and Δ := m/r³ − (4π/3)ρ₀ ≥ 0,

  5q_s² − 3q q_ss = (5q_r² − 3q q_rr + 3q q_r/r)/(4r²),
  q_r = −πρ′(y) m/r² − 3Δ/(4r),
  q_rr = πρ″(y) m²/r⁴ + πρ′(y)(Δ − (8π/3)ρ(y)) + 3Δ/r²,
  d/dr (r³Δ) = (4π/3) r ρ′(y) m.

*Proof.* q_s = q_r/(2r) and q_ss = (q_rr − q_r/r)/(4r²). Differentiate q = πρ(y) + m/(4r³) using y′ = −m/r² and m′ = 4πr²ρ. For the last identity, r³Δ = m − (4π/3)r³ρ₀ and ρ₀′ = −ρ′(y)m/r². ∎

**Certificates** (`cert/king_interior.py`, `cert/run_interior.py`, `cert/king_points.py`, `cert/king_centre.py`):
- y(r₀) and m(r₀) are enclosed for all κ in an interval by the second-order step of the paper (Lemma 8.5), started from y(0) ∈ [κ_lo, κ_hi]. This is valid because ω = exp is the same for all King models and Lemma 8.5 uses only bounds on y(0).
- Δ(r₀) is the intersection of two enclosures: the definition evaluated on the enclosures of m and y, and the integral of the ODE above with monotone cell bounds (ρ′(y(u)) ∈ [ρ′(y^L_{j+1}), ρ′(y^H_j)], m(u) ∈ [m^L_j, m^H_{j+1}]).
- ρ^(j)(y) are bounded at the ends of the y-enclosure (each W_{ℓ,0} is non-decreasing).
- c < s_max is certified as F′(c) = 2y(r₀) − m(r₀)/r₀ > 0 (F is concave).

Results (160 bits):

| statement | range | certificate | cells |
|---|---|---|---|
| S(c) < 0 at r₀ = 163/10000 | κ ∈ [26/5, 11/2] | interior cover, n = 8000 | 3,000 intervals, max N/q² ≤ −11.0 |
| S(c) < 0 at r₀ = 1/100 | κ ∈ [11/2, 23/4] | interior cover, n = 8000 | 400 intervals, max N/q² ≤ −1.41 |
| S(0) < 0 (centre) | κ ∈ [23/4, 20] | `king_centre.py` | 2,488 |
| S(0) > 0 (centre) | κ ∈ [26/5, 287/50] | `king_centre.py pos` | 730 |
| S(c) > 0 at the listed r₀ | κ = 6, 7, 8, 9, 10, 12 | point certificates, n = 8000 to 128,000 | 6 |

**Theorem A8.** For the King model with κ = E₀ − U₀(0):
(a) if 26/5 ≤ κ ≤ 20, then ∂_L T > 0 on a non-empty open subset of D₀;
(b) if 26/5 ≤ κ ≤ 287/50, or κ ∈ {6, 7, 8, 9, 10, 12}, then ∂_L T < 0 on a non-empty open subset of D₀.
Hence for κ ∈ [26/5, 287/50] ∪ {6, 7, 8, 9, 10, 12}, ∂_L T takes both signs on D₀: the period function is neither non-increasing nor non-decreasing in L on D₀. (This does not by itself say that a single section T(E, ·) is non-monotone, although near circular orbits the sign is set by the circular-orbit coefficient at that radius.)

*Proof.* (a) For κ ∈ [26/5, 11/2] use Corollary A5 at c = (163/10000)²; for [11/2, 23/4] at c = 10⁻⁴; for [23/4, 20] use Theorem A7. (b) For κ ∈ [26/5, 287/50] the centre value S(0) > 0 (Lemma A6) and continuity give S > 0 on some [0, δ′]; then apply Corollary A5′. For the listed κ use A5′ at c = r₀². ∎

Comparison with Straub's thesis, Observation 8.2.6 (floating point: King models decreasing in L up to κ ≈ 5.5, not monotone above): the theorem proves the failure of L-monotonicity from κ = 5.2 on, somewhat below the numerical estimate there. In floating point the onset is between κ = 5.1 and 5.15, in a thin band of near-circular orbits slightly away from the centre (`probe/band_output_2026-11-27.txt`), which a coarse grid in (E, L) can miss.

## 8. Theorem: sup T = T(E₀, 0) for polytropes (Hadžić–Rein–Straub assumption (1.38))

**Theorem A9.** Let k ∈ {1/10, 1/4, 1/2, 3/4, 1, 5/4, 3/2, 7/4, 2} and κ > 0. For the isotropic polytrope f₀ = (E₀ − E)₊^k with E₀ − U₀(0) = κ,

  T(E, L) < lim_{(E′,L′)→(E₀,0)} T(E′, L′) = T̃(0, R²) for all (E, L) ∈ D₀.

So sup_{D₀} T = T(E₀, 0), the period of the radial orbit of maximal energy, and the supremum is not attained. (The limit is the value at the corner of HRS's extension of T to L = 0; it equals T̃(0, R²) because T(E, L) = T̃(a, b) with a = r₋², b = r₊² continuous in (E, L) up to (E₀, 0), where (a, b) → (0, R²), and T̃ is continuous on {0 ≤ a < b} by Lemma A1 and paper Lemma 4.2.)

*Proof.* By scaling (paper Section 7.2) it suffices to take κ = 1. Let (E, L) ∈ D₀ with left turning point a. By paper Lemma 4.4, T(E, L) ≤ g(a) := T̃(a, β(a)), where β(a) is the right partner with F(β(a)) = F(a), and 0 < a < s_max. It suffices to show g(a) < T̃(0, R²) for 0 < a < s_max. The certificate `cert/edge_sup.py` (Arb, 160 bits) does this in three parts.

1. **T₀ := T̃(0, R²) ≥ T₀⁻.** T̃ is non-decreasing in b (paper Lemma 4.2(iii)), so T₀ ≥ T̃(0, t_jL) for a node t_jL < R². On [φ_i, φ_{i+1}], Q(s(φ)) ≤ Q(s(φ_i)) (Q is non-increasing in s). Q is bounded above by the hat average of the step majorant q ≤ q^H_j on [t_j, t_{j+1}] (q non-increasing), evaluated with prefix sums. So T₀ ≥ Σ Δφ_i / √(upper bound).
2. **a ∈ [A, s_max), A = t_{i₀}.** This is the covering of the paper's Section 6.1, item 3, started at i₀. Every edge pair with a ∈ [t_i, t_next] has T̃ ≤ T̃(t_next, t_J), where t_J ≥ β(t_i), bounded by paper Lemma 5.4. The loop ends with the tail bound π/√q(t_J), valid for all a ≥ t_i (paper Lemma 4.2(iv)). All bounds are checked to be < T₀⁻.
3. **a ∈ (0, A].** g′(a) = ∂_aT̃ + ∂_bT̃ β′(a), with β′(a) = F′(a)/F′(β(a)) < 0. On the box a ∈ [0, A], b ∈ [B₀, B₁], where B₀ ≤ β(A) and B₁ ≥ R²:
   - **Bounds on Q.** Q_{a,b}(a + σ(b − a)) lies between its values at the corners (A, B₁) and (0, B₀), by monotonicity in a and b. Within a φ-cell it lies between its values at the cell ends, by monotonicity in s.
   - **Kernel bounds.** The kernel K_σ is bounded over each φ-cell by the explicit max/min kernels.
   - **Bounds on |q′|.** |q′(t)| is bounded on each τ-cell by the extremes of cell bounds over the range t ∈ [τB₀, (1 − τ)A + τB₁]. These use |q_s| = |q_r|/(2r) with |q_r| = πρ′m/r² + 3Δ/(4r) (Lemma A8, two non-negative terms), and the global bound |q_s| ≤ (4/5)π²ρ(κ)ρ′(κ), from m/r³ ≤ (4π/3)ρ(κ) and Δ/r² ≤ (16π²/45)ρ′(κ)ρ(κ).
   - **Conclusion.** This gives U_a ≥ sup ∂_aT̃ and L_b ≤ inf ∂_bT̃ (Lemma A1). Also |β′| ≥ ℓ := F′(A)/(M/R), because F′ is decreasing and F′(R²) = −M/R. The check U_a < L_b ℓ gives g′ < 0 on (0, A]. Since g is continuous at 0 with g(0+) = T₀, g(a) < T₀ there.

Results (`cert/edge_sup_points_2026-11-27.jsonl`; lower bounds rounded down, upper bounds rounded up, as in the paper's Table tab:sup):

| k | n | A/s_max | T₀ ≥ | cover ≤ | U_a | L_b ℓ |
|---|---|---|---|---|---|---|
| 1/10 | 16,000 | 0.01 | 0.98483 | 0.98414 | 10.47 | 14.64 |
| 1/4 | 16,000 | 0.01 | 1.16357 | 1.16164 | 10.96 | 14.74 |
| 1/2 | 16,000 | 0.01 | 1.52071 | 1.51845 | 11.90 | 15.01 |
| 3/4 | 16,000 | 0.01 | 1.97645 | 1.97283 | 13.00 | 15.37 |
| 1 | 16,000 | 0.01 | 2.57076 | 2.56599 | 14.31 | 15.79 |
| 5/4 | 32,000 | 0.003 | 3.36580 | 3.36520 | 14.94 | 17.65 |
| 3/2 | 32,000 | 0.003 | 4.46064 | 4.45996 | 16.60 | 18.47 |
| 7/4 | 64,000 | 0.003 | 6.02501 | 6.02338 | 17.89 | 19.92 |
| 2 | 64,000 | 0.003 | 8.36591 | 8.36366 | 20.29 | 21.12 |

Each record stores n, the numbers of φ- and τ-cells and hashes of the code. The rows k = 7/4 and k = 2 (added 2026-11-28; record `cert/edge_sup_points_ext_2026-11-28.jsonl`, same edge_sup.py hash 0f29a51c…; commands `python3 edge_sup.py 7/4 1.3325 64000 0.003 600 600` and `python3 edge_sup.py 2 1.6836 64000 0.003 600 600`, φ- and τ-cells 600) use r_end = 1.3325 and 1.6836. A finer run at k = 2 (`python3 edge_sup.py 2 1.6836 128000 0.003 1000 1000`, third line of the same record) also certifies, with T₀⁻ = 8.36604, cover ≤ 8.36346, U_a = 19.79 < L_bℓ = 21.39. The q-cell bounds at these k were checked in floating point (`cert/validate_qbounds_ext_2026-11-28.txt`, 0 violations). The earlier attempt at k = 2 (`python3 edge_sup.py 2 1.6836 32000 0.001 300 300`, record `cert/edge_sup_k2_fail_2026-11-27.json`: U_a = 21.20 against L_b ℓ = 21.17 (rounded down), and the cover also failed) failed because its corner box was too small: the cover bound at the first cell (8.3687) exceeded the true T₀ ≈ 8.3672, so no refinement of T₀⁻ could help; A/s_max = 0.003 gives the cover room, and part (3) still passes. At k = 3 the cover fails (not retried). Covers in k (intervals of width about 10⁻³) would need a small change of interface (the polytrope model already accepts a k-interval) and were not run.

*Remarks.* This is the property (1.38)/(8.42) assumed in [HRS22], here for these isotropic polytropes; HRS's Theorem 8.15 itself concerns shells with L₀ > 0 (and k + l ≤ 0), so it does not apply to them. Hypothesis (5.4.22) of Straub's Corollary 5.4.4 (finitely many eigenvalues in the gap, 1 < k < 7/2, so here k = 5/4, 3/2, 7/4 and 2) is stated on the closure D̄₀ minus the corner; Theorem A9 gives it on D₀, and Corollary A14 (Section 10) on the closure. The other hypothesis there, the C¹ extension (5.4.23) to all of D̄₀, is not proved; but the thesis proof uses it only through (5.4.26), which Lemma A12 supplies (Section 10, caveats). Novelty was checked against HRS and Straub's thesis (whose Appendix A proves only the boundary statements A.3.23, A.4.3; its sup-T statements are numerical, Observations 8.2.1, 8.2.4), not by a fresh literature sweep. Theorem A9 does not give ∂_E T > 0 or ∂_L T < 0 inside D₀; for k = 1/2, 3/4, 1 and 5/4 that is Theorem A10 (Section 9). It does show that T is maximal only in the limit at the corner (E₀, 0).

## 9. Theorem: ∂_L T < 0 and ∂_E T > 0 on D₀ for the polytropes k = 1/2, 3/4, 1, 5/4 (A2a)

28 November 2026. The k = 1 version was reviewed by a separate agent (`../review/REVIEW-A10-2026-11-28.md`, sha256 f5c24d60…5d96f964c: no fatal error). Its items M1, M2 and m1–m10 are applied below and in the code. A focused re-check of the code changes, the reruns and the extension to k = 1/2 and 3/4 (`../review/RECHECK-A10-2026-11-28.md`) found no fatal error; its text items are applied. The k = 5/4 record (same code, finished after the re-check) was checked only by `check_cover_A2.py` and the consistency checks below.

**Theorem A10.** Let k ∈ {1/2, 3/4, 1, 5/4} and let f₀ = (E₀ − E)₊^k be the isotropic polytrope with any central value κ = E₀ − U₀(0) > 0. Then

  ∂_L T(E, L) < 0  and  ∂_E T(E, L) > 0  for every (E, L) ∈ D₀.

So the period function is strictly increasing in E and strictly decreasing in L. This is the monotonicity expected in [HRS22] (cf. Corollary A5), here proved for these models.

*Reduction.* By scaling (paper Section 7.2) it suffices to take κ = 1. Under scaling, T is multiplied by a positive constant and (E, L) is mapped affinely with positive factors, so the signs of ∂_E T and ∂_L T are preserved. By Corollary A3(i), the second claim follows from the first. By (P1), (P2) and Lemma A2, ∂_L T < 0 on D₀ is equivalent to

  Ψ(a, b) := ∂_bT̃/Q(b) − ∂_aT̃/Q(a) > 0  for all 0 < a < b with F(b) > F(a),                (9.1)

since Ψ = −(b − a) ∂_L T. Every such pair has a < s_max and b < R². Indeed, F is unimodal (ingredient 4 below), F(b) > F(a) with b > a forces a < s_max, and F(b) > F(a) ≥ 0 forces b < R², because F < 0 beyond R².

The proof is the same for each k; the k-dependent data are in the table under *Result*.

**Ingredients** (Arb, 160 bits).
1. *Steady state.* y and m are enclosed at the nodes r_j = j·r_end/n (n = 16,000; r_end > R, see the table) by the second-order step of paper Lemma 8.5 (`../cert3/steady.py`). Put t_j = r_j².
2. *Cell bounds of q, |q′| and q″ on [t_j, t_{j+1}]* (`cert/qbounds.py`).
   - Representation: q^(i)(s) = π[ρ₀^(i)(s) + I_i(s)] with I_i(s) = ∫₀¹ ρ₀^(i)(st²) t^{2i+2} dt (i = 0, 1, 2; Lemma A6).
   - One-signed identities: ρ₀′ = −ρ′(y)m/(2r³) ≤ 0 and ρ₀″ = ρ″(y)(m/(2r³))² + ρ′(y)·3Δ/(4r²) ≥ 0, with Δ = m/r³ − (4π/3)ρ₀ ≥ 0 (Lemma A8).
   - Regularity: ρ = c_k y₊^{k+3/2}, so ρ″ = c_k(k + 3/2)(k + 1/2) y₊^{k−1/2}. For k > 1/2, ρ ∈ C²(ℝ) and q ∈ C²[0, R²]. For k = 1/2, ρ″ jumps at y = 0 only. Then q is C² on [0, R²), q′ is absolutely continuous on [0, t_n] (ρ′(0) = 0), and the cell bounds enclose both one-sided values of q″ on the cell containing R² (checked in the re-check: the jump 123.54 → 51.49 lies in [51.457, 123.607]). The representation of q″ through I₂ remains valid across R²: ρ₀′ is Lipschitz and ρ₀″ jumps only at R², a null set, so I₁(s) = ∫₀¹ρ₀′(st²)t⁴dt may be differentiated under the integral (dominated convergence). Method N, the only method that uses q″ pointwise, meets only boxes with b₁ < R²/2 in every record (for k = 1/2 the largest is t_{9631} = 0.0831 against R²/2 ≈ 0.108), where q is C². This restriction is a convenience, not needed for validity.
   - Monotonicity used: ρ, ρ′ and ρ″ are non-decreasing in y (for ρ″ this needs k ≥ 1/2, which is why the theorem starts at k = 1/2); m/r³ = 4π∫₀¹ρ₀(r²u²)u² du is non-increasing in r (node values at the cell ends); r³Δ is increasing.
   - ρ₀ and |ρ₀′| are non-increasing in s, so I₀ and I₁ are too and lie between their node values I_i(t_j) = (2t_j^{i+3/2})⁻¹∫₀^{t_j}ρ₀^(i)v^{i+1/2}dv. These are enclosed by prefix sums of the cell bounds.
   - I₂ is enclosed by the running extremes of the cell bounds of ρ₀″ (divided by 7), intersected with the prefix form.
   - Also intersected: the pointwise lower bounds m/r³ ≥ (4π/3)ρ₀(r) and Δ/r² ≥ (16π²/45)ρ′(y(r))ρ(y(r)), and the global upper bounds of Section 8.
   - Checks (not part of the proof): for each k, on 672 cells × 3 points the bounds contain floating-point values of the Lemma A8 formulas on an ODE solution (rtol 2·10⁻¹⁴, atol 10⁻³⁰; every 23rd cell from cell 60). There was no violation for k = 1/2, 3/4, 1, 5/4 or 3/2 (`cert/validate_qbounds.py`, output `cert/validate_qbounds_2026-11-28.txt`). The sample does not contain the cell holding R²; that cell was checked separately for k = 1/2 in the re-check. The re-check also evaluated an independent floating-point model of Ψ at 48,725 points of all 9,749 certified k = 1/2 boxes and at 5,388 points of 600 k = 3/4 boxes, with no violation. For k = 1 the upper bounds on the first cell also equal the exact centre values q(0) = 19.85099150…, |q′(0)| = 1024π⁴/225 = 443.31959652… and q″(0) = 12571.90506141… (Lemma A6).
   - Relative widths for k = 1 over cells 0–15533: at most 7.1·10⁻⁴ (q), 1.0·10⁻³ (|q′|) and 1.4·10⁻² (q″); medians 5.9·10⁻⁴, 6.8·10⁻⁴ and 1.6·10⁻³.
3. *Convexity.* q″ ≥ 0 holds analytically: on (0, R²), q″ = π[ρ₀″ + I₂] with ρ₀″ ≥ 0 by the identity in ingredient 2 (both terms are ≥ 0 for k ≥ 1/2), so I₂ ≥ 0 as well; beyond R², q = M/(4s^{3/2}). Since q′ is absolutely continuous, |q′| is non-increasing on [0, t_n]. (The code also checks that the cell lower bounds of q″ are positive below t_surf. That check is redundant.)
4. *Unimodality of F.* F′(s) = 2y − m/r is strictly decreasing in r (its r-derivative is −m/r² − 4πρr < 0). F′(t_{j_max}) < 0 is certified, so s_max < t_{j_max}. Here j_max is the first node at or after the floating-point argmax of F where this is certified (at most 3 steps later; table).

**Method N** (near the diagonal; `cert/box_norm.py`, `cert/box_bracket.py`).
- Setup: c = (a + b)/2, d = (b − a)/2, u = 2τ − 1, hat density k_p(u) with p = −cos φ.
- Symmetrising φ ↦ π − φ gives Ψ = d·B with B = X₁/Q(b) + T̃_a·Y/(Q(a)Q(b)). X₁ and Y involve averages of q″ and q′ over [c − d|u|, c + d|u|] and the divided difference of x^{−3/2} (`box_bracket.py` docstring, which writes these averages as mean-value points ξ; the code uses the averages).
- Normalisation: multiply by q(c)^{7/2}/q′(c)² > 0 and write each ingredient as a ratio to its value at c:
  - q(t)/q(c) = exp(∫_c^t λ) with λ = q′/q;
  - |q′(t)|/|q′(c)| = exp(∫_c^t μ) with μ = q″/q′;
  - q″(t)q(c)/q′(c)² = R(t)·A(t) with R = qq″/q′² and A(t) = [q(c)/q(t)]·[q′(t)/q′(c)]² > 0. The average of R·A therefore lies in [min R, max R]·(average of A), since A > 0.
  Each exponent is enclosed by (t − c)·[min g, max g] over the cells between c and t. Symmetric averages of exp(∫_0^w g) over w ∈ [−D, D] are bounded by ½(φ₁(Dg_l) + φ₁(−Dg_h)) ≤ · ≤ ½(φ₁(Dg_h) + φ₁(−Dg_l)), with φ₁(z) = (e^z − 1)/z evaluated by its Taylor polynomial plus an explicit remainder.
- The base values at d = 0 are exact: T̃_a, T̃_b ↦ π/4, Y ↦ 2/3, X₁ ↦ π/24 − R(c)π/8, so Bn → (π/24)(5 − 3R(c)), as in Lemma A4. Only the O(d) deviations are enclosed. R(c) appears both in the base value and in the deviation term (R(t) − R(c)) and is enclosed separately in each, so its cancellation is lost. The overestimate is therefore first order in the c-extent of the box (about (π/4)·width of the enclosure of R(c)); this costs sharpness, not validity.
- Kernel masses of the hat density over u-cells × φ-cells are exact: the max and min densities over a φ-cell are piecewise linear, with the crossing point computed. The enclosures are widened by 2⁻¹⁵⁰ to cover kinks that fall within a ball radius of a u-node.
- For boxes with d₀ > 0 the result is intersected with the direct form (Tbn/Qbn − Tan/Qan)/(−λ(c)·d).
- Bn > 0 on a box gives Ψ > 0 for its pairs with d > 0.
- Used on boxes that meet the diagonal or have d_max ≤ 0.012, with M = P = 40 φ- and u-cells.

**Method F** (away from the diagonal; `cert/far.py`, `box_psi`).
- Setup: s = a + σ(b − a), t = (1 − τ)a + τb, E_σ the hat law on τ with peak σ. Put
  - Q_σ = E_σ[q(t)],
  - A_σ = E_σ[(1 − τ)|q′(t)|],
  - C_σ = E_σ[|q′(t)|],
  - B_σ = C_σ − A_σ = E_σ[τ|q′(t)|] ≥ 0.
  By Lemma A1, ∂_aT̃ = ½∫₀^π Q_σ^{−3/2}A_σ dφ and ∂_bT̃ = ½∫₀^π Q_σ^{−3/2}B_σ dφ.
- Monotonicity: q and |q′| are non-increasing (ingredient 3), t is non-decreasing in a, b and τ, and E_σ increases stochastically in σ. So Q_σ, A_σ and C_σ are non-increasing in a, in b and in σ (for A_σ, (1 − τ)|q′(t)| is non-increasing in τ), and so are Q(a) and Q(b).
- On a box [a₀, a₁] × [b₀, b₁] (a₁ < b₀) and a φ-cell [φ_j, φ_{j+1}]: lower bounds come from the corner (a₁, b₁) at a node at or above s(σ_{j+1}), and upper bounds from the corner (a₀, b₀) at a node at or below s(σ_j). For B_σ, B ∈ [C_lo − A_hi, C_hi − A_lo] ∩ [0, ∞). M = 400 φ-cells.
- At node triples (a, s, b), C and A are bounded in two ways and the results intersected:
  - (i) integration by parts in τ, from the cell bounds of q (prefix sums against 1 and t, with sign-split weights);
  - (ii) directly from the cell bounds of |q′| (prefix sums against 1, t and t²), with the non-negative weights
    C = (1/L)[2/(s − a)∫_a^s (t − a)|q′| + 2/(b − s)∫_s^b (b − t)|q′|],
    A = (1/L²)[2/(s − a)∫_a^s (t − a)(b − t)|q′| + 2/(b − s)∫_s^b (b − t)²|q′|],
    where L = b − a. At σ = 0, C = (2/L²)∫(b − t)|q′| and A = (2/L³)∫(b − t)²|q′|; at σ = 1, C = (2/L²)∫(t − a)|q′| and A = (2/L³)∫(t − a)(b − t)|q′|.
  - Form (i) divides the q-widths by L and is useless on short segments near the centre, where form (ii) does the work. Form (i) is dropped when the sign of one of its weights cannot be certified on a cell.

**Cover** (`cert/cover_A2.py`).
- The rectangle a ∈ [0, t_{a_top}], b ∈ [0, t_surf] is restricted to b > a and tiled by an initial grid of 32 × 64 index boxes. Here a_top = j_max + 5, so t_{a_top} > s_max, and surf is the first node with F(t_surf) < 0 certified.
- Exclusion: a box with b₀ > t_{j_max} and F(b₀) < F(a₀) certified (upper bound of F(b₀) below lower bound of F(a₀)) is discarded. By unimodality, F(b) ≤ F(b₀) < F(a₀) ≤ F(a) for all its pairs with a ≤ s_max, and F(b) < F(a) also when s_max < a < b.
- Each remaining box is certified by Method N (boxes meeting the diagonal or with d_max ≤ 0.012) or Method F, with the other method as fallback. Otherwise it is split along its longer side, up to depth 16.

**Result.** Records `cert/cover_A2_k{K}_2026-11-28.jsonl` (one line per final box) and `.log` (counts, method parameters and source hashes; r_end is not in the log and is given in the table), with K = 1_2, 3_4, 1, 5_4. Run with `NA=32 NB=64 python3 cover_A2.py k r_end 16000 40 400 16 13 OUT.jsonl`. Wall-clock times are for 13 processes on a shared machine (load average 160–280).

| k | r_end | j_max | t_{j_max} (> s_max) | a_top | surf | initial boxes | final boxes | Method N | Method F | discarded | failed | seconds |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 1/2 | 0.4788 | 9057 | 0.073458 | 9062 | 15533 | 1,482 | 10,123 | 1,277 | 8,472 | 374 | 0 | 348 |
| 3/4 | 0.586 | 8825 | 0.104468 | 8830 | 15534 | 1,499 | 23,189 | 2,231 | 20,509 | 449 | 0 | 718 |
| 1 | 0.7148 | 8605 | 0.147785 | 8610 | 15534 | 1,513 | 53,302 | 4,136 | 48,619 | 547 | 0 | 2,204 |
| 5/4 | 0.8731 | 8402 | 0.210210 | 8407 | 15534 | 1,526 | 147,565 | 9,178 | 137,631 | 756 | 0 | 11,343 |

- JSONL sha256: k = 1/2 c2833eec46401296c471a5226bedf62f68d234dd7f5945ea3f0e8ce259051325; k = 3/4 d3055b408fce622859796459d475a0c42ada06f70c8b9bb0530c9250d0201dcb; k = 1 a58620c46baaaa2b347a95e64d34c8cb97ea748f97efb74394692b5559044c03; k = 5/4 0aaffbd1654c5f89a519983c1226ed395c4653e0bd01a74f2408ac738262e0dc.
- Source hashes (sha256, first 16 hex digits), taken when each run started and equal when it ended (`code_unchanged: true` in every log): `cover_A2.py` b83162c59d33408a, `box_norm.py` c721e8a19d1398ea, `box_bracket.py` 27bfdc2990a2c330, `far.py` 07a552890f4876ad, `qbounds.py` f53c4e8b967f170a, `check_cover_A2.py` d05db12ace24cac3, `../../cert3/steady.py` ead4237447e7377d, `../../cert/certify.py` 39531f1edf564017.
- The check `cert/check_cover_A2.py` (logs `cert/check_cover_A2_k{K}_2026-11-28.log`) recomputes the steady state, j_max, a_top and surf. It verifies each exclusion and rasterises the final boxes over the a_top × surf index cells: in every record, every cell meeting {b > a} is covered and none is covered twice. It is a separate script, not an independent implementation: it reuses `../cert3/steady.py`. It does not re-verify the per-box certificates; it trusts `status == "ok"`. Those are replayed by rerunning `cover_A2.py`. The set of final boxes and their `lower` values are deterministic, but the line order depends on process scheduling, so a rerun reproduces the sha256 of the sorted lines (`sort FILE | shasum -a 256`), not that of the file. Sorted-line sha256: k = 1/2 0ffebddecb592846067c03cb857fb91d98af4203feec82efc75c5f0639a444fb; k = 3/4 cdc1b3c4cde9e1800705b27b0e2221c6857138d8c02740c037081b5b8e1fe25a; k = 1 019fa764db0f9c02fda54fe8f0f657ac942c7a4224f18ea8118878712241926d; k = 5/4 4dc73c03f6cc588b35e687854f1846dcdde6220a20ccd2c2c431b422d0308b73.
- The `lower` values in the records are floating-point roundings of the Arb lower bounds, kept for information. Only the Arb decisions Bn > 0 and Ψ > 0 are part of the proof.
- Earlier records of the same runs, made with the code before the review fixes, are kept in `cert/prelim_2026-11-28/`. The k = 1 record there is the one the review checked (sha256 00a0300b…ecd0ba65f). For each k the new records have the same set of final boxes as the preliminary ones, with identical `lower` values (re-check). The preliminary k = 5/4 record is incomplete and is not used.

- Known code items, left unchanged so that the recorded source hashes stay valid (none affects a result): `qbounds.d2rho_bounds` assumes ρ″ non-decreasing in y (k ≥ 1/2) without asserting it, and the `qbounds.py` docstring says "C² on the support", which is inexact for k = 1/2; the docstrings at `box_norm.py:15–16` ("not decorrelated in c", contradicted by the Method N text above), `far.py:12` (q″ > 0 "certified"; it is analytic) and `far.py:303–304` are stale; `far.py:38` (legacy, not called by the cover) checks q″ on all cells; `cover_A2.py:112` is a comment with no code; the logs do not record r_end. These are to be fixed together with the next rerun.

Hence (9.1) holds for each k in the table, which proves Theorem A10. ∎

*Remarks.*
1. The two cheaper routes failed: Schaaf's criterion and Chicone's criterion (Section 6) both fail in the outer part of the well. What made a direct two-dimensional certificate feasible was (a) the normalised form near circular orbits and (b) corner monotonicity away from them, which rests on the convexity q″ ≥ 0 (ingredient 3).
2. Combined with Theorem A9, for these k: T is increasing in E, decreasing in L, and sup T = T(E₀, 0) is not attained. Which of HRS's hypotheses beyond (1.38) these settle was not re-audited here.
3. Novelty was checked only against HRS and Straub's thesis, not by a fresh literature sweep: Straub's Observations 8.2.1–8.2.6 are numerical, and Appendix A proves only boundary statements.

## 10. The corner (E₀, 0): C¹ extension, strict signs and the closure

28 November 2026. Reviewed adversarially by a separate agent (`../review/REVIEW-A11-A15-2026-11-28.md`: no fatal error; its must-fix items M1–M3 and minor items m1–m10 are applied below; m11 concerns code and is deferred to the next rerun). Motivated by the hypothesis audit `../review/HRS-HYPOTHESIS-AUDIT-2026-11-28.md`, which found that Theorems A9–A10 make no theorem of [HRS22], [HRSS25] or [HS25] unconditional, and that Corollary 1.3 of Moreno–Rioseco–Van Den Bosch (arXiv:2305.05749v4, [MRV23]) is one step away. That step is the corner lemma below.

Throughout, f₀ = (E₀ − E)₊^k is an isotropic polytrope with k > 0 and κ = 1 (scaling, paper Section 7.2); ρ = c_k y₊^{k+3/2}, so ρ ∈ C¹(ℝ), ρ′ ≥ 0 is non-decreasing in y and ρ′(0) = 0. M = m(R) is the total mass.

**Lemma A11** (|q′| is non-increasing, for every k > 0). q ∈ C¹[0, ∞), q > 0, q′ < 0, and |q′| is non-increasing on [0, ∞). For s ≥ R², q(s) = M/(4s^{3/2}).

*Proof.* With ρ₀(s) = ρ(y(√s)), extended by 0 beyond R², and m(r) = 4π∫₀^r ρ₀(u²)u² du, we have q(s) = πρ₀(s) + m/(4r³) = π[ρ₀(s) + I₀(s)], where I₀(s) = ∫₀¹ ρ₀(st²)t² dt. ρ₀ is C¹ on [0, ∞): its derivative ρ₀′ = −ρ′(y)m/(2r³) is continuous on [0, R²), tends to 0 at R² because ρ′(0) = 0, and vanishes beyond R². So q′ = π[ρ₀′ + I₁] with I₁(s) = ∫₀¹ ρ₀′(st²)t⁴ dt, and q ∈ C¹[0, ∞). Now |ρ₀′(s)| = ρ′(y(r))·(m/r³)/2 with r = √s. Here ρ′(y(r)) is non-increasing in r (y decreases and ρ′ is non-decreasing), and m/r³ = 4π∫₀¹ρ₀(r²u²)u² du is non-increasing. So |ρ₀′| is non-increasing, ρ₀′ = −|ρ₀′| is non-decreasing, hence so is I₁, and so q′ = π[ρ₀′ + I₁] is non-decreasing. q′ < 0: on (0, R²) by (P3); at 0, q′(0) = (6π/5)ρ₀′(0) < 0; for s ≥ R², q′ = −3M/(8s^{5/2}) (at s = R² by continuity of q′). q > 0 is clear. ∎

This needs no second derivatives. It therefore gives the corner monotonicity of Method F (Section 9) for every k > 0, and replaces ingredient 3 of Section 9 there. Method F and `far.box_psi` use only the cell bounds of q and |q′|. These rely only on: the steady-state enclosure (`cert3/steady.py`, paper Lemma 8.5, which uses ρ and ρ′ non-decreasing in y); the monotonicity of ρ and ρ′ in y, of m/r³ in r and of |ρ₀′| in s (the last is Lemma A11 itself, used by the node form for I₁); and the bounds (4π/3)ρ₀(r) ≤ m/r³ ≤ (4π/3)ρ(κ) (`cert/qbounds.py`). None uses ρ″, so they are valid for every k > 0. The q″ cell bounds computed by `qbounds.py` assume ρ″ non-decreasing in y (k ≥ 1/2) and are not used for k < 1/2.

**Lemma A12** (C¹ up to the corner). Let k > 0. There is a neighbourhood N of (E₀, 0) such that T extends from D₀ to a C¹ function on N ∩ {E ≤ E₀, L ≥ 0}, and

  ∂_E T(E₀, 0) = 2 ∂_bT̃(0, R²)/Q_{0,R²}(R²) > 0,   ∂_L T(E₀, 0) = −Ψ(0, R²)/R².

*Proof.* (i) Lemma A1 holds on {0 ≤ a < b}, with b ≥ R² allowed and the same proof, because q ∈ C¹[0, ∞) with q′ < 0 and q > 0 (Lemma A11).
(ii) *Turning points.* Put ε = E₀ − E and Y(s) = y(√s). Y is C¹ on [0, ∞) (Y′ = −m/(2r³), continuous at 0), and we extend it C¹ to s > −δ. h(s; ε, L) = 2sY(s) − L − 2εs is C¹ in (s, ε, L). At (ε, L) = (0, 0) its zeros s = 0 and s = R² are simple: ∂_s h = 2Y(0) = 2κ > 0 at 0, and ∂_s h = F′(R²) = 2y(R) − M/R = −M/R < 0 at R². By the implicit function theorem there are C¹ functions a(ε, L), b(ε, L) near (0, 0) with a(0, 0) = 0 and b(0, 0) = R². Take N so small that, in it, ∂_s h > 0 near s = 0 on the implicit-function neighbourhood and every (ε, L) with ε > 0, L > 0 lies in D₀ (e.g. h(s_max) > 0). For L ≥ 0, h(0) = −L ≤ 0 and ∂_s h > 0 give a(ε, L) ≥ 0, with a = 0 exactly when L = 0. So a(ε, L) and b(ε, L) are two distinct zeros of h in [0, ∞). Since h is strictly concave on [0, ∞) (h″ = F″ = −2q < 0, paper Lemma 4.1), it has no other zeros there. Hence a and b are the turning points r₋², r₊² on D₀, and on L = 0 they give a = 0 and the radial orbit b(ε, 0).
(iii) On D₀ near the corner, T = T̃(a, b) and Lemma A2 gives ∂_E T and ∂_L T. The right sides of Lemma A2 are continuous on N ∩ {ε ≥ 0, L ≥ 0} by (i) and (ii), since Q > 0 and b − a ≥ R²/2 there. Since T̃ is C¹ on {0 ≤ a < b} (one-sided at a = 0) and a(ε, L) ≥ 0, the chain rule shows that (ε, L) ↦ T̃(a(ε, L), b(ε, L)) is C¹ on the closed quadrant near (0, 0). On the edges ε = 0 and L = 0 this means one-sided derivatives that extend continuously; in particular, the derivatives at the corner are one-sided. It agrees with T on D₀ and on the radial edge, and its derivatives at the corner are those of Lemma A2 at (a, b) = (0, R²). These are the displayed values, and ∂_E T(E₀, 0) > 0 by (i). ∎

**Proposition A13** (strict sign of ∂_L T at the corner). For k ∈ {1/10, 1/4, 1/2, 3/4, 1, 5/4, 3/2, 7/4, 2}, Ψ(0, R²) > 0, so ∂_L T(E₀, 0) < 0.

*Proof.* `cert/corner.py` (Arb, 160 bits, the steady state of Section 9 with n = 16,000 and the r_end of Section 8). It brackets R² by nodes with F^L(t_{ib0}) > 0 > F^H(t_{ib1}). Since F > 0 exactly on ]0, R²[ and F < 0 exactly on ]R², ∞[ (paper §4.2; y is strictly decreasing), R² ∈ (t_{ib0}, t_{ib1}). It then encloses Ψ on the box [0, t₁] × [t_{ib0}, t_{ib1}] by Method F with 400 φ-cells. Its validity for every k > 0 comes from Lemma A11 and Lemma A12(i). Record `cert/corner_2026-11-28.jsonl` (sha256 57326aaa714cadc9f05bf040881dd1d2b8a3083f5808245fcd1f5ef108835585). The lower bounds of Ψ on the box, rounded down, are:

| k | 1/10 | 1/4 | 1/2 | 3/4 | 1 | 5/4 | 3/2 | 7/4 | 2 |
|---|---|---|---|---|---|---|---|---|---|
| Ψ ≥ | 0.3067 | 0.3860 | 0.5536 | 0.7792 | 1.0820 | 1.4848 | 1.9875 | 2.6148 | 3.0755 |

(k = 7/4 and 2 added 2026-11-28: record `cert/corner_ext_2026-11-28.jsonl`, sha256 fc17dc6e25100c543ea6f5525bb48cdc86955c2bd94fa4235aaf141e2f9f8288, same code hashes; r_end = 1.3325, 1.6836.)

For k = 1/2, 3/4, 1 and 5/4 this also follows from the Section 9 records, whose cover contains a certified box around (0, R²). ∎

**Corollary A14** (A9 on the closure). For k ∈ {1/10, 1/4, 1/2, 3/4, 1, 5/4, 3/2, 7/4, 2}, the continuous extension of T to the closure D̄₀ satisfies T < T₀ := T(E₀, 0) on D̄₀ ∖ {(E₀, 0)}. Hence (E₀, 0) is the unique maximiser of T on D̄₀, and inf ω_r = ω_r(E₀, 0) is attained only there, with ω_r = 2π/T.

*Proof.* T = T̃(a, b) extends continuously to D̄₀. The turning points are continuous up to the boundary, because the zeros of the strictly concave h depend continuously on (ε, L). T̃ is continuous on {0 ≤ a ≤ b}, with T̃(c, c) = π/√q(c) on circular orbits, because Q_{a,b}(s) → q(c) uniformly as (a, b) → (c, c). The boundary of D₀ consists of three parts.
- *Radial edge*, L = 0 and a = 0, with b < R². Here T̃(0, b) < T̃(0, R²), because ∂_bT̃ > 0 (Lemma A1) and T̃(0, ·) is continuous at R² (Lemma A12(i)). The centre point (U₀(0), 0) is included: T̃(0, 0) = lim_{b→0} T̃(0, b) < T₀.
- *Top-energy edge*, E = E₀ and L > 0. Here T = g(a) for a ∈ (0, s_max], including the circular orbit at a = s_max. On [A, s_max], part 2 of the proof of Theorem A9 bounds g by quantities below T₀⁻ ≤ T₀. Every exit of its loop with success goes through the final tail bound π/√q(t_J) < T₀⁻ (`cert/edge_sup.py`, lines 99–102 and 111–115). That bound covers every edge pair with a ≥ t_i, and also the circular orbit at s_max directly: T̃(s_max, s_max) = π/√q(s_max) ≤ π/√q(t_J), since t_J ≥ β(t_i) ≥ s_max. On (0, A], part 3 shows g′ < 0, hence g(a) < g(0+) = T₀.
- *Circular orbits* a = b = c with 0 < c < s_max. They are limits of orbits of D₀ with left turning point c, so T̃(c, c) ≤ g(c) by paper Lemma 4.4 and continuity, and g(c) < T₀ by parts 2–3.

Together with Theorem A9 on D₀, this proves the claim. ∎

**Corollary A15** (consequence for [MRV23]). Let k ∈ {1/10, 1/4, 1/2, 3/4, 1, 5/4, 3/2, 7/4, 2} and κ > 0. (Lemmas A11–A12, Proposition A13 and Corollary A14 transfer from κ = 1 to every κ > 0: the scaling of paper §7.2 maps (E₀ − E, L) linearly with positive factors and multiplies T by a positive constant, so C¹ at the corner, the signs of ∂_E T and ∂_L T there and the unique maximiser on D̄₀ are preserved.)
- The hypotheses of [MRV23, Corollary 1.3] hold. MRV's exponent n is our k (ϕ(t) = [t − t₀]₊ⁿ), and their angular-momentum variable is ℓ = |x × v|, whereas ours is L = ℓ². Write ω_r = 2π/T.
  - ω* = ω_r(E₀, 0), attained only there (Corollary A14).
  - ∂_E ω_r(E₀, 0) = −2πT₀⁻²∂_E T(E₀, 0) < 0 (Lemma A12).
  - Their hypothesis ∂²_ℓ ω_r(E₀, 0) > 0, a second derivative in ℓ. As a function of (E, ℓ), ω_r(E, ℓ²) is C¹ in L = ℓ² up to the corner (Lemma A12). So ω_r(E₀, ℓ²) = ω* + ∂_Lω_r(E₀, 0)ℓ² + o(ℓ²), and ∂²_ℓ ω_r(E₀, 0) = 2∂_L ω_r(E₀, 0) = −4πT₀⁻²∂_L T(E₀, 0) > 0 (Proposition A13).
  - Their Assumption 1 holds with U_ext ≡ 0, the self-gravitating case they include (MRV p. 5). Points 2–3 are their Remark 1 for 0 < k < 7/2.
- What their Section 5 uses is exactly this: ω_r − ω* ≥ α(E₀ − E) + βℓ² on Ω₀ for some α, β > 0, together with ω_r bounded and positive. Near the corner the lower bound follows from Lemma A12 and Proposition A13; away from it, from Corollary A14 and compactness. So by [MRV23, Corollary 1.3 and Theorem 1.2(1)], their radial operator A_rad has only finitely many eigenvalues in ]0, ω*²[, with ω*² = 4π²/T₀². A_rad has the eigenvalue 0 with infinite multiplicity, from functions of (E, ℓ), so "below ω*²" must be read as "in ]0, ω*²[".
- For k ∈ {1/10, 1/4, 1/2, 3/4, 1}, paper Theorem 1.1 (k ≤ 9/10) and Theorem 1.2(a) (9/10 ≤ k ≤ 11/10) give at least one eigenvalue of A_odd in the principal gap ]0, 4π²/sup²T[ = ]0, ω*²[. MRV's A_rad is HRS's Antonov operator conjugated by the unitary map g ↦ |ϕ′|^{−1/2}g. On functions even in v it reduces to −L², which has no spectrum in ]0, ω*²[. So the eigenvalues of A_rad in ]0, ω*²[ are exactly those of A_odd in the principal gap (review, item 5; the match of the two self-adjoint realisations was argued through HRS's skew-adjoint transport operator, not verified in full). Hence these five polytropes have at least one and only finitely many radial eigenvalues in the principal gap, at every central value.

*Caveats.* [MRV23] is a preprint (arXiv v4). Its Theorem 1.2(1) was read but not re-proved, and its Section 5 was read only for what it uses (above). The dependencies of the combined statement are therefore MRV's Theorem 1.2(1), the identification of A_rad with A_odd on ]0, ω*²[ as above, and the paper's Theorems 1.1–1.2. This is an oscillation statement, not damping.

Straub's thesis Corollary 5.4.4 (1 < k < 7/2; here k = 5/4, 3/2, 7/4 and 2) states T ∈ C¹(D̄₀) (its (5.4.23)) as a hypothesis, and Lemma A12 gives C¹ only near the corner. Its proof (printed p. 139) uses (5.4.23) only to obtain (5.4.26), that ∂_E T > 0 on a corner rectangle, which Lemma A12 supplies; and (5.4.22) is Corollary A14. So, on the reviewer's reading of that proof (review, m9; not re-checked line by line here), for k = 5/4, 3/2, 7/4 and 2 Straub's proof goes through, giving finiteness by a second route independent of MRV, although his stated hypothesis is not verified.


**Addendum 2026-11-29 (§9, k = 3/2).** `cover_A2.py 3/2 1.0727 16000 40 400 16 13` (NA = 32, NB = 64; record `period/cert/cover_A2_k3_2_2026-11-28.{jsonl,log}`, code hashes unchanged) **does not certify**. Of 657,703 final boxes, 481,136 are certified (22,702 by Method N, 458,434 by F), 1,230 lie outside, and 175,337 fail at the maximal depth 16. Every failed box lies in 1.066 < b/a < 1.141 and 0.517 t_jmax < a < 0.969 t_jmax, a band of nearly circular orbits just outside the reach of Method N (d ≤ 0.012). Theorem A10 therefore stays at k ∈ {1/2, 3/4, 1, 5/4}. Monotonicity at k = 3/2 and 7/4 rests on the second implementation alone (cert5, paper Proposition prop:mono2). Wall time was 49,267 s on the loaded machine.

**Addendum 2026-11-29, n = 32000.** `NA=32 NB=64 cover_A2.py 3/2 1.0727 32000 40 400 18 8` (Colab VM, python 3.13, flint 0.9.0, the same code hashes; record `period/cert/colab_n32000/cover_A2_k3_2_n32000_colab.{jsonl,log}`, check log alongside) **does not certify either**. 431,486 final boxes: 414,451 certified (19,350 N, 395,101 F), 1,160 outside, 15,875 failed (against 175,337 at n = 16000). Failures are almost all single grid cells, and the band has narrowed to 1.0697 < b/a < 1.0848 and 0.879 t_jmax < a < 0.967 t_jmax. A run at n = 64000 (depth 20) was launched to test whether the band closes.

**Addendum 2026-11-29, n = 64000 (CERTIFIED).** `NA=32 NB=64 cover_A2.py 3/2 1.0727 64000 40 400 20 8` (Colab VM `ld-a2b`, python 3.13, flint 0.9.0, the same eight code hashes, `code_unchanged: true`; record `period/cert/colab_n64000/cover_A2_k3_2_n64000_colab.{jsonl,log}`, check log `check_cover_A2_k3_2_n64000_colab.log`) **CERTIFIES**. 285,854 final boxes: 284,804 certified (13,499 N, 271,305 F), 1,050 outside, **0 failed** (`certified: true`, wall time 11,361.1 s). `check_cover_A2.py` (`d05db12ace24cac3`) reports `coverage_ok: true`, `missing_cells: 0`, `overlapping_cells: 0`, `j_max = 32883`, `a_top = 32888`, `surf = 62140`, `s_max_below = 0.3037662208817272`, `t_atop = 0.3038586057965327`, `t_surf = 1.0847736095766807`, `jsonl_sha256 = cec713a210bdd2e73199f558ae703ec95d2054772dd21728464e833904425e1a`. Theorem A10 therefore now covers k ∈ {1/2, 3/4, 1, 5/4, **3/2**}, providing an independent second certificate for monotonicity at k = 3/2 alongside `cert5` (Proposition `prop:mono2`). Monotonicity at k = 7/4 still rests on `cert5` alone.
