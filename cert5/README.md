# cert5: an independent, blind second certificate that ∂_L T < 0 (Ψ > 0) for isotropic polytropes

Target (paper, Sec. 9, Prop. `prop:mono`): for f₀ = (E₀ − E)₊^k with κ = E₀ − U₀(0) = 1,

  Ψ(a,b) = ∂_bT̃(a,b)/Q(b) − ∂_aT̃(a,b)/Q(a) > 0 for all 0 < a < b with F(b) > F(a),

equivalently ∂_L T < 0 on D₀ (paper, Lemma `lem:dT`(ii): ∂_L T = −Ψ/(b − a)), which also gives
∂_E T > 0 there.

**Result.** See the table at the end ("What was run and what is certified"). Every
certified exponent has a cover with no failed box, a passing independent coverage/consistency
check (with full replay of every box), unchanged source hashes, and passing floating-point
sanity checks.

This implementation was written blind: nothing under `period/`, `cert/`..`cert4/`, `review/`,
handoff receipts or other agents' scratchpads was opened (see `READ_LOG.md`). It does not
import any project module.

---------------------------------------------------------------------------------------------

## 1. The idea (own design; this is *not* the paper's Method N / Method F)

The paper certifies Ψ > 0 directly from its hat-kernel integral representation, with a
near-diagonal normalised expansion (Method N) and corner monotonicity in (a, b, σ) (Method F),
on ~53 000 boxes at k = 1. Here the statement is reduced, by an exact analytic argument, to a
**pointwise** inequality on a 2-parameter family, with no orbit integrals and no diagonal
singularity. The reduction is a version of Chicone's criterion for monotone period functions
(C. Chicone, J. Differential Equations 69 (1987) 310–321), proved in full below in the weak
"symmetric" form that we actually need.

### 1.1 The oscillator for fixed energy

Notation of the paper: s = r², F(s) = 2s y(√s), F″ = −2q, h_{E,L}(s) = F(s) − 2εs − L with
ε = E₀ − E, and T(E,L) = ∫_a^b ds/√h_{E,L} (paper, eq. `eq:Ts` and Lemma `lem:Ttilde`(i)).
Pairs (a,b) with 0 < a < b, F(b) > F(a) are exactly the squared turning points of orbits in D₀
(paper, proof of Prop. `prop:mono`), via ε = (F(b) − F(a))/(2(b − a)), L = F(a) − 2εa.

Fix E with ε ∈ (0, 1) (i.e. U₀(0) < E < E₀). Φ(s) := F(s) − 2εs is strictly concave with
Φ′(0) = 2 − 2ε > 0 and Φ′(s*) = −2ε < 0, so it has a unique maximiser x₀ ∈ (0, s*), with
F′(x₀) = 2ε. Conversely every x₀ ∈ (0, s*) arises (F′ decreases from 2 to 0 on [0, s*]).
Taylor's formula with integral remainder gives

  Φ(x₀) − Φ(s) = 2V(s),  V(s) := ∫_{x₀}^{s} (s − t) q(t) dt,  V(x₀) = V′(x₀) = 0, V″ = q > 0.

Hence h_{E,L}(s) = 2(e − V(s)) with e := (Φ(x₀) − L)/2. Since Φ(0) = 0, an orbit of energy E
has L ∈ (0, Φ(x₀)), i.e. e ∈ (0, V(0)), and its turning points satisfy 0 < a < x₀ < b,
V(a) = V(b) = e. All of them are pairs.

Let u(s) := sgn(s − x₀)√(2V(s)). Writing V(s) = (s − x₀)² A₂(s) with
A₂(s) = ∫₀¹(1 − t) q(x₀ + t(s − x₀)) dt > 0, u(s) = (s − x₀)√(2A₂(s)) is C² near x₀ when q is
C² near x₀, and C² elsewhere because V is C² and positive there; u′ = V′/u > 0 for s ≠ x₀ and
u′(x₀) = √q(x₀) > 0. So u is a C² diffeomorphism of [0, ∞) onto [−√(2V(0)), ∞); let X = u⁻¹.
Substituting s = X(u) and u = rw with r = √(2e):

  T(E,L) = ∫_{−r}^{r} X′(u) du/√(r² − u²) = ∫₀¹ 𝓔(rw) dw/√(1 − w²),  𝓔(ρ) := X′(ρ) + X′(−ρ).

𝓔 is C¹ on [0, √(2V(0))), so dT/dr = ∫₀¹ 𝓔′(rw) w dw/√(1 − w²), and since e = (Φ(x₀) − L)/2,

  ∂_L T(E,L) = −(1/(2r)) dT/dr.

### 1.2 The criterion

For s ≠ x₀, X′(u(s)) = u(s)/V′(s), so N(s) := V(s)/V′(s)² = X′(u(s))²/2 and
dN/ds = X′X″·u′ = X″(u(s)). With V′(s) = (s − x₀)A₁(s), A₁(s) = ∫₀¹ q(x₀ + t(s − x₀)) dt,

  N = A₂ / A₁²   (a C² function of s on [0, ∞) if q is C² on the segments involved),

and N′(s) = X″(u(s)) by continuity also at s = x₀. Hence for ρ = u(b) = −u(a):

  𝓔′(ρ) = X″(ρ) − X″(−ρ) = N′(b) − N′(a).

**Lemma 1 (criterion).** If N′_{x₀}(b) > N′_{x₀}(a) for every pair (a,b) of the family x₀
(all levels e′ ∈ (0, V(0))), then ∂_L T < 0 for every orbit with energy E. Hence, if this holds
for every family x₀ ∈ (0, s*), then ∂_L T < 0 on D₀ and Ψ = −(b − a) ∂_L T > 0 at every pair.

*Proof.* For the orbit at level e, dT/dr = ∫₀¹ 𝓔′(rw) w dw/√(1 − w²), and every ρ = rw ∈ (0, r)
is the level of a pair (a′, b′) of the same family, so 𝓔′(rw) > 0. ∎

The derivatives of N are cancellation-free averages (′ = ∂/∂s at fixed x₀; differentiation
under the integral sign, q ∈ C²):

  A₁ = I_q[1],  A₂ = I_q[1−t],  A₁′ = −I_g[t],  A₂′ = −I_g[t(1−t)],  A₁″ = I_h[t²],
  A₂″ = I_h[t²(1−t)],  where I_f[w](x₀,s) := ∫₀¹ w(t) f(x₀ + t(s − x₀)) dt, g = |q′|, h = q″,

  N′  = (2A₂G₁ − G₂A₁)/A₁³,               (G₁ = I_g[t], G₂ = I_g[t(1−t)])
  N″·A₁⁴ = A₁(A₂″A₁ − 4A₂′A₁′ − 2A₂A₁″) + 6A₂A₁′².

At s = x₀ these reduce to N″ = (5q′² − 3qq″)/(12q³), the classical circular-orbit condition
qq″/q′² < 5/3 (the paper's limit (5 − 3𝓡)); there is **no singularity at the diagonal**, which
is what makes the certificate cheap.

### 1.3 Two regions

N″ > 0 everywhere on the relevant set would be Chicone's criterion; in floating point it
fails for k = 1 only in a corner (x₀ ≳ 0.12, s ≳ 0.36, i.e. near the surface for orbits close
to E₀). So we use Lemma 1 in the weak form:

* **Region A** (x₀, s) ∈ [0, X_top] × [0, S_A]: certify N″_{x₀}(s) > 0, except on boxes on
  which V_{x₀}(s) > V_{x₀}(0) at every point (then s > s_max(x₀), the outer turning point of the
  L = 0 orbit, and the point lies on no pair segment).
* **Region B** (x₀, b) ∈ [0, X_top] × [S_A, B_top]: either V_{x₀}(b) ≥ V_{x₀}(0) on the whole
  box (no pair has outer point b), or, with a node a_hi certified to satisfy
  V_{x₀}(a_hi) ≤ V_{x₀}(b) on the box (so the inner turning point a ≤ a_hi; fallback
  a_hi = right edge of the x₀-range, since a < x₀ always), certify N′_{x₀}(b) > N′_{x₀}(a_hi).

**Lemma 2 (completeness).** If F′(X_top) < 0, X_top < S_A, B_top > R², and regions A and B are
tiled by certified or excluded boxes, then N′(b) > N′(a) for every pair.

*Proof.* s* < X_top since F′ is strictly decreasing. A pair of family x₀ ∈ (0, s*) has
0 < a < x₀ < b < s_max(x₀) < R², and every s ∈ [0, s_max(x₀)) has V(s) ≤ V(0) (V decreasing on
[0, x₀], increasing on [x₀, ∞)). An excluded A-box has V > V(0) at all its points, so (x₀, s)
with s ≤ S_A, s < s_max lies in a certified A-box: N″ > 0 on [0, min(S_A, s_max)). If b ≤ S_A,
N′(b) − N′(a) = ∫_a^b N″ > 0. If b > S_A, (x₀, b) lies in a B-box that is not excluded
(V(b) = V(a) < V(0)), hence certified. Either a_hi ≤ min of the x₀-range with
V(a_hi) ≤ V(b) = V(a) certified, so a ≤ a_hi because V is decreasing on [0, x₀]; or (fallback)
a_hi = max of the x₀-range ≥ x₀ > a. In both cases a ≤ a_hi ≤ X_top < S_A and a_hi < s_max(x₀)
(as s_max(x₀) > b > S_A), so N″ > 0 on [a, a_hi] by region A and N′(a) ≤ N′(a_hi) < N′(b). ∎

---------------------------------------------------------------------------------------------

## 2. Monotonicity and convexity of q, g, h (k ≥ 1/2)

With ρ₀(s) = ρ(ỹ(s)), ỹ(s) = y(√s), r = √s:

* ỹ′ = −m/(2r³), ỹ″ = (3/4) D/r⁵, where D := m − (4π/3)ρ₀r³ = (8π/3)∫₀^r σ⁴|ρ₀′(σ²)| dσ
  (D′(r) = (4π/3) r³ |dρ₀/dr|), so D/r⁵ = (8π/3)∫₀¹ t⁴ |ρ₀′(st²)| dt.
* ρ₀′ = −ρ′(y) m/(2r³) ≤ 0, and |ρ₀′| is a product of non-negative non-increasing functions
  of s (ρ′ non-decreasing in y; m/r³ non-increasing, paper Lemma `lem:q`). Hence D/r⁵ is
  non-increasing.
* ρ₀″ = ρ″(y)(m/2r³)² + ρ′(y)(3/4)D/r⁵ ≥ 0 is non-increasing on [0, R²) (each factor is
  non-negative and non-increasing; for ρ″ = c_k(k+3/2)(k+1/2)y^{k−1/2} this needs k ≥ 1/2).
* q = π[ρ₀ + I₀], I_i(s) = ∫₀¹ ρ₀^{(i)}(st²) t^{2i+2} dt (paper, proof of Lemma `lem:qprime`), so
  q″ = π[ρ₀″ + I₂] on [0, R²) is ≥ 0 and non-increasing; for s ≥ R², q = M/(4s^{3/2}),
  q″ = 15M/(16 s^{7/2}), decreasing, and q″ is continuous at R² for k > 1/2 (ρ″(0) = 0) and
  jumps downward for k = 1/2. So h = q″ ≥ 0 is non-increasing on [0, ∞).

Consequences used by the certificate: q is convex and non-increasing; g = |q′| is
non-increasing (paper Lemma `lem:qprime`) and convex (g′ = −q″ non-decreasing); h is
non-increasing. With J := ∫₀^r ρ₀″(σ²)σ⁶ dσ (so I₂ = J/r⁷):

  q = πρ(y) + m/(4r³),  g = (π/2)ρ′(y) m/r³ + (3/8) D/r⁵,
  h = π[ρ″(y) m²/(4r⁶) + (3/4)ρ′(y) D/r⁵ + J/r⁷],

all free of cancellation at r → 0. (These formulas were also checked against finite
differences in floating point.)

## 3. Steady state (own design: validated Taylor integrator, `steady.py`)

State (y, m, D, J) in the variable s:
dy/ds = −m s^{−3/2}/2, dm/ds = 2π s^{1/2} ρ(y), dD/ds = (2π/3) ρ′(y) m,
dJ/ds = ρ″(y) m² s^{−1/2}/8 + (3/8) ρ′(y) D.
Each step s₀ → s₀ + h: (i) a priori enclosure B of the state on [s₀, s₀+h] from the Picard
inclusion Z₀ + [0,h]·f([s₀,s₀+h], B) ⊆ B (checked with Arb `contains`); (ii) Taylor polynomial
of degree P at s₀ by automatic differentiation (power series of y^α by the recurrence
Y P′ = α Y′ P, binomial series of s^β); (iii) Lagrange remainder = coefficient P+1 evaluated
with s ∈ [s₀, s₀+h] and state in B, times h^{P+1}. Start at s = 2⁻³⁰ with two-sided monotone
bounds (relative width O(s)); geometric phase (h = s/4, P = 24) up to 8H, then h = H = 2⁻¹⁴,
P = 12, output at every node t_j = jH; stop at the last node with y ≥ 0.003. Node s = 0 uses
the exact limits q(0) = (4π/3)c_k, g(0) = (4π²/5)c_kρ′(1),
h(0) = (8π/7)[(4π²/9)c_k²ρ″(1) + (4π²/15)c_kρ′(1)²].
Tail (r ≥ r_K): y(r) ≤ y_K − m_K(1/r_K − 1/r) gives R ≤ r*; m_K ≤ M ≤ m_K + (4π/3)ρ(y_K)(r*³ − r_K³);
for s ≥ R², q = M/(4s^{3/2}), g = 3M/(8s^{5/2}), h = 15M/(16s^{7/2}).
Typical radii at k = 1: y ~ 1e−14..2e−13, q ~ 4e−14.

## 4. Box enclosures (`core.py`)

* Envelopes on each grid cell (exact endpoints, radius 0): q, g lie below the chord through
  the node upper bounds and above the tangent at t_j (left half-cell) and at t_{j+1} (right
  half-cell), with the derivative endpoint chosen on the safe side (q′ = −g, g′ = −h);
  h ∈ [h(t_{j+1}), h(t_j)]. One extra cell [t_K, B_top] uses the analytic values at B_top > R².
* Prefix moments P_m(x) = ∫₀^x u^m E(u) du (m ≤ 3) of each envelope E; the averages
  I_f[w](x₀, s) = (1/δ)Σ_m c_m(P_m(s) − P_m(x₀)) (δ = s − x₀; c_m from expanding w((u−x₀)/δ)) are
  evaluated in Arb at 192 bits (the cancellation is harmless because the envelope data are
  exact).
* Monotonicity: the point x₀ + t(s − x₀) is non-decreasing in x₀ and s and f ∈ {q, g, h} is
  non-increasing, so each I_f[w] (w ≥ 0) is non-increasing in x₀ and s: on a box its range is
  [lower envelope at (x₀_max, s_max), upper envelope at (x₀_min, s_min)].
* N″·A₁⁴ on a box: the six interval inputs are plugged in after certifying the sign of each
  partial derivative of the polynomial over the product box; then the minimum is the value at
  one vertex (if any sign is not certified, plain interval evaluation is used). Region B uses
  plain interval evaluation of N′.
* V_{x₀}(s) = (s − x₀)² I_q[1−t](x₀, s), bounded the same way.

## 5. Cover and coverage proof (`cover.py`, `check_cover.py`)

Box corners are integers in units ν = H/16 = 2⁻¹⁸. Initial boxes have side 2⁻⁷; a box that is
neither certified nor excluded is bisected along its longer side (ties: x₀), up to depth 22.
X_top = first node with F′ < 0 certified, rounded up to a multiple of 2⁻⁷; S_A = (chosen
multiple of 2⁻⁷) < t_K; B_top = first multiple of 2⁻⁷ ≥ R²_hi + H.

`check_cover.py` (separate script) re-derives these parameters from the steady-state file,
checks the source hashes, and proves the tiling: for every initial box, the recorded boxes must
be exactly the leaves of a bisection tree (recursive split with the re-implemented rule; this
also proves disjointness). It then replays every excluded box and a chosen fraction of
certified boxes (fraction 1.0 was used: every box was recomputed in a fresh process).

## 6. Which choices follow the paper, which are independent

Follows the paper (mathematical facts used): definitions of q, F, h_{E,L}, T̃, pairs and their
characterisation; Lemma `lem:q` (h″ = −2q, q positive non-increasing, m/r³ non-increasing),
Lemma `lem:qprime` (|q′| non-increasing; q = M/(4s^{3/2}) beyond R²; q = π[ρ₀ + I₀]),
Lemma `lem:Ttilde`(i) (T = ∫ds/√h), Lemma `lem:dT`(ii) (Ψ = −(b − a)∂_LT, ∂_ET formula).

Independent: (1) the whole proof route (oscillator reduction + weak Chicone criterion, pointwise
certificate in (x₀, s)), instead of enclosing Ψ's hat-kernel integrals; (2) no diagonal
treatment needed (cancellation-free averaged form of N″); (3) steady state by a validated
high-order Taylor integrator in s with extra states D, J (paper: two-sided Euler / second-order
step); (4) q, g, h from closed forms in (y, m, D, J) plus a new monotonicity lemma for q″
(paper: I_i prefix sums; the paper does not use q″'s monotonicity) and convex
piecewise-linear envelopes; (5) cover geometry ((x₀, s) and (x₀, b) rectangles, two regions);
(6) coverage proof by exact bisection-tree tiling plus full replay.

## 7. Trust base

* python-flint 0.9.0 (FLINT/Arb ball arithmetic: +, −, ×, ÷, sqrt, log, exp, power, gamma,
  π; `contains`, comparisons). Shared with the first implementation.
* CPython 3.10 integers and control flow; JSON serialisation of exact mantissa/exponent pairs.
* The mathematics: the paper's lemmas listed above, and Sections 1–2 here (Lemma 1, Lemma 2,
  the monotonicity lemma for q″). The reduction in Sec. 1 is the part a reviewer should check
  most carefully; it is elementary but it is new relative to the paper.
* scipy / numpy are used **only** in `sanity_float.py` (not in the proof path).

## 8. What was run and what is certified

All runs on 2026-11-28, under `nice -n 10`, ≤ 8 worker processes, on the shared machine
(load average ~230). Commands (from `cert5/`):

```
python3 steady.py 1 1 14 data/steady_k1_1_H14.json        # likewise 3 4, 1 2, 5 4
python3 cover.py 1 1 data/steady_k1_1_H14.json 7 38 22 8 records/cover_k1_1
python3 cover.py 3 4 data/steady_k3_4_H14.json 7 29 22 8 records/cover_k3_4
python3 cover.py 1 2 data/steady_k1_2_H14.json 7 21 22 8 records/cover_k1_2
python3 cover.py 5 4 data/steady_k5_4_H14.json 7 51 22 8 records/cover_k5_4
python3 check_cover.py records/cover_kN_D 1.0              # full replay of every box
python3 sanity_float.py N D data/steady_kN_D_H14.json 7 60  # not part of the proof
python3 sanity_mp.py N D data/steady_kN_D_H14.json          # not part of the proof
```

Grid: H = 2⁻¹⁴, box unit ν = 2⁻¹⁸, initial box side 2⁻⁷, Arb 128 bits (ODE) / 192 bits (cover).

| k | K (nodes) | R² ≤ | X_top (> s*) | S_A | B_top | region A cert / excl | region B cert / excl | failed | final boxes | cover time | steady time | check |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 1   | 7775  | 0.4815708284 | 0.1484375 | 0.296875  | 0.484375 | 4773 / 396  | 289 / 387 | 0 | 5845  | 99.7 s  | 42.4 s | PASSED |
| 3/4 | 5236  | 0.3236446086 | 0.109375  | 0.2265625 | 0.328125 | 2422 / 250  | 137 / 159 | 0 | 2968  | 33.7 s  | 29.8 s | PASSED |
| 1/2 | 3501  | 0.2160517068 | 0.078125  | 0.1640625 | 0.21875  | 1069 / 136  | 62 / 61   | 0 | 1328  | 20.4 s  | 18.6 s | PASSED |
| 5/4 | 11571 | 0.7185245682 | 0.2109375 | 0.3984375 | 0.71875  | 10722 / 662 | 913 / 917 | 0 | 13214 | 147.4 s | 54.6 s | PASSED |

**Certified (k = 1, 3/4, 1/2, 5/4):** N′_{x₀}(b) > N′_{x₀}(a) for every pair, hence (Lemma 1)
∂_L T < 0 on D₀, hence Ψ(a,b) = −(b − a)∂_L T > 0 for all 0 < a < b with F(b) > F(a), and
∂_E T > 0 on D₀ (paper, Lemma `lem:dT`(ii)). `"certified": true` in each summary means: no
failed box and source hashes equal at start and end. Records:
`records/cover_kN_D_{A,B}.jsonl` (one JSON line per final box: region, box corners in units
ν, status, depth, certified lower bound; region B also the a_hi used),
`records/cover_kN_D_summary.json`, logs in `logs/`.

Floating-point / high-precision sanity checks (not part of the proof), per k: see
`logs/sanity_kN_D.log`, `logs/sanity_mp_kN_D.log`. They compare (i) the Arb node enclosures
with an independent scipy solution in the variable r (agreement to ~1e-10, the float
solver's accuracy) and with a 30-digit mpmath Taylor solution (reference inside every ball;
max |ref − mid|/rad ≈ 1e-3 at k = 1); (ii) envelopes with float q, g, h at 3000 random points;
(iii) segment averages and N″ at 150 random points; (iv) at 60 random pairs: Ψ from the
paper's formula by quadrature, ∂_L T by finite differences of T(E,L), and the criterion
N′(b) − N′(a): Ψ > 0 and N′(b) − N′(a) > 0 at all 240 sampled pairs (60 per k); the finite
difference ∂_L T < 0 at 239 of them. The exception (k = 1/2, a = 0.06397, b = 0.06473, an almost
circular orbit) has a finite difference of the wrong sign and 12× larger than |Ψ|. It is
noise-dominated: the admissible L-step is then tiny, ≈ 2e−2·(Φ_max − L). Ψ agrees with −(b − a)∂_L T (Richardson-extrapolated central
differences) to about 1 % for most pairs. For a few near-circular pairs (b − a ≲ 0.01) the
finite difference is noise-dominated and differs by up to a factor ≈ 2–3; the sign still agrees.
High-precision node check: max |mpmath − mid|/rad = 1.3e−3 (k=1), 1.4e−3 (3/4),
1.5e−3 (1/2), 1.2e−3 (5/4); no reference value outside a ball.

Negative control (not part of the proof): `cover.py 1 1 data/steady_k1_1_H14.json 7 50 12 6
records/controls/control_k1_SA50_depth12` puts S_A = 0.390625 beyond the float-predicted zero
set of N″ (s ≈ 0.363 at x₀ = s*). Result: 50 049 failed A-boxes, all inside
x₀ ∈ [0.1207, 0.1483], s ∈ [0.3560, 0.3905], exactly the corner where N″ < 0 in floating point,
and `"certified": false`. So the region-A test does detect a false inequality, and the split
into regions A/B is necessary.

Not done / limitations:
* Only the four listed exponents; the method needs k ≥ 1/2 (monotonicity of q″).
* The proof route differs from the paper's (Sec. 1): the certificate proves the criterion of
  Lemma 1, from which Ψ > 0 follows analytically; Ψ itself is never enclosed. A reviewer must
  check Lemmas 1–2 and the monotonicity lemma of Sec. 2.
* Arb (python-flint) is shared with the first implementation.

## Post-review changes (28 November 2026)

Review: `../review/REVIEW-CERT5-2026-11-28.md` (separate agent; no fatal error).

- **MF1 fixed** (`steady.py`, starting enclosure of J at the first node). J = ∫₀^r ρ₀″σ⁶dσ ≈ r⁷/7·[…], i.e. s^{7/2}/7, but the code used s³/7. The resulting ball did not contain J(2⁻³⁰). Since dJ/ds does not depend on J, the error carried through to every node. It invalidated the q″ lower envelope and the g lower-tangent slope on the first cells, by about 5·10⁻¹⁴ relative; q, g, F, F′, R² and M were not affected.
- **Regenerated after the fix:** all four steady states and covers, and the full-replay checks. The pre-fix data and records are kept in `superseded_pre_MF1/` and are not evidence. The reviewer's scratch repair, run with the same parameters, gave identical final boxes and statuses.
- **m1:** `ahi_search` (cover.py) never succeeds, because its monotonicity test is inverted. Every certified region-B box uses the fallback a_hi = the largest x₀ of the box. This is sound, but the search is dead code; it is left unchanged so as not to alter the certificate code again.
- **Other review notes:**
  - `check_cover.py` shares `core.py` with the cover, does not re-run `steady.py`, and does not check k against the steady-state file, so it could not have caught MF1.
  - `sanity_mp.py` checks only nodes ≥ 0.02K, so it does not test the first cells.

## Extensions to k = 3/2, 7/4 and 2 (28 November 2026, after the review)

Same reviewed code, unchanged hashes (steady.py 56d6e951…, core.py 5ff9153e…, cover.py 5069d89d…,
check_cover.py bc959b35…); only the parameters differ. Lemma 2 of §1.3 and the monotonicity lemma of §2
need k ≥ 1/2, which holds. Commands (from `cert5/`):

```
python3 steady.py 3 2 14 data/steady_k3_2_H14.json        # likewise 7 4, 2 1
python3 cover.py 3 2 data/steady_k3_2_H14.json 7 64 22 8 records/cover_k3_2_SA64
python3 cover.py 7 4 data/steady_k7_4_H14.json 7 72 22 8 records/cover_k7_4_SA72
python3 check_cover.py records/cover_k3_2_SA64 1.0 ; python3 check_cover.py records/cover_k7_4_SA72 1.0
python3 sanity_float.py N D data/steady_kN_D_H14.json 7 ; python3 sanity_mp.py N D data/steady_kN_D_H14.json
```

| k | R² ≤ | X_top | S_A | B_top | region A cert / excl | region B cert / excl | failed | cover time | check | sanity |
|---|---|---|---|---|---|---|---|---|---|---|
| 3/2 | 1.0847677657 | 0.3046875 | 0.5    | 1.0859375 | 19848 / 978  | 3727 / 2317  | 0 | 201 s | PASSED | pass (60/60 pairs; mp max dev/rad 1.1e-3) |
| 7/4 | 1.6736624090 | 0.453125  | 0.5625 | 1.6796875 | 28735 / 1184 | 32281 / 6307 | 0 | 388 s | PASSED | pass (60/60 pairs; mp max dev/rad 9.7e-4) |

Also certified, not replay-checked: `cover_k3_2_SA56`, `cover_k7_4_SA64`. Steady-state sha256 prefixes:
k = 3/2 8be95793bbbec970, k = 7/4 0fc201f3954baaef.

**Certified (k = 3/2, 7/4):** ∂_L T < 0 and ∂_E T > 0 on D₀, as in §8. At k = 3/2 this is independent of
the paper's Method N/F cover (`period/cert/cover_A2.py 3/2`, run separately).

**k = 2: open.** Region A must satisfy X_top = 0.703125 < S_A. At S_A = 1.25 (SA = 160) 908 boxes
failed at the maximal depth 22, all near x₀ ≈ 0.359, s ≈ 1.219, with lower bounds for N″ still ≈ −7.9·10⁻⁶
on boxes of side 2⁻¹⁸. This indicates (not proved) that N″ < 0 there, inside region A. The run was stopped. SA = 64, 72 violate S_A > X_top (assertion). SA = 128
(S_A = 1.0) was the next attempt. The float sanity checks at k = 2 pass (60/60 pairs).

**k = 2, SA = 128 (2026-11-29): region A certifies, region B fails.** The run was on a Colab CPU VM (python 3.13, python-flint 0.9.0, the same source hashes, 8 workers). An earlier local run reproduced the same counts up to region B box 17100.
- Region A: 530,335 cert and 3,502 excl, 0 FAIL.
- Region B: the first FAIL record is at line 393,589. By the time the run was stopped (29,583,846 B records), 27,224,567 boxes had failed at the maximal depth 22.
- All failures lie in x₀ ∈ [0.6155, 0.6250], b ∈ [2.1722, 2.3196]. The lower bounds for N′(b) − N′(a_hi) are −2.8·10⁻⁴ to −8.2·10⁻³ and do not improve with depth. This indicates (not proved) that the region-B inequality, with a_hi from `ahi_search`, is false there. So the cert5 criterion with this region split cannot certify k = 2, and more refinement will not help.
- Summary: `logs/k2_SA128_fail_summary_2026-11-29.json`. The full records were not kept (29.6M lines on the VM).
- k = 2 monotonicity therefore remains open in both implementations. cover_A2 has not been run at k = 2.
- k = 2 is not needed for the gap certificate (`damping/`), where the G1 period bound suffices.

Choice of S_A (floating point, not part of the proof): `python3 float_npp_scan.py K` scans N″_{x₀}(s) on the
relevant set V(s) ≤ V(0). The smallest s with N″ < 0 is ≈ 0.617 (k = 3/2), 0.790 (k = 7/4) and 1.006 (k = 2),
always for x₀ near s*; output `logs/float_npp_scan_2026-11-28.txt`. Region A must stay below these values and
above X_top, which leaves the windows used (S_A = 0.5, 0.5625, 1.0).
