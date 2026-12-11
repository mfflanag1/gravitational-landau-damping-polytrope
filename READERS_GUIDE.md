# Reader's Guide & Proof Overview

**Target paper:** *Pointwise gravitational Landau damping for the isotropic three-halves polytrope* ([`paper_rung3/main.pdf`](paper_rung3/main.pdf), 21 pp., purely analytic). *Version note:* the in-tree PDF is a revision made after release `v1.2.0`; the `v1.2.0` release asset is the 20-page version, with the same mathematics.

---

## 1. Scope and Setting

Paper 2 provides a purely analytic route from period monotonicity and a subtracted Birman--Schwinger form bound to a global trace-class limiting absorption principle, pure absolute continuity of the odd Antonov operator, pointwise $L^2$/$H^1$ field decay for all radial energy data, and a $\langle t\rangle^{-1/2}$ decay rate on a dense orbital space $\mathcal X$, sharp for uniform $\mathcal X$-norm estimates.

The equilibrium is the purely self-gravitating isotropic Lane--Emden polytrope $f_0(E) = (E_0 - E)_+^{3/2}$ ($\kappa = E_0 - U_0(0) > 0$) with **no external central point mass**:
$$\partial_t f_+ = -D f_-, \qquad \partial_t f_- = -D f_+ - p w U'_{f_+}, \qquad p = |\varphi'(E)| = \tfrac{3}{2}(E_0 - E)^{1/2},$$
whose odd wave equation is $\ddot f_- = -A f_-$ with $A = A_0 - C^* C$, $A_0 = -D^2$, and $(Cg)(r) = 4\pi r \int w\, g\, d^3v \in W = L^2((0,R), dr)$. Without a point mass or angular-momentum cutoff $L \ge L_0 > 0$, orbits reach both $r = 0$ and the vacuum edge $E = E_0$, and the harmonic bands $[n^2\Sigma, n^2\Lambda_*]$ overlap at high energy.

---

## 2. Conditional Structure: The Black-Box Interface (Paper 1 $\to$ Paper 2)

Every theorem in Paper 2 is **strictly conditional** on two structural properties of the $k = 3/2$ polytrope, so Paper 2 can be checked completely independently of any code. The hard work of establishing $c(\lambda) < 1$ across $(0,\infty)$ resides in the companion unrefereed computer-assisted preprint `paper_full/main.pdf` (where the tightest scalar cell beats $1$ by $\approx 3.4 \times 10^{-5}$). The labels (A1)–(A2) are those of Paper 2; Paper 1's Remark 1.10 uses (H1)–(H6) for different items.

- **(A1) Period monotonicity & spectrum:** $T(E,L)$ has its unique maximum $T_0 = T(E_0, 0)$ on $\overline{\mathcal D_0}$, satisfies $T_E > 0$ and $T_L < 0$ in $\mathcal D_0$, admits a one-sided $C^1$ extension at $(E_0,0)$ with $T_E(E_0,0) > 0$ and $T_L(E_0,0) < 0$, and $\sigma(A) = [\Sigma, \infty)$ where $\Sigma = (2\pi/T_0)^2$.
- **(A2) Subtracted Birman--Schwinger bound:** For every $\lambda \ge \Sigma$ there exist admissible cutoffs $\chi_n$ ($\chi_n = 1$ on $\Gamma_n = \{T = 2\pi n/\sqrt\lambda\}$ with $|1-\chi_n| \le C_\chi |T - 2\pi n/\sqrt\lambda|$) such that the positive subtracted quadratic form satisfies
  $$\tilde q_\lambda^+(v) \le c(\lambda)\|v\|_{F_1}^2 \qquad \text{with } c(\lambda) < 1 \quad (\text{and } c(\Sigma) \le 0.8509).$$

---

## 3. Proof Dependency Map

```text
(A1)+(A2) [Paper 1] ──(A1)──▶ §3 Coarea (-x_b ≥ c_κ > 0, D_n ∈ C^{0,1/2}(S_1))
        │                                     │
        └──(A2), σ(A) from (A1)───────────────▼
                        §4 Global LAP & Fredholm inverse
                        (M^± ∈ C^{0,1/2}(S_1), (I - M^±)^{-1} bounded)
                                │                      │
                                ▼                      ▼
                      Theorem A (§4–§5)      Theorem B (§6)
                      Pure AC, CH^{-1} cmp.  Stone j_v + Kato W_+
                      ∇U_{f(t)} → ∇U_{f_s}   ⟨t⟩^{-1/2} on X, sharp
                                             for uniform X-norm bounds
```

---

## 4. The Six Steps of Paper 2

1. **Fixed-pericentre frequency monotonicity (§3, Lemmas 3.1–3.3):** Passing to squared turning radii $(a, b) = (r_-^2, r_+^2)$, the radial potential equation $h'' = -2q(s)$ has $q \in C^2[0, R^2]$ with $q > 0$ and $-q' > 0$ uniformly up to both $0$ and $R^2$ (proved analytically in Lemma 3.1). The Dirichlet Green function on $[a,b]$ yields
   $$h_{E,L}(s) = (s - a)(b - s)\, Q_{(s-a)/(b-a)}, \qquad T(a,b) = \int_0^\pi Q_{\sigma(\phi)}^{-1/2}\, d\phi, \qquad -x_b \ge c_\kappa > 0,$$
   holding uniformly up to circular ($b=a$), radial ($a=0$), and vacuum ($b=\beta(a)$) boundaries.
2. **Trace-class coarea representation (§3, Lemma 3.5):** Changing $(E, L) \mapsto (a, b) \mapsto (a, x)$ writes
   $$M_z = \sum_{n=1}^\infty \frac{1}{n^2} \int_{\mathbb R} \frac{D_n(x)}{x - z/n^2}\, dx, \qquad D_n(x) = 32\pi^2 \int_0^{s_*} \frac{J p}{T |x_b|}\, V_n V_n^*\Big|_{b = b_x(a)}\, da \in \mathfrak S_1(W).$$
   Since $J = \frac{1}{2}(b-a) Q_0 Q_1$ vanishes at $b = a$ and $p = \frac{3}{2}\sqrt{e}$ vanishes at $b = \beta(a)$, each $D_n(x)$ vanishes continuously at $\Sigma, \Lambda_*$ and obeys $\|D_n(x') - D_n(x)\|_1 \le C \min(1, n|x'-x|^{1/2})$.
3. **Global $C^{0,1/2}$ trace-class boundary limits (§4, Lemma 4.1 & Prop. 4.2):** A Banach-space Plemelj--Privalov Cauchy estimate applied directly to each $D_n$ (using pointwise Hölder subtraction, so no UMD property is needed) gives
   $$M^\pm(\lambda) = \sum_{n=1}^\infty \frac{1}{n^2} \mathcal T^\pm D_n(\lambda/n^2), \qquad [M^\pm]_{1/2, \mathfrak S_1} \le C, \qquad \|M_z\|_{\mathfrak S_1} \le C \frac{\log(2 + \sqrt{|z|})}{\sqrt{|z|}}.$$
   Under $\lambda \mapsto \lambda/n^2$, the $1/2$-Hölder seminorm gains $n^{-1}$, cancelling the factor $n$ in $[D_n]_{1/2}$ and leaving a summable $n^{-2}$ series across all overlapping harmonic bands without a Mourre commutator.
4. **Fredholm invertibility of $I - M^\pm(\lambda)$ (§4, Theorem 4.3):** Suppose $u = M^\pm(\lambda) u$ at $\lambda > \Sigma$ and put $v(r) = u(r)/r \in F_1$. The standard Agmon--Kato--Kuroda imaginary-part argument gives $\operatorname{Im}\langle u, M^\pm(\lambda) u\rangle = 0$, and this imaginary part equals $\pm\pi \sum_{n \ge 1} n^{-2} \langle u, D_n(\lambda/n^2) u\rangle$; positivity of each $D_n$ forces $S_n v = 0$ on every active resonant curve $\Gamma_n$. Vanishing of the $1/2$-Hölder density at the pole makes the principal value absolutely convergent by Tonelli and gives $\mathcal S_{n,\chi} v = S_n v$ identically, so **(A2)** closes in one line with no bootstrap:
   $$\|u\|_W^2 = \operatorname{Re}\langle u, M^\pm(\lambda) u\rangle = \tilde q_\lambda(v) \le \tilde q_\lambda^+(v) \le c(\lambda)\|v\|_{F_1}^2 = c(\lambda)\|u\|_W^2 \implies u = 0.$$
   Compactness of $M^\pm(\lambda)$ and high-energy decay then yield a uniformly bounded, globally $C^{0,1/2}$ inverse $(I - M^\pm(\lambda))^{-1}$ on $\mathbb R$.
5. **Pure AC spectrum & pointwise decay for all energy data (§4 Thm 4.4 & §5 $\implies$ Theorem A):** Stieltjes inversion gives $C^* W \subset \mathcal H_{\mathrm{ac}}(A)$. On $\mathcal C^\perp$, $C = 0$ so $A|_{\mathcal C^\perp} = A_0|_{\mathcal C^\perp}$, which is purely AC because $-x_b \ge c_\kappa > 0$; hence $\mathcal H = \mathcal H_{\mathrm{ac}}(A)$. In $f(t) = f_s + (-Dg(t) + F(t))$, the radial current identity $U'_{Dg} = Gg$ gives $\|\nabla U_{f(t)} - \nabla U_{f_s}\|_2 = \sqrt{4\pi}\|Cg(t)\|_W$, while $M_{-1} \in \mathfrak S_1$ makes $CH^{-1}$ compact and $Hg(t) \rightharpoonup 0$ by Riemann--Lebesgue, forcing $\|Cg(t)\|_W \to 0$ and $\|U_{f(t)} - U_{f_s}\|_{H^1} \to 0$.
6. **$\langle t\rangle^{-1/2}$ rate on $\mathcal X$, sharp for uniform $\mathcal X$-norm estimates (§6, Thm 6.5 & Prop. 6.6 $\implies$ Theorem B):** For odd seeds $v$ with $Y(v) = \sum_{n\ge1}(1+n)^2 m_n(v) < \infty$, Stone's formula gives $2\pi i\, j_v = K^+ [Q_v] + K^+ [M] K^- Q_v^-$ with dyadic bound $\|j_v\|_{1/2, [N^2/4, 9N^2]} \le C N^{-3} Y(v)$ (the $Y$-norm supplies modal summability for the mixed densities $B_{n,v}$). Setting $\lambda = \omega^2$ yields $L^1$ amplitudes with $O(|h|^{1/2})$ translation modulus and $\langle t\rangle^{-1/2}$ decay via $h = \pi/|t|$. Conversely, $(A+1)^{-1} - (A_0+1)^{-1} \in \mathfrak S_1$ yields a surjective Kato wave operator $W_+ = \operatorname{s-lim}_{t\to\infty} e^{itH} e^{-itH_0}$; testing with $g_t = e^{-itH_0} v$ gives $\|\Phi(g_t,0)\|_{\mathcal X} = O(\sqrt t)$ while $C\cos(tH)g_t \rightharpoonup \frac{1}{2}CW_+ v \ne 0$, ruling out any uniform exponent $> 1/2$ on $\mathcal X$.

---

## 5. Key Technical Checkpoints for a Referee

Beyond verifying **(A1)**–**(A2)** in Paper 1, the three analytic points that carry the sharpest estimates in Paper 2 are:
- **Threshold vanishing at $n^2\Sigma$ and $n^2\Lambda_*$ (§3 Lemma 3.5, §4 Thm 4.3, §7 Prop. 7.1):** At $b = \beta(a)$ ($e=0$) and $b = a$ ($d=0$), vanishing of $c(a,b) \propto d\sqrt e$ makes $D_n$ vanish at the band endpoints $\Sigma$ and $\Lambda_*$, so its zero extension is continuous and $1/2$-Hölder (Lemma 3.5). In Thm 4.3 this gives an integrable quotient $D_1(x)/(x-\Sigma)$ at the first threshold, and in step 2 of its proof the integrable majorant $[d_{n,u}]_{1/2}\,|x-\lambda/n^2|^{-1/2}$ at each resonant pole $x = \lambda/n^2$. Prop. 7.1 gives the exact $\delta^{3/2}$ rank-one asymptotic at $\Sigma$.
- **Radial-orbit weight near $a \to 0$ (§3 Lemmas 3.4–3.5, §6 Lemma 6.2):** The sine vectors satisfy $\|V_n\|_2 \le a^{-1/4}$ and $\|V_n(a,b') - V_n(a,b)\|_2 \le C n a^{-1/4}(\sqrt{h/d}+h)$; in $D_n$ this yields the integrable $a^{-1/2}$ weight while $d\cdot\sqrt{h/d} = \sqrt{dh}$ cancels the $d \to 0$ circular-orbit singularity.
- **Complex-field extension of (A2) (§2 Prop. 2.1, §4 Thm 4.3):** Real sine vectors $\psi_n$ and real cutoffs $\chi_n$ extend $\tilde q_\lambda^+(v) \le c(\lambda)\|v\|_{F_1}^2$ from real to complex fields without enlarging $c(\lambda)$.

---

## 6. Modular Reading Map for Paper 1 (127 pp.)

Paper 1 has four modules. They are not independent: §9 feeds §§10–16, and through Theorem 1.3 the assembly of Theorem 1.1 in §17 (Paper 1, Remark 1.10).

- **§§2–8:** Gap eigenvalues for polytropes $0 < k \le 11/10$ and King models $0 < \kappa \le 1$.
- **§9:** The period part of **(A1)** (Theorem 1.4): $\sup T$ and the $C^1$ corner (Props. 9.3, 9.5; single implementation) and monotonicity (Props. 9.7, 9.8; two independent certificates).
- **§§10–16 & Appendices A–C:** Verification of **(A2)** across $(0, \infty)$ and of $\sigma(A) = [\Sigma,\infty)$ (Theorem 1.3); exact pointers in Paper 2, Proposition 2.1.
- **§§17 & 19:** Conditional RAGE decay without a point mass and lower bound on the MRV23 trace functional.
