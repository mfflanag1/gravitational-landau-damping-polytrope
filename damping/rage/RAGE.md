# Step 3: Time-Averaged RAGE Decay for Linearised Radial Vlasov--Poisson Flows Around Isotropic Polytropes (No Point Mass)

**Note (3 December 2026).** References of the form `paper/main.tex` point to an earlier manuscript that is not included in this repository. The same material is in `paper_full/main.tex` under different numbering; Section 17 there contains the proof of the Step 3 reduction as it is used in the paper.

**Scope.** This note proves Step 3 of the linear gravitational Landau damping programme: assuming that the radial Antonov operator $\Aodd$ has no eigenvalues in $]0,\infty[$ (i.e. purely continuous spectrum), the linearised radial Vlasov--Poisson flow around an isotropic polytrope $f_0 = (E_0 - E)_+^k$ ($0 < k < 7/2$, $\kappa > 0$, **no central point mass**) exhibits time-averaged (RAGE) decay of the gravitational field and potential. The core second-order conditional RAGE statement without a point mass (for data in $\Dom(\mathcal{A})$ and forward time under $(\varphi 1)$--$(\varphi 5)$) is due to Straub (`StrThesis`, Appendix C, Lemma C.0.7; the point mass enters only in Theorem 6.6.1). This note audits every step of `StrThesis` (Lemma C.0.7, Theorem 6.6.1) and Hadžić--Rein--Schrecker--Straub (`HRSS25`, §3.4 and §6) for point-mass dependence, gives a self-contained Hilbert--Schmidt compactness proof avoiding $U'\in L^\infty$ at $r=0$, extends decay to all energy-space data in $X$, $H^1(\R^3)$ and negative times, and lifts the decay from the time derivative $\nabla \partial_t U_{f(t)}$ to the gravitational field $\nabla U_{f(t)}$ itself for the full first-order linearised system.

**Notation.** We follow `paper/main.tex` §2 and `HRS22` (units $G=1$): $r=|x|$, $w=x\cdot v/r$, $L=|x\times v|^2$, $E=\frac12|v|^2+U_0(r)$, $y(r)=E_0-U_0(r)$ with $y(0)=\kappa>0$ and first zero $R\in]0,\infty[$, $B_R=\{x\in\R^3:|x|<R\}$, $M=\int_{B_R}\rho_0\dd x$, $\Omega_0=\{f_0>0\}=\{(x,v)\in\R^6:|x|<R,\ |v|^2<2y(|x|)\}$, $\Dom_0=\{(E,L)\in\R^2:L>0,\ \min\Psi_L<E<E_0\}$, and $\Sigma=4\pi^2/\sup_{\Dom_0}^2T$. We write $\Hs_{\R}$ for the real weighted Hilbert space of spherically symmetric functions on $\Omega_0$ with norm $\|g\|_{\Hs}^2=\iint_{\Omega_0}|\varphi'(E)|^{-1}|g|^2\dd v\dd x$, and $\Hs=\Hs_{\R}\oplus i\Hs_{\R}$ for its complexification, with inner product
$$
\langle g, h\rangle_{\Hs} := \iint_{\Omega_0}\frac{1}{|\varphi'(E)|}\,g(x,v)\,\overline{h(x,v)}\dd v\dd x
$$
(linear in the first slot, conjugate-linear in the second). We decompose $\Hs=\Hs_{\mathrm{even}}\oplus\Hodd$ orthogonally into functions even and odd in $v$. All operators $\Dom$, $B$, $A$, $\Aodd$ are extended complex-linearly to $\Hs$ and $\Hodd$.

---

## 1. Main Results

Let $0 < k < 7/2$, $\kappa > 0$, and let $f_0(x,v) = \varphi(E) = (E_0 - E)_+^k$ be the isotropic polytrope with $E_0 - U_0(0) = \kappa$ and no external potential ($U_{\mathrm{ext}} \equiv 0$). (Every result in Sections 1 and 4--6 holds identically for isotropic King models $f_0 = (e^{E_0-E}-1)_+$ with any $\kappa > 0$; see Section 7.2.)

For any $h \in \Hs$, let $\rho_h(x) := \int_{\R^3} h(x,v)\dd v$ (extended by $0$ outside $B_R$) and let $U_h := -|\cdot|^{-1} * \rho_h$ be its Newtonian potential.

### Theorem 1 (RAGE decay for the second-order odd linearised system)
*Let $0 < k < 7/2$ and $\kappa > 0$, and let $f_0 = (E_0 - E)_+^k$ be the isotropic polytrope with $E_0 - U_0(0) = \kappa$. Assume that $\Aodd : \Dom(\Dom^2)\cap\Hodd \to \Hodd$ has no eigenvalues in $]0,\infty[$. Let*
$$
X := \bigl(\Dom(\Dom)\cap\Hodd\bigr)\times\Hodd,
$$
*equipped with the energy inner product*
$$
\langle (f, F), (g, G)\rangle_X := a(f,g) + \langle F, G\rangle_{\Hs}, \qquad a(f,g) := \langle \Dom f, \Dom g\rangle_{\Hs} - \frac{1}{4\pi}\langle \nabla U_{\Dom f}, \nabla U_{\Dom g}\rangle_{L^2(\R^3;\mathbb C^3)},
$$
*and let $\mathcal{A}(f,F) := (F, -\Aodd f)$ on $\Dom(\mathcal{A}) := \Dom(\Aodd)\times(\Dom(\Dom)\cap\Hodd)$.*

1. *$(X, \langle\cdot,\cdot\rangle_X)$ is a separable complex Hilbert space, $\mathcal{A}$ is densely defined and skew-adjoint ($\mathcal{A}^* = -\mathcal{A}$), and $\mathcal{A}$ generates a strongly continuous unitary group $(e^{t\mathcal{A}})_{t\in\R}$ on $X$ that preserves real-valued states.*
2. *For every $(g_0, F_0) \in X$, writing $(g(t), F(t)) := e^{t\mathcal{A}}(g_0, F_0)$ (which for $(g_0, F_0)\in\Dom(\mathcal{A})$ is the unique classical solution of $\partial_t^2 g + \Aodd g = 0$, $g(0)=g_0$, $\partial_t g(0)=F_0$ in $C^2(\R;\Hodd)\cap C^1(\R;\Dom(\Dom)\cap\Hodd)\cap C(\R;\Dom(\Aodd))$), the induced gravitational potential $U_{\Dom g(t)}$ lies in $C(\R; H^1(\R^3))$ with $\supp(U_{\Dom g(t)})\subset\overline{B_R}$ for all $t\in\R$, and satisfies*
   $$
   \lim_{T\to\infty}\frac{1}{T}\int_0^T \|\nabla U_{\Dom g(t)}\|_{L^2(\R^3)}^2\dd t = 0, \qquad
   \lim_{T\to\infty}\frac{1}{T}\int_{-T}^0 \|\nabla U_{\Dom g(t)}\|_{L^2(\R^3)}^2\dd t = 0,
   $$
   *as well as the same limits for $\|U_{\Dom g(t)}\|_{H^1(\R^3)}^2$.*

Theorem 1 extends `StrThesis` Lemma C.0.7 (which already proves forward-time second-order decay without a point mass for data in $\Dom(\mathcal{A})$ under $(\varphi 1)$--$(\varphi 5)$) to all energy-space initial data $(g_0, F_0) \in X$, $H^1(\R^3)$ potential decay, and negative times, with an explicit $X\to X$ Hilbert--Schmidt observable $K_B$.

Next we lift Theorem 1 to the **full first-order linearised radial Vlasov--Poisson system** (`paper/main.tex` §7.3, (7.1)):
$$
\partial_t f_+ + \Dom f_- = 0, \qquad \partial_t f_- + \Dom f_+ + |\varphi'(E)|\,w\,U'_{f_+} = 0, \tag{LVP}
$$
or compactly $\partial_t f + \mathcal{L}f = 0$, where $\mathcal{L}f := \Dom f + G_{\mathrm{grav}} f$ on $\Dom(\Dom)$ with $(G_{\mathrm{grav}} f)(x,v) := |\varphi'(E)|\,w\,U'_f(|x|)$.

### Theorem 2 (Well-posedness, stationary decomposition, and RAGE decay for the full first-order system)
*Under the hypotheses of Theorem 1:*

1. *(Global well-posedness and uniqueness.) The operator $G_{\mathrm{grav}} : \Hs \to \Hodd$ is bounded, and $-\mathcal{L} = -\Dom - G_{\mathrm{grav}} : \Dom(\Dom) \to \Hs$ generates a $C_0$-group $(e^{-t\mathcal{L}})_{t\in\R}$ on $\Hs$ preserving real-valued functions. For every $f_{\mathrm{in}}\in\Dom(\Dom)$, $f(t) := e^{-t\mathcal{L}}f_{\mathrm{in}}$ is the unique classical solution of $(\mathrm{LVP})$ in $C^1(\R;\Hs)$ with $f(t)\in\Dom(\Dom)$ for all $t\in\R$; for general $f_{\mathrm{in}}\in\Hs$, $f(t) := e^{-t\mathcal{L}}f_{\mathrm{in}} \in C(\R;\Hs)$ is the unique mild solution.*
2. *(Stationary solutions and linearised Casimir projection.) Let $P_{\ker(\Dom)} : \Hs \to \ker(\Dom)$ be the orthogonal projection onto $\ker(\Dom) \subset \Hs_{\mathrm{even}}$. For each $c \in \ker(\Dom)$, put*
   $$
   g_{\mathrm{stat}}(c) := -\Aodd^{-1}(G_{\mathrm{grav}} c) \in \Dom(\Aodd), \qquad S_{\mathrm{stat}}(c) := c - \Dom g_{\mathrm{stat}}(c) \in \Dom(\Dom)\cap\Hs_{\mathrm{even}}.
   $$
   *Then $S_{\mathrm{stat}} : \ker(\Dom) \to \ker(\mathcal{L})$ is a bounded linear isomorphism with inverse $P_{\ker(\Dom)}|_{\ker(\mathcal{L})}$, and $\ker(\mathcal{L}) = \{h \in \Dom(\Dom)\cap\Hs_{\mathrm{even}} : h + |\varphi'(E)|U_h \in \ker(\Dom)\}$. Moreover, $\Pi_{\mathrm{stat}} := S_{\mathrm{stat}}\circ P_{\ker(\Dom)}$ is a bounded projection onto $\ker(\mathcal{L})$ along $\ker(\Dom)^\perp$, and for every $f_{\mathrm{in}} \in \Hs$, the stationary component $f^{\mathrm{stat}} := \Pi_{\mathrm{stat}} f_{\mathrm{in}}$ is invariant under $e^{-t\mathcal{L}}$ and $f(t) - f^{\mathrm{stat}}$ stays uniformly bounded in $\Hs$:*
   $$
   \|f(t) - f^{\mathrm{stat}}\|_{\Hs} \le \tilde c^{-1/2}\|f_{\mathrm{in}} - f^{\mathrm{stat}}\|_{\Hs} \qquad (t \in \R),
   $$
   *with $\tilde c := \lambda_1 / (\lambda_1 + 4\pi\|\rho_0\|_\infty) > 0$.*
3. *(Time-averaged decay of the gravitational field and potential.) For every $f_{\mathrm{in}} \in \Hs$, with $f(t) = e^{-t\mathcal{L}}f_{\mathrm{in}}$ and $f^{\mathrm{stat}} = \Pi_{\mathrm{stat}} f_{\mathrm{in}}$, the difference $U_{f(t)} - U_{f^{\mathrm{stat}}}$ belongs to $C(\R; H^1(\R^3))$ with support in $\overline{B_R}$, and satisfies*
   $$
   \lim_{T\to\infty}\frac{1}{T}\int_0^T \|\nabla U_{f(t)} - \nabla U_{f^{\mathrm{stat}}}\|_{L^2(\R^3)}^2\dd t = 0, \qquad
   \lim_{T\to\infty}\frac{1}{T}\int_0^T \|U_{f(t)} - U_{f^{\mathrm{stat}}}\|_{H^1(\R^3)}^2\dd t = 0
   $$
   *(and likewise on $[-T,0]$). Consequently,*
   $$
   \lim_{T\to\infty}\frac{1}{T}\int_0^T \|\nabla U_{f(t)}\|_{L^2(\R^3)}^2\dd t = \|\nabla U_{f^{\mathrm{stat}}}\|_{L^2(\R^3)}^2.
   $$
   *The right-hand side vanishes if and only if $\rho_{P_{\ker(\Dom)} f_{\mathrm{in},+}} = 0$ a.e. on $B_R$; in particular, for every $f_{\mathrm{in}} \in \Hs$ with $f_{\mathrm{in},+} \perp \ker(\Dom)$ (zero orbit-average on every orbit $(E,L)\in\Dom_0$), $f^{\mathrm{stat}} = 0$ and*
   $$
   \lim_{T\to\infty}\frac{1}{T}\int_0^T \|\nabla U_{f(t)}\|_{L^2(\R^3)}^2\dd t = 0.
   $$
   *This orthogonality condition is non-vacuous and sharp: taking $c = |\varphi'(E)| \in \ker(\Dom)$ gives a non-trivial stationary solution $f^{\mathrm{stat}} = S_{\mathrm{stat}}(c) \in \ker(\mathcal{L})$ with $\int_{B_R} \rho_{f^{\mathrm{stat}}}\dd x = \int_{B_R} n_0\dd x > 0$ and hence $\|\nabla U_{f^{\mathrm{stat}}}\|_{L^2(\R^3)} > 0$.*
4. *(Unconditional decay of $\nabla\partial_t U_{f(t)}$ for classical solutions.) For every $f_{\mathrm{in}} \in \Dom(\Dom)$ (with no orthogonality assumption on $f_{\mathrm{in},+}$), $t\mapsto \nabla U_{f(t)}$ belongs to $C^1(\R; L^2(\R^3;\mathbb C^3))$ with $\partial_t \nabla U_{f(t)} = -\nabla U_{\Dom f_-(t)}$, and*
   $$
   \lim_{T\to\infty}\frac{1}{T}\int_0^T \|\nabla\partial_t U_{f(t)}\|_{L^2(\R^3)}^2\dd t = \lim_{T\to\infty}\frac{1}{T}\int_0^T \|\nabla U_{\Dom f_-(t)}\|_{L^2(\R^3)}^2\dd t = 0.
   $$
5. *(Weak time-averaged relaxation of $f(t)$ and $\rho_{f(t)}$.) For every $f_{\mathrm{in}}\in\Hs$, every $\phi\in\Hs$, and every $\psi\in L^2(B_R)$,*
   $$
   \lim_{T\to\infty}\frac{1}{T}\int_0^T \bigl|\langle f(t) - f^{\mathrm{stat}}, \phi\rangle_{\Hs}\bigr|^2\dd t = 0, \qquad
   \lim_{T\to\infty}\frac{1}{T}\int_0^T \bigl|\langle \rho_{f(t)} - \rho_{f^{\mathrm{stat}}}, \psi\rangle_{L^2(B_R)}\bigr|^2\dd t = 0.
   $$

### Corollary 3 (Scaling in $\kappa$ and specialization to $k = 3/2$)
*For any $0 < k < 7/2$ and $\kappa > 0$, there is a parity-preserving unitary operator $\mathcal{U}_\kappa : \Hs^{(1)} \to \Hs^{(\kappa)}$ such that $\Aodd^{(\kappa)} = \kappa^{k+3/2}\,\mathcal{U}_\kappa \Aodd^{(1)} \mathcal{U}_\kappa^{-1}$. Consequently, if $\Aodd^{(1)}$ at $\kappa = 1$ has no eigenvalue in $]0,\infty[$, then Theorems 1 and 2 hold for every $\kappa > 0$.*

*In particular, for $k = 3/2$, `paper/main.tex` Theorems 1.4 and 1.5 establish $\sigma_{\mathrm{p}}(\Aodd^{(1)})\cap]0,1.2\,\Sigma^{(1)}]=\emptyset$; once Track B establishes $\sigma_{\mathrm{p}}(\Aodd^{(1)})\cap]1.2\,\Sigma^{(1)},\infty[=\emptyset$, Theorems 1 and 2 yield linear time-averaged gravitational Landau damping for the isotropic polytrope $f_0 = (E_0 - E)_+^{3/2}$ at every $\kappa > 0$ without a central point mass.*

---

## 2. Explicit Inventory of External Theorems Cited

Every external result used in the proofs of Theorems 1--2 and Corollary 3 is listed below. Where `HRS22` (published: *Arch. Ration. Mech. Anal.* **243**(2) (2022), 611--696) differs in numbering from its preprint `arXiv:2102.11672v2`, both locators are recorded.

### 2.1 From `HRS22` (and `paper/main.tex` §2)
All items below apply to isotropic polytropes $f_0 = (E_0-E)_+^k$ with $0 < k < 7/2$, $\kappa > 0$ (as well as isotropic King models), with no external potential and no central point mass:

- **(E1) Steady-state existence and regularity** (`HRS22` §2.1, (2.2)--(2.6); `paper/main.tex` §2.1 and Lemma 2.2): $U_0 \in C^2(\R^3)$ is radial with $U_0(x)\to 0$ as $|x|\to\infty$, $\rho_0 \in C^1(\R^3)$ is radial, non-increasing, bounded, and strictly positive on $B_R$ with $\supp(\rho_0)=\overline{B_R}$, $0 < R < \infty$, and $\Omega_0$ is open and bounded. Moreover, for all $x \in B_R$ ($r=|x|$), $\int_{\R^3}|\varphi'(E)|\,w^2\dd v = \rho_0(r)$, and $n_0(r) := \int_{\R^3}|\varphi'(E)|\dd v$ satisfies
  $$
  n_0(r) = 4\pi\sqrt{2}\,k\,B(\tfrac32,k)\,y(r)_+^{k+1/2} \le n_0(0) < \infty \qquad (\text{polytropes } 0 < k < 7/2),
  $$
  while for isotropic King models $f_0 = (e^{E_0-E}-1)_+$, $n_0(r) = 4\pi\int_0^{\sqrt{2y(r)}} e^{y(r)-v^2/2}v^2\dd v = 4\pi W_{0,0}(y(r))$ is bounded on the compact range $y(r)\in[0,\kappa]$.
- **(E2) Transport operator $\Dom$** (`HRS22` Definition 4.1, Proposition 4.2(a)--(d)): $\Dom:\Dom(\Dom)\to\Hs$ is densely defined and skew-adjoint ($\Dom^*=-\Dom$); $\ker(\Dom)$ consists of the functions in $\Hs$ depending only on $(E,L)$ a.e. (hence $\ker(\Dom)\subset\Hs_{\mathrm{even}}$); $\Dom^2:\Dom(\Dom^2)\to\Hs$ and its restriction $\Dom^2|_{\Hodd}:\Dom(\Dom^2)\cap\Hodd\to\Hodd$ are self-adjoint.
- **(E3) Response operator $B$ and Antonov operator $\Aodd$** (`HRS22` Lemma 4.3, (4.4)--(4.6), Definition 4.4, Lemma 4.5, and Appendix A.1 (A.2)): $B:\Hs\to\Hs$ is bounded, symmetric, non-negative, maps $\Hs\to\Hodd$, and satisfies $(Bg)(r,w,L) = 4\pi^2|\varphi'(E)|r^{-2}w J(g)(r)$ with $J(g)(r)=\int_0^\infty\int_{\R} wg\dd w\dd L$. For every $g\in\Dom(\Dom)$, $U'_{\Dom g}(r) = 4\pi^2 r^{-2} J(g)(r)$ for a.e. $r>0$ and $Bg = |\varphi'(E)|w U'_{\Dom g}$. The Antonov operator $A=-\Dom^2-B$ on $\Dom(\Dom^2)$ and its restriction $\Aodd:\Dom(\Dom^2)\cap\Hodd\to\Hodd$ are self-adjoint.
- **(E4) Strict positivity of $\Aodd$** (`HRS22` Theorem 7.5 and Remark 7.6(a) [published] / Remark 7.6(b) [arXiv v2]; `paper/main.tex` §2.3 (F3)): there exists $\lambda_1 > 0$ such that $\sigma(\Aodd)\subset[\lambda_1,\infty[$, i.e. $\langle \Aodd f, f\rangle_{\Hs}\ge \lambda_1\|f\|_{\Hs}^2$ for all $f\in\Dom(\Aodd)$.
  *(Note: we do **not** need to cite `HRS22` Proposition 7.4 or `StrThesis` Lemma 4.5.14 for the gradient coercivity $\|\Dom f\|_{\Hs}^2 \le C a(f,f)$; Lemma 4.3 below derives it in one line from (E3) and (E4).)*
- **(E5) Action--angle characterization of $\Dom(\Dom)$ and boundedness of $T$** (`HRS22` (5.2), Lemma 5.2, and Proposition B.1; used **only** in Theorem 2 to prove $\mathrm{im}(\Dom)=\ker(\Dom)^\perp$, i.e. `HRS22` Lemma 5.5, in six self-contained lines): $0 < \inf_{\Dom_0} T \le \sup_{\Dom_0} T < \infty$, and in action--angle coordinates $(\vartheta,E,L)\in[0,1[\times\Dom_0$, $\dd x\dd v = 4\pi^2 T(E,L)\dd\vartheta\dd E\dd L$, with $g\in\Dom(\Dom)$ iff $g(\cdot,E,L)\in H^1_{\mathrm{per}}(0,1)$ for a.e. $(E,L)$ and $\iint T^{-1}|\varphi'|^{-1}|\partial_\vartheta g|^2\dd\vartheta\dd E\dd L<\infty$, in which case $\Dom g = T^{-1}\partial_\vartheta g$.
  *(Theorem 1 does **not** use (E5) at all.)*

### 2.2 Standard functional analysis theorems
- **(FA1) Spectral theorem for unbounded self-adjoint operators** (e.g. Reed--Simon, *Methods of Modern Mathematical Physics*, Vol. I, Theorem VIII.6; Schmüdgen, Theorem 5.7): associates a projection-valued spectral measure $P_{H_{\mathrm{sa}}}$ on $\R$ to any self-adjoint operator $H_{\mathrm{sa}}$ on a complex Hilbert space $X$, and yields the functional calculus $e^{it H_{\mathrm{sa}}}$.
- **(FA2) Stone's theorem** (Reed--Simon Vol. I, Theorem VIII.8; Engel--Nagel, *One-Parameter Semigroups for Linear Evolution Equations*, Theorem II.3.24): $H_{\mathrm{sa}} = -i\mathcal{A}$ self-adjoint implies $(e^{t\mathcal{A}})_{t\in\R} = (e^{it H_{\mathrm{sa}}})_{t\in\R}$ is a strongly continuous unitary group on $X$, and for $\psi_0\in\Dom(\mathcal{A})$, $\psi(t)=e^{t\mathcal{A}}\psi_0$ is the unique $C^1(\R;X)$ solution of $\partial_t\psi=\mathcal{A}\psi$, $\psi(0)=\psi_0$ with $\psi(t)\in\Dom(\mathcal{A})$.
- **(FA3) Bounded Perturbation Theorem for $C_0$-groups** (Engel--Nagel, Theorem III.1.3; Pazy, *Semigroups of Linear Operators*, Chapter 3, Theorem 1.1; used only in Theorem 2): if $-\Dom$ generates a $C_0$-group on $\Hs$ and $-G_{\mathrm{grav}}\in\mathcal{B}(\Hs)$, then $-\Dom-G_{\mathrm{grav}}$ with the same domain $\Dom(\Dom)$ generates a $C_0$-group on $\Hs$.
- **(FA4) RAGE theorem** (Reed--Simon Vol. III, Theorem XI.115; Cycon--Froese--Kirsch--Simon, *Schrödinger Operators*, Theorem 5.8; Teschl, *Mathematical Methods in Quantum Mechanics*, Theorem 5.7). To keep this note completely self-contained and verify every hypothesis (including both $\frac{1}{T}\int_0^T$ and $\frac{1}{T}\int_{-T}^0$ and non-necessity of separability), Lemma 5.2 gives a complete 10-line proof of the exact RAGE statement used here directly from (FA1) and Fubini's theorem / dominated convergence (Wiener's lemma).

---

## 3. Forensic Audit of `StrThesis` (Lemma C.0.7, Theorem 6.6.1) and `HRSS25` (§3.4, §6)

We audited every step of `StrThesis` (Appendix C, pp. 293--297, and Theorem 6.6.1, pp. 173--174, together with the Chapter 4 lemmas they invoke) and `HRSS25` (arXiv:2301.07662, §3.4 and §6, pp. 17--20 and 33--34) against the isotropic polytrope setting without a central point mass.

### 3.1 Summary of findings

| Ingredient | `StrThesis` (App. C / Thm. 6.6.1) | `HRSS25` (§3.4 / §6) | Point-mass / $r=0$ dependence? | Audit verdict & resolution here |
|---|---|---|---|---|
| **1. Steady-state regularity & support** | Ch. 4 & App. C are actually written *without* a point mass ($0<k<7/2$, $U_0\in C^2(\R^3)$); Thm. 6.6.1 transfers App. C to the point-mass shell setting. | Fixed point mass $M>0$ and fixed $L>0$; shell $[R_{\min}, R_{\max}]$ with $R_{\min}>0$. | **No** for Step 3: without a point mass, $U_0\in C^2(\R^3)$ is *more* regular at $r=0$ than $-M/r$, and $\Omega_0$ is open and bounded. | Valid for all $0<k<7/2$, $\kappa>0$ (and King models). |
| **2. Velocity integral $n_0(r)=\int|\varphi'|\dd v$** | Lemma 4.1.3 bounds $n_0$ for all $0<k<7/2$. | Lemma 3.9 uses $r\ge R_{\min}>0$ and 1D $w$-integral $\int|\varphi'|\dd w \sim (E_0-\Psi)^{k-1/2}$, requiring $k>1/2$. | **Yes in `HRSS25`'s 1D formula**, **No in 3D isotropic case**: $n_0(r)\propto y(r)_+^{k+1/2}$ is bounded for **all $k>0$**. | Valid for all $k>0$ via (E1). Note $|\varphi'|\notin L^\infty$ for $0<k<1$, but Step 3 never needs $\|\varphi'\|_\infty$. |
| **3. Behaviour of $U'_{\Dom f}(r)$ at $r=0$** | Lemma 4.4.6 (`HRS22` App. A.1) works in 3D on $\R^3$ ($U_{\Dom f}\in C\cap H^2(\R^3)$), avoiding $U'\in L^\infty$. | Lemma 3.9 asserts $\|U'_{Tf}\|_{L^\infty}\le C\|Tf\|_{\Hs}$ and $U_{Tf}\in H^2([0,\infty[)$, using $R_{\min}>0$. | **Yes in `HRSS25` Lemma 3.9**: without a point mass ($0\in B_R$), $\rho_{\Dom f}\in L^2(B_R)$ only yields $|U'_{\Dom f}(r)|\le C\|\rho_{\Dom f}\|_{L^2}r^{-1/2}$ (cf. `paper/main.tex` Lemma 11.1(a)), so $U'_{\Dom f}$ need **not** be bounded at $r=0$. | **Resolved cleanly without $H^2(\R^3)$ or $L^\infty$**: Lemma 4.2 proves directly that $\rho\mapsto U'_\rho|_{(0,R)}$ is **Hilbert--Schmidt** from $L^2_r(B_R)$ to $L^2((0,R),r^2\dd r)$ with explicit kernel $2\sqrt{\pi}(s/r)\mathbf{1}_{s<r}$ and HS norm $\sqrt{2\pi/3}\,R$. |
| **4. Energy space $X$ & density of $\Dom(\mathcal{A})$** | Lemma C.0.1 uses Lemma 4.5.14 ($\tilde\lambda>0$); Lemma C.0.2 invokes Lemma 4.3.31 ($C^\infty_{c,r}$ approximation, not in `HRS22`). | §6 invokes approximation [57, Prop. 2] and states $\mathcal{A}^*=-\mathcal{A}$ without proof. | **No**. | **Simplified & strengthened**: Lemma 4.3 derives $\tilde c\|\Dom f\|_{\Hs}^2\le a(f,f)$ in 1 line from (E3)--(E4) (no `HRS22` Prop. 7.4 needed) and proves density of $\Dom(\Aodd)$ in $(\Dom(\Dom)\cap\Hodd,a)$ in 4 lines from $\mathrm{ran}(I-\Dom^2|_{\Hodd})=\Hodd$ (no $C^\infty_{c,r}$ approximation needed). |
| **5. Target space of the compact operator $K$ in RAGE** | Lemma C.0.7 (C.0.18) writes $K:X\to X$ with $K(f,F):=(0, |\varphi'|U_{\Dom f})$. | §6 (p. 33) writes $K:X\to X$ with $K(f,g):=(0, |\varphi'|U_{\Dom f})$. | **Not point-mass dependent — a harmless type slip in both sources.** | $|\varphi'(E)|U_{\Dom f}(x)$ is even in $v$, whereas the second factor of $X=(\Dom(\Dom)\cap\Hodd)\times\Hodd$ is odd in $v$. Because the RAGE theorem applies to any compact operator $K:X\to Y$ between Hilbert spaces, the proofs in `StrThesis` and `HRSS25` remain valid as stated. In Lemma 5.1 we use $K_B(f,F):=(0,\iota(U'_{\Dom f}))=(0,B^{1/2}f):X\to X$, which is odd in $v$, Hilbert--Schmidt, and satisfies $\|K_B(f,F)\|_X^2=\frac{1}{4\pi}\|\nabla U_{\Dom f}\|_{L^2}^2$ identically (avoiding $H^2(B_R)\hookrightarrow\hookrightarrow L^2(B_R)$ and the Cauchy--Schwarz step (C.0.21)--(C.0.23)). |
| **6. Connection to the full first-order system `(LVP)` and $\ker\mathcal{L}$** | §3.1 (p. 43) explicitly declines to convert initial data between first-order and second-order systems; App. C gives decay only of $\|\nabla U_{\Dom f_-}\|_{L^2}^2$. | Def. 1.1 explicitly notes that (1.18) equals $\frac1T\int_0^T\|\nabla\partial_t U_{F(t)}\|_{L^2}^2\dd t\to 0$ (the time derivative of the field). | **No**. | **Upgraded in Theorem 2**: we prove global well-posedness of `(LVP)` on $\Hs$, characterize $\ker(\mathcal{L})\cong\ker(\Dom)$ explicitly, intertwine $e^{-t\mathcal{L}}|_{\ker(\Dom)^\perp}$ with $e^{t\mathcal{A}}$, and prove time-averaged decay of $\|\nabla U_{f(t)}-\nabla U_{f^{\mathrm{stat}}}\|_{L^2}^2$ (and $\|\nabla U_{f(t)}\|_{L^2}^2\to 0$ iff $\rho_{P_{\ker(\Dom)}f_+(0)}=0$), in addition to unconditional decay of $\|\nabla\partial_t U_{f(t)}\|_{L^2}^2$. |

### 3.2 Remarks on the target space of $K$ in `StrThesis` (C.0.18) and `HRSS25` §6
In both `StrThesis` Appendix C ((C.0.5) and (C.0.18)) and `HRSS25` §6 (p. 33), the Hilbert space is $X = (\Dom(T)\cap\mathcal{H})\times\mathcal{H}$, where $\mathcal{H} = \Hodd$ is the odd-in-velocity subspace (essential so that $L = \Aodd$ is invertible on $\mathcal{H}$, which is used in (C.0.10) to prove $\mathcal{A}^* = -\mathcal{A}$). However, for any $f\in\Dom(T)\cap\mathcal{H}$, both $|\varphi'(E)|$ and $U_{Tf}(x)$ are **even** in $v$ (resp. $w$), so $(0, |\varphi'|U_{Tf})$ lies in $(\Dom(T)\cap\mathcal{H})\times\Hs_{\mathrm{even}}$, not in $X$.

Because the RAGE theorem applies to any compact operator $K : X \to Y$ between Hilbert spaces, this type slip is completely harmless and leaves the proofs in `StrThesis` and `HRSS25` valid:
1. One may view $K_{\mathrm{pot}}(f,F) := U_{\Dom f}$ as a compact operator $X \to L^2(B_R)$ (or apply RAGE to $(K_{\mathrm{pot}}^* K_{\mathrm{pot}})^{1/2} : X\to X$) and retain the Cauchy--Schwarz step (C.0.21)--(C.0.23).
2. **(Adopted here — self-contained and direct.)** Using $K_B : X \to X$, $K_B(f,F) := (0, \iota(U'_{\Dom f})) = (0, B^{1/2}f)$ (Lemma 5.1), maps $X$ directly into $X$, is Hilbert--Schmidt by the elementary kernel norm in Lemma 4.2 (avoiding $H^2$ elliptic regularity and Rellich--Kondrachov), and satisfies $\|K_B(f,F)\|_X^2 = \frac{1}{4\pi}\|\nabla U_{\Dom f}\|_{L^2(\R^3)}^2$ identically without needing (C.0.21)--(C.0.23).

---

## 4. Functional Framework and Radial Potential Estimates

Throughout Sections 4--6, fix $0 < k < 7/2$ and $\kappa > 0$ (or a King model with $\kappa > 0$).

### Lemma 4.1 (Radial densities, fields, and zero-mass potentials)
1. *For every $h \in \Hs$, $\rho_h \in L^2_r(B_R)$ (extended by $0$ outside $B_R$) with*
   $$
   \|\rho_h\|_{L^2(B_R)}^2 \le \|n_0\|_\infty \|h\|_{\Hs}^2, \qquad
   \|h\|_{L^1(\Omega_0)} \le \Bigl(\frac{4\pi}{3}R^3 \|n_0\|_\infty\Bigr)^{1/2}\|h\|_{\Hs}.
   $$
   *Its Newtonian potential $U_h(x) = -\int_{B_R}|x-y|^{-1}\rho_h(y)\dd y$ is radial, belongs to $C([0,\infty[)\cap C^1(]0,\infty[)$, and satisfies*
   $$
   U_h(r) = -\frac{M_h(r)}{r} - \int_{\min(r,R)}^R 4\pi s\,\rho_h(s)\dd s, \qquad
   U'_h(r) = \frac{M_h(r)}{r^2} \quad (r>0), \qquad
   M_h(r) := \int_0^r 4\pi s^2\rho_h(s)\dd s.
   $$
   *Moreover, $|U'_h(r)| \le \sqrt{\frac{4\pi}{3}}\,\|\rho_h\|_{L^2(B_R)}\,r^{-1/2}$ for $r>0$, the distributional gradient of $U_h$ on $\R^3$ is $\nabla U_h(x) = U'_h(|x|)\,x/|x|$, and $h\mapsto\nabla U_h$ is a bounded linear map $\Hs \to L^2(\R^3;\mathbb C^3)$ with*
   $$
   \|\nabla U_h\|_{L^2(\R^3)}^2 \le 8\pi^2 R^2 \|\rho_h\|_{L^2(B_R)}^2 \le 8\pi^2 R^2 \|n_0\|_\infty \|h\|_{\Hs}^2.
   $$
2. *For every $f \in \Dom(\Dom)$, the total mass of $\rho_{\Dom f}$ vanishes: $M_{\Dom f}(R) = \int_{B_R}\rho_{\Dom f}\dd x = 0$. Consequently, $U_{\Dom f}(r) = 0$ and $U'_{\Dom f}(r) = 0$ for all $r \ge R$, $U_{\Dom f} \in H^1(\R^3)$ with $\supp(U_{\Dom f})\subset\overline{B_R}$, and*
   $$
   \|U_{\Dom f}\|_{L^2(\R^3)}^2 \le \frac{R^2}{6}\|\nabla U_{\Dom f}\|_{L^2(\R^3)}^2.
   $$

*Proof.*
(1) For a.e. $x \in B_R$, Cauchy--Schwarz gives $|\rho_h(x)|^2 = |\int_{\R^3} h(x,v)\dd v|^2 \le n_0(|x|)\int_{\R^3}|\varphi'(E)|^{-1}|h|^2\dd v$. Integrating over $x\in B_R$ yields $\|\rho_h\|_{L^2(B_R)}^2 \le \|n_0\|_\infty\|h\|_{\Hs}^2$, and Cauchy--Schwarz on $\Omega_0$ yields the $L^1(\Omega_0)$ bound using $\||\varphi'(E)|\|_{\Hs}^2 = \int_{B_R} n_0\dd x \le \frac{4\pi}{3}R^3\|n_0\|_\infty$.

For any $x\in\R^3$ with $r=|x|>0$, integrating $|x-y|^{-1}$ over the sphere $|y|=s$ gives $\int_{|y|=s}|x-y|^{-1}\dd S(y) = 4\pi s^2/\max(r,s)$. By Cauchy--Schwarz, $\int_0^R s|\rho_h(s)|\dd s \le (4\pi)^{-1/2}R^{1/2}\|\rho_h\|_{L^2(B_R)}$ and $|M_h(r)| \le (4\pi)^{1/2}(\frac13 r^3)^{1/2}\|\rho_h\|_{L^2(B_R)} = \sqrt{\frac{4\pi}{3}}\,\|\rho_h\|_{L^2(B_R)}\,r^{3/2}$, so Fubini's theorem gives the formula for $U_h(r)$ for every $r>0$, and at $r=0$ gives $U_h(0)=-\int_0^R 4\pi s\rho_h(s)\dd s$. Continuity of $U_h$ on $[0,\infty[$ follows from $|M_h(r)/r| \le \sqrt{\frac{4\pi}{3}}\|\rho_h\|_{L^2}r^{1/2}\to 0$ as $r\downarrow 0$ and dominated convergence for $\int_r^R 4\pi s\rho_h(s)\dd s$. For any $0 < r_1 < r_2$, Fubini's theorem yields
$$
\int_{r_1}^{r_2}\frac{M_h(t)}{t^2}\dd t
= \int_0^{r_1} 4\pi s^2\rho_h(s)\Bigl(\frac{1}{r_1}-\frac{1}{r_2}\Bigr)\dd s + \int_{r_1}^{r_2} 4\pi s^2\rho_h(s)\Bigl(\frac{1}{s}-\frac{1}{r_2}\Bigr)\dd s
= U_h(r_2) - U_h(r_1).
$$
Since $t\mapsto M_h(t)/t^2$ is continuous on $]0,\infty[$, $U_h\in C^1(]0,\infty[)$ with $U'_h(r) = M_h(r)/r^2$ and $|U'_h(r)|\le \sqrt{\frac{4\pi}{3}}\,\|\rho_h\|_{L^2(B_R)}\,r^{-1/2}$.

For the distributional gradient on $\R^3$, let $\psi\in C^\infty_c(\R^3)$ and integrate by parts on $\R^3\setminus B_\varepsilon$: the surface integral on $\partial B_\varepsilon$ is $O(\varepsilon^2\|U_h\|_{L^\infty(B_\varepsilon)}\|\psi\|_\infty)\to 0$ as $\varepsilon\downarrow 0$, while $U'_h(|x|)x/|x| \in L^1_{\mathrm{loc}}(\R^3;\mathbb C^3)$. Hence $\nabla U_h(x) = U'_h(|x|)x/|x|$ weakly on $\R^3$. To bound $\|\nabla U_h\|_{L^2(\R^3)}^2$, on $B_R$ we use Lemma 4.2 below (whose proof uses only the formula for $U'_h(r)$ just established):
$$
\int_{B_R}|\nabla U_h|^2\dd x = 4\pi\int_0^R r^2|U'_h(r)|^2\dd r \le 4\pi\cdot\frac{2\pi}{3}R^2\|\rho_h\|_{L^2(B_R)}^2 = \frac{8\pi^2}{3}R^2\|\rho_h\|_{L^2(B_R)}^2.
$$
Outside $B_R$, $U'_h(r) = M_h(R)/r^2$ and $|M_h(R)|^2 \le \frac{4\pi}{3}R^3\|\rho_h\|_{L^2(B_R)}^2$, so
$$
\int_{\R^3\setminus B_R}|\nabla U_h|^2\dd x = 4\pi |M_h(R)|^2\int_R^\infty\frac{\dd r}{r^2} = \frac{4\pi}{R}|M_h(R)|^2 \le \frac{16\pi^2}{3}R^2\|\rho_h\|_{L^2(B_R)}^2.
$$
Adding the two regions gives $\|\nabla U_h\|_{L^2(\R^3)}^2 \le 8\pi^2 R^2\|\rho_h\|_{L^2(B_R)}^2$.

(2) Since $|\varphi'(E)| \in \Hs$ (as $\||\varphi'(E)|\|_{\Hs}^2 = \int_{B_R} n_0\dd x < \infty$) and depends only on $E$, we have $|\varphi'(E)| \in \ker(\Dom)$ by (E2) (or directly from $\iint_{\Omega_0}\Dom\xi\dd v\dd x = 0$ for all $\xi\in C^1_{c,r}(\Omega_0)$). For any $f\in\Dom(\Dom)$, Fubini's theorem ($\Dom f\in L^1(\Omega_0)$ by part (1)) and the skew-adjointness $\Dom^* = -\Dom$ (E2) give
$$
M_{\Dom f}(R) = \int_{B_R}\rho_{\Dom f}(x)\dd x = \iint_{\Omega_0} \Dom f(x,v)\dd v\dd x = \langle \Dom f, |\varphi'(E)|\rangle_{\Hs} = -\langle f, \Dom(|\varphi'(E)|)\rangle_{\Hs} = 0.
$$
Hence for all $r\ge R$, $M_{\Dom f}(r) = M_{\Dom f}(R) = 0$, so $U'_{\Dom f}(r) = 0$ and $U_{\Dom f}(r) = 0$. For $0 < r < R$, integrating $U'_{\Dom f}$ from $r$ to $R$ and applying Cauchy--Schwarz gives
$$
|U_{\Dom f}(r)|^2 = \left|\int_r^R U'_{\Dom f}(s)\dd s\right|^2 \le \left(\int_r^R\frac{\dd s}{s^2}\right)\left(\int_r^R s^2|U'_{\Dom f}(s)|^2\dd s\right) \le \Bigl(\frac{1}{r}-\frac{1}{R}\Bigr)\frac{1}{4\pi}\|\nabla U_{\Dom f}\|_{L^2(\R^3)}^2.
$$
Multiplying by $4\pi r^2$ and integrating over $r\in]0,R[$ yields
$$
\|U_{\Dom f}\|_{L^2(\R^3)}^2 = 4\pi\int_0^R r^2|U_{\Dom f}(r)|^2\dd r \le \|\nabla U_{\Dom f}\|_{L^2(\R^3)}^2\int_0^R\Bigl(r-\frac{r^2}{R}\Bigr)\dd r = \frac{R^2}{6}\|\nabla U_{\Dom f}\|_{L^2(\R^3)}^2.
$$
Thus $U_{\Dom f}\in H^1(\R^3)$ with $\supp(U_{\Dom f})\subset\overline{B_R}$. $\square$

---

### Lemma 4.2 (Hilbert--Schmidt compactness of the radial field map and odd-preserving isometry)
1. *The radial field operator*
   $$
   S : L^2_r(B_R) \longrightarrow L^2(]0,R[, r^2\dd r), \qquad (S\rho)(r) := \frac{4\pi}{r^2}\int_0^r s^2\rho(s)\dd s,
   $$
   *is Hilbert--Schmidt (hence compact), with exact Hilbert--Schmidt norm $\|S\|_{\mathrm{HS}} = \sqrt{2\pi/3}\,R$.*
2. *The map $\iota : L^2(]0,R[, r^2\dd r) \to \Hodd$ defined by*
   $$
   (\iota u)(x,v) := \frac{1}{2\sqrt{\pi}}\,|\varphi'(E)|\,\frac{w}{\sqrt{\rho_0(|x|)}}\,u(|x|) \qquad \bigl((x,v)\in\Omega_0\bigr)
   $$
   *is a linear isometry into $\Hodd$ preserving real-valued functions, and for every $f\in\Dom(\Dom)\cap\Hodd$ satisfies*
   $$
   \|\iota(U'_{\Dom f}|_{]0,R[})\|_{\Hs}^2 = \|U'_{\Dom f}\|_{L^2(]0,R[, r^2\dd r)}^2 = \frac{1}{4\pi}\|\nabla U_{\Dom f}\|_{L^2(\R^3)}^2.
   $$

*Proof.*
(1) Define the unitary maps $V_1 : L^2_r(B_R) \to L^2(]0,R[,\dd s)$ by $(V_1\rho)(s) := \sqrt{4\pi}\,s\,\rho(s)$, and $V_2 : L^2(]0,R[,r^2\dd r) \to L^2(]0,R[,\dd r)$ by $(V_2 u)(r) := r\,u(r)$. Then $\widetilde{S} := V_2 S V_1^{-1} : L^2(]0,R[) \to L^2(]0,R[)$ is the integral operator
$$
(\widetilde{S}\tilde\rho)(r) = \int_0^R k(r,s)\,\tilde\rho(s)\dd s, \qquad k(r,s) := 2\sqrt{\pi}\,\frac{s}{r}\,\mathbf{1}_{\{0<s<r<R\}}.
$$
Its $L^2(]0,R[^2)$ norm is
$$
\|k\|_{L^2(]0,R[^2)}^2 = 4\pi\int_0^R\frac{1}{r^2}\left(\int_0^r s^2\dd s\right)\dd r = \frac{4\pi}{3}\int_0^R r\dd r = \frac{2\pi}{3}\,R^2 < \infty.
$$
Hence $\widetilde{S}$ is Hilbert--Schmidt with $\|\widetilde{S}\|_{\mathrm{HS}} = \sqrt{2\pi/3}\,R$, and since $V_1, V_2$ are unitary, so is $S = V_2^{-1}\widetilde{S}V_1$.

(2) On $\Omega_0$ we have $|x|<R$, so $\rho_0(|x|) > 0$ by (E1), and $w = x\cdot v/|x|$ is defined a.e. (away from $\{x=0\}$), spherically symmetric, and odd in $v$, while $E$ and $|x|$ are even in $v$. Thus $\iota u$ is measurable, spherically symmetric, and odd in $v$. By Tonelli's theorem and the velocity-moment identity $\int_{\R^3}|\varphi'(E)|w^2\dd v = \rho_0(|x|)$ from (E1),
$$
\|\iota u\|_{\Hs}^2 = \int_{B_R}\frac{|u(|x|)|^2}{4\pi\rho_0(|x|)}\left(\int_{\R^3}|\varphi'(E)|\,w^2\dd v\right)\dd x = \frac{1}{4\pi}\int_{B_R}|u(|x|)|^2\dd x = \int_0^R |u(r)|^2 r^2\dd r = \|u\|_{L^2(]0,R[,r^2\dd r)}^2.
$$
Thus $\iota$ is a linear isometry into $\Hodd$. For $f\in\Dom(\Dom)\cap\Hodd$, Lemma 4.1(2) gives $U'_{\Dom f} = 0$ on $[R,\infty[$, so $4\pi\|U'_{\Dom f}\|_{L^2(]0,R[,r^2\dd r)}^2 = \|\nabla U_{\Dom f}\|_{L^2(\R^3)}^2$. $\square$

*(Remark: by (E3), $U'_{\Dom f} = 4\pi^2 r^{-2} J(f)$, so $\iota(U'_{\Dom f}|_{]0,R[}) = B^{1/2} f$ agrees with the positive square root of $B|_{\Hodd}$ in `StrThesis` Lemma 4.4.4 / Corollary 4.4.7.)*

---

### Lemma 4.3 (Coercivity of the form $a$, Hilbert space $X$, and density of $\Dom(\mathcal{A})$)
*For $f, g \in \Dom(\Dom)\cap\Hodd$, define*
$$
a(f,g) := \langle \Dom f, \Dom g\rangle_{\Hs} - \frac{1}{4\pi}\langle \nabla U_{\Dom f}, \nabla U_{\Dom g}\rangle_{L^2(\R^3;\mathbb C^3)}.
$$
1. *For all $f,g\in\Dom(\Dom)\cap\Hodd$, $a(f,g) = \langle \Dom f, \Dom g\rangle_{\Hs} - \langle Bf, g\rangle_{\Hs}$. If additionally $f\in\Dom(\Aodd)$, then $a(f,g) = \langle \Aodd f, g\rangle_{\Hs}$; if $g\in\Dom(\Aodd)$, then $a(f,g) = \langle f, \Aodd g\rangle_{\Hs}$.*
2. *$\Dom(\Aodd) = \Dom(\Dom^2)\cap\Hodd$ is dense in $\Dom(\Dom)\cap\Hodd$ with respect to the graph norm $(\|f\|_{\Hs}^2 + \|\Dom f\|_{\Hs}^2)^{1/2}$.*
3. *With $\lambda_1 > 0$ from (E4) and $\tilde c := \lambda_1/(\lambda_1 + 4\pi\|\rho_0\|_\infty) \in ]0,1[$, every $f\in\Dom(\Dom)\cap\Hodd$ satisfies*
   $$
   \lambda_1 \|f\|_{\Hs}^2 \le a(f,f), \qquad \tilde c\,\|\Dom f\|_{\Hs}^2 \le a(f,f) \le \|\Dom f\|_{\Hs}^2.
   $$
4. *$(X, \langle\cdot,\cdot\rangle_X)$ is a separable complex Hilbert space, $\Dom(\Aodd^{1/2}) = \Dom(\Dom)\cap\Hodd$ with $a(f,g) = \langle \Aodd^{1/2} f, \Aodd^{1/2} g\rangle_{\Hs}$, and $\Dom(\mathcal{A}) = \Dom(\Aodd)\times(\Dom(\Dom)\cap\Hodd)$ is dense in $X$.*

*Proof.*
(1) For $f,g\in\Dom(\Dom)\cap\Hodd$, Lemma 4.1(2) and (E3) give $U'_{\Dom f}(r) = 4\pi^2 r^{-2} J(f)(r)$ for a.e. $r\in]0,R[$ and $U'_{\Dom f}(r)=0$ for $r\ge R$, and likewise for $g$. Using $\dd x\dd v = 4\pi^2\dd r\dd w\dd L$ and (E3):
$$
\frac{1}{4\pi}\langle \nabla U_{\Dom f}, \nabla U_{\Dom g}\rangle_{L^2(\R^3)}
= \int_0^R r^2 U'_{\Dom f}(r)\overline{U'_{\Dom g}(r)}\dd r
= (2\pi)^4\int_0^R\frac{1}{r^2}J(f)(r)\overline{J(g)(r)}\dd r
= \langle Bf, g\rangle_{\Hs}.
$$
If $f\in\Dom(\Aodd)=\Dom(\Dom^2)\cap\Hodd$, then $\Dom f\in\Dom(\Dom)=\Dom(\Dom^*)$ with $\Dom^*(\Dom f)=-\Dom^2 f$ by (E2), so $\langle\Dom f,\Dom g\rangle_{\Hs} = \langle -\Dom^2 f, g\rangle_{\Hs}$, giving $a(f,g) = \langle(-\Dom^2-B)f, g\rangle_{\Hs} = \langle\Aodd f, g\rangle_{\Hs}$. The case $g\in\Dom(\Aodd)$ follows by Hermitian symmetry.

(2) Put $T_0 := -\Dom^2|_{\Hodd}$ with domain $\Dom(T_0) = \Dom(\Dom^2)\cap\Hodd = \Dom(\Aodd)$. By (E2), $T_0$ is self-adjoint and non-negative on $\Hodd$, so $-1\in\rho(T_0)$ and $(I+T_0)\Dom(T_0) = \Hodd$. Suppose $g\in\Dom(\Dom)\cap\Hodd$ is orthogonal to $\Dom(T_0)$ in the graph inner product of $\Dom$: for every $f\in\Dom(T_0)$,
$$
0 = \langle f, g\rangle_{\Hs} + \langle\Dom f,\Dom g\rangle_{\Hs} = \langle f, g\rangle_{\Hs} + \langle -\Dom^2 f, g\rangle_{\Hs} = \langle (I+T_0)f, g\rangle_{\Hs},
$$
where the second equality uses $\Dom^* = -\Dom$. Since $(I+T_0)\Dom(T_0) = \Hodd$ and $g\in\Hodd$, we conclude $g=0$. Hence $\Dom(\Aodd)$ is dense in $\Dom(\Dom)\cap\Hodd$ in the graph norm of $\Dom$.

(3) First bound $\|B\|$: for any $f\in\Hs$, Cauchy--Schwarz and $\int_0^\infty\int_{\R} w^2|\varphi'|\dd w\dd L = \frac{r^2}{\pi}\rho_0(r)$ (from (E1), as $\dd v = \pi r^{-2}\dd w\dd L$) give
$$
\langle Bf, f\rangle_{\Hs}
= (2\pi)^4\int_0^R\frac{|J(f)(r)|^2}{r^2}\dd r
\le (2\pi)^4\int_0^R\frac{\rho_0(r)}{\pi}\int_0^\infty\!\!\int_{\R}\frac{|f|^2}{|\varphi'|}\dd w\dd L\dd r
\le 4\pi\|\rho_0\|_\infty\|f\|_{\Hs}^2,
$$
since $\|f\|_{\Hs}^2 = 4\pi^2\int_0^R\int_0^\infty\int_{\R}|\varphi'|^{-1}|f|^2\dd w\dd L\dd r$. For any $f\in\Dom(\Aodd)$, (E4) gives $a(f,f) = \langle\Aodd f, f\rangle_{\Hs} \ge \lambda_1\|f\|_{\Hs}^2$, and therefore
$$
\|\Dom f\|_{\Hs}^2 = a(f,f) + \langle Bf, f\rangle_{\Hs} \le a(f,f) + 4\pi\|\rho_0\|_\infty\|f\|_{\Hs}^2 \le \Bigl(1 + \frac{4\pi\|\rho_0\|_\infty}{\lambda_1}\Bigr)a(f,f).
$$
Dividing by $1 + 4\pi\|\rho_0\|_\infty/\lambda_1 = \tilde c^{-1}$ gives $\tilde c\|\Dom f\|_{\Hs}^2 \le a(f,f)$ on $\Dom(\Aodd)$. Clearly $a(f,f) \le \|\Dom f\|_{\Hs}^2$ since $\langle Bf, f\rangle_{\Hs} \ge 0$. Because $a(f,f) = \|\Dom f\|_{\Hs}^2 - \langle Bf, f\rangle_{\Hs}$ and $\|\Dom f\|_{\Hs}^2$ and $\|f\|_{\Hs}^2$ are continuous in the graph norm of $\Dom$, part (2) extends all three inequalities to every $f\in\Dom(\Dom)\cap\Hodd$.

(4) By part (3), on $\Dom(\Dom)\cap\Hodd$ the form norm $a(f,f)^{1/2}$ is equivalent to the graph norm of $\Dom$:
$$
\frac{1}{\tilde c^{-1} + \lambda_1^{-1}}\bigl(\|f\|_{\Hs}^2 + \|\Dom f\|_{\Hs}^2\bigr) \le a(f,f) \le \|f\|_{\Hs}^2 + \|\Dom f\|_{\Hs}^2.
$$
Since $\Dom$ is skew-adjoint (hence closed) and $\Hodd$ is closed in $\Hs$, $\Dom(\Dom)\cap\Hodd$ is complete in the graph norm, hence complete in $a(\cdot,\cdot)^{1/2}$. Therefore $X$ is a Hilbert space. Because $\Omega_0\subset\R^6$ is open, $L^2(\Omega_0, |\varphi'|^{-1}\dd x\dd v)$ is separable, so its closed subspaces $\Hs$ and $\Hodd$ are separable; the continuous injection $(f,F)\mapsto (f,\Dom f,F)$ embeds $X$ onto a closed subspace of the separable space $\Hodd\times\Hs\times\Hodd$, so $X$ is separable. By part (2) and norm equivalence, $\Dom(\Aodd)$ is dense in $(\Dom(\Dom)\cap\Hodd, a^{1/2})$, and on $\Dom(\Aodd)$ we have $a(f,f) = \|\Aodd^{1/2} f\|_{\Hs}^2$; since $\Dom(\Aodd)$ is a core for $\Aodd^{1/2}$ by (FA1), $\Dom(\Aodd^{1/2}) = \Dom(\Dom)\cap\Hodd$ with $a(f,g) = \langle\Aodd^{1/2}f,\Aodd^{1/2}g\rangle_{\Hs}$. Finally, $\Dom(\Aodd)$ is dense in $(\Dom(\Dom)\cap\Hodd, a^{1/2})$ and $\Dom(\Dom)\cap\Hodd \supset \Dom(\Aodd)$ is dense in $\Hodd$, so $\Dom(\mathcal{A})$ is dense in $X$. $\square$

---

### Lemma 4.4 (Skew-adjointness of $\mathcal{A}$, unitary group, and spectrum)
*The operator $\mathcal{A}(f,F) := (F, -\Aodd f)$ with domain $\Dom(\mathcal{A}) = \Dom(\Aodd)\times(\Dom(\Dom)\cap\Hodd)$ satisfies:*
1. *$\mathcal{A}^* = -\mathcal{A}$ on $X$, so $H_{\mathrm{sa}} := -i\mathcal{A}$ is self-adjoint on $X$ and $\mathcal{A}$ generates the unitary $C_0$-group $e^{t\mathcal{A}} = e^{it H_{\mathrm{sa}}}$ ($t\in\R$), which commutes with componentwise complex conjugation.*
2. *$\sigma_{\mathrm{p}}(H_{\mathrm{sa}}) = \emptyset$ if and only if $\sigma_{\mathrm{p}}(\Aodd)\cap]0,\infty[ = \emptyset$.*

*Proof.*
(1) $\Dom(\mathcal{A})$ is dense in $X$ by Lemma 4.3(4). For all $(f,F), (g,G)\in\Dom(\mathcal{A})$, Lemma 4.3(1) gives
$$
\langle\mathcal{A}(f,F),(g,G)\rangle_X = a(F,g) - \langle\Aodd f, G\rangle_{\Hs} = \langle F,\Aodd g\rangle_{\Hs} - a(f,G) = -\langle (f,F), \mathcal{A}(g,G)\rangle_X,
$$
so $\mathcal{A}\subset -\mathcal{A}^*$. Conversely, let $(f,F)\in\Dom(\mathcal{A}^*)$ with $\mathcal{A}^*(f,F) = (h,H)\in X$. Then for every $(g,G)\in\Dom(\mathcal{A})$,
$$
a(G,f) - \langle\Aodd g, F\rangle_{\Hs} = \langle\mathcal{A}(g,G),(f,F)\rangle_X = \langle (g,G),(h,H)\rangle_X = a(g,h) + \langle G, H\rangle_{\Hs}.
$$
Setting $G=0$ and using Lemma 4.3(1) yields $\langle\Aodd g, F+h\rangle_{\Hs} = 0$ for all $g\in\Dom(\Aodd)$. By (E3)--(E4), $\Aodd$ is self-adjoint with $\sigma(\Aodd)\subset[\lambda_1,\infty[$, $\lambda_1>0$, so $\mathrm{ran}(\Aodd)=\Hodd$; hence $F = -h \in \Dom(\Dom)\cap\Hodd$. Setting $g=0$ and restricting $G$ to $\Dom(\Aodd)\subset\Dom(\Dom)\cap\Hodd$ yields $\langle\Aodd G, f\rangle_{\Hs} = a(G,f) = \langle G, H\rangle_{\Hs}$ for all $G\in\Dom(\Aodd)$. Since $\Aodd$ is self-adjoint, this gives $f\in\Dom(\Aodd)$ and $\Aodd f = H$. Thus $(f,F)\in\Dom(\mathcal{A})$ and $\mathcal{A}^*(f,F) = (-F,\Aodd f) = -\mathcal{A}(f,F)$. Hence $\mathcal{A}^*=-\mathcal{A}$.

Therefore $H_{\mathrm{sa}} := -i\mathcal{A}$ satisfies $H_{\mathrm{sa}}^* = i\mathcal{A}^* = -i\mathcal{A} = H_{\mathrm{sa}}$, so by Stone's theorem (FA2), $e^{t\mathcal{A}} = e^{it H_{\mathrm{sa}}}$ is a unitary $C_0$-group on $X$. Componentwise complex conjugation $J(f,F):=(\overline{f},\overline{F})$ is an anti-unitary involution on $X$ satisfying $J\Dom(\mathcal{A}) = \Dom(\mathcal{A})$ and $J\mathcal{A}J = \mathcal{A}$ (as $\Dom$ and $B$ are real). Hence $t\mapsto J e^{t\mathcal{A}} J$ is a $C_0$-group on $X$ with generator $J\mathcal{A}J = \mathcal{A}$, so $J e^{t\mathcal{A}} J = e^{t\mathcal{A}}$ by uniqueness of the group generated by $\mathcal{A}$.

(2) Since $H_{\mathrm{sa}}$ is self-adjoint, any eigenvalue $\omega$ of $H_{\mathrm{sa}}$ is real. A non-zero vector $(f,F)\in\Dom(\mathcal{A})$ satisfies $H_{\mathrm{sa}}(f,F) = \omega(f,F)$ iff $\mathcal{A}(f,F) = i\omega(f,F)$, i.e. $F = i\omega f$ and $-\Aodd f = i\omega F = -\omega^2 f$. In that case $f\ne 0$ (otherwise $F=0$), so $\omega^2\in\sigma_{\mathrm{p}}(\Aodd)$. By (E4), $\sigma(\Aodd)\subset[\lambda_1,\infty[$ with $\lambda_1>0$, so $\sigma_{\mathrm{p}}(\Aodd)\subset]0,\infty[$, and in particular $\omega=0$ cannot occur. Conversely, if $\lambda\in\sigma_{\mathrm{p}}(\Aodd)\subset]0,\infty[$ with eigenfunction $f\in\Dom(\Aodd)\setminus\{0\}$, then $(f, i\sqrt{\lambda}\,f)\in\Dom(\mathcal{A})\setminus\{0\}$ is an eigenvector of $H_{\mathrm{sa}}$ with eigenvalue $\sqrt{\lambda}$. Hence $\sigma_{\mathrm{p}}(H_{\mathrm{sa}})=\emptyset \iff \sigma_{\mathrm{p}}(\Aodd)=\emptyset \iff \sigma_{\mathrm{p}}(\Aodd)\cap]0,\infty[=\emptyset$. $\square$

---

## 5. Proof of Theorem 1

### Lemma 5.1 (The compact field operator $K_B : X \to X$)
*Define $K_B : X \to X$ by*
$$
K_B(f,F) := \bigl(0,\ \iota(U'_{\Dom f}|_{]0,R[})\bigr).
$$
*Then $K_B : X \to X$ is well-defined, linear, and Hilbert--Schmidt (hence compact), with*
$$
\|K_B\|_{\mathrm{HS}(X)} \le \tilde c^{-1/2}\,\|n_0\|_\infty^{1/2}\,\sqrt{\frac{2\pi}{3}}\,R < \infty,
$$
*and for every $(f,F) \in X$,*
$$
\|K_B(f,F)\|_X^2 = \frac{1}{4\pi}\|\nabla U_{\Dom f}\|_{L^2(\R^3)}^2.
$$

*Proof.*
Factor $K_B = \iota_2 \circ S \circ \mathcal{R} \circ (\Dom\circ\Pi_1)$, where:
- $\Dom\circ\Pi_1 : X \to \Hs$, $(f,F)\mapsto \Dom f$, is bounded with operator norm $\le \tilde c^{-1/2}$ by Lemma 4.3(3);
- $\mathcal{R} : \Hs \to L^2_r(B_R)$, $h\mapsto \rho_h$, is bounded with operator norm $\le \|n_0\|_\infty^{1/2}$ by Lemma 4.1(1);
- $S : L^2_r(B_R) \to L^2(]0,R[,r^2\dd r)$, $\rho\mapsto U'_\rho|_{]0,R[}$, is Hilbert--Schmidt with $\|S\|_{\mathrm{HS}} = \sqrt{2\pi/3}\,R$ by Lemma 4.2(1);
- $\iota_2 : L^2(]0,R[,r^2\dd r) \to X$, $u\mapsto (0,\iota u)$, is a linear isometry into $X$ by Lemma 4.2(2) (since $\|(0,\iota u)\|_X = \|\iota u\|_{\Hs} = \|u\|_{L^2(]0,R[,r^2\dd r)}$).

Since Hilbert--Schmidt operators form a two-sided operator ideal with $\|ABC\|_{\mathrm{HS}} \le \|A\|_{\mathrm{op}}\|B\|_{\mathrm{HS}}\|C\|_{\mathrm{op}}$, $K_B$ is Hilbert--Schmidt (hence compact) on $X$ with the stated bound. The norm identity is immediate from Lemma 4.2(2). $\square$

---

### Lemma 5.2 (RAGE theorem for compact operators)
*Let $H_{\mathrm{sa}}$ be a self-adjoint operator on a complex Hilbert space $X$ with $\sigma_{\mathrm{p}}(H_{\mathrm{sa}}) = \emptyset$, and let $K : X \to Y$ be a compact linear operator into a complex Hilbert space $Y$. Then for every $\psi \in X$,*
$$
\lim_{T\to\infty}\frac{1}{T}\int_0^T \|K e^{it H_{\mathrm{sa}}}\psi\|_Y^2\dd t = 0, \qquad
\lim_{T\to\infty}\frac{1}{T}\int_{-T}^0 \|K e^{it H_{\mathrm{sa}}}\psi\|_Y^2\dd t = 0.
$$
*(In particular, for every $\phi\in X$, $\lim_{T\to\infty}\frac{1}{T}\int_0^T |\langle e^{it H_{\mathrm{sa}}}\psi,\phi\rangle_X|^2\dd t = 0$.)*

*Proof (self-contained from the Spectral Theorem (FA1); cf. Reed--Simon Vol. III, Theorem XI.115).*
First take $Y = \mathbb C$ and $K x = \langle x, \phi\rangle_X$ for a fixed $\phi\in X$. By the spectral theorem (FA1), there is a finite complex Borel measure $\mu = \mu_{\psi,\phi}$ on $\R$ with $|\mu|(\R)\le \|\psi\|_X\|\phi\|_X$ such that $\langle e^{it H_{\mathrm{sa}}}\psi, \phi\rangle_X = \int_{\R} e^{it\omega}\dd\mu(\omega)$ for all $t\in\R$. Since $\sigma_{\mathrm{p}}(H_{\mathrm{sa}}) = \emptyset$, the spectral projection $P_{H_{\mathrm{sa}}}(\{\omega\})$ vanishes for every $\omega\in\R$, so $\mu(\{\omega\}) = 0$ for every $\omega\in\R$. For every $T > 0$, Fubini's theorem gives
$$
\frac{1}{2T}\int_{-T}^T \bigl|\langle e^{it H_{\mathrm{sa}}}\psi, \phi\rangle_X\bigr|^2\dd t
= \int_{\R}\!\int_{\R} \frac{\sin\bigl(T(\omega-\omega')\bigr)}{T(\omega-\omega')}\,\dd\mu(\omega)\dd\overline{\mu}(\omega'),
$$
with the convention $\frac{\sin 0}{0} := 1$. The integrand is bounded in modulus by $1$ and converges pointwise as $T\to\infty$ to $\mathbf{1}_{\{\omega=\omega'\}}$. By dominated convergence (applied to the four positive-measure components of $\mu\otimes\overline{\mu}$) and Fubini's theorem,
$$
\lim_{T\to\infty}\frac{1}{2T}\int_{-T}^T \bigl|\langle e^{it H_{\mathrm{sa}}}\psi, \phi\rangle_X\bigr|^2\dd t
= \int_{\R}\!\int_{\R}\mathbf{1}_{\{\omega=\omega'\}}\dd\mu(\omega)\dd\overline{\mu}(\omega')
= \int_{\R}\mu(\{\omega'\})\dd\overline{\mu}(\omega') = 0.
$$
Since the integrand $|\langle e^{it H_{\mathrm{sa}}}\psi,\phi\rangle_X|^2$ is non-negative, both $\frac{1}{T}\int_0^T$ and $\frac{1}{T}\int_{-T}^0$ are bounded by $2\cdot\frac{1}{2T}\int_{-T}^T$ and hence converge to $0$.

For a general compact operator $K : X \to Y$ and any $\varepsilon > 0$, there exists a finite-rank operator $K_\varepsilon x = \sum_{j=1}^N \langle x, \phi_j\rangle_X\,y_j$ ($\phi_j\in X$, $y_j\in Y$) with $\|K - K_\varepsilon\|_{\mathrm{op}} < \varepsilon$. By unitarity of $e^{it H_{\mathrm{sa}}}$ and Cauchy--Schwarz,
$$
\|K e^{it H_{\mathrm{sa}}}\psi\|_Y^2
\le 2\|K_\varepsilon e^{it H_{\mathrm{sa}}}\psi\|_Y^2 + 2\varepsilon^2\|\psi\|_X^2
\le 2\Bigl(\sum_{j=1}^N\|y_j\|_Y^2\Bigr)\sum_{j=1}^N \bigl|\langle e^{it H_{\mathrm{sa}}}\psi,\phi_j\rangle_X\bigr|^2 + 2\varepsilon^2\|\psi\|_X^2.
$$
Averaging over $[0,T]$ (or $[-T,0]$) and letting $T\to\infty$ gives $\limsup_{T\to\infty}\frac{1}{T}\int_0^T\|K e^{it H_{\mathrm{sa}}}\psi\|_Y^2\dd t \le 2\varepsilon^2\|\psi\|_X^2$. Since $\varepsilon>0$ is arbitrary, the limit is $0$. $\square$

---

### Proof of Theorem 1
Part (1) is Lemma 4.3(4) and Lemma 4.4(1). For part (2), let $\psi_0 = (g_0, F_0)\in X$ and $\psi(t) = (g(t), F(t)) := e^{t\mathcal{A}}\psi_0 = e^{it H_{\mathrm{sa}}}\psi_0 \in C(\R; X)$. If $\psi_0\in\Dom(\mathcal{A})$, Stone's theorem (FA2) gives $\psi\in C^1(\R; X)$ with $\psi(t)\in\Dom(\mathcal{A})$ and $(\partial_t g, \partial_t F) = (F, -\Aodd g)$, so $g\in C^1(\R; \Dom(\Dom)\cap\Hodd)$, $\partial_t g = F\in C^1(\R;\Hodd)$, hence $g\in C^2(\R;\Hodd)$ with $\partial_t^2 g + \Aodd g = 0$, and $t\mapsto \Aodd g(t) = -\partial_t F(t)$ is continuous in $\Hodd$.

For any $\psi_0\in X$, the map $t\mapsto \Dom g(t)$ lies in $C(\R;\Hs)$, so by Lemma 4.1(1)--(2), $t\mapsto U_{\Dom g(t)}$ lies in $C(\R; H^1(\R^3))$ with $\supp(U_{\Dom g(t)})\subset\overline{B_R}$ for all $t\in\R$. By hypothesis $\sigma_{\mathrm{p}}(\Aodd)\cap]0,\infty[ = \emptyset$, so Lemma 4.4(2) gives $\sigma_{\mathrm{p}}(H_{\mathrm{sa}}) = \emptyset$. Applying Lemma 5.2 to $H_{\mathrm{sa}}$ and the compact operator $K_B : X \to X$ of Lemma 5.1 yields
$$
\lim_{T\to\infty}\frac{1}{T}\int_0^T \|\nabla U_{\Dom g(t)}\|_{L^2(\R^3)}^2\dd t
= 4\pi\lim_{T\to\infty}\frac{1}{T}\int_0^T \|K_B e^{it H_{\mathrm{sa}}}\psi_0\|_X^2\dd t = 0,
$$
and the identical limit holds on $[-T,0]$. Finally, by Lemma 4.1(2), $\|U_{\Dom g(t)}\|_{H^1(\R^3)}^2 \le (1 + R^2/6)\|\nabla U_{\Dom g(t)}\|_{L^2(\R^3)}^2$, which gives the $H^1(\R^3)$ time-averaged decay as well. $\square$

---

## 6. Proof of Theorem 2 (Full First-Order System and Kernel Treatment)

### Lemma 6.1 (Closed range of $\Dom$ and parity bijection)
*The range of $\Dom$ is closed and equals $\ker(\Dom)^\perp$. Moreover, $\Dom$ maps $\Dom(\Dom)\cap\Hodd$ bijectively onto $\Hs_{\mathrm{even}}\cap\ker(\Dom)^\perp$, and maps $\Dom(\Aodd) = \Dom(\Dom^2)\cap\Hodd$ bijectively onto $\Dom(\Dom)\cap\Hs_{\mathrm{even}}\cap\ker(\Dom)^\perp$.*

*Proof.*
This is `HRS22` Lemma 5.5; we include its six-line proof from (E5) to avoid any arXiv/published numbering ambiguity. Since $\Dom^* = -\Dom$, $\mathrm{im}(\Dom)\subset\ker(\Dom)^\perp$. Conversely, let $h\in\ker(\Dom)^\perp$. In action--angle coordinates $(\vartheta,E,L)\in[0,1[\times\Dom_0$ of (E5), $\ker(\Dom)$ consists of functions independent of $\vartheta$, so $\int_0^1 h(s,E,L)\dd s = 0$ for a.e. $(E,L)\in\Dom_0$. Define $g(\vartheta,E,L) := T(E,L)\int_0^\vartheta h(s,E,L)\dd s$. Then $g(0,E,L) = 0 = g(1,E,L)$ and $\partial_\vartheta g = T h$ weakly for a.e. $(E,L)$. By Cauchy--Schwarz and $T\le \sup_{\Dom_0}T < \infty$ from (E5), $\|g\|_{\Hs} \le (\sup_{\Dom_0}T)\|h\|_{\Hs} < \infty$ and $\iint T^{-1}|\varphi'|^{-1}|\partial_\vartheta g|^2 = \|h\|_{\Hs}^2 < \infty$. Hence $g\in\Dom(\Dom)$ with $\Dom g = T^{-1}\partial_\vartheta g = h$ by (E5).

Let $(R_v u)(x,v) := u(x,-v)$. Then $R_v$ is unitary on $\Hs$ and maps $C^1_{c,r}(\Omega_0)$ onto itself with $\Dom(R_v\xi) = -R_v(\Dom\xi)$, so $u\in\Dom(\Dom) \implies R_v u\in\Dom(\Dom)$ with $\Dom(R_v u) = -R_v(\Dom u)$, whence $u_\pm = \frac12(u\pm R_v u)\in\Dom(\Dom)$ with $\Dom(u_\pm) = (\Dom u)_\mp$. Thus if $w\in\Hs_{\mathrm{even}}\cap\ker(\Dom)^\perp$ and $g\in\Dom(\Dom)$ satisfies $\Dom g = w$, then $g_-\in\Dom(\Dom)\cap\Hodd$ satisfies $\Dom g_- = (\Dom g)_+ = w$. Injectivity of $\Dom|_{\Dom(\Dom)\cap\Hodd}$ holds because $\ker(\Dom)\subset\Hs_{\mathrm{even}}$ by (E2), so $\ker(\Dom)\cap\Hodd = \{0\}$. Finally, for $g\in\Dom(\Dom)\cap\Hodd$, we have $\Dom g\in\Dom(\Dom)$ iff $g\in\Dom(\Dom^2)\cap\Hodd = \Dom(\Aodd)$. $\square$

---

### Lemma 6.2 (Global well-posedness of the first-order system `(LVP)`)
*The gravitational coupling operator $(G_{\mathrm{grav}} f)(x,v) := |\varphi'(E)|\,w\,U'_f(|x|)$ is a bounded linear operator $\Hs\to\Hodd$ satisfying $G_{\mathrm{grav}} f = G_{\mathrm{grav}} f_+$ and*
$$
\|G_{\mathrm{grav}} f\|_{\Hs}^2 \le \frac{8\pi^2}{3}\,R^2\,\|\rho_0\|_\infty\,\|n_0\|_\infty\,\|f_+\|_{\Hs}^2 \qquad (f\in\Hs).
$$
*Consequently, $-\mathcal{L} := -\Dom - G_{\mathrm{grav}}$ on $\Dom(\Dom)$ generates a $C_0$-group $(e^{-t\mathcal{L}})_{t\in\R}$ on $\Hs$ preserving real-valued functions, and for every $f_{\mathrm{in}}\in\Dom(\Dom)$, $f(t) := e^{-t\mathcal{L}}f_{\mathrm{in}}$ is the unique classical solution of $(\mathrm{LVP})$ with $f(0)=f_{\mathrm{in}}$.*

*Proof.*
For $f = f_+ + f_- \in \Hs$, oddness of $f_-$ gives $\rho_{f_-} = 0$, hence $\rho_f = \rho_{f_+}$ and $U'_f = U'_{f_+}$. By Lemma 4.1(1) and Lemma 4.2(1), $\|U'_f\|_{L^2(]0,R[,r^2\dd r)}^2 \le \frac{2\pi}{3}R^2\|\rho_{f_+}\|_{L^2(B_R)}^2 \le \frac{2\pi}{3}R^2\|n_0\|_\infty\|f_+\|_{\Hs}^2$. Since $w = x\cdot v/|x|$ is odd in $v$, $G_{\mathrm{grav}} f$ is spherically symmetric and odd in $v$, and by (E1) ($\int_{\R^3}|\varphi'(E)|w^2\dd v = \rho_0(|x|)$),
$$
\|G_{\mathrm{grav}} f\|_{\Hs}^2 = \int_{B_R}\rho_0(|x|)\,|U'_f(|x|)|^2\dd x \le 4\pi\|\rho_0\|_\infty\|U'_f\|_{L^2(]0,R[,r^2\dd r)}^2 \le \frac{8\pi^2}{3}R^2\|\rho_0\|_\infty\|n_0\|_\infty\|f_+\|_{\Hs}^2.
$$
By (E2) and Stone's theorem (FA2), $-\Dom$ generates a unitary $C_0$-group on $\Hs$. Since $-G_{\mathrm{grav}}\in\mathcal{B}(\Hs)$, the Bounded Perturbation Theorem (FA3) implies that $-\mathcal{L} = -\Dom - G_{\mathrm{grav}}$ on $\Dom(\Dom)$ generates a $C_0$-group $(e^{-t\mathcal{L}})_{t\in\R}$ on $\Hs$. Because $\mathcal{L}$ commutes with complex conjugation, $e^{-t\mathcal{L}}$ preserves real-valued functions. For $f_{\mathrm{in}}\in\Dom(\Dom)$, $f(t)=e^{-t\mathcal{L}}f_{\mathrm{in}} \in C^1(\R;\Hs)$ with $f(t)\in\Dom(\Dom)$ solves $\partial_t f + \mathcal{L}f = 0$, whose even and odd parts are precisely $(\mathrm{LVP})$. If $\tilde f\in C^1(\R;\Hs)$ with $\tilde f(t)\in\Dom(\Dom)$ is any classical solution of $(\mathrm{LVP})$ with $\tilde f(0)=f_{\mathrm{in}}$, then for any fixed $t\in\R$, $s\mapsto e^{-(t-s)\mathcal{L}}\tilde f(s)$ is differentiable with derivative $e^{-(t-s)\mathcal{L}}(\mathcal{L}\tilde f(s)+\partial_s\tilde f(s))=0$, so $\tilde f(t) = e^{-t\mathcal{L}}f_{\mathrm{in}}$. $\square$

---

### Lemma 6.3 (Characterization of $\ker(\mathcal{L})$ and stationary fields)
*For each $c \in \ker(\Dom)$, put $g_{\mathrm{stat}}(c) := -\Aodd^{-1}(G_{\mathrm{grav}} c) \in \Dom(\Aodd)$ and $S_{\mathrm{stat}}(c) := c - \Dom g_{\mathrm{stat}}(c)$.*
1. *$S_{\mathrm{stat}}$ is a bounded linear isomorphism from $\ker(\Dom)$ onto $\ker(\mathcal{L}) \subset \Dom(\Dom)\cap\Hs_{\mathrm{even}}$, with inverse $P_{\ker(\Dom)}|_{\ker(\mathcal{L})}$.*
2. *$\ker(\mathcal{L}) = \{h \in \Dom(\Dom)\cap\Hs_{\mathrm{even}} : h + |\varphi'(E)|U_h \in \ker(\Dom)\}$.*
3. *For $c \in \ker(\Dom)$, $\nabla U_{S_{\mathrm{stat}}(c)} = 0$ in $L^2(\R^3;\mathbb C^3)$ if and only if $\rho_c = 0$ a.e. on $B_R$.*

*Proof.*
(1) By (E4), $0\in\rho(\Aodd)$ with $\|\Aodd^{-1}\|_{\mathcal{B}(\Hodd)} \le \lambda_1^{-1}$. Since $G_{\mathrm{grav}} c \in \Hodd$, $g_{\mathrm{stat}}(c)\in\Dom(\Aodd) = \Dom(\Dom^2)\cap\Hodd$ is well-defined, so $\Dom g_{\mathrm{stat}}(c) \in \Dom(\Dom)\cap\Hs_{\mathrm{even}}\cap\ker(\Dom)^\perp$ and $S_{\mathrm{stat}}(c) \in \Dom(\Dom)\cap\Hs_{\mathrm{even}}$. Using $\Dom c = 0$ and $G_{\mathrm{grav}}(\Dom g) = |\varphi'|w U'_{\Dom g} = B g$ from (E3),
$$
\mathcal{L}(S_{\mathrm{stat}}(c)) = -\Dom^2 g_{\mathrm{stat}}(c) + G_{\mathrm{grav}} c - B g_{\mathrm{stat}}(c) = \Aodd g_{\mathrm{stat}}(c) + G_{\mathrm{grav}} c = 0.
$$
Thus $S_{\mathrm{stat}}(c)\in\ker(\mathcal{L})$, and $P_{\ker(\Dom)} S_{\mathrm{stat}}(c) = c$ since $\Dom g_{\mathrm{stat}}(c)\in\ker(\Dom)^\perp$. Boundedness follows from Lemma 4.3(3) and Lemma 6.2:
$$
\|\Dom g_{\mathrm{stat}}(c)\|_{\Hs}^2 \le \tilde c^{-1}\langle \Aodd g_{\mathrm{stat}}(c), g_{\mathrm{stat}}(c)\rangle_{\Hs} = \tilde c^{-1}\langle -G_{\mathrm{grav}} c, \Aodd^{-1}(-G_{\mathrm{grav}} c)\rangle_{\Hs} \le \tilde c^{-1}\lambda_1^{-1}\|G_{\mathrm{grav}} c\|_{\Hs}^2 \le C\|c\|_{\Hs}^2,
$$
so $\|S_{\mathrm{stat}}(c)\|_{\Hs}^2 = \|c\|_{\Hs}^2 + \|\Dom g_{\mathrm{stat}}(c)\|_{\Hs}^2 \le (1+C)\|c\|_{\Hs}^2$.

Conversely, let $h = h_+ + h_- \in \ker(\mathcal{L}) \subset \Dom(\Dom)$. Splitting $\mathcal{L}h = 0$ into even and odd parts gives $\Dom h_- = 0$ and $\Dom h_+ + G_{\mathrm{grav}} h_+ = 0$. Since $\ker(\Dom)\cap\Hodd = \{0\}$, we have $h_- = 0$. Set $c := P_{\ker(\Dom)} h_+ \in \ker(\Dom)$; then $h_+ - c \in \Dom(\Dom)\cap\Hs_{\mathrm{even}}\cap\ker(\Dom)^\perp$, so by Lemma 6.1 there is a unique $g\in\Dom(\Aodd)$ with $h_+ - c = -\Dom g$. Then $0 = \mathcal{L}(c-\Dom g) = \Aodd g + G_{\mathrm{grav}} c$, whence $g = g_{\mathrm{stat}}(c)$ and $h = S_{\mathrm{stat}}(c)$.

(2) For any $h\in\Dom(\Dom)\cap\Hs_{\mathrm{even}}$, Lemma 4.1(1) shows $U_h\in C(\overline{B_R})$ (hence $|\varphi'(E)|U_h\in\Hs$) and $U_h\in W^{1,2}(B_R)$ with $\nabla U_h(x) = U'_h(|x|)x/|x|$. For any $\xi\in C^1_{c,r}(\Omega_0)$, integrating by parts in $(x,v)$ (using $\mathrm{div}_{(x,v)}(v, -\nabla U_0) = 0$) gives
$$
\iint_{\Omega_0}\frac{1}{|\varphi'(E)|}\bigl(|\varphi'(E)|U_h(x)\bigr)\Dom\xi\dd v\dd x
= \iint_{\Omega_0} U_h(x)(v\cdot\nabla_x\xi - \nabla U_0\cdot\nabla_v\xi)\dd v\dd x
= -\iint_{\Omega_0} w U'_h(|x|)\,\xi\dd v\dd x.
$$
Since $G_{\mathrm{grav}} h = |\varphi'(E)|w U'_h \in \Hs$, this means $|\varphi'(E)|U_h \in \Dom(\Dom)$ with $\Dom(|\varphi'(E)|U_h) = G_{\mathrm{grav}} h$. Hence $\mathcal{L}h = \Dom(h + |\varphi'(E)|U_h)$, so $\mathcal{L}h = 0 \iff h + |\varphi'(E)|U_h\in\ker(\Dom)$.

(3) If $\rho_c = 0$ a.e., then $U'_c = 0$, $G_{\mathrm{grav}} c = 0$, $g_{\mathrm{stat}}(c) = 0$, $S_{\mathrm{stat}}(c) = c$, and $\nabla U_{S_{\mathrm{stat}}(c)} = \nabla U_c = 0$. Conversely, if $\nabla U_{S_{\mathrm{stat}}(c)} = 0$, then $U'_{S_{\mathrm{stat}}(c)} = 0$ on $]0,\infty[$, so $G_{\mathrm{grav}}(S_{\mathrm{stat}}(c)) = 0$. Because $\mathcal{L}(S_{\mathrm{stat}}(c)) = 0$, this forces $\Dom(S_{\mathrm{stat}}(c)) = 0$, i.e. $S_{\mathrm{stat}}(c)\in\ker(\Dom)$. Since $S_{\mathrm{stat}}(c) = c - \Dom g_{\mathrm{stat}}(c)$ with $\Dom g_{\mathrm{stat}}(c)\in\ker(\Dom)^\perp$, we obtain $\Dom g_{\mathrm{stat}}(c) = 0$ and $S_{\mathrm{stat}}(c) = c$. Thus $U'_c = 0$ on $]0,\infty[$, so $M_c(r) = r^2 U'_c(r) = 0$ for all $r>0$, and differentiating $M_c(r) = \int_0^r 4\pi s^2\rho_c(s)\dd s$ gives $\rho_c = 0$ a.e. on $B_R$. $\square$

---

### Lemma 6.4 (Exact intertwining of $e^{-t\mathcal{L}}|_{\ker(\Dom)^\perp}$ with $e^{t\mathcal{A}}$)
*Define $\Pi_{\mathrm{stat}} := S_{\mathrm{stat}}\circ P_{\ker(\Dom)} : \Hs \to \ker(\mathcal{L})$, and define $\Phi : X \to \ker(\Dom)^\perp$ by $\Phi(g,F) := -\Dom g + F$.*
1. *$\Pi_{\mathrm{stat}}$ is a bounded projection onto $\ker(\mathcal{L})$ with $\ker(\Pi_{\mathrm{stat}}) = \ker(\Dom)^\perp$, giving the topological direct sum $\Hs = \ker(\mathcal{L}) \oplus \ker(\Dom)^\perp$.*
2. *$\Phi : X \to \ker(\Dom)^\perp$ is a bounded linear isomorphism satisfying*
   $$
   \tilde c\,\|\Phi(g,F)\|_{\Hs}^2 \le \|(g,F)\|_X^2 \le \|\Phi(g,F)\|_{\Hs}^2 \qquad \forall\,(g,F)\in X,
   $$
   *with $\Phi(\Dom(\mathcal{A})) = \Dom(\Dom)\cap\ker(\Dom)^\perp$ and $\Phi\circ\mathcal{A} = (-\mathcal{L})\circ\Phi$ on $\Dom(\mathcal{A})$.*
3. *For every $t\in\R$,*
   $$
   e^{-t\mathcal{L}} = \Pi_{\mathrm{stat}} + \Phi\, e^{t\mathcal{A}}\,\Phi^{-1}(I - \Pi_{\mathrm{stat}}).
   $$

*Proof.*
(1) Since $P_{\ker(\Dom)} S_{\mathrm{stat}}(c) = c$, we have $\Pi_{\mathrm{stat}}^2 = \Pi_{\mathrm{stat}}$, $\mathrm{ran}(\Pi_{\mathrm{stat}}) = \mathrm{ran}(S_{\mathrm{stat}}) = \ker(\mathcal{L})$, and $\ker(\Pi_{\mathrm{stat}}) = \ker(P_{\ker(\Dom)}) = \ker(\Dom)^\perp$ (since $S_{\mathrm{stat}}$ is injective).

(2) Since $\ker(\Dom)\subset\Hs_{\mathrm{even}}$, $\ker(\Dom)^\perp = (\Hs_{\mathrm{even}}\cap\ker(\Dom)^\perp)\oplus\Hodd$ orthogonally. By Lemma 6.1, $-\Dom$ maps $\Dom(\Dom)\cap\Hodd$ bijectively onto $\Hs_{\mathrm{even}}\cap\ker(\Dom)^\perp$, so $\Phi$ is bijective from $X$ onto $\ker(\Dom)^\perp$, and maps $\Dom(\mathcal{A}) = \Dom(\Aodd)\times(\Dom(\Dom)\cap\Hodd)$ bijectively onto $(\Dom(\Dom)\cap\Hs_{\mathrm{even}}\cap\ker(\Dom)^\perp)\oplus(\Dom(\Dom)\cap\Hodd) = \Dom(\Dom)\cap\ker(\Dom)^\perp$. By Lemma 4.3(3) and orthogonality of $\Hs_{\mathrm{even}}$ and $\Hodd$,
$$
\tilde c\bigl(\|\Dom g\|_{\Hs}^2 + \|F\|_{\Hs}^2\bigr) \le a(g,g) + \|F\|_{\Hs}^2 \le \|\Dom g\|_{\Hs}^2 + \|F\|_{\Hs}^2,
$$
which is precisely $\tilde c\,\|\Phi(g,F)\|_{\Hs}^2 \le \|(g,F)\|_X^2 \le \|\Phi(g,F)\|_{\Hs}^2$. For $(g,F)\in\Dom(\mathcal{A})$, using $G_{\mathrm{grav}}(F) = 0$ and $G_{\mathrm{grav}}(\Dom g) = Bg$ from (E3),
$$
-\mathcal{L}(\Phi(g,F)) = -\Dom(-\Dom g + F) - G_{\mathrm{grav}}(-\Dom g + F) = \Dom^2 g - \Dom F + Bg = -\Dom F - \Aodd g = \Phi(F, -\Aodd g) = \Phi(\mathcal{A}(g,F)).
$$

(3) Set $T(t) := \Pi_{\mathrm{stat}} + \Phi e^{t\mathcal{A}}\Phi^{-1}(I - \Pi_{\mathrm{stat}})$. By (1)--(2), $(T(t))_{t\in\R}$ is a $C_0$-group on $\Hs$. Its infinitesimal generator $G_T$ acts as $0 = -\mathcal{L}$ on $\ker(\mathcal{L}) \subset \Dom(\Dom)$ and as $\Phi\mathcal{A}\Phi^{-1} = -\mathcal{L}$ on $\Phi(\Dom(\mathcal{A})) = \Dom(\Dom)\cap\ker(\Dom)^\perp$. Since $\ker(\mathcal{L})\subset\Dom(\Dom)$, we have $\Dom(\Dom) = \ker(\mathcal{L})\oplus(\Dom(\Dom)\cap\ker(\Dom)^\perp)$, so $G_T = -\mathcal{L}$ with domain $\Dom(\Dom)$. By uniqueness of the $C_0$-group generated by $-\mathcal{L}$, $T(t) = e^{-t\mathcal{L}}$ for all $t\in\R$. $\square$

---

### Proof of Theorem 2
Part (1) is Lemma 6.2. For part (2), the characterization of $S_{\mathrm{stat}}$ and $\ker(\mathcal{L})$ is Lemma 6.3(1)--(2), and by Lemma 6.4(2)--(3), for every $f_{\mathrm{in}}\in\Hs$ with $f^{\mathrm{stat}} := \Pi_{\mathrm{stat}}f_{\mathrm{in}}$ and $(g_0, F_0) := \Phi^{-1}(f_{\mathrm{in}} - f^{\mathrm{stat}})\in X$, putting $(g(t), F(t)) := e^{t\mathcal{A}}(g_0, F_0)$ gives
$$
f(t) - f^{\mathrm{stat}} = \Phi(g(t), F(t)) = -\Dom g(t) + F(t),
$$
and by unitarity of $e^{t\mathcal{A}}$ on $X$ and Lemma 6.4(2),
$$
\|f(t) - f^{\mathrm{stat}}\|_{\Hs} \le \tilde c^{-1/2}\|(g(t), F(t))\|_X = \tilde c^{-1/2}\|(g_0, F_0)\|_X \le \tilde c^{-1/2}\|f_{\mathrm{in}} - f^{\mathrm{stat}}\|_{\Hs}.
$$

For part (3), since $F(t)\in\Hodd$ has $\rho_{F(t)} = 0$, we have $\rho_{f(t)-f^{\mathrm{stat}}} = -\rho_{\Dom g(t)}$ and therefore
$$
U_{f(t)} - U_{f^{\mathrm{stat}}} = -U_{\Dom g(t)}, \qquad \nabla U_{f(t)} - \nabla U_{f^{\mathrm{stat}}} = -\nabla U_{\Dom g(t)}.
$$
Theorem 1(2) immediately gives $U_{f(t)} - U_{f^{\mathrm{stat}}} \in C(\R; H^1(\R^3))$ with support in $\overline{B_R}$ and
$$
\lim_{T\to\infty}\frac{1}{T}\int_0^T \|\nabla U_{f(t)} - \nabla U_{f^{\mathrm{stat}}}\|_{L^2(\R^3)}^2\dd t = 0, \qquad
\lim_{T\to\infty}\frac{1}{T}\int_0^T \|U_{f(t)} - U_{f^{\mathrm{stat}}}\|_{H^1(\R^3)}^2\dd t = 0
$$
(and likewise on $[-T,0]$). By the triangle inequality in $L^2((0,T), T^{-1}\dd t; L^2(\R^3;\mathbb C^3))$,
$$
\left|\left(\frac{1}{T}\int_0^T\|\nabla U_{f(t)}\|_{L^2(\R^3)}^2\dd t\right)^{1/2} - \|\nabla U_{f^{\mathrm{stat}}}\|_{L^2(\R^3)}\right|
\le \left(\frac{1}{T}\int_0^T\|\nabla U_{f(t)} - \nabla U_{f^{\mathrm{stat}}}\|_{L^2(\R^3)}^2\dd t\right)^{1/2} \longrightarrow 0,
$$
so $\lim_{T\to\infty}\frac{1}{T}\int_0^T\|\nabla U_{f(t)}\|_{L^2(\R^3)}^2\dd t = \|\nabla U_{f^{\mathrm{stat}}}\|_{L^2(\R^3)}^2$. By Lemma 6.3(3) (noting $P_{\ker(\Dom)} f_{\mathrm{in}} = P_{\ker(\Dom)} f_{\mathrm{in},+}$ since $\ker(\Dom)\subset\Hs_{\mathrm{even}}$), this limit equals $0$ iff $\rho_{P_{\ker(\Dom)} f_{\mathrm{in},+}} = 0$ a.e. on $B_R$. For sharpness, take $c := |\varphi'(E)| \in \ker(\Dom)$: by Lemma 4.1(2),
$$
\int_{B_R}\rho_{S_{\mathrm{stat}}(c)}\dd x = \int_{B_R}\rho_c\dd x - \int_{B_R}\rho_{\Dom g_{\mathrm{stat}}(c)}\dd x = \int_{B_R} n_0\dd x > 0,
$$
so $\rho_c = n_0 \ne 0$ and $\|\nabla U_{S_{\mathrm{stat}}(c)}\|_{L^2(\R^3)} > 0$.

For part (4), let $f_{\mathrm{in}}\in\Dom(\Dom)$. By Lemma 6.2, $f\in C^1(\R;\Hs)$ solves $(\mathrm{LVP})$, and by Lemma 4.1(1) the map $h\mapsto\nabla U_h$ is bounded linear $\Hs\to L^2(\R^3;\mathbb C^3)$; hence $t\mapsto \nabla U_{f(t)}$ lies in $C^1(\R; L^2(\R^3;\mathbb C^3))$ with $\partial_t\nabla U_{f(t)} = \nabla U_{\partial_t f(t)} = \nabla U_{\partial_t f_+(t)} = -\nabla U_{\Dom f_-(t)}$. Moreover, $(g_0, F_0) = \Phi^{-1}(f_{\mathrm{in}} - f^{\mathrm{stat}}) \in \Dom(\mathcal{A})$ by Lemma 6.4(2), so $\psi_1 := \mathcal{A}(g_0, F_0) \in X$, and $\partial_t(g(t), F(t)) = (F(t), -\Aodd g(t)) = e^{t\mathcal{A}}\psi_1$. Since $f_-(t) = F(t)$, Theorem 1(2) applied to the initial state $\psi_1\in X$ yields
$$
\lim_{T\to\infty}\frac{1}{T}\int_0^T \|\nabla\partial_t U_{f(t)}\|_{L^2(\R^3)}^2\dd t
= \lim_{T\to\infty}\frac{1}{T}\int_0^T \|\nabla U_{\Dom F(t)}\|_{L^2(\R^3)}^2\dd t = 0.
$$

For part (5), let $\phi\in\Hs$ and $\psi\in L^2(B_R)$. By Lemma 6.4(2)--(3), $\langle f(t)-f^{\mathrm{stat}}, \phi\rangle_{\Hs} = \langle \Phi e^{it H_{\mathrm{sa}}}(g_0, F_0), \phi\rangle_{\Hs} = \langle e^{it H_{\mathrm{sa}}}(g_0, F_0), \Phi^*\phi\rangle_X$, where $\Phi^*\in\mathcal{B}(\Hs, X)$ is the adjoint of $\Phi : X \to \Hs$. Similarly, $\langle \rho_{f(t)}-\rho_{f^{\mathrm{stat}}}, \psi\rangle_{L^2(B_R)} = \langle e^{it H_{\mathrm{sa}}}(g_0, F_0), (\mathcal{R}\Phi)^*\psi\rangle_X$ since $\mathcal{R} : \Hs \to L^2(B_R)$ is bounded by Lemma 4.1(1). Applying the rank-one case of Lemma 5.2 yields both limits. $\square$

---

## 7. Scaling to All $\kappa > 0$, General Exponents, King Models, and Limitations

### 7.1 Proof of Corollary 3 (unitary scaling in $\kappa$)
Fix $0 < k < 7/2$ and $\kappa > 0$, and denote quantities at central value $1$ by a superscript $(1)$ and at central value $\kappa$ by a superscript $(\kappa)$ (or subscript $\kappa$). As in `paper/main.tex` §7.2 and Lemma 10.5 (`lem:gapscale`), put $c_\omega := \kappa^{k-1}$, $\bar b := \kappa^{1/2}$, and $\bar a := (c_\omega \kappa^{3/2})^{1/2} = \kappa^{(k+1/2)/2}$, so that $c_\omega\bar b^3 = \bar a^2$ and $(\bar a\bar b)^2 = \kappa^{k+3/2}$. The steady-state potentials satisfy $y_\kappa(r) = \kappa\,y_1(\bar a r)$ and $\nabla U_{0,\kappa}(x) = \kappa\bar a\,(\nabla U_{0,1})(\bar a x) = \bar b^2\bar a\,(\nabla U_{0,1})(\bar a x)$. Under $(x',v') := (\bar a x, \bar b^{-1} v)$, we have $E_{0,\kappa}-E_\kappa(x,v) = \kappa(E_{0,1}-E_1(x',v'))$, so $(x,v)\in\Omega_{0,\kappa}\iff (x',v')\in\Omega_{0,1}$ and $|\varphi'_\kappa(E_\kappa)| = c_\omega|\varphi'_1(E_1)|$.

Define $\mathcal{U}_\kappa : \Hs^{(1)} \to \Hs^{(\kappa)}$ by
$$
(\mathcal{U}_\kappa h)(x,v) := \gamma\,h(\bar a x, \bar b^{-1}v), \qquad \gamma := c_\omega^{1/2}\bar a^{3/2}\bar b^{-3/2}.
$$
Then $\mathcal{U}_\kappa$ preserves spherical symmetry and $v$-parity ($\mathcal{U}_\kappa(\Hodd^{(1)}) = \Hodd^{(\kappa)}$), and substituting $(x',v') = (\bar a x, \bar b^{-1}v)$ ($\dd x\dd v = \bar a^{-3}\bar b^3\dd x'\dd v'$) gives $\|\mathcal{U}_\kappa h\|_{\Hs^{(\kappa)}}^2 = (\gamma^2 c_\omega^{-1}\bar a^{-3}\bar b^3)\|h\|_{\Hs^{(1)}}^2 = \|h\|_{\Hs^{(1)}}^2$, so $\mathcal{U}_\kappa$ is unitary. For any $\xi\in C^1_{c,r}(\Omega_{0,1})$,
$$
\bigl(\Dom_\kappa(\mathcal{U}_\kappa\xi)\bigr)(x,v) = \gamma\bigl(v\cdot\bar a\nabla_{x'}\xi - \bar b^2\bar a\nabla U_{0,1}(x')\cdot\bar b^{-1}\nabla_{v'}\xi\bigr) = (\bar a\bar b)\bigl(\mathcal{U}_\kappa(\Dom_1\xi)\bigr)(x,v).
$$
Since $\mathcal{U}_\kappa$ is unitary and maps $C^1_{c,r}(\Omega_{0,1})$ onto $C^1_{c,r}(\Omega_{0,\kappa})$, the weak definition (E2) yields $\Dom(\Dom_\kappa) = \mathcal{U}_\kappa(\Dom(\Dom_1))$, $\Dom_\kappa = (\bar a\bar b)\,\mathcal{U}_\kappa\Dom_1\mathcal{U}_\kappa^{-1}$, and hence $-\Dom_\kappa^2 = (\bar a\bar b)^2\,\mathcal{U}_\kappa(-\Dom_1^2)\mathcal{U}_\kappa^{-1}$ on $\Dom(\Dom_\kappa^2) = \mathcal{U}_\kappa(\Dom(\Dom_1^2))$.

For the response operator $B$, using $(B_\kappa g)(x,v) = 4\pi|\varphi'_\kappa(E_\kappa)|(\hat x\cdot v)\int_{\R^3}(\hat x\cdot\tilde v)g(x,\tilde v)\dd\tilde v$ (from (E3) with $\dd v = \pi r^{-2}\dd w\dd L$) and substituting $\tilde v = \bar b\tilde v'$ ($\dd\tilde v = \bar b^3\dd\tilde v'$),
$$
\bigl(B_\kappa(\mathcal{U}_\kappa h)\bigr)(x,v) = 4\pi c_\omega\bar b^5\gamma\,|\varphi'_1(E_1)|\,(\hat x'\cdot v')\int_{\R^3}(\hat x'\cdot\tilde v')h(x',\tilde v')\dd\tilde v' = (c_\omega\bar b^5)\bigl(\mathcal{U}_\kappa(B_1 h)\bigr)(x,v).
$$
Because $c_\omega\bar b^5 = (c_\omega\bar b^3)\bar b^2 = \bar a^2\bar b^2 = (\bar a\bar b)^2 = \kappa^{k+3/2}$, combining $-\Dom_\kappa^2$ and $-B_\kappa$ gives
$$
A^{(\kappa)} = \kappa^{k+3/2}\,\mathcal{U}_\kappa A^{(1)}\mathcal{U}_\kappa^{-1}, \qquad
\Aodd^{(\kappa)} = \kappa^{k+3/2}\,\mathcal{U}_\kappa \Aodd^{(1)}\mathcal{U}_\kappa^{-1}.
$$
Hence $\sigma_{\mathrm{p}}(\Aodd^{(\kappa)}) = \kappa^{k+3/2}\,\sigma_{\mathrm{p}}(\Aodd^{(1)})$, so $\sigma_{\mathrm{p}}(\Aodd^{(1)})\cap]0,\infty[=\emptyset \iff \sigma_{\mathrm{p}}(\Aodd^{(\kappa)})\cap]0,\infty[=\emptyset$ for every $\kappa > 0$. This proves Corollary 3. $\square$

### 7.2 Range of exponents $k \in ]0, 7/2[$ and King models
- **Step 3 alone (Theorems 1 and 2)** requires only (E1)--(E5), which hold for **every isotropic polytrope with $0 < k < 7/2$ and every $\kappa > 0$**, as well as **every isotropic King model $f_0 = (e^{E_0-E}-1)_+$ with $\kappa > 0$** (for King models, $n_0(r) = 4\pi W_{0,0}(y(r))$ is bounded by `paper/main.tex` Lemma 8.1 (`lem:Wmom`), and `HRS22` (2.3) includes King models verbatim; note King models are *not* scale-invariant in $\kappa$, so $\sigma_{\mathrm{p}}(\Aodd)=\emptyset$ would have to be checked per $\kappa$).
- **Interaction with Steps 1 and 2 across $k \in ]0,7/2[$:**
  - For $0 < k \le 11/10$, `paper/main.tex` Theorems 1.1--1.2 prove that $\Aodd$ *possesses* an eigenvalue in $]0,\Sigma[$, so the hypothesis $\sigma_{\mathrm{p}}(\Aodd)\cap]0,\infty[=\emptyset$ is false there (oscillation, not damping).
  - For $k \in [1, 7/2[$, $|\varphi'(E)| = k(E_0-E)_+^{k-1}$ is bounded on $\Omega_0$, which is used in Step 2's energy identity (`paper/main.tex` Lemma 11.1(e)), while Step 1's corner integrability (`paper/main.tex` Lemma 10.3 (`lem:gapcorner`)) uses $k > 1$. Numerically (`paper/main.tex` §13), eigenvalues in the gap disappear above $k\approx 1.24$.
  - At $k = 3/2$ (for all $\kappa > 0$ by Corollary 3), the companion unified manuscript `paper_full/main.tex` combines Step 1, Step 2, and Track B to exclude $\sigma_{\mathrm{p}}(\Aodd^{(1)})\cap]0,\infty[$, making Theorems 1 and 2 unconditional for $k = 3/2$.

### 7.3 Candid summary of subtleties, edge cases, and limitations
1. **Conditional on Step 2 ($\sigma_{\mathrm{p}}(\Aodd) = \emptyset$).** As standalone analysis, Theorems 1 and 2 assume $\sigma_{\mathrm{p}}(\Aodd)\cap]0,\infty[=\emptyset$ (established for $k = 3/2$ in `paper_full/main.tex` Theorem 1.3).
2. **Cesàro (time-averaged) decay, not pointwise-in-time decay or quantitative rate.** RAGE yields $\frac{1}{T}\int_0^T \|\nabla U_{f(t)}-\nabla U_{f^{\mathrm{stat}}}\|_{L^2}^2\dd t \to 0$ (which implies convergence to $0$ along a measurable set of times of asymptotic density $1$), without a decay rate and without excluding sparse temporal excursions. Obtaining pointwise decay $\|\nabla U_{f(t)}-\nabla U_{f^{\mathrm{stat}}}\|_{L^2}\to 0$ via the Riemann--Lebesgue lemma would require excluding **singular continuous spectrum** $\sigma_{\mathrm{sc}}(\Aodd)$ (e.g. via a limiting absorption principle / Mourre estimate), which is not addressed by either Step 2 or Step 3.
3. **Necessity of subtracting the stationary component $f^{\mathrm{stat}}$.** For the full first-order system `(LVP)`, $\|\nabla U_{f(t)}\|_{L^2}^2$ does **not** decay to $0$ for general initial data $f_{\mathrm{in}}\in\Hs$ (because $\ker(\mathcal{L})\cong\ker(\Dom)$ contains non-trivial stationary linearised Jeans equilibria with non-zero gravitational field, such as $S_{\mathrm{stat}}(|\varphi'(E)|)$). Decay to $0$ holds iff $\rho_{P_{\ker(\Dom)}f_{\mathrm{in},+}} = 0$ a.e. (e.g. $f_{\mathrm{in},+}\perp\ker(\Dom)$), whereas the time derivative $\|\nabla\partial_t U_{f(t)}\|_{L^2}^2$ decays unconditionally for all $f_{\mathrm{in}}\in\Dom(\Dom)$.
4. **Total mass and $L^2(\R^3)$ decay of $U_{f(t)}$.** If $\int_{B_R}\rho_{f_{\mathrm{in}}}\dd x \ne 0$, then $U_{f(t)}(r) = -M_{f_{\mathrm{in}}}/r$ for $r\ge R$ does not even belong to $L^2(\R^3)$; only the dynamical difference $U_{f(t)} - U_{f^{\mathrm{stat}}} = -U_{\Dom g(t)}$ has zero total mass, compact support in $\overline{B_R}$, and $H^1(\R^3)$ RAGE decay.
5. **Phase-space norm conservation.** $\|f(t) - f^{\mathrm{stat}}\|_{\Hs}$ does **not** decay in norm (by Lemma 6.4(2) and unitarity of $e^{t\mathcal{A}}$, $\tilde c^{1/2}\|f_{\mathrm{in}}-f^{\mathrm{stat}}\|_{\Hs} \le \|f(t)-f^{\mathrm{stat}}\|_{\Hs} \le \tilde c^{-1/2}\|f_{\mathrm{in}}-f^{\mathrm{stat}}\|_{\Hs}$); damping occurs at the macroscopic level ($\nabla U_{f(t)}$, $U_{f(t)}$ strongly in $L^2$ / $H^1$, and $f(t)$, $\rho_{f(t)}$ weakly in Cesàro mean) via phase mixing.
6. **Scope.** All statements concern the *linearised* system under *spherically symmetric* perturbations.
