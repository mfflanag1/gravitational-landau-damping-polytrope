# Lemma NC (Tightened v2): Near-Circular Strip Bound and Diagonal-Partner Guard ($k = 3/2$, $n = 1$)

**Scope.** This document gives a complete, self-contained proof of the tightened near-circular strip bound (Lemma NC v2) and the diagonal-partner $Q$-lower-bound fix (`REVIEW-BATCH4` Should-Fix S2), implemented in `damping/embedded_cert/mid/nc_strip.py` against the reviewed Step-1 `v4` modules (`damping/cert/{ivl,arbprep,qeval,kernel}.py`).

---

## 1. Setting and Box Constants

Let $B = [a_0, a_1] \times [b_0, b_{1e}]$ be any strip box (possibly diagonal, $b_0 \le a_1$, or non-diagonal, $b_0 > a_1$), and let $\eta \in ]e_0, e_1]$ be a subcell with $t_1 = T_0/\sqrt{1+\eta} \in [t_{1,\min}, t_{1,\max}]$ and $\lambda \ge \lambda_{\mathrm{lo}}$. Suppose $\chi_{\mathrm{lo}}(B) = 1$ (checked unconditionally by the program), so $d := d_1 = s_1(\cdot; p) - s_1(\cdot; p')$ on lines meeting $\Gamma_1(\lambda)$, with $w(s)\,ds := dr/r^2 = ds/(2s^{3/2})$.

Let $\mathrm{ov}(B)$ be the set of $\Gamma_1$-boxes ($T_{\mathrm{lo}} \le t_{1,\max}$ and $T_{\mathrm{up}} \ge t_{1,\min}$) whose $L$-interval $[L_{\mathrm{lo}}, L_{\mathrm{hi}}]$ intersects $[L_{\mathrm{lo}}(B), L_{\mathrm{hi}}(B)]$.

Fix a line $L$ of $B$ that meets $\Gamma_1(\lambda)$ at partner $p' = (E', L) \in \Gamma_1(\lambda)$, with squared turning points $a' < b'$ and width $W' := b' - a' > 0$. Any orbit $p = (E, L) \in B$ with $T(p) < t_1$ satisfies $E = E' - x$ for $x > 0$ (since $\partial_E T > 0$ on $D_0$ by Lemma dT(ii) and Prop. mono2). Along the line $L$, for $y \in [0, x]$ let $p_y = (E' - y, L)$ have squared turning points $a_y < b_y$ and width $W(y) := b_y - a_y$. Because $h_{p'}(s) = h_{p_y}(s) + 2ys > h_{p_y}(s)$ for $s > 0$ and $h_{p_y}$ decreases pointwise as $y$ increases:
$$a' \le a_y \le a < b \le b_y \le b', \qquad W := b - a \le W(y) \le W'.$$

Define the box/partner constants (all rigorously computed with outward rounding):
- $a_* := \min\!\big(a_0(B),\; \min_{P \in \mathrm{ov}(B)} a_0(P)\big) > 0$, so $a_* \le a' \le a_y$. Put $w_* := 1/(2a_*^{3/2}) \ge w(s)$ on $[a', b']$.
- $a_{\mathrm{lo}, B} := a_0(B) \ge a_* > 0$, so $a \ge a_{\mathrm{lo}, B}$. Put $w_B := 1/(2a_{\mathrm{lo}, B}^{3/2}) \ge w(s)$ on $[a, b]$.
- $a_{\mathrm{eff}} := \min\!\big(a_1(B),\; b_{1e}(B)\big)$. Since every orbit $(a, b) \in B$ satisfies $a < b \le b_{1e}(B)$ and $a \le a_1(B)$, we have $a_y \le a \le a_{\mathrm{eff}}$ for all $y \in [0, x]$.
- $b^* := \max\!\big(b_{1e}(B),\; \max_{P \in \mathrm{ov}(B)} b_{1e}(P)\big)$, so $a_{\mathrm{eff}} \le b^*$ and $b_y \le b' \le b^*$ for all $y \in [0, x]$.
- $W^* := \max_{P \in \mathrm{ov}(B)} (b_{1e}(P) - a_0(P))_{\mathrm{hi}} > 0$, so $W' \le W^*$.
- $W_{\min} := \max\!\big(0,\; (b_0(B) - a_1(B))_{\mathrm{lo}},\; \min_{P \in \mathrm{ov}(B)} (b_0(P) - a_1(P))_{\mathrm{lo}}\big) \ge 0$. Since $W' > W \ge b_0(B) - a_1(B)$ and $p' \in P$ for some $P \in \mathrm{ov}(B)$, we have $W_{\min} \le W' \le W^*$.
- $Q_* := q_{n,\mathrm{lo}}[c_q]$ at the first grid node $c_q$ with $t_{c_q}^{\mathrm{lo}} \ge b^*$. Since $q$ is non-increasing and $Q_{a,b}(\sigma) = \mathbb{E}_\sigma[q(a + (b-a)\tau)] \ge q(b) \ge q(b^*) \ge Q_*$, both $Q_{a,b}(\sigma) \ge Q_*$ and $Q_{a',b'}(\sigma) \ge Q_*$ for all $\sigma \in [0, 1]$.
- $M_1 := \mu_{c_m}$ at the last node $c_m \ge 1$ with $t_{c_m}^{\mathrm{hi}} \le a_*$ (the chord-slope table of `PENDING5` §1), so $|q'| \le M_1$ on $[a_*, \infty[$.
- $T_{\mathrm{lo}} \le T(p)$, $t_{1,\min} \le t_1$, $\Delta := t_1 - T \le \Delta_{\max} := t_{1,\max} - T_{\mathrm{lo}}$, $L_B := 1/(2t_{1,\min}\sqrt{Q_*})$, $a_\Delta := 1/(2T_{\mathrm{lo}} t_{1,\min}\sqrt{Q_*})$.
- $c_E > 0$: the Lemma CE / CE-d lower bound of $\partial_E T$ on the $c_E$ region, so $t_1 - T \ge c_E x$ and $x \le x_{\max} := \Delta_{\max}/c_E$.
- Let $S_{ab}$ be any explicit upper bound $S_{ab} \ge 2(a_{\mathrm{eff}} + b^*)$, and put $C_0 := S_{ab}/Q_*$ and $\rho_\delta := 2b^*/S_{ab} \in ]0, 1]$.

---

## 2. Lemma NC (Tightened v2)

Fix any parameter $\nu_1 \in ]0, 1/8]$ such that $\delta_1 := \rho_\delta \nu_1 \le 1/16$, and any splitting weight $\eta_{\mathrm{cs}} > 0$. Define
$$x_1(W') := \frac{\nu_1(1 - \nu_1)}{C_0} W'^2 = \frac{\nu_1(1 - \nu_1) Q_*}{S_{ab}} W'^2, \qquad \delta(x) := \delta_1 \frac{x}{x_1(W')} = \frac{2 b^* x}{(1 - \nu_1) Q_* W'^2}.$$

**(a) Width and shift.** For every $x \in ]0, x_1(W')]$:
$$W(x) \ge (1 - \nu_1) W', \qquad \frac{\max(\alpha, \beta)}{W'} \le \delta(x) \le \delta_1 \le \frac{1}{16}.$$

**(b) Pointwise decomposition for $0 < x \le x_1(W')$.** On $[a, b]$, $|d(s)| \le 2\pi(|A_E(s)| + |B(s)| + |A_\Delta(s)|)$ with
$$\|A_E(x)\|_{L^2([a,b],w)}^2 \le \frac{\pi^2 - 4}{2} w_B W' \left(\frac{M_1 W'}{4 T_{\mathrm{lo}} Q_*^{3/2}}\right)^2 \delta(x)^2, \qquad \|A_\Delta\|_{L^2([a,b],w)}^2 \le \frac{\pi^2 - 4}{2} w_B W' a_\Delta^2 \Delta^2,$$
$$\|B(x)\|_{L^2([a,b],w)}^2 \le w_B W' L_B^2 \left[\left(\frac{88}{7} + \frac{8}{3}\ln\frac{1}{\delta(x)}\right)\delta(x)^2 + \frac{128}{7}\delta(x)^3\right],$$
and on the shells $[a', a) \cup (b, b']$,
$$\|d\|_{L^2([a',a)\cup(b,b'],w)}^2 \le \frac{64}{3}\pi^2 L_B^2 w_* W' \delta(x)^2.$$

**(c) Exact crude bound ($n = 1$).** For every $x > 0$:
$$\|d\|_{L^2(dr/r^2)}^2 \le \frac{1}{\sqrt{a'}} - \frac{1}{\sqrt{b'}} \le \Phi(W') := \frac{1}{\sqrt{a_*}} - \frac{1}{\sqrt{a_* + W'}} \le \min\!\big(w_* W',\; \Phi(W^*)\big).$$

**(d) Per-line integral.** Let $\ell_B$ bound the $E$-extent of $B$ on the line, and let $\varphi'_{\mathrm{hi}}$, $\kappa_B$ be the Lemma S constants ($|\varphi'| \le \varphi'_{\mathrm{hi}}$, $c_1^+ \le \kappa_B/(t_1 - T)$). Then
$$\int_{B \cap L} |\varphi'| c_1^+ \|d\|^2\,dE \le \varphi'_{\mathrm{hi}} \kappa_B \left[\frac{4\pi^2(1+\eta_{\mathrm{cs}})\big(\sqrt{I_A(W')} + \sqrt{I_B(W')}\big)^2 + I_{\mathrm{sh}}(W') + J_{\mathrm{cr}}(W')}{c_E} + G_\Delta(W') \Delta_{\max} \ell_B\right],$$
where
- $I_A(W') := \dfrac{\pi^2 - 4}{4} w_B W' \left(\dfrac{M_1 W'}{4 T_{\mathrm{lo}} Q_*^{3/2}}\right)^2 \delta_1^2$,
- $I_B(W') := w_B W' L_B^2 \left[\left(\dfrac{146}{21} + \dfrac{4}{3}\ln\dfrac{1}{\delta_1}\right)\delta_1^2 + \dfrac{128}{21}\delta_1^3\right]$,
- $I_{\mathrm{sh}}(W') := \dfrac{32}{3}\pi^2 L_B^2 w_* W' \delta_1^2$,
- $G_\Delta(W') := 2\pi^2(1 + 1/\eta_{\mathrm{cs}})(\pi^2 - 4) w_B W' a_\Delta^2$,
- $J_{\mathrm{cr}}(W') := \Phi(W') \min\!\left(\log^+\!\dfrac{x_{\max}}{x_1(W')},\; \log\!\left(1 + \dfrac{\ell_B}{x_1(W')}\right)\right)$.

**(e) Uniform over $W' \in [W_{\min}, W^*] \cap ]0, \infty[$.** Put $K := C_0 x_{\max}/(\nu_1(1-\nu_1))$, $K_\ell := C_0 \ell_B/(\nu_1(1-\nu_1))$, and let $W_c \ge \Phi(W^*)/w_*$. Let $u_0 \in ]3.92155, 3.92156[$ be the unique positive root of $\log(1+u) = 2u/(1+u)$ and $c_h := \log(1+u_0)/\sqrt{u_0} = 2\sqrt{u_0}/(1+u_0) < 0.80475$. Define:
- $\hat g_1(W_c, K) := W_c \log^+(K/W_c^2)$ if $e^2 W_c^2 \le K$, and $2\sqrt{K}/e$ otherwise;
- $\hat g_2(W_c, K_\ell) := W_c \log(1 + K_\ell/W_c^2)$ if $u_0 W_c^2 \le K_\ell$, and $c_h \sqrt{K_\ell}$ otherwise;
- $\hat J_{\mathrm{cr}} := \min\big(w_* \hat g_1(W_c, K),\; w_* \hat g_2(W_c, K_\ell),\; J_{\min}\big)$, where $J_{\min} := \Phi(W^*) \log^+\!\big(\min(K/W_{\min}^2,\; 1 + K_\ell/W_{\min}^2)\big)$ if $W_{\min} > 0$, and $+\infty$ if $W_{\min} = 0$.

Then for every line $L$ of $B$ meeting $\Gamma_1(\lambda)$:
$$\int_{B \cap L} |\varphi'| c_1^+ \|d\|^2\,dE \le b_{\mathrm{NC}}(B; \nu_1, \eta_{\mathrm{cs}}) := \varphi'_{\mathrm{hi}} \kappa_B \left[\frac{4\pi^2(1+\eta_{\mathrm{cs}})\big(\sqrt{I_A(W^*)} + \sqrt{I_B(W^*)}\big)^2 + I_{\mathrm{sh}}(W^*) + \hat J_{\mathrm{cr}}}{c_E} + G_\Delta(W^*) \Delta_{\max} \ell_B\right].$$
Taking the minimum of $b_{\mathrm{NC}}(B; \nu_1, \eta_{\mathrm{cs}})$ over any finite set of admissible pairs $(\nu_1, \eta_{\mathrm{cs}})$ remains a rigorous upper bound.

---

### Proof

**(a)** For $y \in [0, x_1(W')]$, Step 1 of Lemma H1 applied to $p_y$ and $p'$ gives
$$\alpha_y = \frac{2 y a_y}{(b' - a_y) Q_{a',b'}(\sigma'(a_y))} \le \frac{2 y a_{\mathrm{eff}}}{W(y) Q_*}, \qquad \beta_y = \frac{2 y b_y}{(b_y - a') Q_{a',b'}(\sigma'(b_y))} \le \frac{2 y b^*}{W(y) Q_*},$$
since $b' - a_y = W(y) + \beta_y \ge W(y)$, $b_y - a' = W(y) + \alpha_y \ge W(y)$, $a_y \le a_{\mathrm{eff}}$, $b_y \le b^*$, and $Q_{a',b'} \ge Q_*$. Adding yields
$$W' - W(y) = \alpha_y + \beta_y \le \frac{2(a_{\mathrm{eff}} + b^*) y}{W(y) Q_*} \le \frac{C_0 y}{W(y)},$$
hence $W(y)^2 - W' W(y) + C_0 y \ge 0$. Because $4 C_0 y \le 4 C_0 x_1(W') = 4\nu_1(1-\nu_1)W'^2 < W'^2$ (as $\nu_1 \le 1/8 < 1/2$), the quadratic $W^2 - W' W + C_0 y$ is strictly negative on $]W_-(y), W_+(y)[$, where $W_-(y) < W'/2 < (1-\nu_1)W' \le W_+(y) = \frac12(W' + \sqrt{W'^2 - 4C_0 y})$. Put $Y := \{y \in [0, x_1(W')] : W(y') \ge W'/2 \text{ for all } y' \le y\}$. Then $0 \in Y$ (since $W(0) = W'$), $Y$ is closed in $[0, x_1(W')]$ (turning points are continuous in $E$ while $W > 0$), and for every $y \in Y$ the quadratic inequality forces $W(y) \ge W_+(y) \ge (1-\nu_1)W' > W'/2$, so $Y$ is relatively open. By connectedness $Y = [0, x_1(W')]$, so $W(x) \ge (1-\nu_1)W'$ and
$$\max(\alpha, \beta) \le \frac{2 x \max(a_{\mathrm{eff}}, b^*)}{(1-\nu_1) W' Q_*} = \frac{2 b^* x}{(1-\nu_1) W' Q_*} = \delta(x) W'.$$

**(b)** On $[a, b]$, $d = \sin(2\pi\Theta(\varphi)) - \sin(2\pi\Theta'(\varphi'))$, so $|d| \le 2\pi(|A_E| + |B| + |A_\Delta|)$ as in Lemma H1.
1. *Shape terms $A_E, A_\Delta$.* With $x(\tau) = a + (b-a)\tau$ and $x'(\tau) = a' + (b'-a')\tau$,
   $$x(\tau) - x'(\tau) = \alpha(1-\tau) - \beta\tau \in [-\beta, \alpha], \qquad |x(\tau) - x'(\tau)| \le \max(\alpha, \beta) \le \delta(x) W'.$$
   Since $x(\tau), x'(\tau) \ge a' \ge a_*$, $|q(x(\tau)) - q(x'(\tau))| \le M_1 \delta(x) W'$, so $|Q(\sigma) - Q'(\sigma)| \le M_1 \delta(x) W'$ and $|Q^{-1/2} - Q'^{-1/2}| \le \frac12 Q_*^{-3/2} M_1 \delta(x) W'$. Integrating $\frac12 \int_0^\varphi$ gives $|t(\varphi) - t'(\varphi)| \le \varphi M_1 \delta(x) W'/(4Q_*^{3/2})$ and $t'(\varphi) \le \varphi/(2\sqrt{Q_*})$, so $|A_E| \le \varphi a_E(x)$ and $|A_\Delta| \le \varphi a_\Delta \Delta$ with $a_E(x) = M_1 W' \delta(x)/(4 T_{\mathrm{lo}} Q_*^{3/2})$.
   Using $w(s) \le w_B$ on $[a, b]$, $ds = W\,du \le W'\,du$, and the exact integral ($u = \sin^2(\varphi/2)$, $du = \frac12\sin\varphi\,d\varphi$):
   $$\int_0^1 \varphi(u)^2\,du = \frac12 \int_0^\pi \varphi^2\sin\varphi\,d\varphi = \frac12\big[-\varphi^2\cos\varphi + 2\varphi\sin\varphi + 2\cos\varphi\big]_0^\pi = \frac{\pi^2 - 4}{2},$$
   we obtain the stated bounds on $\|A_E\|^2$ and $\|A_\Delta\|^2$.

2. *Reparametrisation term $B$.* $|B| \le L_B|\varphi(u) - \varphi(u')|$, where
   $$u - u' = \frac{u\beta - (1-u)\alpha}{W'} \in \left[-\frac{\alpha}{W'},\; \frac{\beta}{W'}\right] \implies |u - u'| \le \delta := \delta(x) \le \frac{1}{16}.$$
   Let $g(v) = 2\arcsin\sqrt{v}$, so $g'(v) = (v(1-v))^{-1/2}$. Split $u \in [0, 1]$ into three intervals:
   - *$u \in [0, \frac14 - \delta]$:* Since $s \ge a > a'$, $0 \le u' \le u + \delta \le \frac14$. On $[0, \frac14]$, $1-v \ge \frac34$, so $g'(v) \le \frac{2}{\sqrt{3}} v^{-1/2}$ and $|\varphi(u) - \varphi(u')| \le \frac{4}{\sqrt{3}}|\sqrt{u} - \sqrt{u'}|$, giving $B^2 \le \frac{16}{3} L_B^2 (\sqrt{u} - \sqrt{u'})^2$.
     - For $u = \delta t \in [0, \delta]$ ($t \in [0, 1]$): $\max_{|y-u|\le\delta,\, y\ge 0}(\sqrt{y}-\sqrt{u})^2 = \delta\max(t, h(t)^2)$ with $h(t) = \sqrt{t+1}-\sqrt{t}$. Since $h$ is convex with $h(0)=1$ and $h(1)=\sqrt{2}-1 < \frac12$, $h(t) \le 1 - t/2$. On $[0, \frac12]$, $\max(t, (1-t/2)^2) = (1-t/2)^2$ (integral $\frac{37}{96}$); on $[\frac12, 1]$, $\max(t, (1-t/2)^2) \le \max(t, \frac{9}{16})$ (integral $\frac{1}{16}\cdot\frac{9}{16} + \frac12(1 - \frac{81}{256}) = \frac{193}{512}$). Sum: $\frac{1171}{1536}\delta^2$.
     - For $u \in [\delta, \frac14]$: by concavity of $\sqrt{\cdot}$, $\max_{|y-u|\le\delta}|\sqrt{y}-\sqrt{u}| = \sqrt{u}-\sqrt{u-\delta}$. With $u = \delta t$ ($t \in [1, T]$, $T = 1/(4\delta) \ge 4$) and $s = \sqrt{t}+\sqrt{t-1} \in [1, S]$ ($S = \sqrt{T}+\sqrt{T-1}$), $t = \frac14(s+s^{-1})^2$ and $dt = \frac12(s - s^{-3})\,ds$, so
       $$\int_\delta^{1/4}(\sqrt{u}-\sqrt{u-\delta})^2\,du = \delta^2\int_1^S \frac{1}{s^2}\cdot\frac12\left(s - \frac{1}{s^3}\right)ds = \delta^2\left[\frac12\ln S - \frac18\left(1 - \frac{1}{S^4}\right)\right].$$
       Since $S < 2\sqrt{T} = \delta^{-1/2}$ and $T \ge 4 \implies S \ge 2+\sqrt{3} > 3.73 \implies \frac18(1 - S^{-4}) > 0.1243$, adding the $[0, \delta]$ piece gives
       $$\int_0^{1/4-\delta}(\sqrt{u}-\sqrt{u'})^2\,du \le \delta^2\left(\frac{1171}{1536} - 0.1243 + \frac14\ln\frac{1}{\delta}\right) < \delta^2\left(\frac34 + \frac14\ln\frac{1}{\delta}\right),$$
       and multiplying by $\frac{16}{3}L_B^2$ gives $\frac43 L_B^2 \delta^2(3 + \ln(1/\delta))$.
   - *$u \in [\frac34 + \delta, 1]$:* Symmetric under $v \mapsto 1-v$ (since $s \le b < b' \implies u' \le 1$ and $u' \ge u-\delta \ge \frac34$), giving the same bound $\frac43 L_B^2\delta^2(3 + \ln(1/\delta))$.
   - *$u \in [\frac14-\delta, \frac34+\delta]$:* Since $\delta \le \frac{1}{16}$, every $v$ between $u$ and $u'$ lies in $[\frac14-2\delta, \frac34+2\delta] \subseteq [\frac18, \frac78]$, where $v(1-v) \ge \frac{7}{64}$ and $g'(v)^2 \le \frac{64}{7}$. Integrating over length $\frac12 + 2\delta$ gives $\frac{64}{7}L_B^2\delta^2(\frac12 + 2\delta) = (\frac{32}{7}\delta^2 + \frac{128}{7}\delta^3)L_B^2$.
   Adding the three pieces ($2\cdot 4 + \frac{32}{7} = \frac{88}{7}$) and multiplying by $w_B W'$ yields the $B$-bound.

3. *Shells.* On $[a', a)$, $u' = (s-a')/W' \le \alpha/W' \le \delta < \frac14$, so $\varphi' = g(u') \le \frac{4}{\sqrt{3}}\sqrt{u'}$ and $(\varphi')^2 \le \frac{16}{3}\frac{s-a'}{W'}$. With $|d| \le 2\pi L_B \varphi'$ and $w(s) \le w_*$:
   $$\int_{a'}^a d^2 w(s)\,ds \le \frac{64}{3}\pi^2 L_B^2 w_* \frac{1}{W'}\int_{a'}^a (s-a')\,ds = \frac{32}{3}\pi^2 L_B^2 w_* \frac{\alpha^2}{W'}.$$
   Symmetrically on $(b, b']$, $\int_b^{b'} d^2 w(s)\,ds \le \frac{32}{3}\pi^2 L_B^2 w_* \frac{\beta^2}{W'}$. Using $\alpha^2 + \beta^2 \le 2\delta^2 W'^2$ gives $\frac{64}{3}\pi^2 L_B^2 w_* W' \delta^2$.

**(c)** For mode $n = 1$, $\theta(s; p) \in [0, \frac12]$ on $[a, b]$, so $s_1(s; p) = \sin(2\pi\theta(s; p)) \in [0, 1]$ on $[a, b]$ and $0$ outside. Likewise $s_1(s; p') \in [0, 1]$ on $[a', b']$. Therefore $|d(s)| = |s_1(s; p) - s_1(s; p')| \le 1$ on $[a', b']$ and $0$ outside, so
$$\|d\|^2 \le \int_{a'}^{b'} \frac{ds}{2s^{3/2}} = \frac{1}{\sqrt{a'}} - \frac{1}{\sqrt{b'}} \le \frac{1}{\sqrt{a_*}} - \frac{1}{\sqrt{a_* + W'}} = \Phi(W'),$$
because $a' \mapsto a'^{-1/2} - (a' + W')^{-1/2}$ is strictly decreasing (derivative $-\frac12(a'^{-3/2} - (a'+W')^{-3/2}) < 0$) and $a' \ge a_*$. Concavity of $\Phi$ ($\Phi''(W) = -\frac34(a_*+W)^{-5/2} < 0$) with $\Phi(0) = 0$, $\Phi'(0) = w_*$ gives $\Phi(W') \le \min(w_* W', \Phi(W^*))$ for $W' \in ]0, W^*]$.

**(d)** Let $I := \{x = E' - E : (E, L) \in B,\; T(E, L) < t_1\} \subseteq ]0, x_{\max}]$, so $|I| \le \ell_B$, and split $I_1 = I \cap ]0, x_1]$, $I_2 = I \cap ]x_1, x_{\max}]$.
- On $I_1$: on $[a, b]$, the $L^2$-triangle inequality and $(u+v)^2 \le (1+\eta_{\mathrm{cs}})u^2 + (1+1/\eta_{\mathrm{cs}})v^2$ give
  $$\|d\|_{L^2([a,b],w)}^2 \le 4\pi^2(1+\eta_{\mathrm{cs}})\big(\|A_E(x)\| + \|B(x)\|\big)^2 + 4\pi^2(1+1/\eta_{\mathrm{cs}})\|A_\Delta\|^2.$$
  Using $c_1^+ \le \kappa_B/(c_E x)$ on the first term and the shells, and $c_1^+ \Delta^2 \le \kappa_B \Delta_{\max}$ on the $A_\Delta$ term, Minkowski's inequality in $L^2(I_1, dx/x)$ yields
  $$\int_{I_1} \frac{(\|A_E(x)\| + \|B(x)\|)^2}{x}\,dx \le \left(\sqrt{\int_0^{x_1}\frac{\|A_E(x)\|^2}{x}\,dx} + \sqrt{\int_0^{x_1}\frac{\|B(x)\|^2}{x}\,dx}\right)^2.$$
  Since $\delta(x) = \delta_1 x / x_1$, the elementary integrals
  $$\int_0^{x_1}\frac{\delta(x)^2}{x}\,dx = \frac12\delta_1^2, \qquad \int_0^{x_1}\frac{\delta(x)^2\ln(1/\delta(x))}{x}\,dx = \frac12\delta_1^2\left(\frac12 + \ln\frac{1}{\delta_1}\right), \qquad \int_0^{x_1}\frac{\delta(x)^3}{x}\,dx = \frac13\delta_1^3$$
  produce $I_A(W')$, $I_B(W')$ (with $\frac{44}{7} + \frac23 = \frac{146}{21}$), and $I_{\mathrm{sh}}(W')$. Integrating the $A_\Delta$ term over $I_1$ (measure $\le \ell_B$) gives $G_\Delta(W') \Delta_{\max} \ell_B$.
- On $I_2$: by (c) and $c_1^+ \le \kappa_B/(c_E x)$, $\int_{I_2} c_1^+ \|d\|^2\,dx \le \frac{\kappa_B}{c_E}\Phi(W')\int_{I_2} \frac{dx}{x}$. Since $1/x$ is positive and decreasing on $]x_1, \infty[$ and $I_2 \subseteq ]x_1, x_{\max}]$ has $|I_2| \le \ell_B$, the rearrangement inequality gives $\int_{I_2} \frac{dx}{x} \le \int_{x_1}^{\min(x_{\max}, x_1 + \ell_B)} \frac{dx}{x} = \min(\log^+(x_{\max}/x_1), \log(1 + \ell_B/x_1))$.

**(e)** At fixed $\nu_1, \eta_{\mathrm{cs}}$, $I_A(W')$, $I_B(W')$, $I_{\mathrm{sh}}(W')$, and $G_\Delta(W')$ are all increasing in $W' \le W^*$, so each is bounded by its value at $W^*$. For $J_{\mathrm{cr}}(W')$:
- *First bound ($w_* \hat g_1$):* By choice of $W_c \ge \Phi(W^*)/w_*$, $\Phi(W^*) \le w_* W_c$. For $W' \in ]0, W_c]$, $\Phi(W')\log^+(K/W'^2) \le w_* W'\log^+(K/W'^2) \le w_* \hat g_1(W_c, K)$ (since $W \mapsto W\log^+(K/W^2)$ increases on $]0, \sqrt{K}/e]$ to its global maximum $2\sqrt{K}/e$). For $W' \ge W_c$, $\Phi(W') \le \Phi(W^*) \le w_* W_c$ and $\log^+(K/W'^2) \le \log^+(K/W_c^2)$, so $\Phi(W')\log^+(K/W'^2) \le w_* W_c\log^+(K/W_c^2) \le w_* \hat g_1(W_c, K)$.
- *Second bound ($w_* \hat g_2$):* Let $h(W) := W\log(1 + K_\ell/W^2)$. Then $h'(W) = f(u) := \log(1+u) - 2u/(1+u)$ with $u = K_\ell/W^2$. Since $f(0) = 0$, $f'(u) = (u-1)/(1+u)^2$ is negative on $]0, 1[$ and positive on $]1, \infty[$, $f$ has a unique positive root $u_0 \in ]3.92155, 3.92156[$. Hence $h$ increases on $]0, \sqrt{K_\ell/u_0}]$ to its unique global maximum $h(\sqrt{K_\ell/u_0}) = \frac{\log(1+u_0)}{\sqrt{u_0}}\sqrt{K_\ell} = \frac{2\sqrt{u_0}}{1+u_0}\sqrt{K_\ell} = c_h\sqrt{K_\ell}$. The exact same split at $W_c$ gives $\Phi(W')\log(1 + K_\ell/W'^2) \le w_* \hat g_2(W_c, K_\ell)$ for all $W' \in ]0, W^*]$.
- *Third bound ($J_{\min}$):* If $W_{\min} > 0$, then for every $W' \in [W_{\min}, W^*]$, $\Phi(W') \le \Phi(W^*)$ and both $\log^+(K/W'^2)$ and $\log(1 + K_\ell/W'^2)$ are non-increasing in $W'$, giving $J_{\mathrm{cr}}(W') \le J_{\min}$. $\blacksquare$

---

## 3. Diagonal-Partner Guard (`REVIEW-BATCH4` Should-Fix S2)

In `v6/strip_cert.py` (`Qm`, `Q1`) and `v6/band_cert4.py` (`Qcell`), `qe.Q(ia1[ov], ib1e[ov], sig, False)` was called directly on partner boxes $P \in \mathrm{ov}(B)$ without checking `ib1e[P] > ia1[P]`. Once $\lambda$ approaches $1.21\Sigma$, diagonal boxes with `ib1e <= ia1` enter the $\Gamma_1$-set (`gam`), violating `qe.Q`'s precondition `ib > ia`.

**Fix (`Q_lo_safe`).** For any box index $j$ and $\sigma \in [0, 1]$:
- If $\mathrm{ib1e}[j] > \mathrm{ia1}[j]$: call `qe.Q(ia1[j], ib1e[j], sig, False)` (rigorous lower bound on $Q_{a',b'}(\sigma)$ for $(a', b') \in P_j$, already intersected with `qn_lo[ib1e[j]]`).
- If $\mathrm{ib1e}[j] \le \mathrm{ia1}[j]$: return `qn_lo[ib1e[j]]` directly without calling `qe.Q`. Because every orbit $(a', b') \in P_j$ has $b' \le t_{\mathrm{ib1e}[j]}$ and $q$ is non-increasing, $Q_{a',b'}(\sigma) = \mathbb{E}_\sigma[q(a' + (b'-a')\tau)] \ge q(b') \ge q(t_{\mathrm{ib1e}[j]}) \ge q_{n,\mathrm{lo}}[\mathrm{ib1e}[j]]$. This is the exact same circular-orbit lower bound already used and reviewed in `qeval.QE.terms`.

Furthermore, on every non-diagonal strip box $B$, Lemma NC v2 is evaluated alongside Lemmas H1-s, H0′, and the $\Delta_{\min}$ alternative, taking their minimum; on diagonal strip boxes (and non-diagonal boxes with degenerate H0 data), Lemma NC v2 and the $\Delta_{\min}$ alternative are used.

---

## 4. Directed Rounding & Hygiene Notes

- **Zero double roundings:** Every arithmetic operation inside `up(...)`/`dn(...)` contains at most one inexact binary operation (verified by `scan_rn_ops.py` and `scan_rn_undirected.py`).
- **Zero $2^{-40}$ allowances:** All sums and prefix sums use directed pairwise trees (`sum_dir`) and Hillis–Steele scans (`cumsum_dir`).
- **Monotonicity of $I_B$ in $\delta_1$:** Because $f(\delta) := (\frac{146}{21} + \frac43\ln\frac{1}{\delta})\delta^2 + \frac{128}{21}\delta^3$ has $f'(\delta) = (\frac{264}{21} + \frac83\ln\frac{1}{\delta})\delta + \frac{128}{7}\delta^2 > 0$ on $]0, 1]$, replacing $\delta(x_1)$ by an upward-rounded float $\delta_1^{\mathrm{hi}} \le \frac{1}{16}$ and evaluating $f(\delta_1^{\mathrm{hi}})$ with upward-rounded operations (including $\ln(1/\delta_1^{\mathrm{hi}}) \le \mathrm{log1p\_up}(\mathrm{up}(1/\delta_1^{\mathrm{hi}}))$) yields a rigorous upper bound on $f(\delta(x_1))$.
- **Explicit constants:** $e \in [2.718281828, 2.718281829]$, $u_0 \le 3.92156$, $c_h \le 0.80475$, $\eta_{\mathrm{cs}} = 1/20$, $\nu_1 \in \{\frac18, \frac1{12}, \frac1{16}, \frac1{24}, \frac1{32}, \frac1{48}, \frac1{64}, \frac1{96}, \frac1{128}, \frac1{256}\}$.
- **Step-1 pin:** `damping/embedded_cert/mid/` pins and asserts the exact SHA-256 hashes of the reviewed Track A `v4` modules (`damping/cert/{ivl,arbprep,qeval,kernel}.py`), which include the exact per-cell `qeval` pad and BLAS-free `matvec_up` Collatz–Wielandt bound.
