# Linear Gravitational Landau Damping for the Isotropic $k = 3/2$ Polytrope

Analytic and computer-assisted study of radial linear gravitational Landau damping for the purely self-gravitating isotropic Lane--Emden polytrope $f_0(E) = (E_0 - E)_+^{3/2}$ ($\kappa > 0$) **without an external central point mass**.

---

## Where to Start Reading

| Document | Length | What it is |
| :--- | :---: | :--- |
| **[Reader's Guide & Proof Walkthrough](READERS_GUIDE.pdf)** ([Markdown](READERS_GUIDE.md)) | 2 pp. | 5-minute mathematical overview, the 6 core equations of Paper 2, and the exact Black-Box Interface between Papers 1 and 2. |
| **[Paper 2 — Pure AC Spectrum, Pointwise Decay & $\langle t\rangle^{-1/2}$ Rate](paper_rung3/main.pdf)** | 21 pp. | **Start here.** Purely analytic PDE proof (zero code required) under two explicit mathematical hypotheses **(H1)**–**(H2)**. |
| **[Paper 1 — Oscillations, Period Monotonicity & Spectral Exclusion](paper_full/main.pdf)** | 127 pp. | Companion computer-assisted monograph verifying **(H1)**–**(H2)** at $k = 3/2$, plus gap oscillations for $0 < k \le 11/10$ and shallow King models. Modular reading map below. |

---

## Main Mathematical Results

1. **Purely Analytic Limiting Absorption Principle & Pointwise Decay (Paper 2, Theorems A & B):**
   Conditional on strict radial period monotonicity **(H1)** and the subtracted Birman--Schwinger form bound **(H2)** below, we prove via fixed-pericentre coarea in the squared outer turning radius $b = r_+^2$:
   - a global trace-class $C^{0,1/2}$ limiting absorption principle for $M_z = C(A_0 - z)^{-1}C^*$ through every harmonic threshold $n^2\Sigma$ and $n^2\Lambda_*$;
   - pure absolute continuity of the odd Antonov operator, $\sigma(A) = \sigma_{\mathrm{ac}}(A) = [\Sigma, \infty)$;
   - pointwise-in-time decay $\|\nabla U_{f(t)} - \nabla U_{f_s}\|_{L^2(\mathbb R^3)} + \|U_{f(t)} - U_{f_s}\|_{H^1(\mathbb R^3)} \to 0$ as $|t| \to \infty$ for every radial energy datum $f_{\mathrm{in}} \in \mathcal H$ after subtracting its stationary projection $f_s = \Pi_{\mathrm{stat}} f_{\mathrm{in}}$;
   - quantitative decay $\langle t \rangle^{-1/2}$ on a dense orbital Fourier space $\mathcal X$, proved sharp for uniform estimates in $\|\cdot\|_{\mathcal X}$ via Kato trace-class scattering.

2. **Computer-Assisted Verification of (H1)–(H2) at $k = 3/2$ & Gap Oscillations (Paper 1):**
   - **Strict period monotonicity (H1):** $\sup_{\overline{\mathcal D_0}} T = T(E_0,0)$ with $C^1$ corner, $\partial_E T > 0$, and $\partial_L T < 0$ (doubly certified via two independent interval-arithmetic routes).
   - **Spectral exclusion & Birman--Schwinger bound (H2):** $\tilde q_\lambda^+(v) \le c(\lambda)\|v\|_{F_1}^2$ with $c(\lambda) < 1$ on $(0, \infty)$ (yielding $\sigma_{\mathrm{p}}(A) \cap (0,\infty) = \emptyset$ and RAGE time-averaged decay across 1,034 exact-rational tiled cells).
   - **Oscillating modes:** Existence of principal-gap eigenvalues for isotropic polytropes $0 < k \le 11/10$ and shallow King models $0 < \kappa \le 1$.

---

## Black-Box Interface (Paper 1 $\to$ Paper 2)

A PDE reader can verify all of Paper 2 completely independently of any code by taking these two mathematical properties as black-box inputs:

| Hypothesis | Exact Mathematical Statement | Where Certified in Paper 1 |
| :--- | :--- | :--- |
| **(H1)** | $T(E,L)$ attains its unique maximum $T_0 = T(E_0,0)$ on $\overline{\mathcal D_0}$, satisfies $T_E > 0$ and $T_L < 0$ in $\mathcal D_0$, admits a one-sided $C^1$ extension at $(E_0,0)$ with $T_E(E_0,0) > 0$, $T_L(E_0,0) < 0$, and $\sigma(A) = [\Sigma, \infty)$. | Theorems 1.3–1.4 (§9, dual certificates `period/` & `cert5/`) |
| **(H2)** | For every $\lambda \ge \Sigma$ there exist admissible cutoffs $\chi_n$ such that $\tilde q_\lambda^+(v) \le c(\lambda)\|v\|_{F_1}^2$ with $c(\lambda) < 1$ for all real $v \in F_1$ (with $c(\Sigma) \le 0.8509$). | Sections 10–16 & Appendix C (`1,034` tiled cells on $(0,\infty)$) |

### Modular Reading Guide for Paper 1 (127 pp.)

Paper 1 decouples into four independent modules:
- **Gap eigenvalues (polytropes $k \le 11/10$ & King $\kappa \le 1$):** Sections 2–8.
- **Period monotonicity ($\partial_E T > 0$, $\partial_L T < 0$):** Section 9.
- **Gap & embedded-spectrum exclusion at $k = 3/2$:** Sections 10–16 + Appendix C (summarized by regime in Paper 2, Proposition 2.1).
- **Conditional RAGE decay & trace functional:** Sections 17 & 19 (`damping/rage/RAGE.md`).

---

## Reproducing & Checking the Certificates

Requires Python 3.10+ (`numpy==2.2.6`, `python-flint==0.9.0`).

```bash
git clone https://github.com/mfflanag1/gravitational-landau-damping-polytrope.git
cd gravitational-landau-damping-polytrope
python3 -m venv .venv && source .venv/bin/activate
pip install -e .
python3 scripts/fetch_artifacts.py
python3 -I paper_full/scripts/verify_all_0_inf.py
```

`verify_all_0_inf.py` checks all 7 SHA-256 manifests (`1,307` entries), exact-`Fraction` Collatz--Wielandt replays on all 42 stored Phase 2 / `$4\Sigma$` operator matrices, both archived orbit-box caches, and strict exact-rational tiling across all 1,034 cells on $(0,\infty)$. (It checks consistency and matrix replays on the frozen records rather than re-running every cell generator from scratch; generator programs are listed in `paper_full/main.tex` §18.)

---

## Status, Transparency & License

- **Peer-review & AI disclosure:** Both manuscripts are unrefereed preprints. AI tools assisted in drafting, certificate engineering, and automated audits. See [`AUDIT_LOG.md`](AUDIT_LOG.md) for the complete review history and [`KNOWN_ISSUES.md`](KNOWN_ISSUES.md) for documented verifier scope limits.
- **Releases:** [`v1.2.0`](https://github.com/mfflanag1/gravitational-landau-damping-polytrope/releases/tag/v1.2.0) (PDFs) · [`v1.0.0`](https://github.com/mfflanag1/gravitational-landau-damping-polytrope/releases/tag/v1.0.0) (unchanged binary certificate tarballs).
- **License:** Code (`*.py`, `*.sh`) under MIT; manuscripts and certificate data under CC-BY-4.0 ([`LICENSE`](LICENSE)).
