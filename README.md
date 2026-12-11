# Linear Gravitational Landau Damping for the Isotropic $k = 3/2$ Polytrope

Analytic and computer-assisted study of radial linear gravitational Landau damping for the purely self-gravitating isotropic Lane--Emden polytrope $f_0(E) = (E_0 - E)_+^{3/2}$ ($\kappa > 0$) **without an external central point mass**.

---

## Where to Start Reading

| Document | Length | What it is |
| :--- | :---: | :--- |
| **[Reader's Guide & Proof Walkthrough](READERS_GUIDE.pdf)** ([Markdown](READERS_GUIDE.md)) | 2 pp. | 5-minute mathematical overview, the six proof steps of Paper 2, and the exact Black-Box Interface between Papers 1 and 2. |
| **[Paper 2 — Pure AC Spectrum, Pointwise Decay & $\langle t\rangle^{-1/2}$ Rate](paper_rung3/main.pdf)** | 21 pp. | **Start here.** Purely analytic PDE proof (zero code required) under two explicit mathematical hypotheses **(A1)**–**(A2)**. *Version note:* this in-tree PDF is a revision made after `v1.2.0` (rewritten abstract and §1, reworded definition of admissible cutoffs in §2 and Proposition 2.1; no change to the mathematics). The `v1.2.0` release asset [`rung3_pointwise_decay.pdf`](https://github.com/mfflanag1/gravitational-landau-damping-polytrope/releases/download/v1.2.0/rung3_pointwise_decay.pdf) is the 20-page version. |
| **[Paper 1 — Oscillations, Period Monotonicity & Spectral Exclusion](paper_full/main.pdf)** | 127 pp. | Companion computer-assisted monograph verifying **(A1)**–**(A2)** at $k = 3/2$, plus gap oscillations for $0 < k \le 11/10$ and shallow King models. Modular reading map below. |

---

## Main Mathematical Results

1. **Purely Analytic Limiting Absorption Principle & Pointwise Decay (Paper 2, Theorems A & B):**
   Conditional on strict radial period monotonicity **(A1)** and the subtracted Birman--Schwinger form bound **(A2)** below, we prove via fixed-pericentre coarea in the squared outer turning radius $b = r_+^2$:
   - a global trace-class $C^{0,1/2}$ limiting absorption principle for $M_z = C(A_0 - z)^{-1}C^*$ through every harmonic threshold $n^2\Sigma$ and $n^2\Lambda_*$;
   - pure absolute continuity of the odd Antonov operator, $\sigma(A) = \sigma_{\mathrm{ac}}(A) = [\Sigma, \infty)$;
   - pointwise-in-time decay $\|\nabla U_{f(t)} - \nabla U_{f_s}\|_{L^2(\mathbb R^3)} + \|U_{f(t)} - U_{f_s}\|_{H^1(\mathbb R^3)} \to 0$ as $|t| \to \infty$ for every radial energy datum $f_{\mathrm{in}} \in \mathcal H$ after subtracting its stationary projection $f_s = \Pi_{\mathrm{stat}} f_{\mathrm{in}}$;
   - quantitative decay $\langle t \rangle^{-1/2}$ on a dense orbital Fourier space $\mathcal X$, proved sharp for uniform estimates in $\|\cdot\|_{\mathcal X}$ via Kato trace-class scattering.

2. **Computer-Assisted Verification of (A1)–(A2) at $k = 3/2$ & Gap Oscillations (Paper 1):**
   - **Period function (A1):** $\sup_{\overline{\mathcal D_0}} T = T(E_0,0)$ with a one-sided $C^1$ corner (Theorem 1.4(a),(c); Propositions 9.3 and 9.5, each with a single implementation, see Paper 1, Remark 1.10), and strict radial period monotonicity $\partial_E T > 0$, $\partial_L T < 0$ (Theorem 1.4(b)). Only the monotonicity is doubly certified: via both the direct cover (`period/cert/colab_n64000/`, 285,854 boxes, 0 failed; Proposition 9.7) and the independent `cert5/` route (26,870 leaves, 0 failed; Proposition 9.8). Provenance caveats are in [`KNOWN_ISSUES.md`](KNOWN_ISSUES.md) §3.
   - **Spectral exclusion & Birman--Schwinger bound (A2):** $\tilde q_\lambda^+(v) \le c(\lambda)\|v\|_{F_1}^2$ with $c(\lambda) < 1$ on $(0, \infty)$ (yielding $\sigma_{\mathrm{p}}(A) \cap (0,\infty) = \emptyset$ and RAGE time-averaged decay across 1,034 exact-rational tiled cells).
   - **Oscillating modes:** Existence of principal-gap eigenvalues for isotropic polytropes $0 < k \le 11/10$ and shallow King models $0 < \kappa \le 1$.

---

## Black-Box Interface (Paper 1 $\to$ Paper 2)

A PDE reader can verify all of Paper 2 completely independently of any code by taking these two mathematical properties as black-box inputs. (The labels (A1)–(A2) are those of Paper 2; Paper 1's Remark 1.10 uses (H1)–(H6) for different items.)

| Hypothesis | Exact Mathematical Statement | Where Certified in Paper 1 |
| :--- | :--- | :--- |
| **(A1)** | $T(E,L)$ attains its unique maximum $T_0 = T(E_0,0)$ on $\overline{\mathcal D_0}$, satisfies $T_E > 0$ and $T_L < 0$ in $\mathcal D_0$, admits a one-sided $C^1$ extension at $(E_0,0)$ with $T_E(E_0,0) > 0$, $T_L(E_0,0) < 0$, and $\sigma(A) = [\Sigma, \infty)$. | Period function: Theorem 1.4, proved in §9 (supremum and corner: Propositions 9.3 and 9.5, single implementation; monotonicity: Propositions 9.7 and 9.8, two certificates `period/` & `cert5/`). Spectrum $\sigma(A) = [\Sigma, \infty)$: Theorem 1.3, proved in §§10–16. |
| **(A2)** | For every $\lambda \ge \Sigma$ there exist admissible cutoffs $\chi_n$ such that $\tilde q_\lambda^+(v) \le c(\lambda)\lVert v\rVert_{F_1}^2$ with $c(\lambda) < 1$ for all real $v \in F_1$ (with $c(\Sigma) \le 0.8509$). | Sections 10–16 & Appendices A–C (`1,034` tiled cells on $(0,\infty)$) |

### Modular Reading Guide for Paper 1 (127 pp.)

Paper 1 has four modules. They are not independent: Section 9 feeds Sections 10–16, and through Theorem 1.3 the assembly of Theorem 1.1 in Section 17 (Paper 1, Remark 1.10).
- **Gap eigenvalues (polytropes $k \le 11/10$ & King $\kappa \le 1$):** Sections 2–8.
- **Period function ($\sup T$, $C^1$ corner, $\partial_E T > 0$, $\partial_L T < 0$):** Section 9 (Theorem 1.4).
- **Gap & embedded-spectrum exclusion at $k = 3/2$:** Sections 10–16 + Appendices A–C (summarized by regime in Paper 2, Proposition 2.1). Theorems 1.3, 1.8 and 1.9 rest on Theorem 1.4(a), including the corner constants of Proposition 9.3; Theorems 1.3 and 1.9 also rest on Theorem 1.4(b).
- **Conditional RAGE decay & trace functional:** Sections 17 & 19 (`damping/rage/RAGE.md`). Theorem 1.5 uses no Section 9 input; Theorem 1.1, completed in Section 17, inherits the Section 9 dependence through Theorem 1.3.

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

`verify_all_0_inf.py` checks all 7 SHA-256 manifests (`1,307` entries), exact-`Fraction` Collatz--Wielandt replays on all 42 stored Phase 2 / 4Σ operator matrices, both archived orbit-box caches, and strict exact-rational tiling across all 1,034 cells on $(0,\infty)$.

*(Note: the verifier does not recompute the cell bounds: scalars such as each scalar cell's β and the tail's X term are read from the hash-pinned records, so a pass shows that the pinned records are consistent and close, not that they have been reproduced. The certificate programs that recompute them are named in `paper_full/main.tex` §18.)*

The master verifier also does not cover the certificates of the period function and of the oscillating modes in `period/`, `cert5/`, `cert/`, `cert2/`, `cert3/`, `cert4/` and `probe/`; it only hash-checks the four of their files that the tail manifest pins. See [`KNOWN_ISSUES.md`](KNOWN_ISSUES.md) §§4–5.

---

## Status, Transparency & License

- **Peer-review & AI disclosure:** Both manuscripts are unrefereed preprints. AI tools assisted in drafting and revising both manuscripts (including the post-`v1.2.0` revision of Paper 2), in writing this repository's documentation (this README, the Reader's Guide, the audit log), in certificate engineering, and in all audits to date. See [`AUDIT_LOG.md`](AUDIT_LOG.md) for the complete review history and [`KNOWN_ISSUES.md`](KNOWN_ISSUES.md) for documented verifier scope limits.
- **Releases:** [`v1.2.0`](https://github.com/mfflanag1/gravitational-landau-damping-polytrope/releases/tag/v1.2.0) (PDFs) · [`v1.0.0`](https://github.com/mfflanag1/gravitational-landau-damping-polytrope/releases/tag/v1.0.0) (unchanged binary certificate tarballs). The Paper 2 PDF in the tree (`paper_rung3/main.pdf`, 21 pp.) is a revision made after `v1.2.0`; the `v1.2.0` release asset `rung3_pointwise_decay.pdf` is the 20-page version. Paper 1 in the tree is unchanged since `v1.2.0`.
- **License:** Code (`*.py`, `*.sh`) under MIT; manuscripts and certificate data under CC-BY-4.0 ([`LICENSE`](LICENSE)).
