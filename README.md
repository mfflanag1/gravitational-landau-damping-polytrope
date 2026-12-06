# Linear Gravitational Landau Damping for the Isotropic $k = 3/2$ Polytrope

Computer-assisted proof of **unconditional radial linear gravitational Landau damping (RAGE time-averaged field decay)** for the purely self-gravitating isotropic $k = 3/2$ Lane--Emden polytrope (for every central depth $\kappa > 0$) **without an external central point mass**.

- **Read Paper 1 — Spectral Exclusion & RAGE Damping (127 pp.):** [`main.pdf` (`v1.2.0` Release Asset)](https://github.com/mfflanag1/gravitational-landau-damping-polytrope/releases/download/v1.2.0/main.pdf) *(source in [`paper_full/`](paper_full/))*
- **Read Paper 2 — Pure AC Spectrum, Pointwise Decay & $\langle t\rangle^{-1/2}$ Rate (20 pp.):** [`rung3_pointwise_decay.pdf` (`v1.2.0` Release Asset)](https://github.com/mfflanag1/gravitational-landau-damping-polytrope/releases/download/v1.2.0/rung3_pointwise_decay.pdf) *(purely analytic, zero new compute; source in [`paper_rung3/`](paper_rung3/))*
- **Releases & Binary Certificate Archive:** [`v1.2.0`](https://github.com/mfflanag1/gravitational-landau-damping-polytrope/releases/tag/v1.2.0) *(PDFs after the 6 December 2026 audit)* · [`v1.0.0`](https://github.com/mfflanag1/gravitational-landau-damping-polytrope/releases/tag/v1.0.0) *(4 SHA-256-verified certificate tarballs, unchanged since)* · [`v1.1.0`](https://github.com/mfflanag1/gravitational-landau-damping-polytrope/releases/tag/v1.1.0) *(earlier PDFs; its Paper 2 asset was replaced on 6 December 2026, after the tag, by a build that adds Remark 1.1, so it differs from the 19-page PDF in the tagged source)*

---

## Main Results

1. **Unconditional Radial Linear Landau Damping ($k = 3/2$, all $\kappa > 0$, no point mass):** Every radial perturbation in the odd subspace satisfies time-averaged gravitational field decay
   $$\lim_{T \to \infty} \frac{1}{T} \int_0^T \|\nabla U_{f(t)}\|_{L^2(\mathbb{R}^3)}^2 \, dt = 0$$
   (together with the first-order lift with stationary projection, $H^1$ decay, negative times, and weak relaxation).
2. **Absence of Embedded and Gap Eigenvalues on $]0, \infty[$:** $\sigma_{\mathrm{p}}(A_{\mathrm{odd}}) \cap ]0, \infty[ = \emptyset$, proved across **8 contiguous, strictly disjoint-interior spectral regimes** (`1,034` certified cells, zero gaps, zero overlaps):

| Spectral Interval ($\lambda / \Sigma$) | Method / Directory | Cells | Worst Certified Bound | Hard-Pinned Manifest |
| :--- | :--- |---:|:---|:---|
| $]0, 1]$ | Gap + threshold (`damping/cert/`, v4) | 1 | $\le 0.8508960786 < 1$ | `FREEZE_v4_MANIFEST.sha256` (`96b9ba56`, 34 files) |
| $]1, \tfrac65]$ | Near-threshold (`damping/embedded_cert/v6/`) | 8 | $\le 0.9887846684 < 1$ | `FREEZE_v6_MANIFEST.sha256` (`e2181c1a`, 67 files) |
| $]\tfrac65, \tfrac54]$ | Gate 3 Lemma NC v2 (`damping/embedded_cert/mid/`) | 2 | $\le 0.9928590335 < 1$ | `FREEZE_GATE3_MANIFEST.sha256` (`1928d1c4`, 30 files) |
| $[\tfrac54, \tfrac{79}{20}]$ | Phase 2 v2, $n_{\mathrm{res}}=1$ (`mid/phase2_v2/`) | 20 | $\le 0.9998476385 < 1$ | `FREEZE_PHASE2_V2_MANIFEST.sha256` (`0d1a4f04`, 106 files) |
| $[\tfrac{79}{20}, \tfrac92]$ | $4\Sigma$ mode-2 bridge v2 (`mid/phase2_t4_v2/`) | 6 | $\le 0.9390855758 < 1$ | `FREEZE_THRESH4_V2_MANIFEST.sha256` (`42fe4530`, 25 files) |
| $[\tfrac92, \tfrac{34}{5}]$ | Phase 2 v2, $n_{\mathrm{res}}=2$ (`mid/phase2_v2/`) | 16 | $\le 0.9984590366 < 1$ | `FREEZE_PHASE2_V2_MANIFEST.sha256` (`0d1a4f04`, 106 files) |
| $[\tfrac{34}{5}, 800]$ | Scalar trace cells v3 + Lemma Z0 (`tail/cells_v3/`) | 980 | $\le 0.9999657849 < 1$ | `FREEZE_CELLS_V3_MANIFEST.sha256` (`5fec3050`, 1,019 files) |
| $[800, \infty[$ | Uniform high-$\lambda$ tail v3 (`tail/v3/`) | 1 | $26.2448141928 < \sqrt{800}$ | `FREEZE_TAIL_V3_MANIFEST.sha256` (`991c2948`, 26 files) |

3. **Strict Radial Period Monotonicity ($\partial_E T > 0$ and $\partial_L T < 0$ at $k = 3/2$):** Doubly certified via both the direct cover (`period/cert/colab_n64000/`, 285,854 boxes, 0 failed) and the independent `cert5/` route (26,870 leaves, 0 failed).
4. **Step 3 Conditional RAGE Without a Point Mass (`damping/rage/RAGE.md`):** Extending Straub's thesis Lemma C.0.7 to all data in $X$, $H^1$ decay, negative times, first-order lift with stationary projection, and direct Hilbert--Schmidt compactness (the map $\rho\mapsto U'_\rho|_{]0,R[}$ has $\|S\|_{\mathrm{HS}} = \sqrt{2\pi/3}\,R$, which gives an upper bound for $\|K_B\|_{\mathrm{HS}}$) for all polytropes $0 < k < 7/2$ and King models.

---

## Quick Verification

Requires Python 3.10+ (`numpy==2.2.6`, `python-flint==0.9.0`).

```bash
git clone https://github.com/mfflanag1/gravitational-landau-damping-polytrope.git
cd gravitational-landau-damping-polytrope
python3 -m venv .venv && source .venv/bin/activate
pip install -e .
python3 scripts/fetch_artifacts.py
python3 -I paper_full/scripts/verify_all_0_inf.py
```

`verify_all_0_inf.py` fails closed and exits `0` only after verifying:
- all **7 hard-pinned SHA-256 manifests** (`1,307/1,307` entries covering 1,285 distinct files, exact entry counts and manifest digests) plus `damping/rage/RAGE.md`;
- **exact-`Fraction` Collatz--Wielandt replay** (zero BLAS) directly from all **42 archived `.npz` operator matrices** (`36` Phase 2 v2 + `6` `$4\Sigma$` bridge v2), with exact symmetry of every stored matrix checked;
- independent file and content SHA-256 verification of both archived local ARM64 orbit-box caches (`L512` `5f5efad0...` and `L1024` `87d8e4bb...`) across all 980 scalar trace cells;
- **strict disjoint-interior exact-`Fraction` tiling** (`prev.x_hi == cur.x_lo`, zero gaps and zero overlaps) across all **1,034 certified cells** on $]0, \infty[$;
- Step 2 `v6` threshold row equality, $c_E$-region preconditions ($T_c > \xi T_0$, $T_{c,2} > \xi_2 T_0$), Lemma M `src_v3/qeval.py` provenance, and exact-`Fraction` uniform tail closure ($800 - \mathrm{total}^2 > 111.2097$).

*(Note: `verify_all_0_inf.py` verifies frozen manifests, archived caches, exact-rational tiling, and exact-rational Collatz--Wielandt replays on stored matrices. It does not recompute the cell bounds: scalars such as each scalar cell's β and the tail's X term are read from the hash-pinned records, so a pass shows that the pinned records are consistent and close, not that they have been reproduced. The certificate programs that recompute them are named in `paper_full/main.tex` §18.)*

---

## Review Status

All reviews so far were carried out by AI agents, not by human referees (details in `paper_full/main.tex` §18, "Checks, not part of the proofs").

- Two cross-model audits on 2 December 2026 (OpenAI Codex and Claude) found that the freeze of that date did **not** establish the eigenvalue exclusion: the scalar trace engine combined two bounds by a maximum where a sum is required, and one cell then failed. The `phase2_v2`, `phase2_t4_v2`, `cells_v3` and `tail/v3` freezes are the repair.
- A Claude re-audit on 3 December 2026 recomputed all 980 scalar cells, both orbit-box caches, the tail certificate and Lemma M bit for bit, and replayed all 42 stored matrices in exact arithmetic; it found no defect that makes a recorded bound unsound. It did not recompute the 36 Phase 2 cells, and all reruns were on the builder's machine.
- A Codex re-audit of the repaired freezes was in progress when `v1.0.0` was prepared.
- For Paper 2 (`paper_rung3/`, 20 pp., purely analytic upgrade to purely absolutely continuous spectrum, pointwise field/potential decay, and $\langle t\rangle^{-1/2}$ quantitative decay on a dense radial data space, conditional on the `v1.0.0` Criterion B bounds), an independent hostile Claude audit on 4 December 2026 found zero Must-Fix items (no false step, wrong sign, or wrong constant) and confirmed five independent float64 numerical spot-checks. It also raised 7 Should-Fix items, several of them substantive (an unstated imported bound, unconditional statements, an uncited reference, a measurability gap), and 14 Minor items. `v1.1.0` addressed the Should-Fix items; two Minor notation items were only partly addressed. Remark 1.1, added after the tag, was not covered by that audit.

- A further hostile Claude audit of both papers on 6 December 2026 (at commit `5c4c42f`) found one Must-Fix in Paper 1: the box majorants behind the uniform tail $[800\Sigma,\infty[$ (Lemmas P, CE+, LB and Z of §16) were described but not proved in the paper. The bounds were checked and found correct against the author's derivations, which have since been added to Paper 1 as an appendix. It found no Must-Fix in Paper 2, found that this README stated the sign of period monotonicity wrongly (now corrected), reran all 42 Phase 2 and bridge cells on a second platform (identical ten-digit totals), and listed provenance gaps that are now either archived or recorded in `KNOWN_ISSUES.md`.

Defects that are known and not fixed (inaccurate comments and incomplete guards in frozen files, gaps in the archived provenance, what the verifier does not check) are listed in [`KNOWN_ISSUES.md`](KNOWN_ISSUES.md).

---

## Rebuilding the Manuscript from Certificates

```bash
python3 -I paper_full/scripts/extract_full.py
cd paper_full && pdflatex main.tex && bibtex main && pdflatex main.tex && pdflatex main.tex
```

---

## Repository Layout

- `paper_full/` — Unified 127-page manuscript (`main.tex`, `main.pdf`, `refs.bib`), automated extractors, master verifier `verify_all_0_inf.py`, and frozen manifest (`32/32` OK).
- `paper_rung3/` — Standalone 20-page purely analytic companion manuscript (`main.tex`, `main.pdf`, `refs.bib`): fixed-$a$ coarea trace-class limiting absorption principle, pure AC spectrum $[\Sigma,\infty[$, pointwise $L^2$/$H^1$ decay for all energy data, and sharp $\langle t\rangle^{-1/2}$ quantitative decay on a dense orbital space $\mathcal X$ (conditional on `v1.0.0`).
- `damping/cert/` — Frozen Step 1 (`v4` + `src_v3`) enclosure engine and gap certificates ($]0, \Sigma]$).
- `damping/embedded_cert/v6/` — Frozen Step 2 near-threshold certifier ($]\Sigma, 1.2\Sigma]$).
- `damping/embedded_cert/mid/` — Gate 3 (`]1.2\Sigma, 1.25\Sigma]`), Phase 2 v2 (`phase2_v2/`), and `$4\Sigma$` bridge v2 (`phase2_t4_v2/`).
- `damping/tail/cells_v3/` — Repaired scalar trace-cell engine (`lemmaB.py`, `lemmaZ0.py`, mixed-box `up(O_M + O_X)`, `O2 >= 0` & NaN guards) and 980 strictly-disjoint cells on $[6.8\Sigma, 800\Sigma]$.
- `damping/tail/v3/` — Unclamped, NaN-guarded uniform tail certifier ($[800\Sigma, \infty[$) and frozen `src_v3`-pinned Lemma M (`supm_cert.py`).
- `damping/rage/` — Self-contained Step 3 RAGE proof (`RAGE.md`).
- `period/` & `cert5/` — Dual certificates of radial period monotonicity ($\partial_E T > 0$, $\partial_L T < 0$) (programs, check logs and summaries in Git; cover records in the `artifacts-period-covers` tarball).
- `cert/`, `cert2/`, `cert3/`, `cert4/`, `probe/` — Programs and records of the oscillating-mode theorems (Sections 6 and 8 of the paper). The master verifier does not cover these or `period/`, `cert5/`; see `KNOWN_ISSUES.md`.
- `scripts/` — Artifact staging (`stage_from_source.py`) and SHA-256-verified artifact downloader (`fetch_artifacts.py`).

---

## License

- **Code** (`*.py`, `*.sh`): MIT License.
- **Manuscript & Certificate Data** (`paper_full/`, `*.md`, `*.json`, `*.npz`, `*.jsonl`): Creative Commons Attribution 4.0 International (CC-BY-4.0).

See [`LICENSE`](LICENSE) for full terms.
