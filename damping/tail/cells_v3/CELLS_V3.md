# Scalar Window-Trace Certificate `cells_v3` (`[34/5, 800]`, i.e. `[6.8 Σ, 800 Σ]`)

**Status:** Complete, strictly disjoint-interior, single-platform native ARM64 recertification of `[34/5, 800]` resolving **Claude S9** (pinned to `damping/tail/v3/supm_cert.py` + verified Lemma M records) and **Claude S10** (all fail-closed `O1/O2/OZ >= 0` assertions, `log_up`, zero-rounding weight guards, and NaN-to-int cast guards), on top of accepted **MF-1**, **SF-3**, and **Minor 4** resolutions from `cells_v2`. Frozen `damping/tail/cells/` and `damping/tail/cells_v2/` were never modified.

## 1. S9 & S10 Resolutions
- **S9 (`frozen_imports.py`):** Pins full 64-hex SHA-256 digests of `damping/tail/v3/supm_cert.py` (`fd80869c...`, which pins frozen `damping/cert/src_v3/qeval.py`) and its verified Lemma M records `damping/tail/v3/records/records_supm_Ny400_Nv800_M16384.{json,_Mhat.npy}` (`ca93bad0...`, `4f376a5d...`).
- **S10 (`trace_cell.py`, `trace_cell_z0.py`, `lemmaB.py`, `lemmaZ0.py`, `dir_ops.py`):**
  - Explicit fail-closed assertions `assert np.all(O1 >= 0.0) and np.all(O2 >= 0.0)` (plus runtime `AssertionError` guards that cannot be stripped under `-O`) before `np.minimum(O1, O2)` and before summing `O`, and `assert np.all(OZ >= 0.0)` in `trace_cell_z0.py` (`trace_engine.md` S2).
  - `lemmaB.log_up(y)` maps non-positive (`y <= 0`) and `NaN` inputs to `+inf` (`lemmaB.md` M1).
  - Positive-denominator zero-rounding guards on `w0`, `wo`, `U1`, `inv_A0`, shells (`shin_all`, `shin_rho`, `alt_in`, `shout`, `alt_out`), interior ratios (`rA_hi`, `rB_hi`, `T1`, `k2`, `a_t`), and `ptX` prevent negative-huge weights when arguments round to zero (`lemmaB.md` M2), plus denominator guards in `dir_ops.{cE_boxes,cE_diag}`.
  - NaN-to-int cast guards on `ub` and `ui` in `lemmaB.bound` replace non-finite entries before `ceil(... * MS).astype(int)`, selecting conservative index `MS` (`Q1`) and failing closed (`lemmaB.md` M3).
  - `verify_tiling` pins `A1_upper` against `FI_A1()` (`trace_engine.md` M2).

## 2. AST Hygiene, Regression & Float Validation
- **AST scans** across all 8 rigorous modules (`frozen_imports.py`, `dir_ops.py`, `sintab.py`, `cellbox.py`, `lemmaB.py`, `lemmaZ0.py`, `trace_cell.py`, `trace_cell_z0.py`):
  - `scan_cells_ast.py`: **0 double roundings, 0 forbidden patterns**.
  - `damping/embedded_cert/v6/scan_rn_ops.py`: **0 issues**.
  - `damping/embedded_cert/v6/scan_rn_undirected.py`: **0 undirected float bounds**.
- **MF-1 regression (`test_mf1_regression.py`, `logs/mf1_regression.json`):** Box `43942` witness + `[241/25, 242/25]` (`1.0005358703` fails) + split `[241/25, 483/50]` (`0.9772431482`) & `[483/50, 242/25]` (`0.9796120680`) pass bit-for-bit.
- **S10 guard unit tests (`test_s10_guards.py`, `logs/s10_guards.json`):** **13/13 passed, 0 violations** (log_up, f_I, v3 Lemma M pin, negative/NaN `O2`/`OZ` raising `AssertionError`, zero-rounding `w0`/`wo`/`U1` on origin/`cout==0`/narrow boxes, NaN `cE`, NaN-to-int `ub`/`ui` with 0 cast warnings, `verify_tiling` `A1_upper` pin).
- **Float validation (`validate_cell.py`, `logs/validate_cells_v3_L512.json`):** Box invariants (`787` orbits, `194` diag) and 4 regimes (`[34/5, 6803/1000]`, `[241/25, 483/50]`, `[20, 101/5]`, `[100, 102]`): **0 total violations**.
- **Lemma Z0 float validation (`validate_lemmaZ0.py`, `logs/validate_lemmaZ0_L512.json`):** `58` boxes, `2,400` pointwise orbits, `39` Z0 box integrals across all 5 origin crossings: **0 total violations** (`max_ratio = 0.000373`).

## 3. Global Certification Summary (`records/cells_v3_verified.json`)
- **Interval covered:** exact `[34/5, 800]` (`[6.8 Σ, 800 Σ]`), **strictly disjoint-interior (0 gaps, 0 overlaps)**.
- **Total certified cells:** **980** (zero bisections needed; 100% pass on pass 1):
  - `975` standard runner cells (`971` `L512/nr256` + `4` `L1024/nr512` on `[357/40, 183/20]`).
  - `5` Lemma Z0 origin-resonance cells (`L512/nr256`).
- **Total `fail_boxes` across all 980 cells and all modes:** **0**.
- **Worst certified LHS ceiling:** **`0.9999657849`** (`records/cells/cell_443_50_to_1773_200.json`, `[443/50, 1773/200]`, `beta = 7`, `L512/nr256`, `min_margin_floor = 3.421519e-5`).
- **Archived local caches:** `cache/cellbox_L512_nr256_lev1.npz` (`content_sha256 = 5f5efad0...`), `cache/cellbox_L1024_nr512_lev1.npz` (`content_sha256 = 87d8e4bb...`), `arbprep_cache_sha256 = 7d7f04a2...`.
- **Freeze manifest:** `damping/tail/cells_v3/FREEZE_CELLS_V3_MANIFEST.sha256` (100% OK via `shasum -a 256 -c` from project root).
