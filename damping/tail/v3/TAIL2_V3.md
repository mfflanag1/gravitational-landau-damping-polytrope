# Uniform High-Frequency Tail Certificate `tail/v3` (`[800 Σ, ∞[`)

**Status:** Complete, locally recertified, and frozen (`FREEZE_TAIL_V3_MANIFEST.sha256`), resolving **Claude S9** (`supm_cert.py` frozen `src_v3/qeval.py` pin + verified Lemma M replay), **Claude S10** (all latent NaN, non-positive, empty-band, and zero-rounding guards + exact `0.0` `rl` handling), and **Codex SF-1** (unclamped inner shells, inherited from `tail/v2`). Frozen `damping/tail/` v1 and `damping/tail/v2/` were never modified.

## 1. S9 Resolution (`supm_cert.py` & Archived Lemma M Record)
- `damping/tail/v3/supm_cert.py` explicitly verifies full 64-hex SHA-256 digests of `damping/cert/ivl.py` (`1f9de5e6...`), `damping/cert/arbprep.py` (`df484fa7...`), and frozen `damping/cert/src_v3/qeval.py` (`643b6577...`, NOT live `damping/cert/qeval.py` v4) at import time and verifies each loaded module's path and digest.
- Re-running `supm_cert.py` (`Ny=400, Nv=800, MT=16384`, 262.9s locally) reproduces bit-for-bit:
  - `sup_m_upper = 6.401486267453569` ($\le 6.4014862675$),
  - `A1_upper = 4.545780128773522` ($\le 4.5457801288$),
  - `T0_hi = 4.461773051048081`,
  - `damping/tail/v3/records/records_supm_Ny400_Nv800_M16384_Mhat.npy` SHA-256 `4f376a5db369b76216108a5f85f7b0c2c6bc6d8e33722d2c1fa58d6207577919` (byte-identical to the frozen Lemma M envelope).
- `tail_ops.py` pins `damping/tail/v3/supm_cert.py` and both archived Lemma M record files in `damping/tail/v3/records/`.

## 2. S10 Resolution (Fail-Closed NaN, Non-Positive, Empty-Band, and Zero-Rounding Guards)
- `tail_ops.py`: `logp_up(y)` maps non-positive (`y <= 0`) and `NaN` inputs to `+inf`; `I_up` and `I_rem` map negative or `NaN` inputs to `+inf`; `exact_tail_closure` asserts non-negativity of finite contributions and `X`.
- `bw_cert.py`: `_galpha` guards `k * a0^2` and `2 * a0^(3/2)` denominators `> 0` and maps any `NaN` input to `+inf`; `BoxData.__init__` asserts `cE` and `psi` finiteness and positivity.
- `bwp_cert.py`:
  - `_xsup` guards NaN, negative, non-finite, and empty inputs/accumulators to `(inf, inf)` (resolving `tail.md` M-3) and skips exact-zero `d1 == 0.0` / `d2 == 0.0` terms so non-origin boxes store exact `rl == 0.0` rather than `up(0.0) ~ 1e-323` denormals (`tail.md` M-2: 12,490 boxes with exact `rl == 0.0`, 81 genuine `a0 == 0` boxes with `rl >= 0.256`).
  - `X_binned` raises `RuntimeError` if any L-bin band is empty or contains non-finite/non-positive `cE` (`tail.md` M-4).
  - `restrict`, `hull_sc`, `int_diag`, `int_Z`, and `rho_window` use NaN-safe `np.minimum`/`np.maximum` and explicit finiteness/positivity checks before `int(np.ceil(...))` casts and divisions.
  - `coeffs_pairs` and `psi_eval2` guard `W_peak`, `W_old`, `W0`, `denL`, and `WL` denominators `> 0`; `run_wp` maps any `NaN` to `+inf` and asserts non-negativity of all box bounds.

## 3. AST Hygiene, Validation, and `[800 Σ, ∞[` Certification Summary
- **AST scans** (`scan_tail_ast.py`, `v6/scan_rn_ops.py`, `v6/scan_rn_undirected.py`): **0 issues** across `tail_ops.py`, `bw_cert.py`, `bwp_cert.py`.
- **Validation (`validate_bwp.py`, `logs/validate_bwp_v3.json`, `n_lat=64`):** **0 total violations** across Lemma P/O/CE+/R/LB/W'/Z/C', all 2,699 Z-integral boxes, 5 `_xsup` tests, 9 SF-1 unclamped-shell tests, and **12 S10 guard unit tests**.
- **Production record (`records/bwp_L160_Lam800_b1_v3_final.{json,npz}`):**
  - `n_lat=160, nr=32, grade=-2.0, nboxes=12571 (259 diag), Lam=800, beta=1.0`, wall 1173.8s.
  - `n_window_inf = 0`, `flags = {}`, `c_top_min = 15.183480568511417`.
  - `A_beta <= 4.5457801288`, `B_W' <= 21.6163766881`, `X <= 0.0826573759`.
  - `total <= 26.2448141928 < sqrt(800) = 28.2842712475`, exact Python `Fraction` `total^2 < 800` (`closes: true`, headroom `800 - total^2 = 111.2097`).
- **Freeze manifest:** `damping/tail/v3/FREEZE_TAIL_V3_MANIFEST.sha256` (100% OK via `shasum -a 256 -c` from project root).
