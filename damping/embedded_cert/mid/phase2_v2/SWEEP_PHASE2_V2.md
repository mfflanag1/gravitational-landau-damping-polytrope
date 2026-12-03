# Phase 2 v2 Production Certificate: Bulk Finite-Cell Operator Majorants on $[5/4, 79/20]$ and $[9/2, 34/5]$ ($k = 3/2$, $\kappa = 1$)

Resolves independent review items **Claude S4**, **Claude S5**, and **Claude S10** (plus **M2** consistency) cleanly in a self-contained directory `damping/embedded_cert/mid/phase2_v2/` without modifying any frozen prior artifact:

- **S4 (Full `.npz` Operator Matrix Archival & Exact-`Fraction` CW Replay):** All **36 certified cells** (`20` on `[5/4, 79/20]` + `16` on `[9/2, 34/5]`) were run with `save_npz=True`, archiving `U_R1`, `U_Rc`, `U_K_sum`, `U_K1`..`U_Kn`, `D`, and `npz_sha256`. `verify_phase2_tiling.py --replay-npz` fails closed if any cell lacks `npz_path`/`npz_sha256` and independently replays exact-`Fraction` Collatz–Wielandt from disk on all **36/36** stored `.npz` files.
- **S5 (Corner Coverage Precondition):** `phase2_v2/nc_strip.py` explicitly enforces `Tc > up(xi * T0_hi)` (raising `ArithmeticError` and asserting `Tc > xi_T0_hi`) before applying the filtered $c_E$ region in `MidCert.compute_cE()`.
- **S10 (NaN-Safe Bounds & Latent Guards):** Added NaN-safe `fmin_safe`/`fmax_safe` (replacing Python `min(cE, ...)` and all scalar bound `min`/`max` comparisons), explicit `np.all(np.isfinite(...))` guards on `cEb`/`cEbo`/strip bounds, NaN-safe `log1p_up` and `sin_inf`/`sin_range_n` finite index guards, and zero-division guards in `bM_H1s`/`bM_H0p`/`bM_NC`/`bM_NC_n`.
- **M2 Consistency:** Ported signed `Lrange` into `phase2_v2/nc_strip.py`.

## Certified Tiling Summary (`L512/nr256`, Bundle `8cd2b02f...`)

All 36 cells match frozen Phase 2 v1 to **10/10 decimal digits (`0` mismatches)** and pass exact-`Fraction` tiling + `.npz` CW replay verification (`verify_phase2_tiling.py --replay-npz`):

| Band | Exact Rational Interval | Resonant Modes | Lattice | Certified Cells | Replayed `.npz` | Rejected / Gaps | Worst Exact-`Fr` Bound (`ceil10`) | Worst Cell | Min Exact Margin | Verified Summary |
|---|---|---:|---|---:|---:|---:|---:|---|---:|---|
| **Phase 2 v2 (`n1`)** | **`[5/4, 79/20]`** | $\{1\}$ | `L512/nr256` | **`20`** | **`20`** | `0` / `0` | **`0.9998476385 < 1`** | `[2, 43/20]` | `0.0001523616` | `records/verified_sweep_n1.json` |
| **Phase 2 v2 (`n2`)** | **`[9/2, 34/5]`** | $\{1, 2\}$ | `L512/nr256` | **`16`** | **`16`** | `0` / `0` | **`0.9984590366 < 1`** | `[1247/200, 1281/200]` | `0.0015409635` | `records/verified_sweep_n2.json` |
| **Combined** | **`[5/4, 79/20] ∪ [9/2, 34/5]`** | $\{1\}, \{1, 2\}$ | `L512/nr256` | **`36`** | **`36`** | **`0` / `0`** | **`0.9998476385 < 1`** | `[2, 43/20]` | **`0.0001523616`** | `FREEZE_PHASE2_V2_MANIFEST.sha256` |

## Provenance & Audit Checks

- **AST Scans (`0` issues across all 4 rigorous scripts `nc_strip.py`, `one_lambda_cell.py`, `phase2_sweep.py`, `verify_phase2_tiling.py`):** `scan_phase2_ast.py` (`logs/scan_phase2_ast.json`: `ok: true`, `total_issues: 0`), `v6/scan_rn_ops.py` (`0` issues), `v6/scan_rn_undirected.py` (`0` undirected float bounds).
- **Pinned Sources (36/36 cells exact 64-hex SHA-256 match):**
  - `damping/embedded_cert/mid/phase2_v2/nc_strip.py` (`930a18af...`)
  - `damping/embedded_cert/mid/phase2_v2/one_lambda_cell.py`
  - Reviewed Step-1 `v4` modules `damping/cert/{ivl,arbprep,qeval,kernel}.py` (`1f9de5e6`, `df484fa7`, `d27a5011`, `126251ee`)
  - Shared Arb steady-state cache `arbprep_cache_sha256 = 7d7f04a27a5f82c206b47a59e0e74d70a509a45d1ce2e68929fe3f3f31139663`
  - Verified bit-identical `L512/nr256` `R1` caches: `55f7c69ecd77` (`n_res = 1`) and `6ab5326a98dc` (`n_res = 2`).
- **Colab Lifecycle:** Executed across high-RAM 8-vCPU/50GiB Colab VMs (`ld-p2v2-n1a`, `ld-p2v2-n1b`, `ld-p2v2-n2a`; verified bundle SHA-256 `8cd2b02f...` and 14/14 pinned files on every VM), downloaded all 4 shard archives (`records/colab_sweep/phase2_v2_results_{n1a,n1b,n2a,n2b}.tgz`), locally verified all 36/36 cells with `--replay-npz`, and cleanly terminated all Landau VMs (`colab status` confirms 0 Landau VMs active).
