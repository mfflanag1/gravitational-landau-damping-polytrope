# Known issues

This file lists defects that are known and not fixed. None of them is known to make a recorded bound
unsound. Most sit in files that belong to one of the seven frozen certificate manifests. Those files
cannot be edited without a new freeze, because the cell records and the tail record embed the hashes of
the programs that produced them.

The findings come from the re-audit of 3 December 2026, the audit of 6 December 2026 and the bug-class
sweep of 8 December 2026 (see [`AUDIT_LOG.md`](AUDIT_LOG.md) and Section 18 of `paper_full/main.tex`).
Line numbers refer to the files as frozen.

## 1. Wrong or missing comments in frozen files

| File | What is wrong | Why the certificate is not affected |
|---|---|---|
| `damping/embedded_cert/mid/phase2_t4_v2/THRESH4.md`, line 50 | Says the bridge run agrees "bit-exact" with the earlier `phase2_t4` run. That holds for the four fields it names. In cell `c2` the mode-2 strip trace of five subcells rose by about 1.3e-11 at most; the re-audit traced this to `Lrange` now being signed. | The ten-digit total of `c2` is unchanged, and the paper claims agreement to the ten printed digits only. |
| `damping/tail/cells_v3/trace_cell.py`, lines 399–400 (`lemmaN`) | Combines the meeting-line and missing-line bounds of a mixed box by a maximum of two box integrals, with no comment. It looks like the error that the `cells_v3` freeze repaired elsewhere. | Both terms are integrals over the whole box of bounds that hold at every orbit, and the meeting-line integrand dominates the other one pointwise. So the maximum equals the integral of the pointwise maximum (Appendix B of the paper, proof of Lemma N). |
| `damping/tail/cells_v3/test_s10_guards.py` | Two tests do not exercise the guards the header names. The NaN-cast test turns its one test box narrow, which masks the branch it targets; its output is finite, not `+inf` as the header says. The zero-rounding test uses boxes that the earlier code already masked. The header also points to review files that are not in this repository. | The tests are checks, not part of a proof. |
| `damping/embedded_cert/mid/phase2_t4_v2/thresh4_cert.py`, lines 1122–1123 and 846–847 | The assertion that `N_2` (for mode 1, `N`) is finite on far boxes cannot fire: the far set is defined just above it (lines 1111 and 840) to contain only boxes where it is finite. | The condition holds by construction. |
| `damping/tail/v3/bw_cert.py`, `bwp_cert.py` and the `lemma` field of the tail record | The record and the `bwp_cert.py` header cite `TAIL2_V3.md` for Lemma W'; that file is a status note without the lemma. Comments in the two programs cite `TAIL2_V2.md`, `TAIL2` and `TAIL.md`, which are not in this repository. | The derivations of Lemma W' and of the scalar-cell lemmas are in Sections 15 and 16 and Appendix B of the paper. The box majorants of Lemmas P, CE+, LB and Z were described in Section 16 but proved only in the author's working notes until 6 December 2026; their derivations are now in Appendix C of the paper. One routine, `int_diag` ("Lemma C'"), has no counterpart in the paper; it is switched off in the certified record (`useC` is false). |

## 2. Guards that are incomplete

The freezes of 2–3 December added checks that reject NaN, non-positive divisors and negative
intermediate bounds. The checks below are still missing. Each needs an input that the frozen data do not
contain: both orbit-box caches and the tail lattice were checked to contain no NaN, and their digests are
pinned.

**Tail (`damping/tail/v3/`)**
- `bwp_cert.py`, lines 339 and 358: a negative `rho` passes `om_ok`. On the frozen lattice every
  non-diagonal box has a gap of at least 3.3e-9 and a lower bound of `Q_0` of at least 0.58, so `rho` is
  never negative.
- A NaN in a partner box's geometry drops the partner without an error.
- `bw_cert.py`, `_galpha` (line 426): rejects NaN but not a negative `kt` or `CX`. Both are products of
  squares and non-negative lengths.
- `bwp_cert.py`, `set_dE` (line 352): stores NaN, not `inf`, when `dEmax` is NaN. A later finiteness
  test catches it.
- `BoxData` does not assert that its per-box arrays are finite and positive.

**Scalar trace cells (`damping/tail/cells_v3/`)**
- `lemmaB.py`: the Lemma B path has no `Q0 > 0` precondition (lines 288 and 454; the Lemma D path has
  one, line 504).
- A NaN lower bound of the period removes a box from the resonance window without an error.
- `cellbox.load` does not assert finiteness, and does not compare the source hashes stored in a cache
  with the live files.
- `lemmaB.py`: `isfinite(cE)` is tested after the band minimum, so a `+inf` entry would be ignored
  rather than rejected. Divisions by upper bounds of `Q` are unguarded. Non-monotone kernel edges are
  not rejected.

**Mid range (`damping/embedded_cert/mid/`)**
- `phase2_v2/nc_strip.py`, line 577, and `phase2_t4_v2/nc_strip.py`, line 576: `JdE = 0.0` is
  substituted when `dEm <= 0`, instead of failing. Every caller passes a positive value.
- The two copies of `nc_strip.py` carry different sets of guards.

## 3. Gaps in the archived provenance

- The two orbit-box caches of `cells_v3` were built on 1 December by the `dir_ops.py` that preceded the
  repair. The re-audit rebuilt both with the frozen code and obtained identical content digests.
- Phase 2, shard `n1a`: the archived log is that of a resumed run. It shows nine of ten cells as cached;
  the log of the first run was overwritten. `SWEEP_PHASE2_V2.md` does not mention the resume.
- No run log is archived for the six bridge cells or for the production run of the tail certificate.
- The 971 MB `R1` cache of the bridge and the 512² `R1` caches of Phase 2 are not archived. A Phase 2
  cell cannot be rerun without rebuilding its cache, which takes more than an hour.
- The tail program records the hashes of its sources at the end of the run, not at import.
- Seven totals pinned by the v6 manifest (`total_v6_{A2d,A3,A4b,A4x,Tp_A1}_bw0_nr512`,
  `total_v6_Tp_nr512`, `total_v6_A5_band2_nr256`) were computed from records that are not in this
  repository (`logs/colab_emb4/`, `logs/colab_emb2/`, the `colab_emb5` A4b record and
  `records_boxwise_v2_A5_L1024_nr256_ew.json`). None of these totals is cited in the paper; every cited
  total has its inputs here, with matching hashes.
- The four cloud gap records of Section 10 (`damping/cert/runs/v4_*`, 512² and 1024²) were computed in
  eight split parts that were re-combined locally. The part files are not archived. The recombination
  and exact-rational checks are archived as logs in `damping/cert/logs/`, with the checking programs
  `damping/cert/validate.py`, `damping/cert/check_corner.py` and `damping/cert/tools/exact_cw.py`
  (added on 6 December 2026). `exact_cw.py` can be rerun on every stored `.npz`.
- The `k = 3/2` cover of Proposition 9.7 (`period/cert/colab_n64000/`, 285,854 boxes) comes from a
  single cloud run. `check_cover_A2.py` (the `A2` in `cover_A2` is a region name, unrelated to Hypothesis
  (A2) of Paper 2) checks its exclusions and its coverage but takes the status of
  each box from the record. The box certificates have not been replayed in full (about 7 CPU-hours); the
  audit of 6 December replayed 13,192 boxes with no mismatch.
- Section 11 of the paper quotes one figure (`max T_+ <= 4.0622` over diagonal boxes) from the
  instrumented run of an internal review. That run is not archived here.

## 4. What the master verifier does not check

`paper_full/scripts/verify_all_0_inf.py` checks the manifests, the tiling, the stored matrices and the
closing arithmetic. It does not recompute cell bounds. In particular it reads these values from the
hash-pinned records and does not derive them:

- the weight `beta` of each scalar trace cell, and the strip scalars of the mid-range cells;
- the term `X` and the number of boxes of the tail certificate;
- the grid sizes `nr` and `n_lat` of the Phase 2 and bridge records (matrix shapes are checked against
  the record's own value).

A change to any of these in a record is caught only because the record's hash is pinned.

Some provenance strings that the verifier prints are fixed text, not the result of a check:
- Gate 3 is reported as "exact-Fr CW on stored .npz", but the verifier does no Collatz--Wielandt replay
  for Gate 3;
- the gap records are reported as "exact-Fr CW verified", but only the `k = 3/2` bound is read;
- `damping/rage/RAGE.md` is reported as "reviewed ACCEPT", but the verifier only checks its hash;
- the `seam_links` loop compares fixed constants; the real check of the joins is
  `strict_disjoint_tiling`.

## 5. Certificates outside the master verifier

The certificates of Sections 6, 8 and 9 of the paper (Theorems 1.4, 1.6 and 1.7) are in `cert/`,
`cert2/`, `cert3/`, `cert4/`, `cert5/`, `period/cert/` and `probe/`. They were added to this repository
on 4 December 2026 as the paper cites them.

- The master verifier does not rerun them. Four of their files are pinned by the tail manifest
  `damping/tail/v3/FREEZE_TAIL_V3_MANIFEST.sha256`, because the tail certificate imports them:
  `cert/certify.py`, `cert3/steady.py`, `period/cert/qbounds.py` and
  `period/cert/edge_sup_points_2026-11-27.jsonl`. (An earlier
  version of this file said that no manifest pins them.) Otherwise `cert5/README.md` and the records
  themselves carry source hashes.
- The chunk files from which the covers of `cert3/` were merged, the records replaced by the replay
  (`cert3/cover_prehash/`), the interval records of `cert2/` (`cert2/runs_kintervals.jsonl`) and two
  probe outputs used by `paper_full/scripts/extract.py` were added on 6 December 2026. The merge scripts
  `cert3/merge_cover3.py` and `cert3/king_ext/merge_ext.py` reproduce the three stored covers byte for
  byte from the chunk files. Before 6 December these scripts wrote their output even when the merge
  failed; they now refuse to write.
- In the files added on 6 December 2026 (`cert3/cover_prehash/` and `damping/cert/logs/`), the absolute
  local directory prefix of the working tree was removed from file paths, so the paths are relative to
  the repository root. Nothing else in these files was changed.
- What was checked when they were added: the source hashes embedded in the records of `cert3/`, `cert5/`
  and `period/cert/` equal the hashes of the program files in this repository (33 of 33 comparisons). In a
  clean copy, `period/cert/corner.py` at `k = 3/2` reproduced the archived record, and
  `period/cert/check_cover_A2.py` on the `k = 1/2` cover reproduced the archived check log. Nothing else
  was rerun; the records of `cert/`, `cert2/` and `cert4/` carry no source hashes to compare.
- The steady-state input files of `cert5/` are not archived; `cert5/steady.py` regenerates them.
- `cert5/README.md` is a working note. It names some files that are not in this repository (float
  sanity scripts and their logs, an internal review, the failed `k = 2` runs).
- `cert5/READ_LOG.md` differs from the working copy in one place: an absolute local path was shortened.

## 6. Citation that could not be checked

The paper cites Remark 7.6 of Hadžić, Rein and Straub (Arch. Ration. Mech. Anal. 243, 2022) for the lower
bound of the operator restricted to odd functions. In arXiv:2102.11672v2 that statement is part (b) of
the remark. The lettering in the published version was not checked.

## 7. Found by the bug-class sweep of 8 December 2026

None of these affects a recorded bound. The full list of that sweep's findings (S1, M1–M10) and its scope
limits are in [`AUDIT_LOG.md`](AUDIT_LOG.md).

- **S1 (latent).** `damping/cert/src_v3/qeval.py`, `Q(..., upper=False)`: its docstring requires
  `ib > ia` and leaves degenerate node pairs to the callers, and on such pairs the lower path returns
  false values (for example `1.33e23` where `q` is at most `0.59993`). Two `v6` callers do not mask them:
  `damping/embedded_cert/v6/strip_cert.py`, lines 167–169, and `band_cert4.py`, line 115. In every
  recorded `v6` cell no degenerate box is in Γ: the recorded cells stop at η_hi = 1/5, and a degenerate
  box would first enter Γ at η_hi = 9/40. The later engines (`mid/*/nc_strip.py`, `tail/v3/bw_cert.py`,
  `tail/cells_v3/dir_ops.py` and `lemmaB.py`) call `Q` through explicit masks. Before any reuse of `v6` at
  larger η, these callers must mask `ib1e > ia1` or `qeval.Q` must raise.
- **M2.** `damping/tail/v3/bwp_cert.py`, line 96: `wl = max(dn(dh - db), 0.0)` is used as a lower bound of
  `(b0 - a0)+`, but `dh` and `db` are both rounded up, so `wl` can exceed the true value by about 2 ulp. This
  affects only `I1^R` on diagonal boxes, at about 1e-16 relative, but it contradicts Remark C.15 of the
  paper (every quantity entering from below is rounded down). The fix would be `dn(b0 - a0)`.
- **M10.** `damping/embedded_cert/v6/threshold_cell.py` reads the step-1 record
  `damping/cert/runs/v3_k3_2_L1024_nr512_ew.json` next to its `.npz` (lines 29 and 46–47). That `.json`
  is not in this repository, so `B_off` for Theorem T cannot be rerun from the tag alone.
