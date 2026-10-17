# P6-L2 — Decision report

**Stage:** P6-L2 — diagnose and correct the statistical miscalibration of gates M1 and M2.
**Authorization:** execute P6-L2 only; no new Monte Carlo sampling; stop at the decision gate.
**Date:** 2026-10-13. **New sampling performed:** none. **Sweeps generated:** 0.
**Deliverables:** `docs/P6_L2_M1_analysis.md`, `docs/P6_L2_M2_analysis.md`,
`docs/P6_L2_revised_criteria.md`, this report; scripts `tools/p6l2_m1.py`, `tools/p6l2_m1_power.py`,
`tools/p6l2_m2.py`, `tools/p6l2_m2_power.py`, `tools/p6l2_readjudicate.py`,
`tools/p6l2_checkpoint.py`; results `results/p6l2_m1.json`, `results/p6l2_m2.json`,
`results/p6l2_m1_power.json`, `results/p6l2_m2_power.json`, `results/p6l2_readjudication.json`,
`results/p6l2_provenance.json`, `results/p6l2_checkpoint*.json`; manifests
`checkpoints/P6_L2_manifest/`.

---

## 1. Classification

# STOP

with the authorized scope itself **completed and reproduced exactly**. The two statements are
separate and both are true:

* **Every one of the six authorized tasks executed and passed its own check.** M1 and M2 were
  reconstructed from the raw trajectories and reproduce the frozen P6-L1 verdicts *exactly*
  (`exact_reproduction: True` for both; same 4 M1-failing chains, same 5 M2-failing cells, zero
  value differences). M1′ and M2′ are specified and frozen. The 72 chains were re-adjudicated as a
  retrospective diagnostic.
* **The corrected criteria are not yet validated for size, and the validation is not authorized.**
  The 72 chains serve as both the calibration set and the only source of the size statement, which
  Task 4 explicitly forbids as a final position. Until one independent point is adjudicated under
  the frozen criteria without re-deriving a threshold, M1′ and M2′ are **frozen but not cleared for
  production**, and the map may not run on them.

So the stage did what it was authorized to do, and the thing it produced cannot yet be used. Per
"do not proceed to the next stage until the current stage passes", this is a **STOP**, not a PASS to
proceed.

**Nothing was relabelled.** `docs/P6_K_production_criteria.md` is byte-identical to its recorded
hash `42ce41ae…1ecb9`; P6-L1 remains **FAIL** for its executed scope and **BLOCKED** for the
unexecuted points; the M3 failure at `96_E` is retained; `AUTONOMOUS_PROGRESS.md` was not edited.

---

## 2. The eight decision-gate questions

### Q1. Are M1 and M2 statistically miscalibrated?

**Both are, and both were already miscalibrated in the accepted record — this stage did not
introduce either defect.** Each is demonstrated three ways.

**M1 — yes.** Its spin-difference denominator `hypot(σ_up, σ_dn)` assumes `Cov(n_↑, n_↓) = 0`. That
is the one place in this model where the assumption is false.

| evidence | measurement |
|---|---|
| the ratio `ρ = σ_paired / σ_hypot` over 72 chains | 1.2901 / 1.3724 / 1.6301 (min/median/max) — never below 1 |
| the same ratio over 5 independent points | 1.3420 / 1.4121 / 1.6560 |
| the frozen 3σ cut, in its own units | an effective **2.19σ** (= 3 / 1.3724) |
| `sd(z_hypot)` over 72 chains — must be 1 for a correctly sized denominator | **1.4076 ± 0.1181**, i.e. **3.45σ above 1** |
| exceedances of the frozen 3σ cut | 4 chains; `max|z| = 3.7826` |
| `sd(z_paired)` — the corrected route, same 72 chains | **1.0223 ± 0.0858**, i.e. 0.26σ from 1 |
| exceedances under the corrected route | **0**; `max|z| = 2.6915` |

The `sd(z)` check needs no oracle and no extra sampling: if the denominator is right, the
standardized gap has unit spread. It does not (`z_hypot`) and then it does (`z_paired`).

Per-cell size of the frozen M1 is **0.296** at `m = 12` and **0.136** at Tier-2's `m = 5` — the
latter arithmetically identical to the M2-implied and the "either" figures already reported in
`docs/P6_L1_decision_report.md` §Q8, which this stage now derives rather than infers.

**M2 — yes.** The 20 % allowance on `q = |err_tau − err_bin|/err_bin` is a hard tail cut wearing
the language of a tolerance.

| evidence | measurement |
|---|---|
| where 0.20 sits in `q`'s own distribution (n = 288) | **p96.9** |
| per-observation exceedance rate | 0.0312 (9/288) |
| per-cell failure rate, measured | **0.833** (5/6) |
| per-cell failure rate, predicted by `1 − (1 − p)^48` | **0.782** |
| the 9 exceedances | all in `[0.2001, 0.2492]` — piled against the line |

The measured per-cell size 0.78 matches the multiplicity identity to within 0.05 — the same
pathology P6-J measured on S5′ (0.75). As a per-cell gate it fails roughly four cells in five.

**Note the two arms are statistically identical under this clause.** Arm E's per-observation rate is
0.0347 against arm D's 0.0278; the multiplicity factor amplifies that 25 % difference into a
0.82-vs-0.74 difference in cell size, which at six cells is the whole of the apparent "arm E fails
more" asymmetry. **The frozen record's M2 asymmetry is an artifact of the exponent, not a property
of the sampler.**

### Q2. What mechanisms cause their failures?

**M1: one mechanism, and it is a covariance, not a physics effect.** The `hypot` route drops the
`−2 Σ_s γ_ud(s)` term. Measured over 72 chains:

| quantity | min | median | max |
|---|---|---|---|
| share of `σ_gap²` contributed by the covariance term | 0.3647 | **0.4163** | 0.4582 |
| `r_long_run` (the correlation that actually governs the long-run average) | −0.8688 | −0.7245 | −0.5743 |
| lag-0 Pearson `r` | −0.2882 | −0.2633 | −0.2337 |

**41.6 % of the variance of the spin gap is covariance.** The gap error is inflated by
`1/√(1 − 0.4163) = 1.31`, which is the measured `ρ`. Two honest properties of the diagnosis: the
long-run correlation `r = −0.72` is far larger than the lag-0 value `−0.263` that P6-L1 quoted, and
`r_long_run` stays inside `[−1, 1]` on all 72 chains (`lag0_variance_ratio`, quoted in P6-L1, went
below −1 on some chains and is not a usable statistic). **The mechanism is one term, and it is fully
accounted for.**

**M2: a multiplicity error, on a series that is partly genuinely unconverged.** Two distinct
failures, and conflating them is what made the frozen verdict unreadable:

1. *A statistical miscalibration.* 0.20 → p96.9 per observation → size 0.78 per cell over 48 tests.
   This affects all four named observables and is pure multiplicity.
2. *A real shortfall, on a fifth series M2 never tested.* The order difference series `k_up − k_dn`
   has `τ̂` median 127.7 (max 435.7), `n_eff` median 63 (min 18), window up to 2615 against a 1600
   ceiling, and `q > 0.20` on **59 of 72 chains** — and there the large `q` is **correct**: 63
   effective samples cannot estimate a `τ` of 128. The occupation difference series does not show
   this (τ median 26.2, `n_eff` median 305, `q > 0.20` on 5/72).

So M2 was measuring the right quantity on the wrong series with a threshold that made the verdict
unreadable — reporting "your error bar is not converged" in the vocabulary of "your physics
failed", which under frozen §6.1 invalidates a map point.

### Q3. Are M1′ and M2′ correctly specified?

**They are correctly *specified*; they are not yet *validated*.** Specification was checked against
five requirements and each is met:

| requirement | how M1′/M2′ meets it |
|---|---|
| test statistic | M1′: `z_i = (ū_i − d̄_i)/σ̂_gap,i` with `σ̂` from the **paired difference series**; `max|z|`, `Z_pool = Σz_i/√m`, `Q = Σz_i²` vs `χ²_{m−1}`. M2′: `q`, standardized to `t = q/s` |
| null hypothesis | M1′: `E[ū_i − d̄_i] = 0` (exact spin symmetry) → `z ~ N(0,1)`. M2′: the joint block bootstrap null of `q` |
| significance level | `α_cell = 0.05`; Bonferroni within a cell over 2 sub-tests × 2 statistics → `α_stat = 0.0125`, `c_m = 3.0781`, `z_crit = 2.4977`; Benjamini–Hochberg across map points |
| multiple testing | counted at both levels: 2 sub-tests × 2 statistics × 12 chains within a cell; cells across the map. M2′'s multiplicity is **exact** (max over the real 48 tests), not Bonferroni |
| minimum effective sample | M1′ and M2′ clause (a): `rel_sd(σ̂) ≤ 0.15`, with the bar derived, not preferred (`3σ` is really 2.55–3.45σ at `r = 0.15`, so the cell-level FWER lies in 0.010–0.20) |

Three design properties are worth naming because each is a direct repair:

* **The covariance is handled by construction.** M1′ never forms `hypot`; it estimates the error of
  the difference series through `statistics.estimate`, which is `τ_int`- and binning-aware and
  assumes nothing about independence. The explicit covariance route
  `Var = Var(ū) + Var(d̄) − 2Σγ_ud` is retained as a **cross-check** and agrees to `3.125e-05`
  relative at the median, the p95 and the max — one sample's weight. Two independent routes agreeing
  at every quantile is what makes the corrected denominator trustworthy.
* **INCONCLUSIVE is a first-class outcome.** An instrument failure no longer reads as a physics
  failure. This is the single most important change, and it is exercised: the order sub-test returns
  INCONCLUSIVE on all six cells, correctly, instead of invalidating them.
* **M2′ is a procedure, not a constant, and this is forced.** The closed-form null over-states the
  spread of `q` by 1.8–3.8× (measured ratios 0.263–0.546 over 8 arm/observable groups) because
  `err_bin`'s plateau rule *selects* for agreement with `err_tau`, so `q` is the residual of a
  selection rule, not a difference of independent errors. No constant is available, so M2′ decides
  by per-cell bootstrap p-value against the cell's own null.

**Where the specification is honestly weak:**

* **The bootstrap null is used for its tail only.** Its location is biased low by ≈ 26 % (the same
  `τ̂`-shrinkage identified in Task 2 and reproduced on AR(1): recovered σ = 73/84/91/95/96 % of
  reported at `L =` 2/4/8/12/20τ). The **tail is right** — standardized `t` p95 matches observed to
  within 3 %, `q` p95 to within 3–6 % — and only the tail sets a threshold. But `q` quantiles below
  p90 must never be quoted from the bootstrap, and this is written into the criteria as a
  prohibition rather than a note.
* **Clause (b)'s power is unmeasured.** Clause (a)'s is measured (§Q3 below). A synthetic
  mis-specified blocking curve would establish (b)'s and was not run.
* **The critical values were fitted to the 72 chains.** This is the validation gap of Q6.

### Q4. Which results remain anomalous after correction?

Re-adjudicating all six cells retrospectively under the frozen M1′/M2′ (`results/p6l2_readjudication.json`):

```
cell              frozen M1/M2      M1′ occupation   M1′ order        M2′
x1_y6_ntau64_D    PASS  / FAIL      PASS             INCONCLUSIVE     CERTIFIED
x1_y6_ntau64_E    FAIL  / FAIL      PASS             INCONCLUSIVE     CERTIFIED
x1_y6_ntau96_D    PASS  / FAIL      PASS             INCONCLUSIVE     CERTIFIED
x1_y6_ntau96_E    PASS  / FAIL      PASS             INCONCLUSIVE     CERTIFIED
x1_y6_ntau128_D   FAIL  / PASS      PASS             INCONCLUSIVE     CERTIFIED
x1_y6_ntau128_E   FAIL  / FAIL      PASS             INCONCLUSIVE     CERTIFIED
```

**This is a diagnostic table. It does not relabel P6-L1.** The frozen record still reads M1 fails
3/6 and M2 fails 5/6 at `x1_y6`.

Five things remain anomalous, listed in descending interest:

1. **The order sub-test is INCONCLUSIVE everywhere** (7, 11, 12, 12, 12, 12 of 12 chains
   uncertified), and this is the finding that *outlives* the correction. It is a genuine statistical
   shortfall: `τ̂(k_up − k_dn)` median 127.7, `n_eff` median 63. The measured requirement is
   `N ≥ 2 τ̂ · 11/(4r²) ≈ 31 200` for the median chain and ≈ 48 000 for the worst. The `⟨k⟩`
   autocorrelation is five times the occupation's, and no amount of reinterpretation changes that
   the production length is too short to adjudicate it.
2. **Arm E carries a positive spin-occupation offset at every rung.** `Z_pool` for the occupation
   sub-test: arm E `+1.9102 / +0.6564 / +1.8810`; arm D `−0.0381 / −0.1607 / +0.4567`. Arm E is
   positive at all three rungs (mean `+1.48`), arm D is not (mean `+0.09`). **No cell fails** — all
   `|Z_pool| < 2.4977` — but a common-mode offset that reproduces across three doublings of `n_tau`
   and sits at 1.5–1.9σ is exactly the shape that would eventually become a real failure. It is
   reported, not dismissed, and it is the strongest argument for the independent point of Q6: a
   criterion that cannot fail arm E today may be under-powered at `m = 12` to see an offset this
   size.
3. **`64_E` occupation heterogeneity.** `Q = 26.101` on 11 dof, `p = 0.0104` — chains scatter wider
   than their errors allow at the 1 % level, with `max|z| = 2.6915` and `Z_pool = +1.9102` both
   passing. This is flagged, not fatal, by design.
4. **`128_D` `max|z| = 2.6478`.** The largest single-chain excursion among cells that pass. Below
   the 3.0781 cut but the closest any passing cell comes to it.
5. **The `M_loc2` and `D_occ` `q` values are the only ones near the old line.** 9 exceedances of
   0.20 across 288 observations, all on those two observables. Under M2′ the strongest cell is
   `64_E` with family-wise `p = 0.279`, and the weakest `128_D` with `p = 0.831` — **no cell
   rejects**. The pooled correlation `corr(ln err_tau, ln err_bin)` is `+0.68…+0.79`, answering
   Task 3's "do not assume estimator differences are independent" in the negative and strongly.

**What does *not* change:** M4 passes everywhere, M7 passes everywhere, the ED comparison of arm E at
the production rung is unaffected (`z = +2.158`), and the `n_tau = 64` lattice bias of ≈ +4.5 % on
`M_loc²` (established in P6-G) is untouched by this revision.

### Q5. Does the `96_E` chain11 anomaly persist?

**It persists as a single-chain M3 excursion; it does not propagate into the corrected gates, and it
does not reproduce at the production rung.**

The anomaly is entirely inside M3, which this stage did not re-derive and must not touch:
`96_E` chain 11 has `M_loc² = 0.32453` against a weighted mean of `0.29581` with error `0.00777`,
i.e. `z = +3.696`; `Q = 32.170` on 11 dof, `p = 7.16e-4`, and the frozen M3 fails the cell. M3 is
retained as FAIL at `96_E`, unchanged.

Three checks on whether it is a property of the chain or of the rung:

| check | result |
|---|---|
| does it reproduce at the production rung for the same chain index and arm? | **No.** `128_E` chain 11 has `z = +0.44` against its own weighted mean, and `p = 0.7953` — the least remarkable chain in that cell |
| does it appear in the corrected M1′ occupation test? | **No.** `96_E` chain 11's `z_paired = −0.3763` — unremarkable |
| does it appear in the corrected M2′? | **No.** `96_E` chain 11's `M_loc2` `q = 0.0480`, `rel_sd = 0.0536`, status OK — its *error* is certified; only its *value* is an outlier |

What remains is a genuine single-chain excursion: per-chain two-sided `p ≈ 2.2e-4`, family-wise over
72 chains ≈ **1.6 %**. That is small enough to keep, and large enough that one draw of it in 72
chains is not surprising. **It is retained as an unexplained single-chain excursion, with the honest
statement that its cause is not identified and that the corrected gates are silent about it.**

### Q6. What independent data are required to validate the new criteria?

**One new point, 12 chains per arm, at `n_tau = 128`, adjudicated under the frozen M1′/M2′ without
re-deriving any threshold.** Recommended point: `x0_y6` (empty-orbital side, where `D_occ` is an
order of magnitude smaller and the `q` distribution is completely untested) — or `x0_y1` if the
`y`-dependence is the more interesting axis.

**What that buys:** the size statement for M1′ occupation and for M2′. The freedom in
`C_MAX_CHAIN = 3.0781` is a Bonferroni normal quantile, not a fitted value, but the `sd(z) = 1`
check and the M2′ bootstrap critical values *are* fitted to the 72 chains, and until a second point
is adjudicated neither has been tested on data it did not see. **Until then the criteria are frozen
on faith in the analytic quantiles, and that must be stated when they are used.**

**What it does not buy:** an independent power statement for the order sub-test (a 12-chain cell at
`N = 32 000` would be needed) and clause (b) power (needs a synthetic test, not sampling).

**What this stage *did* obtain, and it is real:** the P6-C/E1 five-point run is an independent
**power** sample. M1′ retains both recorded true positives —

| point | recorded `z` | corrected `z_paired` | survives 3σ? |
|---|---|---|---|
| `x0.25_y6` (`n_↑ − n_↓ = +0.1475`) | +5.26 | **+3.736** | yes |
| `x1_y6` (recorded −5.64) | −5.64 | **−3.856** | yes |

— and `ρ` stays in `[1.342, 1.656]` across a **277×** range of `τ̂(gap)` (0.98 to 272.6). So the
correction does not simply delete detections: it moves a 5.3σ false positive to a 3.7σ true positive
on data it was not fitted to. **That is power. It is not size, and size is what is owed.**

### Q7. What is the minimum additional computational cost?

Production chain = 19 000 sweeps (`n_therm` 3000 + `n_meas` 16 000). Throughput is measured from the
P6-L1 run ledger, not estimated:

| arm | median ms/sweep at `n_tau = 128` |
|---|---|
| D (`SplitMergeSampler`) | 2.492 |
| E (`ArmE`) | 1.769 |

| package | CPU | wall (sequential) | % of frozen budget |
|---|---|---|---|
| **minimum: 1 point × 12 chains × 2 arms, `N = 19 000`, `n_tau = 128`** | **971 s ≈ 0.27 h** | **≈ 0.28 h** | **6.1 %** |
| plus M2′ bootstrap over the 2 new cells | ≈ 95 s ≈ 2 min | ≈ 2 min | 0.6 % |
| **total, minimum independent validation** | **≈ 1 070 s ≈ 0.30 h** | **≈ 20 min** | **6.7 %** |
| if the order sub-test must also be adjudicated (`N = 32 000`) | 1 636 s ≈ 0.45 h | ≈ 0.47 h | 10.3 % |
| a 5-point Tier-2-shaped scan (12 chains/arm, `n_tau = 128`) | ≈ 4 850 s ≈ 1.35 h | ≈ 1.4 h | 30 % |

Context: P6-L1 consumed **2 823 s of a frozen 15 948 s budget (17.7 %)** at `wall/cpu = 1.041`, i.e.
these runs are effectively single-threaded and the CPU figure is the wall figure. The minimum
validation package costs **less than the diagnosis that motivated it** and about one sixth of what
P6-L1 spent. **Cost is not the binding constraint; authorization is.**

### Q8. Is limited multi-point validation justified?

**Yes — exactly one point, and only one.** Three reasons, in order of weight:

1. **The criteria have no size evidence off the calibration set.** Two of their inputs (`sd(z) = 1`
   and the M2′ critical values) were fitted to the same 72 chains that produced the size statement.
   Task 4 forbids that as a final position. One point at 20 minutes fixes it.
2. **P6-L1 already paid for the alternative.** Its §Q8 answer was that 54 % of Tier-2 points would
   fail M1-or-M2 by construction. Running a map on uncalibrated gates, and then discovering the
   calibration, is the exact sequence this stage exists to end. Repeating it one stage later at one
   point's cost would be an odd economy.
3. **Arm E's un-failing 1.5–1.9σ occupation offset (Q4 item 2)** is the one anomaly whose status
   would be settled by the new point: if it reappears at an independent point it is a sampler
   property and wants chains, not sweeps; if it does not, it was one point's draw.

**A multi-point scan is not justified before that point passes.** The criteria are frozen; the
validation order is one point, then — and only then — the map. Authorizing a scan first would
reproduce the pattern where the size of a gate is discovered after the gate has been used.

---

## 3. Task 1 — what was preserved (evidence)

Task 1 executed before any estimator was run (`results/p6l2_provenance.json`, written
`2026-10-13T05:44:21Z`).

| check | result |
|---|---|
| prior manifests re-verified | **11 of 11 intact** (`p5_baseline`, `p6h_v1/v2`, `p6i_v1/v2`, `p6j_v1/v2`, `p6k_v1/v2`, `p6l1_v1/v2`) |
| manifest entries re-hashed | 3 730 |
| **undeclared changes** | **0** |
| missing files | 0 |
| dataset frozen | **72 `.npz` + 6 sidecars = 78 files**, `expected_npz = 72`, `missing = []`, **`sidecar_mismatches = []`** |
| analysis inputs pinned | `results/p6l1_analysis.json` sha256 `d8b23eec…fd798`; `config/p6l1_tier1.json`; `docs/P6_L1_ed_oracle.json`; `tools/p6l1_analyze.py` |
| frozen criteria pinned | `docs/P6_K_production_criteria.md` sha256 `42ce41ae…1ecb9`, 25 973 bytes — unchanged |
| P6-L1 documents pinned | `docs/P6_L1_design.md`, `docs/P6_L1_decision_report.md`, `docs/P6_L1_statistical_validation.md` — all unchanged |

**The original M1 and M2 text is preserved and hashed; no historical acceptance criterion or
verdict was overwritten.** The revised criteria live in a separate artifact with their own
calibration/validation split recorded.

**Provenance gap this stage closes, and one it cannot.** The P6-K-era baseline checker cannot see
files under `docs/`, so all 35 P6-era criteria and decision documents were unprotected. This stage
extends the manifest to the four `docs/P6_L2_*.md` deliverables through
`checkpoints/P6_L2_manifest/` (v1 and v2). It does **not** retrofit protection to the earlier
documents — that is a baseline-checker change, and it remains outstanding.

---

## 4. What this stage did not do

Explicitly, so that nothing here is read as broader than it is:

* **No Monte Carlo sampling of any kind.** Zero sweeps. Every result comes from the frozen 72
  chains or from the pre-existing P6-C/E1 five-point run.
* **No relabelling.** P6-L1 is still FAIL/BLOCKED. No cell was promoted to PASS by the re-adjudication.
* **The remaining Tier-1 cells were not executed**; Tier-2 validation was not launched; no P7 phase
  map was produced.
* **M3, M4, M5 and M7 were not re-derived.** The M3 failure at `96_E` is retained verbatim.
* **`AUTONOMOUS_PROGRESS.md` was not edited.**
* **No physical claim is made anywhere in this stage.** Everything is a statement about gates.

---

## 5. Status

**STOP.** The authorized work is complete and reproducible: M1 and M2 are diagnosed and measured,
M1′ and M2′ are specified and frozen, the 72 chains are re-adjudicated as a diagnostic only, and the
historical record is intact with zero undeclared changes.

**M1′ and M2′ are frozen but not cleared for use.** The next action, if the user authorizes one, is
the single independent point of Q6 at ≈ 20 minutes CPU — not a scan, and not a re-run of anything
already executed.

Nothing was launched. No simulation was started.
