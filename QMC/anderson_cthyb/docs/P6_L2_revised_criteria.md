# P6-L2 — Revised criteria M1′ and M2′ (FROZEN)

**Status:** FROZEN at the P6-L2 decision gate, 2026-10-13.
**Authority:** this document replaces the M1 and M2 clauses of
`docs/P6_K_production_criteria.md` §6 for all work *after* P6-L2. It does **not** retroactively
change anything: `docs/P6_K_production_criteria.md` is byte-identical to its recorded hash and the
P6-L1 verdict under the original M1/M2 stands as recorded.
**Executable statement:** `tools/p6l2_readjudicate.py`. Where this document and that file disagree,
**this document is normative and the file is a bug.**
**Diagnostic basis:** `docs/P6_L2_M1_analysis.md`, `docs/P6_L2_M2_analysis.md`.

---

## 0. The two defects being repaired

| gate | defect | measured |
|---|---|---|
| M1 | the spin-difference denominator `hypot(σ_up, σ_dn)` assumes `Cov(n_↑, n_↓) = 0`; it is the one place in this model where that is false | `ρ = σ_pair/σ_hypot` = 1.2901–1.6301 over 72 chains, and 1.3420–1.6560 over 5 independent points; the frozen 3σ is an effective **2.19σ**; `sd(z_hypot) = 1.4076 ± 0.1181` (3.45σ from 1) |
| M2 | a 20 % "agreement" tolerance applied per observation 48 times and read as a per-cell verdict | the 20 % sits at **p96.9** of its own statistic; per-cell size **0.782**, matching `1 − (1 − 0.0312)^48 = 0.782` |

Both defects are present in the accepted historical record, not introduced by P6-L1.

## 1. Design principles

Three rules govern everything below, and each one is a response to a specific failure.

**P1 — An instrument failure is never a physics failure.** If a test's denominator cannot be
certified, the test returns **INCONCLUSIVE**. It does not return FAIL, and it does not return PASS.
The frozen M2 reported "your error bar is not converged" in the vocabulary of "your physics failed",
and under frozen §6.1 that invalidated a map point.

**P2 — Every threshold is a quantile of a measured null, or it is justified by a derivation that
fits on one line.** No tolerance is carried on the strength of looking reasonable. The frozen M2's
0.20 had no derivation and sat inside its own noise.

**P3 — Multiplicity is counted, not waved away.** Every criterion states the family over which it
controls an error rate, and the number of tests in that family.

## 2. Gate M1′ — spin symmetry

### 2.1 Scope

Per **cell**, per **sub-test** `s ∈ {occupation, order}`. The two sub-tests are evaluated and
reported separately and may reach different verdicts; a combined verdict is the worse of the two,
with INCONCLUSIVE outranking PASS and FAIL outranking INCONCLUSIVE for the purposes of §6.1.

| sub-test | series `u` | series `d` |
|---|---|---|
| `occupation` | `l_up / β` | `l_dn / β` |
| `order` | `k_up` | `k_dn` |

### 2.2 Statistic

For each chain `i = 1 … m` (`m = 12`):

```
σ̂_i   = the error of the paired difference series (u_i − d_i), from statistics.estimate,
        which is τ_int-aware and binning-aware by construction and assumes no independence
z_i   = (ū_i − d̄_i) / σ̂_i
```

**The paired estimator is mandatory.** `hypot(σ_u, σ_d)` is forbidden wherever the two series are
draws from the same Markov chain, which is always here. The explicit covariance form
`Var(gap) = Var(ū) + Var(d̄) − 2 Σ_s γ_ud(s)` is permitted as a cross-check and must agree with the
paired form to within 1 %; measured agreement over 72 chains is `3.125e-05` relative, i.e. one
sample's weight.

Cell statistics:

```
max|z|  = max_i |z_i|                     (catches one defective chain)
Z_pool  = (Σ_i z_i) / √m                  (catches a uniform offset too small for any single chain)
Q       = Σ_i z_i²   vs  χ²_{m-1}         (heterogeneity: reported, not fatal)
```

### 2.3 Null hypothesis

`H0: E[ū_i − d̄_i] = 0` for every chain `i` — exact spin symmetry. Under `H0` and independent
chains, `z_i ~ N(0,1)` approximately, so `Z_pool ~ N(0,1)` and `Q ~ χ²_{m−1}`.

The approximation is checked, not assumed: over the 72 chains, `sd(z) = 1.0223 ± 0.0858` for the
occupation sub-test (0.26σ from 1) and `0.9865 ± 0.0827` for the order sub-test.

### 2.4 Significance level and multiple testing

Per cell, `α_cell = 0.05`, allocated by Bonferroni:

```
α_subtest = α_cell / 2          = 0.025      (2 sub-tests)
α_stat    = α_subtest / 2       = 0.0125     (2 statistics: max|z| and Z_pool)
c_m       = Φ⁻¹(1 − α_stat/m)   = 3.0781     (m = 12)
z_crit    = Φ⁻¹(1 − α_stat/2)   = 2.4977
```

Total per-cell FWER `≤ 2 × (0.0125 + 0.0125) = 0.05` by the union bound. Bonferroni rather than
Šidák is used deliberately: the `m` chains are independent but the two sub-tests of one chain are
not, and Bonferroni does not need them to be.

**Across cells** (the 2-D map): Benjamini–Hochberg at FDR 0.05 across the cell-level p-values, per
sub-test, over the declared point set. A single point judged alone uses `α_cell = 0.05` and this
must be stated when it is done.

### 2.5 Minimum effective sample requirement

The sub-test is **admissible** iff for **every** chain

```
rel_sd(σ̂_i) = ½·√( 2(2W_i + 1)/N + 2/n_eff,i )  ≤  0.15
```

**Derivation of 0.15** (so the number is auditable rather than preferred): with `σ̂` known to
relative precision `r`, a nominal 3σ cut is really somewhere in `3(1 ∓ r)`. At `r = 0.15` that is
2.55σ…3.45σ, and over the 24 tests of one cell the family-wise false-alarm rate therefore lies
between 0.010 and 0.20. Beyond `r = 0.15` the phrase "three sigma" stops having a cell-level
meaning.

### 2.6 Decision rule

| condition | verdict |
|---|---|
| any chain fails §2.5 | **INCONCLUSIVE** — report the required `N` (§2.7) |
| else `max\|z\| > c_m` or `\|Z_pool\| > z_crit` | **FAIL** |
| else | **PASS** |

`Q` with `p < 0.05` is reported as a **heterogeneity flag**: the chains disagree with each other
more than their errors allow. It does not by itself fail the gate. Interpretations differ and both
are legitimate: with `max|z|` and `|Z_pool|` both passing, a large `Q` means the chains scatter
wider than their quoted errors even though no single one and no common offset is significant.

### 2.7 Reporting an INCONCLUSIVE

INCONCLUSIVE is never a dead end. It must be accompanied by the sweep count at which the chain would
become admissible, from the measured `τ̂`:

```
N_required ≈ 2 τ̂ · ( 11 / (4 r²) )        with r = 0.15
```

and the current `N`. A stage that returns INCONCLUSIVE without this number has failed to do its job.

## 3. Gate M2′ — certification of the reported errors

M2′ answers one question: **may the quoted error bars be believed?** Its outputs are
CERTIFIED / UNCERTIFIED / INCONSISTENT. None of the three is a statement about the physics.

### 3.1 Scope

Per **cell**, for every observable any gate relies on. The mandatory set is
`{M_loc2, n_up, n_dn, D_occ}`; any gate that uses another series must add it.

### 3.2 Clause (a) — can the error be certified at all?

```
CERTIFIED_observable  iff  for every chain, rel_sd(σ̂) ≤ 0.15      (§2.5, same bar and derivation)
```

### 3.3 Clause (b) — do the two estimators agree beyond noise?

```
q = |err_tau − err_bin| / err_bin
t = q / s,   s from the cell's own joint block bootstrap null      (§3.4)
```

The cell's statistic is `max|t|` over its `4m` tests. The cell **fails clause (b)** iff

```
p_cell = P( max|t*| ≥ max|t|_observed )  ≤  0.05,     max|t*| from the cell's own null
```

**The criterion is the p-value, not a number.** The null's p95 varies from cell to cell (3.132 to
3.426 here) and the arm-D maximum does not transfer as a hard constant — at `boot = 40` it held
across arms, at `boot = 300` it did not. Any implementation that hard-codes a `q` or `t` threshold is
wrong.

### 3.4 The null — procedure, specified

The null must be built by **the joint block bootstrap**, and it must be built this way:

1. One **common block index per replicate**, applied to all tested channels. The observables are
   functions of the same configurations; resampling them independently destroys the dependence
   under test.
2. Block length `b = ceil(4 τ̂)` from the chain's own reference series.
3. `q*` and `t*` recomputed through `statistics.estimate` on each resampled series — the estimator
   pipeline, not a model of it.
4. `≥ 200` replicates; `boot = 300` is what the calibration used.
5. The cell's null is the distribution of `max|t*|` over its `4m` tests.

**Do not use the closed-form sum-of-variances null.** It over-states the spread of `q` by a factor
of 1.8–3.8 (`docs/P6_L2_M2_analysis.md` §5.1), because `err_bin` is selected by the plateau rule to
be *close to* `err_tau`, so `q` is the residual of a selection rule and not a difference of
independent errors. `statistics.null_sd_analytic` is retained for diagnostics only.

**Known property of this bootstrap.** The block resampling shrinks `τ̂` and biases the null's
*location* low by ≈ 26 %. The *tail* is unaffected (standardized `t` p95 matches the observed to
within 3 %), and only the tail sets a threshold. Consequently: `q` quantiles below p90 must not be
quoted from the bootstrap, and any use of the bootstrap as a location estimate is forbidden.

### 3.5 Decision rule

| condition | verdict | meaning |
|---|---|---|
| clause (a) fails on any chain | **UNCERTIFIED** | a stated *statistical* shortfall: report required `N` per §2.7 |
| clause (a) holds, clause (b) fails | **INCONSISTENT** | the two estimators disagree beyond noise at an adequate sample size — this indicates a defect in the estimator or the chains, not a shortfall |
| both hold | **CERTIFIED** | the quoted errors may be used |

### 3.6 Minimum effective sample requirement

Clause (a)'s bar is §2.5's. The measured minimum `N` per observable, from the truncation ladder
(`results/p6l2_m2_power.json`), is: `M_loc2` 2000, `D_occ` 2000, `n_up` 4000, `n_dn` 8000,
occupation gap 16000, order gap **none**. These are properties of `(1, 6)` and must be re-measured
at a new point rather than transferred.

## 4. Precedence and interaction

If M2′ is **UNCERTIFIED** for an observable, any gate whose statistic divides by that observable's
error returns **INCONCLUSIVE** — not FAIL, not PASS. This is principle P1 and it is the single most
important rule in this document.

If M2′ is **INCONSISTENT**, the stage **STOPs**: the error estimator itself is unreliable and no
downstream verdict has meaning.

## 5. Consequences for the order observable, stated as a statistical shortfall

The order sub-test is INCONCLUSIVE at `N = 16 000` on all six cells, because the `⟨k⟩` difference
series has `τ̂_int` median 127.7 (max 435.7) and `n_eff` median 63 (min 18). This is a **statistical
shortfall of the sweep count**, declared as such, and the project rule permits it to be addressed by
more sweeps only on those terms. The measured requirement is

```
N ≥ 2 τ̂ · (11 / (4·0.15²)) ≈ 2 · 127.7 · 122.2 ≈ 31 200         (median chain)
```

so **`N = 32 000`** is the recommended minimum for any run whose order sub-test is to be adjudicated,
and ≈ 48 000 for the worst chain in the current set. `N = 16 000` remains sufficient for the
occupation sub-test and for every M2′ tested observable, with the occupation gap certified only at
the full length and with little margin (`rel_sd = 0.1061` against 0.15).

## 6. Validation status of these criteria, and what is still owed

Task 4 requires the criteria to be frozen **before** independent validation, and forbids using the
same 72 chains as both calibration and validation evidence. The split actually used:

| role | evidence | what it does and does not establish |
|---|---|---|
| **calibration** | the 72 chains (6 cells × 12 chains, one point `(1,6)`) | sets `ρ`, the `sd(z)` calibration, the M2 `q` distribution, and the bootstrap critical values |
| **independent validation — power** | the P6-C/E1 five-point run (10 chains, 5 points, 4 of them not in the 72) | M1′ retains both recorded true positives (−5.639 → −3.856; +5.256 → +3.736); `ρ ∈ [1.342, 1.656]` across a 277× range of `τ` |
| **independent validation — size** | **not yet obtained** | nothing here validates M1′'s false-alarm rate on data the criteria were not fitted to |

**This is an honest gap and it is the main thing the criteria still owe.** The 72 chains calibrate
*and* provide the size statement, which Task 4 forbids as a final position. The thresholds are
analytic normal quantiles rather than fitted values, which limits the exposure, but the `sd(z) = 1`
check and the M2 bootstrap critical values are both fitted to those 72 chains.

**Minimum independent data required (see `docs/P6_L2_decision_report.md` §Q6):** one additional
point, `x0_y6` or `x0_y1`, sampled at `n_tau = 128` with 12 chains per arm, adjudicated under
frozen M1′/M2′ without re-deriving any threshold. That is 2 cells × 12 chains = 24 chains,
≈ 456 000 sweeps.

## 7. Explicitly not changed

* `docs/P6_K_production_criteria.md` — byte-identical to its recorded hash
  `42ce41ae4bb24a5a966ec84bd8b5846b8b9e244f07b08eecca31ac1db411ecb9`. M1 and M2 remain the frozen
  gates **for the P6-L1 dataset**; M1′/M2′ apply only to work after P6-L2.
* The P6-L1 verdict (`FAIL` for the executed scope, `BLOCKED` for the unexecuted points).
* M3, M4, M5, M7 — unchanged, and not re-derived here. In particular the **M3 failure at `96_E`**
  is retained and is not touched by this revision.
* `AUTONOMOUS_PROGRESS.md` — not edited.
* Every prior manifest. No historical acceptance criterion or verdict was overwritten.
