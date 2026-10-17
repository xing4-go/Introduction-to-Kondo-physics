# P6-L2 — Task 2: reconstruction and correction of gate M1

**Stage:** P6-L2 (diagnose and correct the statistical miscalibration of M1 and M2).
**Scope of this document:** Task 2 only — reconstruct M1, replace its spin-difference uncertainty with
a covariance-aware and autocorrelation-aware estimator, and measure what changes.
**Evidence:** `results/p6l2_m1.json` (analysis), `results/p6l2_m1_power.json` (out-of-sample power
check), `tools/p6l2_m1.py`, `tools/p6l2_m1_power.py`.
**New sampling:** none. Every number below comes from the frozen 72-chain dataset
(`results/p6l1_x1_y6_ntau{64,96,128}_{D,E}_ch00..11.npz`) or from the pre-existing P6-C/E1 five-point
run (`results/p6_e1_*.npz`).

---

## 1. The frozen gate, stated exactly

`docs/P6_K_production_criteria.md` M1, verbatim in force:

> per chain and pooled, `|n_up − n_dn| ≤ 3σ` with `σ = hypot(σ_up, σ_dn)` from `statistics.estimate`,
> and likewise `|⟨k_up⟩ − ⟨k_dn⟩| ≤ 3σ`.

Two things in that sentence are load-bearing and both are examined here: the **statistic**
(`n_up − n_dn`) and the **denominator** (`hypot(σ_up, σ_dn)`).

The denominator is the error of a difference computed as if the two terms were independent.
It is `sqrt(σ_up² + σ_dn²)` — the `+` is correct algebra only when `Cov(n_up, n_dn) = 0`. The
observable being tested is the one place in this model where that covariance is guaranteed to be
large and negative: `n_↑` and `n_↓` are anticorrelated because the total charge is a slow,
fluctuating quantity, so an excursion of one spin's occupation is partly compensated by the other.
M1 is a test of the local moment, and `hypot` assumes away precisely the correlation that defines
it.

## 2. Task 2a — exact reproduction of the recorded failures

Before anything is corrected, the failures the frozen gate produced must be reproduced exactly, so
that "the corrected gate changes this" is a statement about the gate and not about a re-run.

`tools/p6l2_m1.py` recomputes M1 from the raw trajectories and asserts every per-chain `z`, order
gap and `σ` against `results/p6l1_analysis.json` to 1e-9 (values) and 1e-12 (errors).

```
exact reproduction of P6-L1's frozen M1: True
  x1_y6_ntau64_D   frozen pass=True  reproduced pass=True  failing=[]
  x1_y6_ntau64_E   frozen pass=False reproduced pass=False failing=['chain11', 'chain4']
  x1_y6_ntau96_D   frozen pass=True  reproduced pass=True  failing=[]
  x1_y6_ntau96_E   frozen pass=True  reproduced pass=True  failing=[]
  x1_y6_ntau128_D  frozen pass=False reproduced pass=False failing=['chain10']
  x1_y6_ntau128_E  frozen pass=False reproduced pass=False failing=['chain8']
```

Three failing cells, four failing chains, same chains, same magnitudes. The reproduction is exact
and is the precondition for the rest of this document.

## 3. The corrected statistic

Three estimators are computed for every chain. They are not alternatives; they are one estimator
computed three ways, and the agreement between them is itself a check.

| route | construction |
|---|---|
| **frozen** | `σ_hypot = hypot(σ_up, σ_dn)` from the two level series |
| **paired** | `σ_paired` = the `τ_int`/binning error of the *difference series* `l_up − l_dn`, via `statistics.estimate` |
| **covariance** | `Var(gap) = Var(ū) + Var(d̄) − 2·Σ_s γ_ud(s)`, an explicit lag sum, with the same Sokal window for all three terms |

The paired route needs no independence assumption at all: the correlation is inside the series that
is handed to the error estimator. The covariance route writes the correlation out explicitly as
`γ_ud(s)`, the lag-s cross-covariance, summed with the same window. The lag loop is deliberately
explicit rather than an FFT, so the leading/lagging direction is checkable by eye.

**The two corrected routes agree exactly.** Their relative disagreement over all 72 chains is
`3.125e-05` at the median, at the 95th percentile, and at the maximum — that number is `1/32000`,
one sample's weight, and is indistinguishable from round-off. The identity
`Var(gap) = Var(ū) + Var(d̄) − 2 Cov` is confirmed independently by the residual of the
decomposition, whose maximum absolute value over 72 chains is `2.28e-05` in units of the variance
itself.

## 4. Task 2b — the decisive calibration check

The comparison does not need an oracle, a benchmark or a single new sweep. Under the null
hypothesis "the spin symmetry holds", the statistic `z = gap/σ` must have standard deviation 1 if
and only if `σ` is the true standard deviation of `gap`. So the spread of `z` across chains is a
direct measurement of the denominator's correctness.

| sub-test | statistic | `sd(z)` over 72 chains | `se` | dev. from 1 | exceed 3σ | max abs z |
|---|---|---|---|---|---|---|
| **occupation** | frozen `hypot` | **1.4076** | 0.1181 | **+3.45σ** | **4** | 3.7826 |
| **occupation** | **paired** | **1.0223** | 0.0858 | +0.26σ | **0** | 2.6915 |
| order | frozen `hypot` | 1.0366 | 0.0870 | +0.42σ | 0 | 2.6124 |
| order | paired | 0.9865 | 0.0827 | −0.16σ | 0 | 2.7193 |

**The data reject `sd(z_hypot) = 1` for the occupation sub-test at 3.45σ.** The paired denominator
lands on 1 within a quarter of a standard error. Four chains exceed 3σ where a correctly sized
denominator predicts 0.19; the paired estimator produces none.

The same table also shows where the defect is **not**. The order sub-test is fine under the frozen
denominator (`sd = 1.0366`, 0 exceedances). Only the occupation pairing is miscalibrated. An
earlier reading of P6-L1 attributed the failures to two causes; this measurement reduces them to
one.

The per-cell values (12 chains each, so `se(sd) ≈ 0.21`) are consistent with this and are reported
in `results/p6l2_m1.json → per_cell`; they scatter as their sample size requires
(`sd_z_paired` 0.76 … 1.43) and are not individually significant.

## 5. The mechanism, in one cause

The ratio `ρ = σ_paired / σ_hypot` measures by how much the frozen denominator understates the
truth:

| quantity | min | median | max |
|---|---|---|---|
| `ρ`, occupation, 72 chains | 1.2901 | **1.3724** | 1.6301 |
| `ρ`, order, 72 chains | 0.6859 | 1.0870 | 1.4678 |
| `r_long_run`, occupation | −0.8688 | −0.7245 | −0.5743 |
| lag-0 Pearson `r(n_up, n_dn)` | −0.2882 | −0.2633 | −0.2337 |
| covariance's share of `σ_gap²` | 36.47 % | 41.63 % | 45.82 % |

Three observations.

**The `hypot` denominator is too small by 29–63 %.** The frozen 3σ cut is, on the occupation
sub-test, an effective **2.19σ** cut (`3 / 1.3724`). That is the whole of the miscalibration.

**"Anticorrelation" and "the spin mode is slower" are one fact, not two.** Because
`Var(gap) = Var(ū) + Var(d̄) − 2 Cov` is an identity, a negative `γ_ud` both raises `Var(gap)` and
lengthens `gap`'s integrated autocorrelation time; `τ_gap` (median 26.2) exceeds `τ_up` (median
15.8) and `τ_dn` (median 16.9) for the same reason. P6-L1 recorded these as two contributing
mechanisms; they are two readings of one covariance term, which supplies **41.6 % of `σ_gap²`**
(median). Reporting them separately double-counts.

**P6-L1's lag-0 ratio was not a correlation and went below −1.** The frozen record's
`Var(gap)/Var(sum) = 1.26` and its implication `r < −1` came from a ratio of lag-0 variances that
is not bounded by ±1. The properly normalised long-run correlation `r_long_run` is **inside
[−1, 1] on all 72 chains** and has a median of −0.72, much stronger than the lag-0 Pearson
−0.26. The spin anticorrelation is *larger* than the earlier reading suggested, once it is
measured correctly.

## 6. Finite-chain uncertainty, and a defect found in my own first attempt

The correction is only credible if the corrected `z`'s are not merely a rescaling of noise. Two
independent estimates of the sampling spread of `σ̂_gap` were computed per chain:

* **analytic (Wolff)**, `rel_sd(σ̂) = ½·√(2(2W+1)/N + 2/n_eff)` — used as primary;
* **block bootstrap** of the difference series — used only as a cross-check on the spread.

| quantity | median | range |
|---|---|---|
| analytic `rel_sd(σ̂_gap)` | 0.1075 | 0.0794 – 0.1478 |
| bootstrap `rel_sd(σ̂_gap)` | 0.0814 | 0.0640 – 0.1183 |
| analytic / bootstrap spread ratio | 1.306 | — |

**The first version of this bootstrap was biased and it took a control to see it.** Resampling
non-overlapping blocks with replacement zeroes the between-block correlation, so the resampled
autocovariance is `ρ*(s) ≈ ρ(s)·(1 − s/L)`. With the usual block rule `L ≈ 4τ` and a Sokal window
`W ≈ 5–6τ`, the estimator's own sum is truncated, and the recovered `σ` comes out low. Verified on
a known case (AR(1), `φ = 0.96`, `τ_true = 24.5`, `N = 16000`):

| `L/τ` | 2 | 4 | 8 | 12 | 20 |
|---|---|---|---|---|---|
| recovered / true `σ` | 0.7321 | 0.8400 | 0.9058 | 0.9458 | 0.9606 |
| `τ̂*` | 15.21 | 20.40 | 23.83 | 25.58 | 26.42 |

against an observed `τ̂ = 28.93`. The bias is a **location** bias: the shrinkage factor is nearly
constant across replicates, so the bootstrap's *spread* is usable while its *location* is not
(measured location ratio over the 72 chains: median 0.734, range 0.674 – 0.786). This is why the
bootstrap is used only for the spread and the analytic route carries the reported uncertainty, and
it is recorded in the docstring of `tools/p6l2_m1.py::block_bootstrap_sigma` rather than quietly
dropped.

**The four frozen failures under the corrected denominator:**

| cell | chain | `z_hypot` | `z_paired` | `rel_sd(σ̂)` | 1-sd band on `z_paired` | 2-sd band |
|---|---|---|---|---|---|---|
| `128_D` | chain10 | −3.535 | **−2.648** | 0.0994 | [−2.41, −2.94] | [−2.21, −3.30] |
| `128_E` | chain8 | +3.354 | **+2.292** | 0.1271 | [2.03, 2.63] | [1.83, 3.07] |
| `64_E` | chain4 | +3.783 | **+2.691** | 0.1001 | [2.45, 2.99] | [2.24, 3.36] |
| `64_E` | chain11 | +3.479 | **+2.588** | 0.1012 | [2.35, 2.88] | [2.15, 3.24] |

At the point estimate **none of the four reaches 3σ**, and **none reaches 3σ within one standard
deviation of the uncertainty in `σ̂`** — the 1-sd bands top out at 2.94–2.99. They do reach 3σ at
two standard deviations (bands to 3.07–3.36). This is stated as what it is: the four failures are
removed decisively at the point estimate and are not removed beyond any doubt at 2σ. The
reproducible statement is that the corrected statistic puts them at 2.29–2.69σ, and that 2σ is the
boundary at which they would return.

## 7. Cross-chain and finite-chain variability as competing explanations

Both were investigated as alternative explanations of the four failures, and both are rejected:

* **Cross-chain variability.** `ρ` is tightly distributed (sd 0.0704 about a median of 1.3724,
  range 1.2901–1.6301 over 72 chains). A constant denominator correction would be wrong by at most
  ±19 %, and the *sign* of the correction is the same on every chain. Chain-to-chain scatter in `ρ`
  cannot produce a 3.5σ excursion from a 2.19σ cut.
* **Finite-chain uncertainty in `σ̂`.** The corrected `z`'s are stable against the measured
  uncertainty in `σ̂` (§6): the 1-sd bands exclude 3σ.

What is *not* claimed: that the four chains are physically symmetric. The corrected test does not
reject symmetry in them; it does not establish it either. Their corrected `z`'s (2.29–2.69) are the
largest in the dataset, and the reason they are no longer failures is that the frozen cut was
2.19σ, not that the chains are clean.

## 8. Task 4 support — out-of-sample power, on data M1′ was not fitted to

Correcting a too-small denominator necessarily weakens a test. The question that decides whether
the correction is acceptable is whether M1′ still catches the failures M1 was credited with
catching. Those are recorded in the accepted record as **−5.64σ at (1.00, 6)** and **+5.26σ at
(0.25, 6)**, both at P6-C/E1 points — and the P6-C/E1 five-point run is a *different* dataset:
different chains, different seeds, a different sampler configuration, two chains of 16 000 samples
at each of five points, four of which the 72-chain dataset does not contain at all.

`tools/p6l2_m1_power.py` recomputes the pooled statistics from `results/p6_e1_*.npz`:

| point | `n_up` | `n_dn` | gap | `ρ` | `z_hypot` | `z_paired` | `τ_int(gap)` | `n_eff` |
|---|---|---|---|---|---|---|---|---|
| (0.25, 6) | 0.5511 | 0.4036 | +0.14752 | 1.4069 | **+5.256** | **+3.736** | 33.7 | 475 |
| (0.50, 6) | 0.4976 | 0.5016 | −0.00405 | 1.4121 | −0.754 | −0.534 | 1.0 | 16256 |
| (1.00, 3) | 0.8094 | 0.7692 | +0.04016 | 1.6560 | +1.334 | +0.805 | 187.3 | 85 |
| (1.00, 6) | 0.7194 | 0.9120 | −0.19252 | 1.4624 | **−5.639** | **−3.856** | 272.6 | 59 |
| (0.00, 1) | 0.2941 | 0.2927 | +0.00133 | 1.3420 | +0.175 | +0.131 | 1.8 | 8965 |

**Both recorded true positives are reproduced** (−5.639 vs the recorded −5.64; +5.256 vs +5.26;
differences +0.001 and −0.004) **and both survive the correction** at +3.736 and −3.856. The
correction costs power — a factor of `1/ρ ≈ 0.70` — and the failures it was built to detect are
still detected.

The same five points measure `ρ` where the 72 chains cannot. Over the five points,
**`ρ ∈ [1.3420, 1.6560]`, median 1.4121**, across a **277× range of `τ_int(gap)`** (0.98 to 272.6)
and occupancies from 0.29 to 0.81. Combined with the 72 chains, `ρ` is measured on 6 distinct
point-configurations and never falls below **1.29**. That is the evidence for the design decision
in `docs/P6_L2_revised_criteria.md` that M1′ estimates its own `σ` per chain rather than carrying a
constant: a constant would have to be at least 1.29 to be safe, and the spread shows it is not
needed.

**This dataset is a power sample, not a size sample.** Two of its ten chains carry the defect it was
selected for, so the spread of `z` over those chains says nothing about the criterion's false-alarm
rate. The size calibration is the 72 chains (§4), and the two roles are kept separate exactly as
Task 4 requires.

## 9. What the two sub-tests actually have to work with

The occupation and order sub-tests are not in the same statistical position, and the corrected
criteria separate them. Measured on the 72 chains, for the **difference series** each sub-test is
built on:

| sub-test | `τ_int(gap)` median (max) | `n_eff` median (min) | window max (ceiling 1600) | `q` median | chains with `q > 0.20` |
|---|---|---|---|---|---|
| occupation | 26.2 (49.8) | 305 (161) | 299 | 0.0809 | 5 / 72 |
| **order** | **127.7 (435.7)** | **63 (18)** | **2615** | **0.3199** | **59 / 72** |

The order observable `⟨k⟩` is the local-moment order parameter and it is very slow: its
autocorrelation time is about **five times** the occupation's, so at 16 000 sweeps it carries a
median of **63 effective samples** and as few as 18, and on 3 of 72 chains its Sokal window exceeds
the `N/10` ceiling outright. Its two error estimators disagree by a median of 32 %.

**This is a genuine statistical shortfall, not a threshold artifact**, and it is stated as such per
the project rule that more sweeps may fix a shortfall only when the shortfall is stated as
statistical. The order sub-test is therefore not corrected into passing; it is corrected into
**INCONCLUSIVE** at 16 000 sweeps, with the sweep count it would need
(`docs/P6_L2_revised_criteria.md` §5, and the measured minimum-N curve in
`results/p6l2_m2_power.json`).

By contrast the occupation difference series is certifiable at the production length, but with
little margin: `rel_sd(σ̂) = 0.1061` against the 0.15 bar, and the truncation ladder finds it
certifiable only at `N ≥ 16 000`. Doubling the production length would take it to ≈ 0.075. This is
recorded as a limitation, not a defect.

## 10. Limitations of this task

1. **All 72 chains are at one point**, `(1, 6)`. `ρ` is measured at six point-configurations only
   because the P6-C/E1 run is added; nothing here measures `ρ` at a point that is both in the
   production regime and away from `(1,6)`.
2. **The four removed failures are not proven symmetric**, only not rejected (§7).
3. **The finite-chain correction is 2σ-deep, not deeper** (§6).
4. **The order observable's shortfall is not fixed here**, and cannot be without more sweeps.
5. **The bootstrap location bias** (§6) is documented and worked around, not eliminated. A
   block-length-adaptive or stationary bootstrap would remove it; neither is implemented.
6. **The P6-C/E1 true positives are of a different *kind* from the corrections being validated.**
   They are sampler defects from an older configuration; M1′ catches them, which is what matters
   for power, but they do not validate M1′'s false-alarm behaviour, which only the 72 chains do.
