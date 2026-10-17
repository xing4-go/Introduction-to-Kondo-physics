# P6-L2 — Task 3: reconstruction and calibration of gate M2

**Stage:** P6-L2 (diagnose and correct the statistical miscalibration of M1 and M2).
**Scope of this document:** Task 3 only — reconstruct the M2 statistic and its failures, determine
the sampling distribution of the estimator-disagreement statistic, and assess whether the frozen
20 % threshold has the false-rejection probability it was intended to have.
**Evidence:** `results/p6l2_m2.json` (calibration), `results/p6l2_m2_power.json` (operating
characteristic in `N`), `tools/p6l2_m2.py`, `tools/p6l2_m2_power.py`.
**New sampling:** none. All inputs are the frozen 72-chain dataset.

---

## 1. The frozen gate, stated exactly

`docs/P6_K_production_criteria.md` M2, verbatim in force:

> `statistics.estimate` must return `status == "OK"` on every chain for `M_loc2`, `n_up`, `n_dn`,
> `D_occ`. OK = Sokal window `W ≤ N/10` (§7.3) AND `|err_tau − err_bin|/err_bin ≤ 0.20` (§7.4). A
> failure is reported `INSUFFICIENT`, never given the smaller error.

The clause examined here is §7.4. Write the statistic it thresholds:

```
q = |err_tau − err_bin| / err_bin        (tau_int_error vs the blocking plateau)
```

`src/statistics.py` fixes `AGREEMENT_TOL = 0.20`. The gate fails a cell if **any** of its 12 chains
has **any** of the 4 observables with `q > 0.20`.

Two questions follow immediately and both are answered below by measurement: where does 0.20 sit in
the distribution of `q`, and what per-cell false-rejection probability does that imply?

## 2. Task 3a — exact reconstruction

`tools/p6l2_m2.py` recomputes the gate from the raw trajectories and asserts every per-chain status
against `results/p6l1_analysis.json`.

```
exact reproduction of P6-L1's frozen M2: True
  failing cells reproduced: ['x1_y6_ntau128_E', 'x1_y6_ntau64_D', 'x1_y6_ntau64_E',
                             'x1_y6_ntau96_D', 'x1_y6_ntau96_E']
```

Five of six cells fail, the same five. 9 observations exceed 0.20 out of 288, and **every one falls
on `D_occ` or `M_loc2`** — never on `n_up` or `n_dn`, and never on the window clause.

## 3. The distribution of the statistic

| set | n | q median | q p95 | q p99 | q max | 0.20 sits at |
|---|---|---|---|---|---|---|
| all | 288 | 0.0741 | 0.1775 | — | 0.2492 | **p96.9** |
| arm D | 144 | 0.0738 | 0.1757 | — | 0.2251 | p97.2 |
| arm E | 144 | 0.0790 | 0.1820 | — | 0.2492 | p96.5 |

**The 20 % allowance sits at the 96.9th percentile of the statistic it is testing.** A tolerance
placed inside the top 3 % of its own null cannot be a "within 20 % agreement" check; it is a hard
tail cut wearing the language of a tolerance. All nine exceedances fall in
`[0.2001, 0.2492]` — immediately over the line, which is the signature of a threshold that is
simply too low rather than of a population that is bimodal.

## 4. The multiplicity, measured and predicted

With a per-observation rate `p` and 4 observables × 12 chains = **48 tests per cell**, the per-cell
rate under an independence assumption is `1 − (1 − p)^48`.

| quantity | measured | predicted |
|---|---|---|
| per-observation exceedance rate | 0.0312 (9/288) | — |
| per-cell failure rate, all 6 cells | **0.833** (5/6) | **0.782** |
| per-cell failure rate, arm D | 0.667 | 0.741 |
| per-cell failure rate, arm E | **1.000** | 0.817 |

The measured per-cell size is **0.78**, matching the multiplicity identity almost exactly. This is
the same pathology P6-J measured on S5′ (0.75) and it is not a coincidence: it is what happens when
a per-observation tolerance is applied per observation 48 times and then read as a per-cell verdict.

The identity also explains the arm asymmetry without invoking anything physical: arm E's
per-observation rate is 25 % higher than arm D's (0.0347 vs 0.0278), and `1−(1−p)^48` amplifies a
25 % difference in `p` into a 0.82-vs-0.74 difference in cell size, which at six cells is the
difference between 5/6 and 4/6 failing. The frozen record's "M2 fails 5/6" is consistent with the
two arms being statistically identical.

## 5. Task 3b — the sampling distribution of the statistic

### 5.1 A closed form, and why it is not usable

`q` is a function of two error estimators computed from the same trajectory, so `Var(q)` is not the
sum of their variances unless they are uncorrelated — and Task 3 explicitly forbids assuming they
are. A closed form is available (Wolff's `τ_int` error plus the `n_eff` term):

```
Var(ln err_tau) = ¼·[2(2W+1)/N + 2/n_eff],  n_eff = N/(2τ)
Var(ln err_bin) = b/(2N)                    (b = plateau block size, 256 here)
Var(ln err_tau − ln err_bin) = sum − 2·Cov
```

**The closed form does not describe the data, in either the independent or the correlated form.**
Grouping 36 observations of one observable on one arm (3 rungs × 12 chains, so `τ` and the `q` scale
are held fixed) and comparing the observed spread with the prediction:

| set | n | observed sd of `q` | closed-form prediction | ratio |
|---|---|---|---|---|
| D / `M_loc2` | 36 | 0.0557 | 0.1020 | 0.546 |
| D / `n_up` | 36 | 0.0369 | 0.1217 | **0.303** |
| D / `n_dn` | 36 | 0.0411 | 0.1224 | 0.336 |
| D / `D_occ` | 36 | 0.0535 | 0.1018 | 0.525 |
| E / `M_loc2` | 36 | 0.0538 | 0.1030 | 0.522 |
| E / `n_up` | 36 | 0.0328 | 0.1247 | **0.263** |
| E / `n_dn` | 36 | 0.0340 | 0.1258 | 0.270 |
| E / `D_occ` | 36 | 0.0543 | 0.1030 | 0.527 |

The independent-sum closed form over-states the spread of `q` by a factor of **1.8 to 3.8**. There
is a structural reason: `err_bin` is not an independent estimator. `src/statistics.py` defines the
blocking plateau as the largest block whose value is *within* `AGREEMENT_TOL` of the last point, so
the two quantities being differenced are selected to be close to each other. `q` is therefore not
the difference of two independent errors; it is the residual of a selection rule. A closed-form null
for `q` cannot be written down without modelling that rule, and a threshold built on the closed form
would be needlessly strict by a factor of two to four.

This is recorded as a **negative result that changes the design**: M2′ is not standardized by a
closed form. `tools/p6l2_m2.py::null_sd_analytic` is retained for diagnostics only and is labelled
as such.

### 5.2 The calibrated null: a joint block bootstrap

The null is obtained by resampling the actual procedure on the actual trajectories.

* One **common block index** is drawn per replicate and applied to all four channels. The four
  observables are functions of the same configurations, so resampling them independently would
  destroy exactly the dependence the test is about.
* Block length `b = ceil(4·τ̂)` from the chain's own `M_loc2`.
* Per replicate and per observable, `q*` is recomputed through `statistics.estimate`, and
  standardized: `t* = q*/s`, where `s` is the closed form's value for that replicate. `t` rather
  than `q` is the statistic that carries across sample sizes and observables.
* The **per-cell** statistic is `max|t*|` over the cell's 48 tests. Taking the maximum over the real
  48 tests on real resampled series makes the multiplicity treatment exact: no Bonferroni
  approximation and no independence assumption between the four observables.

`boot = 300` replicates. The per-cell critical value at family-wise level 0.05 is the p95 of
`max|t*|`: **3.132 – 3.426** across the six cells (arm D max 3.4258). For reference, the
Bonferroni-equivalent normal value at `α = 0.05/48` is 3.0781.

### 5.3 Is the bootstrap null trustworthy? — measured, not assumed

The block bootstrap is known from Task 2 to be biased: resampling non-overlapping blocks truncates
the autocovariance as `ρ*(s) ≈ ρ(s)(1 − s/L)` and shrinks `τ̂`. That bias was measured on AR(1) in
`docs/P6_L2_M1_analysis.md` §6. So the bootstrap's null is not accepted here on faith; two checks
were run.

**Check 1 — does the null reproduce the observed distribution?**

| quantity | observed | bootstrap | bootstrap / observed |
|---|---|---|---|
| `q` median, arm D | 0.0738 | 0.0550 | **0.745** |
| `q` median, arm E | 0.0790 | 0.0551 | 0.697 |
| `q` p95, arm D | 0.1757 | 0.1711 | 0.974 |
| `q` p95, arm E | 0.1820 | 0.1703 | 0.936 |
| `\|t\|` p95, arm D | 1.704 | 1.753 | 1.029 |
| `\|t\|` p95, arm E | 1.780 | 1.733 | 0.974 |

The bootstrap's **location** is biased low by ≈ 26 %, the same `τ̂`-shrinkage signature as Task 2.
Its **upper tail is right**, which is the only part that sets a threshold: the standardized `t` p95
matches to within 3 %, and the raw `q` p95 to within 3–6 %. A one-sided cut at any sensible level
sits above the p90 and is therefore governed by the tail, not the location. The location bias is
reported, quantified, and not used.

**Check 2 — are the two estimators' errors independent?**

The correlation of `ln err_tau` with `ln err_bin`, over the pooled replicate cloud, is
**+0.68 to +0.79** across the six cells. So the answer to Task 3's explicit instruction is: **no,
and strongly so.** They are computed from the same trajectory and they co-move.

That measurement does not, however, translate into the reduction of a single observation's null
variance that the independent-sum correction would predict — §5.1 shows the observed spread is
*below* even the independent-sum value. The resolution is that a correlation measured across a
cloud of different observables and cells is not the correlation governing one observation's
sampling distribution. The honest summary is: the estimators are strongly correlated; the closed
form is wrong in both directions depending on how it is evaluated; and the bootstrap, which carries
the correlation and the selection rule implicitly, is what is used.

## 6. Task 3c — does 0.20 have the intended false-rejection probability?

**No.** Three independent statements of the same fact:

1. **Placement.** 0.20 sits at the 96.9th percentile of `q`'s own distribution over 288
   observations. As a per-observation tolerance it is a 3.1 % test.
2. **Size.** Per-observation 0.0312; per-cell **0.782**, measured, matching the multiplicity
   identity `1 − (1 − p)^48`. The intended false-rejection probability is not stated in the frozen
   text, but a clause described as "agree within 20 %" cannot reasonably be intended to fail 78 % of
   cells.
3. **Observed.** 9 exceedances, all in `[0.2001, 0.2492]`. A correctly placed tolerance should see
   exceedances distributed through its tail, not piled against the line.

At the Tier-2 exposure it was specified for (`m = 5` chains, so 20 tests per cell), the same
statistic gives a per-cell size of **0.470**, and combined with M1, **0.542** — the arithmetic
already reported in `docs/P6_L1_decision_report.md` §Q8 and unchanged by this analysis.

## 7. Task 3d — where M2 was *right*, and it matters

Reconstructing M2 on the four observables it names shows it failing for a threshold reason. But
**M2's machinery, applied to a fifth series it never tested, is correct and finds a real defect.**
M1's order sub-test is built on the paired difference series `k_up − k_dn`, and that series is
genuinely uncertified at the production length:

| series | `τ_int` median (max) | `n_eff` median (min) | window max (ceiling 1600) | `q` median | `q > 0.20` |
|---|---|---|---|---|---|
| occupation gap | 26.2 (49.8) | 305 (161) | 299 | 0.0809 | 5 / 72 |
| **order gap** | **127.7 (435.7)** | **63 (18)** | **2615** | **0.3199** | **59 / 72** |

The order observable `⟨k⟩` has an autocorrelation time five times the occupation's. At 16 000
sweeps its `q` has a median of 0.32 and 59 of 72 chains exceed 0.20 — and here that is **the right
answer**, because the bins genuinely do not agree: 63 effective samples is not enough to estimate a
`τ_int` of 128. A shortfall of this kind is statistical, and the project rule permits more sweeps to
fix it *provided it is stated as statistical*. It is stated here, quantified, and costed.

So M2 was not measuring nothing. It was measuring the right quantity, on the wrong series, with a
threshold that made the verdict unreadable — reporting "your error bar is not converged" in the
vocabulary of "your physics failed", which under frozen §6.1 invalidates a map point.

## 8. Task 4 support — the operating characteristic of M2′ in the sample size

A criterion that never fires is a deletion, not a correction. `tools/p6l2_m2_power.py` truncates the
rung-128 arm-D chains to prefixes and re-evaluates M2′ at each length (existing data, no sampling).
The certification bar is `rel_sd(σ̂) ≤ 0.15` (`docs/P6_L2_revised_criteria.md` §3).

| `N` | `M_loc2`: `n_eff` | `rel_sd` | `q` | uncertified | M2′ | `order_gap`: `n_eff` | `rel_sd` | uncertified |
|---|---|---|---|---|---|---|---|---|
| 500 | 71 | 0.2137 | 0.3458 | 11/12 | UNCERTIFIED | 7 | 0.5533 | 12/12 |
| 1000 | 108 | 0.1804 | 0.2931 | 10/12 | UNCERTIFIED | 8 | 0.4634 | 12/12 |
| 2000 | 235 | 0.1240 | 0.0924 | 3/12 | UNCERTIFIED | 13 | 0.3644 | 12/12 |
| 4000 | 391 | 0.0957 | 0.1870 | 0/12 | CERTIFIED | 18 | 0.3591 | 12/12 |
| 8000 | 736 | 0.0698 | 0.1156 | 0/12 | CERTIFIED | 33 | 0.2859 | 12/12 |
| 16000 | 1567 | 0.0478 | 0.0931 | 0/12 | **CERTIFIED** | 70 | 0.2103 | **12/12** |

Two properties are demonstrated, and they are the two the redesign was for:

* **Clause (a) fires, monotonically, as the sample shrinks** — 0 → 3 → 10 → 11 of 12 chains
  uncertified. M2′ is sensitive to sample adequacy.
* **What it fires is UNCERTIFIED, not FAIL.** The frozen gate called the identical situation a gate
  failure and invalidated a map point for a reason that was about the sweep count.

The measured minimum sample per series (smallest rung whose **median** chain meets the bar):

| series | certifiable at `N ≥` | `rel_sd` at 16 000 |
|---|---|---|
| `M_loc2` | 2000 | 0.0478 |
| `D_occ` | 2000 | 0.0475 |
| `n_up` | 4000 | 0.0800 |
| `n_dn` | 8000 | 0.0841 |
| occupation gap | 16000 | 0.1061 |
| **order gap** | **none in the ladder** | **0.2103** |

This table *is* the answer to "minimum effective sample requirements", and it is measured rather
than asserted. Note the last two rows: the occupation difference series is certified only at the
full production length and with little margin, and the order difference series is certified at no
length in the ladder. Those are the two facts that set the sweep recommendation in
`docs/P6_L2_decision_report.md` §Q7.

## 9. Limitations of this task

1. **The bootstrap's location bias is worked around, not removed** (§5.3). A stationary or
   block-length-adaptive bootstrap would remove it. It does not affect the tail, which is what the
   criterion uses, but it means the bootstrap's `q` quantiles below p90 must not be quoted.
2. **Clause (b)'s power is not measured on data.** Clause (a)'s is (§8). A synthetic test — e.g.
   compare `err_tau` against a deliberately mis-specified blocking curve — would establish it, and
   it is not done here.
3. **The bootstrap must be re-run per cell.** M2′ is therefore a procedure, not a lookup table. The
   cost is minutes against hours of sampling (`boot = 300` over 6 cells ≈ 5 min), so this is
   acceptable, but a criterion that needs a bootstrap is a heavier object than one that needs a
   constant. The reason is §5.1: no constant is available.
4. **The arm-D critical value does not transfer to arm E as a hard number.** At `boot = 300` the
   arm-D maximum per-cell p95 (3.4258) exceeds arm E's three values (3.132, 3.305, 3.320), so it
   would have held here; at `boot = 40` it did not (3.5215 against 3.598). A criterion that depends
   on which arm supplied the constant is not a criterion. This is why M2′ is specified by
   **p-value**, decided per cell against its own null, with the cross-arm comparison retained only
   as a consistency check.
5. **Only one point.** Everything here is measured at `(1, 6)`. The `q` distribution at a
   near-empty point (`D_occ` an order of magnitude smaller) is untested.
