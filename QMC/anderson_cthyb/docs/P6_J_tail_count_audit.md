# P6-J Tasks 2 and 3 — the S5 tail-count reconstruction and statistical audit

**Status: complete.** This document answers Task 2 ("reconstruct S5 from the existing Arm D and
Arm E trajectories, verify the reported counts, attribute the tail to individual long excursions,
separate independent excursions from correlated measurements, reproduce the failure exactly") and
Task 3 ("evaluate whether the original S5 comparison has sufficient statistical power") of the
P6-J authorization.

`docs/P6_I_revised_criteria.md` and `docs/P6_I_decision_report.md` are **frozen**: S5 is
reproduced here as written, P6-I is not relabelled, and no threshold is moved. Everything below is
derived from stored artifacts by `tools/p6j_tail_audit.py` into `results/p6j_tail_audit.json`.

**No Monte Carlo was run.** P6-J's authorization forbids it, and none of the numbers here need it:
they are re-derivations from the two trajectory files that P6-H already recorded.

---

## 1. The object of the audit

S5 is retained verbatim from P6-H's C2.A5:

> **S5 — order coverage (relative, unchanged from C2's A5).** For each spin, the occupied range of
> the order histogram must not be narrower than the accepted Arm D reference's on the same spin.

Its implementation (`tools/p6h_compare.py:452-456`) is
`pass(spin) = (e_range[0] <= d_range[0]) and (e_range[1] >= d_range[1])`, where each range is the
per-arm occupancy pooled over that arm's two chains, and `S5 = pass(up) ∧ pass(dn)`. The tool
re-implements exactly that, from the raw arrays, and asserts it reproduces the recorded verdict.

Three facts about S5's *shape* matter before any number is quoted, and all three are properties of
the criterion rather than of the data:

1. **Every cell's `min_order` is 0** (both arms, both chains, both spins — the chain reaches
   `k = 0` in every one of the 128 000 measurements). The `e_range[0] <= d_range[0]` clause is
   therefore satisfied with equality always, and S5 reduces in practice to a comparison of
   `max_order` alone.
2. **`max_order` is a maximum, not an average.** It is set by the single largest excursion in the
   cell. No amount of extra averaging inside a chain changes it.
3. **The unit that carries it is one chain**, and each arm has two of them.

---

## 2. Provenance of what was audited

| role | artifact | bytes | sha256 |
|---|---|---|---|
| Arm D trajectories | `results/p6g_ladder_armD_ntau128.npz` | 1 795 522 | `37eabf5c985466055939b80ef3a1ec0a60ab88bfab121516d49d4da5cd192ce6` |
| Arm E trajectories | `results/p6h_arm_e_ntau128.npz` | 84 668 | `ea7cd5a19bb5249604fe978cf19e6c0cfbe4f24d6418a42dec7886ac6484d1ff` |
| counts being verified | `results/p6h_comparison.json` | 85 885 | `44b0227c169ba505854346254fd7284d2f88d6034326ef59793555cbc1b63d5e` |
| verdict being audited | `results/p6i_s4_analysis.json` | 6 491 | `c5bcc634ea52290ab5863deab9351160d52f981e035b5a28b9aa47bd4ba44e39` |
| this audit | `results/p6j_tail_audit.json` | — | see §9 |

Point `(x, y) = (1, 6)`; `eps_d = -6`, `U = 6`, `D = 10`, `gamma = 1`, `beta = 10`, `n_tau = 128`,
`h = 0.078125`, `n_bath = 4`, `amplitude = 2.0`, `p_complement = 1.0`; `n_therm = 3000`,
`n_meas = 16000`, `measure_every = 1`, two chains per arm. Arm D is `SplitMergeSampler`
(`M1_REPEATS = 3`); Arm E is `ArmE` (`M1_REPEATS = 1`).

---

## 3. Task 2 — reconstruction

### 3.1 The verification ladder

Every reported count is re-derived from the trajectory arrays and compared with the stored record.
Nothing below is copied from `p6h_comparison.json`.

| quantity | cells checked | result |
|---|---|---|
| full order histogram, per arm per spin | 4 | **bit-identical**, including the length of the recorded list |
| `occupied_range` | 4 | identical |
| `mean_order` | 4 | identical (agreement < 1e-12) |
| sector residence records (`full` and `empty`, per chain, per spin) | 32 | identical under **both** edge conventions |

The residence check is the sharpest of the four, because it has to pick a convention: a run that
touches the first or last measurement is *censored* and its length is unknown. The P6-H record
matches the reconstruction under both conventions simultaneously, which is possible only because
**none of these 32 records contains an edge-censored run** (`censored_runs = 0` everywhere). That
is worth stating as a fact rather than passing over: the recorded residence statistics are
unbiased by the chain boundaries, and the alternative convention was not quietly preferred.

### 3.2 Per-spin sector residence times

Runs of the per-spin `full` sector (`k = 0`, `l > 0`) and of the `empty` sector (`k = 0`, `l = 0`):

| arm/chain/spin | full: runs | mean | max | occupancy | empty: runs | mean | max | occupancy |
|---|---|---|---|---|---|---|---|---|
| D/ch0/up | 15 | 13.80 | 66 | 207 | 2 | 1.50 | 2 | 3 |
| D/ch0/dn | 5 | 18.20 | 38 | 91 | **0** | — | — | 0 |
| D/ch1/up | 22 | 13.91 | 56 | 306 | 4 | 1.00 | 1 | 4 |
| D/ch1/dn | 26 | 13.77 | 45 | 358 | 3 | 1.33 | 2 | 4 |
| E/ch0/up | 3 | 15.00 | 36 | 45 | **0** | — | — | 0 |
| E/ch0/dn | 10 | 16.70 | 40 | 167 | **0** | — | — | 0 |
| E/ch1/up | 11 | 16.18 | 65 | 178 | 2 | 1.50 | 2 | 3 |
| E/ch1/dn | 15 | 11.13 | 41 | 167 | **0** | — | — | 0 |

Three things follow, and they matter for Task 4 because this is the *physically meaningful*
residence-time statistic S5's replacement has to be built on:

* **The mean residence length is not what differs between the arms.** Pooled, arm D sits in the
  per-spin full sector for a mean of 14.15 sweeps (68 runs, 962 measurements) and arm E for 14.28
  (39 runs, 557 measurements). The two arms agree on the *duration* of a full-sector visit.
* **What differs is the entry rate**: 962/64 000 = 1.50 % for arm D against 557/64 000 = 0.87 % for
  arm E, a ratio of 1.73 pooled. At the chain unit (n = 2 per arm) that is not decidable either —
  §4.7.
* The `empty` sector is essentially absent in arm E's `dn` spin and in three of the four `dn`
  cells overall, which is why S1's presence test was the right instrument for it.

### 3.3 The exact S5 tail-count bins

The bins that decide S5 are the top two orders of the histogram, and the exposure ladder shows how
each threshold is populated with *independent excursions* (a maximal run with `k >= T`):

| T | arm D `up` | arm D `dn` | arm E `up` | arm E `dn` |
|---|---|---|---|---|
| 8 | 92 exc / 2279 meas / max 294 | 75 / 1733 / 218 | 65 / 2249 / 235 | 74 / 1908 / 224 |
| 9 | 41 / 929 / 129 | 34 / 812 / 102 | 30 / 903 / 140 | 29 / 570 / 132 |
| 10 | 16 / 288 / 49 | 16 / 245 / 101 | 14 / 239 / 62 | 10 / 192 / 59 |
| 11 | **3 / 16 / 8** | **6 / 65 / 54** | **1 / 29 / 29** | **1 / 10 / 10** |
| 12 | **0 / 0 / —** | **2 / 35 / 28** | **1 / 3 / 3** | **0 / 0 / —** |

(Format: excursions / measurements / longest excursion, per arm–spin, both chains pooled,
32 000 measurements.)

Per cell, which is where the failure is actually manufactured:

| arm/chain/spin | max order | `k >= 11` | `k >= 12` | excursions `>= 11` | excursions `>= 12` |
|---|---|---|---|---|---|
| D/ch0/up | 11 | 16 | 0 | 3 | 0 |
| D/ch0/dn | 11 | 2 | 0 | 1 | 0 |
| D/ch1/up | 10 | 0 | 0 | 0 | 0 |
| **D/ch1/dn** | **12** | 63 | **35** | 5 | **2** |
| **E/ch0/up** | **12** | 29 | **3** | 1 | **1** |
| E/ch0/dn | 11 | 10 | 0 | 1 | 0 |
| E/ch1/up | 10 | 0 | 0 | 0 | 0 |
| E/ch1/dn | 10 | 0 | 0 | 0 | 0 |

### 3.4 The S5 failure reproduced exactly

| spin | arm D range | arm E range | S5 clause |
|---|---|---|---|
| `up` | `[0, 11]` | `[0, 12]` | pass (E wider by 1) |
| `dn` | `[0, 12]` | `[0, 11]` | **FAIL** (E narrower by 1) |

`S5 = FAIL`, failing on `dn`. The reconstruction reproduces **both** the per-spin pass flags and
both ranges recorded in `results/p6h_comparison.json` → `criteria.C2.a5_order_coverage`, and the
`FAIL / first_failing = S5` verdict in `results/p6i_s4_analysis.json`. The S5 failure is therefore
not a transcription error, not a tooling artefact, and not a convention mismatch. It is the real
arithmetic of the frozen criterion on the stored data.

The signed margin `m = Σ_spin (max_E − max_D)` is `(12−11) + (11−12) = 0`. The two arms are, on the
statistic S5 uses, **exactly tied**.

### 3.5 Who carries the tail

For each arm and spin, exactly **one of the four cells** attains the arm's pooled maximum:

| arm/spin | pooled max | cell attaining it |
|---|---|---|
| D/`up` | 11 | D/ch0/up |
| D/`dn` | 12 | D/ch1/dn |
| E/`up` | 12 | E/ch0/up |
| E/`dn` | 11 | E/ch0/dn |

So S5's `up` verdict is decided by `E/ch0/up = 12` against `D/ch0/up = 11`, and its `dn` verdict by
`D/ch1/dn = 12` against `E/ch0/dn = 11`. The carrier is on **opposite spins** in the two arms, and
that is the whole of the FAIL.

### 3.6 The individual long excursions

Every count in the deciding bins is attributable to a small number of runs, and the tool lists them
with their start index and length.

**Arm D's record holder — one excursion.** `D/ch1/dn`'s `k >= 12` count of 35 comes from **two
runs**, both inside a single contiguous 54-sweep excursion above 11:

```
D/ch1/dn : T >= 11   n_ge = 63   from 5 excursions
   start 10882, length 54, max_k 12   <-- 54 of the 63 measurements (85.7 %)
   start  2042, length  4, max_k 11
   start 10878, length  2, max_k 11
   start 10948, length  2, max_k 11
   start 10944, length  1, max_k 11
D/ch1/dn : T >= 12   n_ge = 35   from 2 excursions
   start 10895, length 28, max_k 12   <-- 28 of the 35 (80 %)
   start 10927, length  7, max_k 12
```

Measurements 10878–10950 of chain 1 are the entire arm-D tail. The neighbouring runs at 10878 and
10948 are the shoulders of the same episode.

**Arm E's record holder — one excursion.** `E/ch0/up`'s `k >= 12` count of 3 comes from **one run**:

```
E/ch0/up : T >= 11   n_ge = 29   from 1 excursion
   start 4133, length 29, max_k 12   <-- all 29 measurements
E/ch0/up : T >= 12   n_ge = 3    from 1 excursion
   start 4135, length  3, max_k 12   <-- all 3
```

**Counts are not events.** The decisive table:

| deciding quantity | measurement count | independent excursions | design factor |
|---|---|---|---|
| arm D `dn`, `k >= 12` | 35 | **2** | 17.5 |
| arm E `up`, `k >= 12` | 3 | **1** | 3.0 |
| arm D `dn`, `k >= 11` | 65 | 6 | 10.8 |
| arm E `up`, `k >= 11` | 29 | 1 | 29.0 |

Across the whole 128 000-measurement dataset there are **11 excursions above `k = 11`** (arm D 9,
arm E 2) and **exactly 2 above `k = 12`** — one per arm, on different spins, of lengths 28+7 and 3.
The `p = 5.77e-11` that a naive count test returns for `k >= 12` is computed from 35 and 0
"successes": it counts 54 contiguous sweeps of one excursion as 35 independent events.

### 3.7 Independent excursions vs correlated measurements

Two correlation layers sit between "measurements" and "independent samples", and both are visible
in the data:

**(a) Within an excursion.** Consecutive measurements above the threshold are one event. This is
§3.6, and it inflates the count by the design factor listed there.

**(b) Between excursions.** The excursions themselves are not spread evenly through a chain. With
each chain cut into 8 blocks of 2000 measurements:

| T | D/up | D/dn | E/up | E/dn |
|---|---|---|---|---|
| 9 | `[93,161,94,321,114,68,2,76]` → 0.35 | `[282,0,2,148,41,26,224,89]` → 0.35 | `[166,326,39,32,131,147,23,39]` → 0.36 | `[28,8,70,170,109,55,97,33]` → 0.30 |
| 10 | `[43,9,17,202,0,0,0,17]` → **0.70** | `[40,0,0,22,23,1,144,15]` → **0.59** | `[46,105,0,7,33,39,0,9]` → **0.44** | `[10,0,24,77,1,3,77,0]` → **0.40** |
| 11 | `[0,0,0,16,0,0,0,0]` → **1.00** | `[2,0,0,0,4,0,59,0]` → **0.91** | `[0,29,0,0,0,0,0,0]` → **1.00** | `[0,0,0,10,0,0,0,0]` → **1.00** |

(Blocks left to right; the number after the arrow is the share of that arm–spin's tail occupancy in
its busiest block. Uniform would be 0.125.)

At the deciding threshold, **one eighth of the chain holds 91–100 % of the tail**. The tail count
is not a sample of the chain; it is one or two windows inside it.

A threshold-crossing indicator is clustered in time even for a perfectly mixing chain — the chain
must spend time returning from the tail region — so none of this is read as a mixing failure. It is
read as the answer to the question Task 2 asks: **the 32 000 measurements per arm are not 32 000
looks at the tail.** They are 9 (arm D) and 2 (arm E) looks at it at `k >= 11`, and 2 and 1 at
`k >= 12`.

The same effect appears between the two chains of an arm, where under the null they are independent
draws of one quantity. Poisson dispersion `χ² = (n₁−n₂)²/(n₁+n₂)` on 1 dof:

| T | D/up | D/dn | E/up | E/dn |
|---|---|---|---|---|
| 8 | 153.3 (1435 vs 844) | 3.1 | 39.8 | 76.5 |
| 9 | 180.1 (669 vs 260) | 3.3 | 55.1 | 0.6 |
| 10 | **224.0 (271 vs 17)** | 59.8 | 24.8 | 4.7 |
| 11 | 16.0 (16 vs 0) | 57.2 (2 vs 63) | 29.0 (29 vs 0) | 10.0 (10 vs 0) |

Over-dispersion of an excursion count is expected — the count inherits the length variability of
the excursions — so this is again not a mixing verdict. It is the measurement of how little one
chain's tail count is worth: arm D's `up` tail lives 16 : 1 in chain 0, and `dn` 32 : 1 in chain 1.
Note also that the over-dispersion is *not uniform*: `D/dn` at T = 8 and 9 and `E/dn` at T = 9 are
Poisson-consistent (χ² = 3.1, 3.3, 0.6) while `D/up` is over-dispersed by two orders of magnitude.
The tail is a chain-level property, not an arm-level one.

---

## 4. Task 3 — the statistical audit

Five instruments are applied. They are ordered from the one S5's naive reading invites to the one
the design can actually support, and each is labelled with the unit it assumes.

### 4.1 The measurement-level comparison, and why it is not a test

Two-sided Fisher exact on the per-spin pooled counts (32 000 measurements per arm; "pooled spins"
doubles both):

| T | `up` D vs E | p | `dn` D vs E | p | pooled spins p |
|---|---|---|---|---|---|
| 8 | 2279 vs 2249 | 0.655 | 1733 vs 1908 | 2.98e−03 | 0.100 |
| 9 | 929 vs 903 | 0.553 | 812 vs 570 | **5.03e−11** | 1.82e−06 |
| 10 | 288 vs 239 | 3.57e−02 | 245 vs 192 | 1.25e−02 | 1.08e−03 |
| 11 | 16 vs 29 | 7.24e−02 | 65 vs 10 | **5.04e−11** | 1.57e−04 |
| 12 | 0 vs 3 | 0.250 | 35 vs 0 | **5.77e−11** | 6.65e−08 |

These numbers are the reason P6-I's S5 clause looks decisive: at the bins that decide it, the test
returns `p ~ 1e-11`. But the null hypothesis of a Fisher test is that each measurement is an
independent Bernoulli trial, and §3.6–3.7 show it is not: the 65 arm-D `dn` counts are 6 events,
the 10 arm-E `dn` counts are 1 event, and at `k >= 12` the entire arm-D count is one 54-sweep
episode. **A Fisher test on these counts fits 65 pseudo-replicates to 6 events.**

The tool reports the measurement-level table with `independence_assumption_valid: false` on every
row, and reports the `τ_int`-based design effect next to it — but see §4.6: for a sparse indicator
that estimate is itself unusable and is not relied on anywhere in this audit.

### 4.2 The exact excursion-level comparison

Replacing the measurement with the excursion — one excursion above `T` is one event, its length a
residence time — the exact conditional test on "does an excursion reach `k = 12`" is:

| unit | arm D | arm E | Fisher p |
|---|---|---|---|
| T = 11, `up` | 0 of 3 excursions | **1 of 1** | 0.250 |
| T = 11, `dn` | 1 of 6 | 0 of 1 | 1.000 |
| T = 11, pooled spins | 1 of 9 | 1 of 2 | 0.345 |
| T = 10, pooled spins | 1 of 32 | 1 of 24 | 1.000 |

**The smallest p-value any honestly-unit-ed version of this comparison produces is 0.25.** And the
expected counts are 0–1 per bin, so R3 of S5's own criteria document — "no test may require an
event with expected count < 5" — is violated in **all 8** arm/spin/threshold cells at T ∈ {11, 12}.
S5 fails a rule its own document imposes on every other test.

### 4.3 S5's own null distribution — the exact permutation

Under the null that the two samplers produce exchangeable cells, the four `up`-cells are
exchangeable and so are the four `dn`-cells, so a randomisation that hands each arm 2 of the 4
`up`-cells and 2 of the 4 `dn`-cells is valid. That is `C(4,2) × C(4,2) = 36` assignments, all
enumerated. The statistic is the margin `m` of §3.4:

| m | −3 | −2 | −1 | **0** | 1 | 2 | 3 |
|---|---|---|---|---|---|---|---|
| assignments | 3 | 6 | 3 | **12** | 3 | 6 | 3 |

* The observed margin is **0** — the single most likely outcome under the null (12/36).
* `P(m <= observed) = 24/36 = 0.667`: two thirds of the assignments that could have arisen from two
  identical arms produce a margin **at or below** the observed one. If anything, the observed
  configuration is mildly favourable to arm E.
* **S5's own rule, evaluated on each of the 36 exchangeable assignments, fails on 27 of them:**
  `P(FAIL | identical arms) = 27/36 = 0.750`. The conditional size of the criterion is three
  quarters, against the 0.05 its PASS/FAIL vocabulary implies — the arms can be *identical* and S5
  still fails three times in four. Under this null the criterion is worse than a coin flip, in the
  direction of failure: the eight cell maxima contain a unique 12 in one arm's `up` cell and another
  in the other arm's `dn` cell, so whichever arm holds each of them wins that spin's comparison, and
  each spin is a 50–50 draw for the arm that needs it.
* The margin is granular in `1/36`, so the **margin-based** reading cannot resolve better than
  0.083 (its extreme tails carry 3 assignments each). But the quantity that decides the stage is
  S5's rule, not the margin, and its size is 0.75.

> **Correction, recorded.** The first version of `tools/p6j_tail_audit.py` reported
> `p_s5_fails_under_null = 0.333`, having used the simplification "S5 passes iff `m >= 0`". That
> simplification is **wrong**: `m` can be 0 with one spin each way, and the observed data is exactly
> that case (`m = 0`, `up` +1, `dn` −1, S5 = FAIL). The tool now re-evaluates S5's own pass rule on
> every assignment and reports the margin statistics separately. The corrected size is **0.75**, and
> the correction *strengthens* the audit's conclusion — the previous figure understated S5's
> false-FAIL rate by more than a factor of two. No other number in this document depends on it.

### 4.4 S5's size and a power curve, by excursion resample

The permutation test is exact but has only 36 states and inherits the observed between-cell
structure. A second instrument resamples at the excursion level: under the null each cell's
maximum is the largest of that cell's excursions, drawn from the pooled excursion-maximum
distribution (56 excursions above 9, of which 48 reach exactly 10, 6 reach 11 and 2 reach 12); the
number of excursions per cell is held at its observed value, which is the exposure the run bought.

*Note on the two counts.* 8 of the 56 excursions reach `k >= 11`, while §3.3 reports 11 maximal runs
at `T = 11`. The two numbers are consistent and measure different things: a maximal run with
`k >= 10` can contain **two** separate maximal runs with `k >= 11` if its order dips to exactly 10 in
between. The threshold ladder counts runs; the resample pool counts excursions, each represented by
its own maximum. Both are used for what they are: the ladder for exposure, the pool for maxima.

| quantity | value |
|---|---|
| size under the null, `shift = 0` | **0.596** |
| power against every arm-E excursion one order lower, `shift = 1` | 0.942 |
| power at `shift = 2` | 0.999 |
| likelihood ratio of a single S5 FAIL | **1.58** |

The two instruments disagree on the size (**0.750** exact vs 0.596 resampled) and the disagreement
is itself informative: the exact permutation preserves the observed fact that each arm's maximum is
attained in exactly one of its cells — which under the null makes each spin's comparison a 50–50
draw the criterion must win twice — while the resample draws each cell independently and so throws
that anti-correlation away. Both constructions put the false-FAIL rate **above a half**, which is
the robust conclusion; neither remotely resembles a 5 % test.

One S5 FAIL moves the odds by a factor of 1.6. That is the quantitative statement of "S5 FAIL is
not evidence of a mixing difference".

Both instruments share a limitation that must be stated: **a resample cannot exceed the observed
record**, so no bootstrap from these trajectories can create a `k = 13`. These numbers bound how
*insensitive* S5 is at this exposure; they do not estimate the true arm difference.

### 4.5 Uncertainty on the tail probabilities

Exact Clopper–Pearson intervals, which assume independent measurements and are therefore quoted
for completeness and *not* used as the arm-level uncertainty:

| T | spin | arm D p̂ [95 % CI] | arm E p̂ [95 % CI] | ratio D/E |
|---|---|---|---|---|
| 10 | `up` | 9.00e−03 [7.99e−03, 1.01e−02] | 7.47e−03 [6.55e−03, 8.47e−03] | 1.205 |
| 10 | `dn` | 7.66e−03 [6.73e−03, 8.67e−03] | 6.00e−03 [5.18e−03, 6.91e−03] | 1.276 |
| 11 | `up` | 5.00e−04 [2.9e−04, 8.1e−04] | 9.06e−04 [6.1e−04, 1.3e−03] | 0.552 |
| 11 | `dn` | 2.03e−03 [1.57e−03, 2.59e−03] | 3.13e−04 [1.5e−04, 5.7e−04] | 6.500 |
| 12 | `up` | 0 [0, 1.2e−04] | 9.38e−05 [2.0e−05, 2.7e−04] | 0.000 |
| 12 | `dn` | 1.09e−03 [7.6e−04, 1.5e−03] | 0 [0, 1.2e−04] | ∞ |

At the **R3-compliant** threshold `T = 10` — the largest threshold whose smallest bin still holds
at least 5 expected events in every cell — the intervals are tight and the two arms differ by
20–28 % in the same direction on both spins. On these intervals alone that would look like a
finding. It is not, and §4.7 is why: the intervals assume 32 000 independent measurements, and the
replicate the design actually provides is a chain.

### 4.6 `τ_int` for a sparse indicator is not usable here

The repo's Sokal-window estimator, applied to the indicator `1{k >= T}`, returns:

| arm/spin, T = 11 | τ_int | window | window/N | T = 12 | τ_int | window |
|---|---|---|---|---|---|---|
| D/up | 3.06 | 7 | 0.02 % | D/up | 0.50 (floor) | 0 |
| D/dn | 26.79 | 67 | 0.21 % | D/dn | 17.48 | 38 |
| E/up | 14.49 | 28 | 0.09 % | E/up | 1.50 | 2 |
| E/dn | 5.00 | 9 | 0.03 % | E/dn | 0.50 (floor) | 0 |

The windows are 0–67 measurements out of 32 000, and two entries sit on the estimator's floor of
0.5 because there is nothing to correlate. A window of 7 sweeps estimated from a series with three
nonzero runs is not a correlation time; it is a number. At the R3-compliant threshold `T = 10` the
estimator is better behaved (`tau_int` 39.9 / 32.3, `n_eff` ≈ 401 / 495 for `dn`) — and that is the
problem, not a rescue: it puts the effective sample at ≈ 450, while the excursion count puts it at
16 (arm D) and 10 (arm E), and the chain count at 2. **Four estimates of "how many independent looks
at the tail are in these 32 000 measurements" — 32 000, ≈ 450, 16, 2 — differ by four orders of
magnitude**, and the truth is the smallest of them, because each of the three smaller ones counts
something the others miss (autocorrelation, excursion multiplicity, chain-to-chain scatter). No
claim in this audit or in the revised criterion rests on the `tau_int` estimate. **This is the
reason the audit is built on excursion counts rather than on a design effect**: the excursion count
needs no window and its uncertainty is `√n`. The only places `τ_int` appears in
`results/p6j_tail_audit.json` are the explicitly-flagged measurement-level table and the cost
section, where it is reported next to the excursion-based cost so the reader can see that the
defensible route is the excursion one.

### 4.7 The comparison the design can support

A tail count is a property of a *chain*. With two chains per arm, the honest arm-level test uses
the chain as the unit and inherits ≈1 degree of freedom (Welch). The statistic per chain is that
chain's tail occupancy — measurements at or above `T`, out of 16 000 (the per-chain *excursion*
counts are given in §3.3 and are used in the revised criterion; both cluster statistics are
legitimate, and the section below notes where they differ):

| T | spin | arm D chain occupancy | arm E chain occupancy | difference | p | within-arm chain ratio | between-arm ratio |
|---|---|---|---|---|---|---|---|
| 10 | `up` | 271, 17 / 16000 | 158, 81 / 16000 | −1.5e−03 | **0.880** | D **15.9×**, E 1.95× | 1.21 |
| 10 | `dn` | 62, 183 / 16000 | 111, 81 / 16000 | −1.7e−03 | **0.738** | D 2.95×, E 1.37× | 1.28 |
| 11 | `up` | 16, 0 / 16000 | 29, 0 / 16000 | +4.1e−04 | **0.742** | — | 0.55 |
| 11 | `dn` | 2, 63 / 16000 | 10, 0 / 16000 | −1.7e−03 | **0.531** | D **31.5×** | 6.50 |
| 12 | `up` | 0, 0 / 16000 | 3, 0 / 16000 | +9.4e−05 | **0.500** | — | 0.00 |
| 12 | `dn` | 0, 35 / 16000 | 0, 0 / 16000 | −1.1e−03 | **0.500** | — | — |

**The comparison whose measurement-level Fisher p-value is 5.04e−11 at T = 11/`dn` returns
p = 0.531 here.** Ten orders of magnitude of "significance" are an artefact of the unit. And the
reason is visible in the same row: **within arm D, the two chains differ by a factor of 31.5**,
against a between-arm pooled ratio of 6.5. The between-chain scatter of an arm exceeds the
between-arm difference, so no arm-level claim about this tail rate is supportable at two chains per
arm regardless of how many sweeps each chain runs.

The same instrument applied to the residence-time statistic of §3.2:

| statistic | arm D | arm E | pooled ratio D/E | chain-unit p |
|---|---|---|---|---|
| full-sector entry rate, `up` | 207, 306 / 16000 | 45, 178 / 16000 | 2.64 | 0.165 |
| full-sector entry rate, `dn` | 91, 358 / 16000 | 167, 167 / 16000 | 1.24 | 0.824 |
| mean full-sector residence length, `up` | 13.80, 13.91 | 15.00, 16.18 | — | 0.206 |
| mean full-sector residence length, `dn` | 18.20, 13.77 | 16.70, 11.13 | — | 0.622 |

Note the asymmetry: the residence *lengths* agree closely between arms while the entry *rates*
differ by up to 2.6× in the pooled means — and even that is undecided at the chain unit, for
exactly the reason S5 is undecided.

### 4.8 Every test, its unit, and its verdict

| instrument | unit assumed | result |
|---|---|---|
| Fisher on measurement counts | 1 measurement = 1 trial (**false**) | p = 1e−11 at the deciding bins |
| Fisher on excursion counts | 1 excursion = 1 trial | min p = 0.25; R3 violated in all 8 cells |
| exact permutation of S5 | 1 cell, arms exchangeable | observed margin = modal; `P(fail \| null) = 0.750` |
| excursion resample of S5 | 1 excursion, pool exchangeable | size 0.596; power 0.94 at a one-order shift; LR 1.58 |
| Welch, chain as unit | 1 chain (n = 2/arm) | p = 0.500–0.880 |
| Clopper–Pearson | independent measurements (**false** for the arm question) | tight intervals that are too tight |
| `τ_int` design effect | Sokal window on a sparse indicator | unusable: window ≤ 67 of 32 000, two floors |

---

## 5. Task 3's closing distinction

**1. Evidence of a genuine difference — NOT ESTABLISHED.** The only comparison whose p-value looks
small is the one that assumes independent measurements. On the independent units the smallest
p-value is 0.25, and at the design's own replicate (the chain) it is 0.500–0.880. Nothing here
establishes that arm E's tail differs from arm D's.

**2. Insufficient statistical resolution — YES.** The deciding bin holds 35 counts (arm D, `dn`) and
3 (arm E, `up`) from 2 and 1 excursions respectively, with 0 in the other chain of the carrying
cell. The R3 floor of 5 expected events is unmet in all 8 cells at T ∈ {11, 12} — and at the
*residence* level (T = 10, where the counts are adequate) the arm-level test is still undecided
because the within-arm chain-to-chain scatter (up to 31.5×) exceeds the between-arm difference
(1.2–1.3×). The limitation is not the run length; it is the **number of independent chains per
arm**.

**3. An inappropriate criterion — YES.** S5 compares maxima. Its size is 0.75 by exact enumeration
and 0.60 by resampling — both above a half, against a nominal 0.05 — so its verdict under the null
is worse than a coin flip in the direction of failure; the observed margin is the modal null
outcome; and its own document's R3 floor — a rule S5 obeys nowhere else — forbids the test it
performed. A single S5 FAIL carries a likelihood ratio of 1.6.

**Joint.** (2) and (3) both apply. The S5 FAIL is a faithful application of a criterion that cannot
decide the question it is asked, and it is **not** evidence that arm E mixes worse than arm D.

---

## 6. What this audit does not establish

1. **Not that arm E mixes worse than arm D.** No test at the right unit says so.
2. **Not that arm D mixes worse than arm E either.** The T = 10 rates are 20–28 % higher in arm D
   on both spins, in the same direction, which is suggestive — and undecided at the chain unit
   (p = 0.738, 0.880). It is recorded as an observation for a future criterion, not as a result.
3. **Not that the two arms are equivalent.** Absence of evidence at this exposure is not evidence
   of absence; the tool's own resample cannot even produce a `k = 13`.
4. **Not that P6-I should be relabelled.** P6-I is FAIL under the frozen rule, and the frozen rule
   is what produced it. This audit is a statement about the *rule's* power, not a new verdict on
   the arm.
5. **Not a repair of P6-H's C2.** That verdict also stands; C2 failed on several clauses and S5 is
   only the one P6-I retained.
6. **No equilibrium observable is estimated.** Only sector occupancy and order tallies are read, as
   P6-I's §7 required.

---

## 7. Limitations and censoring

* **No new sampling**, per authorization. Every number is a re-derivation.
* **Two chains per arm** is the design's hard limit; the chain-unit tests have ≈1 dof and are
  reported with that, not with a p-value dressed up by pooling inside a chain.
* **Excursion independence is an assumption**, stated rather than assumed away: a chain that has
  just returned from a long excursion is not obviously in the same state as one that has not. §3.7
  shows the excursions are themselves clustered in time, which makes the excursion count an
  *optimistic* measure of the independent sample size — the effective number of independent
  episodes is at most the excursion count and plausibly smaller.
* **Bootstrap truncation**: no resample can exceed the observed maximum order (12).
* **Chain-seam artefact**: concatenating two chains for a pooled statistic can join a run at the
  seam. The per-chain records are the primary evidence; the pooled records exist only because S5
  itself pools.
* **No censoring of runs** was required: all 32 residence records are interior.
* **The order histogram's top bin is open at the right** in the sense that no observation above 12
  exists; whether the true distribution has mass there is precisely what the exposure cannot say.

---

## 8. Decisions taken here

* S5 is reproduced as frozen and its FAIL is confirmed to be the real, exact arithmetic of the
  stored data.
* No threshold was moved; no historical document was edited; P6-I is not relabelled.
* The measurement-level tests are reported with an explicit invalidity flag rather than dropped, so
  that the origin of the `1e-11` numbers is on the record.
* The revised criterion is a separate document (`docs/P6_J_revised_criterion.md`) and is **not**
  applied to this data, per the authorization.

---

## 9. Provenance

`tools/p6j_tail_audit.py` → `results/p6j_tail_audit.json`
(sha256 `d180212b7382efbf5c749699da1b16db9fa3191a38e9636b1058fb8085d16731`, 294 120 bytes).
Input hashes are in §2 and in the JSON's `inputs` block; the end-of-stage checkpoint
(`tools/p6j_checkpoint.py --v2`) re-hashes this document, the JSON and the whole tree together.

Reproduce with:

```
python tools/p6j_tail_audit.py
```
