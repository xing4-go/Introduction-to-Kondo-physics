# P6-J Task 4 — the revised tail-count criterion (S5′)

**Status: proposed, frozen in this document, and deliberately not applied to existing data.**
`docs/P6_J_tail_count_audit.md` established that the frozen S5 has a false-FAIL rate of 0.75 by
exact enumeration (0.60 by resampling) against a nominal 0.05, that its deciding bins violate the
R3 floor of its own criteria document, and that its FAIL is the modal outcome of its own null. This
document specifies what replaces it for **future** independent validation. It is not a repair of the
P6-H or P6-I record, and it produces no verdict there.

**Compliance note, stated up front and repeated in §7:** S5′ is **undefined** on the existing
Arm D / Arm E trajectories — the R-pre pre-condition of §4 fails on them for two independent
reasons — so its verdict on that data is *not* PASS. Nothing in this document relabels P6-I, and no
historical criterion was edited to produce one.

---

## 1. Why S5 is replaced

| property of S5 | measured (`docs/P6_J_tail_count_audit.md` §4) | requirement for a usable criterion |
|---|---|---|
| statistic is a **maximum** | set by one excursion per cell; likelihood ratio of a FAIL = 1.58 | statistic must have an uncertainty |
| **effective size** | 0.750 exact / 0.596 resampled (nominal 0.05) | size ≤ 0.05 |
| **granularity** | 1/36 with 2 chains per arm | a PASS at 95 % must be arithmetically possible |
| **R3 compliance** | violated in all 8 cells at T ∈ {11, 12} | expected count ≥ 5 in every bin the test uses |
| **unit of analysis** | a cell's maximum; 2 chains per arm | a unit that can be replicated to a pre-declared number |
| **power** | never specified | a declared exposure floor **or** an explicit INCONCLUSIVE |
| **PASS/FAIL symmetry** | a FAIL is not distinguishable from noise; equivalence is unreachable | both verdicts must be reachable, and their absence must have a name |

The replacement keeps S5's *intent* — "does arm E visit the tail of the order distribution as much
as arm D does?" — and drops every one of S5's *instruments*: no maximum, no range, no
measurement-level counting, no unpriced exposure.

---

## 2. Definitions

For one spin `s` of one arm, with `k` the segment count (kink pairs) of the per-spin configuration
at each measurement, and with chain seams **never** joined:

* **an excursion above `T`** — a maximal run of consecutive measurements with `k >= T` inside one
  chain. Its **length** is the number of measurements in the run.
* **residence in the `full` sector** — a maximal run with `k = 0` and `l > 0` (`l = beta`). Its
  length is in sweeps.
* **`T*`** — the *deciding threshold*, fixed by R-pre (§4) before any test is computed.
* **the tail-excursion rate** of a chain — `n_exc(T*) / n_meas`, with `n_meas` that chain's
  measurement count. The excursion, not the measurement, is the event.
* **the residence length** of a chain — the mean length of its `full`-sector runs.
* **an arm's rate** — the pooled ratio estimator `rhat_arm = sum_chains n_exc / sum_chains n_meas`
  (and likewise for length). Pooling is over chains, never over measurements within a chain.
* **the statistic** — `r = rhat_D / rhat_E`, the arm D to arm E ratio, reported per spin.

`k` and `l` are read from the stored per-spin configuration arrays. No new observable is
introduced: `P_single = M_loc²`, the project's primary observable, remains the thing the two-arm
comparison exists to protect.

## 3. Resolved design decisions

These were open at the end of P6-I; S5′ closes them, and they are frozen here rather than chosen
after seeing a result.

**3.1 Two margins, and a declared target sensitivity.** The equivalence margin on a *rate* ratio is
`phi = 2.0`: a PASS asserts that arm E's tail-excursion rate is within a factor of two of arm D's.
This is deliberately coarse. No quantitative link between a tail-excursion rate and `M_loc²` exists
anywhere in this project, so a finer equivalence claim would be supported by nothing and a coarser
one would not be informative. The margin on a *residence-length* ratio is `phi_len = 1.5`, because a
residence length is a time scale that enters the imaginary-time correlators the project actually
measures. Both clauses additionally declare a **target sensitivity `kappa = 1.25`**: the exposure is
sized so that a realised ratio within 25 % of 1 can still PASS. `kappa` is what makes the exposure
requirement finite (§6.3); it is a stated aspiration, not a claim, and §6.5 reports the sensitivity
actually achieved.

**3.2 Four clauses, Bonferroni-split confidence.** S5′ has four clauses (§4) — tail rate and
residence length, each on `up` and `dn` — because S5's per-spin conjunction is retained as a shape.
All intervals are therefore **98.75 %** (`1 - 0.05/4`), so that the conjunction's family-wise level
is 5 %. This is declared now because it costs exposure (§6.3) and must not be discovered later.

**3.3 The unit is the chain, and the number of chains is an input, not an outcome.** The audit's
decisive finding was that the binding limitation is *how many independent chains an arm has*, not
how long each chain is: within arm D at `T = 10, up`, the two chains differ by 15.9×, more than the
1.21× between the arms. S5′ is therefore parameterised by `m`, the chains per arm, and `m` is fixed
by §6 before the production run — never enlarged because an interval came out wide.

**3.4 No measurement-level counting is permitted.** A count of measurements is not a count of
events. Every number entering S5′ is either an excursion count or a run length; the measurement
count appears only as the denominator of a rate.

**3.5 `tau_int` is not part of this criterion.** The audit found the Sokal window on a sparse
indicator returns windows of 0–67 out of 32 000, with entries on the 0.5 floor, i.e. no usable
correlation time. S5′ uses the excursion count, whose uncertainty is `sqrt(n)` by construction and
needs no window, and the chain cluster for arm-level uncertainty.

---

## 4. The criterion

**R-pre — pre-condition (checked before any statistic is computed; failure gives INCONCLUSIVE, not
FAIL).**

1. `T*` is the **largest** threshold `T` such that the pilot (§6.2) predicts **at least 5
   excursions** in **every** one of the four arm–spin cells at the planned exposure. R3 of
   `docs/P6_I_revised_criteria.md` is thereby satisfied by construction rather than checked
   afterwards. If no `T >= 8` qualifies, **R-pre fails** and the required exposure is reported.
2. The design has `m >= 4` chains per arm, so every interval has `>= 6` dof.
3. Both arms' chains have equal measurement count.
4. Every cell has a non-zero excursion count at `T*` at the planned exposure (a zero count cannot
   support a ratio estimator).

**S5′.a — tail-residence-rate equivalence.** For each spin `s`, the 98.75 % interval for
`r_s = rhat_D,s / rhat_E,s` at threshold `T*` must lie inside `[1/phi, phi]`.

**S5′.b — residence-length equivalence.** For each spin `s`, the 98.75 % interval for the ratio of
mean `full`-sector residence lengths (arm D / arm E) must lie inside `[1/phi_len, phi_len]`.

**Decision rule.**

```
S5' = (a_up and a_dn and b_up and b_dn)
PASS         iff every clause's interval lies inside its band [1/phi, phi]
FAIL         iff some clause's interval lies entirely outside its band
               (lower bound > phi, or upper bound < 1/phi)
INCONCLUSIVE otherwise, and whenever R-pre fails.
```

**Vocabulary.** PASS, FAIL and **INCONCLUSIVE** are the only outcomes. INCONCLUSIVE is a
first-class result, not a delayed FAIL and not a soft PASS: it certifies that the exposure bought by
the run does not decide the question.

## 5. Uncertainty, and what each outcome means

**5.1 Within a cell.** An excursion count `n` at a fixed exposure is `Poisson(n)` to the extent that
excursions are independent episodes; its uncertainty is reported as the exact Poisson interval or,
equivalently, `sqrt(n)`. The audit's §3.7 shows excursions are themselves clustered in time, so this
is an *optimistic* per-cell uncertainty and is never used for an arm-level claim.

**5.2 At the arm level.** The comparison uses the chain as the replicate. With `m` chains per arm
and per-chain rates `x_1..x_m`:

```
mean_a     = sum(x_i) / m
sd_a       = sqrt( sum((x_i - mean_a)^2) / (m - 1) )
CV_a       = sd_a / mean_a
Var(log r) = CV_D^2 / m_D + CV_E^2 / m_E
interval   = exp( log(rhat) +- t_{1-alpha/2, m_D+m_E-2} * sqrt(Var(log r)) )
```

This is a cluster interval, not a measurement-level one: chain-to-chain scatter sets the width,
which is exactly what the measurement-level tests concealed. The dof and both CVs are reported with
every verdict.

**5.3 The three outcomes are different claims.**

| outcome | claim | what it excludes |
|---|---|---|
| PASS | the arms agree **to within the margin** at 98.75 % per clause | a *material* difference; **not** a small one |
| FAIL | a material difference (beyond `phi`) is established | any claim about *which* mechanism caused it |
| INCONCLUSIVE | this exposure cannot decide | nothing — and it says so |

In particular: **a statistically significant difference whose interval lies inside the band is
INCONCLUSIVE, never PASS.** Equivalence is claimed only when the interval is *inside* the band. That
clause is the criterion's answer to Task 4's requirement to "distinguish absence of evidence from
evidence of equivalence": absence of evidence is an interval that is too wide, evidence of
equivalence is an interval that is narrow and inside the band, and they have different names.

**5.4 The `max_order` clause is removed, with the reason on the record.** A maximum is a
single-event statistic: it carries no uncertainty, cannot be replicated, and its comparison has an
effective size of ~0.5 and a likelihood ratio of 1.58 per FAIL (audit §4.3–4.4). "Coverage of the
order range" is the right *physical* idea, and a **rate at a fixed threshold** is its correct
implementation: it counts how much tail there is rather than which single measurement got furthest.
The threshold is fixed by R-pre, not by where the arms happen to sit.

## 6. Exposure: how `m` and `T*` are fixed before the run

**6.1 The rule.** `m` is set by §6.3, evaluated on a pilot whose role is *exposure estimation only*.
The pilot may not be used to establish any physical result, and no arm comparison is computed from
it.

**6.2 The pilot.** `m0 = 4` chains per arm at the production measurement count (16 000), same point
and Hamiltonian as P6-H/P6-I, fresh explicit seeds, `>= 4` chains so the CV has `>= 3` dof. From it:
per-chain excursion rates on a threshold ladder, per-chain `full`-sector residence lengths, and the
between-chain CVs `CV_a(T)`.

**6.3 The exposure requirement.** With `z = t_{1-0.05/8} = 2.4977` (98.75 % two-sided, Bonferroni
over four clauses), the target sensitivity `kappa = 1.25` and the clause's margin `phi`:

```
m_clause = z^2 * ( CV_D^2 + CV_E^2 ) / log(phi/kappa)^2
m        = max( ceil(m_clause) over the four clauses, 4 )
```

`log(phi/kappa)` is 0.4700 for the rate clauses (`phi = 2`) and 0.18232 for the length clauses
(`phi_len = 1.5`); `phi/kappa` is the ratio of the equivalence margin to the target sensitivity, so
it is > 1 for both.

The branch that supplies `CV_a^2` is fixed by a pre-declared test on the pilot:

* **case A — over-dispersion is chain-level** (the between-chain variance does not shrink with
  `n_meas`): use the pilot's measured `CV_a^2`, as in §6.4.
* **case B — the pilot is Poisson-consistent between chains** (`chi2 = sum_i (x_i - mean)^2 / mean`
  on `m0 - 1` dof below its 99th percentile): the over-dispersion seen at two chains per arm was
  *temporal*, not per-chain, and the cheaper `CV_a^2 = 1 / (n_meas * lambda_a)` applies.

Both branches' formulas are stated here so that neither is invented after the fact. Which branch was
taken, and the numbers it produced, are recorded in the manifest before the production run.

**6.4 What this implies at the observed design input — an illustration, not a result.** Using the
audit's 2-chains-per-arm CVs at `T = 10` (the largest R3-compliant threshold there) as the design
input, case A gives:

| clause | per-chain values (arm D, arm E) | `CV_D^2 + CV_E^2` | `m_clause` | `m` |
|---|---|---|---|---|
| **tail rate, `up`** | excursions 14, 2 / 7, 7 | **1.125** (CV 1.061, 0.000) | 31.8 | **32** |
| tail rate, `dn` | excursions 7, 9 / 4, 6 | 0.111 (CV 0.177, 0.283) | 3.1 | 4 |
| residence length, `up` | 13.80, 13.91 / 15.00, 16.18 | 0.003 (CV 0.006, 0.054) | 0.5 | 4 (floor) |
| residence length, `dn` | 18.20, 13.77 / 16.70, 11.13 | 0.118 (CV 0.196, 0.283) | 22.2 | 23 |

`m = 32` chains per arm, bound by the `up` tail-rate clause. Two features of this table are worth
recording because they are the pilot's whole justification:

* the binding CV is arm D's `up` excursions split 14 : 2 across its two chains, while arm E's are
  split **7 : 7** — so `CV_E^2` comes out exactly 0 from two chains, and the design input is
  effectively one arm's two numbers;
* using per-chain *measurement* rates instead of per-chain *excursion* rates at the same threshold
  inflates the required `m` from 32 to 50 (CV 1.247/0.455 instead of 1.061/0.000), because the
  measurement rate double-counts the long excursions the criterion is about. The excursion count is
  the better-conditioned statistic, which is a second, independent argument for the unit chosen in
  §3.3.

**These CVs are estimated from two chains each and are the dominant uncertainty in the entire
calculation** — which is precisely why §6.2's pilot exists and why `m` is fixed from it, not from
this table. The table's purpose is to fix the *order of magnitude*: the answer is **tens of chains,
not a longer chain**, and the cost is set by the number of independent sequences rather than their
length.

**6.5 Pre-declared operating bands.** At `m = 32` — but with **each clause still using its own
pilot CV**, which is the point of reporting the clauses separately — the half-widths in log are
0.468 (`up` rate), 0.147 (`dn` rate), 0.152 (`dn` length) and 0.024 (`up` length), giving these
bands, fixed in advance:

| clause | PASS band for the observed ratio | FAIL band |
|---|---|---|
| tail rate, `up` | `[0.799, 1.252]` | `< 0.313` or `> 3.195` |
| tail rate, `dn` | `[0.579, 1.726]` | `< 0.432` or `> 2.317` |
| residence length, `up` | `[0.683, 1.465]` | `< 0.651` or `> 1.536` |
| residence length, `dn` | `[0.776, 1.289]` | `< 0.573` or `> 1.746` |
| **overall** | **`[0.799, 1.252]`** (the intersection) | any clause's FAIL band |

The bands are recomputed from the pilot CV and **reported before the production run**; they are not
adjusted afterwards. A criterion that cannot state its own bands in advance cannot be frozen.

Note what the overall band means: at this exposure a genuine 15 % tail-rate deficit would still
PASS, because the interval `0.85 x [0.626, 1.598] = [0.53, 1.36]` fits inside `[0.5, 2]`. **S5′
certifies equivalence within a factor of two and cannot distinguish a 20 % deficit from none.** It
is an instrument for a numerical-reliability question, not a precision measurement, and §10 forbids
reporting it as one.

**6.6 No silent extension.** If the pilot's requirement exceeds a pre-declared ceiling — set here at
**`m = 64` chains per arm (1 024 000 measurements per arm)** — the run is **not** started with a
longer chain and **not** silently enlarged. S5′ returns INCONCLUSIVE, the required exposure is
reported, and the decision returns to whoever authorised the stage. (`docs/P6_I_*` §7 forbids
automatic increases; this criterion inherits that discipline rather than relaxing it.) The ceiling
is set at twice the §6.4 illustration, so a pilot that confirms the two-chain CVs leaves margin
rather than landing exactly on the limit; a pilot whose CVs exceed twice the design input stops the
run instead of escalating it.

## 7. Freeze, and why S5′ cannot be applied to the existing data

**7.1 Freeze mechanism.** This document is hashed into the stage's checkpoint manifest **before**
the validation run and re-verified unchanged **after** it, by the same two-mode checker the project
already uses (`tools/p6i_checkpoint.py --v2`, `tools/p6j_checkpoint.py --v2`: criteria hashes
compared against the frozen record, per level-2 section). A criterion whose text changed between the
freeze and the verdict is not the criterion that was frozen. `T*`, `m`, the branch of §6.3, the CVs
and the bands of §6.5 are recorded in the same manifest as *pre-declared*, with their values fixed
before measurement.

**7.2 It is undefined on the P6-H / P6-I data, and that is checkable in advance.**

* At `T = 11` and `T = 12` the deciding bins hold 1–10 excursions against R3's floor of 5 expected
  events per cell — R-pre fails on all of those cells (audit §4.2).
* At `T = 10`, R3 holds, but the design has **2 chains per arm** against R-pre's floor of 4, and
  `m = 2` cannot support §5.2's cluster interval at the required confidence — R-pre fails.

Both failures are visible *before* any statistic is formed, which is the point: S5′ is not a rule
that could have been swapped in after the fact to convert a FAIL into a PASS. Applied to the
existing trajectories it returns **INCONCLUSIVE**, and it would have returned INCONCLUSIVE whatever
those trajectories had contained. P6-I's FAIL stands as the frozen verdict of the frozen rule; S5′
neither overturns nor inherits it.

**7.3 The one thing the audit's data may legitimately contribute.** §6.4's design input — the
2-chain CVs — is an exposure estimate. It fixes the order of magnitude of `m` and is superseded by
the pilot. Nothing in S5′'s verdict path reads a P6-H or P6-I number.

## 8. What S5′ does not test

* **Not ergodicity or accessibility.** That is I1/S3's deterministic structural test and it passes
  on both arms; S5′ is a *rate* criterion and cannot detect an absorbing state.
* **Not the sampler's correctness.** `sign`, `M_loc²`, `n`, `D_occ` and `chi_loc` remain checked
  against the ED oracle by the existing criteria; a rate ratio of 1 is not a correctness proof.
* **Not a phase transition.** Per AGENTS.md the output of this project is a *crossover map*; a
  tail-rate ratio is a mixing diagnostic on the map's numerical reliability, not a physical
  observable, and S5′ is forbidden from being reported as one.
* **Not `M_loc²`.** S5′ protects the observable's numerical integrity; it does not measure it.
* **Not any point but the one validated.** A PASS is local to the validated `(x, y)`, `beta`,
  `n_tau`, `U`, `D`, `gamma`, `amplitude` and move set. It transfers to another point only through a
  new validation at that point.
* **Not a precision statement.** §6.5: the realised resolution is ±25 % on a rate ratio.

## 9. Cost

At the §6.4 illustration (`m = 32` chains per arm, 16 000 measurements each):

| arm | measurements | s / measurement | wall (single core) |
|---|---|---|---|
| D | 512 000 | 0.00184375 | 944 s (15.7 min) |
| E | 512 000 | 0.008118125 | 4 157 s (69.3 min) |
| **total** | 1 024 000 | — | **5 100 s ≈ 85 min** |

Against the P5 production exposure (32 000 measurements per arm, 318.8 s single-core) that is **16×
the exposure** and 16× the wall-clock, arm E dominated. Two workers bring the wall time to the
arm-E figure (≈ 69 min) with the D arm finished in under 16 min. At the §6.6 ceiling (`m = 64`) the
figures double to 1 888 s and 8 313 s.

The comparison worth recording: an *equally decisive* test built on the measured clustering by
lengthening a single chain instead would need `~1e6` measurements **per arm** (audit §4.4, the
80 %-power figure against a 2× difference under the measured design effect) — roughly **30×** the
P5 exposure, spent on a within-chain autocorrelation whose window the audit found unestimable at the
deciding thresholds, and with no chain-to-chain replication to fall back on. Replicating chains is
both cheaper and better identified. **The fix is more chains, not longer ones** — provided §6.3's
branch test confirms the over-dispersion is chain-level; if it is temporal, case B applies and the
run is much cheaper.

## 10. Pre-declared readings of a future run

Frozen so that a future verdict can be checked rather than argued:

| observation | reading |
|---|---|
| PASS on all four clauses | arm E's tail exposure is equivalent to arm D's within the band; the arms may be used interchangeably for the tail witness, and multi-point validation may proceed subject to §8 |
| FAIL on any clause toward arm E | a material tail deficit in arm E; the sampler is not validated and no production scan may use it until the mechanism is found (AGENTS.md: "If a validation fails, STOP") |
| INCONCLUSIVE, R-pre failed | the planned exposure cannot support the test; report the required `m` and stop — do not extend automatically |
| INCONCLUSIVE with R-pre satisfied | the exposure was adequate but the outcome is genuinely intermediate; report and stop |
| any interval excludes 1 but lies inside the band | INCONCLUSIVE, **never** PASS — a real but immaterial difference |
| `T*` chosen as anything other than the largest R3-compliant threshold | invalid; the criterion was not applied as frozen |
| a PASS reported as evidence that the two moves mix equally in any absolute sense | invalid; §5.3's claim is relative and bounded by `phi` |

## 11. Status

Proposed and frozen for future use; **not applied** to the existing data, per P6-J's authorization
("Do not apply a newly designed criterion retrospectively to manufacture a PASS"). Whether to fund
§9's run is the decision recorded in `docs/P6_J_decision_report.md` §Q8, which reports it as
BLOCKED — named, costed, and unauthorised. §8's residence-length clause is cheap (23 chains of the
32, and the `up` half of it only 4) and is the earlier-deciding part of the criterion; a future
stage may reasonably conclude that the tail-rate half is not worth its price, and that conclusion is
compatible with this document because the criterion keeps INCONCLUSIVE as a first-class outcome.
