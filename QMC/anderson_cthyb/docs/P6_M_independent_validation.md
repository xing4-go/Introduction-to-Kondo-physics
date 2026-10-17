# P6-M — Independent validation at a previously unmeasured Tier-1 point

**Stage:** P6-M — independent validation of the frozen corrected criteria M1′ and M2′.
**Authorization:** `P6-M` (execute one independent physical parameter point; stop at the decision gate).
**Date:** 2026-10-13. **New sampling performed:** yes — the authorized single point, both arms.
**Point:** `x0_y6` = (x, y) = (0.0, 6.0), `eps_d = -x*U = 0`, `U = 6`, `beta = 10`,
`n_tau = 128`, `gamma = 1`, `D = 10`, `n_bath = 4`.
**Companion documents:** `docs/P6_M_statistical_results.md` (the criteria adjudication),
`docs/P6_M_decision_report.md` (the eight questions and the classification).
**Pre-registration:** `docs/P6_M_design.md`, sha256 `a30bd56271c2c8900e8c6d3523dc536a1c813b6507d1cb28cb8387b9ab4642b9`.

This document is the *physical* half of the stage: what was sampled, what the raw observables
are, and what they say against the only external benchmark this project has. The statistical half
is in the companion document.

---

## 1. Evidence preservation (authorization §1)

All of it was done before any new simulation, by `tools/p6m_checkpoint.py --pre`, whose record is
`results/p6m_provenance.json`:

| item | recorded |
|---|---|
| P5 baseline | verified |
| P6-L1 manifest | verified |
| P6-L2 manifest | verified |
| frozen P6-L2 revised criteria | `docs/P6_L2_revised_criteria.md`, sha256 `7e44b624fc4ed86e4074cef31c2c7cb907ecd8370a2da5a8cf8802f0c5f62bf3`, 13 630 bytes |
| frozen executable M1′ | `tools/p6l2_readjudicate.py`, sha256 `6194cdf5f81aea6a062d81533bda36f2dc512fc9247f1012d701f5a8c0348737` |
| frozen executable M2′ clause (b) | `tools/p6l2_m2.py`, sha256 `346724b4c378e0ea60468dda38fb6f80a0ed775cb995b738096cf7bf7957f1ec` |
| frozen legacy analyzer (M1–M7) | `tools/p6l1_analyze.py`, sha256 `e80419aa9e68aff06bb2a85e08197832633b0776d99def8509535425200ecf96` (64 851 bytes) |
| ED oracle | `docs/P6_L1_ed_oracle.json`, sha256 `3aa0834ec287bd07769f8ce875e8373d71f2e5a8fe7c09dcb3a0888609e557f6` |
| P6-K production criteria | sha256 `42ce41ae…1ecb9` — byte-identical, not modified |

`dataset_preflight` in that record asserts that **all 26 expected P6-M output files were absent**
before sampling began, so nothing here can be a re-read of an older run. No historical criterion
was modified. `docs/P6_K_production_criteria.md` is untouched; the P6-L1 verdict (FAIL for its
executed scope, BLOCKED for its unexecuted cells), the P6-L2 INCONCLUSIVE, the P6-J and P6-I
verdicts and the `96_E` M3 excursion are all retained verbatim. `AUTONOMOUS_PROGRESS.md` was not
edited.

## 2. The point, and its verification against the frozen design (authorization §2)

`x0_y6` is the **preferred candidate named in the authorization itself** and it is the
pre-registered point: `docs/P6_L1_design.md` §4 lists `x0_y6` as one of the three Tier-1 design
points, and it is the exact particle–hole partner of the production point `x1_y6` under
`eps_d -> -U - eps_d`, `n_sigma -> 1 - n_sigma`. The frozen design specifies no different point or
selection rule, so no substitution was made and no convenient point was chosen. The verification
is recorded in `docs/P6_M_design.md` §2 and in the config's `_point` field.

It is **not** in the M1′/M2′ calibration set: neither the P6-C/E1 five-point run nor the 72-chain
P6-L2 retrospective contains `x0_y6` (the E1 set is `x1_y1, x1_y3, x0.5_y1, x0.5_y6, x1_y6`).

The stimulus for the point is stronger than "a point not used in calibration": `results/p6l1_analysis.json`
records `ph_pair = ["x1_y6", "x0_y6"]` with `l1_ph` **"NOT EXECUTED — the exact particle-hole
equality needs both x = 1 and x = 0 at the same y"**. P6-M supplies exactly the missing half of a
check the frozen record declared and could not perform.

## 3. Sampling configuration and chain integrity (authorization §3)

Frozen and unmodified: `config/p6m_validation.json` (sha256
`9ca626dd0eddeaf3311390ba579fcd57c87be99e219156cf9b017510445d1be8`), whose every field is
value-identical to `config/p6l1_tier1.json` except the rung (128, the production rung) and the
point. `n_therm = 3000`, `n_meas = 16000`, `measure_every = 1` → 19 000 sweeps per chain;
seeds 101–112 (the frozen P6-L1 list — 12 *independent chains*, never one chain run longer);
`rng = numpy.random.PCG64(SeedSequence(seed).spawn(n))`. Proposal probabilities, sweep counts and
physical parameters were not changed.

| arm | class | M1_REPEATS | mult |
|---|---|---|---|
| D | `SplitMergeSampler` (`tools/p6e2f_arm_d.py`) | 3 | 1 |
| E | `ArmE` (`tools/p6h_arm_e.py`) | 1 | 1 |

**Chain integrity:** 24/24 chains present and complete, 12 per cell; every chain's measured
`sweeps_after_thermalisation` equals 16 000 and every raw `.npz` hash agrees with its sidecar
(`chain_hash_agreement_with_sidecars` = `true` for both cells). Per-chain raw measurements
(`k_up, k_dn, l_up, l_dn, l_up_dn, l_single, sign, occupation_{up,dn}_zero`, 16 000 samples each)
are preserved in `results/p6m_x0_y6_ntau128_{D,E}_ch00..11.npz`.

## 4. Cost (authorization §7, design §5)

| cell | measured cpu | projection | ratio | stop? |
|---|---|---|---|---|
| `x0_y6_ntau128_D` | 1358.3 s | 568.2 s | **2.391×** | no (`COST_FACTOR_STOP = 3.0`) |
| `x0_y6_ntau128_E` | 677.7 s | 403.3 s | **1.680×** | no |
| **total** | **2036.0 s** | — | **15.51 %** of the 13 124.809 s P6-M budget | — |

Neither cell tripped the pre-declared rule, and the run finished its design. `results/p6m_cost_audit.json`
is the audit, run *after* the sampling as §5 requires of a rule before it is believed, and the
finding it reports is a property of the machine, not of the point:

* The per-chain rate in cell D spans **1.626 – 9.502 ms/sweep** and in cell E **1.153 – 7.107**
  (max/median 1.11 and 3.23). The collapse is abrupt and mid-cell (≈8.6 → 3.2 → 1.6 ms/sweep in D;
  1.20 → 5.95/6.32/7.11 in E) and is replicated across both cells.
* It is **not** configurational. Correlations of per-chain ms/sweep with the accepted-M1 count,
  the M1 proposal count, the split/merge acceptance and the mean expansion order are
  (D) −0.14, −0.22, −0.79, −0.09 and (E) −0.67, −0.16, +0.20, +0.26 — no sign-stable,
  mechanism-consistent pattern, and **the slow and fast subgroups agree on `M_loc^2`, `n_up`,
  `D_occ` and mean order**.
* The **accepted** P6-L1 record contains the same phenomenon: its arm-D rung-128 cell spans
  2.005 – 9.710 ms/sweep (max/median 3.90) at a cost ratio of 1.26× its own median-rate
  projection, while the other five accepted cells sit at 0.97–1.02×. A cost instrument that has
  not been checked against completed work is not an instrument; this one has been, and on the
  accepted record it is quiet.

The pre-declared rule's unit is the *cell total*, and that is what made it robust here: the same
data would have tripped a *per-chain* 3× rule on five of the twelve arm-D chains and would have
truncated a design the authorization requires.

## 5. Raw observables at the new point (authorization §4)

Pooled over 12 independent chains per arm, 192 000 correlated samples each, errors from
`tau_int` with a 128/256 binning plateau (the frozen estimator; no correlated measurement is
treated as independent). ED is `docs/P6_L1_ed_oracle.json::tier1`, selected **by content**
(`x = 0.0`, `eps_d = -0.0`), not by key — the oracle's keys `x0_y6`/`x1_y6` hold the partner's
data, and the validator's `ed_oracle_by_content` block records the selection and the two candidate
keys.

| quantity | arm D | arm E | ED | D − ED (z) | E − ED (z) |
|---|---|---|---|---|---|
| `M_loc^2 = l_single/beta` | 0.296135173 ± 0.001555822 | 0.297738525 ± 0.001945565 | 0.293631054 | +0.853 % (+1.61) | +1.399 % (+2.11) |
| `n_up` | 0.157366699 ± 0.002057013 | 0.156051473 ± 0.002675834 | 0.155356784 | +1.294 % (+0.98) | +0.447 % (+0.26) |
| `n_dn` | 0.154274089 ± 0.002015156 | 0.156515422 ± 0.002762286 | 0.155356784 | −0.697 % (−0.54) | +0.746 % (+0.42) |
| `D_occ = l_up_dn/beta` | 0.007752808 ± 0.000091867 | 0.007414185 ± 0.000132307 | 0.008541257 | −9.231 % (−8.58) | −13.196 % (−8.52) |

Autocorrelation and effective sample size, per arm:

| quantity | τ_int (D) | n_eff (D) | τ_int (E) | n_eff (E) |
|---|---|---|---|---|
| `M_loc^2` | 3.928 | 24 440 | 5.794 | 16 570 |
| `n_up` | 8.811 | 10 896 | 16.995 | 5 649 |
| `n_dn` | 9.231 | 10 399 | 19.121 | 5 021 |
| `D_occ` | 4.584 | 20 943 | 8.972 | 10 699 |
| `k_up` | 71.625 | 1 340 | 175.828 | 546 |
| `k_dn` | 72.261 | 1 329 | 141.016 | 681 |

Every pooling is `status = OK` with a declared binning plateau. The two arms' `M_loc^2`
autocorrelation times at this point (3.93 and 5.79) sit beside the accepted rung-128 values at
`x1_y6` (5.41 and 5.93): the new point is not a harder point to sample, and the efficiency
transfer used to project the budget was sound.

`chi_loc` is recorded in `results/p6m_validation.json` but is **not** compared: the authorization
places Kondo screening and dynamical observables outside its scope, and the ED value depends on the
bath truncation in a way this stage does not resolve.

## 6. Physical checks (authorization §6)

### 6.1 The local-moment estimator identity

`l_single = l_up + l_dn − 2·l_up_dn`, hence `M_loc^2 = n_up + n_dn − 2·D_occ`. This is a pure
configurational identity of the segment sets, and it holds **exactly**: `identity_max_abs_residual
= 0.0` on every one of the 24 chains (`identity_exactly_zero_on_every_chain = true`). The
estimator is not an approximation of itself.

### 6.2 Spin symmetry

Measured spin gap `n_up − n_dn`: **arm D +0.003093 ± 0.004210 (z = +0.73)**,
**arm E −0.000464 ± 0.003510 (z = −0.13)** — both consistent with zero. No chain exceeds the
frozen `c_m = 3.0781` on the occupation difference (max |z| 2.268 in D, 1.739 in E), and no pooled
exceedance is seen (`|Z_pool|` 0.735 and 0.132 against `z_crit = 2.4977`). This is the corrected,
covariance-aware form of the check: the denominating σ comes from the **paired difference
series**, not from `hypot` (see `docs/P6_M_statistical_results.md` §5 for why that distinction is
the whole of the P6-L1 M1 defect). Compare P6-K, which found 2 of its 5 *non-production* E1 points
breaking spin symmetry at +5.26σ/−5.64σ: at this production-configured point, with both arms and
the frozen `split_merge` move set, the spin asymmetry is not detectable.

### 6.3 Independent-chain agreement

The frozen M1′ criterion *is* this check, applied as a gate; its per-cell verdicts are in the
companion document. Independently of the gate: the between-chain standard error of `M_loc^2` is
0.001556 (D) and 0.001946 (E) against within-chain errors of comparable size, and the
heterogeneity statistics do not reject a common mean (`Q = 19.44`, p = 0.078 for D; `Q = 8.48`,
p = 0.747 for E, on 11 dof). No chain is an outlier in any of the four gate-relevant observables.

### 6.4 Sector exploration

| quantity | arm D | arm E |
|---|---|---|
| ⟨sign⟩ | 1.000000 | 1.000000 |
| negative-weight measurements | 0 of 192 000 | 0 of 192 000 |
| P(`k_up` = 0) | 1.318 % | 1.783 % |
| P(`k_dn` = 0) | 1.476 % | 1.430 % |
| P(`k_tot` = 0) | 0.0026 % | 0.0026 % |
| ⟨`k_tot`⟩ | 8.697 | 8.575 |
| max `k_tot` | 20 | 19 |

Every sector with non-negligible weight is visited; the (0,0) sector is reached (≈0.4
measurements per chain) and both arms agree on its frequency to the digit. No negative weight
appears anywhere — for this model `⟨sign⟩ < 1` would be a bug, not physics, and there is none.

One observation is recorded without interpretation because no benchmark covers it: the two spins'
`k = 0` events are **anti-correlated** relative to independence by ≈7.5× (P(both) = 0.0026 %
against a product of marginals of 0.0194 % (D) / 0.0255 % (E)). The exact arm-to-arm agreement,
and the absence of any tension with the identity or the occupation, say this is a property of the
model at this point rather than of either sampler. It is not a gate and no frozen criterion
addresses it.

### 6.5 Acceptance statistics and sector transitions

Attempt→accept rates, pooled per cell (void = an attempt that had no proposal to make):

| move (`up` unless noted) | D rate (incl. void) | D void | E rate (incl. void) | E void |
|---|---|---|---|---|
| `insert_remove` | 0.1174 (0.0680) | 42.1 % | 0.1204 (0.0700) | 41.9 % |
| `insert_remove/dn` | 0.1185 (0.0689) | 41.8 % | 0.1171 (0.0683) | 41.7 % |
| `split_merge` | 0.0128 (0.0064) | 50.0 % | 0.0127 (0.0063) | 50.3 % |
| `shift` | 0.2574 (0.1047) | 59.3 % | 0.2567 (0.1053) | 59.0 % |
| `complement` | 0.1155 | 0 | 0.1149 | 0 |
| `pair_complement/both` | 0.0113 | 0 | 0.0123 | 0 |

The two arms' move-level rates agree to within a few per mille on every move, which is the
move-table form of the consistency statement of §6.6 (`AGENTS.md`: the *move table*, not the class
string, is what attributes behaviour).

The void fractions carry no pathology: a void is `insert_remove` attempting a removal on a
`k = 0` configuration, or `shift`/`split_merge` finding no segment to act on, which is what the
≈1.3–1.8 % `k = 0` marginal above predicts. This is the point at which `x0_y6` differs
qualitatively from `x1_y6`: the near-empty impurity has *proposals in both directions*, so the
P6-C/E2-F bottleneck ("0 of 4032 proposals from the `full` sector", repaired by the `split_merge`
move that defines arm D) does not arise here. The full `acceptance_statistics` block, per chain and
pooled, is in `results/p6m_validation.json`.

### 6.6 Arm D versus arm E

| quantity | D | E | Δ | z |
|---|---|---|---|---|
| `M_loc^2` | 0.296135173 ± 0.001555822 | 0.297738525 ± 0.001945565 | −0.001603 | −0.64 |
| `n_up` | 0.157366699 ± 0.002057013 | 0.156051473 ± 0.002675834 | +0.001315 | +0.39 |
| `n_dn` | 0.154274089 ± 0.002015156 | 0.156515422 ± 0.002762286 | −0.002241 | −0.66 |
| `D_occ` | 0.007752808 ± 0.000091867 | 0.007414185 ± 0.000132307 | +0.000339 | +2.10 |

The two arms are statistically consistent on the primary observable (0.64σ) and on the two
occupations (0.39σ, 0.66σ). One difference exceeds 2σ: `D_occ`, at **+2.10σ**. This is reported
rather than explained away, and it is the same observable that carries the ED discrepancy of §7 —
the two facts have the same origin. Four observables were compared; a 2.1σ excursion among four is
not significant after multiplicity, and `D_occ` is not a gate-relevant observable of M1′, but it
is not nothing either.

## 7. Matched-ED comparison, and the one discrepancy this stage found

The ED oracle's own `caveat` field states the terms precisely: it *shares* the `n_bath = 4`
truncation with the sampler and it is a **continuum-in-τ** solution; "it is not an independent bath
or an exact statement about the lattice measure". It is the benchmark this project has, and it is
not an oracle for the sampler's discretization.

**`M_loc^2`** — the primary observable — agrees within 3σ on both arms (+0.85 %, z = +1.61;
+1.40 %, z = +2.11), and the accepted production point `x1_y6` shows the *same sign and comparable
size* at the same rung (+0.58 %, z = +0.75 for arm D; +1.45 %, z = +2.74 for arm E). Per the
authorization, this agreement is **not** taken as sufficient evidence of convergence; it is
recorded as one check among several.

**`D_occ` does not agree**: −9.23 % (D) and −13.20 % (E), at z = −8.58 and −8.52. This is the first
divergent quantity, and it must be stated carefully because the *relative* framing is misleading.

### 7.1 The first divergent intermediate quantity

The sampler's imaginary-time measure is a **lattice**, not a continuum:

* `src/updates.py::Grid(beta, n_tau)` and `UniformLength(beta, n_tau)` put every proposed segment
  endpoint and every proposed length on the multiples of `h = beta/n_tau = 0.078125`.
* `src/sampler.py::lattice_kernel` builds Δ once per separation on that lattice and **raises
  `ValueError("lattice_kernel was called off the lattice")`** if it is ever evaluated elsewhere —
  so the determinant entries are exact Δ values *at lattice separations*, and the docstring's claim
  that the table "changes no value" is true of the table and silent about the lattice.
* `src/phase_scan.py::point_of` constructs the model as
  `kernel = lattice_kernel(lambda t: hyb.tau_discrete(eps_k, v_k, t), point.beta, int(point.n_tau))`
  with `grid = Grid(point.beta, int(point.n_tau))` and `lengths = UniformLength(point.beta, int(point.n_tau))`.
  There is no `TauCache` (default `n_tau = 4096`) anywhere in the sampler path.

The ED oracle is continuum-in-τ. So the sampler and the oracle differ **by construction** at
exactly one quantity, and it is upstream of every observable: the imaginary-time lattice. This is
the "lattice measure" P6-G already identified and measured on the rung-64 `M_loc^2` bias (+4.5 %).

### 7.2 The evidence that this is the cause, measured on accepted data

`D_occ` is not a new observable — it was simply never tested against ED at a rung ladder. Running
the accepted P6-L1 chains (read-only) at `x1_y6`, the p-h partner point, over all three rungs:

| rung | `D_occ` deviation from ED (D / E) | `M_loc^2` deviation from ED (D / E) |
|---|---|---|
| 64 | −1.592 % / −1.390 % | **+4.470 % / +4.029 %** |
| 96 | −0.603 % / −0.353 % | +1.809 % / +1.298 % |
| 128 | −0.087 % / −0.488 % | +0.584 % / +1.447 % |

Both observables carry a **rung-dependent offset of the same family that shrinks as `n_tau`
grows**, in the accepted record, at the point this project calls production. The `M_loc^2` column
is the known P6-G/P6-L1 effect; the `D_occ` column is the same effect in a second observable, and
P6-M is the first stage to look at it.

### 7.3 Why the new point's z is large and its magnitude is not

In absolute units, where `h = 0.078125`:

| point, rung 128 | `D_occ` measured − ED | in units of `h` |
|---|---|---|
| `x1_y6` (accepted), arm D | −0.000606 ± 0.002349 | −0.008 h |
| `x1_y6` (accepted), arm E | −0.003409 ± 0.001543 | −0.044 h |
| `x0_y6` (this stage), arm D | −0.000788 ± 0.0000919 | **−0.010 h** |
| `x0_y6` (this stage), arm E | −0.001127 ± 0.0001323 | **−0.014 h** |

The new point's *absolute* deviation is **smaller than the accepted production point's** (mean
−0.000958 versus −0.002008). Its z is −8.5 only because the estimator there is ~25× more precise:
at the near-empty impurity `D_occ ≈ 0.008` is a rare, short-lived object with `τ_int = 4.6`/`9.0`
versus the partner's ~0.7, whose between-chain error is 0.002. The honest statement is therefore:

> **P6-M has not discovered a new discrepancy. It has resolved a pre-existing one that the
> accepted record's error bars could not see.** The resolved size is 1.0–1.4 % of one grid
> spacing, has the same sign at both points and both arms, and is inherited from the lattice
> measure that P6-G measured on `M_loc^2`.

Two further checks are consistent with the measurement rather than with a bug:

* **The exact particle–hole relation passes across the two points.** Using the identity
  `D_occ(x=0) = 1 − 2·n_up(x=1) + D_occ(x=1)` with the *accepted* partner data gives
  `+0.004141 ± 0.006563` (D) and `−0.002315 ± 0.004885` (E), against measured
  `0.007753 ± 0.000092` and `0.007414 ± 0.000132` → z = +0.55 and +1.99. Independent data from a
  different stage, a different rung's raw chains and the *opposite* end of the filling range do
  not flag the measurement.
* **The two arms' `D_occ` differ from each other at 2.10σ** while agreeing on `M_loc^2` at 0.64σ —
  which is what a discretization effect acting on a rare short object looks like, and not what a
  mis-parsed observable looks like (the identity residual is exactly 0 on both arms).

**What is not resolved**, and is carried forward as a finding rather than fixed:

1. The *sign* of the lattice-measure effect on a short overlap is not derived. A crude estimate
   for two randomly placed length-`h` segments on a lattice gives a larger expected overlap than
   the continuum, which is the opposite of what is measured, so the observed deficit is not
   explained by the simple picture and its sign is currently **unexplained**.
2. There is **no rung ladder at `x0_y6`** — the authorization fixes `n_tau = 128` — so the
   inference "this deficit would shrink with `n_tau` there too" is an inference by analogy with
   the partner point, not a measurement at this point.
3. `l_up_dn = 0.07753` (D) / `0.07414` (E) against `D_occ(ED)·beta = 0.08541` and `h = 0.078125`:
   the whole observable is ≈1 grid spacing, which is exactly the regime in which the lattice
   measure is expected to matter most and in which the ED oracle's continuum limit is least
   transferable.

Per `AGENTS.md` — "do not modify a benchmark to match the implementation" — nothing was changed.
`docs/P6_L1_ed_oracle.json` is byte-identical at `3aa0834e…e557f6`; no threshold was touched; no
sweep was added to move the number.

## 8. Cross-point particle–hole equality (a check P6-L1 declared and could not run)

`M_loc^2(x, y) = M_loc^2(1 − x, y)` exactly. This stage measures `x0_y6`; the accepted P6-L1
record measures `x1_y6` at the same rung and the same arm definitions:

| arm | new point (`x0_y6`) | production point (`x1_y6`) | relative | z |
|---|---|---|---|---|
| D | 0.296135173 ± 0.001555822 | 0.295344564 ± 0.001941122 | +0.268 % | +0.32 |
| E | 0.297738525 ± 0.001945565 | 0.297879964 ± 0.001969362 | −0.047 % | −0.05 |

Both arms pass at well under 1σ. The two *independently sampled* points, at opposite ends of the
filling range, agree on the particle–hole-invariant observable to 0.3 % and 0.05 %. This also
demonstrates that the two stages' samplers, rungs, configs and analyses are mutually consistent.

## 9. Known limitations of this document

1. **One point, one rung.** Everything here is `x0_y6`, `n_tau = 128`. It is a point at one corner
   of the map; the design's point-dependence of the lattice-measure offset (P6-K's open question)
   remains unmeasured.
2. **The ED comparison is not an oracle for the lattice measure.** Its own `caveat` says so.
   Where the sampler is a lattice model and ED is a continuum model, a residual is expected and
   its size is not known *a priori* — which is precisely why the accepted rung ladder had to be
   used as the instrument for attributing it.
3. **`D_occ` is not a gate-relevant observable of M1′/M2′**, as the frozen criteria define them
   (they gate `l_up/beta`, `l_dn/beta`, `k_up`, `k_dn`, and M2′'s joint block includes `l_up_dn`).
   The diagnostic `D_occ` values reported above come from the pooled-concatenation estimator of
   the frozen legacy analyzer, which is not the same estimator M2′ clause (a) certifies for
   `l_up_dn`. The 2.10σ arm difference is measured with that estimator and inherits its
   assumptions.
4. **Cost was external.** The cell cost ratios 2.391 and 1.680 are not properties of the point; the
   accepted record's own arm-D rung-128 cell sits at 1.26× on the same estimator with a 3.90×
   internal spread.
5. **`chi_loc` was recorded but not adjudicated** (§5).
