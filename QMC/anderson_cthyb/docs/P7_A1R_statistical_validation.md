# P7-A1R section 4 — covariance-aware reassessment of the spin offset

Authorization, section 4, verbatim:

> Reassess the reported 3.33σ spin offset. Use covariance-aware paired spin-difference
> measurements. Account for Monte Carlo autocorrelation and independent-chain variability.
> Determine whether the offset represents: Statistical fluctuation. Underestimated uncertainty.
> Inadequate mixing. A genuine sampler defect. **Do not classify the offset as harmless solely
> because other observables agree.**

Instrument: `tools/p7a1r_spin_offset.py`. Record: `results/p7a1r_spin_offset.json` (gates
S1–S5 all PASS, exit 0, `--check` reproduces). **No sampling.** Every number below comes from the
retained per-measurement record `results/p7a1_smoke_chains.npz`
(sha256 `9e3a…`, recorded in the JSON) plus the live assembled model at the registered point.

---

## 0. The verdict, in one paragraph

The **reported significance is falsified** and the **offset itself is not resolved**. The gap
`⟨n_up⟩ − ⟨n_dn⟩ = +0.012845282106` reproduces exactly, and so does the recorded arithmetic that
turned it into 3.3269σ — but that arithmetic divides by `hypot(σ_up, σ_dn)`, which assumes the two
occupations are independent. They are not: measured `ρ(n_up, n_dn) = −0.5544`, because both are read
off the same configuration, and the difference series has `τ_int = 9.027` against `7.603` and
`7.819` for its components. Respecting both of those inflates the error by a factor **1.2728 on
the record's own estimator**, taking 3.33σ to **2.61σ**; on the best-supported error (a blocking
plateau flat over a 16× range of block sizes) it is **2.12σ**, and on the most conservative route
(`τ_int`) **1.96σ**. The offset is a **0.045 sd shift of the partial-sector segment-length
distribution**, present in 95.4 % of the gap, not a rare-event counting fluctuation. It is **not** a
mixing artefact (the four chains agree at χ²/ndf = 0.508, p = 0.677) and **no structural mechanism
for it exists** (the target density is exactly spin-symmetric at this point and the move set has no
spin-dependent branch) — but the data do not exclude a real 0.0128 effect either. At this exposure
the correct label is **INCONCLUSIVE**, and the instrument that says so is the error bar, not the
value.

---

## 1. The premise: the true value is zero, exactly (S1)

Nothing below is interpretable until this is settled, because if the model were *approximately*
symmetric then a nonzero `⟨d⟩` could be physics. It is not approximate.

`log_rho(C) = log_w_loc(C) + log|det M_up| + log|det M_dn|` with
`log_w_loc = −ε_d(l_up + l_dn) − U·l_up_dn + (h/2)(l_up − l_dn)`. At the registered point
`h = 0` (`params.h == 0.0`, measured), so `log_w_loc` is symmetric under `up ↔ dn`; and
`WeightModel.determinant` selects its kernel with `delta_up if spin == "up" else delta_dn`
(`src/local_weight.py:116`), so the determinant product is symmetric **iff** the two kernels are
one object. Measured on the live model: `model.delta_up is model.delta_dn → True`.

Nine configurations were swapped sector-by-sector and compared on the live model — spanning
`k = 0` on either side (the two branches of `determinant`), `k ≥ 2` on both sides (the sector where
the F8-B measure defect first appeared), and unequal segment counts:

| configuration | `(k_up, k_dn)` | `log_rho` | `|Δ log_rho|` | gap with a common summation order |
|---|---|---|---|---|
| `k0_empty_both` | (0,0) | 0 | 0 | 0 |
| `k0_full_both` | (0,0) | −60 | 0 | 0 |
| `k0_full_up_only` | (0,0) | 0 | 0 | 0 |
| `k0_empty_up_full_dn` | (0,0) | 0 | 0 | 0 |
| `k1_k1_different_lengths` | (1,1) | −4.143193066551612 | 0 | 0 |
| `k2_k1` | (2,1) | −4.25316941514727 | 0 | 0 |
| `k1_k2` | (1,2) | −4.25316941514727 | 0 | 0 |
| `k3_k2` | (3,2) | −15.08289679181697 | 1.776e−15 | **0** |
| `k2_k2` | (2,2) | −5.872558106506231 | 0 | 0 |

The single nonzero entry is one **half-ulp of the result** (`2^−52 × 15.08 = 3.55e−15`): `log_rho` is
a three-term sum and the swap exchanges the last two terms, so `(w + a) + b` and `(w + b) + a`
differ in the last bit. Floating-point addition is commutative but not associative. The claim that
this residual is round-off and not asymmetry is **proved, not asserted**: each configuration's two
determinant terms were also summed in a *common* (sorted) order, and that gap is **exactly 0** for
all nine. A real asymmetry cannot vanish under a reordering of the same two numbers. In addition,
`determinant("up", s)` and `determinant("dn", s)` for the *same* sector `s` agree bitwise
(max gap 0.0) in all eighteen comparisons, so no kernel or branch error is hiding inside the
product.

**Consequence.** `⟨n_up⟩ − ⟨n_dn⟩ = 0` is a theorem at this point. The offset is therefore never
physics: it is a fluctuation of a zero-mean estimator, or a defect in the dynamics. Note what this
does *not* say — it does not make the offset harmless, it makes it *unexplained*.

---

## 2. Is there a spin-dependent path in the dynamics? (S2)

The move set is spin-generic. Every `step(config, spin, rng)` reaches the spin only through
`config.spin(spin)` and `config.with_spin(spin, …)`; the acceptance draw comes from one shared
`accept` stream (`src/sampler.py:_do`); the per-spin RNG streams are spawned from a single
`SeedSequence`; and `SplitMergeSampler.sweep` runs the identical sequence of moves for each spin in
`SPINS`, with M4 last (`tools/p6_e2f_updates.py:244`). The only asymmetry in the control flow is the
*order* of `SPINS`, and order cannot bias a stationary expectation: each move satisfies detailed
balance against the same symmetric target, and a composition of kernels that each leave the target
invariant leaves it invariant. The measurement point is also sweep-symmetric —
`Sampler.run` measures at the top of the loop, after a complete sweep
(`src/sampler.py:437`).

What the recorded counters *can* say is whether the two spins' **acceptance rates** differ:

| move | attempted equal? | proposed (up/dn) | accepted (up/dn) | rate (up/dn) | Δ | binomial z | z with the counters' autocorrelation |
|---|---|---|---|---|---|---|---|
| `complement` | no (5 185 / 5 337) | 5 185 / 5 337 | 327 / 306 | 0.063067 / 0.057336 | +0.005731 | +1.24 | +0.32 |
| `insert_remove` | yes | 131 200 / 131 819 | 52 571 / 53 262 | 0.400694 / 0.404054 | −0.003360 | −1.76 | −0.45 |
| `shift` | yes | 27 361 / 27 587 | 16 671 / 16 592 | 0.609298 / 0.601443 | +0.007855 | +1.88 | +0.48 |
| `split_merge` | yes | 34 379 / 34 107 | 4 800 / 4 383 | 0.139620 / 0.128507 | **+0.011113** | **+4.27** | **+1.09** |

The `split_merge` row is the interesting one, and it is the row that would be cited if one wanted a
mechanism. It is not a mechanism, for two reasons that are both measurements rather than arguments.

1. **The binomial scale is a floor, not the error.** The counters are totals over a chain, not a
   per-sweep series, so no autocorrelation time can be measured for them. The accept decisions are
   correlated along the chain — with the observable's own `τ_int ≈ 7.60` as the order of magnitude,
   the effective number of independent proposals is ≈ 7 100 rather than 34 379, and the asymmetry
   falls to **1.09σ**. This is an order-of-magnitude correction, not a measurement, and the
   instrument that would make it a measurement **does not exist**: the record stores totals.
2. **A rate difference is not a code difference.** `M4`'s acceptance is a function of the
   configuration; the up and dn sectors are not identical configurations, so their acceptance rates
   differ *because the state differs*. The counters can distinguish "the two spins behave
   differently" from "the code treats the two spins differently" only if the code is inspected, and
   it is: there is no branch on the spin's identity anywhere in `updates.py` or in the move set.

The `split_merge` asymmetry is therefore consistent with being a *consequence* of the very
occupation offset under investigation, which makes it useless as independent evidence in either
direction. **This is a missing instrument, not a passing test**: a per-sweep acceptance record would
convert the floor above into a measured error, and it is recorded here as the first thing a
follow-on stage should retain.

---

## 3. The paired estimator, and the corrected significance (S3)

`d_i = (l_up,i − l_dn,i)/β` **is** `n_up,i − n_dn,i`: the record stores lengths and the occupation
is the length over β. The paired series is not an approximation to anything and its error carries
the full covariance of the two occupations with no independence assumption.

The recorded route was reproduced first, and it reproduces exactly:

| quantity | recorded | recomputed |
|---|---|---|
| `⟨d⟩` | 0.012845282106452083 | 0.01284528210645208 |
| `error` on `n_up` | 0.002783465298946434 | 0.002783465298946434 |
| `error` on `n_dn` | 0.0026758533589279682 | 0.0026758533589279682 |
| `σ = hypot(σ_up, σ_dn)` | 0.0038610711297417263 | 0.0038610711297417263 |
| `z` | 3.326870102833699 | 3.326870102833699 |

The record's per-observable `error` field is a **32-bin leave-one-bin-out jackknife of the
sign-weighted mean** (`src/observables.py:204`), reproduced to the last digit. So the recorded
number is not in question; what is in question is the *shape* of the error.

### 3.1 Every route to `σ(⟨d⟩)`

| route | σ | z = ⟨d⟩/σ |
|---|---|---|
| **recorded**: `hypot` of two 32-bin jackknives (assumes independence) | 0.0038611 | **3.327** |
| paired jackknife, 8 bins | 0.005269 | 2.438 |
| paired jackknife, 16 bins | 0.005389 | 2.384 |
| **paired jackknife, 32 bins** (the record's own estimator, now paired) | 0.004915 | **2.614** |
| paired jackknife, 64 bins | 0.005773 | 2.225 |
| paired jackknife, 128 bins | 0.006639 | 1.935 |
| **blocking plateau** (median over the 5 rungs with ≥ 16 blocks) | **0.006069** | **2.117** |
| `τ_int` route, `sqrt(2 τ Var/N)` | 0.006547 | 1.962 |
| between-chain scatter, `sd(4 chain means)/√4` | 0.004665 | 2.753 |
| inverse-variance weighted chain mean | 0.006527 | 1.968 |
| between-chain χ² about zero (4 dof) | — | p = 0.173 |

Two of these deserve their justification stated.

**The blocking plateau is a plateau.** The curve for `d`, extended past the standard ladder:

| block size | 64 | 128 | 256 | 512 | 1024 | 2048 | 4096 | 8000 |
|---|---|---|---|---|---|---|---|---|
| blocks | 500 | 250 | 125 | 62 | 31 | 15 | 7 | 4 |
| σ | 0.006085 | 0.006057 | 0.006069 | 0.006295 | 0.006031 | 0.005219 | 0.003916 | 0.004665 |

The five rungs from 64 to 1024 agree to **4.4 %** (max/min = 1.0438) — a flat plateau across a 16×
range of block size. Past 1024 the curve *turns over*, because 15 blocks or fewer are too few for a
variance of block means to mean anything; those rungs are excluded by block count, a criterion
independent of the values, and reported separately. The plateau value is the median of the
surviving rungs. (Note the turnover: 0.005219 < 0.006069. A rule that took the largest block size,
or the value nearest the last, would return something *smaller* than the plateau — the direction
that flatters the significance.)

**The `τ_int` route is the conservative one**: `τ_int(d) = 9.027` (window 39, well inside the
N/10 = 3200 guard), giving `sqrt(2 × 9.027 × 0.075969/32000) = 0.006547`.

### 3.2 The decomposition of the inflation — and the part that is a choice

`hypot(σ_up, σ_dn)` is not merely "smaller"; it is larger than the truth by a factor that factors
cleanly, and the factoring separates properties of the data from choices of the analyst:

```
σ_paired(jackknife-32) / σ_recorded = 1.272843
    = 1.246593   (a) covariance: sd(d) / hypot(sd_up, sd_dn), estimator-free
    × 1.089647   (b) sqrt(τ_int(d) / τ_int(n_up))
    × 0.937053   (c) residual of the hypot *form*

σ_paired(blocking plateau) / σ_recorded = 1.571838 = 1.272843 × 1.234903
                                                    └── route: plateau / jackknife-32
```

- **(a) is exact and involves no error estimator at all.** The per-measurement sd of `d` is
  0.275625 while `hypot(sd_up, sd_dn) = 0.221103`; the ratio squared is
  `Var(d)/(Var_u + Var_d) = 1.5540`, i.e. `sd(d)² = sd_u² + sd_d² + 0.027083`, where the extra term
  is `−2 Cov(n_up, n_dn) > 0` because `ρ = −0.5544`. The two occupations move *oppositely* about
  their means, as they must: they are read off the same configuration's occupation times.
- **(b)** is the measured `τ_int` ratio. The difference decorrelates **more slowly** than either of
  its parts — a spin-channel correlation time longer than the charge one, which is the physical
  reason the naive route fails and which no error formed from the components can see.
- **(c) is below 1** and is a small residual of the hypot *form*: `hypot(σ_up, σ_dn)` is not quite
  the same functional of τ and Var that the paired route is. It is reported so that the correction
  does not depend on it.
- The **route factor 1.2349** takes jackknife-32 to the plateau. This is the only part that is a
  choice rather than a property, and it is reported separately for exactly that reason.

**Discounting the route factor entirely still leaves 2.614σ**, because (a) and (b) alone refute
3.327. That is the strongest form of the finding: the correction to the *reported significance* does
not rest on which estimator one prefers.

### 3.3 Independent-chain variability

The four chains are independent (different seeds) and each is a measurement of `⟨d⟩`:

| chain | seed | `⟨d⟩` | 32-bin jackknife error | blocking plateau | `τ_int` | `⟨d⟩/σ` |
|---|---|---|---|---|---|---|
| 0 | 20261013 | +0.022036 | 0.011184 | — | 8.28 | +1.97 |
| 1 | 20261014 | +0.009096 | 0.014785 | — | 10.17 | +0.62 |
| 2 | 20261015 | +0.018722 | 0.012933 | — | 8.77 | +1.45 |
| 3 | 20261016 | +0.001527 | 0.014248 | — | 9.70 | +0.11 |

- **Consistency** (do the chains agree with each other?): χ² = 1.5228 on 3 dof, χ²/ndf = 0.508,
  **p = 0.677**. They agree *better* than their own errors predict.
- **The null hypothesis the criterion states** (`⟨d⟩ = 0`): χ² = 6.3674 on 4 dof, **p = 0.173**. Not
  rejected. This is the cleaner of the two between-chain tests because it uses each chain's own
  error and 4 degrees of freedom rather than a Gaussian tail; the cruder scatter-SE route gives
  z = 2.753, equivalently a t-test on 4 chains of p ≈ 0.07.

An 18× spread in the four chain means looks alarming until the per-chain errors are read: the
scatter (sd 0.009330) is *smaller* than the typical per-chain error (0.0128), which is precisely
what χ²/ndf = 0.508 says.

---

## 4. Where the offset lives (S4)

Decomposing `d` by the pair of sector labels (labels from the retained length alone; `k = 0` is the
only ambiguity and it is the empty/full distinction):

| `up` | `dn` | count | fraction | mean `d` within | contribution to `⟨d⟩` | share |
|---|---|---|---|---|---|---|
| empty | partial | 27 | 0.084 % | −0.462605 | −0.000390 | −3.0 % |
| partial | empty | 59 | 0.184 % | +0.531761 | +0.000980 | +7.6 % |
| partial | partial | 31 914 | 99.73 % | +0.012288 | +0.012255 | **+95.4 %** |
| (all other pairs) | | 0 | | | | |

The decomposition sums to `⟨d⟩` exactly. The `k = 0` measurements (86 of them; `up` empty 27 times,
`dn` empty 59, neither ever full) carry **4.6 %** of the offset — and net of the two directions only
**+0.00059** of the +0.01285. So the offset is a **small pervasive shift of the partial sectors**,
present in 99.7 % of the measurements at a mean of +0.0123, not a counting fluctuation in the rare
`k = 0` visits. That matters, because the `k = 0` story would have been the comfortable one: a
`k = 0` measurement moves `d` by up to 1, so a fluctuation in *how often* `dn` is empty would
produce exactly this kind of offset, and it would be a pure statistics explanation.

Refining inside partial/partial rules out the refined version of the same story. If the shift lived
in measurements whose shorter segment is near the empty threshold, it would again be a tail effect.
It does not:

| threshold on `min(l_up, l_dn)` | count | fraction of the offset |
|---|---|---|
| < 1e−4 | 2 | −0.28 % |
| < 1e−3 | 3 | −0.39 % |
| < 1e−2 | 19 | +1.02 % |
| < 5e−2 | 141 | +2.06 % |

Every bucket is below 2.1 % of the offset, and the two sparsest are *negative* — against the
offset. The shift is in the body of the distribution.

A paired distributional comparison agrees, and shows its *shape*: the difference of the two series'
quantiles, with the error from a leave-one-bin-out jackknife over the same 32 bins:

| quantile | `q(n_up) − q(n_dn)` | error | z |
|---|---|---|---|
| 0.05 | +0.004842 | 0.002020 | +2.40 |
| 0.10 | +0.004693 | 0.003042 | +1.54 |
| 0.25 | +0.007700 | 0.003563 | +2.16 |
| 0.50 | +0.009119 | 0.006543 | +1.39 |
| 0.75 | +0.020719 | 0.006748 | +3.07 |
| 0.90 | +0.026402 | 0.009116 | +2.90 |
| 0.95 | +0.024944 | 0.009719 | +2.57 |

The shift is positive at every quantile and *grows* with the quantile: the up sector's upper range is
displaced more than its lower range. These seven numbers are not seven independent tests — they are
one broad shift seen through a correlated set of order statistics — so no multiplicity correction
should be read into them, and equally no single row should be quoted as the effect.

### 4.1 One thing that could not be measured

The natural next refinement — is the shift uniform across `(k_up, k_dn)`? — **cannot be done on this
data.** The retained record stores `l_up, l_dn, l_up_dn, l_single, sign, seeds` and **not** `k_up` /
`k_dn`, and `k` is not recoverable from a length in `(0, β)`. The record's `order_up` (6.981) and
`order_dn` (6.9216) are chain means and cannot be disaggregated — and their difference,
0.0594 ± 0.0837, is 0.71σ, so even as means they say nothing. This is recorded as a **missing
instrument** with its remedy (retain `k_up`/`k_dn`, two int64 arrays), not approximated: a
fabricated cell decomposition would look like evidence.

---

## 5. Mixing (S5)

| diagnostic | value | reading |
|---|---|---|
| between-chain χ²/ndf (consistency) | 0.508, p = 0.677 | chains agree better than their errors predict |
| between-chain χ² about zero | 6.367 / 4 dof, p = 0.173 | `⟨d⟩ = 0` not rejected |
| split-half, chain 0 | +0.00671 → +0.03736, z = −1.39 | no drift |
| split-half, chain 1 | +0.00434 → +0.01385, z = −0.32 | no drift |
| split-half, chain 2 | +0.00558 → +0.03187, z = −1.02 | no drift |
| split-half, chain 3 | +0.01080 → −0.00775, z = +0.64 | no drift |
| `τ_int` | `n_up` 7.603, `n_dn` 7.819, **`d` 9.027** | the difference is the slowest |
| `n_eff` for `d` | 1 772.5 | ≈ 890 per chain |

Every measurement is taken after a complete sweep, so there is no update-order asymmetry in *when*
the configuration is read. Thermalisation is 3 000 sweeps against `τ_int(d) ≈ 9` — about 330
correlation times — and no chain drifts across its own halves. **There is no evidence that the
offset is a mixing artefact.**

The `τ_int` ordering is nonetheless the substance of section 3: the difference series is slower
than either component, so an error assembled from the components cannot see the correlation that
matters. That is a property of the observable, not a failure of the chains.

---

## 6. The four possibilities, each answered

| possibility | supported? | on what evidence |
|---|---|---|
| **Statistical fluctuation** | **yes, and only that** | 1.96σ (τ_int) to 2.75σ (between-chain scatter); 2.12σ on the best-supported error. Consistent with zero — but "consistent with" is all it is. |
| **Underestimated uncertainty** | **yes — established** | the recorded σ is the smallest of the routes available and assumes `ρ = 0` where `ρ = −0.5544`; the correction is exact and multiplicative (×1.2728 on the record's own estimator) |
| **Inadequate mixing** | **no** | χ²/ndf = 0.508 (p = 0.677), no split-half drift, no chain outlier, thermalisation 330 τ |
| **Genuine sampler defect** | **no mechanism; not excluded by data** | the target is exactly spin-symmetric (S1) and no spin-dependent branch exists (S2), so a defect would need a mechanism — but the data cannot exclude a 0.0128 offset either |

Two of these are "yes" and they are not in conflict: a statistical fluctuation viewed through an
underestimated error bar is both. The distinction that matters for the project is *which* is
established. The **uncertainty defect is proved**: it is arithmetic on retained data, it reproduces
the recorded numbers to the last digit, and it does not depend on preferring one estimator.

The **offset is not resolved**. This is the honest label and it is worth being blunt about what it
means: at 32 000 measurements, with a paired error of 0.0061, a true offset of 0.0128 and a true
offset of 0 are both live. Nothing measured here distinguishes them.

---

## 7. Why the agreement of other observables is not used

The authorization forbids classifying the offset as harmless solely because other observables agree.
A stronger statement is available, and it is worth recording because the weaker one would have been
seductive:

`D_occ` and `M_loc²` are **blind to this hypothesis by symmetry**. `M_loc² = n_up + n_dn − 2 D_occ`
depends only on the spin-*summed* occupations; and at the model's exact Z2-symmetric point
(`h = 0`, `ε_d = 0`), the first-order sensitivity of any exchange-even observable to an
antisymmetric perturbation `n_up → n_up + ε`, `n_dn → n_dn − ε` vanishes identically. So the two
observables that are quoted as agreeing with the record's expectations have **zero power** against a
spin offset — their agreement is not evidence of harmlessness, it is not evidence of anything.
`⟨sign⟩ = 1.000000` and the estimator identity are of the same kind: identities that must hold
whether or not the offset is real. The classification in section 6 therefore rests on the paired
analysis and the structural audit, and on nothing else.

---

## 8. What would settle it (S6)

Scaling `σ ∝ 1/√N` from the plateau value, an offset of the observed size would reach 4σ — or,
equivalently, an offset of that size would be *excluded* at 4σ if it is not real — at

| quantity | value |
|---|---|
| exposure multiplier | **×3.57** |
| measurements | 114 291 (from 32 000) |
| sweeps, at `measure_every = 2` including thermalisation | ≈ 457 000 |
| measured cost | 0.019918 s/sweep (P7-A1: 1513.84 s / 76 000 sweeps) |
| wall at 1 worker | ≈ 76 min |
| wall at 2 workers | ≈ 38 min |

This is the price of an *answer*, not of a confirmation: the same exposure that would resolve the
offset would bound it below the currently observed value if the true value is zero. Section 6 of
this authorization does not fund it (15 minutes, ≤ 2 workers).

**What the section 6 smoke test can and cannot do.** Its 16 000 measurements are an independent
chain set at new seeds, so its own `⟨d⟩` replicates P7-A1's — that is free and it is worth having.
But at half the exposure its paired σ is expected to be ≈ √2 times larger, so its own `⟨d⟩` is a
~1.5σ measurement of zero. Only the *joint* reading is informative, and the joint 48 000
measurements still give ≈ 2.3σ — **marginal**. This is frozen into the G7f clause
(`config/p7a1r_smoke.json`) before any sampling, together with the rule that neither outcome may be
used to relax the threshold: reproducing the offset at a second set of seeds is evidence for it,
failing to reproduce it is evidence against, and neither is decisive at this exposure.

---

## 9. The frozen G7f criterion

Replacing the recorded `< 4.0` on `hypot`:

> **G7f.** `|⟨n_up⟩ − ⟨n_dn⟩| < 4 σ_paired`, with `σ_paired` the **blocking-plateau** standard error
> of the per-measurement difference `d_i = n_up,i − n_dn,i`; the `τ_int` route must also be below
> the threshold; and the four chain means must be consistent with each other (χ² p > 0.05).
>
> At the P7-A1 exposure the frozen numbers are `σ_paired = 0.006069`, `z = 2.117` (plateau),
> `z = 1.962` (τ_int), against a recorded `z = 3.327`. The smoke run's `⟨d⟩` is a *replication* and
> must be reported jointly with P7-A1's.

The plateau is the threshold's estimator because it is the only route here whose value stands on a
measured plateau (4.4 % across 16× in block size) rather than on a single bin count; the `τ_int`
route is kept alongside it because it is the conservative one and because disagreement between the
two would itself be a finding. The 4σ threshold is unchanged from the original clause — it was not
chosen after seeing these numbers, and the correction is to the *error*, not to the bar.

---

## 10. Known limitations

1. **The offset is not resolved, and this section does not resolve it.** It establishes that the
   reported significance was too high and that no structural mechanism exists. Both the fluctuation
   and the defect readings survive.
2. **The `(k_up, k_dn)` breakdown is unavailable** — `k` is not in the retained record (§4.1). The
   claim "the shift is carried by the body of the distribution" rests on the length-based
   decomposition, which cannot see a shift that is uniform in length but structured in `k`.
3. **The acceptance counters are totals**, so the per-move spin asymmetry has a floor for an error
   rather than an error (§2). A per-sweep acceptance series would settle whether the `split_merge`
   asymmetry is cause or consequence.
4. **The plateau rule uses `MIN_BLOCKS = 16`** — a conventional choice, not a measured one. It is
   justified by the turnover being visibly a noise artefact (a variance from ≤ 15 block means), and
   the excluded tail is reported in full so that a reader can apply another rule.
5. **The quantile differences are correlated** and are reported as a shape, not as seven tests
   (§4). No multiplicity-corrected p-value is quoted for them because the correlation structure
   between order statistics of an autocorrelated series is not something this instrument estimates.
6. **Only one parameter point exists.** Whether the offset is point-dependent is untested and is not
   testable from the retained data. If a point-dependence were found it would be a much stronger
   signal than the offset itself, because the symmetry argument is point-independent for every
   `h = 0` point.
7. **The zero-sampling claim is about the sampler, not about the audit.** S1 assembles the model at
   the registered point, which is cheap; nothing here runs a chain. The instrument's own cost is
   seconds.

---

## 11. Files

| file | what |
|---|---|
| `tools/p7a1r_spin_offset.py` | the instrument: S1–S5, the classification, and the priced exposure |
| `results/p7a1r_spin_offset.json` | the record (all gates PASS, `--check` reproduces) |
| `config/p7a1r_smoke.json` | amended **before sampling**: G7f frozen with the paired σ and the replication clause; `n_meas_per_chain` 8000 → 4000 to respect the §6 wall-clock cap under its stricter reading |
| `docs/P7_A1R_statistical_validation.md` | this document |
