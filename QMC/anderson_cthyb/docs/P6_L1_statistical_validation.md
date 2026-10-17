# P6-L1 — Statistical validation

Gate-by-gate adjudication of the six executed `x1_y6` cells against the frozen M1–M7 criteria of
`docs/P6_K_production_criteria.md` §2, applied **verbatim** with the per-rung adjudication
convention pre-registered in `docs/P6_L1_design.md` A8.

**No threshold was redefined, no chain was removed, no statistical rule was altered after the
results were seen.** Where a gate's measured operating characteristic is reported below (M1, M2),
it is reported **beside** its verdict, never in place of it, and every FAIL recorded here is the
verdict the frozen gate returned.

---

## 1. The gate table

`P` = pass, `F` = fail. `x1_y6`, 12 chains per cell, `n_meas = 16000`, `n_therm = 3000`.

| cell | M1 | M2 | M3 | M4 | M5 | M7 |
|---|---|---|---|---|---|---|
| `x1_y6_ntau64_D` | P | **F** | P | P | **F** | P |
| `x1_y6_ntau96_D` | P | **F** | P | P | P | P |
| `x1_y6_ntau128_D` | **F** | P | P | P | P | P |
| `x1_y6_ntau64_E` | **F** | **F** | P | P | **F** | P |
| `x1_y6_ntau96_E` | P | **F** | **F** | P | P | P |
| `x1_y6_ntau128_E` | **F** | **F** | P | P | P | P |

**No cell of either arm passes M1–M7.** By frozen §6.1 ("a failed gate invalidates that point's
entry in the map"), the `x1_y6` entry is invalidated. By frozen §6.5, `⟨sign⟩ = 1.0` holds
everywhere, so the invalidation is not a sign problem.

Supporting numbers:

| cell | M3: `Q` | `p` | `R` | M4(a) resid | M4(b) `z` (rung 128) | M5(a) min mixed |
|---|---|---|---|---|---|---|
| `64_D` | 5.560 | 0.9011 | 0.732 | 0.0 | +6.496 † | 0.9421 **F** |
| `96_D` | 19.082 | 0.0596 | 1.237 | 0.0 | +2.869 † | 0.9607 P |
| `128_D` | 17.049 | 0.1064 | 1.178 | 0.0 | **+0.883** | 0.9731 P |
| `64_E` | 10.363 | 0.4980 | 0.929 | 0.0 | +5.352 † | 0.9390 **F** |
| `96_E` | 32.170 | **0.0007** | 1.693 | 0.0 | +1.889 † | 0.9658 P |
| `128_E` | 7.046 | 0.7953 | 0.787 | 0.0 | **+2.158** | 0.9720 P |

† diagnostic, not adjudicated at this rung (design A8): M4(b) is a gate only at rung 128.

---

## 2. M1 — spin symmetry. **FAIL** at three of six cells.

**Frozen statement.** "For a point to enter the map, every chain must satisfy
`|n_up − n_dn| ≤ 3σ` with `σ = hypot(σ_up, σ_dn)` from `statistics.estimate`, and likewise for the
mean expansion order `|⟨k_up⟩ − ⟨k_dn⟩| ≤ 3σ`. Both are computed per chain and pooled."

**Verdict.** The gate is per chain, so one chain over 3σ fails the cell:

| cell | failing chain(s) | `n_up − n_dn` | `σ_hypot` | `z_hypot` |
|---|---|---|---|---|
| `64_E` | chain4 (seed 105) | +0.045132 | 0.011932 | **+3.783** |
| `64_E` | chain11 (seed 112) | +0.047002 | 0.013512 | **+3.479** |
| `128_D` | chain10 (seed 111) | −0.043656 | 0.012348 | **−3.535** |
| `128_E` | chain8 (seed 109) | +0.051323 | 0.015301 | **+3.354** |

Pooled, every cell passes (`64_D` −0.056σ, `96_D` −0.058σ, `128_D` +0.913σ, `64_E` +2.318σ,
`96_E` +0.905σ, `128_E` +2.538σ — largest 2.54 against the 3σ threshold), and the
**mean-order half of M1 passes at every
chain of every cell** (worst `|z| = 1.970`). Only the occupation clause fails, and only per chain.

The failures scatter across seeds and rungs — chain4, chain8, chain10, chain11, at three different
rungs and both arms — and are *not* concentrated on any chain index (χ² = 13.67 on 11 dof,
p = 0.25 over all gate failures). There is no per-seed or per-stream signature.

### 2.1 First divergent intermediate quantity (AGENTS.md)

Identified: **the `σ` in M1's denominator.** For chain10 at `128_D`, the chain's own spin-asymmetry
series gives `σ(gap) = 0.016488` by the *same* `statistics.estimate` rule used everywhere else in
this project, against `hypot(σ_up, σ_dn) = 0.012348` — a **33 % understatement**, giving
`z = −2.648` instead of `−3.535`. The chain passes M1 on its own error and fails on `hypot`'s.

**Cause, decomposed and measured.** `hypot(σ_up, σ_dn)` is the standard error of a difference only
if the two series are (i) uncorrelated and (ii) share one autocorrelation time. Both fail here, and
both fail in the same direction:

| quantity | measured (median over 72 chains) | independence/common-τ would give |
|---|---|---|
| `Var(gap) / (Var(u) + Var(d))` | **1.255 – 1.267** | 1.000 |
| raw Pearson `r(n_up, n_dn)` | **−0.255 … −0.268** | 0.000 |
| `τ_int` of `n_up` / `n_dn` | 13.7 – 19.4 / 15.4 – 19.0 | — |
| `τ_int` of `n_up − n_dn` | **24.8 – 30.1** | equal to the above |
| `ρ = σ(gap) / σ_hypot` | **1.290 – 1.490** | 1.000 |

The two occupations are **anti-correlated**, so their difference is *noisier* than the independent
sum; and the difference series is **~1.7× slower** than either input. That is not noise — it is the
physics: the charge mode (`n_↑ + n_↓`) decorrelates fast, the spin mode (`n_↑ − n_↓`) is slow, and
the slow mode *is* the local moment this stage exists to measure. A denominator that assumes
independence and a common τ is, for this observable, simply the wrong formula.

**This is inherited from the accepted record, not introduced here.** The same ratio is measured on
all six accepted-reference chains (`x1_y6_ntau64_D` ρ = 1.470, 1.356; `ntau128_D` ρ = 1.421, 1.490;
`ntau128_E` ρ = 1.372, 1.451). The accepted gates pass at m = 2 because two chains cannot populate a
distribution's tail, not because the denominator is right there.

### 2.2 The measured size of M1

With `ρ` median **1.3724** pooled over all 72 chains, a 3σ cut on `z_hypot` is an effective
**2.186σ** cut, giving a **per-chain size of 0.0285 and a per-cell size of 0.29 at m = 12**.

The observed exceedance count tests this directly:

| | expected | observed |
|---|---|---|
| exceedances of 3σ among 72 chain-observations, **as frozen (3.00σ)** | 0.194 | **4** |
| exceedances of 3σ among 72 chain-observations, **at the measured 2.19σ** | 2.075 | **4** |

`P(≥ 4 | 3.00σ) = 5.1 × 10⁻⁵`; `P(≥ 4 | 2.19σ) = 0.157`. **The data reject M1's intended operating
characteristic at 5 × 10⁻⁵ and are unremarkable under the measured one.** An independent 24-chain
subset gave `|z_hypot| ≥ 3` once and `|z_own| ≥ 3` never.

Per-cell sizes of 0.27–0.32 predict ≈ 1.8 failing cells among 6; three were observed (Poisson
P(≥3) = 0.44). **The M1 failures are consistent with pure chance at this exposure.**

### 2.3 What M1's own record says about the scale of a real defect

P6-K §2 records M1's demonstrated true positives at **−5.64σ** and **+5.26σ** (the P6-C/E1 defect),
with opposite signs, and the accepted arm D rung passing at **−1.45σ**. The largest excursion here
is **+3.783σ** — a factor 1.4 short of the smallest demonstrated true defect, and at the 3.0σ
threshold the gate's text names rather than at the 5.3σ its evidence established.

**Conclusion recorded, not acted on.** M1 **FAILS** as frozen, and the `x1_y6` entry is invalidated
accordingly. The failure is fully attributed to the denominator convention; the gate is reported
unchanged, because re-specifying a frozen criterion is not within this stage's authority.

---

## 3. M2 — autocorrelation-aware uncertainty. **FAIL** at five of six cells.

**Frozen statement.** "`statistics.estimate` must return `status == "OK"` on **every** chain, for the
primary observable `M_loc²` and for `n_up`, `n_dn` and `D_occ`." `OK` requires both the Sokal window
condition `W ≤ N/10` and the binning-vs-`τ_int` agreement "within 20 %".

**Verdict.** Five cells fail. Every failure is the *same* clause, and the window clause **never**
fails:

| cell | chain | observable | clause | `|err_τ − err_bin| / err_bin` |
|---|---|---|---|---|
| `64_D` | chain8 | `D_occ`, `M_loc2` | binning/τ_int | 0.2239, 0.2251 |
| `96_D` | chain9 | `D_occ`, `M_loc2` | binning/τ_int | 0.2001, 0.2108 |
| `64_E` | chain8 | `D_occ`, `M_loc2` | binning/τ_int | 0.2492, 0.2482 |
| `96_E` | chain7 | `D_occ`, `M_loc2` | binning/τ_int | 0.2359, 0.2375 |
| `128_E` | chain11 | `M_loc2` | binning/τ_int | 0.2050 |

Tolerance 0.20. All nine failure margins lie in **[0.2001, 0.2492]** — the mildest exceeds by
0.05 %, the worst by 25 %. Windows are 28–148 against a ceiling of 1600, i.e. **1.8–9.3 % of the
§7.3 limit**: the chains are nowhere near too short. The estimator behaved exactly as specified — it
never quoted the smaller error, and on every failure the *larger* of the two errors was reported.

**Where the failures fall** is the diagnostic: only on `D_occ` and `M_loc2` — the derived,
difference-like observables — and never on `n_up` or `n_dn`, whose worst margins are 0.134 and
0.154.

*(Reporting defect corrected before this analysis: the analyzer's `spec_agreement_gap` field
compared the returned `error = max(err_τ, err_bin)` against `binning_error`, which is identically
`0.0000` whenever binning wins — i.e. precisely when the clause fails. It also reported a `bool()`
of `Estimate.plateau`, a `(lo, hi)` tuple, which is always `True`. Both fixed; no verdict moved.)*

### 3.1 The measured size of M2

Distribution of `|err_τ − err_bin| / err_bin` over all **288** chain-observables (12 chains × 4
observables × 6 cells):

| statistic | value |
|---|---|
| median | 0.0741 |
| p90 | 0.1532 |
| p95 | 0.1782 |
| **the frozen 0.20 allowance** | **≈ p96.9** |
| max | 0.2492 |
| exceedances | 9 / 288 = **3.12 %** |

Per cell (48 observables), `1 − (1 − 0.0312)^48 = **0.78**`. **M2 as frozen is expected to fail
roughly four cells in five at this exposure**; five of six were observed, exactly as predicted
(binomial mean 4.7). A gate with size 0.78 — the same pathology P6-J measured for S5 (size 0.75) —
cannot discriminate a good sampler from a bad one.

**Conclusion recorded, not acted on.** M2 **FAILS** as frozen at five of six cells. The clause, not
the estimator, is what fails: the 20 % allowance sits inside the sampling distribution of the
difference between two error estimators at `N_eff ≈ 1400`.

---

## 4. M3 — chain-to-chain consistency. **PASS** at five of six cells.

`Q = Σ(x_i − x̄_w)²/σ_i²` on `M_loc²`, `m = 12`, threshold `p = P(χ²₁₁ > Q) > 0.01`; `R > 2` flagged.

| cell | `Q` | `p` | `R` | verdict |
|---|---|---|---|---|
| `64_D` | 5.560 | 0.9011 | 0.732 | PASS |
| `96_D` | 19.082 | 0.0596 | 1.237 | PASS |
| `128_D` | 17.049 | 0.1064 | 1.178 | PASS |
| `64_E` | 10.363 | 0.4980 | 0.929 | PASS |
| `96_E` | **32.170** | **0.0007** | 1.693 | **FAIL** |
| `128_E` | 7.046 | 0.7953 | 0.787 | PASS |

**The single failure is `96_E`**, and it is traceable to one chain: chain11 (seed 112) sits at
**+3.70σ** from the weighted mean (0.324531 against 0.295807) and contributes **42 %** of `Q`;
chains 2 and 5 add 18 % and 14 % at −2.41σ and −2.09σ. `R = 1.693` is below the flag threshold of 2.

This is the least-explained failure in the stage. M3's size is 0.01 per cell by construction, so one
failure among six cells is a family-wise `p ≈ 0.06` — mildly unlikely, not alarming, and the
offending chain is the same seed-112 chain that appears once in M1 and once in M2 (though nowhere
else, and with no index clustering overall, §2). It is reported as a FAIL and is **not** attributed
to a gate defect: unlike M1 and M2, no independent measurement here shows M3's threshold to be
mis-sized.

---

## 5. M4 — matched ED benchmark. **PASS** at every cell.

**(a) Identity, every measurement.** `max |l_single − (l_up + l_dn − 2 l_up_dn)| = 0.0` **exactly**,
on all 72 chains. The AGENTS.md warning that `M_loc² = n_↑ + n_↓ − 2 D_occ` is a difference of
`O(1)` terms applies to the *reconstruction* estimator, which is retained and reported per chain as
`M_loc2_via_reconstruction` but never used as the primary value.

**(b) ED, adjudicated at rung 128** (design A8). `|M_loc² − M_loc²_ED| ≤ 3σ`:

| cell | measured | ED | difference | `z` | verdict |
|---|---|---|---|---|---|
| `128_D` | 0.295345 | 0.293631 | +0.001714 | **+0.883** | PASS |
| `128_E` | 0.297880 | 0.293631 | +0.004249 | **+2.158** | PASS |

**(c) Shared systematics**, stated at every rung: the `n_bath = 4` truncation (+0.452 %, P6-K §4)
is invisible to M4 at any exposure and is not bounded by this stage.

The rung-64 offsets (`z = +6.496` D, `+5.352` E, i.e. `+4.47 %` / `+4.03 %`) are **not** M4
failures — they are the lattice bias at a rung M6 exists to measure, reported as diagnostics, and
they reproduce P6-G's accepted `+4.5 %` independently.

---

## 6. M5 — sector accessibility and residence. **FAIL** at both rung-64 cells; PASS at 96 and 128.

(a) is the gate: `mixed` (k ≥ 1) ≥ 95 % per chain per spin. (b) is a precondition on claims, not a
gate; (c) is a reporting requirement; (d) is never a gate.

| rung | arm D min / median mixed | arm E min / median mixed | verdict |
|---|---|---|---|
| 64 | **0.9421** / 0.9694 | **0.9390** / 0.9691 | **FAIL** both arms |
| 96 | 0.9607 / 0.9797 | 0.9658 / 0.9818 | PASS both arms |
| 128 | 0.9731 / 0.9861 | 0.9720 / 0.9891 | PASS both arms |

Failing chain-spins: `64_D` chain1:dn (0.9421); `64_E` chain11:up (0.9390), chain1:up (0.9404),
chain5:up (0.9479).

**This is a lattice-resolution effect, not a sampler defect, and the arm-independence proves it.**
The mixed fraction is monotone in `n_tau` and the two arms — different samplers — cross the 95 %
line at the same rung with the same distribution. A defect in one arm's move set could not produce
that. It is the same statement M6 makes below, from a different observable.

`(b)` precondition: per-spin `k = 0` claims requiring ≥ 5 excursions. At `64_D`, `empty`-sector
excursions reach the floor on only 6/12 (dn) and 10/12 (up) chains, so **no `k = 0` `empty`-sector
claim is available at that cell**; `full`-sector claims are available everywhere. `(d)` joint
`k = 0` is reported as a diagnostic only — it is controlled by the lattice and it failed the
accepted arm D reference, which is why P6-K rejected it as a gate.

---

## 7. M6 — imaginary-time lattice convergence. **PASS** for both arms.

M6(a): the two finest rungs within 2σ. Per design A2 the rungs are `{64, 96, 128}`, so M6(a) is
adjudicated on **96 vs 128**, with 64 vs 128 also reported.

| arm | rung 64 | rung 96 | rung 128 | **96 vs 128 `z`** | 64 vs 128 `z` | M6(a) |
|---|---|---|---|---|---|---|
| D | 0.306756 ± 0.002020 | 0.298942 ± 0.001851 | 0.295345 ± 0.001941 | **+1.341** | +4.073 | **PASS** |
| E | 0.305461 ± 0.002210 | 0.297442 ± 0.002018 | 0.297880 ± 0.001969 | **−0.155** | +2.561 | **PASS** |

M6(b) = M4(b) at rung 128: PASS for both arms. M6(c) order summaries reported per rung in
`results/p6l1_analysis.json → ladders_and_M6`.

**Reading.** For both arms the ladder falls steeply from 64 to 96 and then flattens: arm D's
96→128 step is +1.34σ, arm E's is −0.16σ. **`n_tau = 96` and `n_tau = 128` agree; `n_tau = 64` does
not agree with either.** This is the stage's answer to the lattice-bias question at `x1_y6`, and it
is corroborated independently by M5(a)'s arm-independent rung-64 failure (§6) and by M4(b)'s rung-64
ED offset of +4.47 % / +4.03 %.

*Sensitivity note:* the accepted record called 64 vs 128 "marginal at m = 2" at **2.19σ**. At
m = 12 the same comparison is **4.073σ**. The 12-chain exposure the authorization specified is what
converted a marginal signal into a decisive one.

---

## 8. M7 — provenance and reproducibility. **PASS** at every cell.

Checked against the arm's *declared* move set, read from the sampler class attribute, not a
hard-coded table:

| arm | class | `M1_REPEATS` | `insert_remove` attempts/spin | `split_merge` attempts/spin | observed | verdict |
|---|---|---|---|---|---|---|
| D | `SplitMergeSampler` | 3 | 47997 | 15999 | matches | PASS |
| E | `ArmE` | 1 | 15999 | 15999 | matches | PASS |

Each cell's sidecar records the sampler class, the 9-row per-move attempt/propose/accept table, the
12 seeds, the resolved config, the bath discretisation, the lattice kernel, the source digest and
the 15 source-file hashes, the `P6_K` criteria hash, the design-document hash, the config hash, the
pre-stage checkpoint hash and the probe hash — i.e. M7's full list, in the point's own output. The
producing tool is re-runnable and was re-run: `--verify-anchor` reproduces the accepted arrays
bitwise (§9).

The class string and the move table **agree** at every cell, which is the check P6-K's move-table
requirement (P6-K §2, M7) exists to enforce.

---

## 9. Accepted-reference calibration

The same gate code, run on the accepted artifacts (`m = 2` chains each), to confirm the analyzer
does not fail a known-good reference:

| reference | `M_loc²` (accepted) | M3 `p` | M1 pooled `z` | M4 `z` | spuriously failed? |
|---|---|---|---|---|---|
| `x1_y6_ntau64_D` | 0.306785645 ± 0.004599 | 0.8039 | −1.454 | +2.860 | no |
| `x1_y6_ntau128_D` | 0.292841553 ± 0.004386 | 0.0284 | +0.391 | −0.180 | no |
| `x1_y6_ntau128_E` | 0.297882812 ± 0.005011 | 0.7830 | +0.302 | +0.848 | no |

No gate fails a reference at its adjudicating rung. The accepted `128_D` value (0.292842) and this
stage's 12-chain value (0.295345) agree to 0.85 %, with the error falling from 0.004386 to 0.001941
— a factor 2.26, against the √6 = 2.45 expected from 6× the chains.

**Anchor check.** `results/p6l1_anchor_check.json` → `all_anchors_bitwise_identical: true`. Chains 0
and 1 of `ntau64_D`, `ntau128_D` and `ntau128_E` reproduce the accepted `.npz` files entry-for-entry
on all seven channels. **A single differing entry would have been a STOP** (design §8); none
differed.

---

## 10. Sign, and the AGENTS.md hard rules

| check | result |
|---|---|
| `⟨sign⟩` = 1.0 on every chain | **yes** — 1.000000 on all 72 chains |
| negative weights | **0** (of 1 152 000 measurements) |
| errors from correlated data treated as independent | **no** — binning/τ_int/jackknife only; `estimate()` throughout |
| measurements-as-independent diagnostic | reported only to show its inflation (0.00051 vs the chain-level 0.00229) and explicitly not used |
| a frozen gate redefined after seeing results | **no** |
| a failing chain removed | **no** |
| benchmark modified to match the implementation | **no** — ED oracle untouched; the 64-rung offsets reported as the gate's own measurement |
| sweeps increased to hide a discrepancy | **no** — the exposure is exactly the design's, `n_therm = 3000`, `n_meas = 16000` |
| `matplotlib` imported by `src/` | **no** |
| legacy seeding (`numpy.random.seed` / `RandomState`) | **no** — `PCG64(SeedSequence(seed).spawn(n))` |

---

## 11. What the evidence does and does not establish

**Establishes.**

1. The driver reproduces the accepted record bitwise (§9) — the new cells and the accepted cells
   come from the same code path.
2. At `x1_y6`, `n_tau = 96` and `128` agree and `n_tau = 64` is biased by ≈ +4.4 %, independently
   in three observables (M6 ladder, M4(b) ED offset, M5(a) mixed fraction) and in both arms (§7).
3. Arm E matches arm D and matches ED at the adjudicating rung: M4(b) `z = +2.158` (E) against
   `+0.883` (D), M3 passing at every rung of both arms but one, M6 passing for both (§5–§7).
4. Two frozen gates operate at sizes far from their stated ones at m = 12 — M1 at ≈ 0.29 and M2 at
   ≈ 0.78 per cell — with the M1 defect measured to be inherited from the accepted record and the
   M2 defect localized to two observables (§2.2, §3.1).
5. No sampler defect is visible: no sign problem, an exact identity residual of 0.0, no failure
   clustering by chain or seed, and agreement with ED at the production rung.

**Does not establish.**

1. Anything about `x0_y6` or `x0_y1` — 12 cells NOT EXECUTED. The near-empty regime
   (`D_occ = 0.0085`) is untested, so the `full`-sector defect class is unprobed.
2. The particle–hole equality `M_loc²(x,y) = M_loc²(1−x,y)` — requires `x0_y6`; not evaluated, no
   cross-point claim made.
3. Whether the lattice bias's **point-dependence** exists — one point was laddered, and P6-K §5's
   promotion rule cannot be applied.
4. That Arm E passes M1–M7 — it does not. The `x1_y6` entry is invalidated by frozen §6.1.
5. That correcting M1's denominator would clear it. That is a plausible, quantified inference
   (§2.2), not a measurement: it would require an authorized re-specification of a frozen criterion
   and a re-run, neither of which this stage may do.
