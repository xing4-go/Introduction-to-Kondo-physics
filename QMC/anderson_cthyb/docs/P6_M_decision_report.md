# P6-M — Decision report

**Stage:** P6-M — independent validation of the frozen corrected criteria M1′ and M2′ at one
previously unmeasured Tier-1 point.
**Authorization:** `P6-M`. One independent physical parameter point; no Tier-2; no P7; no other
Tier-1 point; stop at the decision gate.
**Date:** 2026-10-13. **New sampling:** the authorized point only — `x0_y6` = (0.0, 6.0),
both arms, 12 chains each, `n_tau = 128`, 24 chains × 19 000 sweeps.
**Deliverables:** `docs/P6_M_independent_validation.md`, `docs/P6_M_statistical_results.md`, this
report; scripts `tools/p6m_run.py`, `tools/p6m_validate.py`, `tools/p6m_cost_audit.py`,
`tools/p6m_checkpoint.py`; config `config/p6m_validation.json`; results
`results/p6m_provenance.json`, `results/p6m_run_ledger.json`, `results/p6m_run_record.json`,
`results/p6m_cost_audit.json`, `results/p6m_validation.json`, the 24 raw chain `.npz` files and
their two sidecars, and the three run transcripts; manifests `checkpoints/P6_M_manifest/`
(v1 and v2).

---

## 1. Classification

# PASS

for the stage's authorized objective: **the frozen M1′ and M2′ were applied, without recalibration
and without any threshold moving, to data that did not exist when they were frozen, and they did
not reject.** On the four sub-tests that could be adjudicated (M1′ `occupation` on each arm, M2′
clause (a) and clause (b) on each cell) every verdict is PASS/CERTIFIED, and no chain or cell
statistic is anywhere near a cut.

This PASS carries three scopes it does **not** cover, stated here rather than buried, because the
next stage will otherwise read more into it than it says:

1. **`D_occ` does not agree with the matched ED** — −9.23 % (D) and −13.20 % (E) at z = −8.58 and
   −8.52 — and no frozen gate covers that observable's ED comparison. The first divergent
   intermediate quantity is identified (the imaginary-time lattice measure,
   `Grid`/`UniformLength`/`lattice_kernel` at `h = beta/n_tau`), it is *the same effect* the
   accepted production point already carries, and in absolute units this point's deviation is
   **smaller** than the accepted point's. It is preserved, not fixed.
2. **Half of M1′ is BLOCKED, not passed.** The `order` sub-test (`k_up` vs `k_dn`) is
   INCONCLUSIVE on both arms — 8/12 and 11/12 chains have an uncertified σ — because the order
   series is far more autocorrelated than the occupation series. The criterion's own
   `uncertified_fix` says it needs 2.42× (D) / 4.79× (E) the frozen exposure. No rejection occurred
   and none would have on the evidence in hand, but the sub-test has no instrument.
3. **Production is NOT authorized by this report.** See §4.

Nothing was relabelled. `docs/P6_K_production_criteria.md` is byte-identical at `42ce41ae…1ecb9`;
`docs/P6_L2_revised_criteria.md` at `7e44b624…5f62bf3`; `docs/P6_L1_ed_oracle.json` at `3aa0834e…e557f6`;
`tools/p6l1_analyze.py` at `e80419aa…200ecf96`; `docs/P6_M_design.md` at `a30bd562…4642b9`.
P6-L1 remains FAIL for its executed scope and BLOCKED for its unexecuted cells; P6-L2 remains
INCONCLUSIVE; P6-J, P6-I, P6-K and the `96_E` M3 excursion are untouched. `AUTONOMOUS_PROGRESS.md`
was not edited.

## 2. The eight decision-gate questions

### 2.1 Does M1′ behave correctly on independent data?

**On the adjudicable half, yes — and nothing was rejected anywhere.** Arm D `occupation`: PASS,
max |z| = 2.2680, `Z_pool` = +0.7346, `Q` p = 0.078, **0 of 12 chains uncertified**. Arm E
`occupation`: PASS, max |z| = 1.7394, `Z_pool` = +0.1322, `Q` p = 0.747, 0 of 12 uncertified.
Cuts: `c_m = 3.0781`, `z_crit = 2.4977`.

The `order` sub-test is INCONCLUSIVE on both arms (8/12 and 11/12 uncertified), exactly the
pre-registered instrument shortfall — P6-L2 predicted `N >= 32 000` from the calibration set alone;
here the criterion's own arithmetic gives 38 647 (D) and 76 565 (E) against the frozen 16 000. The
largest order `z` in arm D (2.4384) is from a *certified* chain and is below the cut; arm E's
largest is from an uncertified chain, so its true value is lower. Following the record's rule,
**INCONCLUSIVE (instrument) ≠ FAIL (physics)**.

The property the correction was for is demonstrated on this data: the **legacy M1 FAILs arm D at
worst |z| = 3.0255 under the `hypot` denominator** — measured `rho_median` = 1.3140, effective cut
2.283σ, `r(n_up, n_dn) = −0.2595` — **while M1′ PASSes the same chains**, because it takes σ from
the paired difference series. P6-L2's `rho_median` range 1.29–1.49 is reproduced at (1.3140, 1.4177).

### 2.2 Does M2′ behave correctly on independent data?

**Yes.** Clause (a): `M_loc^2`, `n_up`, `n_dn` and `D_occ` CERTIFIED on **every chain of both
cells**, median `rel_sd` 0.0422 (D) / 0.0504 (E) against the 0.15 floor, median `n_eff` 2 018 / 1 400.
Clause (b): family-wise bootstrap p = **0.8837** (D) and **0.5914** (E) against a 0.05 cut; the
observed statistics (1.8966, 2.2232) sit below the bootstrap null's 90th percentiles
(3.405, 3.199). Both cells **CERTIFIED**. The uncertainty-estimator consistency diagnostic is
0.9975 / 0.9976 (correlation of log `tau_int` error with log binning error across chains).

The complementary demonstration is present too: **legacy M2 FAILs arm E on the 20 % clause whose
per-cell size P6-L2 measured at 0.782, while M2′ certifies.**

### 2.3 Are Arm D and Arm E statistically consistent?

**On the primary observable, yes.** `M_loc^2`: 0.296135173 ± 0.001555822 (D) versus
0.297738525 ± 0.001945565 (E) → Δ = −0.001603, **z = −0.64**. The two occupations agree as well
(`n_up` z = +0.39, `n_dn` z = −0.66). One of the four compared observables differs beyond 2σ:
**`D_occ` at z = +2.10** (0.007752808 ± 0.000091867 versus 0.007414185 ± 0.000132307). That is
reported, not explained away; it is the same observable as reservation (1) and has the same origin
(a discretization effect acting on a rare, short object). Among four comparisons a 2.1σ excursion
is not significant after multiplicity, and `D_occ` is not gate-relevant to M1′/M2′ as frozen.

### 2.4 Does Arm E preserve spin symmetry?

**Yes, at this point and with these move sets.** Arm E's occupation sub-test PASSES with
`Z_pool` = +0.1322 and max |z| = 1.7394; measured gap `n_up − n_dn = −0.000464 ± 0.003510`. Arm D:
`Z_pool` = +0.7346, max |z| = 2.2680, gap `+0.003093 ± 0.004210`. This is the covariance-aware form
(the paired-difference σ, `rho_median` 1.4177 on arm E), i.e. the form that does not assume the
spin independence the observable violates. Against P6-K — which found 2 of 5 **non-production** E1
points breaking spin symmetry at +5.26σ/−5.64σ, in a set with no `split_merge` and one M1 attempt
per sweep — the production-configured sampler is symmetric at this point. Both statements stand;
they are about different sampler configurations.

### 2.5 Is `M_loc^2` consistent with the matched ED benchmark?

**Yes, within 3σ, with a named and inherited offset.** Arm D +0.853 % (z = +1.61), arm E +1.399 %
(z = +2.11), against ED 0.293631054. The accepted production point `x1_y6` at the same rung shows
the same sign and comparable size (+0.58 %, z = +0.75 for D; +1.45 %, z = +2.74 for E), and P6-G
measured this family's rung dependence (+4.5 % at `n_tau = 64`). Per the authorization, ED
agreement is **not** treated as sufficient evidence of convergence — it is one check of six.

The check that does **not** pass is `D_occ` (reservation 1), and it is answered in
`docs/P6_M_independent_validation.md` §7: the first divergent intermediate quantity is the
imaginary-time lattice, the deviation is rung-dependent in the accepted record at the partner point
(`D_occ` −1.59 % → −0.09 % and `M_loc^2` +4.47 % → +0.58 % from rung 64 to 128), this point's
absolute deviation (−0.000958 mean) is *smaller* than the accepted point's (−0.002008), and the
exact particle–hole relation evaluated across the two independently sampled points passes at
z = +0.55 (D) and +1.99 (E). The sign of the effect on a short overlap is **not** derived, and
there is **no rung ladder at `x0_y6`**, so the attribution is by analogy with the partner point,
not by measurement at this point.

### 2.6 Is the sampler sufficiently reliable at the new point?

**Yes, on every measurable axis.** ⟨sign⟩ = 1.000000 with **zero negative-weight measurements in
384 000** (for this model `⟨sign⟩ < 1` would be a bug, and there is none). The identity
`l_single = l_up + l_dn − 2 l_up_dn` holds **exactly** (residual 0.0 on all 24 chains). 24/24 chains
complete, every npz hash matching its sidecar. Sectors are explored: ⟨`k_tot`⟩ = 8.70 / 8.58, max
20 / 19, `k = 0` reached for each spin (1.3–1.8 %) and jointly (0.0026 %, identical on both arms).
Autocorrelation times at this point (τ = 3.93 / 5.79 on `M_loc^2`) are *at or below* the accepted
rung-128 values at `x1_y6` (5.41 / 5.93). No acceptance pathology: void rates correspond to the
`k = 0` marginal, and unlike `x1_y6` there is no one-directional proposal bottleneck.

The one caveat is temporal, not statistical: per-chain cost spans 1.626–9.502 ms/sweep (D) and
1.153–7.107 (E), uncorrelated with every configuration statistic, and the *accepted* record's own
arm-D rung-128 cell has the same pathology (2.005–9.710, max/median 3.90). Cost cells: 2.391× and
1.680× their projections, neither tripping the pre-declared 3.0× stop; 2036.0 s = 15.51 % of the
13 124.809 s budget; at most two concurrent workers throughout.

### 2.7 What statistical limitations remain?

1. **A single point cannot size a criterion.** No rejection occurred; that is weak evidence. At
   α = 0.05 the power against a true size of 0.20 is only **0.36 over the two adjudicable tests**,
   and the two-test false-alarm rate is 0.0975. (This also corrects `docs/P6_M_design.md` §6.3,
   whose "≈ 0.18" is the *four-test false-alarm rate*, not a power — recorded in
   `docs/P6_M_statistical_results.md` §5 and corrected there rather than in the frozen design.)
2. **M1′'s `order` half remains blocked** at the frozen exposure, arm-dependently
   (2.42× / 4.79× more samples needed).
3. **m = 12 chains per arm.** That is 16× P5, but 0.375× the m = 32 that P6-J's S5′ discussion
   associated with a production map. This stage's m was fixed by the authorization; the
   calibration/validation split P6-L2 warned about is respected (this point was in neither set).
4. **The ≈ +1 % lattice-measure offset on `M_loc^2` is not removed.** It is inherited at this rung,
   is measured only at two points and three rungs, and is of the order of the structure a map would
   be looking for.
5. **No rung ladder and no second point at `x0_y6`**, so nothing here measures the *point*
   dependence of the offset — P6-K's still-open question.
6. **The `D_occ` deficit has no derived mechanism-sign** and is covered by no gate.

### 2.8 Should limited two-dimensional production be authorized?

**No — not on this report, and not at this rung.** The reasons are specific and each is measured:

* The map's target is structure in `M_loc^2(x, y)`. This stage measures a **≈ +1 % model offset at
  rung 128** that is invisible to every frozen criterion (they compare chains to each other, so a
  bias common to all chains cannot register) and whose *point* dependence is unmeasured. Running a
  map on an uncorrected, uncharacterised offset of the same order as its signal would produce a
  *crossover map* whose point-dependence is uninterpretable — and `AGENTS.md` forbids identifying a
  colour threshold as a transition in any case.
* Half of M1′ would return INCONCLUSIVE at every cell of such a map, so half the per-cell test
  battery would be permanently non-functional.
* The `D_occ` discrepancy is resolved but unexplained; the honest position is that the sampler's
  lattice measure is characterised at one rung and two points, and nowhere at any other point.

**What would clear the way**, stated as the next measurement rather than as a plan: an `n_tau`
ladder at one *second* Tier-1 point (the only way to test whether the lattice-measure offset is
point-independent), and a decision on whether the offset is to be extrapolated away or bounded.
That work is **not authorized here and was not performed**.

## 3. What was executed, and the AGENTS.md end-of-stage report

### 3.1 Files created or modified

**Created (this stage):** `config/p6m_validation.json`;
`tools/p6m_checkpoint.py`, `tools/p6m_run.py`, `tools/p6m_validate.py`, `tools/p6m_cost_audit.py`;
`docs/P6_M_design.md` (written and hashed before sampling), `docs/P6_M_independent_validation.md`,
`docs/P6_M_statistical_results.md`, `docs/P6_M_decision_report.md`;
`results/p6m_provenance.json`, `results/p6m_run_ledger.json`, `results/p6m_run_record.json`,
`results/p6m_run.log`, `results/p6m_validate.log`, `results/p6m_cost_audit.json`,
`results/p6m_validation.json`; 24 chain files `results/p6m_x0_y6_ntau128_{D,E}_ch00..11.npz` and
their 2 sidecars `results/p6m_x0_y6_ntau128_{D,E}.json`; `checkpoints/P6_M_manifest/`.
**Modified:** none. `results/p6m_cost_audit.json` was re-written once, after the sampling, so that
it covers *both* cells and the six accepted reference cells on one basis — it is a report about
cost, read-only with respect to every input. No source file, config, criterion, threshold or
historical document was changed.

### 3.2 Formulas implemented

None new. The stage deliberately implements **no** physics: it imports the frozen M1′
(`tools/p6l2_readjudicate.py`) and M2′ clause (b) (`tools/p6l2_m2.py`) and applies them unchanged.
The only arithmetic written for this stage is (a) the power statement `1 − (1 − α)^k` and
`1 − (1 − size)^k` in `results/p6m_validation.json::power`; (b) `N ≈ 2·tau_hat·(11/(4r^2))`, which
is *read out of* the frozen criterion rather than re-derived; (c) the particle–hole relation
`D_occ(x=0) = 1 − 2·n_up(x=1) + D_occ(x=1)` used as a cross-check.

### 3.3 Tests executed, with numbers

| check | result |
|---|---|
| frozen-criteria hash agreement before/after (`p6l1_analyze`, `p6l2_readjudicate`, `p6l2_m2`) | identical |
| chain hash vs sidecar, 24 chains | 24/24 agree |
| M1′ `occupation`, arms D/E | PASS, PASS (max \|z\| 2.2680 / 1.7394; `Z_pool` 0.7346 / 0.1322) |
| M1′ `order`, arms D/E | INCONCLUSIVE, INCONCLUSIVE (8/12, 11/12 uncertified σ) |
| M2′ clause (a), both cells, 4 channels × 12 chains | CERTIFIED, 0 uncertified |
| M2′ clause (b), both cells | CERTIFIED (p = 0.8837, 0.5914) |
| identity `l_single = l_up + l_dn − 2 l_up_dn` | residual exactly 0.0, 24/24 chains |
| sign, 384 000 measurements | ⟨sign⟩ = 1.000000, 0 negative |
| arm D vs arm E, `M_loc^2` | z = −0.64 |
| cross-point particle–hole, `M_loc^2` | +0.268 % (z +0.32), −0.047 % (z −0.05) |
| matched ED, `M_loc^2` | +0.85 % (z +1.61), +1.40 % (z +2.11) — within 3σ |
| matched ED, `D_occ` | −9.23 % (z −8.58), −13.20 % (z −8.52) — **does not pass; preserved** |
| cost rule vs completed work | accepted cells 0.97–1.26×; P6-M 2.391× and 1.680× < 3.0 |
| budget | 2036.0 s of 13 124.809 s = 15.51 %; ≤ 2 workers |

### 3.4 Numerical results and discrepancies

Primary: `M_loc^2(x0_y6, n_tau=128)` = **0.296135 ± 0.001556** (arm D) and
**0.297739 ± 0.001946** (arm E); ED 0.293631054. Raw per-observable values, autocorrelation times,
effective sample sizes and acceptance tables are in `docs/P6_M_independent_validation.md` §5–§6 and
`results/p6m_validation.json`.

Discrepancies, all preserved:
1. **`D_occ` vs matched ED**, z ≈ −8.5 both arms. First divergent intermediate quantity: the
   imaginary-time **lattice measure** (`Grid`/`UniformLength`/`lattice_kernel` at `h = β/n_tau`;
   the sampler path contains no fine `TauCache`, and `lattice_kernel` raises if evaluated
   off-lattice). Evidence: the accepted partner point shows the same family in `D_occ` *and*
   `M_loc^2`, shrinking with `n_tau`. This point's absolute deviation is smaller than the accepted
   point's; the large *relative* figure is a small-denominator effect on an observable that is
   ≈1 grid spacing in size. The mechanism's **sign is underived** and there is no rung ladder at
   this point.
2. **Arm D/E differ on `D_occ` at z = +2.10** while agreeing on `M_loc^2` at 0.64σ — same origin.
3. **Legacy M1 FAILs arm D and legacy M2 FAILs arm E** on identical physics — the inherited gate
   defects, reproduced; the demonstration the design pre-registered, not a result about the point.

### 3.5 Known limitations

Listed in §2.7, and in `docs/P6_M_independent_validation.md` §9 and
`docs/P6_M_statistical_results.md` §7. In one line: **the criteria were not falsified, their sizes
remain unmeasured, half of M1′ is instrument-blocked, and a ≈ +1 % model offset is characterised at
one rung and two points.**

### 3.6 Decision

# PASS — with the three reservations of §1, and STOP.

Per "do not proceed to the next stage until the current stage passes": the stage passes on the
scope it was authorized to establish, and **the next stage is not launched**. No Tier-2, no P7, no
other Tier-1 point, no further sampling. The next measurement this record calls for — a rung ladder
at a second Tier-1 point, to test whether the lattice-measure offset is point-independent — is
named and **not authorized**.
