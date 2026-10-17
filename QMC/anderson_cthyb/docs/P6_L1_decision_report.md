# P6-L1 — Decision report

**Stage:** P6-L1, Tier-1 validation of the production-shaped Arm E CT-HYB sampler.
**Executed:** 6 of 18 authorized cells — the point `x1_y6` at rungs `{64, 96, 128}` × arms `{D, E}`,
12 independent chains each, 72 chains, 1 368 000 sweeps of the 4 104 000 authorized.
**Evidence:** `docs/P6_L1_experiment_report.md`, `docs/P6_L1_statistical_validation.md`,
`results/p6l1_analysis.json`, `results/p6l1_anchor_check.json`, `results/p6l1_run_ledger.json`.

---

## 1. Classification

# FAIL

**for the executed scope**, with the two unexecuted points classified **BLOCKED**, per
`docs/P6_L1_design.md` §12 ("a stage whose scope was reduced is classified BLOCKED for the
unexecuted points — not PASS, not FAIL — and every gate result for the cells that did run is
reported on its own terms").

**Why FAIL and not BLOCKED or INCONCLUSIVE.** The executed cells produced a definite verdict at a
definite point: **no cell of either arm passes M1–M7** (validation report §1). M1 fails at three of
six cells, M2 at five, M3 at one, M5 at two. Frozen `P6_K_production_criteria.md` §6.1 is
unconditional — "a failed gate invalidates that point's entry in the map" — so `x1_y6`'s entry is
invalidated, and §6.4 forbids proceeding. A stage that ran its cells to completion and failed its
gates is not "blocked"; its unexecuted *portion* is.

**Why the FAIL is nevertheless not a clean statement about the sampler.** Two of the four distinct
failing gate-instances (M1, M2) have measured per-cell sizes of **0.29** and **0.78** — they fail
good samplers *by construction* at this exposure (§5). This report therefore separates the verdict
the frozen rules return from the attribution the evidence supports, and does not let the second
soften the first.

---

## 2. The eight decision-gate questions

### Q1. Did Arm E pass M1–M7?

**No. Neither did Arm D.**

| cell | M1 | M2 | M3 | M4 | M5 | M7 |
|---|---|---|---|---|---|---|
| `ntau64_D` | P | **F** | P | P | **F** | P |
| `ntau96_D` | P | **F** | P | P | P | P |
| `ntau128_D` | **F** | P | P | P | P | P |
| `ntau64_E` | **F** | **F** | P | P | **F** | P |
| `ntau96_E` | P | **F** | **F** | P | P | P |
| `ntau128_E` | **F** | **F** | P | P | P | P |

Arm E: **7** gate failures across 6 cells (M1 ×2, M2 ×3, M3 ×1, M5 ×1). Arm D: **4** (M1 ×1,
M2 ×2, M5 ×1). **Arm E is not certified, and neither is the reference arm D** — the two arms fail
the same gates in the same way, which is itself evidence that the failures are located in the gates
and the lattice rather than in one arm's move set.

### Q2. Are independent chains statistically consistent?

**Yes.** M3 — the direct test of chain-to-chain consistency — passes at five of six cells with
`p = 0.060 … 0.901`, and `R ≤ 1.693` everywhere (flag threshold 2). The single failure (`96_E`,
`Q = 32.170`, `p = 0.0007`) is traced to **one** chain, chain11 at +3.70σ contributing 42 % of `Q`.

The weaker, independent check agrees: gate failures are **uniformly distributed over the 12 chain
indices** (χ² = 13.67 on 11 dof, p = 0.25). No seed, no chain index and no RNG substream is
implicated. The chains are consistent with each other and with their own reported errors.

### Q3. Is the uncertainty estimator reliable?

**The estimator is reliable; one of its acceptance clauses is mis-sized.**

Reliable: `statistics.estimate` never quoted the smaller error (on every M2 failure the larger of
the two was reported), `τ_int`-aware errors were used throughout, and no measurement-level
independence was assumed anywhere. Windows are 28–148 against the §7.3 ceiling of 1600, i.e. **1.8–9.3 %
of the limit** — the chains are nowhere near too short for their own correlation times.

Mis-sized: the §7.4 clause "binning and `τ_int` agree within 20 %" has a **per-cell size of 0.78**
at `m = 12` (validation report §3.1). The 20 % allowance sits at the **96.9th percentile** of that
statistic's own distribution over 288 observations; nine exceedances in [0.2001, 0.2492] were
observed. The estimator is doing its job; the threshold is inside the noise it is measuring.

### Q4. Does `n_tau = 128` adequately control the local-moment lattice bias at all three points?

**At `x1_y6`: yes, decisively. At the other two points: unanswerable — they were not sampled.**

| arm | 64 | 96 | 128 | 96 vs 128 (M6a, gate) | 64 vs ED | 128 vs ED |
|---|---|---|---|---|---|---|
| D | 0.306756 | 0.298942 | 0.295345 | **z = +1.341 PASS** | +4.47 % (**+6.50σ**) | +0.58 % (+0.88σ) |
| E | 0.305461 | 0.297442 | 0.297880 | **z = −0.155 PASS** | +4.03 % (**+5.35σ**) | +1.45 % (+2.16σ) |

Three independent observables say the same thing in both arms: the 64-rung value is biased high by
≈ +4.4 %, 96 and 128 agree, and 128 passes ED. The rung-64 bias reproduces P6-G's accepted `+4.5 %`
independently. **`n_tau ≥ 96` is sufficient at this point; run production at 128.**

The `x0_y6` / `x0_y1` half of the question is not answered, and P6-K §5's promotion rule (promote a
region to Tier 1 if the lattice shift varies across the map) **cannot be applied**, because the
shift's point-dependence was not measured at even two points.

### Q5. Are the results consistent with available ED benchmarks?

**Yes, at the adjudicating rung.** `M_loc²_ED(1,6) = 0.29363105445795123`:

| cell | measured | difference | `z` | verdict |
|---|---|---|---|---|
| `128_D` | 0.295345 ± 0.001941 | +0.001714 | **+0.883** | PASS |
| `128_E` | 0.297880 ± 0.001969 | +0.004249 | **+2.158** | PASS |

The identity `l_single = l_up + l_dn − 2 l_up_dn` holds to a residual of **exactly 0.0** on all
72 chains. The coarser rungs' offsets are the lattice bias, not M4 failures. Consistency with ED at
the production rung is established; per authorization §4 this is **not** treated as sufficient
proof of convergence — the ladder and the sector diagnostics carry that weight, and they are
consistent with it.

### Q6. Is Arm E sufficiently reliable for a limited two-dimensional scan?

**Not certified — and the reason is identified, which is not the same as being cleared.**

Against it: no arm E cell passes M1–M7; M2 fails at every rung; M1 fails at two of three rungs.

For it: every failure is attributable to a measured defect external to the sampler. M1's failures
come from a denominator that is wrong for this observable by construction, and that is measurably
inherited from the accepted record (validation report §2.1). M2's come from a clause with size 0.78.
M5's come from the `n_tau = 64` lattice, identically in both arms. M3's single failure is one chain
at +3.70σ. Meanwhile arm E's substantive physics is clean: it matches arm D, it matches ED at the
production rung, its ladder is flat where arm D's is flat, and its sign is exactly 1.

**Verdict: not certified, and the certification question cannot be settled without an authorized
re-specification of M1 and M2 and a re-run.** This stage cannot supply that — a stage that rewrites
a frozen gate after seeing its own results is exactly the failure mode the gates exist to prevent.

### Q7. What remains unresolved?

1. **Two of three points.** `x0_y6` and `x0_y1`, 12 cells, NOT EXECUTED. The near-empty regime
   (`D_occ = 0.0085`) is untested, so the `full`-sector defect class P6-C/E2-F identified is
   unprobed in this stage.
2. **The particle–hole equality**, `M_loc²(x,y) = M_loc²(1−x,y)`: requires `x0_y6`; not evaluated.
   No cross-point claim is made anywhere in this stage.
3. **The point-dependence of the lattice bias** — unmeasured, so the Tier-2 promotion rule is
   inapplicable.
4. **Whether a corrected M1 denominator clears the sampler.** Strongly implied (the observed
   exceedance count rejects the intended 3σ characteristic at `p = 5 × 10⁻⁵` and is unremarkable at
   the measured 2.19σ), but it is an inference requiring an authorized re-specification to become a
   measurement.
5. **M3's single failure at `96_E`** — the one gate failure here that no independent measurement
   explains. It is the weakest link in the "the gates are at fault, not the sampler" reading and
   should be the first thing a follow-up re-tests.
6. **The `n_bath = 4` truncation (+0.452 %)** — invisible to every gate in this stage and not
   bounded by it. No gate here substitutes for a bath ladder.
7. **Why the stage produced one-third of its authorized scope** — a miscalibrated cost instrument,
   not a budget shortfall (experiment report §2). The full design would have cost ≈ 2.35 h of the
   4.43 h budget.

### Q8. Should Tier-2 validation be authorized?

**No — not on this evidence, and not until M1 and M2 are reconciled with their measured operating
characteristics.**

Tier-2 is specified at `m = 5` chains per arm with **M1 and M2 among its mandatory gates**
(P6-K §5). Propagating the measured characteristics to that exposure:

| gate | per-cell size at Tier-1 (m = 12) | **per-cell size at Tier-2 (m = 5)** |
|---|---|---|
| M1 (`hypot` denominator, effective 2.19σ) | 0.296 | **0.136** |
| M2 (20 % binning/`τ_int` clause, 4 observables) | 0.782 | **0.470** |
| **either** | 0.847 | **0.542** |

**54 % of Tier-2 map points would fail M1 or M2 by construction** — a coin flip per point, on gates
that are mandatory, before any physics is considered. A 2-D scan run under those gates would report
roughly half its points as invalid for reasons that have nothing to do with the impurity. That is
not a validation of the sampler and it is not a map.

Two further reasons to hold:

- **Tier-2's own `m = 5` is below the exposure at which anything here was calibrated.** Every
  measured characteristic in this stage comes from `m = 12`. Tier-2's "M3 reported with its power
  loss (0.51) stated" is the same class of concession, and this stage has now measured how much
  such a concession costs.
- **Nothing here has been validated outside one point.** Tier-2's purpose is to sweep the map;
  authorizing it would propagate a single-point validation across 13–33 points, including the
  near-empty regime never sampled.

**What would change this answer**, in ascending cost: (i) an authorized re-specification of M1's
`σ` and M2's agreement clause, followed by re-adjudication of the *existing* 72 chains — which costs
no sampling at all, since every quantity needed is already in `results/p6l1_analysis.json`;
(ii) completion of the 12 unexecuted Tier-1 cells (≈ 1.6 h, well inside the frozen budget); (iii) a
re-run only if (i) and (ii) left a residual anomaly.

---

## 3. What the stage established, in one paragraph

The production-shaped Arm E sampler is **not certified** and the point `x1_y6` is **invalidated**
under the frozen rules, because M1 and M2 fail there and neither arm escapes them. The driver is
proven faithful — it reproduces the accepted record bitwise. The physics arm E produces is clean:
it matches arm D, matches ED at the production rung (`z = +2.158`), has an exact identity residual,
and a sign of exactly 1 on all 72 chains. At `x1_y6`, `n_tau = 96` and `128` agree while `64` is
biased by ≈ +4.4 %, confirmed independently in three observables and both arms. And two of the
failing gates have been **measured** to be unusable at this exposure — M1 at per-cell size 0.29,
from a `hypot` denominator that assumes an independence this observable provably violates
(`r(n_↑,n_↓) = −0.26`; the spin mode is also 1.7× slower than the charge mode), and M2 at per-cell
size 0.78, from a 20 % allowance that sits at the 96.9th percentile of its own statistic. Both
defects are present in the accepted record as well. The sampler is not cleared; it is also not
implicated.

---

## 4. Recommended next actions, none of which this stage may take

Presented for the user's decision. **Nothing was launched.**

| # | action | cost | needs |
|---|---|---|---|
| A | Re-adjudicate the existing 72 chains under a corrected M1 `σ` and M2 clause | **0 sampling** | a decision to re-specify two frozen gates |
| B | Complete the Tier-1 design: the 12 remaining cells of `x0_y6`, `x0_y1` | ≈ 1.6 h single-core | authorization; budget allows (17.7 % of it is used) |
| C | Diagnose `96_E` chain11 (+3.70σ) as the one unexplained failure | low | authorization |
| D | Investigate the cost-probe transient that caused the scope reduction | low | — |

Action **A** is first because it is free and determines whether **B** is worth anything: if the
corrected gates clear arm E at `x1_y6`, then the two unexecuted points are the only remaining gap
in Tier-1; if they do not, the sampler has a real defect that a wider scan would only smear.

---

## 5. Status

**STOP.** The stage halts here.

- Tier-2 validation: **not launched.**
- S5′ certification: **not executed** (P6-J's INCONCLUSIVE is **not** relabelled; P6-K's demotion of
  S5′ to diagnostic O2 stands).
- P7 production scans: **not launched.**
- The 12 unexecuted Tier-1 cells: **NOT EXECUTED**, reported as such — never PASS, never FAIL.
- All historical verdicts preserved. `P6_K_production_criteria.md` is byte-identical to its
  recorded hash. No P5 baseline artifact was modified. `AUTONOMOUS_PROGRESS.md` was not touched.
