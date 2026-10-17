# P6-L1 — Tier-1 exposure of the production-shaped Arm E sampler

**Stage:** P6-L1 (authorized by the P6-L1 authorization, executed against the frozen
`docs/P6_K_production_criteria.md`).
**Tool:** `tools/p6l1_run.py` (driver), `tools/p6l1_analyze.py` (gates), `tools/p6l1_checkpoint.py`.
**Design:** `docs/P6_L1_design.md`, pinned at
`a861569434837e584e6c89410aa40a1b1b5de1f4acecd2dab3703a486acddebc` (verified against
`results/p6l1_checkpoint_pre.json → frozen_pins.design_document.sha256` before the first chain ran).
**Frozen criteria:** `docs/P6_K_production_criteria.md`, sha256
`42ce41ae4bb24a5a966ec84bd8b5846b8b9e244f07b08eecca31ac1db411ecb9`; **not modified**.

This report records what was executed and what came out. The gate-by-gate adjudication is in
`docs/P6_L1_statistical_validation.md`; the verdict is in `docs/P6_L1_decision_report.md`.

---

## 1. Scope executed, and the scope that was not

The authorized design is **3 points × 3 rungs × 2 arms = 18 cells, 216 chains, 4 104 000 sweeps**
(design §6). What was executed is **6 cells, 72 chains, 1 368 000 sweeps** — the single point
`x1_y6`:

| point | rung 64 | rung 96 | rung 128 |
|---|---|---|---|
| `x1_y6` | D ✓, E ✓ | D ✓, E ✓ | D ✓, E ✓ |
| `x0_y6` | **NOT EXECUTED** | **NOT EXECUTED** | **NOT EXECUTED** |
| `x0_y1` | **NOT EXECUTED** | **NOT EXECUTED** | **NOT EXECUTED** |

The 12 `x0_y6` / `x0_y1` cells were **not sampled**, and are reported NOT EXECUTED — never PASS,
never FAIL (design A10). They are not "missing data"; they are a scope statement. Their absence
has three consequences that are carried through the rest of this stage:

1. **The L1 particle–hole test cannot be evaluated.** It requires `x = 1` and `x = 0` at the same
   `y`, i.e. both `x1_y6` and `x0_y6`. With `x0_y6` unexecuted there is no cross-point check, and
   **no cross-point claim is made anywhere in this stage.**
2. **The point-dependence of the lattice bias is unmeasured.** P6-K §5 warns that without a ladder
   at every point the lattice systematic's point-dependence stays unknown; that warning now binds
   for two of the three points.
3. Decision-gate question 4 ("...at **all three** points") is unanswerable as posed. It is answered
   for `x1_y6` alone (validation report §8).

## 2. Why the scope was reduced

Not because the budget was insufficient — see §6, where it was not. The reduction is the
pre-declared budget rule of design §12 acting on a rate measurement that later proved invalid.

**The rule (binary, pre-declared).** With `κ = r / 9.3853 ms` and the stage projection `T = κ × 9.72 h`:
Branch A (`T ≤ 4.43 h`) runs the remaining 17 cells; Branch B (`T > 4.43 h`) runs only the remaining
5 cells of `x1_y6`.

**What was applied.** The first `x1_y6_ntau128_D` chain timed at `r = 9.7102 ms/sweep`, giving
`κ = 1.03462` and `T = 10.056 h > 4.43 h` → **Branch B**, and the remaining work was launched as the
5 cells of `x1_y6` only. The rule was followed as written. Reported here rather than buried, because
the input to it was defective:

**The instrument defect.** The `D@128` per-chain rates decayed monotonically —
`9.71, 6.41, 2.78, 2.00, 2.07 ms/sweep` — a warm-up/concurrent-load transient, not a sampler cost.
The median over the 11 remaining chains is `2.07 ms/sweep`, giving `T = 2.14 h ≤ 4.43 h`, i.e.
**Branch A**. The analyzer records this as `verdict_independent_of_in_session_basis: false`
(`results/p6l1_analysis.json → budget_block`). The rate constant `9.3853 ms/sweep` in the
pre-declared rule was itself a single probe measurement taken inside the same transient.

The executed run corroborates the correction. Final ledger (`results/p6l1_run_ledger.json`):

| | value |
|---|---|
| single-core cost of the 6 executed cells | **2 823 s = 0.784 h** |
| frozen Tier-1 budget (P6-K §5) | 15 948 s = 4.430 h |
| fraction used | **17.7 %** |
| settled per-chain rate | 1.31–2.50 ms/sweep (median ≈ 1.8) |

One third of the design consumed 17.7 % of the budget. The **full 18-cell design would have cost
≈ 2.35 h — 53 % of the frozen budget**, with ≈ 2.1 h to spare. The budget was never the binding
constraint on this stage; a miscalibrated rate was.

Per design §12 the scope decision is **left to the user**, and this report does not make it. No
Tier-2, no S5′ certification and no P7 scan was launched (authorization §1).

## 3. Provenance and integrity

**Anchor check (design §8), executed before any new physics was read.**
`python -I tools/p6l1_run.py --verify-anchor` →
`results/p6l1_anchor_check.json`, `all_anchors_bitwise_identical: true`:

| anchor cell | vs accepted artifact | result |
|---|---|---|
| `x1_y6_ntau64_D` chains 0,1 | `results/p6g_ladder_armD_ntau64.npz` | bitwise identical |
| `x1_y6_ntau128_D` chains 0,1 | `results/p6g_ladder_armD_ntau128.npz` | bitwise identical |
| `x1_y6_ntau128_E` chains 0,1 | `results/p6h_arm_e_ntau128.npz` | bitwise identical |

All seven channels (`k_up, k_dn, l_up, l_dn, l_up_dn, l_single, sign`; 16 000 entries each) agree
entry-for-entry. The precondition of design §8 is therefore satisfied: this session's driver, at the
frozen construction, reproduces the accepted arrays exactly, so the new cells are produced by the
same code path that produced the accepted record.

**Sign.** `⟨sign⟩ = 1.000000` and `n_negative_sign = 0` on every one of the 72 chains, in every cell
(validation report §10). The AGENTS.md rule "`⟨sign⟩ < 1` for this model means a bug, not physics"
is not triggered anywhere.

**Chain files.** 72 `.npz` chain files plus 6 per-cell sidecar JSONs. Each chain file is
sha256-verified against its own sidecar's recorded hash before it is loaded by the analyzer, so the
arrays that were analysed are provably the arrays the provenance describes.

**Physical parameters** (unchanged from the accepted P5/P6 production configuration;
`config/p6l1_tier1.json`, sha256
`20ce35eeaf5278c7be06affd31f99f1f0049d895c987f19341fc9071dd3129b2`): `β = 10`, `Γ = 1`, `D = 10`,
`U = 6`, `ε_d = −6`, `n_bath = 4`, amplitude `2.0`, p_complement `1.0`, `n_therm = 3000`,
`n_meas = 16000`, `measure_every = 1`, 19 000 sweeps per chain. The Hamiltonian is unchanged and
the bath conventions are unchanged (authorization §2).

**Samplers.** Arm D = `SplitMergeSampler`; Arm E = `ArmE` (production shape: M4 `split_merge`
enabled, `M1_REPEATS = 1`). The driver records `M1_REPEATS` by reading the class attribute
(`int(getattr(cls, "M1_REPEATS", -1))`), not from a hard-coded table, and M7 checks the class name
*and* the per-move attempt counts against it — see validation report §9.

## 4. Results — `M_loc²` per cell

Primary observable `M_loc² = l_single / β = n_↑ + n_↓ − 2·D_occ`. Pooled over 12 independent
chains; the pooled error is the τ_int-aware error of the concatenated series, not
`σ_single/√12`.

| cell | `M_loc²` | error | `⟨sign⟩` | τ_int | N_eff |
|---|---|---|---|---|---|
| `x1_y6_ntau64_D` | 0.306756348 | 0.002020437 | 1.000000 | 5.67 | 1422 |
| `x1_y6_ntau96_D` | 0.298942437 | 0.001851306 | 1.000000 | 5.35 | 1530 |
| `x1_y6_ntau128_D` | 0.295344564 | 0.001941122 | 1.000000 | 5.39 | 1522 |
| `x1_y6_ntau64_E` | 0.305460612 | 0.002210138 | 1.000000 | 6.16 | 1356 |
| `x1_y6_ntau96_E` | 0.297441678 | 0.002017638 | 1.000000 | 5.64 | 1448 |
| `x1_y6_ntau128_E` | 0.297879964 | 0.001969362 | 1.000000 | 5.97 | 1365 |

ED oracle at `(1,6)`: `M_loc²_ED = 0.29363105445795123`.

**The ladder, both arms (the stage's cleanest positive result):**

| rung | arm D | z vs ED | arm E | z vs ED |
|---|---|---|---|---|
| 64 | 0.306756 ± 0.002020 | **+6.496** | 0.305461 ± 0.002210 | **+5.352** |
| 96 | 0.298942 ± 0.001851 | +2.869 | 0.297442 ± 0.002018 | +1.889 |
| 128 | 0.295345 ± 0.001941 | **+0.883** | 0.297880 ± 0.001969 | **+2.158** |

The ED offsets at rung 64 are `+4.47 %` (D) and `+4.03 %` (E) — reproducing P6-G's accepted
`+4.5 %` finding independently, at a different exposure and with 6× the chains. Both arms pass
M4(b) at the adjudicating rung 128, and both arms' 96-vs-128 ladder step is within 2σ
(validation report §8). **At `x1_y6`, `n_tau = 128` adequately controls the lattice bias, and
`n_tau = 64` does not.**

## 5. Per-chain diagnostics retained

Retained for every chain (authorization §3): `M_loc²`, `n_up`, `n_dn`, `D_occ` each with value,
τ_int-aware error, `τ_int`, `N_eff`, window, binning error, `τ_int` error and plateau range;
`M_loc²` re-derived via the `n_↑ + n_↓ − 2 D_occ` reconstruction; the identity residual
`max|l_single − (l_up + l_dn − 2 l_up_dn)|`; the spin-asymmetry series and its structure (τ_int of
`n_up`, `n_dn` and their difference; `Var(gap)/Var(sum)`; raw Pearson `r`); sector occupancies
(`full`/`empty`/`mixed` per spin); excursion counts and maximum run lengths per sector;
joint `k_up = k_dn = 0` measurement counts; expansion-order summaries; `⟨sign⟩` and negative-weight
counts; and the full 9-row per-move attempt/propose/accept table.

Aggregate per cell — no chain in any cell is dropped, reweighted or excluded anywhere in this
stage:

| cell | max identity residual | window (max) | N/10 ceiling | sectors reachable |
|---|---|---|---|---|
| all six | **0.0** (exactly) | 28–148 | 1600 | full, empty, mixed, every chain |

## 6. Budget accounting

As §2. `results/p6l1_run_ledger.json` records every chain's wall/cpu seconds, sweeps and
ms/sweep, with `--budget-stop-seconds` checked before each cell so the run could not overrun the
frozen budget. It did not approach it: **17.7 % used**. The stage was stopped by the gate outcome
(§7), not by the budget.

## 7. Deviations and defects found during execution

Recorded here because a stage report that omits them is not usable.

1. **The cost instrument was invalid** (§2). A single probe rate, taken inside a warm-up transient,
   set the pre-declared rule's constant ≈4× too high and triggered a scope reduction that the
   budget did not require. Consequence: 12 of 18 authorized cells were not run.
2. **The ladder differs from the frozen P6-K ladder.** P6-K §5 specifies `{32, 64, 128}`; the
   authorization §2 specifies `n_τ ∈ {64, 96, 128}`. Design A2 resolved this **before sampling** in
   favour of the authorization (the authorization governs), pinned the resolution, priced the
   difference, and recorded the frozen ladder's rung 32 as not-run (P6-G's `+15.69 %` at rung 32
   remains the record for that rung). This is a deliberate, pre-registered substitution, not a
   silent one.
3. **Two frozen gates have measured per-cell sizes of 0.29 and 0.78** at this exposure — M1 (the
   `hypot` denominator) and M2 (the 20 % binning/`τ_int` agreement clause). These are measurements
   of the gates, not redefinitions of them; both gates are still applied exactly as frozen, and
   their FAIL verdicts stand. Validation report §§3–4.
4. **Two analyzer reporting defects were found and fixed before the final analysis**, both of which
   had produced misleading output: (a) `spec_agreement_gap` compared the *returned* error against
   `binning_error`, which is identically 0 whenever binning wins the `max()` — i.e. precisely when
   the M2 clause fails — so the recorded disagreement was `0.0000` for genuine failures; (b) the
   `plateau` field applied `bool()` to an `Estimate.plateau` `(lo, hi)` tuple, which is always
   `True`. Both are corrected in the committed analyzer, and no gate verdict depended on either.
5. **`M6` printed `FAIL` when the ladder was unevaluable** (fewer than two rungs present), which
   would have invented a verdict the gate never returned. Now printed as `N/A` with its status
   string.

## 8. Files created / modified

**Created (deliverables):** `docs/P6_L1_experiment_report.md` (this file),
`docs/P6_L1_statistical_validation.md`, `docs/P6_L1_decision_report.md`.

**Created (raw measurements and provenance):** `results/p6l1_x1_y6_ntau{64,96,128}_{D,E}_ch00..ch11.npz`
(72 chain files), `results/p6l1_x1_y6_ntau{64,96,128}_{D,E}.json` (6 sidecars),
`results/p6l1_analysis.json` (all gate blocks and per-chain diagnostics),
`results/p6l1_anchor_check.json`, `results/p6l1_run_ledger.json`, `results/p6l1_probe.json`,
`results/p6l1_checkpoint_pre.json`, `results/_p6l1_a2.log`, `results/_p6l1_b.log`,
`results/_p6l1_anchor.log`.

**Created (tools):** `tools/p6l1_run.py`, `tools/p6l1_analyze.py`, `tools/p6l1_checkpoint.py`.

**Created (design/config):** `docs/P6_L1_design.md`, `config/p6l1_tier1.json`.

**Modified:** none outside P6-L1. `docs/P6_K_production_criteria.md` is byte-identical to its
recorded hash. `AUTONOMOUS_PROGRESS.md` is frozen and was not touched. No P5 baseline artifact was
modified.

## 9. Known limitations

1. **One point of three.** No statement in this stage generalizes across the map; in particular the
   near-empty regime `x0_y6` (`D_occ = 0.0085` against `0.698`) was never sampled, so the
   `full`-sector defect class that P6-C/E2-F identified is untested here.
2. **No particle–hole cross-check** was possible (§1).
3. **The local-moment lattice bias is measured at one point only**; its point-dependence is unknown,
   and P6-K §5's promotion rule (if the shift varies across the map, promote the affected region to
   Tier 1) cannot be applied.
4. **`n_bath = 4` truncation (+0.452 %, P6-K §4) is invisible to every gate here** and is not
   bounded by this stage; it needs a bath ladder.
5. **M1, M2 and M3 each failed at least one cell.** Their verdicts stand as FAIL. This stage does
   not certify the sampler, and §7.3–7.4 of the validation report explain why the two largest of
   those failures are attributable to the gates' own operating characteristics rather than to the
   sampler — an attribution the user must weigh, since rewriting a frozen gate is not within this
   stage's authority.

## 10. Decision

**STOP.** The stage halts at the P6-L1 decision gate as the authorization requires. No Tier-2, no
S5′ certification, no P7 scan, and no re-run of the unexecuted points was launched. The stage
classification and the eight decision-gate answers are in `docs/P6_L1_decision_report.md`.
