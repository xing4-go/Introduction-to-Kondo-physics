# P6-G — predeclared criteria for the conditional `h`-ladder

**Written before any P6-G sampling was executed.** The authorisation's §6 states *"Do not change
acceptance criteria after observing results."* This file exists so that the criteria are on disk
with a timestamp that precedes the runs they judge. It is the analogue of
`docs/P6_E2F_criteria.md`, which served the same purpose for E2-F.

---

## 1. What was already established before the ladder (§2, no sampling)

| # | Question | Answer | Evidence |
|---|---|---|---|
| 1 | Definitions of `n_up`, `n_dn`, `D_occ`, `M_loc^2` | `l_up/β`, `l_dn/β`, `l_up_dn/β`, `l_single/β` | read from `observables.PER_MEASUREMENT` |
| 2 | Identity `M_loc² = n_up + n_dn − 2 D_occ` | holds **exactly** | residual `0.000e+00` on 678 constructed configurations (all 9 sector pairs, incl. degenerate) and on all 96 000 stored measurements of arms A/C/D |
| 3 | ED oracle uses the same Hamiltonian, bath, β, normalisation | **yes** | `eps_k`/`V_k` from the *same* `flat_band_discretisation(D, γ, n_bath=4)` call; `build_model` is the only assembly site |
| 4 | Do CT-HYB and ED differ in imaginary time or bath discretisation? | **imaginary time only** | `lattice_kernel` tabulates the exact `Δ` on the `2 n_tau` lattice separations; the sampler's kernel equals `tau_discrete(eps_k, V_k, ·)` bitwise |
| 5 | Where does `h` enter `M_loc²`? | **the measure only** | `UniformLength(beta, n_tau)` draws segment lengths from `{h, 2h, …, (n_tau−1)h}`; the estimator is exact on the configuration |

So `M_loc²` is **not** evaluated with an `h`-dependent approximation — but the *ensemble* it is
averaged over is the lattice measure. It therefore inherits the same `O(h)` as `n_up`, `D_occ` and
`chi_loc`, and nothing more. The authorisation's §3 condition ("only if a genuine `h`-dependent
approximation affects `M_loc²`") is met in that weaker sense, and the ladder is run on that basis.

**Calibration on the record before the run.** P4-R2 measured the lattice-minus-oracle gap at
`h = 0.15625` at the P4 point (`β = 5`, `D = 2`, `U = 2`) as `M_loc² +1.19 %`, `chi_loc +3.85 %`,
`D_occ −2.67 %`, `n_up +0.17 %`. That point is **not** this point and the slope is not transferable;
the figure is recorded as a scale, and no prediction is derived from it.

---

## 2. The design

Point `(x, y) = (1, 6)` only, `β = 10`, `Γ = 1`, `D = 10`, `n_bath = 4` — the frozen production
configuration. Nothing else changes: same seeds `(101, 102)`, same `n_therm = 3000`,
`n_meas = 16000`, `measure_every = 1`, same `p_complement = 1.0`, same `amplitude = 2.0`.

| rung | `n_tau` | `h = β/n_tau` |
|---|---|---|
| coarse | 32 | 0.3125 |
| production | 64 | 0.15625 |
| fine | 128 | 0.078125 |

Arms **C** (production protocol) and **D** (production + M4 `split_merge`). Arm A is not run: the
authorisation scopes the conditional experiment to "the existing Arm C and Arm D protocols".

The `n_tau = 64` rung is re-run from scratch rather than read from the stored artifacts, so that all
three rungs come from one code path. **Precondition:** the fresh `n_tau = 64` runs must reproduce
`results/p6_e2_armC_x1_y6.npz` and `results/p6_e2_armD_x1_y6.npz` **bitwise, on all 7 channels ×
2 chains**. If they do not, the ladder is `FAIL` and no `h`-dependence is reported — a ladder whose
anchor does not reproduce is not an `h`-ladder, it is two experiments.

---

## 3. Quantities and their errors

Primary: `M_loc²(h)` per arm. Secondary: `n_up`, `n_dn`, `n_d`, `D_occ`; the sector mixture
`P(k_σ = 0, full)` per spin; expansion-order distributions; sector-transition counts; spin symmetry
`|n_up − n_dn|`; `τ_int`; `N_eff`; and cross-chain agreement.

All errors are **autocorrelation-aware**: the 32-bin jackknife `e1.bin_jackknife` over the
chain-pooled, sign-weighted series, which is the estimator `observables._weighted` already uses.
The reconstruction `n_up + n_dn − 2 D_occ` is evaluated with the covariance carried, never as
`hypot` of three independent errors. §2 measured that assuming independence would inflate this
error by **60–68 %** — the three channels are strongly *anti*-correlated — so the independent form
is predeclared as inadmissible.

`M_loc²` is compared against the **τ-continuum** oracle `M_loc²_ED = 0.2936310545`, which is the
`h → 0` limit of the same four-level model.

---

## 4. Predeclared tests

Let `δ_arm(h) = M_loc²_arm(h) − M_loc²_ED` and `Δ(h) = M_loc²_D(h) − M_loc²_C(h)`.

* **T1 — h-monotonicity toward the oracle.** Weighted least-squares fit `δ_arm(h) = a + b h` over
  the three rungs. **PASS (discretisation-dominated)** iff `|b| ≥ 2 σ_b` **and** `b` and `δ_arm(h₆₄)`
  have opposite signs **and** `|b| h₆₄ ≥ 0.5 |δ_arm(h₆₄)|`. That is: the offset must shrink toward
  zero as `h` shrinks, by at least half, with the slope resolved at 2σ.
  Otherwise **FAIL (not discretisation-dominated)**.
* **T2 — h-flatness.** `FAIL`-branch confirmation: if `|δ_arm(h₃₂) − δ_arm(h₁₂₈)| < 2 σ`, the offset
  is `h`-independent across a factor-4 change in `h`.
* **T3 — arm discrimination.** Is `|Δ(h)| ≥ 2σ` at any rung, and does `Δ` vary with `h` by more
  than `2σ`? Reported for each rung; `INCONCLUSIVE` if the difference is inside 2σ everywhere.

**Two-sided by construction.** T1 cannot confirm discretisation by finding agreement — only by
finding a resolved, correctly-signed, correctly-sized trend. A single rung agreeing with the oracle
is explicitly *not* evidence, per the authorisation's *"Do not interpret a single apparent
agreement as proof of convergence."*

## 5. Predeclared resolution — what this ladder can and cannot decide

Recorded now, so that a null result cannot be retold as a strong one.

With 2 chains × 16 000 measurements, `σ(M_loc²)` at `h = 0.15625` is **0.0096** (arm C) and
**0.0045** (arm D). Between `n_tau = 32` and `128` the ladder therefore resolves a **linear-in-`h`
offset of about `0.013` in `M_loc²` (≈ 4.4 %) at 2σ, and **cannot** resolve an offset of the
P4-calibrated relative size (≈ 1.2 %, i.e. `0.0035`), which is below 1σ.

**So the predeclared claim of this ladder is narrow: it tests whether the observed offsets are
*large and `h`-scaling*. It is not powered to certify that a small residual offset is absent.** If
T1 fails, the correct conclusion is "the offset is not explained by discretisation at the 4 %
level", not "discretisation is negligible".

## 6. Budget and stopping rule

The authorisation allows **20 minutes** of additional sampler wall-clock and **at most two
concurrent workers**. Six sampler executions are planned (2 arms × 3 rungs). The tool logs the
cumulative sampler wall time after each rung and **refuses to start a rung that would carry the
total past 1200 s**, recording the ladder as truncated rather than silently overrunning. Rungs are
run in the order 64 → 128 → 32 within each arm, so that a truncated ladder is missing the coarse
rung rather than the anchor.

## 7. What will not be done

No change to the Hamiltonian, the bath, the point, the seeds, the sweep counts, or the proposal set.
No `chi_loc` convergence campaign — `chi_loc` is reported only as a by-product of the same runs, per
the authorisation's instruction to spend nothing on it beyond diagnosing a shared defect. No
extrapolation to `h = 0` will be presented as a measurement; T1's fit is a two-parameter trend test
on three points, and is described as such.
