# P6-C / E2 — predeclared design and acceptance criteria

**Written before any E2 simulation was run.** Timestamp of this file's creation precedes
`results/p6_e2_*`. Nothing in this document may be changed after inspecting E2 results; if a
criterion turns out to be wrong, the result is reported under the criterion as written and the
defect is recorded as an erratum in `docs/P6_E2_report.md` — never by editing this file.

Authorization: E2 only. E3, P6-D, P7 and any further parameter point are **not** authorized.

---

## 1. Question

At the single worst point of the P5 scan, `(x, y) = (1, 6)` (the original P5 scan coordinates, not
yet verified as final physical coordinates), does buying precision with **more measurements** (arm
B) or with a **modified proposal** (arm C) work better — and does the current `insert_remove`
proposal in fact constitute the bottleneck for a future 2-D map?

## 2. Arms

| arm | what it is | new simulation? |
|---|---|---|
| **A** | production: `n_meas = 16000` per chain, seeds 101/102, unmodified `Sampler.sweep` | no — E1's `results/p6_e1_x1_y6.{npz,json}` is reused verbatim |
| **B** | identical to A except `n_meas = 32000` per chain (same seeds, model, `n_therm = 3000`, `measure_every = 1`, proposal) | yes |
| **C** | identical to A (same `n_meas = 16000`) except the sweep attempts **M1 (`insert_remove`) three times per spin** instead of once | yes |

### 2.1 The exact arm-C delta — one method, no `src/` change

`Sampler.sweep` (`src/sampler.py:360-377`) is: one M1 attempt per spin, one M2 (shift) attempt per
spin, then one M3 variant with probability `p_complement = 1.0`. Arm C is implemented **in
`tools/p6_e2_run.py` as a subclass that overrides `sweep()` and nothing else**; therefore
`src/` is not modified, and the only behavioural difference from arm A is the multiplicity of the
M1 kernel. Duplicating the production sweep body in the subclass rather than editing it is
deliberate: the frozen source stays frozen, and the delta is reviewable in one place.

```python
class ArmC(Sampler):
    M1_REPEATS = 3
    def sweep(self):                       # only this differs from Sampler.sweep
        for spin in SPINS:
            for _ in range(self.M1_REPEATS):
                self._do(self.m1, spin, self._rng[f"m1_{spin}"])
        for spin in SPINS:                 # M2 unchanged
            self._do(self.m2, spin, self._rng[f"m2_{spin}"])
        if self.p_complement > 0.0 and float(self._rng["sweep"].random()) < self.p_complement:
            which = M3_CHOICES[int(self._rng["sweep"].integers(len(M3_CHOICES)))]
            if which == "both":
                self._do(self.m3_pair, "both", self._rng["sweep"])
            else:
                self._do(self.m3, which, self._rng["sweep"])
        self.sweeps += 1
```

RNG streams are untouched: arm C draws *more* values from the `m1_up` / `m1_dn` substreams and the
same from every other stream, so no other move's stream shifts. `n_therm = 3000` of the same sweeps
is applied before counting, so arm C is thermalised by its own kernel, as it must be.

### 2.2 Why repeated application of M1 preserves the target

`InsertRemoveMove` is self-contained and π-invariant: the insert/remove branch is chosen inside the
move at `BRANCH = 0.5` (`src/updates.py:298`) with `log_branch` appearing in both `log_q_forward`
and `log_q_reverse`, so it cancels in the acceptance ratio (`src/updates.py:349-366`, 389-401), and
the move already satisfies detailed balance w.r.t. `π(C) ∝ w(C)` — that is the accepted D2 result
(`tests/test_p3_detailed_balance.py`). A chain that *repeats* a π-invariant kernel three times still
has π stationary: `πP₁³ = πP₁² = πP₁ = π`. The sweep is a bookkeeping unit, never a correctness
assumption (`src/sampler.py:5-9` says so explicitly), so changing the multiplicity changes
efficiency and not the target. This is asserted here and **verified** in §4 below, not assumed.

Note the one thing arm C does *not* do: it does not change `p_complement`, the M3 choice
distribution, the shift amplitude, the length proposal, or the physical Hamiltonian — so the
particle–hole fidelity result (`pair_complement` acceptance exactly 1.000 at `x = 0.5, y = 6`) and
every measurement definition are inherited unchanged.

## 3. Metrics, fixed now

All τ and error statistics use the frozen estimators (`statistics.estimate`): Sokal window
`SOKAL_C = 6.0`, `err_tau = sqrt(2 τ var / N)`, blocking `binning_error` on the default ladder
(capped at 256, per E1's finding), jackknife `error` from `observables._weighted`,
`N_eff = N / (2 τ_int)`, `tau_int_error` from Wolff's estimator.

1. **Primary**: `N_eff` **per second of sampler wall time**, `η = N_eff / t`, for `order_up`,
   `order_dn`, `chi_loc`. Rationale: `η = 1/(2 τ_int) · (N/t)` and `N/t` is fixed by the
   configuration, so η improves **only** if `τ_int` falls. It is therefore the arm-independent
   efficiency measure, and it is the quantity that decides "more sweeps or better moves" — arm B
   cannot improve it by construction, and reporting it keeps the comparison honest about arm C's
   extra cost (arm C's larger `t` is charged against it).
2. **Ratio**: `r = η_C / η_A` per observable, with `σ_r/r = sqrt((σ_τ,A/τ_A)² + (σ_τ,C/τ_C)²)`
   from `tau_int_error`, plus the (small) wall-time uncertainty which is taken as exact. The
   interval quoted is `r ± 2σ_r`.
3. **Arm B scaling, descriptive only** (per the authorization: "treat the previous B2 criterion
   (N_eff ≥ 1.7× after doubling measurements) as descriptive rather than decisive"):
   `N_eff(B)/N_eff(A)` and `τ_int(B)/τ_int(A)`. `N_eff` should double and `η` should not move if the
   chain is long compared with its own τ; a `τ_int` that *grows* with `N` is the signature of a
   chain shorter than its correlation time and is reported as such.
4. **Secondary, higher-power mixing statistic**: the **sector-transition rate**
   `λ = (number of crossings of k_σ = 0 ↔ k_σ > 0) / (1000 measurements)`, and the residence-time
   distribution (mean, median, maximum; per sector). Counts of 10–16 per 16000 measurements carry
   ≈ 25–30 % Poisson errors, i.e. better resolution than the 72 % on the baseline τ_int — E1 found
   this structure, and it is the quantity that mechanically sets `N_eff` for the order observables.
   No arbitrary percentage threshold is imposed on it: it is reported with its Poisson error and
   used only as *confirmatory* evidence in the classification.
5. **Required diagnostics for every arm** (authorization §2): τ_int and its uncertainty; `N_eff`;
   `N_eff`/s; independent-chain mean differences (chain 0 − chain 1 with combined error, and the
   `χ²/dof` over chains from the frozen test); expansion-order distributions (normalized `k_σ`
   histograms, plus mean and variance of `k_σ`); sector-transition counts and residence times;
   acceptance rates by move type (with the void counts kept separate, `rate` and `rate_incl_void`);
   binning behaviour (`σ_b` for `b ∈ {1,2,…,512}`) and estimator disagreement
   (`err_tau` vs `binning_error` vs jackknife `error`, and which `INSUFFICIENT` branch fires).

## 4. Distribution-preservation checks (must pass, else BLOCKED)

* **V1 — exact kernel verification.** On the accepted D2 lattice space (`β = n_tau = 6`,
  256 single-spin states, both the empty and the fully occupied frozen partner, and the full 64-way
  joint loop), build `P_A = P_M2 · P_M1` and `P_C = P_M2 · P_M1³` by the enumeration helpers the
  accepted D2 test uses, and check column stochasticity and `π P = π` for both. Pass: both
  residuals `< 1e-12` for stochasticity and `< 1e-13` for stationarity, **and** `P_C`'s
  stationarity residual is within a factor of 10 of `P_A`'s. This is an exact finite-state check,
  not a statistical one.
* **V2 — acceptance structure.** M1's per-attempt acceptance *rate* (accepted / proposed) must agree
  between arms A and C within its binomial error; tripling the number of attempts must multiply the
  attempt and proposal counts by ≈ 3 while leaving the per-proposal acceptance unchanged. A change
  in the rate would mean the proposal, not the multiplicity, changed.
* **V3 — physical values unchanged (authorization criterion, "preserve the original physical
  distribution").** For all eight estimated observables, `|value_C − value_A|` must be within
  **3σ** of the combined error (`hypot(err_A, err_C)`). Failure of V3 for any of `n_up`, `n_dn`,
  `D_occ`, `M_loc^2`, `chi_loc` blocks interpretation: a distribution-changing "improvement" is not
  an improvement. Note the asymmetry in how this is treated: a V3 failure is BLOCKED (implementation
  or validation error), not "arm C changed the physics", because the kernel argument in §2.2 proves
  the target cannot change under a correct implementation.
* **V4 — solver invariants.** `⟨sign⟩ = 1.0` exactly, `n_negative_sign = 0`, all moves proposing,
  no `Configuration` invariant violation; the same `_check_sign` / `_validation` path as production.
* **V5 — arm B is a strict prefix of arm A (bitwise).** Arm B shares arm A's seeds and differs only
  in `n_meas`, and `Sampler.run` draws its measurement loop from the same substreams in the same
  order, so arm B's **first 16000 measurements per chain must equal arm A's series bitwise**. This
  is checked channel by channel, both chains, all seven channels — it re-verifies E1's determinism
  independently of A1 and confirms that arm B is a genuine extension of the same Markov chain rather
  than a different one. It is also why arm B and arm A are **not independent samples**: every
  arm B statistic is nested on arm A's, which is stated wherever the two are compared and is the
  reason the B-versus-A ratios in §3.3 are descriptive only.

## 5. Classification rule (fixed before the run)

Evaluated on the three highlighted observables (`order_up`, `order_dn`, `chi_loc`) using the 2σ
interval on `r` from §3.2, with V1–V5 as preconditions.

| outcome | condition |
|---|---|
| **BLOCKED** | any of V1–V5 fails, or the run cannot be completed/parsed, or `r` cannot be formed (e.g. `tau_int_error` unavailable). Reported with the first failing quantity; no interpretation. |
| **IMPROVED** | V1–V5 pass AND for **at least 2 of the 3** highlighted observables the lower end of the 2σ interval on `r` exceeds 1.0 (improvement resolved beyond noise) AND no highlighted observable has the upper end of its 2σ interval below 1.0 (a resolved *worsening* would contradict "improved"). |
| **NO IMPROVEMENT** | V1–V5 pass AND neither IMPROVED nor WORSE holds AND for at least 2 of the 3 highlighted observables the upper end of the 2σ interval on `r` is below 2.0 — i.e. the experiment has the resolution to rule out a doubling of efficiency and no gain of that size is present. Reported with the achieved bound, so "no improvement" always carries the size it excludes. |
| **INCONCLUSIVE** | everything else — in particular when the 2σ intervals are too wide to exclude either a real gain or no gain. Scientifically acceptable per the authorization. |

`WORSE` is not one of the four categories; a resolved worsening is reported as **NO IMPROVEMENT**
together with the measured harm, since the question asked is whether arm C improves efficiency.

Two further outcomes that are *reported* and not classified: the arm B description (§3.3) and the
secondary transition-rate statistic (§3.4). Neither can change the classification.

## 6. Cost envelope

| arm | expected sampler wall |
|---|---|
| A | 0 s (E1's data) |
| B | ≈ 175 s (2× E1's measured 87.4 s) to ≈ 336 s (2× P5's recorded rate) |
| C | between arm A's and arm B's: `6 M1 + 2 M2 + 1 M3` attempts per sweep against production's `2 M1 + 2 M2 + 1 M3`. M1's valid-proposal fraction is ≈ 44 % at this point (E1: `insert_remove` proposed/attempted), so the added cost is the attempt overhead plus ≈ 3× M1's determinant recomputations; bounded above by 3× arm A. Measured, not modelled. |

Two shards, one process each, ≤ 2 CPU-intensive workers, no run above ≈ 10 min. Total ≤ ≈ 12 min
wall. No parameter point other than `(1, 6)` is touched.

## 7. What E2 deliberately does not do

* It does not run a 2-D scan, and it does not claim a crossover or phase boundary: both arms are at
  one point and every criterion above is about sampling efficiency or about the distribution being
  unchanged.
* It does not touch the 133 P5 baseline files, E1's raw data or E1's reports.
* It does not modify the Hamiltonian, the measurement definitions, or `src/`.
* It does not increase sweeps beyond arm B, and it does not add parameter points.
* It does not repair the two E1 findings (the 256-capped blocking ladder and the `hypot` error route
  for `n_d`/`C_eff`); they are reported where they affect an E2 number.
