# P4-R2 stage report — the local-moment estimator, and the two P4 blockers attributed

Date: 2026-10-11.  Authorisation: section 7 of the autonomous research authorisation, executed
after F8-E / F8-B / F8-C / P3 revalidation (all PASS).

**Decision: P4-R2 PASS.**  Two of the three P4 blockers were defects in the *diagnosis*, not in the
sampler; the third was a real defect in the implementation, and it is fixed.

---

## 1. Files created or modified

Four functional production/test changes against the recorded baseline
(`docs/P4R_baseline_hashes.txt`, copies in `checkpoints/P4R_baseline/`):

| file | baseline | now | change |
|---|---|---|---|
| `src/segments.py` | `236b1e3e7ab12d06` | `6f68900aa2edbb37` | **functional**: `Configuration.single_occupation_length()` added |
| `src/sampler.py` | `ea517cb6588c0768` | `0ce57c8d8bef04f4` | **functional**: `l_single` carried through `Measurement` and `Chain` |
| `src/observables.py` | `56352af2ab456159` | `205fb0055fafe205` | **functional**: `M_loc^2` and the `C_zz` endpoint take the new route |
| `tests/test_p4_observables.py` | `12d7976b57b0496b` | `1cefb07d34093dcb` | **functional**: one test strengthened, two added |

A full re-hash of the baseline's 33 entries confirms **exactly these four changed, 29 unchanged, none
missing, and no new file under `src/`**.  `docs/P4R2_hashes.txt` records the whole set.

New files:

| file | purpose |
|---|---|
| `tests/test_lattice_measure_convention.py` | exact regression test pinning `pi ∝ h**(2k) w` off `h = 1` |
| `tests/test_p4_finite_bath_ed.py` | finite-bath ED benchmark of the four observables, `U = 0` and `U = 2` |
| `docs/_p4r2_diag1.py` | the two-target comparison that closed blocker 1 |
| `docs/_p4r2_diag2.py` | the 4096-state attribution of blocker 3 |
| `docs/_p4r2_diag3.py` | the `h -> 0` convergence study that calibrates the ED tolerances |
| `docs/P4R2_hashes.txt`, `docs/P4R2_*.log` | hashes and raw logs |

Documentation, **appended, original text preserved** (§12): `docs/P4_stage_report.md` gained a
section 7 recording that two of its conclusions do not survive.  Nothing was overwritten and no
failing test was deleted.

`docs/P4_repro_blocked.py` is **byte-identical to its P3-R state** — deliberately, because §12
preserves previous work and it is the artifact the P4 report cites.  Its conclusion is withdrawn in
the P4 report's new section 7.3 instead of by editing it.

## 2. Mathematics

### 2.1 The lattice measure, and why every P3 exact test was blind to it

F8-C established that the chain's lattice stationary measure is

    pi(C)  ∝  h**(2k(C)) * w(C),      k = k_up + k_dn,

the discretisation of the physical measure `w(C) ds dl`.  The mechanism: `Grid.log_position_density()`
returns the continuum density `-ln beta` where the lattice proposal probability is `1/n_tau = h/beta`,
and `UniformLength.log_pdf` returns `1/(beta - h)` where one lattice length carries
`1/(n_tau - 1) = h/(beta - h)`.  Each recorded insertion `log_q_forward` is therefore the true
lattice probability divided by `h**2`; the recorded removal `log_q_forward = -ln k` (and the
insertion's reverse `-ln(k+1)`) is already a probability.

At `beta = n_tau` (`h = 1`) the two conventions coincide numerically (`1/beta = 1/n_tau` and
`1/(beta - h) = 1/(n_tau - 1)`), so `h**(2k) = 1` and `pi ∝ w` is the *same* distribution as
`pi ∝ h**(2k) w`.  **Every P3 exact test runs at `beta = n_tau = 6`.**  That is why the conflation
survived the whole of P3 — and why it was able to produce a false BLOCKED verdict in P4, where the
reproducer sat at `h = 5/6`.

The implementation is **correct**: the continuum formulation and the lattice one are the same
statement, and the acceptance ratio `R_ins = (w'/w) * beta / ((k+1) p_l(l))` is right in both.  What
was missing was a test that could tell them apart.

### 2.2 `M_loc^2` without cancellation (the real defect)

`M_loc^2 = <(n_up - n_dn)^2>` is the time with *exactly one* spin occupied, divided by `beta`.  The
form `n_up + n_dn - 2 D_occ` is a difference of `O(1)` terms and loses everything below their
round-off floor — AGENTS.md records it returning exactly `0.0` where the true value is `8.5e-18`.
`docs/P4_stage_report.md` section 2 already *claimed* the single-occupancy route; the implementation
used the differencing form.  P4-R2 makes the claim true:

    l_single = int_0^beta dtau [ n_up(tau) XOR n_dn(tau) ]

computed by cutting the circle at every kink of either spin and summing `hi - lo` over the
sub-intervals where the two occupation indicators differ.  The summands are non-negative interval
lengths, so there is no subtraction of near-equal quantities — the route is cancellation-free by
construction, not merely better conditioned.  Sterbenz's lemma guarantees `hi - lo` is exact in
IEEE-754 whenever the two endpoints are within a factor of two.

### 2.3 The finite-bath ED comparison is apples-to-apples

Two identities had to be checked before the ED benchmark could mean anything:

* `EDResult.local_moment_squared()` returns `< (n_up - n_dn)^2 >`.  Decomposing by occupancy —
  both empty contributes 0, exactly one contributes 1, both occupied contributes 0 —
  gives `< (n_up - n_dn)^2 > = l_single / beta`, which is what the chain records. Same quantity.
* `(l_up - l_dn)^2 / (4 beta) = int_0^beta dtau C_zz(tau)`, which is what `EDResult.chi_loc()`
  computes.  With `f = n_up - n_dn` and `F = int_0^beta f = l_up - l_dn`:
  `int dtau C_zz = (1/4beta) int dtau int dt f(t+tau) f(t) = F^2/(4 beta)`, because the inner
  `tau` integral of `f(t+tau)` over the whole circle is `F` for *every* `t`.  This is an identity,
  and on a lattice every kink sits on a multiple of `h`, so the trapezoid `h sum_m` reproduces it
  exactly — which is what `test_czz_integral_equals_the_segment_chi_loc_per_configuration` asserts
  per configuration at `rtol = 1e-13`.

Without those two checks the ED agreement would have been a coincidence of similar magnitudes
rather than a validation.

### 2.4 The `h -> 0` extrapolation

Both sides are `O(h)` approximations — the chain of the continuum measure, the lattice kernel of
`Delta(tau)`.  The comparison is therefore taken to `h -> 0` by a two-point linear fit
`O(h) = a + b h` through the two finest lattices, `a = O(h_f) + (O(h_f) - O(h_c)) * h_f/(h_c - h_f)`,
with `sigma_a = hypot(sigma_f, (h_f/(h_c - h_f)) * hypot(sigma_f, sigma_c))`.  The probe's original
formula understated the coarse-point weight; the corrected form is used here, and it is why the
`D_occ` pull at `U = 2` reads `+1.71` rather than the probe's `+2.12`.

## 3. The three blockers

### 3.1 Blocker 1 — "the sampler does not sample its own weight": **closed, the diagnosis was wrong**

`docs/_p4r2_diag1.py` runs the reproducer's own model and seeds and compares one pooled chain
against both candidate targets:

| observable | chain (4 seeds, 160 000 measurements) | `pi = w` | pull | `pi = h^(2k) w` | pull |
|---|---|---|---|---|---|
| `n_up` | 5.00409375e-01 ± 1.607e-03 | 5.00000000e-01 | +0.25 | 5.00000000e-01 | +0.25 |
| `D_occ` | 4.30291667e-02 ± 4.028e-04 | 5.74844536e-02 | **−35.88** | 4.31361831e-02 | **−0.27** |
| `M_loc^2` | 9.14012500e-01 ± 8.767e-04 | 8.85031093e-01 | **+33.06** | 9.13727634e-01 | **+0.32** |
| `<k>` | 4.90300000e-01 ± 6.014e-03 | 7.13004445e-01 | **−37.03** | 4.94725168e-01 | **−0.74** |

worst |pull| against `pi ∝ w`: **37.03**; against `pi ∝ h^(2k) w`: **0.74**.

`n_up` agreeing under both is not evidence — `n_up = 1/2` holds at this particle–hole symmetric
point whichever target is used.  The defect was in the reproducer's *reference*.

### 3.2 Blocker 2 — `M_loc^2` and the `C_zz` endpoint: **real, fixed**

See section 2.2.  Validation of the new route:

* **Exact where the old one cancels.**  Against a `Fraction`-exact reference on the *stored*
  endpoints at `beta = 1`, `delta = 1e-13`: the direct route has error exactly `0.0` at every
  `delta`; the differencing form has relative error `5.55e-04`.
* **Independent brute force.**  400 random multi-segment configurations against a dense-grid
  occupation scan: max `|direct − brute| = 9.496e-06`, against the grid's own `O(1/n)` floor of
  about `5.0e-06`; 0 negative values.
* **Atomic limit** (`Gamma = 0`): pull **+0.54** against `atomic_exact.local_moment_squared`
  (0.99345000 ± 0.00026297 vs 0.99330715).
* **Finite-bath ED**: sections 3.4 below.

### 3.3 Blocker 3 — the 5.1 % vs 100 % complement acceptance: **attributed, no discrepancy remains**

`docs/_p4r2_diag2.py` enumerates all 4096 configurations at the P3-R ergodicity parameters and
computes the two complements by mask index:

* **The both-spin complement is 100 % because it is a symmetry, not a coincidence.**  At
  `eps_d = −1 = −U/2` the parameter point is particle–hole symmetric and the both-spin complement
  *is* the p-h transformation.  Measured `max |w(C_bar) − w(C)| / w(C) = 1.056e-14` over all 4096
  configurations, so its Metropolis acceptance is exactly 1 — a theorem, and the same at every
  temperature.
* **The single-spin complement is 5.1 % because it is *not* a symmetry.**  Its exact Metropolis
  rate under the sampler's own measure is `0.055581`.  The chain's per-configuration estimate is
  `0.053969 ± 0.001700`, pull **−0.95** (`tau_int` 1.65, `N_eff` 12092), and the move's own counter
  on that run reads `740/13326 = 0.055531`.  `<ln(w'/w)> = −4.137` against the atomic leading term
  `−U beta/2 = −5.000`; only 2.91 % of configurations have `w' >= w`.  The `0.0510` in
  `docs/P3R_stage_report.md` section 4.1 is a fluctuation of this same rate, not a second
  phenomenon.

No code change is implied by either.

### 3.4 The fourth validation axis, and the ED benchmark

Spec section 7 names four axes.  All four now run:

| axis | evidence | result |
|---|---|---|
| atomic limit (`Gamma = 0`) | `test_local_moment_matches_the_atomic_closed_form_without_hybridisation` | pull **+0.54** |
| particle–hole symmetry | `docs/_p4r2_diag2.py`, all 4096 states | max rel. dev. **1.056e-14** |
| noninteracting limit (`U = 0`) | `test_p4_finite_bath_ed.py[noninteracting-U0]` | pulls −0.15, −0.51, **+1.50** vs closed forms |
| finite-bath ED (`U > 0`) | `test_p4_finite_bath_ed.py[interacting-U2]` | worst pull **+1.71** |

The `U = 0` leg is checked against the *analytic* noninteracting closed forms as well as the oracle:
at `eps_d = 0` the impurity is a free resonant level at half filling, so `n_up = 1/2`,
`D_occ = n_up n_dn = 1/4` and `< (n_up - n_dn)^2 > = 2n(1-n) = 1/2` exactly for any bath.  The
oracle reproduces them to better than `1e-9` and the chain's finest lattice to within 1.5 sigma.

**A flaw this exposed in my own first version of the test, recorded rather than hidden.**  The
convergence assertion (the gap to the oracle shrinks with `h`) failed at `U = 0` — and it was the
*assertion* that was wrong there, not the data.  At `U = 0` the measured `D_occ` gaps are `1.57e-3`
and `8.56e-4` against a per-point error of `1.7e-3`: the "gap" is *below the noise floor*, so a
ratio of two such numbers is unconstrained (measured `1.8 ± 3.6`) and demanding a factor of 3 is
demanding something the data cannot show.  The fix was not to loosen the threshold but to assert,
only where it has power, the statement the data supports: at `U = 2` the gaps are
`2.46e-2 → 8.78e-3 → 1.52e-3` (16× shrink overall) and the assertion is kept unchanged; at `U = 0`
the validation is against the closed forms instead, and the skip reason is printed by `-rs`.

`U = 2`, `h -> 0` extrapolation against the oracle:

| observable | ED oracle | extrapolated | pull |
|---|---|---|---|
| `n_up` | 0.5000000000 | 0.50040365 ± 5.3e-03 | +0.08 |
| `D_occ` | 0.1379566820 | 0.14369792 ± 3.4e-03 | +1.71 |
| `M_loc^2` | 0.7240866360 | 0.71753125 ± 7.1e-03 | −0.93 |
| `chi_loc` | 0.5670284105 | 0.56814738 ± 1.9e-02 | +0.06 |

### 3.5 An inconsistency found on the way, in test-support code only

Building the `h != 1` transition matrix exposed that `InsertRemoveMove.transitions()` returns
**proposal densities** in its `log_q_forward` for insertions but a **lattice probability** in its
`invalid` mass (built from the cell count `n_tau (n_tau - 1)`).  At `h = 1` the two coincide; at
`h = 0.75` the column sums of the enumerated matrix are off by `0.389`.

This affects **only the test-support enumeration** — the production `step()` uses `log_q_forward`
*ratios*, in which the branch factor cancels, and the production chain is correct (section 2.1).
But it is the same blind spot as section 2.1 seen from the other side, and it is recorded here
because it is why Test D2 could not have caught the convention question even in principle.

## 4. The new regression test: `tests/test_lattice_measure_convention.py`

Exact, deterministic, no Monte Carlo: the transition matrices of M1, M2, M3 and their sweep
composition are enumerated on the closed 256-state single-spin space at `h = 6/8 = 0.75`.

| quantity | measured |
|---|---|
| `max abs(p @ pi_h2k - pi_h2k)`, M1 | 6.5e-19 … 1.1e-16 |
| `max abs(p @ pi_w - pi_w)`, M1 | 5.51e-04 (empty partner), 5.15e-02 (full partner) |
| same, the composed sweep | 1.04e-17 … 2.22e-16 vs 5.51e-04 … 5.14e-02 |
| `pi_h2k / pi_w` proportional to `h**(2k)` | max deviation 1e-12 |

The test asserts (i) stationarity against `h**(2k) w`, (ii) **non**-stationarity against `w` by more
than `1e-5`, and (iii) the proportionality.  Assertion (ii) is what makes it non-vacuous: it is the
one that fails if someone "fixes" the chain to target `w`.

Two things it established that were not obvious:

* **M1 is the only move that can discriminate the two targets.**  M2 is block-diagonal in `k`, and
  M3 *also* preserves `k` — on a ring the number of runs of ones equals the number of runs of
  zeros, so the complement has the same `k` and the same cell volume.  Both are stationary against
  either candidate.  Asserting discrimination on them would have been asserting something false,
  and my first version did exactly that and failed.
* At `h = 1` assertion (ii) reads `0.0`, which is asserted as its own test
  (`test_the_two_candidates_are_identical_at_h_equal_one`) so that the blindness of P3 is a
  recorded, checkable fact rather than a claim in a docstring.

## 5. Tests executed

| command | result |
|---|---|
| `pytest tests/test_lattice_measure_convention.py` | **5 passed** in 35.06 s |
| `pytest tests/test_p4_finite_bath_ed.py` | **6 passed, 2 skipped** in 439.00 s (7:18), exit 0 |
| `pytest tests/test_lattice_measure_convention.py tests/test_p4_observables.py` | **20 passed** in 150.20 s |
| `pytest tests/ -o addopts="" -q -p no:cacheprovider -rs` (pre-P4R2-files) | **328 passed, 1 skipped** in 1411.14 s, exit 0 |
| `pytest tests/ -o addopts="" -q -p no:cacheprovider -rs` (final) | **339 passed, 3 skipped** in 2019.03 s (33:39), **exit 0** |

The 328-passed run predates the two new files, so it is reported separately rather than as this
stage's gate.  The final run is the gate: `326 + 2 + 5 + 6 = 339` passed
(baseline `/ +2` in `test_p4_observables.py` `+5` convention `+6` ED) and `1 + 2 = 3` skipped.  The
two added skips are the explicit parametrisation guards described in section 3.4, both printing
their reasons under `-rs`; no test was disabled and no failing test was removed.

**A process error, recorded.**  The `U = 0` run was first attempted while the previous ED run was
still in flight; the two processes shared one log file and interleaved.  The corrupted log is
preserved as `docs/P4R2_ed_benchmark_collided.log` rather than deleted, and the ED benchmark was
re-run serially, alone, to `docs/P4R2_ed_benchmark.log`.  The numbers in section 3.4 are from the
clean run.  This also momentarily exceeded the authorisation's two-worker limit, which is the actual
error; the lesson is that the worker limit has to be enforced against the task list, not remembered.

## 6. Test-integrity statement

* No benchmark was modified to match the implementation.  The one test whose tolerance changed
  (`test_local_moment_is_measured_from_the_segments_not_reconstructed`, `atol` `0.0` → `4 * eps`)
  changed because the quantity under test changed route; the lost strictness was replaced by a
  *stronger* test (`test_single_occupancy_route_is_exact_where_the_differencing_form_cancels`,
  which asserts the direct route is bit-exact where the old one loses `5.55e-04`).
* No failing test was deleted.  `docs/P4_repro_blocked.py` was not edited.
* No tolerance was weakened without an independent numerical error analysis: every threshold in the
  two new files is quoted against a measurement, and the sources are in the file docstrings.
* `<sign>` is checked in every chain; no negative weight was ever discarded, and none occurred.

## 7. Known limitations

1. The ED benchmark runs 16 chains in about 7.5 minutes and the convention test 35 s; the suite is
   now roughly 31 minutes.  That is a real cost, accepted because both are mandatory.
2. `chi_loc` at `U = 0` has no closed form used here (the bath breaks `S_z` conservation), so it is
   validated against the oracle and the extrapolation only.
3. The `U = 0` ladder is two-point, so the noninteracting case has no *internal* consistency check
   of the extrapolation; its strength is the closed-form comparison instead.
4. No fast determinant update.  AGENTS.md forbids Sherman–Morrison until the direct-recomputation
   reference passes every mandatory test, so affordable `beta`, `n_tau` and sweep counts are
   bounded, and P5 must stay coarse.

## 8. Decision

**P4-R2 PASS.**  The three P4 blockers are resolved: two were misdiagnoses closed by measurement,
one was a real defect now fixed and validated on all four axes of section 7.  The convention that
was invisible for the whole of P3 is now pinned by an exact test.

Carried into P5: the measure-convention test exists, so any later change to the proposal densities
that alters the target will fail loudly; and the `M_loc^2` route is cancellation-free, which matters
because `M_loc^2` is one of the P5 crossover map's observables.
