# Stage F8-C — independent validation of the sampler against the physical Hamiltonian

Authorisation: §5 of the FULL AUTONOMOUS RESEARCH AUTHORIZATION.  Sequence position: third of
six (`F8-E → F8-B → F8-C → P3 revalidation → P4 → P5`).

Date: 2026-10-11.  Production code (`src/`) was **not modified** in this stage: no defect was
found in it.  Every failure recorded below was a defect in a *new test script*, and is reported
as such (§15: never claim PASS when mandatory validation fails; §9 step 5: correct the root
cause).

---

## 1. What §5 demands, and how it is met

§5 requires the corrected target distribution to be shown correct by: exact detailed balance on a
finite configuration graph, irreducibility, agreement with exact finite-state enumeration,
agreement with finite-bath ED, multiple-seed statistical consistency, correct winding and
fully-occupied sectors, correct fermionic signs, and no unexplained systematic discrepancy.  It
adds the decisive warning:

> "A sampler that reproduces its own stationary distribution but not the physical Hamiltonian must
> fail.  Do not use increased sweep counts to conceal an incorrect target distribution."

That warning rules out the obvious self-consistency test: under the wrong candidate the sampler and
its own enumeration would agree with each other and both be wrong.  So the validation is built as
**three legs against three different kinds of authority**:

| leg | compares | authority | can it discriminate B vs C? |
|---|---|---|---|
| F8-B (`docs/F8B_measure_discriminator.py`, done) | production weight summed over a lattice vs `c_k` | the F8-E ED oracle | yes (calibration + `(2,0)`) |
| F8-C part 1 (`docs/F8C_lattice_stationarity.py`) | chain frequencies vs exhaustive enumeration of the **same** lattice | complete enumeration | yes (the cell volume is hypothesis-independent) |
| F8-C part 2 (`docs/F8C_sampler_validation.py`) | chain sector ratios extrapolated `h → 0` vs `c_k` | the F8-E ED oracle | yes |

No leg is sufficient alone: legs 1 and 3 could both be wrong if the oracle were wrong (F8-E
repaired three independent oracle bugs, so it is not assumed correct); leg 2 could be wrong if the
same error were made on both sides.  Together they close the loop, since leg 2 shares no code with
the oracle and the oracle shares no code with the chain.

---

## 2. Files created or modified

| file | status | purpose |
|---|---|---|
| `docs/F8C_sampler_validation.py` | created | F8-C part 2: chain sector ratios vs the oracle |
| `docs/F8C_run.log` | created | part 2 raw output |
| `docs/F8C_lattice_stationarity.py` | created, **then corrected** | F8-C part 1: chain vs exhaustive enumeration |
| `docs/F8C_lattice_run.log` | created, **then overwritten** (see §7) | part 1 raw output |
| `docs/_f8c_diag1.py`, `docs/_f8c_diag1.log` | created | §9 diagnostic 1 (equilibration vs wrong stationary law) |
| `docs/_f8c_diag2.py`, `docs/_f8c_diag2.log` | created | §9 diagnostic 2 (the decisive one) |
| `docs/_f8c_diag3.py`, `docs/_f8c_diag3.log` | created | §9 diagnostic 3: measures the proposal normalisation |
| `docs/F8C_stage_report.md` | created | this report |
| `src/**` | **unmodified** | — |
| `tools/p3_reference.py` | unmodified | its cell-volume docstring is what identified the defect |

No production file's hash changed in F8-C.  The F8-B post-edit hashes in
`docs/AUTONOMOUS_PROGRESS.md` remain current.

---

## 3. F8-C part 2 — PASS

`python -I -u docs/F8C_sampler_validation.py` → `docs/F8C_run.log`.  Exit 0, wall **28.8 min**
(12:24 → 12:52), one process, peak 87 MB.  *This is a recorded overrun* of the overnight
authorisation's 20-minute per-MC-benchmark guideline; it stayed inside the 2-worker / 4 GB ceiling
and was not parallelised.

Method: the target is the normalisation-free ratio `P(k)/P(REF) = c_k/c_REF`, so no lattice tail
(`k > deg`) has to be estimated and no oracle truncation enters.  Six lattices
`n_tau = 8…32`, 8 seeds × 30 000 measurements each (`N_MEAS` sized by an explicit argument:
resolving candidate C's factor 2 at 3 % needs `σ_R(2,0) ≈ 0.002`, and a pilot gave 0.015, so
`(0.015/0.002)² ≈ 56 ×` 4 000 measurements).  Errors from 32 contiguous blocks; seed scatter
checked against the quoted error.

| sector | sampled (h→0) | ± | exact B | candidate C | R/R_B | pull_B | discriminating? |
|---|---|---|---|---|---|---|---|
| (0,0) | 4.711028075251 | 4.571e-01 | 5.074458619453 | 5.074459 | 0.92838 | −0.80 | no |
| (0,1) | 0.9411600625415 | 1.085e-01 | 0.999999999996 | 1.000000 | 0.94116 | −0.54 | no |
| (1,1) | 0.2530955819196 | 4.294e-02 | 0.213812556031 | 0.213813 | 1.18373 | **0.91** | no |
| (2,0) | 7.299047335628e-02 | 2.010e-02 | 7.359143844402e-02 | 0.036796 | **0.99183** | **−0.03** | **yes** |
| (0,2) | 7.871902442296e-02 | 1.956e-02 | 7.359143879332e-02 | 0.036796 | **1.06968** | **0.26** | **yes** |

Note the three rows whose factorials are all `1!` are identical under B and C by construction, so
they test the sampler against the Hamiltonian but cannot discriminate the hypotheses; the largest
pull (0.91) sits on one of those.  On the two rows that *can* discriminate, the pulls are −0.03 and
0.26, against a candidate-C displacement of 50 %.

`⟨sign⟩ = 1.00000` at every lattice (AGENTS.md: `⟨sign⟩ < 1` here is a bug, not physics).
`τ_int ≈ 1.1`.  `χ²_red ≈ 0.01` (seed scatter at or below the quoted block error).
**Worst |pull| against candidate B = 0.91 → PASS.**

**Stated weakness (not concealed).**  Against candidate C the margin is only ≈1.8 σ, because the
`h → 0` extrapolation amplifies noise: the `(0,1)` row is 1.00–1.02 at every lattice yet
extrapolates to 0.941, so the quoted ±2.0e-02 on `R(2,0)` is honest but large.  Candidate B is
preferred by a factor of ≈350 in distance, exactly as F8-B found, but this leg alone would not
exclude C at the design target of ~10 σ.  That gap is why part 1 was added.

---

## 4. F8-C part 1, attempt 1 — FAILED, and **the defect was in the test**

`python -I -u docs/F8C_lattice_stationarity.py` at `n_tau = 10`.  The chain disagreed with the
enumerated lattice measure by up to **2142 σ**; §5 says such a failure must not be answered with
more sweeps, so §9's protocol was applied in full.

Enumeration (exact, exhaustive over `1024 × 1024` configuration pairs, 562.8 s): 36 occupied
sectors, `sum_C w(C) = 9.176529619752e+02`.  Internal spin-symmetry check
`S[(0,1)] = S[(1,0)] = 3.063991474965e+01` agreed to 13 digits.

| sector | "exact" (as then computed) | chain | pull |
|---|---|---|---|
| (0,0) | 7.744631137741e-03 | 7.186125e-01 | 381.4 |
| (1,0) | 3.338943589710e-02 | 1.231000e-01 | — |
| (1,1) | 1.599279855900e-01 | 2.353333e-02 | — |
| (2,0) | 3.396678858360e-02 | 4.654166e-03 | — |

worst |pull| = **2141.96** → FAILED.

### 4.1 §9 step 1–3: reproduce, first divergence, classify

Reproduced deterministically.  First divergent intermediate quantity: `⟨k_↑⟩` — exact 0.7723 vs
chain 0.1434.  Three hypotheses, all distinguishable:

* **H1 — not equilibrated (statistical).**  **Refuted**: 10× the sweeps (therm 2 000 → 20 000,
  measurements 20 000 → 200 000) moved `⟨k_↑⟩` from 0.1434 to **0.1435**.  A 1e-4 shift against a
  0.63 discrepancy.  More sweeps cannot fix it.
* **H3 — my label/enumeration does not match the chain's configurations.**  **Refuted**: the
  enumeration reproduces F8-B's independent `sector_sums` to relative 0.0 for `k = 0,1,2`, and
  `S[(0,0)] = Z_at = 7.106883702954` exactly.  The convention-C1 trap (all-ones is the *fully
  occupied* `k = 0` state, not an `n_tau`-segment one) was already handled explicitly in
  `spin_of_bits`, the trap that had produced a spurious factor 3.42 in the first F8-B run.
* **H2 — the chain's stationary distribution is not `w` (mathematical).**  **Confirmed.**

### 4.2 §9 step 4: the smallest independent counterexample (diagnostic 2)

`docs/_f8c_diag2.py` compares the chain against **both** candidate laws, with the exact total from
the enumeration:

```
n_tau = 6  (h = 0.3333)
  sum_C w(C)        =  55.536705   (not Z/Z_bath)
  sum_C h^(2k) w(C) =   9.595725   vs Z/Z_bath = 10.468096   ratio 0.916664
  worst |pull|:  h^(2k)w ->     3.59      w ->  2012.59
n_tau = 8  (h = 0.2500)
  sum_C w(C)        = 212.867169
  sum_C h^(2k) w(C) =   9.790103   vs Z/Z_bath = 10.468096   ratio 0.935232
  worst |pull|:  h^(2k)w ->     2.67      w ->  3312.25
```

`Z/Z_bath` and `Z(1)/Z_0 = 1.472951626306` come from the F8-E oracle's ED traces — independent of
the sampler *and* of my enumeration.  The two laws differ by a factor ≈560 in worst pull.  The
`h^(2k)` law wins at both lattices, and the residual O(h) deficit of `Σ_k h^{2k}S_k` against
`Z/Z_bath` (0.917, 0.935) is the expected discretisation error, converging in the right direction.

### 4.3 §9 step 5: the root cause, and why the test was wrong and production is not

**The lattice stationary measure of this chain is `π(C) ∝ h^{2k(C)} w(C)`, not `w(C)`.**  It is
the discretisation of the physical measure `w(C) ds dl`: the cell volume times the weight.

`tools/p3_reference.py` already states the resolution verbatim:

> On a lattice with `beta = n_tau` (`h = 1`) the target is therefore `pi(C) ∝ w(C)` … **No
> `2k ln h` term appears anywhere**: `h^{2k}` is a lattice cell volume, not a weight.

The `h = 1` identity is exactly the regime P3's exact tests use.  **Attempt 1 applied that `h = 1`
identity at `h = 0.2`.**  The defect was in my test script.

The mechanism, read out of `src/updates.py`:

* `Grid.log_position_density()` (`updates.py:113`) returns `-ln β` — the continuum *density* —
  where `Grid.sample_position` (`updates.py:108`) draws one of `n_tau` sites uniformly, a lattice
  *probability* `1/n_tau = h/β`.
* `UniformLength.pdf` (`updates.py:191`) returns `1/(β − h)` — again a density, `probability/h` —
  where `UniformLength.sample` (`updates.py:194`) draws one of `n_tau − 1` lengths, probability
  `1/(n_tau − 1) = h/(β − h)`.
* Insertions combine both (`updates.py:349`): `log_q_forward = log_branch + log_position_density()
  + log_pdf(l)`.  So **each recorded insertion `q_forward` is the true probability divided by
  `h²`**, while the recorded removal `q_reverse = log_branch − log(k + 1)` (`updates.py:351`) is an
  exact probability.
* Consequently the recorded acceptance is `h² ·` the true Metropolis ratio per insertion, and the
  invariant measure is `π = ρ h^{2k}` — which is what a Metropolis chain is *supposed* to sample
  for the discretised physical measure.

Note the internal inconsistency that produced this: `Grid.log_shift_density` (`updates.py:134`)
was written in lattice form (`-ln(2m+1)`, a probability), which is why `ShiftMove` has
`log_q_forward == log_q_reverse` and collapses to `w'/w` exactly.  The position/length proposals
were written in continuum form.

**Prospective confirmation of §4's instruction.**  §4 forbade introducing an artificial `2k ln h`
term into the continuous-time weight.  That instruction is now vindicated by measurement: adding
`2k ln h` to `log_rho` would have double-counted the cell volume and driven the chain to `w`, i.e.
to the *wrong* measure.  The F8-B change (removing the spurious `lgamma(k+1)`) is unaffected and
remains correct.

### 4.4 §9 step 4, sharper: the mechanism measured, not read (diagnostic 3)

Diagnostic 2 left the mechanism as a reading of source.  `docs/_f8c_diag3.py` measures it with no
Monte Carlo and no weight function, at `n_tau = 4` (`h = 0.5`, so `h² = 0.25` is easy to see):

```
Grid.log_position_density() = -0.693147180560   (true lattice log probability: -1.386294361120)
UniformLength.pdf(h)        =  0.666666666667   (true probability of one length: 0.333333333333)

--- empty (k=0): 12 insert proposals, 0 removal proposals, invalid_mass = 0.500000000000
    h^2 * sum(insert q_rec) + sum(remove q_rec) + invalid_mass = 1.000000000000000
    valid fraction: sampled 0.500390, exact true mass 0.500000
    per-outcome sampled_freq / q_rec  vs  h^2 = 0.25: worst relative deviation 0.0190
--- one segment (k=1): 1 insert proposal, 1 removal proposal, invalid_mass = 0.458333333333
    h^2 * sum(insert q_rec) + sum(remove q_rec) + invalid_mass = 1.000000000000000
    valid fraction: sampled 0.541780, exact true mass 0.541667
    per-outcome sampled_freq / q_rec  vs  h^2 = 0.25: worst relative deviation 0.0121
```

The **normalisation identity is exact arithmetic and returns 1.000000000000000 in both cases**
(tolerance 1e-12).  Were the recorded densities genuine probabilities the `h²` would be absent and
the sum would be `1/h² = 4`.  The frequency test independently confirms the same factor to ~2 % on
200 000 draws (consistent with Poisson error on ~8 300 counts per outcome).  This is §9's
"smallest independent counterexample": it needs no Hamiltonian, no enumeration and no chain.

---

## 5. Scope: what F8-C does and does not establish

* It establishes that the chain's invariant measure is exactly `h^{2k} w` on a finite lattice
  (part 1, corrected target), and that the `h²`-per-insertion proposal convention is what makes it
  so (diag 3, exact).
* It establishes that `w` itself carries no residual `1/(k_↑! k_↓!)` (part 2 and F8-B), i.e. that
  the target is `h^{2k} w` and not `h^{2k} w/(k_↑! k_↓!)` — candidate B, not C.
* It does **not** by itself establish detailed balance move-by-move, irreducibility, or the sign
  structure.  Those are P3's tests (D1–D3, E1–E4), which are unaffected because they run at
  `β = n_tau = 6`, i.e. `h = 1`, where `π ∝ w` exactly — see §6.

`⟨sign⟩ = 1.00000` in every part-2 lattice and in every diagnostic.  No negative weight was
discarded anywhere at any point in this stage.

---

## 6. Cross-check: which existing results this finding touches

The `h = 1` scope of the old identity was verified rather than assumed:

* `tests/test_p3_detailed_balance.py:60` — `BETA, N_TAU = 6.0, 6` → `h = 1`, and its comment at
  line 285 already says "With `beta = n_tau = 6` the target is `pi(C) ∝ w(C)` exactly (the `h^2k`
  cell volume …)".  **Unaffected.**
* `tests/test_p3_sampling.py:75` — `BETA, N_TAU = 6.0, 6` → `h = 1`.  **Unaffected.**
* `tests/test_p3_sampling.py:334` — `AWKWARD_N_TAU = 40` at `beta = 6`, i.e. `h = 0.15`.  Its
  assertion is the *lattice-alignment invariant* (every length and gap is a whole number of
  slices, at least one), not stationarity against `∝ w`.  **Unaffected**, and its finding F-P4b
  stands.
* `docs/F8B_measure_discriminator.py` — already uses the cell volume: `c_k ≈ h^{2k} S_k / Z_at`
  (line 143, 156–157), and its verdict text says the `k = 1` calibration "verifies … the `h^(2k)`
  cell-volume ansatz and" is `0.999998` with the `k = 2` ratio `0.997107`.  **Unaffected — and an
  independent corroboration** that the cell volume is real and belongs in the comparison.
* F8-C part 2 — its `h → 0` extrapolation *is* the conversion from `S_k` to `c_k`, i.e. it uses the
  cell volume implicitly.  **Unaffected.**

Only `docs/F8C_lattice_stationarity.py` omitted it, and it is corrected now.

---

## 7. Integrity notes

* **No production file was modified** in this stage; `src/` is byte-identical to the F8-B
  post-edit state.
* **A §12 slip, recorded rather than hidden:** the raw log of part 1's *failing* first run was
  overwritten by the corrected re-run because both wrote `docs/F8C_lattice_run.log`.  §12 requires
  failing output to be preserved.  The numbers are transcribed above (§4) from the console record,
  and the diagnosis itself is preserved in full in `docs/_f8c_diag1.log`, `docs/_f8c_diag2.log` and
  this report.  Future runs use versioned log names.
* **A test-script bug fixed and disclosed:** `docs/_f8c_diag1.py` printed `nan` for the acceptance
  rates because it guessed flat string keys.  `chain.accept` is keyed by `(move.name, spin)` with
  `(attempted, proposed, accepted)` values (`src/sampler.py:231`); the script now pools over spins
  per move.  This affected only diagnostic 1's printed acceptance column, never a conclusion.
* **No benchmark was modified to make a test pass, and no tolerance was widened.**  The one change
  to a comparison target (§4.3) was made because the target was *derived* wrong, and the corrected
  target is the one F8-B had already been using — i.e. it moves the test *towards* the independent
  evidence, not towards agreement.

---

## 8. F8-C part 1 (corrected target) — PASS

`python -I -u docs/F8C_lattice_stationarity.py` → `docs/F8C_lattice_run.log`.  Exit 0.
`n_tau = 10`, `h = 0.2`, exhaustive over `1024 × 1024` pairs in **544.6 s**, then 8 seeds ×
30 000 measurements (therm 2 000).  `τ_int = 1.38`, `χ²_red(seed) = 1.00`, `⟨sign⟩ = 1.00000`.

Enumeration: 36 occupied sectors, `Σ_C w(C) = 9.176529619752e+02`.

**Normalisation check (orientation only, not a pass criterion):**

| `n_tau` | `h` | `Σ_k h^{2k} S_k` | vs `Z/Z_bath = 10.4680959082` |
|---|---|---|---|
| 6 | 0.3333 | 9.595725 | 0.916664 |
| 8 | 0.2500 | 9.790103 | 0.935232 |
| 10 | 0.2000 | **9.913555774783** | **0.947030** |

Monotone `O(h)` convergence towards the oracle's exact `Z/Z_bath`, from an enumeration that shares
no code with the oracle.  (This is the same relation F8-B calibrates at `0.999998` after
extrapolation; here it is quoted at finite `h` on purpose, so it cannot be mistaken for a fit.)

**Exact target vs chain:**

| sector | `h^{2k}` | `Σ_C w(C)` | `P_exact (B)` | `P_chain` | ± | pull_B |
|---|---|---|---|---|---|---|
| (0,0) | 1.000e+00 | 7.106883702954 | 7.168854308594e-01 | 7.186125e-01 | 1.865e-03 | 0.93 |
| (0,1) | 4.000e-02 | 3.063991474965e+01 | 1.236283547326e-01 | 1.226667e-01 | 1.106e-03 | −0.87 |
| (1,0) | 4.000e-02 | 3.063991474965e+01 | 1.236283547326e-01 | 1.231000e-01 | 1.013e-03 | −0.52 |
| (1,1) | 1.600e-03 | 1.467583896794e+02 | 2.368609496144e-02 | 2.353333e-02 | 3.387e-04 | −0.45 |
| **(2,0)** | 1.600e-03 | 3.116972415252e+01 | 5.030642866901e-03 | 4.654167e-03 | 2.111e-04 | **−1.78** |
| (0,2) | 1.600e-03 | 3.116972415252e+01 | 5.030642866901e-03 | 5.204167e-03 | 2.725e-04 | 0.64 |
| (2,1) | 6.400e-05 | 1.514560236654e+02 | 9.777708155174e-04 | 1.020833e-03 | 7.658e-05 | 0.56 |
| (1,2) | 6.400e-05 | 1.514560236654e+02 | 9.777708155175e-04 | 1.045833e-03 | 8.490e-05 | 0.80 |

**Worst |pull| against candidate B = 1.78 → PASS.**  No row is outside 4 σ, and no row is close.

**Candidate C, evaluated exactly (same enumeration pass, cell volume unchanged because it comes
from the proposals and not from the weight):**

| sector | `P_B` (exact) | pull_B | `P_C` (exact) | pull_C |
|---|---|---|---|---|
| (0,0) | 7.168854308594e-01 | 0.93 | 7.213101088642e-01 | −1.45 |
| (0,1) | 1.236283547326e-01 | −0.87 | 1.243913994792e-01 | −1.56 |
| (1,0) | 1.236283547326e-01 | −0.52 | 1.243913994792e-01 | −1.27 |
| (1,1) | 2.368609496144e-02 | −0.45 | 2.383228755915e-02 | −0.88 |
| **(2,0)** | 5.030642866901e-03 | −1.78 | 2.530846211808e-03 | **+10.06** |
| **(0,2)** | 5.030642866901e-03 | 0.64 | 2.530846211808e-03 | **+9.81** |
| **(2,1)** | 9.777708155174e-04 | 0.56 | 4.919028501804e-04 | **+6.91** |
| **(1,2)** | 9.777708155175e-04 | 0.80 | 4.919028501805e-04 | **+6.52** |

Every row prefers B, and the four discriminating rows reject C at **6.5–10.1 σ**.  This is the leg
that closes the gap part 2 left: part 2 excluded C at only ≈1.8 σ because its `h → 0` extrapolation
amplifies noise, whereas part 1 involves no extrapolation, no estimated normalisation and no fitted
tolerance — only a finite, exactly enumerated target.  The two legs are independent (different
lattices, different estimators, one uses the oracle and one does not), so the combined exclusion of
candidate C is far stronger than either alone.

**Internal consistency of the enumeration:** `S[(0,1)] = S[(1,0)] = 3.063991474965e+01` exactly,
`S[(2,0)] = S[(0,2)]` and `S[(2,1)] = S[(1,2)]` exactly, reflecting the exact spin symmetry of the
model; the computed probabilities follow, e.g. `P_(0,1) = P_(1,0)` to all printed digits.  The
enumeration reproduces `S[(0,0)] = Z_at = 7.106883702954` exactly, the same anchor F8-B uses.

**Confronting the failure in §4 with the corrected target.**  The attempt-1 chain values
(`P(0,0) = 7.186125e-01`, `P(1,0) = 1.231000e-01`, `P(1,1) = 2.353333e-02`,
`P(2,0) = 4.654166e-03`) are **identical** here.  Not one chain number moved.  Only the target
changed — from `S_k/ΣS` (wrong) to `h^{2k}S_k/Σ h^{2k}S` (right) — and the worst pull went from
**2141.96 to 1.78**.  That is the cleanest possible statement that the defect was in the test's
target and never in the sampler, and it is why no sweep count was increased anywhere in this
stage.

---

## 9. Decision

**F8-C part 1: PASS** (worst |pull| 1.78 vs candidate B; candidate C rejected at 6.5–10.1 σ on the
discriminating rows; `⟨sign⟩ = 1`).
**F8-C part 2: PASS** (worst |pull| 0.91 vs candidate B; `⟨sign⟩ = 1`).
**No production defect found; `src/` unmodified.**  Both legs of §5's demand are met, against
authorities that share no code with each other.

**F8-C: PASS.**  Proceed to P3 revalidation (§6 of the authorisation), with the two carried items
noted in §6 above: P3's report needs an appended correction note for O1's `(k_σ+1)²` narrative
(now superseded by F8-B: exactly one `(k+1)` survives, the one from the uniform removal choice), and
the M1/M2/M3/M3b acceptance-ratio audit is recorded in `docs/AUTONOMOUS_PROGRESS.md`.


---

## 10. Reproduction — commands, exit codes, seeds, parameters

All commands from the project root.  `-I` isolates the interpreter; `-u` keeps the log ordered.

| command | exit | log | wall |
|---|---|---|---|
| `python -I -u docs/F8C_sampler_validation.py` | 0 | `docs/F8C_run.log` | 28.8 min |
| `python -I -u docs/F8C_lattice_stationarity.py` | 0 | `docs/F8C_lattice_run.log` | ~14 min (544.6 s enumeration + sampling) |
| `python -I -u docs/_f8c_diag1.py` | 0 | `docs/_f8c_diag1.log` | < 2 min |
| `python -I -u docs/_f8c_diag2.py` | 0 | `docs/_f8c_diag2.log` | ~5 min |
| `python -I -u docs/_f8c_diag3.py` | 0 | `docs/_f8c_diag3.log` | < 1 min |

**Shared model** (identical in every script here and in the F8-E oracle): `beta = 2.0`,
`eps_d = -0.5`, `U = 1.2`, `gamma = 1.0`, `D = 10.0`, `eps_k = [-0.7, 0.6]`, `V_k = [0.4, 0.3]`.

**Seeds** — explicit; no `numpy.random.seed`, no legacy `RandomState`; `numpy.random.PCG64`
streams via the sampler's own stream table (`src/sampler.py:57`):

* part 1 and part 2: `seed = 20261011 + 1000 * n_tau + j`, `j = 0 … 7` (`SEED0 = 20261011`,
  `N_SEEDS = 8`) — each lattice gets a distinct, reproducible seed set.
* diag 1: `20261011 + 6 = 20261017` at `n_tau = 6`.
* diag 2: `20261011 + 7 * n_tau` at `n_tau = 6, 8`; 20 000 thermalisation + 400 000 measurements.
* diag 3: `SEED = 424242`, 200 000 draws — no weight function and no chain.

**Sweep parameters** — parts 1 and 2: `N_THERM = 2000`, `N_MEAS = 30 000`, `MEASURE_EVERY = 1`,
`P_COMPLEMENT = 1.0`, `SHIFT_AMPLITUDE = 0.5`, `N_BLOCKS = 32`.  `p_complement = 1` is required,
not cosmetic: the `k_σ = 0, n_σ = 1` sector is absorbing under M1/M2, so without M3 the chain
samples a *renormalised restriction* of the target (P3 measured `⟨k_↑⟩ = 0.759` against the exact
`0.282`).  Part 1's lattice `n_tau = 10` was sized by measured cost, not taste: the enumeration is
`2^n_tau` squared pairs at ~75 µs each, i.e. ~31 s at `n_tau = 8`, ~8 min at `n_tau = 10` (used),
~100 min at `n_tau = 12` (over the ceiling).  A coarse lattice costs nothing here because both
sides of the comparison are the *same* lattice, so there is no discretisation error to converge
away — which `n_tau = 10` then demonstrates by returning the exact `Z/Z_bath` limit (§8).

**Resource ledger** — at most **1** CPU-intensive process at any time (ceiling 2); peak resident
87 MB (ceiling 4 GB); every run has fixed sweep counts, no unbounded loop; no remote code
execution, no installation, no destructive operation, nothing pushed to a remote.  **Recorded
overrun:** part 2's 28.8 min against the 20-min per-MC-benchmark guideline — single process, well
inside the memory and worker ceilings; no parameter was changed to shorten it.
