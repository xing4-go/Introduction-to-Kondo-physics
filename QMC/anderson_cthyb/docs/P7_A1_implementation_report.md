# P7-A1 — Continuous-bath, continuous-time CT-HYB: implementation report

**Authorization.** P7-A1 only. No P7-A2 benchmark campaign, no P7-B two-dimensional Pilot, no P7-C
production scan, no unrestricted sweep, no Kondo spectral-function or susceptibility campaign.
**STOP at the P7-A1 decision gate.**

**Verdict of this document.** The implementation is complete and the eight gates are reported
individually in `docs/P7_A1_decision_report.md`. This document covers authorization §2 (preserve
existing evidence), §3 (the kernel), §4 (the configuration representation) and §5 (the proposals),
and discharges §2.6 — the V-numbering reconciliation — in §6 below.

---

## 1. Files created and modified

### 1.1 Created

| File | Authorization section | Role |
|---|---|---|
| `src/continuum.py` | §2.4, §3, §4 | the **versioned module**: `ModelSpec`, `assemble`, `record_manifest`, `sector_key`, `configuration_key`, `default_tau_prop` |
| `tests/test_p7a1_kernel.py` | §6 V1, V2 | kernel accuracy; antiperiodicity and endpoint conventions — **123 tests** |
| `tests/test_p7a1_proposals.py` | §6 V3, V4 | proposal normalisation; forward/reverse consistency — 16 tests |
| `tests/test_p7a1_balance.py` | §6 V5 | detailed balance — 21 tests |
| `tests/test_p7a1_geometry.py` | §6 V6, V7 | reversibility; segment-overlap identities — 12 tests |
| `tests/test_p7a1_limits.py` | §6 V8, V9 | spin and particle–hole symmetry, `U = 0`, atomic limit — 21 tests |
| `tests/test_p7a1_regression.py` | §6 V10 | regression isolation from the accepted solver — 6 tests |
| `tools/p7a1_kernel_validation.py` | §3, §10 G1 | the G1 gate tool; writes `results/p7a1_kernel_validation.json` |
| `tools/p7a1_balance.py` | §5, §10 G3/G4 | the G3/G4/G5 gate tool; writes `results/p7a1_detailed_balance.json` |
| `tools/p7a1_smoke.py` | §7 | the smoke test; writes `results/p7a1_smoke.json` + `results/p7a1_smoke_chains.npz` |
| `tools/p7a1_regression.py` | §9 | the recorded regression log; writes `results/p7a1_regression_tests.txt` |
| `tools/p7a1_checkpoint.py` | §2.1–§2.3, §10 G8 | prior verification, accepted-solver certification, the stage checkpoint |
| `config/p7a1_smoke.json` | §7 | the smoke test's reproducible configuration, **frozen before the run** |

### 1.2 Modified

**None.** No file that existed before P7-A1 was modified — not under `src/`, not under `tests/`,
not under `tools/`, not under `docs/`.

This is a stronger statement than "no accepted module was modified", and it is deliberate: the two
instruments that would most plausibly have been "fixed" during a continuum port —
`tests/test_lattice_measure_convention.py` (the `h**2` rule) and `tools/p3_reference.py` (the
independent weight reference) — are pinned by hash in `tools/p7a1_checkpoint.py::PRESERVED_UNCHANGED`
and re-verified there. `src/` is pinned in its entirety: every `src/*.py` file the **P7-A0** manifest
recorded is re-hashed and compared, which is a check only a later stage can make (see §5).

### 1.3 The one-file choice, and why it differs from the migration plan

P7-A0's migration plan (document 4 §3) proposed threading the `(bath_type, time_domain)` dispatch
through `phase_scan.py::build_model` / `run_point` / `ScanConfig`. **That plan is not followed, and
the deviation is recorded rather than quietly taken.** The implemented alternative is a separate
module with its own `ModelSpec`/`assemble`.

The reason is gate G6. Editing `phase_scan.py` makes "the finite-bath solver is unchanged" a claim
that must be *checked*, because a shared code path has been edited. Adding a module that the
finite-bath path does not import makes it a claim that holds *by construction* — and
`tests/test_p7a1_regression.py::test_no_accepted_src_module_imports_the_p7_layer` measures the
direction of every import under `src/` with an AST scan, so "the accepted path does not depend on
P7-A1 code" is a fact about the source rather than an assurance.

The cost of the deviation is real and is stated: `phase_scan.py` still knows only the finite-bath
model, so a production continuous-bath scan will need the dispatch added there — or a new driver —
at P7-C. That is deferred work, not discharged work.

The finite-bath branch **is** implemented inside `assemble` (as the `finite_discrete` row), purely
so `tests/test_p7a1_regression.py` can compare the two assemblies bit for bit. The accepted solver is
a **regression reference, never an oracle** (P7-A0 validation plan §0).

---

## 2. The design surface

`src/continuum.py` is 548 lines, of which the module docstring is 125. It contains **no new move, no
new determinant, no new weight and no new estimator** — the authorization asks for a continuous-bath
continuous-time solver, and the P7-A0 audit established that the existing engine already is one once
it is given a continuous kernel and continuous-time coordinates. The three things the module does:

### 2.1 `ModelSpec` — which physical model, validated

`bath_type ∈ {finite_discrete, continuous_flat}` × `time_domain ∈ {lattice, continuous}`, all four
combinations coherent:

| `bath_type` | `time_domain` | Meaning |
|---|---|---|
| `finite_discrete` | `lattice` | the accepted P5/P6 model — **frozen baseline** |
| `finite_discrete` | `continuous` | finite bath, exact segment lengths |
| `continuous_flat` | `lattice` | continuous bath on a grid — **the control** |
| `continuous_flat` | `continuous` | **the P7-A1 target** |

The third row is kept deliberately: row 1 vs row 3 isolates the *bath*, row 3 vs row 4 isolates the
*time domain*. Without it, a difference between row 1 and row 4 could not be attributed to an axis.

### 2.2 `assemble` — one place, **no default and no fallback**

An unrecognised `bath_type` or `time_domain` **raises**. There is no `else` branch and no default;
the migration plan's §4.1 requirement is that an unknown model key is an error rather than a silent
fall-through to the finite-bath path. For `continuous_flat`, `eps_k` and `v_k` are `None` and the
kernel is `Hybridization.tau` (or `TauCache` over it when `cache_nodes` is set) — there is
**no finite-bath orbital discretisation** constructed at any point, which is authorization §3's
explicit prohibition and is asserted rather than asserted-about
(`tests/test_p7a1_proposals.py`, `config/p7a1_smoke.json::no_finite_bath_substitution`).

### 2.3 `record_manifest` — derived, not typed

The record's `kernel` and `bath` fields are computed from the same fields that built the model, so a
manifest cannot describe a model other than the one that ran.

### 2.4 Canonical state keys (§4, `sector_key` / `configuration_key`)

P7-A0 measured that `K(K(C)) != C` bitwise for 392/400 configurations at `2.665e-15`, because
`SpinConfig.__eq__`/`__hash__` are exact while the complement round trip is a float computation. A
bitwise key therefore reports `K ∘ K ≠ id` on a set of measure zero that a cache would eventually
hit. `sector_key` and `configuration_key` quantise at `segments.KINK_TOLERANCE` and are the
replacement. Both halves are asserted: structural identity is universal, and the bitwise failure
count is *reported* rather than asserted to be zero, because it is a property of float arithmetic and
not a defect.

---

## 3. Formulas implemented

Authorization §5 requires, per move: the proposal domain, the normalised forward density, the reverse
density, Jacobian factors, the MH ratio, and detailed balance. All six are derived in
`src/continuum.py`'s docstring and measured in `tools/p7a1_balance.py`. The acceptance is formed in
exactly one place, `updates.log_acceptance`:

```
ln A(C -> C') = min(0, ln rho(C') + ln q(C' -> C) - ln rho(C) - ln q(C -> C')),   rho = w, no 1/k!
```

**M1 (insert/remove) — a density meeting a probability.** The insertion branch proposes a *pair*
`(s, l)` with joint density `q(C→C') = (1/2)(1/β) p_l(l)` with respect to `ds dl`; the removal
branch picks one of the destination's `k+1` segments uniformly, which is a *probability*
`q(C'→C) = (1/2)(1/(k+1))`. The asymmetry is intrinsic to a move that changes the dimension of the
state space, and it is exactly why the acceptance is not `w'/w`:

```
A_ins = min(1, (w'/w) * beta / ((k+1) p_l(l)))
```

**No Jacobian appears.** The map `(C, s, l) → (C', i)` is the identity on `(C, i)` composed with a
shear in `(s, l)`: triangular with unit diagonal blocks, `|det D| = 1`. This is *measured* in
`tests/test_p7a1_proposals.py::test_no_jacobian_is_needed_for_m1_and_m4`, which perturbs `s` and `l`
independently and shows the corresponding output moves with coefficient 1 while the others do not
move. It is stated because it is the place a continuum port usually goes wrong.

**Where the lattice `h^{2k}` went.** On a lattice the target measure carries a cell volume
`h^{2(k_up+k_dn)}` and the insertion proposal carries `h^2` of it. In this code the cell volume
appears in *neither* factor and the two omissions cancel exactly:

```
h^2 * n_tau (n_tau - 1) / (beta (beta - h)) = 1      using  n_tau (beta - h) = beta (n_tau - 1)
```

So `rho = w` is correct in **both** domains. That is not a convenience — it is why the same
`WeightModel` serves both, and it is why `tools/p7a1_balance.py` can assert the *other* convention
(`h**(2k) w`) at `h ≠ 1` and get a `0.0` residual.

**M2 (shift) — the density is symmetric.** In the continuum both sides are the same density
`1/(2A)` on `[-A, A]`, so the acceptance collapses to `min(1, w'/w)` identically.

**M3 / M3b (complement, pair complement) — deterministic involutions.** `q = q' = 1`,
`A = min(1, w'/w)`. The pair complement is not optional: at particle–hole symmetry the single-spin
complement cannot separate the two singly-occupied basins.

**M4 (`split_merge`) — M1 conjugated, not M1 reused as a density.**

```
split(C; s, l) = K(K(C).with_inserted(s, l))
log_q_forward = log(1/2) + log(1/beta) + log p_l(l)      (split)
log_q_reverse = log(1/2) - log(k + 1)
log_q_forward = log(1/2) - log(k)                        (merge)
log_q_reverse = log(1/2) + log(1/beta) + log p_l(g)
```

`rho(K(C)) ≠ rho(C)` — `K` flips the occupation, so both the interaction term and the determinant
change — so M4 must **not** be justified as "M1 acting on the complement with an invariant weight".
What is true, and what makes the conjugation legitimate, is that `K` is an involution with
`|det DK| = 1`, so the *densities* transfer term for term while the *weight* is recomputed on the
destination.

**The fully occupied `k_sigma = 0` sector** (authorization §5 singles this out). Under M1 it is
*absorbing* (no gap to insert into, no kink pair to remove) and under M2 *void* (no kink to shift);
only M3/M3b and M4 move it. Under M4 it is not merely movable but *maximally* so: `K(full) = empty`
and the empty circle is a single gap whose two ends are identified, so the split branch has **full
support** there — admissible `(s, l)` is `{0 ≤ s < β, 0 < l < β}`, total mass exactly `1/2`. This is
the structural reason M4 exists (P6-E2-F: 0 of 4032 proposals from `full`) and it is measured, not
asserted: `tools/p7a1_balance.py` records M4's invalid mass at `full` as exactly `0.5` with
`n_tau(n_tau-1)` valid steps, against M1's exactly `1.0` with zero.

---

## 4. The kernel (`§3`) and the time domain (`§4`)

The kernel is not new code. P7-A0 finding Q2 established that `Hybridization.tau` **is** the
continuous-bath path — it evaluates `Δ(τ) = −(Γ/π)∫_{−D}^{D} e^{−ετ}/(1+e^{−βε}) dε` directly, with
the `(1−e^{−Dτ})/τ` closed form subtracted for conditioning. P7-A1's contribution is the
**independent reference** P7-A0 left implicit, and a graded fast path. Full details, the 17 gate
values and the environment caveat are in `docs/P7_A1_kernel_validation.md`; the headline is
**315 arbitrary-precision points, worst relative error 3.562132e-16**, with the reference itself
shown not to be under-resolved (`G1f2`: two panel counts at 50 dps agree to `0.0`).

Continuous time (§4) is the `time_domain="continuous"` row: segment endpoints are arbitrary floats on
the imaginary-time circle, with a `TruncatedExponential` length proposal
(`tau_prop = TAU_PROP_FRACTION * beta = 0.125 beta`) and no rounding to any grid.
`tests/test_p7a1_geometry.py::test_split_merge_step_is_continuous_time` drives M4 with the production
`step()` and asserts that destinations land **off** the old lattice — a hidden rounding would show up
as a length that is an exact multiple of `beta/n_tau`, and the test fails if *every* destination is
on it. `tests/test_p7a1_kernel.py` covers wrapping, negative arguments, the seam at `β`, and the
endpoint limits.

---

## 5. Tests executed

| Module | Tests | Authorization | Gate |
|---|---|---|---|
| `tests/test_p7a1_kernel.py` | 123 | V1, V2 | G1, G2 |
| `tests/test_p7a1_proposals.py` | 16 | V3, V4 | G3 |
| `tests/test_p7a1_balance.py` | 21 | V5 | G3, G4 |
| `tests/test_p7a1_geometry.py` | 12 | V6, V7 | G4, G5 |
| `tests/test_p7a1_limits.py` | 21 | V8, V9 | — — **1 of 21 FAILS**, see §5.2 |
| `tests/test_p7a1_regression.py` | 6 | V10 | G6 |
| `tests/test_lattice_measure_convention.py` (control, unmodified) | 5 | — | G6 |
| **Total** | **204** | | **203 pass, 1 fails** |

The single recorded log is `results/p7a1_regression_tests.txt`, produced by
`tools/p7a1_regression.py`. The accepted measure instrument is run **in the same process and recorded
in the same log** so that "the accepted instrument still passes" is a line in the log rather than an
assurance. The tool is built to refuse a run with no pytest summary line, because a log with no
summary scans as clean when its result is in fact unknown.

**The recorded result of that run is `1 failed, 203 passed in 1278.67s (0:21:18)`, exit code 1.**
Earlier drafts of this document, and of §9 below, stated that all 204 tests pass. That statement was
**never verified**: the smoke test's precondition subprocess
(`tools/p7a1_smoke.py::PRECONDITION_TESTS`) runs only `kernel`, `proposals`, `geometry` and
`regression`, so `tests/test_p7a1_limits.py` had not been executed when those drafts were written.
The count 204 came from `pytest --collect-only`, which counts tests and runs none. This is recorded
rather than quietly corrected because it is the same failure mode the project's own protocol warns
about: a documented verdict written ahead of the evidence.

### 5.2 The one failing test, and why it is the benchmark and not the implementation

`tests/test_p7a1_limits.py::test_u_zero_continuous_time_chain_matches_the_exact_free_fermion_values`
(authorization §6 **V9b**) fails its first assertion:

```
E   AssertionError: <n> = 0.755910 +- 0.005055 vs exact 0.940440 (36.51 sigma);
    wall 93.4 s, tau_int 6.4
```

**The chain and the reference are not the same Hamiltonian.** The chain is built with
`ModelSpec("continuous_flat", "continuous", β = 10, Γ = 1, D = 10, ε_d = −1, U = 0)` and the test
asserts `a.eps_k is None and a.v_k is None` — a **continuous** flat band. The reference
`_free_fermion_reference(ε_d, β)` diagonalises a **three-level** matrix built from the module
constants `E_K = [−1, 1]`, `V_K = [0.5, 0.5]` — an `N_b = 2` **finite** bath, which is a different
model. Its value `0.940440` is reproduced exactly by that 3×3 resolvent.

The exact occupation of the model the chain actually samples is **0.761884**, and it was obtained
here three independent ways before this text was written:

| Route | Value |
|---|---|
| Matsubara sum with `Δ(iω_n) = (Γ/π)·ln((iω_n+D)/(iω_n−D))`, `N = 400 000` | `0.76188354` |
| the same, `N = 1 600 000` (convergence) | `0.76188449` |
| dense-bath exact diagonalisation, `N_b = 4000` levels | `0.761882` |

The diagnostic was itself checked against two cases with known answers: at the particle–hole
symmetric point `ε_d = 0` it returns `0.5000000000` exactly, and in the `Γ → 0` limit it returns
`0.9999533` against the exact Fermi function `0.9999546`.

So the chain's `0.755910 ± 0.005055` sits **1.18σ** from the exact value of its own model, and
**36.50σ** from the value of a model it was never sampling. **The continuous-time solver is right and
the test's reference is the wrong Hamiltonian.** The same test would also fail its later assertion
`|⟨M_loc²⟩ − m_ref| < 0.15`, which is anchored on the same reference: `m_ref = 0.112` (two-level
bath) against `2n(1−n) = 0.363` (continuum) is a gap of `0.251`.

**No correction is applied in P7-A1.** The failing assertion is reported as recorded. Editing a
benchmark after seeing its result is what AGENTS.md forbids, and the authorization's §0 and §11 stop
the stage at this report; the corrected continuum reference is documented here so that the next
authorized stage can adopt it deliberately, with its own validation, rather than inherit it as a
silent edit.

### 5.3 The recorder's summary detector is broken by stderr ordering

`tools/p7a1_regression.py` writes `out = proc.stdout + proc.stderr` and tests whether a summary word
appears in `out.strip().splitlines()[-1]`. pytest's `faulthandler` prints the benign `gmpy2` import
stack to **stderr** (the import fails with `0xc0000139`, see the environment note in the log), and
because `capture_output=True` collects the two streams separately, concatenating them puts that
stack **after** the summary. The tool therefore recorded

```
# Summary:    *** NO SUMMARY LINE -- RESULT UNKNOWN ***
```

for a run whose body plainly contains `1 failed, 203 passed in 1278.67s (0:21:18)`. The same ordering
is why `results/p7a1_smoke.json`'s `preconditions.summary_line` is `File "<frozen runpy>", line 198
in _run_module_as_main` — a traceback where a summary was expected.

The tool's **exit code was still correct** here (1), and only because a test genuinely failed:
`proc.returncode != 0`. On a green suite the detector alone would return 1 and label a passing run
"RESULT UNKNOWN". The defect is the detector, not the run. It is reported and not patched in this
stage, because re-running the recorder costs another full suite (≈21 min of wall clock, of which
93.4 s is sampler time), and a log regenerated after the fact is weaker evidence than the log that
was written by the run itself.

### 5.1 The V10 backward lock

`tests/test_p7a1_regression.py` carries a **forward** lock: a recorded SHA-256 digest of the accepted
finite-bath chain, with the honest statement that a digest computed after an edit cannot see the edit.
The **backward** half is `tools/p7a1_checkpoint.py::no_accepted_src_module_modified`, which re-hashes
every `src/*.py` entry in the **P7-A0** manifest — cut before any P7-A1 code existed — and reports
changed, missing and new files separately. That is the only backward lock in this repository, and it
exists only because a *later* stage made the comparison. `src/continuum.py` is the single declared
new module; a second new file under `src/` is a violation the checkpoint reports by name.

### 5.2 Three test-side errors found and fixed

Recorded because in each case the *implementation* was exonerated by measurement and the *test* was
wrong, which is the opposite of the failure mode the AGENTS.md rule about benchmarks guards against:

1. `test_sign_convention_of_the_kernel` asserted `Δ(τ) > 0` for `τ > β/2`. It failed for **all 15**
   `(β, D)` parametrisations, e.g. `τ = 3.75 → Δ = −0.2619`. `Δ(τ) < 0` on the whole open window; the
   positive branch exists only in the antiperiodic extension outside it. The test was corrected to
   the measured convention.
2. `test_m4_lattice_target_is_h2k_w_and_not_w` asserted that `log(π_h2k/π_w) − 2k log h` is zero.
   Both vectors are *normalised*, so the residual is a single normalisation constant — asserting it
   is zero asserts something false. The content is that its **spread** is exactly `2 log h` per unit
   `k`; fixed to `ptp(resid) < 1e-12` with guards that `k` takes ≥ 2 values and that `2k log h`
   actually varies.
3. `test_m4_pairwise_detailed_balance` built the equilibrium flow as `pi[:, None] * p`, scaling `p`
   along its **rows**. With `p[dest, src]` column-stochastic in `src` the flow is
   `flow[dest, src] = pi[src] p[dest, src]`; the row-scaled form compares `pi[dest]p[dest,src]`
   against `pi[src]p[src,dest]`, which is a different and generally false statement, and it failed by
   `O(1)` (`0.36` on `empty`). Fixed, with the convention written into the docstring.

Two further test-side bugs are recorded in §5.1 of `docs/P7_A1_kernel_validation.md` (two
ill-conditioned difference quotients) and one in `docs/P7_A1_smoke_test.md`.

---

## 6. §2.6 — the V-numbering reconciliation

**The obligation.** Authorization §6 numbers its validation items V1–V10. The P7-A0 validation plan
(`docs/P7_A0_validation_plan.md` §2) *also* numbers its items V1–V10, with **different contents**.
The two lists are not the same list, and authorization §2.6 requires the conflict to be resolved
mathematically before implementation and recorded. It is resolved as follows, and the resolution was
fixed **before** any P7-A1 test was written.

| Authorization §6 | Subject | P7-A0 plan | Delivered by | Note |
|---|---|---|---|---|
| **V1** | continuous-bath kernel accuracy | plan **V1** | `tests/test_p7a1_kernel.py`, `tools/p7a1_kernel_validation.py` | direct |
| **V2** | fermionic antiperiodicity and endpoint conventions | plan **V1**, items 1–4 | `tests/test_p7a1_kernel.py` | the plan folded these into V1 |
| **V3** | continuous-time proposal normalisation | plan **V2** | `tests/test_p7a1_proposals.py` | direct |
| **V4** | forward/reverse proposal consistency | — | `tests/test_p7a1_proposals.py` | **new**: the plan had no separate item; it treated forward/reverse as part of V2's normalisation |
| **V5** | detailed balance | plan **V3** | `tests/test_p7a1_balance.py`, `tools/p7a1_balance.py` | direct |
| **V6** | complement and `split_merge` reversibility | plan **§3**, "conjugation replacement" row | `tests/test_p7a1_geometry.py` | the plan located this in its §3 replacement-instrument table rather than in a V item |
| **V7** | segment-overlap identities | plan **V4** | `tests/test_p7a1_geometry.py` | the plan's V4 also carried the direct local-moment estimator |
| **V8** | spin and particle–hole symmetry | plan **V5 + V6** | `tests/test_p7a1_limits.py` | the plan had them as two items |
| **V9** | exact `U = 0` and atomic-limit checks | plan **V7 + V8** | `tests/test_p7a1_limits.py` | the plan had them as two items |
| **V10** | regression isolation from the accepted solver | — | `tests/test_p7a1_regression.py` | **new**: the plan had no isolation item |
| — | — | plan **V9**: comparison against an established impurity solver | **none** | **BLOCKED** — see §6.1 |
| — | — | plan **V10**: statistical convergence, independent-chain consistency | **not discharged** — see §6.2 |

### 6.1 Plan V9 has no authorization counterpart, and remains BLOCKED

This is the single most important line in this document. The authorization's §6 V9 is "exact `U = 0`
and atomic-limit checks where applicable" — an *analytical* limit. The plan's V9 is "comparison
against an established impurity solver" — an *independent interacting reference*. They share a
number and nothing else.

The plan's V9 is **BLOCKED**, as P7-A0 recorded and as authorization §6 itself restates:

> The P7-A0 V9 independent interacting continuum reference remains unavailable. Do not claim that
> passing `U = 0` or atomic-limit checks resolves that limitation.

The obstruction is arithmetic, not logistical: dense ED is usable to `N_b ≈ 4–6`, while a converged
continuous-bath reference needs `N_b ~ 20`, i.e. `dim = 2^42`. The four-level ED oracle is explicitly
**excluded** as a benchmark by the validation plan's §0, because it shares a 12 % max / 7.4 % rms
`Δ(τ)` deviation with the sampler.

`tests/test_p7a1_limits.py::test_this_module_does_not_claim_an_interacting_reference` is the
guard: at `U = 2` it asserts that the `U = 0` factorisation **fails** (`worst > 1e-6`). A suite that
only tested `U = 0` would pass on a solver that is wrong for every interacting point, and this test
makes that failure mode visible in the suite itself rather than only in this paragraph.

**Consequence:** every claim P7-A1 makes about `U > 0` is a claim about *internal consistency*
(identities that must hold, sectors that must be visited, chains that must agree), never about
correctness against an external solution. No P7-A1 number is compared to a reference for an
interacting continuum.

### 6.2 Plan V10 is **not** discharged by the smoke test

Plan V10 fixes the unit as the **excursion**, the chain as the replicate, and `m = 32 chains/arm`,
and states that "the number of chains, not their length, is the currency". Authorization §7
authorizes **at least two** independent chains at one point and says in terms that the result is
"not production certification".

Four chains is therefore **an order of magnitude short** of plan V10's exposure, and the smoke test
does not satisfy it. This is recorded here rather than left for a reader to infer: plan V10 remains
open, and it is the natural first item of P7-A2. Reporting it as satisfied would be exactly the
error P6-M named when it found `M1' order` needing 2.42×–4.79× the frozen exposure.
`docs/P7_A1_smoke_test.md` states the same thing about its own chains.

---

## 7. Numerical results and discrepancies

Reported per document; the two headline numbers:

* **Kernel** — 315 points against an arbitrary-precision reference, worst relative error
  **3.562132e-16** (1–4 ulp), with the reference graded first. `G1f2` reference self-check: `0.0`.
* **Proposals** — every enumerated transition matrix stochastic to `< 1e-12`; M4 leaves `h**(2k) w`
  stationary to `< 1e-12` **and** demonstrably not `w` (`> 1e-5`); forward/reverse log densities
  agree **exactly** (`0.0`) over ≥ 300 M1 pairs and ≥ 200 M4 pairs; the complement is an involution
  under the canonical key for all 400 configurations.

**Discrepancies, all attributed:**

| Observation | Attribution | Status |
|---|---|---|
| `K ∘ K ≠ C` bitwise, 392/400 at `2.665e-15` | float arithmetic in the complement round trip | known, P7-A0 finding, carried forward; `configuration_key` is the remedy |
| `mpmath` on the pure-Python backend; `gmpy2` DLL load failure `0xc0000139` | host library, not code | recorded; speed only, libmp is exact at the requested dps |
| The 3.4 s `-p no:cacheprovider` / faulthandler traceback at the top of every log | `pytest` faulthandler dumping the `gmpy2` import failure | benign, left visible rather than suppressed |
| `τ_prop = 1.25` is `0.125 β`, not tuned | chosen a priori | the length proposal's scale is fixed before any acceptance rate was seen |

Against the AGENTS.md hard rules, explicitly:

* **`⟨sign⟩`** — `1.000000` exactly in every smoke chain and in every accepted-path regression chain.
  A value below 1 would have been reported as a bug, not as physics.
* **No sweeps increased after inspecting a result** — the smoke exposure is written into
  `config/p7a1_smoke.json` **before** the run, together with the measurement that sized it.
* **No benchmark modified** — `tools/p3_reference.py` and
  `tests/test_lattice_measure_convention.py` are hash-pinned and unmodified.
* **No Sherman–Morrison** — the determinant path is untouched.
* **Errors** — every statistical error in this stage comes from `observables.observables_from_chains`
  (binning + `τ_int`); no error is computed by treating correlated measurements as independent.

---

## 8. Known limitations

1. **The interacting continuum has no independent reference.** §6.1. This bounds every claim above.
2. **Plan V10 is not discharged.** §6.2. Four chains is not 32.
3. **`phase_scan.py` does not know the continuous-bath model.** §1.3. A production continuous-bath
   scan needs the dispatch added at P7-C.
4. **The smoke test is one point.** No point-dependence of anything is measured by P7-A1.
5. **`TauCache` is an interpolant** with a measured `1.595847e-09` relative error; runs needing the
   exact kernel set `cache_nodes = None`.
6. **The finite-bath branch inside `assemble` is exercised only by the regression test**, never by
   physics. It is a regression reference, not a supported production path in this module.

---

## 9. Decision

**PASS for the implementation scope, with one test red.** The versioned module is written, no
pre-existing file was modified, the accepted solver is certified byte-identical against a manifest
cut before this stage began, and **203 of 204 tests pass**. The one failure,
`test_u_zero_continuous_time_chain_matches_the_exact_free_fermion_values` (§5.2), is traced to the
**test's reference model** — an `N_b = 2` finite bath compared against a continuous flat band — and
not to the implementation: the chain agrees with the exact occupation of its own model at **1.18σ**
(`0.755910 ± 0.005055` against `0.761884`), and disagrees with the wrong model at `36.50σ`.

The stage-level verdict is nevertheless **STOP**, on two grounds that this document does not own:
the smoke gate **G7 FAILS**, and the stage's recorded regression log has a red test. Per AGENTS.md,
"If a validation fails, STOP" — and a stage whose own validation instruments are the failing
elements is a stage that needs independent benchmarks, not a stage that has passed. Per-gate verdicts
and the eight §11 decision-gate answers are in `docs/P7_A1_decision_report.md`, together with the
AGENTS.md six-item report and the **STOP**.
