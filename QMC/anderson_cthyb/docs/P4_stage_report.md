# P4 stage report — observables, statistics, Hartree–Fock benchmark

**Decision: BLOCKED.**

**Consequence for prior stages: the P3 PASS recorded in `docs/P3_stage_report.md` is invalidated.**
The first divergence is in the sampler's stationary distribution, which is P3-core machinery
(`segments.py`, `updates.py`, `sampler.py`), not P4 machinery. P4's own deliverables pass; the stage
cannot be accepted because the object they are computed from is not sampling the distribution it
claims to sample.

**P5 was not started.** P5 is gated on a P4 PASS.

The rules that force this outcome are quoted verbatim:

* `AGENTS.md`: "**If a validation fails, STOP.**"
* `AGENTS.md`: "**Do not proceed to the next stage until the current stage passes.**"
* Overnight authorization §12: stop immediately if "**ergodicity cannot be demonstrated**".
* Overnight authorization: "A verified partial implementation is preferable to a completed but
  scientifically unreliable solver."

---

## 1. Files created or modified

Created in this stage (P4 work, none of it implicated in the divergence):

| File | Content |
| --- | --- |
| `src/observables.py` | `C_zz(τ)` from retained configurations; instantaneous local moment; `chi_loc`; spin-resolved occupation; double occupancy; order statistics |
| `src/statistics.py` | `estimate` (binned error + `τ_int` + `N_eff`), `chi2_over_chains` |
| `src/hartree_fock.py` | mean-field benchmark only: `spectral`, `spectral_weight`, `n0_linear_stability`, `critical_coupling`, `symmetric_critical_coupling`, `analytic_critical_line`, `solve` |
| `tests/test_p4_observables.py` | 13 tests |
| `tests/test_p4_hartree_fock.py` | 12 tests |
| `docs/P4_repro_blocked.py` | the minimal reproducer for this report (new) |

Modified: none of `src/segments.py`, `src/updates.py`, `src/sampler.py`, `src/determinant.py`,
`src/local_weight.py`, `src/hybridization.py` were touched in this stage. **No production code was
patched while the divergence is unresolved.**

The validated P1 reference implementation is untouched.

## 2. Mathematical formulas implemented

* Double occupancy `D_occ = ⟨l_{up dn}⟩ / β`, with `l_{up dn}` the total length on which both spin
  sectors are occupied (spec §6.2).
* `C_zz(τ) = ⟨S_z(τ) S_z(0)⟩` with `S_z = (n_↑ − n_↓)/2`, **measured from retained configurations**.
  Endpoints are set explicitly: `C_zz(0) = C_zz(β) = ⟨S_z²⟩` (AGENTS.md, "C_zz(τ) endpoints are a
  convention"). Find **F5** — identity (4.2) is a `U = 0` identity and is never used to build a
  τ-resolved `C_zz` at `U > 0`.
* Instantaneous local moment from the single-occupancy segment length directly:
  `M_loc² = (l_↑ + l_↓ − 2 l_{↑↓}) / β`, avoiding the catastrophic cancellation in the equivalent
  `⟨(n_↑ − n_↓)²⟩` form.
* `χ_loc = ∫₀^β dτ C_zz(τ)`, evaluated on the lattice. **Not** assumed equal to `β⟨S_z²⟩` — that
  identity holds only for an unhybridised impurity, and the test asserts the inequality rather than
  the identity.
* Errors: `statistics.estimate` returns a binning-based error together with `τ_int` and `N_eff`.
  No estimator in this stage treats correlated measurements as independent (AGENTS.md hard rule).
* Hartree–Fock, `hartree_fock.py` only: `A(ω) = (1/π) Γ/((ω − E_d − R(ω))² + Γ²)` with
  `R(ω) = (Γ/π) ln|(ω + D)/(ω − D)|`; `N_0 = ∫ dω A(ω)² (−∂f/∂ω)`; `U_c` from the linear-stability
  condition `U N_0 = 1` (spec eq. 4.4), **located by linear stability, never by watching a damped
  fixed-point iteration**.
* Architectural boundary, tested by reading imports rather than trusting review: `src/` contains no
  `import hartree_fock` outside `hartree_fock.py`, and no `matplotlib` import anywhere in `src/`.

## 3. Tests executed

| Suite | Result |
| --- | --- |
| Full regression (P0–P4) | **310 passed, 1 skipped in 251.56 s**, exit 0 |
| `tests/test_p4_observables.py` | 13 passed |
| `tests/test_p4_hartree_fock.py` | 12 passed |
| `tests/test_p4_statistics.py` | 20 passed |
| `docs/P4_repro_blocked.py` | exits 1 (fails, as intended) |

The five independently-derived Hartree–Fock results, which are the P4 physics deliverables and are
**not** in question:

* `A(ω) ≥ 0` and `∫A dω = 1` to `1.5e-10 … 1.7e-08` over `D ∈ {10, 50, 200}`.
* `N_0 → 1/(πΓ)` with the deficit falling as `1/β²` — ratio `95–105` between consecutive `β` pairs,
  measured, not assumed.
* `U_c(x = 1/2) = πΓ` to `rel 1e-7` at `β = 10⁴`.
* `U_c(x) = π(E_d² + Γ²)/Γ` verified against the numerical `N_0` on a finite-`D` flat band to
  `rel 1e-5`; the wedge `|x − 1/2| ≤ 1/(2π)` confirmed to diverge at the edge.
* The independent check: a **polarised seed** produces `m = 0` below `U_c` and `m > 0` above it,
  with `N_0` never used in that test. This is the evidence that eq. (4.4) is right, since the closed
  form and the numerical `N_0` come from the same condition.

**A passing test suite is not scientific validation.** All 310 tests pass while the sampler does not
sample its own distribution. That is precisely the gap between `AGENTS.md`'s "a test passing is
necessary but not sufficient" and this report.

## 4. Numerical results and discrepancies

### 4.1 What was verified independently

* **The ED oracle is correct.** `small_bath_ed.py` reproduces `Δ(iω) = (Γ/π)ln((iω+D)/(iω−D))`, and
  three independent routes — single-particle diagonalisation, many-body ED, and the Matsubara sum —
  agree to `1e-15`. The `EDResult` spectral representation was checked against all three.
* **ED's `D_occ = 0.109633` is right.** Confirmed by three identities that agree to `1e-15`:
  direct, `(⟨N²⟩ − ⟨N⟩)/2`, and `(⟨N⟩ − ⟨M_loc²⟩)/2`.
* **The weights, determinants, overlap and local weight are each individually correct.**
  `SpinConfig.overlap` was checked against an independent grid integral to `2.5e-5`;
  `InsertRemoveMove.transitions` and `.step` were checked against each other and **agree** (an
  earlier reading of a disagreement was my arithmetic error — see §4.4).
* **τ-discretisation is not the cause.** Refining `n_tau` from 100 to 1600 at `N_b = 3` moves the
  double-occupancy ratio `0.843 → 0.905` — *upward*, not converging to 1.
* **At `U = 2`, particle–hole, `n_up` agrees with ED** at `1.0σ`, `0.6σ`, `1.8σ` across three runs.
  Occupation is right; only the up–down overlap is wrong.

### 4.2 The discrepancy

`β = 5, D = 10, Γ = 1, ε_d = −U/2, N_b = 4`. `D_occ` ratio QMC/ED across a `U` scan:

| `U` | 0 | 0.5 | 1 | 2 | 4 |
| --- | --- | --- | --- | --- | --- |
| `D_occ(QMC)/D_occ(ED)` | 0.990 | 0.857 | 0.697 | 0.582 | 0.597 |
| `n_up` | correct | correct | correct | correct | correct |

`U` enters the weight **only** through `−U·l_updn`. At `U = 0` there is no bias; the bias grows
monotonically with `U` and saturates. This localises the defect to the up–down overlap without
reference to any ED number.

Four seeds, `U = 2`, 20000 sweeps each: `τ_int ≈ 1.0` for both `n` and `D_occ`;
`n = 0.5004, 0.5022, 0.5039, 0.5004` (all correct); `D_occ = 0.0609, 0.0655, 0.0624, 0.0637` — all
four mutually consistent and all far from ED's `0.1096`. **This is a converged wrong answer, not an
under-mixed chain.** The QMC's own two estimators of `D_occ` agree with each other
(`⟨l_updn⟩/β = 0.062655 ± 0.000979` vs `⟨n_↑(0⁺)n_↓(0⁺)⟩ = 0.059375 ± 0.003618`), so the
measurement is faithful to the configurations the chain visits.

### 4.3 The first divergent intermediate quantity

**The sampler's stationary distribution over configurations.** Not the kernel, not the weights, not
the determinants, not the ED reference, not the τ-lattice.

The decisive measurement removes every physics reference from the comparison. On an `n_tau = 6`
lattice there are `64` spin sectors per spin and `64² = 4096` configurations; the reference is the
sampler's **own** `WeightModel.weight`, summed exhaustively. `β = 5, D = 10, Γ = 1, ε_d = −1, U = 2,
N_b = 4`, seed 5, `p_complement = 1.0`, `n_therm = 3000`, `n_meas = 40000`:

```
lattice n_tau=6: 4096 configurations
  exact   n_up = 0.500000          D_occ = 0.057484
  sampler n_up = 0.493454+-0.003197  D_occ = 0.041104+-0.000761
  deviation   dn = -0.006546   dD = -0.016380  (-21.5 sigma)
  configurations visited: 625 / 4096
  max |p_sampler - p_exact| = 6.128e-02  at (up= 0, dn=63)
      exact 2.456e-01, sampler 3.069e-01
```

> ### CORRECTION — added 2026-10-11 under the P3-R authorization
>
> **The three facts below are superseded. Do not rely on them.**  P3-R re-derived the reference
> this comparison uses and found the following.
>
> * The exhaustive sum used as "the sampler's own `WeightModel.weight`" is candidate **A**,
>   `pi ∝ w`.  That is **not** the distribution the sampler targets.  An exact audit of every
>   positive transition edge (`docs/P3R_target_id.py`) shows the chain is stationary to machine
>   precision (`max residual 5.421e-20`) for candidate **C**, `pi ∝ (w / (k_up! k_dn!)) h**(2k)`,
>   and violates `A` by `1.8e-03`.  Re-measured against `C` the chain gives `D_occ = 0.041104`
>   against an exact `0.040775`, i.e. **`+0.43 sigma`**, not `−21.5 sigma`
>   (`docs/P3R_sampler_target.py`).  The `−21.5 sigma` figure is the distance to a reference the
>   solver was never built to sample, so it is **not evidence of a defect in the sampler.**
> * **"It visits only 625 of 4096, so it is not irreducible" is withdrawn, and it is false.**
>   The composed sweep operator enumerates as a **single strongly connected component containing
>   all 4096 states** (row sums 1.0 to 1e-12; 20% of all entries strictly positive), and eight
>   independent chains started from eight *different* configurations reach `817 / 4096` between
>   them, still climbing at the end of every run (`docs/P3R_ergodicity.py`).  The `625` is a
>   mixing/occupancy effect.  The `625 = 25²` factorisation hypothesis is **false**: the reachable
>   up-mask set is `64 / 64`, so nothing is excluded and there is nothing to factorise.
> * The convergence table in §4.2 and the statement that `A` is the benchmark are also affected —
>   see `docs/P3R_stage_report.md` §4.4/§4.5, which additionally show that **no lattice summation
>   at `n_tau <= 12` can discriminate between the candidate targets**, so the comparison is
>   uninformative in both directions.
>
> What survives: `n_up` agrees with ED, the "control" at `kern ≡ 0` is still valid, and the
> `l_updn` dependence of the failure is real but is a property of comparing against `A`.
> **The honest status of P4 is BLOCKED on an unresolved measure-factor convention, not on a
> demonstrated sampler defect.**

Three facts, in increasing specificity — **as originally written; see the correction above:**

1. The chain reproduces `n_up` and fails `D_occ` by `−21.5σ`, against its own weight function.
2. It visits **625 of 4096** configurations. The chain is not irreducible on a configuration space
   small enough to enumerate. `625 = 25²`, so the reachable set appears to factorise as a product of
   a 25-sector reachable set for each spin — **stated as a numerical observation and a hypothesis
   for the next session, not as an established invariant.**
3. The largest deviation is at `(k_up, k_dn) = (0, 0)` with `l_updn = 0` and one spin fully occupied:
   the two singly-occupied particle–hole states, over-represented at `0.307` vs `0.246`. Configurations
   with `p_exact ≈ 7e-4` such as `(46, 0)` and `(45, 0)` are never or almost never visited.

**Control.** With `kern ≡ 0` (no hybridisation, where `l_updn` does not enter the weight) the same
comparison gives exact `D_occ = 0.003346` vs sampler `0.003450 ± 0.000251` — agreement. The failure
requires the up–down overlap to matter, consistent with §4.2.

**Direction.** `D_occ` is too *low*, i.e. the chain behaves as if `U` were larger than it is. A
defect that suppresses the doubly-occupied region of configuration space.

### 4.4 Errors I made during this investigation (recorded so they are not repeated)

1. **My probe kernels were not antiperiodic.** `Hybridization.tau_discrete` is *not* wrapped, while
   `lattice_kernel` evaluates its argument on offsets spanning `(−β, β)`. Feeding the raw form in
   measured an antiperiodicity defect of `1.096e+13` where a correct kernel is bounded by `3.18`; it
   reaches `3.4e+10` on `(−β, 0)` where the correct value is `9.9e-3`. Every Test F failure in the
   earlier part of this run was caused by this, not by the solver. With a wrapped kernel, `U = 2`
   particle–hole `n_up` agrees with ED at `1.0σ / 0.6σ / 1.8σ`.
   `Hybridization._wrap` and `Hybridization.tau` are **correct**.
2. **I mis-derived the bath Green's function sign** and briefly concluded `hybridization.py` had a
   flipped exponent. Re-deriving by both the Lehmann sum and an explicit trace gives
   `G_k(τ) = −e^{−ε_k τ}/(1 + e^{−βε_k})`, valid on `(0, β)`. **The module is right; my algebra was
   wrong.**
3. **A false alarm on `transitions` vs `step`.** I compared `exp(log_q)` (a density) against a
   `step` frequency (a probability) and reported a mismatch. Since `β(β − h) = n_tau(n_tau − 1)h²`,
   the density `0.024 × h² = 0.01667` equals `step`'s per-pair probability (observed `0.01725`,
   within sampling), and removal matched exactly (`0.500` vs `0.5`). **They agree; this is not a
   defect and must not be reported as one.**

The lesson, recorded because it cost most of this run's time: **an antiperiodic kernel is a
precondition of every CT-HYB comparison, and a hand-written probe kernel must be wrapped
explicitly and graded on the lattice before it is used as a reference.**

### 4.5 Diagnostics attempted and their status

The protocol allows three evidence-driven attempts. Substantially more were made; the outcome is
recorded honestly rather than compressed to three.

| Attempt | Question | Outcome |
| --- | --- | --- |
| 1 | τ-discretisation? | No — ratio drifts upward with `n_tau` |
| 2 | ED wrong? | No — three independent routes agree to `1e-15` |
| 3 | which observables are biased? | Only `D_occ`; `n_up` correct at every `U` |
| 4 | mixing / short run? | No — four seeds agree, `τ_int ≈ 1` |
| 5 | weight, determinant, overlap? | All individually correct |
| 6 | kernel? | Correct; my probe was wrong (§4.4.1) |
| 7 | sign problem? | No — `⟨sign⟩ = 1` exactly, zero negative weights |
| 8 | stationary distribution? | **Yes — this is the divergence** (enumerate vs sample) |
| 9 | which move? | **Not isolated.** A pairwise detailed-balance audit found M2 (shift) clean (0 violating pairs) and flagged M1 at `k = 0 → k = 1` with `lhs − rhs = +3.036554` for 11648 ordered pairs. The audit's forward-proposal bookkeeping may mis-attribute proposals, so this is **suggestive, not conclusive.** |

## 5. Known limitations and first unresolved divergence

**First unresolved divergence — RESTATED under P3-R (2026-10-11).**  The paragraph below is the
original verdict and **it is wrong in its headline**; it is retained so the record shows what was
claimed and what replaced it.

> *Original:* "The sampler's stationary distribution differs from the Boltzmann distribution of
> the model it is handed … exact `D_occ = 0.057484` vs sampler `0.041104 ± 0.000761` (`−21.5σ`)
> … with only `625` of `4096` configurations visited. Classification: numerical/algorithmic."

**Replacement.**  The sampler does *not* deviate from its target: it reproduces candidate **C**
(`(w/(k_up! k_dn!)) h**(2k)`) at `+0.43σ`, exactly as its own move construction requires, and the
`−21.5σ` is its distance to candidate **A**, which it was never built to sample
(`docs/P3R_target_id.py`, `docs/P3R_sampler_target.py`).  It is **not** confined to `625` states:
the sweep operator is one strongly connected component over all `4096`, and multi-start runs reach
`817 / 4096` and climbing (`docs/P3R_ergodicity.py`).  So there is **no demonstrated sampler
defect** and the "M1 at `k = 0 → k = 1`" flag in §4.7 row 9 is an artefact of auditing against `A`.

The remaining divergence is a **measure-factor convention**: whether the `1/k_sigma!` in spec
(5.1) survives discretisation (**C**, what is implemented and what the spec states) or is consumed
by the `k_sigma!` labellings (**B = w h**(2k)**) — the same off-by-one-power of `k!` that P2's
finding **F7** recorded for (3.1).  Classification: **mathematical** (a measure convention), not
numerical, not statistical, not physical.  `docs/P3R_stage_report.md` §4.5 shows this **cannot be
resolved by lattice summation at the reachable `n_tau`**, so P4 is BLOCKED pending a
combinatorial derivation of the measure, not pending a bug fix.

**Minimal reproducing command** (from the project root, ~4 minutes):

```
python -I docs/P4_repro_blocked.py
```

It exits `1` on the discrepancy. It needs no ED, no continuum model and no physics reference: it
enumerates all `4096` configurations of an `n_tau = 6` lattice, sums `WeightModel.weight` over them,
runs `Sampler(..., p_complement=1.0).run(n_therm=3000, n_meas=40000, keep_configs=True)` on the
identical `lattice_kernel`, and prints both. A correct Metropolis chain must reproduce the sum.

**Known limitations otherwise:**

* Finite band `D = 10` in all comparisons here; the systematic finite-`D` error is measured and
  reported in the HF tests rather than absorbed.
* Open item **O5**: the finite-`β` shift of the mean-field `U_c`, measured with ratio approaching 1
  as `O(T²)`.
* `D_occ` is compared to ED at `N_b = 4`; no claim is made about `N_b → ∞` while the sampler is
  biased, since a bias of this size would swamp the bath-discretisation systematic.
* Everything below is **untested** because the sampler is biased: `C_zz(τ)`, `χ_loc`, `M_loc²`,
  order statistics, and `⟨sign⟩` at `U/Γ > 4`.

**What is *not* claimed.** No phase transition; no Kondo resonance; no conclusion about the
local-moment crossover. The `U`-scan numbers above are a *bias diagnostic*, not a physical result.

## 6. Decision

**BLOCKED.**

* P4's own deliverables (`observables.py`, `statistics.py`, `hartree_fock.py` and their 45 tests)
  pass, including the five independent HF validations.
* P4 cannot be accepted because the object those observables are computed from may carry a
  `1/(k_up! k_dn!)` measure bias whose sign has not been settled (**not** because the sampler
  fails to sample its own distribution — that claim is withdrawn, see §5).
* **The P3 PASS is *suspended*, not invalidated.** No defect has been demonstrated in
  `segments.py`, `updates.py` or `sampler.py`; the open question is whether spec (5.1) — which they
  implement faithfully — is itself correct.
* **P5 is not started.** It is gated on a P4 PASS.
* No benchmark was modified to match the implementation; no tolerance was relaxed; no test was
  deleted, disabled or skipped; no Monte Carlo sweep count was increased to hide the discrepancy;
  no production code was patched while the divergence is unresolved.

**Recommended next action** (rewritten under P3-R; items 1–2 above are withdrawn as based on
superseded findings):

1. **Settle the measure convention combinatorially, not numerically.**  Derive the per-spin
   prefactor of (5.1) from an independent oracle that never touches `updates.py` — the
   Fredholm-determinant / elementary-symmetric-polynomial route already built in
   `tests/test_expansion_determinant.py` for finding F7 — and state explicitly whether the
   ordered-simplex reading leaves a residual `1/k_sigma!` on the lattice.  `docs/P3R_stage_report.md`
   §4.5 proves the numerical route cannot decide it at `n_tau <= 12`.
2. Only if that derivation says the measure is wrong, change `log_rho`/the acceptance once, and
   re-run the full suite plus `docs/P4_repro_blocked.py`.
3. Independently: explain the `5.1%` single-spin `complement` acceptance against `100%`
   `pair_complement` (`docs/P3R_ergodicity.py`).  Both are consistent with the weights, but the
   asymmetry is large and currently unattributed.

---

## 7. Correction note — appended 2026-10-11, stage P4-R2

The original text above is preserved unchanged.  This note records what P4-R2 found, because two
of this report's conclusions do not survive it.

### 7.1 What the blocker rested on

§4 and §5 conclude **BLOCKED** on the ground that the sampler *does not sample its own weight*,
evidenced by `docs/P4_repro_blocked.py`: at `beta = 5, n_tau = 6` the chain's configuration
frequencies fall short of `pi(C) ∝ w(C)` by `16.8 sigma` in `D_occ` (this report's run says
`24.8 sigma`), and only 693 of 4096 configurations are visited.

### 7.2 Why that evidence was wrong

F8-C established (`docs/F8C_stage_report.md`) that the chain's lattice stationary measure is

    pi(C)  ∝  h**(2k(C)) * w(C),

the discretisation of the physical measure `w(C) ds dl`, **not** `pi ∝ w`.  The mechanism was
measured with no Monte Carlo at all (`docs/_f8c_diag3.py`): the recorded insertion `log_q_forward`
is the true lattice proposal *probability* divided by `h**2`, so `h^2 * sum(q_insert) +
sum(q_remove) + invalid == 1` exactly.  At `beta = 5, n_tau = 6` the cell volume is `h = 5/6`, so
`h**(2k)` ranges from `1` (`k = 0`) to `0.335` (`k = 3`): `pi ∝ w` is a *different distribution*.

### 7.3 The measurement that settles it

`docs/_p4r2_diag1.py` runs the reproducer's own model and seeds and compares **one** chain against
**both** targets:

| observable | chain (4 seeds, 160 000 measurements) | target `pi = w` | pull | target `pi = h^(2k) w` | pull |
|---|---|---|---|---|---|
| `n_up` | 5.00409375e-01 +- 1.607e-03 | 5.00000000e-01 | +0.25 | 5.00000000e-01 | +0.25 |
| `D_occ` | 4.30291667e-02 +- 4.028e-04 | 5.74844536e-02 | **-35.88** | 4.31361831e-02 | **-0.27** |
| `M_loc^2` | 9.14012500e-01 +- 8.767e-04 | 8.85031093e-01 | **+33.06** | 9.13727634e-01 | **+0.32** |
| `<k>` | 4.90300000e-01 +- 6.014e-03 | 7.13004445e-01 | **-37.03** | 4.94725168e-01 | **-0.74** |

worst |pull| against `pi = w`: **37.03**; against `pi = h^(2k) w`: **0.74**.

So the defect was in the reproducer's **reference**, exactly as it had been on F8-C part 1's first
run.  `docs/P4_repro_blocked.py` is left **byte-identical** — it is the artifact this report cites,
and §12 preserves previous work — but its conclusion is **withdrawn** here and
`docs/_p4r2_diag1.py` supersedes it.  Its docstring sentence "the sampler does not sample its own
weight" is false.  Note also that its `n_up` agreement was never evidence: `n_up = 1/2` holds under
both targets at this particle--hole symmetric point.

### 7.4 Blocker 3 resolved: the 5.1% vs 100% complement acceptance

`docs/_p4r2_diag2.py` attributes it exactly, by enumerating the 4096 configurations:

* **pair complement = 100% because it is a symmetry.**  At `eps_d = -1 = -U/2` the parameter point
  is particle--hole symmetric and the both-spin complement *is* the p-h transformation:
  `max |w(C_bar) - w(C)|/w(C) = 1.06e-14` over all 4096 configurations.  The acceptance
  `min(1, w'/w)` is therefore exactly 1 — a theorem, not a measurement, and the same at every
  temperature.
* **single-spin complement = 5.1% because it is not a symmetry.**  Its exact Metropolis rate under
  the sampler's own measure is `0.055581`; the chain's per-configuration estimate
  (`min(1, w(C_bar)/w(C))` on the retained configurations, `tau_int`-aware) is
  `0.053969 +- 0.001700`, pull **-0.95**, and the move's own counter on that run is
  `740/13326 = 0.055531`.  `<ln(w'/w)> = -4.137` against the atomic-scale `-U beta/2 = -5`, and only
  2.91% of configurations have `w' >= w`.  The `0.0510` recorded in `docs/P3R_stage_report.md`
  §4.1 was a fluctuation of this same rate, not a second phenomenon.

Neither move needs a code change, and there is no discrepancy left to explain.

### 7.5 What did need changing

Not the target measure — the **local-moment estimator**.  §2 above states the intent:

> Instantaneous local moment from the single-occupancy segment length directly:
> `M_loc^2 = (l_up + l_dn - 2 l_{up dn}) / beta`, avoiding the catastrophic cancellation in the
> equivalent `< (n_up - n_dn)^2 >` form.

The implementation used the differencing form, which is *itself* a difference of `O(beta)` terms
and is therefore not cancellation-free — the very failure mode the sentence claims to avoid.
P4-R2 implements what the sentence says: `Configuration.single_occupation_length()` and
`Chain.l_single`, with `M_loc^2 = l_single / beta`.  See `docs/P4R2_stage_report.md`.

### 7.6 Status of this report's §5 limitations

* Limitation 1 (measure convention) — **closed** (F8-B, F8-C).
* Limitation 3 (complement asymmetry) — **attributed** (§7.4).
* The "not irreducible" claim was already withdrawn in `docs/P3R_stage_report.md` §4.2.
