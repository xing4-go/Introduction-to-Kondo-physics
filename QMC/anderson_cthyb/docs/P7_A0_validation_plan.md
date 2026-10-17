# P7-A0 §5 — Validation architecture for a continuous-bath, continuous-time solver

**Document 3 of 5.** Scope: the ten independent tests the task requires, each with its reference, its
pass criterion, its instrument, and the reason it is independent of the others. Nothing here has been
executed beyond the pure-numerics items already reported in documents 1 and 2; everything marked
**P7-A1** needs a Markov chain or a new instrument and is not authorized yet.

---

## 0. The one hard constraint, and what replaces the oracle

> **Do not use the existing four-level ED oracle as an exact benchmark for the continuous bath.**
> It may remain a regression reference for the old finite-bath implementation.

This is not a stylistic preference; it is forced by a measured fact. The `n_bath = 4` Gauss–Legendre
bath deviates from its own continuum by **12 % max / 7.4 % rms** in `Delta(tau)` at `n_tau = 128`
(P7-A §8.C), and that deviation is *shared by the sampler and the ED oracle*, so no comparison between
them can see it. Using the four-level ED as the reference for a continuous bath would certify an
agreement that both sides get wrong in the same direction.

**What replaces it.** Three kinds of reference, none of which is a discretised bath:

| Reference class | Examples | Why it is exact for the continuous bath |
|---|---|---|
| **Analytic identities** | `Delta(0+) = -Gamma D/pi` at every `beta`; `Delta(beta-tau) = Delta(tau)`; `Re Delta(iw) = 0`; the `O(tau)` short-time law | These are properties of the integral (2.2) itself, not of any solver. They constrain the *bath*, exactly, at any temperature. |
| **Established solver codes** | an independently written CT-HYB / NRG / NRG-CT-HYB impurity solver with a flat band | A different algorithm and a different discretisation of the same continuum. Agreement is meaningful because the errors are *not* shared. |
| **Exact limits** | `U = 0`; the atomic limit `Gamma -> 0`; particle–hole symmetry at `X = -1/2`; spin symmetry | Limits where the answer is known in closed form for the *continuous* model. |

**The old finite-bath implementation is kept as a regression reference, not as an oracle.** It is the
only thing that can catch an accidental change to the shared machinery (`segments.py`,
`determinant.py`, `local_weight.py`), and it is exactly the wrong thing to compare physics against.

---

## 1. The dependency graph

Tests are not independent if they share a defect. This is the graph; every edge is a way a single bug
could produce two simultaneous test failures, i.e. a way two "independent" checks are really one.

```
                    (2.2) the integral
                          |
        +-----------------+------------------+
        |                 |                  |
   V1 kernel        V3 proposal        V5 p-h symmetry
   correctness      normalisation      V6 spin symmetry
        |                 |                  |
        +--------+--------+------------------+
                 |
          V2 determinant assembly
                 |
          V4 segment overlaps / estimator
                 |
        +--------+---------+--------+
        |                  |        |
   V7 U = 0 limit    V8 atomic limit  V9 external solver
        |                  |        |
        +--------+---------+--------+
                 |
          V10 convergence / chains
```

**Independent pairs (no shared node below the root):** {V1} against {V3}; {V5} against {V6};
{V7} against {V8}; {V2, V4} against {V1}. **Not independent:** V9 and V10 both sit downstream of V1–V4
— if the kernel is wrong, V9 and V10 will both pass or both fail for the same reason. This is exactly
the P7-A0 finding that "arm C agrees with ED" was *non-resolution, not agreement*
([[p6-frozen-baseline-and-p5-errata]]); a reference calculation that shares an error with the solver
certifies nothing.

`V4` and `V2` share the determinant but not the estimator; `V4`'s estimator half is the one that can
fail alone.

---

## 2. The tests

Each test names: **reference**, **pass criterion**, **instrument**, **status**.

### V1 — Hybridization-kernel correctness

* **Reference.** The exact analytic properties of (2.2). No solver, no grid, no discretisation.
* **Checks.**
  1. `Delta(0+) = -Gamma D/pi` **at every** `beta` (identity 2.3). *Not* an asymptotic statement — a
     quadrature that is only asymptotically right fails at `beta = 5`.
  2. `Delta(beta-) = +Gamma D/pi`, and the jump `-2D Gamma/pi`.
  3. Antiperiodicity `Delta(tau+beta) = -Delta(tau)`.
  4. Symmetry `Delta(tau) = Delta(beta-tau)`.
  5. Sign: `Delta < 0` on the open interval.
  6. Short-time `O(tau)` coefficient `(Gamma/pi)(D^2/2)`.
  7. Bulk `1/tau` law in the window `1/D << tau << beta` — **verified at a `beta` where that window
     exists**, not at the production `beta = 10` where it does not.
  8. `Delta(beta/2) -> -Gamma/beta`.
  9. `Im Delta(iw) -> -2D Gamma/(pi w)`; `Re Delta(iw) = 0` identically.
  10. Three independent quadratures agree.
* **Pass criterion.** Endpoint **bit-exact** (`<= 1e-15`); items 3–5 at the round-off floor
  (`<= 1e-13`); items 6–9 within the *quadrature floor of the reference implementation itself*,
  stated as a number rather than a tolerance, and item 9's asymptote only at `w/D >= 10^3`.
* **Instrument.** Pure numerics; no chain.
* **Status.** **Already run.** All items pass (document 1 §2): endpoint deviation `0.000e+00` over
  `beta = 5..10^4`; antiperiodicity `2.80e-14`; symmetry `1.20e-14`; quadrature spread `2.02e-16`;
  short-time residual `8.88e-16`; `Re Delta(iw) = 0.0` exactly.
* **Independence.** Depends only on (2.2). Shares no code with any move.

### V2 — Continuous-time proposal normalisation

* **Reference.** `sum over valid destinations of q + invalid_mass = 1`, for every state of the closed
  single-spin space, exactly as the accepted P6-E2F `sum_valid q_forward + invalid_mass == 1` test.
* **Pass criterion.** For the continuum, where the destination set is uncountable, the lattice
  enumeration cannot be reused. Replacement: `q` is a **density**, so the test becomes
  `Integral over the valid region of q ds dl + invalid_mass = 1`, evaluated by the closed forms of
  document 2 §3.3 (which reproduce the lattice enumeration to `diff = 0.00e+00` at `n = 48`), plus a
  Monte Carlo cross-check of the same integral.
* **Instrument.** Pure numerics; no chain. **Status.** The closed forms and the lattice cross-check
  are **already run** (document 2 §3.3). The Monte Carlo cross-check is trivial and belongs to P7-A1.
* **Independence.** Depends on the proposal definitions only — **not** on `rho`, not on the kernel.
  This is the test that would catch a normalisation error in `TruncatedExponential` independently of
  any physics.

### V3 — Detailed balance

* **Reference.** The MH identity `rho(C) q(C->C') A(C->C') = rho(C') q(C'->C) A(C'->C)`, term by term,
  for every move.
* **Pass criterion, and why it is not D2.** On a lattice Test D2 builds the exact transition matrix by
  enumerating a *finite* state space keyed on bit strings. **In continuous time that state space is
  uncountable and the matrix does not exist** (document 2 §7.2; `_bits_of` uses `N_TAU`). The
  continuum instrument is therefore:
  1. **Analytic.** The one-line proof of §5.2 of document 2, checked symbolically for the general
     `p_l`, and the identity `min(1,t) min(1,1/t) = 1`. This is the primary evidence and it is
     `h`-free, so it is not a numerical claim at all.
  2. **Numerical, secondary.** A *statistical* stationarity test: two chains started from
     deliberately incompatible states (e.g. one from the `full` sector, one from `empty`) must reach
     the same distribution of `(k_up, k_dn, l_single)`, judged by the frozen **M1'**/**M2'**
     instruments, plus a **tolerance-canonicalised** state key for any residence/return-time
     diagnostic. The key must use `KINK_TOLERANCE`, never `__eq__`/`__hash__`
     (document 2 §7.1: `K(K(C))` differs from `C` by `2.7e-04 KINK_TOLERANCE` bitwise).
* **Pass criterion.** Analytic identity exact; statistical test at the frozen `M1'` thresholds
  (`C_MAX_CHAIN = 3.078088072842176`, `Z_POOL_CRIT = 2.497705474412373`,
  `REL_SD_CERTIFY_MAX = 0.15`), with `INCONCLUSIVE (instrument) != FAIL (physics)`.
* **Instrument.** No Markov chain for (1); chains for (2). **Status.** **(1) analytic, available now;
  (2) P7-A1.**
* **Independence.** Shares the kernel with V1 — a wrong kernel breaks both. It does **not** share the
  kernel with V2, V5, V6.

### V4 — Segment overlap identities, and the direct local-moment estimator

* **Reference.** `l_single = l_up + l_dn - 2 l_{up∩dn}`; `l_{up∩dn} = int_0^beta n_up n_dn`;
  `n_sigma = l_sigma / beta`; `M_loc^2 = l_single / beta`.
* **Pass criterion.** The identity to round-off; **and** that `single_occupation_length` uses **no
  imaginary-time grid**.
* **Instrument.** Pure numerics. **Status.** **Already run.** Over 300 configurations built by
  gap-insertion, covering every `(k_up, k_dn)` pair up to `(4,4)`:
  `max |l_single - (l_up + l_dn - 2 l_updn)| = 3.55e-15`, and the pairwise-overlap route agrees with
  the interval route to `< 1e-12` on every configuration. `single_occupation_length` cuts the circle
  at every segment end of *either* spin and sums positive interval widths — there is no `n_tau` and no
  `O(beta)` subtraction anywhere in it, in either time domain. **§4 of the task is satisfied by
  construction and is measured, not asserted.**
* **Independence.** Shares the determinant with V2/V9 but not the kernel. This is the test that would
  catch an estimator regression introduced while generalising the time domain.

### V5 — Particle–hole symmetry

* **Reference.** The continuous flat band with `|eps| < D` is particle–hole symmetric:
  `Gamma(eps) = Gamma(-eps)`. At `X = eps_d/U = -1/2` (`x_P5 = 1/2`) the model is p–h self-dual, so
  `n_up` and `n_dn` must be **equal in distribution** and `M_loc^2` must be **invariant** under the
  mirror `X -> -1 - X`.
* **Pass criterion.** At the mirrored pair, `M_loc^2` agrees within the frozen `M1'`/`M2'` verdict
  machinery; **and** the pointwise diagnostic `|n_up - n_dn|` is consistent with zero at the same
  thresholds. Both the accepted `x1_y6` and the independent-validation `x0_y6` points must be part of
  the mirrored set.
* **Instrument.** Chains. **Status.** **P7-A1.** Two frozen points already exist to anchor it
  (`x0_y6`, `x1_y6` from P6-M / P6-L1).
* **Beware.** This test can be *void* if the sampler breaks spin symmetry. The P6-K review found that
  **2 of 5** E1 points break exact spin symmetry at `+5.26 sigma` / `-5.64 sigma`, so a p–h test run on
  a spin-asymmetric instrument would be measuring the instrument. V6 must pass first, and the two
  points must be re-checked for spin symmetry before their p–h comparison is believed.
* **Independence.** Independent of V1 and V3; shares the chains with V6 and V10.

### V6 — Spin symmetry

* **Reference.** `U n_up n_dn` is spin-symmetric and the bath is spin-independent, so
  `n_up = n_dn` in distribution *exactly*, at every parameter point — not only at `X = -1/2`.
* **Pass criterion.** Per-point, `n_up` vs `n_dn` agree at the frozen `M1'` thresholds; **and** the
  *acceptance structure* is spin-symmetric: M1/M4 accept rates for `up` and `dn` agree, and the move
  table (not the class string) attributes any failure to the same move for both spins.
* **Instrument.** Chains. **Status.** **P7-A1.**
* **Why this is a first-class test and not a formality.** It is the cheapest available detector of an
  asymmetric proposal or a seeding defect, and P6-K already found one: the short 3-arm calibration was
  invalid precisely because its mean orders were spin-asymmetric. Document 2 §3.3 also shows the M1/M4
  invalid masses are *not* equal across spins for an asymmetric cell (`up` 0.18084 vs `dn` 0.15741 at
  `n = 128`) — which is a property of the segments, not a defect, and is why the criterion is on the
  *accepted* rate and the move table rather than on the proposal.
* **Independence.** Shares chains with V5. Independent of the kernel (V1).

### V7 — `U = 0` analytical limits

* **Reference.** At `U = 0` the two spin sectors decouple and the model is a **non-interacting**
  resonant level in a continuous flat band, whose occupancy is known in closed form:
  `n_sigma = int_{-D}^{D} de rho(eps) f(eps)` with `rho` the exact single-particle spectral density.
  Equivalently `M_loc^2 = 2 n(1-n)` with `n` the exact filling.
* **Pass criterion.** `M_loc^2` within the frozen statistical thresholds of the closed-form value;
  `l_{up∩dn}` consistent with `l_up l_dn / beta` (the factorization that holds only at `U = 0`), which
  is a *stronger* statement than the value of `M_loc^2`.
* **Instrument.** Chains. **Status.** **P7-A1.**
* **AGENTS.md constraint that applies.** *"Avoid `U = 0` when converting `x -> eps_d = -xU`. The `U=0`
  slice is a separate calculation."* At `U = 0` the map coordinate `x = -eps_d/U` is undefined, so this
  test is run as its **own** parameter point in physical units `(eps_d, U=0, Gamma, D, beta)`, never as
  a map cell.
* **Independence.** Depends on the kernel (V1) and the determinant (V2) but **not** on the interaction
  term of `rho`. A sign or factor error in `U l_{up∩dn}` alone would show up in V8 and not here, and a
  kernel error would show up in both. The pair {V7, V8} therefore isolates the interaction.

### V8 — Atomic-limit behaviour

* **Reference.** As `Gamma/U -> 0` at fixed `U`, `beta U`, the impurity decouples from the bath and
  the model reduces to a two-level system per spin: the exact atomic-limit occupancy and
  `M_loc^2` are elementary functions of `beta eps_d`, `beta U`. The leading `Gamma`-dependence is
  known analytically (a `Gamma/pi`-weighted integral), so the test has a *rate*, not only a limit.
* **Pass criterion.** At a ladder of small `Gamma/U` (with `U` and `beta U` fixed), the measured
  `n_sigma` and `M_loc^2` approach the atomic values with the predicted leading slope; the deviation
  from the atomic value scales as `Gamma/U`.
* **Instrument.** Chains. **Status.** **P7-A1.**
* **Independence.** Shares the kernel with V7 but isolates the *interaction*: V7 checks the
  non-interacting limit, V8 the decoupled limit. A defect in `U l_{up∩dn}` breaks V8 and not V7; a
  defect in the free Green's function breaks both.
* **Why this limit and not a strong-coupling expansion.** `Gamma -> 0` is the only corner where the
  *continuous* bath's answer is elementary without invoking Kondo physics. It cannot be replaced by
  the finite-bath solver, because at `Gamma -> 0` the four-level bath does not go to the same limit
  unless its levels are scaled too — which is a different model.

### V9 — Comparison against an established impurity solver

* **Reference.** An **independently written** solver for the same continuous flat-band AIM: a
  different CT-HYB implementation, NRG, or a numerically exact method. The four-level ED oracle is
  **excluded** by §0.
* **Pass criterion.** `M_loc^2` (the primary observable) agrees within the combined error bars at a
  small number of points spanning the map, with the comparison point set declared *before* the run and
  the disagreement statistic frozen *before* the run.
* **Instrument.** Chains + an external code. **Status.** **P7-A1, and gated**: it cannot be run until
  V1–V4 pass, because a disagreement would otherwise be unattributable between "our kernel", "our
  updates", and "their solver". This ordering is the lesson of the arm C / ED non-resolution.
* **Independence.** Independent of everything above *only if* the external solver shares no code.
  `tests/conftest.py` already encodes this principle for the old reference implementations
  ("the benchmark shares no code with the implementation"), and the same rule applies here.
* **Known limitation to record now.** The accepted cost ledger shows a **5.85x session factor**
  (replicated twice) between nominal and realised machine cost. Any V9 comparison must budget for it
  or it will report a spurious disagreement.

### V10 — Statistical convergence and independent-chain consistency

* **Reference.** Internal: the frozen `M1'` and `M2'` instruments. `M1'` compares chain means against
  the pooled mean with the covariance-carrying denominator; `M2'` is a **bootstrap p-value procedure,
  not a constant** (P6-L2's finding: a closed-form null over-states the p-value by 1.8–3.8x and the
  plateau rule selects for agreement).
* **Pass criterion.** `M2'` CERTIFIED, `M1'` PASS on the subtests with adequate exposure;
  `M1' order` may return **INCONCLUSIVE** and that is a statement about the instrument, not the
  physics.
* **Instrument.** Chains. **Status.** **P7-A1.**
* **Mandatory exposure.** P6-J/P6-L2 fixed the unit as the **excursion**, the chain as the replicate,
  and `m = 32 chains/arm`; P6-M found `M1' order` needs `2.42x`–`4.79x` the frozen exposure even at
  `m = 12`. **The number of chains, not their length, is the currency.** A continuum run must inherit
  `m >= 32` for any cell whose `M1' order` verdict is to be adjudicable, and must report the shortfall
  multiplicatively when it is not.
* **Independent-chain consistency is the *only* check here that does not need an external oracle**,
  which is why it must be in place *before* V9 — otherwise V9 has no way to distinguish a physics
  disagreement from an unconverged run.
* **Independence.** Shares chains with V5, V6. Independent of the kernel.

---

## 3. What the continuum invalidates, and the replacement instruments

| Accepted instrument | Why it cannot be used | Replacement |
|---|---|---|
| **Test D2** (exact transition matrix on `2^n` states) | state space uncountable; `_bits_of` uses `N_TAU` | analytic term-by-term proof + statistical stationarity (V3) |
| **`transitions()` enumeration** (`InsertRemoveMove`, `ShiftMove`, `SplitMergeMove`) | raises off-lattice by construction; enumerates `n_tau (n_tau - 1)` candidates | closed-form valid-mass integrals, cross-checked against the enumeration at `n = 48` (document 2 §3.3) |
| **P6-E2F `conjugation_identity`** | keyed on lattice bit strings (36-line scan, block F) | tolerance-canonicalised state key using `KINK_TOLERANCE`; `K.K` verified structurally, `|det DK|` verified numerically (document 2 §5.1) |
| **`lattice_kernel` tabulation** | snaps every proposal time to a multiple of `h` | `TauCache` with measured interpolation error (document 1 §3.3) |
| **Four-level ED oracle** | shares a 12 %/7.4 % rms `Delta(tau)` error with the sampler | the three reference classes of §0 |
| **`SpinConfig.__eq__` / `__hash__` as a state key** | bitwise, while `K(K(C))` differs by `2.7e-04 KINK_TOLERANCE` | tolerance canonicalisation at `KINK_TOLERANCE` |

---

## 4. Ordering, and what is a gate for what

1. **V1, V2, V4** — pure numerics, no chain, runnable now. **V1 and V4 already pass**; V2's
   closed-form half already passes.
2. **V3 analytic** — no chain, runnable now.
3. **V6 spin symmetry** — first chain-based test. Gate for V5.
4. **V3 numerical, V5, V7, V8, V10** — chain-based.
5. **V9 external solver** — last, and only after 1–4.

**Do not proceed to the next stage until the current stage passes** (AGENTS.md). In particular V9
before V10 would be the same mistake as reading arm C's ED agreement as resolution.

---

## 5. Limitations of this plan, stated now

1. **No reference has been identified for V9.** The plan names the *kind* of reference required and
   the exclusion of the ED oracle, but an actual independent solver is not yet available in this
   repository. **V9 is therefore BLOCKED at the reference-availability level, not at the
   implementation level**, and no P7-A1 run can complete the full plan without it. This is stated here
   rather than discovered later.
   The blockage is quantified in document 5 §6: the in-repo ED (`src/small_bath_ed.py`) builds a
   **dense** matrix of dimension `2^(2(N_b+1))`, so it has been used only at `N_b = 4` (`dim = 1024`)
   and cannot be pushed to the `N_b ~ 20` a converged continuous bath would need
   (`dim = 2^42`, `~1.5e26` bytes at double precision). A V9 reference is a *new development*, not a
   configuration change.
2. **V5 can be void** if the instrument is spin-asymmetric (§V5, §V6). The ordering in §4 exists for
   that reason.
3. **V10's exposure requirement is a cost, not a preference** — `m >= 32` chains per arm for an
   adjudicable `M1' order`. Any smaller run returns INCONCLUSIVE, and INCONCLUSIVE must not be
   reported as PASS. Document 5 prices this.
4. **Every threshold referenced here is frozen** (`C_MAX_CHAIN`, `Z_POOL_CRIT`, `REL_SD_CERTIFY_MAX`,
   `alpha_subtest = 0.025`, `alpha_stat = 0.0125`, `boot = 300`, `b = ceil(4 tau_hat)`). A continuum
   run must not re-tune them; if a threshold is found to be an instrument defect, that is a separate,
   documented finding (as M1's `hypot` denominator and M2's multiplicity error were in P6-L1/L2), and
   the re-derivation must be frozen before use.
