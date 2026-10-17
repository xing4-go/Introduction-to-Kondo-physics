# P1 stage report — atomic-limit reference implementation

**Scope authorised:** P1 only — the atomic-limit reference. No CT-HYB Monte Carlo sampler, no
determinant updates, no production parameter scans. Nothing in this stage samples anything.

**Decision: PASS** (§6), with one new finding (F5) and one measured conditioning limitation
(§5.1) that carry into later stages.

---

## 1. Files created / modified

### Created

| file | purpose |
|---|---|
| `src/model.py` | frozen `Parameters` record shared by all stages: `eps_d, U, beta, gamma, D, mu, h`; `x = -eps_d/U`, `y = U/gamma`; `from_scan_coordinates` refuses `y = 0` (never `U = 0` from `x`). |
| `src/atomic_exact.py` | **Path A** — closed-form statistical mechanics of the four-state impurity. Builds no matrix; imports nothing from Path B. |
| `src/atomic_matrix.py` | **Path B** — explicit 4×4 matrices in the occupation basis, every observable a trace. Imports nothing from Path A. |
| `src/matsubara.py` | Matsubara grids and the Fourier transforms. Statistics is explicit in every function name. |
| `src/small_bath_ed.py` | Exact diagonalisation oracle for the impurity plus a discrete bath (independent of both paths; **not** a CT-HYB component). |
| `tests/conftest.py` | `sys.path` insertion, the `ErrTracker` worst-case reporter, `assert_close`. |
| `tests/test_atomic_paths.py` | Test A — Path A vs Path B (8 tests). |
| `tests/test_atomic_limits.py` | Test A2 — mandatory physics limits (67 tests). |
| `tests/test_atomic_greens.py` | Test A3 — Green's-function verification (45 tests). |
| `tests/test_f2_endpoint.py` | Test A4 — F2 re-derivation and the five-way discrimination (16 tests). |
| `tools/f2_report.py` | Regenerates every table in `docs/P1_F2_investigation.md`. Not imported by `src`. |
| `docs/P1_F2_investigation.md` | The F2 derivation and evidence. |

### Modified

| file | change |
|---|---|
| `src/small_bath_ed.py` | Grouped-spectral rewrite of `EDResult`; chunked Matsubara sums; `delta_tau` antiperiodic single-level form; `log(0)` warning muted where a zero spectral weight is legitimate. |

`src/` imports no plotting library. `AGENTS.md` and `README.md` are updated to match the actual
P1 tree (see §6).

## 2. Mathematical formulas implemented

Atomic limit, basis `|0>, |up>, |dn>, |up dn>`, energies `E = (0, ε_d−h/2, ε_d+h/2, 2ε_d+U)`:

```
logZ_at      = logsumexp(-beta * E)                              (log domain throughout)
n_sigma      = exp(logaddexp(-beta E_sigma, -beta E_3) - logZ)   for sigma = up, dn
D_occ        = exp(-beta E_3 - logZ)
M_loc^2      = n_up + n_dn - 2 D_occ            <->  2 e^{-beta eps_d} / Z_at   (h = 0)
<S_z^2>      = M_loc^2 / 4
chi_loc      = beta <S_z^2>                      (atomic limit: [H, S_z] = 0)
C_zz(tau)    = <S_z^2>                           (atomic limit only, tau-independent)
G_sigma(tau) = -(1/Z)[ e^{-tau E_sigma} + e^{-beta E_-sigma} e^{-tau(E_sigma+U)} ],  0 < tau < beta
G_sigma(iwn) = (1-n_-sigma)/(iwn - E_sigma) + n_-sigma/(iwn - E_sigma - U)
```

Endpoint convention for `G`, fixed and documented in the module docstring: the function lives on
the **closed** interval `[0, β]` with the analytic branch (right limit at 0, left limit at β) and
is extended by `G(τ+β) = -G(τ)`. An exact non-zero multiple of `β` is evaluated as the *left*
limit. The naive "reduce to `[0,β)` then multiply by `(-1)^floor(τ/β)`" returns the right limit at
every wrap and is off by exactly 1 at `τ = β`; that was the first version and the matrix path
caught it.

ED oracle (dimension `2^(2(N_b+1))`, dense): `E, Uvec = eigh(H)`, all `τ`- and Matsubara-dependent
quantities from a **grouped spectral representation** — pairs `(m,n)` grouped by `Δ = E_n − E_m`
with weights summed, so an arbitrary `τ` grid costs a few hundred flops instead of a dense
`dim²` product, and `chi_loc` is exact rather than quadrature. One weight `w_m B_mn` serves both
kernels: `e^{−τΔ}` in imaginary time and `(1+e^{−βΔ})/(iω−Δ)` at Matsubara frequencies, using
`w_m(1+e^{−βΔ}) = w_m + w_n`.

## 3. Tests executed

```
$ python -m pytest tests -q
135 passed, 1 skipped in 1.38s
```

The single skip is `test_particle_hole_case_is_exactly_zero` on the deliberately
particle–hole-*asymmetric* oracle, where the test does not apply.

### 3.1 Test A — Path A vs Path B, worst case over every grid point

Tolerances were declared before the first run: `RTOL = 1e-12`, `ATOL = 1e-13` (observables);
`1e-11` for `logZ`. Justification: every operation is on 4-state objects, where `logsumexp` over
four terms and `expm` of a 4×4 are accurate to a few ulp, so a ratio of traces carries ~1e-15
relative error; `1e-12` leaves three decades of headroom and is still far too tight to pass if
either path had an algebraic slip.

| comparison | points | `max\|abs\|` | `max\|rel\|` (where resolved) |
|---|---|---|---|
| thermodynamics (logZ, n_σ, D_occ, M_loc², ⟨S_z²⟩, χ, ⟨S_z⟩) | 1120 | **2.97e−14** | 1.44e−06 † |
| fielded thermodynamics (`h = 0, ±0.3, −0.7`) | 360 | 3.31e−15 | 1.20e−11 |
| `C_zz(τ)` | 1260 | 1.48e−15 | 1.44e−06 † |
| `G_sigma(τ)` on `[0, β]` | 2520 | 2.89e−15 | 2.89e−15 |
| `G_sigma(iω_n)`, `n = −6…6` | 7280 | 4.00e−15 | 1.09e−14 |
| `chi_loc` vs `∫₀^β C_zz dτ` (trapezoid) | 3 | 8.67e−19 | 2.72e−16 |

† See §5.1: the two relative-error entries above `1e−11` come from parameter points where the
observable is itself a small difference of `O(1)` quantities. The *absolute* error stays at the
round-off floor everywhere.

### 3.2 Test A2 — mandatory physics limits (67 tests)

| limit | statement checked | worst residual |
|---|---|---|
| `U = 0` | `n_σ = 1/(1+e^{βε_d})`; `D_occ = n_σ²`; `M_loc² = 2n(1−n)`; `χ = βn(1−n)/2`; `⟨S_z⟩ = 0` | ≤ 1e−13 |
| `U = 0` identity (4.2) | exact on `0<τ<β` **and** at `τ = 0` from the one-sided limits | ≤ 1e−13 |
| particle–hole symmetry | `n_σ = 1/2` exactly for `U ∈ {0.5…8}`, `β ∈ {0.5…30}`; `D_occ = 1/(2(1+e^{βU/2}))`; `M_loc² = 1/(1+e^{−βU/2})`; `C_zz(0)=C_zz(β)=⟨S_z²⟩` | ≤ 1e−14 |
| empty orbital (`ε_d = +50`) | `n_σ, D_occ, M_loc², χ → 0`; `G(0⁺) → −1`, `G(β⁻) → 0`, `G(τ) → −e^{−ε_dτ}` | ≤ 1e−15 |
| doubly occupied (`ε_d = −100`) | `n_σ, D_occ → 1`; `M_loc² → 0`; `G(0⁺) → 0`, `G(β⁻) → −1` | ≤ 1e−15 |
| local moment (`ε_d = −U/2`, `βU ⩾ 240`) | `M_loc² → 1`, `⟨S_z²⟩ → 1/4`, `χ → β/4`, `D_occ → 0` | ≤ 1e−12 ᵃ |
| high temperature (`β = 1e−7`) | `n_σ → 1/2`, `D_occ → 1/4`, `M_loc² → 1/2`, `⟨S_z²⟩ → 1/8`, `χ → β/8` | ≤ 1e−6 ᵇ |
| low temperature (`β = 200`, p-h) | `D_occ → 0`, `M_loc² → 1` | ≤ 1e−12 ᵃ |
| low temperature (`β = 200`, `U = 0`) | `ε_d<0`: ground state is `|up dn>`, `n_σ → 1`; `ε_d>0`: `n_σ → 0`; `ε_d=0`: all degenerate, `n_σ = 1/2`, `M_loc² = 1/2` | ≤ 1e−14 |

ᵃ `LOGSUMEXP_ATOL = 1e−12`, set by the round-off of the log-domain exponent, not by the physics:
the physics residual is `e^{−βU/2}` (down to `e^{−600}`, i.e. exactly zero in double precision),
but `logsumexp` over arguments of size `βE ~ 600` carries absolute error `~600·2⁻⁵² ~ 1.3e−13`,
and exponentiating turns that into the same *relative* error. A quantity scaling with `β`
(`χ = β⟨S_z²⟩`) is tested against `β·LOGSUMEXP_ATOL`.

ᵇ `1e−6 = β × 10` at `β = 1e−7` — the predicted `O(β)` size of the correction, not a tuned value.

### 3.3 Test A3 — Green's-function verification (45 tests)

| check | tolerance | result |
|---|---|---|
| antiperiodicity `G(τ+β) = −G(τ)`, shifts `±1, ±2` | 1e−13 | ≤ 1e−13 |
| equal-time limits `G(0⁺) = −(1−n_{−σ})`, `G(β⁻) = −n_{−σ}` | 1e−13 | exact to round-off |
| spectral sum rule `G(0⁺) − G(0⁻) = −1` | 1e−13 | exact to round-off (both paths) |
| high-frequency `iωG → 1` | `1.5(\|E+nU\|/\|ω\| + \|E²+2nEU+nU²\|/\|ω\|²)` | within the derived bound |
| high-frequency `(iω)²(G − 1/iω) → E_σ + U n_{−σ}` | `1.5\|E²+2nEU+nU²\|/\|ω\|` | within bound, decays as `1/ω` |
| Lehmann (B) vs closed two-pole (A) | 1e−13 | ≤ 1e−13 |
| `G(−iω) = conj(G(iω))` | 1e−15 | ≤ 1e−15 |
| truncated fermionic series at the jump → `n_σ − ½` | 5e−4 at `M = 2000` | converged |
| interior reconstruction vs direct matrix path | 5e−3 at `M = 2000` | converged |

The asymptotic bounds are *derived* from the `1/z` expansion of the two-pole form, not compared
between two implementations, so there is nothing to tune. The first-moment bound carries both
orders because `E + nU` vanishes identically at e.g. `ε_d = −1, U = 2` with `n = 1/2`.

### 3.4 Test A4 — F2 (16 tests)

Full detail in `docs/P1_F2_investigation.md`. Summary of the verdict:

| candidate | verdict |
|---|---|
| (a) Matsubara truncation | **NO** — the defect converges to `−1/8`, a non-zero limit |
| (b) missing high-frequency weight | **NO** — the sum rule is saturated to 1e−14 |
| (c) incorrect Fourier reconstruction | **YES** — bosonic observable through a truncated fermionic series |
| (d) contact-term convention | **NO** — exact `G` satisfies the identity at `τ = 0` to 5e−15 |
| (e) genuine discontinuity in `C_zz` | **NO** — `C_zz(0) = C_zz(β) = ⟨S_z²⟩` to 2.8e−17 |

## 4. Numerical results and discrepancies

**F2 is resolved, and P0's mechanism is confirmed** — candidate (c), with these additions:

* the defect is exactly **`−1/8`** at `U = 0`, independent of `n`, `β`, `Γ` and `M`. Derivation:
  the Dirichlet partial sum gives `G_M(0) → (G(0⁺)+G(0⁻))/2 = n − ½`, so
  `−½G_M(0)² → −½(n−½)²`, against an exact `½n(1−n)`; the difference is
  `−½[(n−½)² + n(1−n)] = −½·¼ = −1/8`. Measured: `−0.125000000` at every `M` for `n = ½`;
  `−0.11419 → −0.12498` as `M: 10 → 4000` for `n = 0.843277921`.
* the same mechanism holds with a bath and `U > 0`: `G_M(0)` reaches `−0.093939564` at
  `M = 8000`, approaching the jump midpoint `n − ½ = −0.093959326`, and the truncated product
  `−½G_M(0)²` converges to `−0.004412321` against the predicted limit
  `−½(n−½)² = −0.004414177` — **not** to `⟨S_z²⟩ = 0.159779868`.
* the correct (bosonic) reconstruction converges from the same data: error
  `−1.82e−02 → −2.50e−05` as `M: 10 → 8000`.

**New finding F5 — identity (4.2) is a `U = 0` identity.** Measured with exact diagonalisation on
the open interval, `D = 2`, `Γ = 1`, `β = 10`:

| `U` | ratio `max\|(4.2) − C_zz\| / max\|C_zz\|` |
|---|---|
| 0.0 | **1.2e−14** |
| 1.0 | 1.8e−01 |
| 2.0 | 5.7e−01 |
| 4.0 | 7.0e−01 |

Spec §4.2 is the non-interacting section, so this is consistent with the spec — but the formula
has been quoted in planning without its `U = 0` qualifier. Using it to build a `τ`-resolved
`C_zz` estimator at `U > 0` would be wrong by up to 70 %, far exceeding the endpoint artifact
that motivated F2. `C_zz` must be measured from the bosonic correlator or binned in `τ` directly.
(This does not conflict with F3, which refuted a missing *constant* in the endpoint value;
F5 is about where the identity applies at all.)

### 4.1 Reconciliation of the F2 document against its generator

`docs/P1_F2_investigation.md` claims to be reproducible from `python tools/f2_report.py`. That
claim was tested by re-running the generator and comparing it line by line against the document,
and **four defects were found** — three transcription errors in the document, and one gap in the
generator itself:

| location | transcribed | regenerated | action |
|---|---|---|---|
| §3.3 asymmetric table, last row | labelled `M = 4000` carrying the `M = 8000` values | `M=4000 → +0.343189276 / −0.124969574`; the quoted pair belongs to `M = 8000` | label and value corrected; the missing `M = 4000` row restored |
| §3.4 bosonic reconstruction, `M = 4000` | `−6.66e−05` | `−4.99e−05` | corrected |
| §3.2 asymmetric endpoint, last line | `diff = −1.3e−15` | `diff = +4.9e−15` | corrected (sign and magnitude) |
| §3.5 interacting-continuity table | not produced by the generator at all | — | generator extended with an `interacting_continuity()` section; the two rows are now regenerated, and the underlying values were verified by hand first (`0.172286703759`, `0.159779868492`, `\|Δ\| = 2.78e−17`, `χ_loc = 0.715791146434` for `ε_d = −1`) |

The first three were in the transcription, not in the code. The fourth was a real gap: the `§3.5`
"measured, `N_b = 4`" table and the `0.715791146434` figure had no generator behind them, so the
document's blanket "every table below is regenerated" was false as written. The generator now
covers them, and the document's header has been narrowed to say what the *tests* pin (the `U = 0`,
`N_b = 2` oracle) as distinct from what the *generator* pins (everything, including the
coupled-bath `U > 0` rows).

Every other figure in the document now regenerates exactly — verified row by row, including all
six `M` rows of the particle–hole table, all six of the corrected asymmetric table, the
`C_zz(0) = C_zz(β) = ⟨S_z²⟩` rows, the `U`-dependence table of §3.1, and the interacting `N_b = 4`
rows at `M = 10, 1000, 8000` (`G_M(0) = −0.093939564`, `−½G_M(0)² = −0.004412321` against the
predicted limit `−0.004414177`). The `−1/8` conclusion is untouched — the corrected entries are
intermediate approach values, all still converging to `−0.125`.

One physics clarification was added to §3.5 at the same time, because it is exactly the kind of
statement that gets "fixed" into a bug later: with a bath coupled, the **impurity** `S_z` is not
conserved (only the total, bath included, is), so `C_zz(τ)` genuinely decays and
`χ_loc ≠ β⟨S_z²⟩` — measured `0.7158` against `1.5978`. `χ_loc = β⟨S_z²⟩` is an *atomic-limit*
identity. `C_zz(0) = C_zz(β) = ⟨S_z²⟩` does survive, being a property of any bosonic correlator,
and it is the sole justification for the endpoint convention.

## 5. Known limitations

### 5.1 Path A loses `M_loc²` when it is below the round-off floor

`atomic_exact.local_moment_squared` evaluates `n_up + n_dn − 2 D_occ`, a difference of `O(1)`
terms. When the true value falls below the round-off floor of those terms — deep in the empty or
doubly-occupied regime — the cancellation destroys it. Measured at `ε_d = −2, U = 0, β = 20`,
where the exact value is `M_loc² = 2e^{−βε_d}/Z_at = 8.4967e−18`:

```
Path A (closed form, difference)  :  0.0                    <-- lost to cancellation
Path B (matrix, operator square)  :  8.49670851058317774e−18
closed form 2e^{−βε_d}/Z_at       :  8.49670851058317928e−18
```

(The same quantity degrades smoothly rather than catastrophically as the floor is approached:
`β = 14` gives Path A `1.378453e−12` against the closed form `1.382880e−12`, a relative error of
`3.2e−03`; `β = 10` gives `4.122313e−09` against `4.122307e−09`, `1.4e−06`. Path A does not
merely lose the last digit — it loses *relative* accuracy in proportion to how far below the
floor the answer sits.)

This is the origin of the worst *relative* error in §3.1, `1.44e−06`, at
`M_loc²(−2.0, 0.0, 10.0)`: got `4.122313157495228e−09`, ref `4.122307227883699e−09`, absolute
difference `5.9e−15` — i.e. the round-off floor of the `O(1)` terms, not a physics error. The
worst *absolute* error, `2.97e−14`, is at `χ_loc(−2.0, 1.0, 20.0)`, where the value itself is
only `2.06e−08` and the two errors are the same effect. **The declared `ATOL = 1e−13` absorbs
all of it and every test passes**, but these points are not well-conditioned, and the acceptance
criterion ("to near machine precision **where numerically well-conditioned**") is met only
because the absolute term excludes them from the relative comparison.

The remedy is available and is the spec's own better-conditioned closed form at `h = 0`,
`M_loc² = 2 e^{−βε_d}/Z_at`. It was **not** applied in this stage, deliberately: the grid and
tolerances were fixed before the run, and changing a reference formula after seeing the results is
exactly what the AGENTS.md rule forbids. **Recommendation for P4:** use the closed form for the
`h = 0` observables (`M_loc²`, `⟨S_z²⟩`, `χ_loc`), and keep the difference form only for `h ≠ 0`,
with a dedicated conditioning test. Recorded here so it cannot be forgotten.

### 5.2 `expm` underflow in Path B

Path B forms `expm(−βH')`. Once `β ×` spectral width exceeds ~700 the excited weights underflow
to exactly zero and the small occupations are lost. The comparison is therefore restricted to
`β ≤ 20` with width `≤ 8` (`β·width ≤ 160`), and the extreme-`β` limits in §3.2 are asserted
against Path A only. This is a property of the matrix exponential, not a discrepancy.

### 5.3 Discrete bath versus continuum

The Gauss–Legendre bath in `small_bath_ed` reproduces the continuum `Δ(iω)` poorly at small
`|ω|` (relative error up to ~110 % at `|ω| = π/β`, falling to ~1e−8 at large `|ω|`). This is
harmless for the tests here because Test F will feed the solver *the identical* discrete `Δ`, with
no interpolation or refitting, and F2 does not depend on `Δ` at all. It would matter if the ED
bath were used to represent the continuum kernel for a different purpose.

### 5.4 The impurity `S_z` is not conserved once a bath is coupled

Worth recording now, because it is a trap that reads like a bug and is not one. In the **atomic
limit** `S_z` commutes with `H`, so `C_zz(τ) = ⟨S_z²⟩` is constant and `χ_loc = β⟨S_z²⟩`. As soon
as the bath is coupled, only the *total* `S_z` (bath included) is conserved: the impurity spin
fluctuates through `H_hyb`. Measured in the ED oracle at `ε_d = 0, U = 0, β = 10, N_b = 2`,
where `⟨S_z²⟩ = 0.125` and `β⟨S_z²⟩ = 1.25`:

```
Delta = +1.6145  w/Z = 6.25e-02          Czz(0)  = 0.125000000000
Delta = ~0       w/Z = 3.27e-02          Czz(b/2)= 0.032746523
Delta = +3.2290  w/Z = 2.98e-02          Czz(b)  = 0.125000000000
                                         chi_loc = 0.422931859907
```

`C_zz(τ)` decays from `0.125` at the endpoints to `0.0327` at `τ = β/2`, and `χ_loc ≠ β⟨S_z²⟩`
(`0.4229` against `1.25`). Both facts are correct physics. **The P4 observables must not assume
the atomic-limit identities**: `⟨S_z²⟩` is an *instantaneous* equal-time average,
`C_zz(τ)` is its time-displaced correlator, and `χ_loc = ∫₀^β C_zz dτ` equals neither
`β⟨S_z²⟩` nor `M_loc²/4 · β` once `Δ(τ) ≠ 0`. This is the same distinction the spec draws
between HF polarization, the instantaneous local moment and the local spin susceptibility.

`C_zz(0) = C_zz(β) = ⟨S_z²⟩` does survive — it is a property of any bosonic correlator — and it
remains the sole justification for the endpoint convention.

### 5.5 O1, O2, O3 remain open

The three open items from P0 are **not** resolved and are not marked resolved. They concern the
sampler's weight, move set and detailed balance, none of which exists yet. They require
sampler-level tests (P2/P3) and cannot be closed by anything in this stage.

### 5.6 Nothing here validates the Monte Carlo weight

Every test in P1 validates closed forms, matrix traces, and one independent ED oracle. **None of
them touches a CT-HYB configuration weight, a proposal density, or an acceptance ratio.** A
passing P1 says the *benchmarks* are right; it says nothing about the sampler.

## 6. Decision

**PASS.**

* All 135 tests pass, and the single skip is a test that does not apply to its parameter point.
* Path A and Path B — which share no code — agree to `2.97e−14` absolute worst case over 12 540
  comparisons, with the relative error at `~1e−14` except at the explicitly identified
  cancellation-limited points of §5.1.
* Every mandatory physics limit in the authorised scope holds at or near machine precision.
* F2 was re-derived without assuming P0's explanation, with a mathematical derivation and
  numerical evidence, and decided between all five candidates: **(c)**, as P0 said, now with the
  sharp `−1/8` law.
* Four of the discrepancies found during the run were **errors in the tests, not in the
  implementation** — the empty-orbital `G(0⁺) → −1`, the `U = 0` low-temperature ground state
  (`|up dn>`, not the doublet), the degenerate-`ε_d = 0` moment, and the `G(β⁻)` sign in the
  endpoint identity. Each was corrected in the *test*, on the physics, and the implementation was
  not touched to make a test pass. The one genuine implementation defect found (the wrong
  `G(τ)` closed form carried from P0) was caught by Path B and fixed in Path A in line with the
  independently verified form.
* New finding **F5** (identity (4.2) is `U = 0`-only) is recorded and carried forward.
* The F2 document was diffed against a fresh run of its own generator and the claim of
  reproducibility made true: three transcribed figures corrected and one table the generator did
  not produce added to it (§4.1). This is the same discipline the hard rules demand of a
  benchmark, applied to the report itself.
* Known limitation **§5.1** (Path A cancellation) is measured, explained, and given a concrete
  remedy for P4. Known trap **§5.4** (the impurity `S_z` is not conserved with a bath, so
  `χ_loc ≠ β⟨S_z²⟩` there) is recorded with numbers before it can be mistaken for a bug in P4.

**One thing this PASS does not say.** Nothing in P1 exercises a configuration weight, a proposal
density or an acceptance ratio, and O1–O3 stay open (§5.5, §5.6). The PASS covers the reference
implementation only.

**Not proceeding to P2.** The P2 scope in `AGENTS.md` (`hybridization.py`, `determinant.py` and
Tests B0, B1a, B2, B2b, B3, F1) is proposed there, not authorised here. Awaiting review of this
report.
