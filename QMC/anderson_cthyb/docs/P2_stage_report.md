# P2 stage report — hybridization kernel and determinant conventions

Status: **PASS** (see §6).  Stage scope: `src/hybridization.py`, `src/determinant.py`, and the
three P2 test modules B0, B1a, B2/B2b/B3/F1 — plus finding **F8**, discovered while validating
B3 and recorded in §4/§5.

Final counts: **229 passed, 1 skipped in 89.69 s** for the whole suite; the P2 kernel module
alone is **71 passed in 79.71 s**, slowest single test `6.94 s`.

Chronology and intermediate evidence: `docs/OVERNIGHT_PROGRESS.md`.  This report is the
consolidated record in the six-point format required by `AGENTS.md`.

---

## 1. Files created or modified

| File | Status | Purpose |
|---|---|---|
| `tools/p2_reference.py` | **created** (~570 lines) | Independent reference quantities for every P2 test |
| `tests/conftest.py` | modified | Added the `TOOLS` sys.path entry beside `SRC` |
| `tests/test_expansion_determinant.py` | **created** | Test B0 — expansion determinant, 11 tests |
| `tests/test_product_formula.py` | **created** | Test B1a — product formula (4.1), 12 tests |
| `tests/test_hybridization_kernel.py` | **created** | Tests B2, B2b, B3, F1 regression, F8, 71 tests |
| `docs/OVERNIGHT_PROGRESS.md` | **created** | Chronological record |
| `docs/P2_stage_report.md` | **created** | This file |

`src/hybridization.py` and `src/determinant.py` were **not modified**.  The validated P1
reference is untouched: no file under `src/` changed during P2.  No file outside
`anderson_cthyb/` was read or written.

`tools/` is deliberately *not* `src/`.  The reference module is imported by the tests as a
separate top-level module, so "the benchmark shares no code with the implementation" is
checkable by reading the import graph rather than by trusting a comment.  Nothing in
`p2_reference.py` imports anything from `src/`.

**Git is not available** in this working tree (`Is a git repository: false`), so no commit was
made and none could be.  Every milestone is recorded by file and by the numbers below.

## 2. Mathematical formulas implemented

No new *solver* formula was added in P2 — `hybridization.py` and `determinant.py` are the P1
implementations being validated.  What P2 added is reference mathematics and tests:

**(a) Fourier pair, spec (2.1)–(2.2).**  Verified, not assumed:
`Delta(i w_n) = -i Gamma sgn(w_n)[1 - (2/pi) arctan(|w_n|/D)]` against
`int_0^beta dtau e^{i w_n tau} Delta_num(tau)` computed from the sampled kernel.

**(b) The exact reduction behind the B2 quadrature.**  Not used in the test — the test
integrates the sampled kernel numerically on purpose — but it is what fixes the reference value
and it is worth recording:

    int_0^beta dtau e^{i w_n tau} Delta(tau)
      = -(Gamma/pi) int_{-D}^{D} d eps [1/(1+e^{-beta eps})]
            * int_0^beta dtau e^{(i w_n - eps) tau}
      = -(Gamma/pi) int_{-D}^{D} d eps [1/(1+e^{-beta eps})]
            * (e^{(i w_n - eps) beta} - 1)/(i w_n - eps)

and since `e^{i w_n beta} = e^{i(2n+1)pi} = -1` the numerator is `-(1 + e^{-beta eps})`, which
cancels the Fermi factor **exactly**, leaving `(Gamma/pi) int_{-D}^{D} d eps/(i w_n - eps)
= (Gamma/pi) ln((i w_n + D)/(i w_n - D))`.  So the Fermi function drops out of the Fourier
transform entirely — the reason the Matsubara kernel is far better conditioned than the
`tau`-space one, and the reason an ungraded `tau` quadrature can fail while `matsubara` is
exact.

**(c) The `tau`-space forms.**  (2.4), `Delta(tau) = -(Gamma/pi) int_0^D du
(e^{-u tau} + e^{-u(beta-tau)})/(1+e^{-beta u})`, with the two halves routed through one routine
`I(y) = (1 - e^{-yD})/y - J(y)` so the truncation cancels between them; (2.3) evaluated
independently in the `eps` variable with a per-half substitution `z = eps y`.

**(d) The `D -> infinity` limit.**  Digamma closed form
`Delta(tau) = -(Gamma/(2 pi beta))[psi((1+z)/2) - psi(z/2) + psi((2-z)/2) - psi((1-z)/2)]`,
`z = tau/beta`, versus the Euler-accelerated alternating series
`S(a) = sum_k (-1)^k/(a+k)`, `S = sum_j (Delta^j a_0)/2^{j+1}`.

**(e) Measure factors and the atomic correlator** (Test B0).  `h(tau,tau') = G(tau' - tau)` with
`g0(tau) = -e^{-eps_d tau}/(1+e^{-beta eps_d})` antiperiodic; `T_1 = beta int_0^beta dt
Delta(t) h(t) = sum_n F_n = E_1`; `F_3 = sum_n F_n^2`; `A_2 = 2 T_1^2 - 2 F_3 = 4 E_2`.

**(f) Product formula** (Test B1a).  `Z/Z_bath = [prod_n (1 - g0(i w_n) Delta(i w_n))]^2`, with
the analytic tail `sum_{|n|>=N} F_n = -S_1 sum omega_n^{-2k}`,
`S_1 = sum_k V_k^2`, and
`sum_{|n|>=N} omega_n^{-2k} = 2(beta/pi)^{2k}[(1-2^{-2k}) zeta(2k) - sum_{j<N}(2j+1)^{-2k}]`.

**(g) The B2 quadrature mesh** (`p2_reference.fourier_mesh`).  Geometric head grown to a panel
width of one sixteenth of the fastest period, then uniform panels of that width.  See §4 for why
this construction is `D`-independent and why the naive alternatives fail.

## 3. Tests executed

Run with `python -m pytest tests/` from `anderson_cthyb/`.

### New P2 modules

| Module | Tests | Result |
|---|---|---|
| `tests/test_expansion_determinant.py` (B0) | 11 | all pass |
| `tests/test_product_formula.py` (B1a) | 12 | all pass |
| `tests/test_hybridization_kernel.py` (B2/B2b/B3/F1/F8) | 71 | all pass |

`test_hybridization_kernel.py` breaks down as 9 (B2 Fourier) + 9 (B2 purely imaginary) + 9
((2.3) vs (2.4)) + 8 (B2b layer resolved) + 1 (B2b macroscopic growth) + 8 (B2b conditioning) +
8 (F1 threshold band) + 1 (F1 growth at fixed `n`) + 1 (F1 `tau`-dependence) + 9 (B3 symmetry) +
3 (B3 endpoints) + 2 (B3 `D -> infinity`) + 2 (B3 discrete bath) + 1 (F8) = 71.

Counts are `--collect-only` totals *after* parametrisation, not the number of test functions.

### Regression suite

The P1 baseline recorded before P2 began was **135 passed, 1 skipped** (136 collected: 45 + 67 +
8 + 16 = `test_atomic_greens`, `test_atomic_limits`, `test_atomic_paths`, `test_f2_endpoint`).

Full suite after the new modules, run as `python -m pytest -o addopts="" -q` from
`anderson_cthyb/`:

```
229 passed, 1 skipped in 89.69s (0:01:29)
```

230 collected = 136 P1 + 11 + 12 + 71.  The P1 baseline is preserved exactly; no P1 test changed
status.  (`pyproject.toml` sets `addopts = "-q"`, so a bare `-q` on the command line becomes
`-qq` and *suppresses the summary line* — the count above is from a run with `addopts` cleared.)

Kernel module alone: **71 passed in 79.71 s**, slowest test `6.94 s`
(`test_f8_high_order_gauss_legendre_rule_accuracy`).  The module previously failed to complete
within 35 minutes; that observation is recorded honestly in §5.2 — it could not be reproduced and
its cause was not established, so no mechanism is claimed for it.

## 4. Numerical results and uncertainties

All quantities here are deterministic quadrature or exact linear algebra — there are no Monte
Carlo estimates in P2, so no statistical uncertainties apply.  Discretisation error is reported
as the measured maximum over the stated grid, with the grid given.

### B2 — the Fourier pair (target: absolute error < 1e-10)

Worst absolute error over `n = -50..50` for all nine `(beta Gamma, D/Gamma)` combinations:

| `beta` | `D/Gamma = 2` | `10` | `1000` |
|---|---|---|---|
| 5 | 5.9e-15 | 5.5e-15 | 4.8e-14 |
| 20 | 5.2e-15 | 4.8e-14 | 1.2e-13 |
| 100 | 2.9e-14 | 3.1e-14 | **6.3e-13** |

At 32 panels per period: worst 7.1e-13.  Refining *increases* the error, so both lie at the
round-off floor of a ~300k-point sum, not at a quadrature limit.  Margin to the spec's `1e-10`:
**158x**.  The mandatory `D/Gamma = 1000` column is included at every `beta`.

Cross-checks made at the same time: the quadrature against the *implemented* `matsubara` (the
pair the solver uses); the quadrature against the spec's printed (2.1) evaluated independently
in `p2_reference` (agreement **exactly 0**, i.e. `matsubara` is literally (2.1)); and two meshes
against each other (worst 4.6e-13), which is what makes the first two credible.

`Re Delta(i w_n)` from the closed form is **exactly 0.0** (asserted as an equality).  From the
quadrature it is `6.3e-13/|Delta| ~ 6.3e-13` relative — the quadrature's own error, not a real
part.

### B2 — forms (2.3) and (2.4) (target: < 1e-10)

Worst absolute difference over 16 points spanning both ends of `[0, beta]`, nine combinations:
**1.137e-13** (relative 2.4e-15).  Margin: 880x.

### B2b — the ungraded rule, demonstrated to fail

The B2b tests run on the same eight-case grid as the F1 table below.  At a fixed 32 nodes:

| `beta` | `D` | `D*min(tau,beta-tau)` at `tau=1e-6 beta` | rel. error there | rel. error at `0.45 beta` |
|---|---|---|---|---|
| 5 | 2 | 1.0e-05 | 1.7e-16 | 5.5e-16 |
| 5 | 10 | 5.0e-05 | — | — |
| 5 | 100 | 5.0e-04 | 8.5e-11 | 4.2e-03 |
| 5 | 1000 | 5.0e-03 | 2.8e-10 | 1.0e+00 * |
| 20 | 20 | 4.0e-04 | 5.4e-11 | — |
| 20 | 200 | 4.0e-03 | 2.5e-10 | — |
| 100 | 1000 | 1.0e-01 | 1.7e-11 | 1.0e+00 |

(* the `1.0e+00` values are the `beta = 100`, `D = 1000` case, quoted as the independent
demonstration the test asserts: relative error exactly `1.0`, i.e. a completely wrong answer.)

So the ungraded rule is at `1e-8` or better where the layer is resolved — measured worst
`2.8e-10` over the eight cases — and **`O(1)` wrong** where it is not.  That is a wrong answer,
not a tolerance shortfall, which is what makes the graded production path a requirement.

It also recovers the production value when refined, with the node count **scaled to the case**
(`n = ceil(6 sqrt(beta D))`, the top of the F1 band): worst `3.05e-09` over the eight cases,
asserted `< 1e-8`.  That is what makes F1 a statement about *conditioning* rather than about two
rules disagreeing on the physics.

The `(100, 1000)` case deserves a caveat: its error is **flat** beyond `n ~ 1536` and wobbles
rather than falling — `1.8e-09` at `n = 1536`, `2.0e-09` at `2048`, `4.0e-09` at `4096`,
`5.0e-09` at `8192`.  It sits at the accuracy floor of the single high-order rule, which is
finding F8 (§4, F8) rather than a tolerance shortfall; a fixed 4096-node assertion was therefore
replaced by the scaled one, and the `3.05e-09` margin over `1e-8` is real but not orders of
magnitude.  Claiming more would be claiming accuracy the arithmetic does not have.

### F1 regression — the ungraded threshold

`n*(tau) = C(tau) sqrt(beta D)`, `C(beta/2) = 4.08 +/- 0.02` over `beta D` from 10 to 1e5:

| `beta` | `D` | `beta D` | `n*(beta/2)` | `n*/sqrt(beta D)` |
|---|---|---|---|---|
| 5 | 2 | 10 | 12 | 3.79 |
| 5 | 10 | 50 | 27 | 3.82 |
| 5 | 100 | 500 | 91 | 4.07 |
| 5 | 1000 | 5000 | 289 | 4.09 |
| 20 | 20 | 400 | 82 | 4.10 |
| 20 | 200 | 4000 | 258 | 4.08 |
| 100 | 100 | 10000 | 409 | 4.09 |
| 100 | 1000 | 100000 | 1294 | 4.09 |

Test band `[3.0, 6.0]`, asserted by **evaluation** (must fail at `3 sqrt(beta D)`, must succeed at
`6 sqrt(beta D)`) rather than by inverting the threshold — the inverted table above came from a
one-off bisection diagnostic.  Measured on the eight cases: the fail-side errors are remarkably
uniform, `1.2e-06` to `1.5e-06`, and the pass-side errors run `5.7e-14` to `3.1e-09`.  The
alternatives the band excludes: a threshold independent of `beta D` would give a ratio falling as
`1/sqrt(beta D)` (0.32 at the top of the range); a threshold linear in `beta D` — what comes from
placing the crossover at `u ~ 1/D` rather than `u ~ 1/beta` — would give a ratio rising as
`sqrt(beta D)` (316).

The band test covers four decades of `beta D` at once, so it already excludes a constant absolute
threshold; a separate one-line test states the same thing at *fixed* `n`, because the cheapest way
to be wrong about F1 is to believe the ungraded rule can be rescued by a constant `N_b`.  At
`n = 50`: `beta D = 10` gives `1.8e-15`, `beta D = 1e5` gives relative error exactly `1.0`.

### B3 — structural limits

* `|Delta(tau) - Delta(beta - tau)|`: bounded by `|Delta'(tau)| * ulp(beta) / 2` with slack 4,
  over 112 points (8 combinations x 14 `tau/beta` values from `1e-7` to `0.5`).  Measured
  `|sym| / bound <= 0.84` everywhere — at least a factor `4.7` of headroom — and **exactly `0.0`**
  at every point with `tau D >= 500`.  Worst absolute residual `1.3e-12` (at `tau D = 5`).
* `|Delta(tau + beta) + Delta(tau)|`: **bit-identical to the symmetry residual** in every
  combination, asserted as such.  This is a structural check — both relations come from the one
  `_wrap` — and it replaces the earlier, wrong statement that the antiperiodic relation involves
  "no argument perturbation".
* Endpoints: `Delta(0+) = Delta(beta-) = -(Gamma/pi)D`, `Delta(0-) = +(Gamma/pi)D`, jump
  `-2DGamma/pi`.  `endpoint`, `endpoint_left`, `jump` are asserted as **exact** equalities;
  `tau(0)`, `tau(beta)`, `tau(-1e-300)` at `1e-12`–`1e-14` relative.
* `D -> infinity` at `D = 2000 Gamma`: digamma form vs (2.4) `1.2e-13` (`beta=5`), `3.5e-13`
  (`beta=20`); Euler-accelerated series vs (2.4) `1.1e-13`, `3.6e-13`.  Target `1e-8`; the two
  independent `D = infinity` evaluations also check each other.
* Discrete bath `sum_k |V_k|^2 G_k(tau)`: the error follows
  `exp(-2 N_b pi / (beta D))` — measured `err / predicted` is `0.46` to `0.90` at
  `beta D = 10, 50, 500, 400` over `N_b = 16 .. 256`, wherever the error is above the rule's
  accuracy floor.  At `beta = 5`, `D = 2` the spec's `N_b = 64` gives `4.4e-16`; at `beta = 5`,
  `D = 100` the law needs `N_b ~ 4400`, and a **composite** rule at that size gives `1.4e-14`
  against the spec's `1e-12`.  See F8.

### F8 — one high-order Gauss-Legendre rule has an accuracy floor that grows with `n`

Discovered while chasing the B3 discrete-bath floor.  `numpy.polynomial.legendre.leggauss` is used
by `tau_uniform` (the F1 demonstration) and by `flat_band_discretisation` (the discrete bath); it
is **not** used in single-rule form by the production kernel, which is composite.

Relative error of the exact moment `int_{-1}^{1} x^40 dx = 2/41`, which any `n >= 21` rule
integrates exactly in exact arithmetic:

| `n` | `err / exact` | `max |w - w_scipy| / w` | `sum w - 2` |
|---|---|---|---|
| 256 | 6.9e-14 | 1.4e-10 | 0 |
| 2200 | 1.8e-12 | 1.9e-08 | -4.4e-16 |
| 4398 | 8.0e-12 | 1.5e-07 | 0 |
| 6000 | 1.4e-11 | 3.2e-07 | 0 |

The total weight stays exact to one ulp, so the loss is distributed across the weights rather than
a normalisation slip; `sum w_k x_k^2 = 2/3` is already off by `7.2e-13` at `n = 6000`.  The error
is monotone in `n` and grows roughly linearly.

**The mechanism is established by removing the single rule, not by argument.**  Splitting the
*same* total node count into panels restores round-off accuracy, in the discrete-bath comparison
at `beta = 5`, `D = 100`:

| total nodes | single rule | 100-panel composite |
|---|---|---|
| 2200 | 7.9e-13 | 1.1e-14 |
| 4400 | 1.5e-12 | 1.4e-14 |
| 6000 | 3.4e-12 | 1.1e-14 |

Two further checks rule out the alternatives: exact summation is not the limit (`math.fsum` and
extended precision reproduce the double-precision sum of the same terms to `4.4e-16`), and the
production kernel is not the limit (`tau`, `tau_softplus`, `tau_series` agree on that grid to
`1.1e-14` absolute, `4.8e-16` relative).  `scipy.special.roots_legendre` behaves the same way
(`3.24e-12` vs `3.40e-12` at `n = 6000`), so this is a property of high-order Gauss-Legendre rules
of this size on this interval, not of one library's implementation — hence a *finding* to be
worked with, not a bug to be fixed in a dependency.

**Consequences.**  (i) The F1 `(100, 1000)` wobble noted above is this floor, not a quadrature
limit.  (ii) The B3 discrete bath cannot reach `1e-12` with a single rule at `beta D >= ~100`, at
*any* `N_b`; a composite rule is required, and the test asserts both halves — the composite rule
reaches the spec's tolerance (`1.4e-14`), and the single rule provably does not, so if a future
change made the single rule good enough the test would say so instead of silently passing.
(iii) **P4's exact-diagonalisation benchmark must not discretise the band with a single
high-order rule at large `N_b`.**  This is carried into P3/P4 as a mandatory input.

### B0 — expansion determinant

`T_1` by three independent paths: `T1_reduction = -2.600310357248`,
`T1_nested_quad = -2.600310357247` (difference 6.4e-14), Matsubara `E_1` agreeing to 4.9e-15.
`F_3 = sum_n F_n^2` to 4.1e-14.  `A_2 = 2T_1^2 - 2F_3 = 12.536398324` vs `4E_2` to **7.4e-15**.
Determinant oracle (independent degree-5 polynomial fit of `Z(s)/Z(0)` on 12 Chebyshev points of
`[0, 0.02]`): `c_1 = +2.600310357`, `c_2 = +3.134099581`, giving `P_2 = c_2/A_2 = 0.249998773`
against the exact `1/4`.

### B1a — product formula

`[prod_n (1 - F_n)]^2` vs the determinant oracle: `6.5e-14` (`beta=5`) to `1.1e-8`
(`beta=10`, `s=1`, where the ratio is `7.5e2`), and `3.7e-11` at `beta=20` with the stabilised
oracle.  Truncation residual at the spec's cutoff `|omega_n| = 200 max(D,Gamma)`: `8.5e-9`,
falling to `1.1e-9` on doubling the cutoff (criterion `2e-8` / `1e-8`).

## 5. Known limitations and first divergences

### 5.1 Deviations from the spec, all documented and independently evidenced

**F6 — the sign of the atomic correlator (spec §3.1).**  The spec prints
`h(tau,tau') = -g0(tau' - tau)`.  Measured and derived: `h(tau,tau') = +g0(tau' - tau)
= G(tau' - tau)`, with `h(0+) - h(0-) = +1`.  Established three ways (explicit two-state Fock
trace, `e^{H tau} d^dag e^{-H tau} = d^dag e^{eps_d tau}`, and the spectral jump).  The spec's
printed sign also carries `f` where `1-f` belongs, so the two are not related by a convention
choice.  **Consequence**: eq. (3.2) as printed has a spurious leading minus and a spurious
`Z_at`.  `tests/test_expansion_determinant.py::test_h_convention_is_the_heisenberg_correlator`
pins the corrected form.

**F7 — the measure factor (spec §3.1).**  With the *full-domain* labelled measure
`int_{[0,beta]^{2k}}` and the printed prefactor `1/(k_up! k_dn!)`, the per-spin `k=2`
coefficient is `2E_2` — **twice** the exact value.  The correct pairing is `1/(k!)^2` on the
full domain, which is *identical* to the standard CT-HYB measure `1/k!` with each spin's `tau`
(or `tau'`) integrals restricted to the ordered simplex, because the integrand is symmetric
under both sets of permutations so `A_k^full = k! I_{tau-ordered}`.  Verified:
`P_2 = c_2/A_2 = 0.249998773 -> 1/4 = 1/(2!)^2`, while `A_2/2 = 2E_2 != c_2` by a factor two.
Equivalently, with `det M_loc = det[<T d d^dag>] = (-1)^k det H`, `A_1^std = -E_1 = c_1`
(`P_1 = 1`) and `A_2^std = 4E_2` (`P_2 = 1/4`).

**F7 is a measure-factor question, so it is a mandatory input to O1 in P3.**  It is documented
here and NOT applied silently: P3's detailed-balance derivation must state which measure it
uses and show that the acceptance ratio is built from the same one.  If the two disagree the
detailed-balance test will fail, which is the intended behaviour.

**B1a criterion interpretation.**  The spec's "truncation correction `< 1e-8` of the total" is
read as a bound on the *residual* after the `1/omega^2` extrapolation.  The extrapolation itself
is `5.1e-3` at `beta=5` and `1.0e-1` at `beta=100`, `D=1000` — i.e. `2e-3` to `4e-4` *of*
`ln(Z/Z_bath)` — so the literal reading ("the extrapolation must be below `1e-8`") is
unsatisfiable for every parameter set in B1a's own table.  The residual reading gives `8.5e-9`,
the spec's number.  Documented in the module docstring; not a tolerance relaxation, since the
criterion is applied to a *measured* residual computed by doubling and quadrupling the cutoff.

**B1a per-spin factor.**  (4.1) as printed is one spin sector; the full ratio is its square.
Confirmed against the determinant oracle and pinned by an explicit test asserting the unsquared
reading is off by `> 80%` (a factor 100 at those parameters).

**F8 — the accuracy floor of one high-order Gauss-Legendre rule (new in P2).**  Not a deviation
from the spec but a property of a numerical tool this project uses in two places.  A single
`leggauss(N)` rule on `[-D, D]` loses accuracy as `N` grows (moment error `6.9e-14` at `N = 256`
rising to `1.4e-11` at `N = 6000`), which caps the discrete-bath construction at `~2e-12` and
makes it *worse* above `N ~ 2000`; a composite rule of the same total size reaches round-off
(`1.1e-14`).  Full evidence in §4 (F8).  **Carried into P3/P4 as a mandatory input** for the ED
benchmark's discretisation.

**B2b/F1 correction.**  The note carried from P1 — "*n\* ~ 2 sqrt(beta D), tau-independent*" — is
corrected to `n* = C(tau) sqrt(beta D)` with `C(beta/2) = 4.08 +/- 0.02` and `C` rising from
`1.79` at `tau -> 0` to that value, saturating for `tau/beta >= 0.4`.  The `sqrt(beta D)`
scaling is confirmed; the prefactor and the `tau`-independence were not.  The earlier
characterisation came from a coarse node scan, which cannot locate an exponentially-onset
crossing; the corrected numbers come from bisection.

### 5.2 Numerical conditioning limitations (properties of the function, not defects)

**The `Delta(tau) = Delta(beta - tau)` and antiperiodic assertions are exact identities whose
measured residual is entirely argument rounding — and the earlier two-regime treatment of this was
mis-specified.**  For `tau in (0, beta)`, `_wrap` sends both `tau` and `beta - tau` to the same
pair of quadrature arguments in the *same* form, `_tau_on(x) = -(Gamma/pi)[I(x) + I(beta - x)]`.
So the two sides are literally the same sum with its two terms swapped: in exact arithmetic the
difference is identically zero, and there is no "asymmetry of the kernel" to measure.  Likewise
`tau + beta` wraps to `x = (tau + beta) - beta`, which is *not* bit-exactly `tau`, so the
antiperiodic relation carries the identical residual.  What remains is

    |Delta(x_1) - Delta(x_2)| <= |Delta'(tau)| * ulp(beta) / 2

with the step set by `beta` rather than `tau`, because `beta` is the larger operand.

The previous version of this test applied the spec's unconditional `1e-12` on
`tau/beta in [1e-3, 0.5]` and the propagated bound "inside the layer", i.e. it split by the
`tau/beta` *fraction*.  That split was tuned to `beta = 100` and is wrong at `beta = 5`: at
`beta = 5`, `D = 1000`, `tau/beta = 1e-3` means `tau D = 5`, well inside the layer, and the
residual is `1.3e-12` — above the `1e-12` the test demanded.  The corrected test uses the one
bound above across the whole range, and adds two assertions that the old one lacked: the residual
is **exactly zero** wherever `tau D >= 500` (so a genuine asymmetry would have nowhere to hide),
and the two residuals are bit-identical.

`|Delta'|` reaches `1.22e4` at `beta = 5`, `D = 1000`, `tau = 0.005`, which is what makes a bound
of `1e-12` unachievable *there* and nowhere else.  This is a spec-vs-floating-point clarification
with numerical evidence, not a weakened test: `|sym| / bound <= 0.84` gives a factor `4.7`
against the stated slack, and the bulk assertion is stricter than anything the old version made.

**The discrete bath: `N_b` scaling, and why the spec's `N_b = 64` is not loosened.**  The
integrand's nearest complex singularities are at `eps = +/- i pi/beta`, so the Gauss-Legendre
ratio is `rho -> 1 + pi/(beta D)` and the error is `exp(-2 N_b pi/(beta D))` — a *rate*, verified
as such (measured ratio `0.46`-`0.90` across four `beta D` values) rather than assumed.  Reaching
`1e-12` therefore needs `N_b >~ 4.40 beta D`: `64` is adequate at `beta D = 10` and four hundred
times too small at `beta D = 500`.  The spec's `1e-12` is met at the `N_b` the law predicts, with a
**composite** rule (F8), not relaxed to fit `64`; the case that fails is asserted to fail.  For
P3/P4: **an ED benchmark at low temperature must either scale `N_b` with `beta D` or state the
discretisation error, and must use a composite rule above `N_b ~ 1000`.**

**The `det[1 + e^{-beta h}]` oracle is unusable above `beta D ~ 30`.**  Its eigenvalues are
`e^{beta D}` and `1`, so LU returns noise.  Replaced by the exact `2 cosh(beta h/2)` form.  This
**retracts** an earlier-window comparison that attributed a `1.14e-07` discrepancy at `beta = 20`
to Matsubara truncation — the discrepancy was entirely oracle noise, as shown by its complete
independence of `n_max` from `2e5` to `4e6`.  After the fix the agreement is `3.7e-11`.

**The naive 4-dimensional quadrature of `A_2` converges only algebraically** and is not usable.
It is still 100% wrong at `n = 32` per dimension (rel err `1.05` against `F_3 = 0.49341479198787`)
because of four jump surfaces plus a kink at `s_1 = s_2`; the sequence over
`n = 8, 12, 16, 20, 24, 32` is `1.315, 1.558, 1.496, 1.376, 1.256, 1.052` — non-monotone.
The `C(x,y)`-reduction quadrature is used instead, and *its* convergence is verified against
`sum_n F_n^2` (4.1e-14) before being relied on.

**`leggauss` is an `O(n^2)` memory and `O(n^3)` time call.**  `numpy.polynomial.legendre.leggauss(n)`
forms a dense `n x n` matrix, so the first version of the F1 probe with `hi = 1 << 16` raised
`MemoryError` — `65536^2` doubles is ~34 GB, above the project's 4 GB ceiling.  Measured cost:
`0.14 s` at `n = 512`, `0.70 s` at `2048`, `2.5 s` at `4096`.  The F1 redesign reduces the calls
per case from about twelve to two on that basis.

**An unexplained wall-clock observation, recorded as such.**  An earlier run of the kernel module
was killed after more than 35 minutes without completing, and a Python process was found holding
4059 s of CPU and 1.2 GB.  The module now completes in 79.71 s and the observation could not be
reproduced, so **no cause is claimed**: the concurrent τ-dependence diagnostic that was running at
the time is a plausible owner of that CPU time, but this was not verified and is not asserted.
The elapsed time in this report is the measured one at the current revision.

### 5.3 First divergence

**There was no unresolved first divergence in P2.**  Every discrepancy encountered was traced to
a specific intermediate quantity and fixed:

1. `O(1)` B2 errors, identical on every mesh → traced to the integration frequency (integer `n`
   instead of `w_n`), fixed.  The initial hypothesis (a mesh failing to cover `[0, beta]`) was
   wrong and is recorded as such.
2. Residual `1e-7` B2 errors → traced to panel width versus oscillation period (widest panel
   `1.25` = ten periods), fixed by `fourier_mesh`.
3. `beta = 20` oracle discrepancy `0.78`, independent of `n_max` → traced to LU noise on a
   matrix with condition `~e^{beta D}`, fixed by the `cosh` form.
4. `1e-9` symmetry asymmetry → traced to argument rounding amplified by `|Delta'| = 1.58e5`,
   quantified against the propagated bound.
5. Tail-correction sign in the (4.1) residual (twice, both in scratch scripts) → `F_n` is
   *negative* at large `n`, so the tail *adds* to `sum log(1 - F_n)`; the wrong sign exactly
   doubled the residual.
6. B3 discrete-bath floor at `~2e-12`, refusing to fall with `N_b` → traced in three steps
   (exact summation rules out round-off; three independent kernel routes rule out the reference;
   a composite rule of equal size removes it) to the single high-order rule's own accuracy —
   finding F8.  Nothing was relaxed: the spec's `1e-12` is met with the composite rule, and the
   failure of the single rule is asserted rather than accommodated.
7. B3 symmetry failing at `beta = 5`, `D = 1000` (`1.3e-12` against an unconditional `1e-12`) →
   traced to the *test*, not the kernel: the `tau/beta`-fraction split was tuned to `beta = 100`.
   The residual is bounded by `|Delta'| * ulp(beta) / 2` at all 112 points, is exactly zero where
   `tau D >= 500`, and is bit-identical to the antiperiodic residual.  The corrected test is
   stricter in the bulk than the one it replaced.

None required a tolerance to be relaxed, a test to be disabled, or a reference to be modified to
match the implementation.  Two *test formulations* were corrected (items 6, 7), in both cases
toward a statement that is both better evidenced and, in the bulk, stricter.

### 5.4 What P2 does NOT establish

* Nothing about the sampler: no segment representation, no configuration weights, no acceptance
  rules, no Monte Carlo was written or run in P2.  B0/B1a validate *reference* mathematics.
* No physical result.  `Gamma`, `D`, `beta` were chosen as test parameters, not as a physical
  regime; no crossover, susceptibility or Kondo scale is claimed.
* The `U > 0` interacting expansion is not validated here — B0's algebraic identities are
  U-independent statements about the measure and the determinant, and B1a is a `U = 0`
  identity.

## 6. Decision

**PASS.**

Against the eight stage-PASS requirements:

1. *Prior tests still pass* — yes; measured `229 passed, 1 skipped`, i.e. the P1 baseline of
   `135 passed, 1 skipped` (136 collected) preserved exactly plus the 94 new tests, and no file
   under `src/` was modified.
2. *New mandatory tests pass* — B0 (11), B1a (12) and B2/B2b/B3/F1/F8 (71) all pass, observed in
   a completed run, not inferred; B2's mandatory `D/Gamma = 1000` column passes at every `beta`
   with 158x margin.
3. *No unexplained numerical discrepancy* — every discrepancy is traced in §5.3.  One item is
   deliberately recorded as **unexplained rather than explained**: the >35-minute wall time of an
   earlier module run, which did not reproduce and for which no cause is claimed (§5.2).  It is a
   resource observation, not a numerical one, and the numerical results do not depend on it.
4. *Physical limits verified against independent references* — endpoints, symmetry,
   antiperiodicity and the `D -> infinity` limit are checked against the closed forms, and the
   `D -> infinity` limit by two mutually independent evaluations.
5. *Statistical uncertainties reported where applicable* — not applicable; P2 contains no Monte
   Carlo.  Stated explicitly rather than left implicit.
6. *Tolerances not improperly relaxed* — the spec's `1e-10` for B2, `1e-8` for the `D ->
   infinity` limit and `1e-12` for the discrete bath are all used unrelaxed, the last one by
   supplying the `N_b` and the composite rule the convergence law requires rather than by
   weakening the number.  Two criteria needed an *interpretation* (B1a's truncation bound, and
   the symmetry assertion); both are argued from numerical evidence in §5.1/§5.2, and in the B1a
   case the spec's own number `8.5e-9` is what the interpretation reproduces.
7. *All deviations from the spec documented* — F6, F7, the B1a criterion, the B1a per-spin
   factor, the F1/B2b correction, and F8, in §5.1.
8. *Complete stage report written* — this file, plus `docs/OVERNIGHT_PROGRESS.md`.

**Carried into P3 as mandatory inputs:**

* **F7's measure factor** must be resolved as part of O1 (proposal-measure and detailed-balance
  factors).  P3's derivation must state its measure and show the acceptance ratio uses the same
  one.
* **F6's `h` convention** affects any atomic-weight or `k=1` reference used in P3's direct
  determinant checks.
* **F7 means the spec's printed (3.1) prefactor/domain pairing is not what the implementation
  should use.**  P3 must not inherit it silently.
* **F8: the ED benchmark's bath discretisation must not be a single high-order Gauss-Legendre
  rule at large `N_b`.**  It must scale `N_b` with `beta D` (`N_b >~ 4.4 beta D` for `1e-12`) and
  use a composite rule above `N_b ~ 1000`, or the discretisation error must be stated.
