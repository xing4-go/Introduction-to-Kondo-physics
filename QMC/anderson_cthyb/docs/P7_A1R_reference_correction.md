# P7-A1R section 2 — correcting the `U = 0` reference

Authorization, section 2, verbatim:

> The existing failing test compares a continuous-bath CT-HYB chain against an `N_b=2` finite-bath
> ED reference. Implement an independent continuous-bath `U=0` benchmark. Use the actual flat-band
> hybridization function and the same beta, epsilon_d, Gamma, and bandwidth as the sampler.
> Calculate the noninteracting impurity occupation from the Matsubara Green's function:
> `G_d(iω_n) = 1/(iω_n − ε_d − Δ(iω_n))`. Derive the occupation formula with the correct convergence
> prescription and verify it against an independent numerical integration or controlled dense-bath
> calculation. **Do not use the Monte Carlo result to calibrate the benchmark.** Retain the original
> wrong-model test as a historical regression artifact, but replace its active assertion with a
> correctly specified continuous-bath test in a versioned validation suite.

Instruments: `tools/p7a1r_reference.py` (the benchmark), `tests/test_p7a1r_reference.py` (the
versioned suite), `tools/p7a1r_preserve.py` (the freeze). Records: `results/p7a1r_reference.json`,
`results/p7a1r_preservation.json`, `legacy/p7a1/`. **No sampler budget was spent on this section.**

---

## 1. The divergence, located

The authorization's premise is correct and the preserved log states it in one line
(`legacy/p7a1/u0_failure_output.txt`, lifted verbatim from
`legacy/p7a1/original_log/p7a1_regression_tests.txt`):

```
tests\test_p7a1_limits.py:396: in test_u_zero_continuous_time_chain_matches_the_exact_free_fermion_values
    assert abs(n_bar - n_ref) < 4.0 * n_err, (
E   AssertionError: <n> = 0.755910 +- 0.005055 vs exact 0.940440 (36.51 sigma); wall 93.4 s, tau_int 6.4
```

The first divergent intermediate quantity is **the reference**, not the chain:

| quantity | value | what it is |
|---|---|---|
| `n_ref` as used by the failing assertion | **0.9404396578996268** | the exact `U = 0` occupation of the two-level bath `E_K = [−1, 1]`, `V_K = [0.5, 0.5]`, hard-coded in `tests/test_p7a1_limits.py` as module constants |
| the chain's model, asserted by the same test | `continuous_flat`, `continuous` | `assert a.eps_k is None and a.v_k is None` |
| the chain's measured `<n>` | 0.755910 ± 0.005055 | `β = 10`, `ε_d = −1`, `Γ = 1`, `D = 10`, `U = 0` |
| the continuum's exact `<n>` | **0.7618846834377085** | §2's corrected reference (below) |

The same test asserted that the chain runs the **continuous** flat band and then compared it against
the exact answer for a **finite two-level** bath. Those are different physical models, and the two
exact occupations differ by `0.178554974` — 35σ of the chain's own error. The chain sat **1.18σ**
from the continuum's answer. So the implementation was never the problem; the benchmark was.

**No exposure would have fixed it.** The gap was 0.184529 against an error of 0.005055, i.e.
36.51σ. For the *original* assertion — `|Δ| < 4σ` — to pass at that gap the error bar would have
had to be **inflated 9.13×**, which is what *83× fewer* measurements would have produced
(`σ ∝ 1/√N`; 4000 measurements → 48). The old test was passable only by making the data worse. This
is the concrete reason AGENTS.md's "do not hide discrepancies by increasing Monte Carlo sweeps" is
not a stylistic preference: the failure was structural, and more sampling would have moved it
further from passing, at 36.5 → ~65σ.

---

## 2. The corrected reference

### 2.1 The formula and its convergence prescription

For a noninteracting impurity coupled to a bath, the impurity Green's function is exact:

```
G_d(iω_n) = 1 / ( iω_n − ε_d − Δ(iω_n) )
```

and the occupation is the Matsubara sum `n = (1/β) Σ_n e^{iω_n 0⁺} G_d(iω_n)`. That sum does not
converge as written: at large `ω_n`, `Δ(iω_n) = −i Γ sgn(ω_n)` decays but `G_d → 1/(iω_n)`, so the
summand falls only as `1/ω_n` and the sum is logarithmically divergent. **The prescription is the
one the authorization names**: subtract the free propagator and add its known sum back analytically,

```
n = 1/2 + (1/β) Σ_n [ G_d(iω_n) − 1/(iω_n) ]
```

The subtraction makes the summand fall as `1/ω_n²`, so the truncated sum converges; the `1/2` is
the exact value of `(1/β) Σ_n e^{iω_n 0⁺} / (iω_n)` and is **not** a fitting constant. Three
things then have to be right, and each is gated separately:

| ingredient | why it can be wrong | gate |
|---|---|---|
| the `1/2` and the symmetric summation over `±ω_n` | an asymmetric or one-sided sum shifts `n` by an `O(1/β)` amount that looks like physics | **R2** (exact at `ε_d = 0`), **R5** (analytic `Γ → 0`) |
| the `Δ(iω_n)` kernel | two algebraically independent forms of it can disagree, which is a quadrature bug | **R1**, **R1b** |
| the truncation at `N` Matsubara frequencies | the summand is only asymptotically `1/ω_n²`; the residual is a real `2.4e-6` at `N = 200 000` | **R3** (the exact analytic tail), **R4** (an independent route) |

The exact tail is added rather than extrapolated: for `ω_n ≫ Γ, D` the summand is
`(ε_d + Δ)/ω_n² + O(ω_n⁻³)` with `Δ(iω_n) = −iΓ sgn(ω_n)`, whose sum over the retained tail is
available in closed form (recorded sum **2.533023258877165e-05**). R3 measures what it buys:
`0.7618822770659137 → 0.7618846834377085`, and the corrected value moves by **7.77e-16** when `N` is
multiplied by 8. The tail correction is real, and it is converged.

### 2.2 The point

`β = 10`, `ε_d = −1`, `Γ = 1`, `D = 10`, `U = 0` — read from the smoke config's own record
(`tools/p7a1r_reference.py` imports the point rather than re-typing it), and the bath is the
**continuous flat band** with the actual flat-band `Δ(iω_n)`, which is what the chain samples.
Note this is *not* the smoke point (`X = ε_d/U = 0`): `U = 0` here makes it a separate
noninteracting calculation, which is what AGENTS.md requires the `U = 0` slice to be — no
`x → ε_d = −xU` conversion is performed anywhere in this reference.

---

## 3. The gates (R1–R8, all PASS)

| gate | result | criterion / reading |
|---|---|---|
| **R1** kernel forms agree | **PASS** | closed form vs stable form: `1.15e-16` at `D = 10`; across `D = 100 … 1e18` the worst is `1.14e-16`. The agreement *improves* as `D` grows (the naive real part is `3.9e-34` at `D = 1e18`), which is the opposite of the cancellation this form was feared to suffer. AGENTS.md: two independent forms of `Δ` that disagree are a quadrature bug — these agree, so there is none to grade. |
| **R1b** transform of the kernel | **PASS** | midpoint transform vs closed form: `3.1250e-07` at `n_τ = 20 000`, `3.1250e-09` at `200 000`, ratio **99.99993 per 10×** — the `O(h²)` an analytic integrand must give. Endpoint sampling is **3.4e4× worse**, because the kernel's antiperiodic seam sits at `τ = β`: `Δ(0⁺) = −ΓD/π = −3.183098861837907`, `Δ(β) = +3.183098861837907`, seam jump `6.366197723675814`. That is the documented endpoint convention, re-measured here. |
| **R2** particle–hole point is exactly 1/2 | **PASS** | `\|n(ε_d=0) − 1/2\| = 0.0` (exactly) at three temperatures × two hybridizations. Exact, not asymptotic: with `ε_d = 0` the self-energy is purely imaginary and odd, so `Re G(iω_n) = 0` term by term and the sum vanishes identically. This gates the *prescription* — the `1/2` and the symmetric summation — rather than the model. |
| **R3** tail correction is real | **PASS** | raw `0.7618822770659137` vs corrected `0.7618846834377085` (`Δ = −2.406e-06`); drift `N → 8N` is `7.77e-16` against `10⁻⁸`. |
| **R4** dense-bath route agrees | **PASS** | an independent discretized-bath calculation, `N_b = 500, 1000, 2000, 3000`, monotone toward the Matsubara value, gap `4.28e-06` at `N_b = 3000` (criterion `3e-03`). Weight sums are `1.0000000000000004` … `0.9999999999999997`. This is the "controlled dense-bath calculation" the authorization asks for, and it shares no code with the Matsubara route. |
| **R5** free-impurity limit | **PASS** | `Γ → 0`: computed `n` vs the Fermi function `1/(1+e^{βε_d})` — worst `6.36e-08` at `β = 10`, `3.17e-10` at `β = 0.05` (criterion `1e-05`). With `Γ = 0` the sum has a closed form, so this pins the `1/2` and the summation against an *analytic* result at a temperature far from the one the reference is used at. |
| **R6** real-axis spectral route agrees | **PASS** | `G` from the spectral representation with the band integral plus the discrete bound state: `0.7618847050268779` vs `0.7618846834377085`, gap `2.16e-08` (criterion `1e-05`). The bound state sits at `ω = −10.0000000000105` with `Z = 3.30e-11`. |
| **R7** spectral grid converged | **PASS** | `2e6 → 8e6` nodes moves the band integral by `7.19e-08`; both grids are within `9.35e-08` of the Matsubara route. This is a convergence statement about the trapezoid rule and **not** an order-of-accuracy claim: the band integrand has a log divergence at `ω = ±D`, so refinement is slow and the loose tolerance is the honest one. The reference itself is route 1, whose convergence is the exact tail of R3. |
| **R8** reference is sampler-independent | **PASS** | the module's own import graph contains **no** sampler module (`sampler_imports_in_this_module: []`), and it reads no Monte Carlo result. Enforced by a test that scans the source, not asserted in prose. |

Six independent agreements at `1e-16` (R1), `1e-9` (R1b), `1e-8` (R6), `1e-6` (R4), `1e-8` (R5) and
exact (R2) are what "verified against an independent numerical integration or controlled dense-bath
calculation" means here. The three routes to the answer — Matsubara sum with exact tail
(`0.7618846834377085`), dense bath (`0.7618804033478278` at `N_b = 3000`, still descending toward
it), real-axis spectral (`0.7618847050268779`) — bracket it to `2.2e-08`.

---

## 4. The benchmark was not calibrated on the Monte Carlo

This is the point at which AGENTS.md's "do not modify a benchmark to match the implementation"
bites, so it is worth being explicit about what was and was not done.

* **The Monte Carlo value is not an input.** The reference is computed from `G_d(iω_n)` alone. R8
  enforces this structurally — the reference module's imports contain no sampler and no results
  file — and a test in `tests/test_p7a1r_reference.py` enforces it on every run
  (`test_the_reference_imports_no_sampler_module`).
* **The recorded chain value was used for one thing only: to state the comparison.** It is read
  from the preserved P7-A1 failure excerpt as "the quantity under test" and its distance from each
  reference is reported (`1.18σ` from the continuum, `36.5σ` from the two-level bath). No tolerance
  was chosen from it.
* **The benchmark was changed, and the implementation was not.** The distinction that licenses this
  is that the *old* benchmark disagreed with the test's own assertion about which model was being
  sampled. The corrected reference makes the benchmark and the test agree on the model. The
  implementation's output moved by nothing — the same seeds, `n_therm`, `n_meas` and
  `measure_every` produce `<n> = 0.755910 ± 0.005055` against the new reference exactly as they did
  against the old one.
* **The tolerance was not relaxed.** The V9b `M_loc²` bound remains the historical `0.15`; the
  docstring in `tests/test_p7a1_limits.py` records that the historical gap there was `0.251`, i.e.
  ~30σ of the chain's own error, and that loosening a bound after seeing a failure is exactly what
  AGENTS.md forbids — and would not have helped, since the cause was the model.

---

## 5. What was replaced, and what was preserved

**Replaced (the active assertion).** `tests/test_p7a1_limits.py`'s
`test_u_zero_continuous_time_chain_matches_the_exact_free_fermion_values` now calls
`_continuous_u_zero_reference(ε_d, β)` — the corrected continuous-bath reference — where it used to
call `_free_fermion_reference`. The rest of the test is unchanged: same seeds `(20261013, 20261014)`,
same `n_therm = 400`, `n_meas = 2000`, `measure_every = 2`, same `⟨sign⟩` assertion, same binned
error via `observables_from_chains` (the hard rule: binning / `τ_int`, never a standard error over
two chain means), same `M_loc²` comparison at the measured `n`, and the same unchanged `0.15` bound.

**Preserved, unedited.** §1's instruction was to freeze the P7-A1 implementation and its failed
test log and to preserve the original failing test and its output. All of it is under
`legacy/p7a1/`:

| preserved | what |
|---|---|
| `original_tests/test_p7a1_limits.py` | 20 976 bytes, sha256 `c8cfb72e703fa998d5121c4e5df82b62f5fc95e30167c3484736ff820fdb2b2d` — the module as it was when it failed |
| `original_log/p7a1_regression_tests.txt` | the full P7-A1 log, header and faulthandler stack included |
| `original_config/p7a1_smoke.json` | the P7-A1 smoke config |
| `original_results/` | `p7a1_smoke_chains.npz` (876 203 bytes — the 32 000 retained measurements §3 and §4 both read), `p7a1_smoke.json`, `p7a1_detailed_balance.json`, `p7a1_kernel_validation.json` |
| `u0_failure_output.txt` | the failing test's output, lifted verbatim |
| `FAILED_TEST_IDENTITY.json` | the nodeid, the recorded summary, the exit code, and the identification of the first divergent quantity |
| `P7_A1_frozen_hashes.txt` | sha256 of 25 P7-A1 files, taken **before** any P7-A1R edit |

`tests/test_p7a1r_reference.py` re-hashes the preserved original on every run
(`test_the_wrong_model_reference_is_preserved_verbatim`), so the artifact cannot rot silently: an
edit to `legacy/p7a1/` fails the suite rather than going unnoticed. The historical FAIL verdict is
untouched — nothing here overwrites it.

**Added (the versioned suite).** `tests/test_p7a1r_reference.py` exercises the reference's own
independent routes at a reduced `N = 20 000` (the full-accuracy record uses 200 000), and
`test_the_tail_correction_converges` **measures** the difference the reduced `N` makes rather than
hiding it behind a loose tolerance. The reference's full-accuracy value is pinned in the test file
so that a silent change to `n_matsubara` cannot pass by moving both sides of a comparison.

---

## 6. Decision gate (§8 questions 1 and 2)

> **1. Does the `U = 0` benchmark now compare the correct physical model?** — **YES.** The reference
> is the exact noninteracting occupation of the *same* continuous flat band the chain samples, at
> the same `β`, `ε_d`, `Γ` and `D`, computed from `G_d(iω_n) = 1/(iω_n − ε_d − Δ(iω_n))` with the
> subtracting prescription, the exact `1/2`, the symmetric summation and the exact analytic tail;
> and it is confirmed by six independent numerical routes, two of which (dense bath, real axis)
> share no code with the primary one.
>
> **2. Is the benchmark independently reproducible?** — **YES**, with one qualification stated
> rather than glossed. The reference is deterministic given the point, its module imports no sampler
> and reads no Monte Carlo result (R8, enforced by a test), and the gates are re-run by the suite.
> The qualification is R7: the *real-axis* route converges only as fast as the log divergence at the
> band edges allows (`7.2e-08` on a 4× grid refinement), so its `1e-05` agreement is a convergence
> statement, not an accuracy claim. The reference is the Matsubara route, whose convergence is
> exact; the spectral route is corroboration, and its tolerance is loose because the integrand
> demands it.

**Known limitations.** (i) The dense-bath ladder is still `4.28e-06` from the Matsubara value at
`N_b = 3000` and descending — it corroborates, it does not pin, and it is far too expensive to
push further. (ii) The `1e-05` tolerances on R5–R7 are three orders looser than the `1e-08`–`1e-16`
agreements actually measured; they are set by the *worst* route's convergence, and a reader
comparing only the tolerances would understate the agreement. (iii) §2 repairs the *benchmark* for
this one `U = 0` point; it does not touch the `U > 0` half of V9, which has no exact reference and
is not claimed to have one.
