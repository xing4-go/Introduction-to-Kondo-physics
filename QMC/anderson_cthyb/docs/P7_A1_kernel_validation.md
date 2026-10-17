# P7-A1 §3 — Continuous-bath hybridization kernel: validation

**Gate.** Section 10 **G1**, "continuous-bath kernel verified". Authorization numbering **V1**
(kernel accuracy) and **V2** (antiperiodicity and endpoint conventions); P7-A0 plan numbering plan
§2 V1. **Verdict: PASS.**

**Artifacts.**

| Artifact | Role |
|---|---|
| `results/p7a1_kernel_validation.json` | every number below, machine-readable |
| `tools/p7a1_kernel_validation.py` | the gate tool that produced it |
| `tests/test_p7a1_kernel.py` | the same claims as automated tests |
| `src/hybridization.py::Hybridization.tau` | the production evaluation path — **not modified by P7-A1** |
| `src/continuum.py::TauCache` | the fast path, selected by `cache_nodes` |

Reproduce with `python -I tools/p7a1_kernel_validation.py`. The recorded run is the full grid
(`--quick` off), wall clock **300.6 s**, 50 decimal digits for every reference quadrature.

---

## 1. What is being validated, and what "production path" means here

The authorization's section 3 requires

  Δ(τ) = −(Γ/π) ∫_{−D}^{D} e^{−ετ} / (1 + e^{−βε}) dε,  0 < τ < β,

"a high-accuracy reference quadrature and a faster production evaluation path", the fast path
validated against the reference, and — explicitly — that no finite-bath orbital discretisation be
substituted for the continuum integral.

The production path is not new code. P7-A0 finding Q2 established that
`Hybridization.tau` **is** the continuous-bath path, and `src/continuum.py` selects it for
`bath_type="continuous_flat"` (`a.eps_k is None`, `a.v_k is None` — asserted in
`test_no_finite_bath_substitution`, together with a `finite_discrete` contrast assembly whose
`eps_k.size` is 4, so that the `None` is a real distinction and not an absence that could be
produced by a broken assembly). What P7-A1 adds is the **external reference** P7-A0 left implicit:
three in-repo quadratures agreeing is not independent evidence, because they share the repo's
conventions.

Two independent references are used, independent in different ways:

* **`delta_mpmath`** — arbitrary precision (50 dps) quadrature of the defining integral in the
  **ε variable over [−D, D]**, split at the origin and reflected on the left half so both
  integrands are bounded, smooth and monotonically decaying. Different variable, different domain,
  different arithmetic, different algorithm from the production path, which integrates in the
  `s = βu` variable after subtracting a closed-form `(1 − e^{−yD})/y`. It is the only reference in
  the project not subject to double-precision overflow: the naive float integrand `e^{−Dτ}` is
  `1e2171` at β = 1000, D = 10, τ = 500.
* **`tau_series`** — the in-repo no-quadrature Euler-accelerated alternating series (exact
  `t = e^{−βu}` substitution). Shares the module with the production path but shares no algorithm
  with it.

The reference is itself graded before it is used: `G1f2` compares two different panel counts at
50 dps and requires agreement to **≤ 1e-40**. It agrees to **0.0**. Without that, "the production
path matches the reference to 3.6e-16" could mean the reference is under-resolved.

---

## 2. Gate results

| Gate | Criterion | Measured | Verdict |
|---|---|---|---|
| `G1a_endpoint_0plus_bit_exact` | rel ≤ 1e-15 | **0.0** | PASS |
| `G1b_endpoint_betaminus_bit_exact` | rel ≤ 1e-15 | **0.0** | PASS |
| `G1c_jump_matches_closed_form` | rel ≤ 1e-15 | **1.116118e-16** | PASS |
| `G1d_symmetry_exact_reflection_bitwise` | == 0.0 bitwise | **0.0** (n = 285) | PASS |
| `G1d2_symmetry_inexact_is_argument_only` | two-sided band at every point | **0.0** (n = 219, resolvable 157) | PASS |
| `G1e_sign_convention` | Δ(τ) ≤ 0 for τ < β/2 | **0.0** | PASS |
| **`G1f_external_reference`** | rel ≤ 1e-13 | **3.562132e-16** over **315 points** | **PASS** |
| `G1f2_reference_panellings_agree` | ≤ 1e-40 at 50 dps | **0.0** | PASS |
| `G1g_three_quadratures` | ≤ 1e-12 | **2.636780e-15** | PASS |
| `G1h_cache_error_measured_and_small` | rel ≤ 1e-6 | **1.595847e-09** | PASS |
| `G1i_cache_is_faster` | ratio > 1 | **125.63×** | PASS |
| `G2a_antiperiodicity_exact_arg` | == 0.0 bitwise | **0.0** (n = 332) | PASS |
| `G2b_antiperiodicity_inexact_is_argument_only` | two-sided band | **0.0** (n = 208, resolvable 156) | PASS |
| `G2c_negative_t_wrap` | round-off floor | **0.0** | PASS |
| `G1j_matsubara_closed_form` | rel ≤ 1e-13 | **8.596251e-15** (135 rows) | PASS |
| `G1k_short_time_coefficient` | rel ≤ 1e-5 at τ = 1e-6 | **1.489184e-06** | PASS |
| `G1l_bulk_closed_form` | in-regime rel ≤ 2(τ/β) | **4.124204e-03** | PASS |

**ALL GATES PASS: True.** Grid: β ∈ {5, 10, 100, 1000, 10 000}, D ∈ {2, 10, 100},
Γ ∈ {1, 0.5, 2.5}; 50 decimal digits. Worst external-reference point:
β = 10 000, D = 2.0, Γ = 2.5, τ = 0.25 at rel **3.562132e-16**.

Section timings (s): [A] identities 135.7, [B] mpmath reference 75.9, [B2] reference
self-check 4.5, [C] three quadratures 7.4, [D] `TauCache` 18.7, [E] antiperiodicity 58.2,
[F] Matsubara 0.2.

---

## 3. The individual claims, and why each is not a formality

### 3.1 Endpoints and the seam (G1a, G1b, G1c, G2c)

| Argument | Value | Note |
|---|---|---|
| `tau(0.0)` | `−D/π = −3.183098861837907` | the defining branch |
| `tau(1e-9)` | `−3.1830988459276477` | approach from above |
| `tau(β−1e-9)` | `−3.1830988459276477` | approach from below — **same sign** |
| `tau(β)` | `+D/π = +3.183098861837907` | **the seam takes the wrapped branch** |
| `tau(−1e-9)` | `+3.1830988459276477` | |
| `tau(−5), tau(15)` | `+0.1 = −Δ(5)` | antiperiodicity, one period out |

The function jumps by **−2DΓ/π** at the seam. `G1c` is the check that the size of that jump is the
closed form, at rel 1.1e-16.

**Δ(τ) < 0 for every τ ∈ (0, β).** It does **not** change sign at β/2. This was measured, not
assumed: the first version of `test_sign_convention_of_the_kernel` asserted a positive branch at
τ > β/2 and failed for **all 15** (β, D) parametrisations, e.g. `tau = 3.75 → Δ = −0.2619` where
the test said it should be positive. The positive branch exists only in the antiperiodic extension
outside the window. The test was corrected, and `G1e` now asserts the measured convention.

### 3.2 Symmetry and antiperiodicity: the two-arm instrument (G1d, G1d2, G2a, G2b)

An apparent symmetry failure at the 1e-12 level is not evidence about the kernel — it is
`fl(β − fl(β − x)) ≠ x`. Every check is therefore run on **two arms**:

* **exact reduction** — arguments where `fl(fl(t + nβ) − nβ) == t` bitwise. Here the two sides are
  built from the *identical multiset of floats*, so the residual must be **exactly 0.0**, and a
  residual of 1e-16 would be a real defect. Measured: 285 exact-reflection points, 332
  one-period antiperiodicity points, 0.0 everywhere.
* **inexact reduction** — the remaining arguments. Here the kernel is evaluated at two genuinely
  different floats, so the observable difference has an exact predicted magnitude `E_math`, and the
  criterion is a **two-sided** band: `0.5·E_math − floor ≤ E_obs ≤ 1.5·E_math + floor`. A
  one-sided bound would let a *too accurate* result pass, which is how an argument-reconstruction
  artifact gets misread as a fixed defect. Measured: 219 inexact-reflection and 208 inexact
  antiperiodicity points, all inside the band, worst ratio observed 1.2308 with 156 of 208
  resolvable above the floor.

### 3.3 The external reference (G1f, G1f2)

**315 points, worst relative error 3.562132e-16**, i.e. **1–4 ulp** of double precision, across
β from 5 to 10 000. This is the gate that makes "the kernel is numerically correct" a measured
statement rather than an assurance. It is the strongest single result in this stage.

Independently of the tool, `tests/test_p7a1_kernel.py` sweeps `Hybridization.tau` against
`delta_mpmath` at β ∈ {5, 10, 1000}, D ∈ {2, 10}, τ ∈ {0, 1e-12, 1e-9, 1e-6, 1e-4, 1e-2} and
measures **absolute error 0 to 8.882e-16, relative ≤ 2.79e-16** — including at τ = 1e-12, where a
naive quadrature in the ε variable would lose every digit.

### 3.4 Three quadratures (G1g) and the thermal-correction series

The three in-repo forms agree to **2.636780e-15**. They share conventions, so this is a
consistency check rather than independent evidence — which is exactly why `G1f` exists separately.

The form the specification's T = 0 intuition suggests is **wrong**, and the record should say so:

  ∫_{−D}^{D} e^{−ετ}/(1 + e^{−βε}) dε = (1 − e^{−Dτ})/τ + Σ_j (−1)^{j+1}/(jβ − τ)

At β = 1000 the j = 2 term is `1/(2β) = 5e-4`, which is **400×** the leading `2τ/β²` term. A
hand-truncated T = 0 form plus `2τ/β²` is therefore not merely imprecise, it is wrong by orders of
magnitude in the tail, and `test_short_time_expansion` was rewritten around this after that form
failed at τ = 0.2.

### 3.5 The fast path (G1h, G1i)

`TauCache` (4096 nodes) carries a **maximum relative error of 1.595847e-09** — measured and
recorded, not assumed — at a **125.63×** speed-up. The criterion `G1i` is a ratio, not an absolute
time, precisely because absolute microsecond timings do not reproduce between runs and a gate on
them would be a gate on machine load.

### 3.6 Matsubara and the analytic laws (G1j, G1k, G1l)

* `G1j`: 135 rows of Δ(iω_n) against the closed form, worst rel **8.596251e-15**.
* `G1k`: the short-time coefficient extracted as `D − (−πΔ(γ)/τ)` — a *well-conditioned*
  rearrangement — recovers `D²/2` at rel **1.489184e-06** where the expected `O(τ)` correction is
  `Dτ/3 = 6.67e-07`. The extraction is deliberately not the ill-conditioned
  `(Δ(0) − Δ(τ))/τ`: that is a small difference of `O(1)` numbers whose own relative accuracy is
  `ulp(D)/|deviation|`, roughly 3e-8 at τ = 1e-9, so a tolerance on it would measure the
  subtraction rather than the kernel.
* `G1l`: in-regime bulk values against the closed form at rel **4.124204e-03**, inside the
  declared window (Dτ ≥ 100 and τ/β ≤ 0.05).

---

## 4. Environment, and one caveat that belongs in the record

Recorded in the results file: Python 3.13.9, numpy 2.3.5, scipy 1.16.3, mpmath 1.3.0, win32.

**`mpmath` ran on its pure-Python backend.** `gmpy2` fails to load on this host:

```
Windows fatal exception: code 0xc0000139      (STATUS_ENTRYPOINT_NOT_FOUND)
  File "D:\anaconda\Lib\site-packages\gmpy2\__init__.py", line 1 in <module>
gmpy2 import FAILED: ImportError DLL load failed while importing gmpy2
mpmath.libmp.BACKEND = 'python';  gmpy = None
```

`mpmath` catches this and falls back, so it is **not** a correctness issue — `libmp` is the same
arbitrary-precision arithmetic either way — but it is a large **speed** issue, and it explains why
the reference sections cost 300.6 s rather than a minute. `pytest`'s `faulthandler` prints the
exception's stack on every import of `mpmath`, which is why the recorded test logs open with a
traceback fragment that is not a test failure. Both facts are recorded rather than suppressed:
suppressing the dump with `-p no:faulthandler` would also hide a genuine hard crash.

---

## 5. Known limitations

1. **The kernel is validated; the interacting physics is not.** Nothing here constrains
   `U > 0`. P7-A0 §2 V9 — comparison against an established impurity solver — remains **BLOCKED**
   at the reference-availability level: dense ED is usable to `N_b ≈ 4–6`, while a converged
   continuous-bath reference needs `N_b ~ 20`, i.e. `dim = 2^42`.
2. **The continuum integral is exact in τ only through the quadrature.** Both the production path
   and the reference integrate; the agreement is between two quadratures of the same defining
   integral, not against a closed form of Δ(τ) itself. The closed forms used (`G1j`–`G1l`) are for
   the Matsubara transform and for asymptotic regimes, which is why they are separate gates.
3. **`TauCache` is an interpolant with a measured 1.6e-09 error, not an exact evaluation.** Runs
   that need the exact kernel set `cache_nodes = None`
   (`ModelSpec.continuous_flat` + `cache_nodes=None` → `kernel = hyb.tau`).
4. **The reference is one implementation.** `delta_mpmath` and `tau_series` disagree in algorithm
   but agree in conventions; the panel-count self-check (`G1f2`, agreement to 0.0 at 50 dps) is what
   rules out under-resolution, and it is a weaker instrument than a third-party code would be.

---

## 6. Decision

**G1: PASS**, on the strength of `G1f` (315 arbitrary-precision points, worst 3.562132e-16) with
`G1f2` establishing that the reference is not itself under-resolved. `G2` (antiperiodicity and
endpoints) **PASS**, every claim either bitwise-exact on the exact-reduction arm or inside its
two-sided band on the inexact arm.

No threshold was relaxed after seeing a result. Three test-side errors were found and fixed by
measurement, each of which had made the *kernel* look wrong: the sign convention at τ > β/2, the
thermal-correction series, and two ill-conditioned difference quotients. In each case the
implementation was exonerated by a direct measurement against the reference and the *test* was
corrected.
