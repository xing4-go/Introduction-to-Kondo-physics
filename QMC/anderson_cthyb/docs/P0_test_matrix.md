# P0 — Minimal test matrix

Tolerances are **fixed here, before implementation**, and may not be relaxed to make a test
pass. "3σ" means `|MC − exact| ≤ 3·(combined statistical error)`; where a systematic is also
present the comparison budget is stated explicitly.

Conventions: `Γ = 1` unless stated. `Z_at` = atomic partition function (§4.1 of the spec).
`σ_stat` = autocorrelation-aware error from `statistics.py`.

---

## A — Atomic limit (`Γ = 0`)

| Field | Value |
|---|---|
| Purpose | Validate `w_loc`, the four-state sector, observable estimators |
| System | `Γ = 0`, so `Δ ≡ 0` and every `k ≥ 1` determinant vanishes |
| Parameters | `βΓ ∈ {5, 10, 20}`; `ε_d/Γ ∈ {-2, -1, 0, +1}`; `U/Γ ∈ {2, 4, 8}` |
| Reference | Exact formulas, §4.1 of the spec |
| Observables | `n_↑`, `n_↓`, `n_d`, `D_occ`, `M_loc²`, `C_zz(τ)`, `χ_loc` |
| Pass | machine precision, `|Δ| ≤ 1e-12` (zero-variance: only 4 configurations have weight) |
| Failure triage | first divergent quantity: `w_loc` per configuration. Cause is almost always `l_σ` returning `0` instead of `β` for `n_σ ≡ 1`, or the `n_σ ≡ 1` state being represented as a length-`β` segment |
| Status | NOT RUN (P1) |

**A2 (sub-test).** Direct enumeration: for `N = 10⁴` randomly generated *kink* configurations at
`Γ ≠ 0`, compare `w_loc` from `segments.py` against an independent brute-force
`∫ dτ [ε_d(n↑+n↓) + U n↑n↓]` computed on a 10⁵-point grid. Pass: `< 1e-10` relative.

**A3 (sub-test).** `n_σ ≡ 1` state: verify it is reachable, has weight `e^{-βε_d}` (times the
other spin's factor), contributes determinant `1`, and is **not** counted twice against a
length-`β` segment. Pass: exact.

---

## B — Non-interacting limit (`U = 0`)

### B0 — Expansion formula vs the exact Fredholm determinant

| Field | Value |
|---|---|
| Purpose | Pin the determinant ordering/sign and the `1/k!` in (3.1) |
| Method | For a *discretised* bath (`N_b = 4` levels) compute the exact `Z/Z_bath` two ways: (i) product (4.1); (ii) brute-force numerical integration of the `k = 0,1,2` terms of (3.1) (nested `scipy.integrate.quad` over the `τ`'s, using the explicit discrete `Δ`) |
| Pass | relative agreement `≤ 1e-6` at each of `k = 0, 1, 2` separately |
| Failure triage | if `k=1` passes and `k=2` fails, the error is in the determinant build or the `1/2!`; if `k=1` fails, it is the sign/argument convention (3.4) |

### B1 — Full CT-HYB vs the exact non-interacting solution

| Field | Value |
|---|---|
| Purpose | End-to-end validation of sampler + observables at `U = 0` |
| Parameters | `U = 0`; `βΓ ∈ {5, 20, 50}`; `ε_d/Γ ∈ {-1, -0.5, 0, 0.5}`; `D/Γ ∈ {10, 50}` |
| Reference | §4.2 of the spec (spectral integral; `χ_loc` from the Matsubara sum) |
| Observables | `n_σ`, `D_occ`, `M_loc²`, `C_zz(τ)` on `[0,β)`, `χ_loc` |
| Pass | 3σ (statistical), with the *systematic* quadrature error of the reference `≤ 1e-10` |
| Note | `D_occ = n_σ²` is an exact statement (spins decouple at `U=0`) and is a particularly sharp test |
| **Added after finding F2** | For the τ-resolved `C_zz(τ)` comparison, the reference curve must place `⟨S_z²⟩ = ¼(n_d-2D_occ)` at `τ = 0` and `τ = β`; the interior is compared bin by bin. Comparing the *raw* §4.2 formula at the endpoints would fail against an exact reference for a reason that is not an error in the sampler |

### B1a — Thermodynamic product check

Compute `ln(Z/Z_bath)` from (4.1) with `n` truncated at `|ω_n| = 200·max(D,Γ)` with a
`1/ω²` tail extrapolation. Pass: the truncation correction is `< 1e-8` of the total. (This
validates the reference, not the sampler, and is a prerequisite for B1.)

### B2 — Kernel: Matsubara round trip

| Field | Value |
|---|---|
| Method | `∫₀^β dτ e^{iω_nτ} Δ_num(τ)` vs the closed form (2.1) |
| Parameters | `βΓ ∈ {5, 20, 100}`; `D/Γ ∈ {2, 10, 1000}`; `n = -50 … 50` |
| Pass | absolute error `< 1e-10` for every `n` |
| Failure triage | large-`n` failure ⇒ quadrature under-resolved near `τ=0`; failure only at small `n` ⇒ branch/`sgn` error in (2.1) |
| **Added after finding F1** | The `D/Γ = 1000` column is **mandatory**, not optional. Additionally, run the *two independent forms* (2.4) and (2.3-with-softplus) at every `(β,D)` and require them to agree to `< 1e-10`. Disagreement between the two forms is the specific signature of quadrature under-resolution (measured: factor-2 disagreement at `D=1000Γ` with a uniform grid), and it is cheaper to detect than a round-trip failure |

### B2b — Kernel: quadrature node grading (added after finding F1)

| Field | Value |
|---|---|
| Method | Evaluate `Δ(τ)` from (2.4) on a uniform Gauss–Legendre grid and on a graded grid (`points=[1/τ, 1/(β-τ), D/(βτ)]` or equivalent substitution); refine both |
| Parameters | `D/Γ ∈ {10, 100, 1000}`; `βΓ ∈ {5, 20}`; `τ/β ∈ {1e-4, 1e-2, 0.5}` |
| Pass | graded-grid value is stable under refinement to `< 1e-10`; the uniform grid is shown to fail where `D·min(τ,β-τ) ≳ 10` (this failure is *expected* and is the point of the test) |
| Purpose | Prevents a silent factor-2 error in the kernel at large `D/Γ`, which would propagate into every determinant |

### B3 — Kernel: symmetry, limits, discrete bath

| Field | Value |
|---|---|
| Checks | `Δ(τ)=Δ(β-τ)` (`<1e-12`); `Δ(τ+β)=-Δ(τ)` (`<1e-12`); `Δ(0⁺)=Δ(β⁻)=-(Γ/π)D`; `Δ(0⁻)=+(Γ/π)D`; `D→∞` series vs (2.4) at `D=2000Γ` (`<1e-8`); discrete-bath `Σ_k|V_k|²G_k(τ)` vs (2.4), with refinement showing convergence to (2.4) |
| Pass | as stated per check |

---

## C — Particle–hole symmetry

| Field | Value |
|---|---|
| Purpose | Symmetry of the determinant convention and of the move set |
| Parameters | `ε_d = -U/2`; `D/Γ = 10`; `βΓ = 20`; `U/Γ ∈ {1, 2, 4, 6, 8}` |
| Checks | (i) `n_d = 1` within 3σ; (ii) `C_zz(τ) = C_zz(β-τ)` within 3σ per bin; (iii) invariance under `ε_d → -ε_d - U` combined with `n_σ → 1-n_σ`; (iv) `n_↑ = n_↓` within 3σ |
| Pass | all four, at every `U` |
| Failure triage | (ii) failing while (i) passes ⇒ an asymmetric proposal (usually M2 clamping instead of rejecting). (i) failing ⇒ determinant/weight sign |

---

## D — Detailed balance

### D1 — Analytic ratio check

| Field | Value |
|---|---|
| Method | Generate `N = 2000` random configuration pairs `(C, C')` with `k_σ ≤ 2`; compute `w`, `q(C→C')`, `q(C'→C)` from the implemented functions; verify `A(C→C')/A(C'→C) = [ρ(C)q(C→C')]/[ρ(C')q(C'→C)]` and that `A = min(1, ratio)` |
| Pass | `< 1e-12` relative, for all three moves |

### D2 — Exact stationary distribution (the decisive test)

| Field | Value |
|---|---|
| Method | Discretise `τ` into `N_τ = 40` slices. Enumerate **all** configurations with `k_σ ≤ 2` (both spins). Build the exact transition matrix `P` from the implemented proposals and acceptance rules (proposal probabilities computed by explicit enumeration, not by sampling). Check `πP = π` with `π(C) = w(C)/Z`, `Z = Σ w` |
| Pass | `max_C |(πP)(C) − π(C)| ≤ 1e-12`, **and** the same with each move isolated |
| Failure triage | failure only for moves that change `k_σ` ⇒ the `(k_σ+1)^{-2}` factor (open item O1) |
| Status | NOT RUN (P3) |

### D3 — Empirical distribution check

| Field | Value |
|---|---|
| Method | Run the chain on the same `N_τ = 40` discretisation; histogram `k_↑`, `l_↑`, `l_{↑↓}`; compare with exact enumeration |
| Pass | `χ²/dof ∈ [0.5, 1.5]` |

---

## E — Ergodicity

| Field | Value |
|---|---|
| Purpose | Prove all sectors communicate, in particular the `k_σ = 0` states and winding segments |
| E1 | Start from each of: (i) empty (`n_σ≡0` both spins), (ii) full (`n_σ≡1` both spins), (iii) single winding segment per spin, (iv) random. All four must converge to the same observables, within 3σ, at `βΓ = 20`, `U/Γ = 4`, `D/Γ = 10`. Also require the same result starting from a *disordered* configuration with `k_σ = 8` |
| E2 | On the `N_τ = 40` discretisation build the transition graph and verify it is irreducible (single communicating class) |
| E3 | Log the fraction of measurements with `k_↑ = 0`, with `k_↓ = 0`, with `(k_↑=0, n_↑≡1)`, and with `(k_↓=0, n_↓≡1)`. All must be `> 0` and consistent with exact enumeration (D3) |
| E4 | Verify sign-sector coverage: configurations with `n_↑(0⁺)=0` and with `n_↑(0⁺)=1` both occur |
| Pass | all four |

---

## F — Independent small-system benchmark (exact diagonalisation)

| Field | Value |
|---|---|
| Purpose | End-to-end correctness against a fully independent many-body solver |
| System | Bath discretised into `N_b` levels, `H = Σ_{kσ}ε_k n_{kσ} + ε_dΣ_σ n_{dσ} + Un_{d↑}n_{d↓} + Σ_{kσ}(V_k c†_{kσ}d_σ + h.c.)` |
| Sizes | `N_b = 2, 3, 4` (full ED, dimension `4·2^{N_b} ≤ 64`); `N_b = 6` optional (`256`) |
| Reference | Exact diagonalisation: `Z = Tr e^{-βH}`, `n_σ = ∂ ln Z/∂(βε_d)`-style finite differences **and** direct thermal averages; `D_occ`, `⟨S_z²⟩` direct |
| Couplings | Feed the **identical** `Δ_disc(τ) = Σ_k|V_k|²G_k(τ)` into the CT-HYB solver — no interpolation, no re-fitting |
| Parameters | `βΓ_disc ∈ {5, 20}`; at least one p–h symmetric and one asymmetric point; both `U=0` and `U>0` |
| Observables | `Z`, `n_d`, `D_occ`, `M_loc²`, `C_zz(τ)`, `χ_loc` |
| Pass | 3σ on all observables; `Z` to `1e-6` relative |
| Note | This is the only test that validates the *interacting* weight against a non-CT-HYB method |

---

## G — Statistical convergence and sign

| Field | Value |
|---|---|
| Purpose | Errors, `τ_int`, and the sign |
| G1 | `≥ 10` chains with independent seeds at `βΓ=20, U/Γ=4, D/Γ=10`. Reduced `χ²/dof` of the mean over chains `∈ [0.7, 1.3]` |
| G2 | For one point, quadruple `N_meas`. The error must fall by `2.0 ± 0.2`; `τ_int` must be stable within 20% |
| G3 | Binning plateau and `τ_int` estimate agree within 20% for every reported observable |
| G4 | `⟨sign⟩ = 1` to within `1e-8` at **every** parameter point of the scan grid, and the count of negative-weight configurations is `0`. Any deviation ⇒ **STOP** and diagnose (spec §3.5) |
| Pass | all four |

---

## H — Internal consistency of observables

| Field | Value |
|---|---|
| Method | At every validated point compare `χ_loc` from the segment estimator (6.1) with `∫₀^β dτ C_zz(τ)` from the binned, translation-averaged τ-resolved estimator |
| Pass | agree within 3σ of the combined error, at every grid point |
| Purpose | Catches τ-resolved measurement bugs that leave `n_d`, `D_occ` correct |
| **Added after finding F2** | The tolerance must budget the `O(2⟨S_z²⟩/N_τ)` deficit that a naive trapezoid incurs by including the endpoints, where `C_zz` is *defined* to be `⟨S_z²⟩` rather than the value the truncated formula returns. Cheapest consistent convention: define the discrete curve with the endpoint values over-written, then the trapezoid is unbiased and the tolerance needs no such term. Whichever convention the implementation picks, it must be stated in the results file — otherwise a correct sampler can be failed by a quadrature convention |

## Audit of the reference formulas (performed during P0)

These are checks of the **specification's own closed forms**, run before implementation, so that
P1–P5 do not validate a wrong reference. Full results in `P0_stage_report.md` §3 and spec §9.

| Check | Reference formula | Independent route | Result |
|---|---|---|---|
| A1 | `Δ(iω_n)`, (2.1) | `quad` of the defining integral | PASS, `≤5.6e-16` |
| A2 | `Δ(τ)`, (2.4) | softplus form of (2.3) | PASS `≤1.8e-13` for `D≤10Γ`; **fails at `D=1000Γ`** on a uniform grid → B2b added |
| A3 | `Δ(0⁺)`, symmetry | direct evaluation | PASS |
| A4 | atomic limit, `χ_loc→β/4` | algebra at 36 points | PASS `1e-14` |
| A5 | `U=0`: `D_occ=n_σ²`, `M_loc²=2n(1-n)` | exact diagonalization | PASS exactly |
| A6 | `C_zz(τ)`, `χ_loc`, (4.2) | exact diagonalization | PASS interior; **endpoint caveat** → F2 |
| A7 | HF `U_c = πΓ` | `1/A(0)` from the exact HF Green function | PASS, relative diff `0.00e+00` |

---

## Test summary table

| Test | Objective | Gate for |
|---|---|---|
| A (+A2, A3) | atomic limit, `w_loc`, four states | P1 |
| B0 | expansion formula, determinant sign, `1/k!` | P2 |
| B2, B2b, B3 | hybridization kernel incl. node grading | P2 |
| B1, B1a | `U=0` full pipeline | P4 |
| C | particle–hole symmetry | P4 |
| D1, D2, D3 | detailed balance | P3 |
| E1–E4 | ergodicity | P3 |
| F | exact diagonalisation benchmark | P4 |
| G1–G4 | statistics and sign | P4 |
| H | observable consistency | P4 |

**Production scan (P5) is gated on A, B0, B1, B2, B2b, B3, C, D1, D2, E1–E4, F, G1–G4, H all
reported PASS at the production parameters**, with the evidence (passing numbers, not just
labels) recorded in the results file of every grid point.
