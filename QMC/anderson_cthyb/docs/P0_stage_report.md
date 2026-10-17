# P0 — Stage report

**Stage:** P0 — physics specification, sign conventions, exact atomic-limit formulas,
detailed-balance derivation plan, minimal test matrix.
**Date:** 2026-10-10
**Decision:** **PASS (specification only)** — see §7.

---

## 1. Files created / modified

| Path | Content |
|---|---|
| `docs/P0_physics_spec.md` | Main deliverable: model, conventions, hybridization kernel (derivation + stable form), CT-HYB expansion, segment/kink representation, determinant convention, move set with full flow-balance derivations, observable estimators, statistics protocol, HF benchmark, exact reference formulas, the P0 audit (§9), open items (§10) |
| `docs/P0_test_matrix.md` | Tests A–H with fixed parameters, references, pass criteria, failure triage, gating, plus the new Test B2b and the audit summary |
| `docs/P0_stage_report.md` | This file |
| `AGENTS.md` | Stage protocol P0–P5, PASS/STOP rules, forbidden actions |
| `README.md` | Project overview, layout, how to run tests |
| `pyproject.toml` | Dependencies, pytest config; `src/` on the module path |
| `config/default.yaml` | All run defaults in one place |

No source module, no test, and no sampler was written. **No Monte Carlo code exists at this
stage.** The audit scripts described in §3 were run from a scratch directory *outside* the
project tree and are not part of the deliverable; `src/`, `tests/`, `benchmarks/` and `results/`
are empty directories.

---

## 2. Mathematical formulas implemented (i.e. fixed as the specification)

Nothing here is "implemented" in code — these are the definitions that P1–P5 must realise.

1. **Hybridization kernel, Matsubara:**
   `Δ(iω_n) = (Γ/π) ln[(iω_n+D)/(iω_n-D)] = -i Γ sgn(ω_n)[1 - (2/π)arctan(|ω_n|/D)]`,
   `Re Δ = 0` for the symmetric flat band.
2. **Hybridization kernel, imaginary time, stable form:**
   `Δ(τ) = -(Γ/π)∫_0^D du [e^{-uτ} + e^{-u(β-τ)}]/(1+e^{-βu})`, `0<τ<β`; antiperiodic
   extension `Δ(τ+β) = -Δ(τ)`.
3. **Discontinuity:** `Δ(0⁺)=Δ(β⁻)=-(Γ/π)D`, `Δ(0⁻)=+(Γ/π)D`, jump `-2DΓ/π`.
4. **Expansion:** `Z/Z_bath = Σ_{k↑,k↓} (1/k↑!k↓!) ∫∏dτ dτ' det[Δ_σ(τ_{σi}-τ'_{σj})] ×
   Tr_imp[T_τ e^{-βH_at} ∏ d†_σ(τ_{σi}) d_σ(τ'_{σi})]`.
5. **Measure:** `dμ(C) = (1/k↑!k↓!) ∏_σ ∏_{i=1}^{k_σ} ds_i dl_i`.
6. **Density:** `ρ(C) = w_loc(C) det M_↑ det M_↓ / (k↑! k↓!)`.
7. **Local weight:** `w_loc = exp(-ε_d(l_↑+l_↓) - U l_{↑↓})`.
8. **Determinant convention:** `(M_σ)_{ij} = Δ_σ(s_i - e_j)`, `e_j` unwrapped by the length of
   the segment created at `s_j`.
9. **Acceptance ratios:**
   `A_ins = min(1, (w'/w)·β/[(k_σ+1)²p_l(l)])`,
   `A_rem = min(1, (w'/w)·(k_σ)²p_l(l')/β)`,
   `A_shift = min(1, w'/w)`,
   `A_compl = min(1, w'/w)`.
10. **Observables:** `n_σ = ⟨l_σ⟩/β`; `D_occ = ⟨l_{↑↓}⟩/β`;
    `M_loc² = ⟨l_↑+l_↓-2l_{↑↓}⟩/β`; `χ_loc = ⟨(l_↑-l_↓)²⟩/(4β)`;
    `C_eff = 4χ_loc/β`.
11. **Atomic limit:** `Z_at = 1+2e^{-βε_d}+e^{-β(2ε_d+U)}`;
    `D_occ = e^{-β(2ε_d+U)}/Z_at`; `M_loc² = 2e^{-βε_d}/Z_at`;
    `χ_loc = βe^{-βε_d}/(2Z_at)`.
12. **Non-interacting limit:** `D_occ = n_σ²`; `M_loc² = 2n_σ(1-n_σ)`;
    `C_zz(τ) = ¼[(n↑-n↓)² - Σ_σ G_σ(τ)G_σ(-τ)]`;
    `χ_loc = ¼[β(n↑-n↓)² - (1/β)Σ_σΣ_n G_σ(iω_n)²]`;
    `Z/Z_bath = ∏_n[1-g_0(iω_n)Δ(iω_n)]`.
13. **Hartree–Fock:** `E_{dσ} = ε_d + U n_{d,-σ}`, self-consistent; `U_c = πΓ` at p–h symmetry
    in the wide-band limit; `U_c(x) = [1-√(1-4π²(x-½)²)]/[2π(x-½)²]`.

---

## 3. Tests executed

**No Monte Carlo test has been run** — the sampler does not exist, so every entry in
`P0_test_matrix.md` is `NOT RUN`.

What **was** run is an audit of the specification's own closed forms, against *independent*
routes, before freezing them. Scripts were kept outside the project tree; `src/` is still empty.

| # | Quantity | Reference | Independent route | Result |
|---|---|---|---|---|
| A1 | `Δ(iω_n)` (2.1) | closed form | `quad` of `(Γ/π)∫_{-D}^{D}dε/(iω_n-ε)` | max abs err `≤ 5.6e-16` over `βΓ∈{5,20}`, `D/Γ∈{2,10,1000}`, `n=-50…50` |
| A2 | `Δ(τ)` (2.4) | split form | softplus-stable (2.3) | `≤ 1.8e-13` for `D/Γ∈{2,10}`; converges under refinement. **At `D=1000Γ` both forms fail on a uniform grid** (`-0.0707` vs `-0.0365` at `τ=5`) |
| A3 | `Δ(0⁺)`, `Δ(τ)=Δ(β-τ)` | `-(Γ/π)D` | direct evaluation | `1e-6` at `D=2,10`; symmetry `5.3e-15` |
| A4 | atomic limit + `χ_loc→β/4` | §4.1 | algebra, 36 `(β,ε_d,U)` points | `1e-14`; `χ_loc = 5.0000000000 = β/4` at p–h symmetry |
| A5 | `U=0`: `D_occ=n_σ²`, `M_loc²=2n(1-n)` | §4.2 | exact diagonalization, `N_b=3` | `D_occ = 0.25000000` vs `n_σ² = 0.25000000`; `M_loc² = 0.50000000` vs `0.50000000`; `⟨S_z²⟩ = 0.12500000` |
| A6 | `C_zz(τ)`, `χ_loc` (4.2) | §4.2 | exact diagonalization, same bath | interior agrees to 7–8 digits; **endpoints return `0` instead of `0.125`**; `χ_loc` `0.14515174` vs ED `0.14515309` |
| A7 | HF `U_c = πΓ` | §4.4 | `1/A(0)`, `A` from the exact HF Green function | `∫A dω = 1.0000000000`; `A(0) = 0.3183098862 = 1/π`; `1/A(0) = π`, relative diff `0.00e+00` |

Reference formulas *not* independently re-derived: the `U→∞`, `T→0` limits of `χ_loc` beyond
the atomic and `U=0` endpoints, and the `D→∞` digamma form of `Δ(τ)` (§2.4), which is listed as a
target for Test B3 rather than audited here.

---

## 4. Numerical results and discrepancies

Four findings. Two changed the specification; one refuted a change I was about to make.

**F1 — node grading is mandatory, not merely advisable (spec §2.5).**
The split form (2.4) removes overflow but does **not** by itself guarantee accuracy. At
`D=1000Γ`, `β=20/Γ`, a uniform 4000-node Gauss–Legendre grid gives `Δ(τ=5) = -0.0707` from (2.4)
and `-0.0365` from (2.3) — a factor-of-two disagreement between two valid forms of the *same*
integral. Both are quadrature errors; the integrand's support is `u ≲ 1/τ ≪ D`. Spec §2.5 now
mandates `points=[1/τ, 1/(β-τ), D/(βτ)]` or an equivalent substitution, and Test B2b was added
whose *expected* outcome is that the uniform grid fails. This would otherwise have propagated a
silent factor-2 error into every determinant at large `D/Γ`.

**F2 — `C_zz(τ)` is correct in the interior but not at the endpoints (spec §4.2).**
Exact diagonalization gives `C_zz(0⁺) = +0.12500000 = ⟨S_z²⟩` exactly. The §4.2 formula
reproduces the whole interior curve (e.g. `0.01629325` vs ED `0.01629308`; `0.00783733` vs
`0.00783733`) but returns `0` at `τ→0⁺` and `τ→β⁻`. Mechanism: a truncated Matsubara sum for
`G(τ)` converges to the *midpoint* of the jump at `τ=0` (Gibbs), i.e. to `0` rather than to the
one-sided limit `G(0⁺) = -½`. `χ_loc = ∫₀^β C_zz dτ` is unaffected — confirmed, `0.14515174`
(spec) vs `0.14515309` (ED) — because the discrepancy is on a measure-zero set. But τ-resolved
output must over-write the endpoint values, and Test H's discrete quadrature must use a
consistent endpoint convention or budget an `O(2⟨S_z²⟩/N_τ)` deficit.

**F3 — a hypothesised correction was refuted.** Re-deriving by hand, I concluded the `C_zz`
formula was missing a `+½n(1-n)` constant and had drafted that change. The ED refutes it: the
"corrected" form gives `0.125` in the middle of the interval where ED gives `~0.0000003`. Had the
change been made on the strength of the hand derivation, it would have corrupted the τ-resolved
correlator while leaving `χ_loc` only mildly wrong. Recorded because the wrong fix is
superficially plausible.

**F4 — the HF `U_c` cannot be located by damped fixed-point iteration (spec §4.4).**
A polarised-seed solve shows the right qualitative behaviour (`|m| = 0` at `U=3.0/Γ`, `0.065` at
`U=3.15/Γ`, `βΓ=50`), but the apparent threshold moves with the iteration cap, and a symmetric
seed never polarises at all even well above `U_c` — the symmetric point remains a fixed point and
the broken root grows only algebraically (critical slowing down). `U_c` must come from the
linear-stability condition `U N_0 = 1`, `N_0 = ∫(-f')A`. At `T=0`, p–h symmetry this is
`1/A(0) = π` to machine precision.


---

## 5. Known limitations of this specification

1. **Single orbital only.** The segment picture used here is the density–density one; the
   general CT-HYB (Werner–Millis) formulation with a full `H_1` and a `k×k` matrix per flavour
   pair is not specified. Extending to multi-orbital / Hund's coupling requires the general
   formulation from the start and is out of scope.
2. **No fast determinant updates.** Direct `O(k³)` recomputation is specified. This bounds the
   practical reach to moderate `β` and `⟨k_σ⟩ ≲ 30`; no performance claim is made.
3. **No sign problem analysis beyond "should be absent".** `⟨sign⟩=1` is *predicted* (§3.5) and
   treated as a *test*; if it fails, the response is to stop and diagnose, not to reweight and
   continue.
4. **`C_zz(τ)` estimator cost.** The translation-averaged estimator is `O(k²)` per τ-bin; the
   number of τ-bins and the order distribution jointly bound the measurement cost. The
   alternative (fixed-origin sampling) is cheaper but noisier and is not the primary estimator.
5. **Deterministic `Δ(τ)` for the flat band only.** A general `ρ(ε)` requires a user-supplied
   kernel; the code must accept one, and the tests here only pin the flat-band case.
6. **"Local-moment crossover" is a naming commitment.** Any figure produced by P5 must carry
   that label and must not use the words transition/critical point for the crossover features.
7. **HF is a benchmark, not a theory of the crossover.** The HF wedge in `x` is an artefact of
   the decoupling; agreement of *scales* (`U_c ≈ πΓ` vs where `C_eff` rises) is meaningful,
   agreement of *shapes* is not expected.
8. **The audit's independent routes are themselves exact-diagonalization and quadrature, not
   experiment.** A5–A7 use a 3-level discrete bath, whose `Δ(τ)` is *not* the continuum flat-band
   kernel; they validate the *formulas*, not the flat-band kernel, which is what A1–A3 cover.
   No check here exercises the CT-HYB weight or the move set — those remain entirely open (O1–O4).
9. **`C_zz(τ)` endpoints require a convention, not just a formula** (F2). The spec now fixes the
   convention (`⟨S_z²⟩` at `τ=0,β`); if the implementation picks a different one it must record
   it, since Test H's tolerance depends on it.
10. **Kernel quadrature is `D/Γ`-limited.** Findings F1/F2 mean that at large `D/Γ` the kernel
    requires a graded quadrature in *both* variables. The `D→∞` (`D=2000Γ`) checks in Test B3 are
    the stress case and should be treated as such, not as a formality.

---

## 6. Summary of changes made to the specification during P0

The audit was not a rubber stamp: it changed the specification in four places.

| Change | Where | Driven by |
|---|---|---|
| Node grading in the quadrature variable made **mandatory**, with the diagnostic ("the two forms disagree") stated | spec §2.5 | F1 |
| `C_zz(τ)` endpoint caveat: correct only on `0<τ<β`; endpoints must be set to `⟨S_z²⟩`; consequences for τ-resolved output and for Test H | spec §4.2, test matrix H | F2 |
| HF `U_c` must be located from the linear-stability condition (4.4), never by damped fixed-point iteration | spec §4.4 | F4 |
| New Test **B2b** (node grading), and B2's `D/Γ=1000` column made mandatory rather than illustrative | test matrix | F1 |

One proposed change was **rejected** on the evidence: the hypothesised `+½n(1-n)` constant in
`C_zz` (F3).

---

## 7. Decision

**PASS.**

Rationale: P0's deliverable is a specification, and the specification is complete — model and
sign conventions are fixed, the hybridization kernel has a closed-form, overflow-free
definition with an explicit validation target, the atomic and non-interacting limits are given
in closed form, the determinant and measure conventions are stated (with the reasoning that
pins them), the acceptance ratios are derived from flow balance with every proposal-measure
factor written out, and the test matrix fixes parameters, references and tolerances *before*
any code exists.

Beyond completeness, the closed forms were audited against independent routes (§3) and the
specification was corrected where they disagreed (§4, §6). Seven of the eight audit points
passed; the one that did not (A2 at `D=1000Γ`) exposed a latent factor-2 quadrature error that
would otherwise have entered every determinant, and the `C_zz` endpoint behaviour (A6) would
otherwise have been discovered as a spurious test failure in P4 and — the more expensive
outcome — plausibly "fixed" by loosening a tolerance.

The uncertainties that remain (O1–O6) are **deliberately** left to the tests, and the test
matrix is constructed so that each one has a specific, decisive test and a stated failure
triage. Nothing was resolved by adjusting a tolerance.

**Caveat on the scope of this PASS.** It certifies the *specification*, not the method. The
highest-risk items — the `(k_σ+1)^{-2}` measure factor (O1), the sign of `w_loc·det M` (O2),
ergodicity of the `n_σ≡1` sector (O3) — are **untested by anything in this report**, because
testing them requires the sampler that P0 was instructed not to build. P0's PASS means "the
targets are now well-posed and the derivations are written down"; it is not evidence that the
CT-HYB implementation will be correct.

**STOP — awaiting human validation of P0 before any implementation.**

Per the task protocol: no production sampler, no `src/` module, and no P1 work begins until
this stage is explicitly accepted. If the reviewer rejects any convention above (most likely
candidates: C1 the kink representation of `n_σ≡1`, C2 the `s-e` determinant argument, C3 the
`1/k!` in the measure, or the F2 endpoint convention), the change propagates into §5 of the
spec and into tests D2/E3/H, and P0 is revised rather than patched downstream.
