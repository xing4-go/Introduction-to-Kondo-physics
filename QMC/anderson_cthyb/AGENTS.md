# AGENTS.md — execution protocol

Project: CT-HYB QMC solver for the single-orbital Anderson impurity model, culminating in a
**local-moment crossover map** in the plane `x = -ε_d/U`, `y = U/Γ`.

Read `docs/P0_physics_spec.md` before touching any physics code. It is the normative document.

---

## Stage gates

| Stage | Scope | Gate to enter |
|---|---|---|
| P0 | physics spec, sign conventions, atomic-limit formulas, detailed-balance plan, test matrix | — (done) |
| P1 | atomic-limit reference: `model.py`, `atomic_exact.py`, `atomic_matrix.py`, `matsubara.py`, `small_bath_ed.py` + Tests A (paths), A2 (limits), A3 (Green's), A4 (F2) | P0 PASS — **done, PASS** |
| P2 | `hybridization.py`, `determinant.py` + Tests B0, B1a, B2, B2b, B3, F1 | P1 PASS |
| P3 | `segments.py`, `local_weight.py`, `updates.py`, `sampler.py` + Tests D1, D2, D3, E1–E4 | P2 PASS |
| P4 | `observables.py`, `statistics.py`, `hartree_fock.py`, ED benchmark + Tests B1, C, F, G1–G4, H | P3 PASS |
| P5 | `phase_scan.py`, production (x,y) scan, heatmaps | P4 PASS, all tests PASS |

The P1 authorization **replaced** the originally planned P1 contents — the modules
`hybridization.py`, `segments.py`, `local_weight.py` and Tests A/A2/A3/B2/B2b/B3 — with the
atomic-limit reference. Those modules and tests are re-gated into P2 and P3 above; the exact
split is fixed on P1 acceptance and is not assumed here.

## At the end of every stage, report

1. files created / modified
2. mathematical formulas implemented
3. tests executed (with the numbers, not just names)
4. numerical results and discrepancies
5. known limitations
6. **decision: PASS or STOP**

## Hard rules

* **If a validation fails, STOP.** Identify the first divergent intermediate quantity and its
  likely cause. Report it.
* **Do not hide discrepancies by increasing Monte Carlo sweeps.** More sweeps may be used to fix
  a *statistical* shortfall only if the shortfall is stated as statistical.
* **Do not modify a benchmark to match the implementation.** If they disagree, the
  implementation is wrong until proven otherwise.
* **Do not proceed to the next stage until the current stage passes.**
* **Never silently discard negative weights.** Track `⟨sign⟩`; `⟨sign⟩ < 1` for this model means
  a bug, not physics — stop.
* **Do not identify an arbitrary colour threshold as a true phase transition.** Output is a
  *crossover map*. `⟨S_z⟩ ≡ 0` is never an order parameter here.
* **No Sherman–Morrison / delayed determinant updates** until the direct-recomputation
  reference passes every mandatory test, and then only as a separately validated change with an
  equivalence test against direct recomputation.
* **Never estimate errors by treating correlated measurements as independent.** Binning /
  `τ_int` / jackknife only.
* **Avoid `U = 0`** when converting `x → ε_d = -xU`. The `U=0` slice is a separate calculation.
* **`Δ` is reserved.** `Δ(τ)`, `Δ(iω_n)` mean the hybridization kernel and nothing else.
* **Grade the kernel quadrature.** A valid closed form is not a valid evaluation: at large
  `D/Γ` the `Δ(τ)` quadrature needs nodes graded at `u ~ 1/τ` (spec §2.5, finding F1). If two
  independent forms of `Δ(τ)` ever disagree, that is a quadrature bug — stop and grade the grid;
  do **not** pick the form that looks better.
* **`C_zz(τ)` endpoints are a convention.** Set `C_zz(0)=C_zz(β)=⟨S_z²⟩` explicitly; a truncated
  Matsubara sum returns `0` there (spec §4.2, finding F2). Record the convention used with the
  results, since Test H's tolerance depends on it.
* **Identity (4.2) is a `U = 0` identity** (finding F5, P1). At `U > 0` the Wick factorisation
  fails and the formula is wrong by up to 70 % (measured: ratio `1.2e−14` at `U=0`, `1.8e−01`,
  `5.7e−01`, `7.0e−01` at `U = 1, 2, 4`). **Never** build a `τ`-resolved `C_zz` estimator from a
  product of impurity Green's functions at `U > 0`; measure the bosonic correlator, or bin `τ`
  directly from the configuration.
* **Prefer the better-conditioned closed form for moments.** `M_loc² = n_↑ + n_↓ − 2 D_occ` is a
  difference of `O(1)` terms and loses any value below the round-off floor of those terms
  (measured: returns exactly `0.0` where `M_loc² = 8.5e−18`). At `h = 0` use
  `M_loc² = 2e^{−βε_d}/Z_at`. This is a P4 requirement, not an optional tidy-up.
* **Locate the HF `U_c` from linear stability**, `U N_0 = 1` (spec eq. 4.4) — never by watching a
  damped fixed-point iteration, which cannot see the transition (finding F4).
* **No Hartree–Fock inside the CT-HYB solver.** HF lives in `hartree_fock.py` and is a
  benchmark only.
* `src/` must never import `matplotlib`. The solver is independent of all plotting code.

## Reproducibility

Every result file records: physical parameters with units, `(x,y)`, RNG type/seed/streams,
sweep counts, per-observable value ± error ± `τ_int` ± `N_eff`, `⟨sign⟩`, per-move acceptance
rates, order statistics, validation status of every mandatory test, and the resolved config.

Seeds are explicit. `numpy.random.seed` / legacy `RandomState` are forbidden.
