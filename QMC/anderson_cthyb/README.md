# anderson_cthyb

Continuous-time hybridization-expansion (CT-HYB) quantum Monte Carlo for the single-orbital
Anderson impurity model, used to map the **local-moment crossover** in the plane

```
x = -ε_d / U        y = U / Γ
```

with `Γ = 1` as the energy unit, `μ = 0`, a flat conduction band of half-width `D`, zero
magnetic field, and a density–density interaction `U n↑ n↓`.

## Status

**P1 complete — atomic-limit reference. Still no Monte Carlo sampler. Awaiting review.**

`src/` now contains `model.py` (frozen parameter record), `atomic_exact.py` (closed-form
statistical mechanics of the four-state impurity), `atomic_matrix.py` (the same observables as
explicit 4×4 traces — a path that shares no code with the closed forms), `matsubara.py`
(grids and Fourier transforms, with the statistics explicit in every name), and
`small_bath_ed.py` (an exact-diagonalisation oracle for the impurity plus a discrete bath,
independent of both other paths and **not** a CT-HYB component).

`python -m pytest -q` → **135 passed, 1 skipped** (the skip is a test that does not apply to its
parameter point). The two independent paths agree to `2.97e−14` absolute worst case over 12 540
comparisons.

The stage decision, the formulas, the exact numbers and the known limitations are in
[`docs/P1_stage_report.md`](docs/P1_stage_report.md). Finding **F2** — the `C_zz(τ)` endpoint —
is re-derived from scratch, with derivation and numerics, in
[`docs/P1_F2_investigation.md`](docs/P1_F2_investigation.md); the defect is exactly `−1/8` at
`U = 0`, independent of `n`, `β`, `Γ` and the truncation order. Two things came out of P1 that
change later stages: **F5** — identity (4.2) is exact *only* at `U = 0` and is wrong by up to
70 % at `U > 0`, so `C_zz(τ)` may never be built from a product of impurity Green's functions
there; and a measured conditioning limit of the `M_loc²` difference form, with a written remedy
for P4.

Nothing in P1 validates a Monte Carlo weight, a proposal density or an acceptance ratio. Those
need the sampler, and the three open items O1–O3 from P0 remain **open**.

## What this is not

* It is **not** a phase-diagram calculation. The metallic single-impurity Anderson model at
  zero field has no spontaneous symmetry breaking: `⟨S_z⟩ ≡ 0` at every parameter point. What
  is mapped is where a **local moment forms and how strongly it fluctuates**, which is a smooth
  crossover.
* It is **not** a Hartree–Fock calculation. HF is implemented separately, in
  `src/hartree_fock.py`, purely as a benchmark — its mean-field `U_c = πΓ` at particle–hole
  symmetry is compared against the exact crossover scale, and the two are different physical
  quantities (see spec §4.4).

## Layout

```
anderson_cthyb/
├── docs/        P0 spec + test matrix; P1 stage report + F2 investigation
├── config/      default.yaml — all run defaults
├── src/         P1: model, atomic_exact, atomic_matrix, matsubara, small_bath_ed
│                P2+: hybridization, determinant, segments, local_weight,
│                     updates, sampler, observables, statistics, hartree_fock, phase_scan
├── tests/       A–H per docs/P0_test_matrix.md (P1: test_atomic_paths, test_atomic_limits,
│                test_atomic_greens, test_f2_endpoint)
├── tools/       reporting scripts, e.g. f2_report.py (never imported by src/)
├── benchmarks/  plotting and figure scripts (never imported by src/)
└── results/     JSON results + resolved configs
```

## Install

```
python -m pip install -e ".[dev]"
```

Requires Python ≥ 3.10 with numpy, scipy, matplotlib, PyYAML (pytest for the test suite).

## Run the tests

```
python -m pytest
```

Test tolerances are fixed in `docs/P0_test_matrix.md` **before** implementation and are not
adjusted to make a test pass.

## Reading the physics

Start with spec §2 (the hybridization kernel and its sign convention) and §5 (the move set and
the acceptance ratios). Those two sections contain every convention that can silently invert a
sign or bias an observable.
