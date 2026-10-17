# Final research report — CT-HYB solver and the `(x, y)` local-moment crossover

Project: `anderson_cthyb/`, continuous-time hybridisation-expansion QMC for the single-orbital
Anderson impurity model.  Date: 2026-10-11.  Environment: Python 3.13.9, numpy 2.3.5, scipy
1.16.3, Windows 11.  **Git is not available** (`Is a git repository: false`), so every milestone is
recorded by file hash rather than by revision; checkpoints live under `checkpoints/`.

This report is the §14 deliverable.  It is written to be read by someone who was not present for
the run, and it distinguishes throughout between what was **measured**, what was **proved**, and
what is **not claimed**.

---

## 1. Executive summary

The deliverable is a CT-HYB solver for the single-orbital Anderson impurity model that has been
validated against four independent authorities sharing no code with it, plus a coarse `(x, y)`
scan of the local-moment crossover produced with that solver.

Three things are worth stating plainly at the top.

**1. A real defect was found, and it was found by building an independent oracle rather than by
tuning the sampler.**  The production target density carried a spurious `1/k_σ!`.  It was located
by a closed-form low-order oracle in which `k = 2` discriminates by a factor of exactly 2, and the
measured ratio is `0.997107` — 350× closer to the correct candidate than to the incorrect one
(§3).  Every earlier audit had been confined to `k ≤ 1`, where the two candidates are identical;
that is why the defect survived them.  The fix is a deletion, not an addition: no `2k ln h` term
was introduced anywhere.

**2. Two documented claims from earlier stages were withdrawn, by appending rather than by
overwriting.**  The overnight report's headline ("the sampler does not sample the Boltzmann
distribution of the model it is handed") was measured against the wrong target.  Its successor
("the lattice target is `π ∝ w·h^{2k}`, fix = add `2k ln h` to `log_rho`") was also wrong —
`h^{2k}` is a lattice cell volume, not a weight, and the two conventions agree once you stop
mixing them.  Both retractions are in the record (`docs/F8D_measure_proof.md`,
`docs/F8E_stage_report.md`, and the appended §0 of `docs/MORNING_REPORT.md`).

**3. No Kondo resonance is claimed.**  Spec §8 forbids it without a validated dynamical spectral
function.  None was computed at any point of the scan, so none is inferred.  What is reported is a
**local-moment crossover**, which is a statement about the magnitude of local moment fluctuations
as the control parameters move — not a thermodynamic phase transition.

The scan itself: **25/25 points, exit code 0, `⟨sign⟩ = 1.000000` and zero negative weights at
every one**, 38.4 minutes wall on the two permitted workers.  The measured map shows the local
moment concentrated at `x = 1/2` and building up with `y` there (`C_eff`: `0.578 → 0.768` over
`y = 1…6`) while falling at both mixed-valence edges (`0.299 → 0.114` at `x = 0`) — a smooth
crossover at every `x`, with no discontinuity at this resolution.

**One shortfall is stated rather than absorbed: 23 of the 25 points have at least one observable
flagged statistically `INSUFFICIENT`**, because `τ_int` grows with `y` and the fixed 16 000-measurement
budget does not cover it everywhere.  The error bars are the *conservative* of the two estimators
and every reading above is a 6–14σ monotone trend against them, but no crossover *scale* is quoted
and resolution was deliberately not increased (§6, and spec §8's own condition for doing so).

**4. P5's first gate run failed, and the failure is in the record.**  The full suite came back
exit code 1 on exactly one test,
`test_the_ct_hyb_solver_does_not_import_hartree_fock`:
`src/phase_scan.py` imported the mean-field benchmark, which `AGENTS.md` forbids.  The comparison
was moved to `tools/p5_hf.py`, the scan was re-run from the repaired code, and every solver number
in the regenerated artifact is **bitwise identical** to the pre-repair one (4637 scalars, every bit
equal; the only difference is the removed `hf` key).  The gate was re-run over the repaired tree and
**passed**: `python -m pytest tests/` → `369 passed, 3 skipped in 2102.53s`, **exit 0** — 372
collected, 0 failed, 0 errors (`docs/P5_pytest_final.log`).  §8 of `docs/P5_stage_report.md` is the
full account; the point of stating it here is that a report which says only "all tests pass" would
be describing the second run and quietly dropping the first.

**Verdict: P5 PASS on its own terms**, with the limitations of §6 stated rather than absorbed.

---

## 2. What was built

### 2.1 The solver

| module | role |
|---|---|
| `src/segments.py` | the segment picture: occupation functions, kink sets, interval decomposition |
| `src/local_weight.py` | `WeightModel` — the configuration weight `w(C)` and the target density |
| `src/determinant.py` | the hybridisation determinant, built and updated by full recomputation |
| `src/updates.py` | `Grid`, `LengthProposal`s, and the moves M1/M2/M3 with their MH ratios |
| `src/sampler.py` | the chain: sweep composition, RNG streams, measurement |
| `src/observables.py` | estimator assembly, `τ_int`, binning, jackknife, cross-chain `χ²` |
| `src/hartree_fock.py` | the mean-field benchmark: **nothing in the solver imports it** |
| `src/phase_scan.py` | the P5 scan driver (this stage's deliverable) |
| `tools/p5_hf.py` | the HF comparison: a *tool*, so the dependency runs `tools/ → src/` and never back |

Two architecture rules are enforced by test rather than by convention, and both read the import
graph rather than trusting that nobody would violate them:

* `src/` never imports `matplotlib` — the solver is independent of all plotting code.
* No Hartree–Fock is reachable from the solver.  The benchmark is evaluated in its own process
  path and never inside a `Sampler`, a `Chain` or a determinant; `tools/p5_hf.py` may import the
  solver, the solver may not import it.  This rule was **violated once** during P5 and caught by
  its own test (`docs/P5_stage_report.md` §8).

Three moves are proposed: M1 (insert/remove a segment pair), M2 (shift a segment endpoint), M3
(complement a spin's occupation function).  M2 is block-diagonal in `k`, and M3 preserves `k` on a
ring (runs of ones equal runs of zeros), so **M1 is the only move that can change the expansion
order** — a fact that matters for §3, because the defect lived entirely in the `k ≥ 2` sectors and
only M1 can reach them.

### 2.2 The scan

`src/phase_scan.py` + `tools/p5_run.py`, driven by `config/p5_coarse.json`, with
`tools/p5_figures.py` producing the maps and the numeric table.  The coordinate map is **read off
the spec, not chosen**: spec §1.2 fixes `x = -ε_d/U`, `y = U/Γ`; spec §1.1 fixes the energy unit
`Γ = 1`.  Together, `U = y`, `ε_d = -x·y`, `Γ = 1`.

The scan is sharded, checkpointed and resumable: one JSON record per point, appended and
`fsync`-ed as each point completes, so a run stopped by the time budget keeps everything it has
finished.  Records are written only for *completed* points — the scan file cannot contain a
half-measured point.

The Hartree–Fock comparison that spec §8 asks for alongside the maps is computed by a third tool,
`tools/p5_hf.py`, into its own artifact `results/p5_hf.json`.  It is deliberately **not** part of
the solver and not part of a scan record: `AGENTS.md` requires that the mean-field benchmark stay
outside the CT-HYB solver, and an early revision of `src/phase_scan.py` violated that by embedding
the comparison in every record.  The mandatory architecture test caught it, the code was moved, and
`docs/P5_stage_report.md` §8 is the record of the failure and the repair.

---

## 3. The measure question — the central defect, and how it was closed

This is the part of the project with the most content, and the part most worth reading.

### 3.1 The question

The spec's expansion of the partition function (5.1)–(5.5) carries a `1/k_σ!`.  Whether that
factorial survives discretisation onto a `τ` lattice was unresolved across several stages.  Two
candidates:

* **B**: `π(C) ∝ w(C)` — the `1/k_σ!` is consumed by the `k_σ!` ways of labelling the kinks.
* **C**: `π(C) ∝ w(C)/k_σ!` — the factorial survives as a measure factor.

They differ by `k_σ!`, so they are indistinguishable at `k ≤ 1`.  **Every audit before F7 was
confined to `k ≤ 1`.**  That single fact explains the whole history of this question.

### 3.2 Why the obvious numerical tests cannot settle it

Recorded because the temptation to run them is strong and they are uninformative:

* A **scalar `Z/Z_bath` test** cannot discriminate: the divergence lives in the `k ≥ 2` sectors,
  which are unconverged at any enumerable `n_τ`.  At `β = 5` the `k = 0` sector is
  `Z_at = 2.988263182e+02` while the target is `Z/Z_bath = 1.011e+05`; roughly `n_τ ≳ 30` would be
  needed, beyond the `4^n_tau` enumeration ceiling.
* **Self-consistency is not evidence.**  Under candidate C the sampler and an enumeration of the
  *same* lattice would agree with each other and both be wrong.  Any discriminator must compare
  against an authority outside the implementation.

### 3.3 How it was actually settled — four authorities, no shared code

| leg | compares | authority | discriminating power |
|---|---|---|---|
| F7 combinatorics | `(1/(2k)!)·C(2k,k) = 1/(k!·k!)` and `#cube-ordering-cells = k!·k!` | exact, analytic | cancels at all `k` |
| F8-B | `h^{2k}·Σ_C w(C)/Z_at` on a lattice vs `c_k` | F8-E ED oracle | `k=2` ratio **0.997107** (C predicts 2) |
| F8-C part 1 | chain frequencies vs exhaustive enumeration of the same lattice | complete enumeration | C rejected at **6.5–10.1 σ** |
| F8-C part 2 | chain sector ratios extrapolated `h → 0` vs `c_k` | F8-E ED oracle | C rejected at ~1.8 σ |

The F8-E oracle itself is worth a note, because it failed first and was repaired rather than
believed.  `docs/F8D_sector_oracle.py` was **self-inconsistent** — its ED fit and its config route
disagreed — and the disagreement was *inside the oracle*.  Repair (`docs/F8E_oracle_repair.py`)
found three real bugs, all in the oracle: a `T`-product ordered backwards (`V` is bilinear, hence
bosonic, but `[V(t₁), V(t₂)] ≠ 0`, so the ordering is a real choice: the correct `T`-product puts
the **later** time on the **left**), a missing `/Z₀` in a Cauchy-contour route, and a `λ` grouping
per hybridisation term instead of per coupling.  The repaired oracle computes `c_(k↑,k↓)` by four
routes sharing no extraction logic, all four hitting a closed-form toy to ratio `1.0000000000`.

**The correction that matters:** F8-D's "ED fit" column was essentially *right* and its "config
route" column was *wrong*.  F8-D had used the two routes' 15-digit internal agreement as its
strongest evidence — but both encoded the same ordering bug.  *Internal agreement between two
routes is not evidence when they share a convention.*  That sentence is the most transferable
lesson in this project.

### 3.4 The fix

`WeightModel.log_rho` (`src/local_weight.py`) no longer subtracts `lgamma(k_σ + 1)`; it is now a
named alias for `log_weight`, so the target is `ρ = w` exactly.  `log_acceptance` was **not**
touched — it was already a correct MH ratio; the entire defect was in what `log_rho` fed it.  The
legitimate `1/(k+1)` in `log_q_reverse` is preserved and is now the only one, giving
`R_ins = (w'/w)·β/((k+1)·p_l(l))`.

Comparing the proposal's `q_forward` to the true insertion probability exposed a second issue that
is *not* a defect but a convention: `Grid.log_position_density()` returns the continuum density
`-ln β` while the proposal probability is `1/n_tau = h/β`, and `UniformLength.pdf` returns the
density `1/(β-h)` while one length has probability `h/(β-h)`.  Each recorded `q_forward` is
therefore the true probability divided by `h²`.  This was **measured, not argued**
(`docs/_f8c_diag3.py`, no Monte Carlo, no weight function): the exact identity
`h²·Σ_ins q_rec + Σ_rem q_rec + invalid_mass = 1` returns `1.000000000000000` to `1e-12`, where a
genuine-probability reading would give `1/h² = 4`.

Two things were checked and were **not** defects: the P3 detailed-balance tests all run at
`h = 1`, where `π ∝ w` exactly; and `test_p3_sampling.py`'s `n_tau = 40` case asserts a different
invariant.  No test was weakened and no benchmark was modified to match the implementation — the
evidence for the fix predates the production edit (`tools/p3_reference.py`'s `log_rho` was
corrected too, with the justification order recorded in its docstring, and its independently
written `ref_log_weight` and bit-string geometry are untouched).

---

## 4. Validation

The claim "the solver is validated" is not a single test.  It is the conjunction of the axes
below, each compared against an authority that shares no code with the thing being tested.

| axis | authority | result |
|---|---|---|
| atomic limit (`Γ = 0`) | closed form | pull **+0.54** |
| particle–hole symmetry | all 4096 configurations of a small lattice | `max|w(C̄) − w(C)|/w(C) = 1.056e-14` |
| noninteracting (`U = 0`) | closed forms | pulls **−0.15, −0.51, +1.50** (`test_p4_finite_bath_ed.py[noninteracting-U0]`) |
| finite-bath ED (`U > 0`) | exact diagonalisation of the discretised bath (`test_p4_finite_bath_ed.py[interacting-U2]`) | worst pull **+1.71** |
| detailed balance | enumerated transition matrices, `h = 0.75` | `max|p·π − π| = 6.5e-19…1.1e-16` for the correct target; `5.5e-04…5.2e-02` for the wrong one |
| the measure itself | F8-E oracle + exhaustive enumeration | §3.3 |

Two of these deserve comment.

**The particle–hole axis is an exact theorem, and the test asserts it exactly.**  At `ε_d = −U/2`
the both-spin complement *is* the particle–hole transformation, so `w(C̄) = w(C)` identically and
the Metropolis rate is **exactly 1.0** — asserted as `== 1.0`, not `≈ 1.0`.  A strongly favoured
move and an exact symmetry look identical in a rate; only the exactness separates them, and the
discriminating half is that the *single-spin* complements are strictly less than 1 (exact
`0.055581`, chain `0.053969 ± 0.001700`, pull −0.95).

**The detailed-balance test had to move off `h = 1` to have power.**  At `h = 1` the two candidate
targets coincide, so every "exact" P3 test was blind to the defect by construction.  This is the
same failure of discriminating power that let the measure question survive so long, and it is why
`tests/test_lattice_measure_convention.py` enumerates at `h = 0.75`.

**Errors in my own work, recorded as errors.**  A convergence assertion that ran at `U = 0`, where
the `D_occ` gaps sit *below* the per-point error, so the ratio was unconstrained (`1.8 ± 3.6`) and
a factor-3 demand was not something the data could show — fixed by asserting only where the test
has power, not by loosening a tolerance.  An expectation in a P5 test that the mean-field `U_c`
goes to zero at the wedge edge; it goes to `2πΓ`.  A first figure panel that plotted the *symmetric*
HF branch, which is identically `m = 0` everywhere and would have produced a comparison panel of
exact zeros that looks like a working comparison.  Each is recorded in the stage report where it
occurred.

---

## 5. P5 results — the coarse `(x, y)` scan

Full detail, including the 25-row table with per-observable errors and `τ_int`, is in
`docs/P5_stage_report.md` §5.  Numbers here are the same ones.

**Run.** 25/25 points, both shards exit code 0, merged to `results/p5_coarse.jsonl` and rendered to
`results/p5_figures/` (`p5_maps.png`, `p5_profiles.png`, `p5_table.json`).  Serial cost 4119 s
across the two permitted workers = **38.4 min wall**, inside the 60-minute cap.

**Every correctness validation passes at every point:** `⟨sign⟩ = 1.000000` exactly,
`n_negative_sign = 0`, `moves_all_proposing`, `order_covers_zero`.  No negative weight was ever
produced.  The particle–hole theorem reproduces in production — the both-spin complement's
acceptance is `1.0` exactly at `x = 1/2` while the single-spin complements are `0.117` and `0.115`.

### 5.1 The map

| quantity | behaviour |
|---|---|
| `n_d` | monotone in `x` at every `y`; `= 1` at `x = 1/2` to better than `0.13 %` across a factor of 6 in `y` (particle–hole symmetry); falls with `y` at `x = 0` (0.587 → 0.320), rises at `x = 1` (1.417 → 1.631) |
| `M_loc²` | peaks at `x = 1/2` at every `y`; rises `0.7745 → 0.8939` over `y = 1…6` there, while *falling* at both edges |
| `χ_loc` | same shape; `1.4459 → 1.9209` at `x = 1/2` |
| `C_eff = 4χ_loc/β` | the crossover carrier: rises and saturates at central `x` (`0.578 → 0.768` at `x = 1/2`), falls at the edges (`0.299 → 0.114` at `x = 0`) |
| HF `\|m\|` | zero for `y ≤ 3`; at `y ≥ 4` nonzero at `x = 0.25, 0.5, 0.75` only (`0.3904` at `x=0.5, y=6`), never at `x = 0` or `1` |

Three readings, all supported and none of them a phase boundary:

**(a) `n_d` crosses 1 exactly on the particle–hole line.**  The measured `n_d(1/2, y)` is unity to
`0.13 %` across the whole `y` range — an independent symmetry the scan was not tuned to satisfy.

**(b) The local moment is concentrated at `x = 1/2` and builds up there with `y`**, while at the
two mixed-valence edges the same quantities *fall*.  "The moment is forming" and "the orbital is
emptying" are distinguishable by the sign of the `y`-derivative, and the map shows the difference
rather than assuming it.

**(c) Screening is strongest at `x = 0`** (`C_eff` lowest there, `0.114` at `y = 6`) and weakens as
the orbital empties — the direction the Haldane `T_K` estimate of §6.3 predicts.  This is a
consistency check between two independent arguments, **not** a measurement of `T_K`.

**No transition.**  `p5_profiles.png` plots each quantity against `y` at fixed `x`; every curve is
smooth at this resolution, with no discontinuity.

### 5.2 The Hartree–Fock comparison, and why two statements were kept apart

The eq. 4.4 linear-stability criterion has a real solution only for `x ∈ [0.341, 0.659]`
(`U_c = πΓ` at `x = 1/2`, rising to `2πΓ` at the edges), and there it *works*: at `x = 1/2` it
predicts instability for `y > 3.1416`, and the polarised self-consistent root is absent at `y = 3`
and present at `y = 4`, the first grid point above `π`.

Off-centre, the criterion does not exist at all while the root **does** — `m = 0.1848` at
`x = 0.25, y = 4`, and `m = 0.3426` at `y = 6`, reproducing the `0.342555` that forced the split.
So the mean-field criterion is **neither necessary nor sufficient** for a polarised mean-field
solution.  Reporting the root as though it were the criterion would have drawn a mean-field
boundary across `x = 0.25` and `0.75` where eq. 4.4 gives none.  The figure panel is labelled
"the largest self-consistent root found, NOT a boundary", and the dashed arc on the other panels
is labelled "mean-field, eq. 4.4".  Neither is a boundary of the interacting model.

### 5.3 The statistical shortfall — stated, not hidden

**23 of 25 points have at least one observable flagged `INSUFFICIENT`** by the spec §7.4
cross-check (binning vs `τ_int` error disagreement > 20 %, or Sokal window > `N/10`).  The cause
is physical: `τ_int` grows with `y` as the impurity spin fluctuates more slowly, reaching 214
sweeps at `x = 1, y = 6` and 111 at `x = 1, y = 3`, where `n_up` has `N_eff = 144` and a
cross-chain `χ²/dof = 15.28` on 1 dof (`p = 9.3e-5`) — the two chains genuinely disagree there.

This is a *statistical* shortfall and it is stated as such.  What it does not do:

* It does not invalidate the error bars' direction: `Estimate.error` is
  `max(err_τ, err_bin)` (`src/statistics.py:236`), the conservative of the two, not the flattering
  one.
* It does not change any reading in §5.1 — each is a monotone trend over five `y` values at
  6–14σ against those conservative bars.
* It **does** mean no crossover *scale* is quoted, and it is the reason resolution was not
  increased: spec §8 permits that only once statistical and systematic errors are controlled, and
  they are not.

The cross-chain `χ²` was recorded per point and deliberately **not** used as a pass/fail gate,
because spec §7.6 requires `≥ 10` chains for it to be one and this scan ran 2.  No point was
re-run with more sweeps and no tolerance was relaxed.

**A reproducibility gap, recorded:** `_estimate_dict` does not serialise `Estimate.window` or
`.plateau`, so *which* trigger fired cannot be recovered from the artifact.  The classification
(70 flagged pairs: 51 certainly the disagreement trigger, 18 window-or-low-`τ`, 1 ambiguous) was
reconstructed from `error = max(err_τ, err_bin)`.  The serializer was not patched after the fact,
to keep the delivered artifact consistent with the code revision that produced it.  Adding those
two fields is the recommended first change in any continuation.

---

## 6. Limitations and scope

These are stated, not absorbed.  None of them is hidden inside a tolerance.

**6.1 Discretisation bias is quantified, not extrapolated away.**  The scan runs on a `τ` lattice
with `h = β/n_τ = 0.15625`, the finest rung of the P4 finite-bath ED ladder
(`0.625 → 0.3125 → 0.15625`, `D_occ` gaps `2.46e-2 → 8.78e-3 → 1.52e-3`, a factor 16).  The
residual `O(h)` bias at the finest rung is of order the last gap, which is *not* negligible
against some of the statistical errors in the scan.  **The scan's systematic floor is therefore
the discretisation, not the Monte Carlo precision**, and the figures say so.

**6.2 The scan runs on the lattice because the continuum path is unvalidated.**  `src/updates.py`
contains a complete continuum implementation (`Grid(beta)` with `n_tau=None` and the
`TruncatedExponential` length proposal) which its own docstring calls "the production setting".
That path is **referenced nowhere else in the repository** — no test, no tool, no benchmark
constructs `Grid(beta)` without `n_tau`, and `TruncatedExponential` appears only in its own
definition and in `__all__`.  Every exact statement P3 and P4 established is a statement about the
lattice.  Making the production scan the first ever exercise of an unvalidated path, at the last
stage, to buy an `O(h)` improvement that is instead quantified, would have been the wrong trade.

**6.3 `β = 10`, not the P0 plan's `β = 20`, and `y = 12` is out of scope.**  The resource rules
cap the entire P5 scan at 60 minutes and `β = 20` doubles the cost per sweep.  At `Γ = 1` the
Haldane estimate `T_K ≈ D√(ρU/2)·e^{−πU/(8Γ)}` gives `T_K ≈ 4.6` at `y = 2` and `≈ 1.6` at
`y = 6`, against `T = 0.1` — so the mapped grid is in the low-temperature regime.  At the P0
plan's `y = 12` the same estimate gives `T_K ≈ 0.22`, which would require `β = 20`; **`y = 12` is
therefore declared out of scope in this pass**, in writing, rather than quietly dropped from the
axis.

**6.4 Two chains per point, so the spec's cross-chain `χ²` gate is not met at the point level.**
Spec §7.6 requires `≥ 10` chains for the reduced `χ²` to be a meaningful convergence test.
`chi2_over_chains` is recorded per point but is **not used as a pass/fail gate**, because with two
chains it does not have the power to be one.  Statistical convergence is instead established by
`τ_int` / binning / `N_eff` per observable.

**6.5 No dynamical spectral function, so no Kondo resonance is claimed.**  Spec §8 is explicit,
and the constraint binds: `A(ω)` was not computed, and no feature of the maps is interpreted as a
Kondo resonance.  The `C_eff` panel is a *Curie weight* — a statement about the fraction of the
local moment that is unscreened — and it is not an order parameter (spec §6.4 says so directly:
"None of them is an order parameter").

**6.6 `⟨S_z⟩ ≡ 0` everywhere.**  There is no field and no symmetry breaking in the model, so the
magnetisation is identically zero at every point and is never an order parameter here
(`AGENTS.md`).  A crossover is visible in the *fluctuations*, not in a condensate.

**6.7 Mean-field comparison is a criterion, not a boundary.**  The HF arc drawn on the maps is
where the linear-stability condition `U N_0(E_d) = 1` (spec eq. 4.4) is satisfied.  It is *not* a
boundary of the interacting model, and the maps label it as such on the figure itself.  The
instability region is a **band** of half-width `1/(2π) ≈ 0.159` in `x` centred on `1/2`, outside
which `U_c` is not real.  Separately, whether a *polarised self-consistent root exists* is a
different question with a different answer, and the two live in separate record fields (§5).

---

## 7. Reproduction

Every number in this report is regenerable from the repository as it stands.

```bash
# 1. the full mandatory suite (the solver's validation, a property of the code revision)
#    NOTE: do NOT add -q.  pyproject.toml already sets addopts = "-q", and a second one makes
#    it "-qq", which suppresses the "N passed, M skipped in Ts" summary line -- the log then
#    records an exit code and no counts.  Learned by running it.
python -m pytest tests/

# 2. the P5 scan (25 points, ~38 min wall on the two workers the rules allow)
python tools/p5_run.py --config config/p5_coarse.json --out results/p5_coarse_shard0.jsonl --shard 0 --count 2
python tools/p5_run.py --config config/p5_coarse.json --out results/p5_coarse_shard1.jsonl --shard 1 --count 2

# 3. merge, then the Hartree-Fock benchmark, then render
python tools/p5_run.py --merge results/p5_coarse_shard0.jsonl results/p5_coarse_shard1.jsonl \
                       --out results/p5_coarse.jsonl
python tools/p5_hf.py --scan results/p5_coarse.jsonl --out results/p5_hf.json
python tools/p5_figures.py --scan results/p5_coarse.jsonl --hf results/p5_hf.json \
                           --outdir results/p5_figures
```

Step 3 is three commands and not one because the Hartree–Fock comparison is a **benchmark**, and
`AGENTS.md` forbids it inside the solver: it is computed in `tools/`, written to its own artifact,
and never enters a scan record.  `tools/p5_figures.py` requires `--hf` and checks the artifact's
recorded SHA-256 against the scan file, so the HF panel cannot be drawn from a different run than
the data it sits beside.  See `docs/P5_stage_report.md` §8 for the gate failure that forced this
separation.

Every run is deterministic: seeds are explicit (`numpy.random.PCG64` with a `SeedSequence`, spawned
per RNG stream; `numpy.random.seed` and legacy `RandomState` are forbidden and absent).  Each
record carries the resolved config, the RNG type/seed/stream list, sweep counts, per-observable
value ± error ± `τ_int` ± `N_eff`, `⟨sign⟩`, per-move acceptance rates, the order histogram, and
the validation flags — so a reader can re-derive any quoted number without re-running anything.

That determinism was checked rather than assumed.  The scan was run twice end to end — once before
the §8 repair and once after — and `docs/P5R2_reproducibility_check.py` compares the two files
field by field.  Every remaining number is **bitwise identical** across all 25 points; only the
removed `hf` block differs.  A separate script and a separate report of its result, because "the
change was only a deletion" is a claim, and this is the evidence for it.

A stopped scan resumes rather than restarts: points already in the output file are skipped, and
nothing is dropped.  A file truncated mid-line (a hard kill) still loads.

---

## 8. Integrity statement

Per §15, the non-negotiable conditions, stated against what actually happened:

* **No PASS is claimed where a mandatory validation failed.**  The P4 stage was recorded BLOCKED
  twice, and those records stand in `docs/P4_stage_report.md`, `docs/P3R_stage_report.md` and the
  headline of `docs/MORNING_REPORT.md`.  P5's first gate run failed on one architecture test; the
  PASS recorded here is the **second** run's, after the defect was repaired and the artifact
  regenerated, and the failure is stated in §1 and in full in `docs/P5_stage_report.md` §8 rather
  than dropped.  Until that repair the P5 verdict recorded in these documents was provisional, and
  the documents were corrected rather than left standing.
* **No failed test was hidden or deleted.**  The failing regression
  `tests/test_expansion_measure.py::test_target_density_carries_no_residual_factorial` was written
  *before* the fix, failed by exactly `ln 2`, and now passes **unmodified**.
* **No numerical result is invented.**  Every number in this report is transcribed from a log
  file, a JSON record or a test output, and every such file is named where it is cited.
* **Monte Carlo statistical precision is not confused with physical correctness.**  §6.1 states the
  systematic floor explicitly; the per-point `τ_int`/`N_eff` are recorded per observable rather
  than as a single global claim.
* **No Hamiltonian convention was changed silently.**  The measure convention changed once, with
  four independent authorities, four delivered documents, and an appended correction to two
  earlier reports.
* **No arbitrary threshold is treated as a phase boundary.**  The output is a crossover map;
  `⟨S_z⟩ ≡ 0` is never an order parameter; the HF arc is labelled as a mean-field criterion on
  every figure.
* **No discrepancy was hidden by increasing sweeps.**  The one large discrepancy found in F8-C
  (`2141.96 σ`) was resolved by *correcting the target*, and every chain number was byte-identical
  before and after — the sweep count was not touched.
* **`⟨sign⟩` was tracked and asserted at every point.**  For this model `⟨sign⟩ < 1` means a bug,
  not physics, so the scan asserts it and **stops** rather than discarding negative weights.
* **Nothing was overwritten and nothing was pushed.**  Every correction to an earlier report was
  appended.  Git is unavailable, so `checkpoints/` holds recoverable baselines with manifests
  (`P4R_baseline/`, `F8E_baseline/`, `F8B_after/`), and file hashes are recorded before and after
  every production edit.
