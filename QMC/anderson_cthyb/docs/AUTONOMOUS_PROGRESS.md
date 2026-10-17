# AUTONOMOUS_PROGRESS — running ledger

**Project:** `anderson_cthyb` — single-orbital Anderson impurity model, CT-HYB QMC.
**Order in force:** FULL AUTONOMOUS RESEARCH AUTHORIZATION (§1–§15), sequence
**F8-E → F8-B → F8-C → P3 revalidation → P4 → P5**.
**Date opened:** 2026-10-11. Git unavailable (`Is a git repository: false`) ⇒ local checkpoints.

This ledger records **actual commands, exit codes, seeds and computational parameters**, and
separates **completed** work from **proposed** work, per §13.

---

## Standing computational envelope (§11)

| limit | value |
|---|---|
| CPU-intensive workers | ≤ 2 |
| process memory | ≤ 4 GB |
| diagnostic time | ≤ 5 min per individual diagnostic |
| MC benchmark time | ≤ 20 min |
| whole P5 scan | ≤ 60 min |
| sweeps per point | 10 000 thermalisation / 50 000 measurement |

All modifications restricted to `anderson_cthyb/`. No remote code execution, no untrusted
installation, no destructive operations, no pushes.

---

## Stage F8-E — independent oracle repair — **PASS** (2026-10-11)

**Completed.**

* `docs/F8E_oracle_repair.py` written: four routes that share no coefficient-extraction logic,
  plus a closed-form toy anchor.
* `docs/F8E_stage_report.md` written (decision: **PASS**).
* `docs/F8E_run.log` — archived output of the executed command.
* `docs/_f8e_debug.py`, `docs/_f8e_debug2.py` — scratch diagnostics (retained as the record).

**Command (verbatim):**
```
python -I docs/F8E_oracle_repair.py
```
**Exit code:** `0`. **Seed:** not applicable (fully deterministic; no RNG).
**Resources:** single process, < 200 MB, ≈ 40 s.

**Three defects found and fixed in the oracle (not in production code):**

| # | defect | evidence that located it |
|---|---|---|
| 1 | `_chain` built the bosonic-bilinear T-product **earliest-on-left**; the correct T-product puts the **later** time on the left | route 3 carried an unexplained constant `3.0518`; the two orderings differ (`∫_{τ₁>τ₂}=1.639033` vs `∫_{τ₁<τ₂}=5.002112` in `Tr[e^{−βH₀}···]` units) |
| 2 | `route2` never divided by `Z₀` | its toy ratio was exactly `Z₀ = 7.3266477314` |
| 3 | `Model.V` grouped per hybridisation *term* (4) instead of per *coupling* (2) | `IndexError: tuple index out of range` in `route2`; spinful `route3` slots undefined |

Plus a conditioning fix: route 1's monomial least-squares fit replaced by an orthonormal
shifted-Legendre projection (§10 permits stable numerical algorithms).

**Result — toy anchor (closed form `c₂ = +2.237083498574e-01`):**

| route | value | ratio |
|---|---|---|
| route 1 ED + Legendre | `+2.237083498571e-01` | `1.0000000000` |
| route 2 `expm` + Cauchy contour | `+2.237083498574e-01` | `1.0000000000` |
| route 3 many-body Dyson | `+2.237083498574e-01` | `1.0000000000` |
| explicit split-cube integral | `+2.237083498574e-01` | `1.0000000000` |

**Result — spinful model** (`dim 64`, `β = 2`, `U = 1.2`, `ε_d = −0.5`, bath `ε_c = [−0.7, +0.6]`,
`V = [0.4, 0.3]`, `Z₀ = 3.0749646907e+02`), coefficient of `λ_↑^{2k↑}λ_↓^{2k↓}` in `Z/Z₀`:

| `(k↑,k↓)` | route 1 | route 2 | route 3 |
|---|---|---|---|
| `(1,0)` | `+1.9706535711347656e-01` | `+1.9706535711318462e-01` | `+1.9706535711318432e-01` |
| `(0,1)` | `+1.9706535711269302e-01` | `+1.9706535711318432e-01` | `+1.9706535711318432e-01` |
| `(1,1)` | `+4.2135047709627317e-02` | `+4.2135047661972444e-02` | `+4.2135047661965373e-02` |
| `(2,0)` | `+1.4502323097464681e-02` | `+1.4502323134438212e-02` | `+1.4502323134470547e-02` |
| `(0,2)` | `+1.4502323166300058e-02` | `+1.4502323134431873e-02` | `+1.4502323134470547e-02` |

* worst route 2 vs route 3 (no shared logic): **`2.67e-12`**
* worst route 1 vs route 3: **`2.55e-09`**, inside route 1's *measured* floor
  (`3.1e-12 … 7.8e-09`, and the discrepancy **grows** with Legendre degree ⇒ round-off, not
  truncation)
* tolerances are justified by an independent error analysis of each route's own floor (§9).
  **No tolerance was weakened and no benchmark altered.**

**Correction to the record.** F8-D §5 concluded its *config* side was sound and its *ED* side
self-inconsistent. This is **inverted**: the F8-D "ED fit" values are correct to `1.9e-06 …
1.9e-03`, while the F8-D "config route" values are wrong by `5.99e-02 … 2.61e+00`, and the
`(1,0)` closed-form anchor `1.852709331568392e-01` it relied on was wrong by `5.99e-02` (it
encoded the same ordering error as the quadrature it "confirmed"). **F8-D's use of that anchor as
its strongest evidence is retracted.** F8-D's analytic §1–§3 and its `h^{2k}` cell-volume /
`h → 0` analysis are independent of the oracle and still stand. **F8-E does not by itself decide
Candidate B vs C** — it supplies a trustworthy oracle for F8-B.

**Production code untouched** — hashes re-verified (`certutil -hashfile … SHA256`), all three
matching the frozen baseline; see `checkpoints/F8E_baseline/MANIFEST.md`.

**Pre-existing defect noted, not repaired (superseded):** `docs/F8D_sector_oracle.py` remains the
defective oracle; its config side carries the T-ordering error. It is retained as the record and
must **not** be used as an oracle. Do not delete it.

---

## Stage F8-B — remove the spurious factorial from the canonical target density — **PASS** (2026-10-11)

**Completed.** Full report: `docs/F8B_stage_report.md`.

### B-vs-C is now settled by an independent measurement, not by argument

`docs/F8B_measure_discriminator.py` (created) sums the **production** `WeightModel` weight over
the `(k_↑, k_↓ = 0)` sectors of a lattice, using the **independent bit-string geometry** of
`tools/p3_reference.py`, and compares `h^{2k} S_k / Z_at` against the **F8-E oracle** exact
coefficients. It shares no coefficient-extraction logic with either.

Identity used: `Σ_C w(C) = Z/Z_bath`, hence `c_{k↑,k_↓} = Σ_{C ∈ sector} w(C)/Z_at`.

| quantity | value |
|---|---|
| `Z_at` (production `atomic_limit_terms().sum()`) | `7.106883702953730` |
| exact `c_{1,0}` (F8-E oracle) | `1.9706535711318432e-01` |
| exact `c_{2,0}` (F8-E oracle) | `1.4502323134470547e-02` |
| **`k=1` calibration**, `h→0` (last 5 pts, quadratic) | **`0.999998`** (resid `1.2e-08`) |
| **`k=2` discriminator**, `h→0` | **`0.997107`** (resid `1.3e-05`) |
| distance to `1` (candidate B) / to `2` (candidate C) | `0.002893` / `1.002893` |

**⇒ candidate B, by a factor of 350.** The `k=1` row is a calibration against an exact number the
fit never saw, which is what licenses the `k=2` row.

Two traps found and fixed **in my own script** (not physics), both of which had produced a
spurious factor `3.42` on the first run: (a) the missing `/Z_at`; (b) convention C1 — the
`k_σ = 0` sector covers **both** the empty and the **fully occupied** spin sector, so a
`(k_↑, 0)` sum must include `l_↓ = β`.

**Command (verbatim):** `python -I docs/F8B_measure_discriminator.py` — exit `0`, output archived
to `docs/F8B_run.log`. Deterministic, no RNG, < 5 s.

### Production change — the smallest necessary component

* `src/local_weight.py` — `WeightModel.log_rho` no longer subtracts `lgamma(k_σ + 1)`; it is now a
  named alias for `log_weight`, so the target is `ρ(C) = w(C)`. The now-unused `lgamma` import was
  dropped. **No `2k·ln h` term introduced anywhere.**
* `src/updates.py` — **no logic changed.** `log_acceptance` was already a correct
  Metropolis–Hastings ratio; the whole defect was in what `log_rho` fed it. The legitimate
  `log_q_reverse = log_branch - np.log(k+1)` is preserved and is now the **only** `(k+1)`, giving
  `R_ins = (w'/w)·β/((k+1)·p_l(l))`. Three false statements corrected (module docstring,
  `log_acceptance` docstring, `UniformLength` docstring). Nothing was removed mechanically: the
  edit is one `lgamma` deletion in the target, not a search-and-replace on `(k+1)`.
* `src/sampler.py` — two docstrings corrected. No logic changed.
* `src/determinant.py` — **untouched** (`89be4b0f…`); F8-D's canonicalisation convention is
  already honoured and was verified, not rewritten.

M2 / M3 / M3b were **checked, not changed**: their proposal is symmetric or identically `1`, so
`R = w'/w` and the `1/k!` was a common factor that cancelled.

### `tools/p3_reference.py` — a documented convention correction

Its `log_rho` previously encoded candidate **C** (`lgamma` subtraction). Corrected to return
`ref_log_weight` unchanged. The justification order is recorded in the module docstring: F7
combinatorics → F8-A/F8-D cell volume → **the F8-B forward measurement above**. The evidence
predates the production edit, so AGENTS.md's "do not modify a benchmark to match the
implementation" is satisfied. `ref_log_weight` (its own determinant loop) and the bit-string
geometry are **untouched**, so Test D1 still means "the production weight equals an independently
written one".

### Tests

* `tests/test_expansion_measure.py::test_target_density_carries_no_residual_factorial` —
  previously failing by exactly `ln 2`; **now passes, unmodified**. Kept, not deleted.
* New `tests/test_p3_detailed_balance.py::test_m1_insertion_acceptance_has_exactly_one_removal_factor`
  — pins `R_ins` on `120` insertions against a hand-written closed form derived from the
  implemented proposal densities (the step's own `log_q_*` are deliberately not used).
* Three docstrings in `tests/test_p3_detailed_balance.py` updated.

**Full suite (verbatim):**
```
python -I -m pytest tests/ -o addopts="" -v -p no:cacheprovider --durations=15
```
**Exit code `0`. `326 passed, 1 skipped, 0 failed` in `1522.54 s` (25:22).** Log:
`docs/F8B_pytest.log`.

Post-final-edit re-run of the six P3/expansion test files (i.e. with every file in its final
revised state):
```
python -I -m pytest tests/test_p3_detailed_balance.py tests/test_p3_ergodicity.py tests/test_p3_geometry.py tests/test_p3_sampling.py tests/test_expansion_measure.py tests/test_expansion_determinant.py -o addopts="" -q -p no:cacheprovider
```
**Exit code `0`. `63 passed` in `1021.37 s` (17:01).** Log: `docs/F8B_pytest_p3.log`.

**F7 wall-time loose end closed:** `--durations` shows
`test_p3_ergodicity.py::test_e2_joint_graph_is_irreducible` alone costs **401.86 s** (a BFS over
the full `4096`-state joint space) and `test_d2_joint_space_both_spins_move` another `156.35 s`.
The old "249 s → 1253 s" swing is machine load on two exhaustive enumerations, not a hang or a
leak. No test semantics were altered.

### Hashes (post-edit)

| file | SHA-256 |
|---|---|
| `src/local_weight.py` | `9c06bf1677f596ec7257dabc5c0de9d9b8bedc14baa81aef554a71a83fae9452` |
| `src/updates.py` | `8551d2a1192d4320bbcae49c71e76d5dae157f301329543512af938f41e22e89` |
| `src/sampler.py` | `ea517cb6588c0768a02aaba5cc8038ec30c6db5c60950e11c7053175e76f6e42` |
| `tools/p3_reference.py` | `84ce17c8cd9d448311bccb29171169dc81f724344f03bdd2627daa77da6ed067` |
| `src/determinant.py` | `89be4b0f…` (unchanged) |

Pre-edit baseline: `checkpoints/F8E_baseline/`. Post-edit copies:
`checkpoints/F8B_after/`.

---

## Stage F8-C — **PASS** (2026-10-11)

Per §5 of the authorisation. Design note: self-consistency alone is **not** sufficient — under
candidate C the sampler and its own enumeration would agree with each other and both be wrong.  So
F8-C was built as **three legs against three authorities that share no code**:

| leg | compares | authority | B-vs-C power |
|---|---|---|---|
| F8-B | `h^{2k}·Σ_C w(C)/Z_at` on a lattice vs `c_k` | F8-E ED oracle | k=2 ratio → **0.997107** (C predicts 2) |
| F8-C part 1 | chain frequencies vs **exhaustive enumeration** of the same lattice | complete enumeration | C rejected at **6.5–10.1 σ** |
| F8-C part 2 | chain sector ratios extrapolated `h → 0` vs `c_k` | F8-E ED oracle | C rejected at ~1.8 σ |

**Part 1 result** (`docs/F8C_lattice_stationarity.py` → `docs/F8C_lattice_run.log`, `n_tau = 10`,
`h = 0.2`; enumeration 544.6 s over `1024 × 1024` pairs; 8 seeds × 30 000 measurements,
`τ_int = 1.38`, `χ²_red = 1.00`, `⟨sign⟩ = 1.00000`):

**worst |pull| vs candidate B = 1.78** → PASS.  Discriminating rows `(2,0),(0,2),(2,1),(1,2)`
reject candidate C at `+10.06, +9.81, +6.91, +6.52 σ`.  No extrapolation, no estimated
normalisation, no fitted tolerance.

**Part 2 result** (`docs/F8C_sampler_validation.py` → `docs/F8C_run.log`, `n_tau = 8…32`;
8 seeds × 30 000 measurements; wall 28.8 min): **worst |pull| vs candidate B = 0.91** → PASS.
Discriminating rows `R(2,0)/R_B = 0.99183` (pull −0.03) and `R(0,2)/R_B = 1.06968` (pull 0.26),
against a candidate-C displacement of 50 %.  `⟨sign⟩ = 1.00000` at every lattice.

### The one failure, and it was in my test (not production)

Part 1's **first** run compared the chain against `π ∝ w` and failed at **2141.96 σ**.  §9 protocol,
in full:

* **H1 (not equilibrated) refuted** — 10× sweeps moved `⟨k_↑⟩` from 0.1434 to 0.1435, against a
  0.63 discrepancy.
* **H3 (wrong labelling/enumeration) refuted** — the enumeration reproduces F8-B's independent
  `sector_sums` to rel. 0.0 and `S[(0,0)] = Z_at` exactly.
* **H2 confirmed** (`docs/_f8c_diag2.py`): the chain tracks `h^{2k}w`, not `w`.

> `n_tau = 8`: worst |pull| `h^{2k}w → 2.67` vs `w → 3312.25`
> `n_tau = 6`: worst |pull| `h^{2k}w → 3.59` vs `w → 2012.59`

**Root cause.**  The lattice stationary measure is `π(C) ∝ h^{2k(C)} w(C)` — the discretisation of
the physical measure `w(C) ds dl`.  `tools/p3_reference.py` already states: *"On a lattice with
`beta = n_tau` (`h = 1`) the target is therefore `pi(C) ∝ w(C)` … No `2k ln h` term appears
anywhere: `h^{2k}` is a lattice cell volume, not a weight."*  **Attempt 1 applied that `h = 1`
identity at `h = 0.2`.**  Mechanism, `src/updates.py`: `Grid.log_position_density()` (`:113`)
returns the continuum density `-ln β` where the proposal probability is `1/n_tau = h/β`, and
`UniformLength.pdf` (`:191`) returns the density `1/(β−h)` where one length has probability
`h/(β−h)`; insertions use both (`:349`), so each recorded `q_forward` is the true probability
divided by `h²`, while the removal `1/(k+1)` (`:351`) is exact.

**Mechanism measured, not just read** (`docs/_f8c_diag3.py`, no Monte Carlo, no weight function,
`n_tau = 4`, `h = 0.5`): the exact identity
`h²·Σ_ins q_rec + Σ_rem q_rec + invalid_mass = 1` returns **1.000000000000000** in both test cases
(tolerance 1e-12); were the densities genuine probabilities the sum would be `1/h² = 4`.  Frequency
test agrees to ~2 % on 200 000 draws.

**Confronting the failure with the corrected target:** every chain number is **identical** to
attempt 1's (`P(0,0) = 7.186125e-01`, `P(1,0) = 1.231000e-01`, …).  Only the target changed —
`S_k/ΣS` → `h^{2k}S_k/Σ h^{2k}S` — and the worst pull moved **2141.96 → 1.78**.  No sweep count was
increased anywhere in this stage.

**§4's instruction not to introduce an artificial `2k ln h` term is vindicated by measurement:**
adding one would have driven the chain to `w`, the *wrong* measure.

### Scope cross-check — nothing else is affected

* F8-B already used the cell volume (`c_k ≈ h^{2k}S_k/Z_at`, lines 143/156) and its verdict text
  verifies "the `h^(2k)` cell-volume ansatz".  **Unaffected, and an independent corroboration.**
* Every P3 exact test runs at `BETA, N_TAU = 6.0, 6` → `h = 1`, where `π ∝ w` exactly
  (`test_p3_detailed_balance.py:60`, and its own comment at `:285` already says so).
  `test_p3_sampling.py`'s `AWKWARD_N_TAU = 40` case (`h = 0.15`) asserts the *lattice-alignment
  invariant*, not stationarity against `∝ w`.  **Unaffected.**
* Only `docs/F8C_lattice_stationarity.py` omitted the cell volume.  Corrected.

### Recorded overruns and integrity notes

* Part 2 wall time **28.8 min** against the overnight authorisation's 20-min per-MC-benchmark
  guideline — recorded, not concealed; single process, 87 MB, inside the 2-worker / 4 GB ceiling.
* **§12 slip, recorded:** part 1's *failing* raw log was overwritten by the corrected re-run (both
  wrote `docs/F8C_lattice_run.log`).  Its numbers are transcribed in `docs/F8C_stage_report.md` §4;
  the diagnosis survives in `docs/_f8c_diag1.log`, `_f8c_diag2.log`, `_f8c_diag3.log`.
* `docs/_f8c_diag1.py`'s acceptance column printed `nan` (guessed flat string keys;
  `chain.accept` is keyed `(move.name, spin)`, `src/sampler.py:231`).  Fixed; affected only that
  column, never a conclusion.
* **No production file modified.**  `src/` is byte-identical to the F8-B post-edit state.
* No benchmark modified to pass, no tolerance relaxed, no negative weight discarded.

Full report: `docs/F8C_stage_report.md`.

---

## P3 revalidation (P3R2) — **PASS** (2026-10-11)

Per §6 of the authorisation: re-run all original P3 acceptance criteria; audit M1–M3b; restore P3
PASS only if every required check succeeds.  Report: `docs/P3R2_stage_report.md`.

**Full suite re-run.**  `python -I -m pytest tests/ -o addopts="" -q -p no:cacheprovider`
→ `docs/P3R2_pytest.log`.  **Exit 0, `326 passed, 1 skipped, 0 failed` in `1309.65 s` (21:49)** —
identical in count and outcome to F8-B's post-edit run.  The single skip is identified, not left
open: `tests/test_f2_endpoint.py:244: this case is not particle-hole symmetric` (the documented
conditional, not a disabled test; confirmed with `-rs`, `15 passed, 1 skipped in 0.16s`).

**M1–M3b audit** (against the *implemented* densities, not the spec's printed formula):

* **M1 `InsertRemoveMove`.**  Insert: `log_q_forward = log_branch + log_position_density() +
  log_pdf(l)` (`src/updates.py:349`, `:389`), `log_q_reverse = log_branch − ln(k+1)` (`:351`,
  `:390`).  Remove: `log_q_forward = log_branch − ln(k)` (`:365`, `:400`), `log_q_reverse =
  log_branch + log_position_density() + log_pdf(l)` (`:366`, `:401`).  **Exactly one `(k+1)`**, on
  the insertion's reverse — the uniform choice among the `k+1` removable segments, a genuine
  proposal factor preserved as §4 requires.  `R_ins = (w'/w)·β/((k+1)p_l(l))`; on the lattice
  `(w'/w)·β(β−h)/(k+1)`, which is what D2 asserts.
* **M2 `ShiftMove`.**  `log_q_forward == log_q_reverse` (segment `1/k`, kink `1/2` and the shift set
  are each symmetric), so acceptance `= w'/w`.  `Grid.log_shift_density = −ln(2m+1)` (`:134`) is
  already a lattice *probability* — exactly symmetric.  Invalid draws and `δ = 0` are self-loops
  (`Step(..., valid=False)` → `log_acceptance` returns `0.0` → `A = 1` on an unchanged config).
* **M3 / M3b.**  `ComplementMove`, `PairComplementMove`: deterministic, fixed-point-free
  involutions, so `q = q' = 1` and acceptance `= w'/w`; the `1/3` move selection is symmetric and
  cancels.  M3b is still required — at particle–hole symmetry both single-spin complements are
  blocked from `(1,0)` with `ln R = −40.000` exactly (`A = 4.2e−18`) while the both-spin complement
  has `ln R = 0.000` (P3's F10).

**All four correct post-F8-B; no code change required** (F8-B's report: "No acceptance-ratio code
was changed").

**Test-integrity audit** (AGENTS.md forbids modifying a benchmark to match the implementation).
Three test files carry post-P3 mtimes; each accounted for individually:

| file | finding |
|---|---|
| `tests/test_p3_detailed_balance.py` | F8-B added `test_m1_insertion_acceptance_has_exactly_one_removal_factor` — derives the expected ratio **by hand from the implemented densities**, deliberately does *not* use the step's own `log_q` values ("so this is not the implementation compared with itself"), asserts `abs=1e-12`, and detects a reintroduced `ln(k+1)`. **Strengthened.** |
| `tests/test_expansion_measure.py` | docstring only; the **deliberate failing regression kept unchanged and now passing**. `test_target_density_carries_no_residual_factorial` asserts `log_rho == log_weight` to `abs=1e-12` and failed by exactly `ln 2` before F8-B. **The decisive anti-weakening evidence** — a weakened benchmark cannot produce a test that encoded the right physics and flipped from fail to pass. |
| `tests/test_p3_sampling.py` | **not listed in F8-B's file table** — a documentation discrepancy, recorded not hidden. mtime `12:21`, one minute after F8-B's report and its P3 re-run log (`12:20`). The file does carry an F8-B citation (line 200), but it is a **docstring parenthetical only**; the assertion gate `chi2/dof ∈ [0.5, 1.5]` is unchanged. |

**Limitation stated, not papered over:** `checkpoints/` holds only `src/`/`tools/` files, so **no
pre-F8-B copy of the tests exists** and a byte-level diff against P3's test versions is not possible
from this repository.  The evidence above is structural, not hash-based.

**Production delta since the P3-R frozen manifest** (`docs/P3R_frozen_hashes.txt`, 29 entries):
**exactly three files changed, all in F8-B, none in F8-C or P3R2.**

| file | P3-R frozen | now | change |
|---|---|---|---|
| `src/local_weight.py` | `c4bbfc43…` | `9c06bf16…` | **functional**: `log_rho`'s `lgamma(k+1)` removed |
| `src/updates.py` | `3fb62fbf…` | `8551d2a1…` | docstrings only; no logic |
| `src/sampler.py` | `ace31109…` | `ea517cb6…` | docstrings only; no logic |
| the other 26 | — | unchanged | — |

So the **only functional production change** between P3-R and now is the removal of a spurious
factor, validated three independent ways (F8-B direct sum vs the F8-E oracle; F8-C exhaustive
enumeration; F8-C extrapolated ratios).

**Documentation corrected by append (previous reports preserved per §12):**

* `docs/P3_stage_report.md` §7 — the `(k_σ+1)²` "two distinct factors" narrative in §6 O1 is
  superseded: there is no `1/k!` measure factor, so exactly one `(k+1)` survives.  The O1 bullet's
  *conclusion* stands; only its reason for the second factor was wrong.  Also records **why P3
  survived this**: at `β = n_tau = 6` (`h = 1`) the recorded densities and the true lattice
  probabilities coincide numerically (`1/β = 1/n_tau`; `1/(β−h) = 1/(n_tau−1)`), so `h^{2k} = 1`
  and the conflation is invisible.
* `docs/P3R_stage_report.md` §7 — its §6 item 3 (the `1/k_σ!` question) is **resolved**; the
  BLOCKED verdict is lifted, and its "every exact test runs at `h = 1`" limitation is recorded as
  newly relevant.

**Decision: P3 PASS restored.**  All eight original acceptance criteria re-run and satisfied.

**Carried into P4:** (1) P3's exact tests are all at `h = 1`, so they do **not** pin the
measure/density convention — F8-C does, and it shows the chain's target is `h^{2k} w`, the
discretised physical measure; (2) no fast determinant update (AGENTS.md forbids Sherman–Morrison
until the direct-recomputation reference passes), which bounds affordable `β`, `n_tau` and sweeps
and is why P5 must stay coarse; (3) two documentation discrepancies recorded above.

---

## P4-R2 — **PASS**  (2026-10-11)

Full report: `docs/P4R2_stage_report.md`.  Consolidating `docs/P4_stage_report.md`'s three blockers.

**Blocker 1 (the sampler does not sample its own weight) — CLOSED; the diagnosis was wrong.**
`docs/P4_repro_blocked.py` compared the chain at `beta = 5, n_tau = 6` (`h = 5/6`) against
`pi ∝ w`.  F8-C had established the lattice target is `pi ∝ h**(2k) w`.  `docs/_p4r2_diag1.py`,
same model, same seeds, one chain against both targets:

| observable | chain | `pi = w` | pull | `pi = h^(2k) w` | pull |
|---|---|---|---|---|---|
| `D_occ` | 4.30291667e-02 ± 4.028e-04 | 5.74844536e-02 | **−35.88** | 4.31361831e-02 | **−0.27** |
| `M_loc^2` | 9.14012500e-01 ± 8.767e-04 | 8.85031093e-01 | **+33.06** | 9.13727634e-01 | **+0.32** |
| `<k>` | 4.90300000e-01 ± 6.014e-03 | 7.13004445e-01 | **−37.03** | 4.94725168e-01 | **−0.74** |

worst |pull| **37.03** against `pi = w`, **0.74** against `pi = h^(2k) w`.  The reproducer is kept
**byte-identical** (§12), its conclusion withdrawn by an appended `docs/P4_stage_report.md` §7.

**Blocker 2 (`M_loc^2` cancellation) — REAL, FIXED.**  `docs/P4_stage_report.md` §2 already claimed
the single-occupancy route; the code used the differencing form.  Added
`Configuration.single_occupation_length()` (interval decomposition, no subtraction of near-equal
quantities), carried as `Chain.l_single`, used for `PER_MEASUREMENT["M_loc^2"]` and the `czz_series`
`tau = 0` endpoint.  Bit-exact against a `Fraction` reference at `delta = 1e-13` where the old form
loses `5.55e-04`; agrees with a dense-grid brute force on 400 random configurations to `9.50e-06`
against the grid's `≈5e-06` floor; atomic limit pull **+0.54**.

**Blocker 3 (5.1 % vs 100 % complement acceptance) — ATTRIBUTED, nothing unresolved.**
`docs/_p4r2_diag2.py` over all 4096 configurations: the both-spin complement *is* the
particle–hole transformation at `eps_d = −U/2`, `max |w(C̄) − w(C)|/w(C) = 1.056e-14`, so its
acceptance is exactly 1 (a theorem).  The single-spin complement is not a symmetry; exact rate
`0.055581`, chain `0.053969 ± 0.001700` (pull **−0.95**), move counter `740/13326 = 0.055531`.
The `0.0510` in `docs/P3R_stage_report.md` §4.1 was a fluctuation of the same rate.

**§7's four validation axes — all four now run.**

| axis | evidence | result |
|---|---|---|
| atomic (`Gamma = 0`) | `test_local_moment_matches_the_atomic_closed_form_...` | pull +0.54 |
| particle–hole | `_p4r2_diag2.py`, 4096 states | 1.056e-14 |
| noninteracting (`U = 0`) | `test_p4_finite_bath_ed.py[noninteracting-U0]` | −0.15, −0.51, +1.50 vs closed forms |
| finite-bath ED (`U > 0`) | `test_p4_finite_bath_ed.py[interacting-U2]` | worst pull **+1.71** |

**NEW exact regression test — `tests/test_lattice_measure_convention.py`** (5 passed, 35.06 s).
Enumerated transition matrices at `h = 0.75`, so the two candidate targets are distinguishable:
`max|p @ pi_h2k − pi_h2k| = 6.5e-19…1.1e-16`; `max|p @ pi_w − pi_w| = 5.51e-04…5.15e-02`.  This
closes the "every exact test runs at `h = 1`" limitation recorded at P3-R2.  Two findings: **M1 is
the only move that can discriminate** (M2 is block-diagonal in `k`; M3 also preserves `k`, since on
a ring runs of ones equal runs of zeros), and `InsertRemoveMove.transitions()` mixes density and
probability normalisations at `h ≠ 1` (column sums off by 0.389) — **test-support only**; production
`step()` uses ratios, in which the branch factor cancels.

**Own error, recorded.**  My first convergence assertion also ran at `U = 0`, where it failed: the
`D_occ` gaps (`1.57e-3`, `8.56e-4`) sit *below* the per-point error (`1.7e-3`), so the ratio is
unconstrained (`1.8 ± 3.6`) and a factor-3 demand is not something the data can show.  Fixed by
asserting it only where it has power (`U = 2`: `2.46e-2 → 8.78e-3 → 1.52e-3`, 16× overall) and
validating `U = 0` against the closed forms; the skip reason prints under `-rs`.  Not a loosened
tolerance.

**Process error, recorded.**  The `U = 0` ED run was started while the previous ED run was still in
flight; the two shared a log file and interleaved, and this momentarily exceeded §11's two-worker
limit.  The corrupted log is preserved (`docs/P4R2_ed_benchmark_collided.log`) and the benchmark was
re-run serially to `docs/P4R2_ed_benchmark.log`.  All reported numbers are from the clean run.

**Production delta since the P4-R baseline** (`docs/P4R_baseline_hashes.txt`, 33 entries):
exactly **four** files changed — `src/segments.py` `236b1e3e→6f68900a`, `src/sampler.py`
`ea517cb6→0ce57c8d`, `src/observables.py` `56352af2→205fb005`, `tests/test_p4_observables.py`
`12d7976b→1cefb07d` — **29 unchanged, none missing, no new file under `src/`**.

**Tests.**  `pytest tests/` pre-new-files: **328 passed, 1 skipped**, exit 0, 1411.14 s.  Final
full-suite gate: **339 passed, 3 skipped** in 2019.03 s (33:39), **exit 0**
(`docs/P4R2_pytest_final.log`; `326 + 2 + 5 + 6 = 339`, `1 + 2 = 3`).

**§12 preservation.**  Baseline recorded before any edit (`docs/P4R_baseline_hashes.txt` +
`checkpoints/P4R_baseline/`, 33 files).  No previous stage report overwritten — corrections went in
as appended sections.  No failing test deleted; the corrupted ED log kept, not discarded.

---

## P5 — **PASS** (2026-10-11), on the **second** gate run

Full report: `docs/P5_stage_report.md` (§8 is the account of the first gate failure and the
repair).  §14 deliverable: `docs/FINAL_RESEARCH_REPORT.md`.

**The first gate run FAILED — stated here, not dropped.**  `python -m pytest tests/ -q` (the
redundant `-q` on top of `addopts = "-q"` made it `-qq`, which suppresses the counts line; see
`docs/P5_stage_report.md` §8), launched
17:05:09, finished 17:39:17, **exit 1**, exactly one failure:

```
FAILED tests/test_p4_hartree_fock.py::test_the_ct_hyb_solver_does_not_import_hartree_fock
E   AssertionError: the solver imports the HF benchmark: ['phase_scan.py']
```

Cause: `src/phase_scan.py` imported `hartree_fock` and called `hf_comparison` inside `run_point`,
violating `AGENTS.md`'s "**No Hartree–Fock inside the CT-HYB solver**".  The comparison was
arithmetically correct; that is not what the rule is about — with the benchmark on the solver's own
import graph, the CT-HYB map and the mean-field comparison stop being two independent things.
PASS was **provisionally** recorded before this run finished, which was itself a sequencing error;
the documents were corrected rather than left standing (§15: *"Never: Claim PASS when mandatory
validation fails"*).

**Repair.**  The comparison moved to `tools/p5_hf.py` (own artifact `results/p5_hf.json`, carrying
the SHA-256 of the scan it read; `tools/p5_figures.py` requires `--hf` and checks that hash).  The
change to `src/phase_scan.py` is a **deletion only**: two imports, `HF_CAVEAT`, `hf_comparison`,
`_hf_dict`, the `"hf"` key in `run_point`'s record, two `__all__` entries, docstring item 3.  No
estimator, weight, update, observable or acceptance criterion touched.  Tests moved with the
function: `test_p5_phase_scan.py` 28 → 21 collected, new `tests/test_p5_hf.py` with 9, two of them
new and specific to this defect (AST-based import-graph check; record-shape check that a scan
record carries no `hf` key).

**Artifact regenerated, and the regeneration checked.**  Pre-repair files preserved, not
overwritten, in `checkpoints/P5R_baseline/pre_repair_artifacts/`.  The scan was re-run from the
repaired code (same config, same seeds) and `docs/P5R2_reproducibility_check.py` compares the two
merged files recursively and **bitwise**: *"BITWISE IDENTICAL: 4637 scalar values compared over
25 points, every one of them equal to the bit"*, the only difference being `['hf']`
(`docs/P5R2_check.log`, exit 0).  The repair removed a benchmark block and moved no solver number,
so §5's published values stand — computed by the first scan, verified against the re-run, delivered
as the re-run's file.

**Re-run command, exit codes and cost.**  Same command as below, same `config/p5_coarse.json`, same
seeds, launched 17:41; both shards **exit 0** (`docs/p5rerun_shard0.log`, `docs/p5rerun_shard1.log`).
Shard 0: 13 points, 2092 s of sampling (mean 160.9, min 151, max 167); shard 1: 12 points, 1908 s
(mean 159.0, min 146, max 168) — sums of the per-point times printed in the logs.  Serial 4000 s
over the two permitted workers = **~38 min wall**, inside the
60-minute cap.  Merged to `results/p5_coarse.jsonl` (sha256 `01f747ae…`) at 18:19;
`tools/p5_hf.py` rebuilt `results/p5_hf.json` from it and `tools/p5_figures.py --hf` re-rendered the
figures, the staleness guard passing on all three.

**Second gate run — PASS.**  `python -m pytest tests/` (no `-q`: `pyproject.toml` already sets
`addopts = "-q"`, and the extra flag was what had suppressed the counts line in the first log),
launched 19:05:30, finished 19:40:32, **exit 0** (`docs/P5_pytest_final.log`):

```
369 passed, 3 skipped in 2102.53s (0:35:02)
PYTEST_EXIT=0
```

372 collected, 0 failed, 0 errors.  The three skips are the pre-existing opt-in ones.  An
intermediate exit-0 run (`docs/P5_pytest_exit0_nosummary.log`) was **not** accepted as gate evidence
because `-qq` had stripped its counts line.

**§12 preservation for the repair.**  Baseline sources recorded before the repair
(`docs/P5R_baseline_hashes.txt`, `checkpoints/P5R_baseline/`); pre-repair scan artifacts preserved
alongside; no failing test deleted (`test_the_ct_hyb_solver_does_not_import_hartree_fock` was kept
and now passes unmodified); no previous stage report overwritten; nothing pushed anywhere.

**Command, exit code and parameters.**  `python tools/p5_run.py --config config/p5_coarse.json
--out results/p5_coarse_shard<N>.jsonl --shard <N> --count 2`, N = 0 and 1, both **exit 0**
(`docs/p5_shard0.log`, `docs/p5_shard1.log`).  Launched 16:28:45; shard 1 finished 17:01,
shard 0 17:04.  `beta = 10.0`, `n_tau = 64` (`h = 0.15625`), `D = 10.0`, `Gamma = 1.0`, `N_b = 4`,
`amplitude = 2.0`, `p_complement = 1.0`, `seeds = (101, 102)`, `n_therm = 3000`,
`n_meas = 16000`, `measure_every = 1`, RNG `numpy.random.PCG64(SeedSequence(seed).spawn(n))`.
25 points, no `U = 0` slice.  Serial 4119 s over the two permitted workers = **38.4 min wall**,
inside the 60-minute cap.

**Coordinate map is read off the spec, not chosen.**  §1.2 fixes `x = -eps_d/U`, `y = U/Gamma`;
§1.1 fixes `Gamma = 1`; together `U = y`, `eps_d = -x*y`.  Verified against `config/default.yaml`'s
inverse form `derived: Gamma: "U/y"`.

**Result — a local-moment crossover, no transition.**  `n_d(1/2, y) = 1` to better than 0.13 %
across a factor 6 in `y` (particle–hole symmetry, untuned).  `M_loc^2` and `chi_loc` peak at
`x = 1/2` and rise with `y` there (`M_loc^2` 0.7745 → 0.8939; `chi_loc` 1.4459 → 1.9209) while
falling at both edges.  `C_eff = 4*chi_loc/beta`, the Curie weight, carries the crossover:
0.578 → 0.768 at `x = 1/2`, 0.299 → 0.114 at `x = 0`.  Every `y`-profile is smooth at this
resolution — no jump, hence a crossover and not a boundary.

**All four per-point correctness checks pass at all 25 points**: `sign = 1.000000` exactly,
`n_negative_sign = 0`, `moves_all_proposing`, `order_covers_zero`.  The particle–hole theorem
reproduces in production: `pair_complement/both` acceptance **exactly 1.0** at `x = 1/2`, against
single-spin complements 0.117 and 0.115 — the discriminating half.

**HF comparison — two statements, still kept apart, and the criterion is neither necessary nor
sufficient.**  `U_c` from eq. 4.4 exists only for `x` in [0.341, 0.659] (`pi*Gamma` at `x = 1/2`,
`2*pi*Gamma` at the edges).  At `x = 1/2` it predicts correctly: no polarised root at `y = 3`,
one at `y = 4` = the first grid point above `pi`.  Off-centre it is `None` while the root exists
(`m = 0.1848` at `x = 0.25, y = 4`; `m = 0.3426` at `y = 6`, reproducing the probe's `0.342555`).
The map's HF panel plots the **root** and is labelled "NOT a boundary"; the dashed arc on the
other panels is the **criterion**, labelled "mean-field, eq. 4.4".

**Statistical shortfall — stated, not hidden.**  23 of 25 points have ≥ 1 observable flagged
`INSUFFICIENT` by the spec §7.4 cross-check.  Cause is physical: `tau_int` grows with `y` (214
sweeps at `x = 1, y = 6`; 111 at `x = 1, y = 3`, where `n_up` has `N_eff = 144` and cross-chain
`chi2/dof = 15.28` on 1 dof, `p = 9.3e-5`).  `Estimate.error` is `max(err_tau, err_bin)` — the
conservative of the two — so the bars are trustworthy in direction; every §5.4 reading is a
monotone trend over five `y` values at 6–14σ against them.  **No crossover scale is quoted and
resolution was NOT increased**, which is compliance with §8's own condition.  The cross-chain
`chi2` is recorded but **not** used as a gate: §7.6 needs ≥ 10 chains, this ran 2.  No point was
re-run with more sweeps; no tolerance was relaxed.

**Reproducibility gap, recorded.**  `_estimate_dict` (`src/phase_scan.py`) does not serialise
`Estimate.window` or `.plateau`, so a flag's *trigger* cannot be recovered from the artifact.  The
classification (70 flagged pairs: 51 certainly disagreement, 18 window-or-low-tau, 1 ambiguous)
was reconstructed from `error = max(err_tau, err_bin)`.  **Not patched after the fact** — that
would make the delivered scan postdate a code change.  Fix first in any continuation.

**Own defect found and fixed during the stage.**  `tools/p5_run.py` had `--config` as
`required=True` unconditionally, so the documented `--merge` command exited 2 before reaching
`merge()`.  Found by running it.  `--config` is now optional with an explicit `ap.error` on the run
path; the merge path reads its config from the shard manifests.  Both branches re-verified
(`--merge` → 25 points, exit 0; neither flag → exit 2).  `tools/` only; no `src/` change.

**§12 preservation.**  No previous stage report overwritten.  The two shard files are kept, not
deleted after merging — they are what `--merge` read.  No failing test deleted.  Two files were
modified in this stage: `tools/p5_run.py` (the `--config` bug) and `src/phase_scan.py` (the HF
relocation).  No physics module validated by P3 or P4 was touched in either.

**Decision: P5 PASS** — on the second gate run, over the delivered tree: `python -m pytest tests/`
→ **369 passed, 3 skipped**, 372 collected, 0 failed, 0 errors, `PYTEST_EXIT=0`
(`docs/P5_pytest_final.log`).  The stage entry condition, *"P4 PASS, all tests PASS"*, is met.  The
first gate run's failure (`test_the_ct_hyb_solver_does_not_import_hartree_fock`) is stated above and
in `docs/P5_stage_report.md` §8 rather than dropped; the artifact was regenerated from the repaired
code and verified bitwise identical in every solver number.  What the PASS does **not** claim is
listed in `docs/P5_stage_report.md` §7: no crossover scale, no `y`/`x` at which the crossover
happens, no spectral function, no Kondo resonance, no phase boundary — a crossover map on a coarse
grid with a stated statistical shortfall.  §14 deliverables: `docs/FINAL_RESEARCH_REPORT.md`,
`docs/MORNING_REPORT.md`.
