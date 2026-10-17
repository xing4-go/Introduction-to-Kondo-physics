# P6-K — decision report

**Authorized scope (verbatim from the P6-K authorization):** *"Execute P6-K only. No new Monte
Carlo sampling. Do not execute S5′ pilot, multi-chain production validation, or P7 scans. Stop at
the P6-K decision gate."* … *"Deliver: `docs/P6_K_evidence_review.md`,
`docs/P6_K_production_criteria.md`, `docs/P6_K_decision_report.md`. Preserve all historical
artifacts and provenance. STOP after reporting. Do not launch the selected experiment."*

This report is the third of those three deliverables. It carries Task 4 (strategy A versus strategy
B), Task 5's eight questions, and the end-of-stage report in the AGENTS.md six-part format. The
measurement-level detail behind every number quoted here is in `results/p6k_evidence.json`
(13 numbered sections) and its prose companion `docs/P6_K_evidence_review.md`; the gate definitions
are in `docs/P6_K_production_criteria.md`.

**What P6-K did not do.** No trajectory was generated. No sampler object was constructed: the tool
imports the accepted stage modules only to re-hash and to re-analyse arrays that already existed on
disk. Arm E was not run. The S5′ pilot was not run. No P7 scan was started. No historical verdict
was re-labelled: **P6-H remains FAIL at C2** and **P6-I remains FAIL at S5**; P6-J remains STOP.

---

## 1. Files created / modified

**Created**

| Path | Purpose |
|---|---|
| `tools/p6k_evidence.py` | Tasks 1–3 analysis tool. Reads the accepted `.npz`/`.json` trajectories read-only; 13 numbered sections. |
| `results/p6k_evidence.json` | Its output. 71 316 bytes; sha256 `88a5e5de9fa22226017ba30a34d0d5d7d12821b7c8005a0003aa060f40cf127a`. |
| `docs/P6_K_evidence_review.md` | Task 1 (which properties are established, which are open) and Task 2 (tail propagation). |
| `docs/P6_K_production_criteria.md` | Task 3: gates M1–M7 and diagnostics O1–O3, with thresholds and their justification. |
| `docs/P6_K_decision_report.md` | This file. |
| `tools/p6k_checkpoint.py` | Evidence preservation: re-verifies all seven accepted manifests, freezes the accepted P6-G/H/I/J criteria and verdict text per level-2 section, writes the P6-K checkpoint. |
| `checkpoints/P6_K_manifest/p6k_artifacts_sha256_v1.txt` | P6-K checkpoint: 356 entries, 133 already in the P5 baseline and 223 beyond it. Written **after** the deliverables were final, so it attests their final text. |
| `results/p6k_checkpoint.json` | Its record, including the 7 asserted verdict substrings. |
| `checkpoints/P6_K_manifest/p6k_artifacts_sha256_v2.txt` | End-of-stage manifest: 355 entries, 133 baseline and 222 beyond. It excludes both checkpoint records and itself, and so it is the one manifest that records `…_v1.txt`; the v1 manifest in turn records the v2 manifest, which is why the two counts differ by one rather than being equal. |
| `results/p6k_checkpoint_v2.json` | The end-of-stage record: priors re-verified, accepted text re-checked for drift (none in any of the 65 sections), v1 manifest diffed (356/356 bit-identical, 0 changed, 0 undeclared), v2 manifest self-checked. `all_checks_pass: true`. |

**Modified:** none. No `src/`, `tests/`, `data/`, `figures/`, earlier-stage `tools/`, or
earlier-stage `docs/` file was altered by P6-K. Two corrections were made *inside*
`tools/p6k_evidence.py` while it was being developed and **before** any P6-K document was declared
final; both are declared by path and reason in `tools/p6k_checkpoint.py::DECLARED_STAGE_EDITS`:

* section 11 was rewritten from an observation about the range of the observable into the cross-era
  check (§4.10 below), because checking the E1 files against the accepted arm-D rung at the same
  model and lattice showed they disagree and violate an exact symmetry of the model — the original
  use of those files was not supported by the data;
* the chain-consistency agreement flag divided by the wrong reference error, so it could never fail
  in one branch. It now reproduces the frozen condition in `src/statistics.py` line 240,
  `abs(err_tau - err_bin) <= AGREEMENT_TOL * err_bin`, and the reported status comes from the frozen
  estimator in every case rather than from a re-implementation.

### 1.1 Evidence preservation (checkpoint v1)

`tools/p6k_checkpoint.py` re-verified every accepted manifest before recording anything:

| manifest | recorded | bit-identical | changed | missing |
|---|---|---|---|---|
| `p5_baseline` | 133 | 133 | 0 | 0 |
| `P6_H` v1 | 308 | 308 | 0 | 0 |
| `P6_H` v2 | 319 | 319 | 0 | 0 |
| `P6_I` v1 | 326 | 324 | 2 (both declared by P6-I itself) | 0 |
| `P6_I` v2 | 336 | 336 | 0 | 0 |
| `P6_J` v1 | 339 | 338 | 1 (declared by P6-J itself) | 0 |
| `P6_J` v2 | 345 | 345 | 0 | 0 |

The three non-zero "changed" counts are the edits each stage declared in its own checkpoint tool and
which are carried forward here by import, not by retyping. Zero undeclared changes. The accepted
P6-G, P6-H, P6-I and P6-J criteria and verdict documents are hashed per level-2 section (9 documents,
65 sections), and the freeze is refused unless the seven verdict-bearing substrings are present —
including `**Verdict: FAIL.** First failing criterion: **C2, sector accessibility**` in
`docs/P6_H_decision_report.md` and `**Decision: STOP.**` in `docs/P6_J_decision_report.md`. A
preservation claim about text that is not there would be worthless, so the tool asserts the text
first.

**The v1 checkpoint is taken over the finalized documents.** An earlier v1 was written while this
report was still being drafted, so it hashed placeholder text in §3 and §6; that intermediate
manifest is superseded, not cited. Its replacement records the text as delivered, and the `--v2` run
then re-hashes every entry to show that nothing moved between the two — which is the only way a
checkpoint of one's own report can mean anything. The declared-edits table in
`tools/p6k_checkpoint.py` therefore contributes no `declared_changes` at this stage; it is retained
so that the two mid-development corrections to `tools/p6k_evidence.py` (above) stay on the record
rather than being silently absorbed.

---

## 2. Formulas implemented / used

Nothing new was implemented in `src/`. The observable and the statistics are the frozen ones; P6-K
only evaluates them.

* Observable: `M_loc² = P_single = l_single/β`, with `l_single = l_↑ + l_↓ − 2 l_{↑↓}`.
  At means this is the identity `M_loc² = n_↑ + n_↓ − 2 D_occ`, `D_occ = l_{↑↓}/β`.
* ED oracle: `M_loc² = 0.2936310544579852` from `docs/P6_E2_ed_oracle.json`.
* Chain/arm combination and the pull between two estimates:
  `z = Δ / √(σ₁² + σ₂²)`.
* Independent-chain consistency: `χ² = Σ_i (x_i − x̄)²/σ_i²` on `m − 1` degrees of freedom, `p`
  from the χ² survival function. The over-dispersion diagnostic is `scatter/τ_int`, the ratio of the
  observed χ² to its expectation under the frozen `τ_int`-based errors.
* Autocorrelation-aware errors: the frozen `src/statistics.py::estimate` (SOKAL_C = 6.0, 10 % window
  ceiling, binning cross-check with `AGREEMENT_TOL = 0.20`). `N_eff = n / (2 τ_int)`.
* Tail decomposition and truncation re-estimate: the mean of `l_single` restricted to the retained
  measurements, **re-normalised by the retained count** (so the truncated estimate is a proper mean
  of the retained subsample, not a partial sum).
* Gate power for M3, and the ED-agreement pass probability for M4, computed from the χ² and normal
  tails with the scatter inflated by an over-dispersion factor `f`. Tables and the α = 0.01 choice
  are in `docs/P6_K_production_criteria.md` §3.
* Cost: `s/independent sample = s/measurement ÷ (N_eff/measurement)`, from the P6-J production
  rulers (arm D 0.00184 s/measurement, arm E 0.00812 s/measurement).

---

## 3. Tests executed

### 3.1 The repository regression suite

`python -m pytest -q` over `tests/`: **372 tests collected** across 19 files; **372 run, 3 skipped, 0
failed, exit code 0** (per file: 71 hybridization kernel, 67 atomic limits, 45 atomic Green's, 21
phase scan, 20 statistics, 17 P3 geometry, 16 F2 endpoint, 15 observables, 15 expansion measure, 12
product formula, 12 Hartree–Fock, 11 determinant, 9 P5 HF, 8 atomic paths, 8 detailed balance, 8 P3
ergodicity, 8 finite-bath ED, 5 lattice measure convention, 4 P3 sampling). The suite was run twice in
this stage with the same result, both times after `tools/p6k_evidence.py` had reached the form whose
numbers are reported here.

Two honest qualifications about this gate. P6-K added no test module and modified no `src/` file, so
the suite exercises exactly the code it exercised at P6-J — a pass here is a *no-regression* result,
not evidence for any P6-K claim. And the run was captured through `tail`, so the one-line
pass/skip summary is not in the log; the counts above come from the progress output (372 test
characters, of which 3 are `s`) together with an independent `python -m pytest -q --collect-only`
(372 collected). The exit code is 0.

### 3.2 P6-K's own tools

* `tools/p6k_evidence.py` was executed after every edit; `results/p6k_evidence.json` is its output,
  and every number in this report and in the two companion documents comes from it. It constructs no
  sampler and writes no trajectory — the modules it imports are imported to re-hash and to read
  arrays that already existed.
* `tools/p6k_checkpoint.py` verified 7 accepted manifests (**2 106 recorded hashes**, 3 changes —
  all three declared by the stage that made them, 0 undeclared, 0 missing), froze **65 level-2
  sections** across 9 accepted P6-G/H/I/J documents with all 7 verdict-bearing substrings asserted
  present, and wrote the v1 checkpoint (356 entries) whose self-check is clean.

### 3.3 Independent re-derivations, each of which changed a draft

Checking the drafts against the archived arrays, rather than against the previous draft, found four
errors. They are listed because a document that reports its corrections is worth more than one that
does not:

* **The ladder tail shares.** The `.npz` files were re-read and the joint order recomputed: maximum
  joint `k_tot` = 11 / 15 / 18 for arm D and 11 / 13 / 19 for arm C, with `k_tot ≥ 14` = 0 / 31 /
  1 324 measurements of 32 000. This confirmed `docs/P6_K_production_criteria.md` §2.4's ladder
  figures and showed that §4.6's table was conflating two different shares.
* **Measurement share versus Σ`l_single` share.** An earlier draft of §4.6 quoted the share of
  Σ`l_single` while labelling it the share of measurements. Both are now reported separately
  (4.66 % and 4.14 % respectively at `k_tot ≥ 14`), because only the re-normalised re-estimate
  gives the induced bias.
* **The E1 attribution.** An earlier draft said the E1 failure "cannot be attributed". Reading the
  file's own per-move acceptance table falsified that: the run has no `split_merge` move and one
  `insert_remove` attempt per sweep, unlike either accepted arm (§4.9.3). The claim was replaced.
* **The gate-power grid.** An earlier draft quoted M3 power at `f = 1.2` as 0.145. The grid is
  1.00 / 1.25 / 1.50 / 2.00 / 3.00 and the value at 1.25 is **0.148**.

### 3.4 What was not tested

No new physics test was written and no gate M1–M7 was executed on new data — they are proposals, not
results. M6 is the one gate with a measured verdict from existing data, and at `(1,6)` with `m = 2`
it **fails marginally** (finest pair 2.19σ against a 2σ criterion). That is reported rather than
repaired by loosening the threshold: the honest reading is that a pairwise flatness test is stricter
than P6-G's slope test and that at `m = 2` the test's own errors are the ones M3 exists to fix.

---

## 4. Numerical results and discrepancies

### 4.1 The observable is computed correctly

* The identity `M_loc² = n_↑ + n_↓ − 2 D_occ` holds to **exactly 0.0** on both arms, per chain and
  pooled, at mean level.
* `⟨sign⟩ ∈ {1.0}` exclusively, on every measurement of both arms, both chains. AGENTS.md treats
  `⟨sign⟩ < 1` for this model as a bug rather than physics; there is no such event to interpret.
* `n(l_single == 0) = 0` on both arms over 32 000 measurements each. No measurement has the maximum
  weight `l_single = β`; the estimator does not saturate.
* `docs/P6_G_decision_report.md`'s conclusion that the ED oracle is equivalent is reproduced: the
  `four_sz2` ED value agrees with `M_loc² = 0.2936310544579852` to the last digit.

### 4.2 The accepted point: 1.5 % precision, consistent with ED

| | `M_loc²` | τ_int | N_eff | status | vs ED |
|---|---|---|---|---|---|
| Arm D (accepted) | 0.292842 ± 0.004386 | 4.98 | 3210 | OK | −0.000790 (−0.269 %, z = −0.180) |
| Arm E | 0.297883 ± 0.005011 | 6.33 | 2527 | OK | +0.004252 (+1.448 %, z = +0.848) |
| ED oracle | 0.293631 | — | — | — | — |

Arm D − Arm E = `−0.005041 ± 0.006659` (−0.757σ). Both arms' reported errors equal their binning
errors, so the frozen estimator's `err_tau` was the smaller of the two in all four chains and the
freeze's `AGREEMENT_TOL` cross-check is satisfied by construction in the direction that matters.

**This is the whole of the accepted evidence.** One point, one observable, two arms.

### 4.3 Statistical convergence: the uncertainty model is only marginally validated

| arm | chain 0 | chain 1 | pull | χ²(1) | p | scatter / τ_int |
|---|---|---|---|---|---|---|
| D | 0.283529 ± 0.005749 | 0.302154 ± 0.006255 | −2.192 | 4.806 | **0.0284** | **2.12** |
| E | 0.296587 ± 0.006385 | 0.299178 ± 0.006907 | −0.275 | 0.076 | 0.783 | 0.26 |

`m = 2`. Arm D's two chains scatter at 2.12× what the `τ_int`-based errors predict and the
homogeneity test rejects at p = 0.028. With one degree of freedom that is not a proof of
underestimated errors — a single χ²(1) draw exceeding 4.8 happens 2.8 % of the time — but it is the
only direct measurement of the uncertainty model that exists, and it points the wrong way. The
gate-power table (`docs/P6_K_production_criteria.md` §3) is what turns this into a threshold: at
`f = 2`, `m = 2` chains detect over-dispersion with probability 0.198, `m = 12` with 0.861.

### 4.4 Spin symmetry: healthy on both arms

`Δ = ⟨n_↑ ⟩ − ⟨n_↓ ⟩` is exactly zero in the model. Arm D `+0.003477` (0.391σ); arm E `+0.002861`
(0.302σ); the mean-`k` gap is `+0.2070` (0.766σ) and `+0.1678` (0.561σ) respectively. Both arms pass
M1 at 3σ with room to spare.

### 4.5 Sector accessibility: healthy per spin, and the joint table is the wrong convention

Pooled over 2 chains × 16 000 measurements, counting measurements and departures from the mixed
sector:

| arm, spin | `full` measurements / excursions | `empty` measurements / excursions | `mixed` |
|---|---|---|---|
| D, ↑ | 513 / 37 | 7 / 6 | 31 480 |
| D, ↓ | 449 / 31 | 4 / 3 | 31 547 |
| E, ↑ | 223 / 14 | 3 / 2 | 31 774 |
| E, ↓ | 334 / 25 | **0 / 0** | 31 666 |

`full` and `empty` are the two `k = 0` configurations. `both_k0` — a measurement with
`k_up = k_dn = 0` — is **0 of 32 000 on both arms** at `n_tau = 128`. This reproduces P6-H's C2
observation exactly, and P6-H's reading of it was already corrected there: the **joint** table is the
wrong convention at (1,6) — it is controlled by the imaginary-time lattice (0 in 32 000 at
`n_tau = 128`, 28 at 64, 270 at 32), so a gate on it tests the discretisation, and it fails the
accepted arm D reference identically. Arm D's per-spin table is as healthy as arm E's.

The per-spin `empty` state, however, is an order of magnitude rarer than the pooled table above
suggests once the chains are separated: it has 3–4 measurements per chain for D-↑ and E-↑, **0
measurements on chain 0 of D-↓ and of E-↑, and 0 on both chains of E-↓**. So the honest statement is
not "both `k = 0` states are well visited" but: `full` is well visited everywhere (14–37
excursions per arm-and-spin), and **no `empty`-sector claim is available at this exposure on either
arm**. M5 therefore reports the per-spin `k = 0` counts per chain and gates only on the `mixed`
share, with P6-I's R3 floor (`docs/P6_K_production_criteria.md` §2.5) explicitly in force: an
`empty`-sector requirement would demand an event whose expected count is below 5.

The residence of the joint state does depend on the lattice: on the ladder, joint-`k = 0` counts are
0 at `n_tau = 128`, 28 at 64, and 270 at 32. An accessibility diagnostic therefore has to be read at
the production lattice, and reported per spin.

### 4.6 Task 2 — the tail, quantified

Total expansion order `k_tot = k_↑ + k_↓`; mean 8.58 (D) and 8.90 (E), maximum 18 (D) and 16 (E).
Restricting the sample to the high-order tail and re-computing `M_loc²`:

| band | share of measurements (D / E) | share of Σ`l_single` (D / E) | excursions | Δ`M_loc²` (D) | Δ`M_loc²` (E) |
|---|---|---|---|---|---|
| `k_tot ≥ 12` | 14.32 % / 15.52 % | 15.28 % / 16.55 % | 181 / 243 | −0.003289 (−0.750σ) | −0.003630 (−0.724σ) |
| `k_tot ≥ 14` | 4.14 % / 3.31 % | 4.66 % / 3.58 % | 75 / 68 | −0.001594 (**−0.364σ**) | −0.000830 (−0.166σ) |
| `k_tot ≥ 16` | 0.95 % / 0.12 % | 1.09 % / 0.13 % | 14 / 4 | −0.000412 (**−0.094σ**) | −0.000045 (−0.009σ) |
| `k_tot ≥ 18` | 0.07 % / 0 % | 0.10 % / 0 % | 2 / 0 | −0.000088 (−0.020σ) | — |

`ΔM_loc²` is the shift in the estimate if the tail were never visited, recomputed by re-normalising
over the retained measurements. The two share columns are both reported because they differ: the
share of Σ`l_single` is the share of the *numerator*, and quoting it alone overstates the induced
bias on the mean — the denominator shrinks with the numerator.

Four further readings of the same question:

* **Direction.** The tail's mean `l_single` is *higher* than the rest of the sample (ratio 1.08 → 1.42
  across the four thresholds on arm D, 1.08 → 1.13 on arm E), so the truncation bias is negative: not
  visiting the tail **under**-estimates `M_loc²`. The sign is known; only the magnitude is small.
* **The truncation re-estimate is milder than the share suggests.** The re-normalised truncated
  means give the Δ column above. The tail carries a comparable *share* of `l_single`, but the
  numerator share over-states the induced bias on the mean, because the denominator shrinks with it.
* **Nothing resolves in the perturbation window.** Restricting to the 20 measurements after each
  excursion above `k_tot = 14` gives `Δ = +0.0019` (pull +0.020, arm D) and `+0.3211`
  (pull +0.880, arm E). The frozen estimator returns `INSUFFICIENT` on both — the window's
  autocorrelation is unresolvable at that sample size. That is a *non-result*, not a null.
* **The tail is lattice-dependent.** Seen directly in the ladder files, arm D's `k_tot ≥ 14` band goes
  from 0 measurements at `n_tau = 32` (maximum joint order 11) to 31 at 64 (max 15) to 1324 at 128
  (max 18) of 32 000 — 0 %, 0.13 %, 4.66 % of Σ`l_single`. Arm C's maximum joint order runs
  11 → 13 → 19 with 0 % of Σ`l_single` in the band at 64 and 14.02 % at 128. Any statement about the
  tail is a statement about `(n_tau, point)`, not about the model.

**Answer to Task 2.** S5′ is *not necessary* as a gate on `M_loc²`: the measured direct influence of
everything beyond `k_tot = 14` is 0.364σ, and beyond 16 it is 0.094σ, both with a known sign, at the
one point where the order distribution is fattest of any lattice measured here. What the tail
analysis does **not** cover is the indirect route — a sampler that under-visits rare orders may also
be slow to relax the *sectors* those orders connect, and that is an ergodicity question this data
cannot answer; the perturbation window was the one attempt and it came back `INSUFFICIENT`. Task 2's
explicit caution — *"Do not assume that rare tails are irrelevant solely because they are rarely
visited"* — is honoured by measuring the influence rather than by arguing from rarity, and the
residual is handed to a diagnostic (M5's residence-time test, `docs/P6_K_production_criteria.md`
§2.5) that observes accessibility directly instead of inferring it from order statistics.

### 4.7 Lattice convergence: the largest measured effect in the record

`M_loc²` on the `n_tau` ladder, both accepted arms (per the AGENTS.md rule that `Δ` is reserved,
the lattice spacing is written `n_tau` and the hybridisation is never abbreviated):

| arm | `n_tau = 32` | 64 | 128 | deviation of the coarse rungs from 128 |
|---|---|---|---|---|
| D | 0.338783 ± 0.006135 | 0.306786 ± 0.004599 | 0.292842 ± 0.004386 | **+15.69 %**, +4.76 % |
| C | 0.324652 ± 0.008939 | 0.291503 ± 0.007119 | 0.298837 ± 0.006590 | +8.64 %, −2.45 % |

This is P6-G's finding, reproduced by P6-K from the stored files. The discrepancy between the two
arms at the production point is not an arm bias, it is the lattice: arm D's `n_tau = 32` rung sits
**6.09σ** from its own `n_tau = 128` rung and **7.36σ** from the ED oracle, while its 64-rung is
**2.19σ** from the 128-rung, and arm C's 64-rung is **−0.76σ** from its own 128-rung. The coarse
rungs carry the error; the arms do not. P6-G's pre-declared slope and flatness tests (7.0σ and 6.9σ
for arm D) are the same statement under a different statistic. Arm C's apparent agreement at 64 was
its larger error bar (0.007119 against 0.004599). **Production must run at `n_tau = 128`**, and the
finest pair must be tested at every point that is graded, because the bias is not a constant.

### 4.8 Efficiency

Arm D delivers 0.1003 independent samples per measurement (0.0183 s per independent sample); arm E
0.0790 (0.1028 s) — **5.61×** more expensive per independent sample, consistent with P6-H's C7
count-based ratio of 1.1875 in per-sweep moves together with its 2.32× per-sweep wall cost and the
5.85× session factor. Arm E's extra move (M4) is what removes the absence-of-proposals defect that
P6-C/E2-F diagnosed, so the cost buys accessibility, not accuracy: E's τ_int is the larger of the
two (6.33 vs 4.98).

### 4.9 Cross-era discrepancy — the finding that changes Task 4

The E1 scan (`results/p6_e1_*.npz`, five points at `n_tau = 64`) is the only multi-point `M_loc²`
data in the record. Its `(1,6)` file is the one point where an accepted rung exists for comparison
(arm D at `n_tau = 64`):

| quantity | E1 `(1,6)`, `n_tau = 64` | ladder arm D, `n_tau = 64` | difference |
|---|---|---|---|
| `n_↑` | 0.719444 ± 0.028415 | 0.833249 ± 0.006790 | −3.90σ |
| `n_↓` | 0.911961 ± 0.018919 | 0.846945 ± 0.006529 | +3.25σ |
| `D_occ` | 0.637159 ± 0.010207 | 0.686704 ± 0.004693 | −4.41σ |
| `M_loc²` | 0.357088 ± 0.010264 | 0.306786 ± 0.004599 | **+4.47σ (+16.4 %)** |

The E1 point's spin asymmetry is `−0.1925 ± 0.0341 = −5.64σ` against `−0.0137 ± 0.0094 = −1.45σ` for
the ladder rung, and both E1 chains carry it with the same sign (`−0.2376`, pull −6.52; `−0.1474`,
pull −2.50), so the pooled figure is not one bad chain. `⟨n_↑⟩ = ⟨n_↓⟩` is not an approximation: it is
exact for this model at `μ = 0` with a spin-symmetric bath, at every lattice size.

**The symmetry check needs no reference point, so it can be applied to all five E1 points — and two
of the five fail it:**

| E1 point | asymmetry `n_↑ − n_↓` | pull | E1's own status for `n_↑` / `n_↓` |
|---|---|---|---|
| (0.00, 1) | +0.001332 | +0.18σ | INSUFFICIENT / INSUFFICIENT |
| (0.25, 6) | **+0.147515** | **+5.26σ** | OK / INSUFFICIENT |
| (0.50, 6) | −0.004046 | −0.75σ | OK / OK |
| (1.00, 3) | +0.040163 | +1.33σ | INSUFFICIENT / INSUFFICIENT |
| (1.00, 6) | **−0.192518** | **−5.64σ** | INSUFFICIENT / INSUFFICIENT |

The two failures have **opposite signs**. That rules out a single global offset — a mis-scaled bath,
say — which would push every point the same way, and points instead at per-run behaviour at the two
points where the failure is resolved. It also means no criterion that compares *arms* or *tails*
could have caught this: the defect is per point, and the only instrument that sees it is an exact
symmetry evaluated at each point, which is what gate M1 is.

Three qualifications, all recorded because they bound what this licenses:

1. E1's own stored status marks `n_↑`, `n_↓`, `chi_loc`, `order_↑` and `order_↓` **INSUFFICIENT**
   (τ_int 141, 214, 187, 588, 1664 on 16 000 measurements). The significance above is therefore
   conditional on exactly the error estimates the file itself declines to certify. `M_loc²` alone is
   stored `OK` and P6-K's recomputation reproduces its value exactly, so the arrays are the ones E1
   analysed; whether the arms differ by 4.5σ or by less depends on an error estimate that is not
   trustworthy. **The failure is a failure to certify, and it blocks the use of E1 as map-range
   evidence whichever way it resolves.**
2. The comparison is at `n_tau = 64`, where the two accepted arms themselves differ by 5 %
   (0.306786 vs 0.291503) — so the rung is not converged, and a lattice explanation cannot be
   excluded from the 4.47σ by this comparison alone. The spin asymmetry is the cleaner diagnostic
   precisely because it is lattice-independent.
3. **The provenance gap is narrower than "no sampler class" — and the cause is partly attributable.**
   `results/p6_e1_x1_y6.json` records a full source-file hash block and no `sampler_class` field. Two
   things follow, and they point in opposite directions:
   * The recorded `src/sampler.py` sha256 in that block, `0ce57c8d8bef04f4…`, is **byte-identical to
     the file on disk today**, and the run records the same seeds as every accepted run
     (`[101, 102]`), the same PCG64 spawn idiom with the same six RNG streams, and a config that
     matches the production point at `n_tau = 64` field for field (D = 10, β = 10, ε_d = −6, Γ = 1,
     `n_bath` = 4, amplitude 2.0, `p_complement` = 1.0, `n_therm` = 3000, `n_meas` = 16 000,
     `measure_every` = 1). So the disagreement is **not** a difference of `src/sampler.py`, of seeds,
     or of the recorded configuration. Note that the accepted ladder's provenance records no source
     hashes at all, so the *ladder's* code state is equally unattested; the gap is bilateral.
   * The per-move acceptance table, however, **does** attribute the difference. The E1 (1,6) run
     performs `complement`, `insert_remove`, `pair_complement` and `shift` — and **no `split_merge`
     at all** — with `insert_remove` attempted 15 999 times per chain, i.e. **one M1 attempt per
     sweep per spin**. The accepted arm D rung at the same lattice attempts `insert_remove` 47 997
     times (three per sweep) *and* carries `split_merge/up` and `split_merge/dn` at 15 999 each. The
     E1 run therefore is neither accepted arm; it is a one-repeat M1 move set **without the M4
     split–merge move** — the pre-fix configuration that P6-C/E2-F diagnosed as making no proposals
     from the `full` sector.
   * The direction is consistent with that diagnosis: an under-visited `full` sector lowers `D_occ`
     and therefore *raises* `M_loc² = n_↑ + n_↓ − 2 D_occ`, which is what is observed
     (`D_occ` 0.6372 vs 0.6867; `M_loc²` 0.3571 vs 0.3068). **This is a consistency argument, not a
     proof** — the class is unrecorded, so the run cannot be re-instantiated — but it is enough to
     say the discrepancy is attributable to the *move set*, and not to the lattice, the benchmark or
     the observable.
   The lesson for the map is therefore sharper than "record the class": the move table is what made
   this attributable, and it is why M7 requires the declared move set to match the declared class,
   not merely that a class string be present.

### 4.10 Task 4 — strategy A versus strategy B

**Strategy A — complete the S5′ certification** (per `docs/P6_J_revised_criterion.md`: `m = 32`
chains per arm with the tail-equivalence criterion).

* **Cost.** 85.0 min per point (32 chains per arm × 16 000 measurements × the two arms' cost rulers =
  5 099.5 s) at a single `n_tau`; a 25-point map costs **35.4 h** single-core.
* **Statistical power.** The best in the record: 0.998 against over-dispersion `f = 2` at α = 0.01,
  and a bias is caught 90 % of the time at 5.717 reported-σ (f = 2.12), 4.922σ (f = 1.5), 4.282σ
  (f = 1). A 6σ bias survives only 7.85 % of the time at f = 2.12.
* **Information gain for `M_loc²`.** Low, and this is the decisive point. S5′ is a criterion on the
  *order distribution*, and P6-K measured the order distribution's influence on `M_loc²` to be
  0.364σ at `k_tot ≥ 14`, with a known sign. Strategy A spends a whole production budget certifying
  a property whose measured effect on the target observable is a fifth of the target's error bar. It
  says nothing about the lattice bias, which is the one effect measured at 4.7 % and 2.19σ on the
  finest pair, and it is structurally blind to a per-point symmetry violation like E1's, because it
  compares arms. It would have passed the E1 era.
* **Risk of false acceptance.** High *relative to the map objective*: a certified tail does not imply
  a correct point. Both of the record's actual failures — the `n_tau` bias (P6-G) and the E1
  symmetry violation (4.9) — are invisible to an order-equivalence criterion.
* **Risk of unnecessary rejection.** Moderate: an under-powered tail test can fail for finite-`m`
  reasons, and P6-I's S5 already demonstrated a frozen criterion failing symmetrically between two
  legitimate arms. Rejecting arm E would discard an arm that agrees with ED at 0.848σ.

**Strategy B — independent, observable-focused Arm E validation** (gates M1–M7 of
`docs/P6_K_production_criteria.md`).

* **Cost.** 88.6 min per tier-1 point (`m = 12` chains per arm at each of three rungs,
  `n_tau = 64/96/128`: 72 chain-runs); 25.9 min per tier-2 point (`m = 5` chains per arm at two rungs,
  `n_tau = 64/128`). Tier 1 is three points by definition (production point plus the two extremes of
  the intended map) = 4.4 h. A 25-point map is those 4.4 h plus 22 tier-2 points = **13.9 h**
  single-core ≈ 3.5 h on 4 workers.
* **Statistical power.** M3 at `m = 12`: 0.861 (f = 2), 0.444 (f = 1.5), 0.148 (f = 1.25); at
  `m = 5`: 0.506 (f = 2). M4 at 3σ catches a bias 90 % of the time only at 4.282σ (f = 1); at
  `f = 2.12` a 6σ bias still passes 7.85 % of the time. So M4 alone is a weak instrument and M3 — the
  cheap lever — carries the power. This is why the default is `m = 12` at every point that is used to
  draw a conclusion, with `m = 5` only for points that are interpolated between certified ones.
* **Information gain.** Directly the observable at new points, plus a validated uncertainty model,
  plus (through M5 and M7) exactly the two facts P6-H's C2 and the E1 file show to be the real
  failure modes: sector residence at the production lattice, and whether the run that produced a
  point was the configuration it claims.
* **Risk of false acceptance.** A genuinely over-dispersed point passes M3 half the time at `m = 5`
  — mitigated by requiring tier-1 at `m = 12`; a 2–3 % bias passes M4 at 3σ at a single point —
  mitigated by M6 (the finest-pair lattice test, which catches 4.76 % at 2σ on the ladder) and by
  more chains where the map's conclusion is drawn.
* **Risk of unnecessary rejection.** An E1-style point graded before its provenance is checked would
  be rejected as physics when it is a configuration difference. M7 must therefore run *first* — a
  point with no recorded sampler class and no seed record is `BLOCKED`, not `FAIL`.

**P6-K selects B**, and not because it is cheaper — per point the two strategies cost about the same.
Strategy A spends 85.0 min per point on 64 chain-runs at a single `n_tau` (32 chains × 2 arms);
B's tier-1 point spends 88.6 min on 72 chain-runs spread over three rungs. The costs are within 4 %
of each other and the difference is entirely in what the samples are spent on: A buys more chains at
one lattice spacing, B buys the lattice. A also carries no lattice test at all, because S5′ is a tail
criterion. So A is not the cheaper route to a validated map; it is the more expensive route to a
criterion measured to move `M_loc²` by 0.36σ while the 4.66 % lattice effect goes untested. B spends
its budget on the observable, on the lattice and on provenance, which are the three things the record
shows can actually move the map.

### 4.11 Task 5 — the eight decision questions

**1. Is Arm E structurally correct?** **Yes**, on every check that a structural defect would break,
and the checks are the model's exact symmetries rather than agreements:
`l_single = l_↑ + l_↓ − 2 l_{↑↓}` gives `M_loc²` to exactly the same value as `n_↑ + n_↓ − 2 D_occ`
(residual 0.0); `⟨sign⟩ = 1.0` on all 32 000 measurements; spin symmetry 0.302σ and mean-`k` gap
0.561σ; per-spin sector accessibility healthy (223 and 334 `full` excursions, mixed ≥ 99 %); chain
homogeneity p = 0.783; ED agreement +1.448 % (0.848σ); frozen estimator status `OK` on both chains.
The one defect ever attributed to arm E — P6-H's C2 — was a wrong comparison convention at (1,6), and
arm D fails that same convention identically. **Caveat:** E-↓`empty` is visited 0 times and the joint
`k = 0` state 0 times at `n_tau = 128`, so E is certified on per-spin accessibility, not on joint
residence; M5 grades it that way.

**2. Is `M_loc²` already statistically reliable at the tested point?** **Yes, to ~1.5 %, and not
more than that.** Arm D is 0.269 % (0.180σ) from the ED oracle with a resolved error bar, both arms
pass the frozen estimator cleanly, and the two arms agree to 0.757σ. But `m = 2` chains already
scatter at 2.12× the `τ_int` prediction (p = 0.028), so the *uncertainty model* is not yet validated,
and no statement about a *different* point is supported at all — the only multi-point data in the
record (E1) fails an exact symmetry. "Reliable at the tested point, unvalidated as a transferable
estimator" is the accurate summary.

**3. Is S5′ necessary for the final physical objective?** **No, not as a gate on `M_loc²`** (§4.6:
0.364σ direct influence at `k_tot ≥ 14`, 0.094σ at ≥ 16, sign known). It is also not shown
*unnecessary*: the ergodicity route it would bound is unmeasured, and the one attempt to measure it
returned `INSUFFICIENT`. The correct disposition is to replace it with a diagnostic that observes the
thing S5′ was a proxy for — sector residence time at the production lattice (M5) — and to keep the
tail share as a reported diagnostic (O2) rather than a gate. This does not overturn P6-J: S5′ was
designed to settle an arm-equivalence question, and it remains the right instrument for that
question; it is simply not the instrument this objective needs.

**4. Which unresolved risks could bias the 2D map?** In the order the record ranks them:
(i) **the lattice**, the only effect measured at a size that matters (4.76 % at `n_tau = 64`,
15.69 % at 32, flatness rejected at 6.9σ) — and it is point-dependent, so it cannot be corrected by a
constant; (ii) **provenance and per-point reliability**, because the two multi-point sets that exist — E1's
five points and, in a different sense, the P6-C era — include points that violate an exact symmetry
of the model at 5.26σ and 5.64σ with opposite signs, and record no sampler class, so the map's
point-dependence is entirely unvalidated; (iii) **the uncertainty model**, because `m = 2` already over-scatters at 2.12× and
`m = 2` has 0.198 power against `f = 2`; (iv) **sector residence**, which is `n_tau`-dependent (joint
`k = 0`: 0/28/270 at 128/64/32); (v) the h-bias's **point-independence**, established at (1,6) only.

**5. What minimum validation experiment should run next?** **Strategy B**, with the lattice built in:
* the three **tier-1** points — `m = 12` chains per arm at three rungs `n_tau = 64/96/128`, gates
  M1–M7 — being the production point (1,6), where the ED oracle and the accepted ladder already
  exist, and the two extremes of the intended map;
* two or three **tier-2** points between them — `m = 5`, two-rung ladder 64/128, gates M1, M2, M5,
  M6, M7;
* M7 (provenance) evaluated first at every point, so an E1-style configuration difference is
  `BLOCKED` rather than `FAIL`.
That is 3 × 88.6 min + 2 × 25.9 min ≈ **5.3 h single-core**: the minimum that makes the map's
*point-dependence* testable, which is the one thing the record shows is currently assumed. The tier-1
points are not optional — without at least one point away from (1,6) at which the lattice shift is
measured, the map's constant-systematic assumption is untested, and without `m = 12` the chain test
has 0.198 power against `f = 2`.

**6. What quantitative acceptance criteria should it use?** The seven gates of
`docs/P6_K_production_criteria.md`, with these thresholds and these justifications: **M1** spin
symmetry within 3σ (two-sided; the exactness of the symmetry makes 3σ generous); **M2** frozen
estimator status `OK` on every chain (not a new tolerance — the repository's own frozen rule);
**M3** independent-chain consistency, floor `m ≥ 8`, default **12**, χ²(`m − 1`) p > 0.01, with the
power table as the justification for 12 (0.861 against `f = 2` versus 0.198 at `m = 2`); **M4** ED
agreement within 3σ *and* the identity residual ≤ 1e−12, with an explicit statement of which
systematics the QMC and ED share; **M5** mixed-sector share ≥ 95 %, at least 5 departures from the
mixed sector at the residence threshold, per-spin `k = 0` visited on every chain, and the **joint**
table never used as a gate at (1,6); **M6** the finest pair agreeing within 2σ and a three-rung
ladder at certification points, two rungs at map points (the ladder resolves 4.76 % at 2σ); **M7**
provenance — seed, sampler class, resolved config, digests, sign — with a missing field making the
point `BLOCKED`. Diagnostics O1 (efficiency), O2 (order/tail summary) and O3 (cross-unit comparison)
are reported but never gate.

**7. What is the expected computational cost?** Tier 1: 88.6 min per point single core. Tier 2:
25.9 min per point. The minimum next experiment (3 tier-1 + 2 tier-2): ≈ 5.3 h single core. A full
25-point map (3 tier-1 + 22 tier-2): 13.9 h single core ≈ 3.5 h on 4 workers. Strategy A over the same
25 points at `m = 32`: 35.4 h single core — and it would still need M6 added, since S5′ contains no
lattice test. These are extrapolations from the P6-J production rulers under the caveat in §5.

**8. Is limited multi-point validation justified?** **Yes — limited, and multi-point.** The map's
point-dependence is the assumption with no evidence behind it (E1), the lattice bias is
point-dependent by construction, and `m = 2` cannot distinguish a real point-to-point difference from
over-dispersion (power 0.198). A small number of `m = 12` points is the cheapest way to acquire the
right to interpret the rest. It must stay *limited*: `m = 32` everywhere (strategy A) buys power
against a criterion the observable does not need, at 2.5× the cost.

---

## 5. Known limitations

1. **No new sampling.** Every number here is re-derived from stored trajectories. The tail's
   indirect (ergodicity) influence is therefore not measured, and the perturbation window's
   `INSUFFICIENT` is a non-result, not a null. Task 2's caution is discharged by measurement, not by
   argument, but the residual is real.
2. **`m = 2`.** All chain-consistency power estimates rest on two chains per arm; the `f = 2` power
   table is a model of over-dispersion, not a measurement of it.
3. **The E1 attribution is a consistency argument, not a reproduction.** P6-K can show that E1's
   `(1,6)` file disagrees with the accepted rung and violates an exact symmetry, and §4.9.3 attributes
   the discrepancy to its move set: the file's own per-move acceptance table shows one `insert_remove`
   attempt per sweep and no `split_merge`, and the direction of the shift in `D_occ` and `M_loc²` is
   what an under-visited `full` sector predicts. But the file records no `sampler_class`, so the run
   cannot be re-instantiated, and E1's own status marks the errors the significance rests on
   `INSUFFICIENT`. The attribution is therefore not proof, and it is not a claim that E1 is wrong in a
   way P6-K has independently reproduced. This is a data limitation, stated as one. What it does
   license is the *gate*: the move table, not the class string, is what made the difference visible,
   which is why M7 checks the pair.
4. **Cost rulers are extrapolations.** 88.6 min and 25.9 min per point come from P6-J's single-core
   s/measurement rulers and the measured `N_eff`/measurement, scaled to the tier definitions. P6-H
   measured a 5.85× session factor, so absolute wall-clock in a different session may differ; the
   *ratios* between strategies are robust because both use the same rulers.
5. **Gate power is analytic.** The M3 and M4 power tables assume normal chains and a single
   over-dispersion factor `f`; they are decision aids with stated inputs, not measurements.
6. **One point.** The 0.269 % ED agreement is an agreement at (1,6). Nothing here establishes that
   it holds elsewhere, and §4.9 is exactly the evidence that it is not safe to assume so.
7. **The `h`-bias's point-independence is untested.** P6-G established the lattice bias at (1,6);
   P6-K confirms it there and confirms its absence at `n_tau = 128` only at that point.
8. **The bath truncation is invisible to M4.** `n_bath = 4` shifts a `U = 0` occupation by 0.452 %
   relative to the `τ`-continuum (P6-G's estimator document §8), and the ED oracle shares the same
   bath, so no comparison against that oracle — M4 included — can detect it. It is a systematic that
   only a bath ladder would bound, and it is carried in the error budget
   (`results/p6k_evidence.json` section 10) as a known, shared, unremoved term.
9. **The gates have not been run.** M1–M7 are proposed thresholds with stated justifications; only
   M6 has a measured verdict from existing data, and it **fails marginally at `m = 2`** (finest pair
   2.19σ against a 2σ criterion). P6-K states that rather than adjusting the threshold to the data.

---

## 6. Decision: PASS or STOP

**Decision: STOP.**

P6-K is a review and planning stage, so the decision has two parts and they point the same way.

**The stage itself is complete.** All five authorized tasks were executed and each is answered in
this report: the evidence review (Task 1, §4.1–4.9 and `docs/P6_K_evidence_review.md`), the S5′
relevance assessment (Task 2, §4.6 and §4.10), the production acceptance criteria (Task 3,
`docs/P6_K_production_criteria.md`), the strategy comparison (Task 4, §4.10), and the eight
Task-5 questions (§4.11). The three deliverables exist, every number in them was re-derived from
stored arrays rather than carried forward, the accepted record was verified intact (2 106 recorded
hashes across 7 manifests, 3 changes all declared by the stage that made them, 0 undeclared, 0
missing), the accepted verdict text of nine P6-G/H/I/J documents is frozen per level-2 section, and
the repository regression suite passes (372 tests, 3 skipped, 0 failed, exit code 0). **No new Monte
Carlo sampling was performed, no S5′ pilot was executed, no multi-chain production validation was
run, and no P7 scan was launched.**

**Execution stops here.** The authorization's operative instruction is "Stop at the P6-K decision
gate" and "STOP after reporting. Do not launch the selected experiment." The selected next experiment
is strategy B — an independent, observable-focused Arm E validation, three tier-1 points and two
tier-2 points, ≈ 5.3 h single-core on the P6-J cost rulers — and it is specified in
`docs/P6_K_production_criteria.md` with its thresholds fixed *before* any data is taken. It is **not
launched**. Nor is strategy A, the S5′ certification, and the reason is recorded rather than assumed:
at `k_tot ≥ 14` the order distribution moves `M_loc²` by −0.36σ, one fifth of the observable's error
bar at `(1,6)`, while the two effects that have actually moved this observable by a resolvable amount
are the lattice (4.7 % at `n_tau = 64`, gone at 128) and the per-point defect E1 exposes (two of five
points fail spin symmetry at 5.26σ and 5.64σ). Strategy A is blind to both.

**This is not a PASS, and it is not a PASS to P7.** A physics-stage PASS would mean the observable is
validated across the map. It is not. What stands after P6-K is narrow and should be quoted narrowly:

* `M_loc²` is validated at **one** point, `(1,6)`, to 1.50 % (arm D) and 1.68 % (arm E) relative,
  agreeing with the ED oracle to −0.27 % and +1.45 % (z = −0.18, +0.85), with the identity
  `M_loc² = n_↑ + n_↓ − 2 D_occ` satisfied to exactly 0.0 and `⟨sign⟩ = 1.0` on every trajectory.
* The `n_tau` bias is **real** and now quantitatively bounded: +4.76 % at 64 (2.19σ against 128),
  +15.69 % at 32 (6.09σ), removed at 128 — so production runs at `n_tau = 128`.
* The rare-order tail is **measurably second-order** for this objective (4.66 % of Σ`l_single` at
  `k_tot ≥ 14`, worth −0.36σ on `M_loc²`, with the sign of the truncation known), so S5′ is **not
  necessary** for a reliable `M_loc²` map — but the tail's *indirect* contribution through
  autocorrelation and sector residence is unresolved, and P6-J's `INCONCLUSIVE` verdict stands
  unrelabelled.
* The map's **point-dependence is not measured**. The only multi-point `M_loc²` data in the record
  (E1) was taken with a non-production move set, and two of its five points violate an exact symmetry.
  P6-I's FAIL and P6-H's FAIL at C2 stand exactly as recorded; P6-K does not relabel them.

**The obstacle to the map is therefore not statistical power and not the tail.** It is that the
project has never measured a second point with production sampling, and the one attempt to do so is
now known to have used a different move set. That is what strategy B addresses, at a cost of hours
rather than the days strategy A would spend on a property the observable does not need.

**Next action requires a new authorization.** P6-K recommends strategy B, with the criteria in
`docs/P6_K_production_criteria.md` adopted as written (M1–M5 and M7 mandatory; M6 mandatory at the
production lattice once `m ≥ 5`; O1–O4 optional diagnostics), and with the S5′ tail criterion
demoted from a production gate to an optional diagnostic (O2). It does not begin it.

---

## 7. Provenance

| artifact | sha256 |
|---|---|
| `results/p6k_evidence.json` | `88a5e5de9fa22226017ba30a34d0d5d7d12821b7c8005a0003aa060f40cf127a` |
| `tools/p6k_evidence.py` | in `checkpoints/P6_K_manifest/p6k_artifacts_sha256_v1.txt`, re-verified in `…_v2.txt` |
| `tools/p6k_checkpoint.py` | in `checkpoints/P6_K_manifest/p6k_artifacts_sha256_v1.txt`, re-verified in `…_v2.txt` |
| `docs/P6_K_evidence_review.md` | in `checkpoints/P6_K_manifest/p6k_artifacts_sha256_v1.txt`, re-verified in `…_v2.txt` |
| `docs/P6_K_production_criteria.md` | in `checkpoints/P6_K_manifest/p6k_artifacts_sha256_v1.txt`, re-verified in `…_v2.txt` |
| `docs/P6_K_decision_report.md` | in `checkpoints/P6_K_manifest/p6k_artifacts_sha256_v1.txt`, re-verified in `…_v2.txt` |

Inputs re-read, unmodified: `results/p6g_ladder_arm{D,C}_ntau{32,64,128}.npz` and their
`.provenance.json` sidecars, `results/p6h_arm_e_ntau128.npz`, `results/p6h_arm_e.json`,
`results/p6_e1_x1_y6.npz` and `.json`, `docs/P6_E2_ed_oracle.json`. Accepted criteria and verdict text
frozen per level-2 section in `results/p6k_checkpoint.json` (`frozen_accepted_text`). P6-K's own
checkpoint covers **356 entries**, of which **223** were previously uncovered by the P5 baseline, the
P6-H/I/J manifests or the checker; the v2 manifest covers 355. Both manifest files are themselves
recorded — `…_v1.txt` by the v2 manifest, `…_v2.txt` by the v1 manifest — so neither is attested by
itself alone.

Standing caveat, restated because it applies to this stage too: a hash recorded now attests to
content now. It is not evidence that a file was never modified earlier. For P6-A … P6-J that earlier
period remains unprovable. The baseline checker itself cannot see new `docs/` files, which is why the
P6-K-era criteria and decision documents are covered by the P6-K checkpoint and by nothing else.
