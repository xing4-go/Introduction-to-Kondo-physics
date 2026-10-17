# P6-J Task 5 — decision report

**Stage:** P6-J, "S5 tail-count audit". **Authorization:** execute P6-J only; no new Monte Carlo
sampling; do not start P7, Arm E production scans, or any multi-point experiment; stop at the P6-J
decision gate. **Deliverables:** `docs/P6_J_tail_count_audit.md`, `docs/P6_J_revised_criterion.md`,
`docs/P6_J_decision_report.md`, `results/p6j_tail_audit.json`.

**No sampling was performed.** Every number in this stage is a re-derivation from the two stored
trajectory files, whose hashes are in `docs/P6_J_tail_count_audit.md` §2.

**Nothing frozen was edited.** S5 was reproduced as written, not repaired. P6-I remains FAIL, P6-H
remains FAIL at C2, and neither verdict is relabelled. The revised criterion is frozen in
`docs/P6_J_revised_criterion.md` and is **not** applied to the existing data.

---

## 1. The eight gate questions

### Q1 — Does the original S5 failure reproduce? **YES**

Exactly and from the raw arrays. Per-spin occupied ranges, recomputed:

| spin | arm D | arm E | clause |
|---|---|---|---|
| `up` | `[0, 11]` | `[0, 12]` | pass (E wider by 1) |
| `dn` | `[0, 12]` | `[0, 11]` | **FAIL** (E narrower by 1) |

`S5 = FAIL`, failing on `dn`. Both ranges and both flags match
`results/p6h_comparison.json → criteria.C2.a5_order_coverage`, and the verdict matches
`results/p6i_s4_analysis.json` (`S5: FAIL`, `decision.failing = ["S5"]`, `verdict = FAIL`). Every
one of the four arm/spin order histograms and all 32 residence-time records rebuild identically
under **both** edge conventions. The failure is real arithmetic on real data, not a transcription or
convention artefact.

### Q2 — Is it driven by a small number of rare excursions? **YES — two of them**

Across 128 000 measurements there are 56 excursions reaching `k >= 10`, **11** reaching `k >= 11`
(arm D 9, arm E 2) and **exactly 2** reaching `k = 12` — one per arm, on **opposite spins**:

* arm D's `k = 12` is `D/ch1/dn`: 2 excursions, of 28 and 7 sweeps, both inside one contiguous
  54-sweep episode at measurements 10882–10936. Its 35 "events" are these two runs.
* arm E's `k = 12` is `E/ch0/up`: **1** excursion of 3 sweeps at 4135–4138, inside a 29-sweep
  episode. Its 3 "events" are this one run.

Exactly one of each arm's four cells attains that arm's pooled maximum, and the two carriers are on
different spins. The measurement-level test that makes the failure look decisive
(`p = 5.77e-11` at `k >= 12`) fits 35 pseudo-replicates of one physical event. Within each chain,
91–100 % of the `k >= 11` occupancy sits in one eighth of the chain.

### Q3 — Is the available evidence sufficient to distinguish arm D and arm E? **NO — INCONCLUSIVE**

The answer does not depend on which of four legitimate units is chosen:

| unit of analysis | result |
|---|---|
| measurement (**invalid** — assumes independence) | `p = 5.0e-11` at the deciding bins |
| excursion (independent events) | min `p = 0.25` (T = 11/`up`), `1.00` at T = 11/`dn`; R3 violated in all 8 cells |
| chain (the design's replicate, n = 2/arm) | `p = 0.500 … 0.880` |
| S5's own null, exact permutation | `P(FAIL \| identical arms) = 0.750` (27 of 36 assignments); observed margin 0 is the modal outcome |

Within arm D at T = 11/`dn` the two chains differ by a factor of **31.5**, against a between-arm
ratio of 6.5: the between-chain scatter of an arm exceeds the between-arm difference. The available
evidence cannot distinguish the arms.

### Q4 — Does S5 measure the intended mixing property? **NO**

S5 compares maxima. A maximum is a single-event statistic with no uncertainty: it is set by whichever
cell happened to contain the longest excursion, it cannot be replicated, and its comparison fails on
**27 of the 36** exchangeable assignments when the arms are identical — a size of 0.75 (0.60 by
resampling) against a nominal 0.05, so an identical-arm comparison returns FAIL three times in four.
One S5 FAIL moves the likelihood ratio by 1.58. The observed margin is the *most likely* null
outcome. S5's deciding bins also violate R3 of its own criteria document ("no test may require an
event with expected count < 5"). S5's *intent* — "does arm E visit the tail as much as arm D?" — is
sound; its instrument is not. The intended property is better measured by a **rate at a fixed
threshold**, which is what S5′ does.

### Q5 — What revised criterion is justified? **S5′, frozen in `docs/P6_J_revised_criterion.md`**

Four clauses (tail-excursion rate and `full`-sector residence length, each on `up` and `dn`),
Bonferroni-split to 98.75 % per clause, decided with a **chain-level cluster interval**:

* **unit** — the excursion, a maximal run with `k >= T*`; the arm comparison uses the chain as the
  replicate and never counts measurements as independent events;
* **`T*`** — the largest threshold with `>= 5` expected excursions in every arm–spin cell, fixed by
  a pilot **before** the run, which makes R3 a pre-condition rather than an afterthought;
* **margins** — `phi = 2.0` on a tail-rate ratio, `phi_len = 1.5` on a residence-length ratio, with a
  declared target sensitivity `kappa = 1.25`;
* **exposure** — `m` chains per arm set by a pre-declared formula from the pilot's between-chain CVs,
  with a pre-declared ceiling (`m = 64`) and **no silent extension**;
* **outcomes** — PASS only when every interval lies *inside* its band, FAIL only when an interval
  lies entirely outside it, and **INCONCLUSIVE** otherwise, including for a difference that is
  statistically real but immaterial. That last clause is the criterion's distinction between absence
  of evidence and evidence of equivalence;
* the `max_order` clause is **removed**, with the reason recorded.

S5′ is **undefined on the existing data** — R-pre fails at two chains per arm (floor is 4) and at
T ∈ {11, 12} on R3 — so it returns INCONCLUSIVE on the P6-H/P6-I trajectories regardless of their
content. It cannot be used to manufacture a PASS, and it was not.

### Q6 — Is additional independent sampling necessary? **YES for any tail claim — and none is authorized here**

The S5 question cannot be settled with the existing 2 chains per arm. But three things constrain what
that means:

1. **P6-I's FAIL stands.** It is the frozen verdict of the frozen rule, faithfully applied. This
   stage does not overturn it and must not be quoted as doing so.
2. **Absence of evidence is not evidence of equivalence.** The audit shows the comparison is
   undecided; it does not show the arms agree.
3. **No sampling is authorized in P6-J.** The run is named and costed in Q7 and is **not** executed.

### Q7 — What is the minimum additional computational cost? **measured, not estimated**

Single-core costs from the P5-production timings (D 0.00184 s/measurement, E 0.00812 s/measurement):

| purpose | exposure per arm | arm D | arm E | total | vs P5 production |
|---|---|---|---|---|---|
| **S5′ pilot** (`m0 = 4` chains, fixes `T*` and `m`) | 64 000 | 118 s | 520 s | **638 s ≈ 10.6 min** | 2× |
| **R3 compliance alone** at T = 11 (worst cell) | 160 000 | 295 s | 1 299 s | **1 594 s ≈ 26.6 min** | 5× |
| **S5′ validation** at the illustrated `m = 32` | 512 000 | 944 s | 4 157 s | **5 100 s ≈ 85 min** | 16× |
| S5′ at the pre-declared ceiling `m = 64` | 1 024 000 | 1 888 s | 8 313 s | **10 201 s ≈ 170 min** | 32× |

With two workers the wall time is the arm-E figure (≈ 69 min at `m = 32`). For comparison, buying
the same decisiveness by **lengthening a single chain** would need `~1e6` measurements per arm —
about **30×** the P5 exposure, ten times the cheaper route, and it would spend it on a within-chain
autocorrelation whose window the audit found unestimable at the deciding thresholds. The cheap fix
is more chains, not longer ones.

### Q8 — Is Arm E ready for limited multi-point validation? **BLOCKED**

Three independent reasons, any one sufficient:

1. **The gate has not been passed.** P6-H is FAIL at C2 and P6-I is FAIL at S5. AGENTS.md: "Do not
   proceed to the next stage until the current stage passes."
2. **The diagnosis is incomplete.** This stage establishes that S5's FAIL is not evidence of a
   sampler defect, but it does not establish that the arms agree, and it does not identify a
   mechanism for the T = 10 observation in Q3's table (arm D 20–28 % above arm E on both spins,
   `p = 0.74 / 0.88` at the chain unit). An unexplained difference and an undecided difference look
   the same at this exposure.
3. **It is not authorized.** P6-J's authorization forbids starting multi-point experiments.

BLOCKED, not FAIL: nothing here says Arm E is defective; it says the evidence does not yet license
the next stage.

---

## 2. What the audit does *not* establish

* not that arm E mixes worse than arm D (no test at the right unit says so);
* not that arm D mixes worse than arm E (the T = 10 rates favour D on both spins but are undecided,
  `p = 0.738 / 0.880` — recorded as an observation for the future criterion, **not** as a result);
* not that the arms are equivalent (absence of evidence at this exposure);
* not a change to the P6-H or P6-I record, and not a relabel of either;
* no equilibrium observable — only sector occupancy, order tallies and residence times were read, as
  P6-I's §7 required.

---

## 3. End-of-stage report (AGENTS.md format)

### 3.1 Files created or modified

| file | change |
|---|---|
| `tools/p6j_tail_audit.py` | **created** — the Task 2/3 instrument (no sampling) |
| `results/p6j_tail_audit.json` | **created** — 294 120 bytes, all Task 2/3 evidence |
| `docs/P6_J_tail_count_audit.md` | **created** — Task 2 and Task 3 deliverable |
| `docs/P6_J_revised_criterion.md` | **created** — Task 4 deliverable |
| `docs/P6_J_decision_report.md` | **created** — this document |
| `checkpoints/P6_J_manifest/*`, `results/p6j_checkpoint*.json` | written by `tools/p6j_checkpoint.py` |

**No `src/` file and no frozen document was modified.** This is verified, not asserted: Task 1's
`verify_priors` re-hashes every accepted manifest and reports the P5 baseline 133/133, P6-H v1
308/308, P6-H v2 319/319, P6-I v1 324/326 (2 changed, both declared by P6-I itself and carried
forward), P6-I v2 336/336 — **zero undeclared changes and zero missing files**, so the library, the
samplers and every historical artifact are byte-identical to their records. `tools/p6j_checkpoint.py`
additionally declares `tools/p6j_checkpoint.py` and `tools/p6j_tail_audit.py` as stage edits by path
and reason (never by hash); the audit tool's declared reason is that it was extended while the audit
was being developed, before any P6-J document was written, with every number reproduced from the
stored trajectories. The frozen P6-I criteria and verdict were hashed per level-2 section (6 + 7
sections) and the S5-FAIL statement was *asserted present* before the freeze was recorded.

### 3.2 Formulas implemented

1. **S5 reproduction** — `pass(s) = (e_range[0] <= d_range[0]) and (e_range[1] >= d_range[1])`,
   `S5 = pass(up) and pass(dn)`, per `tools/p6h_compare.py:452-456`.
2. **Excursion extraction** — maximal runs of `1{k >= T}` per chain, via `diff` of the padded
   indicator; no chain seams are joined.
3. **Exact permutation of S5** — stratified: `C(4,2) x C(4,2) = 36` assignments of the four `up`-
   cells and four `dn`-cells, statistic `m = sum_spin (max_E - max_D)`. S5's *own* pass rule is
   re-evaluated on each assignment rather than replaced by a threshold on `m`, because `m` alone
   cannot represent S5: the observed data has `m = 0` (up +1, dn -1) and still FAILs.
4. **Excursion resample** — the pooled excursion-maximum distribution as the null, per-cell excursion
   counts as exposure, with shifts {0, 1, 2}.
5. **Fisher exact** (scipy `fisher_exact`), **Clopper–Pearson** (`beta.ppf`), **Welch**
   (`t.sf`, Welch–Satterthwaite dof), all as in the repo's existing tools.
6. **Poisson dispersion between chains** — `chi2 = (n1 - n2)^2 / (n1 + n2)` on 1 dof.
7. **S5′ exposure** — `m_clause = z^2 (CV_D^2 + CV_E^2) / log(phi/kappa)^2`, `z = 2.4977`
   (98.75 %, Bonferroni over four clauses).
8. **Repo conventions honoured**: `tau_int` via `statistics.tau_int(..., c=SOKAL_C)`, floored at 0.5,
   with Wolff's error; measurement-level tests reported with `independence_assumption_valid: false`.

### 3.3 Tests executed

**P6-J-specific gates (all pass).**

| check | result |
|---|---|
| four arm/spin order histograms rebuild from the raw arrays | bit-identical, 4/4 |
| four occupied ranges and four mean orders rebuild | identical, 4/4 |
| residence records vs the P6-H record, all-runs convention | identical, 32/32 |
| residence records vs the P6-H record, interior convention | identical, 32/32 (no censored runs) |
| S5 re-implementation vs `p6h_comparison.json` | identical (`up` pass, `dn` FAIL) |
| S5 verdict vs `p6i_s4_analysis.json` | identical (`S5 = FAIL`, decision FAIL) |
| prior manifests re-verified (P5 baseline, P6-H v1/v2, P6-I v1/v2) | intact |

**Regression suite.** `python -m pytest -q` over the whole project, run to completion **after** every
P6-J document was written and before the v2 checkpoint: **372 tests collected, 369 passed, 3 skipped,
0 failed, 0 errors, exit code 0.** No test was deselected or marked, and `src/` was untouched by this
stage (see §3.1), so this is a genuine regression check rather than a re-run of changed code. The
`-qq` verbosity (project default plus the tool's `-q`) suppressed pytest's timing summary line; the
result above is read from the run's own output, not from a cached report.

`python tools/p6j_checkpoint.py --v2` → see §4.

### 3.4 Numerical results and discrepancies

The reproductions in §1/Q1 are exact; **no discrepancy was found against the P6-H or P6-I record.**
The discrepancies that matter are internal to the *method*, and all are new:

1. **S5's size is 0.75, measured.** P6-I asserted S5 was internally inconsistent with R3; this stage
   quantifies it. Enumerating all 36 exchangeable assignments and applying **S5's own pass rule** to
   each, S5 fails on **27 of 36** — `P(FAIL | identical arms) = 0.750` — and the observed margin (0)
   is the modal outcome (12/36). Its deciding bins also fail R3. The arms can be identical and S5
   still fails three times in four.
2. **A ten-order-of-magnitude swing on the same data.** `T = 11, dn`: measurement-level Fisher
   `p = 5.04e-11`; chain-level Welch `p = 0.531`. The unit of analysis, not the data, produces the
   significance.
3. **The deciding bin is two excursions, not 38 counts.** 35 counts from 2 runs in one 54-sweep
   episode (arm D), 3 counts from 1 run of 3 sweeps (arm E), on different spins.
4. **`tau_int` is unusable for these indicators** — windows 0–67 of 32 000, entries on the 0.5 floor.
   Four estimates of the effective sample size (32 000 measurements, ≈ 450 by `tau_int`, 16 by
   excursion count, 2 by chain) differ by four orders of magnitude. No claim in this stage rests on
   it.
5. **Two instrument errors, both found and corrected before the stage was reported.** (a) The first
   version of the resample drew within each arm's own observed cells, inheriting the observed
   asymmetry and therefore not being a null distribution; it was replaced by the stratified
   excursion-level construction of §3.2(4). (b) The first version of the permutation test used
   "S5 passes iff `m >= 0`"; `m` is not S5, and the observed data is the case that breaks the
   equivalence (`m = 0` with one spin each way, S5 = FAIL). The tool now applies S5's own rule to
   each assignment: the size is **0.750**, not the 0.333 the earlier version reported. The correction
   deepens the finding rather than softening it. **Where the fixes are recorded:** the corrected rule
   is stated in the tool's own `s5_permutation` docstring, and the declared-edit table in
   `tools/p6j_checkpoint.py` names both fixes by path and reason. The v2 verification shows one
   changed pre-existing file — `tools/p6j_checkpoint.py`, the checker's own final state — and zero
   undeclared changes; `tools/p6j_tail_audit.py` is *new* in v2 (it did not exist when the v1
   manifest was written), so it is listed under `files_not_in_v1` rather than as a declared change,
   and its table entry documents the tool's history rather than excusing a drift. The two
   independent constructions (exact permutation, 0.750; resample,
   0.596) agree on the substantive conclusion — a false-FAIL rate above a half — and their
   disagreement is reported rather than reconciled.

### 3.5 Known limitations

* Two chains per arm is the design's hard limit; chain-unit tests carry ≈1 dof.
* Excursion independence is assumed, and the audit itself shows excursions are clustered in time, so
  the excursion count is an *optimistic* measure of the independent sample size.
* No bootstrap from these trajectories can exceed the observed maximum order (12).
* The 2-chain CVs used as S5′'s design input are the dominant uncertainty in its exposure estimate;
  that is exactly why the pilot exists.
* Concatenating chains for a pooled statistic can join runs at the seam; per-chain records are the
  primary evidence.
* The order histogram has no observation above 12, so nothing here constrains the mass there.

### 3.6 Decision

**Decision: STOP.**

P6-J's tasks are complete and its gate is answered: the S5 failure reproduces exactly (Q1), it is
carried by two excursions (Q2), the evidence does not distinguish the arms (Q3), S5 does not measure
the intended property (Q4), S5′ is the justified replacement (Q5), more sampling is needed for any
tail claim but none was authorized (Q6), and the cost is measured (Q7). Arm E is not ready for
multi-point validation (Q8).

Per the authorization — "STOP after reporting. Do not execute the recommended experiment." — the
S5′ pilot and validation runs are **not** started, and P7 is not begun. P6-H remains FAIL at C2;
P6-I remains FAIL at S5; both are preserved unchanged. The next stage requires a new authorization.

---

## 4. Provenance

**Inputs** (sha256, from `results/p6j_tail_audit.json → inputs`):

| artifact | sha256 |
|---|---|
| `results/p6g_ladder_armD_ntau128.npz` | `37eabf5c985466055939b80ef3a1ec0a60ab88bfab121516d49d4da5cd192ce6` |
| `results/p6h_arm_e_ntau128.npz` | `ea7cd5a19bb5249604fe978cf19e6c0cfbe4f24d6418a42dec7886ac6484d1ff` |
| `results/p6h_comparison.json` | `44b0227c169ba505854346254fd7284d2f88d6034326ef59793555cbc1b63d5e` |
| `results/p6i_s4_analysis.json` | `c5bcc634ea52290ab5863deab9351160d52f981e035b5a28b9aa47bd4ba44e39` |

**Output:** `results/p6j_tail_audit.json`
`d180212b7382efbf5c749699da1b16db9fa3191a38e9636b1058fb8085d16731` (294 120 bytes).

**Checkpoint:** `tools/p6j_checkpoint.py` (Task 1) re-verified the P5 baseline and every accepted P6
manifest, asserted the S5-FAIL text present, hashed the P6-I criteria and verdict per level-2
section, and wrote `checkpoints/P6_J_manifest/p6j_artifacts_sha256_v1.txt`. `--v2` re-verifies the
priors, the frozen P6-I text and every v1-manifest file, and writes
`checkpoints/P6_J_manifest/p6j_artifacts_sha256_v2.txt` with
`results/p6j_checkpoint_v2.json`. Its `all_checks_pass` flag, file counts and declared stage edits
are the authoritative record of the end-of-stage verification. That record is deliberately **not**
summarised here: a manifest cannot contain a hash of a file that quotes it, so this document is
final before the v2 run and the v2 record is final after it. Read the record for the flag.

**Reproduce:** `python tools/p6j_tail_audit.py` (no sampling), then
`python tools/p6j_checkpoint.py --v2`.
