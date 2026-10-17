# P6 stage report — P6-A and P6-B

**Scope of this report: P6-A and P6-B only.** P6-C has not been launched and P6-D has not been
started; both await an authorization gate. The instruction was *"Execute P6-A and P6-B first. Stop
at the P6-B decision gate"*, and this document is that stop.

| phase | status |
|---|---|
| P6-A — baseline preservation | **COMPLETE** — 133/133 files bit-identical |
| P6-B — statistical audit | **COMPLETE** — all 25 points assessed, 175-row diagnostic table |
| P6-C — targeted experiments | **NOT STARTED** — plan written, authorization requested |
| P6-D — physical interpretation | **NOT STARTED** — not authorized |

**Verdict on P6-A/P6-B: PASS on their own scope, with the P5 record carrying three errata that P6 is
forbidden to correct** (§4). The scan's physics is not in question; its *documented* statistical
self-description was wrong in three specific places, and the audit's most consequential finding
(the order-observable chain gap) is an inference that only P6-C's E1 can turn into a read.

---

## 1. P6-A — baseline preservation

### 1.1 Why a checkpoint and not a branch

P6 constraint 2 asks for a separate P6 branch. **Git is unavailable** (`git rev-parse
--is-inside-work-tree` → *fatal: not a git repository*), so the standing authorization's fallback
applies: a local checkpoint directory with the original files and a manifest. That directory is
`checkpoints/P6_baseline/`.

### 1.2 The "commit"

There is no revision to name, so the hash set is the commit:

* `checkpoints/P6_baseline/p5_baseline_sha256.txt` — **133 files**: all of `src/` (15), `tools/`
  (6), `tests/` (20), `config/` (2), `results/` (4), `logs/` (2) and the `docs/` text, logs and
  scripts (84).
* `checkpoints/P6_baseline/frozen/` — byte copies of the five artifacts P6 must not disturb, so a
  later accident is *recoverable*, not merely detectable:

  | file | what it is | sha256 |
  |---|---|---|
  | `results/p5_coarse.jsonl` | the 25-point merged scan | `01f747ae4f665c52…` |
  | `results/p5_coarse_shard0.jsonl` | shard 0, 13 points | `abbb9357eaac8585…` |
  | `results/p5_coarse_shard1.jsonl` | shard 1, 12 points | `12eb26ea11e7ba5b…` |
  | `results/p5_hf.json` | HF benchmark, 25 records | `9e61d20394b55722…` |
  | `config/p5_coarse.json` | the resolved scan config | `5f97423e46f49581…` |

### 1.3 Can the scan and its raw data be located?

The **25-point scan** yes: `results/p5_coarse.jsonl`, 25 records, each carrying full parameters,
observables and configuration. The **raw measurement data**, per P6-A's explicit instruction to
report what is missing: **no**. The acceptance record is complete as to *summaries* and silent as to
*series*. Specifically absent:

* the per-measurement series for `l_up`, `l_dn`, `l_up_dn`, `l_single`, `k_up`, `k_dn`, `sign`;
* `Estimate.window` and `Estimate.plateau`, which `_estimate_dict` never wrote;
* `err_tau`, which is computed inside `estimate()` and discarded;
* per-chain `means`/`errors`, which `observables.py` **computes** and the `phase_scan` serialiser
  **drops**;
* `cov(n_up, n_dn)`.

**This is the single most important P6-A finding, and it is not a loss of data.** The series was
generated in-process and never written; the sampler is bitwise deterministic (P5-R2); therefore the
series is *recoverable by deterministic re-execution*, which is what experiment E1 does. What is
missing is provenance, not samples. But it does mean that the diagnostics P6-B was asked to compute
from raw histories — the autocorrelation function, the Sokal window, the thermalisation transient,
the binning curve — **could not be computed from the artifact at all**, and the audit says so rather
than estimating them. They are enumerated in `docs/P6_statistical_audit.md` §7.

### 1.4 Verification

```
$ python tools/p6_baseline_check.py
baseline: checkpoints/P6_baseline/p5_baseline_sha256.txt
  133 files recorded, 133 verified unchanged
  added by P6 (2), expected:  tools/p6_audit.py  tools/p6_baseline_check.py
VERDICT: P5 baseline intact  (133/133 files bit-identical, 2 P6 files added)
EXIT=0
```

`tools/p6_baseline_check.py` returns three verdicts and distinguishes them: `OK`, `CHANGED`/
`MISSING` (a constraint-1 violation, exit 1), and `ADDED` (reported; a failure only under `src/` or
`tests/`, since a new solver module or a new test would change the deliverable rather than sit
beside it).

**One limitation, stated rather than left for a reader to discover:** `scan_tree()` walks
`("src", "tools", "tests", "config", "results", "logs")` — **not `docs/`**. So the check fully
verifies that every one of the 84 baseline `docs/` files is *unchanged* (they are in the hash list),
but it does not *list* new `docs/` files as P6 additions. The `docs/P6_*.md` deliverables of this
stage therefore do not appear in the "added by P6" line above. That is the right behaviour for
constraint 1 (new documentation cannot violate a freeze on accepted artifacts) but it means the
added-list is an under-report, and the P6 deliverables are enumerated in §6 instead.

**Where the P6 progress record lives.** Not in `docs/AUTONOMOUS_PROGRESS.md`. That file is one of
the 133 frozen baseline files, and constraint 1 forbids modifying the accepted P5 reports — so P6
does not append to it. This document is the P6 progress record. The consequence is that a reader
following only `AUTONOMOUS_PROGRESS.md` will not see P6 at all, which is the intended effect of the
freeze rather than an omission; a future authorized pass can reconcile the two.

---

## 2. P6-B — the audit

Full analysis: `docs/P6_statistical_audit.md`. Data: `docs/P6_point_diagnostics.csv` (175 rows =
25 points × 7 observables). Tool: `tools/p6_audit.py`, whose stdout is `docs/P6_audit.log`.
Everything is read-only over `results/p5_coarse.jsonl`.

### 2.1 What reproduces

P5's headline statistical number reproduces **exactly**: 70 flagged `(point, observable)` pairs,
23 of 25 points with at least one flagged physics observable. The audit does not dispute the
arithmetic; it disputes what the number is *about*.

### 2.2 What the audit found

**a. The 23/25 excludes the two observables flagged at every point.** Counting all seven estimated
observables gives **120 flagged pairs and 25 of 25 points**. `order_up` and `order_dn` are flagged
at every single point of the scan; the two points that make P5's count 23 rather than 25 are clean
only because those two were excluded from the count, and the sentence reporting 23/25 does not say
so. **There is no point at which the statistics pass.** This is the honest version of the claim.

**b. 114 of the 120 flags are provably the estimator-disagreement branch, not the window branch.**
The window branch needs `window > 0.1·n = 3200`, and `window ≤ SOKAL_C·τ_int`, so it needs
`τ_int > 533.33`. Only 6 pairs exceed that — all order observables at `x = 1`, `y ≥ 3`. So the
dominant failure across the scan is that the two error estimators disagree by more than 20 %, which
is a different (and more informative) statement than "the Sokal window grew past `N/10`".

**c. Three claims in the accepted P5 record are contradicted by the artifact.** These are errata on
the *P5 documents*, not on P5's results — see §4.

| claim | status | evidence |
|---|---|---|
| `error == max(err_τ, err_bin)`, "the conservative of the two" | **falsified** | 13 of 175 pairs have `error < binning_error`, which is impossible under the claim. Cause: `observables._weighted` overwrites `error` with its own 32-bin jackknife (`src/observables.py:233`). The values are defensible; the *justification* is not |
| `χ²/dof = 15.28` on `n_up`'s row | **misattributed** | it is `chi_loc`'s (χ²=15.278, p=9.279e-5); `n_up` at that point is χ²=1.534, p=0.216. P5 §5.6 and AUTONOMOUS_PROGRESS both splice `n_up`'s `τ_int=111`/`N_eff=144` onto `chi_loc`'s χ² |
| `τ_int(χ_loc)` "peaks far below the 90 sweeps the budget was sized against" | **falsified** | the peak is **186.6** (`x=1,y=6`) and **6 of 25** points exceed 90. The two cited points give 2.07 and 3.27; the 13.44 quoted appears nowhere in the artifact |

The third matters most: P5 §6.5 uses that claim to conclude the Monte Carlo term is subdominant to
the discretisation systematic. At the six points above 90, and at every point where an order
observable's error is 0.15–0.27, the Monte Carlo term is the larger one by orders of magnitude. **The
defensible summary is the weaker one: the map is discretisation-limited at some points and
statistically limited at others, and which is which varies across the grid.**

**d. Cross-chain consistency is null-consistent — with one real exception, and one blind spot.**
Of the 100 tests (`dof = 1`, four observables), 4 fall below `p = 0.05` against 5.0 expected. The
exception is `x = 1, y = 3`, where `chi_loc` (15.28), `M_loc^2` (7.67) and `D_occ` (7.02) all
disagree together — three observables at one point is the signature of a chain that has not explored
what its partner explored, not of a bug. **The blind spot: the χ² test covers only four observables**
(`observables.py:371`), and the three it omits include both observables flagged at 25/25. The
chain-consistency test P5 ran could not see its own worst problem.

**e. The order histogram is chain 0 alone.** `src/phase_scan.py:340` stores
`chains[0].order_histogram(spin)`; all 50 stored histograms sum to exactly 16000 against the 32000
pooled samples. That permits a free chain-disagreement measurement from data already in the file:
since the pooled value is the arithmetic mean of the two chains, `mean₁ − mean₀ = 2(V − h)`. The
implied gaps have **median 7.6 % and maximum 98.1 %** (`x=1, y=6`, dn), with 9 of 50 above 20 %.
*This is the audit's largest finding and it is an inference, not a read* — see §2.3. It also means
`order_covers_zero`, reported as a per-point validation flag, is computed from one chain and
presented as a check on the point.

**f. Mixing collapses at strong coupling — and that, not sample count, is the indicated cause of
the order observables' `τ_int`.** `insert_remove` acceptance runs 0.069 → **0.003**; `shift` is
uniformly 0.076–0.131 everywhere; `pair_complement` is exactly 1.000 along the whole `x = 0.5`
column (the particle–hole theorem, reproduced exactly in production) but 0.012–0.017 at the edges.
Across the grid `τ_int(order_up)` spans **101 → 1280** and `τ_int(order_dn)` **93 → 1664** — a
factor of 13–18 that tracks the acceptance collapse rather than `y` alone. A correlation time that
grows tenfold as acceptance falls tenfold is a statement about the move set. §3.5 calls this a
**diagnosis**, and E2 is the experiment that settles it.

**g. Two quantities carrying headline claims have the weakest provenance.** `C_eff = 4χ_loc/β` — the
headline crossover diagnostic — is stored as a **bare float with no error, no `τ_int`, no flag**.
`n_d = n_up + n_dn` has an error of `hypot(err_up, err_dn)`, i.e. **zero covariance assumed**, with
no `τ_int`/`N_eff`/flag. Both are trivially fixable and both are frozen out of P6 by constraint 1.

### 2.3 What is analysed versus what is inferred

Stated explicitly, because P6-B's instruction was not to invent uncertainty estimates and the same
standard applies to inferences:

* **Read from the artifact:** all values, errors, `binning_error`, `τ_int`, `N_eff`, status flags,
  acceptance rates, order histograms, χ² and p.
* **Proved from recorded code constants:** the window branch cannot have fired for 114 of 120
  flagged pairs (from `SOKAL_C` and `n` alone — checkable, and checked against the live source by
  `constants_agree()`).
* **Inferred:** the chain-0 identity of the histogram and the resulting chain gaps. The first half
  is read from `phase_scan.py:340`, the second follows from `observables_from_chains` pooling before
  `_weighted`, and the 16000-vs-32000 count confirms it — but it is an inference, it is flagged as
  one in the audit, and **E1's criterion A2 is designed to falsify it**.
* **Not estimated at all:** the autocorrelation function, the Sokal window, the binning plateau,
  `err_tau`, equilibration, and `cov(n_up, n_dn)`. Enumerated with reasons in the audit's §7 and the
  tool's `absences()`. No number was invented for any of them.

---

## 3. Answers to the five questions the gate asks

### 3.1 Statistical diagnosis

**The scan is statistically under-resolved everywhere, not almost everywhere**, and for two
different reasons that the record conflated:

1. **The order observables** (`order_up`, `order_dn`) are a regime of their own: flagged 25/25,
   `τ_int` to 1664, `N_eff` down to 9.6, no chain check, and an inferred chain gap to 98 %. They are
   the dominant statistical bottleneck in the scan, and the accepted P5 documents report the
   statistics as though they were not part of the count.
2. **The physics observables** are flagged in 70 pairs, and 114 of 120 total flags are the
   estimator-disagreement branch rather than the window branch. Ranked by severity: `chi_loc`
   (`τ_int` to 186.6, and it carries `C_eff`), then `n_dn`/`n_up` (to 213.8/141.0), then `M_loc^2`
   (to 152.8), then `D_occ` (to 44.2 — the best-behaved observable in the set).

Against that, the artifact passes every **systematic** check available: `⟨sign⟩ = 1.000000` with
zero negative weights at all 25 points; `n_d(1/2,y) = 1` to within 0.30σ across a factor of 6 in `y`;
and the particle–hole move theorem exact at 1.000. The map's *systematics* are sound. Its *error
bars* are not adequate at most points, and at some points are not the quantity the documents claim.

### 3.2 Evidence and missing information

**Evidence** is in `docs/P6_point_diagnostics.csv` (175 rows), `docs/P6_audit.log`, and the code
paths cited throughout. The three falsifications in §2.2c are each checkable by anyone with
`results/p5_coarse.jsonl` and a text editor.

**Missing**, in ranked order of what it would buy:

| missing | what it blocks | recoverable how |
|---|---|---|
| the measurement series | autocorrelation shape, binning curve, equilibration, covariance, independent recomputation of every error bar | E1 — deterministic re-execution |
| per-chain means/errors | turning the chain-gap finding from inference into read | E1 — **already computed, then dropped by the serialiser** |
| `window`, `plateau`, `err_tau` | which flag branch fired, as a read rather than a bound | E1 — same |
| `C_eff`, `n_d` uncertainties | reading the crossover diagnostic with an error bar | a one-line serialiser change, frozen out of P6 |
| a chain check for `n_dn`, `order_up`, `order_dn` | the two observables flagged 25/25 have no chain test | `observables.py:371`'s name list |

The third, fourth and fifth rows are the ones worth dwelling on: these are quantities the code
**already computes and then discards at write time**. They are provenance gaps, not measurement
gaps, and none of them requires a single additional Monte Carlo sample.

### 3.3 Recommended targeted experiments

Three, detailed in `docs/P6_targeted_experiment_plan.md`:

* **E1 — recover the raw series at 5 points** (`x=1,y=6`; `x=1,y=3`; `x=0,y=1`; `x=0.5,y=6`;
  `x=0.25,y=6`), chosen by explicit criteria as worst case / anomaly / control / symmetry /
  mid-grid-strong-coupling. Reading discarded data, not new sampling. Closes U1, U3's input, and
  the whole of audit §7.
* **E2 — mixing versus sample count at `x=1, y=6`**, three arms: production (shared with E1), sample
  doubled, and `insert_remove` proposal weight ×3. Distinguishes "too few sweeps" from "bad mixing"
  within a single point, where the physics is held fixed. Decision rule accepts "intrinsic, no
  affordable fix" as a valid outcome.
* **E3 — equilibration at `x=1, y=6`**, `n_therm = 3000` versus 30000. The only equilibration test
  available.

Every acceptance criterion is stated **before** running, and every one is a statistical proposition
— reproducibility, `τ_int`, `N_eff`, chain agreement, equilibration. None reads a physical
transition.

### 3.4 Estimated computational cost

| experiment | runs | seconds |
|---|---|---|
| E1 | 5 points × 160 s | 800 |
| E2 | arm B (2×) + arm C (1×); arm A shared | 480 |
| E3 | arm D (2.4×); arm A shared | 390 |
| | **total** | **1670 s ≈ 28 min** single-worker, **≈ 15 min** on the two permitted workers |

Grounded in the accepted artifact: P5's shards took 2092 s / 13 points and 1908 s / 12 points =
160.9 and 159.0 s per point. Largest single run ≈ 6.5 min. For comparison, the scan being diagnosed
cost ≈ 67 minutes. No full rerun; no sweep increase used as a fix.

### 3.5 Is the project ready for P6-C?

**Yes — for E1 alone, as a gate.** E1 adds no samples, is bounded to 5 points, costs ≈ 13 minutes,
and has a binary falsifiable criterion (A1: the regenerated values must reproduce the stored ones),
which is exactly the determinism claim its cheapness depends on. **E2 and E3 should be authorized
together with it but held until A1 passes.**

Recommended sequence: **E1 → A1/A2/A3 → (if A1 passes) E2 → E3 → P6-C report.** If A1 fails, stop
and report BLOCKED with the determinism claim as the first identifiable blocker.

---

## 4. P6 acceptance criteria — assessed

| # | criterion | verdict | evidence |
|---|---|---|---|
| 1 | all 25 points receive a documented statistical assessment | **PASS** | `docs/P6_point_diagnostics.csv`, 175 rows; flag map audit §3.1 |
| 2 | dominant uncertainty sources identified, or explicitly classified as unresolved | **PASS** | ranked bottlenecks audit §3.2; unresolved named in §2.3 and §7 (equilibration, autocorrelation shape, covariance) |
| 3 | any new runs have reproducible configurations and provenance | **N/A — no new runs.** Requirement specified in advance: plan §5.3 | — |
| 4 | claimed improvements demonstrated quantitatively | **N/A — no improvements claimed.** §6 | — |
| 5 | physical conclusions restricted to observables with adequate evidence | **PASS** | P6-B advances **no** physical conclusion; §5 |
| 6 | the P5 baseline remains unchanged | **PASS** | `tools/p6_baseline_check.py`, 133/133 bit-identical, exit 0 (§1.4) |

### 4.1 The three P5-document errata P6 is forbidden to fix

Constraint 1 freezes the accepted P5 reports. The audit found three claims in
`docs/P5_stage_report.md` (§5.6 twice, §6.5) and `docs/AUTONOMOUS_PROGRESS.md` that the artifact
contradicts, and they are recorded **here and in the audit (§2)** rather than corrected in place:

1. the `error == max(err_τ, err_bin)` justification — falsified by 13 pairs;
2. the `χ² = 15.28` attributed to `n_up` — it is `chi_loc`'s;
3. `τ_int(χ_loc)` "peaks far below 90" — the peak is 186.6.

**None of the three changes a single physical result of P5.** All three concern the *description* of
the statistics. They should be corrected in a future authorized pass over the P5 documents — not by
P6, and not silently.

---

## 5. What P6-B does not claim

Recorded because acceptance criterion 5 turns on it:

* **No physical conclusion is advanced or revised.** P6-B is a statistics audit. P5's physics — the
  crossover reading, the `n_d = 1` identity, the HF comparison — is untouched, and P6-D is where any
  of it would be revisited.
* **No transition is claimed from statistical uncertainty**, per P6 constraint 6 and `AGENTS.md`.
* **No corrected error bar is proposed.** The audit says the P5 documents misdescribe where the
  stored `error` comes from; it does not say the stored errors are wrong.
* **The chain-gap finding is flagged as an inference**, with the experiment that would falsify it
  named (E1/A2).
* **No number was invented for a quantity the artifact cannot supply.** Seven diagnostics are listed
  as unavailable with reasons, not estimated.

---

## 6. Deliverables and provenance

| file | what it is | sha256 (first 16) |
|---|---|---|
| `tools/p6_baseline_check.py` | the constraint-1 verifier | `d8a3de5db92fa37b` |
| `tools/p6_audit.py` | the audit tool | `5e1750ce057f0525` |
| `docs/P6_statistical_audit.md` | the P6-B audit | `f49edad2061e287a` |
| `docs/P6_point_diagnostics.csv` | 175 rows, one per `(point, observable)` | `be5179aeb659999d` |
| `docs/P6_targeted_experiment_plan.md` | the P6-C plan, not executed | `d66540efe1b9e376` |
| `docs/P6_audit.log` | `tools/p6_audit.py` stdout | `2b6577a2c701ba9b` |
| `docs/_p6_tables.md` | generated tables, folded into the audit §3 | `0a9ebc217ac054d9` |
| `checkpoints/P6_baseline/p5_baseline_sha256.txt` | the baseline — the P6 "commit" | `4c19e4afcf3d182f` |
| `checkpoints/P6_baseline/MANIFEST.md` | the P6-A manifest | `0dcd281aeffc1049` |

`docs/_p6_tables.md` is a generated intermediate — the markdown tables in the audit's §3 rendered
directly from `results/p5_coarse.jsonl`, so that no figure in the report was transcribed by hand.
It is kept rather than deleted so that the audit's tables can be regenerated and diffed; it is not
itself a deliverable.

`docs/P6_stage_report.md` is the one P6 file with no hash in this table: a document cannot contain
its own digest. It is the only P6 file not covered here.

**Not produced, deliberately:** `docs/P6_physics_interpretation.md` (P6-D, not authorized).

**Reproduce the whole stage with three commands:**

```
python tools/p6_baseline_check.py               # 133/133 intact, exit 0
python tools/p6_audit.py                        # the audit, on stdout
python tools/p6_audit.py --csv docs/P6_point_diagnostics.csv
```

---

## 7. Decision and request

**P6-A: COMPLETE and verified.** **P6-B: COMPLETE.** All 175 `(point, observable)` pairs assessed;
the dominant uncertainty sources ranked; seven diagnostics explicitly classified as unavailable
rather than estimated; the P5 baseline bit-identical (133/133); no physical conclusion advanced.

**P6-C: NOT STARTED, authorization requested for E1 alone as a gate**, with E2 and E3 held until
E1's criterion A1 passes. Estimated cost ≈ 28 minutes single-worker, ≈ 15 minutes on two workers.

**P6-D: NOT STARTED, not authorized.**
