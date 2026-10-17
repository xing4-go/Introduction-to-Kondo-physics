# P6-C — targeted experiment plan

**Status: PROPOSED. Not authorized, not started.** P6-B's instruction was *"Do not launch P6-C
automatically"*, and nothing in this document has been run. It is written now, before any execution,
because P6-C requires the acceptance criteria to be *"specified before running"* — a criterion
chosen after seeing the result is not a criterion.

Every experiment below is justified by a specific open finding in `docs/P6_statistical_audit.md`,
is bounded to a named set of points, and carries a decision rule including what it means to fail.

---

## 0. Constraints this plan respects

| constraint | how |
|---|---|
| no full 25-point production rerun | the largest set here is **5 points** (E1), 20 % of the scan |
| no sweep increase before the diagnosis completes | the diagnosis (P6-B) is complete; E2's sweep-doubling arm is the diagnosis's own test, not a fix |
| preserve raw measurement provenance | E1 exists *because* the raw series was never written; its first deliverable is to write and hash it |
| never convert statistical uncertainty into a claimed transition | §5 — no experiment below outputs a physical conclusion |
| do not claim a Kondo resonance or crossover scale without evidence | out of scope here; that is P6-D |
| ≤ 2 CPU-intensive workers, ≤ 4 GB/process, no uncontrolled parallelism | every arm is a single-process run, sharded 2-way at most |
| ≤ 20 min per MC benchmark | largest single run ≈ 6.5 min (§4) |

**Not to be done under any circumstance:** raising `n_meas` in order to make a flagged number
smaller. That would be fitting the criterion to the result. E2 doubles the sample at **one** point,
as a *test* of whether sample count is the limiter, and its decision rule accepts "no" as an answer.

---

## 1. The three open findings these experiments exist to close

| # | finding | audit § | unresolved because |
|---|---|---|---|
| **U1** | the stored `order_histogram` is chain 0 alone, and the implied chain-to-chain gap in `⟨k_σ⟩` reaches 98 % | §3.4 | the per-chain means are computed and then dropped by the serialiser; the gap is an *inference* |
| **U2** | `τ_int` spans 93→1664 for the order observables and tracks the acceptance collapse | §3.5 | cross-point evidence is confounded with the physics; needs a within-point causal test |
| **U3** | equilibration cannot be assessed at all; `n_therm = 3000` is unverified | §3.6 | no time ordering was stored |

Plus the provenance gaps of §7 of the audit (window, plateau, `err_tau`, the autocorrelation
function, `cov(n_up, n_dn)`), which **E1 closes as a by-product** — they are all recoverable from a
series that the code already generates and only fails to write.

---

## 2. E1 — recover the raw series (5 points)

### 2.1 What it is, and what it is not

Not a new experiment. `Chain` retains the full per-measurement arrays in memory
(`src/sampler.py:144-254`); `phase_scan` simply never writes them. The sampler was proven bitwise
deterministic in P5-R2 (4637 scalars reproduced exactly across a re-run). So re-executing
`Sampler.run()` with the **identical seed and configuration** regenerates the identical series, and
E1 is *reading data that was generated and discarded*.

That property is what makes E1 legitimate under constraint 4 and makes it cheap. It is also what
makes it falsifiable: if the regenerated values do not match the stored ones, the determinism claim
is wrong, and **everything downstream of it stops** (§2.4, A1).

### 2.2 Point selection — explicit criteria

Five points, chosen to span the axes the audit identified, not to be representative:

| point | criterion it satisfies | why it is in the set |
|---|---|---|
| `x=1, y=6` | worst case | `τ_int(order_dn)=1664`, `N_eff=9.6`, `insert_remove` acceptance 0.003, largest implied chain gap (98 %) |
| `x=1, y=3` | the anomaly | the only point where three observables' chains disagree simultaneously (χ²=15.28, 7.67, 7.02); 7/7 flagged |
| `x=0, y=1` | the control | best mixing (`insert_remove` 0.069), smallest `τ_int`; the well-behaved end |
| `x=0.5, y=6` | symmetry | particle–hole symmetric with `pair_complement` acceptance exactly 1.000; worst order `τ_int` in its column (21.3 % implied gap) |
| `x=0.25, y=6` | mid-`x` strong coupling | a 20.4 % implied gap at strong coupling but away from both edges |

Together: the worst corner, the anomaly, the control, a symmetry-protected point, and a mid-grid
strong-coupling point — 4 of the 5 at `y ≥ 3`, where every problem in the audit lives.

### 2.3 Deliverables

Per point, written to `results/p6_e1_<x>_<y>.npz` (series) and `results/p6_e1_<x>_<y>.json`
(summaries), with a SHA-256 of each recorded in `results/p6_e1_manifest.json`:

* the raw series for all seven channels — `l_up`, `l_dn`, `l_up_dn`, `l_single`, `k_up`, `k_dn`,
  `sign` — **per chain**, both chains;
* a recomputed `Estimate` carrying the fields `_estimate_dict` omits: **`window`**, **`plateau`**,
  **`err_tau`**;
* **per-chain means and errors** for all seven observables — making audit §3.4 a read instead of an
  inference;
* the autocorrelation function `ρ(t)` to `t = 5000`;
* the full binning curve `σ_b(b)` for `b ∈ {1,2,4,…,512}`;
* `cov(n_up, n_dn)` and the correlation coefficient, from the raw series;
* a thermalisation profile: the running mean in 10 blocks, which is E3's input.

### 2.4 Acceptance criteria — fixed now

* **A1** — the recomputed values of all seven observables reproduce the stored
  `results/p5_coarse.jsonl` values to within `1e-12` relative at all five points. **This is the gate
  for the entire plan.** It tests the determinism claim that E1's cheapness rests on.
* **A2** — for each of the 10 `(point, spin)` pairs, `mean(pooled) − mean(chain 0)` equals the
  `V − h` that audit §3.4 inferred, and `mean(chain 1) − mean(chain 0)` equals the `2(V − h)` it
  predicted. This is an *independent* check of the inference (it does not reuse A1's machinery).
* **A3** — for every flagged pair with `τ_int ≤ 533.33`, the recovered `window` is below 3200 and
  the `err_tau`/`err_bin` disagreement exceeds `AGREEMENT_TOL = 0.20`. This converts audit §1.2's
  *bound* into a *read*, and closes it.
* **A4** — the series is on disk and hashed, so no future audit of this scan is limited the way
  this one was.

### 2.5 Decision rule

| outcome | meaning | action |
|---|---|---|
| A1 passes, A2 passes | determinism and the chain-gap inference both hold | **U1 confirmed.** Proceed to E2, E3 |
| A1 passes, A2 fails | the determinism holds but the histogram inference was wrong | **withdraw audit §3.4** in a P6 erratum (never by editing P5), and proceed |
| A1 fails | the sampler is not reproducible at the P5 configuration | **BLOCKED.** Report as the first identifiable blocker; E2/E3 are not run. The P5-R2 determinism result would need re-examination before anything else |

---

## 3. E2 — mixing versus sample count, at `x = 1, y = 6` (one point, three arms)

### 3.1 The question

Audit §3.5 argues from cross-point evidence that the order observables' `τ_int` is limited by **the
move set**, not by the sample count: `τ_int(order_up)` spans 101→1280 across the grid and tracks
`insert_remove` acceptance (0.069→0.003) rather than any physical parameter alone. But a cross-point
comparison is confounded — `τ_int` could be rising with `y` for a reason that has nothing to do with
the moves. §3.5 says so itself and calls the conclusion a *diagnosis*.

E2 removes the confound by varying one thing at a time **within a single parameter point**, so the
physics is held exactly fixed.

### 3.2 The three arms

| arm | configuration | tests | cost |
|---|---|---|---|
| **A** | production, verbatim | nothing — it is E1's `x=1,y=6` run, shared | **0 s** (shared) |
| **B** | identical, but `n_meas` doubled (16000 → 32000 per chain) | **H1**: is the sample too short? | ≈ 320 s |
| **C** | identical sweeps to A, but the `insert_remove` proposal weight ×3, others scaled down to keep the total proposal count per sweep fixed | **H2**: is the move set the limiter? | ≈ 160 s |

Arm A being shared with E1 is the reason E2 costs 8 minutes rather than 13.

Arm C is a proposal distribution change only. The algorithm remains a valid CT-HYB sampler for the
same model — the moves are all ergodic and the acceptance rules are unchanged; what changes is how
often each is attempted. No reweighting of the estimator is needed because the sampler is not
importance-sampling over move types.

### 3.3 Acceptance criteria — fixed now

* **B1** — arm A reproduces the stored `x=1,y=6` values exactly. (Same gate as A1; stated separately
  because E2 is meaningless without it.)
* **B2 (H1 test)** — in arm B, `N_eff` for `order_up` and `order_dn` is **at least 1.7×** arm A's.
  *Expectation if H1 is true:* ≈ 2.0× (the error falls as `1/√N` at fixed `τ_int`).
  *Expectation if H2 is true:* well short of 2×, because a chain that has not mixed estimates a
  `τ_int` that *grows* with `N` — the classic signature of a sample shorter than its own correlation
  time.
* **B3 (H2 test)** — in arm C, `τ_int` for `order_up`/`order_dn` is **lower than arm A's by more
  than the recovered `tau_int_error`** (Wolff's estimator, available from E1). If the reduction is
  within error, reweighting does not help and the correlation is intrinsic to the model at that
  point.
* **B4 (invariant)** — the physical values (`⟨k_σ⟩`, `n_σ`, `D_occ`, `M_loc^2`, `chi_loc`) in arms
  B and C agree with arm A within the *combined* error bars. A change in the move set must not move
  the physics; if it does, that is a bug in the reweighting, and the arm is void.

### 3.4 Decision rule

| B2 (N_eff scales) | B3 (τ_int falls) | conclusion | recommendation |
|---|---|---|---|
| yes | no | **H1 — insufficient sampling** | more sweeps is a legitimate fix; cost it, do not run it without a new gate |
| no | yes | **H2 — poor mixing** | fix the move set, not the budget; the scan's flags are an algorithmic property |
| no | no | **intrinsic** | `τ_int` is a property of the model at `x=1,y=6`; **report as unresolved** and state plainly that no affordable run fixes it |
| — | — | B4 failed | **BLOCKED**; escalate, do not interpret |

The third row is a real possible outcome and is an acceptable P6-C result. It would mean the honest
statement about the strong-coupling corner is "the order observables are not measurable to the
precision this study needs, at this cost" — which is a finding, not a failure.

---

## 4. E3 — equilibration, at `x = 1, y = 6` (one point, two arms)

### 4.1 The question

Audit §3.6: equilibration cannot be assessed from the artifact at all. E1 supplies the running-mean
profile; E3 supplies the comparison that makes the profile interpretable.

### 4.2 Design

| arm | `n_therm` | cost |
|---|---|---|
| **A** | 3000 (production) | 0 s (shared with E1) |
| **D** | 30000 | ≈ 390 s (46000 vs 19000 sweeps ≈ 2.4×) |

### 4.3 Acceptance criteria — fixed now

* **D1** — arm D's values agree with arm A's within combined error bars for all seven observables.
* **D2** — the running-mean profile from E1 (note: E1's series is 3000-thermalised, so a *drift*
  would show as a trend across its 10 blocks) is flat within the block errors.
* **D3** — the first measurement block of arm D (i.e. sweeps 30000–32000, sampling a well-mixed
  region by construction) agrees with the pooled mean, confirming the region reached is the
  equilibrium one.

### 4.4 Decision rule

* D1–D3 all pass ⇒ `n_therm = 3000` is adequate; audit §3.6 resolved, with evidence.
* D2 fails (drift present in E1's series) ⇒ thermalisation is inadequate **and** the stored values
  are biased. This is the most serious possible outcome of P6-C: it would mean the scan's means, not
  just its errors, need revision. **Report immediately; run nothing else.**
* D1 fails but D2 passes ⇒ arm D's extra thermalisation changed the sample without a visible drift;
  report as inconclusive rather than choosing whichever arm is preferred.

---

## 5. Cost, and what these experiments do not establish

### 5.1 Cost model

Grounded in the accepted artifact, not estimated from scratch: P5's two shards took 2092 s for 13
points and 1908 s for 12 points, i.e. **160.9 and 159.0 s per point** — a mean of ≈ 160 s.

| experiment | runs | seconds |
|---|---|---|
| E1 | 5 points × 160 s | 800 |
| E2 | arm B (2×, 320 s) + arm C (1×, 160 s); arm A shared | 480 |
| E3 | arm D (2.4×, 390 s); arm A shared | 390 |
| | **total** | **1670 s ≈ 28 min** |

On the two permitted workers: **≈ 15 minutes wall**, largest single run ≈ 6.5 min. Inside every
envelope in §0 with room. For comparison, the P5 scan this is diagnosing cost ≈ 67 minutes.

### 5.2 What these experiments deliberately do not do

* **They do not touch the other 20 points.** If E2 shows more sweeps is the fix, the cost of
  applying it to the full scan is computed and *proposed* — never launched.
* **They do not produce a physical conclusion.** Every acceptance criterion above is about a
  statistical property (reproducibility, `τ_int`, `N_eff`, chain agreement, equilibration). None
  reads a crossover, a Kondo scale or a transition. That is P6-D's job, and P6-D must work from
  observables that have passed here.
* **They do not modify `src/`.** The measurement, serialisation and hashing all live in
  `tools/p6_e1_run.py` (to be written), which imports the frozen solver. `observables.py`'s missing
  `window`/`plateau` fields and `phase_scan.py`'s dropped per-chain means are **not** fixed in P6 —
  constraint 1 freezes the accepted source, and the audit's job was to find the defects, not to
  quietly repair the thing it is auditing. They are recorded in `docs/P6_statistical_audit.md` §5
  and §7 as recommendations for a future authorised change.

### 5.3 Provenance requirements for any run authorized under this plan

Every arm must record, in its output header: the `config/p5_coarse.json` point key; the seed(s)
verbatim from the P5 config; `n_therm`, `n_meas`, `n_τ`, `β`, `x`, `y`, `U`, `ε_d`; the proposal
weights if non-default (arm C); the SHA-256 of the source tree at run time
(`tools/p6_baseline_check.py`); and the wall time. A run whose configuration cannot be reconstructed
from its own output does not count as evidence for P6 acceptance criterion 3.

---

## 6. Recommended authorization

**E1 alone, first, as a gate.** Its A1 criterion is binary and cheap to check, and if it fails
nothing else in this plan is worth running. Authorize E2 and E3 *together with* E1 but hold them
until A1 passes — they are conditioned on E1's arm A, so they cannot start before it finishes in any
case.

Sequence: **E1 → A1/A2/A3 → (if A1 passes) E2 → E3 → P6-C report.**

If A1 fails: stop, report BLOCKED with the first identifiable blocker (the determinism claim), and
do not run E2 or E3.
