# P6-C / E2-F — decision report

Scope: **E2-F only.** One parameter point, `(x, y) = (1, 6)`; one Hamiltonian; one bath. No scan, no
second point, no sweep increase, no change to any statistical acceptance criterion. Result under the
predeclared criteria: **INCONCLUSIVE on efficiency** (`docs/P6_E2F_criteria.md` §5), with the
mechanism axis confirmed at 7-8 sigma and every precondition P1-P5 passing. **The sampler is not
ready for statistically controlled 2-D parameter scans.**

Supporting documents: `docs/P6_E2F_transition_analysis.md` (Task 1),
`docs/P6_E2F_proposal_comparison.md` (Tasks 2 and 3), `docs/P6_E2F_instrumentation.md`,
`docs/P6_E2F_verification.md`, `docs/P6_E2F_criteria.md` (predeclared, unedited).

---

## 1. What causes the remaining slow sector transitions?

**Not a low acceptance rate — an absence of proposals, on the exit side of a nearly-absorbing
sector, compounded by a starved entry path.**

Task 1's warning ("do not assume the low acceptance rate alone identifies the bottleneck") was
well placed. Ranking arm C's moves by acceptance puts `shift` first at 0.248; the bottleneck is in
a move ranked last. The finding is structural and comes from exhaustive accounting rather than from
rates (`docs/P6_E2F_verification.md` §5, at production parameters `beta = 10`, `n_tau = 64`):

| state | move | valid steps | invalid mass |
|---|---|---|---|
| `k = 0 full` | `insert_remove` | **0 of 4032** | **1.0000** |
| `k = 0 full` | `shift` | **0** | **1.0000** |
| `k = 0 full` | complement | leave with `A = exp(-6(beta - l_other))` | `e^-32` on average |
| `k = 0 empty` | complement | enter `full` with `A = 1` **exactly** | free |

Two workhorse moves cannot propose at all from the fully occupied sector; `(1,1,1,1,1,1)` — both
spins full — is an **absorbing state** under M1 and M2 together. The only exit is the single-spin
complement, and its acceptance law is exponentially unfavourable: leaving costs `e^-32`, entering is
free because it is the complement of an `empty` spin. Entry is a coin flip that is almost never
declined; exit is a lottery that is almost never won.

The consequence is a trap, measurable directly. Arm A's `dn` spin sits in `full` for **22.6 %** of
its measurements, in runs reaching **1470** consecutive samples (median run 11.5 — the mean is
carried by a handful of sojourns). Its spin symmetry is violated at **8 sigma**: the sector is full
for one spin and not the other, so `n_up - n_dn = -0.193` against an exact zero. That is the slow
transition showing up as a physical error, and it is why arm A is unusable.

**Arm C's remaining bottleneck is the mirror image, and E2-F is what identified it.** Tripling the
insert/remove attempts speeds traversal of `k >= 1`, but entry into `full` requires the chain to
pass through `empty`, and a faster chain spends *less* time there. So arm C attacks the entry path
and leaves the `e^-32` exit law untouched — and the sector becomes **nearly unvisited rather than
well mixed**:

| | fraction `full` | entries | mean residence | max residence |
|---|---|---|---|---|
| arm A `dn` chain 1 | 0.2136 | 22 | 155.4 | **1470** |
| **arm C `dn` chain 1** | **0.0000** | **0** | — | — |
| arm C `up` chain 1 | 0.0481 | 4 | **192.5** | 391 |
| arm D, every chain and spin | 0.025-0.057 | 31-61 | 9.6-15.1 | 41-100 |

Arm C chain 1 never enters the sector **at all** in 16000 measurements. Its `up` chain 1 enters 4
times and is held for a mean of 192.5. Which chain gets trapped and which is starved is left to the
seed. This is the precise answer to E2's open question — "why does one chain still fail to cross the
`k_dn = 0` boundary?" — and it is not a mixing-rate answer: **one chain does not cross because its
sampler has no route in**, and the other arm's chain does not leave because it has no route out.

A diagnostic warning that follows, and matters more than the specific numbers: **arm C's two
independent chains agree with each other on all seven observables** (worst `|z| = 1.7`) while one of
them never visits the sector. Mutual chain agreement is evidence that the *estimate* is
reproducible, not that the *space* was explored; here it is agreement between two chains that are
both missing the same rare region.

## 2. Does the alternative proposal improve mixing?

**Yes, on every axis measured — structural, mechanistic, and efficiency.**

The alternative (arm D) is **M4 `split_merge`**, the exact complement conjugate of `insert_remove`:
it carves a gap out of the interior of a segment rather than inserting a segment into the interior
of a gap. Selected because it is the move that *proposes something from `full`* while staying a
reversible move on the existing configuration space, so the target measure is provably unchanged.
Derivation, forward/reverse proposal probabilities, and the detailed-balance argument are in
`docs/P6_E2F_proposal_comparison.md` §2.

1. **Structural.** M4's split branch is never void from `full` — `full` is a single segment covering
   the circle, so all **4032** lattice intervals are admissible, where `insert_remove` offers 0. The
   absorbing state disappears: M1 ∪ M2 has one, M1 ∪ M2 ∪ M3 ∪ M4 has **none**.
2. **Mechanistic** — Task 1's prediction, made falsifiable in advance and confirmed:

   | spin | `N_exit` C -> D | `z` (Poisson) | mean `full` residence C -> D |
   |---|---|---|---|
   | `up` | 10 -> **80** | **+7.38** | 86.7 -> **10.8** |
   | `dn` | 9 -> **96** | **+8.49** | 38.4 -> **13.7** |

   Both spins, 7-8 sigma, far beyond the 2 sigma required.
3. **Sector access.** No arm D chain is starved and none is held: 31-61 entries per chain per spin,
   maximum residence 41-100 against arm C's 176-391 and arm A's 1240-1470.
4. **Efficiency.** Point estimates `r = eta_D/eta_C` on the three predeclared highlighted
   observables: `order_up` **5.0**, `order_dn` **5.8**, `chi_loc` **4.3**; `tau_int` reduced by
   4.8-6.5x; `chi_loc`'s two independent chains agree at `z = 1.13`, corroborating the tighter
   error bar.
5. **Cost.** `t_D/t_C = 73.5/65.4 = 1.124`: **+12.4 % per sweep** for a 4.8-6.5x reduction in
   integrated autocorrelation time on the three highlighted observables.

## 3. Is the improvement statistically supported?

**Partly, and the predeclared rule says INCONCLUSIVE. That is the reported outcome and it is not
reinterpreted.**

Under `docs/P6_E2F_criteria.md` §5 — E2's thresholds reused verbatim — with P1-P5 all passing:

* IMPROVED requires at least 2 of 3 highlighted observables with the lower 2 sigma bound on `r`
  above 1.0. **Only `chi_loc` qualifies** (2 sigma interval `[2.564, 5.983]`), and it qualifies under
  **both** declared timing choices.
* NO IMPROVEMENT requires at least 2 of 3 upper 2 sigma bounds below 2.0. **None does.**
* Therefore: **INCONCLUSIVE**, identical under both timing choices, so it is not a timing artefact.

The reason is not arm D's noise; it is **arm C's**. `order_up` and `order_dn` have point estimates
near 5-6 but 2 sigma intervals `[-0.155, 10.149]` and `[+0.446, 11.101]`, because arm C's own
`tau_int` on the order parameters is ~500 with a **43-44 %** relative error. That large error is not
an independent fact about arm C — it is the trap of §1 seen from the statistics side, and it is why
a rule calibrated in E2, where both arms had comparable `tau`, transfers awkwardly. Recorded as an
observation about the criterion (`docs/P6_E2F_proposal_comparison.md` §9), not acted on: changing a
threshold after seeing the data is exactly what the authorization forbids.

So the honest split:

* **The size of the improvement is not certified.** A ~5x claim whose interval includes 0 at 2 sigma
  is not a 5x claim by this experiment's own predeclared standard.
* **The mechanism is certified**, at 7-8 sigma, on an axis that is independent of `tau_int` and was
  predicted before the run. A null result on `r` would have been informative; a confirmed mechanism
  with an unresolved `r` is the informative case that actually occurred.
* **The sector-access improvement is not a statistical claim at all.** "Chain 1 never enters the
  sector" versus "every chain enters 31-61 times" is a structural statement about the chains'
  trajectories.

## 4. Does the sampler preserve the correct physical distribution?

**Yes, as far as this experiment can establish, and the basis is the exact kernel verification — not
agreement with ED.** All five preconditions passed:

| | verdict |
|---|---|
| **P1** exact kernel verification | **PASS** — normalisation worst deviation `2.220e-16`; conjugation identity `M4(C) = K(M1(K(C)))` on every state with exhaustive-scan deviation `0.000e+00`; D1 and D2 column stochasticity, stationarity `pi P = pi`, and detailed balance all `<= 2.7e-15`; no absorbing state under M1 ∪ M4 |
| **P2** arm C reference is E2's | **PASS** — hashes match; baseline `133/133 bit-identical`; arm C re-run **bitwise identical on all 14 channels** |
| **P3** solver invariants | **PASS** — `⟨sign⟩ = 1.000000`, `n_negative_sign = 0`, both chains |
| **P4** M4 not vacuous | **PASS** — valid rate 0.5882, **4635 accepted** |
| **P5** distribution preserved | **PASS** — worst `|D - C|/sigma = 1.83` (conservative form) over all eight observables |

The strongest statement available is the kernel one: because M4 is `insert_remove` conjugated by an
involution that preserves the weight, the **stationary distribution cannot change** under a correct
implementation, and P1 verifies the implementation exactly rather than statistically. P5, chain
agreement (0 of 7 exceedances at 3 sigma, both arms) and the exact spin symmetry (`|z| <= 1.38`)
are consistency checks on that, not the argument.

**One thing this does not settle, and it must not be quietly dropped.** Arm D sits **+4.51 sigma**
from the ED oracle on `chi_loc` (C: +0.72), and +2.95 on `M_loc^2` (C: −0.22), −2.42 on `D_occ`
(C: +0.48). Read naively that says "M4 biases the local moment", and it is wrong to read it that
way:

1. **Both arms are above ED** — C by 12 %, D by 35 %. A one-sided offset shared by two samplers
   whose kernels both provably preserve the same target is the signature of the estimator's lattice
   gap, not of one arm's error.
2. **C and D agree with each other** on `chi_loc` to 1.19 sigma under the predeclared P5. There is
   no resolved distributional difference between them; treating a 1.2 sigma C-vs-D difference as a
   4.5 sigma D-vs-ED fact would be a category error.
3. **The `h`-gap on `chi_loc` is known to be real and to vanish with `h`.** P4-R2
   (`docs/P4R2_stage_report.md` §3.4) extrapolated this same chain's `chi_loc` to `h -> 0` against
   the oracle and got **+0.06 sigma** agreement (ED `0.5670284105` vs extrapolated
   `0.56814738 ± 1.9e-02`), with finite-`h` gaps shrinking with `h`. At our `h = beta/n_tau =
   0.15625` — nearly 16 %, a coarse lattice — a finite-`h` offset of this size on `chi_loc` is
   expected, not anomalous.

The three anomalous pulls are also one number, not three: the exact identity
`M_loc^2 = n_up + n_dn - 2 D_occ` holds in every arm's data, and they all say the same thing — arm
D's local moment is ~2-3 % larger than arm C's. **Whether arm D is closer to the true lattice value
or further from it is not resolvable from this run.** This is the sharpest open question E2-F
leaves, and it is exactly the trap the authorization warned about, in both directions: agreement
with ED is not proof of convergence, and neither is disagreement proof of bias, when a known `O(h)`
gap sits between them.

## 5. Is the improved sampler ready for statistically controlled 2-D parameter scans?

**No.** Four independent reasons, none of which is "the move does not work":

1. **The improvement is not statistically certified** (§3). A scan needs a sampler whose per-point
   efficiency is known, and this one's is bounded only by point estimates and one resolved
   observable.
2. **The `chi_loc` / ED question is open** (§4), and it is a *systematic* at the production `h`.
   Every point of a scan would carry it. A statistically controlled scan cannot proceed while an
   observable that is one of the three highlighted crossover diagnostics has an unbounded lattice
   gap.
3. **Only one point has been examined.** The mechanism is a statement about the `full` sector at the
   local-moment point `(1, 6)`. Whether the same trap exists, in the same proportion, anywhere else
   in the `(x, y)` plane is untested — and the earlier E1/E2 evidence is that the trap's severity is
   point-dependent.
4. **Arm D as run is not the production shape.** It carries `M1_REPEATS = 3` deliberately, so that
   the comparison isolates the added move. It costs +12.4 % per sweep for that redundancy. A
   production candidate would drop the redundant insert/remove attempts — a change to the accepted
   protocol, which needs its own predeclared criteria rather than being folded in silently.

What *is* established and carries forward: M4 is verified exactly, the absorbing state is gone, the
mechanism is confirmed at 7-8 sigma, and the distribution is preserved. The move is a keeper; the
*claim about it* is not yet certifiable.

## 6. If not, what is the next smallest experiment needed?

**An `h`-convergence ladder on the local-moment observables at the single production point.** This
is the smallest experiment that unblocks the decision, and it should be run before anything else.

* **What**: at `(x, y) = (1, 6)` with `beta = 10` fixed, run arms C and D at `n_tau in {32, 64,
  128}` (and one point beyond, `n_tau = 256`, if the ladder has not flattened), two chains each,
  the same `n_meas`; then extrapolate each observable to `h -> 0` and compare the *extrapolated*
  values against the ED oracle.
* **Why this one**:
  * It settles §4 — the only open physical question. If C's and D's extrapolations converge to the
    same value and to ED, the `+4.51 sigma` is confirmed as a lattice gap and the distribution
    question is closed. If they converge to *different* values, that is a real arm-dependent bias
    and it would block M4 outright, which is exactly what needs to be known.
  * It is a **prerequisite for any scan**, not a detour: without it no observable's `h`-gap is
    bounded, so no 2-D result could be interpreted quantitatively.
  * **No new code.** The `h`-ladder machinery is P4-R2's and is already validated; the point and the
    arms already exist.
  * **Minimal cost.** Roughly `2 arms x 4 lattices x 2 chains` chains of the existing length is a
    few minutes of the same order as E2-F's own budget — but it must be *separately authorized*,
    since E2-F's authorization is explicit that no further point and no uncontrolled sweep increase
    is permitted.
* **Complementary second step, only after the first**: a production-shaped arm E — M4 added to the
  *production* protocol (`M1_REPEATS = 1`, not 3) — with its own predeclared criteria and its own
  efficiency measurement. This is what would actually become the scan sampler, and it should not be
  built until the `h`-question is settled, because the ladder's verdict determines whether M4 is
  worth building into production at all.

The criterion for the scan to be considered unblocked: the `h -> 0` extrapolations of arms C and D
agree with each other and with the oracle on `n_sigma`, `D_occ`, `M_loc^2` and `chi_loc`, and arm
E's certified efficiency exceeds arm C's by a margin resolved at 2 sigma on at least two of the
three highlighted observables.

## 7. Reproducibility, provenance, and a recorded anomaly

**Raw data and artifacts** (sha256; full digests in the manifests):

| artifact | sha256 | notes |
|---|---|---|
| `results/p6_e2_armD_x1_y6.npz` | `c43c21a3...` | arm D raw series, 16000 x 2 chains |
| `results/p6_e2_armD_x1_y6.json` | `5788858c...` | patched payload; unpatched original `bc2fd315...` |
| `results/p6_e1_x1_y6.npz` | `3a19ce12...` | arm A (E1), unmodified |
| `results/p6_e2_armC_x1_y6.npz` | `b3e908dc...` | arm C (E2), unmodified |
| `results/p6_e2f_armD_manifest.json` | `939ee921...` | preconditions, timing, acceptance, both JSON hashes |
| `results/_p6_e2f_armD_run.log` | `a00710c9...` | the arm D run's verbatim stdout |
| `results/p6_e2f_comparison.json` | `53d578a7...` | Task 3, regenerable with **no sampling** |
| `results/p6_e2f_verify.json` | `dc143da1...` | exact kernel verification |
| `results/p6_e2f_instrument.json` | `e258f737...` | Task 1 instrumentation |
| `results/p6_e2f_transitions.json` | `e5a042e1...` | Task 1 transitions |
| `docs/P6_E2F_criteria.md` | `26f30032...` | predeclared; unedited since |

**Configuration**: `config/p5_coarse.json`, the production configuration, unmodified —
`beta = 10`, `n_tau = 64`, `U = 6`, `eps_d = -6`, `Gamma = 1`, `D = 10`, `n_bath = 4`,
`seeds = (101, 102)`, `n_therm = 3000`, `n_meas = 16000`, `measure_every = 1`,
`p_complement = 1.0`, `amplitude = 2.0`. Arm D adds one `split_merge` attempt per spin per sweep
with its own RNG substreams. Arm C was re-run and reproduced bitwise, so the reference is
reproducible from this tree, not merely stored.

**Preserved**: the 133-file P5 baseline (`133/133 bit-identical`), all E1/E2 results and raw data,
`docs/AUTONOMOUS_PROGRESS.md`, and `src/` (`source_digest` equals E2's). New code is confined to
`tools/p6_e2f_*.py` plus `tools/p6_e2f_finalize_arm_d.py`.

**Two anomalies, recorded rather than smoothed over.**

1. **The arm D run's bookkeeping step crashed after its sampling succeeded.** `one_arm` wrote and
   fsynced both artifacts, then step 4 rebuilt the JSON path from a name invented in the tool
   instead of the path `one_arm` had returned, and raised `FileNotFoundError`. The arrays on disk
   are that run's, unmodified; **no re-sampling was performed** (74 s would have reproduced
   byte-identical arrays from a deterministic seed). The bookkeeping was completed by
   `tools/p6_e2f_finalize_arm_d.py`, which calls the same `patch_provenance` and `build_manifest`
   functions the fixed fresh-run path calls, refuses to patch an already-patched artifact, and
   parses the P2(c) verdict from the run's own stdout with a strict anchored regex that fails loudly
   on any mismatch. The bug in `tools/p6_e2f_arm_d.py` is fixed. Both are recorded in the manifest
   under `completion_note` and in the tool's docstring erratum.
2. **The baseline check lists 4 added files as not matching its P6 prefix convention** —
   `results/_p6_e2f_armD_run.log`, `_p6_e2f_instrument.log`, `_p6_e2f_instrument2.log`,
   `_p6_e2f_instrument_legacy.json`. Its leading-underscore prefix rule reads them as unlabelled;
   they are E2-F logs, not results, and the verdict is `P5 baseline intact`. Left as they are
   because renaming the arm D run log would invalidate the path recorded in the manifest. Reported
   rather than renamed and not mentioned.

**Sampling budget**: `≈ 662 s` of the authorized `900 s` (`docs/P6_E2F_criteria.md` §6,
reconciled with the measured 53.52 s arm C re-run and 73.5 s arm D).

---

**Status: E2-F complete. Stopping at the decision gate as authorized. Awaiting authorization before
E3, P6-D, P7, any further parameter point, or any multi-point production scan.**
