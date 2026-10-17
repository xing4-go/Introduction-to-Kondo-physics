# P6-L1 — pre-registration: Tier-1 design, analysis plan and budget rule

**Status: written and hashed BEFORE any production chain of this stage was sampled.** This document
is the pre-registration the P6-L1 authorization requires ("**Resolve any ambiguity in the frozen
document before sampling**"). Its sha256 is pinned into every cell sidecar
(`anchors.design_document.sha256`), and `tools/p6l1_run.py` refuses to sample a cell when the file
on disk is not the pinned one.

Three artefacts precede it and are **timings/ED only**:

| artefact | what it contains | why it can be pre-registration and not data |
|---|---|---|
| `tools/p6l1_probe.py` → `results/p6l1_probe.json` | wall and CPU seconds only | records no observable, no histogram, no acceptance rate, no sign |
| `tools/p6l1_ed_oracle.py` → `docs/P6_L1_ed_oracle.json` | exact diagonalisation | deterministic; no Monte Carlo |
| `config/p6l1_tier1.json` | the exposure | parameters only |

No chain with the production exposure has been run. The **anchor cell** (section 8) is the first
thing this document authorises to sample.

---

## 1. Authority, and what this stage may not do

The governing text is the P6-L1 authorization. Operative constraints, carried verbatim into this
plan because they decide its shape:

* "Execute P6-L1 only." — no Tier-2, no S5′ certification, no P7, no other research stage. **Stop at
  the P6-L1 decision gate.**
* "Do not modify the frozen P6-K criteria." `docs/P6_K_production_criteria.md` is read-only here, and
  its sha256 is recorded in every sidecar and in the checkpoint manifest:
  `42ce41ae4bb24a5a966ec84bd8b5846b8b9e244f07b08eecca31ac1db411ecb9` (25 973 B).
* "Use the production-shaped Arm E sampler: M4 `split_merge` enabled. M1_REPEATS = 1. Physical
  Hamiltonian unchanged. Bath conventions unchanged. Do not substitute a different sampler without
  authorization."
* "Do not redefine thresholds, remove failing chains, or alter statistical rules after observing
  results."
* "Do not treat agreement with ED as sufficient proof of convergence."
* "Use at most two concurrent workers."
* "Do not exceed the Tier-1 computational budget recorded in P6-K. If the budget is insufficient,
  stop and report the unfinished work rather than silently reducing statistical requirements."
* "Avoid unnecessary repetition of previously validated tests."
* "Preserve all historical FAIL, PASS, and INCONCLUSIVE verdicts."

`AGENTS.md` binds as it does at every stage. Two of its rules are load-bearing enough for this plan
to name them: errors come from binning / `τ_int` / jackknife and never from treating correlated
measurements as independent; and a failed validation stops the stage.

## 2. The record this stage inherits and must verify

Hashes are taken at checkpoint time and listed in
`checkpoints/P6_L1_manifest/p6l1_artifacts_sha256_pre.txt` (pre-sampling) and in the end-of-stage
manifests. The accepted references used *by the analysis* are:

| reference | use here |
|---|---|
| `docs/P6_K_production_criteria.md` | the gates M1–M7, applied verbatim |
| `docs/P6_L1_ed_oracle.json` | the ED oracle at each Tier-1 point |
| `results/p6g_ladder_armD_ntau{32,64,128}.npz` | arm D reference at (1,6); anchor at 64 and 128 |
| `results/p6h_arm_e_ntau128.npz` | arm E reference at (1,6); anchor at 128 |
| `results/p6j_*.json` | the P6-J S5′ instrument (excursion as unit, chain as replicate) |
| `config/p5_coarse.json` | the accepted exposure, **not modified** |

Every historical verdict in `docs/` stands as written. Nothing in this stage rewrites one.

## 3. Ambiguities in the frozen text, and the resolutions adopted before sampling

The frozen document is not self-contained on nine points. Each is resolved here, before any chain is
sampled, so that no choice can be made with the results in view. A resolution that *contradicts* the
frozen text is labelled as such and the conflict is stated rather than smoothed over.

**A1 — Which three points are "the production point and the two extremes of the intended map"?**
The frozen text never names the map's extent. **Resolved:** the trio
`{(1,6), (0,6), (0,1)}` — the production point, its **exact particle–hole partner**, and the
weak-coupling extreme. Rationale and the rejected alternative in section 4.

**A2 — The rung ladder.** The authorization says "n_τ ∈ {64,96,128}"; the frozen M6 says
"`n_tau ∈ {32, 64, 128}`". **Resolved: the authorization governs** — `{64, 96, 128}`. M6(a) is
therefore evaluated on the two finest rungs **96 and 128**; the 64 vs 128 pair is *also* reported,
because it is the pair P6-G measured (`+4.76 %`, 2.19σ) and comparability with the accepted record is
worth the arithmetic. The conflict is a real one and is recorded in the stage report: the frozen
document's ladder is preserved in the table of what this stage did *not* run, and the fact that
`{64,96,128}` is the **more expensive** of the two ladders is priced in section 12.

**A3 — Chain count and seeds.** Frozen: `m = 12` chains per arm, independent seeds. The accepted
config has 2 seeds. **Resolved:** `config/p6l1_tier1.json` uses seeds `101…112` — 101 and 102 are the
accepted seeds and are kept **first** so that chain 0 and chain 1 are the anchor chains; 103–112 are
new independent chains. This is "more chains, not longer ones" (P6-J S5′): every chain is a fresh
sampler at the frozen exposure, never a continuation of another.

**A4 — Exposure.** The frozen exposure is rung-independent: `n_therm = 3000`, `n_meas = 16000`,
`measure_every = 1`, i.e. **19 000 sweeps per chain**, `n_meas` scaled by the arm's multiplier (both
arms: 1). The rung changes `n_tau` and nothing else.

**A5 — Arms.** Both. Arm E is the sampler under test (the production candidate: one M1 attempt per
spin per sweep plus M4 `split_merge`); arm D (`SplitMergeSampler`, M1_REPEATS = 3, M4 present) is the
**accepted reference**. Running both is what makes the comparison a measurement rather than an
assertion, and the anchor precondition already requires an arm D cell.

**A6 — Anchor precondition (below, section 8).** The stage may not analyse anything until chain 0 and
chain 1 of the anchor cells reproduce the accepted arrays **bitwise**.

**A7 — An additional exact check the frozen gates do not contain (L1-pH).** `M_loc²(x,y) =
M_loc²(1−x,y)` **exactly**, for every `y`, because the `n_bath = 4` flat-band bath is particle–hole
symmetric and `M_loc² = n_↑ + n_↓ − 2 D_occ` is invariant under `(n → 2−n, D → 1−n+D)`. The oracle
side is verified to `3.4e−14` at `y = 6` and `9.3e−15` at `y = 1`
(`docs/P6_L1_ed_oracle.json`). Applied at the sampler level, this is a **per-point** exact check
between two *independently sampled* points — the class of check that M1 has already demonstrated is
the only one that catches a per-point defect (P6-C/E1 violated spin symmetry at −5.64σ while every
arm-comparing and tail-comparing criterion passed). It is **reported separately and is not one of
M1–M7**; a failure does not re-define a gate, and a pass does not substitute for one.

**A8 — At which rung each gate is adjudicated.** M4(b) compares the sampler to an ED value for a
*static* observable, which carries no `h`; a deviation at a coarse rung is the known `O(h)` lattice
bias that M6 exists to measure. **Resolved:** M4(b)'s verdict is carried at the **finest rung
(128)**, and its z at 96 and 64 is reported as a diagnostic alongside M6(a). M1, M2, M5 and M7 are
sampler properties that do not involve the lattice, and are adjudicated **at every rung**. M3 is
adjudicated at every rung (its `Q` is scale-free in exposure). M6(a) on (96, 128), with (64, 128)
reported; M6(c) per rung.

**A9 — The budget rule (section 12).** The recorded Tier-1 budget does not survive re-pricing. A
**binary, pre-declared** rule decides what is run, and it is applied to a measurement taken in this
session rather than to the recorded projection.

**A10 — Verdict semantics.** "PASS" is available only for gates actually evaluated. A point that was
not sampled is reported **NOT EXECUTED**, never PASS and never FAIL.

## 4. The three Tier-1 points

| key | x | y | `ε_d` | `U` | `M_loc²` (ED) | `n_↑` (ED) | `D_occ` (ED) |
|---|---|---|---|---|---|---|---|
| `x1_y6` | 1.0 | 6.0 | −6 | 6 | 0.293631054458 | 0.844643216 | 0.697827689 |
| `x0_y6` | 0.0 | 6.0 | 0 | 6 | 0.293631054458 | 0.155356784 | 0.008541257 |
| `x0_y1` | 0.0 | 1.0 | 0 | 1 | 0.489977323703 | 0.293438421 | 0.048449759 |

`x1_y6` is the accepted production point: it carries the P6-G ladder, the P6-H arm E reference and
the P6-G/P6-H gate measurements, so it is the point against which every threshold in P6-K was
calibrated. `x0_y6` is its exact particle–hole partner and a **different regime**: the impurity is
nearly empty (`D_occ = 0.0085` against `0.698`), so a sampler whose `full`-sector move is defective
has a different exposure to it. `x0_y1` is the weak-coupling extreme, with the smallest `U` in the
intended map and the largest `M_loc²`.

**Rejected alternative:** `{(1,6), (1,1), (0,1)}` — the production point plus the two weak-coupling
partners. It also contains an exact particle–hole pair (`(0,1)`/`(1,1)`), so it is not wrong; it is
rejected because it places two of the three points in the same weak-coupling regime, leaves the
near-empty regime unvisited, and puts its p-h test at a coupling where no accepted artifact exists to
cross-check against. The trio adopted puts the p-h equality test at the **production coupling**,
where the accepted arm D and arm E references live.

**A consequence that is used below:** `M_loc²(0,6)` must equal `M_loc²(1,6)` exactly, so the two
`y = 6` points are not two independent measurements of the same physics; they are a **test** of the
sampler. They must agree within their own statistics, and their *pooled* error is not reduced by
averaging them (which would be treating a symmetry test as replication).

## 5. Ladder

Rungs `{64, 96, 128}`, `h = β/n_τ = 0.156250, 0.104167, 0.078125`. Justification for 96: it is the
authorization's own ladder; it is strictly between the two rungs P6-G measured and, at ≈0.95 of the
128 cost, buys a third point of the flatness test cheaply. The frozen `{32, 64, 128}` ladder is *not*
run; P6-G's 32-rung evidence at (1,6) (`+15.69 %`, 6.1σ) remains the record for that rung.

## 6. Chains, seeds and exposure

12 chains per arm per rung, seeds 101…112, `n_therm = 3000`, `n_meas = 16000`, `measure_every = 1`,
19 000 sweeps per chain, RNG `numpy.random.PCG64(SeedSequence(seed).spawn(n))` with per-move
substreams (`m1_up`, `m1_dn`, `m2_up`, `m2_dn`, `m4_up`, `m4_dn`, `sweep`, `accept`) — **legacy
`RandomState` and `numpy.random.seed` are refused by construction**, as `AGENTS.md` requires.

**Cells:** 3 points × 3 rungs × 2 arms = **18 cells, 216 chains, 4 104 000 sweeps.** Per chain the raw
per-measurement channels `k_up, k_dn, l_up, l_dn, l_up_dn, l_single, sign,
occupation_up_zero, occupation_dn_zero` are written to `results/p6l1_<cell>_ch<NN>.npz` and `fsync`ed
**before** any diagnostic reads them (the P6-G lesson).

## 7. Arms

| arm | class | M1 attempts/spin/sweep | M4 | role |
|---|---|---|---|---|
| D | `tools/p6_e2f_updates.SplitMergeSampler` | 3 | `split_merge`, 1/spin/sweep | accepted reference |
| E | `tools/p6h_arm_e.ArmE` (subclass) | 1 | inherited | sampler under test |

M7's class/move-table consistency check is applied to *both*: an arm D cell must record
`insert_remove` attempts = 3 × (n_meas − 1) per spin and `split_merge` attempts = n_meas − 1 per
spin; an arm E cell must record 1 × (n_meas − 1) and n_meas − 1 respectively. The counter tuple is
`(attempted, proposed, accepted)` and a **void** proposal is counted in `attempted` but not in
`proposed`; both denominators are recorded.

## 8. Anchor precondition (no analysis before it passes)

`results/p6g_ladder_armD_ntau{64,128}.npz` and `results/p6h_arm_e_ntau128.npz` each hold 2 chains ×
7 channels (`k_up, k_dn, l_up, l_dn, l_up_dn, l_single, sign`). The precondition is that this
session's `tools/p6l1_run.py`, at the frozen construction, reproduces **every one of those arrays
bitwise** for chains 0 and 1 of `x1_y6_ntau64_D`, `x1_y6_ntau128_D` and `x1_y6_ntau128_E`.

The comparison set is the **accepted file's channel list**, not this tool's longer list: the two
`occupation_*_zero` channels are additional evidence, not a discrepancy, and failing the anchor for
recording more than the accepted run would test the recorder rather than the sampler.

`--verify-anchor` reports per channel, per chain: count of differing entries, max absolute
difference, max relative difference. A single differing entry is a **STOP** under `AGENTS.md`: the
tooling would not be the accepted tooling, and no result from it could be attributed.

The anchor cells double as the stage's **cost instrument** (section 12): chain 0 of
`x1_y6_ntau128_D` is a full 19 000-sweep production chain, timed inside `run_cell`, so its rate is
the definitive in-session measurement of the frozen workload.

## 9. L1-pH — the exact cross-point check (reported separately from M1–M7)

For each arm and each rung, `M_loc²(x1_y6)` and `M_loc²(x0_y6)` are two independently sampled
estimates of the same exact number. Reported: the difference, the z under the pooled error, and the
pull with covariance ignored. This is a **diagnostic with a STOP condition for the analysis, not a
gate that can be re-defined**: if it fails, the failure is reported as a per-point sampler defect
candidate — the P6-C/E1 failure mode — and it blocks any cross-point statement this stage might
otherwise make. It is never used to replace M1–M7, and M1–M7 are never used to explain it away.

## 10. Gate operationalisation

Applied **verbatim** from `docs/P6_K_production_criteria.md` §2, with the per-rung convention of A8.

| gate | evaluated on | adjudicated at |
|---|---|---|
| M1 | per chain and pooled: `|n_↑ − n_↓| ≤ 3σ`, `σ = hypot(σ_↑, σ_↓)`; likewise `|⟨k_↑⟩ − ⟨k_↓⟩| ≤ 3σ` | every rung |
| M2 | `statistics.estimate` status `OK` (W ≤ N/10; binning vs `τ_int` within 20 %) on **every** chain for `M_loc²`, `n_up`, `n_dn`, `D_occ`; a failure is reported `INSUFFICIENT` | every rung |
| M3 | `Q = Σ(x_i − x̄_w)²/σ_i²` on `M_loc²`, `m = 12`, `p = P(χ²₁₁ > Q) > 0.01`; companion `R = s.d./√m ÷ pooled τ_int error`, `R > 2` flagged | every rung |
| M4 | (a) `l_single = l_up + l_dn − 2 l_up_dn` residual ≤ 1e−12 on every measurement; (b) `|M_loc² − M_loc²_ED| ≤ 3σ`; (c) shared systematics stated | (a),(c): every rung; **(b): rung 128** (z reported at 96, 64) |
| M5 | (a) `mixed` ≥ 95 % per spin per chain; (b) ≥ 5 excursions behind any `k = 0` claim; (c) per-spin `k = 0` counts per chain; (d) joint `k = 0` diagnostic only, never a gate | every rung |
| M6 | (a) 96 vs 128 within 2σ (64 vs 128 also reported); (b) 128 vs ED within 3σ; (c) order summary per rung | the ladder itself |
| M7 | class **and** per-move attempt/propose/accept table, mutually consistent; seeds; source digest; `beta`, `n_tau`, `h`, `n_bath`, bath construction; exposure; checkpoint hash — in the point's own artifact; producing tool re-runnable | every cell |

**M4(c) shared systematics, stated once and carried into every point's record:** the `n_bath = 4`
truncation contributes **+0.452 %** to a `U = 0` occupation and is shared by sampler and oracle; the
continuum-in-τ limit is shared; the ED oracle is *not* an independent bath and is *not* a statement
about the lattice measure. M4(b) is thus a check on the sampler's distribution at fixed bath and
lattice, not a proof of convergence — and the stage does not treat ED agreement as sufficiency.

**Optional diagnostics** O1 (N_eff per cost, flag > 10×), O2 (order histogram, mean/max order, tail
shares at `k_tot ≥ 12/14/16` **with the unit named**), O3 (unit of analysis stated; chain-level and
measurement-level p-values side by side).

**Unit of analysis (O3, and the P6-J S5′ lesson):** the **replicate is the chain**, the **unit is the
excursion** where a `k = 0` claim is made, and a measurement is never a replicate. Every p-value
reported is labelled with its unit; a measurement-level p-value is reported only as a diagnostic and
never as evidence.

## 11. Analysis plan

1. Load the 216 chains from the 18 cells; recompute nothing from summaries.
2. `M_loc² = l_single/β` directly, **and** `n_↑ + n_↓ − 2 D_occ` by covariance-aware propagation; the
   identity residual is recorded per point (M4(a)/M6 of the accepted record).
3. Per-chain estimates with `src/statistics.estimate` (binning + `τ_int` + `n_eff`), then the gates.
4. Per-point, per-arm, per-rung tables; M3's `Q`/`p`/`R`; M5's sector statistics with excursion
   counts; M6's ladder table; M7 from the sidecars.
5. Arm D vs arm E at every (point, rung), with the covariance-aware pull.
6. L1-pH (section 9) reported in its own table, per arm and rung.
7. Cost: from `results/p6l1_run_ledger.json` (per-chain wall and CPU, fsynced per chain).

**Deliverables** (authorization §6): `docs/P6_L1_experiment_report.md`,
`docs/P6_L1_statistical_validation.md`, `docs/P6_L1_decision_report.md`, raw measurements and
configurations (`results/p6l1_*`), per-chain diagnostics (in the sidecars), provenance hashes and
checkpoint manifest (`checkpoints/P6_L1_manifest/`), baseline integrity verification.

**Decision gate** — the eight authorized questions answered individually, then one classification
`PASS / FAIL / BLOCKED / INCONCLUSIVE`. **STOP** there; Tier-2 and P7 are not launched.

## 12. Budget: the record, the re-price, the measurement, and the pre-declared rule

**What the record says.** `docs/P6_K_production_criteria.md` §5: `12 × 16000 × (0.83 + 0.95 + 1.00) ×
(0.00184 + 0.00812) s ≈ 88.6 min` per point, **≈ 4.4 h** (15 948 s) for three points, single-core,
from the P6-J rulers.

**Why it cannot be the basis for this stage.** Three of its inputs are not the authorized design's:

1. it uses **16 000** sweeps, omitting the 3 000 thermalisation sweeps the frozen exposure spends
   (19 000, a factor **1.1875**);
2. its rung weights `(0.83, 0.95, 1.00)` are P6-G's *measured* 64/32 rung cost ratios
   (1.260/1.528 = 0.825, 1.455/1.528 = 0.952), i.e. they are the **frozen `{32,64,128}`** ladder's
   weights. The authorized ladder `{64, 96, 128}` has no cheap rung in it (measured here at
   0.90–1.00 of the 128 cost);
3. the rulers are the P6-J era's: `0.00184` s (arm D) and `0.00812` s (arm E) per measurement. The
   accepted runs record arm D at 64/128 as 1.455/1.528 ms per sweep and arm E at 128 as 5.905 ms per
   sweep — i.e. **arm E 3.9× slower than arm D although arm E runs a strict subset of arm D's moves**
   (one M1 attempt instead of three, same M4). That ordering is impossible for the same machine, so
   the two numbers are not from a common era and neither can price this session. It is reported as a
   finding (`docs/P6_L1_experiment_report.md`), not used as a ruler.

Re-priced with the frozen rulers, the accepted rung structure and the true exposure, the
**authorized** design costs `3 × 12 × 19000 × 0.00996 s = 5.68 h` — **1.28× the recorded budget
before any measurement at all**. Priced with the frozen `{32,64,128}` ladder and the same rulers it is
3.31 h, which is how the record was reachable: the recorded figure describes a ladder and an exposure
this stage was not authorized to run.

**What was measured in this session.** `tools/p6l1_probe.py`, interleaved over 4 rounds, one
equilibrated sampler per `(arm, rung)` at (1,6), timings only:

| | D@64 | D@96 | D@128 | E@64 | E@96 | E@128 |
|---|---|---|---|---|---|---|
| min over rounds (ms/sweep) | 5.289 | 5.670 | 5.905 | 7.726 | 1.283 | 7.174 |
| median (ms/sweep) | 9.813 | 9.274 | 9.385 | 7.941 | 7.070 | 7.670 |

Projection for the authorized design (19 000 sweeps/chain, 12 chains/arm, 3 rungs, 3 points):
**6.28 h** single-core on the min basis, **9.72 h** on the median basis — **1.42×–2.19× the recorded
budget**, i.e. 3.14–4.86 h of wall time on the two authorized workers. The spread between the bases
is not noise to be averaged away: the min basis is contaminated *low*, because a block timed early in
a chain's life runs at a lower expansion order than the equilibrium one (E@96's 1.283 ms is a
×6.06 outlier against its own median, and it is a round-0 block). So the probe gives a **bracket**,
not a number.

**The definitive instrument, pre-declared.** Chain 0 of cell `x1_y6_ntau128_D` (seed 101, 19 000
sweeps, the frozen exposure, arm D) is timed inside `run_cell` and its rate `r` is recorded in the
cell sidecar and the ledger. It is the same code path, the same exposure and the same lattice as
every other chain in the design, and it also discharges the anchor precondition — so it is not
"unnecessary repetition" under authorization §5; it is the one chain the stage must run regardless.

**THE RULE (binary, pre-declared).** With `κ = r / 9.3853 ms` (the measured production rate divided
by the probe's D@128 **median**), the stage projection is `T = κ × 9.72 h`.

* **Branch A — `T ≤ 4.43 h`:** the scope is the **remaining 17 cells** of the authorized design.
* **Branch B — `T > 4.43 h`:** the recorded budget is insufficient for the authorized design. The
  scope is the **remaining 5 cells of the point `x1_y6`** — the production point, the one point that
  carries the ED oracle, the P6-G ladder, the P6-H arm E reference and every threshold P6-K
  calibrated. The points `x0_y6` and `x0_y1` are reported **NOT EXECUTED**, with the measured rate,
  the projection, and the priced options (raise the budget to `T`; or authorize the frozen
  `{32,64,128}` ladder, 3.31 h re-priced; or authorize a reduced point set) left to the user.

**The stop check, in both branches.** Before every cell, the cumulative single-core cost in
`results/p6l1_run_ledger.json` is compared with the recorded budget and the run stops if the budget
is already reached. Consequences, all pre-declared:

* the budget can be overshot by **at most one cell** (the one in flight when the check passes);
* in Branch B, if the budget binds *inside* the point `x1_y6`, the cells that fit are run and the
  remainder of that point is reported **NOT EXECUTED** like the other two points — this is the case
  `κ > 1.37`, where not even one point fits, and it is expected to be reported as such rather than
  discovered as a surprise;
* the cells are ordered by expected cost, descending, so that a truncated scope is a
  *cost-ordered prefix* of the design rather than an arbitrary subset.

Under **neither** branch is any statistical requirement reduced: `m = 12`, the full rung set, all
gates and both arms hold in every cell that is run. What the rule may reduce is **scope**, and the
reduction is declared here, before the measurement exists, together with exactly which point it
would drop and why that one is last. A stage whose scope was reduced is classified **BLOCKED** for
the unexecuted points — not PASS, not FAIL — and every gate result for the cells that did run is
reported on its own terms.

**Unit of the comparison.** The record's 4.43 h is a single-core figure; the stage is run on two
workers. The per-chain wall and CPU seconds are both recorded, and the budget check uses the ledger's
cumulative **CPU** seconds, which is the single-core unit. Wall and CPU are compared in the probe
(cpu/wall 0.897–0.964 over 24 timed blocks), so this workload is effectively single-threaded and the
two units agree to better than 10 %; both are reported rather than one being converted into the
other.

## 13. Ordering and the hash pin

1. `docs/P6_L1_design.md` written and hashed (this file).
2. `checkpoints/P6_L1_manifest/p6l1_artifacts_sha256_pre.txt` written: the pre-sampling manifest.
3. Anchor cell `x1_y6_ntau128_D` sampled; `--verify-anchor` run; the rate read; the branch decided
   **by the rule above and nothing else**.
4. The branch's cells sampled, in `assign()` order, at most two workers.
5. Analysis, deliverables, decision report, end-of-stage checkpoint (v1/v2 with the
   re-take-after-final-text discipline), then **STOP**.

The pin is `--design-sha <sha256 of this file>`, passed explicitly on every sampling invocation.
