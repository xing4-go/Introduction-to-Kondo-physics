# P6-H Task 4 — decision report

**Verdict: FAIL.** First failing criterion: **C2, sector accessibility**, mechanism
`chain0:A1_enters_full`.

The verdict is what `docs/P6_H_criteria.md` returns, applied as frozen and hashed before Arm E was
sampled (`5f8d274d…`). No threshold was moved after any result was seen, and this report does not
argue the verdict down. It does distinguish the parts of it that are statements about Arm E from the
parts that are statements about the criterion — because in this case the accepted Arm D reference
fails the same criterion, and fails a second one that Arm E passes.

---

## 1. The six conditions of Task 4

| # | condition | outcome | evidence |
|---|---|---|---|
| 1 | preserves the correct target distribution | **YES** | C1(a) source diff is `M1_REPEATS` alone; C1(b) D1 `3.4e−13`, D2 `2.7e−15`, conjugation 256/256 exact; `⟨sign⟩ = 1.0`, 0 negative weights, 64000 measurements |
| 2 | visits all relevant configuration sectors | **NOT ESTABLISHED** (C2 FAIL) | joint table `full/empty/single = 0`; per-spin table `P(full)` 0.7–1.4 %, entered 14–25 times, residence to 65 sweeps |
| 3 | statistically consistent independent-chain estimates | **YES** | C3 pass on all four observables, max pull 0.784, max χ² 0.077 |
| 4 | agrees with ED within the declared uncertainty | **YES** | C5: all four within 0.88σ; `M_loc^2` `z = +0.878` |
| 5 | achieves adequate effective sampling efficiency | **YES** | C7: `η_E/η_D = 1.1875`; C6 all eight `N_eff` above their floors |
| 6 | suitable as the default candidate for the 2D map | **NOT YET — see §4** | five of six conditions are met, but #2 is unresolved and it is the one that would silently bias a map |

**Arm E is not rejected on the physics.** It reproduces the target distribution, passes detailed
balance and reversibility, is spin-symmetric, agrees with ED better than the accepted reference does,
and is 19 % more efficient per scored proposal. It fails one criterion, and §2 and §3 show that the
same criterion fails the reference Arm D, which was accepted at its own gate.

---

## 2. The first failure mechanism

`C2` evaluates sector accessibility on the **joint** two-spin sector table, where a spin is `full`
only when `k = 0 ∧ l > 0` holds for **both spins in the same measurement**. On that table every
measurement of both arms is `mixed`, and `enter_full = enter_empty = both_k0 = 0` across all 64000
measurements. `A5` additionally fails on `dn` alone (Arm E `dn` occupied `[0, 11]` against Arm D's
`[0, 12]`).

**Is the mechanism a defect in Arm E, a genuine property of the point, or a definitional mismatch?**
Three pieces of evidence, in order of strength:

1. **The accepted Arm D reference fails A1 and A2 identically.** Both arms, all four chains,
   `enter_full = 0`. A criterion that fails the reference as well as the arm under test is
   measuring the point, not the sampler.
2. **It is a weight statement, not an unreachability statement.** The kernel verification measured
   **4032 valid M4 proposals from** the joint-full configuration, with M4's detailed balance
   D2-verified at `2.7e−15`. A state that can be left can be returned to, so the zero is a statement
   about the equilibrium weight of the joint-`k=0` region, not about whether the sampler can get
   there. Consistent with `P(full) ≈ 10⁻²` per spin: the joint event is `≈ 10⁻⁴`, a handful of
   counts, against the 2.36 that independence would predict.
3. **The per-spin table — the convention both published ladders use — is healthy for both arms.**
   `full` is entered 14–25 times per arm per spin (Arm D 31–37), residence up to 65 sweeps, and
   occupancy is conserved exactly (`enter_full = leave_full` in all eight records).

The `both_k0 = 0` structure is itself the most interesting physics-adjacent thing this stage found,
and it is *not* an Arm E artifact: the conditional means `E[k_dn | up k=0]` exceed
`E[k_dn | up k≠0]` in all four chains (5.067/4.490, 5.778/5.243 against 4.170/4.190, 4.367/4.348).
Joint `k=0` is *suppressed* relative to independence, in both arms. Nothing was changed to make this
go away.

**So the failure is a definitional mismatch between a joint-sector criterion and a point where the
joint sector is genuinely rare — not a broken sampler.** The honest consequence is still FAIL:
condition #2 of Task 4 is "visits all relevant configuration sectors", and on the criterion as frozen
that is not established.

### 2.1 What was *not* done about it

* No threshold was changed, and `docs/P6_H_criteria.md` is not edited — its hash is recorded in
  `results/p6h_arm_e.json`, so editing it now would be detectable and is the act the project's rule
  against post-hoc criteria changes forbids.
* No sweep count was increased. `AGENTS.md` forbids hiding a discrepancy that way, and `both_k0 = 0`
  is not a statistical shortfall that more sweeps would fix: with `≈ 10⁻⁴` weight per measurement,
  resolving it would take of order `10⁶` measurements, which is a different experiment, not more of
  this one.
* Arm D was not re-run. The reference is compatible (§1.1 of the comparison document) and re-running
  it would spend budget to re-measure what is already on disk.

---

## 3. Two findings that are not about Arm E

Both are reported because leaving them out would misrepresent the stage.

### 3.1 C3 fails the accepted Arm D reference while Arm E passes it

| | Arm E | Arm D (reference) |
|---|---|---|
| `M_loc^2` | Δ `−0.002591`, σ `0.009107`, pull `0.285` ✓ | Δ `−0.018625`, σ `0.008524`, pull **`2.185`**, χ² **`4.775`** ✗ |
| `D_occ` | Δ `+0.001956`, σ `0.009042`, pull `0.216` ✓ | Δ `+0.017945`, σ `0.008573`, pull **`2.093`**, χ² **`4.382`** ✗ |
| `n_dn` | pull `0.748` ✓ | pull `1.079` ✓ |
| `n_up` | pull `0.784` ✓ | pull `0.199` ✓ |

Arm E is the *more* internally consistent of the two arms by this test. This is not a reason to pass
Arm E; it is evidence that C3, as written, is a test whose statistic is dominated by two-chain scatter
at this `N_eff`, and that the accepted reference would not pass it either.

**The frozen justification for C3 is factually wrong**, and this is measured rather than asserted.
The criteria document claims the inverse-variance form "inflates the error by 60.7–67.9 %" relative
to the difference-series jackknife. On the actual two-chain comparison the inflation is **0.7 % to
8.1 %** (full table in `docs/P6_H_arm_e_comparison.md` §4.3). The 60.7–67.9 % figure is a
*within-chain three-channel* covariance effect from `tools/p6g_ladder.py`, not a between-chain one.
The criterion was still applied exactly as written. Recorded as an erratum against a frozen document,
not acted on.

### 3.2 C7 passes, and its secondary timing instrument had to be corrected

Primary metric — **session-independent by construction**, because it counts rather than times:
`η = N_eff(M_loc^2) / scored proposals`. Arm E `0.019939` (2527.16 / 126743) against Arm D
`0.016790` (3210.01 / 191181) → **ratio 1.1875**, PASS. The criteria-literal convention gives the
identical ratio, since the factor cancels.

Two corrections were required to the *secondary* wall-clock numbers, and both changed a conclusion:

1. **The session factor is 5.85×, and the tool had been reading the wrong field.** Arm D's
   `wall_seconds` was falling through to the ladder's `cumulative_wall_seconds = 115.0` (a running
   total over three rungs) instead of the `n_tau = 128` acquisition's `59.0`. Fixed in
   `tools/p6h_compare.py`. The corrected picture: a fresh-process production replay of one Arm D
   chain took `172.692 s` against P6-G's `29.5 s/chain`, giving **5.85×** — and, once the sweep
   denominator is made consistent, 5.85× on the ms/sweep route as well, so the two routes agree
   exactly. **The replay was run twice** (`172.732 s` and `172.692 s`, agreeing to 0.02 %, with a
   bit-identical configuration trajectory), so 5.85× is a replicated number and not a single-run
   estimate. Arm E's `129.89 s/chain` in the same session makes it **0.752×** Arm D.
2. **The short three-arm calibration is not a valid instrument, and the mean order proves it.**
   Its chains return up/dn mean-order ratios of **0.56, 2.70 and 1.66** in a spin-symmetric model,
   so they are unequilibrated; its two session factors, which must be equal, are **0.927×** and
   **1.935×**. At equilibrium the real arms give **1.0385** (Arm E) and **1.0494** (Arm D). Separately,
   `ms_per_sweep_wall` divided by `n_meas` while its reference divided by `n_therm + n_meas`,
   inflating every per-sweep figure by 1.25×. Both are fixed or documented in
   `tools/p6h_calibrate.py`; neither touches C7's verdict, which uses no timing.

---

## 4. Condition 6 — is Arm E the default candidate for the 2D map?

**Not on this evidence, and the reason is narrow.** Five of the six conditions are met and two of the
five are met *better* than the accepted reference met them. What blocks the map is that condition #2
is unresolved in a way that would be invisible in a finished map: a joint-sector criterion that both
arms fail tells us the criterion cannot discriminate, and it does not tell us that sector exploration
is adequate. Promoting Arm E on the strength of C1/C3/C4/C5/C6/C7 would be deciding the question the
criterion was written to decide, by the failure of the criterion rather than by its verdict.

There is also a scope reason. Condition 6 asks about the **2D map**, and this stage measured **one
point**, `(1, 6)`. `chi_loc` is the one observable that sits off the ED oracle on both arms
(Arm E `0.227703 ± 0.015912` vs ED `0.208693`, `z ≈ +1.19`; Arm D `0.224380 ± 0.014610`, `z ≈ +1.07`)
and P6-C/E2-F recorded it as an open h-gap question. Nothing here resolves it, and a 2D map of
`M_loc^2` would carry that unresolved `chi_loc` discrepancy into every cell.

---

## 5. The smallest discriminating experiment

The failure mechanism of §2 makes a sharp prediction, and it is cheap to test:

> If `both_k0 = 0` is a weight statement, then a chain **initialised inside the joint-full
> configuration** must leave it, and the distribution of the time it takes to leave is the
> equilibrium return-time distribution of that region — measurable directly, rather than waited for
> at `≈ 10⁻⁴` per measurement.

**Protocol.** One chain, Arm E, at the unchanged point `(1, 6)`, `beta = 10`, `n_tau = 128`; one
configuration initialised with both spins in `k = 0`, `l > 0`; **≈ 2000 sweeps**, recording the first
exit sweep and the subsequent re-entry times. Projected cost from Arm E's own measured production
rate, `129.89 s / 19000 sweeps = 6.84 ms/sweep`: **≈ 14 s, ≈ 27 s with a second seed** — inside the
900 s budget without renegotiation, and with no increase to the production sweep count.

**What it decides.** An exit within a few sweeps, with re-entries of the same order, confirms §2's
reading — the joint sector is reachable and merely rare, and C2's A1/A2 are the thing at fault. A
chain that stays in the joint-full configuration for thousands of sweeps would instead mean the joint
sector is a genuine near-trap and that Arm E's `both_k0 = 0` is a real ergodicity problem for the 2D
map — which would be a much more consequential finding than the verdict this stage returns, and would
then apply to Arm D equally.

**The bounded criteria repair, if the return-time run confirms §2.** Rewrite A1/A2 to evaluate
accessibility on the **per-spin** sectors — the convention `docs/P6_E2F_transition_analysis.md` and
the P6-G ladder already publish, and the table on which both arms are healthy and well resolved — or,
minimally, make A1/A2 *relative to the reference arm* as A3 already is. Either is a criteria change
on a frozen document and requires explicit authorization; it is **not** proposed here as something
this stage may do, and no criteria file was touched.

---

## 6. Budget and provenance

**Sampler wall-clock used: ≈ 628 s of the 900 s allowed.** Arm E 259.78 s (two chains, production
counts); Arm D production replay 172.73 s + 172.69 s (run twice, §3.2); short calibration ≈ 22.8 s
across two invocations. Maximum 2 concurrent workers, as permitted. No new physical parameter point,
no 2D scan, no Hamiltonian change, no sweep-count increase.

No historical artifact was modified. Task 1's verification (below) is mechanized evidence of that
rather than an assurance.

### 6.1 Task 1 — provenance, and what it does and does not establish

* **v1 manifest** (308 files, `checkpoints/P6_H_manifest/p6_artifacts_sha256.txt`) built before Arm
  E, verified *after* all sampling and analysis: **P5 baseline 133/133 bit-identical; P6 manifest
  308/308 bit-identical; VERDICT PROVENANCE INTACT**; exactly the 9 expected additions, 0 surprising
  ones, 0 frozen-directory violations.
* **v2 manifest** (`checkpoints/P6_H_manifest/p6_artifacts_sha256_v2.txt`) is the stage's final
  checkpoint, rebuilt after every artifact of Tasks 2–4 was written. Comparing it with v1 by hash:
  **every file common to both is bit-identical, and the differences are additions only** — mechanized
  evidence that Tasks 2–4 added files and modified none.
* **The v2 manifest's own SHA-256 is not written into this report, and cannot be.** This report is
  inside the manifest; recording the manifest's hash here would change this file, which would change
  the hash the manifest records for it, which would change the manifest — there is no fixed point.
  The hash is recomputable at any time (`Get-FileHash checkpoints/P6_H_manifest/*_v2.txt`), and the
  manifest's integrity is established by re-running the checker, which is the actual mechanism.
  Recording the *v1* hash above is fine precisely because v1 was built before this report existed.
* The self-test passes 6/6 including a clean-tree control, without which the other five would prove
  nothing.
* **The historical gap is not closed and is not claimed to be.** No contemporaneous hash exists for
  any P6-A…P6-G criteria document; their immutability during those stages is unprovable, not
  disproved. What this stage did is convert an unbounded gap into a *dated* one, from the manifest's
  generation timestamp forward. `docs/P6_H_provenance_report.md` states this in full.

### 6.2 Deliverables

| deliverable | status |
|---|---|
| `docs/P6_H_provenance_report.md` | written (Task 1) |
| `docs/P6_H_arm_e_protocol.md` | written before sampling (Task 2) |
| `docs/P6_H_arm_e_comparison.md` | written (Task 3) |
| `docs/P6_H_decision_report.md` | this document (Task 4) |
| new provenance manifest + verification utility | `checkpoints/P6_H_manifest/p6_artifacts_sha256_v2.txt`, `tools/p6h_provenance_check.py` |
| raw Arm E measurements and configuration | `results/p6h_arm_e_ntau128.npz`, `results/p6h_arm_e.json` |
| hashes and baseline verification | §6.1; hash table in the comparison document §7 |

---

## 7. Decision

**P6-H: FAIL** at criterion C2 (sector accessibility), first failure `chain0:A1_enters_full`.

The stage stops here, as authorized. It does not start P7, E3, a multi-point scan, or the final 2D
local-moment map, and it does not open the h-ladder that §4 notes is the open question behind
`chi_loc`. The one experiment proposed is the ≈ 14–27 s return-time run of §5, which is the smallest
test that separates the two readings of C2's failure, and which requires authorization because it
samples.
