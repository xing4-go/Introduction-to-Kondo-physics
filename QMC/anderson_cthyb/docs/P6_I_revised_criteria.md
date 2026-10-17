# P6-I section 5 — revised sector-accessibility criteria

**Status: FROZEN.** Written before any P6-I return-time data existed. The sampling experiment of
section 4 (`tools/p6i_return_time.py`) has not been run at the time of writing. No threshold,
tolerance, tier assignment or decision rule below may be changed after seeing that data.

This document *supplements* `docs/P6_H_criteria.md`; it does not edit it. C1–C7 remain as frozen.
**P6-H stays FAIL at C2.** Nothing here relabels it.

---

## 1. What was actually wrong with C2

C2's `full` is the **joint** condition — `k_up == 0 and l_up == β and k_dn == 0 and l_dn == β`
(`docs/P6_H_criteria.md`, sector table). A1 requires the chain to enter it at least once.

Section 3 measured what that demands. At `(x, y) = (1, 6)`, `eps_d = -U`, so the three occupied
`k = 0` configurations are exactly degenerate, and the weight of the joint-full configuration is

    w(full, full) = exp(-beta (2 eps_d + U)) = exp(-beta eps_d) = e^60 ,

a *single* configuration of the CT-HYB expansion. Dividing by the partition function
`Z = sum_C w(C)` through the measured `P(up full, k_up = 0)`:

    P(joint-full) = P(up full, k_up = 0) / Z_1(eps_d + U)

with `Z_1(eps_d + U) = Z_1(0) = e^{11.12979}` the converged continuum spinless partition function
(two independent routes; section 3). This gives

    P(joint-full) ~ 1.0e-7     ->     expected count in 32000 measurements = 0.0033 .

A1 therefore requires the observation of an event whose equilibrium expectation is **three orders
of magnitude below one**. It is not a mixing test at that sample size; it is a coin-flip on a
1-in-300000 event. Failing it says almost nothing about whether the kernel can reach the state.

The same defect applies to C2's `empty` (A2): `P(up empty, k_up=0) = Z_1(eps_d)/Z = 2.5e-6`,
expected count 0.08 in 32000. The P6-H archive contains 0 such configurations in ch0 and 3 in ch1.
A2 is equally uninformative.

**The two requirements A1 and A2 are therefore not testable at production sample size at this
parameter point, and the failure of A1 carries no information about accessibility.** That is the
whole of the diagnosis. It is not a claim that Arm E is healthy — that is what S1–S6 below decide.

---

## 2. Design rules, fixed in advance

Derived from P6-I section 5's six requirements, and applied mechanically below:

* **R1 — test at per-spin resolution.** The per-spin sector `k_sigma = 0` has probability ~7e-3
  (226 and 334 counts observed in 32000), so it is a genuinely measurable object. Requirements
  about *pairs* of spins are only meaningful if the pair rate is also measurable — it is not, and
  the pair structure is tested structurally instead.
* **R2 — separate structural accessibility from visit frequency.** "Can the kernel move there and
  away again" is a property of the proposal set and the acceptance ratio. It is decidable
  deterministically, by enumerating proposals from the configuration and evaluating the sampler's
  own `log_rho` ratio. "How often does equilibrium visit it" is a property of the weight. The two
  are different questions and get different tests.
* **R3 — no test may require an event with expected count < 5.** This is the pre-declared
  statistical tier boundary. Anything below it is moved to the structural tier (R2) or the
  return-time tier, and the censoring is reported rather than chased.
* **R4 — use return-time evidence where it is statistically meaningful.** A chain *initialised*
  inside a rare sector is not an equilibrium sample (section 4 says so explicitly) and no
  equilibrium observable may be estimated from it. Its exit and return **times** are, however,
  exactly the right instrument for "rare equilibrium state" vs "practical trap", and at this
  parameter point the escape law is available in closed form (§4.1).
* **R5 — no manufactured agreement.** Where an interval is used, its width comes from the
  pre-declared rule (§4.4), not from the data it is judging.
* **R6 — keep the invariants.** `⟨sign⟩ = 1` exactly (a departure means a bug, never physics),
  and independent-chain agreement are retained unchanged from C1 and C3.

---

## 3. The revised criterion: S1–S6

Evaluated on the Arm E production data at `n_tau = 128` (the same archive C2 was evaluated on),
plus the section-4 diagnostic run for S4.

### S1 — per-spin sector exploration (statistical tier)

For **each** chain and **each** spin `sigma`: the chain enters `k_sigma == 0` at least once.

* Observed basis: up 226, dn 334 in 32000, both chains. Pre-declared expected counts are far
  above the R3 threshold of 5 on both spins, so this is a legitimate presence test.
* **FAIL if** either spin shows zero `k_sigma == 0` measurements in either chain.

### S2 — per-spin full occupancy is reached (statistical tier)

For each chain and each spin: the chain enters the per-spin `full` state
(`k_sigma == 0 and l_sigma > 0`) at least once. This is the E2-F bottleneck state, per spin, and
it is where M4 was introduced to help.

* Observed basis: up 223, dn 334 in 32000, both chains.
* **FAIL if** either spin shows zero in either chain.

### S3 — joint-sector *structural* accessibility (structural tier, no visit required)

For the joint configurations whose equilibrium probability is below the R3 threshold — the
joint-full `(full, full)` and the whole `k_up == k_dn == 0` set — no observation is required.
Instead, each of the following must hold, evaluated deterministically:

1. **Non-empty forward proposal set.** Enumerating the proposals of M1 ∪ M2 ∪ M3 ∪ M4 *from* the
   configuration at this lattice and parallelism yields a non-zero number of valid proposals.
   (The P6-E2F defect was exactly a zero here: 0 of 4032.)
2. **Non-absorbing.** At least one of those proposals is accepted with probability 1 — i.e. the
   exact acceptance ratio `w(C')/w(C)` computed from the sampler's own `log_rho` is `>= 1`.
   At `eps_d = -U` this is automatic and checkable: the three occupied `k = 0` configurations are
   exactly degenerate, so the M3 'up' and M3 'dn' moves out of joint-full have ratio exactly 1.
3. **Positive return direction.** The reverse move into the configuration has a non-zero exact
   ratio, so the chain that leaves can come back. (Detailed balance with a symmetric proposal
   makes this the same statement as 2 evaluated in the other direction.)
4. **The measured joint rate does not exceed the exact equilibrium prediction.** The measured
   counts must satisfy `count <= poisson_upper(count, N, 0.95)`-style consistency with the
   section-3 prediction, i.e. the *absence* must be explainable by the weight.
* **FAIL if** any of 1–4 fails. A non-empty proposal set that is rejected with probability 1
  everywhere is a trap and fails; a zero proposal set is a trap and fails.

### S4 — return-time evidence (from section 4's diagnostic)

Two statements, both pre-declared:

1. **Exit.** A chain initialised at joint-full must leave it. The escape law is available in
   closed form at this point (§4.1) and predicts an exit within a handful of sweeps.
2. **Return.** A chain initialised at a degenerate partner of joint-full must reach joint-full
   again, and the first-hit times must be reported with their censoring.

* **FAIL if** the part-A chain does not exit within the pre-declared 2000-sweep window, **or**
   `max_residence_joint_full` equals the whole window (a trap), **or** fewer than half of the
   part-C chains reach joint-full within their 50 sweeping steps while the part-C censoring is
   accompanied by a below-bound hit rate (§4.3).

### S5 — order coverage (relative, unchanged from C2's A5)

For each spin, the occupied range of the order histogram must not be narrower than the accepted
Arm D reference's on the same spin. Retained verbatim from C2.A5; it was never the failing part.

### S6 — invariants and independent-chain agreement (unchanged from C1 and C3)

`⟨sign⟩ = 1` to round-off; the two chains agree on the physical observables as C3 measures, using
the covariance-carrying form (C3's inverse-variance form is retained for comparability but is not
the deciding statistic — see `docs/P6_H_criteria.md` C3 and the P6-H erratum).

**Decision rule: PASS iff S1 ∧ S2 ∧ S3 ∧ S4 ∧ S5 ∧ S6.**

---

## 4. Pre-declared numbers

### 4.1 The exact escape law from joint-full (Arm E, this point)

This is derived from the update set, not fitted:

| move | behaviour at `(full, full)` |
|---|---|
| M1 `InsertRemoveMove` | no proposal: `_insert_proposals` returns `[]` when `sector.is_full` (`src/updates.py`), and there are no segments to remove |
| M2 `ShiftMove` | no segments to shift |
| M3 `ComplementMove` | attempted with probability `p_complement = 1.0`; the variant is drawn uniformly from `("up", "dn", "both")` (`src/sampler.py:63`), so each has proposal probability 1/3 |
| M4 `SplitMergeMove` | no segments to split, fewer than two to merge |
| M1×1 then M2 per spin | inert, same reason |

Whole-sweep outcome:

* variant `up` -> `(empty, full)`, ratio `w'/w = 1` -> **accepted**
* variant `dn` -> `(full, empty)`, ratio `1` -> **accepted**
* variant `both` -> `(empty, empty)`, ratio `w(empty,empty)/w(full,full) = e^{-60}` -> rejected

The state is unchanged by every non-exiting path, so the exit time is **exactly geometric**:

    P(exit on sweep 1) = 2/3,  P(exit > n) = (1/3)^n,  mean exit time = 1.5 sweeps.

`P(exit > 5) = 4.1e-3`. This is sharp and falsifiable: part B's 64 chains give a direct test of
the whole distribution, not just its mean.

### 4.2 The exact escape law into joint-full from `(empty, full)`

M3 variant `up` gives `(full, full)` with ratio `w(full,full)/w(empty,full) = 1` -> accepted with
probability 1, proposal probability 1/3. Unlike §4.1 the state is *not* frozen on the non-hitting
paths — the `up` spin can acquire a segment from M1 — so the geometric law with `p = 1/3` is an
idealised **lower bound** on the first-hit time, not an exact prediction. Part C is therefore read
qualitatively (§4.3), and the deviation direction is pre-declared: hits should be *slower* than
`Geometric(1/3)`, never faster in a systematic way.

### 4.3 Pre-declared reading of section 4

* **Part A** (1 chain, seed 101, 2000 sweeps, initialised at joint-full): first exit, any return,
  residence runs. A return inside the window is reported; a censored return is reported as
  censoring and **not** chased — section 4 forbids lengthening the run after seeing the result.
* **Part B** (64 chains × 50 sweeps from joint-full): the empirical exit-time distribution is
  compared with `Geometric(2/3)` by a chi-square on the counts at exit times 1..4 and a pooled
  tail. Pre-declared tolerance: the mean exit time must lie in `[1.2, 2.0]` (geometric value 1.5,
  generous on both sides for the 50-sweep truncation).
* **Part C** (64 chains × 50 sweeps from `(empty, full)`): report `n_observed/64`, the median and
  the histogram of first-hit sweeps. Pre-declared reading: **structural accessibility is
  established if at least 25 % of chains reach joint-full inside 50 sweeps**; if fewer do while
  the censoring is complete, the sector is classified **BLOCKED** rather than passed.

### 4.4 The only interval used

Nothing in S1–S6 is judged against a binomial interval built from the arm's own scatter, because
that scatter is large and correlated at this parameter point (the two P6-H chains differ by a
factor 4 on `P(up k=0)`: 45 vs 181). S1 and S2 are **presence** tests; S3 is deterministic; S4's
interval is the pre-declared `[1.2, 2.0]` of §4.3; S5 is relative to a fixed reference. This
removes the free parameter that a rate test would have introduced.

---

## 5. What this revision does not do

* It does **not** change C1–C7, and it does **not** change P6-H's verdict. P6-H remains FAIL at C2.
* It does **not** claim that the absence of joint-full in production was a defect. Section 3 shows
  the absence has probability ~0.997 under the exact weight. It equally does not claim the
  opposite before S3 and S4 are evaluated.
* It does **not** estimate any equilibrium observable from a chain initialised in a rare sector.
* It does **not** raise any sweep count after seeing a result.
* It does **not** authorise a multi-point scan. Whether Arm E is ready for limited multi-point
  validation is P6-I gate question 7, answered in the decision report.

---

## 6. Freeze record

| item | value |
|---|---|
| document | `docs/P6_I_revised_criteria.md` |
| written before | any execution of `tools/p6i_return_time.py` |
| section-4 data available at freeze time | none |
| section-3 result available at freeze time | yes — expected joint-full count 0.0033 in 32000 |
| criteria changed after seeing section-4 data | none permitted |
