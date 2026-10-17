# P6-H — frozen acceptance criteria

**Written and frozen before Arm E was sampled.** Its SHA-256 is recorded in
`results/p6h_arm_e.json` (`criteria_sha256`) and in the P6-H manifest, so a later edit is detectable
— which is exactly the property P6-G found the repository did not have for criteria documents.

No threshold below was chosen by looking at an Arm E result. Where a number could have been tuned
after the fact, the rule is stated as a *relation* (≥, <, 2σ) rather than a tuned constant, and the
provenance of any constant that does appear is given.

---

## 0. What Arm E is, and the one-line difference from Arm D

Arm E is **the production sweep with M4 appended**:

```python
class ArmE(SplitMergeSampler):
    M1_REPEATS = 1
```

`SplitMergeSampler` (`tools/p6_e2f_updates.py:199`) carries `M1_REPEATS = 3` as a *class attribute*,
so Arm E is a one-line override. This is deliberate and is the whole point of the construction:

* **No new move code.** The M4 `split_merge` kernel, its `BRANCH = 1/2` proposal split, its
  conjugate-insertion geometry, and its dedicated `m4_up`/`m4_dn` RNG substreams are inherited
  byte-for-byte from the class whose correctness E2-F verified against a 4032-pair enumeration.
* **No new RNG plumbing.** `__init__` spawns `len(_STREAMS) + len(_EXTRA_STREAMS)` children from the
  same `SeedSequence` root, so M1/M2/M3 draws are unperturbed.
* **The difference from Arm D is exactly one integer.** Arm D is `M1_REPEATS = 3` + M4 (4
  M1-equivalents per spin per sweep); Arm E is `M1_REPEATS = 1` + M4 (2). E2-F stated explicitly
  that "Arm D as run is not the production shape" and that the production protocol would carry
  `M1_REPEATS = 1`; P6-H Task 2 asks for precisely that, so the two form a controlled pair.

Source-diff check (criterion C1) must confirm the diff is *exactly* that attribute.

---

## C1 — Detailed balance and reversibility

**Claim.** The target density is unchanged from production: `π(C) ∝ w(C)`, and every move in Arm E's
sweep satisfies detailed balance with respect to it.

**Why it should hold, stated before the run.** M1, M2, M3 each satisfy DB individually (P3/P4, and
the P5 production run exercised exactly this composition). E2-F verified M4 satisfies DB *as a
consequence of M1's verified D2 result*: M4 is `InsertRemoveMove` conjugated by the complement
involution `K`, so its acceptance ratio is M1's ratio evaluated at the complemented configuration.
Reducing `M1_REPEATS` from 3 to 1 **removes no move from the union** — it only changes the
multiplicity of a move that already satisfies DB, and any composition of DB-satisfying moves
satisfies DB. So the argument that covers Arm D covers Arm E a fortiori.

**Test.** (a) Source diff is exactly the `M1_REPEATS` class attribute, nothing else. (b) Re-run
`tools/p6_e2f_verify.py`'s kernel verification from this session: conjugation identity
`M4(C) == K(M1(K(C)))` over an exhaustive lattice-pair scan, normalisation, and the D1/D2
stationarity/consistency checks. (c) `⟨sign⟩ = 1.000000` with **zero** negative weights on both
chains — the project rule is that `⟨sign⟩ < 1` in this model means a bug, not physics.

**PASS** iff (a) ∧ (b) ∧ (c).

---

## C2 — Sector accessibility

The E2-F bottleneck was that the state `(1,1,1,1,1,1)` — both spins fully occupied — was
**absorbing** under M1 ∪ M2 ∪ M3: zero valid proposals. M4 exists to remove it. A chain that cannot
leave `full`, or that never reaches it, samples the wrong measure regardless of what its means look
like.

**Sector definitions** (the E2-F convention: `total_length` returns exactly `β` or `0.0`, so no
tolerance is needed):

| type | condition |
|---|---|
| `full` | `k_up == 0 and l_up == β` and `k_dn == 0 and l_dn == β` |
| `empty` | `k_up == 0 and l_up == 0.0` and `k_dn == 0 and l_dn == 0.0` |
| `single` | one spin `full`, the other `empty` |
| `mixed` | any `k_σ > 0` |
| `other_k0` | `k_up == k_dn == 0` but neither `full` nor `empty` (one spin each way) |

**Tests, per chain:**

* **A1** — the chain enters `full` at least once. *(P6-E2F measured 0 proposals from `full` under
  M1; this is the criterion that M4 was introduced to satisfy.)*
* **A2** — the chain enters `empty` at least once.
* **A3** — every sector type that is present in the Arm D reference at this lattice is also present
  in Arm E. *(Relative, not absolute: it forbids Arm E from exploring strictly fewer sectors than an
  arm already accepted, without imposing a hand-picked absolute coverage list.)*
* **A4** — no trapping: for each chain, `max_residence_full < 0.05 × n_meas`. A chain that enters
  `full` and stays is not exploring it, it is stuck in it.
* **A5** — order coverage: for each spin, the order histogram's occupied range
  `[min k : hist[k] > 0, max k : hist[k] > 0]` is not narrower than Arm D's on the same spin.

**PASS** iff A1 ∧ A2 ∧ A3 ∧ A4 ∧ A5 on **both** chains.

**Explicitly not sufficient:** mutual agreement between the two chains. Two chains started from
different seeds can agree on every mean while both sitting in the same restricted region — E2-F's
arm C chains agreed while one never entered `full`. Chain agreement is C3, separately, and is never
cited as evidence of sector exploration.

---

## C3 — Independent-chain consistency

Two chains, same seeds as production.

**Test.** For each observable in `{M_loc², n_up, n_dn, D_occ}`: form the difference series between
the chains and take its error by the 32-bin jackknife (`e1.bin_jackknife`), **not** by `hypot` of the
two published errors — the two chains are independent, but the published errors already carry the
observable's own covariance structure, and P6-G measured that the independent form on `M_loc²`
inflates the error by 60.7–67.9 %. Report `χ²/dof` (dof = 1) alongside.

**Threshold.** PASS iff **every** observable has `|Δ| < 2σ_Δ` (equivalently `χ²/dof < 4`).
A single observable failing is a FAIL for C3, reported by name. This is a 2σ rule fixed in advance;
it is not moved because a particular observable lands at 2.1σ.

---

## C4 — Spin symmetry

The Hamiltonian and the lattice kernel are both spin-symmetric, so `⟨n_up⟩ − ⟨n_dn⟩ = 0` **exactly at
any `h`**. This is not an `O(h)` statement and a resolved violation can never be blamed on the
discretisation — which is what makes it the cheapest per-point veto (P6-C/E2).

**Test.** Error taken on the **difference series** `n_up(i) − n_dn(i)`, jackknifed. The occupations
are strongly anti-correlated, so a `hypot` of the published errors is the wrong error here too.

**Threshold.** PASS iff `|⟨n_up − n_dn⟩| < 2σ` on **each chain** and on the pooled estimate.

---

## C5 — Local-moment accuracy against the matched ED oracle

**Reference.** `M_loc²_ED = 0.2936310545`, the τ-continuum value from the matched oracle
(`tools/p6_e2_ed_oracle.py`), which consumes the *same* `(eps_k, V_k)` arrays from the same
`build_model` call and the same `n_bath = 4` bath. P6-G established (G2) that the comparison is
lattice-versus-continuum in `τ` and nothing else.

**Tests.** For each of `{M_loc², n_up, n_dn, D_occ}`: `z = (ArmE − ED)/σ_ArmE`.
Also report `δ = ArmE − ED`.

**Threshold.** PASS iff `|z| < 2` on all four.

**Why 2σ and not a percentage.** The physically meaningful statement is "consistent with the exact
answer within the stated uncertainty". At `n_tau = 128` P6-G measured the lattice bias on `M_loc²` to
be `−0.000790 ± 0.004405` (arm D) — i.e. already consistent with zero — so this is a test of
whether Arm E *keeps* that property, not a test that it recovers it. A percentage threshold would be
arbitrary; 2σ is not.

**Note on what this does and does not detect.** The `n_bath = 4` truncation (+0.452 % on an analytic
`U = 0` occupation) is *shared* by Arm E and the oracle, so it cancels here and this criterion
cannot see it. That systematic is bounded in `docs/P6_G_local_moment_estimator.md` §3.4 and is not
re-litigated.

---

## C6 — Effective sample size

`N_eff = n_meas / τ_int`, `τ_int` by the AR1 estimator, per observable, per chain.

**Threshold.** PASS iff
* `N_eff(M_loc²) ≥ 500` per chain, **and**
* `N_eff ≥ 100` on every other observable in `{n_up, n_dn, D_occ}` per chain.

**Provenance of these constants.** They are floors against the *estimator*, not targets: the P5
config records that `N_eff ~ 20` is where "the AR1 `τ_int` estimator is itself unreliable", so 100 is
a 5× margin on that; and `M_loc²` is the deliverable of the eventual map, so it carries the stronger
floor. Arm D at this lattice measured `N_eff(M_loc²)` = 2965–3210, six times the floor — so the
criterion is not calibrated to make Arm E pass, it is calibrated to catch an arm that decoheres
badly.

---

## C7 — Computational efficiency

Arm E is the *candidate for production*, so its efficiency is a first-class criterion and not a
footnote.

**Session-independence, stated up front.** Cross-session wall-clock is **not** comparable in this
repository — P6-C/E2 measured per-sweep cost varying by 1.46× between sessions with identical code.
Arm D's reference timings were taken in the P6-G session. Therefore the primary efficiency metric is
**session-independent**:

> **η = N_eff(M_loc²) per scored proposal**, where a scored proposal is one Metropolis decision
> evaluated by direct determinant recomputation.

The scored-proposal count per sweep is *structural*, fixed by the sweep definition, and recorded in
the acceptance counters. Wall-clock is reported as a secondary number with an explicit
same-session calibration, and is never compared across sessions.

**Threshold.** PASS iff `η_E ≥ η_D` — Arm E is at least as efficient per unit of real work as the
accepted reference. Arm E performs strictly fewer scored proposals per sweep than Arm D (M1 ×1 vs
×3), so it should also be faster in wall-clock; the criterion is on η, and the wall-clock is
reported as a consequence rather than as the test.

**Reported alongside, not pass/fail:** move-level acceptance rates (M1/M2/M3/M4 per spin) against
Arm D's, so a change in the move mix is visible rather than inferred from the aggregate.

---

## Overall verdict (Task 4)

| verdict | condition |
|---|---|
| **PASS** | C1 ∧ C2 ∧ C3 ∧ C4 ∧ C5 ∧ C6 ∧ C7 |
| **FAIL** | any of C1–C7 fails; the first failing criterion is named, with its numbers |
| **BLOCKED** | a required reference or oracle is unavailable or incompatible, so a criterion cannot be evaluated |
| **INCONCLUSIVE** | all evaluable criteria pass but a required one could not be evaluated for a *statistical* reason (not a missing artifact), stated explicitly |

Per the authorization: **FAIL is not remedied by adding sweeps.** If Arm E fails, the report names
the first failure mechanism and proposes the smallest discriminating experiment instead.

---

## Budget and constraints (fixed in advance)

* Additional sampler wall-clock: **≤ 900 s** (the authorization's 15 minutes). Projected Arm E cost
  at `n_tau = 128` from the structural move count: Arm D's 11 scored units/sweep cost 59.0 s, Arm E's
  7 units → **≈ 38 s**; budget is not a binding constraint.
* **≤ 2 concurrent workers** (the two chains).
* No new parameter points; no Hamiltonian change; the point stays `(1, 6)`, `β = 10`.
* Arm D reference data reused from P6-G **only after** a compatibility check (§ below).
* Historical criteria and verdicts are not edited. This stage **adds** a criteria document; it does
  not revise P6-G's.

---

## Arm D reference compatibility check (decided before reuse)

Arm D at `n_tau = 128` exists from P6-G: `results/p6g_ladder_armD_ntau128.npz` +
`results/p6g_ladder_armD.json` (rung `n_tau = 128`). It is reused **iff all** of the following match
Arm E's configuration, field by field:

`point = (1.0, 6.0)`; `beta = 10.0`; `n_tau = 128`; `D = 10.0`; `gamma = 1.0`; `n_bath = 4`;
`amplitude = 2.0`; `p_complement = 1.0`; `seeds = (101, 102)`; `n_therm = 3000`;
`n_meas = 16000`; `measure_every = 1`; `sampler_class` is the registered arm D.

**If any field differs, the reference is incompatible and the report must say so before any
additional Arm D run is authorised** — not run one silently. The only intended difference between
the arms is `M1_REPEATS` (3 vs 1), and that is a property of the sampler, not of the configuration,
so it is recorded as the difference rather than treated as an incompatibility.
