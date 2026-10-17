# P6-I decision report

**Status: final for P6-I.** This document answers the eight mandatory §9 gate questions and stops.
No next experiment is executed. Section 7 of the authorization ("Execute P6-I only … Stop at the
P6-I decision gate") is honoured.

Companion deliverables: `docs/P6_I_sector_probability.md` (§3), `docs/P6_I_return_time_analysis.md`
(§4), `docs/P6_I_revised_criteria.md` (§5, frozen before any §4 data), and the raw trajectories
`results/p6i_return_time_ntau128.npz` / `results/p6i_return_time.json`.

---

## 0. Verdict summary

| §9 gate question | verdict |
|---|---|
| 1. Is the joint-full sector structurally accessible? | **PASS** |
| 2. What is its estimated equilibrium probability? | **PASS** — `1.02e-07`, bound `< 9.36e-05` (95 %) |
| 3. Is its absence in ordinary production trajectories statistically expected? | **PASS** — `P(observe 0 in 32000) = 0.9967` |
| 4. Does Arm E exhibit a genuine trapping problem? | **PASS (no trapping)** |
| 5. Are the revised accessibility criteria physically justified? | **FAIL** — S1–S4, S6 yes; S5 no |
| 6. Does Arm E satisfy the new, independently established criteria? | **FAIL** — as frozen, at S5 |
| 7. Is Arm E ready for limited multi-point validation? | **BLOCKED** on Q5/Q6 |
| 8. What is the smallest next experiment? | **BLOCKED** (named, not authorized) |

Frozen decision rule from `docs/P6_I_revised_criteria.md` §3, applied verbatim:

| S1 | S2 | S3 | S4 | S5 | S6 | rule | result |
|---|---|---|---|---|---|---|---|
| PASS | PASS | PASS | PASS | **FAIL** | PASS | `PASS iff S1 ∧ S2 ∧ S3 ∧ S4 ∧ S5 ∧ S6` | **FAIL** |

**P6-H remains FAIL at C2. Nothing in P6-I relabels it.** P6-I's own revised criterion set —
which was written specifically to replace C2's untestable joint-full visit requirement — also
returns FAIL, on a *different* clause (S5), which is retained verbatim from the criterion P6-H
failed. That is the central result of this stage and it is not a good outcome for Arm E; it is an
outcome about the criterion.

---

## 1. Provenance preservation (§2) — verification results

Recorded in `results/p6i_checkpoint.json`; hashes in `checkpoints/P6_I_manifest/`.

| item | result |
|---|---|
| P5 baseline (`checkpoints/P6_baseline/p5_baseline_sha256.txt`) | **intact** — 133/133 ok, 0 changed, 0 missing |
| P6-H manifest v1 (`p6_artifacts_sha256.txt`) | **intact** — 308/308 ok |
| P6-H manifest v2 (`p6_artifacts_sha256_v2.txt`) | **intact** — 319/319 ok |
| New P6-I checkpoint | `checkpoints/P6_I_manifest/p6i_artifacts_sha256_v1.txt`, 326 files (133 already in the P5 baseline, **193 previously uncovered**) — written at the start of the stage |
| End-of-stage checkpoint | `checkpoints/P6_I_manifest/p6i_artifacts_sha256_v2.txt`, 336 files (133 baseline, **203 beyond**), with its verification record in `results/p6i_checkpoint_v2.json` |
| Frozen P6-H criteria | C1–C7 and the decision-rule table hashed **individually**, per `##` section, so an edit to any single criterion is locatable rather than merely detectable |
| Frozen P6-H verdict | the decision report hashed section-by-section; `verdict_is_FAIL: true`; failure mechanism `chain0:A1_enters_full` |
| P6-H documents preserved | `P6_H_criteria.md`, `P6_H_decision_report.md`, `P6_H_arm_e_comparison.md`, `P6_H_arm_e_protocol.md`, `P6_H_provenance_report.md` — all hashed |
| Pre-registration | `docs/P6_I_revised_criteria.md`, sha256 `fb5dc931…`, recorded `frozen_before_data: true`, `section4_result_exists_at_freeze: false` |

No historical criterion was rewritten, and no historical verdict was relabelled. The one
pre-declaration P6-I **falsified** (§4.1's escape law) is reported as falsified in
`docs/P6_I_return_time_analysis.md` §3 and is left standing in the frozen document.

### 1.1 End-of-stage verification (`tools/p6i_checkpoint.py --v2`)

The `--v2` mode checks each claim against the v1 record rather than restating it:

| check | result |
|---|---|
| P5 baseline | 133/133 bit-identical |
| P6-H manifests v1, v2 | 308/308 and 319/319 bit-identical |
| P6-H frozen criterion sections | 8 sections, **no drift** |
| P6-H frozen verdict | 7 sections, no drift; preamble and verdict line unchanged; `verdict_is_FAIL: true` |
| P6-H preserved documents | 5/5 unedited |
| pre-declaration | `docs/P6_I_revised_criteria.md` still hashes to the value taken at freeze (`fb5dc931…`) — the criteria were **not edited after the data existed**, which is the strongest form of the ordering claim still checkable now that the data exists |
| v1 manifest, re-verified | 324/326 bit-identical; **2 changed, both declared, 0 undeclared** |
| v2 manifest, read back | 336/336 bit-identical |
| overall | `all_checks_pass: true` |

**The two declared changes**, recorded in `results/p6i_checkpoint_v2.json`, are the only files that
differ from the v1 manifest, and neither touches physics:

* `tools/p6i_return_time.py` — the `mode="exit"` instrument repair, made **before the experiment
  ran** and recorded in the artifact it produced (`results/p6i_return_time.json` →
  `instrument_repair`, `data_seen_before_repair: "none"`), plus the sector-label pre-flight
  comparison fixed before the successful launch (the failed launch `bv94joqn9` consumed zero
  sweeps). Section 5 freezes the *criteria* before data, which is verified above; it does not
  freeze the instrument.
* `tools/p6i_checkpoint.py` — the `--v2` mode itself, added after the v1 run. A manifest cannot
  contain a hash of the checker's final state before the checker is final.

The declaration lists only the *paths and reasons*, never the hashes: both hashes are recomputed
and reported. Any drift outside the table fails the verification, which the run above exercised —
the first v2 pass returned `VERIFICATION FAILED` on these two files before they were declared.

**Stated limitation.** `results/p6i_checkpoint_v2.json` is excluded from the v2 manifest
(`excluded_self_reference`) for the same self-reference reason: a record cannot hash itself. This
is the same limitation the v1 manifest's own header states — a hash recorded now attests to
content now, not to a file's history.

---

## 2. Section 6 — production sampler assessment (Arm E)

Section 6 asks for `Arm E` to be evaluated on eight axes, "separating structural correctness,
statistical reliability, and computational efficiency". Sources: `results/p6h_comparison.json`
(C1–C7, frozen), `results/p6h_kernel_verification.json`, `results/p6i_s3_structural.json`,
`results/p6i_return_time.json`, `results/p6i_s4_analysis.json`. The Arm D reference is the accepted
P6-G construction (`results/p6g_ladder_armD_ntau128.npz`).

### 2.1 Structural correctness

| # | axis | evidence | verdict |
|---|---|---|---|
| 1 | **Detailed balance** | C1: `d1` and `d2` pass; per-move worst `|A(C→C')/A(C'→C) − q'/q|`: M1 3.41e-13, M2 2.13e-14, M3 7.11e-15, M3b 0.0, M4 2.84e-14; worst `q` mismatch 0.0 on every move; D2 stationarity worst 3.33e-16, column sum worst 1.55e-15; conjugation identity 256 comparisons, **0 mismatches**; the normalisation check passes (worst per-move column defect 1.55e-15, M4 2.22e-16). Arm E's kernel is the verified kernel (`arm_e_kernel_is_the_verified_kernel: true`) and the frozen E2-F artifacts are untouched. | **PASS** |
| 2 | **Per-spin sector accessibility** | S1: every chain × every spin enters `k_sigma = 0` (ch0 up 45, ch0 dn 167, ch1 up 181, ch1 dn 167 of 16000). S2: every chain × every spin enters per-spin `full` (45/167/178/167). Both are presence tests with pre-declared expected counts far above the R3 floor of 5. | **PASS** |
| 3 | **Joint-sector structural accessibility** | S3, deterministic, no visit required: from each of the four joint `k = 0` configurations, 32515 valid proposals exist (10242 of them at exact ratio ≥ 1 out of `FF`), every enumerated table normalises to 1 within 1e-12, and each configuration has an accepted route into another joint `k = 0` configuration. S3.4: measured joint count 0 vs predicted 0.003271, `P(0) = 0.9967`. Dynamically: 44/64 part-C chains reach joint-full inside 50 sweeps, median 2. | **PASS** |
| 4 | **Independent-chain consistency** | C3 as frozen, covariance-carrying (jackknife) form: all four observables pass — `D_occ` pull 0.216, `M_loc^2` 0.284, `n_dn` 0.748, `n_up` 0.784. (Arm D's own reference fails this same statistic on `D_occ` at 2.09 and `M_loc^2` at 2.19.) Pooled `⟨sign⟩ = 1.0`, 0 negative weights. | **PASS** |
| 5 | **Spin symmetry** | C4: pooled up–dn asymmetry 0.002861, pull **0.193σ** (arm D reference: 0.003477, pull 0.231σ). Both chains pass individually (0.733σ, 0.374σ). | **PASS** |

### 2.2 Statistical reliability

| # | axis | evidence | verdict |
|---|---|---|---|
| 6 | **Local-moment agreement with ED** | C5 against the matched ED oracle (`M_loc² = 0.2936310544579852`): Arm E `M_loc²` 0.297883, **z = +0.878**; `D_occ` 0.694040, z = −0.771; `n_dn` 0.841550, z = −0.388; `n_up` 0.844412, z = −0.030. All four \|z\| ≤ 0.88. | **PASS** |
| 8 | **Stationarity and autocorrelation** | C6: per chain per observable `τ_int` and `N_eff` above the pre-declared floors — chain 0 `M_loc²` `N_eff` 1386 (τ 5.77), `n_up` 453 (τ 17.66); chain 1 `M_loc²` 1103 (τ 7.25), `n_up` 358 (τ 22.32). Production thermalisation `n_therm = 3000` inherited from the P6-E1 plateau study. **Limitation:** P6-I ran no dedicated Arm-E stationarity scan (a production scan is forbidden by §7), so this axis rests on the frozen P6-H record plus the P6-E1 inheritance, not on new evidence. | **PASS, with the stated limitation** |

### 2.3 Computational efficiency

| # | axis | evidence | verdict |
|---|---|---|---|
| 7 | **Effective sample size per computational cost** | C7: `η = N_eff(M_loc²) / scored proposals`, pooled `η_E / η_D = 1.1875` (chain-mean form 1.1586); `η_E = 0.019939` vs `η_D = 0.016790`. Recorded as frozen, including the caveat below. | **PASS on the frozen metric** |

**Cost caveat, recorded rather than resolved.** The efficiency ratio is *per scored proposal*, not
per second. The same-session calibration in `C7.same_session_calibration` measured Arm E at
6.963 ms/sweep against Arm D at 3.005 ms/sweep (**2.317× slower per sweep**) while attempting
fewer proposals per sweep (6.99 vs 10.99), i.e. ≈3.6× the wall cost per proposal attempt. C7's
efficiency metric and this wall-clock measurement therefore point in different directions, and on
the wall-clock reading Arm E is *not* the cheaper sampler. P6-I does not re-derive or re-calibrate
this (that would be the "further sampler optimization" §7 forbids); it is reported so that a later
authorization can decide whether η or wall-clock is the right basis for a 2D scan.

### 2.4 Section-6 summary

Structurally, Arm E is sound on every axis: detailed balance exact to round-off, both spins
exploring both `k = 0` states, the joint sector provably reachable and provably non-absorbing,
chains agreeing, spin symmetry holding, ED agreement within 0.9σ. Statistically it is usable at
this point (`N_eff` in the 350–1400 range). Its efficiency ratio is favourable on the frozen
`η` metric and unfavourable on wall-clock per sweep. **Nothing in section 6 uncovers a sampler
defect.** The stage nevertheless returns FAIL, because of S5 (§3.4).

---

## 3. Section 5 — the frozen S1–S6, applied as written

`results/p6i_s4_analysis.json` (produced by `tools/p6i_s4_analysis.py`) applies the frozen
document; S5 is applied **verbatim from C2.A5**.

| criterion | result | deciding evidence |
|---|---|---|
| **S1** per-spin `k_σ = 0` present, every chain × spin | **PASS** | ch0 up 45 / dn 167; ch1 up 181 / dn 167 |
| **S2** per-spin `full` present, every chain × spin | **PASS** | 45 / 167 / 178 / 167 |
| **S3** joint structural accessibility (deterministic) | **PASS** | 32515 valid proposals per configuration; 10242 at α ≥ 1; all normalisations 1 ± 1e-12; S3.4 measured 0 vs predicted 0.003271 |
| **S4** return-time evidence | **PASS** | part A exits at sweep 1, residence runs `[1,1,1]` (not the whole window); part C 44/64 = 68.75 % ≥ the 50 % half-bar and the 25 % bar |
| **S5** order coverage, unchanged from C2.A5 | **FAIL** | `dn`: arm D pooled `[0, 12]` vs arm E pooled `[0, 11]` |
| **S6** invariants + chain agreement | **PASS** | `⟨sign⟩ = 1.0`, 0 negatives; C3 arm E all four observables pass, max pull 0.784 |

### 3.4 Why S5 fails, and why it is the criterion at fault

The failure is on **dn only**. The relevant counts, all 16000 measurements per chain:

| arm | chain | spin | max `k` | n(k=11) | n(k=12) |
|---|---|---|---|---|---|
| E | ch0 | up | **12** | 26 | **3** |
| E | ch0 | dn | 11 | 10 | 0 |
| E | ch1 | up | 10 | 0 | 0 |
| E | ch1 | dn | 10 | 0 | 0 |
| D | ch0 | up | 11 | 16 | 0 |
| D | ch0 | dn | 11 | 2 | 0 |
| D | ch1 | up | 10 | 0 | 0 |
| D | ch1 | dn | **12** | 28 | **35** |

Four facts, each verifiable from the archives:

1. **The pooled reference is a single-chain excursion.** Arm D's dn range `[0, 12]` is produced by
   35 counts in ch1; arm D's *other* chain records **0** counts at `k = 12` and only 2 at `k = 11`.
   The same structure holds for Arm E's up range, produced by 3 counts in ch0 while E's ch1
   records 0 counts at `k ≥ 11` **on both spins**.
2. **The criterion is not symmetric.** Arm E beats arm D on up by exactly the margin it loses on dn
   (E reaches 12 where D does not; D reaches 12 where E does not). Which spin fails depends on
   which chain happened to draw the tail, not on coverage quality.
3. **The deciding bins are below the document's own floor.** `docs/P6_I_revised_criteria.md` R3
   forbids tests requiring "an event with expected count < 5". The bin that decides S5's up
   comparison holds **3** counts, and the bin that decides its dn comparison is a 35-count
   single-chain excursion inside an arm whose other chain has 0. S5 is therefore exactly the kind
   of test the same document rules out three paragraphs earlier. This is an internal
   inconsistency in the frozen document; it cannot be fixed without editing a frozen text, so it
   is reported instead.
4. **The frozen document's justification for retaining S5 is factually wrong.** S5 says
   "Retained verbatim from C2.A5; **it was never the failing part**." The P6-H record says
   otherwise: `C2.first_failure` is `chain0:A1_enters_full`, but `C2.a5_order_coverage.dn` is
   `{arm_d: [0,12], arm_e: [0,11], pass: false}` and **both** Arm-E chains carry
   `A5_dn_range [0, 11], A5_pass false`. C2.A5 did fail in P6-H. Since C2's A1–A5 are conjunctive,
   A1 was the *first* failure, not the only one; the claim was never checked against the record.

So P6-I FAILs at S5, and the correct reading is the one P6-H's own verdict already gave its C2:
the criterion is failing on a quantity that this document's own design rules say must not be
tested, while five independent criteria and every axis of section 6 return PASS.

**P6-I does not exercise that reading.** The rule is `PASS iff S1 ∧ S2 ∧ S3 ∧ S4 ∧ S5 ∧ S6`; S5 is
FAIL; the stage result is **FAIL**, and gate question 6 is answered FAIL. Declaring S5
"not applicable" after seeing it fail is precisely the "rewrite historical criteria to manufacture
a PASS" the authorization forbids.

---

## 4. The eight §9 gate questions

### Q1. Is the joint-full sector structurally accessible? — **PASS**

Yes, and deterministically, without a visit. From `(full, full)` the sampler's own `Move` objects
offer 32515 valid proposals (M3a 1, M3b 1, M4 16256 per spin, M1/M2 none), of which 10242 are
accepted at exact ratio ≥ 1; the destinations include `EF`, `FE`, `EE` **and** the mixed sectors
`FM`/`MF`; and each of the four joint `k = 0` configurations has an accepted route into another
one. The sector is neither proposal-starved (the P6-E2F defect, 0 of 4032) nor absorbing. The same
fact seen dynamically: 44/64 chains initialised at the degenerate partner reach joint-full inside
50 sweeps, median 2.

### Q2. What is its estimated equilibrium probability? — **PASS**

    π(joint-full) = P(up full, k_up = 0) / Z₁(ε_d + U) = 1.022229e-07     (up route)
                                                     = 1.530e-07          (dn route)

with `Z₁` from two independent routes (Gauss–Legendre eigen ladder; Matsubara determinant
identity at `ncut = 4e6`) agreeing to 8.06e-06 in `log Z₁`. This is far below the R3 threshold, so
no visit-based test of it is statistically meaningful here. The assumption-free statement,
preferred where the model-dependent route could be challenged:

    π(joint-full) < 9.3612e-05      (95 %, from 0 observations in 32000)

### Q3. Is its absence in ordinary production trajectories statistically expected? — **PASS**

Expected count in 32000 measurements is **0.003271**, so `P(observe 0) = 0.996734`. The dn route
gives 0.00490 expected and `P(0) = 0.99511`. Not seeing joint-full in the P6-H production archive
is the overwhelmingly likely outcome under the sampler's own weights. Independently, the section-4
part-A chain — placed *inside* the sector, which is 1-in-10⁷ unlikely for an equilibrium chain —
shows 1990 consecutive sweeps with no joint `k = 0` state at all after its opening excursion,
matching the same prediction.

### Q4. Does Arm E exhibit a genuine trapping problem? — **PASS (no trapping)**

No. (i) No move has a zero proposal set anywhere in the joint corner, and there is no absorbing
state (S3.1–3.3). (ii) A chain placed in joint-full leaves it: 64/64 part-B chains exited, mean
1.203 sweeps, observed `P(exit on sweep 1) = 0.8125` against the enumerated exact 0.7779. (iii)
Residence runs in part A are all length 1; nothing approaches the 2000-sweep window. (iv) The
degenerate corner is cycled rapidly when the chain is in it (`EF, FF, FE, FF, FE, MF, FF, EF, FM,
…`). (v) Production `max_residence_full` is 65 (up) / 41 (dn), nowhere near a trap scale. (vi) The
joint-full *absence* is explained by weight, not by dynamics (Q2/Q3).

One pre-declaration about the escape was wrong — §4.1's claim that M4 is inert at joint-full —
and it was wrong in the direction that made the escape *look* slower than it is. The corrected
closed form (mean first departure 1.2855 sweeps, χ² = 1.66 on 4 dof) matches the part-B data;
the frozen `Geometric(2/3)` does not (χ² = 8.09, `P(exit on sweep 1)` off by +2.47σ). The
falsification concerns the criteria document's derivation, not the sampler, and no S-criterion
depends on it.

### Q5. Are the revised accessibility criteria physically justified? — **FAIL**

Per clause, against the five requirements of §5 of the authorization:

| clause | tests per-spin exploration | distinguishes structure from frequency | accounts for rarity | uses return-time evidence | avoids events with expectation ≪ 1 | independent chains + invariants | justified |
|---|---|---|---|---|---|---|---|
| S1 | yes | yes (presence) | yes | — | yes (expected counts ≫ 5) | — | **yes** |
| S2 | yes | yes | yes | — | yes | — | **yes** |
| S3 | joint, not per-spin (S1/S2 cover that) | yes — deterministic, no visit | yes | — | yes — explicitly | — | **yes** |
| S4 | — | yes | yes | yes — this is its purpose | yes | — | **yes** |
| S5 | yes (order range) | **no** — it is a frequency/tail statistic | **no** — its deciding bins have counts 3 and 35-in-one-chain | no | **no** — the deciding bin is below R3's own floor | — | **NO** |
| S6 | — | yes | — | — | yes | yes | **yes** |

S1–S4 and S6 satisfy the six requirements of §5 and are physically justified. **S5 does not**, for
the four reasons in §3.4, and it is the clause that decides this stage. The honest classification
for the question as posed — "are *the* revised criteria justified" — is **FAIL**: five of six
clauses pass every requirement, one retained clause fails requirements 2, 3 and 5 and carries a
false justification in the frozen text.

This FAIL is a statement about the document, not about Arm E, and it is the *same* class of defect
that P6-I was convened to fix in C2 — a visit/tail-frequency requirement applied to a sector whose
tail counts are below the statistical floor. P6-I fixed it for the joint sector (S3) and left it
in place for the per-spin order range (S5).

### Q6. Does Arm E satisfy the new, independently established criteria? — **FAIL**

As frozen: S1 PASS, S2 PASS, S3 PASS, S4 PASS, **S5 FAIL**, S6 PASS → decision rule **FAIL**,
first failing criterion S5. Reported as FAIL. The authorization's instruction "Freeze the revised
criterion before applying it to new validation data" was followed, and the consequence of freezing
is that the stage fails on a clause whose justification is separately found wanting in Q5. Both
statements stand.

### Q7. Is Arm E ready for limited multi-point validation? — **BLOCKED**

Under the frozen rule, Q6 = FAIL, so a "yes" is not available. The blocker is *not* a demonstrated
Arm-E mixing fault: every structural axis (§2.1), every statistical axis (§2.2), all of C1, C3, C4,
C5, C6 and C7 return PASS, and Q4 answers "no trapping". The blocker is S5, a clause whose
deciding event sits below the document's own statistical floor and whose verdict is symmetric
between the arms.

Classified **BLOCKED**, not FAIL, because the required next action is procedural (resolve or
replace S5 under a new authorization) rather than a sampler repair — and not PASS, because the
frozen rule binds and P6-I does not grant itself the reinterpretation.

### Q8. What is the smallest next experiment? — **BLOCKED** (named, not authorized)

Named here so the next authorization has a concrete object; **not executed**, per §9.

1. **Zero-sampling option (preferred, smallest).** S5's decision could be re-expressed on the
   existing archives as a *tail-count* comparison with an expectation floor, R3-compliant, using
   only `results/p6h_arm_e_ntau128.npz` and `results/p6g_ladder_armD_ntau128.npz`. This is
   analysis of stored data and costs no sampler wall-clock. Its legitimacy is a judgement call: it
   is a re-analysis, not a re-run, but it *would* change the deciding statistic after seeing it
   fail, so it must be authorized explicitly rather than assumed. This report does not perform it.
2. **If sampling is required instead.** Extend the *existing* production chains at the *same*
   `(x, y) = (1, 6)` point — no new parameter point, no scan — until the tail bins clear R3 on
   both spins in both arms. At the observed rates (arm D dn 35/32000 at `k = 12`; arm E up
   3/32000) reaching an expected count of 5 in the smaller bin needs roughly 2.7e4 measurements
   per spin per arm, i.e. about **1.7× the existing 16000-measurement chains**. AGENTS.md permits
   extra sweeps for a *statistical* shortfall when the shortfall is stated as statistical; it is
   stated here. Cost and authorization are for the next stage to set.
3. **Not proposed:** any Arm-E modification, any increase in M1 repeats or M4 branching, any new
   parameter point, any 2D scan. Section 7 forbids the first two outright and the last two are
   P7 territory.

---

## 5. What P6-I does not do

* It does **not** relabel P6-H. P6-H remains **FAIL at C2**; the frozen P6-H documents are hashed
  and unedited.
* It does **not** relabel its own new criteria into a PASS. S5 fails and the stage fails.
* It does **not** estimate any equilibrium observable from a chain initialised in a rare sector.
* It does **not** alter a threshold, tolerance or decision rule after seeing data; the one
  pre-declaration found false is reported false.
* It does **not** modify the Hamiltonian, add a parameter point, run a production scan, or
  optimize the sampler.
* It does **not** authorize P7, a multi-point scan, or the next experiment. **STOP.**

---

## 6. Budget and provenance

| item | value |
|---|---|
| §4 sampler wall-clock | **34.991 s** of the 600 s §7 ceiling (5.8 %); part A 2.752 s, part B 16.487 s, part C 15.706 s |
| workers | 1 (sequential); §7 allows at most 2 |
| new sampling in §3 and §5 | none — §3 is Hamiltonian computation, S3 is exact enumeration |
| files created (§8) | `docs/P6_I_sector_probability.md`, `docs/P6_I_return_time_analysis.md`, `docs/P6_I_revised_criteria.md`, `docs/P6_I_decision_report.md` |
| raw trajectories (§8) | `results/p6i_return_time_ntau128.npz`, `results/p6i_return_time.json` |
| provenance manifest and verification (§8) | `checkpoints/P6_I_manifest/p6i_artifacts_sha256_v1.txt` (326 files, start of stage) and `…_v2.txt` (336 files, end of stage); records `results/p6i_checkpoint.json` and `results/p6i_checkpoint_v2.json`; all checks pass (§1.1) |
| supporting artifacts | `results/p6i_s3_structural.json`, `results/p6i_s4_analysis.json`, `tools/p6i_checkpoint.py`, `tools/p6i_sector_prob.py`, `tools/p6i_return_time.py`, `tools/p6i_s3_structural.py`, `tools/p6i_s4_analysis.py` |

**Decision: STOP.** The P6-I decision gate is reached; the eight questions are answered; the next
experiment is named but not executed, pending authorization.
