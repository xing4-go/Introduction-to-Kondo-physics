# P6-H Task 3 — Arm E against the accepted Arm D reference

Everything here is computed by one tool, `tools/p6h_compare.py`, and written to one file,
`results/p6h_comparison.json`. No number in this document was transcribed by hand from a console;
each is read back from that payload.

The criteria this document *applies* are not written here. They are frozen in
`docs/P6_H_criteria.md`, hashed to `5f8d274d57a5c98264d7cf6efcf7bd0ab81221a29b84467409b3a8497a5751c6`
before Arm E was sampled and again inside `results/p6h_arm_e.json` at capture time. The verdict this
document reports is what those criteria return, including where that verdict is uncomfortable.

---

## 1. The comparison is a controlled pair

| | Arm E | Arm D reference |
|---|---|---|
| sampler class | `ArmE` | `SplitMergeSampler` |
| `M1_REPEATS` | **1** | **3** |
| attempts / sweep | 7 | 11 |
| point `(x, y)` | `(1.0, 6.0)` | `(1.0, 6.0)` |
| `beta`, `n_tau`, `h` | `10.0`, `128`, `0.078125` | `10.0`, `128`, `0.078125` |
| seeds | `(101, 102)` | `(101, 102)` |
| `n_therm` / `n_meas` / `measure_every` | `3000` / `16000` / `1` | `3000` / `16000` / `1` |

One field differs. It is the intended difference and nothing else (`§2`, C1).

### 1.1 The reference was reused, not re-run

The authorization permits reuse "if the existing Arm D data are compatible", and requires an
explanation "before authorizing any additional Arm D reference run". The field-by-field check in
`docs/P6_H_arm_e_protocol.md` §6 found every recorded field equal; the two fields the ladder does not
record (`amplitude`, `p_complement`) are pinned by the bitwise reproduction of
`results/p6_e2_armD_x1_y6.npz` at the `n_tau = 64` rung, which either would break. Verdict:
**compatible**, and **no additional reference run was made**.

---

## 2. Pipeline validation — the analysis reproduces the stored reference exactly

Before any criterion is applied, the tool recomputes Arm D from its raw `npz` and compares against
the values the P6-G ladder stored. If this fails the tool refuses to compare at all.

```
pipeline validation (Arm D recomputed from raw npz vs stored):
  worst |dvalue| = 0.000e+00, worst |derror| = 0.000e+00   -> PASS
```

`M_loc^2` recomputed `0.292841552734375` against stored `0.292841552734375`, with `tau_int`, `n_eff`
and the jackknife error all identical to the last bit. The comparison is therefore between the arms'
*physics*, not between two different analysis paths.

---

## 3. The estimates

### 3.1 Pooled over the two chains

| observable | Arm E | Arm D (reference) | ED oracle |
|---|---|---|---|
| `n_up` | `0.844412 ± 0.007640` | `0.848313 ± 0.007699` | `0.844643` |
| `n_dn` | `0.841550 ± 0.007970` | `0.844836 ± 0.007960` | `0.844643` |
| `D_occ` | `0.694040 ± 0.004914` | `0.700154 ± 0.004407` | `0.697828` |
| `M_loc^2` | `0.297883 ± 0.004841` | `0.292842 ± 0.004405` | `0.293631` |
| `chi_loc` | `0.227703 ± 0.015912` | `0.224380 ± 0.014610` | `0.208693` |

Every error is a 32-bin jackknife over the pooled series (`src/observables.py:_weighted`), never a
naive `sigma/sqrt(n)`. `⟨sign⟩ = 1.000000` with `n_negative_sign = 0` on both chains of both arms,
so no negative weight was discarded anywhere and the sign problem is absent at this point, as it must
be (`AGENTS.md`: `⟨sign⟩ < 1` here would mean a bug).

### 3.2 Per chain

| | `M_loc^2` | `n_up` | `n_dn` | `D_occ` |
|---|---|---|---|---|
| **E** chain 0 | `0.296587 ± 0.005677` (τ 5.77) | `0.850422 ± 0.010208` (τ 17.66) | `0.836200 ± 0.010051` (τ 14.80) | `0.695018 ± 0.005740` (τ 5.76) |
| **E** chain 1 | `0.299178 ± 0.007426` (τ 7.25) | `0.838401 ± 0.012219` (τ 22.32) | `0.846900 ± 0.011762` (τ 26.79) | `0.693062 ± 0.007515` (τ 7.12) |
| **D** chain 0 | `0.283529 ± 0.005950` (τ 5.07) | `0.849662 ± 0.008198` (τ 15.29) | `0.852119 ± 0.010171` (τ 15.96) | `0.709126 ± 0.006058` (τ 4.99) |
| **D** chain 1 | `0.302154 ± 0.006183` (τ 4.81) | `0.846963 ± 0.011132` (τ 22.99) | `0.837553 ± 0.010312` (τ 14.58) | `0.691181 ± 0.006306` (τ 4.80) |

Pooled `tau_int`: Arm E `M_loc^2` 6.331, `n_up` 20.157, `n_dn` 19.641, `D_occ` 6.292, `chi_loc`
10.419; Arm D `M_loc^2` 4.984, `n_up` 18.639, `n_dn` 15.267, `D_occ` 4.957.

### 3.3 Mean order — the two arms sample the same order distribution

Derived from the pooled histograms, and recorded in the payload as
`arms.<arm>.order.up_over_dn_mean_order`:

| | `mean k` up | `mean k` dn | up/dn |
|---|---|---|---|
| Arm E | 4.5324 | 4.3646 | **1.0385** |
| Arm D | 4.3957 | 4.1887 | **1.0494** |

This matters twice. It is a **cost** control: per-move cost is `O(k)`, so arms at different mean
order are not comparable per sweep, and the two agree to 3 %. And it is an **equilibration** control:
the two spins are symmetric at `mu = 0`, so at equilibrium their mean orders must agree — and they
do, to 4 %, for both arms. §7.3 returns to this, because the short calibration run does *not*
satisfy it and that is what disqualifies it.

---

## 4. The seven criteria, as frozen

| | criterion | outcome |
|---|---|---|
| C1 | detailed balance and reversibility | **PASS** |
| C2 | sector accessibility | **FAIL** |
| C3 | independent-chain consistency | **PASS** |
| C4 | spin symmetry | **PASS** |
| C5 | local-moment accuracy vs ED | **PASS** |
| C6 | effective sample size | **PASS** |
| C7 | computational efficiency | **PASS** |

**VERDICT: FAIL — first failing criterion C2 (sector accessibility).**

Two of these results are not what a reader would expect from a one-line change, and both are
reported in full below rather than summarised: **C3 would fail the accepted Arm D reference while
Arm E passes it**, and **C2 fails both arms identically because of how the frozen criterion defines a
sector**, not because of anything Arm E does.

### 4.1 C1 — the kernel and the construction

* (a) `source_diff_check`: `ArmE.__dict__` contains `M1_REPEATS` and the dunders and nothing else
  (`unexpected_extra_attributes: {}`); `sweep`, `__init__`, `_do`, `run`, `measure`,
  `_reset_counters` are all `same_function_object_as_parent: true`; `shared_sweep_source_sha256 =
  437e5708c0312156a6d216130234d03ba4986ab55884828b5006dbb3375f8b63`. **Arm E adds no move code.**
* (b) The M4 kernel re-verified in P6-H paths (`results/p6h_kernel_verification.json`): 256/256
  conjugation comparisons exact, D1 worst `|A/A' − R| = 3.4e−13`, D2 `max rel DB = 2.7e−15`,
  4096 configs with 0 negative signs, production lattice 68 states with worst count deviation
  `0.000e+00`. The one state frozen under M1 alone `(1,1,1,1,1,1)` is **not** frozen under `M1 ∪ M4`,
  and from the full sector M1 yields `valid = 0` while M4 yields `valid = 4032`. The two frozen E2-F
  artifacts were hashed before and after and are unchanged.

### 4.2 C2 — sector accessibility: **the failure**

C2 is where the frozen rule and the physics part company, and the disagreement is worth stating
precisely.

The frozen criterion evaluates accessibility on the **joint** two-spin sector table, on which a spin
counts as `full` only when `k = 0 ∧ l > 0` **for both spins simultaneously**. On that table:

| | Arm E | Arm D |
|---|---|---|
| `mixed` | 32000 / 32000 | 32000 / 32000 |
| `full`, `empty`, `single`, `other_k0` | **0** | **0** |
| `enter_full`, `enter_empty` | **0** | **0** |
| `up_k0` / `dn_k0` | 226 / 334 | 520 / 453 |
| `both_k0` | **0** | **0** |
| `both_k0` expected if independent | 2.36 | 8.21 |

`first_failure = chain0:A1_enters_full`; A2 (`enters_empty`) fails too; A3 passes (both arms' joint
type set is `{mixed}`); A4 passes vacuously (max residence `None`, since no run of length > 0
exists); **A5 passes on `up` and fails on `dn`** (Arm E `dn` occupied range `[0, 11]` against Arm D's
`[0, 12]`; the tail is Arm E `k=10 → 182, k=11 → 10, k=12 → 0` against Arm D `k=10 → 180, k=11 → 30,
k=12 → 35`).

**On the per-spin table — the convention both published ladders use — both arms are healthy.** The
number below is per spin, pooled over both chains:

| | Arm E up | Arm E dn | Arm D up | Arm D dn |
|---|---|---|---|---|
| `P(full)` | 0.006969 | 0.010438 | 0.016031 | 0.014031 |
| `enter_full` | 14 | 25 | 37 | 31 |
| `max residence` | 65 | 41 | 66 | 45 |
| mean residence | 15.93 | 13.36 | 13.86 | 14.48 |
| `P(empty)` | 9.375e−05 | 0.0 | 2.1875e−04 | 1.25e−04 |

So the `full` sector is entered 14–37 times per arm per spin, with residence times up to 66 sweeps,
and the `empty` sector likewise (Arm E `dn` `P_empty = 0` is a 25-measurement-class sampling zero at
`P ≈ 1e−4`, not an accessibility statement). Full occupancy is conserved exactly
(`full_occupancy_conservation` equals `P_zero_order` to the last digit in all eight records), so
entries and exits balance — the chains are not drifting.

**The `both_k0 = 0` finding is real and is not an artifact of Arm E.** Across 64000 measurements
(32000 per arm) the two spins are never simultaneously in a `k = 0` state, against 3.7 expected under
independence. The conditional means run the *opposite* way to independence in all four chains —
`E[k_dn | up k=0]` = 5.067 / 4.490 (Arm E), 5.778 / 5.243 (Arm D), against `E[k_dn | up k≠0]` =
4.170 / 4.190 / 4.367 / 4.348. A joint `k=0` state is *less* likely than independence predicts, not
more.

Two things follow, and separating them is the whole point:

1. **This is a property of the target measure at `(1, 6)`, not a defect in either arm.** The
   accepted Arm D reference — which passed its own frozen criteria when it was the deliverable —
   fails A1 and A2 in exactly the same way. A criterion that fails the accepted reference as well as
   the arm under test is measuring the point, not the sampler.
2. **It is a weight/rate statement, not an unreachability statement.** The joint-full configuration
   is escapable: the kernel verification measured 4032 valid M4 proposals *from* it, and M4's
   detailed balance is D2-verified. A state that can be left can be returned to. What `both_k0 = 0`
   says is that the equilibrium weight of the joint-`k=0` region at `(1, 6)` is small enough that
   32000 correlated measurements do not resolve it — consistent with `P(full) ≈ 10⁻²` per spin,
   which for the joint event gives `≈ 10⁻⁴` and a handful of counts, not 2.36 under independence.

C2's own text anticipates this trap — "Do not accept agreement between chains as sufficient evidence
of complete sector exploration" — and the finding here is the converse: the joint-sector table is
*too* strict a test to be informative about a sampler at a point where the joint sector is genuinely
rare. Per `AGENTS.md`, the failure is not hidden by more sweeps and no sweep count was changed.

### 4.3 C3 — independent-chain consistency, and the reference that fails it

The frozen C3 compares the two chains' difference series against a difference-series jackknife.
**Arm E passes all four observables.** The **Arm D reference fails two**, and that is the finding:

| observable | Arm E Δ | σ_jack | pull | pass | Arm D Δ | σ_jack | pull | pass |
|---|---|---|---|---|---|---|---|---|
| `M_loc^2` | −0.002591 | 0.009107 | 0.285 | ✓ | −0.018625 | 0.008524 | **2.185** | ✗ |
| `D_occ` | +0.001956 | 0.009042 | 0.216 | ✓ | +0.017945 | 0.008573 | **2.093** | ✗ |
| `n_dn` | −0.010700 | 0.014307 | 0.748 | ✓ | +0.014566 | 0.013501 | 1.079 | ✓ |
| `n_up` | +0.012021 | 0.015325 | 0.784 | ✓ | +0.002699 | 0.013590 | 0.199 | ✓ |

Arm D's χ² is 4.775 on `M_loc^2` and 4.382 on `D_occ` (2 dof), the same numbers that appear as its
`chi2_over_chains` in §3. Arm E's largest is 0.077.

**A correction to the frozen text, which is not edited.** `docs/P6_H_criteria.md` justifies its
choice of jackknife over the inverse-variance ("hypot") form by claiming the hypot form "inflates
the error by 60.7–67.9 %". Measured here on the actual two-chain comparison, the two estimators
agree to **0.7–8.1 %**:

| | `M_loc^2` (E) | `D_occ` (E) | `n_dn` (E) | `n_up` (E) | `M_loc^2` (D) | `D_occ` (D) |
|---|---|---|---|---|---|---|
| inflation | 2.6 % | 4.6 % | 8.1 % | 1.7 % | 0.7 % | 2.0 % |

The 60.7–67.9 % figure is a *within-chain, three-channel* covariance effect
(`covariance_effect_on_error` in `tools/p6g_ladder.py`), not a between-chain one, and it does not
carry over. The criteria document is frozen, so this is recorded as an erratum and the criterion was
applied as written — which is what produces the FAIL on the reference above.

### 4.4 C4 — spin symmetry

On the difference series `n_up − n_dn`:

| | asymmetry | σ | pull | pass |
|---|---|---|---|---|
| Arm E pooled | `0.002861` | `0.014789` | 0.193 | ✓ |
| Arm E chain 0 | `0.014222` | `0.019400` | 0.733 | ✓ |
| Arm E chain 1 | `−0.008500` | `0.022740` | 0.374 | ✓ |
| Arm D pooled | `0.003477` | `0.015023` | 0.231 | ✓ |

The two chains bracket zero from opposite sides, which is what independent chains should do. This is
the strongest single piece of evidence that Arm E has not broken the spin symmetry the Hamiltonian
requires — and it is measured on the same chains whose joint-sector table is empty in §4.2, which is
the sharpest way to see that §4.2 is a statement about the criterion.

### 4.5 C5 — agreement with the matched ED oracle

`z = (Arm E − ED) / σ`, from `docs/P6_E2_ed_oracle.json` (hash `f2e1d337…`):

| observable | Arm E | ED | Δ | `z` |
|---|---|---|---|---|
| `M_loc^2` | 0.297883 | 0.293631 | +0.004252 | **+0.878** |
| `D_occ` | 0.694040 | 0.697828 | −0.003788 | **−0.771** |
| `n_up` | 0.844412 | 0.844643 | −0.000232 | **−0.030** |
| `n_dn` | 0.841550 | 0.844643 | −0.003093 | **−0.388** |

All four within 0.88σ, on a lattice-versus-continuum comparison at `n_tau = 128`
(`h = 0.078125`), which is the property P6-G established as G2. The primary observable `M_loc^2` is
the *best* of the four at +0.878σ — Arm E's 0.297883 sits between the ED value and Arm D's 0.292842,
and closer to ED than Arm D is.

### 4.6 C6 — effective sample size

Per chain, against the floors frozen before the run (500 for `M_loc^2`, 100 elsewhere):

| | `M_loc^2` | `D_occ` | `n_up` | `n_dn` |
|---|---|---|---|---|
| E chain 0 | 1386 (τ 5.77) | 1389 (τ 5.76) | 453 (τ 17.66) | 540 (τ 14.80) |
| E chain 1 | 1103 (τ 7.25) | 1124 (τ 7.12) | 358 (τ 22.32) | 299 (τ 26.79) |
| D chain 0 | 1579 (τ 5.07) | 1605 (τ 4.99) | 523 (τ 15.29) | 501 (τ 15.96) |
| D chain 1 | 1663 (τ 4.81) | 1668 (τ 4.80) | 348 (τ 22.99) | 549 (τ 14.58) |

All eight pass. `N_eff` is uniformly *lower* for Arm E — the `insert_remove` move is attempted once
per spin instead of three times, and removing those repeats is what lengthens every `tau_int`. That
cost is what C7 then weighs against Arm E's cheaper sweeps.

### 4.7 C7 — efficiency

The primary metric is **session-independent by construction**, because it counts instead of timing:

```
eta = N_eff(M_loc^2) / scored proposals
```

| | `N_eff(M_loc²)` pooled | scored proposals pooled | η |
|---|---|---|---|
| Arm E | 2527.16 | 126743 | **0.019939** |
| Arm D | 3210.01 | 191181 | **0.016790** |

**ratio η_E / η_D = 1.1875** → **C7 PASS.**
(`ratio_eta_E_over_D_mean_of_chains` = 1.1586, also > 1.)

Arm E buys the gain by computing **0.663×** the scored proposals
(`126743 / 191181 = 0.663`) while giving up only `2527/3210 = 0.787×` of the `N_eff`. The trade is
favourable by 19 %, and it rests on the definition in `docs/P6_H_arm_e_protocol.md` §3.1: a *scored
proposal* is a `_do` call that reaches `WeightModel.log_rho`, i.e. `sum(proposed)` over the
acceptance counters — a measured quantity. At the production counts: **Arm E 3.961 scored/sweep
against 7.000 attempts; Arm D 5.974 against 10.999** (`126743/32000`, `223986/32000`,
`191181/32000`, `351978/32000`). The denominators reconcile with the structural counts — 7 and 11
attempts per sweep — to three decimals. The scored/attempted ratio differs between the arms (0.566
for E, 0.543 for D) because dropping two of the three M1 repeats removes two chances to land in a
non-void proposal. The denominator convention in `eta` was checked both ways: the criteria-literal
form (factor 1 instead of 2 in `n_eff = n/(2τ)`) gives the *identical* ratio 1.1875, since the
factor cancels.

Verification of the per-move counters: Arm E chain 0 attempts `insert_remove` 15999 (= 16000 − 1),
`shift` 15999, `complement` 5272 + 5312 + 5415 = 15999, `split_merge` 15999. Attempted across all
rows: 111993 per chain, 223986 both. The M4 acceptance is healthy — `split_merge` 11.3–12.5 %
(6.5–7.3 % including void) — so the new kernel is doing real work, not being rejected into
irrelevance.

---

## 5. Wall-clock, and the session factor corrected

C7's secondary, **session-dependent** number. Two independent measurements were made in this session,
and they disagree with each other by enough that the disagreement is itself the result.

**The valid instrument — a fresh-process production replay.** One Arm D chain at the production
protocol (`n_therm = 3000`, `n_meas = 16000`, `measure_every = 1`), same-process, same-session
(`results/p6h_replay_armD.json`):

```
wall 172.692 s   cpu 148.875 s   9.089 ms/sweep   mean order up 4.658 / dn 4.181
```

The P6-G acquisition record for the same work is `wall_seconds = 59.0` for **two** chains, i.e.
`29.5 s/chain`. **Session factor = 172.692 / 29.5 = 5.85×**, and with the sweep denominator made
consistent (`n_therm + n_meas`, §5.1) it is **5.85× on the ms/sweep route too** — the two routes now
agree exactly, which is the check that the earlier 6.95× vs 5.86× split was a units bug and not a
measurement.

**That replay was run twice, and the two runs are a replicate.** The first gave `172.732 s`, the
second `172.692 s` — agreeing to **0.02 %** — and the session factor is therefore 5.85× rather than a
single-run estimate. The configuration trajectory was bit-identical between them (`mean order
up 4.658 / dn 4.181` both times, same seed), so the spread is process timing only, not sampling.

Arm E's own production run, same session, was `259.78 s` for two chains = `129.89 s/chain`, so
**Arm E / Arm D = 129.89 / 172.692 = 0.752× within this session**, against the structural prediction
of `7/11 = 0.636×`. Both are below 1 and the ordering is right; the measured ratio carries the
caveat that the two runs were ~15 minutes apart in a session with varying unrelated load.

**A correction, and two numbers that had been conflated.** An earlier draft of this section carried
both a `115.0 s` reference and a `3.00×` session factor, alongside a `5.86×` figure — which cannot
both be right. The `115.0` is the ladder's `cumulative_wall_seconds`, the running total over all
three rungs (32, 64 and 128), **not** the `n_tau = 128` acquisition, which is `59.0`. Half of `115.0`
is `57.5 s/chain` and would give `172.692 / 57.5 = 3.00×`; the correct per-chain reference is
`59.0 / 2 = 29.5 s` and gives `5.85×`. `tools/p6h_compare.py` had been reading the wrong field for
Arm D's `wall_seconds` and reporting `115.0`; that is fixed, and the payload now records
`arms.D.wall_seconds = 59.0`. **The session factor is 5.85× on wall, and the `3.00×` figure that
appears in some earlier notes is an artifact of the wrong denominator.**

**`N_eff(M_loc^2)` per wall-second**, seed 101 only, same session: Arm E `1386 / 129.89 = 10.67`
against Arm D `1579 / 172.692 = 9.14`, a ratio of ~1.17 — consistent with η, as it should be if η
means what it claims.

### 5.1 The short calibration is not a valid instrument (measured, not inferred)

`tools/p6h_calibrate.py` runs arms C, D and E back to back in one process at `n_therm = 200`,
`n_meas = 800`. Its D/E ratio is the one number it is sound for, because the session factor cancels.
Its *absolute* numbers are not sound, and the mean order of §3.3 proves it:

| arm | mean order up | mean order dn | up/dn | session factor vs P6-G |
|---|---|---|---|---|
| C | 1.975 | 3.513 | **0.56** | 0.927× |
| D | 6.350 | 2.330 | **2.70** | 1.935× |
| E | 4.800 | 2.890 | **1.66** | — |

Every one of these is spin-*asymmetric*, by up to 2.7×, in a model that is spin-symmetric — so these
chains are not equilibrated, and a per-sweep cost measured on them is a lower bound, not the
equilibrium cost. The two session factors are the internal consistency check, and they fail it:
arms C and D must return the same session factor and return 0.927× and 1.935×, a 2.1× spread. (The
same quantity is 5.85× for arm D from the fresh-process replays.) The D/E ratio from this instrument
is 2.317× (arm E / arm C, 6.265×); the run-to-run spread on arm E alone between two invocations was
~20 % (6.963 vs 8.403 ms/sweep). **C7's verdict rests on η, which uses none of this.** The
calibration is retained in the payload as the record of *why* the timing route was not used for the
verdict.

A second defect in that tool is fixed rather than merely noted: `ms_per_sweep_wall` divided by
`n_meas` while its P6-G reference divided by `n_therm + n_meas`, inflating every per-sweep figure by
1.25× at these counts. The `n_sweeps_timed` field now records the denominator used.

---

## 6. Sector entry/exit and residence-time distributions

Recorded in full in `results/p6h_comparison.json` under `arms.<arm>.sectors_joint`,
`sectors_joint_pooled`, `sectors_per_spin` and `residence_per_spin` (per-spin `full` and `empty`, both
pooled and per chain). The counts on which §4.2 turns:

| | Arm E up | Arm E dn | Arm D up | Arm D dn |
|---|---|---|---|---|
| `P_zero_order` | 0.007063 | 0.010438 | 0.016250 | 0.014156 |
| `enter_full` = `leave_full` | 14 | 25 | 37 | 31 |
| `n_runs_full` | 14 | 25 | 37 | 31 |
| `mean_residence_full` | 15.93 | 13.36 | 13.86 | 14.48 |
| `max_residence_full` | 65 | 41 | 66 | 45 |
| `order_transitions` | 24 | 50 | 70 | 58 |

Joint (both spins simultaneously `k = 0`): `enter_full = enter_empty = 0`, `max_residence_full =
null`, in all four chains of both arms. Per-spin residence is well resolved; joint residence does not
exist to be resolved. This is the table §4.2 is about, and it is presented per spin and per joint
side by side precisely so that a reader can see which convention produces which conclusion.

---

## 7. Provenance

| input | sha256 |
|---|---|
| `docs/P6_H_criteria.md` | `5f8d274d57a5c98264d7cf6efcf7bd0ab81221a29b84467409b3a8497a5751c6` |
| `results/p6h_arm_e.json` | `bdade9152de8117278e19cc068c3d251c61fe4740bc59e4adc6c92a3f936ab43` |
| `results/p6h_arm_e_ntau128.npz` | `ea7cd5a19bb5249604fe978cf19e6c0cfbe4f24d6418a42dec7886ac6484d1ff` |
| `results/p6g_ladder_armD.json` | `3ed8b51cd4c748b06dc7644d7a353790e437918ab9be0c7ce3878125765e610a` |
| `results/p6g_ladder_armD_ntau128.npz` | `37eabf5c985466055939b80ef3a1ec0a60ab88bfab121516d49d4da5cd192ce6` |
| `docs/P6_E2_ed_oracle.json` | `f2e1d337a4896236d1b0ad9c30d2ed395ed4110990c9768c3e2d6e0f74154375` |
| `results/p6h_kernel_verification.json` | `ff4d5b240616d04d02b4cc87a01d4ac6094393db8451d2dc08ffb45c4251ab3d` |
| `results/p6h_calibration.json` | `aac78180143d9fbce66bfb331e82af5c3adc70d49db74c6b777a4718ab0b4939` |
| `results/p6h_replay_armD.json` | `9a65728dbbf4cc559c35682bc0bb2b01a6667c82783beade797d550a84608961` |

`tools/p6h_compare.py` writes **only** `results/p6h_comparison.json`. It reads every other file. Its
output is written once, after `fsync`, and it refuses to produce a comparison at all if §2's pipeline
validation fails.

### 7.1 Budget

| item | sampler wall-clock |
|---|---|
| Arm E, two chains at production counts | 259.78 s |
| calibration, short (two invocations, 3 arms each) | ≈ 22.8 s |
| Arm D production replay, one chain — **run twice**, §5 | 172.73 s + 172.69 s |
| **total** | **≈ 628 s of the 900 s allowed** |

Max 2 concurrent workers (the two chains), as permitted. No sweep count was increased anywhere.
