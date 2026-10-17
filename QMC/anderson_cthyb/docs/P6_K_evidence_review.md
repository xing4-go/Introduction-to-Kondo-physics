# P6-K Task 1 and Task 2 — Evidence review, and the tail's contribution to `M_loc²`

**Stage:** P6-K, Tasks 1 and 2.
**Date:** 2026-10-13.
**Authorization:** "Execute P6-K only. No new Monte Carlo sampling. Do not execute S5′ pilot,
multi-chain production validation, or P7 scans. Stop at the P6-K decision gate."
**Status of this document:** analysis. No sampler was constructed, no seed drawn, no Hamiltonian
touched. Every number below is re-derived from artifacts already on the record.

This document does two things. Task 1 asks what the four accepted stages actually established about
the observable, separating six properties that earlier documents sometimes ran together. Task 2
asks the question P6-J deliberately left open: how much of `M_loc²` lives in the rare
high-expansion-order tail, and could a sampler that never visits it give the wrong number?

Two things emerged that were not known when P6-J closed. Both are reported as findings, not as
verdicts on earlier stages:

1. **The rare tail's direct contribution to the observable is bounded and small** — and it is
   *bounded by measurement*, not asserted from rarity. Section 4.
2. **The only existing multi-point `M_loc²` data in the repository is unusable.** The P6-C/E1 scan
   violates the model's exact spin symmetry at 5.6–7.3σ and disagrees with the accepted point by
   4.5σ on `M_loc²` at the one parameter set where both exist. Section 5. This was not the intended
   subject of Task 1; it appeared while checking the P6-C/E1 files against the accepted ladder, and
   it changes what "the map" can be said to rest on.

No frozen verdict is relabelled. P6-H remains **FAIL at C2**. P6-I remains **FAIL at S5**. P6-J
remains **INCONCLUSIVE at Q3, STOP**. Section 3 states for each of the six properties whether it is
demonstrated, and where it is not, exactly what remains open.

---

## 1. Scope and standing

### 1.1 The observable

The project's primary observable is the local-moment formation probability

```
M_loc²  =  P_single  =  l_single / beta,      l_single = l_up + l_dn - 2 l_up_dn
```

which is the measurement-averaged `(n_up - n_dn)²` on the impurity. It is computed from the
measured `l_single`, never reconstructed from `n` and `D_occ`; the identity
`l_single = l_up + l_dn - 2 l_up_dn` is *checked* instead, and holds with maximum absolute residual
**0.0** on both arms (exact in floating point, all 32 000 measurements). The same identity at the
level of means, `M_loc² = n_up + n_dn - 2 D_occ`, also holds exactly on both arms.

| quantity | value |
|---|---|
| ED oracle `M_loc²` | `0.2936310544579852` |
| oracle source | `docs/P6_E2_ed_oracle.json` (`M_loc²` and `four_sz2` agree to the last digit) |
| production point | `x = 1`, `y = 6`, `eps_d = -6`, `U = 6`, `gamma = 1`, `D = 10`, `beta = 10` |
| bath | `n_bath = 4`, `amplitude = 2.0`, `p_complement = 1.0` |
| lattice | `n_tau = 128`, `h = 0.078125` |
| exposure | `n_therm = 3000`, `n_meas = 16000` per chain, `measure_every = 1`, **2 chains per arm** |
| arms | **D** = `SplitMergeSampler` (`M1_REPEATS = 3`); **E** = `ArmE(SplitMergeSampler)` (`M1_REPEATS = 1`, M4 appended) |

The oracle is the τ-continuum answer for the *same* four-level flat-band bath, at the same `beta`
and the same normalisation. The comparison against it therefore tests the imaginary-time lattice
and the sampler, and nothing else — the `n_bath = 4` truncation is shared by both sides and is
invisible to it (section 3.2).

### 1.2 What this stage did not do

No sampling. No S5′ pilot. No multi-chain production run. No P7 scan. The selected next experiment
is designed in `docs/P6_K_decision_report.md` and **not launched**, per the authorization.

### 1.3 Inputs

| artifact | bytes | sha256 |
|---|---|---|
| `results/p6g_ladder_armD_ntau128.npz` (arm D) | 1 795 522 | `37eabf5c98546605…` |
| `results/p6h_arm_e_ntau128.npz` (arm E) | 84 668 | `ea7cd5a19bb52496…` |
| `results/p6g_ladder_armD_ntau{32,64}.npz` | 1 795 522 each | `193178e7…`, `7b965991…` |
| `results/p6g_ladder_armC_ntau{32,64,128}.npz` | 1 795 522 each | `d1133395…`, `2e28c6f4…`, `3da714fa…` |
| `results/p6_e1_x{0,0.25,0.5,1}_y{1,3,6}.npz` | — | section 5 |
| `src/statistics.py` (frozen estimator) | — | used through `estimate()` |

Full hashes, including the P6-C/E1 files, are in `results/p6k_evidence.json` under `inputs`,
`ladder_inputs` and `e1_inputs`. The analysis tool is `tools/p6k_evidence.py`; it is reproducible
(`python tools/p6k_evidence.py`), and its output is deterministic apart from the `created_utc`
field. Its recomputation reproduces the published P6-G arm D ladder value `0.292842` and the
published P6-H pooled arm D error to three digits, which is the cross-check that it is reading the
same objects the earlier stages read.

---

## 2. How errors are computed here

Every mean and error in this document goes through `statistics.estimate`, the repository's frozen
estimator, so the two conditions of the frozen spec are enforced by the same code the production
pipeline uses:

* **§7.3** the Sokal window must satisfy `W <= N/10`;
* **§7.4** the binning error and the `tau_int` error must agree within 20 %, else the run is flagged
  `INSUFFICIENT` rather than reported with the smaller of the two.

`estimate()` returns `max(error_tau, error_binning)` and the `status` flag. Where this document
quotes a **second**, differently-justified error — the chain-to-chain scatter — it is reported
beside the first and never averaged into it. That distinction is the substance of section 3.3.

The observable is a mean of a per-measurement series, so `M_loc² = sum(l_single)/(N·beta)`. When
section 4.2 deletes the tail and re-measures, it re-estimates over the *remaining* measurements —
it does not scale the numerator alone — because deleting measurements removes them from the
denominator too.

---

## 3. Task 1 — the six properties, demonstrated or not

### 3.1 Physical-distribution correctness

**Demonstrated, within a stated scope.** Four independent statements support it, and one
counter-example shows the checks are not vacuous.

| check | arm D | arm E |
|---|---|---|
| defining identity `l_single = l_up + l_dn − 2·l_up_dn` | residual `0.0` | residual `0.0` |
| `⟨sign⟩` (no negative weights) | `1.0` exactly, all 32 000 | `1.0` exactly, all 32 000 |
| spin symmetry `n_up − n_dn` | `+0.003477`, **0.391σ** | `+0.002861`, **0.302σ** |
| order symmetry `⟨k_up⟩ − ⟨k_dn⟩` | `+0.2070`, **0.766σ** | `+0.1678`, **0.561σ** |
| ED agreement (accuracy, section 3.2) | `−0.180σ` | `+0.848σ` |

The spin-symmetry checks are the strongest of these and cost nothing: the Hamiltonian has no field,
so `⟨n_up⟩ = ⟨n_dn⟩` **identically**, and any resolved asymmetry is a statement about the sampler
rather than about physics. Both arms pass at well under 1σ on both spins and on the expansion
order. The counter-example is the P6-C/E1 scan, which fails this same check at **−5.64σ**
(section 5) — so the check discriminates.

**Not demonstrated:** that the sampler's stationary distribution equals the target distribution in
the *joint* high-order tail. That is the S5/S5′ question, and it remains open (section 3.5). The
per-spin `k = 0` sectors are also thin enough that no R3-compliant claim can be made about them
(section 3.4).

### 3.2 Observable accuracy

| | value | error | Δ vs ED | z | relative |
|---|---|---|---|---|---|
| arm D pooled | `0.292842` | `0.004386` | `−0.000790` | `−0.180` | `−0.269 %` |
| arm E pooled | `0.297883` | `0.005011` | `+0.004252` | `+0.848` | `+1.448 %` |
| D minus E | `−0.005041` | `0.006659` | — | `−0.757` | — |
| ED oracle | `0.2936310544579852` | — | — | — | — |

Both arms agree with the matched ED oracle, and with each other, well inside 1σ. The identity at
the level of means holds exactly. The `n_bath = 4` truncation contributes a **+0.452 %** shift on a
`U = 0` occupation (P6-G) that the oracle *shares*, so it is invisible to this comparison; it is a
ladder-only systematic, and it is point-untested.

**Demonstrated for this point at this lattice.** Not demonstrated: the same accuracy at any other
point of the intended map — because no other point has validated data (section 5).

### 3.3 Statistical convergence

Per-chain, from `statistics.estimate`:

| arm | chain | `M_loc²` | error | `tau_int` | window | `N/10` | status | binning/tau gap |
|---|---|---|---|---|---|---|---|---|
| D | ch0 | `0.283529` | `0.005749` | 5.07 | 31 | 1600 | **OK** | 0.0 |
| D | ch1 | `0.302154` | `0.006255` | 4.81 | 29 | 1600 | **OK** | 0.0 |
| E | ch0 | `0.296587` | `0.006385` | 5.77 | 35 | 1600 | **OK** | 0.0 |
| E | ch1 | `0.299178` | `0.006907` | 7.25 | 44 | 1600 | **OK** | 0.0 |

All four chains pass both spec conditions, with the Sokal window at 1.8–2.8 % of its 10 % ceiling.
Pooled: `tau_int` 4.98 (D) / 6.33 (E); `N_eff` **3210** (D) / **2527** (E) out of 32 000. In all
four chains the reported error *is* the binning error, i.e. the `tau_int` route gave the smaller
value and the spec's "report the larger" rule is doing real work.

**But the convergence diagnostics do not test independence between chains, and that is where the
two arms differ sharply:**

| | chain values | gap | gap pull | `chi²(1)` | `p` | scatter-SE / `tau_int`-SE |
|---|---|---|---|---|---|---|
| **D** | `0.283529`, `0.302154` | `−0.018625` | **−2.192** | **4.806** | **0.0284** | **2.12** |
| **E** | `0.296587`, `0.299178` | `−0.002591` | −0.275 | 0.076 | 0.783 | 0.26 |

Arm D's two chains differ by 2.19σ on the primary observable while each chain individually passes
its own autocorrelation checks. Arm E's chains agree to 0.28σ. With two chains, a scatter estimate
has ~1 degree of freedom and cannot itself be trusted in either direction — but the *observed* gap
is what it is, and the honest reading is that **the reference arm is the one whose two chains
disagree on the observable.** This is the same tension P6-G recorded as `chi²/dof = 4.71` on arm D
and P6-H recorded as C3 failing arm D (pull 2.185) while passing arm E; it is reproduced here from
the raw per-measurement arrays.

**Consequence for every error quoted above:** if arm D's chain gap is signal rather than noise, the
`tau_int`-based error `0.004386` understates the true error on arm D's mean by a factor near 2.1,
i.e. `~0.0093`. Nothing in this document chooses between those two readings; section 5 of the
decision report makes the choice a gate rather than a judgement call.

### 3.4 Sector accessibility and residence times

Per-spin `k = 0` sectors, pooled over both chains (32 000 measurements per arm); "exc" counts
maximal excursions, which is the R3-compliant unit:

| arm | spin | `full` (k=0, l>0) | `empty` (k=0, l=0) | `mixed` (k≥1) |
|---|---|---|---|---|
| D | up | 513 meas / **37 exc** | 7 meas / 6 exc | 31 480 meas |
| D | dn | 449 meas / **31 exc** | 4 meas / 3 exc | 31 547 meas |
| E | up | 223 meas / **14 exc** | 3 meas / 2 exc | 31 774 meas |
| E | dn | 334 meas / **25 exc** | **0 meas / 0 exc** | 31 666 meas |

**Demonstrated:** the `mixed` sector — the one the observable actually needs — is 98.3–99.3 % of all
measurements on every chain, and `l_single = 0` occurs **0 times** in 64 000 measurements, as it
must if the joint `k = 0` state is never occupied. Per-spin `full` is reachable on both arms and
both spins at ≥14 excursions, so it is above the R3 floor.

**Not demonstrated, and structurally so:** the per-spin `empty` sector is at 0–7 measurements
(0–6 excursions) on both arms — below any defensible floor — and **arm E never occupies the
`empty` dn sector at all** (0 in 32 000). Any statement about the empty sector is unavailable on
this data.

**The joint table is the wrong convention and should not be a gate.** The joint `k = 0` count
(`k_up = k_dn = 0`, i.e. both spins simultaneously event-free) is **0 in 32 000 on both arms** —
this reproduces P6-H's C2 failure exactly. But it is not a sampler property at this lattice: the
same count on the *existing* ladder is

| `n_tau` | 128 | 64 | 32 |
|---|---|---|---|
| arm D joint-`k=0` occupancy | **0 / 32 000** | 28 / 32 000 | 270 / 32 000 |
| max total order | 18 | 15 | 11 |

The joint `k = 0` sector is populated by the lattice, not by the sampler: at `n_tau = 32` it is
visited 270 times, at 128 never. A criterion that requires the sampler to visit it at `n_tau = 128`
is therefore testing the imaginary-time discretisation, not the ergodicity of the moves — which is
exactly the reason the joint table failed the *accepted* arm D reference in P6-H. This is a
quantitative statement of the same conclusion P6-H reached qualitatively, and it does **not**
relabel P6-H: P6-H's frozen C2 remains FAIL on its own definition.

### 3.5 Rare-tail agreement

This is the axis on which the accepted record is most negative, and the negativity is about the
*criterion*, not yet about the physics.

| stage | result |
|---|---|
| P6-I | **FAIL at S5** (order coverage). S1–S4, S6 PASS. The frozen §4.1 escape law was falsified. |
| P6-J | **INCONCLUSIVE** at Q3. S5 reproduces exactly (FAIL on `dn`), from **2 excursions out of 56** above `k ≥ 10`, one per arm on opposite spins. S5's size is **0.750** measured (27/36 exchangeable assignments), against a nominal 0.05. |
| P6-J | The evidence does **not** distinguish the arms at any honest unit: at `T = 11, dn` the measurement-level Fisher `p` is `5.04e-11` while the chain-level Welch `p` is `0.531`. Effective sample size is ambiguous by four orders of magnitude (32 000 / ≈450 / 16 / 2). |

**Not demonstrated:** that the two arms agree in the tail; that they disagree in the tail in any
way the observable can feel. Section 4 supplies the second half of that sentence with numbers.
Section 4.4 adds a fact neither P6-I nor P6-J could see: the tail's *existence* is a function of
`n_tau`, so a per-spin threshold calibrated at one lattice has no meaning at another.

### 3.6 Computational efficiency

| | arm D | arm E | ratio |
|---|---|---|---|
| `N_eff` per measurement | 0.1003 | 0.0790 | 0.79 |
| seconds per **independent sample** | 0.0183 s | 0.1028 s | **5.61×** |
| P6-H C7's frozen metric, `η = N_eff` per scored proposal | — | — | **1.1875** |
| P6-H measured session factor | — | — | **5.85×** |
| per-sweep wall time (P6-H calibration) | 3.005 ms | 6.963 ms | 2.32× |

**Demonstrated:** arm E costs more per unit of statistical information than arm D on every
wall-clock measure, while its `η` per scored proposal is 18.75 % *better*. P6-I already recorded
that these two metrics point in opposite directions; nothing here resolves that, and it is the
reason efficiency is proposed as a reported diagnostic rather than a gate in
`docs/P6_K_production_criteria.md`. The session factor (5.85×) is as large as the arm difference,
so a single session's timings cannot separate the two arms at all.

### 3.7 Task 1 summary

| property | status at (1,6), `n_tau = 128` | what remains open |
|---|---|---|
| physical-distribution correctness | **demonstrated** (identity exact, `⟨sign⟩ = 1`, symmetry ≤0.4σ) | the joint high-order tail; the `empty` sector |
| observable accuracy | **demonstrated** (D `−0.18σ`, E `+0.85σ` vs ED; D vs E `−0.76σ`) | any other point; the bath-truncation and lattice-shift systematics |
| statistical convergence | **partly** — all chains `OK` on both spec conditions | chain-to-chain independence: arm D's gap is 2.19σ, scatter/`tau_int` = 2.12 |
| sector accessibility | **partly** — `mixed` and per-spin `full` reachable | per-spin `empty` below floor; joint `k=0` is lattice-controlled, not a sampler property |
| rare-tail agreement | **not established** — P6-I FAIL, P6-J INCONCLUSIVE | whether it matters for `M_loc²` → section 4 |
| computational efficiency | **demonstrated as a measurement**, not as a property | which metric governs; session factor dominates |

---

## 4. Task 2 — does the rare expansion-order tail matter for `M_loc²`?

The authorization is explicit: "Do not assume that rare tails are irrelevant solely because they are
rarely visited." So the tail is not dismissed. It is *measured*, five ways, from the stored
per-measurement `(k_up, k_dn, l_up, l_dn, l_up_dn, l_single)` arrays. The natural order variable for
the observable is the **total** order `ktot = k_up + k_dn` (the determinant size), whose mean is
8.58 (D) / 8.90 (E); P6-J's per-spin thresholds are reported too, for continuity.

### 4.1 The decomposition — how much of `sum(l_single)` the tail carries

`M_loc² = sum(l_single)/(N·beta)`, so a set of measurements carrying a fraction `s` of
`sum(l_single)` is the natural first measure of its influence.

| threshold | arm | measurements | excursions | share of `sum(l_single)` | mean `l_single` in tail | / mean outside | Δ`M_loc²` if never visited | in σ |
|---|---|---|---|---|---|---|---|---|
| `ktot ≥ 12` | D | 4 582 | 181 | 15.28 % | 3.125 | 1.079 | `−0.003289` | −0.750σ |
| `ktot ≥ 12` | E | 4 967 | 243 | 16.55 % | 3.176 | 1.080 | `−0.003630` | −0.724σ |
| `ktot ≥ 14` | D | 1 324 | 75 | 4.66 % | 3.298 | 1.132 | `−0.001594` | **−0.364σ** |
| `ktot ≥ 14` | E | 1 058 | 68 | 3.58 % | 3.222 | 1.085 | `−0.000830` | **−0.166σ** |
| `ktot ≥ 16` | D | 304 | 14 | 1.09 % | 3.358 | 1.148 | `−0.000412` | **−0.094σ** |
| `ktot ≥ 16` | E | 37 | 4 | 0.13 % | 3.364 | 1.129 | `−0.000045` | **−0.009σ** |
| `ktot ≥ 18` | D | 23 | 2 | 0.10 % | 4.147 | 1.417 | `−0.000088` | −0.020σ |

Two facts stand out:

* **The direction is known.** High-order configurations carry *more* single occupancy than typical
  ones (ratio 1.08–1.42), and the trend is non-monotonic — `mean l_single` dips to 2.80 around
  `ktot = 6–8` and rises to 4.15 at `ktot ≥ 18`. A sampler that never visited the tail would
  therefore *under*-estimate `M_loc²`, i.e. err in the direction **opposite** to both the
  coarse-lattice bias in P6-G (which raises `M_loc²`) and the P6-C/E1-era failure (which also raises
  it). The linear correlation is negligible (`r(ktot, l_single) = +0.007` arm D, `−0.027` arm E),
  which is why the induced bias is small even where the share is not.
* **The share overstates the bias by roughly 8×.** Deleting everything at `ktot ≥ 14` removes 4.66 %
  of the numerator but moves `M_loc²` by only 0.54 %, because the deleted measurements also leave
  the denominator and the surviving distribution has a lower mean. The numerator share is therefore
  a *conservative* proxy — a useful fact when it is the only quantity available.

### 4.2 The truncation experiment, stated as a bound

The bound is what can be said without assuming anything about what a failing sampler would do
instead. If a sampler never visited the tail, section 4.1's column 8 is the induced bias **on the
assumption that the rest of the distribution is unchanged**:

> **Deleting every measurement at or above twice the mean expansion order (`ktot ≥ 16`, 14 and 4
> excursions respectively) changes `M_loc²` by 0.09σ (arm D) and 0.01σ (arm E) — under 0.14 % of
> the observable, against statistical errors of 1.50 % and 1.71 %.**
>
> **Deleting the much larger `ktot ≥ 14` set (75 and 68 excursions, ~4 % of the numerator) changes
> it by 0.36σ and 0.17σ.**

For scale, P6-J's S5 clauses test per-spin thresholds `k ≥ 8…12`. At `n_tau = 128` those sets carry
`0.03 %` to `1.18 %` of `sum(l_single)` per spin — at or below the resolution of the observable
itself. The full per-spin table is in `results/p6k_evidence.json` under
`8_tail_propagation.per_spin`.

### 4.3 The perturbation test — the indirect route, and why it stays open

Section 4.2 bounds the *direct* route: it re-weights the measurements that exist. The indirect
route — a sampler whose tail deficit is correlated with a mis-weighting elsewhere, so that the
undisturbed part of the distribution is *also* wrong — is not bounded by truncating this data. The
only existing handle on it is to ask whether the occupation *after* a tail excursion differs from
the occupation elsewhere:

| arm | `T` | excursions | window (meas) | window (meas) after | `Δl_single` | pull | status |
|---|---|---|---|---|---|---|---|
| D | `ktot ≥ 14` | 75 | 20 | 1 500 | `+0.0019` | `+0.020` | INSUFFICIENT |
| E | `ktot ≥ 14` | 68 | 20 | 1 360 | `+0.3211` | `+0.880` | INSUFFICIENT |

**No resolved post-excursion perturbation.** Arm D's difference is zero to two decimals; arm E's is
+0.32 in `l_single` at 0.88σ, and both window means are flagged `INSUFFICIENT` by the frozen
estimator — the windows are too short and too few for their own error estimate to be trusted. The
threshold is chosen as the largest with ≥20 excursions precisely so the window mean is not built
from a handful of correlated stretches; even so the test has no power here.

**So the honest statement of Task 2's limitation is bounded on one side only.** The direct
contribution is measured and small. The indirect contribution is *neither measured nor excluded* —
the existing data cannot do it, and P6-J's excursion census (2 excursions out of 56 above `k ≥ 10`
for the per-spin statistic) says why: the events are too few to condition on. This is a limitation
of the evidence, not a licence to assume the tail is irrelevant, and it is the reason the production
protocol in `docs/P6_K_production_criteria.md` does not gate on the tail but *does* require the
order summary to be reported with every point.

### 4.4 The tail is lattice-bound, so a tail threshold cannot travel

The maximum attainable expansion order scales with `beta/h = n_tau`. Measured on the existing
ladder:

| `n_tau` | 32 | 64 | 128 |
|---|---|---|---|
| max total order, arm D | 11 | 15 | 18 |
| max total order, arm C | 11 | 13 | 19 |
| `ktot ≥ 14` share, arm D | **0.0 %** | 0.13 % | 4.66 % |
| `ktot ≥ 16` share, arm D | **0.0 %** | **0.0 %** | 1.09 % |
| max per-spin order, arm D | ~6 | ~8 | 11–12 |

At `n_tau = 32` the set `ktot ≥ 14` **does not exist**, and at 64 it is 28× smaller than at 128. A
per-spin threshold of `k ≥ 8` — the lowest P6-J tested — is near the *maximum* order at `n_tau = 64`
and above it at 32. Consequences:

1. A tail criterion calibrated at one lattice is not a criterion at another; it is either vacuous
   or impossible. Any future validation that mixes lattices must fix `n_tau` first.
2. Conversely, an apparent improvement in tail coverage between two runs at different lattices is
   not evidence about the sampler at all.
3. The lattice ladder in P6-G (which is what makes the h-bias visible) therefore must be reported
   *with* its order summary; otherwise the same confusion is available one level up.

### 4.5 What Task 2 does and does not establish

**Established:** at the production point, at `n_tau = 128`, on two independent arms with 32 000
measurements each, the rare high-order tail's *direct* contribution to `M_loc²` is bounded by
**0.09σ** above twice the mean order, with a *known sign* (under-visiting lowers `M_loc²`); and the
numerator share is a conservative 8× over-estimate of the induced bias.

**Not established:** (a) the indirect/ergodicity route (section 4.3); (b) that the same bound holds
at any other point — no other point has validated data (section 5), and the mean total order varies
by a factor 1.5 across the points that do exist; (c) that the bound survives a change of lattice
(section 4.4).

---

## 5. Cross-era check — the P6-C/E1 scan is not usable, and that is a finding

While preparing the (unauthorized) idea of using the P6-C/E1 runs to ask whether the tail's share is
point-dependent, the five files were checked against the one parameter set where they overlap with
the accepted record. The check failed. It is reported here because it changes what can be claimed
about the map, and because the failure mode is exactly the one this stage exists to prevent.

**The model is identical.** `results/p6_e1_x1_y6.json` records `D = 10`, `U = 6`, `eps_d = -6`,
`gamma = 1`, `beta = 10`, `n_bath = 4`, `bath = flat_band_discretisation(D=10.0, Gamma=1.0, N_b=4)`,
`amplitude = 2.0`, `p_complement = 1.0`, `n_therm = 3000`, `n_meas = 16000`, `measure_every = 1` —
every parameter of the production point. The only differences are `n_tau = 64` instead of 128, and
which source tree produced the file. At `n_tau = 64` the P6-G ladder has an arm D rung, so the two
eras can be compared point for point:

| quantity | P6-C/E1 era (`n_tau = 64`) | P6-G ladder arm D (`n_tau = 64`) | difference | z | relative |
|---|---|---|---|---|---|
| `n_up` | `0.719444 ± 0.028415` | `0.833249 ± 0.006790` | `−0.113805` | **−3.90σ** | −13.7 % |
| `n_dn` | `0.911961 ± 0.018919` | `0.846945 ± 0.006529` | `+0.065016` | **+3.25σ** | +7.7 % |
| `D_occ` | `0.637159 ± 0.010207` | `0.686704 ± 0.004693` | `−0.049545` | **−4.41σ** | −7.2 % |
| `M_loc²` | `0.357088 ± 0.010264` | `0.306786 ± 0.004599` | `+0.050302` | **+4.47σ** | +16.4 % |

The disagreement is not a convergence subtlety — it is a violation of an exact symmetry of the
model:

| | `n_up` | `n_dn` | asymmetry | pull |
|---|---|---|---|---|
| P6-C/E1 era | `0.7194` | `0.9120` | `−0.1925 ± 0.0341` | **−5.64σ** |
| P6-G ladder arm D | `0.8332` | `0.8469` | `−0.0137 ± 0.0094` | −1.45σ |

Both chains of the E1 run show the same-direction asymmetry (`ch0` `−0.238`, `ch1` `−0.148`), and the
E1 file's **own stored estimates** already flag it: `n_up`, `n_dn`, `chi_loc`, `order_up` and
`order_dn` are all recorded `INSUFFICIENT`, with `tau_int` of 141, 214, 187, 588 and 1664
measurements — 10× to 100× the accepted ladder's 5–15. Its `M_loc²` is recorded `OK` (and equals
`0.357088`, reproducing my recomputation to all printed digits, so this is not a re-analysis
artefact).

**What this establishes, and what it does not.**

* It establishes that **the only multi-point `M_loc²` data in the repository cannot be used** — not
  for the map's range, not for the tail's point-dependence, not as a prior. The consequence for
  Task 2 is stated as a limitation in §4.5(b): the point-dependence of the tail's share is
  *unmeasured*, which is a stronger reason not to assume a tail criterion transfers between points
  than any statement about the tail's size at (1,6).
* It establishes that the era's defect is visible in a **physical observable** — an exact symmetry
  violated at 5.6σ — not only in a proposal-rate diagnostic. The direction is coherent with the
  P6-C/E2-F finding (a deficit of proposals from the `full` sector would leave `D_occ` low and
  `M_loc²` high, which is what is seen: `D_occ` low by 7.2 %, `M_loc²` high by 16.4 %).
* It does **not** attribute the cause. The sampler class is not recorded in the E1 JSON — the file
  names a `src/sampler.py` hash and `moves_all_proposing: true` and nothing else — so the causal
  link to the later-diagnosed defect is a consistency, not a proof. This unrecorded-identity problem
  is the reason `docs/P6_K_production_criteria.md` proposes provenance as a mandatory gate.
* It does **not** relabel anything. P6-C/E2-F was already INCONCLUSIVE and its E2 decision rule was
  superseded by P6-G. Nothing frozen changes.

---

## 6. Known limitations of this review

1. **One point.** All statements about the observable, its error and its tail are at (1,6),
   `n_tau = 128`. The map's content is point-dependence, and no other point has validated data
   (section 5).
2. **Two chains.** The chain-consistency statements have ~1 degree of freedom. Arm D's 2.19σ gap is
   a real observation about these two chains; whether it is a sampler property or a fluctuation
   cannot be decided at `m = 2`, and the power to detect over-dispersion at `m = 2` is 0.20
   (decision report, section 2).
3. **The lattice bias's point-dependence is unknown.** P6-G measured it at one point deliberately.
   Nothing here extends it, and it is the largest unquantified systematic in the error budget.
4. **The bath truncation is invisible to the ED comparison** (`n_bath = 4` is shared by sampler and
   oracle). Its +0.452 % is quoted from P6-G at one point and is not independently re-derived here.
5. **The tail's indirect route is not tested.** Section 4.3, and it is a limitation of the data, not
   a finding of absence.
6. **`tau_int` is fragile for near-degenerate observables.** P6-J recorded windows of 0–67 out of
   32 000 with entries on the 0.5 floor; the E1 `order_dn` window is 4 141, i.e. 12.9 % of its chain
   and over the §7.3 ceiling. Convergence flags are load-bearing in section 3.3 and are only as good
   as the window.
7. **This review cannot see the bath or the lattice at other points**, so it cannot say whether the
   ≈+4.8 % lattice shift at `n_tau = 64` is constant across the map.

---

## 7. Sources

* `results/p6k_evidence.json` (this review's numbers, sections 1–13) — `tools/p6k_evidence.py`.
* `results/p6g_ladder_arm{D,C}_ntau{32,64,128}.npz` — the lattice ladder, P6-G.
* `results/p6h_arm_e_ntau128.npz`, `results/p6g_ladder_armD_ntau128.npz` — the two accepted arms.
* `results/p6_e1_x{0,0.25,0.5,1}_y{1,3,6}.{npz,json}` — the P6-C/E1 scan (section 5).
* `docs/P6_G_*.md`, `docs/P6_H_criteria.md`, `docs/P6_I_*.md`, `docs/P6_J_*.md` — the accepted
  stages, quoted and not edited.
* `src/statistics.py` — the frozen estimator and the §7.3/§7.4 conditions.
* `docs/P6_E2_ed_oracle.json` — the ED oracle.
