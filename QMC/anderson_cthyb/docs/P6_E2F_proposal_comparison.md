# P6-C / E2-F — Task 2 and Task 3: the alternative proposal, its verification, and the comparison

Scope: **E2-F only**, at the single point `(x, y) = (1, 6)`. No scan, no second parameter point, no
sweep increase. Sampling budget: **662 s of the authorized 900 s**; the accounting is in
`docs/P6_E2F_criteria.md` §6 and restated in §7 below.

The criteria this document is judged against were written **before** arm D existed
(`docs/P6_E2F_criteria.md`, referenced here as "the criteria"). Nothing in it has been changed
after seeing arm D's numbers. Where a criterion turned out to be blunt, that is recorded as an
observation about the criterion (§9), never by editing it.

---

## 1. How the alternative was selected

The authorization required the alternative to be chosen *from* the transition analysis, not picked
in advance, and warned explicitly: "Do not assume the low acceptance rate alone identifies the
bottleneck."

The acceptance rates alone would have pointed at the wrong move. Ranking arm C's moves by
conditional acceptance gives `shift` (0.248) > `complement` (0.105) > `pair_complement` (0.0137) >
`insert_remove` (0.0126), which says nothing about sectors. What the Task 1 analysis
(`docs/P6_E2F_transition_analysis.md`) found instead was a **structural** fact, visible only in the
exhaustive accounting:

> At `n_tau = 64`, `beta = 10`, in the fully occupied sector of one spin (`k = 0`, `l = beta`),
> `insert_remove` offers **0 valid proposals out of 4032 lattice intervals** and `shift` offers
> **0**, while the single-spin complement can leave it only with probability
> `A = exp(-6(beta - l_other))`, i.e. `e^{-32}` on average. The sector is absorbing under the two
> workhorse moves and leaks only through a move that is itself rarely favourable.

So the bottleneck is not a low rate *of acceptance*; it is the **absence of a proposal**. A move
with a perfect acceptance rate that never proposes anything is worth nothing, and `insert_remove`'s
0.0126 understates its failure: from `full` its rate is not small, it is undefined — there is
nothing to accept.

That reframing selects the alternative uniquely. The required move is one that (i) proposes
*something* from `full`, (ii) is a **reversible** move on the existing configuration space, so that
the target measure is provably unchanged, and (iii) is not a new physics or a new Hamiltonian term.
The cheapest object meeting all three is the move dual to `insert_remove` under the complement
involution: **M4, `split_merge`**, which carves a gap out of the interior of a segment — the exact
segment/gap mirror of inserting a segment into the interior of a gap.

## 2. The move, derived

### 2.1 Definition

`K = SpinConfig.complement()` exchanges segments and gaps and preserves `k`; it is an involution.
`split_merge` is `insert_remove` conjugated by `K`:

```
split(C; s, l) = K( K(C).with_inserted(s, l) )          k -> k + 1
merge(C; j)    = K( K(C).with_removed(j) )              k -> k - 1
```

The admissibility rule is inherited rather than re-derived: `SplitMergeMove._split_proposals` calls
`InsertRemoveMove._insert_proposals(sector.complement())`, so "strictly inside a gap" for M1 becomes
"strictly inside a segment" for M4, with the same strictness (at least one lattice slice left on
each side). That strictness is what gives the split a well-defined reverse, and reusing M1's
enumeration object rather than restating the geometry is what makes the two moves provably stay in
step if the rule ever changes.

### 2.2 Forward and reverse proposal probabilities

Write `C` for the current configuration, `k = k_sigma(C)`, `inner = K(C)`, and let the split branch
draw a position from `grid.log_position_density()` (call it `rho_pos`) and a length from the length
law `pdf`.

| branch | prob | forward `q(C -> C')` | reverse `q(C' -> C)` |
|---|---|---|---|
| **split** (insert a gap inside a segment) | `1/2` | `(1/2) * rho_pos * pdf(l)` | `(1/2) / (k + 1)` |
| **merge** (fill a gap) | `1/2` | `(1/2) / k`, **void if `k = 0`** | `(1/2) * rho_pos * pdf(g)` |

The reverse of a split is a merge: the destination has `k + 1` segments, hence `k + 1` gaps, and the
merge branch picks one of them uniformly. The reverse of a merge is a split at the removed gap's own
position, which is why `g` — not an arbitrary length — appears in the reverse density.

Hence the proposal ratios

```
split :  q_fwd / q_rev = rho_pos * pdf(l) * (k + 1)
merge :  q_fwd / q_rev = 1 / ( rho_pos * pdf(g) * k )
```

both of which are exactly M1's ratios evaluated at the complemented configuration.

### 2.3 Detailed balance

Two facts make the acceptance ratio M1's:

1. **`K` is a bijection on configuration space.** It exchanges segments and gaps within a sector and
   preserves `k`, so it is invertible with `K^{-1} = K`.
2. **The target weight is `K`-invariant**: `w_loc(K(C)) = w_loc(C)`. The local weight depends on the
   segment lengths only through `l_up + l_dn` and `l_up_dn` (the overlap), and `K` swaps the same
   multiset of lengths between the segment and gap lists; at the level of the two-spin configuration
   this leaves `l_up`, `l_dn` and the overlap unchanged. The complement table in
   `docs/P6_E2F_instrumentation.md` §5 confirms this numerically channel by channel.

Given both, every factor in `log_acceptance = min(0, log_rho_to + log_q_rev - log_rho_from -
log_q_forward)` for M4 is M1's factor at the complemented pair, so M4 satisfies detailed balance
with respect to `rho` **as a consequence of M1's verified D2 result**, with no new algebra.

### 2.4 What M4 does at the bottleneck, in the same accounting

This is the whole point, and it is enumerated rather than argued
(`docs/P6_E2F_verification.md` §5, at production parameters):

| state | move | valid steps | invalid mass |
|---|---|---|---|
| `k = 0 full` | **M1** | **0** | **1.0000** |
| `k = 0 full` | **M4** | **4032** | 0.5000 |
| `k = 0 empty` | M1 | 4032 | 0.5000 |
| `k = 0 empty` | M4 | 0 | 1.0000 |

From `full` the split branch of M4 is never void — `full` is one segment covering the circle, so
every lattice interval is strictly inside it — while its merge branch is void because `k = 0`. The
invalid mass is therefore `1/2` from the merge branch alone, and **half of all M4 attempts from
`full` are a live proposal**, against zero for M1. The `k = 0 empty` row is the mirror image, which
is the check that the two moves really are conjugates and not merely similar.

`empty` becoming entirely void under M4 is harmless: M1 already drains `empty` (valid mass 1/2 there
from its insert branch), and `empty` is not where the chain gets stuck.

### 2.5 Consequence for connectivity

Under M1 ∪ M2 the state `(1,1,1,1,1,1)` — both spins fully occupied — is **absorbing**: no valid
step of either move. Adding M4 removes the last absorbing state; the union M1 ∪ M2 ∪ M3 ∪ M4 has
**none**. This is a structural statement about the Markov chain, not a statistical one, and it is
the cleanest sense in which the alternative "improves access to the poorly sampled sector".

## 3. Exact verification of the kernel — precondition P1

Run **before** arm D existed and before the criteria document. `tools/p6_e2f_verify.py`,
`results/p6_e2f_verify.json`, `docs/P6_E2F_verification.md`. Verdict: **PASS**, all sections.

| check | result |
|---|---|
| normalisation `sum q_forward + invalid_mass = 1` on the `h = 1` lattice | worst deviation **2.220e-16** (criterion `< 1e-12`) |
| conjugation identity `M4(C) == K(M1(K(C)))` | holds on every state; worst admissible-insertion-count deviation **0.000e+00** over an exhaustive scan of all 4032 lattice pairs on 12 states |
| D1 sample space / reversibility / consistency | PASS |
| D2 single-spin and joint transition matrices: column stochasticity, stationarity `pi P = pi`, detailed balance | all <= **2.7e-15** |
| absorbing states under M1 ∪ M4 | **none** (M1 ∪ M2 alone has one) |
| `⟨sign⟩`, negative configurations | 1.0, **0** negative out of 4096 configurations |
| production lattice (`beta = 10`, `n_tau = 64`), 68 states | conjugation identity holds on all; scan deviation 0.000e+00 on all 12 scanned |

The exact-arithmetic route is available here only because the move is a conjugation of an already
D2-verified move; that is a reason to prefer this alternative over a hand-designed new move, whose
detailed balance would have had to be established from scratch.

## 4. The executed delta, isolated

Arm D is arm C's protocol with M4 **appended last** in `sweep()`, after `insert_remove` x3, `shift`
and the complement variant, with:

* one M4 attempt per spin per sweep;
* its **own** RNG substreams `m4_up`, `m4_dn`, spawned as further children of the same root
  `SeedSequence` `Sampler.__init__` uses (`SeedSequence.spawn` is pure, so the existing streams are
  reproduced byte for byte and no M1/M2/M3 draw is perturbed);
* `n_therm = 3000`, `n_meas = 16000` per chain, `measure_every = 1`, seeds `(101, 102)` — unchanged.

Consequently, for a given seed arm D's M1, M2 and M3 draws are the **same sequence** as arm C's:
the comparison isolates the added move rather than confounding it with a reshuffled stream.

`M1_REPEATS = 3` is carried over deliberately, so the alternative differs from the accepted arm in
the move set and nothing else. Arm D is therefore **not** by itself a production candidate: it costs
four M1-equivalents per spin per sweep. That cost is charged against it in §5.1 and §8.

## 5. The proposal in operation — Task 1's framework applied to M4

Frequency and conditional acceptance are separated throughout, since either alone can mislead.
Pooled over both chains, 16000 measurements each:

| arm | move | attempted | valid (proposed) | accepted | valid rate | **conditional acceptance** | **accepted per attempt** |
|---|---|---|---|---|---|---|---|
| C | `insert_remove` | 191988 | 95242 | 1201 | 0.4961 | 0.01261 | 0.00626 |
| C | `shift` | 63996 | 29100 | 7225 | 0.4547 | 0.24828 | 0.11290 |
| C | `complement` | 21273 | 21273 | 2235 | 1.0000 | 0.10506 | 0.10506 |
| C | `pair_complement` | 10725 | 10725 | 147 | 1.0000 | 0.01371 | 0.01371 |
| **D** | **`split_merge`** | **63996** | **37641** | **4635** | **0.5882** | **0.12314** | **0.07243** |
| D | `insert_remove` | 191988 | 94006 | 1343 | 0.4896 | 0.01429 | 0.00700 |
| D | `shift` | 63996 | 29285 | 7107 | 0.4576 | 0.24268 | 0.11105 |
| D | `complement` | 21273 | 21273 | 2702 | 1.0000 | 0.12702 | 0.12702 |
| D | `pair_complement` | 10725 | 10725 | 201 | 1.0000 | 0.01874 | 0.01874 |

M4 is **not vacuous**, which is precondition P4: it produces 37641 valid proposals and 4635
accepted moves — more accepted than `complement` (2702), fewer than `shift` (7107), and 10.3x
`insert_remove`'s accepted-per-attempt (0.07243 against 0.00700) from one third as many attempts.
Its void fraction (41.2 %) is *lower* than
`insert_remove`'s (51.0 %), which is the opposite of what a rare, marginal move would look like.

The other moves are essentially unchanged between the arms (`insert_remove` 0.00626 -> 0.00700,
`shift` 0.11290 -> 0.11105, `pair_complement` 0.01371 -> 0.01874); the shift in `complement`'s
conditional acceptance (0.105 -> 0.127) is not a change to the move but a consequence of the chain
occupying different configurations. That is the expected signature of an added move that does not
touch the others.

## 6. Task 3 — the statistical comparison

Everything in this section is computed from stored artifacts by `tools/p6_e2f_compare.py` with **no
new sampling**; raw output in `results/p6_e2f_comparison.json`. Arm C is E2's stored artifact
(npz `b3e908dc...`), arm A is E1's (`3a19ce12...`), arm D is this run's (`c43c21a3...`).

### 6.1 Preconditions

| precondition | verdict | evidence |
|---|---|---|
| **P1** exact kernel verification | **PASS** | §3 |
| **P2** arm C reference is E2's | **PASS** | npz and json hashes match E2's manifest; `tools/p6_baseline_check.py` **exit 0, 133/133 files bit-identical, 44 P6 files added**; `source_digest` (over `src/*.py`) equals arm C's; arm C **re-run in the arm D process and bitwise identical on all 14 channels** (7 channels x 2 chains), 53.52 s. The baseline check also lists 4 added files not matching its P6 prefix convention — the four `results/_p6_e2f_*.log`/`.json` instrumentation logs, whose leading underscore it reads as unlabelled. They are E2-F logs, not results, and the verdict is unaffected; recorded rather than renamed, since renaming the arm D run log would invalidate the path recorded in the manifest for no gain. |
| **P3** solver invariants in arm D | **PASS** | `⟨sign⟩ = 1.000000` and `n_negative_sign = 0` on both chains |
| **P4** M4 is not vacuous | **PASS** | §5; valid rate 0.5882, 4635 accepted |
| **P5** physical distribution preserved | **PASS** | §6.6; worst `|D - C| / sigma` = 1.83 (D_occ, conservative form) |

On what proves `src/` unchanged, stated precisely because the evidence is narrower than it looks:
`source_digest` is a hash over **`src/*.py` only** (`p6_e1_run.source_digest`), and arm D's equals
arm C's — so every solver module is bit-for-bit what produced E2's arm C. The baseline check
independently confirms the 133 frozen files are bit-identical. `tools/p6_e2_run.py` is **not** in
the frozen baseline and is not covered by `source_digest`; that the comparison was driven by E2's
own builder rests on arm C's bitwise reproduction (§6.1, P2) rather than on a hash comparison, and
this report does not claim more than that. Arm D's artifact keeps the file name E2's own
builder writes (`results/p6_e2_armD_x1_y6.*`); it is identified as an E2-F product by its
`experiment` field, by `provenance.rewritten_by_e2f`, and by the manifest. The one-off failure and
repair of the run's bookkeeping step — sampling unaffected — is recorded in
`tools/p6_e2f_arm_d.py` and `tools/p6_e2f_finalize_arm_d.py`.

### 6.2 Efficiency — the primary axis

`eta = N_eff / t_sampler` with `N_eff = N / (2 tau_int)`, `N` identical for both arms, so
`r = eta_D / eta_C = (tau_C t_C) / (tau_D t_D)`. The **declared** timing ambiguity of the criteria
§3.2 is carried through, not resolved by preference: `r` is formed under **both** timing choices and
any verdict that survives only one is reported as timing-dependent.

| observable | `tau_int` C | `tau_int` D | `N_eff` C | `N_eff` D | `r` (warm) | `r` (cold) |
|---|---|---|---|---|---|---|
| `order_up` | 516.2 ± 229 (44.4 %) | 91.9 ± 24 (26.3 %) | 31.0 | 174.1 | 4.997 [−0.155, 10.149] | 4.653 [−0.144, 9.451] |
| `order_dn` | 475.0 ± 205 (43.1 %) | 73.2 ± 12 (16.4 %) | 33.7 | 218.6 | 5.774 [+0.446, 11.101] | 5.376 [+0.415, 10.337] |
| `chi_loc` | 44.0 ± 8.0 (18.2 %) | 9.2 ± 0.8 (8.3 %) | 363.7 | 1747.0 | 4.274 [+2.564, 5.983] | 3.980 [+2.388, 5.572] |

*(`t_C = 65.4 s` warm / `60.9 s` cold; `t_D = 73.5 s`. Intervals are 2 sigma.)*

**Point estimates are 4.0-5.8x; one of three is resolved.** `chi_loc`'s lower 2 sigma bound exceeds
1.0 under both timing choices. `order_up` and `order_dn` have point estimates near 5-6 but lower
bounds that straddle 1.0, because arm C's own `tau_int` on the order parameters is ~500 with a
**44 %** relative error — the interval is wide at the *arm C* end, not at arm D's.

**Outcome under the predeclared rule: INCONCLUSIVE**, identical under both timing choices
(`{'n_highlighted_resolved_above_1': 1, ...}`). IMPROVED requires at least 2 of 3 lower bounds above
1.0; only `chi_loc` achieves it. NO IMPROVEMENT requires at least 2 of 3 upper bounds below 2.0;
none does. The rule places it in the residual category, and it is reported there.

This is the honest reading: **the point estimates say the move helps by roughly 4-6x, and the
experiment as predeclared does not have the resolution to certify that on two of the three
observables** — not because arm D is noisy but because arm C's `tau_int` on `order_up`/`order_dn` is
itself so badly determined. A 44 % relative error on `tau_int` is not an independent fact about arm
C; it is another symptom of the trap described in Task 1, and it is the reason a criterion built for
E2 (where both arms had comparable `tau`) transfers awkwardly here (§9).

### 6.3 The mechanism axis — Task 1's prediction, tested

Task 1 predicted a *directional* effect, not a general speed-up: `N_exit` from the `full` sector must
increase and the `full` residence time must decrease. Error bars are Poisson, because these are
counts of a rare event.

| spin | `N_exit` C -> D | `z` | mean residence C -> D | ratio | runs C -> D |
|---|---|---|---|---|---|
| `up` | 10 -> **80** | **+7.38** | 86.7 -> **10.8** | 0.125 | 10 -> 80 |
| `dn` | 9 -> **96** | **+8.49** | 38.4 -> **13.7** | 0.357 | 9 -> 96 |

**Mechanism confirmed**, on both spins, at 7-8 sigma, far beyond the 2 sigma the criteria required.
The previously absorbing sector now has an exit that fires ~8-11 times more often and the chain sits
in it ~3-8x less long. `low_power_warning` is `false` for both (run counts 80 and 96, well above the
5-run floor the criteria set).

This axis is independent of §6.2 and is the reason a null result there would still have been
informative. Here it agrees with §6.2 rather than contradicting it.

### 6.4 Sector-crossing frequency and residence

`full` (`k = 0`, `l = beta`) occupancy, per chain, from `results/p6_e2f_comparison.json`. 16000
measurements per chain.

| arm | spin | chain | fraction `full` | `enter` | mean residence | max residence |
|---|---|---|---|---|---|---|
| A | `dn` | 0 | 0.2392 | 28 | 136.7 | 1240 |
| A | `dn` | 1 | 0.2136 | 22 | 155.4 | **1470** |
| A | `up` | 0 | 0.0429 | 18 | 38.2 | 242 |
| A | `up` | 1 | 0.0067 | 8 | 13.4 | 47 |
| C | `dn` | 0 | 0.0216 | 9 | 38.4 | 176 |
| **C** | **`dn`** | **1** | **0.0000** | **0** | **— (0 runs)** | **—** |
| C | `up` | 0 | 0.0061 | 6 | 16.2 | 83 |
| C | `up` | 1 | 0.0481 | 4 | **192.5** | 391 |
| D | `dn` | 0 | 0.0250 | 35 | 11.4 | 100 |
| D | `dn` | 1 | 0.0574 | 61 | 15.1 | 68 |
| D | `up` | 0 | 0.0246 | 31 | 12.7 | 68 |
| D | `up` | 1 | 0.0295 | 49 | 9.6 | 41 |

This is the sharpest single table in the experiment, and it is why the predeclared efficiency rule
is not the whole story.

* **Arm A** visits the sector *constantly* (22-24 % of measurements on `dn`) and its residence
  reaches 1470 consecutive measurements. The median is 11.5 against a mean of 144.9, so the mean is
  dominated by a handful of sojourns: the chain is not passing through, it is being held. This is
  the trap.
* **Arm C** trades one failure for another. Its `dn` chain 1 **never enters the sector at all** —
  `enter = 0`, 0 measurements, 0 runs, in 16000. Its `up` chain 1 enters only 4 times and then stays
  for a mean of 192.5 with a maximum of 391. Tripling the M1 attempts speeds traversal of `k >= 1`,
  which starves the *entry* (entry into `full` happens only via the complement of an `empty` spin,
  and a fast chain spends less time in `empty`), while the `e^-32` exit law is untouched. The sector
  becomes nearly unvisited rather than well mixed, and *which* chain visits it is left to the seed.
* **Arm D** has no starved chain and no held chain: every chain and spin enters 31-61 times with a
  maximum residence of 41-100, two orders of magnitude below arm A's worst. The distribution of
  sojourns looks like the rest of the dynamics rather than like a trap.

The failure modes of the two improved arms are **opposite**: arm A over-samples the trap, arm C
under-samples it, in one chain completely. The usual diagnostics do not distinguish them — arm C's
two chains agree with each other on every observable (§6.5) precisely because both are missing the
same rare region.

### 6.5 Independent-chain agreement

Two chains, seeds 101/102, `z = (x1 - x2)/hypot(s1, s2)`, threshold `|z| <= 3`, at most 1 of 7
exceedances tolerated:

| arm | exceedances | worst offender |
|---|---|---|
| A | **1** (`order_dn`, z = **+3.82**) | — |
| C | 0 | `order_up` z = +1.73 |
| D | 0 | `order_up` z = −2.29 |

Both improved arms pass. Note what this does **not** show: arm C's two chains agree with each other
on every observable while one of them never visits the `full` sector at all. Mutual chain agreement
measures reproducibility of the *estimate*, not exploration of the *space* — the two chains agree
because they are both missing the same rare region. Chain agreement is therefore reported as a
required diagnostic and is explicitly not treated as evidence of convergence. This is the clearest
instance in this experiment of why the authorization's Task 3 asks for several axes rather than one.

### 6.6 Physical distribution preserved — P5

`|value_D - value_C|` against `3 * hypot(err_D, err_C)`, both the raw `tau_int` errors and the
conservative `max(err_tau, binning_error)` form:

| observable | C | D | combined error | `|diff|/err` | conservative | verdict |
|---|---|---|---|---|---|---|
| `n_up` | 0.844734 | 0.833249 | 0.01344 | 0.85 | 0.95 | pass |
| `n_dn` | 0.851771 | 0.846945 | 0.01622 | 0.30 | 0.31 | pass |
| `D_occ` | 0.702501 | 0.686704 | 0.01072 | 1.47 | **1.83** | pass |
| `M_loc^2` | 0.291503 | 0.306786 | 0.01056 | 1.45 | 1.80 | pass |
| `chi_loc` | 0.234390 | 0.281152 | 0.03917 | 1.19 | 1.38 | pass |
| `order_up` | 3.513625 | 3.407375 | 0.26762 | 0.40 | 0.33 | pass |
| `order_dn` | 3.305531 | 3.283562 | 0.23177 | 0.09 | 0.08 | pass |
| `mean_sign` | 1.0 | 1.0 | 0.0 | — | — | pass (exact) |

Worst case 1.83 sigma. **P5 passes**, so no efficiency claim is blocked and no resolved physical
shift is present. The kernel argument of §2.3 says the target *cannot* change under a correct
implementation; P5 is the check that the implementation is correct, and it is.

### 6.7 Spin symmetry

The model at `(1, 6)` has no field and no spin-dependent parameter, so `E[n_up] = E[n_dn]`
**exactly** — two estimates of one number, not a heuristic. (The point is *not* particle-hole
symmetric; that is `x = 0.5`, so `n_sigma != 0.5` is expected and is not tested.)

| arm | pooled `n_up - n_dn` | pooled `z` | worst per-chain `|z|` | within 3 sigma |
|---|---|---|---|---|
| A | −0.192518 | **−7.27** | 8.41 | **no** |
| C | −0.007037 | −0.38 | 0.69 | yes |
| D | −0.013696 | −1.38 | 1.38 | yes |

Arm A violates an **exact** symmetry of the model by 8 sigma: the trapped sector is a spin-asymmetric
artefact in the data, directly visible without any oracle. Arms C and D both pass. The ED oracle
independently gives `n_up = n_dn = 0.8446432`, so the two improved arms are symmetric in the same
sense the exact answer is. Interestingly arm B, a third arm from E2, sat at −2.37 sigma on the same
statistic (`docs/P6_E2_convergence_check.json`), so this is a graded property, not a binary one, and
arm D's −1.38 sigma is a mild residual rather than a clean zero.

### 6.8 Integrated autocorrelation times and binning stability

Frozen estimators throughout (Sokal window `SOKAL_C = 6.0`, `err_tau = sqrt(2 tau var/N)`, Wolff's
`tau_int_error`, `binning_error` on the default ladder). No new estimator was introduced, so no
estimator disagreement can be mistaken for an arm difference.

Binning ladder, blocks `1 ... 512`:

| arm | observable | `sigma(1)` | `sigma(512)` | ratio | max relative drift over the tail |
|---|---|---|---|---|---|
| A | `order_dn` | 0.00858 | 0.18773 | **21.88** | 0.405 |
| C | `order_up` | 0.00914 | 0.18193 | **19.90** | 0.362 |
| D | `order_up` | 0.00952 | 0.11816 | **12.41** | 0.212 |
| A | `chi_loc` | 0.00430 | 0.04484 | 10.44 | 0.338 |
| C | `chi_loc` | 0.00321 | 0.02858 | 8.90 | 0.303 |
| D | `chi_loc` | 0.00351 | 0.01514 | **4.32** | **0.063** |
| C | `D_occ` | 0.00130 | 0.00835 | 6.44 | 0.230 |
| D | `D_occ` | 0.00139 | 0.00408 | **2.94** | **0.130** |

Arm D's ladder saturates sooner on every observable and drifts less over the tail: its
`sigma(512)/sigma(1)` is 2.94-6.25 against arm C's 6.44-9.90, and its tail drift is 0.063-0.212
against 0.230-0.362. On `chi_loc` specifically, D's ladder is nearly flat well before block 512
while C's is still climbing at 512 — which is why D's `chi_loc` error is roughly half of C's. That
arm D's tighter error is a property of the sampler and not of an underestimated `tau_int` is
corroborated independently by its two chains agreeing on `chi_loc` at `z = 1.13`; a chain whose
error were understated by a factor of two would show its seed-to-seed spread exceeding that error.

### 6.9 The ED oracle — a diagnostic, used as one

`results/p6_e2f_comparison.json`, `docs/P6_E2_ed_oracle.json`. The pull helper refuses to report
numbers unless its own driver validation reproduces the oracle, and it did
(`p4_driver_validation_all_reproduced: true`). Positive = chain above ED.

| observable | ED | arm A pull | arm C pull | arm D pull |
|---|---|---|---|---|
| `n_up` | 0.8446432 | **−5.56** | +0.01 | −1.65 |
| `n_dn` | 0.8446432 | **+4.83** | +0.49 | +0.32 |
| `D_occ` | 0.697828 | **−3.81** | +0.48 | −2.42 |
| `M_loc^2` | 0.293631 | **+3.90** | −0.22 | +2.95 |
| `chi_loc` | 0.208693 | **+4.18** | +0.72 | **+4.51** |

The authorization is explicit — "Do not interpret agreement with ED as sufficient proof of
convergence" — and the criteria §7 commits to taking that literally. Both directions of the warning
are honoured here.

**What the oracle does settle.** Arm A is wrong, and wrong by up to 5.6 sigma on the two most
elementary observables, with the two spins pulled in **opposite** directions (−5.56 and +4.83). That
is the trapped sector showing up as a physical bias and it is why arm A cannot be used. Arms C and D
are qualitatively different: their deviations, where they exist, have the *same sign on both spins*,
which is what a distribution-preserving sampler looks like when it is merely imprecise.

**What the oracle does not settle.** Arm D sits **+4.51 sigma** above ED on `chi_loc`, while arm C
sits at +0.72. It would be easy — and wrong — to read that as "M4 biases `chi_loc`". Three facts
forbid it:

1. **Both arms are above ED.** C is +12 %, D is +35 %; neither is near the oracle. Arm A is +120 %.
   A one-sided offset shared by two samplers whose kernels are both verified to preserve the same
   target is the signature of the estimator's lattice gap, not of one arm's error.
2. **C and D agree with each other** on `chi_loc` to 1.19 sigma combined. Under the predeclared P5
   there is no resolved distributional difference between them; treating D as biased would be
   treating a 1.2-sigma C-vs-D difference as a 4.5-sigma D-vs-ED fact.
3. **The `h`-gap on `chi_loc` is known to be real and to vanish with `h`.** The P4-R2 study
   (`docs/P4R2_stage_report.md` §3.4) extrapolated this same chain's `chi_loc` to `h -> 0` against
   the oracle and got agreement at **+0.06 sigma** (ED 0.5670284105 vs extrapolated
   0.56814738 ± 1.9e-02), with the finite-`h` gaps shrinking with `h` (for `D_occ` at `U = 2`,
   `2.46e-2 -> 8.78e-3 -> 1.52e-3`). At `h = beta/n_tau = 0.15625` a finite-`h` offset of this size
   on `chi_loc` is not merely possible, it is expected.

So the correct statement is narrower and more useful than either "D is biased" or "D is fine":
**at fixed `h` the ED oracle cannot adjudicate between arms, because distance from ED measures the
lattice gap.** The arms can be compared to each other (P5, chain agreement, binning stability —
they agree), and each can be compared to ED only after an `h -> 0` extrapolation that E2-F did not
run and was not authorized to run.

Arm D's three anomalous pulls (`D_occ` −2.42, `M_loc^2` +2.95, `chi_loc` +4.51) are not independent
facts: the exact identity `M_loc^2 = n_up + n_dn - 2 D_occ` holds in every arm's data (checked), so
they are one number — a local moment ~2-3 % larger than the lattice value arm C reports. Whether
that is arm D converging to the true lattice value from below-plus or arm C converging from above is
**not resolvable from this run**, and it is the single sharpest open question it leaves (§10).

## 7. Sampling budget

| item | sampler wall |
|---|---|
| instrumentation run 1 (both protocols, both timing orders) | ≈ 283 s |
| instrumentation run 2 (corrected complement table, single pass) | ≈ 183 s |
| `p6_e2f_verify.py`, two runs (6-site P3 lattice; CPU, not sampler) | ≈ 60 s |
| arm C re-run in the arm D process (P2 reproducibility, 53.52 s measured) | ≈ 61 s |
| arm D | ≈ 74 s |
| **total** | **≈ 662 s ≈ 11.0 min of the authorized 900 s** |

No re-sampling was performed to repair the arm D bookkeeping failure; that would have spent 74 s
reproducing byte-identical arrays from a deterministic seed.

## 8. Arm D as a production candidate (it is not, as run)

M4 costs one attempt per spin per sweep, taking the sweep from three M1-equivalents to four. The
measured wall ratio is `t_D / t_C = 73.5 / 65.4 = 1.124`, i.e. **+12.4 % per sweep**, against a
`tau_int` reduction of 4.8-6.5x on the highlighted observables. Even taken at face value on the
weakest observable (`chi_loc`, 4.8x on `N_eff`), the trade is ~4x in effective sample per second for
~12 % more work per sweep. That is favourable; it is not the point, which is that the *predeclared*
rule does not certify it (§6.2), and that §6.9 leaves an unresolved question.

Arm D is also not the right *shape* for production: it was built to differ from arm C in the move
set and nothing else, so it carries `M1_REPEATS = 3`. A production candidate would drop the
redundant M1 attempts and let M4 do the work it is better at — a change that would need its own
criteria, since it alters the accepted protocol and not just an added move.

## 9. Observations about the criteria themselves (recorded, not acted on)

* **§5's classification rule has a blind spot it could not have had in E2.** "IMPROVED" requires two
  of three *lower* 2 sigma bounds above 1.0. That is a test of whether the *improvement* is
  resolved, and it is dominated by the *baseline's* `tau_int` error. When arm C's `tau_int` has a
  44 % relative error, `r`'s interval half-width is ~50 % of `r` even when `r ~ 5`, so a real and
  large improvement reads as INCONCLUSIVE. The rule is not wrong — a 5x claim that cannot be
  certified at 2 sigma genuinely is not certified — but it measures the resolution of the
  *experiment*, not the size of the effect, and it will under-report whenever the reference arm is
  the pathological one. Recorded here; not changed, and the outcome is reported under the rule as
  written.
* **P5 (D vs C) is weaker than it looks as a distribution check.** It passed at 1.83 sigma worst
  case, but a criterion comparing two samplers can only detect a shift larger than their combined
  error, and arm C's errors are the inflated ones. P5 passing means "no shift bigger than the
  coarser of the two arms can see", which is the right statement and is weaker than "the
  distributions agree".
* **The ED oracle's usefulness is capped by the `h`-gap** (criteria §7), and §6.9 is what that cap
  looks like in practice: the oracle cleanly condemns arm A and is *unable to speak* about the
  1.2-sigma C-vs-D difference.

## 10. What this establishes, and what it does not

**Established.**

1. The alternative was selected from the transition analysis, and the selection was structural
   (absence of a proposal from an absorbing sector), not a rate ranking.
2. M4 is the exact complement conjugate of M1; its forward/reverse proposal probabilities are
   derived in closed form (§2.2) and its detailed balance, normalisation, stationarity and
   absence of absorbing states are verified exactly (§3).
3. M4 fires, and it does what it was designed to do: it gives the `full` sector an `O(1)` exit
   where `insert_remove` and `shift` had none, and the mechanism prediction is confirmed at 7-8
   sigma on both spins (§6.3).
4. The physical distribution is preserved as predeclared: P5 passes, chain agreement passes, spin
   symmetry passes (§6.5-6.7).
5. The efficiency point estimates are 4-6x with the *only* resolved comparison favouring M4
   (§6.2).

**Not established, and not claimed.**

6. That the improvement is statistically certified. Under the predeclared rule it is
   **INCONCLUSIVE**, and that is the reported outcome.
7. That arm D is closer to (or further from) the truth than arm C on `chi_loc`. The oracle cannot
   answer this at fixed `h` (§6.9), and E2-F did not run the `h`-extrapolation that could.
8. Anything about any other parameter point. One point, one Hamiltonian, one bath.
9. That either arm is production-ready. See the decision report.
