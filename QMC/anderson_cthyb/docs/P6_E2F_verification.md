# P6-C / E2-F -- pre-sampling verification of M4

Lattice: `beta = 6`, `n_tau = 6` (`h = 1`), `eps_d = -1`, `U = 2`, `gamma = 1`, `D = 10`. Closed single-spin space: `2^6 = 64` states.

Every number below is exact -- enumeration or algebra, no sampling -- so a failure is a defect and not a fluctuation.  The D1/D2 harness is `tests/test_p3_detailed_balance.py`, **imported**: the tolerances, the three D1 sub-assertions and the independent `p3_reference` target are the accepted P3 ones, not a re-derivation.

```
# M4 proposal probabilities, derived

Notation: `K` is `SpinConfig.complement()`, an involution that exchanges segments and gaps and
preserves `k`; `h = beta / n_tau`; `p_l` is the length proposal (`UniformLength`, `pdf = 1/(beta-h)`
on `{h, ..., beta-h}`); a *lattice position* is drawn with density `1/beta` and on the same lattice
`Grid.sample_position` returns one of the `n_tau` sites uniformly.

The move is defined by conjugation with `K`:

    split(C; s, l) = K( K(C).with_inserted(s, l) )        k -> k + 1
    merge(C; j)    = K( K(C).with_removed(j) )            k -> k - 1

## split, forward

Draw the branch with probability `BRANCH = 1/2`; draw `s` with density `1/beta`; draw `l ~ p_l`.
Proposal succeeds iff the interval `[s, s+l]` lies strictly inside a *segment* of `C`, equivalently
(under `K`) strictly inside a *gap* of `K(C)` -- which is exactly M1's admissibility rule, so M1's
enumeration decides it and no second rule exists to disagree with the first.

    q(C -> C') = BRANCH * (1/beta) * p_l(l)

## split, reverse

`C'` has `k + 1` segments.  Its merge branch picks one of its `k + 1` gaps uniformly:

    q(C' -> C) = BRANCH * 1/(k + 1)

## merge, forward

Draw the branch with probability `BRANCH`; pick one of the `k` gaps of `C` uniformly:

    q(C -> C') = BRANCH * 1/k

## merge, reverse

`C'` has `k - 1` segments; the split must recreate the filled gap exactly.  `K(C')` is the sector
with that one segment removed, and removing a segment merges it with its two neighbouring gaps, so
the gap to be re-filled is `1 + len(segment) + 1` slices wide or wider and the re-insertion is
strictly inside it -- the reverse always exists.  The length re-drawn is that gap's length `g`, which
is the removed segment's length read in the complemented sector:

    q(C' -> C) = BRANCH * (1/beta) * p_l(g)

## details alive in the implementation

* The `BRANCH` factors are common to both directions and cancel in every acceptance ratio, but they
  are kept explicit because the enumerated transition matrix of Test D2 needs the branch mass.
* The invalid mass is M1's, evaluated on `K(C)`: an inadmissible split is a proposal that lands on
  no configuration and is *not* a rejection, so it belongs on the diagonal with acceptance one.
  Under `K` the roles of `k = 0` and `k = n_tau` swap relative to M1:

      from `full`  (k = 0, n = 1): M4's split branch is fully admissible, the merge branch void
      from `empty` (k = 0, n = 0): M4 is void entirely -- M1's job, and M1 does it

  This is the whole point of the move.  `full` has no gap, so M1 cannot propose anything from it and
  its invalid mass there is exactly 1; `K(full) = empty` does have an insertion site, so M4 can.
```

## 1. Proposal normalisation

`sum_valid q_forward + invalid_mass == 1` for every state of the closed space, per move and spin.  A wrong branch mass leaves the chain reversible -- D1 passes -- while sampling a slightly wrong measure, so this is enumerated rather than inferred.

| move | spin | max_deviation |
|---|---|---|
| insert_remove | up | 0.000e+00 |
| shift | up | 2.220e-16 |
| complement | up | 0.000e+00 |
| pair_complement | up | 0.000e+00 |
| split_merge | up | 0.000e+00 |
| insert_remove | dn | 0.000e+00 |
| shift | dn | 2.220e-16 |
| complement | dn | 0.000e+00 |
| pair_complement | dn | 0.000e+00 |
| split_merge | dn | 0.000e+00 |

Worst deviation over all rows: **2.220e-16** (criterion `< 1e-12`).

## 2. Conjugation identity

M4 is *defined* as M1 conjugated by `K = complement`, so this asserts the definition: the destination set of `split` from `C` must be exactly `{K(K(C).with_inserted(s, l))}`, and likewise for `merge`.  Compared as reference bit strings, so two float encodings of the same physical configuration cannot pass.

* comparisons: **256**
* split steps checked: **384**, merge steps checked: **384**
* mismatches: **0**

## 3. D1 -- pairwise acceptance identity

All three of D1's assertions per step: (1) `A = min(1, R)`, (2) `A A' = min(A, A')`, and (3) the *mutual consistency of the recorded proposal densities*, which is the one that catches an asymmetric-but-self-consistent `q` pair.

Sample pool: `k <= 2` single-spin states, 62 of them; 1727 steps checked.

| move | steps | max q mismatch | max abs(A/A' - R) |
|---|---|---|---|
| `M1` | 437 | 0.000e+00 | 3.411e-13 |
| `M2` | 912 | 0.000e+00 | 2.132e-14 |
| `M3` | 120 | 0.000e+00 | 7.105e-15 |
| `M3p` | 60 | 0.000e+00 | 0.000e+00 |
| `M4` | 198 | 0.000e+00 | 2.842e-14 |

## 4. D2 -- transition matrix by enumeration

`pi` comes from `p3_reference`, which shares no code with `determinant.py`, so this is the implementation's proposal geometry and acceptance rule against an independently computed target.

### single-spin space (2 partners for the other spin)

* `max |colsum - 1|` = **1.554e-15**
* `max |pi P - pi|` = **6.939e-18**
* `max` relative detailed-balance residual = **1.850e-15**
* worst offender: `M2/up/(1, 1, 1, 1, 1, 1)`

| move | stationarity | DB residual |
|---|---|---|
| `M1` | 3.469e-18 | 1.850e-15 |
| `M2` | 6.939e-18 | 1.494e-15 |
| `M3` | 8.674e-19 | 1.110e-15 |
| `M4` | 3.469e-18 | 1.195e-15 |

### joint space (all 2^n partners for the other spin)

* `max |colsum - 1|` = **1.554e-15**
* `max |pi P - pi|` = **3.331e-16**
* `max` relative detailed-balance residual = **2.729e-15**
* worst offender: `M1/up/(1, 0, 1, 1, 1, 1)`

| move | stationarity | DB residual |
|---|---|---|
| `M1` | 3.331e-16 | 2.415e-15 |
| `M2` | 4.163e-17 | 2.464e-15 |
| `M3` | 1.110e-16 | 1.704e-15 |
| `M4` | 1.665e-16 | 2.729e-15 |

## 5. Reachability -- the diagnosis and the fix

| state | move | valid steps | invalid mass | distinct destinations |
|---|---|---|---|---|
| `k=0 full` | `M1` | 0 | 1.0000 | 0 |
| `k=0 full` | `M4` | 30 | 0.5000 | 30 |
| `k=0 empty` | `M1` | 30 | 0.5000 | 30 |
| `k=0 empty` | `M4` | 0 | 1.0000 | 0 |
| `k=1` | `M1` | 7 | 0.4000 | 7 |
| `k=1` | `M4` | 1 | 0.5000 | 1 |

States with no valid M1 step (M1 alone): **[(1, 1, 1, 1, 1, 1)]** -- one state, the fully occupied sector, which is therefore absorbing under M1 and M2.

States with no valid step from M1 **or** M4: **[]** -- the union has no absorbing state.

## 6. Sign

`4096` joint configurations enumerated through the independent reference: **0 negative weights**.  Per AGENTS.md a sampled `<sign> < 1` would be a bug; here it is excluded exactly, not statistically.

## 7. The production lattice (`beta = 10`, `n_tau = 64`)

D1/D2 cannot run here -- `2^64` states is not enumerable -- but the *accounting* can, and the accounting is what the diagnosis rests on.  Section 5's claim that M1 has no valid proposal from the fully occupied sector is asserted there on a `n_tau = 6` lattice; the move that fixes it will be executed at `n_tau = 64`, so it is re-checked here.  The sample is deterministic: both `k = 0` states, one single-segment state per representative length (where M1's invalid mass is largest and M4's smallest, so the two moves disagree most), and 60 random cyclic gap/segment compositions with `k <= 5`.

* states checked: **68**
* conjugation identity holds on every state: **True**
* the admissible-insertion count, re-derived by exhaustive scan over all `4032` lattice pairs on 12 states, agrees with the gap enumeration: worst deviation **0.000e+00**

Section 1's `sum q + invalid == 1` is **not** repeated here, and the reason is worth recording because it looks like a violation.  At `h != 1` the recorded `log_q_forward` is a density per unit `(s, l)` -- it carries `1/beta` and `pdf = 1/(beta - h)` -- while `invalid_mass` is a probability over the `n_tau (n_tau - 1)` lattice pairs.  The two are in different units and their sum is `n_tau^2 / beta^2`-scaled rather than 1; they coincide only at `h = 1`, which is exactly why Test D2 is run at `beta = n_tau`.  This is the frozen continuum convention of `updates.py` (the spec's (5.5) carries no `h` either), the sampler never reads `invalid_mass`, and evaluating a continuum measure on a lattice carries the documented `O(h)` bias of the P4-R2 study.  The h-independent statement is the integer count, so that is what is checked.

| state | k | M1 valid | M1 invalid | M4 valid | M4 invalid | scan deviation |
|---|---|---|---|---|---|---|
| `k=0 full` | 0 | 0 | 1.0000 | 4032 | 0.5000 | 0.0e+00 |
| `k=0 empty` | 0 | 4032 | 0.5000 | 0 | 1.0000 | 0.0e+00 |
| `k=1 seg = 1 slices` | 1 | 1892 | 0.2655 | 1 | 0.5000 | 0.0e+00 |
| `k=1 seg = 2 slices` | 1 | 1831 | 0.2731 | 1 | 0.5000 | 0.0e+00 |
| `k=1 seg = 3 slices` | 1 | 1771 | 0.2805 | 2 | 0.4999 | 0.0e+00 |
| `k=1 seg = 61 slices` | 1 | 2 | 0.4999 | 1771 | 0.2805 | 0.0e+00 |
| `k=1 seg = 32 slices` | 1 | 466 | 0.4423 | 466 | 0.4423 | 0.0e+00 |
| `k=1 seg = 62 slices` | 1 | 1 | 0.5000 | 1831 | 0.2731 | 0.0e+00 |
| `sampled k=1 #0` | 1 | 436 | 0.4461 | 497 | 0.4385 | 0.0e+00 |
| `sampled k=2 #1` | 2 | 393 | 0.4515 | 102 | 0.4876 | 0.0e+00 |
| `sampled k=3 #2` | 3 | 189 | 0.4769 | 218 | 0.4733 | 0.0e+00 |
| `sampled k=4 #3` | 4 | 160 | 0.4807 | 384 | 0.4529 | 0.0e+00 |

The `k = 0 full` row is the entire diagnosis, enumerated at production parameters: M1 offers **0** valid proposals with invalid mass exactly **1.0000** -- every M1 attempt there is void -- while M4 offers **4032** = `n_tau (n_tau - 1)`, i.e. every lattice interval, and no void proposal in its split branch.  `n_tau = 6` was not a special case.

