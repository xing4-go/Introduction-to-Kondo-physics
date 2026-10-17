# P6-C / E2-F — Task 1: transition analysis

Point `(x, y) = (1.0, 6.0)`. Sources: E1 (arm A) and E2 (arms B, C) histories, re-used verbatim; **no new sampling**.

## 0. Findings

### 0.1 `k_sigma = 0` is two opposite states, and only one of them is visited

`k = 0` splits into `empty` (`n_sigma = 0`) and `full` (`n_sigma = 1`). At this point the visited one is almost entirely `full`: arm A / dn is `7246` full against `71` empty, so the `k_dn = 0` sector is, in practice, **the fully occupied spin** and not the empty one. Every statement about "crossing the `k_dn = 0` boundary" is therefore a statement about entering and leaving `full`, and a table that pooled the two would average opposite physics.

### 0.2 Why leaving `full` is hard — the three moves, separated

From `full` the two workhorse moves cannot propose at all: section 6 shows `insert_remove` and `shift` both with **invalid mass exactly 1.0000** and zero valid steps, because a fully occupied spin has no gap to insert into and no kink to move. The only move that acts is the complement, and its acceptance is not a free parameter — it is fixed by the local weight:

```
A = exp(-6 (beta - l_other))      leaving full
A = 1      exactly                entering full (complement of an empty spin)
```

`docs/P6_E2F_instrumentation.md` section 5, the complement channel, tests that law where it applies -- conditioned on the complemented spin actually being full, binned on `d = 1 - l_other/beta`, which is the exponent's own variable — and it holds in every bin of both protocols, while the entry column reads exactly `1.00000` (`32/32`, `10/10`, `3/3`, `8/8`). So the asymmetry is not inferred from an `O(1)` acceptance-rate argument: **entry is free and exit costs `e^{-32}` on average, at this point, exactly.**

### 0.3 Proposal frequency versus conditional acceptance

The bottleneck is *not* a move that is never proposed. `insert_remove` is proposed constantly and accepted at 0.6–3.7 % (protocol A) in the bulk; the complement is proposed every single sweep. The bottleneck is the conjunction of two things that a single acceptance rate cannot express: **a structural void** (two of three moves have valid mass exactly 0 in the `full` sector, so they consume attempts without ever proposing) and **a conditional acceptance of `e^{-6 beta d}` on the one move that can act**. Hence the authorization's warning that a low acceptance rate alone does not identify the bottleneck: here it identifies neither the void nor the residence — only the third ingredient.

### 0.4 The measured consequence, and the answer to Task 1's question

Arm A's chain 0 spends **24.2 %** of its 16 000 measurements with `k_dn = 0`, in a single run of up to **2744** consecutive measurements: it is *stuck inside* the sector, not passing through it. Arm C reduces that to **2.3 %** (chain 0, longest run 235), and chain 1 to **0 measurements**.

**Task 1's question — why one chain still fails to cross the `k_dn = 0` boundary — has a sharper answer than "slow mixing": arm C's chain 1 never enters the sector at all.** Its `k_dn` is never 0 in 16 000 measurements (`min k_dn = 1`), so `leave = enter = 0` and it has no `k = 0` run to have a residence in. It is not trapped inside; it never arrives.

The mechanism is indirect and worth stating plainly, because it is the opposite of what adding a move to `full` would do. Tripling `insert_remove` speeds the traversal of `k = 1`, and `empty` is reached only by removing the last kink pair, so a chain that traverses `k = 1` quickly spends less time in `empty`; since entry into `full` happens *only* through the complement of an `empty` spin, faster traversal starves the entry. Arm C therefore leaves the exit law untouched and attacks the entry rate instead — which is why the sector becomes nearly unvisited rather than well mixed, and why whether a given chain visits it at all becomes a matter of its seed.

### 0.5 What this means for reading the mixing statistics

The two arms fail in *opposite* directions. Arm A over-samples the trap; arm C under-samples it, in one chain completely. Neither is a converged draw from `pi` on the strength of these tables, and the usual diagnostics do not reveal it: arm C's two chains agree with each other on every observable (worst `|z| = 1.7`), and it is arm A that shows the disagreement (`order_dn` at `z = -3.8`). Mutual agreement between two chains is therefore **not** evidence that either has explored the configuration space — two chains can agree by both avoiding the same region. The same caution applies to the ED oracle (`docs/P6_E2F_proposal_comparison.md` §5): arm C matches it to under a sigma, which is evidence, but it is evidence about `pi`'s observables and not about the sector's occupancy.

---

The tables below are the measurements the findings above are read from.

## 1. What is the `k_sigma = 0` sector?

`k = 0` is either `n_sigma == 0` (empty) or `n_sigma == 1` (full). Decided from the stored `l_sigma`, not assumed.

| arm | spin | k=0 samples | empty (n=0) | full (n=1) | other | reading |
|---|---|---|---|---|---|---|
| A | up | 834 | 40 | 794 | 0 | **full** |
| A | dn | 7317 | 71 | 7246 | 0 | **full** |
| B | up | 2527 | 73 | 2454 | 0 | **full** |
| B | dn | 8530 | 94 | 8436 | 0 | **full** |
| C | up | 883 | 16 | 867 | 0 | **full** |
| C | dn | 366 | 20 | 346 | 0 | **full** |

## 2. Flux balance between adjacent sectors

For a stationary reversible chain the expected number of `k -> k+1` transitions equals the number of `k+1 -> k` transitions. Raw counts, Poisson error, no estimator. A resolved imbalance is non-stationarity or broken detailed balance.

**arm A / up** — worst imbalance `3<->4` = +0.18σ

| pair | up | down | ratio | diff/σ |
|---|---|---|---|---|
| `0<->1` | 6 | 6 | 1.00 | +0.00 |
| `1<->2` | 17 | 16 | 1.06 | +0.17 |
| `2<->3` | 44 | 43 | 1.02 | +0.11 |
| `3<->4` | 63 | 61 | 1.03 | +0.18 |
| `4<->5` | 61 | 60 | 1.02 | +0.09 |
| `5<->6` | 56 | 55 | 1.02 | +0.09 |
| `6<->7` | 37 | 37 | 1.00 | +0.00 |
| `7<->8` | 14 | 14 | 1.00 | +0.00 |

**arm A / dn** — worst imbalance `4<->5` = -0.33σ

| pair | up | down | ratio | diff/σ |
|---|---|---|---|---|
| `0<->1` | 13 | 13 | 1.00 | +0.00 |
| `1<->2` | 13 | 13 | 1.00 | +0.00 |
| `2<->3` | 7 | 8 | 0.88 | -0.26 |
| `3<->4` | 6 | 6 | 1.00 | +0.00 |
| `4<->5` | 4 | 5 | 0.80 | -0.33 |
| `5<->6` | 6 | 6 | 1.00 | +0.00 |

**arm B / up** — worst imbalance `1<->2` = +0.13σ

| pair | up | down | ratio | diff/σ |
|---|---|---|---|---|
| `0<->1` | 12 | 12 | 1.00 | +0.00 |
| `1<->2` | 31 | 30 | 1.03 | +0.13 |
| `2<->3` | 78 | 78 | 1.00 | +0.00 |
| `3<->4` | 91 | 91 | 1.00 | +0.00 |
| `4<->5` | 76 | 76 | 1.00 | +0.00 |
| `5<->6` | 69 | 69 | 1.00 | +0.00 |
| `6<->7` | 40 | 40 | 1.00 | +0.00 |
| `7<->8` | 16 | 16 | 1.00 | +0.00 |
| `8<->9` | 2 | 2 | 1.00 | +0.00 |

**arm B / dn** — worst imbalance `7<->8` = +0.58σ

| pair | up | down | ratio | diff/σ |
|---|---|---|---|---|
| `0<->1` | 20 | 20 | 1.00 | +0.00 |
| `1<->2` | 34 | 34 | 1.00 | +0.00 |
| `2<->3` | 29 | 29 | 1.00 | +0.00 |
| `3<->4` | 45 | 45 | 1.00 | +0.00 |
| `4<->5` | 32 | 32 | 1.00 | +0.00 |
| `5<->6` | 25 | 24 | 1.04 | +0.14 |
| `6<->7` | 7 | 6 | 1.17 | +0.28 |
| `8<->9` | 3 | 3 | 1.00 | +0.00 |

**arm C / up** — worst imbalance `0<->1` = +0.28σ

| pair | up | down | ratio | diff/σ |
|---|---|---|---|---|
| `0<->1` | 7 | 6 | 1.17 | +0.28 |
| `1<->2` | 22 | 21 | 1.05 | +0.15 |
| `2<->3` | 40 | 40 | 1.00 | +0.00 |
| `3<->4` | 76 | 74 | 1.03 | +0.16 |
| `4<->5` | 58 | 56 | 1.04 | +0.19 |
| `5<->6` | 33 | 32 | 1.03 | +0.12 |
| `6<->7` | 23 | 23 | 1.00 | +0.00 |
| `7<->8` | 3 | 3 | 1.00 | +0.00 |

**arm C / dn** — worst imbalance `7<->8` = +0.26σ

| pair | up | down | ratio | diff/σ |
|---|---|---|---|---|
| `0<->1` | 5 | 5 | 1.00 | +0.00 |
| `1<->2` | 18 | 19 | 0.95 | -0.16 |
| `2<->3` | 48 | 48 | 1.00 | +0.00 |
| `3<->4` | 66 | 64 | 1.03 | +0.18 |
| `4<->5` | 54 | 54 | 1.00 | +0.00 |
| `5<->6` | 35 | 37 | 0.95 | -0.24 |
| `6<->7` | 19 | 19 | 1.00 | +0.00 |
| `7<->8` | 8 | 7 | 1.14 | +0.26 |

## 3. Residence times per expansion order

**arm A / dn** — `k=0` visits 13, departures 13

| k | runs | measurements | mean | median | max |
|---|---|---|---|---|---|
| 0 | 13 | 7317 | 563 | 86 | 2744 |
| 1 | 26 | 5302 | 204 | 22 | 1942 |
| 2 | 21 | 9297 | 443 | 17 | 5053 |
| 3 | 14 | 3785 | 270 | 44 | 1231 |
| 4 | 11 | 4782 | 435 | 57 | 3600 |
| 5 | 11 | 904 | 82 | 28 | 435 |
| 6 | 6 | 613 | 102 | 14 | 289 |

**arm B / dn** — `k=0` visits 20, departures 20

| k | runs | measurements | mean | median | max |
|---|---|---|---|---|---|
| 0 | 20 | 8530 | 426 | 60 | 2744 |
| 1 | 54 | 7780 | 144 | 25 | 1942 |
| 2 | 63 | 16593 | 263 | 14 | 5053 |
| 3 | 75 | 11932 | 159 | 41 | 1231 |
| 4 | 77 | 12274 | 159 | 35 | 5049 |
| 5 | 57 | 4184 | 73 | 15 | 555 |
| 6 | 31 | 1716 | 55 | 17 | 364 |
| 7 | 8 | 492 | 62 | 22 | 279 |
| 8 | 5 | 235 | 47 | 45 | 107 |
| 9 | 4 | 241 | 60 | 56 | 119 |
| 10 | 1 | 23 | 23 | 23 | 23 |

**arm C / dn** — `k=0` visits 5, departures 5

| k | runs | measurements | mean | median | max |
|---|---|---|---|---|---|
| 0 | 5 | 366 | 73 | 32 | 235 |
| 1 | 24 | 2219 | 92 | 22 | 826 |
| 2 | 69 | 8670 | 126 | 20 | 1200 |
| 3 | 116 | 7594 | 65 | 12 | 1153 |
| 4 | 124 | 6348 | 51 | 8 | 808 |
| 5 | 94 | 4048 | 43 | 6 | 980 |
| 6 | 59 | 1878 | 32 | 11 | 373 |
| 7 | 28 | 480 | 17 | 6 | 90 |
| 8 | 8 | 397 | 50 | 18 | 229 |


## 4. Per-chain crossings of the `k_sigma = 0` boundary

The pooled counts above answer "how often does this arm cross"; they cannot answer "does *this chain* cross", and those are different questions -- a chain crossing twenty times and a chain never crossing pool to the same mean as two chains crossing ten times each. The authorization's question is about one chain, so it is asked at that resolution. `leave` / `enter` are raw counts of `k = 0 -> k > 0` and its reverse over consecutive *measurements*; the residence columns are the run lengths of the `k = 0` block. A chain with `n_runs = 1` and a `max_residence` near the whole run is stuck, not slow, and no increase in attempts would move it.

| arm | spin | chain | k=0 samples | fraction | leave | enter | runs | mean residence | median | max |
|---|---|---|---|---|---|---|---|---|---|---|
| A | up | chain0 | 711 | 0.0444 | 4 | 4 | 4 | 177.8 | 184 | 340 |
| A | up | chain1 | 123 | 0.0077 | 2 | 2 | 2 | 61.5 | 62 | 65 |
| A | dn | chain0 | 3868 | 0.2417 | 8 | 8 | 8 | 483.5 | 59 | 2744 |
| A | dn | chain1 | 3449 | 0.2156 | 5 | 5 | 5 | 689.8 | 379 | 1521 |

| B | up | chain0 | 2404 | 0.0751 | 10 | 10 | 10 | 240.4 | 184 | 1071 |
| B | up | chain1 | 123 | 0.0038 | 2 | 2 | 2 | 61.5 | 62 | 65 |
| B | dn | chain0 | 4804 | 0.1501 | 12 | 12 | 12 | 400.3 | 59 | 2744 |
| B | dn | chain1 | 3726 | 0.1164 | 8 | 8 | 8 | 465.8 | 138 | 1521 |

| C | up | chain0 | 107 | 0.0067 | 4 | 4 | 4 | 26.8 | 10 | 86 |
| C | up | chain1 | 776 | 0.0485 | 3 | 3 | 3 | 258.7 | 137 | 572 |
| C | dn | chain0 | 366 | 0.0229 | 5 | 5 | 5 | 73.2 | 32 | 235 |
| C | dn | chain1 | 0 | 0.0000 | 0 | 0 | 0 | — | — | — |

## 5. Joint sector blocks — the other spin's state

`this0` = the spin under study is at `k = 0`; `other0` = the other spin is. The complement's acceptance law makes the exit from `this0` cheap only while the other spin is also full, so this table is where a per-spin residence average loses the mechanism.

| arm | spin | block | measurements | fraction | mean n(this) | mean n(other) |
|---|---|---|---|---|---|---|
| A | up | `both0` | 44 | 0.0014 | 0.618 | 0.703 |
| A | up | `this0` | 790 | 0.0247 | 0.962 | 0.515 |
| A | up | `other0` | 7273 | 0.2273 | 0.508 | 0.992 |
| A | up | `none0` | 23893 | 0.7467 | 0.774 | 0.903 |
| A | dn | `both0` | 44 | 0.0014 | 0.703 | 0.618 |
| A | dn | `this0` | 7273 | 0.2273 | 0.992 | 0.508 |
| A | dn | `other0` | 790 | 0.0247 | 0.515 | 0.962 |
| A | dn | `none0` | 23893 | 0.7467 | 0.903 | 0.774 |

| B | up | `both0` | 51 | 0.0008 | 0.600 | 0.709 |
| B | up | `this0` | 2476 | 0.0387 | 0.965 | 0.528 |
| B | up | `other0` | 8479 | 0.1325 | 0.507 | 0.991 |
| B | up | `none0` | 52994 | 0.8280 | 0.825 | 0.868 |
| B | dn | `both0` | 51 | 0.0008 | 0.709 | 0.600 |
| B | dn | `this0` | 8479 | 0.1325 | 0.991 | 0.507 |
| B | dn | `other0` | 2476 | 0.0387 | 0.528 | 0.965 |
| B | dn | `none0` | 52994 | 0.8280 | 0.868 | 0.825 |

| C | up | `both0` | 18 | 0.0006 | 0.611 | 0.556 |
| C | up | `this0` | 865 | 0.0270 | 0.979 | 0.504 |
| C | up | `other0` | 348 | 0.0109 | 0.526 | 0.966 |
| C | up | `none0` | 30769 | 0.9615 | 0.844 | 0.861 |
| C | dn | `both0` | 18 | 0.0006 | 0.556 | 0.611 |
| C | dn | `this0` | 348 | 0.0109 | 0.966 | 0.526 |
| C | dn | `other0` | 865 | 0.0270 | 0.504 | 0.979 |
| C | dn | `none0` | 30769 | 0.9615 | 0.861 | 0.844 |

## 6. Structural connectivity — what each move can propose

Enumerated at `beta = 10.0`, `n_tau = 64`, `amplitude = 2.0`.

| state | move | valid steps | invalid mass | changes k |
|---|---|---|---|---|
| empty | insert_remove | 4032 | 0.5000 | 4032 |
| empty | shift | 0 | 1.0000 | 0 |
| empty | complement | 1 | 0.0000 | 0 |
| empty | pair_complement | 1 | 0.0000 | 0 |
| full | insert_remove | 0 | 1.0000 | 0 |
| full | shift | 0 | 1.0000 | 0 |
| full | complement | 1 | 0.0000 | 0 |
| full | pair_complement | 1 | 0.0000 | 0 |
| k1 | insert_remove | 466 | 0.4423 | 466 |
| k1 | shift | 54 | 0.0000 | 0 |
| k1 | complement | 1 | 0.0000 | 0 |
| k1 | pair_complement | 1 | 0.0000 | 0 |

