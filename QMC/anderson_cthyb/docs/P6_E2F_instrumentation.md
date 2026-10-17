## 5. Proposal frequency versus conditional acceptance

Every attempt on both protocols, keyed by the sector it was attempted **from**. `void` = the proposal landed on no configuration; `cond. acc.` = accepted / valid, i.e. acceptance *given* a real proposal.  The two together are what separates a move that is never proposed usefully from one that is proposed and rejected.

`k = 0[full]` and `k = 0[empty]` are listed separately: they are opposite physical states that share `k = 0`, and every mechanism in this investigation turns on the difference between them.

### Protocol A (`M1_REPEATS = 1`), 189990 attempts over 2 chains, 33 s wall (no reversed timing pass)

| move | spin | from k | attempts | void | void rate | valid | accepted | cond. acc. | overall |
|---|---|---|---|---|---|---|---|---|---|
| `complement` | dn | 0[empty] | 32 | 0 | 0.0000 | 32 | 32 | 1.0000 | 1.00000 |
| `complement` | dn | 0[full] | 2722 | 0 | 0.0000 | 2722 | 32 | 0.0118 | 0.01176 |
| `complement` | dn | 1 | 1984 | 0 | 0.0000 | 1984 | 135 | 0.0680 | 0.06804 |
| `complement` | dn | 2 | 3743 | 0 | 0.0000 | 3743 | 282 | 0.0753 | 0.07534 |
| `complement` | dn | >=3 | 4100 | 0 | 0.0000 | 4100 | 542 | 0.1322 | 0.13220 |
| `complement` | up | 0[empty] | 10 | 0 | 0.0000 | 10 | 10 | 1.0000 | 1.00000 |
| `complement` | up | 0[full] | 300 | 0 | 0.0000 | 300 | 20 | 0.0667 | 0.06667 |
| `complement` | up | 1 | 871 | 0 | 0.0000 | 871 | 156 | 0.1791 | 0.17910 |
| `complement` | up | 2 | 1810 | 0 | 0.0000 | 1810 | 336 | 0.1856 | 0.18564 |
| `complement` | up | >=3 | 9665 | 0 | 0.0000 | 9665 | 3897 | 0.4032 | 0.40321 |
| `insert_remove` | dn | 0[empty] | 97 | 47 | 0.4845 | 50 | 18 | 0.3600 | 0.18557 |
| `insert_remove` | dn | 0[full] | 8073 | 8073 | 1.0000 | 0 | 0 | — | 0.00000 |
| `insert_remove` | dn | 1 | 6056 | 3000 | 0.4954 | 3056 | 34 | 0.0111 | 0.00561 |
| `insert_remove` | dn | 2 | 11163 | 5540 | 0.4963 | 5623 | 36 | 0.0064 | 0.00322 |
| `insert_remove` | dn | >=3 | 12609 | 6272 | 0.4974 | 6337 | 94 | 0.0148 | 0.00745 |
| `insert_remove` | up | 0[empty] | 52 | 27 | 0.5192 | 25 | 10 | 0.4000 | 0.19231 |
| `insert_remove` | up | 0[full] | 897 | 897 | 1.0000 | 0 | 0 | — | 0.00000 |
| `insert_remove` | up | 1 | 2612 | 1240 | 0.4747 | 1372 | 29 | 0.0211 | 0.01110 |
| `insert_remove` | up | 2 | 5456 | 2565 | 0.4701 | 2891 | 71 | 0.0246 | 0.01301 |
| `insert_remove` | up | >=3 | 28981 | 14204 | 0.4901 | 14777 | 548 | 0.0371 | 0.01891 |
| `pair_complement` | both | (0,0)[empty,full] | 10 | 0 | 0.0000 | 10 | 10 | 1.0000 | 1.00000 |
| `pair_complement` | both | (0,0)[full,empty] | 8 | 0 | 0.0000 | 8 | 8 | 1.0000 | 1.00000 |
| `pair_complement` | both | (0,0)[full,full] | 7 | 0 | 0.0000 | 7 | 0 | 0.0000 | 0.00000 |
| `pair_complement` | both | (0,1)[empty,-] | 8 | 0 | 0.0000 | 8 | 8 | 1.0000 | 1.00000 |
| `pair_complement` | both | (0,1)[full,-] | 54 | 0 | 0.0000 | 54 | 2 | 0.0370 | 0.03704 |
| `pair_complement` | both | (0,2)[empty,-] | 4 | 0 | 0.0000 | 4 | 4 | 1.0000 | 1.00000 |
| `pair_complement` | both | (0,2)[full,-] | 106 | 0 | 0.0000 | 106 | 2 | 0.0189 | 0.01887 |
| `pair_complement` | both | (0,>=3)[full,-] | 119 | 0 | 0.0000 | 119 | 0 | 0.0000 | 0.00000 |
| `pair_complement` | both | (1,0)[-,empty] | 16 | 0 | 0.0000 | 16 | 16 | 1.0000 | 1.00000 |
| `pair_complement` | both | (1,0)[-,full] | 124 | 0 | 0.0000 | 124 | 15 | 0.1210 | 0.12097 |
| `pair_complement` | both | (1,1) | 98 | 0 | 0.0000 | 98 | 21 | 0.2143 | 0.21429 |
| `pair_complement` | both | (1,2) | 209 | 0 | 0.0000 | 209 | 11 | 0.0526 | 0.05263 |
| `pair_complement` | both | (1,>=3) | 453 | 0 | 0.0000 | 453 | 3 | 0.0066 | 0.00662 |
| `pair_complement` | both | (2,0)[-,empty] | 5 | 0 | 0.0000 | 5 | 5 | 1.0000 | 1.00000 |
| `pair_complement` | both | (2,0)[-,full] | 176 | 0 | 0.0000 | 176 | 3 | 0.0170 | 0.01705 |
| `pair_complement` | both | (2,1) | 369 | 0 | 0.0000 | 369 | 20 | 0.0542 | 0.05420 |
| `pair_complement` | both | (2,2) | 321 | 0 | 0.0000 | 321 | 25 | 0.0779 | 0.07788 |
| `pair_complement` | both | (2,>=3) | 996 | 0 | 0.0000 | 996 | 10 | 0.0100 | 0.01004 |
| `pair_complement` | both | (>=3,0)[-,empty] | 1 | 0 | 0.0000 | 1 | 1 | 1.0000 | 1.00000 |
| `pair_complement` | both | (>=3,0)[-,full] | 2393 | 0 | 0.0000 | 2393 | 2 | 0.0008 | 0.00084 |
| `pair_complement` | both | (>=3,1) | 1522 | 0 | 0.0000 | 1522 | 14 | 0.0092 | 0.00920 |
| `pair_complement` | both | (>=3,2) | 3114 | 0 | 0.0000 | 3114 | 21 | 0.0067 | 0.00674 |
| `pair_complement` | both | (>=3,>=3) | 2648 | 0 | 0.0000 | 2648 | 12 | 0.0045 | 0.00453 |
| `shift` | dn | 0[empty] | 95 | 95 | 1.0000 | 0 | 0 | — | 0.00000 |
| `shift` | dn | 0[full] | 8073 | 8073 | 1.0000 | 0 | 0 | — | 0.00000 |
| `shift` | dn | 1 | 6056 | 211 | 0.0348 | 5845 | 770 | 0.1317 | 0.12715 |
| `shift` | dn | 2 | 11164 | 5517 | 0.4942 | 5647 | 1248 | 0.2210 | 0.11179 |
| `shift` | dn | >=3 | 12610 | 7186 | 0.5699 | 5424 | 1366 | 0.2518 | 0.10833 |
| `shift` | up | 0[empty] | 50 | 50 | 1.0000 | 0 | 0 | — | 0.00000 |
| `shift` | up | 0[full] | 897 | 897 | 1.0000 | 0 | 0 | — | 0.00000 |
| `shift` | up | 1 | 2612 | 93 | 0.0356 | 2519 | 363 | 0.1441 | 0.13897 |
| `shift` | up | 2 | 5456 | 2604 | 0.4773 | 2852 | 696 | 0.2440 | 0.12757 |
| `shift` | up | >=3 | 28983 | 18552 | 0.6401 | 10431 | 3232 | 0.3098 | 0.11151 |

### Protocol C (`M1_REPEATS = 3`), 341982 attempts over 2 chains, 61 s wall (no reversed timing pass)

| move | spin | from k | attempts | void | void rate | valid | accepted | cond. acc. | overall |
|---|---|---|---|---|---|---|---|---|---|
| `complement` | dn | 0[empty] | 3 | 0 | 0.0000 | 3 | 3 | 1.0000 | 1.00000 |
| `complement` | dn | 0[full] | 187 | 0 | 0.0000 | 187 | 5 | 0.0267 | 0.02674 |
| `complement` | dn | 1 | 1110 | 0 | 0.0000 | 1110 | 74 | 0.0667 | 0.06667 |
| `complement` | dn | 2 | 3111 | 0 | 0.0000 | 3111 | 224 | 0.0720 | 0.07200 |
| `complement` | dn | >=3 | 8170 | 0 | 0.0000 | 8170 | 1166 | 0.1427 | 0.14272 |
| `complement` | up | 0[empty] | 8 | 0 | 0.0000 | 8 | 8 | 1.0000 | 1.00000 |
| `complement` | up | 0[full] | 444 | 0 | 0.0000 | 444 | 5 | 0.0113 | 0.01126 |
| `complement` | up | 1 | 1023 | 0 | 0.0000 | 1023 | 72 | 0.0704 | 0.07038 |
| `complement` | up | 2 | 1947 | 0 | 0.0000 | 1947 | 231 | 0.1186 | 0.11864 |
| `complement` | up | >=3 | 9234 | 0 | 0.0000 | 9234 | 1100 | 0.1191 | 0.11912 |
| `insert_remove` | dn | 0[empty] | 109 | 61 | 0.5596 | 48 | 15 | 0.3125 | 0.13761 |
| `insert_remove` | dn | 0[full] | 1782 | 1782 | 1.0000 | 0 | 0 | — | 0.00000 |
| `insert_remove` | dn | 1 | 10114 | 4992 | 0.4936 | 5122 | 56 | 0.0109 | 0.00554 |
| `insert_remove` | dn | 2 | 28892 | 14383 | 0.4978 | 14509 | 114 | 0.0079 | 0.00395 |
| `insert_remove` | dn | >=3 | 73097 | 36105 | 0.4939 | 36992 | 583 | 0.0158 | 0.00798 |
| `insert_remove` | up | 0[empty] | 97 | 45 | 0.4639 | 52 | 22 | 0.4231 | 0.22680 |
| `insert_remove` | up | 0[full] | 4104 | 4104 | 1.0000 | 0 | 0 | — | 0.00000 |
| `insert_remove` | up | 1 | 9398 | 4619 | 0.4915 | 4779 | 58 | 0.0121 | 0.00617 |
| `insert_remove` | up | 2 | 17585 | 8616 | 0.4900 | 8969 | 97 | 0.0108 | 0.00552 |
| `insert_remove` | up | >=3 | 82810 | 40864 | 0.4935 | 41946 | 588 | 0.0140 | 0.00710 |
| `pair_complement` | both | (0,0)[empty,full] | 5 | 0 | 0.0000 | 5 | 5 | 1.0000 | 1.00000 |
| `pair_complement` | both | (0,0)[full,empty] | 5 | 0 | 0.0000 | 5 | 5 | 1.0000 | 1.00000 |
| `pair_complement` | both | (0,0)[full,full] | 4 | 0 | 0.0000 | 4 | 0 | 0.0000 | 0.00000 |
| `pair_complement` | both | (0,1)[empty,-] | 4 | 0 | 0.0000 | 4 | 4 | 1.0000 | 1.00000 |
| `pair_complement` | both | (0,1)[full,-] | 19 | 0 | 0.0000 | 19 | 4 | 0.2105 | 0.21053 |
| `pair_complement` | both | (0,2)[full,-] | 51 | 0 | 0.0000 | 51 | 1 | 0.0196 | 0.01961 |
| `pair_complement` | both | (0,>=3)[empty,-] | 1 | 0 | 0.0000 | 1 | 1 | 1.0000 | 1.00000 |
| `pair_complement` | both | (0,>=3)[full,-] | 368 | 0 | 0.0000 | 368 | 3 | 0.0082 | 0.00815 |
| `pair_complement` | both | (1,0)[-,empty] | 6 | 0 | 0.0000 | 6 | 6 | 1.0000 | 1.00000 |
| `pair_complement` | both | (1,0)[-,full] | 29 | 0 | 0.0000 | 29 | 4 | 0.1379 | 0.13793 |
| `pair_complement` | both | (1,1) | 80 | 0 | 0.0000 | 80 | 23 | 0.2875 | 0.28750 |
| `pair_complement` | both | (1,2) | 150 | 0 | 0.0000 | 150 | 8 | 0.0533 | 0.05333 |
| `pair_complement` | both | (1,>=3) | 784 | 0 | 0.0000 | 784 | 10 | 0.0128 | 0.01276 |
| `pair_complement` | both | (2,0)[-,empty] | 2 | 0 | 0.0000 | 2 | 2 | 1.0000 | 1.00000 |
| `pair_complement` | both | (2,0)[-,full] | 63 | 0 | 0.0000 | 63 | 1 | 0.0159 | 0.01587 |
| `pair_complement` | both | (2,1) | 190 | 0 | 0.0000 | 190 | 16 | 0.0842 | 0.08421 |
| `pair_complement` | both | (2,2) | 504 | 0 | 0.0000 | 504 | 31 | 0.0615 | 0.06151 |
| `pair_complement` | both | (2,>=3) | 1207 | 0 | 0.0000 | 1207 | 24 | 0.0199 | 0.01988 |
| `pair_complement` | both | (>=3,0)[-,full] | 119 | 0 | 0.0000 | 119 | 1 | 0.0084 | 0.00840 |
| `pair_complement` | both | (>=3,1) | 872 | 0 | 0.0000 | 872 | 13 | 0.0149 | 0.01491 |
| `pair_complement` | both | (>=3,2) | 2527 | 0 | 0.0000 | 2527 | 21 | 0.0083 | 0.00831 |
| `pair_complement` | both | (>=3,>=3) | 5771 | 0 | 0.0000 | 5771 | 18 | 0.0031 | 0.00312 |
| `shift` | dn | 0[empty] | 36 | 36 | 1.0000 | 0 | 0 | — | 0.00000 |
| `shift` | dn | 0[full] | 594 | 594 | 1.0000 | 0 | 0 | — | 0.00000 |
| `shift` | dn | 1 | 3373 | 94 | 0.0279 | 3279 | 400 | 0.1220 | 0.11859 |
| `shift` | dn | 2 | 9625 | 4501 | 0.4676 | 5124 | 1120 | 0.2186 | 0.11636 |
| `shift` | dn | >=3 | 24370 | 14774 | 0.6062 | 9596 | 2730 | 0.2845 | 0.11202 |
| `shift` | up | 0[empty] | 29 | 29 | 1.0000 | 0 | 0 | — | 0.00000 |
| `shift` | up | 0[full] | 1368 | 1368 | 1.0000 | 0 | 0 | — | 0.00000 |
| `shift` | up | 1 | 3137 | 124 | 0.0395 | 3013 | 375 | 0.1245 | 0.11954 |
| `shift` | up | 2 | 5860 | 2825 | 0.4821 | 3035 | 625 | 0.2059 | 0.10666 |
| `shift` | up | >=3 | 27604 | 16805 | 0.6088 | 10799 | 3288 | 0.3045 | 0.11911 |

### The complement channel: the closed form, tested where it applies

The single-spin complement's acceptance has a closed form at this point.  With `w_loc = exp(6 (l_up + l_dn) - 6 l_up_dn)` (`-eps_d = U = 6`), flipping a **full** spin to empty changes the exponent by `-6 beta + 6 l_other`, so

```
A = exp(-6 (beta - l_other)) = exp(-60 d),        d = 1 - l_other/beta
```

Two details decide how that statement has to be tested, and getting either wrong makes a *correct* formula look violated:

1. **It applies only to a full spin.**  A complement attempted on a spin carrying segments has an unrelated log-ratio; averaged into the same bucket, the two populations produce a number matching neither.  Hence the `complemented was` column, and why only `d_bin*` rows are covered by the formula.
2. **`d` is the exponent's own variable, so bins go on `d`, not on `l_other`.** Inside `[d_lo, d_hi)` the law confines the rate to `[exp(-60 d_hi), exp(-60 d_lo))`, which brackets each row by known numbers at most a decade apart.  Feeding a bucket's *mean* `l_other` into a steep exponential instead would measure Jensen's inequality, not the law.

The mirror case is a result in its own right, not a control: complementing an **empty** spin *enters* `full`, and the same algebra gives `A = 1` exactly, whatever the other spin is doing.  That asymmetry -- entry free, exit `exp(-60 d)` -- is the mechanism to be compared against in the proposal comparison.

| protocol | move | spin | complemented was | d = 1 − l_other/β | attempts | accepted | rate | law bracket |
|---|---|---|---|---|---|---|---|---|
| A | `complement` | dn | empty | — | 32 | 32 | 1.00000 | 1.0000 (exact) |
| A | `complement` | dn | k ≥ 1 | — | 9827 | 959 | 0.09759 | no law claimed |
| A | `complement` | dn | **full** | 0 – 0.0001 (mean 0.0000) | 6 | 6 | 1.00000 | [0.9940, 1.0000) |
| A | `complement` | dn | **full** | 0.01 – 0.05 (mean 0.0337) | 115 | 23 | 0.20000 | [0.0498, 0.5488) |
| A | `complement` | dn | **full** | 0.05 – 0.2 (mean 0.1245) | 960 | 3 | 0.00313 | [0.0000, 0.0498) |
| A | `complement` | dn | **full** | 0.2 – 1 (mean 0.7470) | 1641 | 0 | 0.00000 | [0.0000, 0.0000) |
| A | `complement` | up | empty | — | 10 | 10 | 1.00000 | 1.0000 (exact) |
| A | `complement` | up | k ≥ 1 | — | 12346 | 4389 | 0.35550 | no law claimed |
| A | `complement` | up | **full** | 0 – 0.0001 (mean 0.0000) | 9 | 9 | 1.00000 | [0.9940, 1.0000) |
| A | `complement` | up | **full** | 0.01 – 0.05 (mean 0.0299) | 48 | 10 | 0.20833 | [0.0498, 0.5488) |
| A | `complement` | up | **full** | 0.05 – 0.2 (mean 0.1028) | 85 | 1 | 0.01176 | [0.0000, 0.0498) |
| A | `complement` | up | **full** | 0.2 – 1 (mean 0.8817) | 158 | 0 | 0.00000 | [0.0000, 0.0000) |
| C | `complement` | dn | empty | — | 3 | 3 | 1.00000 | 1.0000 (exact) |
| C | `complement` | dn | k ≥ 1 | — | 12391 | 1464 | 0.11815 | no law claimed |
| C | `complement` | dn | **full** | 0 – 0.0001 (mean 0.0000) | 1 | 1 | 1.00000 | [0.9940, 1.0000) |
| C | `complement` | dn | **full** | 0.01 – 0.05 (mean 0.0385) | 26 | 3 | 0.11538 | [0.0498, 0.5488) |
| C | `complement` | dn | **full** | 0.05 – 0.2 (mean 0.1257) | 68 | 1 | 0.01471 | [0.0000, 0.0498) |
| C | `complement` | dn | **full** | 0.2 – 1 (mean 0.8419) | 92 | 0 | 0.00000 | [0.0000, 0.0000) |
| C | `complement` | up | empty | — | 8 | 8 | 1.00000 | 1.0000 (exact) |
| C | `complement` | up | k ≥ 1 | — | 12204 | 1403 | 0.11496 | no law claimed |
| C | `complement` | up | **full** | 0 – 0.0001 (mean 0.0000) | 4 | 4 | 1.00000 | [0.9940, 1.0000) |
| C | `complement` | up | **full** | 0.01 – 0.05 (mean 0.0431) | 33 | 1 | 0.03030 | [0.0498, 0.5488) |
| C | `complement` | up | **full** | 0.05 – 0.2 (mean 0.1109) | 148 | 0 | 0.00000 | [0.0000, 0.0498) |
| C | `complement` | up | **full** | 0.2 – 1 (mean 0.8440) | 259 | 0 | 0.00000 | [0.0000, 0.0000) |


### Which move causes each sector change

Accepted moves only, so every accepted move is attributed to the transition it made.  The filter keeps **every row where the sector label changes** -- those are the transitions the aggregate counters cannot express -- plus every row touching `0[`, which separates *entering* the fully occupied sector from *leaving* it.  Only pure in-bulk identities (`from == to`, both interior) are dropped: they are accepted moves that changed the geometry without changing the expansion order, and there are a great many of them.

| protocol | move | spin | from | to | count |
|---|---|---|---|---|---|
| A | `complement` | dn | `0[empty]` | `0[full]` | 32 |
| A | `complement` | dn | `0[full]` | `0[empty]` | 32 |
| A | `complement` | up | `0[empty]` | `0[full]` | 10 |
| A | `complement` | up | `0[full]` | `0[empty]` | 20 |
| A | `insert_remove` | dn | `0[empty]` | `1` | 18 |
| A | `insert_remove` | dn | `1` | `0[empty]` | 16 |
| A | `insert_remove` | dn | `1` | `2` | 18 |
| A | `insert_remove` | dn | `2` | `1` | 16 |
| A | `insert_remove` | dn | `2` | `>=3` | 20 |
| A | `insert_remove` | dn | `>=3` | `2` | 19 |
| A | `insert_remove` | up | `0[empty]` | `1` | 10 |
| A | `insert_remove` | up | `1` | `0[empty]` | 8 |
| A | `insert_remove` | up | `1` | `2` | 21 |
| A | `insert_remove` | up | `2` | `1` | 19 |
| A | `insert_remove` | up | `2` | `>=3` | 52 |
| A | `insert_remove` | up | `>=3` | `2` | 50 |
| A | `pair_complement` | both | `(0,0)[empty,full]` | `(0,0)[full,empty]` | 10 |
| A | `pair_complement` | both | `(0,0)[full,empty]` | `(0,0)[empty,full]` | 8 |
| A | `pair_complement` | both | `(0,1)[empty,-]` | `(0,1)[full,-]` | 8 |
| A | `pair_complement` | both | `(0,1)[full,-]` | `(0,1)[empty,-]` | 2 |
| A | `pair_complement` | both | `(0,2)[empty,-]` | `(0,2)[full,-]` | 4 |
| A | `pair_complement` | both | `(0,2)[full,-]` | `(0,2)[empty,-]` | 2 |
| A | `pair_complement` | both | `(1,0)[-,empty]` | `(1,0)[-,full]` | 16 |
| A | `pair_complement` | both | `(1,0)[-,full]` | `(1,0)[-,empty]` | 15 |
| A | `pair_complement` | both | `(2,0)[-,empty]` | `(2,0)[-,full]` | 5 |
| A | `pair_complement` | both | `(2,0)[-,full]` | `(2,0)[-,empty]` | 3 |
| A | `pair_complement` | both | `(>=3,0)[-,empty]` | `(>=3,0)[-,full]` | 1 |
| A | `pair_complement` | both | `(>=3,0)[-,full]` | `(>=3,0)[-,empty]` | 2 |
| C | `complement` | dn | `0[empty]` | `0[full]` | 3 |
| C | `complement` | dn | `0[full]` | `0[empty]` | 5 |
| C | `complement` | up | `0[empty]` | `0[full]` | 8 |
| C | `complement` | up | `0[full]` | `0[empty]` | 5 |
| C | `insert_remove` | dn | `0[empty]` | `1` | 15 |
| C | `insert_remove` | dn | `1` | `0[empty]` | 13 |
| C | `insert_remove` | dn | `1` | `2` | 43 |
| C | `insert_remove` | dn | `2` | `1` | 41 |
| C | `insert_remove` | dn | `2` | `>=3` | 73 |
| C | `insert_remove` | dn | `>=3` | `2` | 72 |
| C | `insert_remove` | up | `0[empty]` | `1` | 22 |
| C | `insert_remove` | up | `1` | `0[empty]` | 20 |
| C | `insert_remove` | up | `1` | `2` | 38 |
| C | `insert_remove` | up | `2` | `1` | 36 |
| C | `insert_remove` | up | `2` | `>=3` | 61 |
| C | `insert_remove` | up | `>=3` | `2` | 59 |
| C | `pair_complement` | both | `(0,0)[empty,full]` | `(0,0)[full,empty]` | 5 |
| C | `pair_complement` | both | `(0,0)[full,empty]` | `(0,0)[empty,full]` | 5 |
| C | `pair_complement` | both | `(0,1)[empty,-]` | `(0,1)[full,-]` | 4 |
| C | `pair_complement` | both | `(0,1)[full,-]` | `(0,1)[empty,-]` | 4 |
| C | `pair_complement` | both | `(0,2)[full,-]` | `(0,2)[empty,-]` | 1 |
| C | `pair_complement` | both | `(0,>=3)[empty,-]` | `(0,>=3)[full,-]` | 1 |
| C | `pair_complement` | both | `(0,>=3)[full,-]` | `(0,>=3)[empty,-]` | 3 |
| C | `pair_complement` | both | `(1,0)[-,empty]` | `(1,0)[-,full]` | 6 |
| C | `pair_complement` | both | `(1,0)[-,full]` | `(1,0)[-,empty]` | 4 |
| C | `pair_complement` | both | `(2,0)[-,empty]` | `(2,0)[-,full]` | 2 |
| C | `pair_complement` | both | `(2,0)[-,full]` | `(2,0)[-,empty]` | 1 |
| C | `pair_complement` | both | `(>=3,0)[-,full]` | `(>=3,0)[-,empty]` | 1 |

