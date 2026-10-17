# P6-M — Statistical results: the frozen M1′ and M2′ applied to independent data

**Stage:** P6-M. **Point:** `x0_y6` = (0.0, 6.0), `n_tau = 128`, `beta = 10`.
**Arms:** D (`SplitMergeSampler`) and E (`ArmE`), 12 independent chains each (seeds 101–112).
**Companion:** `docs/P6_M_independent_validation.md` (raw observables, physical checks, ED),
`docs/P6_M_decision_report.md` (the eight questions, the classification).
**Machine-readable record:** `results/p6m_validation.json`; frozen-gate transcript
`results/p6m_validate.log`.

---

## 1. What was applied, and how

`tools/p6m_validate.py` **imports** the frozen procedures — `tools/p6l2_readjudicate.py` for M1′
(sha256 `6194cdf5…348737`) and `tools/p6l2_m2.py` for M2′ clause (b) (sha256 `346724b4…7f1ec`) —
and passes them this point's chains. No constant is retyped and none is changed; the values the
criteria used are recorded in `criterion_constants_reused_not_retyped`:

```
c_max_chain = 3.078088072842176    z_pool_crit = 2.497705474412373
rel_sd_certify_max = 0.15          alpha_cell  = 0.05
boot = 300                         alpha_subtest = 0.025    alpha_stat = 0.0125
```

Nothing was recalibrated on the new data. The one edit in the validator is a **file-name rebinding**
(the frozen analyzer hardcodes `results/p6l1_*`; `_rebind_l1_paths()` points those two name helpers
at the P6-M artifacts). `tools/p6l1_analyze.py` remains byte-identical at `e80419aa…200ecf96`,
which was verified by hash before and after. Without that rebinding the legacy gates would have
returned "cell unavailable" — a missing result, not the gate verdict it is.

The input chain hashes agree with their sidecars for all 24 chains
(`chain_hash_agreement_with_sidecars` = `true`), so the analysis provably read the samples the run
wrote.

## 2. M1′ — the per-chain difference test

One cell = one arm at one point. Each cell has two sub-tests, `occupation` (`l_up/beta` vs
`l_dn/beta`) and `order` (`k_up` vs `k_dn`). Per chain, `z_i = (u_i − d_i)/sigma_i` with `sigma_i`
from the **paired difference series**; the cell fails if any certified `|z_i| > 3.0781` or if
`|Z_pool| = |sum z_i|/sqrt(m) > 2.4977` or if `Q = sum z_i^2` exceeds the `chi^2_{m−1}` cut. A
chain whose `sigma` is not certified (`rel_sd(sigma) > 0.15`) cannot fail the test, and enough such
chains make the cell **INCONCLUSIVE** (instrument) rather than PASS or FAIL.

| cell | sub-test | verdict | max \|z\| | `Z_pool` | `Q` (p) | uncertified | median `rel_sd` | median `rho` |
|---|---|---|---|---|---|---|---|---|
| `x0_y6_ntau128_D` | occupation | **PASS** | 2.2680 | +0.7346 | 19.44 (p = 0.078) | **0 / 12** | 0.0789 | 1.3140 |
| `x0_y6_ntau128_D` | order | **INCONCLUSIVE** | 2.4384 | +1.4733 | 15.10 (p = 0.236) | **8 / 12** | 0.1727 | 1.1246 |
| `x0_y6_ntau128_E` | occupation | **PASS** | 1.7394 | +0.1322 | 8.48 (p = 0.747) | **0 / 12** | 0.1088 | 1.4177 |
| `x0_y6_ntau128_E` | order | **INCONCLUSIVE** | 1.5824 | +0.3853 | 7.42 (p = 0.829) | **11 / 12** | 0.1973 | 1.1046 |

**Nothing was rejected.** On the two adjudicable sub-tests the verdict is PASS on both arms, with
the largest certified chain statistic at 2.27 (D) and 1.74 (E) against a cut of 3.0781, and both
pooled statistics far inside `z_crit` (0.73 and 0.13 against 2.4977). No heterogeneity excess
either (`Q` p = 0.078 and 0.747).

**The `order` sub-tests are unadjudicable, and that was predicted.** The pre-registered
`uncertified_fix` — the criterion's own arithmetic, `N ≈ 2·tau_hat·(11/(4r^2))` at `r = 0.15` —
gives the required exposure:

| cell | worst-chain `tau_int` | required `n_samples` | multiple of the frozen 16 000 |
|---|---|---|---|
| D | 158.10 | 38 647 | **2.42×** |
| E | 313.22 | 76 565 | **4.79×** |

P6-L2 predicted, from the 72-chain calibration set alone, that the order series needs
`N >= 32 000`. An independent point reproduces that prediction in the right range (D is close to it;
E, whose order autocorrelation time is twice as long, needs more). The frozen exposure of 16 000
measurements per chain was fixed by the authorization, so this is a **pre-registered shortfall of
the instrument, not a discovery about the point**.

**And the evidence in hand contains no rejection.** The largest order `z` in arm D (2.4384, chain 6)
comes from a **certified** chain and is below `C_MAX_CHAIN`. In arm E the largest (1.5824, chain 10)
comes from an **uncertified** chain, whose σ is by construction understated, so its true value is
lower still. Both pooled statistics are unremarkable. The rule being followed is the record's own:
**INCONCLUSIVE (instrument) ≠ FAIL (physics)** — this sub-test has no instrument, and it has not
produced a failure.

## 3. M2′ — certification, then a joint block bootstrap

Clause (a): every gate-relevant observable must be **certified** (`rel_sd(sigma) <= 0.15`).
Clause (b): a joint block bootstrap over the cell's 48 tests, one common block index per replicate
across the four channels `(l_single, l_up, l_dn, l_up_dn)`, statistic `t = max|q/s_analytic|` over
the cell's tests, `p = (sum[sample >= observed] + 1)/(B + 1)` with `B = 300`; **INCONSISTENT** if
`p <= 0.05`.

| cell | clause (a) | median `rel_sd` | median `n_eff` | block `b` | `t_obs` | null p50 / p95 / p99 | `p_cell` | verdict |
|---|---|---|---|---|---|---|---|---|
| `x0_y6_ntau128_D` | all 4 CERTIFIED | 0.0422 | 2018 | 13 | 1.8966 | 2.486 / 3.621 / 4.098 | **0.8837** | **CERTIFIED** |
| `x0_y6_ntau128_E` | all 4 CERTIFIED | 0.0504 | 1400 | 22 | 2.2232 | 2.346 / 3.714 / 4.690 | **0.5914** | **CERTIFIED** |

Clause (a) certifies `M_loc^2`, `n_up`, `n_dn` and `D_occ` on every chain of both cells (0
uncertified of 12 in each channel). Clause (b) does not reject: the observed cell statistics sit
between the bootstrap null's median and its 90th percentile, and the family-wise p-values are 0.88
and 0.59. `absolute_value_is_vacuous_here = true` on both cells records that the signed maximum
coincided with the absolute maximum — the null's upper tail was the only tail that mattered.

Two diagnostics that the authorization asks for explicitly:

* **Bootstrap uncertainty-estimator consistency.** The correlation between `log(tau_int error)` and
  `log(binning error)` across the cell's chains is **0.9975** (D) and **0.9976** (E). The two
  independent error estimators agree chain-by-chain, which is what licenses the bootstrap's use of
  `s_analytic`.
* **Effective sample size.** Median `n_eff` per test is 2 018 (D) and 1 400 (E) out of 192 000
  samples — i.e. the design's 16 000 measurements per chain buy ≈1 400–2 000 *independent*
  observations per chain-cell, which is the number that matters for clause (a) and for the
  `uncertified_fix` arithmetic above.

## 4. Legacy M1–M7, for comparability with the accepted record

Design §6.2 fixed *before sampling* that the legacy gates would also be run by the **frozen**
`tools/p6l1_analyze.py`, and that "M1 and M2 will fail or pass there for the reasons P6-L2
diagnosed; that is expected and is reported as the demonstration of the defect, not as a result
about the point."

| cell | M1 | M2 | M3 | M4 | M5 | M7 |
|---|---|---|---|---|---|---|
| `x0_y6_ntau128_D` | **FAIL** | PASS | PASS | PASS | PASS | PASS |
| `x0_y6_ntau128_E` | PASS | **FAIL** | PASS | PASS | PASS | PASS |

This is exactly the demonstration. The two arms fail **different** legacy gates on the same point
and the same configurations — arm D fails M1, arm E fails M2, and each passes what the other
fails. A criterion whose verdict flips with the move set while the physics is unchanged is a
statement about the criterion.

* **Legacy M1 on arm D** fails at worst `|z| = 3.0255` under the **`hypot` denominator**. The
  frozen gate's own size diagnostic measures the cause: `rho = sigma_own/sigma_hypot` has median
  1.3140 (range 1.2563–1.3718) over the 12 chains, because the two occupations are **anti-correlated**
  (median Pearson `r(n_up, n_dn) = −0.2595`) and the spin mode is slower than the charge mode
  (median `tau_int(gap) = 14.12` against `tau_int(up) = 8.49`, `tau_int(dn) = 9.47`). The effective
  cut is therefore **2.283σ**, not 3σ, and the implied per-chain size is 0.0224 (per-cell 0.2383 at
  m = 12). Both facts are the P6-L2 diagnosis, reproduced on data that had no part in it: P6-L2
  measured `rho_median` 1.29–1.49 and named the `hypot` term as the *one* term responsible. Here
  `rho_median` = 1.3140 (D) and 1.4177 (E) on the occupation sub-test.
* **M1′ on the same chains passes**, because M1′ takes `sigma` from the paired difference series
  and so does not assume a spin independence the observable violates. The pair (legacy M1 FAIL,
  M1′ PASS) on identical data is the whole result of the correction.
* **Legacy M2 on arm E** fails on the 20 % clause, whose per-cell size P6-L2 measured at 0.782
  (the clause sits at the 96.9th percentile of its own statistic). M2′ replaces the constant with a
  family-wise bootstrap p-value and certifies.

The `order` half of legacy M1 is untouched by all of this: worst `|mean k_up − mean k_dn|` z is
2.588 (D), below its cut, and the two arms agree on `k` (4.399 ± 0.055 vs 4.307 ± 0.087 for up).

## 5. Power, stated — and a correction to the design document

**Correction, recorded transparently.** `docs/P6_M_design.md` §6.3 (frozen, sha `a30bd562…4642b9`,
not edited) states: "the power of this design to detect a size of 0.20 instead of 0.05 is only
≈ 0.18". Both the label and the number are wrong:

* **0.1855 is not a power — it is the false-alarm rate over four tests**, `1 − 0.95^4`. The design's
  own arithmetic is in `results/p6m_validation.json::power`:

| | 1 test | 2 tests | 4 tests |
|---|---|---|---|
| false-alarm rate if perfectly sized | 0.0500 | 0.0975 | **0.1855** |
| probability of detecting a true size of 0.20 | 0.2000 | **0.3600** | 0.5904 |

* The correct statement for this stage is that **two** cell tests were expected to be adjudicable
  (the two occupation sub-tests), and the realized count is exactly two — the order sub-tests
  returned INCONCLUSIVE. So the design's power against a true size of 0.20 is **0.36**, its
  false-alarm rate is **0.0975**, and the number 0.18 belongs to neither.

**What a single point can and cannot say.** A PASS at one point is **not** evidence that the size is
0.05: even a perfectly sized criterion has a 0.95 probability of showing no rejection at one
independent cell, and a criterion whose true size is 0.20 still has a 0.64 probability of showing
none. What one independent point *can* do is falsify — a rejection at a point outside the
calibration set is evidence of mis-sizing, and its p-value grades the evidence. **No rejection
occurred at this point.** That is the honest content of the result: M1′ and M2′ were not falsified,
and their sizes remain unmeasured to within this design's power.

## 6. Covariance-aware spin symmetry

The authorization asks specifically for the covariance-aware form. M1′'s occupation sub-test *is*
that check, with the denominator taken from the paired difference series:

| cell | max \|z\| | `Z_pool` | conclusion |
|---|---|---|---|
| D | 2.2680 | +0.7346 | no spin asymmetry detected |
| E | 1.7394 | +0.1322 | no spin asymmetry detected |

The `rho` column of §2 quantifies how much the covariance matters: `rho_median = 1.3140` (D) and
`1.4177` (E) on the occupation series, i.e. the `hypot` denominator would have understated the
error of the spin difference by 31–42 %, precisely as on the calibration set. The measured spin
gaps (`n_up − n_dn`) are +0.003093 ± 0.004210 (D) and −0.000464 ± 0.003510 (E).

This is worth stating against P6-K, which found 2 of 5 **non-production** E1 points breaking spin
symmetry at +5.26σ/−5.64σ. At this point, with the production move sets, both arms are symmetric.
The two statements are compatible: P6-K's E1 set had no `split_merge` and one M1 attempt per sweep.

## 7. What is still not adjudicable, and why it matters for a map

1. **Half of M1′ — the `order` sub-test — is permanently INCONCLUSIVE at the frozen exposure**
   (needs 2.4× (D) / 4.8× (E) more samples on the worst chain), and the shortfall is
   arm-dependent, so it cannot be removed by a single global exposure change.
2. **A single point cannot size a criterion.** §5. Only falsification was available, and no
   falsification occurred.
3. **The lattice-measure offset is evaluated by no internal criterion.** M1′, M2′ and M1–M7 all
   compare chains *to each other*; a bias common to all 24 chains is invisible to every one of
   them. The `M_loc^2` offset of ≈ +0.6 % to +1.4 % against ED at this rung (§`P6_M_independent_validation.md` §7)
   and the resolved `D_occ` deficit are *outside* the gate structure by construction. This is not a
   defect of the criteria — it is the boundary of what a self-consistency test can ever say, and it
   is where P6-G's lattice-measure finding lives.
