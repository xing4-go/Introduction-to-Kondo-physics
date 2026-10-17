# P6-C / E1 — statistical reconstruction (A3)

Companion to `docs/P6_E1_report.md` §4. This document answers the authorization's A3: *"Reconstruct
the original statistical estimates from the recovered measurement histories. Explain any differences
between the recomputed uncertainties and the stored uncertainties, including weighted aggregation and
jackknife behavior. Distinguish estimator disagreement, poor mixing, insufficient effective sample
size, and missing provenance."*

A3 has no pass/fail form. It is a reconstruction, and its output is a set of attributions.

Data: `docs/P6_E1_statistical_reconstruction.csv` (40 rows: 5 points × 8 observables),
`docs/P6_E1_binning_plateau.csv` (35 rows), `docs/P6_E1_thermalisation.csv` (40 rows). Raw series:
`results/p6_e1_<point>.npz`.

---

## 1. What was recomputed, and from what

For each of the five points, every observable in `results/p5_coarse.jsonl` was recomputed from the
recovered per-measurement series using `statistics.estimate()` — the same function the stored values
came from — and the result extended with the four fields `phase_scan._estimate_dict` drops:
`window`, `plateau`, `err_tau`, `tau_int_error`. A1 established (§2 of the main report) that the
*stored* fields of these same estimates reproduce bitwise, so every difference discussed below is a
difference in a field that was never stored, or in the relation between stored fields — never in a
value.

The recomputed error is not `max(err_tau, binning_error)`. It is the jackknife `error` that
`observables._weighted` returns (`src/observables.py:233`), and that is the number written to the
artifact. This is the whole of erratum #1: P5's documentation says the stored error is "the
conservative of the two", and `statistics.estimate()` does compute `max(err_tau, err_bin)`, but
`_weighted` overwrites it downstream.

| relation | count |
|---|---|
| `error == max(err_tau, err_bin)` | 5 / 40 — and all five are `mean_sign`, so **0 / 35** among the physics observables |
| `error > binning_error` | 32 / 40 |
| `error < binning_error` | **3 / 40** |

## 2. The three rows where the stored error is below the binning error

| point | observable | `err_tau` | `binning_error` | stored `error` (jackknife) | `max` of the two |
|---|---|---|---|---|---|
| `x=0, y=1` | `M_loc^2` | 0.002584 | 0.002999 | **0.002897** | 0.002999 |
| `x=0.5, y=6` | `n_up` | 0.003461 | 0.003806 | **0.003591** | 0.003806 |
| `x=0.5, y=6` | `n_dn` | 0.003426 | 0.003779 | **0.003566** | 0.003779 |

The jackknife lands strictly between the two routes in all three rows. That is the mechanism: the
stored `error` is a *third* estimator, not a `max` of the other two, so wherever the jackknife is
smaller than the larger of `err_tau` and `binning_error` the documented relation fails. It fails
in the direction that *understates* the error, which is why it matters for the flag logic: the
status test is `err_bin > 0 and |err_tau − err_bin| > 0.20 · err_bin` (`src/statistics.py`), and the
overwritten `error` is not part of it, so the flag was never wrong — only the documentation of what
`error` means.

**Why the `mean_sign` rows are degenerate.** `⟨sign⟩ = 1.0` exactly at all five points, with
`err_tau = binning_error = error = 0.0` and `τ_int = 0.5` (the estimator's floor). With zero
variance all three routes are 0 and `max(0, 0) = 0 = error`, so the five rows where the documented
relation holds are the five rows that carry no information. The user-visible count "5/40 hold" is
therefore *worse* than it looks: among the 35 informative rows the relation holds **zero** times.
This is consistent with `AGENTS.md` ("`⟨sign⟩ < 1` … means a bug, not physics") and is why
`docs/P6_E1_binning_plateau.csv` has 35 rows and not 40 — a constant series has no blocking curve.

## 3. Which flag branch fired, read instead of bounded

The audit could only *bound* which branch of the `INSUFFICIENT` test fired, because `window` and
`err_tau` were not stored. Both are recovered:

| branch | predicate | count |
|---|---|---|
| window grew past `N/10` | `window > 0.10 · n_samples` | **1** |
| estimators disagree | `err_bin > 0` and `|err_tau − err_bin| > 0.20 · err_bin` | **28** |
| flagged `INSUFFICIENT` (either) | | **28** |

The single window-branch row is `x=1, y=6`, `order_dn`: `window = 4141` against a limit of `3200`
(`τ_int = 1663.8`), i.e. the Sokal window wanted 26 % of the chain. The largest `window / N` over
all rows is 0.1294.

Estimator disagreement dominates: 27 rows fire *only* the estimator branch, one row
(`x=1, y=6`, `order_dn`) fires both, and no row fires the window branch alone. Every flagged row is
a physics observable — `mean_sign` is `OK` everywhere, trivially, being zero-variance. So the P5
flag is overwhelmingly "the two error routes disagree by more than 20 %", which is a statement that
the sample cannot resolve its own error bar — not that a physical result moved.

## 4. The blocking ladder has not plateaued, and stops at 256

`binning_error` takes the **last point** of the blocking curve (`src/statistics.py:166-184`: the
plateau is *defined* as the final value, and `plateau_lo` walks down only while a point is within
`AGREEMENT_TOL = 0.20` of that final value). The production call uses the default ladder, capped at
`b = 256`. So `binning_error` is a plateau value only if the curve has flattened by 256. The
recovered curve — E1 extended it to `b = 512` — says it has not:

| | `σ(128)` | `σ(256)` | `σ(512)` | `σ(512)/σ(256)` |
|---|---|---|---|---|
| `x=1, y=6`, `order_dn` | 0.09619 | **0.13515** | 0.18773 | **1.389** |
| `x=1, y=6`, `order_up` | 0.10745 | 0.14636 | 0.19502 | 1.333 |
| `x=1, y=3`, `order_up` | 0.11220 | 0.15456 | 0.21054 | 1.362 |
| `x=1, y=3`, `order_dn` | 0.11179 | 0.15313 | 0.20868 | 1.363 |
| `x=0.5, y=6`, `order_up` | 0.08425 | 0.10590 | 0.13720 | 1.296 |
| `x=0, y=1`, `order_up` | 0.09551 | 0.12147 | 0.14424 | 1.187 |
| `x=0.5, y=6`, `n_up` | 0.00337 | 0.00381 | 0.00345 | 0.907 ← flat |

The stored `binning_error` equals `σ(256)` exactly — verified to the last digit at `x=1, y=6`
`order_dn`: `0.13515376466109455` recomputed, matching the stored value bitwise under A1, and
`σ(512) = 0.18773`. So **the blocking route understates its own error by up to 39 % at the worst
point**, and 33 of 35 rows are still rising at the top of the ladder (`plateau_span == 0` for 34 of
35 — the "plateau" is a single point, which is what "not plateaued" looks like in that encoding).
Only two rows fall: `n_up` at `x=0.5, y=6` (0.907, genuinely flat) and `n_up` at `x=0, y=1` (1.071).

This is a *new* finding, not one of P5's three errata, and it is not repaired: the production ladder
and the plateau definition live in frozen `src/`. It changes no value and no flag, but it means the
`binning_error` column is a lower bound, and any future reported error bar should either extend the
ladder or say which rung it was taken at.

## 5. Two diagnostics that disagree — and what that implies

At `x=1, y=3` three observables have a *small* `τ_int` and a *rising* blocking curve at once:

| observable | `τ_int` | `σ(512)/σ(256)` |
|---|---|---|
| `D_occ` | 2.6 | 1.194 |
| `M_loc^2` | 2.7 | 1.225 |
| `chi_loc` | 9.7 | 1.300 |
| `n_up` (for contrast) | 111.1 | 1.339 |

A blocking curve must be flat well before `b = 256` if `τ_int ≈ 2.6`: successive blocks of 256 are
~100 correlation times apart, so within-block correlation is fully captured and the curve has
nothing left to climb. The `τ_int` route says the sample is long enough; the blocking route says it
is not. These cannot both be right, and the most economical reconciliation is that part of the rise
is **not autocorrelation but a slow motion of the mean** — a drift or a very-low-frequency mode that
`τ_int` (an integrated autocorrelation of a detrended-looking series) does not see the same way
blocking does. Section 6 tests that reading where it can be tested.

I state this as what the evidence shows and not as a settled cause: distinguishing "long
autocorrelation tail that the Sokal window truncates" from "unresolved drift" needs a longer series
than either diagnostic can manufacture, which is E3's question.

## 6. Drift: where the recovered blocks have any power at all

Ten block means per chain (`n_meas/10 = 1600` measurements each), slope against its own residual
error, in `docs/P6_E1_thermalisation.csv`:

| point | chains | `τ_int` vs block length | largest \|slope\|/σ | reading |
|---|---|---|---|---|
| `x=0, y=1` | both | `τ_int ≈ 1.4`, block 1600 | 1.3–1.8 σ | **powered null**: blocks are independent, no drift detected |
| `x=0.5, y=6` | both | `τ_int ≈ 1–200` | < 2 σ | partially powered; no drift detected |
| `x=1, y=3` | both | `τ_int ≈ 100–926` | < 2 σ | **weak**: blocks correlated, nominal σ understated |
| `x=1, y=6` | both | `τ_int ≈ 45–1567`, block 1600 | 2.5 σ (chain 1, `order_up`) | **no power**: `τ_int` ≈ block length, so "10 blocks" is ≈ 10 correlated samples |

**No slope exceeds 3 σ anywhere** — but that is only a real negative result at the control point.
At `x=1, y=6` the block means are `1.94, 0.77, 2.00, …, 0.00, 0.41, 1.20, 2.00` (chain 0) and
`2.80, 1.82, 0.03, 0.01, …, 4.00, 4.00` (chain 1); the ladder swings by ~10× the quoted error, and
the reason it is not a 10 σ detection is that the ten block means are not independent samples at
`τ_int ≈ 10³`. Calling this "no drift" would be reading a test with no power as a pass.

## 7. The four causes, attributed

The authorization asks for these to be distinguished rather than merged. Row counts are out of the
40 reconstructed rows (35 informative).

**Estimator disagreement — 28 rows (all 28 flags; 26 of them exclusively this).** The stored `error`
is a 32-bin sign-weighted jackknife (`observables.py:233`) while the flag compares `err_tau` against
`binning_error`. They differ by more than 20 % almost everywhere the chains are slow, and in the
same rows the blocking route is itself a lower bound (§4). Both routes are "correct" implementations
of different estimators; what is missing from the artifact is the *agreement* they were supposed to
provide. Recovered: `err_tau`, `window`, `plateau`, `binning_error` and `error` are all in the CSV,
so the disagreement can now be inspected row by row.

**Poor mixing — measured, 4 of 5 points, decisive at `x=1`.** The recovered series shows the order
observable is a two-sector process: at `x=1, y=6` each chain crosses the sector boundary only
10–16 times in 16000 measurements, in excursions of hundreds of measurements, and `N_eff ≈ 10` for
`order_dn` is a count of those events, not a formula artefact. Per-chain `τ_int` for the same
observable differs by up to 12.7× (`chi_loc`: 33.3 vs 423.0) and the chains end in different sectors,
producing the +3.8 σ gap measured in A2. At the control `x=0, y=1` the same diagnostics invert
(58–66 crossings, excursions of ~9, gap 0.1–0.4 σ).

**Insufficient effective sample size — the same rows, and not separable from the previous item by
this data.** `N_eff = N/(2τ_int)` is small because the number of independent events is small; whether
the cure is more measurements or better moves is exactly what E1 cannot decide. The `τ_int`
estimates are themselves poorly determined where they matter most — pooled `τ_int(order_dn) =
1663.8 ± 1197.1` (72 % relative), per chain `1567.4 ± 1430.4` (91 %) — which is the classic signature
of a chain shorter than its own correlation time, and it also caps the resolving power of any
move-set experiment that uses `tau_int_error` as its threshold (§5.5 of the main report).

**Missing provenance — none.** This is the one cause A3 can eliminate. The audit's §7 gaps —
`window`, `plateau`, `err_tau`, `ρ(t)`, `cov(n_up, n_dn)`, per-chain means, the time ordering — are
all recovered and hashed at the five points. Where the stored and recomputed uncertainties differ,
the difference is now attributable to a named line of code or a named estimator in every case; no
row is left unexplained for want of a stored field.

## 8. Covariance recovery, and one more finding

`cov(n_up, n_dn)` was recoverable only from the raw series; it is now in
`results/p6_e1_*.json` under `derived`, with `n_d` and `C_eff` recomputed both ways:

| point | `cov(n_up, n_dn)` | `corr` | `n_d` error, stored `hypot` route | `n_d` error, covariance-aware jackknife | ratio |
|---|---|---|---|---|---|
| `x=0.5, y=6` | −0.19138 | **−0.9927** | 0.005060 | 0.000381 | **13.3×** |
| `x=0.25, y=6` | −0.18446 | −0.9908 | 0.029239 | 0.003735 | 7.8× |
| `x=1, y=6` | −0.01393 | −0.2812 | 0.026486 | 0.015604 | 1.7× |
| `x=1, y=3` | −0.02633 | −0.3305 | 0.028778 | 0.008631 | 3.3× |
| `x=0, y=1` | −0.04019 | −0.3675 | 0.009191 | 0.002886 | 3.2× |

`n_d` and `C_eff` are reported with `hypot(err_up, err_dn)`, which assumes the two spin occupations
are uncorrelated — while the same module tracks `cov(n_up, n_dn)` explicitly. At the
particle–hole-symmetric point the spins are anti-correlated at `−0.993`, and the two routes differ by
13×. The stored route is the *larger* in all five points, so it is conservative and no error bar
anywhere is too small because of this. Both values reproduce bitwise (A1); only the error route
differs. Recorded, not repaired — `observables.py` is frozen.

## 9. Summary for the decision gate

* The reconstruction is complete for the five points: 40 rows, every field of every stored
  `estimate` recomputed plus the four that were dropped, and the derived observables' covariance
  recovered from the raw series.
* Differences between stored and recomputed statistics are fully attributed: three rows where
  `error < binning_error` (jackknife is a third estimator, `observables.py:233`), a blocking ladder
  that stops at 256 while still rising (up to 39 %), and a `hypot` error route for `n_d` / `C_eff`
  that ignores a −0.99 correlation (up to 13×, conservative).
* Of the four candidate causes, three are present and one is absent: estimator disagreement (28
  rows), poor mixing and insufficient `N_eff` (the same rows at `x=1`, measured not inferred), and
  **no missing provenance**.
* Nothing here reinterprets a physical quantity, and no crossover or transition is claimed: every
  statement above is about a statistical property of the sample.
