# P7-A1R — smoke-gate audit (authorization section 3)

**Scope.** Investigate G7d and G7e at the registered point `X = 0`, `Y = 1/6`, `beta = 10`,
`D = 10`, `U = 6`, `Gamma = 1`, `eps_d = 0`. Separate the six things section 3 names. Define
revised criteria before any new sampling. Preserve the original failures.

**No new sampling was performed for this section.** Every number below is either a re-analysis of
the 32 000 retained P7-A1 measurements (`results/p7a1_smoke_chains.npz`) or a deterministic
evaluation of the moves' own code. Instrument: `tools/p7a1r_sector_audit.py`; record:
`results/p7a1r_sector_audit.json`; frozen criteria: `config/p7a1r_smoke.json`.

---

## 1. The original failures, preserved verbatim

From `results/p7a1_smoke.json` (`gates`), unedited:

```json
"G7d_both_k0_sectors_visited": {
  "value": {"up": false, "dn": false},
  "pass": false,
  "criterion": "the empty and full sectors are both reached, per spin -- the P6-E2-F bottleneck (0 of 4032 proposals from full) is the failure this detects"
},
"G7e_sector_transitions_observed": {
  "value": {"up": {"empty->partial": 19, "partial->empty": 19, "full->partial": 0, "partial->full": 0},
            "dn": {"empty->partial": 46, "partial->empty": 46, "full->partial": 0, "partial->full": 0}},
  "pass": false,
  "criterion": "both k = 0 sectors are reachable from and return to the partial sector"
}
```

Both failures are **entirely on the `full` side**. `G7d`'s `both_k0_sectors_visited` is `empty AND
full`, and the empty sector *was* visited (27 times for `up`, 59 for `dn`); the flag is false
because `full` was visited zero times. `G7e`'s four clauses split cleanly: the two empty-side
clauses are satisfied (19/19 for `up`, 46/46 for `dn`) and the two full-side clauses are zero.

---

## 2. Separation 1 — structural accessibility

Measured by enumerating every move's `transitions()` from four representative source sectors on a
64-site lattice (M4's exact enumeration requires a lattice; the *destination sector* is a property
of the move, not of the grid). The lattice makes the M1/M4 proposal count
`n_tau (n_tau - 1) = 4032`, the same 4032 P7-A1's criterion cites.

| move | from `empty` | from `k=1` | from `k=2` | from `full` |
|---|---|---|---|---|
| M1 `insert_remove` | 4032 → `partial` | → `empty`, `partial` | → `k=1`, `k=3` | **0 valid → []** |
| M2 `shift` | self-loops | → `k=1` | → `k=2` | self-loops |
| M3 `complement` (per spin) | → **`full`** | → `partial` | → `partial` | → `empty` |
| M3b `pair_complement` | → `full+full` | → `partial+partial` | → `partial+partial` | → `empty+empty` |
| M4 `split_merge` | **0 valid → []** | → `k=2`, → **`full`** | → `k=3`, `k=1` | → `k=2` |

The `full` sector is entered by exactly two moves, and both acceptances were computed rather than
asserted (they are weight ratios, not reachability):

* **M3, per-spin complement, from a joint-empty configuration.** `A = 1.0` **exactly**, in both
  directions. At `eps_d = 0` the k=0 weight is `1` for empty and full alike, so the single-spin
  complement connects `(empty, empty) <-> (full, empty)` with no cost at all. This is the free
  route.
* **M3b, pair complement, from joint-empty.** `A = e^{-beta U} = 8.7565e-27` — measured equal to
  `exp(-60)` to the last digit. The pair move is the one that pays the interaction.
* **M4, merge from `k = 1`.** Destination confirmed `full` (the complement of a one-segment sector
  has one gap; removing it empties the complement, whose complement is the full circle). Measured
  acceptance on the enumeration lattice, with its decomposition:

  | segment length | `log\|det\|` of source | weight ratio | proposal ratio |  `A` |
  |---|---|---|---|---|
  | 0.3125 | −0.454 | +0.454 | −5.526 | 3.53e-05 |
  | 1.2500 | −1.128 | +1.128 | −5.526 | 2.79e-04 |
  | 2.5000 | −1.771 | +1.771 | −5.526 | 1.40e-03 |
  | 5.0000 | −2.303 | +2.303 | −5.526 | 1.47e-02 |
  | 6.2500 | −2.223 | +2.223 | −5.526 | 3.68e-02 |

  `A = min(1, |det M^{(1)}| exp(-U l_other) exp(-eps_d (beta - l)) * q_rev/q_fwd)`, dominated by the
  reverse proposal density: the reverse move must re-insert a gap of length `beta - l ~ 3.8`, six
  `tau_prop` out in the truncated-exponential length proposal. **The value is not transferable to
  the production grid**: the enumeration lattice carries `1/n_tau = 1/64` in `log_position_density`
  where the production continuous grid carries `1/beta = 1/10`, so each production acceptance is
  `e^{log(beta/n_tau)} = 6.4x` larger than the table's. The *destination* is grid-independent.

Three structural facts that explain the failure:

* **`M1` cannot touch a `k = 0` sector.** From `full` it returns 0 valid proposals: insertion
  returns `[]` for a spanning sector (`src/updates.py:307`), and the removal branch is void at
  `k = 0`. This is the origin of P6-E2-F's "0 of 4032 proposals from full", which P7-A1's G7d
  criterion cites — the same number, the same mechanism. It is a *proposal* bottleneck, and it is
  not what suppresses the sector here.
* **`M4` cannot leave `empty`** for the same reason in the conjugate sector: 0 valid proposals.
* **`M4` can leave `full`** (4032 split proposals), so the sector is not absorbing.

Finally: **the determinant is identical for the two `k = 0` sectors** — `WeightModel.determinant`
returns `(0.0, 1.0)` for both (`src/local_weight.py:117`), which is the fact the whole of §3 below
rests on. And **the complement map preserves the determinant**: for the `k = 1` sector,
`|det(l)| = |det(beta - l)|` to `2.2e-16` across a nine-point ladder. That is the measured form of
P7-A0's Q3 finding that M4 is the complement-conjugate of M1 (`|det DK| = 1`).

**Conclusion.** The full sector is structurally accessible, by a move whose acceptance is exactly
1 from a state the chain would visit if it ever reached it. G7d's *premise* — that accessibility is
what needs demonstrating — is sound; its *instrument* — requiring that the sector be observed — is
what failed.

---

## 3. Separation 2 — equilibrium sector probability

This is the decisive separation, and it is exact rather than estimated.

Because `det M = 1` for every `k = 0` sector, the four constant occupations have weights

```
w(empty,empty) = w(full,empty) = w(empty,full) = 1        (eps_d = 0)
w(full,full)   = exp(-beta(2 eps_d + U)) = exp(-60) = 8.75651076269652e-27
```

measured through `WeightModel.log_rho`, not through the formula. So the **joint** `(full, empty)`
state is exactly as probable as the **joint** `(empty, empty)` state: both are single
configurations of weight 1.

But the *marginal* probability that one spin is full, summed over the other spin's continuum of
configurations, is a different and much smaller object, and it is given exactly by an identity:
the up-empty marginal is `sum_dn w(empty_up, dn)`, the free single-spin measure, so

```
pi(up full) / pi(up empty) = < exp(-U l_dn) >   over the dn sector of the empty-up ensemble
```

which also means the 27 retained measurements with `l_up = 0` are *exact samples* from the ensemble
the average needs. Measured:

| direction | samples | `<exp(-U l_other)>` | expected full visits in 32 000 |
|---|---|---|---|
| `up` full vs empty | 27 | 1.219e-08 | 3.29e-07 |
| `dn` full vs empty | 59 | 5.895e-06 | 3.48e-04 |

The spread between the two directions is `1.06e+03`: they estimate one number by spin symmetry and
disagree by three orders of magnitude, because the estimator is dominated by whichever retained
sample happens to have the smallest `l_other`. What survives that spread is the order of magnitude:
**the expectation is `1e-4` or below, and certainly not of order one.**

Its physical content is transparent: at `eps_d = 0` the free other spin is half-filled, typically
`l_other ~ beta/2 = 5`, so `exp(-U l_other) ~ e^{-30}` before the small-`l` tail is included. The
full sector is suppressed by the model's own Boltzmann weight — the `n = 1` occupation costs
`e^{-U l_other}` — and at this point that cost is enormous. **The absence of the full sector is
physics, not a mixing defect.**

What the observation alone establishes is much weaker, and worth stating so the logic is not
overstated: zero observed in 32 000 bounds the expectation only below `3.0` (the rule of three).
The data alone do not make the criterion unattainable. The exact identity does.

---

## 4. Separation 3 — where P7-A1's expected count came from

P7-A1's documents (`docs/P7_A1_smoke_test.md:198,201,224,426`; `docs/P7_A1_decision_report.md:72,
73,117,333,392`) record `<exp(-U l_other)> = 1.63e-2` and an expected full-sector count of
`~0.36`:

> `27 x ~0.3 x 1.6e-2 + 59 x ~0.3 x 1.3e-2  ~  0.36`

Both factors were measured here.

* **`1.63e-2` is the state-averaged value, not the conditional one.** The unconditional averages
  over all retained measurements are `0.0133400` for `exp(-U l_up)` and **`0.0162893`** for
  `exp(-U l_dn)`. The recorded `1.63e-2` is the second of these to two significant figures: it is
  the average over *every* measurement, including the 99.9 % in which the spin being complemented
  is `partial` and the move cannot start from it at all.
* **The acceptance is governed by the conditional average**, `1.219e-08` (`up`) and `5.895e-06`
  (`dn`). The ratio conditional/unconditional is `9.1e-07` and `3.6e-04` respectively.

This is the first divergent intermediate quantity, and AGENTS.md's rule for it applies directly:
the divergence is in the *ensemble*, not in the arithmetic. The `~0.3` per-proposal factor and the
`27`/`59` visit counts are both defensible; the average they are multiplied by is taken over the
wrong distribution. **P7-A1's `0.36` overstates the expectation by `1.3e+06` in the `up` direction
and `2.8e+03` in the `dn` direction.**

P7-A1's *conclusion* — "the criterion, not the solver, is at fault" — survives this correction
intact, and is in fact strengthened by it. Its *justification* does not.

---

## 5. Separations 4 and 5 — observed transitions, and spin symmetry

**Observed transitions.** Recomputed from the retained lengths alone (the label is a function of
`l` only, since `k >= 1` forces `0 < l < beta`), and the recomputation reproduces the recorded
counts exactly: `up` 27 empty / 31 973 partial, `dn` 59 / 31 941, with
`empty<->partial` = 19/19 and 46/46.

One convention was found while doing it, and it is not an error: the recorded table sums to
`n_measurements - n_chains = 31 996` rather than `31 999`, because it was accumulated *within* each
chain and summed, dropping the 3 chain-boundary transitions. Comparing against the other convention
shows a three-count disagreement in `partial->partial` that looks like a defect and is not one.
Both conventions are recomputed and reported in the record.

The classification is also threshold-insensitive, which the recomputation depends on: the smallest
non-zero `l_up` is `1.45e-05` and the largest is `9.998051`, i.e. `1.9e-03` short of `beta`; for
`dn`, `5.33e-03` and `9.594368` (`0.41` short). No retained measurement sits near either threshold.

**Spin symmetry of the sector counts.** The `k = 0` visit counts split by chain:

| chain | `empty` up | `empty` dn | dn − up |
|---|---|---|---|
| 0 | 9 | 21 | +12 |
| 1 | 3 | 10 | +7 |
| 2 | 4 | 11 | +7 |
| 3 | 11 | 17 | +6 |

`dn` exceeds `up` in 4 of 4 chains, in the same direction as the recorded `+3.33 sigma` occupation
offset (`<n_up> - <n_dn> = +0.012845 +- 0.003861`, i.e. `up` more occupied, `dn` more often empty).
The combination that respects the independence structure is Fisher's over the four chains' own
exact binomial p-values: `chi2 = 12.06` on 8 d.o.f., `p = 0.0256`. The pooled p-value over all
32 000 measurements is `7.3e-04`, and it **overstates** the evidence, because it treats
autocorrelated measurements as independent draws — the chain is the independent unit and there are
four of them. The naked sign test over four chains is `p = 0.125`.

So: the sector counts corroborate the offset's *direction* in every chain, and constitute
independent-orientation evidence, but they are not on their own significant at the 5 % level once
the correlation structure is respected. Section 4 is where the offset gets its covariance-aware
treatment; this section only records what the sector data say.

---

## 6. Separation 6 — statistical power

With `lambda` the expected count, a "was it observed" criterion has power `P(N >= 1) = 1 - e^{-lambda}`:

| expectation | `lambda` | power | exposure for 95 % power |
|---|---|---|---|
| P7-A1's claimed `0.36` | 0.36 | 0.302 | 1.0x this run |
| the state-averaged route it used | 0.30 | 0.259 | 1.2x |
| exact identity, the better direction | 3.29e-07 | 3.29e-07 | 1.1e+07x |
| exact identity, the worse direction | 3.48e-04 | 3.48e-04 | 8.6e+03x |
| **100x the worse direction** | 3.48e-02 | 0.034 | **86x** |
| 1000x the worse direction | 0.348 | 0.294 | 8.6x |

The 100x row is the load-bearing one. Even read as *one hundred times* larger than the worse of the
two estimates, the criterion would still have required **86 times this run's exposure** to reach
95 % power. The conclusion does not depend on which of two noisy estimates came out smaller, nor on
trusting the identity's estimate to better than two orders of magnitude.

P7-A1's documents estimated the power of their own criterion at `~0.30`. It was `3.3e-07`. The
error is the `1.3e+06` of §4, carried into the power calculation.

---

## 7. What G7d and G7e detected, and what they did not

* **Not a sampler defect.** The sector is structurally reachable (`A = 1` from joint-empty, up to
  `3.7e-02` from `k = 1`), it is not absorbing (`M4` splits out of it with 4032 valid proposals),
  its equilibrium weight explains its absence quantitatively, and the sector whose expected count
  *is* adequate — `empty`, 27 and 59 visits — behaves correctly, is entered and left, and its
  transition counts reproduce exactly.
* **An instrument defect, in two parts.** (i) The criterion required observing an event whose
  expected count — the audit record's `expected_full_count`, `3.291311e-07` for `up` and
  `3.478001e-04` for `dn` — is `<= 3.5e-04`. (ii) The justification for believing the expectation
  was `0.36` came from an average over the wrong ensemble, by `1.3e+06`.
* **A real limit, which the revised criteria must not paper over.** Nothing in this audit tests the
  full sector's *dynamics*. The 4032-proposal bottleneck P6-E2-F found, the `M4` repair it
  motivated, and the residence-time question P6-K demoted `S5'` to a diagnostic for, are all about
  a point where the full sector carries appreciable weight. At `X = 0`, `U = 6`, `beta = 10` it does
  not, and no amount of chains will make it. That coverage must be carried by a point selected for
  it — which the accepted record already does (P6-E2-F, P6-J's `S5'` at `m = 32` chains/arm).

---

## 8. Revised criteria (frozen before section 6's run)

Written to `config/p7a1r_smoke.json`. The governing rule: **every clause that requires an
observation carries a rigorous upper bound on its own expected count**,
`lambda_upper = N_meas * pi_exact(destination)`. The bound is rigorous rather than estimated — an
entry into a sector is necessarily followed by at least one measurement inside it, so entries can
never exceed visits. Clauses whose bound falls below `min_expected_count = 1` are replaced by a
deterministic check, and the replacement is stated rather than implied.

| gate | kind | criterion |
|---|---|---|
| `G7d1_structural_accessibility` | deterministic, no sampling | the enumerated move table must show at least one move into `full` with acceptance > 0 from a visited source, both `k = 0` sectors must use the same determinant branch, and the complement must preserve `\|det\|` |
| `G7d2_k0_count_consistency` | statistical | for each spin, `P(N >= n_obs \| lambda = N_meas * pi_exact)` must be `>= 0.05` for both `k = 0` sectors; deficit and excess both fail, absence does not. **Power must be reported with it.** `requires_observation = false` at this point |
| `G7e1_transitions_with_support` | statistical | every transition whose expected count exceeds 1 must be observed: `empty->partial >= 1`, `partial->empty >= 1` |
| `G7e2_transitions_without_support` | structural | `partial->full`, `full->partial`, and every `empty<->full` pair are **not** required to be observed; their destinations' reachability is carried by `G7d1`, and the observed counts are reported with exact predictions and no pass/fail |
| `G7f_spin_symmetry_paired` | statistical, **owned by §4** | `\|<n_up> - <n_dn>\| < 4 sigma_paired` with `sigma_paired` from the per-measurement difference `d_i` (covariance inside the error), plus across-chain consistency |

**One row of that table is a draft, and it is named rather than quietly corrected.** The row above
records what §3 handed to §4: `sigma_paired` with the route unspecified. §4 then *measured* the routes
and froze the **blocking-plateau** form, added the `tau_int` clause and the `chi2 p > 0.05`
across-chain clause, and fixed the numbers — see
`results/p7a1r_spin_offset.json::criterion_for_section_6`. The governing text is therefore §4's, not
this table's, which is what "owned by §4" meant when this row was written; the freezing record for
`G7f` is §4's and the freeze gate at launch checks the live criterion against *that*, reporting this
table's version alongside it as the superseded draft
(`results/p7a1r_smoke.json::freeze_gates[0].criteria_superseded_by_section_4`). The paragraph is
here so that a reader of §3 alone is not left with the impression that an unspecified `sigma_paired`
is what the smoke run was gated on.
| `G7a`, `G7b`, `G7c`, `G7g`, `G7h`, `G7i` | unchanged | carried forward verbatim |

`G7d1` passes now, on the preserved record's own configuration. `G7d2` is retained as a consistency
check with its power stated, and is explicitly not required to observe the full sector.

---

## 9. Known limitations

1. **The estimator of `pi(full)/pi(empty)` has a `1e+03` spread** at 27–59 empty samples. Only its
   order of magnitude is established. A tighter value would need many more measurements — which
   the power analysis shows would be a poor use of them, since the criterion is already excluded by
   three orders of magnitude even at the unfavourable end.
2. **The M4 acceptances are lattice-grid values.** They establish reachability and order of
   magnitude; the production acceptance differs by a known factor of `6.4` from the table.
3. **The empty sector's equilibrium probability is not known in closed form**, so only the *ratio*
   of the two `k = 0` sectors could be checked exactly. The empty sector's own visit count has no
   independent prediction to be tested against here.
4. **The spin-count corroboration of §5 is not independent evidence of a sampler defect** — it is
   the same chains that produced the offset. It is reported because it is a second, count-based
   signature of the same asymmetry, in a different observable, and section 4 must address both.
5. **Nothing here re-opens the determinant's correctness.** The `k = 1` determinant values in §2
   are used as measured; their validation is carried by the P3–P6 direct-recomputation suite,
   the F8-B measure discriminator, and Tests D1/D2, which this audit does not re-run.
