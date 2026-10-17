# P6-C / E2-F — predeclared design and acceptance criteria

**Written before any E2-F sampling of arm D.** This document fixes the comparison between the
accepted arm C protocol and the alternative proposal (arm D) *before* arm D exists. Nothing here may
be changed after inspecting arm D's results; if a criterion turns out to be wrong, the result is
reported under the criterion as written and the defect is recorded as an erratum — never by editing
this file.

Authorization: **E2-F only.** E3, P6-D, P7 and any further parameter point are **not** authorized.
The parameter point is `(x, y) = (1, 6)` and it is the only one used.

One disclosure, stated up front because it affects how this document should be read: the **exact**
(enumeration-based) verification of the M4 kernel — normalisation, conjugation, the D1 and D2
detailed-balance matrices, reachability and sign — was run **before** this document and passed
(`docs/P6_E2F_verification.md`, `results/p6_e2f_verify.json`). That was engineering verification of a
kernel against a frozen harness, not a statistical comparison of two arms, and no arm-D trajectory
existed at the time. It is restated below as precondition P1 because it *is* a precondition, with
its timestamps recorded rather than claimed.

---

## 1. Question

Task 1 established, by measurement rather than by inference, that the arm C sampler's remaining
bottleneck is not a low acceptance rate in general but one specific structural fact: from the
**fully occupied** sector of a spin (`k = 0`, `n_σ = 1`) neither `insert_remove` nor `shift` can
propose anything at all, and the single-spin complement can leave it only with probability
`A = exp(-6(β − l_other))`, i.e. `e^{-32}` on average at this point. The chain enters `full` for
free and leaves it essentially only when both spins are full simultaneously.

The question E2-F answers is whether adding **one move that gives `full` an `O(1)` exit** improves
mixing, whether any improvement is statistically supported, and whether the physical distribution is
preserved.

## 2. Arms

| arm | what it is | new simulation? |
|---|---|---|
| **C** | the accepted E2 arm: `Sampler.sweep` with **three** `insert_remove` attempts per spin per sweep, then `shift`, then the complement variant | reused from `results/p6_e2_armC_x1_y6.{npz,json}`, **plus** one re-run in the Task 3 process as a reproducibility check |
| **D** | identical to arm C, with one `split_merge` (M4) attempt per spin per sweep appended at the end of the sweep | yes |

Both arms: `n_therm = 3000`, `n_meas = 16000` per chain, `measure_every = 1`, seeds `(101, 102)`,
`p_complement = 1.0`, amplitude `2.0`, same model, grid, length proposal and Hamiltonian.

### 2.1 The exact arm-D delta — one move appended, nothing reordered

M4 is placed **last** in `sweep()`, after M1×3, M2 and M3. Everything preceding it is therefore
byte-identical to arm C's sweep, and M4's only effect is the configuration it hands to the next
sweep. M4 gets **its own** RNG substreams (`m4_up`, `m4_dn`), drawn as the next children of the same
root `SeedSequence` that `Sampler.__init__` spawned `_STREAMS` from; `SeedSequence.spawn` is pure,
so the existing streams are reproduced byte for byte and no M1/M2/M3 draw is perturbed. For a given
seed, arm D's M1, M2 and M3 draws are the *same sequence* as arm C's — the comparison isolates the
added move rather than confounding it with a reshuffled stream.

`M1_REPEATS = 3` is carried over **deliberately**. The authorization asks for the accepted arm C
protocol to be compared against one alternative strategy, so the alternative must differ in the move
set and nothing else. Had M4 been added to production's single M1 instead, any measured difference
would be confounded with the change E2 already made. Arm D is consequently *not* on its own a
production candidate — it costs 4 M1-equivalents per spin per sweep — and that cost is charged
against it explicitly in §3.1 and §6.

### 2.2 Why M4 preserves the target — asserted here, verified elsewhere

`SpinConfig.complement()` is an involution that exchanges segments and gaps and preserves `k`, so
inserting a segment strictly inside a **gap** of `K(C)` is the same operation as inserting a **gap**
strictly inside a **segment** of `C`. M4 is therefore exactly `InsertRemoveMove` conjugated by `K`:

```
split(C; s, l) = K( K(C).with_inserted(s, l) )        k -> k + 1
merge(C; j)    = K( K(C).with_removed(j) )            k -> k - 1
```

Because `K` is a bijection on configuration space and the two branches carry the same
`BRANCH = 1/2` mass as M1's, the acceptance ratio is M1's ratio at the complemented configuration,
which is the accepted D2 result. `K(full) = empty` and `empty` *does* have an insertion site, which
is the whole point: `full` gains an `O(1)` exit. `empty` becomes entirely void under M4, which is
harmless because M1 already drains it.

This argument is *not* taken on trust. It is checked exactly and independently in
`tools/p6_e2f_verify.py`, whose results are precondition P1 below.

## 3. Metrics, fixed now

All τ and error statistics use the frozen estimators, unchanged from E2: Sokal window
`SOKAL_C = 6.0`, `err_tau = sqrt(2 τ var / N)`, `binning_error` on the default ladder,
jackknife `error` from `observables._weighted`, `N_eff = N / (2 τ_int)`, `tau_int_error` from
Wolff's estimator. No new estimator is introduced, so no estimator disagreement can be mistaken for
an arm difference.

1. **Primary — efficiency (decision-gate item 2 and 3)**: `η = N_eff / t_sampler` for the same three
   highlighted observables E2 used (`order_up`, `order_dn`, `chi_loc`), and
   `r = η_D / η_C`, quoted as `r ± 2σ_r`. `N_eff = N/(2τ_int)` and `N` is identical for both arms
   by construction, so `r = (τ_C t_C) / (τ_D t_D)` and
   `σ_r/r = sqrt((σ_τ,D/τ_D)² + (σ_τ,C/τ_C)²)`, with the wall times taken as exact — the same
   convention as `docs/P6_E2_criteria.md` §3.2, kept so that E2 and E2-F ratios are comparable.
2. **Timing robustness — declared, not discovered.** Wall-clock on this machine is not reproducible
   to better than ≈ 10 %: the instrumentation run measured A at 58.9 s (first in its process) and
   38.4 s (second), and C at 60.9 s (first) and 65.4 s (second) — C's two measurements straddle each
   other while A's differ by 34 %. Two runs cannot separate a warm-up effect from run-to-run noise.
   Therefore `r` is computed **twice**: (i) with both arms' times taken from their *second* pass in
   their respective processes, and (ii) with arm C's *first*-pass time, which is the choice least
   favourable to arm D. Both are reported. A conclusion that holds under only one of the two is
   reported as timing-dependent, and is not used to classify.
3. **Arm D's own cost, exact**: `total_attempts` and `cpu_seconds` are recorded alongside wall time.
   CPU time is threading-independent and is reported as a cross-check on any wall-time claim.
4. **Secondary, confirmatory — the mechanism (Task 1's prediction, made falsifiable).** The Task 1
   analysis predicts a specific, checkable effect rather than a general speed-up. Define, per spin
   and chain:
   * `N_exit` = number of measurements where the spin was `full` (`k_σ = 0`, `l_σ = β`) and is not
     `full` at the next measurement;
   * `N_enter` = the reverse;
   * the **residence time** = mean run length of consecutive `full` measurements.
   The prediction is directional: `N_exit` must be **larger** in arm D than in arm C, and the mean
   `full` residence time must be **smaller**, each beyond its Poisson error at 2σ (these are counts
   of a rare event, so the Poisson error is the appropriate one and is not the same as the τ error
   used in §3.1). If both hold the mechanism is **confirmed**; if either fails the mechanism is
   **not confirmed** and that is reported as such, whatever the τ_int ratio says. This axis is
   independent of §3.1 and is the reason a null result on `r` is still informative.
5. **Required diagnostics for every arm** (authorization Task 3, reported with uncertainties, not
   classified): independent-chain agreement; spin symmetry; ED-oracle pulls; sector-crossing rate
   and residence times; integrated autocorrelation times with their uncertainties; `N_eff` per
   wall-clock second; binning stability `σ_b` for `b ∈ {1,2,…,512}`; expansion-order histograms;
   per-move acceptance with void counts kept separate; `⟨sign⟩`.
6. **Independent-chain agreement**, defined precisely because it is easy to state vaguely: for each
   observable the two chains give `x₁ ± σ₁` and `x₂ ± σ₂` with different seeds, hence independent.
   Report `z = (x₁ − x₂)/hypot(σ₁, σ₂)`. Threshold `|z| ≤ 3`. With 7 estimated observables, ≤ 1
   exceedance is tolerated per arm (≈ 0.3 are expected by chance at 3σ); ≥ 2 is reported as a
   convergence warning for that arm.
7. **Spin symmetry**, defined precisely: the model at `(1, 6)` has no field and no spin-dependent
   parameter, so `E[n_up] = E[n_dn]` **exactly** — the two are two estimates of the same number.
   Report `z = (n_up − n_dn)/hypot(σ_up, σ_dn)` per arm and per chain; threshold `|z| ≤ 3`. This is
   an exact symmetry, not a heuristic: it is a genuine test of whether an arm samples the symmetric
   distribution. (Note the point is *not* particle–hole symmetric — that is `x = 0.5` — so
   `n_σ ≠ 0.5` is expected and is not tested.)

## 4. Preconditions (must pass, else BLOCKED)

* **P1 — exact kernel verification.** `tools/p6_e2f_verify.py` must pass in full: normalisation
  `Σ exp(log q_forward) + invalid_mass = 1` on the `h = 1` lattice; the conjugation identity
  `M4(C) == K(M1(K(C)))` on every configuration; the D1 sample-space/reversibility/consistency
  triple; the D2 single-spin *and* joint transition matrices with column stochasticity,
  stationarity `πP = π` and detailed balance; no state frozen under `M1 ∪ M4`; `⟨sign⟩ = 1` with zero
  negative configurations; and the exhaustive-scan accounting at the production lattice
  (`β = 10`, `n_tau = 64`). Status: **run before this document, all sections PASS**
  (`results/p6_e2f_verify.json`, `docs/P6_E2F_verification.md`).
* **P2 — the arm C reference is the accepted E2 result.** Two independent checks, neither of which
  costs sampler time: (a) `results/p6_e2_armC_x1_y6.npz` hashes to the `npz_sha256` E2 recorded in
  its manifest; (b) `python tools/p6_baseline_check.py` passes, i.e. the 133-file P5 baseline and
  `src/` are unmodified. Additionally the Task 3 process **re-runs arm C** and its seven channels
  for both chains must be **bitwise identical** to the stored arrays. A bitwise mismatch means the
  reference comparison is against a different chain, and the outcome is BLOCKED regardless of every
  other number.
* **P3 — solver invariants in arm D.** `⟨sign⟩ = 1.0` exactly, `n_negative_sign = 0`, no
  configuration invariant violation.
* **P4 — M4 is not vacuous.** The experiment is only meaningful if M4 actually fires. Required:
  M4's valid-proposal rate is non-zero and its accepted count is non-zero on both chains. If M4 were
  effectively never proposed (for instance if the chain sat in `empty`, where M4 is 100 % void) the
  run is declared **VACUOUS** and *no* efficiency claim — neither improvement nor no-improvement —
  is made from it. This precondition exists because a move that does nothing would otherwise be
  reported as "no improvement", which would be a false statement about the move.
* **P5 — physical distribution preserved (decision-gate item 4).** For all eight estimated
  observables, `|value_D − value_C|` must lie within **3σ** of `hypot(err_D, err_C)`. Failure on any
  of `n_up`, `n_dn`, `D_occ`, `M_loc^2`, `chi_loc` → **BLOCKED**, reported with the first divergent
  observable. The kernel argument in §2.2 proves the target cannot change under a correct
  implementation, so a resolved physical shift means an implementation error or a chain that is not
  converged — either way no efficiency claim follows.

## 5. Classification rule (fixed before the run)

Evaluated on the three highlighted observables using the 2σ interval on `r` from §3.1, with
P1–P5 as preconditions. **These thresholds are E2's, reused verbatim** — reusing them is what makes
the E2-F comparison commensurable with the accepted E2 classification, and the authorization's
prohibition is on *silently changing* acceptance criteria, so any departure would have to be argued
here in advance. None is.

| outcome | condition |
|---|---|
| **BLOCKED** | any of P1–P5 fails, or `r` cannot be formed (e.g. `tau_int_error` unavailable), or the timing-dependent conclusion of §3.2 does not survive both timing choices |
| **VACUOUS** | P4 fails: M4 never fires. No efficiency claim; the mechanism axis is reported and the outcome is "inconclusive by design fault", not "no improvement" |
| **IMPROVED** | P1–P5 pass AND for **at least 2 of the 3** highlighted observables the lower end of the 2σ interval on `r` exceeds 1.0 AND no highlighted observable has the upper end of its 2σ interval below 1.0 |
| **NO IMPROVEMENT** | P1–P5 pass AND not IMPROVED AND for at least 2 of the 3 highlighted observables the upper end of the 2σ interval on `r` is below 2.0 — i.e. the experiment had the resolution to rule out a doubling and no gain of that size is present. Always reported with the bound achieved |
| **INCONCLUSIVE** | everything else — in particular when the 2σ intervals are too wide to exclude either a real gain or no gain |

Reported and **not** classifiable: the mechanism axis (§3.4), the arm-C-versus-ED and
arm-D-versus-ED pulls, the diagnostics list (§3.5), and wall-clock robustness (§3.2). The mechanism
axis is the one that can *contradict* an efficiency claim, and when it does, both are reported.

## 6. Cost envelope and the sampling budget

The authorization caps new sampling at **15 minutes of sampler wall-clock time**. Accounting, with
each item measured rather than modelled:

| item | sampler wall | note |
|---|---|---|
| instrumentation run 1 (accounts both protocols, both orders) | ≈ 283 s | includes the bitwise verification pass |
| instrumentation run 2 (corrected complement table, single pass) | ≈ 183 s | same verification, one protocol pass |
| `p6_e2f_verify.py`, two runs (P3 lattice, 6 sites — tiny) | ≈ 60 s | the D2 joint enumeration is CPU, not sampler |
| arm C re-run (P2 reproducibility check) | ≈ 61 s | also supplies a within-process C timing |
| arm D | ≈ 75 s | 2 chains, `n_therm = 3000`, `n_meas = 16000` |
| **total** | **≈ 662 s ≈ 11.0 min** | margin ≈ 4 min |

No run touches a second parameter point, and no sweep count is raised beyond `n_meas = 16000`
(the E1/E2 production value). Arm B is not re-run.

## 7. What E2-F deliberately does not do

* It does not run a 2-D scan and does not claim a crossover, a phase boundary, or a production-ready
  verdict beyond the specific question of whether this one move helps at this one point.
* It does not touch the 133-file P5 baseline, E1's or E2's raw data, `docs/AUTONOMOUS_PROGRESS.md`,
  or `src/`.
* It does not change the Hamiltonian, the bath, the measurement definitions, `p_complement`, the M3
  choice distribution, the shift amplitude, or the length proposal.
* It does not run an uncontrolled sweep increase, and it does not silently change any statistical
  acceptance criterion.
* It does not treat agreement with the ED oracle as proof of convergence. The oracle is a
  **diagnostic** (§3.5), and the authorization's warning is taken literally: the O(h) lattice gap is
  a few percent, so the oracle discriminates differences far larger than that and cannot resolve
  smaller ones, nor can it certify that either chain has converged.
* It does not repair the known frozen issues it inherits (the E2-documented `n_d`/`C_eff` error
  route; the E1 blocking-ladder cap). They are reported where they touch an E2-F number.
