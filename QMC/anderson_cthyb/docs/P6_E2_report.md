# P6-C / E2 — Targeted Monte Carlo mixing experiment: report

Point: `(x, y) = (1, 6)` — the original P5 scan coordinates, **not** verified as final physical
coordinates. `U = 6`, `eps_d = -6`, `beta = 10`, `n_tau = 64` (`h = 0.15625`), `Gamma = 1`, `D = 10`,
`n_bath = 4`, `seeds = (101, 102)`.

Criteria: `docs/P6_E2_criteria.md`, written before any E2 run and **not modified**. Where a criterion
turned out to be wrong it is reported below as written and the defect is recorded in §8 (Errata),
which is the handling that document prescribes.

**Headline.** Arm C — tripling the `insert_remove` proposal multiplicity — cut `tau_int` by 3.5×
(`order_dn`) and 4.2× (`chi_loc`) and, decisively, moved **every** observable onto the exact
diagonalisation answer (≤0.72σ on all five), while the production baseline sits 3.8–5.6σ away on all
five and violates an *exact* spin symmetry by −5.65σ. Doubling the measurements (arm B) did **not**
fix the baseline. The predeclared classification is therefore **BLOCKED** by V1/V2/V3 as written;
the substantive finding is that `insert_remove` multiplicity is a real bottleneck and that the
production baseline is **biased, not merely noisy**, at this point.

---

## 1. What was run, and what was not

| | |
|---|---|
| Sampling runs performed | **two**, both at `(1, 6)`: arm B (`n_meas = 32000`/chain) and arm C (3× `insert_remove` per spin per sweep, `n_meas = 16000`/chain) |
| Arm A | E1's `results/p6_e1_x1_y6.{npz,json}` reused verbatim; **no new simulation** |
| Parameter points | **one**. No other point touched, no scan run |
| `src/` | **unmodified**. Arm C is a `Sampler` subclass overriding `sweep()` only, in `tools/p6_e2_run.py` |
| Hamiltonian, measurement definitions | unmodified |
| Extra diagnostic added mid-analysis | an exact-diagonalisation oracle at the *same* point (`tools/p6_e2_ed_oracle.py`) — **no sampling**, justified in §6 |

E3, P6-D, P7 and any further production scan were **not** executed.

## 2. Provenance and cost

| arm | sampler class | `n_meas`/chain | wall (s) | CPU (s) | CPU/wall | artifacts |
|---|---|---|---|---|---|---|
| A | `Sampler` | 16000 | 87.37 | — (not recorded by E1) | — | `results/p6_e1_x1_y6.{npz,json}` (json sha256 `26fe9b0dc7ea888f…`) |
| B | `Sampler` | 32000 | 235.57 | 215.61 | 0.915 | `results/p6_e2_armB_x1_y6.{npz,json}` (npz `6251d5d1c573d586…`, json `9735c866bb6328ad…`) |
| C | `ArmC` (3× M1) | 16000 | 190.38 | 177.94 | 0.935 | `results/p6_e2_armC_x1_y6.{npz,json}` (npz `b3e908dc17bd0191…`, json `1c0e8abfa155b305…`) |

`cpu/wall ≈ 0.92–0.94` for both new arms: effectively single-threaded, as intended. Arms ran
**sequentially** (not in parallel) deliberately: concurrent MKL-backed numpy would contend for the
20 cores and corrupt the `eta = N_eff / t` comparison this experiment exists to make.

Total new sampler wall: **≈ 426 s (7.1 min)**, inside the `≈ 12 min` envelope of criteria §6. ED
oracle: seconds. Analysis: seconds.

**Wall-time instability — a measurement caveat that matters.** Arm B took 2.70× arm A's wall time
while doing only 1.842× the sweeps (`(3000+31999)/(3000+15999)`), i.e. the *same* per-sweep work cost
1.46× more in this session than in E1's. This is the same instability E1 already flagged (P5's
`146–171 s/point` vs E1's replay `87 s`). Consequence: any `eta` formed from **cross-session** wall
times is not trustworthy, and arm B's `eta` reads *lower* than arm A's purely for this reason. Arm C
can be normalised within-session against arm B (both new): 3.365 ms/sweep for the production move
mix vs 5.010 ms/sweep for arm C = arm C costs **1.489×** a production sweep. Charged cross-session
it costs 190.38/87.37 = 2.18×. Both are reported; the classification uses the predeclared
cross-session form, and §7.3 gives the sensitivity.

## 3. Arm comparison — required diagnostics

Full per-observable table: `docs/P6_E2_arm_comparison.csv` (24 rows = 3 arms × 8 observables, 61
columns). The P5-highlighted observables:

| observable | arm | value | err (jackknife) | `err_tau` | `binning_error` | `tau_int` | `tau_int` rel. err | `N_eff` | `N_eff/s` | status |
|---|---|---|---|---|---|---|---|---|---|---|
| `order_up` | A | 4.1936 | 0.2454 | 0.3412 | 0.1464 | 587.9 | 0.513 | 27.2 | 0.312 | INSUFFICIENT |
| | B | 3.4366 | 0.2413 | 0.4114 | 0.1090 | 1630.3 | 0.738 | 19.6 | 0.083 | INSUFFICIENT |
| | C | 3.5136 | 0.2371 | 0.2937 | 0.1345 | 516.2 | 0.443 | 31.0 | 0.163 | INSUFFICIENT |
| `order_dn` | A | 1.9555 | 0.2588 | 0.4949 | 0.1352 | 1663.8 | 0.720 | 9.62 | 0.110 | INSUFFICIENT |
| | B | 2.5750 | 0.2472 | 0.3626 | 0.1025 | 1488.1 | 0.613 | 21.5 | 0.091 | INSUFFICIENT |
| | C | 3.3055 | 0.2062 | 0.2636 | 0.1252 | 475.0 | 0.431 | 33.7 | 0.177 | INSUFFICIENT |
| `chi_loc` | A | 0.45837 | 0.05972 | 0.08300 | 0.03357 | 186.6 | 0.374 | 85.7 | 0.981 | INSUFFICIENT |
| | B | 0.38177 | 0.04753 | 0.04183 | 0.02158 | 108.0 | 0.201 | 296.4 | 1.258 | INSUFFICIENT |
| | C | 0.23439 | 0.03572 | 0.03012 | 0.02272 | 44.0 | 0.182 | 363.7 | 1.910 | INSUFFICIENT |

*Estimator disagreement.* Every highlighted observable carries `INSUFFICIENT` — `err_tau` vs
`binning_error` differ by more than the frozen `AGREEMENT_TOL = 0.20` (ratios 1.33–1.39 against a
1.20 tolerance). The blocking ladder `sigma_b` for `b in {1,…,512}` does **not** plateau for any arm
at these observables, which is the same statement in another form: no arm is converged at `(1,6)`,
including arm C. `D_occ` and `M_loc^2` are `OK` for all three arms.

*Acceptance rates by move type.* No arm ever failed to propose; `sign` is exactly 1.000000000000 for
all six chains (`n_negative_sign = 0`). Measured per-proposal rates: `insert_remove/up` 0.03693 (A),
`insert_remove/dn` 0.00804 (A); `rate_incl_void` for `insert_remove/up` 0.01851. **Erratum 3**: the
constant `E2_POINT` in `tools/p6_e2_run.py` describes this as "insert_remove rate 0.003", inherited
from the P5 audit. The measured value is an order of magnitude larger. The constant was **not**
edited after the fact (it is already inside arm B's written manifest); the measured values are
reported here instead. This does not affect any criterion — no threshold was attached to it.

*Expansion order.* Normalised `k_sigma` histograms and mean/variance per arm are in
`results/p6_e2_summary.json`. `order_up`: A 4.194, B 3.437, C 3.514. `order_dn`: A 1.956, B 2.575,
C 3.306. Arm A's `order_dn` is a severe outlier against both.

*Sector transitions and residence times* (confirmatory only, per criteria §3.4). Residence times are
per-run lengths of the `k_sigma > 0` indicator:

| arm | `order_dn` transitions / 1000 | mean residence | median | max | fraction occupied |
|---|---|---|---|---|---|
| A | 0.8125 ± 0.159 | 1185 | 86 | 9287 | 0.771 |
| B | 0.625 ± 0.099 | 1561 | 157 | 11944 | 0.867 |
| C | 0.3125 ± 0.099 | 2909 | 128 | 24707 | 0.989 |

**This statistic does not confirm arm C's improvement** and is reported as measured: arm C has
*fewer* crossings than arm A, because its down-spin sector is occupied 98.9 % of the time so the
indicator rarely has anywhere to cross to. The `tau_int` improvement is real but it lives in the
*within-sector* fluctuations of `k_dn`, not in the crossing rate. Note also that arm C's chain 1
performed **zero** crossings of `k_dn = 0` in 16000 measurements. Arm C is better than arm A; it is
not ergodic on this coordinate either.

*Independent-chain differences* are reported per observable in §5.3, where they are the diagnostic.

## 4. V1–V5, as measured

| check | result | detail |
|---|---|---|
| **V1** | **FAIL as written** | V1b PASS (arm C with `M1_REPEATS=1` reproduces `Sampler` **bitwise**: 7/7 channels, both acceptance counters, `n_meas`). V1c PASS (source diff is exactly one added line, `for _ in range(self.M1_REPEATS):`, nothing removed or modified). **V1a FAIL** — see below. |
| **V2** | **FAIL** (4/8) | All four *count* sub-checks pass (`insert_remove` attempts ×3.000 exactly for both spins; `shift` attempts unchanged). All four *rate* sub-checks fail. |
| **V3** | **FAIL** (3/8) | Failing: `n_up` (+4.95σ), `D_occ` (+3.51σ), `M_loc^2` (−3.48σ), `chi_loc` (−3.22σ), `order_dn` (+4.08σ). Passing: `n_dn`, `order_up`, `mean_sign`. |
| **V4** | **PASS** (9/9) | `⟨sign⟩ = 1.0` exactly, `n_negative_sign = 0`, all moves proposing, no invariant violation, for all three arms. |
| **V5** | **PASS** (14/14) | Arm B's first 16000 measurements per chain are **bitwise identical** to arm A's, all seven channels, both chains. Arm B is a genuine extension of arm A's chain, not a different one. |

### 4.1 V1a — the failure, and why it is a defect in the clause

`docs/P6_E2_kernel_verification.json`. Both absolute residuals pass by large margins: worst column
stochasticity `A = 2.22e-16`, `C = 4.44e-16` (tol `1e-12`); worst stationarity `A = 6.94e-18`,
`C = 6.66e-16` (tol `1e-13`). The **ratio** clause (`C` within a factor of 10 of `A`) gives
`6.66e-16 / 6.94e-18 = 96` and fails.

The ratio is meaningless because `A`'s residual is an **accidental cancellation**, not a smaller
error. The round-off ladder — `max |pi P - pi|` for `P_M2 · P_M1^d`, every member of which is
*exactly* `pi`-invariant in exact arithmetic, so the only difference between rungs is how many
floating-point matrix products intervene:

| `d` | matrix products | `|pi P - pi|` |
|---|---|---|
| 1 | 2 | 6.94e-18 |
| 2 | 3 | 2.22e-16 |
| 3 | 4 | 6.66e-16 |
| 4 | 5 | 8.88e-16 |
| 6 | 7 | 5.55e-16 |
| 8 | 9 | 4.44e-16 |

The ladder saturates at the double-precision floor (~1e-16) with **no monotone growth**: the
residual is floating-point accumulation, not a change of target. Every rung is `pi`-invariant
because exact `pi`-invariance of `P_M1` and `P_M2` implies it for any product; a genuine change of
stationary distribution would appear at every depth with a size set by the modification, not by the
depth. V1a's *substantive* content — column stochasticity and stationarity of `P_M2 · P_M1^3` — passes
by three orders of magnitude. See Erratum 1.

## 5. Which arm is right — the V3 premise check

V3's rule assumes arm A *is* a faithful draw from `pi`, so that a disagreement implicates arm C. V2
had already made that assumption doubtful: the **unchanged** M2 move's *own* per-proposal acceptance
rate moved between the arms (`shift/up` 0.29145 → 0.25812, −6.05σ; `shift/dn` 0.18850 → 0.23900,
+10.56σ). An acceptance rate is an equilibrium average over visited states, so two arms whose
*unchanged* move disagrees cannot both be sampling `pi`. Three diagnostics follow
(`docs/P6_E2_convergence_check.json`), then an oracle.

### 5.1 Halves test — and it is a stationarity test of arm A

By V5, arm B's first half **is** arm A bitwise. Splitting arm B in half is therefore a direct test of
whether arm A's series is stationary. Difference / combined `tau`-aware error, pooled over chains:

| observable | arm A | arm B (= arm A's stationarity) | arm C |
|---|---|---|---|
| `order_up` | +1.93σ | **−4.60σ** | −0.74σ |
| `n_up` | +0.30σ | **+5.26σ** | +1.67σ |
| `n_dn` | −0.13σ | **−4.07σ** | −0.82σ |
| `order_dn` | +2.82σ | **+3.58σ** | +1.65σ |
| `D_occ` | +0.44σ | **+3.05σ** | +0.83σ |
| `M_loc^2` | −0.56σ | **−3.00σ** | −0.91σ |
| `chi_loc` | −1.91σ | −2.14σ | −0.47σ |

Arm B's halves disagree at 3–5σ on six of seven observables. Since its first half is arm A, the
production chain at `(1,6)` is **still drifting after 32000 measurements**. Arm A's own halves look
calmer only because arm A is half as long and has half the lever arm. Arm C's halves agree within
1.7σ on all seven.

### 5.2 Block-mean spread

Ten contiguous block means per chain, ratio of their standard deviation to the naive SEM of a block
mean (~1 for a converged chain). `order_dn`: A `32.7× / 40.4×`, B `38.4× / 40.5×`, C `26.9× / 27.6×`.
**No arm is converged**, but C is the least bad by ~30 %.

### 5.3 Cross-chain gap (`chi2`, 2 seeds, dof 1)

| observable | A | B | C |
|---|---|---|---|
| `order_dn` | 14.59 | 5.05 | **0.10** |
| `chi_loc` | 5.15 | 12.07 | **0.0001** |
| `n_up` | 3.14 | 0.82 | 1.01 |
| `D_occ` | 1.73 | 5.96 | 1.79 |
| `M_loc^2` | 1.92 | 6.12 | 1.68 |

Two independent seeds must agree if the sampler is converged. Arm C's chains agree to `chi2 ≈ 0` on
the two worst observables; arm A's `order_dn` gap is 3.80σ and arm B's `chi_loc` gap is 3.47σ, and
arm B's gap is *worse* than arm A's — more measurements did not close it.

### 5.4 Exact spin symmetry — the one test with no oracle and no free parameter

Neither the Hamiltonian nor the lattice kernel distinguishes spin up from spin down, so
`⟨n_up⟩ − ⟨n_dn⟩ = 0` **up to statistical error at any `h`**. This is not an `O(h)` statement and not
a continuum-versus-lattice statement: it holds on the lattice itself, so a resolved violation cannot
be blamed on the discretisation, on a convention, or on the target density. The error is taken on the
difference series (the two occupations are strongly anti-correlated, so a `hypot` of the published
errors would be the wrong error):

| arm | `⟨n_up⟩ − ⟨n_dn⟩` | error | significance | `tau_int` |
|---|---|---|---|---|
| A | −0.19252 | 0.03405 | **−5.65σ** | 272.6 |
| B | −0.08064 | 0.03407 | −2.37σ | 513.0 |
| C | −0.00704 | 0.02437 | **−0.29σ** | 110.3 |

Arm A violates an exact symmetry of the model by 5.65σ. This is the strongest single statement in
E2 and it requires nothing but arm A's own data. Arm B's violation is roughly halved (−0.193 →
−0.081), consistent with a chain that is still slowly relaxing rather than one sampling a wrong
target — i.e. the baseline's defect is **slow mixing**, not a coding error in the physics.

Arms A and C differ in this violation by 0.18548 ± 0.04187 = **4.43σ**. So the arms are
distinguishable from each other on *correctness* even where they are not on *efficiency*.

### 5.5 Reading of V3

Arm A is demonstrably not a stationary draw from `pi` at `(1,6)`. Therefore V3's failure does **not**
establish that arm C changed the physical distribution — the two readings V3 conflates
("arm C is wrong" vs "arm A is not converged") are resolved in favour of the second by §5.1–5.4.
V3 stands as measured; this is its interpretation, not a re-scoring.

## 6. The oracle: which arm matches the exact answer

Per §5 the convergence evidence points at arm A, but it is an argument about *self-consistency*, not
about the truth. `src/small_bath_ed.py` supplies the truth: `phase_scan.build_model` assembles the
bath from the one `flat_band_discretisation(D, Gamma, n_bath)` call, and the ED consumes the same
`eps_k`/`V_k`, so the oracle and the chain describe the **same four-level bath**; the only remaining
difference is that the chain samples an `O(h)` lattice measure. That difference is calibrated, not
assumed: the accepted P4-R2 convergence study measured it at **`h = 0.15625`, the same `h` as
production here**, and found a few percent (`chi_loc` +3.85 %, `D_occ` −2.67 %, `M_loc^2` +1.19 %,
`n_up` +0.17 %). A factor-of-two disagreement is two orders of magnitude outside that band.

**Driver validation.** The tool first reproduces the documented P4 oracle column: `n_up` diff
`1.0e-15`, `D_occ` `1.7e-11`, `M_loc^2` `3.3e-11`, `chi_loc` `8.3e-12`. It also reproduces the
documented chain↔oracle pulls (+1.02/+2.10/−1.28/−0.30 against the recorded +1.01/+2.12/−1.27/−0.31),
which is what makes the observable correspondence trustworthy — and that correspondence is **not**
naive algebra: at P4's half-filled point `1 − 2 D_occ = 0.7240866360` equals the oracle `M_loc^2`
exactly, yet `beta ⟨S_z^2⟩ = 0.9051` while the oracle `chi_loc()` is `0.5670`, so the chain's
`(l_up − l_dn)^2/(4 beta)` estimator is *not* the conserved-`S_z` value. The mapping is read off the
benchmark (`chi_loc` → `chi_loc()`, `M_loc^2` → `local_moment_squared()`, `D_occ` →
`double_occupancy()`, `n_up`/`n_dn` → `occupations()`), not derived.

**Result at `(1, 6)`** (`docs/P6_E2_ed_oracle.json`; ED: `n_up = n_dn = 0.8446432162`,
`D_occ = 0.6978276890`, `M_loc^2 = 0.2936310545`, `chi_loc = 0.2086925967`):

| observable | ED oracle | arm A | pull | rel. dev. | arm C | pull | rel. dev. |
|---|---|---|---|---|---|---|---|
| `n_up` | 0.8446432162 | 0.7194438477 ± 0.0225 | **−5.56σ** | −14.8 % | 0.8447343750 ± 0.0115 | +0.01σ | +0.011 % |
| `n_dn` | 0.8446432162 | 0.9119614258 ± 0.0139 | **+4.83σ** | +8.0 % | 0.8517709961 ± 0.0146 | +0.49σ | +0.84 % |
| `D_occ` | 0.6978276890 | 0.6371586914 ± 0.0159 | **−3.81σ** | −8.7 % | 0.7025009766 ± 0.0097 | +0.48σ | +0.67 % |
| `M_loc^2` | 0.2936310545 | 0.3570878906 ± 0.0163 | **+3.90σ** | +21.6 % | 0.2915034180 ± 0.0096 | −0.22σ | −0.73 % |
| `chi_loc` | 0.2086925967 | 0.4583707809 ± 0.0597 | **+4.18σ** | **+120 %** | 0.2343898201 ± 0.0357 | +0.72σ | +12.3 % |

**Arm C agrees with the exact answer on all five observables (≤0.72σ). Arm A is wrong on all five
(3.8–5.6σ, up to a factor of 2.2 in `chi_loc`).** Arm C's residuals are at the level of the
discretisation itself — as good as the lattice model can be expected to do.

**Honest limit.** Since the chain is a lattice measure and the oracle is the continuum, the oracle
resolves differences **large compared with a few percent** and cannot resolve smaller ones. Every
arm-A deviation except possibly `n_dn` (+8.0 %, ~47× the P4-measured spin-symmetric `n_up` bias of
+0.17 %) is far outside that band, and the §5.4 symmetry violation needs no bias argument at all.
Resolving the residual `+12.3 %` on arm C's `chi_loc` would need an `h`-ladder, which would require
new runs at other `n_tau` — **not authorized**, and not attempted.

## 7. Classification

### 7.1 Formal outcome: BLOCKED

Criteria §5: "BLOCKED — any of V1–V5 fails." Three do: V1 (as written), V2, V3. First failing
quantity: **V1a's stationarity-ratio clause** (`96 > 10`), whose defect is Erratum 1. The formal
outcome is therefore **BLOCKED**, reported as written, with no re-scoring.

### 7.2 Rule-based outcome had V1–V5 passed: INCONCLUSIVE

`r = eta_C / eta_A` on the three highlighted observables, 2σ intervals from `tau_int_error`:

| observable | `r` | 2σ interval | `tau_int` ratio C/A | `N_eff` ratio C/A |
|---|---|---|---|---|
| `order_up` | 0.523 | [−0.186, 1.232] | 0.878 | 1.139 |
| `order_dn` | 1.608 | [−1.089, 4.305] | 0.285 | 3.503 |
| `chi_loc` | 1.947 | [0.327, 3.568] | 0.236 | 4.243 |

IMPROVED needs ≥2 of 3 with lower 2σ > 1: **0 of 3**. NO IMPROVEMENT needs ≥2 of 3 with upper
2σ < 2: **1 of 3**. → **INCONCLUSIVE**, which the authorization states is scientifically acceptable.
The point estimates favour arm C (`r > 1` on two of three) but the `tau_int` uncertainties — 37–72 %
on the baseline, exactly the regime the authorization told me not to threshold against — leave the
intervals too wide to exclude either a real gain or none.

### 7.3 Sensitivity to the wall-time instability

`r` is charged arm C's measured cross-session wall time. If arm C's cost is instead normalised
within-session against arm B (1.489× a production sweep rather than 2.18×), `r` rises by the ratio
2.18/1.489 = 1.46: `order_dn` 2.35, `chi_loc` 2.85, `order_up` 0.76. Under that accounting
`chi_loc`'s interval would clear 1 at the lower 2σ bound, but `order_dn` and `order_up` would not, so
the rule-based outcome would remain INCONCLUSIVE. The formal outcome is unaffected either way.

### 7.4 Descriptive: arm B

`results/p6_e2_summary.json → arm_b_descriptive`. Arm B is **nested** on arm A (V5), so these are not
independent-sample ratios.

| observable | `N_eff` ratio B/A | `tau_int` ratio B/A | `tau_int` A → B |
|---|---|---|---|
| `D_occ` | 2.447 | 0.817 | 15.7 → 12.8 |
| `M_loc^2` | 2.547 | 0.785 | 17.8 → 14.0 |
| `chi_loc` | 3.458 | 0.578 | 186.6 → 108.0 |
| `order_dn` | 2.236 | 0.894 | 1663.8 → 1488.1 |
| `order_up` | **0.721** | **2.773** | 587.9 → 1630.3 |

Doubling the measurements did **not** buy the expected precision on the observables that matter:
`order_up`'s `tau_int` **grew** by 2.77× with `N`, so its `N_eff` *fell* to 0.72× — the exact
signature criteria §3.3 named ("a `tau_int` that grows with `N` is the signature of a chain shorter
than its correlation time"). And every arm-B observable remains 2.4–5.6σ from the exact answer.

## 8. Errata

1. **V1a's ratio clause is not a usable criterion** (`docs/P6_E2_criteria.md` §4). It normalises
   `P_C`'s stationarity residual by `P_A`'s, but `P_A`'s residual is an accidental cancellation at
   `6.94e-18 <` the `1e-13` tolerance by five orders of magnitude, so the ratio measures round-off
   luck, not a change of target. The round-off ladder (§4.1) shows both residuals are at the
   double-precision floor. Both absolute clauses pass with ≥150× margin. Not edited after the fact;
   reported as written.
2. **V3's rationale is falsified** (`docs/P6_E2_criteria.md` §4). It states a V3 failure is
   "BLOCKED (implementation or validation error), not 'arm C changed the physics', because the kernel
   argument in §2.2 proves the target cannot change under a correct implementation." The kernel
   argument is sound — and V1 confirms it — but V3 compares arm C against **arm A**, not against
   `pi`. A correct, `pi`-preserving arm C therefore fails V3 whenever the *baseline* is wrong, which
   is exactly what happened. V3 as written tests "arm A is right", not "arm C preserves `pi`".
3. **`E2_POINT`'s rate label is factually off** (`tools/p6_e2_run.py`). It describes the point as
   "insert_remove rate 0.003"; the measured per-proposal rates are 0.03693 (up) / 0.00804 (dn), with
   `rate_incl_void` 0.01851 (up). Not edited after the fact (§3).
4. **`_validation.samples_per_chain` is cosmetic but wrong** for arm B: it records
   `config.n_meas = 16000` while the chain actually carries 32000. No criterion reads it.
5. **Cross-session wall-time instability** (1.46× per-sweep cost between sessions) makes any `eta`
   formed from wall times across sessions unreliable; §2 and §7.3 quantify the effect.
6. **E1 findings carried forward, unfixed by design** (criteria §7): the blocking ladder remains
   capped at 256 in the default path (E1's extended ladder to 512 is what §3's `sigma_512` columns
   come from), and the `hypot` error route for `n_d`/`C_eff` is untouched.

## 9. The seven decision-gate items

**1. Did arm B improve precision as expected?** **No.** `N_eff` did not double uniformly
(0.72×–3.46×), `tau_int(order_up)` grew 2.77× with `N`, arm B's own halves disagree at 3–5σ on six of
seven observables, its cross-chain `chi_loc` gap (3.47σ) is *worse* than arm A's, and all five
observables remain 2.4–5.6σ from the exact answer. More measurements bought some precision on
`D_occ`/`M_loc^2`/`chi_loc` and none on `order_up`, and they did not touch the bias.

**2. Did arm C improve mixing?** **Yes, substantially, on the observables that were worst.**
`tau_int(order_dn)` 1663.8 → 475.0 (3.50×), `tau_int(chi_loc)` 186.6 → 44.0 (4.24×), `order_up`
587.9 → 516.2 (1.14×). `N_eff` up 3.5× and 4.2× at *equal* `N`. Independent chains now agree
(`chi2` 14.59 → 0.10 and 5.15 → 0.0001). It also removed the bias entirely (§6). It is **not** a
fix: block spread is still 27× the naive SEM and one of its chains never crossed `k_dn = 0` in 16000
measurements.

**3. Is the improvement statistically distinguishable from noise?** **On efficiency, no — formally
INCONCLUSIVE** (§7.2): only `chi_loc` has a positive lower 2σ bound (0.327); `order_up`'s interval
[−0.186, 1.232] straddles 1. **On correctness, yes**: arms A and C differ in their exact
spin-symmetry violation by **4.43σ**, and the oracle separates them unambiguously (arm A 3.8–5.6σ
wrong on five observables; arm C within 0.72σ on all five). The efficiency question is under-powered
at `(1,6)` because the baseline's own `tau_int` uncertainty is 37–72 %; the correctness question is
not.

**4. Did the physical distribution remain unchanged?** **Yes — arm C samples the same `pi`, and it
is arm A that is off it.** Three independent lines: (i) V1b/V1c prove the arm-C sweep differs from
production's by exactly the M1 loop header and nothing else, bitwise; (ii) V1a's substantive clauses
show `P_M2 · P_M1^3` is column-stochastic and `pi`-stationary to the round-off floor; (iii) the
oracle shows arm C on the exact continuum values while arm A is not. V3's failure is therefore
attributable to the baseline, not to arm C — Erratum 2.

**5. Which sampling protocol for the future 2-D scan?** **Not production as-is.** The production
protocol produced a point biased by up to 2.2× in `chi_loc` and violating an exact symmetry by
5.65σ; a map built from it would carry point-dependent biases wherever mixing is poor, which is a
worse failure mode than noise because it does not shrink with more sweeps. Minimum changes before a
scan is worth running:
- carry the extra `insert_remove` attempts (arm C is ~1.5× a production sweep within-session and
  removes the bias here);
- make the **exact spin symmetry** a per-point acceptance veto — it costs one extra series, needs no
  oracle, and would have caught all three arms' behaviour here;
- run the ED oracle at a few representative points as an absolute calibration;
- require the two chains to agree on `chi2/dof` before publishing a point.
Even with all four, arm C is not converged at `(1,6)`: this is a stopgap, not a certificate.

**6. E3 (thermalisation) or move-set optimisation next?** **Move-set optimisation.** The decisive
evidence is that arm C reached the exact answer with the *same* `n_therm = 3000` that leaves arm A
5.65σ from it: at `tau_int(order_dn) = 1664`, 3000 sweeps is only ~1.8 correlation times, yet
tripling the `insert_remove` multiplicity inside the same thermalisation budget was sufficient.
Thermalisation length is therefore not the binding constraint here — the move set is. E3 remains
useful afterwards, to set `n_therm` once the move set is fixed and to check whether the residual
non-ergodicity (§5.2, §3) is a transient or structural.

**7. Estimated cost of the recommended next step.** Implement the move-set change as an
`ArmC`-style subclass (no `src/` change), validate it with the existing machinery: V1-style exact
kernel checks (seconds), arm-B/C-length mixing benchmarks at `(1,6)` (~200 s sampler wall each; the
`(1,6)` production run is 235 s, so budget ~4 runs ≈ 15 min), and the ED oracle at `(1,6)` plus the
P4 point (seconds, already built). **≈ 1–2 hours total, dominated by validation runs, of which under
20 minutes is sampler wall.** The expensive part is design and review, not compute. Longer chains
would be needed only to *certify* convergence, not to detect the bias — the oracle detects a factor-2
bias in seconds.

## 10. What E2 does not claim

No physical phase boundary and no Kondo crossover is claimed: E2 ran at **one** point, every
criterion above is about sampling efficiency or about the distribution being unchanged, and
`(1, 6)` is explicitly **not** verified as a final physical coordinate. The 133 P5 baseline files
were verified bit-identical before and after (**133/133**, 30 P6 files added, exit 0); E1's raw data
and reports are untouched; `src/` is unmodified; `docs/AUTONOMOUS_PROGRESS.md` is untouched.

## 11. Artifacts

| path | what |
|---|---|
| `docs/P6_E2_report.md` | this report |
| `docs/P6_E2_criteria.md` | predeclared design and criteria (unmodified) |
| `docs/P6_E2_arm_comparison.csv` | 24 rows × 61 columns, all arms × all observables |
| `docs/P6_E2_kernel_verification.json` | V1a/V1b/V1c, with the round-off ladder |
| `docs/P6_E2_convergence_check.json` | halves, block profile, cross-chain gap, exact spin symmetry |
| `docs/P6_E2_ed_oracle.json` | P4 driver validation + the `(1,6)` oracle and pulls |
| `results/p6_e2_summary.json` | machine summary, checks V2–V5, classification, arm B description |
| `results/p6_e2_arm{B,C}_x1_y6.{npz,json}` | raw measurements and per-chain records |
| `results/p6_e2_manifest_arm{B,C}.json` | run manifests |
| `docs/P6_E2_arm{B,C}.log` | run logs |
| `tools/p6_e2_{run,analyze,convergence,verify_kernel,ed_oracle}.py` | reproducible driver and analysis |
