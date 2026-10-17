# P6-B — statistical audit of the accepted P5 scan

**Scope.** Every one of the 25 parameter points of `results/p5_coarse.jsonl`, assessed for what its
statistics can and cannot support. Read-only over the accepted artifact: nothing in P5 was
modified, and `tools/p6_baseline_check.py` verifies that (133/133 files bit-identical).

**Reproduce.**

```
python tools/p6_audit.py                       # the numbers below, on stdout
python tools/p6_audit.py --csv docs/P6_point_diagnostics.csv
python tools/p6_baseline_check.py              # P5 still intact
```

`docs/P6_audit.log` is the captured stdout. `docs/P6_point_diagnostics.csv` holds one row per
`(point, observable)` — 175 rows — with value, error, blocking error, `tau_int`, `N_eff`, the flag,
the two derived columns the findings below rest on, and the implied chain gap where it exists.

**The single most important sentence in this document.** The measurement series was never
serialised. Everything here is therefore derived from *summaries*, and several diagnostics P6-B asks
for — the autocorrelation function, the Sokal window, the thermalisation transient, the binning
curve, the covariance between observables — **cannot be computed from the artifact at all**. They
are enumerated in §7 with the reason each matters. Nothing in this document estimates a quantity
that is not in the file; where a number is unavailable, the text says so and the CSV row is blank.

---

## 1. Verdict on P5's headline statistical claim

P5 §5.6 and `docs/AUTONOMOUS_PROGRESS.md` state that **23 of 25 points have at least one observable
flagged `INSUFFICIENT`**, and that the flagged `(point, observable)` pairs number **70**.

Both numbers reproduce **exactly** from the artifact:

| count | reproduced | P5's figure |
|---|---|---|
| flagged `(point, observable)` pairs, five physics observables | **70** | 70 ✓ |
| points with ≥ 1 flagged physics observable | **23/25** | 23/25 ✓ |

So the arithmetic is right and my reading of the criterion matches P5's. The audit's contribution
here is not a correction but a **decomposition**, and the decomposition changes the headline.

### 1.1 The 23/25 excludes the two observables that are flagged everywhere

The 70 figure counts `n_up`, `n_dn`, `D_occ`, `M_loc^2`, `chi_loc`. The record also carries
`order_up` and `order_dn`, and those two are flagged at **25 of 25 points each**:

| set | flagged pairs | points with ≥ 1 flag |
|---|---|---|
| five physics observables (P5's count) | 70 | 23/25 |
| all seven estimated observables | **120** | **25/25** |

**There is no point of the scan at which the statistics pass.** The two points that make P5's count
23 rather than 25 — `x = 0` at `y = 4` and `y = 6` — are clean *only* because the order observables
were excluded from the count, and the sentence that reports 23/25 does not say so (see the flag map
in §3). This is the difference between "most of the map is statistically short" and "the whole map
is", and it is the honest version of the claim.

### 1.2 Which branch of the flag fired — settled for 114 of 120

The flag is raised by `statistics.estimate()` for either of two reasons (`src/statistics.py:238-241`):

* **branch A** — the Sokal window grew past `WINDOW_FRACTION · n` (spec §7.3);
* **branch B** — the `tau_int`-based and blocking-curve errors disagree by more than
  `AGREEMENT_TOL` (spec §7.4).

These are different diseases and want different treatments, so which one fired matters. The artifact
stores neither `window` nor `err_tau`, so the branch is not directly readable — but branch A is
**boundable from below**. The window loop runs while `rho > 0` and stops at `t >= SOKAL_C · total`,
so `window <= SOKAL_C · tau_int`; with `SOKAL_C = 6.0` and `n = 32000`, branch A needs
`window > 3200`, hence `tau_int > 533.33`.

**114 of the 120 flagged pairs have `tau_int <= 533.33`, so for them branch A was impossible and
the flag is branch B, necessarily.** The six exceptions are all `order_up`/`order_dn` at `x = 1`
with `y >= 3` (`tau_int` 588 to 1664); for those either branch could have fired, and the artifact
cannot say which.

| | pairs | what fired |
|---|---|---|
| `tau_int <= 533.33` | 114 | branch B, the 20 % estimator disagreement — **necessarily** |
| `tau_int > 533.33` | 6 | branch A or B; **not determinable from the artifact** |

So the dominant problem across the scan is **not** "the chain is too short for its own correlation
time" in the window sense — it is that the two error estimators disagree. For a well-behaved run
they should agree; their disagreement is itself the evidence that the series is short *relative to
`tau_int`*, which is the same worry arriving by a different route, but it is not the same statement
P5's wording ("the Sokal window grew past `N/10`") leads a reader to expect.

---

## 2. Three claims in the accepted record that the artifact contradicts

These are stated first because they bear on how much weight the error bars can carry, and because
each is checkable by anyone with the file.

### 2.1 `error` is not `max(err_tau, err_bin)` — falsified

`docs/P5_stage_report.md` §5.6 and `docs/AUTONOMOUS_PROGRESS.md` both say:

> `Estimate.error` is `max(err_τ, err_bin)` (`src/statistics.py:236`), so the quoted bars are the
> conservative of the two estimates rather than the flattering one.

`max(err_τ, err_bin) >= err_bin` identically, so a single pair with `error < binning_error`
falsifies the claim. There are **13 of 175**:

| point | observable | `error` | `binning_error` |
|---|---|---|---|
| `x=0, y=1` | `M_loc^2` | 2.8974e-03 | 2.9993e-03 |
| `x=0, y=2` | `D_occ` | 4.9628e-04 | 5.4161e-04 |
| `x=0, y=4` | `M_loc^2` | 4.8521e-03 | 5.1919e-03 |
| `x=0.25, y=1` | `n_up` | 4.8245e-03 | 5.0065e-03 |
| `x=0.5, y=1` | `n_up` | 2.8307e-03 | 2.9780e-03 |
| … 8 more | | | |

`error/binning_error` runs 0.916 → 1.915, median 1.307. The code says why: the `error` field of
`observables.*` is written by `observables._weighted`, which sets it to **its own jackknife over 32
bins** (`src/observables.py:233`), while `binning_error` is separately taken from
`statistics.estimate()`'s blocking curve. `src/statistics.py:236` really does compute
`max(err_tau, err_bin)` — but that value is not what reaches the file for the per-measurement
observables.

**What this does and does not change.** It does not make any quoted number wrong. The jackknife over
bins is a legitimate estimator for the sign-weighted ratio these observables are, and it is
arguably the more appropriate one — the code is doing something defensible. What is wrong is the
**justification**: the record tells the reader the bars are the conservative of two, and in 13
places they are below the blocking-curve error. The two estimators agree to within about a factor
1.9 across the whole scan, so no physical conclusion moves. But "trust the bars because they are
the conservative choice" is not a sentence this artifact supports.

### 2.2 The `χ²/dof = 15.28` is `chi_loc`, not `n_up`

`docs/P5_stage_report.md` §5.6:

> at `x = 1, y = 3`, `n_up` has `τ_int = 111` giving `N_eff = 144`, and its cross-chain
> `χ²/dof = 15.28` on 1 dof (`p = 9.3e-5`)

(`docs/AUTONOMOUS_PROGRESS.md` repeats it.) The `τ_int = 111` and `N_eff = 144` **are** `n_up`'s.
The `χ²` is not:

| observable at `x=1, y=3` | `τ_int` | `N_eff` | cross-chain `χ²` | `p` |
|---|---|---|---|---|
| `n_up` | 111.11 | 144.0 | **1.534** | 0.216 |
| `chi_loc` | 9.65 | 1657.6 | **15.278** | **9.279e-05** |

The number and its p-value are transcribed correctly; they belong to a different observable, and the
sentence splices them onto `n_up`'s `τ_int`/`N_eff`. `n_up` at that point is entirely unremarkable.
The conclusion P5 draws — "the two chains genuinely disagree at that point" — survives, and is in
fact *strengthened*, because three observables disagree there simultaneously (§3.3).

### 2.3 `τ_int(χ_loc)` does not "peak far below 90"

`docs/P5_stage_report.md` §6.5 uses this to argue the Monte Carlo term is subdominant to the `O(h)`
systematic:

> across the completed grid `τ_int(χ_loc)` peaks far below the 90 sweeps the budget was sized
> against (the first two points give 2.07 and 13.44, i.e. `N_eff` of 7722 and 1190 …)

The artifact: the first two points give `τ_int(chi_loc)` = **2.07** and **3.27** (13.44 appears
nowhere in it), and **6 of 25 points exceed 90**, peaking at **186.6** at `x = 1, y = 6` — twice the
figure quoted as the ceiling. The six are `x ∈ {0.25, 0.5, 0.75, 1}` at `y = 6` plus
`x ∈ {0.25, 0.5}` at `y = 4`: the peak sits at the *corner* of the grid, not away from it.

This matters because §6.5's conclusion — that more sweeps would shrink a term that is already
subdominant — is drawn from the peak, and the peak is on the wrong side of the threshold. At those
six points the Monte Carlo term is **not** obviously below the `~1.5e-3` `O(h)` floor of §6.1.

---

## 3. Point-by-point diagnostics

Full data: `docs/P6_point_diagnostics.csv`. The tables here are generated from the artifact by
`tools/p6_audit.py`, not transcribed.

### 3.1 Flag map

Cells are `n/7` = observables flagged `INSUFFICIENT` among the seven estimated, per point.

| x | y=1 | y=2 | y=3 | y=4 | y=6 |
|---|---|---|---|---|---|
| **0** | 6/7 | 6/7 | 4/7 | 2/7 * | 2/7 * |
| **0.25** | 6/7 | 5/7 | 6/7 | 4/7 | 5/7 |
| **0.5** | 3/7 | 3/7 | 4/7 | 4/7 | 5/7 |
| **0.75** | 6/7 | 5/7 | 5/7 | 3/7 | 6/7 |
| **1** | 5/7 | 7/7 | 7/7 | 6/7 | 5/7 |

`*` = no *physics* observable flagged; only the order observables. Those two points —
`x = 0, y = 4` and `x = 0, y = 6` — are the whole of the difference between P5's 23 and the true 25.
Note the structure: the mildest column is the particle–hole symmetric one (`x = 0.5`), and the
worst corner is `x = 1, y = 3`, which is also where the chains disagree (§3.3).

### 3.2 `τ_int`, `N_eff` and the ranked bottlenecks

| observable | flagged | `τ_int` min | `τ_int` median | `τ_int` max | `N_eff` min | chain check |
|---|---|---|---|---|---|---|
| `order_dn` | 25/25 | 92.93 | 156.45 | 1663.8 | 9.6 | **no** |
| `order_up` | 25/25 | 101.16 | 201.41 | 1280.3 | 12.5 | **no** |
| `n_dn` | 15/25 | 0.88 | 6.94 | 213.8 | 74.8 | **no** |
| `chi_loc` | 18/25 | 2.07 | 40.55 | 186.6 | 85.7 | yes |
| `M_loc^2` | 14/25 | 1.11 | 11.76 | 152.8 | 104.7 | yes |
| `n_up` | 14/25 | 0.87 | 5.82 | 141.0 | 113.5 | yes |
| `D_occ` | 9/25 | 1.10 | 7.99 | 44.2 | 361.7 | yes |

The two rightmost columns together are the audit's sharpest structural criticism: **the two
observables flagged at every single point are two of the three that no chain-consistency test ever
looked at.**

**Ranked statistical bottlenecks**, worst first, with the reasons drawn from §3.2–§3.5:

1. **`order_dn` and `order_up` — a separate and much worse problem.** `τ_int` 93–1664, `N_eff` as
   low as **9.6**, flagged at **25/25**, **no cross-chain check** (§3.3), and a chain-to-chain gap
   reaching **98 %** (§3.4). These are not "the physics observables, a bit noisy"; they are a
   different regime.
2. **`chi_loc`** — `τ_int` up to 186.6, flagged 18/25, and it is the observable that carries the
   crossover diagnostic `C_eff`, which the record stores **without any uncertainty** (§5).
3. **`n_dn`, `n_up`** — flagged 15/25 and 14/25; `n_dn` has no cross-chain check and reaches
   `τ_int = 213.8`. The `x = 1` column is the worst (`n_up` `τ_int` 75–141 at `y = 3, 4, 6`).
4. **`M_loc^2`** — flagged 14/25, `τ_int` up to 152.8.
5. **`D_occ`** — the best-behaved observable in the set: flagged 9/25, `τ_int` ≤ 44.2, `N_eff` ≥ 362
   everywhere.

The ordering is not a surprise once the physics is in view: the expansion order is the slowest mode
of the configuration space, because it is set by the total number of segments, which changes only
through the rarest moves. §3.5 shows that quantitatively.

### 3.3 Cross-chain consistency — consistent with the null, except at one point

The record carries `chi2_over_chains` for exactly four names (`src/observables.py:371`):
`n_up`, `D_occ`, `M_loc^2`, `chi_loc`. That is 100 tests at `dof = 1`.

| threshold | observed | expected under the null |
|---|---|---|
| `p < 0.05` | 4 | 5.0 |
| `p < 0.01` | 3 | 1.0 |
| `p < 0.001` | 1 | 0.1 |

Median `p` = 0.577. **Four observed against five expected**: the two chains agree with each other
essentially as well as independent chains should. The two chains per point are therefore not
systematically disagreeing — with one clearly identified exception: `x = 1, y = 3`, where `chi_loc`
(χ² = 15.28, p = 9.3e-5), `M_loc^2` (7.67) and `D_occ` (7.02) all disagree together. **Three
observables disagreeing at one point is the signature of a chain that has not explored the same
region as its partner**, not of a bug — a bug would not spare the other 24 points.

This is where the audit's limit bites. `dof = 1` and two chains mean this test has almost no power;
P5 §6.4 says so and is right. With 100 tests and a null-consistent count, the honest reading is that
the two chains are *not detectably* inconsistent, which is weaker than "they agree".

The eight least consistent of the 100 tests:

| x | y | observable | `χ²` | `p` |
|---|---|---|---|---|
| 1 | 3 | `chi_loc` | 15.278 | 9.279e-05 |
| 1 | 3 | `M_loc^2` | 7.672 | 5.607e-03 |
| 1 | 3 | `D_occ` | 7.017 | 8.074e-03 |
| 1 | 6 | `chi_loc` | 5.149 | 2.326e-02 |
| 0.25 | 3 | `n_up` | 3.502 | 6.129e-02 |
| 1 | 6 | `n_up` | 3.139 | 7.642e-02 |
| 0 | 3 | `n_up` | 3.051 | 8.068e-02 |
| 0.75 | 3 | `n_up` | 2.843 | 9.178e-02 |

Median `p` over the 100 tests = 0.577. Everything below the first three rows is unremarkable.


### 3.4 The order observables: a chain discrepancy the validation never looked for

`src/phase_scan.py:340` stores the order histogram from **`chains[0]` alone**:

```python
"order_histogram": {
    spin: [int(v) for v in chains[0].order_histogram(spin)] for spin in ("up", "dn")
},
```

while `order_up`/`order_dn` are sign-weighted means of the **two-chain pooled** series. All 50
stored histograms sum to **exactly 16000**, half the 32000 pooled samples, confirming it. The two
quantities sit in the same record under the same observable's name and are not the same statistic.

That gives a free chain-disagreement measurement. With all signs `+1` the pooled value is the
arithmetic mean, so `V = (mean₀ + mean₁)/2`; the histogram mean `h` is one of the two; therefore
**`mean₁ − mean₀ = 2(V − h)`**. The ten largest of the 50:

| x | y | spin | `V` (pooled) | `h` (chain 0) | gap | relative |
|---|---|---|---|---|---|---|
| 1 | 6 | dn | 1.9555 | 1.3118 | +1.2874 | 98.1% |
| 1 | 3 | dn | 3.3835 | 4.0530 | −1.3390 | 33.0% |
| 0.5 | 3 | dn | 2.6396 | 2.2817 | +0.7158 | 31.4% |
| 1 | 2 | dn | 3.2127 | 2.7863 | +0.8528 | 30.6% |
| 1 | 3 | up | 2.9357 | 3.3944 | −0.9174 | 27.0% |
| 0.75 | 3 | dn | 2.7503 | 2.4404 | +0.6198 | 25.4% |
| 0.5 | 6 | up | 2.4951 | 2.7926 | −0.5949 | 21.3% |
| 1 | 1 | up | 3.6104 | 3.2658 | +0.6892 | 21.1% |
| 0.25 | 6 | dn | 2.1001 | 1.9060 | +0.3882 | 20.4% |
| 0.75 | 1 | dn | 3.8894 | 3.5966 | +0.5856 | 16.3% |


Median relative gap **7.6 %**, and **9 of 50** pairs exceed 20 %. The worst, `x = 1, y = 6`, `dn`:
the stored histogram has mean 1.3118 while the pooled value is 1.9555, implying the two chains'
`⟨k_dn⟩` differ by **98 %** (≈ 1.31 versus ≈ 2.60).

Two things follow:

* These gaps are far larger than anything the `χ²` table shows — because **the two observables
  flagged at 25/25 are exactly two of the three with no `χ²` entry at all** (`n_dn`, `order_up`,
  `order_dn` have none). The chain-consistency test P5 ran cannot see the worst problem it had.
  This is an artefact of which four names `observables.py:371` loops over, not a judgement about
  the order observables being unimportant.
* `order_covers_zero` — one of the four per-point validation flags P5 reports as passing — is
  computed from `chains[0]`'s histogram alone (`src/phase_scan.py:422`). It is a single-chain check
  reported as a check on the point.

**Caveat, stated because it is an inference and not a read.** This rests on "the histogram is chain
0, the value is the pooled mean". The first half is read directly from `phase_scan.py:340`; the
second follows from `observables_from_chains` pooling the chains before `_weighted`. Both are in the
accepted source, and the 16000-vs-32000 count is independent confirmation. It nonetheless deserves
the P6-C test in §8 (E1): recover both chains' series for one point and check the gap directly. If
it survives, this is the most consequential finding in the audit; if it does not, the inference was
wrong and the finding is withdrawn.

### 3.5 Mixing: the moves that carry information switch off at strong coupling

`rate_incl_void`, which charges a void proposal as a non-move (correctly — see
`Sampler.acceptance_rates`):

| x | y | `insert_remove/up` | `insert_remove/dn` | `shift/up` | `pair_complement/both` |
|---|---|---|---|---|---|
| 0 | 1 | 0.069 | 0.065 | 0.122 | 0.327 |
| 0 | 2 | 0.067 | 0.074 | 0.113 | 0.146 |
| 0 | 3 | 0.072 | 0.072 | 0.114 | 0.089 |
| 0 | 4 | 0.071 | 0.073 | 0.111 | 0.046 |
| 0 | 6 | 0.073 | 0.070 | 0.113 | 0.012 |
| 0.25 | 1 | 0.051 | 0.044 | 0.122 | 0.703 |
| 0.25 | 2 | 0.040 | 0.043 | 0.108 | 0.655 |
| 0.25 | 3 | 0.036 | 0.041 | 0.104 | 0.593 |
| 0.25 | 4 | 0.036 | 0.033 | 0.092 | 0.550 |
| 0.25 | 6 | 0.024 | 0.038 | 0.080 | 0.419 |
| 0.5 | 1 | 0.041 | 0.043 | 0.109 | 1.000 |
| 0.5 | 2 | 0.041 | 0.043 | 0.102 | 1.000 |
| 0.5 | 3 | 0.041 | 0.039 | 0.097 | 1.000 |
| 0.5 | 4 | 0.037 | 0.034 | 0.089 | 1.000 |
| 0.5 | 6 | 0.036 | 0.034 | 0.076 | 1.000 |
| 0.75 | 1 | 0.041 | 0.038 | 0.123 | 0.691 |
| 0.75 | 2 | 0.042 | 0.040 | 0.103 | 0.657 |
| 0.75 | 3 | 0.042 | 0.039 | 0.097 | 0.589 |
| 0.75 | 4 | 0.041 | 0.035 | 0.090 | 0.549 |
| 0.75 | 6 | 0.038 | 0.036 | 0.078 | 0.444 |
| 1 | 1 | 0.023 | 0.021 | 0.131 | 0.317 |
| 1 | 2 | 0.021 | 0.016 | 0.114 | 0.153 |
| 1 | 3 | 0.009 | 0.013 | 0.105 | 0.055 |
| 1 | 4 | 0.012 | 0.008 | 0.110 | 0.029 |
| 1 | 6 | 0.023 | 0.003 | 0.114 | 0.017 |


* **`insert_remove`** — the move that changes the order — decays from 0.069 (`x=0, y=1`) to
  **0.003** (`x=1, y=6`, `dn`). At `x = 1` it is under 0.025 everywhere.
* **`shift`** is uniformly 0.076–0.131 at every point: the move that redistributes segments within
  a fixed order barely moves anything, everywhere.
* **`pair_complement/both`** is exactly **1.000** along the whole `x = 0.5` column — the
  particle–hole theorem, and a genuine reproduction of it in production — while collapsing to
  0.012 (`x=0, y=6`) and 0.017 (`x=1, y=6`) at the edges. Away from `x = 0.5` it is not a symmetry
  and its acceptance falls away with `y`.
* **`complement`** (single-spin) is 0.000 at `x = 0.5, y >= 3`, which is the same theorem seen from
  the other side.

So at large `y` and away from `x = 0.5`, **every move that changes the configuration has low
acceptance**, and the one move with high acceptance (`pair_complement` at `x = 0.5`) is the symmetry
move that leaves the physics where it was. That is a coherent account of why `τ_int` for the order
observables runs to 1664 sweeps.

**Which is it — too few sweeps, or bad mixing?** The evidence points to **mixing**, and the reason
is that `τ_int` is not approximately constant across the grid. If the run were merely short,
`τ_int` would be a property of the model at each point and the shortfall would be uniform; instead
`τ_int(order_up)` spans **101 → 1280** and `τ_int(order_dn)` spans **93 → 1664**, a factor of 13–18,
and the growth tracks the acceptance collapse in this section (`insert_remove` 0.069 → 0.003) rather
than tracking `y` alone. A correlation time that grows by an order of magnitude as the acceptance
falls by an order of magnitude is a statement about the move set.

This is a **diagnosis, not a demonstration** — see §8 (E2), which is designed to settle it. What the
artifact supports without further runs is that the *hypothesis to test* is mixing, not sample count.

### 3.6 Equilibration

**Cannot be assessed from the artifact.** Equilibration is a statement about the early part of the
series versus the late part; the artifact stores no time ordering at all — not even the two chains
separately. `n_therm = 3000` is recorded as a parameter, and nothing in the record can confirm it
was enough. This is not a defect in the run; it is a defect in what was written down, and it is
listed in §7 and addressed by §8 (E3).

One indirect indication is available and is mildly reassuring: the pooled and single-chain means of
`⟨k_σ⟩` are both finite and physically sensible at every point, and no point shows the pathological
signature of a chain stuck in one order sector (which would show as an order histogram concentrated
on a single bin). All 50 histograms have support well away from the edges.

### 3.7 Covariance between observables

P6-B asks for covariance to be accounted for in derived quantities. The good news is structural:
**`M_loc^2`, `chi_loc`, `D_occ` and `n_σ` are all measured per configuration**, not reconstructed
from separately averaged pieces. `M_loc^2 = l_single/β` uses the cancellation-free
`single_occupation_length` (`src/observables.py:196`), and `chi_loc = ⟨(l_up − l_dn)²⟩/(4β)`
(`:198`) is likewise a per-measurement estimator. So the classic failure mode — forming
`⟨(n_up − n_dn)²⟩` from three separately estimated moments and propagating errors as if independent
— **is not present here**. That is a real and verifiable property of the code, and it is worth
saying because it is the thing P6-B was right to be suspicious of.

The two places where covariance *is* assumed away:

* **`n_d = n_up + n_dn`**, whose stored error is `hypot(err_n_up, err_n_dn)`
  (`src/phase_scan.py`, `_observables_dict`) — naively independent. They are measured on the same
  configurations and are certainly correlated.
* **`C_eff = 4·chi_loc/β`**, stored as a bare float with no error at all (§5).

How much does the `n_d` assumption cost? Not much, on the evidence available. The headline claim is
`n_d(1/2, y) = 1`, and at `x = 0.5` the deviations are 0.95e-4 … 1.35e-3 against reported errors
4.10e-3 … 5.06e-3 — at most **0.30σ**. Even a threefold covariance inflation would leave the
identity satisfied. That is a reassuring bound, not a proof, and the raw series would settle it
(§8, E1).

---

## 4. Statistical uncertainty versus systematic and estimator bias

The distinction P6-B asks for, assessed separately.

### 4.1 The systematic floor, and where it dominates

`h = β/n_τ = 0.15625`. The P4 finite-bath ED ladder measured `D_occ` gaps of
`2.46e-2 → 8.78e-3 → 1.52e-3` at `h = 0.625, 0.3125, 0.15625` — cleanly `O(h)`, leaving ≈ 1.5e-3 at
the production rung, **measured at one point** (`U = 2`, `n = 1`, `D_occ ≈ 0.138`). P5 §6.1 is
scrupulous that this is one point of the grid and not a bound across it; the audit agrees and adds
the comparison it makes possible:

| | count |
|---|---|
| `(point, observable)` pairs with `error < 1.5e-3` | 6 of 175 |
| points with `D_occ` error `< 1.5e-3` (the like-for-like comparison) | 6 of 25 |
| `D_occ` error across the grid | min 3.73e-4, median 1.99e-3, max 1.59e-2 |

So P5 §6.1's claim that "several points of the scan quote Monte Carlo errors below that" is
**verified** — six points, on the observable the ladder measured. At those six the quoted bar is
below the measured systematic, i.e. the map is discretisation-limited there. At the rest it is not.

**Where §6.1 and §6.5 disagree.** §6.5 argues the systematic is the larger term "at most points"
because `τ_int(chi_loc)` "peaks far below 90". §2.3 shows the peak is 186.6 and six points exceed
90. At those six, and at every point where an order observable's error is 0.15–0.27, the Monte
Carlo term is the larger one by orders of magnitude. The correct summary is the weaker one: **the
map is discretisation-limited at some points and statistically limited at others, and which is which
varies across the grid.** That is the version both sections can support together.

### 4.2 Estimator bias — three places, none of them fatal

* **Jackknife over 32 bins for a ratio estimator.** `_weighted` resamples *bin means* rather than
  the raw series and forms the leave-one-out values with a weighted average over the remaining bins
  (`src/observables.py:229-233`). For equal bin counts this is the standard delete-one jackknife;
  the `np.average(..., weights=counts)` makes it unequal-count-safe. It is a defensible estimator,
  and its agreement with the blocking-curve error to within a factor 1.9 across 175 pairs (§2.1) is
  independent evidence that it is not badly biased. **But** with only 32 bins the jackknife has 32
  degrees of freedom, while the series carries `N_eff` down to 9.6 for the order observables — far
  fewer independent samples than bins. **For the order observables the jackknife is resampling
  structure that is not independent**, and its error bar there should be regarded as optimistic.
  This is a concrete, code-level bias risk, and it is testable (E1).
* **`n_d` error via `hypot`.** Zero covariance assumed; bounded above at 0.30σ on the claim it
  supports (§3.7).
* **`C_eff` with no error at all.** Not bias — absence. See §5.

### 4.3 Systematic checks that pass

These are identities, not statistics, and they are the strongest evidence in the audit that the map
is sound despite its error bars:

* **Particle–hole symmetry.** `n_d(1/2, y) = 1` exactly. Measured deviations at `x = 0.5`:
  0.999905, 0.998654, 1.000433, 0.999206, 0.999183 — max deviation 1.35e-3, at most 0.30σ against
  the reported `n_d` errors. An untuned identity reproduced to 0.13 % across a factor of 6 in `y`.
* **The particle–hole move theorem** — `pair_complement/both` acceptance **exactly 1.000** at five
  `x = 0.5` points, against 0.117/0.115 for the single-spin complements. Exact, not approximate.
* **`⟨sign⟩ = 1.000000` and `n_negative_sign = 0` at all 25 points.** For this model a negative
  weight is a bug, never physics (`AGENTS.md`); no negative weight was produced anywhere.
* **`order_covers_zero`** at all 25 points — but see §3.4: it is a single-chain check.

---

## 5. Quantities carrying headline claims that have the weakest uncertainty provenance

Two, and they are the two the crossover story leans on most.

| quantity | what the record stores | what is missing |
|---|---|---|
| `C_eff = 4χ_loc/β` | a bare `float` | error, `τ_int`, `N_eff`, flag — **all of it** |
| `n_d = n_up + n_dn` | `value` and `error` | `error` assumes zero covariance; no `τ_int`, `N_eff` or flag |

`C_eff` is the crossover diagnostic — the quantity whose monotone trend across `y` is the evidence
for the crossover in P5 §5.4 — and in the delivered artifact it has **no uncertainty of any kind**.
A propagated error is trivially available in principle: at `x = 0.5, y = 6`,
`4·err(chi_loc)/β = 9.11e-3` on a value of 0.7683, i.e. ≈ 1.2 %. That the numbers are precise enough
is not in doubt; what is missing is that the file does not let a reader compute it, and the P5
report's "every reading is a 6–14σ monotone trend" was established from a quantity the artifact
stores without the σ.

**Recommendation, and it is a one-line change**: `_observables_dict` should emit `n_d` and `C_eff`
as full `Estimate` style dicts. Both are derived from existing per-measurement series, so
`chi_loc_segments`'s own error already determines `C_eff`'s up to the factor `4/β`; `n_d`'s needs
the joint series. This is the same class of gap as the already-recorded `Estimate.window` /
`.plateau` omission and should be fixed in the same pass — **but not inside P6**, because
constraint 1 freezes the accepted source and P6-B must not change what it is auditing.

---

## 6. Evidence summary

| finding | status | evidence |
|---|---|---|
| 70 flagged pairs, 23/25 points — P5's numbers | **verified** | §1, reproduced exactly |
| 7 observables: 120 pairs, **25/25** points | **new** | §1.1 |
| Flag is branch B (estimator disagreement) for 114/120 | **proved** from `SOKAL_C`, `n` | §1.2 |
| `error == max(err_tau, err_bin)` | **falsified** | 13/175 pairs, §2.1 |
| `χ²=15.28` belongs to `chi_loc`, not `n_up` | **corrected** | §2.2 |
| `τ_int(χ_loc)` "peaks far below 90" | **falsified** — peak 186.6, 6/25 above 90 | §2.3 |
| Two chains null-consistent except `x=1,y=3` | **verified** | 4 vs 5.0 expected, §3.3 |
| Order observables have no cross-chain check | **read from source** | `observables.py:371`, §3.4 |
| Histogram is chain 0; implied chain gaps to 98 % | **inferred**, needs E1 | `phase_scan.py:340`, §3.4 |
| Mixing collapses at strong coupling | **verified** | acceptance table, §3.5 |
| `τ_int` growth is mixing, not sample count | **diagnosis**, needs E2 | §3.5 |
| `C_eff` has no uncertainty; `n_d` assumes zero covariance | **verified** | §5 |
| Equilibration adequate | **unresolved** | not assessable; needs E3 |
| Autocorrelation shape, window, binning curve, `err_tau` | **unresolved** | not serialised; §7 |

---

## 7. What the artifact cannot answer

Stated plainly, per the instruction not to invent uncertainty estimates when the raw data are
absent. The measurement series (`l_up`, `l_dn`, `l_up_dn`, `l_single`, `k_up`, `k_dn`, `sign`) was
never written to disk. Consequently:

| diagnostic | absent because | why it matters |
|---|---|---|
| autocorrelation function `ρ(t)` | not serialised | `τ_int` and its window are summaries; a slow tail is invisible, and that is exactly the flagged regime |
| Sokal window `W` | omitted by `_estimate_dict` | decides which branch of the flag fired (§1.2 bounds it but cannot read it) |
| binning plateau `(b_lo, b_hi)` | omitted by `_estimate_dict` | says whether the blocking curve flattened, or `err_bin` is just its last unconverged point |
| `err_tau` | not serialised | needed for the sign and size of the disagreement |
| per-chain means and errors | **computed** by `observables.py`, **dropped** by the `phase_scan` serialiser | would make §3.4 a read instead of an inference — four floats per observable per point |
| `cov(n_up, n_dn)` | not serialised | the `n_d` error assumes it is zero |
| the series itself | not serialised | blocks independent recomputation and the equilibration check |

The fourth and fifth rows are the ones worth dwelling on: these are quantities the code **already
computes and then discards at write time**. They are not extra Monte Carlo work. The reason they are
missing is a serialiser that emits a subset, not a run that did not measure them.

---

## 8. Recommended targeted experiments

Full design, acceptance criteria and cost in `docs/P6_targeted_experiment_plan.md`. In brief, and
deliberately minimal:

| id | what | why it is the minimum | cost |
|---|---|---|---|
| **E1** | recover the raw series for **5 points** at the identical seeds and sweep counts, via `Sampler.run()` in-process | the series exists and the sampler is deterministic (bitwise-verified in P5-R2), so this is *reading discarded data*, not a new experiment. Settles §3.4, §3.7, §4.2 and the whole of §7 | ≈ 13 min |
| **E2** | at **1 point**, compare `τ_int` under the production move mix versus a reweighted mix (more `insert_remove`) | distinguishes "too few sweeps" from "bad mixing", which is the §3.5 diagnosis | ≈ 10 min |
| **E3** | at **1 point**, compare `n_therm = 3000` versus `30000` | the only equilibration test available | ≈ 6 min |

**Total ≈ 30 minutes on the two permitted workers**, well inside the 20-minute-per-benchmark and
60-minute caps. No full-scan rerun. No sweep count raised as a fix for a discrepancy.

**No experiment enlarges the sampling budget in order to make a number smaller.** E1 adds no
samples at all. E2 varies the move mix, not the count. E3 varies thermalisation. If any of them were
to reveal a genuine statistical shortfall, the remedy would be proposed separately and stated as
statistical.

---

## 9. Is the project ready for P6-C?

**Yes, for E1 only.** E1 is a read of data that was already generated, it is bounded, it has a
falsifiable acceptance criterion (it must reproduce the stored values exactly, or the determinism
claim is wrong and everything else stops), and it gates the audit's largest open finding. E2 and E3
should be authorized together with it but are conditional: E2 is worth running only if E1 confirms
the series recover cleanly, and E3 only if E1 shows a drift.

Ready to proceed on the evidence, with the sequencing in §8 respected.

**Blockers to a stronger P6-B, named rather than left implicit:**

1. **The raw series was never serialised** — the single largest limiter on this audit. It is
   recoverable (§8, E1) but not from the artifact.
2. **`window`, `plateau`, `err_tau`, and the per-chain means are computed and discarded** by
   `_estimate_dict` / the `chi2_over_chains` serialiser. A one-place fix, frozen out of P6 by
   constraint 1, and the reason §1.2's decomposition had to be a bound rather than a read.
3. **`C_eff` and `n_d` are stored without the uncertainty their headline role requires** (§5).

None of these three is a physics problem. All three are provenance problems in the record, and the
second and third are fixable without re-running anything.
