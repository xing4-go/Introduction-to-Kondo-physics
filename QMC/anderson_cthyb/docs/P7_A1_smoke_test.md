# P7-A1 — Controlled smoke test (authorization §7, gate G7)

**Stage:** P7-A1 — continuous-bath, continuous-time CT-HYB implementation.
**Authorization item discharged here:** §7 (controlled smoke test at one parameter point).
**Gate discharged here:** G7 (smoke test runs without numerical or statistical pathologies).
**Verdict:** **FAIL** — seven of nine sub-gates pass; **G7d** (`both k0 sectors visited`) and **G7e**
(`sector transitions observed`) **FAIL**. Both failures are on the `full` sector only.

**The recorded decision is FAIL and it stands.** No threshold was relaxed after the result was seen,
and no sweep count was changed in response to it. The first identifiable divergence and its cause
are in §4.

**Artifacts**

| Artifact | sha256 (first 16) | Role |
|---|---|---|
| `config/p7a1_smoke.json` | `35e76f1a42f637d3` | pre-registered design, **written before the run, not edited after** |
| `tools/p7a1_smoke.py` | `a0208c519e78e79e` | the recorded instrument |
| `results/p7a1_smoke.json` | `30ef0e2097cd0aab` | the gate record |
| `results/p7a1_smoke_chains.npz` | `f0463a55a6d482b1` | the retained per-measurement record (32 000 measurements) |

The four digests above are the values of these files at the time this document was written; the
manifest is the authority and carries the full 64 characters. Note that the two *result* files are
identifiable as post-run artifacts while `config/p7a1_smoke.json` is a pre-run one — the manifest
records both, and only the config's hash was fixed before sampling began.

---

## 0. What this smoke test is, and what it is not

The authorization is explicit and the distinction governs how the FAIL below should be read:

> This smoke test establishes that the new implementation runs and produces internally consistent
> data. **It is not production certification.**

So this document answers "does the thing run and is it internally consistent", not "is the physics
right". §11 Q6 asks whether the smoke test passes, and the answer is **no**. §11 Q4 (can the new
solver reach the relevant configuration sectors) is answered **partially** — see §4.

A second boundary matters for reading §4. The authorization's §7 launch condition is that the smoke
test run *only after V1–V7 and V10 pass*. It did: `preconditions.pass = true`,
`returncode = 0` (§2). Nothing in G7d/G7e contradicts any of V1–V10.

---

## 1. The point, the exposure, and the budget

The configuration is `config/p7a1_smoke.json`, unchanged since it was pre-registered:

| | |
|---|---|
| Bath | `continuous_flat`, `time_domain = "continuous"` |
| `X = ε_d/U` | `0.0` |
| `Y = Γ/U` | `1/6` |
| `ε_d`, `U`, `Γ`, `D`, `β` | `0.0`, `6.0`, `1.0`, `10.0`, `10.0` |
| `n_bath`, `n_tau`, `h` | `null`, `null`, `null` |
| `tau_prop`, `cache_nodes` | `1.25`, `4096` |
| `shift_amplitude`, `p_complement` | `1.25`, `0.25` |
| Seeds | `20261013`, `20261014`, `20261015`, `20261016` |
| `n_therm`, `n_meas`, `measure_every` | `3000`, `8000`, `2` |
| `workers`, `keep_configs` | `1`, `false` |

`n_bath = n_tau = h = None` is the load-bearing provenance line: **no finite bath orbital set exists
in this run**. `no_finite_bath_substitution` records `eps_k_is_none: true`, `v_k_is_none: true`,
`kernel: "TauCache(Hybridization(beta=10, Gamma=1, D=10).tau, n_tau=4096)"`. The authorization's §1
prohibition ("The bath must not be approximated by a finite set of physical orbitals in the
production solver") is therefore satisfied structurally, not by assertion.

**Exposure and budget:**

| Quantity | Value |
|---|---|
| Sweeps per chain | `3000 + 8000 × 2 = 19 000` |
| Sweeps after thermalisation, per chain (as recorded) | `15 998` |
| Aggregate sampler wall clock | **`684.96 s`** of the `1200 s` cap (G7i PASS) |
| Per-chain wall clock | `168.13`, `175.63`, `172.72`, `168.48` s |
| Total tool wall clock (incl. the precondition suite) | `1513.84 s` |
| Retained raw measurements | `32 000` |

The recorded `sweeps_after_thermalisation` is `15 998`, not the designed `16 000`; a two-sweep
difference in `Sampler.run`'s measurement loop. It is recorded here because the number in the file
and the number in the design differ, and a reader comparing them should not have to guess which is
authoritative. It affects nothing measurable at this exposure.

---

## 2. The preconditions, and what actually passed

`config/p7a1_smoke.json` makes V1–V7/V10 a precondition, so `gate_preconditions()` ran
`tests/test_p7a1_kernel.py`, `tests/test_p7a1_proposals.py`, `tests/test_p7a1_geometry.py` and
`tests/test_p7a1_regression.py` in a subprocess before any sampling:

```
preconditions.pass         True
preconditions.returncode   0
preconditions.wall_seconds 827.92
```

**The PASS rests on the exit code.** The `summary_line` field recorded beside it reads

```
  File "<frozen runpy>", line 198 in _run_module_as_main
```

which is the tail of pytest's `faulthandler` dump of the `gmpy2` import failure, **not** a pytest
summary line — `gate_preconditions()` takes the last line of combined output, and on this host the
last line is that traceback. This is an instrument blemish, recorded rather than papered over: a
reader who takes `summary_line` at face value would read a traceback as the test result. The
artifact that carries a *real* summary line is `results/p7a1_regression_tests.txt`
(`tools/p7a1_regression.py`, which fails outright if no summary line is present). The 827.92 s is
also the honest cost of that precondition suite on the pure-Python `mpmath` backend, and it is why
the recorded run needs a long wall clock despite only 685 s of sampling.

---

## 3. The gate table

Straight from `results/p7a1_smoke.json`.

| Gate | Meaning | Recorded value | Verdict |
|---|---|---|---|
| **G7a** | `⟨sign⟩ = 1` per chain, no negative weight | per chain `[1.0, 1.0, 1.0, 1.0]`, `n_negative 0` | **PASS** |
| **G7b** | no NaN/Inf in any retained array | `true` | **PASS** |
| **G7c** | every recorded move fires, ≥ 6 streams | 9 streams, all `accepted > 0` | **PASS** |
| **G7d** | empty **and** full sectors both visited, per spin | `{"up": false, "dn": false}` | **FAIL** |
| **G7e** | both `k=0` sectors reachable from/returning to partial | `full->partial 0`, `partial->full 0` (both spins) | **FAIL** |
| **G7f** | `\|⟨n↑⟩ − ⟨n↓⟩\| < 4` combined binned σ at `h = 0` | `n_gap 0.012845`, `n_sigma 0.003861`, `n_z 3.3269` | **PASS** |
| **G7g** | binned error > 0, `τ_int` finite, for `n↑`, `n↓`, `M_loc²` | all `status OK`, `τ_int` 7.60 / 7.82 / 3.37 | **PASS** |
| **G7h** | `⟨l_single⟩/β = ⟨l↑+l↓−2l↑↓⟩/β`, `M_loc² ∈ [0,1]` | `gap 0.0`, `M_loc² 0.474801`, `in_range true` | **PASS** |
| **G7i** | aggregate sampler wall clock ≤ 1200 s | `684.96 s` | **PASS** |

`G7c` deserves a sentence because the reduced-exposure probe that preceded this run **failed** it:
in the probe, `pair_complement:both` accepted 0 of 108 proposals. At the pre-registered exposure it
accepted **4 of 5416** (`rate 7.3855e-4`). So the probe's zero was an exposure artefact of a
deliberately tiny run, and G7c passes here. The very small value of that rate is not an artefact —
see §4.2.

`G7f` **passes at `n_z = 3.33` against a threshold of 4.0**, which is close enough that it must be
carried forward rather than cited as a clean symmetry result. See §6.2.

---

## 4. The failure: G7d and G7e

### 4.1 The first identifiable divergence

The two failing gates are the two clauses that require the **`full`** sector — the state
`n_σ(τ) ≡ 1` for all τ, stored as `SpinConfig.occupied(β)` (`k = 0`, `full = True`). The measured
sector table over all 32 000 measurements is:

| spin | `empty` | `partial` | `full` |
|---|---|---|---|
| up | 27 (`0.0844 %`) | 31 973 (`99.916 %`) | **0** |
| dn | 59 (`0.1844 %`) | 31 941 (`99.816 %`) | **0** |

and the transitions, counted within each chain and never across the join:

```
up:  empty->partial 19   partial->empty 19   partial->full 0   full->partial 0
dn:  empty->partial 46   partial->empty 46   partial->full 0   full->partial 0
```

**The `empty` sector is both entered and left** — 19 and 46 times per spin, and the entry and exit
counts balance exactly, as they must. So `k = 0` is not absorbing, insertion/removal reach it, and
the *structural* half of the P6-E2-F concern (a spin stuck at `k = 0`) is **not** present. The
failure is entirely about the `full` sector.

### 4.2 The cause: `full` is not rare here, it is exponentially suppressed, and the gate presupposes
a symmetry this point does not have

`full` is reachable by exactly one route. `src/segments.py::SpinConfig.complement` documents it:

> It is what makes the `k = 0, n_sigma == 1` sector reachable — under insertion/removal alone a fully
> occupied spin has no gap to insert into and no kink pair to remove, so it would be an absorbing
> state.

A grep confirms no other constructor of `full=True` exists in `src/`. So `full` is entered only when
the chain is in `empty` at a sweep where the `p_complement`-gated branch fires **and** the
complement proposal is accepted. `SplitMergeSampler.sweep` gates that branch on
`rng.random() < p_complement` with **no sector condition**, so the proposal really is made from
`empty` — nothing excludes it structurally.

The acceptance of `empty → full` is `min(1, w(full, ↓C)/w(empty, ↓C))` for the same other-spin
configuration `C`, and the weight ratio is exactly `e^{−U l_other}`: with `ε_d = 0` the `ε_d` term is
identical, both sectors have `k = 0` and therefore hybridisation determinant `1`, and the only
difference is that in `full` the **other** spin's segments each pay the interaction `U` over their
whole length. This is measurable directly on the retained raw record:

```
⟨exp(−U · l_dn)⟩ = 1.629e-02        ⟨exp(−U · l_up)⟩ = 1.334e-02
```

So the `empty → full` acceptance is **≈ 1–2 %**, not zero. With ≈ 27 (`up`) and ≈ 59 (`dn`) `empty`
visits, each exposed to a `p_complement = 0.25` branch over consecutive sweeps, the expected number
of `full` visits in this run is

```
27 × ~0.3 × 1.6e-2  +  59 × ~0.3 × 1.3e-2  ≈  0.36
```

**Observing zero when 0.36 is expected has probability ≈ 0.70.** The zero is unremarkable. G7d/G7e
fail because the criterion is a coverage criterion with **power ≈ 0.3 at this exposure**, not because
the sampler cannot reach the sector.

Why is the ratio ≈ 1.6 % and not ≈ 1? Because **the smoke point is far from particle–hole symmetry**.
The PH-symmetric point is `X = ε_d/U = −1/2`; `X = 0` is one of the two most PH-asymmetric points in
the P5/P6 production cell set (`X ∈ {0, −0.25, −0.5, −1}`), and it is asymmetric in the direction
that suppresses `full` and favours `empty`. Two independent measurements in this very run say the
same thing without being asked:

- `pair_complement:both` accepted **4 of 5416** (`7.39e-4`) — a double complement, whose acceptance
  is `min(1, w(K²C)/w(C))`, is essentially always rejected;
- `complement:up` / `complement:dn` accepted `327/5185` / `306/5337` (≈ 6 %), and every accepted one
  moved `partial → partial`, since complement preserves `k` and `k ≈ 7` here.

The P6-E2-F bottleneck this gate was written to detect occurred at a **different point** — a
`full`-dominant cell — which is precisely where the `full` sector carries O(1) weight. The criterion
was transplanted from there to an `empty`-dominant cell without re-deriving its premise. **That is
the first identifiable divergence: the gate criterion, not the sampler.**

### 4.3 What is therefore *not* established, and what would establish it

- **Not established:** that the continuum sampler, started from equilibrium at this point, reaches
  `full` within any finite exposure. The run shows only that the expected count here is ≈ 0.36.
- **Not established:** that the continuum sampler can *leave* `full`. This was never exercised. It is
  established **structurally** by G4c (`M1` at `full`: 0 valid steps, invalid mass exactly 1.0;
  `M4` at `full`: 4032 valid steps, invalid mass exactly 0.5) and by `K` mapping `full ↔ empty`, but
  not *empirically* on the continuum.
- **What would establish both:** a point where `full` carries O(1) weight (`X → −1`, where
  `w(full)/w(empty) = e^{β|ε_d| − U l_other} ≫ 1`), or a targeted reachability test that seeds the
  chain at `full` and measures the exit. Both are **outside the authorization** (§7 forbids a
  parameter scan; §8 caps the sampling budget) and neither was performed.

**No re-run was attempted.** AGENTS.md permits more sweeps for a shortfall "only if the shortfall is
stated as statistical". It is stated as statistical — power ≈ 0.3 — but §8 forbids raising sweeps to
obtain favourable statistics and §7 fixes this as a small run, so the FAIL is reported as recorded.

---

## 5. The sizing discrepancy: the pre-registered cost model does not hold

This is recorded rather than acted on. `config/p7a1_smoke.json` was **not** edited.

| | Pre-registered | Measured |
|---|---|---|
| per-sweep cost | `2.5 ms` | `684.96 s / 76 000 sweeps = 9.01 ms` |
| implied aggregate | `190 s` | `684.96 s` |
| ratio | — | **3.6×** |

The pre-registration's own note explains where 2.5 ms came from: "400 measurements with
`measure_every = 1` at this exact point took 1.01 s wall". Two facts about that measurement are now
visible and neither was knowable then:

1. **The cost is not constant in the configuration.** The first 400 sweeps are the thermalisation
   transient, when the chain is still climbing from `k ≈ 0` toward `⟨k⟩ ≈ 7`; the per-sweep cost
   grows with the configuration size.
2. **Per-chain cost is not reproducible from a short run even between identical chains.** In the
   reduced-exposure probe that preceded this run, two chains of *identical length* took `1.84 s` and
   `8.16 s` — a 4.4× spread. Whatever the cause, a single short timing run is not a valid instrument
   for sizing this sampler, and the 3.6× run-to-estimate ratio is the evidence.

The consequence is concrete and belongs to P7-C, not here: **a production design sized from a short
timing run will be mis-sized by a factor of several.** Fact (2) is stated as an observation; it is not
diagnosed in this document and no cause for the 4.4× spread is claimed.

The run still passed G7i (684.96 s of 1200 s, 57 % of the cap). Had the aggregate estimate been the
only guard, the run would have been launched with a false belief about its margin.

---

## 6. The data

### 6.1 Observables

Pooled over 4 chains × 8000 measurements; errors are binned (`n_bins = 32`), never iid.

| Observable | Value ± error | `τ_int` | `binning_error` | `N_eff` |
|---|---|---|---|---|
| `n_up` | `0.265288 ± 0.002783` | `7.603` | `0.003214` | `2104.5` |
| `n_dn` | `0.252443 ± 0.002676` | `7.819` | `0.003180` | `2046.4` |
| `n_d = n_up + n_dn` | `0.517731` | — | — | — |
| `D_occ` | `0.0214651 ± 0.00022768` | `1.493` | `0.0002081` | `10713.8` |
| `M_loc²` | `0.474801 ± 0.0022732` | `3.369` | `0.0019104` | `4749.6` |
| `chi_loc` (segments) | `0.190330 ± 0.0050666` | `4.953` | `0.0043893` | `3230.5` |
| `order_up` `⟨k↑⟩` | `6.981 ± 0.050696` | `9.299` | `0.053956` | `1720.5` |
| `order_dn` `⟨k↓⟩` | `6.92159 ± 0.067209` | `9.539` | `0.063925` | `1677.3` |
| `⟨sign⟩` | `1.0 ± 0.0` | `0.5` | `0.0` | `32000` |

`⟨sign⟩ = 1.0` exactly, `n_negative_sign = 0` on every chain, and no NaN/Inf anywhere: the sign
problem is absent, as it must be for this model, and AGENTS.md's "`⟨sign⟩ < 1` means a bug" is not
triggered.

`n_d = 0.5177` is the half-filled value expected at `ε_d = 0`; `M_loc² = 0.4748` and
`D_occ = 0.0215` are the correlated-impurity values at `U/Γ = 6`.

**Chain-to-chain consistency** (`chi2_over_chains`, 3 dof):

| Observable | `χ²` ratio | `p` |
|---|---|---|
| `n_up` | `0.285` | `0.836` |
| `D_occ` | `1.349` | `0.256` |
| `M_loc²` | `2.361` | `0.069` |
| `chi_loc` | `1.330` | `0.263` |

No chain disagrees with the others at 4 chains. This is **not** a discharge of the P7-A0 plan's
**V10** (statistical convergence / independent-chain consistency), which requires `m = 32
chains/arm`; 4 chains is one eighth of that, and §7 asks only for "at least two".

### 6.2 The spin offset — the most important carried-forward discrepancy

```
n_up − n_dn = +0.012845 ± 0.003861      n_z = 3.3269   (G7f threshold 4.0)
```

G7f **passes**, so this is not a validation failure, and it is reported here rather than buried
because it is the single largest unexplained quantity in the run. Three things about it:

1. **It is not a fluctuation across chains in sign.** Computing per chain from the retained record
   (8000 measurements each, chain boundaries in the order of `seeds`):

   | chain | seed | `n_up` | `n_dn` | gap | naive `z` |
   |---|---|---|---|---|---|
   | 0 | 20261013 | `0.26629` | `0.24425` | `+0.02204` | `9.06` |
   | 1 | 20261014 | `0.26180` | `0.25270` | `+0.00910` | `3.70` |
   | 2 | 20261015 | `0.27037` | `0.25165` | `+0.01872` | `7.71` |
   | 3 | 20261016 | `0.26270` | `0.26117` | `+0.00153` | `0.60` |

   **All four chains have `n_up > n_dn`.** The naive `z` values use un-corrected iid errors and are
   inflated; the binned `n_z = 3.33` is the number to compare to the threshold. Under the null the
   sign consistency of 4/4 has probability `1/8 = 0.125` — not significant at 4 chains.

2. **It is not new.** P6-K recorded "Arm E carries an un-failing positive spin offset at all three
   rungs" and P6-L2 carried the same observation forward. This is the same signature in a different
   solver and a different time domain, which makes it *more* interesting, not less.

3. **It is not resolved, and the smoke test cannot resolve it.** 4 chains with pooled `τ_int ≈ 7.6`
   measurements cannot separate a `+3.3σ` offset from a fluctuation, and §8 forbids buying the
   separation with sweeps. A structural candidate exists and is unverified: `SplitMergeSampler.sweep`
   updates `up` before `dn` in every move (`for spin in SPINS` four times per sweep), so the `dn`
   spin always sees the `up` spin's freshly updated configuration and the `up` spin never does. That
   is a plausible sequential-update ordering bias and it is exactly the kind of thing that produces a
   small *sign-consistent* offset. **It is stated as a candidate, not as a diagnosis.**

   Whatever the cause, if it survives P7-A2 it is a systematic on `M_loc²` at the level of a few
   tenths of a percent, and it must be settled before the map's error bars can be trusted.

### 6.3 Acceptance statistics

Pooled over 4 chains. `rate = accepted/proposed` (excluding void proposals); `rate_incl_void`
includes them.

| Move : spin | attempted | proposed | accepted | rate | rate incl. void |
|---|---|---|---|---|---|
| `insert_remove:up` | 191 976 | 131 200 | 52 571 | `0.4007` | `0.2738` |
| `insert_remove:dn` | 191 976 | 131 819 | 53 262 | `0.4041` | `0.2774` |
| `shift:up` | 63 992 | 27 361 | 16 671 | `0.6093` | `0.2605` |
| `shift:dn` | 63 992 | 27 587 | 16 592 | `0.6014` | `0.2593` |
| `complement:up` | 5 185 | 5 185 | 327 | `0.0631` | `0.0631` |
| `complement:dn` | 5 337 | 5 337 | 306 | `0.0573` | `0.0573` |
| `pair_complement:both` | 5 416 | 5 416 | 4 | `7.386e-4` | `7.386e-4` |
| `split_merge:up` | 63 992 | 34 379 | 4 800 | `0.1396` | `0.0750` |
| `split_merge:dn` | 63 992 | 34 107 | 4 383 | `0.1285` | `0.0685` |

Nine streams, all firing (G7c). The `void` column is not a defect: it is the exactly-known
self-loop mass — at `k = 0` the whole removal branch is void, and at `full` the whole insertion
branch is void — and it is why `rate_incl_void` is reported beside `rate` rather than instead of it.
`insert_remove` and `split_merge` carry the load at `≈ 0.40` and `≈ 0.13`; the complement family is
a rare-event move at this point by the physics of §4.2.

The move-mix is also worth reading as a diagnostic in its own right: `split_merge` is accepted
`4 800 + 4 383 = 9 183` times, so M4 — the P6-E2-F fix — is **live** in the continuous-time solver,
not inert.

---

## 7. Gaps in the retained record, and other instrument blemishes

Recorded because §7 asks for "raw chain-level measurements retained" and the retention is partial.

1. **The order arrays are not retained.** `results/p7a1_smoke_chains.npz` holds exactly
   `l_up`, `l_dn`, `l_up_dn`, `l_single`, `sign`, `seeds` (32 000 each). It does **not** hold `k_up`
   or `k_dn`. The sector table of §4.1 therefore **cannot be recomputed from the retained record**,
   even though the sector diagnostic is one of the two diagnostics §7 names explicitly. Everything in
   §4.2 *was* recomputable (it uses `l_dn`, `l_up`), which is how the root cause was pinned down at
   all — but only by luck of which arrays were kept.
2. **`preconditions.summary_line` is a faulthandler traceback**, not a pytest summary (§2). The
   verdict rests on `returncode == 0`.
3. **`keep_configs = false`**, so no configuration was retained. The `full`-reachability question of
   §4.3 cannot be answered post hoc from this run.
4. **`wall_seconds = 1513.84`** for the tool, of which `827.92 s` is the precondition suite and
   `684.96 s` is sampling. The two are reported separately so neither is mistaken for the other, and
   only the second counts against the §8 sampler budget.
5. **The environment caveat applies as everywhere in this stage**: `mpmath` runs on its pure-Python
   `libmp` backend because `import gmpy2` fails with `0xc0000139`
   (`STATUS_ENTRYPOINT_NOT_FOUND`). This is a speed effect only, and it is why the precondition suite
   costs 828 s.

---

## 8. Known limitations

1. **G7 is FAIL.** Two of nine sub-gates fail, both on the `full` sector, and the recorded decision
   is FAIL. §4 gives the cause; this document does not overturn the verdict.
2. **The smoke test is not production certification** (authorization §7), and passing all of G7
   would not have made it so.
3. **Plan V10 is not discharged.** 4 chains against a required `m = 32`. The chain-consistency
   `χ²` values of §6.1 have low power and are reported as such.
4. **Plan V9 remains BLOCKED.** No interacting continuum reference exists for this solver; the
   `U = 0` and atomic-limit checks of §6 (V9 of the authorization) do not substitute for it, and the
   authorization says so explicitly.
5. **The `full` sector was never entered, so its exit dynamics were never exercised** on the
   continuum (§4.3). This is a genuine coverage gap, not merely a gate technicality.
6. **The spin offset of §6.2 is unexplained** and passes its gate only because the gate is 4σ.
7. **The cost model is not predictive** (§5), by 3.6×, with a 4.4× spread between identically
   sized chains in the probe.
8. **The retained record cannot reproduce the sector diagnostic** (§7.1).

---

## 9. Decision

**G7 FAIL.** Seven of nine sub-gates pass; `G7d_both_k0_sectors_visited` and
`G7e_sector_transitions_observed` fail on the `full` sector for both spins.

**First identifiable divergence:** the gate criteria G7d/G7e require the `full` sector to be visited
at a point where the `empty → full` acceptance is `≈ 1.6 %` (measured: `⟨e^{−U l_other}⟩ = 1.63e-2`
for `dn`, `1.33e-2` for `up`) and only `≈ 27`/`59` `empty` visits occur, giving an expected count of
`≈ 0.36`. The criteria were written for the P6-E2-F point, where `full` carries O(1) weight, and this
point is close to maximally far from particle–hole symmetry instead. **The sampler is not implicated:
`empty` is entered and left symmetrically, `k = 0` is not absorbing, M4 is live (`9 183` accepted
`split_merge` moves), and the `full`-sector support and exit are established structurally by G4c.**

**No threshold was relaxed and no sweep count was changed in response.**

The P7-A0 V9 interacting continuum reference remains **BLOCKED**; nothing in this document addresses
it.
