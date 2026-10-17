# P7-A0 §7/§8 — Decision report: continuous-bath, continuous-time CT-HYB

**Document 5 of 5.** This is the decision gate. It answers the nine questions of §8, prices the
implementation, states what remains unknown, and ends the stage.

Evidence: `results/p7a0_audit.json`, seven blocks A–G, produced by `tools/p7a0_audit.py`.
Supporting documents: `P7_A0_continuous_bath_design.md` (1), `P7_A0_continuous_time_updates.md` (2),
`P7_A0_validation_plan.md` (3), `P7_A0_migration_plan.md` (4).

**Nothing in this stage was implemented.** No file under `src/` was modified. No Monte Carlo
sampling was performed (`"sampling_performed": false`). No P5/P6 baseline artifact was touched.
No file was written into any P5/P6 results path.

---

## 0. What kind of evidence this is

The nine questions below are answered from three kinds of evidence, and they are kept apart because
they carry different weight:

| Kind | What it can establish | Where |
|---|---|---|
| **Mechanical source scan** | what the code *references* | block A (9 components, 525 lines, 55 token hits); block E determinant scan |
| **Exact identity, evaluated** | what the code *produces*, against a closed form | block B (11 identities); block C (exact enumeration); block D (400 configs); block E (`l_single`) |
| **Timing** | what it *costs* | block B cost; block G full weight evaluation |

A source scan alone cannot answer "does the determinant accept continuous times" — only running it
can. Block E does both: `hybridization_matrix` is evaluated at `s = (0.13, 2.71, 5.55)`,
`e = (1.02, 3.33, 9.87)`, which are **not** multiples of any `h`, with the real continuous kernel,
and returns a finite `3x3` matrix with `sgn det = +1`.

---

## 1. Q1 — Can the existing determinant engine accept a continuous bath kernel without structural
changes?

**YES. No change of any kind.**

* `hybridization_matrix(delta, s, e)` (block E). Its source contains **no** `n_tau`, `is_lattice`,
  `eps_k`, `V_k`, `h` or `Grid`. The control token `beta` *is* present, which is what a working scan
  should report — `beta` is a physical parameter, and a scan that found it absent would be broken.
* The kernel enters as an opaque callable and the times as plain float arrays. There is no lattice
  reference to remove.
* **Runtime demonstration, not inference.** The matrix was built at off-lattice times with the
  continuous kernel: `example_is_off_lattice = true`, `example_all_finite = true`,
  `log|det| = -2.1098023939`, `sign = +1.0`.
* `WeightModel.log_weight` returns `(log_abs, sign)` and never inspects the kernel's provenance.

The one thing the engine *does* require of the kernel is antiperiodic wrapping, which
`Hybridization._wrap` already provides and which §2.2 of document 1 verifies to `2.798e-14`.

---

## 2. Q2 — Which update proposals require mathematical changes?

**None of the five `step()` methods. Two proposal *densities* must be swapped, and one
`transitions()` table cannot exist.**

The static scan (block A) attributes every lattice token to a specific method:

| Component | lattice-token lines | where they are | `step()` clean? |
|---|---|---|---|
| `Grid` | 22 / 73 | throughout — **it is the dual-mode dispatcher** | n/a (it *is* the switch) |
| `UniformLength` | 10 / 27 | the class body — it is the lattice law | n/a (replaced by `TruncatedExponential`, 0 tokens) |
| `lattice_kernel` | 9 / 29 | `rint`, bounds check, table | n/a (not used in the continuum) |
| `InsertRemoveMove` (M1) | 9 / 123 | **all** in `_insert_proposals` + `transitions` | **yes** (`step` at rel. 94–125: zero hits) |
| `ShiftMove` (M2) | 2 / 62 | `__init__` guard + `transitions` | **yes** |
| `ComplementMove` (M3) | 0 / 17 | — | **yes** |
| `PairComplementMove` (M5) | 0 / 57 | — | **yes** |
| `SplitMergeMove` (M4) | 3 / 113 | `_insert_proposals` + `transitions` | **yes** |

So the mathematics that changes is:

1. **The length law.** `UniformLength.pdf = 1/(beta - h)` — a density whose `h`-discretisation gives
   the `1/(n_tau - 1)` mass of the lattice — becomes `TruncatedExponential`, a genuine continuum
   density with exact inverse-CDF sampling. It already exists and already has zero lattice tokens.
2. **The acceptance ratio, in its density form.** `log_q_forward = log(1/2) + log_position_density
   + log_pdf(l)` and `log_q_reverse = log(1/2) - log(k+1)` are written **identically** in both
   regimes (document 2 §4). The `(k+1)` is a probability over the mixture of `k+1` point masses, not
   a Jacobian; the measure is Lebesgue in the continuum and counting-with-cell-volume in the
   lattice, and no `2k log h` term appears in `rho` in either.
3. **`transitions()` cannot be built.** It enumerates a finite state space; in the continuum that
   space is uncountable. This is an **instrument** loss, not a mathematics loss: the accepted D2
   test (block F: `D2 keys on lattice bit strings via N_TAU: True`) has no continuum counterpart.
   Document 3 §3 replaces it with an analytic term-by-term proof plus statistical stationarity.

**The claim that continuous time buys a large acceptance improvement is FALSE, and the audit says
so.** The invalid-proposal mass (block C), measured with the *same* length law in both regimes so
that the difference is the time discretisation and nothing else:

| probe | M1 up @ `n_tau=128` | M1 up, continuum | M4 up @ 128 | M4 up, continuum |
|---|---|---|---|---|
| two short segments | `0.18084` | `0.17496` | `0.42627` | `0.42089` |
| up sector full | `1.00000` | `1.00000` | `0.50000` | `0.50000` |

The recoverable slack is **0.6 % (M1) / 1.3 % (M4)** of proposals at `n_tau = 128`; the dominant
invalid mass — intervals landing on occupied time — is irreducible and regime-independent. The case
for continuous time is **physical, not algorithmic**: it removes a model error in `Delta(tau)` of
12 % max / 7.4 % rms at `n_bath = 4` that no internal gate can see, because sampler and oracle share
it.

An earlier version of this comparison was **confounded** — it set lattice `UniformLength` (mean
`beta/2 = 5`) against continuum `TruncatedExponential(tau_prop = 1)` (mean `~1`) and reported a
spurious factor of two. It was retracted and replaced by the matched law above (document 2 §3.4).

---

## 3. Q3 — Can M4 `split_merge` be generalised to continuous time preserving detailed balance?

**YES**, with a proof that does **not** rely on the tempting (and false) shortcut.

M4 is the insert/remove move conjugated by the complement involution `K`:

```
      split(C; s, l) = K( K(C).with_inserted(s, l) ),      merge(C; j) = K( K(C).with_removed(j) )
```

* **Level sets.** `K` is a bijection between `{k segments}` and `{k gaps}`; it maps "insert into a
  gap of `K(C)`" onto "split a segment of `C`" exactly. The implementation reuses
  `self._m1._insert_proposals(sector.complement())` so the two geometries cannot drift.
* **Jacobian.** `|det DK| = 1` because `K` is an involution of the coordinate map. Measured over 400
  configurations: `|det DK| in [0.999999997, 1.000000002]`, zero dropped.
* **Acceptance ratios** are identical in form to M1's,
  `A = min(1, [rho(C')/rho(C)] * q(C'->C) / q(C->C'))`, and the `(k+1)` sits in the reverse density
  in both regimes.

**The false shortcut, stated so it is not used later.** It is tempting to argue "M4 = M1 on the
complement, and the complement leaves the weight invariant". `rho(K(C)) != rho(C)`: `K` flips the
occupation, which changes `l_{up ∩ dn}` — the interaction — and the determinant. The proof therefore
comes from term-by-term detailed balance on `split`/`merge` directly, not from the invariance of the
weight. Any future re-derivation that starts from invariance is starting from a false premise.

**Two bit-level caveats, both measured, both requiring an implementation rule:**

1. `K ∘ K = id` holds **structurally** on all 400 configurations but **bitwise** on only 8.
   `SpinConfig.__eq__`/`__hash__` are exact, and the residual is `2.665e-15 = 2.66e-04` of
   `KINK_TOLERANCE * beta`. **Rule: any state key that must survive a round trip through `K` uses
   `KINK_TOLERANCE`, never `__eq__`/`__hash__`.** This is a live hazard for the continuum map's
   caching, not a cosmetic one.
2. **M4 remains necessary and generalises for free.** With M1 alone the `full` sector is absorbing in
   **both** regimes (invalid mass exactly `1.000000`); M4's is exactly `0.500000` in both, with the
   split branch fully valid. The `k_sigma = 0` sector is reached only through `K`-type proposals in
   either time domain, so the accessibility argument of the accepted record transfers unchanged.

---

## 4. Q4 — What is the minimum safe implementation path?

**One new dataclass, two construction sites, one record schema.** It is small because the
architecture was built continuous-first and the lattice is the approximation.

| # | Site | Change | Risk if done carelessly |
|---|---|---|---|
| 1 | `src/phase_scan.py::build_model` (line 282) | dispatch on `bath_type`: `lattice_kernel(tau_discrete(...))` **as today**, or `TauCache(hyb, cache_nodes)` | an `else:`/default silently swaps the physical model |
| 2 | `src/phase_scan.py::run_point` (line 302) | dispatch on `time_domain`: `Grid(beta, n_tau)` + `UniformLength` **as today**, or `Grid(beta)` + `TruncatedExponential(beta, tau_prop)` | — |
| 3 | `ScanConfig` | add the two discriminators + `ModelSpec`; **derive** `kernel`/`bath` strings and `h` from the same fields the construction used | today `as_dict` hardcodes `kernel = "lattice_kernel(...)"` and `bath = f"flat_band_discretisation(...)"` as **literals true only of the finite-bath path**, and computes `h = beta / n_tau` — meaningless in the continuum. A continuous run reusing this would emit a record that *claims a lattice kernel and a discretised bath*. |

`ModelSpec.__post_init__` enforces the cross-field rules that make accidental mixing impossible:
`n_bath` may be non-`None` **iff** `bath_type == "finite_discrete"`; `n_tau` may be non-`None`
**iff** `time_domain == "lattice"`; `tau_prop` may be non-`None` **iff** `time_domain ==
"continuous"`. `n_bath = None` for a continuous bath is load-bearing: it makes a stray
`flat_band_discretisation(D, gamma, None)` fail loudly instead of quietly discretising the thing
that was supposed to be continuous.

No new update, no new determinant, no new weight, no new move. `src/determinant.py`,
`src/local_weight.py`, `src/segments.py`, `src/sampler.py`, the five `step()` methods and
`tools/p6_e2f_updates.py` are untouched.

**The stage ordering is not optional.** The `ModelSpec` schema (3) is a *precondition* of the first
continuous run, not a follow-up: a run whose records cannot state their own model cannot be pooled or
audited afterwards, and there is no way to repair that after the fact.

---

## 5. Q5 — Which exact limits and reference calculations will validate the new solver?

Ten tests, V1–V10, with references, pass criteria and replacement instruments in document 3 §2.
Nine of the ten have a usable reference **today**. The classes are:

1. **Exact analytic identities of `Delta`** (V1). Already evaluated in this stage: endpoint
   `Delta(0+) = -Gamma D / pi` bit-exact at every `beta` in `{5,10,20,50,100,1000,10000}`
   (max deviation `0.000e+00`); antiperiodicity `2.798e-14`; `Delta(tau) = Delta(beta - tau)`
   `1.199e-14`; three independent quadrature routes agreeing to `2.016e-16`; the short-time law
   `Delta = -Gamma D/pi + (Gamma/pi)(D^2/2) tau` to residual `8.882e-16`; `Re Delta(i omega) = 0.0`
   **exactly** over `omega = ±1..400`.
2. **Exact combinatorial identities of the updates** (V2–V4). The invalid-mass restatement agrees
   with the accepted `transitions()` enumeration to `diff = 0.00e+00` at `n_tau = 48` in both cells,
   both spins, both moves.
3. **Internal consistency of the estimator** (V5–V8). `l_single = l_up + l_dn - 2 l_up_dn` to
   `3.553e-15` over 300 configurations covering all 16 `(k_up, k_dn)` pairs with `k <= 4`, with
   `uses_measurement_grid = false`.
4. **An external solver** (V9) — **and this is where the plan is blocked.**
5. **Statistical convergence** (V10) — inherits the frozen `M1'`/`M2'` machinery, `m >= 32` chains.

**The four-level ED oracle is excluded by §5 of the authorization, and this stage adds a
quantitative reason the obvious replacement is not available either.** `src/small_bath_ed.py` builds
a **dense** Hamiltonian of dimension `2^(2(N_b+1))`: it has been used at `N_b = 4`
(`dim = 1024`), and `N_b = 6` is already `dim = 16384` (`~2 GB` dense). A bath converged enough to
stand in for a *continuous* band needs `N_b ~ 20`, i.e. `dim = 2^42` — mathematically reachable,
physically not. **A V9 reference is a new development (sparse/Lanczos with `N_up`, `N_dn` sectors,
or an independent CT-HYB/NRG), not a configuration change**, and it must share no code with this
solver, per the `tests/conftest.py` principle.

**V9 is BLOCKED at the reference-availability level.** That is a statement about the plan's
completeness, not about the implementation, and it does not block P7-A1 from starting: V1–V8 and V10
are runnable and must pass *first* anyway, because a V9 disagreement before them would be
unattributable between "our kernel", "our updates" and "their solver" — the exact non-resolution that
arm C vs ED already produced once.

---

## 6. Q6 — How will finite-bath and continuous-bath results be separated?

Four mechanisms, each of which fails loudly rather than quietly:

1. **A discriminator pair that cannot be defaulted.** `bath_type in {"finite_discrete",
   "continuous_flat"}` and `time_domain in {"lattice", "continuous"}`. An unknown value **raises**
   at construction; there is no fallback branch.
2. **A machine-readable `model_key` on every record**, written per chain and per cell, not once per
   file. It contains `(bath_type, time_domain, beta, gamma, D, U, n_bath, n_tau)` — so the
   `n_bath = 4` / `n_tau = 128` of the accepted record and the `None` / `None` of the target are
   different keys by construction.
3. **Analysis refuses to pool.** Any aggregation groups by `model_key` first and **raises** on a
   mixed group. A pooled statistic across two models is meaningless; it is an error, not a warning.
4. **Directory separation.** Continuous-bath runs write to `results/p7a1_*` and never into a P5/P6
   path. The P5/P6 baselines stay read-only under their existing checkpoints.

The two axes are **orthogonal and all four combinations are coherent**. In particular
`continuous_flat` + `lattice` is deliberately retained as a **control**: the *same bath* on a grid,
at `n_tau = 128`, which isolates the `h`-artefact — the `~4.5 %` `M_loc^2` bias P6-G measured at
`n_tau = 64` and found removed at 128. Without that control, a baseline-vs-target difference is
attributable to either axis.

---

## 7. Q7 — What are the main numerical risks?

Consolidated from documents 1 (§5, K1–K5), 2 (§9, U1–U8) and 4 (§7, M1–M8). The ones that could
change a *reported number*:

| # | Risk | Status |
|---|---|---|
| **R1** | **Accidental mixing** — a continuous run's record claims a lattice kernel | Concrete, not hypothetical: `ScanConfig.as_dict` hardcodes both descriptive strings today. Fixed by §6.1–6.2 (derive from the construction fields) and caught by §6.3 (analysis raises on mixed keys). |
| **R2** | **Interpolation error propagates into `rho`** | `TauCache(4096)` error `1.003e-10` relative per entry; the determinant uses `O(k^2)` entries and `log|det|` sums `2k`, so `~1e-9` in `ln rho` at production `k`. Six to seven orders below every frozen gate — but it **must be re-measured once a chain exists**, as a deterministic sweep, not assumed. |
| **R3** | **The continuum path is entirely unexercised.** `TauCache` is defined in `src/hybridization.py` and called from **nowhere** in `src/`, `tools/` or `tests/` | This is the central provenance finding. Every continuum claim in these five documents is either an analytic identity or a property of code paths that no chain has ever run. It is mitigated only by the first P7-A1 run. |
| **R4** | **`K ∘ K = id` is a round-off, not a bitwise, identity** | §3.1. Any state key crossing `K` must use `KINK_TOLERANCE`. A silent wrong-cache-hit would be a physics error with no gate to catch it. |
| **R5** | **An accepted instrument cannot exist in the continuum** (D2's transition matrix; `conjugation_identity`) | Block F confirms the accepted M4 and D2 evidence is keyed on lattice **bit strings** via `N_TAU`. Document 3 §3 names the replacement (analytic proof + statistical stationarity) and states that **no accepted threshold is re-tuned**. Per AGENTS.md, the continuum D2 must be built as a new instrument in P7-A1 — it cannot be inherited. |
| **R6** | **`TauCache` is never called, so its construction cost is unbudgeted** | A one-off table build per chain, not per sweep. Immaterial against 19 000 sweeps, but it must appear in the run record. |
| **R7** | **Cost underestimated by assuming the exact kernel** | Answered by measurement: block G. Full `log_weight` at `k = 8` per sector costs `1.2x` the accepted lattice route on `TauCache(4096)` (IQR `[1.06, 1.43]`), and `24.5x` on the exact kernel. The exact kernel is not what a continuum run would use. |
| **R7b** | **An absolute timing quoted as if it were machine-independent** | Measured here: the same block-G measurement returned `1.05x` and `1.24x` for the same route pair on two runs, with per-round baseline drift `1.72x` within one run. The accepted `5.85x` session factor applies to *all* absolute timings in this stage, including block B's. Only ratios, taken round-robin against a route measured in the same round, are quotable — and even a ratio is meaningless if the two routes are timed in separate blocks. |
| **R8** | **The memoisation assumption inverts** | Block G: measured on `Hybridization.tau` over *distinct* configurations, one weight each (which is what a sweep does), the memo miss fraction is `0.0021` on the lattice vs `0.9900` in the continuum — the memo is essentially free on a lattice and essentially useless off it. It does not matter, because `TauCache` is already at the same cost without it; but a cost model that assumed the production route's memo behaviour would be wrong by an unbounded factor if the underlying kernel were expensive (e.g. if someone swapped in the exact kernel and kept the memo). |
| **R9** | **V9's reference does not exist** | §5. BLOCKED at the reference-availability level. |

---

## 8. Q8 — Estimated cost of implementation and validation

### 8.1 Measured per-evaluation cost (block G, `k_up = k_dn = 8`, 100 evaluations per round, 9 interleaved rounds)

| route | µs per full `log_weight` (min over rounds) | ratio to accepted production, median of per-round ratios [IQR] |
|---|---|---|
| `lattice_kernel` + memoize (accepted production route) | `308.59` | `1.00` |
| `lattice_kernel`, no memoize | `280.23` | `1.25 [1.19, 1.50]` |
| `TauCache(4096)` + memoize | `124.69` | `0.97 [0.77, 1.10]` |
| **`TauCache(4096)`, no memoize (the honest continuum route)** | **`181.35`** | **`1.24 [1.06, 1.43]`** |
| `Hybridization.tau` exact, no memoize | `8127.16` | `24.50 [17.08, 25.28]` |

All five routes are timed on the **same** configuration. This matters: `lattice_kernel` refuses
off-lattice coordinates, so the common configuration is the on-lattice one, which the continuum
routes accept unchanged. Comparing routes on *different* configurations would confound the kernel
with the order statistics — the error the P6-E2F calibration made.

**A continuous-time weight evaluation costs about `1.2x` the accepted lattice one, not `200x`.** The
kernel is a small part of the weight cost once `TauCache` is used; the rest is the `O(k^2)` assembly
and the `slogdet`, which are kernel-independent. The production-cost objection to continuous time is
**answered**.

**The absolute microsecond in that table is not quotable and the ratio is.** The machine was under a
background load throughout: the same measurement repeated on a quieter run returned
`80.44 / 84.15 µs` for the baseline and continuum routes where the table now reads
`308.59 / 181.35 µs` — a factor of `2.7–3.8` in every entry, with a per-round baseline drift of
`1.72x` within this single run. The ratio statistic is stable (`1.21` and `1.24` on two runs); the
absolute is not. This is the accepted record's `5.85x` session factor, replicated a third time, and
it is why the routes are timed **round-robin** with the per-round ratio as the statistic: a
contiguous block per route charges the whole spike to whichever route happened to be running, and an
earlier version of this measurement did exactly that and produced an unusable `1.05x`.

### 8.2 Implementation estimate

| Item | Estimate | Basis |
|---|---|---|
| `ModelSpec` + `__post_init__` + `model_key` | 0.5 d | doc 4 §4.2 is the design |
| `build_model` / `run_point` dispatch | 0.5 d | doc 4 §3.1–3.2; two call sites |
| `as_dict` derivation + `h` guard | 0.25 d | doc 4 §3.3 |
| Continuum D2 replacement instrument (analytic + stationarity) | 1.5 d | new instrument; doc 3 §3 |
| Regression: finite-bath path bit-for-bit against the P5/P6 record | 1 d | the detector for R1/R6 |
| **Total implementation** | **~4 d** | before any sampling |

### 8.3 Validation and production cost

Anchored on the **measured**, not the nominal: the accepted ledger carries a **5.85x session factor**
(nominal vs realised machine cost, replicated twice), so every wall-clock figure below is given as a
range with that factor applied where it applies.

| Item | Estimate | Basis |
|---|---|---|
| V1–V8 (analytic identities, estimator, engine) | `~0.5 h` of compute | mostly deterministic; the identities are already implemented in `tools/p7a0_audit.py` |
| V10 on one continuum point, `m = 32` chains | `~24 h` nominal / **`~1.4 h`** at the measured arm-E rate (`19 000` sweeps/chain, `n_tau = 128`, `33.6 s`/chain median) | P6-L2's "more chains, not longer ones": `m` is the currency, not length |
| V9 | **unbudgeted** | no reference exists (§5); a sparse ED or an independent solver is its own project |
| First continuum point, end-to-end smoke | `~0.5 h` | determinism + one short chain |
| **Validation before any map** | **`~2 h`** of compute, excluding V9 | |

The map itself is **not priced here**: its `m` and its point count are decisions for a later
authorization, and P6-M already established that the point-dependence of the `~1 %` offset is
unmeasured — a map whose systematic is unmeasured cannot be sized honestly.

**The binding cost is validation, not implementation, and the binding part of validation is V9,
which is not a cost but a missing capability.**

---

## 9. Q9 — Is the project ready for P7-A1 implementation?

**Yes, for the scope P7-A1 can actually cover — and that scope must be stated before it starts.**

What is ready: the kernel (V1 measurable now, all identities hold to machine precision); the
determinant (Q1, demonstrated at off-lattice times); the update mathematics (Q2, Q3 — no `step()`
changes, `|det DK| = 1`); the migration surface (Q4 — three sites); the separation schema (Q6); the
cost model (Q8 — `1.2x` per weight evaluation, measured).

What is **not** ready and must not be silently absorbed into P7-A1:

1. **V9 has no reference.** Any P7-A1 run can pass V1–V8 and V10 and still be wrong in a way only an
   external solver can expose. P7-A1 must be authorized as *"the continuum solver reproduces the
   analytic limits and is statistically self-consistent"*, **not** as *"the continuum solver is
   validated"*. The distinction is the P6-L1/L2 distinction between INCONCLUSIVE and PASS, applied
   one level up.
2. **The continuum path has never executed.** The first P7-A1 deliverable is a smoke run, and its
   first check is `Delta` through the sampler, not the physics.
3. **The `~1 %` lattice-measure offset that P6-M found is a property of the *old* model.** The
   continuum removes the mechanism (a discrete `h`), but that is a *prediction*, not a measurement,
   and P7-A1 must measure it against the `continuous_flat`/`lattice` control of §6 — otherwise the
   change in the offset cannot be attributed.

---

## 10. Proposed implementation stages

Each stage has a pass criterion that is *not* "the code runs".

| Stage | Content | Pass criterion | Gate |
|---|---|---|---|
| **P7-A1a** | `ModelSpec`; `build_model`/`run_point` dispatch; `as_dict` derivation. No sampling. | every existing P5/P6 test still passes; `finite_discrete`/`lattice` reproduces the accepted construction **bit-for-bit**; constructing an illegal spec raises | the finite-bath regression is the detector |
| **P7-A1b** | Continuum smoke: one point, short chains, `continuous_flat`/`continuous`. | `Delta` through the sampler matches `Hybridization.tau` and `TauCache` within the measured `1e-10`; `l_single` identity to round-off; `⟨sign⟩ = 1.0`; `model_key` present and correct on every record | **first time any continuum code has ever run** |
| **P7-A1c** | V1–V8 on the continuum path; the `continuous_flat`/`lattice` control at `n_tau = 128`. | each V-test's stated criterion, with the numbers reported | AGENTS.md: a failed validation stops the stage |
| **P7-A1d** | V10 on one continuum point, `m >= 32` chains. | `M1'`/`M2'` under the frozen thresholds; `M1' order` may return INCONCLUSIVE and must be reported as such | |
| **P7-A1e** | Continuum D2 replacement built and run. | the analytic detailed-balance proof plus statistical stationarity; **no accepted threshold re-tuned** | |
| **P7-A2** | V9. Requires a reference that does not exist yet. | separate authorization, separate design | **BLOCKED** |
| **P7-A3** | The map. | separate authorization; `m`, point set and the systematic treatment must be fixed before sampling | |

`P7-A1a` and `P7-A1b` are cheap and are the two that would catch an implementation error; `P7-A1c`–`e`
are the validation proper. **`P7-A2` cannot be scheduled, and no map authorization should be granted
before `P7-A1e` passes.**

---

## 11. End-of-stage report (AGENTS.md format)

1. **Files created / modified.** Created: `docs/P7_A0_continuous_bath_design.md`,
   `docs/P7_A0_continuous_time_updates.md`, `docs/P7_A0_validation_plan.md`,
   `docs/P7_A0_migration_plan.md`, `docs/P7_A0_decision_report.md`, `tools/p7a0_audit.py`,
   `results/p7a0_audit.json`, and the provenance half — `tools/p7a0_checkpoint.py`,
   `checkpoints/P7_A0_manifest/p7a0_artifacts_sha256_v1.txt`, `results/p7a0_checkpoint.json`
   (§12.1). **Modified: none under `src/`, none under `tests/`, none under
   `results/` belonging to P5/P6, and `AUTONOMOUS_PROGRESS.md` was not edited.** The finite-bath
   P7-A Pilot (`docs/P7_A_design.md`, `tools/p7a_*.py`, `checkpoints/P7_A_manifest/`) is preserved,
   not deleted, and is now recorded as **suspended** — superseded by P7-A0's change of target, still
   the accepted design record for the finite-bath model.
2. **Formulas implemented.** None — this is an audit and design stage. Formulas **evaluated against
   the existing implementation**: (2.3)–(2.4) `Delta(0+) = -Gamma D/pi`; `Delta(tau) = Delta(beta-tau)`;
   (2.5) `Delta(beta/2) = -Gamma/beta`; (2.6) `Delta(tau) -> -(Gamma/pi)(1-e^{-D tau})/tau`; (2.7)
   `Delta = -Gamma D/pi + (Gamma/pi)(D^2/2)tau`; (2.8)–(2.9) `Delta(i omega)`; the update acceptance
   ratios (4.1)–(4.5); the complement Jacobian `|det DK| = 1`.
3. **Tests executed.** Block A: 9 components, 525 lines, 55 lattice-token lines, each attributed to
   a method. Block B: endpoint deviation over the `beta` ladder `0.000e+00`; antiperiodicity
   `2.798e-14`; symmetry `1.199e-14`; quadrature agreement `2.016e-16` (production vs eps-graded) and
   `2.372e-17` (vs the no-quadrature series); `Delta(tau)` at `beta = 1000` against a direct
   Gauss–Legendre quadrature of (2.2) that shares no code with the module, max absolute deviation
   `4.930e-13`; short-time residual `8.882e-16`; `Re Delta(i omega) = 0`
   exactly over `±1..400`; `TauCache` errors `1.565e-08 / 1.003e-10 / 6.040e-13`; `Delta(0.5)` at
   `beta=1000` confirmed against independent Gauss–Legendre quadrature to `1e-12`. Block C: invalid
   mass over `n_tau in {48,128,256,512,4096}` plus the continuum, and the restatement-vs-enumeration
   cross-check agreeing to `0.00e+00` in 4/4 cases. Block D: 400 configurations; `K∘K` structural
   400/400, bitwise 8/400, residual `2.665e-15`; `|det DK| in [0.999999997, 1.000000002]`. Block E:
   `l_single` identity `3.553e-15` over 300 configurations and all 16 `(k_up,k_dn)` pairs; determinant
   evaluated off-lattice, all finite, `sgn det = +1`. Block F: 2 accepted instruments confirmed keyed
   on lattice bit strings / `N_TAU`. Block G: 5 routes on a common configuration, 9 interleaved
   rounds; continuum/memo-free `1.24 [1.06, 1.43]` relative to the accepted production route, exact
   kernel `24.50 [17.08, 25.28]`; memo miss fraction `0.0021` on the lattice vs `0.9900` in the
   continuum; per-round baseline load drift `1.72x` within the run.
4. **Numerical results and discrepancies.** Three discrepancies were found and each is resolved in
   the documents, not smoothed over: (a) **document 1's bulk law was wrong** — it carried
   `e^{-2 D tau}` and a transcribed `Delta(0.5) = -0.681406`; the correct closed form has a single
   `D` (only the occupied half of the band contributes in the `beta -> infinity` limit), and the
   measured `-0.632330524` equals `-(Gamma/pi)(1-e^{-D tau})/tau` to `4.1e-07`. Corrected, with the
   independent quadrature added to the evidence file. (b) **the first invalid-mass comparison was
   confounded** by mismatched length laws and reported a spurious factor of two; retracted and
   replaced by the matched-law comparison (`0.6 %` / `1.3 %`). (c) **`K ∘ K = id` is not bitwise** —
   392 of 400 configurations fail exact `__eq__` at `2.665e-15`; a structural identity being used as
   an exact one is a silent-cache-hit hazard. Also corrected in the instrument: the determinant scan
   labelled the `\bbeta\b` control token `eta` (a `strip("\\b")` artefact); relabelled, and the
   assertion `accepts_arbitrary_real_times: True` was replaced by the measured
   `example_is_off_lattice` / `example_all_finite` pair.
5. **Known limitations.** (i) **The continuum path is entirely unexercised** — `TauCache` is called
   from nowhere; every continuum statement here is an identity or a static property. (ii) **V9 has
   no reference**, and the in-repo ED is dense (`2^(2(N_b+1))`, usable to `N_b ~ 4-6`), so a reference
   is a new development. (iii) The accepted D2 and `conjugation_identity` instruments are keyed on
   lattice bit strings and **cannot** be inherited. (iv) Continuous time buys `~0.6-1.3 %` of
   proposal mass, not a large acceptance gain; the case for it is physical. (v) No map is priced,
   because P6-M left the point-dependence of the `~1 %` offset unmeasured. (vi) All timings are
   single-machine; the accepted `5.85x` session factor applies.
6. **Decision: PASS** for the P7-A0 architecture audit and design stage.

   Rationale: all nine §8 questions have definite, evidence-backed answers (Q1 YES, Q2 none, Q3 YES
   with proof, Q4 the three-site path, Q5 the ten tests with V9 blocked, Q6 the four separation
   mechanisms, Q7 the nine risks, Q8 the measured cost, Q9 ready-with-stated-scope); all five
   required deliverables exist; and every check the stage ran passed. The stopped items are
   **recorded, not hidden**: V9 is BLOCKED at the reference-availability level and is not a P7-A0
   deliverable; the continuum path is unexercised by construction (P7-A0 was forbidden to sample);
   and the two instrument defects and one document error found here are corrected in place with the
   correction in the record.

   **P7-A1 is NOT authorized by this report and has not been started.** The stage stops here.

---

## 12. Provenance

`docs/P7_A0_*.md` (5 files), `tools/p7a0_audit.py` and `results/p7a0_audit.json` are new files. The
standing rule applies: the P5 baseline checker cannot see files added after the baseline, so these
must be covered by a **new checkpoint**, in the style of `tools/p7a_checkpoint.py`, with all prior
manifests re-verified as intact. `AUTONOMOUS_PROGRESS.md` is frozen and is not edited to describe
this stage.

### 12.1 The obligation, discharged

| | |
|---|---|
| tool | `tools/p7a0_checkpoint.py` |
| manifest | `checkpoints/P7_A0_manifest/p7a0_artifacts_sha256_v1.txt` |
| record | `results/p7a0_checkpoint.json` |
| cut | one cut, **547 files** (133 already in the P5 baseline, 414 previously uncovered) |
| chains sampled at the cut | **0** |
| files under `src/` modified by this stage | **0** |
| prior manifests re-verified | 17, all intact (P5 baseline 133/133; P6-H through P7-A) |
| `--verify` on the written checkpoint | clean, `all_checks_pass = true` |

The **pilot suspension is a bit-level claim**, not an assurance: `pilot_preservation()` re-hashes
each Pilot artifact against the Pilot's *own* manifest. Six of the seven are byte-identical; the
seventh is `checkpoints/P7_A_manifest/p7a_artifacts_sha256_v1.txt` itself, which no manifest can
contain the hash of, and is recorded as such rather than silently dropped from the list.

**One gap is recorded rather than repaired.** The Pilot's own provenance record,
`results/p7a_checkpoint.json` — the artifact `tools/p7a_checkpoint.py::build` writes immediately
after the manifest it cuts — is **absent from disk**, and the cause is not recoverable from the
repository. It is not repaired, because both available repairs destroy evidence: re-running the
Pilot's tool would **re-cut its manifest** at a later instant, re-hashing every file as it stands
now and erasing the only trace of anything that changed in between; and hand-writing the record from
the surviving manifest would fabricate a contemporaneous provenance record with a timestamp it never
had. The Pilot's preservation claim therefore rests on this checkpoint's **direct re-verification of
the Pilot's manifest (538/538)**, which is the stronger statement, and the absence of the record is
named here so that no reader mistakes the checkpoint for a complete chain.

Cut policy, stated so it cannot be inferred wrongly: this manifest is the stage's **only** cut. It
was written after every deliverable, including this section, was final, and no earlier cut is
retained or cited. There is no second cut because a design stage that takes no samples has no second
state to cut — the checkpoint tool has no `--v2` mode for exactly that reason, unlike P6-M's, whose
`--v2` existed to observe 24 chain files appearing.
