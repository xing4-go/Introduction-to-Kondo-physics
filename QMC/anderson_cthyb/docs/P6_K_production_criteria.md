# P6-K Task 3 — Production acceptance criteria for the local-moment map

**Stage:** P6-K, Task 3.
**Date:** 2026-10-13.
**Status:** **pre-declared.** These thresholds are fixed *before* any future sampling and are not
applied retrospectively to manufacture a verdict. The "measured at (1,6)" column is a dry run of
each gate against the already-accepted point, included only so that the gate's discrimination and
its cost are visible; no historical verdict is changed by it. P6-H remains FAIL at C2, P6-I remains
FAIL at S5, P6-J remains INCONCLUSIVE at Q3.

**Objective served.** "Determine the minimum statistically defensible validation protocol needed to
produce a reliable two-dimensional local-moment formation map: `x = eps_d/U`, `y = Delta/U`.
Primary observable: `M_loc² = P_single`." The project does not require Kondo screening, Kondo
temperature, `chi_loc` phase maps or spectral functions, and no gate below tests any of them
(section 6).

---

## 1. The gate set at a glance

| id | gate | kind | threshold | measured at (1,6), `n_tau = 128` |
|---|---|---|---|---|
| **M1** | spin symmetry | mandatory | `\|n_up − n_dn\| ≤ 3σ` and `\|⟨k_up⟩ − ⟨k_dn⟩\| ≤ 3σ` | D 0.39σ / 0.77σ; E 0.30σ / 0.56σ — **PASS** |
| **M2** | autocorrelation-aware uncertainty | mandatory | `statistics.estimate` status `OK` on **every** chain, for `M_loc²` and for `n_up, n_dn, D_occ` | 4/4 chains `OK`; windows 1.8–2.8 % of the §7.3 ceiling — **PASS** |
| **M3** | independent-chain consistency | mandatory | `m ≥ 8` chains per arm, default **12**; `χ²(m−1)` p `> 0.01` | at `m = 2`: **not testable** (power 0.20); arm D gap `p = 0.0284` |
| **M4** | matched ED benchmark | mandatory | `\|M_loc² − M_loc²_ED\| ≤ 3σ`, identity residual `≤ 1e-12`, oracle matched | D 0.18σ, E 0.85σ, identity residual `0.0` — **PASS** |
| **M5** | sector accessibility and residence time | mandatory | `mixed ≥ 95 %` per chain; every sector *claim* needs `≥ 5` **excursions**; per-spin `k=0` reported per chain | `mixed` 98.3–99.3 %; per-spin `full` 14–37 exc; per-spin `empty` 0–6 exc — **partial** |
| **M6** | imaginary-time lattice convergence | mandatory | 3-rung ladder; two finest rungs within **2σ**; finest rung vs ED within 3σ; order summary reported per rung | 64 vs 128 = **2.19σ** — **marginal at m = 2** |
| **M7** | provenance and reproducibility | mandatory | sampler class **and per-move attempt/accept table, mutually consistent**, seeds, source digest, lattice and checkpoint hash recorded **in the point's own output**; producing tool re-runnable | E1-era files record no sampler class, and their move table shows a one-repeat M1 set without `split_merge` — **the era fails it** |
| **O1** | effective sample size per cost | diagnostic | report `N_eff`/measurement and seconds per independent sample; flag if arms differ by > 10× | D 0.0183 s, E 0.1028 s (5.6×) — reported only |
| **O2** | expansion-order / tail summary | diagnostic | report the `ktot` histogram, max order, and tail share per threshold with each point, naming the unit (share of measurements or of Σ`l_single`) | share 4.66 % of Σ`l_single` (4.14 % of measurements) at `ktot ≥ 14`, bias `−0.36σ` |
| **O3** | cross-unit comparison | diagnostic | any arm/era comparison states its unit of analysis and reports the chain-level and measurement-level p-values | P6-J: `5.04e-11` vs `0.531` |

---

## 2. Mandatory gates

### M1 — Spin symmetry

**Statement.** For a point to enter the map, every chain must satisfy
`|n_up − n_dn| ≤ 3σ` with `σ = hypot(σ_up, σ_dn)` from `statistics.estimate`, and likewise for the
mean expansion order `|⟨k_up⟩ − ⟨k_dn⟩| ≤ 3σ`. Both are computed per chain and pooled.

**Justification.** The Hamiltonian has no field, so `⟨n_up⟩ = ⟨n_dn⟩` **identically** at every point
of the map. Any resolved asymmetry is a statement about the sampler, not about physics. The gate is
therefore exact rather than conventional, needs no oracle, no reference arm and no extra sampling;
and it is the only gate in this list that has been shown to catch a real defect. The P6-C/E1 scan
fails it at **−5.64σ** (`n_up = 0.7194`, `n_dn = 0.9120`) and again at **+5.26σ** at `(0.25, 6)`,
while the accepted arm D rung at the same model, lattice and exposure passes at `−1.45σ`. The two
failures have **opposite signs**, so a single global offset cannot explain them and no arm-comparing
or tail-comparing criterion could have seen either: the defect is per point. That is a demonstrated
true-positive for this gate and a demonstrated false-negative for every validation protocol that
omitted it.

**Measured at (1,6):** D `+0.003477` (0.391σ) and order gap `+0.2070` (0.766σ); E `+0.002861`
(0.302σ) and order gap `+0.1678` (0.561σ). Pass with a wide margin.

**Cost:** zero — the fields are already measured.

### M2 — Autocorrelation-aware uncertainty

**Statement.** `statistics.estimate` must return `status == "OK"` on **every** chain, for the
primary observable `M_loc²` and for `n_up`, `n_dn` and `D_occ`. `OK` means both frozen spec
conditions hold: the Sokal window satisfies `W ≤ N/10` (§7.3) and the binning error and the
`tau_int` error agree within 20 % (§7.4). A run that fails either is reported `INSUFFICIENT`, never
reported with the smaller of the two errors.

**Justification.** This is not a new convention; it is the repository's frozen estimator and its
frozen spec. Adopting it as the gate means a point's acceptance is decided by the same code that
produced its error bar, rather than by a re-derivation at reporting time. The gate is deliberately
*conservative in the right direction*: it rejects runs whose error is not internally cross-checked,
which is the failure that would otherwise silently understate the map's error bars. Note also that
this gate is where AGENTS.md's "never estimate errors by treating correlated measurements as
independent" is enforced mechanically rather than by intent.

**Measured at (1,6):** all four chains `OK`. `tau_int` = 5.07, 4.81 (D) and 5.77, 7.25 (E);
windows 31, 29, 35, 44 against a ceiling of 1600 (1.8–2.8 %). In all four chains the reported error
is the binning error, i.e. the `tau_int` route gave the smaller value and the "report the larger"
rule was doing real work.

**Cost:** zero — computed from the same series.

### M3 — Independent-chain consistency

**Statement.** Each arm runs `m` chains with independent seeds. Let `x_i` be chain `i`'s `M_loc²`
and `σ_i` its own `M2`-compliant error, and let
`Q = Σ_i (x_i − x̄_w)²/σ_i²` with `x̄_w` the inverse-variance weighted mean. The point passes
**M3** iff `p = P(χ²_{m−1} > Q) > 0.01`. As a companion effect-size diagnostic, report
`R = (sample s.d. of x_i / √m) / (pooled τ_int error)`; `R > 2` is flagged.

**Thresholds and their justification.** The threshold on the p-value is 0.01 rather than 0.05 because
this gate is expected to be run once per map point, i.e. tens of times, and a 5 % gate would reject
one point in twenty from a perfectly good sampler. `m ≥ 8` is set by **power**, not by taste: if the
chains are really over-dispersed by a factor `f` (true error `= f ×` reported error, which no amount
of exposure removes and only more chains reveal), then `Q ~ f²·χ²_{m−1}` and the gate's power is

| `m` | 2 | 3 | 4 | 5 | 6 | 8 | 10 | 12 | 16 | 24 | 32 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| power vs `f = 1.5` | 0.086 | 0.129 | 0.169 | 0.207 | 0.244 | 0.314 | 0.381 | 0.444 | 0.557 | 0.729 | 0.842 |
| power vs `f = 2.0` | 0.198 | 0.316 | 0.418 | 0.506 | 0.583 | **0.706** | 0.797 | **0.861** | 0.937 | 0.988 | 0.998 |
| power vs `f = 3.0` | 0.391 | 0.599 | 0.739 | 0.831 | 0.892 | 0.957 | 0.983 | 0.994 | 0.999 | 1.000 | 1.000 |

At `m = 2` the gate has power **0.198** against `f = 2` — it is a coin toss, which is why the
present data's `m = 2` cannot decide whether arm D's 2.19σ gap is a sampler property or noise.
`m ≥ 8` buys ≥ 0.70 power against the over-dispersion that has actually been *observed* on this
problem (arm D's measured `f = 2.12`); `m = 12` buys ≥ 0.86 and gives the scatter estimate itself
11 degrees of freedom, so `R` becomes meaningful. `m = 12` is therefore the **production default**
and `m = 8` the floor; `m = 5` may be used at map points only because the tier-1 certification has
already established that the sampler is sound (section 5), and the resulting power loss (0.51) must
be stated in the point's record.

**Measured at (1,6):** `m = 2`. Arm D `Q = 4.806`, `p = 0.0284`, gap `−0.018625` (`−2.19σ`),
`R = 2.12`; arm E `Q = 0.076`, `p = 0.783`, gap `−0.002591` (`−0.28σ`), `R = 0.26`. So the
accepted reference arm D **would fail M3 as written** while arm E passes — the same asymmetry P6-G
(`χ²/dof 4.71`) and P6-H (C3 pull 2.185 on arm D) both recorded. The correct action is more chains,
not a verdict, and that is exactly what M3's floor encodes.

### M4 — Matched ED benchmark

**Statement.** Three sub-clauses, all mandatory:
(a) the defining identity `l_single = l_up + l_dn − 2·l_up_dn` holds on every measurement to
residual `≤ 1e-12`;
(b) `|M_loc² − M_loc²_ED| ≤ 3σ` against the ED oracle for the **same** bath, `beta`, `U`, `eps_d`,
`gamma` and `n_tau`;
(c) the point's record states which systematics the oracle **shares** with the sampler.

**Justification.** (a) is free and exact — it caught nothing here only because nothing is wrong, and
it costs one line. (b) is the only absolute check in the set: it is the only gate that can catch a
bias in the *whole* distribution rather than in a between-run difference. 3σ rather than 1σ because
the map's own precision target does not require better (see below) and because a 1σ gate would
reject half of all correct runs. (c) exists because the comparison has a blind spot that must be
written down rather than remembered: the `n_bath = 4` truncation contributes **+0.452 %** to a
`U = 0` occupation and is **shared** by sampler and oracle, so no ED comparison at any exposure can
see it.

**Measured at (1,6):** identity residual exactly `0.0` on both arms; D `−0.000790` (`−0.180σ`,
`−0.269 %`); E `+0.004252` (`+0.848σ`, `+1.448 %`); D vs E `−0.005041 ± 0.006659` (`−0.757σ`).
Pass.

**Precision reality check, stated so that it is not discovered later.** A *1 % absolute* version of
this gate would be `|Δ| ≤ 0.00294`, i.e. `σ ≤ 0.00098`, which needs ≈ 9× arm D's current exposure
(≈ 286 000 measurements/arm, ≈ 8.8 min at the P6-J cost ruler) — or ≈ 12× for arm E. This is
reachable but it is a real budget line, and it is the reason M4 is specified in σ. A protocol that
demands 1 % absolute agreement must say so in advance and pay for it; this one does not, and instead
pins the observable's precision target in the map's own terms (section 5).

### M5 — Sector accessibility and residence-time diagnostics

**Statement.** Per chain, and per spin:
(a) the `mixed` sector (`k ≥ 1`) must be `≥ 95 %` of measurements;
(b) every statement about a `k = 0` sector must rest on `≥ 5` **excursions**, where an excursion is a
maximal run — this is P6-I's R3 floor, and the unit is stated because counting correlated
measurements inside one residence as independent events is the error R3 exists to prevent;
(c) the per-spin `k = 0` counts (`full`: `k=0, l>0`; `empty`: `k=0, l=0`) are reported **per chain**;
(d) **the joint table — `k_up = k_dn = 0` — is a diagnostic, never a gate.**

**Justification.** (a)–(c) follow from what the observable needs: `M_loc²` is non-zero only where the
spin occupations differ, i.e. in the `mixed` sector, so a sampler that failed to visit `mixed` would
be caught immediately, while the `k = 0` sectors matter only for claims that mention them. (d) is a
measured conclusion, not a preference: the joint `k = 0` occupancy is **0 in 32 000** at
`n_tau = 128`, **28 in 32 000** at 64 and **270 in 32 000** at 32 — it is controlled by the
imaginary-time lattice, not by the move set, so a gate on it tests the discretisation. That is the
quantitative form of the reason the joint table failed the *accepted* arm D reference in P6-H C2,
and it is why P6-H's C2 remains a valid FAIL of *its own* frozen criterion while the joint table is
nonetheless the wrong criterion to carry forward.

**Measured at (1,6):** `mixed` is 98.3 % (D) and 99.3 % (E) per spin; per-spin `full` has 37 and 31
(D) / 14 and 25 (E) excursions, above the floor; per-spin `empty` has 0–6 excursions, **below** the
floor — so any empty-sector claim is unavailable on this data and must be reported as a limitation,
not as a result. Arm E's `empty` dn sector has **0 measurements in 32 000** — a structural zero that
must be carried in the record.

### M6 — Imaginary-time lattice convergence

**Statement.** At a **certification point**, sample at least three rungs
`n_tau ∈ {32, 64, 128}` with the production setting at 128, and require
(a) the two finest rungs to agree within **2σ**;
(b) the finest rung to agree with the ED oracle within **3σ**;
(c) the expansion-order summary (mean and max total order, tail share) to be reported for **each**
rung.
At a **map point**, sample two rungs `{64, 128}` (or `{n_tau, n_tau/2}`) and require (a) and (c).

**Justification.** This is the only term in the error budget that is not statistical, and it is the
largest: on arm D the lattice shift is **+4.76 %** at `n_tau = 64` and **+15.69 %** at 32 relative
to 128, against statistical errors of 1.5 %. A 2σ criterion on the finest pair is the weakest test
that can be justified from a ladder rather than from a model of the discretisation; (c) is required
because the expansion-order tail's *existence* is lattice-bound — max total order 11 at `n_tau = 32`,
15 at 64, 18 at 128, and the share of Σ`l_single` at `k_tot ≥ 14` is 0 %, 0.13 %, 4.66 % (0, 31 and
1 324 measurements of 32 000, re-read from the ladder files; the share of *measurements* is 0 %,
0.10 %, 4.14 %) — so any tail-based statement
carried between rungs would be comparing different objects. Requiring the ladder at **every** map
point, not only at the certified ones, is the direct consequence of P6-G's single largest
unresolved item: the lattice bias's **point-independence is unknown**, so the only honest way to
know whether the map's points share a systematic is to measure the shift at each of them. The
half-lattice rung is the cheapest rung that carries the bias (the shift is 4.8 % between 64 and 128
versus 10.9 % between 32 and 64 for arm D), so a two-rung ladder is the efficient form.

**Measured at (1,6),** from the existing arm C/D ladder with `m = 2`:

| rung | arm D `M_loc²` | Δ vs 128 | z vs 128 |
|---|---|---|---|
| 32 | `0.338783 ± 0.006135` | `+0.045942` (+15.69 %) | 6.1σ |
| 64 | `0.306786 ± 0.004599` | `+0.013944` (+4.76 %) | **2.19σ** |
| 128 | `0.292842 ± 0.004386` | — | — |

The finest pair is at **2.19σ**, i.e. this gate **fails marginally** on the accepted data at `m = 2`.
An honest reading is not that P6-G was wrong — P6-G's conclusion came from the slope and the ED
agreement — but that a pairwise 2σ flatness test is *stricter* than a slope test, and that at `m = 2`
the test's own errors are the weakly-attested ones M3 exists to fix. M6 therefore cannot be
adjudicated at the current exposure, and the certification run must supply the chains.

### M7 — Provenance and reproducibility

**Statement.** A point's output must record, in the point's own artifact: the sampler class, **the
per-move attempt and acceptance table alongside it**, the seeds, the source digest, `beta`, `n_tau`,
`h`, `n_bath` and the bath construction, the exposure, and the checkpoint hash of the tree that
produced it. The recorded move table must be **consistent with the recorded class** — a file that
declares `SplitMergeSampler` must show `split_merge` attempts, and one that declares `ArmE` must show
the one-repeat `insert_remove` count that definition implies. The producing tool must be re-runnable
to reproduce the file bit for bit.

**Justification.** This gate is in the list because this stage found a case where its absence was
costly, and the case also shows what the gate must check. The P6-C/E1 files record a `src/sampler.py`
hash and `moves_all_proposing: true` and nothing else — **no sampler class**. When those files were
found to disagree with the accepted point by 4.47σ on the observable and to violate spin symmetry at
5.64σ, the recorded provenance could not attribute the failure. What *did* attribute it was the file's
per-move acceptance table: `insert_remove` attempted 15 999 times per chain — one per sweep, not
three — and **no `split_merge` at all**, whereas the accepted arm D rung at the same lattice attempts
it 47 997 times and carries `split_merge/up` and `split_merge/dn` at 15 999 each. The E1 run is
therefore identifiable as a one-repeat M1 move set without the split–merge move, i.e. the pre-fix
configuration P6-C/E2-F diagnosed, and the direction of its `D_occ`/`M_loc²` shift is what an
under-visited `full` sector predicts.

Two lessons follow, and the gate encodes both. First, the **move table is the load-bearing record**:
a class string alone would not have been enough to distinguish a file produced by a different move
set, because the failing era could have written the right class into the wrong run. Second, the
attribution remains a consistency argument rather than a reproduction *only* because the class is
absent — with the class recorded, the run could be re-instantiated and the 4.47σ either reproduced or
refuted. A map built out of files whose sampler identity is unrecorded is a map whose failures cannot
be diagnosed; a map built out of files whose move table contradicts their class is worse, because it
looks certified. The gate is nearly free — it is a recording requirement, satisfied by the existing
`provenance` block everywhere except the E1 era, plus the move table those files already store
internally — and it is the only gate whose justification is purely that its absence has already cost
something.

---

## 3. Optional diagnostic checks

These are **reported, never gated.** A threshold that decides nothing cannot be allowed to reject a
point, and each of the three below fails that test for a stated reason.

### O1 — Effective sample size per computational cost

Report `N_eff` per measurement and seconds per independent sample for each arm; flag if the arms
differ by more than 10×. **Not a gate**, because the two available metrics disagree on this problem
and neither has been shown to govern: arm E is 5.61× more expensive per independent sample
(0.1028 s vs 0.0183 s) while P6-H's frozen C7 metric `η` favours it by 18.75 %, and P6-H's measured
session factor of 5.85× is larger than either difference. A gate here would encode a preference the
evidence does not support. Reporting both numbers is what lets a later reader see the disagreement.

### O2 — Expansion-order and tail summary

With every point, report the `ktot` histogram, the mean and max total order, and the
`sum(l_single)` share at `ktot ≥ 12, 14, 16`. **Not a gate**, because P6-K Task 2 measured the
tail's direct contribution to the observable and found it small and bounded: deleting everything at
or above twice the mean order (14 and 4 excursions) changes `M_loc²` by **0.094σ** and **0.009σ**,
and even the much larger `ktot ≥ 14` set changes it by only 0.364σ and 0.166σ. Gating on the tail
would reject points for a property whose measured influence on the observable is smaller than the
error bar it is being compared against. It stays in the record because the *indirect* route — a
sampler whose tail deficit is correlated with a mis-weighting of the rest of the distribution — is
not excluded by the existing data (the post-excursion window test is `INSUFFICIENT` on both arms),
and an order summary is what would make such a correlation visible after the fact.

### O3 — Cross-unit comparison

Any comparison between arms or eras must state its **unit of analysis** and report the
chain-level and measurement-level p-values side by side. **Not a gate**, because it is a
reporting discipline, but it is the one diagnostic whose omission has already produced a wrong
number in this project: P6-J found that at `T = 11, dn` the measurement-level Fisher `p` is
`5.04e-11` while the chain-level Welch `p` is `0.531`, and that the effective sample size of the
same statistic is ambiguous between 32 000, ≈450, 16 and 2 depending on unit. A comparison that
reports one number without naming its unit is not interpretable.

---

## 4. What the gates deliberately exclude

| excluded | why |
|---|---|
| Kondo screening, `T_K`, spectral functions | excluded by the stage's objective: "The project does not require Kondo screening, Kondo temperature, `chi_loc` phase maps, or spectral functions." Also AGENTS.md forbids presenting a crossover as a transition, and a `T_K` extraction would invite exactly that. |
| a `chi_loc` map or a `chi_loc` gate | same objective clause. `chi_loc` against ED is a **known open item** on the record (arm E `0.227703 ± 0.015912`, arm D `0.224380 ± 0.014610`, ED `0.208693`) with an h-gap that P6-G characterised; this protocol neither resolves nor depends on it, and says so rather than leaving the impression that it was overlooked. |
| a tail-equivalence criterion (S5 / S5′) | Task 2 measured its relevance to the objective and found it small; it is retained as **O2**. |
| `⟨S_z⟩`, any order parameter | identically zero at every point (`h = 0`), never an order parameter. |
| a fit-derived "boundary" | AGENTS.md: the output is a **crossover map**; no colour threshold may be presented as a phase transition. |
| systematics the ED oracle shares | the `n_bath = 4` truncation (+0.452 %) is invisible to M4 at any exposure; it needs a bath ladder, which no gate here can substitute for. |

---

## 5. Two-tier application, and the resulting budget

A gate set that is mandatory at every point must also be affordable at every point, or it will be
quietly weakened later. The tiering below is the cheapest structure that keeps M1–M7 intact where
they decide something.

**Tier 1 — certification (3 points: the production point and the two extremes of the intended map).**
`m = 12` chains per arm, three-rung ladder `{32, 64, 128}`, all gates M1–M7.
Per point: `12 × 16000 × (0.83 + 0.95 + 1.00) × (0.00184 + 0.00812) s ≈ **88.6 min**`
single-core (P6-J cost rulers), giving `σ(M_loc²) ≈ 0.0018` on arm D and `0.0020` on arm E
(0.61 % / 0.70 %).
Three points: **≈ 4.4 h**.

**Tier 2 — map points.** `m = 5` chains per arm, two-rung ladder `{64, 128}`, gates M1, M2, M4, M5,
M6 with M3 **reported and its power loss (0.51) stated in the record**. Per point:
`5 × 16000 × 1.95 × 0.00996 s ≈ **25.9 min**`, `σ(M_loc²) ≈ 0.0028` (0.95 %).

| map size | tier 1 | tier 2 | total (single-core) | on 4 workers |
|---|---|---|---|---|
| 16 points | 4.4 h | 13 × 25.9 min = 5.6 h | **10.0 h** | ≈ 2.5 h |
| 25 points | 4.4 h | 22 × 25.9 min = 9.5 h | **13.9 h** | ≈ 3.5 h |
| 36 points | 4.4 h | 33 × 25.9 min = 14.3 h | **18.7 h** | ≈ 4.7 h |

**The precision target this implies.** Tier-2 points carry `σ(M_loc²) ≈ 0.95 %` of a quantity whose
ED value is `0.2936`, and the observable's own variation across the intended map is large (the
unvalidated E1 scan, for whatever it is worth as a scale, spans `0.357` to `0.894`). A 0.95 %
point-wise error resolves the crossover structure with ~30–60σ contrast between the map's extremes,
which is the standard the objective needs. The **1 %-absolute-ED** variant of M4 mentioned in
section 2 is a separate, stricter request, and it is priced there rather than assumed here.

**What tier 2 does not buy.** Without a ladder at every point, the lattice systematic's
point-dependence stays unknown; the two-rung ladder in tier 2 exists precisely so that it is
measured rather than assumed, and if the shift is found to vary across the map, the affected region
must be promoted to tier 1.

---

## 6. Failure handling

Per AGENTS.md, in the order the rules bind:

1. **If a gate fails, STOP.** A failed gate invalidates that point's entry in the map. It does not
   invalidate the method, the other points, or the accepted history — and it is not a licence to
   proceed.
2. **Do not hide a discrepancy by increasing sweeps.** A gate that fails at `m` chains is not fixed
   by making the chains longer: `Q` is scale-free in exposure, and the over-dispersion `f` it
   detects is removed only by more chains.
3. **Do not modify the benchmark to match the implementation.** In particular, the joint `k = 0`
   convention (M5(d)) was rejected because it fails the accepted reference arm — not because the
   implementation cannot reach it.
4. **Do not proceed to the next stage until the current stage passes.** A point that fails M1–M7 is
   reported as a failed point, with the gate id, the measured value, the threshold and the exposure.
5. **Never silently discard negative weights.** `⟨sign⟩ = 1.0` is required for a usable point; a
   value below 1 is a bug and a STOP, and it is recorded in the point's artifact.
6. **No `⟨S_z⟩`, no phase transition, no Kondo resonance** is claimed from this map, at any
   resolution.

## 7. Sources

* `docs/P6_K_evidence_review.md` — the measurements behind every threshold in this document.
* `results/p6k_evidence.json` — sections 1–13, including the gate power tables
  (`13_gate_power`) and the exposure plans (`12_exposure_planning`).
* `src/statistics.py` — `SOKAL_C`, `WINDOW_FRACTION = 0.10`, `AGREEMENT_TOL = 0.20`, `estimate`.
* P6-G (lattice ladder), P6-H C2/C3/C7 (sector and chain conventions), P6-I R3 (excursion floor),
  P6-J (unit of analysis, S5 size 0.750).
