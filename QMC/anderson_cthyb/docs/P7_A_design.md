# P7-A — Statistically controlled 2D local-moment map: frozen Pilot design

**Stage:** P7-A. **Status: design frozen, prerequisites verified, sampling NOT launched.**
**Scope executed so far:** section 2 (evidence preservation), section 3 (physical parameter
mapping), section 4 (point registry), section 5 (freeze), section 10 (budget). Sections 6–9
require a frozen set of acceptance criteria; see §7 of this document.

**Machine-readable companions:**
`results/p7a_mapping.json` (section 3 + section 8.C), `results/p7a_point_registry.json` (section 4).

---

## 1. Authorization status — the received text is incomplete

The P7-A authorization as received ends mid-sentence:

> "G4 — Primary-observable statistical diagnostics"

Section 11 ("Acceptance gates") therefore names G1, G2, G3 and the first four words of G4, and any
decision-gate question list is absent. Section 2.4 instructs: *"Freeze the P7-A design **and
acceptance criteria**."* The acceptance criteria cannot be frozen from the received text, so
**no P7-A sampling has been launched and none will be launched** until the remainder of section 11
arrives. This is not a judgement about the gates that are visible; it is the rule of section 2.4
applied to an incomplete input, and it is the same rule this project has applied throughout
(AGENTS.md: "Do not proceed to the next stage until the current stage passes").

Everything below is the work that does **not** depend on the missing gates. Nothing in it
generates new Monte Carlo data.

## 2. Section 2 — evidence preservation, verified

| prerequisite | check | result |
|---|---|---|
| P5 baseline | `tools/p6_baseline_check.py` | **`P5 baseline intact (133/133 files bit-identical, 44 P6 files added)`** |
| P6-L2 manifest | `results/p6l2_checkpoint_v2.json` | `all_checks_pass = true`, 483 files |
| P6-M manifest | `results/p6m_checkpoint_v2.json` | `all_checks_pass = true`, 530 files |

All historical verdicts are preserved unedited: P6-M **PASS** with reservations, P6-K/P6-L2
**STOP**, P6-I/P6-H/P6-J **FAIL / INCONCLUSIVE** as recorded. `AUTONOMOUS_PROGRESS.md` is frozen
and was not touched. No file in the accepted record was modified by this stage; the two results
files this stage writes (`p7a_mapping.json`, `p7a_point_registry.json`) and the two tools are
**new** files, which is why the baseline checker reports the added-file count growing rather than
any file changing. Note the standing hazard: the baseline checker enumerates the P5 baseline plus
new files, so **new `docs/` and `results/` files are invisible to it** and must be covered by the
P7-A checkpoint (§8).

## 3. Section 3 — the physical parameter mapping, verified in the code

### 3.1 What the code actually does

`src/phase_scan.py::point_of(x, y, beta, n_tau, gamma=1.0, D=10.0)`:

```
U = y * gamma          eps_d = -x * U          x in [0, 1] enforced, y > 0 enforced
```

So, exactly and with no approximation,

> **X ≡ ε_d/U = −x_P5** and the particle-hole symmetric point **X = −1/2 ⟺ x_P5 = 1/2**.

Verified numerically for the whole candidate table (`results/p7a_mapping.json::A_coordinate_mapping`),
including the exact-diagonalisation identity at the symmetric point: at `x = 0.5` the ED returns
`n_up = n_dn = 0.5` and `D_occ = 0.25`, hence `M_loc² = n_up + n_dn − 2 D_occ = 0.5` — the
half-filled value. That is a check on the coordinate claim, not an assumption about it.

`x` is enforced to `[0, 1]`, so `X` is confined to `[−1, 0]`: **the design plane is the strip
X ∈ [−1, 0], not a symmetric box.** Tabulating `βU` and `D/U` as section 3 requires, with
Γ = 1 the energy unit:

| y_P5 | U | X = −x | βU | D/U | Y_nominal = Γ/U |
|---|---|---|---|---|---|
| 6 | 6 | −x | 60 | 1.6667 | 0.16667 |
| 3 | 3 | −x | 30 | 3.3333 | 0.33333 |
| 1 | 1 | −x | 10 | 10.0000 | 1.00000 |

`n_bath = 4`, `D = 10`, `β = 10` at every accepted point.

### 3.2 The four objects section 3 asks to be distinguished

**(i) The nominal scalar Γ.** `GAMMA = 1.0` in `src/phase_scan.py`, entering the Hamiltonian three
times, all with the same number: `Parameters(gamma=point.gamma)`,
`flat_band_discretisation(D, gamma, n_bath)`, and `Hybridization(beta, gamma, D)`. The module
docstring of `src/hybridization.py` fixes its meaning: `Gamma = pi rho_0 |V|^2`, flat band
`rho(eps) = rho_0` on `|eps| <= D`, `mu = 0`.

**(ii) The continuous target hybridization function.**

```
Delta(tau)     = -(Gamma/pi) int_{-D}^{D} d eps e^{-eps tau}/(1 + e^{-beta eps})
Delta(i w_n)   = -i Gamma sgn(w_n) [1 - (2/pi) arctan(|w_n|/D)]
Delta(z)       = (Gamma/pi) log((z + D)/(z - D))            [matsubara_generic]
```

**The low-energy width of this target is exactly Γ.** Continuing `Delta(z)` to `z = omega + i0+`
inside the band, `arg((z+D)/(z-D)) -> pi`, so `-Im Delta^R(omega) = Gamma` for every
`|omega| < D` and `0` outside. `results/p7a_mapping.json::B_gamma.continuation_check` measures it:

```
omega = 0.0  0.5  2.0  9.0   ->  -Im Delta^R / Gamma = 1.000000000000
omega = 10.5 20.0            ->  -Im Delta^R / Gamma = 0.000000000001, 0.000000000000
```

**(iii) The four-level discrete bath — what the sampler and the ED actually consume.** It is the
4-node Gauss–Legendre quadrature of (ii):

```
eps_k  = D * x_k,   |V_k|^2 = (Gamma/pi) * (D * w_k),   (x_k, w_k) = leggauss(4)
eps_k  = [-8.611363116, -3.399810436, +3.399810436, +8.611363116]
|V_k|^2= [ 1.107256362,  2.075842500,  2.075842500,  1.107256362]     sum = 6.366197724
```

Two structural facts, both measured:

* The quadrature is **moment-exact**. `sum_k |V_k|^2 eps_k^n` reproduces
  `(Gamma/pi) int_{-D}^{D} d eps eps^n` to `< 9e-16` relative for `n = 0, 2, 4` (odd moments vanish
  exactly by the symmetric nodes/weights). Gauss–Legendre with 4 nodes is exact through degree 7.
* **This bath has no constant low-energy width, and in particular its width at the Fermi level is
  exactly zero**: `sum_k |V_k|^2/(0 - eps_k) = 0.0` exactly, because the nodes come in `±` pairs
  with equal weights. Its small-`omega` behaviour is `Delta_disc(omega) ~ -0.389045 * omega`, an odd
  function with no constant term. `0.389` is a *slope*, not a width.

**(iv) The nominal Γ is therefore a width for (ii) and only a label for (iii).** For the discrete
bath on its own, at least three inequivalent numbers could be called "the hybridization strength":
`Γ = 1` (the continuum target's width, which the bath was built to represent), `0` (the discrete
bath's value at the Fermi level), and `0.389 U`-scale (its slope there). None is wrong; they are
different objects.

### 3.3 The ambiguity section 3 asks to be reported, and the proposed coordinate

**Reported:** `Y = Delta/U` is **not uniquely defined for the four-level bath**, for the reason in
3.2(iv) — the quantity it names exists for the continuum target and has three candidate values for
the discrete bath.

**Proposed, consistently and without substitution:** take

> **Y ≡ Γ/U**, with Γ the nominal scalar of 3.2(i) — i.e. the *continuous target's* low-energy
> width of 3.2(ii).

Reasons, all checkable: it is uniquely defined (`-Im Delta^R(omega) = Gamma` exactly inside the
band, measured); it is the object the four-level bath is the quadrature *of*; it is the coordinate
already implicit in every accepted point (the accepted axis is `y = U/Γ`, so `Y = 1/y_P5` exactly,
and no accepted data needs re-parameterisation); and the alternatives are not unique. Because the
model actually sampled is the discrete bath, **every value on the resulting map is a finite-bath
value**, which section 8 requires to be labelled rather than glossed — §5.4 below does that.

**Axis orientation, stated because the two coordinate systems run opposite ways.** `Y = 1/y_P5`, so
the pilot's "weak hybridization / local-moment-like" direction is **small Y** (large `y_P5`), and
"stronger hybridization" is **large Y**. In the accepted grid `y_P5 ∈ {1, 2, 3, 4, 6}`, i.e.
`Y ∈ {1, 1/2, 1/3, 1/4, 1/6}`.

## 4. Section 4 — the point registry

`tools/p7a_registry.py` builds `results/p7a_point_registry.json` from the artifacts themselves
(read-only; per-chain `M_loc²` from the raw per-chain arrays where the artifact stores them, from
`per_chain[*].estimates` where it stores those instead, and from the pooled record for P5). Every
entry carries: original `(x, y)`, physical `(X, Y)`, the Hamiltonian tuple, the bath string, the
sampler class and `M1_REPEATS`, `n_tau` and `h`, chain count, seeds, measurement counts, `M_loc²`
with both an independently computed **across-chain standard error** and the artifact's own
**recorded pooled error**, the source's quality flags, and the source file's sha256.

**48 cell entries from 20 sources.** By stage: P5 25, P6-C/E1 5, P6-C/E2 2, P6-C/E2F 1, P6-G 6,
P6-H 1, P6-L1 6, P6-M 2.

### 4.1 Compatibility, computed not assumed

Every entry is tested against the reference tuple `(β = 10, Γ = 1, D = 10, n_bath = 4)` and the bath
string `flat_band_discretisation(D=10.0, Gamma=1.0, N_b=4)`. `n_tau` is deliberately **not** part of
the test: a rung is a lattice resolution, not a different Hamiltonian (P6-G's finding). All 48
entries pass both tests, so no result in the record is excluded for being a different model — the
segregation that follows is about *statistics and sampler*, not about incompatible physics.

### 4.2 What may be reused, and what may not

**Eight cells are production-grade** (arm E or the accepted arm D reference, ≥ 12 chains), and
**all eight are at `x ∈ {0, 1}`, i.e. `X ∈ {0, −1}`**:

| X | Y | point | source | rungs | chains |
|---|---|---|---|---|---|
| 0 | 1/6 | `x0_y6` | P6-M | 128 | 12 (arm E) + 12 (arm D) |
| −1 | 1/6 | `x1_y6` | P6-L1 | 64, 96, 128 | 12 each (arm E) + 12 each (arm D) |

`X = −1/2` **has never been sampled with the production move set at any `n_tau`.** The only two
datasets that touch it are P5's column `x = 0.5` (2 chains, `n_tau = 64`, base `Sampler`, 23/25
points flagged `INSUFFICIENT` by that stage's own report) and P6-C/E1's `x0.5_y6` (same exposure,
and the whole E1 set is recorded as non-production by P6-K). By section 4's explicit instruction,
**neither may be treated as a production-quality measurement**, so the interior of the map —
including its required symmetric point — must be re-sampled.

The P5 grid is carried in the registry as **coverage evidence only** (`M_loc²` pooled, 2 chains,
non-production sampler, `INSUFFICIENT` flags recorded per point in
`p7a_point_registry.json::p5_per_point_status`). It is used in §5.3 to place one point, and is
never quoted as a map value.

### 4.3 A discrepancy the registry records rather than reconciles

For P6-L1 at `x1_y6`, the across-chain SEM and the artifact's recorded pooled error disagree by up
to **3.2×** (rung 128 arm E: SEM 0.001550 against recorded 0.005011; arm D: 0.002286 against
0.004386). The recorded quantity comes from a `pooled_concat` estimator that concatenates the 12
chains into one series, which mixes between-chain with within-chain variance. Both numbers are
carried in the registry. **This matters for section 8 and is stated now**: under either reading the
worst accepted production cell is `±0.0050` in absolute `M_loc²`, still inside the section-8
statistical target of 0.01, so the discrepancy does not change any decision here — but it is the
size of the disagreement and it is not smoothed away.

## 5. Section 5 — the frozen Pilot design

**Frozen before any new sampling.** Reference model: `β = 10`, `Γ = 1`, `D = 10`, `n_bath = 4`;
sampler `ArmE` (M4 `split_merge` enabled, `M1_REPEATS = 1`), one `Sampler` per chain,
`n_therm = 3000`, `n_meas = 16000`, `measure_every = 1` → 19 000 sweeps per chain, seeds 101–112,
RNG `numpy.random.PCG64(SeedSequence(seed).spawn(n))`. Raw per-chain measurements retained.

### 5.1 The points, and why each is there

Section 5's coverage requirements A–E are met with **E satisfied entirely from accepted data**, and
**four new points**, which is the stated cap.

| id | requires | (x_P5, y) | (X, Y) | status | rationale |
|---|---|---|---|---|---|
| **E-1** | E | (1, 6) | (−1, 1/6) | **reused**, P6-L1 arm E rungs 64/96/128 | accepted production exposure; one half of the p-h pair |
| **E-2** | E | (0, 6) | (0, 1/6) | **reused**, P6-M arm E rung 128 | accepted production exposure; P6-M measured the p-h relation between these two points at `+0.268 %` (D) / `−0.047 %` (E), z = +0.55 / +1.99 |
| **P1** | **A**, **B** | (0.5, 6) | (−1/2, 1/6) | **new** | the exactly particle-hole symmetric point (`ε_d = −U/2`, ED gives `M_loc² = 0.5` there) and, at `Y = 1/6`, the weakest hybridization in the design |
| **P2** | **C** | (0.5, 1) | (−1/2, 1) | **new** | stronger hybridization by a factor of six in `Y`, at the *same* `X` — so (P1, P2) is a clean one-dimensional slice on which the p-h identity holds at both ends and the lattice-measure bias is the only systematic in their difference |
| **P3** | **D** | (0.25, 6) | (−1/4, 1/6) | **new** | on the steep edge of the existing coarse map (§5.3) |
| **P4** | **D**, E | (0.75, 6) | (−3/4, 1/6) | **new** | the p-h mirror of P3: a **second p-h pair, placed where `M_loc²` varies fastest**, which is the most sensitive available test of whether the ≈+1 % rung-128 model offset is point-independent (P6-K's open question) |

### 5.2 Lattice resolutions

Section 6 requires at least one additional resolution at representative points and explicitly says
`n_tau = 128` is not assumed converged. The rung plan is therefore:

| point | `n_tau = 128` | `n_tau = 96` |
|---|---|---|
| P1 | 12 chains | **12 chains** |
| P2 | 12 chains | — |
| P3 | 12 chains | — |
| P4 | 12 chains | **12 chains** |

Six new cells, **72 chains**. `n_tau = 192` or `256` is **not** in the design: at `m = 12` it does
not fit the section-10 budget (§6), and section 6 makes it conditional on both a predeclared
convergence test requiring it *and* the budget permitting.

### 5.3 Point selection is not "points expected to pass"

Section 5 forbids choosing points by whether they are expected to pass. Recorded here for the audit:
P1 and P2 are the two points in the design that P5's own report would call *least* trustworthy if
reused (both are `INSUFFICIENT` there), P4 sits on the edge of the region where the accepted map is
most discretisation-limited, and none of the four has any prior production-grade measurement. The
selection is driven by the coverage requirements A–E and by where the p-h test has the most power.

P3 and P4 are placed using the rung-64, 2-chain **non-production** P5 map, which moves from
`M_loc² = 0.307` at `x = 0` to `0.891` at `x = 0.25` at `y = 6` — the steepest edge present in the
record. Section 5's escape clause is invoked explicitly: **this is a predeclared coarse-coverage
placement on a steep edge, not a claim about where the crossover boundary is.** P5's own statistics
are flagged `INSUFFICIENT` at 23 of 25 points, so no boundary location is asserted anywhere in this
design, and section 9's map will not draw one.

### 5.4 What the design declares about its own limits, in advance

* The map is a **finite-bath result** (section 8's alternative to a controlled bath comparison —
  §6.4 below explains why the controlled comparison is not available in the observable).
* The map is a **`n_tau = 128` map with a 96-rung check at two points**, not a converged-lattice map.
* Arm E only. The two-arm D/E comparison of P6-L1/P6-M is **not** part of this Pilot; the evidence
  that the arm does not move the primary observable is P6-M's arm D vs arm E agreement on `M_loc²`
  at `x0_y6` (0.64σ). Stating this is a deviation from the accepted stages' protocol and it is
  declared rather than buried.
* **The chain count `m = 12` is adopted, not independently fixed**: it is the exposure at which
  P6-M validated M1′/M2′. Section 10 forbids reducing the required chain count silently, so this is
  the place it is said out loud — and it is exactly the kind of quantity the missing section-11
  gates would pin down. See §7.

## 6. Sections 6–8 — protocol, analysis, and systematic control, as designed

### 6.1 Primary observable and identities (section 7)

`M_loc² = l_single/β` per chain, with `n_up = l_up/β`, `n_dn = l_dn/β`, `D_occ = l_up_dn/β`, and
the two identities checked on every chain: `P_empty + P_single + P_double = 1` and
`M_loc² = n_up + n_dn − 2 D_occ` (P6-M measured the residual at exactly `0.0` on 24/24 chains).
`⟨sign⟩` is tracked per chain; `⟨sign⟩ < 1` is a stop condition, not a result (AGENTS.md).
`P_empty`, `P_single`, `P_double`, order diagnostics, sector residence times, acceptance tables,
integrated autocorrelation times and effective sample sizes are recorded per chain.

The frozen M1′/M2′ procedures are applied **without recalibration**, by *importing*
`tools/p6l2_readjudicate.py` and `tools/p6l2_m2.py` as P6-M did — no constant is retyped. The
`order` sub-test is reported as INCONCLUSIVE when its uncertainty is not certified, which P6-M
measured to be the expected outcome at this exposure (2.4×–4.8× short), and which section 7
explicitly does not treat as a failure of the primary observable.

### 6.2 Section 8.A — Monte Carlo statistical error

Paired, autocorrelation-aware: `τ_int` plateau and binning, both carried, disagreement reported.
Target, **frozen here**: standard error **≤ 0.01 absolute** in `M_loc²`. The evidence that 12 chains
at 16 000 measurements reach it is P6-M's `±0.001946` (arm E) at `x0_y6`, and the worst accepted
production cell `±0.0050` under the conservative reading of §4.3 — a factor 2–5 inside the target.

### 6.3 Section 8.B — imaginary-time lattice error

Target, **frozen here**: **≤ 0.01 absolute** in `M_loc²`, supported by a convergence analysis rather
than by overlap. The bound comes from measurements already in the record, not from assumption:

| quantity | value | source |
|---|---|---|
| `Δ_h M_loc²` = `M_loc²(96) − M_loc²(128)`, arm E, `x1_y6` | **0.000438** | P6-L1, 12 chains each |
| same, arm D | 0.001597 | P6-L1 |
| `M_loc²(128) − M_loc²(ED)`, arm E, `x1_y6` | +0.004249 | P6-L1 + P6-L1 ED oracle |
| same, arm D | +0.001714 | P6-L1 + oracle |
| `M_loc²(64) − M_loc²(ED)`, arm D, `x1_y6` | +0.045 | P6-G |

The rung-96→128 difference is `4.4e-4` and the rung-128 offset from ED is `≤ 4.3e-3`, so the
lattice systematic at 128 is bounded **below the 0.01 target** by measurement. The pilot will
recompute `Δ_h M_loc²` at P1 and P4 and report it with propagated independent-run uncertainty. Per
section 8, **a non-significant difference is not proof of convergence**, so the claim rests on the
measured offset against the ED oracle, not on the overlap of two error bars.

### 6.4 Section 8.C — finite-bath error, and why the map is labelled finite-bath

Two routes were attempted; the second is not available at this machine, and that is a result.

**Route 1 (available, and it is large).** The bath enters both the sampler and the ED through one
object, `Δ(τ) = Σ_k |V_k|² G_k(τ)`. Comparing that sum against the exact continuum kernel on the
sampler's own lattice, `results/p7a_mapping.json::D_finite_bath_control.D1_bath_kernel_ladder`
(`max|Δ_nb − Δ_cont| / max|Δ_cont|` and `rms/scale`):

| `n_bath` | 2 | **4** | 6 | 8 | 12 | 16 | 24 |
|---|---|---|---|---|---|---|---|
| `max/scale` | 2.11e-1 | **1.20e-1** | 8.44e-2 | 6.62e-2 | 4.83e-2 | 4.06e-2 | 3.03e-2 |
| `rms/scale` | 1.00e-1 | **7.44e-2** | 6.13e-2 | 5.29e-2 | 4.18e-2 | 3.41e-2 | 2.27e-2 |

(`n_tau = 128`; the `n_tau = 96` rung is within a few per cent of the same numbers.) **The
four-level bath deviates from the continuum it represents by 12 % in the kernel and 7.4 % rms, and
the convergence is slow** — 24 nodes still leave 3 %. The cause is structural and worth naming: the
Gauss–Legendre nodes are at `|ε| = 3.40, 8.61`, so **no node lies anywhere near the Fermi level**;
the discretisation resolves the band edges, not the low-energy physics that sets the local moment.

This error is **common to the sampler and to the ED oracle**, because both consume
`flat_band_discretisation` — which is exactly what the P6-L1 oracle's own `caveat` says ("the oracle
shares the `n_bath = 4` truncation ... it is not an independent bath"). It follows that the
`M_loc²` offsets measured in §6.3, and every lattice-measure finding of P6-G and P6-M, are *lattice*
effects and say nothing about this axis. **The bath axis has never been quantified in this record
until now, and it is larger than the lattice axis.**

**Route 2 (not available).** The controlled comparison at the level of the observable would be an
ED ladder in `n_bath` at fixed `U, ε_d, β, D, Γ`. It cannot be run: `small_bath_ed` builds dense
`2^(2(n_bath+1))` matrices, one per spin-orbital, so `n_bath = 6` needs fourteen 16384² float64
matrices at ~2 GB each and raises `_ArrayMemoryError` (31.7 GB total, 15.9 GB free at the time).
The feasible ladder stops at `n_bath = 5` — and **`n_bath = 5` is not a step of a convergence
ladder**: `leggauss(5)` places a node at `ε = 0` with weight 0.5689, so the discrete hybridization
has a *pole* at the Fermi level. The measured `n_bath = 4 → 5` ED difference confirms it is a
different model rather than a finer one — at `x0.5_y6`, `M_loc²` moves by −19.98 % and `χ_loc` by
−89.43 % while `n_up` is unchanged to 4 decimal places; at `x1_y6`, `+81.43 %` and `−46.39 %`. Those
numbers are recorded as evidence that odd `n_bath` is structurally different, and they are
explicitly **not** used as a truncation bound.

**Consequence, declared.** Section 8's instruction is "either provide a controlled comparison or
label the map as a finite-bath result." Route 1 is the controlled comparison that *is* available,
and it says the bath error is real and of order 7 % in the kernel; Route 2 would be needed to turn
that into a number in `M_loc²` and cannot be run here. Therefore: the pilot's map is labelled a
**finite-bath result** at `n_bath = 4`, the kernel deviation is recorded as the quantified scale of
the limitation, and **no global lattice or bath correction is applied to any point** (section 8
forbids estimating a global correction from one or two points). Points are labelled
`SYSTEMATICALLY_UNRESOLVED` only if the *lattice* target of §6.3 cannot be demonstrated for them;
the bath limitation applies to the map as a whole and is carried as a map-level label rather than
per-point, because it is common to every point by construction.

## 7. Section 11 — the acceptance gates, and what is blocked

| gate | status |
|---|---|
| **G1** Physical coordinate mapping verified | **satisfied** — §3: `X = −x_P5` read from the code, `Y = Γ/U` with the ambiguity reported and a coordinate proposed, p-h symmetry `X = −1/2` checked against an exact ED identity, `βU`, `D/U`, `n_bath` recorded |
| **G2** Bath model and its limitations explicitly defined | **satisfied** — §3.2 and §6.4: the continuum target, the discrete bath, the moment-exactness, the absent width, the 7.4 % kernel deviation, and the finite-bath label |
| **G3** New sampler preserves the intended physical distribution | **designed, not yet testable** — the sampler is `ArmE` unchanged and `tools/p6h_verify_kernel.py` / `tools/p6h_kernel_verification.json` already cover its detailed balance. The gate's *evidence* would be the run itself (bitwise anchor, `⟨sign⟩ = 1`, identity residual, move-table agreement), which needs data |
| **G4** Primary-observable statistical diagnostics | **text truncated mid-sentence.** The gate is unreadable |

Two things therefore cannot be frozen, and both are load-bearing: **the remainder of G4 onward**,
and **whether the four visible gates are all of them**. A design frozen against a partial gate list
would be frozen against a criterion set that the stage itself treats as authoritative, which is
precisely the failure mode this project has already paid for once (memory: *write the verdict only
after the gate finishes*; P5 was documented PASS while its gate was still running).

**Decision: STOP at the pre-sampling boundary.** Design frozen, prerequisites verified, no sampling
launched. The single input needed to proceed is the remainder of section 11 from
"G4 — Primary-observable statistical diagnostics" onward, including any decision-gate question list.

## 8. Section 10 — the budget, computed from the accepted ledgers

Hard limit: **3600 s (60 min) of aggregate sampler wall-clock for new P7-A sampling**, at most two
concurrent workers. Rates are taken from the two accepted ledgers rather than assumed — `ArmE` only,
19 000 sweeps per chain, per-chain wall seconds:

| source | `n_tau` | median | min | max | spread |
|---|---|---|---|---|---|
| P6-L1 (72 chains at 2 workers) | 64 | 28.3 s | 24.9 s | 42.5 s | 1.71× |
| P6-L1 | **96** | **29.1 s** | 25.0 s | 44.8 s | 1.79× |
| P6-L1 | **128** | **33.6 s** | 29.3 s | 39.1 s | 1.33× |
| P6-M (12 chains, 12-way concurrency) | 128 | 41.9 s | 21.9 s | 135.0 s | 6.16× |

`ArmC`/`ArmD` are 1.39× `ArmE` at the same rung. P6-M's wide spread is *contention*, not
configuration: its minimum (21.9 s) is the uncontended cost and matches the per-chain CPU time. The
P6-L1 numbers are the right instrument for this budget because they were taken at the same two-worker
concurrency this Pilot is limited to. Machine-speed variation is bounded using the P6-M cost audit's
reference cells, whose worst observed inflation against its own projection was **1.26×**
(`x0_y6_ntau128_D`); all other reference cells were 0.97×–1.02×.

**The frozen design costs**

```
4 points x 12 chains x n_tau=128 : 48 x 33.6 s = 1613 s
2 points x 12 chains x n_tau= 96 : 24 x 29.1 s =  698 s
                                     total     = 2311 s = 38.5 min = 64.2 % of 3600 s
```

and at the worst observed inflation factor 1.26× it is **2912 s = 48.5 min = 80.9 %** of the hard
budget. Both readings fit, so **no reduction is required by section 10** — the four new points and
both ladder rungs stand, and the design is frozen as written in §5. The reductions that were
considered and *not* needed are recorded so the choice is visible: dropping P4's 96-rung would save
349 s, and dropping to four points at 128 only would save 698 s; neither is applied.

What is excluded by the budget, and said so explicitly rather than discovered at run time: a third
lattice rung (`n_tau = 192/256`) at `m = 12`; a second arm D at any new point; and any increase of
`m` above 12. Section 10's arithmetic — a 25-point Tier-1-style design would need roughly
`25 × 2 × 12 × 33.6 s ≈ 5.6 h`, sixty times the Pilot budget — is the reason the Pilot is four
points and not a scan, and it is recorded here as the measured basis for that.

## 9. What this document does not do

It adds no parameter point, runs no Monte Carlo, moves no threshold, and reclassifies no historical
verdict. Sections 6–9 of the authorization (sampling, measurement, map generation) are **designed
and specified but not executed**; section 11's gates are **partially unreadable**; and the decision
at the end of P7-A is therefore **STOP**, at the pre-sampling boundary, pending the remainder of the
authorization.

## 10. Known limitations of the work completed here

1. **G4 onward of section 11 is missing**, so the acceptance criteria are not frozen (§7).
2. **`Y = Γ/U` is a proposed nominal coordinate, not a derived one.** The derivation shows the
   continuum width is exactly Γ and that the discrete bath has none; it does not show that `Γ/U` is
   the only reasonable reading of "Δ/U". §3.3 says so and gives the alternatives.
3. **The finite-bath error is quantified in the kernel, not in `M_loc²`** (§6.4). Turning 7.4 % of
   kernel deviation into an error bar on the observable requires an ED ladder this machine cannot
   run. The map carries a map-level finite-bath label instead of a per-point systematic.
4. **The registry's two error estimators disagree by up to 3.2×** (§4.3) and are both reported.
5. **P5's coverage evidence is non-production by its own stage's judgement**, so the placement of P3
   and P4 rests on a 2-chain, rung-64, base-sampler map. §5.3 states that no boundary is claimed.
6. **`m = 12` is adopted from P6-M rather than fixed by this stage** (§5.4), because the text that
   would fix it is in the missing part of section 11.
7. `tools/p7a_mapping.py` and `tools/p7a_registry.py` are new analysis code and are covered by the
   P7-A checkpoint rather than by the baseline checker (§2).
