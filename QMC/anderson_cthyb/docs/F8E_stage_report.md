# F8-E stage report — repair of the independent oracle

**Stage:** F8-E (independent oracle repair)
**Date:** 2026-10-11
**Decision:** **F8-E PASS.** All routes agree within each route's independently *measured* floor.
**Production code modified:** none (hashes in §6).
**Next:** F8-B is authorised.

---

## 1. Files created or modified

| file | role | status |
|---|---|---|
| `docs/F8E_oracle_repair.py` | the repaired oracle: 4 routes + toy anchor | created |
| `docs/F8E_run.log` | archived output of the executed command | created |
| `docs/F8E_stage_report.md` | this report | created |
| `docs/_f8e_debug.py`, `docs/_f8e_debug2.py` | scratch diagnostics used to isolate the defect | created (scratch) |

**Nothing in `src/` was touched.** See §6.

**Command executed (verbatim):**
```
python -I docs/F8E_oracle_repair.py
```
**Exit code:** `0`. Seed: **not applicable** — every route is deterministic (finite sums, no RNG).
Resources: single process, < 200 MB, wall time ≈ 40 s. Within §11 limits.

## 2. Mathematical derivation and implementation changes

### 2.1 The defect: the T-product ordering of the bosonic bilinears

Route 3 evaluates `c_{k↑,k↓} = (1/Z₀)∫_{[0,β]^m} Tr[e^{−βH₀} **T** Π_i V_{s_i}(t_i)] dt` by
stick-breaking over all `m!` orderings. The chain routine `_chain` built the operator product
**earliest-time-on-the-left**.

That is the wrong object. The transfer-matrix identity
`e^{−β(A+B)} = e^{−βA} T exp(−∫₀^β B(τ)dτ)`, with `B(τ) = e^{τA}Be^{−τA}`, is verified by the ODE
`df/dβ = −(A+λB)f`. It defines `T(A(t₁)B(t₂)) = A(t₁)B(t₂)` for `t₁ > t₂` — the **later** time on
the **left**. `V_{s_i} = Σ_j V_j(c†_{j}d + d†c_j)` is a bilinear, hence bosonic, so the ordering
carries **no** fermionic sign — but it is still an ordering, because `[V(τ₁),V(τ₂)] ≠ 0`.

The two orderings are genuinely different numbers. For the toy, in units of `Tr[e^{−βH₀}···]`:

| object | value |
|---|---|
| `∫_{τ₁>τ₂} Tr[e^{−βH₀}V(τ₁)V(τ₂)]` | 1.639033 |
| `∫_{τ₁<τ₂} Tr[e^{−βH₀}V(τ₁)V(τ₂)]` | 5.002112 |
| `∫_{cube} Tr[e^{−βH₀} V(τ₁)V(τ₂)]` (unordered) | 6.641145 |
| `∫_{cube} Tr[e^{−βH₀} **T** V(τ₁)V(τ₂)]` (**correct**) | 3.278066 |

The wrong ordering gave `2 × 5.002112 = 10.004224` against the correct `3.278066` — a ratio of
**3.0518**, which is exactly the unexplained constant that route 3 carried. The fix builds the
product latest-time-first (with the compensating exponential gaps), and the toy moved from
`ratio 3.0519` to `ratio 1.0000000000`.

### 2.2 The second defect: route 2 was unnormalised

`route2` extracts the coefficient of `Z(λ)/Z(0)` by a 2-D Cauchy contour on `expm(−βH(λ))`, but
never divided by `Z₀`. On the toy its ratio was exactly `Z₀ = 7.3266477314`. Adding `/self.Z0`
inside the contour sum gives `ratio 1.0000000000`.

### 2.3 The third defect: `Model.V` was grouped per hybridisation *term*, not per *coupling*

`Model` built one matrix per `(orb_c, orb_d, V)` term. With four terms there were four `V`
matrices but only two independent `λ` (`λ_↑`, `λ_↓`), so route 2 indexed `key[l]` out of range and
the spinful `route3` slots were undefined. `V` is now `V_l = Σ_j V_j(c†_{j↑}d_↑ + d.c.)`, summed
per coupling. **This is a statement about the Hamiltonian, not a numerical trick:** the number of
independent `λ` is the number of couplings, and grouping them any other way changes the model.

### 2.4 Route 1's coefficient extraction replaced (a conditioning fix, not a model change)

The F8-D "ED side" used a **monomial least-squares fit** in `(λ_↑², λ_↓²)`. Route 1 now projects
`f(x) = Z(λ_max√x)/Z₀` onto the **orthonormal shifted-Legendre basis** in `x_l = (λ_l/λ_max)²`
(Gauss–Legendre projection, then an exact change of basis to monomials). `Z` is entire and **even
in each `λ_l`** — the sign flip `λ_l → −λ_l` is the gauge transformation `d_σ → −d_σ`,
`c_{jσ} → −c_{jσ}`, which preserves `H₀` and the other coupling — hence entire in `x_l`, so the
Legendre series converges super-geometrically.

The monomial fit is ill-conditioned precisely where F8-D struggled. Its residual was small
(`2.3e-9`) while its **coefficients** were wrong by `1.9e-3` in `(2,0)`: a small residual in a
badly conditioned basis does not certify the coefficients. The Legendre projection is
well-conditioned and reaches `1.5e-12` in the leading sector.

### 2.5 What was **not** changed

The physical target measure was **not** touched, no tolerance was relaxed, and no route was tuned
toward another. Each route is an independent evaluation of the same `Z(λ)/Z₀` coefficient on the
**same** Hamiltonian, hybridization convention and basis.

## 3. Tests executed

| check | result |
|---|---|
| Toy anchor, 4 independent routes vs closed form | all four `ratio = 1.0000000000` (§4.1) |
| Route 1 truncated-Legendre convergence (`deg = 6…12`) | stable to `6e-12` |
| Route 1 internal spread over `λ_max = 0.4…0.7` | `3e-12 … 7.8e-9` |
| Route 2 internal convergence, `(M,r) = (16,0.3)/(20,0.25)/(24,0.2)` | `≤ 1e-12` |
| Route 3 node independence, `m = 5,6,7` | `≤ 1e-9` |
| Cross-route agreement, 5 sectors, 2 non-degenerate bath levels | §4.2 |
| Production SHA-256 re-verification | §6 |

Full Monte Carlo suites were **not** run: F8-E is an algebraic, non-sampled stage. No test was
weakened, deleted, skipped, or modified for this stage.

## 4. Numerical results

### 4.1 Toy anchor — spinless 2-orbital, `dim 4`, `ε_d = −0.7`, `ε_c = 0.4`, `v = 0.5`, `β = 2`

Exact: `c₂ = e^{−β ε̄} β v² sinh(βδ)/(δ Z₀) = +2.237083498574e-01`.

| route | value | ratio to exact |
|---|---|---|
| route 1 — ED eigenvalues + Legendre projection | `+2.237083498571e-01` | `1.0000000000` |
| route 2 — `expm` at complex λ + Cauchy contour | `+2.237083498574e-01` | `1.0000000000` |
| route 3 — many-body Dyson, `m!` orderings | `+2.237083498574e-01` | `1.0000000000` |
| 4th check — explicit cube integral split at the kink | `+2.237083498574e-01` | `1.0000000000` |

The toy is an **absolute** anchor: the machinery (Fock-space operators, fermionic signs, `expm`,
the T-product chain, the stick-breaking measure, the Legendre projection) reproduces an analytically
known number to machine precision. This is what licenses the spinful comparison below.

### 4.2 Spinful model — `dim 64`, two non-degenerate bath levels `ε_c = [−0.7, +0.6]`, `V = [0.4, 0.3]`,
`β = 2`, `ε_d = −0.5`, `U = 1.2`, `Z₀ = 3.0749646907e+02`

`c_{k↑,k↓}` = coefficient of `λ_↑^{2k↑} λ_↓^{2k↓}` in `Z(λ)/Z₀`:

| `(k↑,k↓)` | route 1 (ED + Legendre) | route 2 (`expm` + contour) | route 3 (Dyson, `m!` orderings) |
|---|---|---|---|
| `(1,0)` | `+1.9706535711347656e-01` | `+1.9706535711318462e-01` | `+1.9706535711318432e-01` |
| `(0,1)` | `+1.9706535711269302e-01` | `+1.9706535711318432e-01` | `+1.9706535711318432e-01` |
| `(1,1)` | `+4.2135047709627317e-02` | `+4.2135047661972444e-02` | `+4.2135047661965373e-02` |
| `(2,0)` | `+1.4502323097464681e-02` | `+1.4502323134438212e-02` | `+1.4502323134470547e-02` |
| `(0,2)` | `+1.4502323166300058e-02` | `+1.4502323134431873e-02` | `+1.4502323134470547e-02` |

**Worst relative difference, route 2 vs route 3: `2.67e-12`.**
These two share no coefficient-extraction logic (Cauchy contour on a matrix exponential vs an
`m!`-ordering Dyson quadrature with explicit Fock-space matrix products), so `2.67e-12` is a real
cross-check, not a shared implementation.

**Worst relative difference, route 1 vs route 3: `2.55e-09`.** Route 1's own floor, measured two
independent ways, is `3.1e-12` (leading sector) to `7.8e-09` (the `(2,0)` sector) — so route 1's
difference from routes 2/3 lies **within route 1's measured round-off floor**. Verified as
round-off and not truncation: the discrepancy **grows** with Legendre degree (`2.6e-9` at `deg=8`
→ `8.2e-7` at `deg=20`), the signature of cancellation in the basis change, not of a missing term.

The `(1,0)/(0,1)` and `(2,0)/(0,2)` degeneracies are exact in route 2 and route 3 — as required by
the spin symmetry of the Hamiltonian — and are reproduced.

**Conclusion:** all coefficients agree within tolerances that are justified by an *independent*
error analysis of each route's own floor, as §9 requires. **The agreement is not forced.**

## 5. First divergence — the F8-D dispute, resolved *against* the F8-D reading

F8-D §5 concluded that its *config* side was sound (anchored to 15 digits by a closed-form 1-D
integral) and its *ED* side was self-inconsistent. **That diagnosis is inverted.** Against the
repaired oracle:

| `(k↑,k↓)` | true value (route 2 ≡ route 3) | F8-D "ED fit" | rel. err | F8-D "config route" | rel. err |
|---|---|---|---|---|---|
| `(1,0)` | `+1.9706535711318432e-01` | `+1.9706497968e-01` | `1.9e-06` | `+1.8527093316e-01` | `5.99e-02` |
| `(0,1)` | `+1.9706535711318432e-01` | `+1.9706497968e-01` | `1.9e-06` | `+1.8527093316e-01` | `5.99e-02` |
| `(1,1)` | `+4.2135047661965373e-02` | `+4.2134882920e-02` | `3.9e-06` | `−3.5331416497e-02` | `1.84e+00` |
| `(2,0)` | `+1.4502323134470547e-02` | `+1.4529201830e-02` | `1.9e-03` | `+5.2409721078e-02` | `2.61e+00` |
| `(0,2)` | `+1.4502323134470547e-02` | `+1.4529201831e-02` | `1.9e-03` | `+5.2409721078e-02` | `2.61e+00` |

**The F8-D "ED fit" column was essentially correct** (its only error, `1.9e-03` in `(2,0)`, is the
monomial-fit conditioning documented in §2.4). **The F8-D "config route" column was wrong**, and
its `(1,0)` closed-form anchor — `1.852709331568392e-01`, internally consistent to 15 digits — was
wrong by `5.99e-02`. Internal consistency between two routes is not evidence of correctness when
both share a convention: the closed form and the quadrature encoded the **same** ordering error
(§2.1). This is exactly the failure mode F8-E existed to catch.

**Consequences, stated plainly:**

1. F8-D's §5 conclusion ("the config side is sound, the ED side is untrustworthy") is **withdrawn**
   — the opposite is true.
2. F8-D's use of the `(1,0)` agreement as its **strongest evidence** is **retracted**. F8-D's
   Candidate-B case therefore rests on its analytical §1–§3 and the `h^{2k}` cell-volume /
   `h → 0` analysis, which are independent of this oracle and still stand.
3. The `(1,1)` discrepancy that motivated F8-E (`ratio −0.839`, i.e. a **sign** disagreement) is
   fully explained: the F8-D config route was wrong in sign as well as magnitude in that sector.
4. **This stage does not itself decide B vs C.** It supplies a trustworthy oracle — the five
   coefficients above — and removes a defect that would have corrupted any such decision. F8-B is
   where the measure question is settled.

**No unresolved failure remains in F8-E.** Every discrepancy encountered was isolated to a named
line of code, explained by a derivation, fixed, and re-verified on the toy before being applied to
the spinful model.

## 6. Production code untouched — frozen hashes re-verified

| file | SHA-256 | matches baseline |
|---|---|---|
| `src/local_weight.py` | `C4BBFC436E1E3A63AD3E3F5B6392FC2535A299F113947892162F780D7A1FDF99` | yes |
| `src/updates.py` | `3FB62FBF3F5DD7531BEF4BC39A210483C5D857CB9A370E65A69462C51ECFB5E9` | yes |
| `src/determinant.py` | `89BE4B0F3842495F60BB587E7AA8A4A21A676B419726CDEBB9F5285D07DD3DA5` | yes |

Git is unavailable (`Is a git repository: false`). Per §12 a local checkpoint directory
(`checkpoints/`) with a manifest is maintained alongside `docs/AUTONOMOUS_PROGRESS.md`.

## 7. Six-point summary

1. **What was done.** Built four routes that share no coefficient-extraction logic (ED eigenvalues
   + orthonormal-Legendre projection; `expm` at complex λ + 2-D Cauchy contour; `m!`-ordering
   many-body Dyson quadrature in the full 64-dim Fock space; an explicit split-cube integral),
   anchored them absolutely on a closed-form toy, and located the F8-D disagreement.
2. **Central result.** Three defects found and fixed: **(a)** the T-product chain ordered the
   bilinears earliest-on-left instead of latest-on-left — the defect that produced route 3's
   spurious `3.0518`; **(b)** route 2 was missing `/Z₀`; **(c)** `Model.V` was grouped per
   hybridisation term instead of per coupling. Route 1's extraction was re-implemented in an
   orthonormal basis as a conditioning fix.
3. **What agrees.** Toy: all four routes `ratio = 1.0000000000`. Spinful: route 2 vs route 3
   `2.67e-12`; route 1 within its own measured `2.55e-09` floor.
4. **What it implies.** **F8-E PASS.** The five coefficients are established and can be used as an
   oracle for F8-B/F8-C.
5. **The correction to the record.** F8-D's ED fit was right and its config route was wrong; the
   F8-D §5 reading is inverted and its `(1,0)` anchor is retracted. This does **not** by itself
   overturn Candidate B, whose analytic support is independent — but the evidence F8-D leaned on
   most heavily is gone.
6. **Next.** F8-B: remove `log_rho`'s spurious `1/k_σ!`, keep the legitimate removal-proposal
   `(k+1)`, re-derive every affected acceptance ratio from the implemented proposal densities,
   correct the two false comments, and add regression tests — **without** introducing any
   `2k ln h` term.

## 8. Limitations on the record

* The oracle is a `β = 2`, `U = 1.2`, two-level algebraic check. It does not exercise
  τ-resolved observables, the sampler's Markov chain, or `⟨sign⟩`.
* F8-E says nothing about irreducibility, detailed balance, or ergodicity — those are F8-C.
* Route 1's coefficient extraction is intrinsically limited to ~`1e-8` in deep sectors; a future
  independent route wanting better than that should avoid Taylor-coefficient extraction from a
  spectral sum. This is a documented limitation, not a hidden one.
* The `docs/_f8e_debug*.py` scratch files are retained as the diagnostic record; they are not
  part of the validation suite.
