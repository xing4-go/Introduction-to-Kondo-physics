# F8-A — Metropolis–Hastings derivation against the proven Candidate B measure

Decision: **F8-A does not pass its own gate. STOP without editing production code.**

F8-A requires "Do not proceed to F8-B if any factor remains ambiguous." One factor does:
the density-versus-probability bookkeeping in `log_q_forward` / `log_q_reverse`, which
`log_acceptance` combines symmetrically. §4 below derives the two competing MH ratios for M1 and
shows they differ by exactly one factor of `(k+1)`; §5 states which code expressions are proven
correct, which are proven wrong, and which remain open.

---

## 0. First, a challenge to F7 that was raised and *refuted*

Before deriving anything, the standing F7 conclusion was re-tested, because `src/updates.py`'s
module docstring asserts the opposite of F7 (lines 16–19: the `(k+1)²` of (5.5) is "one factor
from the measure and one from the uniform removal"). If that were true, the `1/k_σ!` in
`log_rho` would be the correct quotient-measure factor and the sampler would be right.

The question reduces to one number: **what volume does one lattice configuration own?**

| `k` | physical volume of the domain | lattice configurations | cell volume |
|---|---|---|---|
| 1 | `∫∫ dl ds = β²` | `n(n−1) ≈ n²` | `h²` |
| 2 | `(1/2!)∫∫∫∫_{non-overlap} dl ds = (1/2)·β·(β³/6) = β⁴/12` | `2·C(n,4) ≈ n⁴/12` | `h⁴` |

Both rows give `h^{2k}`, so each configuration owns volume `h^{2k}` and the correct lattice
probability is `∝ w(C)·h^{2k}` — **Candidate B**, as F7 concluded. The `k!` of the "quotient
measure" `(1/k!)Π ds dl` is cancelled by the `k!` in the *count* of valid configurations,
because the valid (non-overlapping) region is **not** the full ordered box: for `k = 2` the box
has volume `β⁴` while the non-overlapping ordered region has only `β⁴/6`.

**F7's conclusion stands.** The `1/k_σ!` in `WeightModel.log_rho` is spurious.

Note the refinement this forces: the target is `∝ w·h^{2k}`, **not** `∝ w`. These differ by the
`k`-dependent factor `h^{2k}`, so the correction is not simply "delete the `lgamma` terms" — it
is `ln ρ ← ln w + 2k ln h`, which equals the old `ln ρ` only if `h^{2k}` happened to equal
`1/k_σ!`. Writing the fix as "remove the factorial" would be wrong on the lattice.

---

## 1. The five quantities, per move

Notation: `k_σ` segments in sector `σ`; `b = 1/2` the M1 branch probability; `h = β/n_τ`.

### M1 — insert / remove

| | |
|---|---|
| **1. physical configuration weight** | `w(C) = exp(−ε_d(l_↑+l_↓) − U l_∩)·det Δ_↑·det Δ_↓` — unchanged, and correct |
| **2. configuration-space measure** | lattice cell volume `h^{2k}`, so target *probability* `π(C) ∝ w(C)·h^{2k}` (Candidate B) |
| **3. forward proposal** | `q(C→C') = b · (1/n_τ) · p_l(l)·h` — position probability `1/n_τ`, length probability `p_l(l)h` |
| **4. reverse proposal** | `q(C'→C) = b/(k+1)` — uniform choice among the `k+1` removable segments |
| **5. acceptance** | `A = min(1, [π(C')q(C'→C)]/[π(C)q(C→C')])` |

Substituting `π ∝ w h^{2k}`, `π(C')/π(C) = (w'/w)·h²`:

```
R_M1 = (w'/w) · h² · [ (b/(k+1)) / (b (1/n_τ) p_l h) ]
     = (w'/w) · h² · [ n_τ / ((k+1) p_l h) ]
     = (w'/w) · β / ((k+1) p_l(l))                          ... (★)
```

using `n_τ = β/h`. **The `(k+1)²` of spec (5.5) is not recovered: the correct rule has one
`(k+1)`, not two.** The `h` of the position and the `h²` of the cell volume cancel exactly.

### M2 — endpoint shift

Selecting a segment (`1/k`), a kink (`1/2`) and a shift (`1/(2m+1)`) are identical in both
directions, and the destination has the same `k`, so `h^{2k}` cancels:

```
R_M2 = w'/w                                                     [q cancels exactly]
```

`ShiftMove`'s implementation and docstring are **correct**: `log_q_forward == log_q_reverse`,
reducing the acceptance to `w'/w`. The `1/(2kN_δ)` bookkeeping is a genuine proposal factor.

### Complement moves (M3, M3b)

Deterministic involutions, `k` unchanged, `q = q' = 1`, so `R = w'/w`. **Both correct.** The
`1/3` mixing weight between M3 and M3b is symmetric and cancels.

### Winding segments and fully occupied sectors

`k` is unchanged by M2/M3, and winding enters only through `SpinConfig.lengths()` /
`double_occupation_length()`, which feed `w`. No move-specific measure factor arises. The
`k = 0 → 1` case is the only place where `π(C')/π(C)` carries an `h²`, and the `k_σ = 0` sector is
where `lgamma(1) = 0`, i.e. exactly where Candidate C and B coincide — which is why no `k ≤ 1`
audit could see the defect.

---

## 2. What the code currently computes

`log_acceptance(step, log_rho_from, log_rho_to) = log_rho_to + log_q_reverse − log_rho_from − log_q_forward`,
with, for M1 insertion,

```
log_rho    = ln w − Σ_σ lgamma(k_σ+1)                      [local_weight.py:147]
log_q_fwd  = ln b + ln(1/β) + ln p_l(l)                    [a density: 1/β and p_l are densities]
log_q_rev  = ln b − ln(k+1)                                [a probability]
```

so

```
R_code = (w'/w) · [k!/(k+1)!] · [β/((k+1) p_l)]  =  (w'/w) · β / ((k+1)² p_l)      ... (†)
```

**(†) is exactly the spec's boxed (5.5).** So the code is *self-consistent*: its `1/k!` and the
`(k+1)²` are the `k!/(k+1)!` from `log_rho` plus one `(k+1)` from the removal choice and one
`(k+1)` from the density-vs-probability mismatch. The chain therefore has stationary
distribution `∝ w/k_σ!` — which the P3-R exact transition-matrix audit confirmed to `5.4e-20`,
and which under §0 is **wrong by the factor `k_σ!/h^{2k}`.**

## 3. The ambiguity that blocks F8-A

(★) and (†) differ by exactly `(k+1)`. Fixing the target to `π ∝ w h^{2k}` therefore **does not by
itself** give the correct chain: it depends on whether the forward proposal is a density (as
coded) or a probability, and the two are not interchangeable:

* If `q_fwd` is a **density** w.r.t. `ds dl`, then `π` must also be a density w.r.t. the *same*
  measure, and §0's counting argument (which is a statement about probabilities) must be
  converted before it can be compared. Concretely, `ρ` would need to be a density w.r.t. the
  ordered measure `Π ds dl`, in which case the ordered measure counts each configuration `k!`
  times and the `k!` reappears — in the *measure*, not the weight.
* If `q_fwd` is a **probability**, `π` is a probability and (★) holds with one `(k+1)`.

The two are related by `q_prob = q_density · h²` for insertion only (position and length each
contributing one `h`), which is the "density/probability unit trap" already recorded in the P3-R
report — but that report used it to argue the two conventions *coincide* on the lattice, and
that argument is exactly what §0 now contradicts for the `1/k!`.

**I have not resolved which of the two `(k+1)` factors is the measure factor and which is the
proposal factor, to the standard F8-A demands.** The module docstring's claim (one from each) is
*consistent* with the code but is not *proven*; §0 shows it cannot be true in the form stated,
because with `π ∝ w h^{2k}` the cell volume is already fully accounted for by `h^{2k}`.

## 4. What is proven

| expression | verdict |
|---|---|
| `WeightModel.log_weight` / `w(C)` | **correct**, unchanged |
| `ShiftMove` (`q` symmetric) | **correct**, unchanged |
| `ComplementMove`, `PairComplementMove` | **correct**, unchanged |
| `InsertRemoveMove.BRANCH` symmetry | **correct**, cancels |
| the per-configuration cell volume `h^{2k}` | **proven** (§0, two cases) |
| target probability `∝ w·h^{2k}` (Candidate B) | **proven** (§0) |
| `log_rho`'s `−lgamma(k_σ+1)` | **wrong**; must become `+2k·ln h` (not merely deleted) |
| `log_q_forward`'s density-vs-probability status | **OPEN** — decides whether `(k+1)²` or `(k+1)` is right |
| the `(k+1)²` in spec (5.5) and in the module docstring | **under challenge** by §3; one `(k+1)` is the removal choice, the other is unproven |

**No production code was modified.** Per F8-A's own gate and the standing rule against changing
several independent parts of the solver at once, the correct action is to stop here.

## 5. What F8-B would need first

1. Decide §3 by deriving `q_fwd` and `π` in **one** consistent measure, and state explicitly
   whether `Δ`-weighted configuration space is treated as ordered or unordered.
2. Re-derive the boxed (5.5) under that choice and compare against both (★) and (†).
3. Only then write the regression test for the corrected measure and make the minimal edit.
