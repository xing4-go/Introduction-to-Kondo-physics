# F7 §1–§2 — Derivation of the CT-HYB hybridisation-expansion measure

**Decision of the central question.** The configuration weight implemented by the solver
(`w = w_loc·det Δ_↑·det Δ_↓`) **is** the correct weight of the segment representation, but the
sampler multiplies it by an additional `1/(k_↑! k_↓!)` in `local_weight.WeightModel.log_rho`.
That factor is **spurious**: it is not present in the expansion of the Anderson Hamiltonian.
The correct target density is `π(C) ∝ w(C)` — candidate **B** — and the candidate the code
implements (**C**) is wrong by exactly `k_↑! k_↓!`.

Nothing in this document was obtained by fitting. The two independent routes required by §6
are (i) the symbolic derivation below and (ii) the finite-bath low-order oracle of
`docs/F7_low_order_oracle.md`, which is exact and node-independent.

---

## 1. §1 Derivation from the original Hamiltonian

### 1.1 Setup

```
H = H_loc + H_bath + H_hyb
H_loc  = ε_d Σ_σ n_σ + U n_↑ n_↓
H_bath = Σ_{kσ} ε_k c†_{kσ} c_{kσ}
H_hyb  = Σ_{kσ} V_k ( c†_{kσ} d_σ + d†_σ c_{kσ} )
```

Split the hybridisation into its two **operator types**:

```
O_A = Σ_{kσ} V_k  c†_{kσ} d_σ        (impurity annihilation, bath creation)
O_B = Σ_{kσ} V_k  c_{kσ}  d†_σ       (impurity creation,    bath annihilation)
H_hyb = O_A + O_B
```

Introduce `H(λ) = H_loc + H_bath + λ H_hyb` and `Z(λ) = Tr e^{−βH(λ)}`. `O_A` and `O_B` are
*bosonic bilinears* (one impurity operator times one bath operator), so they commute with
each other at equal times; this matters in §1.4.

### 1.2 Dyson expansion — the `1/m!` and the assignment sum

```
Z(λ) = Z_0 Σ_m (−λ)^m/m! ∫_{[0,β]^m} dτ_1…dτ_m ⟨T_τ H_hyb(τ_1)…H_hyb(τ_m)⟩_0 ,
Z_0 = Tr e^{−βH_0},   ⟨X⟩_0 = Tr[e^{−βH_0} X] .
```

The `1/m!` is **the Taylor coefficient** — nothing else. The integral is over the **full cube**
`[0,β]^m`; `T_τ` makes the integrand well defined off a measure-zero set. The cube is *not*
divided by the ordering; the ordering is carried by `T_τ`.

Expanding `(O_A + O_B)^m` and keeping the terms with `k` factors of `O_A` and `k` of `O_B`
(`m = 2k`, odd orders vanish because the bath trace of an odd number of `c`/`c†` is zero):

```
Z(λ) = Z_0 Σ_k λ^{2k} (1/(2k)!) · C(2k,k) · V^{2k} ∫_cube ⟨T ∏ O_{type_i}(τ_i)⟩_0 + O(λ^{2k+2})
```

`C(2k,k)` counts the **assignments** of the `2k` labelled vertices to the two operator types.
Every assignment gives the *same* integral (relabel the `τ_i`), which is why the sum over
assignments collapses to a single integral times `C(2k,k)`. **Neither factor may be dropped or
merged**: they are different combinatorial objects.

### 1.3 Bath Wick contraction → determinant

The bath operators in the string are `k` creation operators `c†` and `k` annihilation operators
`c`, at times that are the `O_A` times (call them `α_1…α_k`) and the `O_B` times (`β_1…β_k`).

```
Tr_bath[ T_τ c†_{k_a}(α_1)…c†(α_k) c(β_1)…c(β_k) ] = Z_bath · det[ g_{k_a k_b}(β_b − α_a) ]
```

* the argument is **(annihilation time) − (creation time)**, because Wick contracting the bath
  trace gives `⟨T c†(α) c(β)⟩_0 = g(β − α)`;
* `g_k(t)` is the antiperiodic bath Green's function, `g_k(t+β) = −g_k(t)`;
* summing over the bath levels `k` inside the determinant gives `Δ(β_b − α_a)`, with
  `Δ(t) = Σ_k V_k² g_k(t)` — **`Δ` here and everywhere means the hybridisation kernel**.

The impurity trace is

```
W_at({α},{β}) = Tr_imp[ T_τ e^{−βH_at} ∏_i d†(α_i) ∏_j d(β_j) ] ,  H_at = ε_d Σ n_σ + U n_↑n_↓ .
```

`W_at` is nonzero only when the operator string `alternates` between `d†` and `d`, i.e. only on
those ordering cells where no two `d†` (or two `d`) are adjacent. The full integrand therefore
**factorises**:

```
⟨T ∏ O_{type_i}(τ_i)⟩_0 = Z_bath · det[Δ(β_b − α_a)] · W_at({α},{β})
```

### 1.4 Operator ordering and fermionic signs

Two facts, both exact, both verified numerically in the oracle over 300 random points per `k`
to `3.4e-16`:

1. **No reordering sign inside the factorisation.** `W_at·det` equals the full 4-dimensional
   Fock-space trace with *no* additional `sgn(π)` from the time ordering. (`trace_ordered` in the
   oracle right-multiplies the gap propagators — the transfer matrix of the T-ordered product —
   and matches brute-force `expm` to 12 digits.)
2. **The sign that does exist is the one already inside `det` and `W_at`.** Permuting the `α`
   labels permutes the rows of `det`, giving `sgn(π)`, and simultaneously permutes the `d†`
   operators in the string, giving the *same* `sgn(π)`. The product is therefore
   **invariant** under independent permutations of the `α` labels (`k!`) and of the `β` labels
   (`k!`). This is the only symmetry the integrand has: an `α` and a `β` may **not** be
   exchanged, because `O_A` and `O_B` are physically distinct operator types.

### 1.5 Cube → configurations: the counting theorem

Partition `[0,β]^{2k}` by the ordering of the `2k` times: `(2k)!` cells (boundaries are
measure zero). `W_at` vanishes on every non-alternating cell.

**Theorem.** *The number of ordering cells that map to one configuration is `k!·k!`.*

*Proof.* A configuration, in the sense of spec §3.2 CONVENTION C1, is the per-spin **occupation
function**: the *set* `S_α` of `k` creation kinks and the *set* `S_β` of `k` annihilation kinks,
together with the interleaving. Given the two sets, the interleaving is forced — the sequence
must alternate, and that is a property of the sets, not a choice — so *the sets determine the
configuration*. The labels `α_1…α_k` are dummy integration variables: any of the `k!`
permutations of them describes the same `S_α`, hence **the same configuration**. Likewise the
`k!` permutations of the `β` labels. Conversely two cells not related by such a permutation
differ in `S_α`, `S_β`, or the interleaving, hence are different configurations. Therefore
exactly `k!·k!` cells per configuration. ∎

*Corollary (lattice form, checked in the oracle).* On `n_τ` sites, `#configs = 2·C(n_τ,2k)`
and `#cells = 2·k!²·C(n_τ,2k)`, so `#cells/(k!²·#configs) = 1` exactly. Measured at
`n_τ = 6,8,10,12` and `k = 1,2`: all ratios `1.0`.

### 1.6 Assembling the order-`2k` coefficient

```
∫_cube = k!·k! · Σ_C ∫_cell(C)                     (counting theorem; integrand invariance)
(1/(2k)!)·C(2k,k) = (2k)!/(k!k!)/(2k)! = 1/(k!·k!)  (the two factors cancel)
```

Substituting both into §1.2:

```
Z(λ)/Z_bath = Z_0 Σ_k λ^{2k} · (1/(k!k!)) · V^{2k} · k!k! · Σ_C ∫_cell [ W_at · det ]
            = Z_0 Σ_k λ^{2k} Σ_C ∫_cell [ V^{2k} W_at det ]
```

**The `k!·k!` of the counting and the `1/(k!·k!)` of the prefactor cancel exactly, leaving no
residual factorial.** Writing the cell integral in canonical segment variables (per spin:
`k` segment starts and `k` lengths, `2k` variables, volume element `Π (d start)(d length)`):

```
Z/Z_bath = Σ_C  w(C) ,      w(C) = exp(−ε_d(l_↑ + l_↓) − U·l_∩) · det Δ_↑ · det Δ_↓
```

`w(C)` is *verbatim* the weight `local_weight.WeightModel` computes. The target density is
`π(C) ∝ w(C)`. This is **candidate B**.

---

## 2. §2 The three representations and their exact mapping

| | **A** — unordered α/β times | **B** — canonical segments (correct) | **C** — segments + `1/k_σ!` |
|---|---|---|---|
| one distinct configuration | a labelled point `(α_1…α_k, β_1…β_k)` of `[0,β]^{2k}` restricted to alternating cells | the occupation function: `{S_α, S_β}` (+ forced interleaving) | *same configurations as B* |
| time labels distinguishable? | **yes**, α- and β-labels are distinguished and ordered | no — labels are dummy | no |
| permutations already identified | none | all `k!·k!` label permutations | all `k!·k!` |
| integration domain | the full cube, `(2k)!` cells, `≠0` on the alternating ones | one cell class per config; total measure = `k!k!`× the cell volume | identical to B |
| measure | `Π_i dα_i dβ_i` | `Π (d start)(d length)` | identical to B |
| weight | `(1/(k!k!))·W_at·det` | `W_at·det` | `W_at·det/(k_↑!k_↓!)` |

**Mapping A → B.** Quotient the cube by the group `S_k × S_k` acting on the α-labels and the
β-labels separately. The action is free on the alternating cells and the integrand is invariant
(§1.4), so

```
∫_cube [W_at det] = k!k! · Σ_C ∫_cell [W_at det] .
```

The group has order `k!k!`, so the quotient divides the *count* by `k!k!` and multiplies the
*weight* by `k!k!` — and the `1/(k!k!)` already sitting in A's weight (from the Dyson
coefficient) cancels it identically. **This is precisely where the factorial cancels**: not
"conventionally", but as `(1/(2k)!)·C(2k,k)` against the orbit size `k!k!` of the label action.

**Mapping B → C.** C is *not* a change of configuration space. It is B with the weight rescaled
by `1/(k_↑!k_↓!)`. The two agree only in the sectors `k_σ ∈ {0,1}`, which is exactly why a
`k ≤ 1` test — including the whole `k=0 / k=1` part of the P3-R audits — cannot see the
difference, and why the P3-R partition test could not discriminate.

**Invariance of Z.** `Σ_A (A-weight)·(orbit size) = Σ_B w = Z/Z_bath`. Under C the same sum is
`Σ_C w/(k_↑!k_↓!)`, which equals `Z/Z_bath` only if `k_↑!k_↓! ≡ 1`. Hence C is not a
reparametrisation of the same measure — it is a *different* measure.

---

## 3. Consequences for the normative documents

1. **Spec (3.1)** prints `1/(k_↑!k_↓!)` in front of a **full-cube** integral. That is too large
   by `k_↑!k_↓!`. The correct full-cube prefactor is `1/(k_↑!² k_↓!²)`; equivalently the
   prefactor `1/(k_↑!k_↓!)` belongs with an integral over the **ordered simplex** (one cell), not
   the cube. This is the pairing error recorded as finding **F7** in P2, and it is now confirmed
   by a converging — indeed exact — independent oracle rather than by argument.
2. **Spec (5.1)** `ρ = w/(k_↑!k_↓!)` and `local_weight.WeightModel.log_rho`'s
   `−lgamma(k_σ+1)` terms implement the spurious factor.
3. Every P3/P4 observable that depends on the **order distribution** — `D_occ` above all —
   inherits the error. `n_σ` is far less sensitive because the `1/k!` is a *between-sector*
   weight; the P3-R finding that `n_↑` matches ED at `~1σ` while `D_occ` does not is consistent
   with this.

## 4. §5 — Metropolis–Hastings acceptances under the corrected measure

`src/updates.py:254` forms the acceptance as a pure MH ratio

```
log_acceptance = log_rho_to + log_q_reverse − log_rho_from − log_q_forward
```

so the chain's target distribution is `exp(log_rho)` **by construction**, independently of the
proposal. Therefore:

* the corrected target is obtained by removing the `lgamma(k_σ+1)` terms from
  `WeightModel.log_rho`; detailed balance then holds with respect to B *provided* `log_q_forward`
  and `log_q_reverse` are the genuine **proposal densities** (a density for insertion, a plain
  probability for removal, shift and complement — see §5 of the P3-R report);
* **this proviso is not free.** The docstring at `src/local_weight.py:24–25` asserts that one
  factor of `1/(k+1)` inside the `(k+1)²` of spec (5.5) *is* the measure factor rather than a
  proposal factor. Under B a measure factor living in the proposal while the target is `w` is a
  detailed-balance violation, and folding the same factor into both would double count it. The
  `(5.5)` derivation must therefore be re-done against the corrected target before any edit.

The per-move forms to re-derive, per §5 of the work order: `k=0→k=1` (the empty circle is a
single gap with identified ends), `k=1→k=2`, segment removal, endpoint shifts, winding segments,
and the fully occupied sector; and for each, continuous proposal **densities** must be kept
distinct from discrete transition **probabilities**.

## 5. What this derivation does *not* do

* It does not close the **determinant** route at `k=2` for the one-level-bath oracle: for a
  single bath level the two Wick terms are the same exponential up to antiperiodic signs, so
  `det` vanishes exactly where `bath_trace` does but is not proportional to it (constant ratio
  `±5.066489563439`). That degeneracy is special to a one-level bath; a multi-level `Δ` is
  required to exercise the determinant form, and that benchmark is **not** in this report.
* It does not apply the correction. See `docs/F7_stage_report.md`.
