# F8-D §1–§3 — The configuration measure, from first principles

This file resolves the measure convention. It is a paper derivation; no production code was
touched. Everything here is stated in the **continuous-time** formulation first (§1–§2) and
mapped to the lattice in `docs/F8D_discrete_continuum_mapping.md` (§4).

---

## 1. The canonical representation

A configuration of the single-orbital Anderson model is fixed by the occupation function
`n_σ(τ) ∈ {0,1}` on the circle of circumference `β`, for each spin `σ`. Equivalently, per spin:

* a set of `k_σ` **creations** `α_i` (where `n` goes 0→1) and `k_σ` **annihilations** `β_i`
  (1→0), interleaved on the circle;
* or a set of `k_σ` **segments** `[s_i, e_i)`, non-overlapping, ordered only by the circle.

**Canonical representation: the unordered set of segments.** One physical configuration has
exactly one representation. Permuting segment labels is *not* a new configuration — this is
already enforced in code: `SpinConfig` compares as a set, and
`tests/test_expansion_measure.py::test_segment_state_does_not_remember_label_order` passes.

The configuration-space measure is the Lebesgue measure on that unordered space,
`dμ_k = (1/k_σ!) Π_i ds_i dl_i` over the non-overlapping domain. **The `1/k_σ!` is a property of
the coordinates, not of the physics** — it makes the integral count each configuration once.

**No lattice cell volume enters here.** `h^{2k}` belongs to the discretisation (§4) and must not
be inserted into the continuous-time physical weight.

## 2. Where the factorials cancel

Two factorials are routinely conflated. They are different objects and they cancel in different
places.

**(a) The Dyson/vertex factorial.** With `H_hyb = Σ_σ O_σ`, `O_σ = Σ_j V_j (c†_{jσ}d_σ + h.c.)`,
expanding to order `m = 2(k_↑+k_↓)`:

```
Z(λ)/Z_0 = Σ_m (-λ)^m/m! ∫_{[0,β]^m} <T Π_i H_hyb(τ_i)>
```

The prefactor of a sector is `(1/m!)·C(m,2k_↑)·C(2k_↑,k_↑)·C(2k_↓,k_↓)` — the `1/m!` from Dyson,
then choose which slots carry which spin, then which carry `A` versus `B`. Algebraically

```
(1/m!) C(m,2k_↑) C(2k_↑,k_↑) C(2k_↓,k_↓) = 1/(k_↑! k_↑! k_↓! k_↓!)
```

verified symbolically for `k = 0,1,2,3` by the test
`test_dyson_prefactor_equals_inverse_factorial_squared` (already passing, `rel=1e-15`).

**(b) The counting theorem.** `∫_cube = (k_↑!k_↑!)(k_↓!k_↓!) Σ_C ∫_cell`: each configuration is
hit by `k_↑!·k_↑!·k_↓!·k_↓!` orderings of the labelled `α`'s and `β`'s. Verified by brute force
for `n_τ ∈ {4,6,8,10}` at `k = 1,2` by
`test_cube_cells_per_configuration_equal_k_factorial_squared` (already passing).

**(a) and (b) cancel exactly.** So

```
Z/Z_bath = Σ_C ∫_{cell(C)} w(C),    w(C) = exp(-ε_d(l_↑+l_↓) - U l_∩) · det Δ_↑ · det Δ_↓
```

with **no residual `1/k_σ!`** in the target. This is F7's Candidate B, re-derived here on the
spinful model. *(§4 states what this does and does not say about the lattice — the distinction
that produced the F8-A ambiguity.)*

## 3. Counting, independently, for k = 0,1,2,3

| `k_σ` | configurations | cube cells per config | sectors (↑,↓) checked |
|---|---|---|---|
| 0 | 1 (empty) | 1 | — |
| 1 | `n(n−1)` ordered kink pairs / 2 orderings | 1 | (1,0), (0,1) |
| 2 | 4 kink sites × 2 alternating patterns | 4 | (2,0), (0,2), (1,1) |
| 3 | 6 kink sites × 2 alternating patterns | 36 | (3,0), (2,1), (1,2), (0,3) |

**Scope, stated precisely.** The *prefactor* identity `(1/(2k)!)C(2k,k) = 1/(k!k!)` is covered by
an existing test for `k ∈ {0,1,2,3,4}`. The *counting* theorem has an existing brute-force test
only for `k ∈ {1,2}` — **not** for `k = 3`. For `k = 3` I have verified the arithmetic by hand
(`(1/720)·20 = 1/36 = 1/(3!·3!)`, and `k↑!k↑!k↓!k↓! = 36` for each of `(3,0)`, `(2,1)`, `(1,2)`,
`(0,3)`), but I have **not** run a brute-force enumeration, and this file does not claim one.

**The `(k_↑,k_↓) = (1,1)` sector is the one that matters**, and it is the only one in which the
per-spin factorials enter *separately* — which is why a single-spin audit could never see the
defect.

## 4. What this does and does not establish

| statement | status |
|---|---|
| the density w.r.t. the canonical measure is `w(C)`, with no residual `1/k_σ!` | **derived and verified** (§2, §3) |
| the continuous-time sampler must NOT carry an `h^{2k}` weight | **correct** — `h^{2k}` is a discretisation artefact (§4 of the mapping file) |
| `log_rho`'s `1/k_σ!` is therefore spurious | **follows**, subject to the mapping file's §4 |
| the exact correction to the acceptance ratio | **`docs/F8D_proposal_audit.md`** |
