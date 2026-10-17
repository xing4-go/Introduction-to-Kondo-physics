# F8-D §4 — Discrete/continuum mapping: where `h^{2k}` comes from and where it must not go

This file answers the order's §4 exactly: define the discrete target probability mass from the
continuum integral, explain when `h^{2k}` appears and why it must not be confused with a residual
factorial, derive the discrete proposal probabilities separately, and verify the `h → 0` limit.

The order's warning is the key constraint:

> `h^{2k}` 是离散格点上的积分单元体积；它不应该直接当成连续时间采样器中额外的物理权重因子.
> (`h^{2k}` is the discrete lattice integration cell volume; it must not be treated as an extra
> physical weight factor in the continuous-time sampler.)

---

## 1. The continuum object

From `docs/F8D_measure_proof.md` §2, on the canonical (unordered) configuration space `C_k`:

```
Z/Z_bath = Σ_k ∫_{C_k} w(C) dμ_k(C),      dμ_k = (1/k_↑!)(1/k_↓!) Π ds_i dl_i
```

Two properties matter here and nothing else:

* `dμ_k` counts each physical configuration **once**;
* `w(C)` contains no `k`-dependent constant — no `1/k!`, no `h`.

## 2. The discrete object

Put a time lattice `τ_n = n h`, `n = 0 … n_τ − 1`, `n_τ h = β`. A lattice configuration is a set of
segments whose endpoints sit on lattice sites: `k` starts × `k` lengths, each with `n_τ` choices.
The lattice *state space* is this finite set, and we need a probability **mass** on it.

The only consistent way to get one from §1 is to use the same coordinates and the same integrand,
and to declare each lattice configuration to stand for its own cell:

```
π(C) = w(C) · v(C) / Z_disc        with   v(C) = h^{2k}      (R_B)
```

**`h^{2k}` is `v(C)`: the volume of the cell that the lattice point represents.** It is the
Jacobian of the coordinates, `Π_i ds_i dl_i → h^{2k}`. It is *not* physics, and it is *not* a
factorial. Its only job is to make

```
Σ_{C on lattice} π(C)  ⟶  ∫_{C_k} w dμ_k     as h → 0
```

which is §5 below.

### Why it must not be promoted to a weight factor

`v(C)` is `k`-dependent, so it will *not* cancel if `q_ins` is also `k`-dependent — it cancels
only against the *length proposal*, which is the discrete analogue of `ds dl`. That cancellation
is the entire content of `docs/F8D_proposal_audit.md` §2, and it is why the two conventions
(mass-on-lattice vs density-in-continuum) give the same `R_A`. A sampler that keeps `h^{2k}` as
a weight factor **and** uses the continuum proposal density has double-counted the cell volume;
a sampler that keeps it in neither place is F7's Candidate A and is also wrong in the same
direction. This is exactly the trap the order warns against.

## 3. The discrete proposal probabilities, derived separately

`q_ins`: pick a site uniformly among `n_τ = β/h` sites — mass `h/β` — then pick a length with
density `p_l`, i.e. mass `p_l(l)·h`:

```
q_ins = (h/β) · p_l(l) · h = p_l(l) h² / β                (mass)
```

`q_rem = 1/(k+1)`. Both are masses; the MH ratio is a ratio of masses:

```
R = [w' h^{2(k+1)}/(k+1)] / [w h^{2k} p_l h²/β] = (w'/w) β / ((k+1) p_l(l))     (R_A)
```

**The `h²` from `v(C')/v(C)` cancels the `h²` inside `q_ins`.** That is the arithmetic behind the
order's warning: the cell volume is *there*, and it *does* cancel — as long as it is kept in the
measure and simultaneously accounted for in the proposal. Drop it from the measure but keep the
lattice-site proposal and you introduce a spurious `h^{-2}`; add it to `w` on top of the lattice
proposal and you inject a spurious `h^{+2}`. Neither is a factorial, and neither is what the code
does. The code's defect is elsewhere (`docs/F8D_proposal_audit.md` §4).

### Sanity check of the two conventions

| route | `π` | `q_ins` | `R` |
|---|---|---|---|
| lattice masses | `w h^{2k}/Z` | `p_l h²/β` | `(w'/w)β/((k+1)p_l)` |
| continuum densities | `w/Z` | `p_l/β` | `(w'/w)β/((k+1)p_l)` |

Identical. The `h`'s are bookkeeping and carry no physics. **A sampler may use either, but not a
mixture.**

## 4. Where the factorial would enter, and why it does not

The common error is to write the lattice target as

```
π_wrong(C) = w(C) h^{2k} / (k_↑! k_↓!) / Z      ✗
```

on the theory that the `1/k_σ!` is "needed to make the lattice sum converge to the continuum
integral". It is not. The `1/k_σ!` in the continuum expression is *in* `dμ_k`, i.e. it is already
part of the coordinate measure; the same argument that makes `v(C) = h^{2k}` the Jacobian also
makes the `1/k_σ!` the unordered-space Jacobian. Both belong to `dμ_k`, and `w(C)` carries
neither. Writing `1/k_σ!` again on the lattice double-counts it — which is exactly the defect in
`src/local_weight.py`.

For the unordered space there is no compensating `k!` on the lattice either: the lattice
configuration set is defined **unordered** (`SpinConfig` compares as a set), so each physical
configuration is one lattice point, not `k!` of them. The `k_↑!k_↑!k_↓!k_↓!` of the counting
theorem in `docs/F8D_measure_proof.md` §2(b) counts *labelled cube cells per configuration* on the
`[0,β]^{2k}` cube — a different space, already accounted for by the Dyson prefactor, and it must
not be re-imported into the unordered formulation. **This is the confusion the order's §3 asks to
be resolved, and it is resolved here: the two `k!`'s live on two different spaces and cancel
between those spaces, leaving nothing on the unordered one.**

## 5. The `h → 0` limit

Check that `(R_B)` reproduces §1. Fix a configuration with strictly separated kinks and
lengths `l_i > 0`. Sending `h → 0` with `k` fixed:

* each `h^{2k}` cell volume → the Lebesgue element `Π ds_i dl_i`;
* the sum over lattice points → the integral over `C_k`;
* the unordered normalisation `1/k_σ!` is by construction the same on both sides.

So `Σ_C π(C) f(C) → ∫ f dμ` for bounded continuous `f` (Riemann sum). The lattice target with
`h^{2k}` and **without** `1/k_σ!` converges to §1; with `1/k_σ!` it converges to a different,
wrong limit. **The `h → 0` limit is therefore a discriminator, and it selects Candidate B over
Candidate C** — as F7 found, now re-derived.

Two caveats, recorded for honesty:

* `h → 0` at fixed `k` says nothing about the tail of the `k` distribution; that is controlled by
  `w` and by `p_l`, not by the measure.
* the limit is a statement about the *target*, not about the sampler's mixing. It cannot be used
  to argue ergodicity.

## 6. Summary

| object | where it lives | value | appears in `R`? |
|---|---|---|---|
| physical weight | physics | `w(C)` | yes, as `w'/w` |
| cell volume | discretisation | `h^{2k}` | **no** — cancels against `q_ins`'s `h²` |
| unordered Jacobian | coordinates | `1/k_σ!` | **no** — already in `dμ_k` |
| counting-theorem factorial | labelled cube | `k_↑!k_↑!k_↓!k_↓!` | **no** — cancels the Dyson prefactor |
| length proposal | sampler | `p_l(l)` | yes, as `1/p_l` |
| site proposal | sampler | `h/β` | yes, as `β` (after the `h` cancellation) |
| removal choice | sampler | `1/(k+1)` | yes — **the only `(k+1)`** |

Every `k`-dependent quantity in the target has been located. Only one of them survives into the
acceptance ratio, and it is the sampler's own removal choice.
