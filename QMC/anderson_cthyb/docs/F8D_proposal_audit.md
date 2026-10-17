# F8-D §2 — M1 proposal audit, and the origin of every `(k+1)`

Derived from first principles for the canonical, unlabelled measure of
`docs/F8D_measure_proof.md`. No production code was modified.

---

## 1. The insertion/removal move, stated completely

`InsertRemoveMove` picks a branch with probability `b = 1/2` in each direction.

**Insertion** (`k → k+1`), into spin sector `σ`:

| ingredient | value |
|---|---|
| move-type selection | `b = 1/2` |
| starting-point proposal | uniform over the `n_τ` sites: probability `1/n_τ = h/β` |
| segment-length proposal | `p_l(l)` as a density, i.e. probability `p_l(l)·h` on the lattice |
| valid insertion domain | start anywhere; length `l ≥ h`; **any segment already present forces the insertion to be rejected** (the "gap-restricted" rule, spec finding F9) |
| normalisation from rejection | none — this is an ordinary MH rejection, handled by `accept` |
| proposal paths to the same destination | **one**: the canonical representation fixes the new segment's `(s,l)`, and the destination configuration plus the identity of the inserted segment determine `(s,l)` uniquely. There is no `k!` of equivalent insertion routes *because the representation is unordered*. |

```
q_ins = b · (h/β) · p_l(l)·h = b · p_l(l) · h² / β          [probability mass]
```

**Removal** (`k+1 → k`):

| ingredient | value |
|---|---|
| move-type selection | `b = 1/2` (same) |
| number of removable segments | `k+1` |
| probability of selecting the inverse move's partner | uniform, `1/(k+1)` |

```
q_rem = b / (k+1)                                           [probability mass]
```

## 2. The Metropolis–Hastings ratio

Because the state space is discrete, **both** `q`'s are probability masses and the target `π` is
a probability mass. From `docs/F8D_discrete_continuum_mapping.md` §2, `π(C) ∝ w(C)·h^{2k}` —
the cell volume is part of the *measure*, not of the weight.

```
R = [π(C') q_rem] / [π(C) q_ins]
  = [w' h^{2(k+1)} · b/(k+1)] / [w h^{2k} · b p_l h²/β]
  = (w'/w) · h² · β / ((k+1) p_l h²)
```

```
boxed:  R_ins = (w'/w) · β / ((k+1) p_l(l))                                    (R_A)
```

**The two `h²` cancel: the cell volume `h^{2(k+1)}/h^{2k} = h²` against the length proposal's
`h²`.** This is the whole content of "do not mix densities with masses": the cancellation only
happens when both are put in the same convention.

**Result: exactly one `(k+1)`, and it is the uniform removal choice.** There is no measure
factor of `(k+1)` when the representation is canonical.

Equivalently, and this is how it should be read in the code: if `π` and `q_ins` are *both*
written as densities (in which case `h^{2k}` drops out of both and is never seen), the same ratio
`R_A` results. The two conventions agree; only mixing them does not.

## 3. The other moves

**M2 (endpoint shift).** Select a segment (`1/k`), a kink (`1/2`), a shift (`1/(2m+1)`). Every
factor is identical forward and backward, `k` is unchanged. `R_M2 = w'/w`. `ShiftMove` is correct
as written.

**M3, M3b (complement moves).** Deterministic involutions, `k` unchanged, `q = q' = 1`.
`R = w'/w`. The `1/3` mixing between M3 and M3b is symmetric and cancels. **Both correct.**

**Winding segments, fully occupied sectors.** `k` unchanged by M2/M3; winding enters only through
`SpinConfig.lengths()` and `double_occupation_length()`, which feed `w`. No move-specific measure
factor arises. The only place `π(C')/π(C)` carries a length scale is `k → k+1`, where it cancels
as in §2.

## 4. The factor table — every factor in the current M1 acceptance ratio

The code computes `R_code = exp(log_rho_to + log_q_reverse − log_rho_from − log_q_forward)`.

| factor in `R_code` | source in code | origin | verdict |
|---|---|---|---|
| `w'/w` | `log_weight` | physical Boltzmann weight of the destination vs source | **correct — keep** |
| `1/(k_σ+1)` (from `log_rho_to − log_rho_from`) | `local_weight.py:147`, `lgamma(k_σ+1)` | spurious: the canonical measure already counts each configuration once, so there is **no** residual `1/k_σ!` | **WRONG — remove** |
| `1/(k_σ+1)` (from `log_q_reverse`) | `updates.py`, `−log(k+1)` | uniform choice among the `k+1` removable segments | **correct — keep** (this is the *only* legitimate `(k+1)`) |
| `β` | `Grid.log_position_density = −log β`, inverted | `1/n_τ = h/β` against `p_l h²`, the `h`'s cancelling | **correct — keep** |
| `1/p_l(l)` | `UniformLength.pdf` | segment-length proposal density | **correct — keep** |
| branch ratio `b/b` | `InsertRemoveMove.BRANCH` | equal in both directions | **correct — cancels** |
| sector choice | `updates.py` spin picker | equal forward and backward | **correct — cancels** |
| any `h^{2k}` | *absent from the code* | would be the cell volume, i.e. part of the measure | **correctly absent from `R`** — but see below |

**Conclusion.** Exactly one factor must change: the `1/k_σ!` carried by `log_rho`. Removing it
converts `R_code = (w'/w)·β/((k+1)²p_l)` into `R_A = (w'/w)·β/((k+1)p_l)`. The remaining `(k+1)`
is unambiguously the uniform removal choice, and the boxed spec rule (5.5) is missing a factor
coming from the measure that does not exist.

`src/local_weight.py:24–25`'s claim — that one `1/(k+1)` inside the `(k+1)²` "is the measure
factor" — is therefore **false under the canonical measure**, and `src/updates.py:16–18`'s
matching comment is likewise false. Both are comments, not code; they must be corrected with the
code, not used as evidence.

**This does not authorise an edit.** F8-D's gate (§7 item 5) is not met — see
`docs/F8D_stage_report.md`. Per the order, production code stays frozen.
