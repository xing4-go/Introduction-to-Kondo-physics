# F7 §4 — Candidate measure conventions A / B / C

## 0. The candidates as they were posed in P3-R

With `k = k_↑ + k_↓` and `h = β/n_τ` the lattice spacing:

| | target |
|---|---|
| **A** | `π ∝ w` |
| **B** | `π ∝ w · h^{2k}` |
| **C** | `π ∝ (w / (k_↑! k_↓!)) · h^{2k}` |

`A` and `B` differ by `h^{2k}`, which is **constant within an order sector** and therefore
cancels in any normalised distribution. **A and B are the same measure.** The only genuine
dichotomy is `B` versus `C`, and it is exactly the `1/(k_↑!k_↓!)`.

## 1. Each candidate, examined

### A — "the weight of one cube point"

* **configuration measure.** One configuration = one labelled point `(α_1…α_k, β_1…β_k)` of the
  ordering cell. The `k!·k!` label permutations are counted as **distinct configurations**.
* **does it match the implemented proposal?** No. The sampler's states are spin configurations —
  `SpinConfig` objects holding kink geometry — and its moves manipulate segments. It has no
  representation in which two states differ only by the naming of an `α` label; the state space
  is already the quotient.
* **double-/under-counting.** Over-counts configurations by `k!·k!`, and correspondingly its
  weights are `k!·k!` too small.
* **predicted coefficients.** `c_{2k}/Z_bath = S_k/(k!k!)` where `S_k` is the config sum
  `V^{2k} Σ_{C:k} ∫_cell[W_at det]` — wrong by `1/(k!k!)`.
* **status.** The reference the overnight P4 run mistakenly used. Withdrawn there.

### B — the canonical segment measure: `Σ_C w(C)`

* **configuration measure.** One configuration = the per-spin occupation function (spec §3.2
  CONVENTION C1): the pair of kink **sets** `{S_α, S_β}` with the forced alternating
  interleaving. Segment positions: per spin `k` starts and `k` lengths, `2k` continuous
  variables, volume element `Π (d start)(d length)`. On the lattice, one configuration per
  distinct cell class — the sampler's state space verbatim.
* **does it match the implemented proposal?** Yes — this is what `SpinConfig` represents and what
  the moves act on.
* **double-/under-counting.** None. The `k!·k!` cube cells per configuration are exactly
  compensated by the Dyson coefficient `(1/(2k)!)·C(2k,k) = 1/(k!k!)` (§1.6 of the derivation).
* **predicted coefficients.** `c_{2k}/Z_bath = S_k`, **exactly**, for every `k`.
* **status.** Proved in `docs/F7_measure_derivation.md`; verified exactly and node-independently
  by the oracle.

### C — a spurious `1/(k_↑!k_↓!)`

* **configuration measure.** Same configurations as B; the *weight* is rescaled by
  `1/(k_↑!k_↓!)`.
* **does it match the implemented proposal?** Yes — `WeightModel.log_rho` subtracts
  `lgamma(k_↑+1) + lgamma(k_↓+1)`, and the P3-R exact audit found the chain stationary for C to
  `5.421e-20`. **The chain implements C faithfully.** That is not in dispute; what is in dispute
  is whether C is the right target.
* **double-/under-counting.** Under-counts, by `k_↑!k_↓!`, the total weight of every sector with
  `k_σ ≥ 2`. It is *not* a reparametrisation: it changes `Z` itself.
* **predicted coefficients.** `c_{2k}/Z_bath = S_k/(k_↑!k_↓!)` — wrong by `1/(k_↑!k_↓!)`; e.g.
  the `(k_↑,k_↓) = (2,0)` sector at half the correct weight.
* **status.** What spec (5.1)–(5.5) prescribes. **Wrong.**

## 2. Predicted versus measured

| `k` | B predicts | C predicts | oracle measures | agrees with |
|---|---|---|---|---|
| 1 | `S_1` | `S_1` | ratio `1.0000000000` | both (indistinguishable) |
| 2 | `S_2` | `S_2/2` | ratio `1.0000000000` | **B only** |

The `k=1` row is why this survived three prior audits: at `k_σ ∈ {0,1}` the two candidates are
numerically identical. The `k=2` row is decisive: C is off by exactly `2`, and the measured
ratio is `1.0000000000` to ten digits, at four independent node counts (`m = 8, 12, 16, 24`).

The same conclusion follows from the counting theorem alone, independently of the quadrature:
`#cells = k!²·#configs`, so the `1/(k!k!)` in the Dyson coefficient is entirely consumed and
nothing remains to divide by.

## 3. Why the verdict is not a fitting artefact

The work order forbids selecting a convention because it agrees with a noisy Monte Carlo result.
Nothing here does. The verdict rests on

1. an **algebraic** identity, `(1/(2k)!)·C(2k,k) = 1/(k!k!)`, which is exact;
2. a **counting** theorem, `#cells = k!²·#configs`, verified by exact enumeration on four lattice
   sizes;
3. a **deterministic** quadrature that reproduces the analytic `c_2` and `c_4` to ten digits and
   is node-independent, so no convergence-error explanation survives.

No Monte Carlo estimate enters. Conversely, the noisy evidence that previously appeared to
support C is fully explained: the chain *is* stationary for C (that was a measurement of the
implementation, correctly performed), and the P3-R partition test could not discriminate because
the sectors that differ were never converged (§4).

## 4. Why the P3-R partition test could not have settled this

At `β = 5` the `k=0` sector contributes `Z_at = 2.988263182e+02` exactly while the target is
`Z/Z_bath = 1.011e+05`, so the `k ≥ 1` sectors must reach `~340×` the `k=0` term; at `n_τ = 12`
they reach `4.3×`, climbing `~1.2×` per step. Extrapolation puts the convergence regime at
`n_τ ≳ 30`, beyond the `4^{n_τ}` enumeration ceiling. **The lattice expansion is nowhere near its
convergence regime at any enumerable `n_τ`** — so the disagreement between the candidates, which
is carried by the `k ≥ 2` sectors, could not appear. This is now understood as a limitation of
the test, not as evidence for C.

## 5. Consequence

The target density must be `π(C) ∝ w(C)` with **no** `1/(k_↑!k_↓!)`. The correction site is
`src/local_weight.py:138–147` (`WeightModel.log_rho`), subject to the proposal-ratio proviso in
§4 of `docs/F7_measure_derivation.md`. **No change was made in this window**; see
`docs/F7_stage_report.md`.
