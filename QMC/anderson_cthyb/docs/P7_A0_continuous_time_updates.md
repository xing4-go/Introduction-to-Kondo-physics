# P7-A0 §3 — The continuous-time configuration space and its updates

**Document 2 of 5.** Scope: the component-by-component audit the task names, the acceptance-ratio
derivations with their Jacobian factors, the detailed-balance proofs, and the fate of M4
`split_merge`. Evidence: `results/p7a0_audit.json` blocks **A**, **C**, **D**, **F**, produced by
`tools/p7a0_audit.py`. No sampling was performed and no solver code was modified.

The headline is in §2: **the production path is already continuous.** This document is mostly the
proof of that claim, plus the two places where it is not quite true.

---

## 1. The configuration space

A spin sector σ is its list of segments, `σ = {(s_i, l_i)}` with `0 <= s_i < beta`, `l_i > 0`, on the
circle of circumference `beta`. The canonical form requires every gap strictly positive
(`SpinConfig._check_gaps`), so touching segments are one segment, and the `k = 0` states are the two
constant occupations distinguished by a `full` flag. `k = 0, full = True` is **not** a length-`beta`
segment; that distinction is convention C1 and it survives the change of time domain unchanged.

**The only structural difference between a lattice and the continuum is what the coordinates range
over.** On a lattice `s_i, l_i ∈ h Z ∩ (0, beta)` and the state space is finite; in the continuum
`s_i, l_i ∈ R` and it is uncountable. Nothing about the *representation* changes: `l_single` is
already an exact interval measure (§6), and no code path stores a discretised occupation.

---

## 2. Component audit

Eight components by name, plus the determinant and the weight. Each was inspected by scanning its
source for the tokens that mark a lattice assumption (`n_tau`, `is_lattice`, `grid.h`,
`shift_values`, `lattice_kernel`, `UniformLength`, `_insert_proposals`, `rint`, `round(.../h)`,
`memoize`, `Grid(`). Hits are then classified by *which method* they fall in, because a hit inside
`transitions()` (an exact-enumeration test instrument) is not the same finding as a hit inside
`step()` (the production path).

| Component | lines | lattice tokens | where they actually are | verdict |
|---|---|---|---|---|
| `Grid` | 73 | 22 | `__init__`, `h`, `is_lattice`, `positions`, `sample_position`, `sample_shift`, `shift_values`, `log_*_density` — i.e. the branch dispatch itself | **dual-mode by design.** The continuum is a first-class branch (`n_tau = None`), not an afterthought. `log_position_density() = -log beta` in *both* modes. |
| `UniformLength` | 27 | 10 | everywhere | **lattice-only, correctly.** Its continuum counterpart already exists as `TruncatedExponential`. |
| `TruncatedExponential` | 24 | **0** | — | **already a continuum density**, exact inverse-CDF sampling, `log_pdf` present. |
| `lattice_kernel` | 29 | 9 | `rint(t/h)` tabulation, raises off-lattice | **lattice-only by construction.** A tabulation of a *finite-bath* kernel; must not appear in a continuous-bath run. |
| `InsertRemoveMove` (M1) | 123 | 9 | **all 9 inside `_insert_proposals` (l. 21, 62) and `transitions` (l. 24, 26, 35, 54, 58) and the `grid.h` / `round(gl/h)` of the enumerator (l. 31, 39)** | **`step()` contains zero lattice tokens.** The production path is time-domain agnostic; only the exact-enumeration instrument is lattice-bound. |
| `ShiftMove` (M2) | 62 | 2 | both inside `transitions` (l. 16, 39) | **production path already continuous.** `log_shift_density` returns `-log(2a)` off-lattice. |
| `ComplementMove` (M3) | 17 | **0** | — | pure toggle; time-domain agnostic. |
| `PairComplementMove` (M3b) | 57 | **0** | — | pure toggle on both spins; time-domain agnostic. |
| `SplitMergeMove` (M4) | 113 | 3 | `_insert_proposals` call (l. 30), `is_lattice`/`n_tau` both inside `transitions` (l. 37, 42) | **`step()` contains zero lattice tokens**, exactly as M1 — which is unsurprising, since M4 *is* M1 conjugated by K. |
| `determinant.hybridization_matrix` | 114 | **0** | — | takes the kernel as an opaque callable and times as plain floats. |
| `local_weight.WeightModel` | 192 | **0** | — | takes `delta_up`, `delta_dn` as callables. |

**Reading of the table.** Of the eight components the task names, five are already time-domain
agnostic in their production paths (`TruncatedExponential`, `ComplementMove`, `PairComplementMove`,
and the `step()` of `InsertRemoveMove` and `SplitMergeMove`); two are agnostic but carry a
lattice-only test instrument alongside (`ShiftMove`, `InsertRemoveMove` again); one — `Grid` — is the
*mechanism* by which the continuum already exists. Only `UniformLength` and `lattice_kernel` are
genuinely lattice-only, and both already have a designated continuum replacement.

This is the code evidence for decision-gate **Q2**.

---

## 3. The measure and the Jacobian question

### 3.1 What the target measure is

On a lattice the state space is countable, the reference measure is counting measure, and the cell
volume of a `k`-segment sector is `h^{2k}`. In the continuum the state is
`(s_1..s_k, l_1..l_k) ∈ R^{2k}` and the reference measure is Lebesgue `prod_i ds_i dl_i`. The
invariant distribution is

```
      dmu(C) = rho(C) prod_i ds_i dl_i,        rho(C) = w(C),                 (3.1)
```

with `w` the local weight **without** any `1/(k_up! k_dn!)` (finding F8-B) and **without** any
`2k log h` term. `src/local_weight.py` already documents exactly this: *"No `2k ln h` term belongs
here either: `h^{2k}` is the lattice cell volume (the Jacobian of `prod ds dl`), not a weight, and it
cancels against the `h^2` of the insertion proposal density."*

### 3.2 Why no new Jacobian enters, and why the discrete lattice ratio survives verbatim

The two proposals are *densities* in both regimes, and the code writes them with the same two
expressions:

```
      log q_forward = log(1/2) + log_position_density() + log_pdf(l)          (3.2)
      log q_reverse = log(1/2) - log(k + 1)                                   (3.3)
```

The claim that these need no modification is checkable, not merely arguable, on three independent
counts:

1. **Positions.** `Grid.log_position_density()` returns `-log beta` for `n_tau = None` *and* for a
   lattice. The lattice site probability is `1/n_tau = h/beta` exactly, so the lattice probability
   **is** the continuum density times the cell width. Measured: `position_density_identical = True`,
   `1/n_tau = h/beta` to the last bit. Nothing to change.

2. **Lengths.** `UniformLength.pdf = 1/(beta - h)` is precisely the density whose `h`-discretisation
   gives the lattice's `1/(n_tau - 1)`. Measured: `h * pdf(first value) = 1/(n_tau - 1)` exactly and
   `sum over lattice values of h*pdf = 1.000000000`. So the lattice length rule is the
   Riemann sum of a density, and the continuum rule is that same density — i.e. `TruncatedExponential`
   is the `h -> 0` limit of the lattice rule, not an unrelated replacement. Measured integrals:
   `TruncatedExponential(beta=10, tau_prop=1)` integrates to `0.99999999999` on `(0, beta)`, with
   sample mean `0.99946` against the analytic truncated-exponential mean `0.99995`.

3. **The `(k+1)`.** For the dimension-changing branch, the forward move draws two *continuous*
   coordinates in absolute units and the reverse picks one of `k+1` segments. The reverse kernel is
   therefore a mixture of `k+1` point masses: `(k+1)` is a **probability**, and it is a probability
   in both regimes. It is not a Jacobian, and there is no `h` hiding in it. The Jacobian of
   `(C, s, l) -> C'` restricted to the two new coordinates is **1**, because the destination's stored
   coordinates *are* `(s, l)` — the forward move writes absolute coordinates, it does not stretch
   the circle.

So the discrete-grid acceptance ratio does not merely "remain valid"; it is the same expression, and
the only thing that changed is what the density is a density *with respect to*.

### 3.3 The invalid-proposal mass, measured

The one **real** difference is the strict-interior rule. On a lattice an interval that touches a kink
exactly cannot be inserted, so a slab of width `O(h)` at each gap edge is thrown away. In the
continuum those endpoints have measure zero and the slab does not exist.

Measured exactly (closed-form quadrature for the continuum, the audited enumeration's own rule for
the lattice), with **the same truncated-exponential length law in both regimes** — `beta = 10`,
`tau_prop = 1`. Total invalid-proposal mass as a fraction of all proposals:

| cell | move/spin | `n=48` | `n=128` | `n=256` | `n=512` | `n=4096` | continuum |
|---|---|---|---|---|---|---|---|
| two short segments | M1 up | 0.19075 | 0.18084 | 0.17789 | 0.17642 | 0.17514 | **0.17496** |
| two short segments | M1 dn | 0.16993 | 0.15741 | 0.15251 | 0.15104 | 0.15013 | **0.14997** |
| two short segments | M4 up | 0.43520 | 0.42627 | 0.42358 | 0.42224 | 0.42106 | **0.42089** |
| two short segments | M4 dn | 0.45314 | 0.44695 | 0.44609 | 0.44483 | 0.44341 | **0.44323** |
| up sector **full** | **M1** up | 1.00000 | 1.00000 | 1.00000 | 1.00000 | 1.00000 | **1.00000** |
| up sector **full** | **M4** up | 0.50000 | 0.50000 | 0.50000 | 0.50000 | 0.50000 | **0.50000** |

Cross-check: the closed-form rule reproduces the accepted enumeration
`InsertRemoveMove.transitions` / `SplitMergeMove.transitions` **exactly** at `n = 48` for all four
move/spin combinations (`diff = 0.00e+00` in every case). The rule is therefore the audited rule and
not a re-derivation.

**Three conclusions, and the second and third matter more than the first.**

1. **The strict-interior slack is real, monotone in `h`, and vanishes in the continuum — but it is
   small.** At `n_tau = 128` it is `0.0059` of all proposals for M1 and `0.0054` for M4, i.e. about
   **0.6 % and 1.3 % relative**. Continuous time is *not* a large acceptance-rate win at the
   production discretisation. Anyone who expects a large speed-up from removing `h` should be
   corrected now, before it is discovered empirically.

2. **The dominant invalid mass is irreducible and regime-independent.** M1's `0.175` on a
   1-segment-in-10 cell is proposals that land on the occupied part of the circle. That is present in
   the continuum and would be present at any `h`. Continuous time does not reduce it, and a proposal
   that does — biasing the position draw toward the gaps — is a *different* improvement, out of scope
   here and requiring its own detailed-balance proof.

3. **The `full` sector is unchanged and M4 remains necessary.** M1's invalid mass on a fully occupied
   spin is **exactly 1.000000** in both regimes: there is no gap to insert into. M4's is
   **0.500000** in both, of which the entire `0.5` is the void merge branch (there is no gap to
   fill); its split branch is fully valid because `K(full) = empty`, and the empty circle admits
   every `(position, length)` pair. **Continuous time does not by itself make the full sector
   accessible.** M4 is still the mechanism, and it still works — decision-gate **Q3**'s premise is
   confirmed rather than removed.

### 3.4 An earlier comparison that was wrong, recorded so it is not repeated

A first version of this measurement compared `UniformLength` on the lattice with
`TruncatedExponential` in the continuum and reported invalid masses of `0.3627` vs `0.1748` — a
factor of two, which would have been a spectacular case for continuous time. It was a confounded
comparison: `UniformLength` has mean length `beta/2 = 5` while `TruncatedExponential(tau_prop=1)`
has mean `~1`, so the two proposals were being asked to fit intervals of very different sizes into
the same gap. The numbers above use the *same* length law in both regimes. The discrepancy is
recorded because the wrong version of this number is the one a reader would expect to see.

---

## 4. Acceptance ratios, derived

Notation: `C` a configuration, `rho(C) = w(C)` the F8-B target density (3.1), `q(C->C')` the
proposal density, `k` the number of segments in the sector being updated, `p_l` the length density,
`beta` the inverse temperature. `A = min(1, [rho(C') q(C'->C)] / [rho(C) q(C->C')])`.

### 4.1 M1 `insert_remove`

**Insertion branch** (probability 1/2). Draw `s ~ Unif[0, beta)`, `l ~ p_l`. Valid iff `(s,l)` lies
strictly inside a gap; otherwise the step is void (`Step(valid=False)`, acceptance 0).

```
      q(C->C') = (1/2) * (1/beta) * p_l(l)          [density in ds dl]
      q(C'->C) = (1/2) * 1/(k+1)                    [probability: pick one of k+1 segments]

      A_insert = min(1, [rho(C')/rho(C)] * beta / ((k+1) p_l(l)) )            (4.1)
```

**Removal branch** (probability 1/2). Pick `i` uniformly from `k`, remove segment `i`.

```
      q(C->C') = (1/2) * 1/k                        [probability]
      q(C'->C) = (1/2) * (1/beta) * p_l(l)          [density, with the same l]

      A_remove = min(1, [rho(C')/rho(C)] * k p_l(l) / beta )                  (4.2)
```

**Jacobian: none, in either branch.** The forward insertion writes the destination's stored
coordinates as exactly `(s, l)`, so the map is the identity on the new coordinate block.

**Consistency with the accepted record.** With a lattice `p_l = 1/(beta - h)`, (4.1) reads
`A = [w'/w] * beta (beta - h)/(k+1)` — the `(k+1)` **once**, not squared, exactly as F8-B corrected
and as `UniformLength`'s docstring records. The continuum expression (4.1) has the same structure
with `p_l` a genuine density.

**`tau_prop` does not affect the stationary distribution.** It appears in `A` through `p_l`, so it
changes the acceptance rate and the autocorrelation time and nothing else. Writing
`p_l(l) = e^{-l/tau}/(tau (1 - e^{-beta/tau}))`, (4.1) becomes
`[rho'/rho] * beta tau (1 - e^{-beta/tau}) e^{l/tau} / (k+1)`: the normalisation cancels and the
remaining `tau`-dependence is a genuine likelihood-ratio factor on `l`. `tau_prop` is a **tuning
knob, never a parameter of the model** — which is the statement the docstring makes.

### 4.2 M2 `shift` — already continuous

Pick `i ∈ {1..k}`, an end `which ∈ {start, end}`, and `delta` from a symmetric density `g` on
`[-a, a]`. Both directions use the **same** `delta` (this is a random walk, not a redraw):

```
      q(C->C') = (1/k)(1/2) g(delta),   q(C'->C) = (1/k)(1/2) g(delta)
      A = min(1, rho(C')/rho(C))                                              (4.3)
```

The `g` factor cancels, and it cancels *identically* whether `g(delta) = 1/(2a)` (continuum density)
or `g(delta) = 1/(2m+1)` (lattice probability). Measured: `continuum log_shift_density(2.0) =
log(1/4)` to `1e-15`, i.e. `-log(2a)` with `a = 2`. **M2 needs no change of any kind**, and this is
the move whose lattice dependence would have been easiest to get wrong.

### 4.3 M3 `complement`, M3b `pair_complement`

Deterministic: `q = q' = 1`, so `A = min(1, rho(K(C))/rho(C))`. `K` is its own inverse and
measure-preserving (§5.1). No change.

### 4.4 M4 `split_merge`

`M4 = K ∘ M1 ∘ K`, with the split branch inserting into the *complement's* gaps — i.e. carving a gap
inside one of the sector's own segments. The proposal densities are M1's with `inner = K(C)`:

```
      split:  q(C->C') = (1/2)(1/beta) p_l(l),  q(C'->C) = (1/2)/(k+1)
              A_split = min(1, [rho(C')/rho(C)] * beta / ((k+1) p_l(l)) )      (4.4)
      merge:  q(C->C') = (1/2)/k,               q(C'->C) = (1/2)(1/beta) p_l(g)
              A_merge = min(1, [rho(C')/rho(C)] * k p_l(g) / beta )            (4.5)
```

**These are formally identical to (4.1) and (4.2).** That is not a coincidence to be hand-waved: M4
is written by *reusing* `InsertRemoveMove._insert_proposals` on the complemented sector, so the
geometry cannot drift from M1's. `SplitMergeMove.__init__` even keeps the M1 object as `self._m1` for
exactly this reason.

**One caution that must be stated because it is tempting to get wrong.** It is *not* true that
`rho(K(C)) = rho(C)`: `K` flips a spin's occupation, which changes the double-occupancy length
`l_{up∩dn}` and hence both the interaction term `U l_{up∩dn}` and the determinant. M4's detailed
balance therefore **must not** be argued as "M1's applied to the complement, and the weight is
invariant". It must be argued from (4.4)/(4.5) directly — which §5.2 does, and which needs no
property of `K` beyond the geometry that defines the move. Measure-preservation of `K` is needed only
to justify the *code structure* (reusing M1's enumerator) and to justify treating the pair
`{split, merge}` as a closed move, not to justify the acceptance ratio.

---

## 5. Detailed-balance proofs

### 5.1 `K` preserves the reference measure

`SpinConfig.complement` maps a `k`-segment sector to the `k`-gap sector, exchanging occupied and
empty. In real arithmetic `K ∘ K = id`. Hence `(DK)^2 = I`, so `det DK = +-1` and `|det DK| = 1`:
`K` pushes the Lebesgue measure to itself.

Measured over 400 configurations:

* structural identity (`beta`, `full`, `k` preserved and coordinates returned): **0 failures**;
* finite-difference Jacobian on the `h`-free chart `(starts, lengths)` in time units:
  `|det DK| ∈ [0.999999997, 1.000000002]` over 400 configurations, **0 dropped**;
* maximum coordinate residual of `K(K(C))` against `C`: **`2.665e-15`**, i.e. `2.66e-16` relative.

**The Jacobian contains no `h`.** That is the point of computing it on the time-unit chart: there is
nothing lattice-specific to cancel, so there is no Jacobian term to add to (4.4)/(4.5).

### 5.2 M1 and M4 both satisfy detailed balance, term by term

For M1, let `C` have `k` segments and `C' = C ⊕ (s,l)` have `k+1`. Put
`R = [rho(C')/rho(C)] * beta/((k+1) p_l(l))`, so `A_insert = min(1,R)`. The reverse move from `C'` is
the removal branch with `k' = k+1`, giving bare ratio `1/R` and `A_remove = min(1, 1/R)`. Then

```
      rho(C) q(C->C') A(C->C')   = rho(C) (1/2)(1/beta) p_l(l) min(1, R)
      rho(C') q(C'->C) A(C'->C)  = rho(C') (1/2)/(k+1)         min(1, 1/R)
```

If `R <= 1` the left side is `rho(C)(1/2)(1/beta)p_l(l) R = (1/2) rho(C')/(k+1)` and the right side is
`(1/2) rho(C')/(k+1)`. If `R >= 1` the right side is `rho(C')(1/2)/(k+1) (1/R) = rho(C)(1/2)(1/beta)p_l(l)`,
equal to the left. **Detailed balance holds, and the identity `min(1,t) min(1,1/t) = 1` is what makes
it hold without any `h`.** The same algebra with `p_l -> p_l(g)` and "gap of the complement" in place
of "gap" gives M4 verbatim.

The argument uses only that the reverse proposal has the matching form. It is therefore invariant
under the change of time domain, which is the entire content of decision-gate **Q2**'s answer for
M1 and M4.

### 5.3 The void branch

`q(C->C')` integrates to `1 - invalid_mass` over valid destinations; the remainder is the identity
move. Since the identity move satisfies `rho(C) x = rho(C) x` trivially, the chain is a valid MH
chain with a point mass on the diagonal. This is what `Step.is_self_loop` and `transitions`'
`invalid_mass` account for, and it is regime-independent. On `k = 0` the removal/merge branch is void
with mass exactly `1/2` — measured identical in both regimes (table 3.3, `void_branch_mass = 0.5`).

---

## 6. Sector accessibility and ergodicity

| move | `k_σ` change | reaches `k = 0`? | reaches `full`? |
|---|---|---|---|
| M1 insert | `+1` | yes (from empty) | **no** — no gap exists; invalid mass exactly 1.000000 |
| M1 remove | `-1` | yes (removes last segment) | n/a |
| M3 complement | `0` | maps `full <-> empty` | yes, by fiat |
| M4 split | `+1` | yes | **yes** — `K(full) = empty`, every `(s,l)` admissible |
| M4 merge | `-1` | yes | n/a |

**M1 alone leaves `full` absorbing** (measured invalid mass 1.000000 in both regimes); **M1 + M4
leaves nothing absorbing** (M4's invalid mass on `full` is 0.500000, all of it the void merge branch,
with the split branch fully valid). This is the same conclusion the accepted P6-E2F record reaches on
the lattice (`frozen_under_M1_alone = {full}`, `frozen_under_M1_or_M4 = {}`), and §3.3's table shows
both numbers are **identical in the continuum**. M4's mechanism generalizes for free.

With M1 + M4 + M3 the state space is irreducible in the continuum by the same argument as on the
lattice: M1 and M4 change `k_σ` by `±1` in both directions over the full range, and the acceptance
ratios (4.1)–(4.5) are strictly positive wherever the destination is reachable.

---

## 7. Two things that are not quite true, and what they cost

### 7.1 `K ∘ K = id` is a round-off identity, not a bitwise one

`K(K(C))` differs from `C` by up to **`2.665e-15`** on `beta = 10`, i.e. `2.66e-16` relative — about
`2.7e-04` of the module's own `KINK_TOLERANCE * beta`. But `SpinConfig.__eq__` and `__hash__` are
**bitwise**, so `C == K(K(C))` is **False for 392 of 400** configurations even though nothing physical
differs.

Consequences, in order of importance:

* Any continuum code that identifies states across a `K` round trip — a detailed-balance test, a
  state-keyed diagnostic, a residence-time or return-time instrument — must canonicalise **with a
  tolerance** and must not use `==`/`__hash__`. `KINK_TOLERANCE = 1e-12` already exists and is ~4000x
  the observed residual, so it is a safe choice; the point is that it must be *chosen*, not inherited
  from `__eq__`.
* The production sampler is **not** affected. No lattice token, no config-keyed dictionary and no
  equality test on `Configuration` appears in the production path; `Step.is_self_loop` is
  `not step.valid`, not an equality. The finding is about test instruments, not about the chain.

### 7.2 The accepted M4 and D2 evidence is keyed on lattice bit strings

`tests/test_p3_detailed_balance.py` compares configurations through `_key`/`_state_of`, which delegate
to `_bits_of`, which uses **`N_TAU`** — a bit string in which bit `i` is the occupation of slice `i`.
`tools/p6_e2f_verify.py::conjugation_identity` likewise references bit strings and `N_TAU`
(36 lines; mechanical scan, block F).

A bit string presupposes that every segment endpoint is a multiple of `h`. **In continuous time the
state space is uncountable and Test D2's transition matrix does not exist.** It is not that D2 would
fail; it cannot be written down. So:

* the accepted M4 conjugation evidence does **not** transfer to the continuum, and
* the continuum detailed-balance test is a **different instrument** — a tolerance-canonicalised state
  key plus a statistical stationarity test on the joint move set — not a re-run of D2.

This is a **P7-A1 obligation**, named in document 3 as validation test V-db-1.

---

## 8. What does *not* need to change

Stated as a list, because it is the operational content of gate **Q2**:

1. `src/determinant.py` — unchanged. It takes the kernel as a callable and times as floats.
2. `src/local_weight.py` — unchanged. It takes `delta_up`/`delta_dn` as callables; `log_rho = w`, no
   `1/k!`, no `2k log h`.
3. `src/segments.py` — unchanged. Segments are already exact intervals; `single_occupation_length`
   already cuts the circle at kinks.
4. `InsertRemoveMove.step`, `ShiftMove.step`, `ComplementMove.step`, `PairComplementMove.step`,
   `SplitMergeMove.step` — unchanged, as densities.
5. `log_acceptance` — unchanged; it is one function and it is already regime-free.
6. `Grid.log_position_density`, `Grid.sample_position`, `Grid.sample_shift`,
   `Grid.log_shift_density` — unchanged (the continuum branches already exist).

**Changes required** are confined to: which kernel is passed (`lattice_kernel(...)` -> `TauCache(...)`
or `Hybridization.tau`), which `Grid`/`LengthProposal` pair is constructed
(`Grid(beta, n_tau)`/`UniformLength` -> `Grid(beta)`/`TruncatedExponential`), the configuration
schema that records which of the two was used, and the test instruments that cannot exist in the
continuum. Document 4 is the itemised version.

---

## 9. Risks specific to the updates

| # | Risk | Status |
|---|---|---|
| U1 | Assuming the discrete acceptance ratio transfers | **Answered.** It is the same expression (3.2)/(3.3); §3.2 gives three checkable reasons and §5.2 gives the proof. |
| U2 | Adding a spurious `2k log h` or Jacobian to `rho` | **Answered.** §3.1; `local_weight.py` already documents it; §5.1 measures `|det DK| = 1` on an `h`-free chart. |
| U3 | Expecting a large acceptance gain from continuous time | **Corrected in advance.** §3.3: the strict-interior slack is ~0.6 % (M1) and ~1.3 % (M4) of proposals at `n_tau = 128`. The gain is physical, not statistical. |
| U4 | Supposing continuous time makes `full` reachable | **False.** M1's invalid mass on `full` is exactly 1.000000 in both regimes; M4 is still required (§3.3, §6). |
| U5 | Testing detailed balance with bit-string keys | **Real, blocking for the test, not for the solver.** §7.2. Needs a new instrument in P7-A1. |
| U6 | Using `==` across a `K` round trip | **Real.** §7.1. 392/400 configurations "differ" bitwise by `2.7e-04 KINK_TOLERANCE`. |
| U7 | Losing the `k = 0, full` convention when `Grid` becomes continuous | **Not observed.** Convention C1 lives in `SpinConfig`, not in `Grid`; all `k = 0` handling measured identical in both regimes. |
| U8 | `memoize_kernel` / `lattice_kernel` silently retained, snapping continuous times | **Must be enforced by construction.** Both raise or snap, so they cannot be *silently* used — `lattice_kernel` raises off-lattice — but the migration must remove them from the continuous path rather than rely on a runtime raise (document 4). |

**Updates verdict: M1, M2, M3, M3b and M4 all satisfy detailed balance in continuous time, with
unchanged acceptance expressions and no new Jacobian. The only genuinely new work is the
verification instrument, not the algorithm.**
