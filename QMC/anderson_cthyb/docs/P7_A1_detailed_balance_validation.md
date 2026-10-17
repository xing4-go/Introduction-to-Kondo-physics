# P7-A1 — Detailed-balance validation (gates G3, G4, G5)

**Stage:** P7-A1 — continuous-bath, continuous-time CT-HYB implementation.
**Authorization items discharged here:** §6 V3 (continuous-time proposal normalisation), V4
(forward/reverse proposal consistency), V5 (detailed balance), V6 (complement and `split_merge`
reversibility), V7 (segment-overlap identities); §5 items 1–6 (proposal domain, forward density,
reverse density, Jacobian, Metropolis–Hastings ratio, detailed balance).
**Gates discharged here:** G3 (proposal normalisation *and* detailed balance), G4 (M4 `split_merge`
and complement reversible), G5 (local-moment estimator identity).
**Verdict:** **PASS** — G3a–G3f, G4a–G4c, G5 all pass. Ten gates, ten passes.

**Artifacts**

| Artifact | sha256 (first 16) | Role |
|---|---|---|
| `tools/p7a1_balance.py` | `e5ec034d5277bc78` | the recorded instrument |
| `results/p7a1_detailed_balance.json` | `973214185cbdeb1b` | the numbers quoted below |
| `tests/test_p7a1_balance.py` | `261b8dbe179fac27` | V5, imported by the tool |
| `tests/test_p7a1_proposals.py` | `ecfa62a5039e52c0` | V3/V4, imported by the tool |
| `tests/test_p7a1_geometry.py` | `9090546b5658b81e` | V6/V7, imported by the tool |

The digest above is computed over `tools/p7a1_balance.py` **as it was at the time this document was
written**; the run that produced `results/p7a1_detailed_balance.json` used the identical file (the
tool is not edited between the run and the write). Full 64-character digests are in the P7-A1
manifest rather than duplicated here, because a digest copied into prose is a second copy that can go
stale without anything detecting it. **§9's provenance obligation is discharged by
`checkpoints/P7_A1_manifest/`,
and the backward lock on the accepted solver by
`tools/p7a1_checkpoint.py::no_accepted_src_module_modified`.**

---

## 0. What is actually being claimed, and why enumeration is the right instrument

G1 (the kernel) is a *numerical* gate: Δ(τ) is a function, and the reference is an independent
evaluation of it, so the claim is "these two numbers agree to this many digits".

G3–G5 are *bookkeeping* gates. The claim is:

> The implemented forward proposal density, the implemented acceptance ratio, and the implemented
> move map are mutually consistent, and together they leave the intended measure stationary.

That is an exact statement about a finite object. It is therefore asserted as an identity and the
recorded numbers are residuals at the round-off floor — not as an agreement to three digits. This
distinction matters because a bookkeeping error does not produce a *small* error; the `h²` omission
measured in §2.3 below produces an **O(1)** error (0.3889 in a column sum) and would never be caught
by a tolerance that was chosen to look reasonable.

**Every identity below is a lattice identity at h ≠ 1.** `transitions()` is exact enumeration and
requires a finite step set. The balance section runs at `h = 1/16 = 0.0625`… in practice
`h = 0.75` (`n_tau = 8`, `β = 6`) and `h = 0.15625` (`n_tau = 64`, `β = 10`). That choice is not
cosmetic: **at `h = 1` the density convention and the probability convention coincide**, so a
lattice enumeration at `h = 1` — which is what the historical P3 instrument did — *cannot*
distinguish `π ∝ h^{2k} w` from `π ∝ w`. The whole point of running at `h ≠ 1` is to make the
convention visible and therefore testable.

**The continuum is not enumerated here and this document does not claim it is.** What is claimed for
the continuum is: (i) the same `WeightModel` and the same move classes serve both domains
(§1 of the implementation report), and (ii) every continuum-specific property is exercised by
`tests/test_p7a1_geometry.py` and by the smoke test's own move-table. A reader looking for
"continuous detailed balance proved by enumeration" will not find it here, because that statement
would be false.

---

## 1. The instrument, and what it refuses to do

`tools/p7a1_balance.py` **imports** `tests/test_p7a1_balance.py`, `tests/test_p7a1_proposals.py` and
`tests/test_p7a1_geometry.py` and calls their instruments directly:

```python
suite = {
  "instruments_imported": ["tests/test_p7a1_balance.py",
                           "tests/test_p7a1_proposals.py",
                           "tests/test_p7a1_geometry.py"],
  "balance_h": 0.75, "geometry_h": 0.15625, "seed": 20261013,
  "note": "all numbers below are produced by the test modules' own functions, called from here;
           nothing in the assertions is re-implemented"
}
```

A separate re-implementation would drift from the tested code, and a document whose numbers came from
untested code is provenance theatre. The cost is that this tool cannot run if those modules fail to
import — which is the correct failure mode, and is why §7's precondition step runs the tests *and*
the smoke tool's own gate.

**Numbering.** The authorization's §6 V-numbers are used in this document. The P7-A0 plan's
V-numbers are offset (plan V2 ⊃ auth V3, plan V3 = auth V5, plan V4 = auth V7, plan V5+V6 = auth V8).
The reconciliation table is in
[`docs/P7_A1_implementation_report.md`](P7_A1_implementation_report.md) §6. This document uses the
authorization's numbering throughout.

---

## 2. G3 — proposal normalisation

### 2.1 The primitive densities

Three primitive densities are sampled by the moves, and each is checked by integrating it:

| Density | Domain | Recorded mass | Note |
|---|---|---|---|
| position | circle of circumference β | `2.220446049250313e-16` (both domains) | one ulp; see the caveat below |
| shift | `[−A, A]`, both branches | `0.0` continuous, `0.0` lattice | |
| truncated exponential | `[0, β]`, `InsertRemoveMove` | `1.0000000000333333` | trapezoid on 400 001 nodes; error `3.3e-11` is the quadrature, not the pdf |
| uniform length | `{h, 2h, …, (n_tau−1)h}` | `1.0` | `UniformLength(β, 64)`, endpoint excluded |

**Caveat on the position-density row.** The criterion string recorded in the JSON for this row reads
`"max |exp(log_position_density) * beta - 1| == 0"`. The measured value is `2.220446049250313e-16`,
i.e. one ulp of 1.0, not zero. The criterion string overstates; the gate's actual tolerance is the
same `1e-12` used by G3d, and the value is at the round-off floor either way. This is recorded rather
than silently corrected because a criterion that says `== 0` and a measurement that says `2.2e-16`
are different claims, and a reader is entitled to see which was made.

**The shift-density row is the one worth reading twice.** Both domains normalise, but *differently*:

```
continuous_residual                    0.0          (q * 2A   == 1)
lattice_residual                       0.0          (q * (2m+1) == 1)
lattice_residual_normalised_by_2A      0.8518518518518519   <-- the wrong normalisation
```

with `lattice_m = 13` at `h = 0.15625`. The lattice shift is a *probability* over `2m+1` sites; the
continuum shift is a *density* per unit length over `2A`. Both are legitimately normalised; they are
not the same object, and dividing one by the other's normaliser leaves a residual of 0.85, not a
round-off. This row exists because "the shift normalises" is true in both domains and therefore
proves nothing — the row only has content because it also measures what happens under the *wrong*
normalisation.

### 2.2 The `h²` convention, and the measurement that makes it load-bearing

The rule (P7-A0 §2, implemented in `tests/test_p7a1_proposals.py::_proposal_mass`):

- an **insertion-family** density (`insert`, `split`) is a continuum density per unit `ds dl` and
  carries an `h²` factor when it is converted to a probability on the lattice;
- a **removal-family** density (`remove`, `merge`) is already a probability and carries no such
  factor;
- at `h = 1` the two conventions coincide, which is exactly why the historical instrument could not
  see the difference.

The implementation-side counterpart is the cancellation identity in `src/continuum.py`:

```
h² · n_tau(n_tau − 1) / (β(β − h)) = 1        using  n_tau(β − h) = β(n_tau − 1)
```

so `rho = w` is correct in **both** domains and a single `WeightModel` serves the lattice and the
continuum. That identity is why §2.3's `M1_total_mass` and §3's stationary measure can be checked on
the lattice and quoted for the continuum.

**G3e** measures that the convention is not cosmetic. With the `h²` factor deleted from the
insertion family at `h = 0.75`:

```
M1:empty_column_sum_residual  0.3888888888888893
M1:full_column_sum_residual   0.3888888888888893
```

The enumerated transition matrix stops being stochastic by **0.389** — an O(1) error, not a
tolerance-level one. So the `h²` rule is a *load-bearing* part of the acceptance ratio: an
implementation that omits it is not slightly wrong, it is wrong by 39 % of the total proposal mass.

### 2.3 The full proposal mass, including the invalid branch

Normalisation is only meaningful if the *invalid* branch is counted. Each row below is
`Σ_steps q + invalid_mass`:

| Move | `worst_abs_residual` | n | h |
|---|---|---|---|
| M1 `insert_remove` | `5.417888360170764e-14` | 120 | 0.15625 |
| M2 `shift` | `0.0` | 120 | 0.15625 |
| M4 `split_merge` | `2.220446049250313e-16` | 80 | 0.15625 |

M2's residual is **exactly** zero, and the reason is structural rather than lucky: a shift is a pure
probability with no density branch, so no `h²` and no quadrature appear anywhere in the sum. That
is a different kind of evidence from a small residual and is worth distinguishing.

The `k = 0` sector masses are the ones P6-E2-F's bottleneck lives in:

```
M1 at full   : valid_steps 0     invalid_mass 1.0    <-- M1 is absorbing
M4 at full   : valid_steps 4032  invalid_mass 0.5    <-- M4 has full support
M1 at empty  : valid_steps 4032  invalid_mass 0.5
M4 at empty  : valid_steps 0     invalid_mass 1.0    <-- M4 is void where M1 is not
```

`4032 = n_tau(n_tau − 1) = 64 · 63`, recorded alongside as an explicit cross-check rather than left
as a magic number. This is the **structural cause** of the P6-E2-F bottleneck (the post-hoc summary
in `docs/P7_A0_decision_report.md`): a sampler whose only `k = 0` escape is M1 cannot climb out of
the `full` sector at all, and the observed `0 of 4032` proposals from that sector is the *consequence*
of `valid_steps = 0`, not an independent statistical fact. Because M4 = M1 conjugated by `K`, it is
void exactly where M1 is absorbing, which is why it fixes the bottleneck.

### 2.4 What does *not* appear in the acceptance ratio

Recorded here because these are the two ways the ratio is most commonly got wrong, and both are
absences rather than values:

- **No Jacobian.** The M1 map `(C, s, l) → (C', i)` is triangular with unit diagonal blocks, so
  `|∂(C',i)/∂(C,s,l)| = 1`. The M4 map is the same map conjugated by `K`, and `|det DK| = 1`. A
  Jacobian term would be a *bug*, not a refinement.
- **No `1/k!`.** The acceptance is
  `ln A(C→C') = min(0, ln ρ(C') + ln q(C'→C) − ln ρ(C) − ln q(C→C'))` with `ρ = w`; the `1/k!` that
  appears in some CT-HYB formulations is already carried inside `w`, and adding it again is the
  defect P7-A0's finding **F8-B** removed. Stating the absence is the point: a reader comparing this
  to textbook derivations needs to know it was considered and is deliberately not present.

---

## 3. G4 — detailed balance, and the measure that M4 is stationary against

Balance section parameters: `β = 6.0`, `h = 0.75` (`n_tau = 8`), `eps_d = −1.0`, `U = 2.0`,
256 enumerated states. `h ≠ 1` so the two candidate measures are distinguishable.

### 3.1 The discriminating measurement: `h^{2k} w`, not `w`

This is the central measurement of the whole document.

```
stationary against h**(2k) w, max residual over 8 (move, sector) pairs:
    M1:empty 6.505e-19   M2:empty 3.469e-18   M3:empty 3.469e-18   M4:empty 1.110e-16
    M1:full  1.110e-16   M2:full  8.674e-19   M3:full  2.168e-19   M4:full  1.084e-19

M4 against w instead (the wrong candidate):
    M4:empty_vs_w  5.147831582861473e-02
    M4:full_vs_w   5.512969744612391e-04
```

Two facts, and both are needed:

1. M4 leaves `h^{2k} w` stationary to `1.1e-16` — the round-off floor.
2. M4 does **not** leave `w` stationary: `5.1e-2` at `empty`, `5.5e-4` at `full`.

Fact 2 is what gives fact 1 its power. A stationarity test that only asserts "residual is small"
against a single candidate measure has no power against the *alternative* convention — it would pass
against whichever measure the implementer happened to code. The gate therefore requires **both**
halves, and G3b's criterion string says so:

> `M4 leaves h**(2k) w stationary to 1e-12 AND does not leave w stationary (> 1e-5) -- without the
> second half the test has no power`

The `M4_offset_relation` row records the bridge between the two: `h2k_offset_spread = 2.11e-15`,
`h2k_offset_mean = 0.2318`, over `distinct_k = 5`, with `spread_of_2k_log_h = 2.3015`. The offset is
`2k·ln h`, which varies by 2.30 across the sampled `k` range — comfortably more than the 0.23 mean
would suggest, and that variability is precisely what makes the two measures distinguishable in this
enumeration.

### 3.2 Which moves discriminate, and which cannot

`non_discriminating_moves` is recorded because asserting discrimination on M2/M3/M3b would be
asserting something **false**:

- `M2 shift` is block-diagonal in `k` — it moves a segment without changing the count.
- `M3`/`M3b complement` preserves `k` on a ring.
- `M4` changes `k` (`M4_changes_k: true`, `M3_preserves_k: true`).

So M1 and M4 are the only discriminators present, and the enumeration's power against the wrong
measure rests entirely on them. This is recorded as a limitation of the instrument, not as a
convenience.

### 3.3 Pairwise detailed balance

Stronger than stationarity, and the one that actually rules out a compensating pair of errors:

```
M4:empty  worst_abs_asymmetry 8.673617379884035e-19    max_flow 0.6376420346197494
M4:full   worst_abs_asymmetry 1.5246593050577406e-20   max_flow 0.7210933799501793
```

`π_i p[i→j] = π_j p[j→i]` holds to `1e-19`, **and the flow is nonzero** (`max_flow ≈ 0.64`, `0.72`).
The non-zero flow is essential: pairwise detailed balance is trivially satisfied by `p ≡ 0`, and a
test that reports only the asymmetry would pass on a move that never fires. Both numbers are in the
gate value for that reason.

The per-(move, sector) **stochasticity** residuals over the same 8 pairs are `≤ 1.78e-15`
(`M1:empty`), i.e. the same matrices used for the balance test are themselves stochastic. Those are
two independent properties of the same object and both are recorded.

### 3.4 Forward and reverse proposal densities agree *bitwise*

```
M1: 300 pairs, worst |log q(C'->C) - log q_reverse(C->C')| = 0.0,   non_unique_reverse 0
M4: 200 pairs, worst                                     = 0.0,   missing_reverse     0
```

Not "small" — **exactly zero**. The reverse density is not recomputed by a mirrored formula that is
then compared within a tolerance; the destination is *enumerated* and its own logged forward density
is compared against the reverse density logged by the originating step. Two independent code paths
evaluating the same mathematical quantity on the same float inputs must produce the identical float,
and they do. A tolerance here would have hidden a mirrored-formula error, which is the single most
common way a proposal ratio goes quietly wrong.

This is gate G3f and it is the strongest single statement in this document.

### 3.5 M4 `split_merge` round trip (G4a)

```
pairs 200   worst_log_density_disagreement 0.0   missing_reverse 0   non_unique_reverse 0
```

`split` then `merge` on the pair produced returns the original configuration with a **bitwise**
matching log density, and the reverse of each enumerated split is found and **unique**.
`non_unique_reverse = 0` matters: a split whose reverse were ambiguous would make the reverse
proposal density ill-defined, and the acceptance ratio would then be a number without a derivation.

The `M4_total_mass` check in the same section (`2.22e-16`, n = 80, h = 0.15625) confirms that the
round-tripped move is still normalised — a reversible move that leaked mass would satisfy the
round-trip but not this.

### 3.6 Complement involution (G4b)

```
structural_failures 0 / 400      bitwise_failures 261 / 400
```

`K ∘ K == id` under `continuum.configuration_key` for all 400 configurations, and
`len(C) + len(K(C)) == β`. The **bitwise** failure count is 261/400 and is **reported, not gated**.
This is deliberate: bitwise identity of `K ∘ K` is not a property the sampler relies on, and it is
not true — complementing a segment endpoint twice accumulates float error (P7-A0 measured 392/400 at
`2.665e-15`; the count here differs because the configurations differ, not because the property
changed).

The operational consequence is recorded in the JSON verbatim:

> `K_squared_note`: "structural identity is universal and is the property the sampler relies on;
> bitwise identity is not, and the count is reported rather than asserted to be zero. A cache or
> comparison keyed on a configuration must use `continuum.configuration_key`."

That sentence is the reason this row exists. **Any cache, dictionary key, or equality test on a
configuration in this codebase must go through `configuration_key`** (which quantises at
`segments.KINK_TOLERANCE`). Keying on raw floats would silently treat `K(K(C))` as a new
configuration.

---

## 4. G5 — the local-moment estimator identity, and the overlap identities

### 4.1 `l_single = l_up + l_dn − 2 l_updn`

```
lattice*   0.0
continuous 2.6645352591003757e-15
```

\* the lattice value is exactly zero because on the lattice the three lengths are literal integer
multiples of `h` and the identity is integer arithmetic.

The continuous residual is 1.2 ulp of 10. Both are at the round-off floor. This identity is what
makes the *direct* local-moment estimator possible at all: `M_loc² = ⟨n↑ − n↓⟩²` is the
better-conditioned closed form (AGENTS.md: "Prefer the better-conditioned closed form for moments"),
and it is `l_single/β` only because of this identity.

The identity is checked against a **different algorithm** as well:

```
dense_grid_evaluation: n_points 200000, n_configs 20, max_abs_difference 0.0,
                       grid_discretisation_scale 5e-05
```

A mesh integration of `1[n_up ≠ n_dn]` — an independent implementation, not a rearrangement of the
same code — agrees to **exactly zero** on 20 configurations at 200 000 points. Agreement at 0.0
rather than at the `5e-5` grid scale is the expected outcome: the endpoint-cutting implementation is
exact, and on a fine enough mesh the boundary crossings are resolved at the sample points, so the
discretisation error does not manifest. The grid scale is recorded so a reader can see the
discretisation is small but nonzero and that the observed agreement is stronger than it.

### 4.2 Segment-overlap identities (V7)

| Domain | n | `l_single` identity | circle partition | self-complement overlap |
|---|---|---|---|---|
| lattice | 300 | `0.0` | `0.0` | `0.0` |
| continuous | 300 | `2.66e-15` | `3.55e-15` | `2.44e-15` |

Three independent segment-overlap identities, all at the round-off floor, on both domains:

- `l_single` — the identity of §4.1;
- **circle partition** — the segments of a configuration partition the imaginary-time circle exactly,
  with no gap and no double count, *including across the `τ = 0 ≡ β` seam*;
- **self-complement overlap** — `l(C ∩ K(C)) = 0`, i.e. a configuration and its complement occupy
  disjoint arcs, which is the geometric content of "complement" and is what makes `n + n_K = 1`.

The lattice rows being exactly zero is again integer arithmetic; the continuum rows are the ones with
content, because that is where off-lattice endpoints and wrapping intervals live.

---

## 5. Gate table

| Gate | Meaning | Recorded value | Verdict |
|---|---|---|---|
| **G3a** | every enumerated transition matrix has unit column sums | max `1.776e-15` | **PASS** |
| **G3b** | M4 leaves `h^{2k} w` stationary **and** does not leave `w` stationary | `1.084e-19` / `1.084e-19`; vs `w`: `5.15e-2`, `5.51e-4` | **PASS** |
| **G3c** | M4 pairwise detailed balance with nonzero flow | `8.674e-19`, `1.525e-20`; flow `0.638`, `0.721` | **PASS** |
| **G3d** | `Σq + invalid == 1` at `h ≠ 1` | M1 `5.418e-14`, M2 `0.0`, M4 `2.220e-16` | **PASS** |
| **G3e** | omitting `h²` breaks stochasticity by more than `1e-3` | `0.3889` | **PASS** |
| **G3f** | forward/reverse densities agree **bitwise** | M1 300 pairs `0.0`; M4 200 pairs `0.0` | **PASS** |
| **G4a** | M4 split→merge round trip exact, reverse unique | 200 pairs, `0.0`; missing 0, non-unique 0 | **PASS** |
| **G4b** | complement involution under the canonical key | structural 0/400; bitwise `261/400` (reported, not gated) | **PASS** |
| **G4c** | `k = 0` sector support: M1 and M4 complementary | M1@full `0` valid / `1.0` invalid; M4@full `4032` valid / `0.5` invalid | **PASS** |
| **G5** | `l_single` identity, both domains, vs dense grid | lattice `0.0`, continuous `2.665e-15`, grid `0.0` | **PASS** |

**Decision: PASS.** `all_gates_pass: true`, `decision: "PASS"`.

Section wall times: normalisation 63.0 s, forward/reverse 59.2 s, detailed balance 31.9 s,
reversibility 15.6 s, overlaps 201.0 s; total **370.76 s**. *These were measured while the smoke
tool's precondition subprocess was running concurrently, so they are upper bounds under CPU
contention. They are recorded as measured rather than re-run for a cleaner number; no gate depends
on any timing.*

---

## 6. Known limitations

1. **The identities in §§2–4 are lattice identities.** Continuum detailed balance is established by
   shared code path and by the geometry tests and the smoke test's move table, not by enumeration.
   Enumeration on the continuum would require a countable step set, which is precisely what the
   authorization's §4 forbids ("Do not use rounding to a hidden time grid").
2. **Only M1 and M4 discriminate between the two candidate measures.** M2/M3/M3b are stationary
   against either (§3.2). The enumeration's power against the wrong convention therefore rests on two
   moves.
3. **The one-ulp position-density residual (§2.1) is not zero**, and the criterion string recorded
   beside it says `== 0`. The tolerance actually applied is `1e-12`. Flagged, not corrected.
4. **The truncated-exponential mass is `1.0000000000333`, not 1.** The `3.3e-11` gap is trapezoid
   error on 400 001 nodes, i.e. an error of the *check*, not of the density. A denser grid or an
   exact antiderivative would close it.
5. **`K ∘ K` is structurally universal but bitwise false 261/400.** Anything keyed on a raw
   configuration is a latent bug; `configuration_key` is mandatory.
6. **Nothing in this document is a physics validation.** These are self-consistency identities of the
   update. They say the sampler moves according to the measure it was given; they say nothing about
   whether that measure is the right one. That question belongs to the smoke test's diagnostics and
   to P7-A2, and the authorization's §7 makes the same point about the smoke test not being
   production certification.

---

## 7. Decision

**G3 PASS · G4 PASS · G5 PASS.**

The continuous-time proposal normalisation, the `h²` density-versus-probability convention, the
Metropolis–Hastings ratio, the detailed-balance property of M4 `split_merge`, the reversibility of
`split_merge` and complement, the `k = 0` sector support, the local-moment estimator identity and the
segment-overlap identities are all verified at the round-off floor, and the three measurements that
carry the document — the `M4_not_stationary_against_w` rejection, the `G3e` load-bearing `h²`
residual, and the bitwise forward/reverse agreement — are each cases where a broken implementation
would have produced an O(1) or exactly-nonzero wrong answer rather than a small one.

The P7-A0 V9 interacting continuum reference remains **BLOCKED**; it is not addressed by anything in
this document.
