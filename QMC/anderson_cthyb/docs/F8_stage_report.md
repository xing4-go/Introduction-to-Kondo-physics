# F8 stage report — CT-HYB measure correction

Date: 2026-10-11.  Decision: **F8-A BLOCKED / STOP.**  No production code was modified.

F8's order is explicit: "If F8-A fails, STOP without editing production code." F8-A fails its own
gate ("Do not proceed to F8-B if any factor remains ambiguous"). This report covers F8-A only;
F8-B and F8-C were **not entered**, so `docs/F8_repair_report.md` and
`docs/F8_validation_report.md` are not applicable and were not written.

---

## 1. Files created or modified

**Created**

| file | content |
|---|---|
| `docs/F8_acceptance_derivation.md` | the five-quantity MH derivation per move, the two competing readings, the blocked factor |
| `docs/F8_stage_report.md` | this file |

**Created earlier in this stage, retained**

| file | status |
|---|---|
| `docs/F8_measure_discriminator.py` | **defective** (§4); did not produce a verdict, and is not relied on |

**Frozen-baseline hashes (SHA256), recorded at the F8-A gate** — F8-B would have begun from
these, so they are recorded now for whichever stage resumes:

| file | SHA256 | last written |
|---|---|---|
| `src/local_weight.py` | `C4BBFC436E1E3A63AD3E3F5B6392FC2535A299F113947892162F780D7A1FDF99` | 2026-10-11 01:51:18 |
| `src/updates.py` | `3FB62FBF3F5DD7531BEF4BC39A210483C5D857CB9A370E65A69462C51ECFB5E9` | 2026-10-11 02:26:16 |
| `src/determinant.py` | `89BE4B0F3842495F60BB587E7AA8A4A21A676B419726CDEBB9F5285D07DD3DA5` | 2026-10-11 00:23:33 |

**Modified: none.** `src/updates.py`, `src/local_weight.py`, `src/determinant.py`, the
hybridisation kernel and every reference tolerance are **byte-for-byte untouched** — the F7
freeze is intact (`src/local_weight.py` 01:51, `src/updates.py` 02:26, both pre-F7 timestamps).
Git is not available (`Is a git repository: false`), so no commit was made or attempted, and
nothing outside `anderson_cthyb/` was touched. No test was weakened, skipped or deleted.

## 2. Mathematical formulas

Derived and stated in full in `docs/F8_acceptance_derivation.md`:

```
per-configuration lattice cell volume
    k = 1:  (∫∫ dl ds) / (n(n−1))  = β² / n²       = h²
    k = 2:  ((1/2!)∫∫∫∫_{non-overlap}) / (2·C(n,4)) = (β⁴/12)/(n⁴/12) = h⁴
    ⇒  cell volume = h^{2k},  target probability  π(C) ∝ w(C)·h^{2k}      [Candidate B]

MH ratios, physical weight / measure / forward proposal / reverse proposal / acceptance:
    M1:  R = (w'/w) · β / ((k+1) p_l(l))                    ... (★)  derived
    M2:  R = w'/w                                   [q cancels: symmetric proposal]
    M3, M3b:  R = w'/w                              [deterministic involutions, q ≡ 1]

what the code computes (log_rho = ln w − Σ lgamma(k_σ+1), q_fwd a density, q_rev a probability):
    M1:  R = (w'/w) · β / ((k+1)² p_l(l))                    ... (†)  = spec (5.5)
```

(★) and (†) differ by exactly one factor of `(k+1)`, and that difference **is** the blocked
factor.

## 3. Tests executed

**None this stage.** This is deliberate: F8-A forbids modifying production code, F8-B (which
owns new tests) was not entered, and every existing test has an unmodified target. Running the
suite would produce the same `1 failed, 324 passed, 1 skipped` reported in
`docs/F7_stage_report.md` and would prove nothing about the blocked factor.

The F7 deliberate failing regression test
(`tests/test_expansion_measure.py::test_target_density_carries_no_residual_factorial`, fails by
exactly `ln 2`) is **preserved and unmodified**.

## 4. Numerical results and discrepancies

### The F7 conclusion was re-tested and stands

A challenge to F7 was raised from `src/updates.py`'s module docstring (lines 16–19), which
asserts the `(k+1)²` of (5.5) is "one factor from the measure and one from the uniform removal";
if so, the `1/k_σ!` in `log_rho` would be the correct quotient-measure factor and the sampler
would be right. The question reduces to the volume one lattice configuration owns, and that has
a closed form — computed in `docs/F8_acceptance_derivation.md` §0 for `k = 1` and `k = 2`, and
both give `h^{2k}`. **The `k!` of `(1/k!)Π ds dl` is cancelled by the `k!` in the count of valid
configurations**, because the valid (non-overlapping) region is not the full ordered box (`k = 2`:
box `β⁴`, non-overlapping ordered region `β⁴/6`). **F7's Candidate B conclusion is confirmed.**

A refinement falls out that F7 did not state: the target is `∝ w·h^{2k}`, **not** `∝ w`. These
differ by a `k`-dependent factor, so the correction is `ln ρ ← ln w + 2k ln h`, which is **not**
the same as "delete the `lgamma` terms". Writing the fix as a deletion would be wrong.

### The blocker

Fixing the target to `π ∝ w·h^{2k}` does not by itself yield the correct chain. `log_acceptance`
combines a **density** (`log_q_forward`: position `1/β` and length `p_l`) with a **probability**
(`log_q_reverse`: `1/(k+1)`) symmetrically, and under the two conventions (★) and (†) differ by
`(k+1)`. Which of the two `(k+1)` factors is the measure factor and which is the proposal factor
**could not be resolved to F8-A's standard.** The docstring's claim is *consistent* with the code
but is **not proven**, and §0 shows it cannot be true in the stated form, because `h^{2k}` already
accounts for the cell volume in full. Per the standing rule against changing several independent
parts of the solver at once, the fix is not attempted.

### The discriminator's defect (reported, not hidden)

`docs/F8_measure_discriminator.py` was built to settle B versus C numerically from an independent
ED reference (ε_d = −0.5, ε_c = [−0.7, +0.6], V = [0.4, 0.3], β = 2.0; `A_4/A_2 = +7.513967e-02`).
**It did not converge** — `R = S_2/(S_1 h²)` ran `+1.95 → +7495` over `n_τ = 6 … 32` instead of
approaching `1.0` (B) or `0.5` (C). The cause is located exactly, in the script and not the
physics: its `bath_gf` reduces `τ` to `t = τ mod β ∈ [0,β)` and multiplies by `occ = f`
unconditionally, but the `+f·e^{ετ}` branch is the `τ < 0` branch — the code returns
`e^{−ε(β−L)}f` where it needs `e^{+εL}f`, off by `e^{βε_j}` (`4.055` on the `ε = −0.7` level,
`0.301` on `ε = +0.6`). That also inverts the `L`-dependence of the `ε = −0.7` term, which is
why `S_1` grew faster than `n_τ²`. **The script is not repaired**, because it is not needed: §0
settles B in closed form, and the F8-A blocker is a different factor. The script is retained only
as a record of the attempt.

**`⟨sign⟩` was never consulted as evidence, no sweep count was raised, and no tolerance was
changed to obtain any of the above.**

## 5. Known limitations and the first divergence

**First divergence from an independent reference:** the same one isolated in F7 —
`WeightModel.log_rho`'s `1/(k_σ!)`, `src/local_weight.py:147`, classification **mathematical**
(a measure-convention error), now sharpened to "the target is `w·h^{2k}`, not `w`". It is not a
statistical shortfall and no amount of sampling fixes it.

Limitations, stated plainly:

1. **The correction is not implemented.** The `(5.5)` bookkeeping is unresolved (§4). Under B,
   `src/local_weight.py:24–25`'s claim that one `1/(k+1)` inside the `(k+1)²` *is* the measure
   factor is a detailed-balance hazard.
2. **The discriminator is defective** and produced no verdict. §0's analytic count is the only
   independent support for B beyond F7's oracle; it is exact but is a two-case computation, not a
   general proof.
3. **No end-to-end validation.** No `D_occ` comparison against ED under a corrected target exists.
4. **F8-C's independent ED comparison was never reached** — correctly, since F8-B was not entered.
   Per F8, the 324 passing tests are **not** treated as sufficient.
5. **The F7 wall-time anomaly (249 s → 1253 s) is still unattributed.** F8 requires it be
   investigated separately and forbids claiming a regression without isolating it. It is recorded
   as **unattributed**, not as a regression. Per F8, no sampler optimisation is undertaken while
   correctness is unresolved.

## 6. Decision

**F8-A BLOCKED / STOP.**

| F8-A requirement | status |
|---|---|
| derivations for every move, five quantities separated | **met** (`docs/F8_acceptance_derivation.md` §1) |
| `k = 0→1` and `k = 1→2` given particular attention | **met** (§1, §2) |
| factorial-from-overcounting distinguished from `1/(k+1)`-from-selection | **met in form**, **not resolved in fact** — this is the blocker |
| "explicitly identify which existing code expressions remain correct and which must change" | **partly met** — table in §4 of the derivation; one row is **OPEN** |
| "Do not modify production code" | **met** — nothing modified |
| "Do not proceed to F8-B if any factor remains ambiguous" | **applied** — one factor is ambiguous, so F8-B was not entered |

The stage stops on an **identified, localised, single** unresolved factor, not on a vague
failure. **P3 is not restored to PASS.** P4 and P5 remain not authorised and were not entered.

**What unblocks F8-A** (one change at a time):

1. Choose one measure — ordered (`Π ds dl`, each configuration appearing `k!` times) or
   unordered — and derive `q_forward` and `π` in **that one measure**, stating explicitly which
   it is.
2. Under that choice, re-derive the boxed (5.5) and compare against both (★) and (†); the
   deciding question is whether the second `(k+1)` is a measure factor (then `ρ` keeps a
   factorial-like term) or a proposal factor (then `ρ ← w·h^{2k}` and (5.5) becomes (★)).
3. Only then write the corrected-measure regression test and make the minimal edit.
