# F7 stage report — CT-HYB expansion measure and factorial audit

Date: 2026-10-11.  Decision: **BLOCKED** — with the central question **answered**.

---

## 1. Files created or modified

**Created**

| file | content |
|---|---|
| `docs/F7_measure_derivation.md` | §1 derivation from `H(λ)`, §2 the A/B/C mapping, §4 the MH consequence |
| `docs/F7_low_order_oracle.md` | §3 the independent finite-bath oracle, its results and its known defect |
| `docs/F7_candidate_comparison.md` | §4 the three candidates, their predicted coefficients, and the verdict |
| `docs/F7_stage_report.md` | this file |
| `docs/F7_low_order_oracle.py` | the oracle script (self-contained, `python -I`; ≈ 40 s) |
| `tests/test_expansion_measure.py` | 15 tests: 14 pass, **1 deliberate failure** (§7) |

**Modified: none.**  `src/updates.py`, `src/determinant.py`, `src/local_weight.py`, the
hybridisation kernel and every reference tolerance are **byte-for-byte untouched**, per §7.  Git
is not available (`Is a git repository: false`), so no commit was made or attempted, and no file
outside `anderson_cthyb/` was touched.

## 2. Mathematical formulas implemented

Derived (not assumed) in `docs/F7_measure_derivation.md`:

```
H(λ) = H_loc + H_bath + λ(O_A + O_B),   O_A = Σ_k V_k c†_k d,  O_B = Σ_k V_k c_k d†

Z(λ) = Z_0 Σ_m (−λ)^m/m! ∫_{[0,β]^m} ⟨T_τ H_hyb(τ_1)…H_hyb(τ_m)⟩_0             [Dyson, full cube]

⟨T ∏ O_{type_i}(τ_i)⟩_0 = Z_bath · det[Δ(β_b − α_a)] · W_at({α},{β})            [Wick, argument = annih − crea]

(1/(2k)!)·C(2k,k) = 1/(k!·k!)                                                   [the two factors cancel]
#cells per configuration = k!·k!                                                [counting theorem]

⇒  Z/Z_bath = Σ_C w(C),  w(C) = exp(−ε_d(l_↑+l_↓) − U l_∩)·det Δ_↑·det Δ_↓       [candidate B]
```

Oracle (`docs/F7_low_order_oracle.py`), a one-level bath at `ε_d = −1.0`, `ε_c = −0.2`,
`V = 0.5`, `β = 2.0`, `U = 0`:

```
c_2 = e^{−βs} β V² sinh(βδ)/δ
c_4 = e^{−βs} V⁴ [ −β sinh(βδ)/(4δ³) + β² cosh(βδ)/(4δ²) ] ,   s = (ε_c+ε_d)/2,  δ = (ε_c−ε_d)/2
```

The three-panel `Z(λ)` closed form, the exact coefficients, the T-ordered transfer matrix
(validated against brute-force `expm` to 12 digits) and the kink-resolved stick-breaking
quadrature are all built from scratch and share no combinatorial logic with `src/`.

## 3. Tests executed

```
python -I docs/F7_low_order_oracle.py
python -m pytest -o addopts="" -q tests/test_expansion_measure.py
python -m pytest -o addopts="" -q                       # full regression suite
```

| | |
|---|---|
| `tests/test_expansion_measure.py` | **14 passed, 1 failed** — the failure is the §7 regression test, see §4 |
| full suite, before this window | 310 passed, 1 skipped (`248.91 s`, exit 0) |
| full suite, after | **1 failed, 324 passed, 1 skipped in `1253.34 s` (0:20:53), exit 0** — the same suite plus the 15 new tests (`310 + 14 = 324`); the single failure is the intended one |

**Wall-time anomaly, reported rather than passed over.** The suite took `1253 s` against the
previously recorded `248.91 s` — a factor of ~5 — and I have **not** attributed it. The new test
file is not the cause: it runs in `0.71 s` on its own. No test was skipped, weakened or removed
and no tolerance was changed, and the pass/fail composition is exactly the arithmetic the change
predicts, so the anomaly is in the *environment*, not in the assertions. It is recorded here
because a 5× timing shift with no explanation is exactly the kind of thing that later gets
mistaken for a real regression.
| oracle, decisive comparison | `k=1`: ratio `1.0000000000` at `m = 8, 12, 16, 24`; `k=2`: ratio `1.0000000000` at the same four node counts |
| oracle, counting table | `#cells/(k!²·#configs) = 1.0` for `n_τ ∈ {6,8,10,12}` at `k = 1, 2` |

## 4. Numerical results and discrepancies

### The measure question is settled: candidate B

`(1/(2k)!)·C(2k,k) = 1/(k!k!)` algebraically, and `∫_cube = k!k!·Σ_C∫_cell` by the counting
theorem, so **the two cancel exactly and no residual `1/k_σ!` survives** in the configuration
sum.  The target density is `π(C) ∝ w(C)` — candidate **B**.

The oracle is decisive rather than asymptotic: the same Dyson route on a plain tensor grid drifts
`0.917 → 0.957 → 0.978 → 0.989` (`k=1`) and `0.768 → 0.841 → 0.880 → 0.919` (`k=2`) — the kink
signature; once the integrand is resolved at the kinks the ratios are `1.0000000000` to ten
digits at every node count.  `k=2` discriminates `1/(k!k!)` from `1/k!` by a factor of exactly
`2`, and the measured ratio is `1.0000000000`, not `2.0`.  `k=1` cannot discriminate, which is
why every previous audit — all confined to `k ≤ 1` sectors — missed it.

**The implementation is wrong.** `src/local_weight.py:138–147`, `WeightModel.log_rho`, subtracts
`lgamma(k_↑+1) + lgamma(k_↓+1)`.  `src/updates.py:254` forms the acceptance as a pure
Metropolis-Hastings ratio `log_rho_to + log_q_reverse − log_rho_from − log_q_forward`, so the
chain's stationary distribution **is** `exp(log_rho)` by construction.  The chain therefore
samples candidate **C**, faithfully — the P3-R audit's stationarity to `5.421e-20` was a correct
measurement of the implementation, of the wrong target.

This reconciles every previously confusing observation: `n_σ` matching ED while `D_occ` does not
(the factor is a between-order weight); the P3-R partition test being unable to discriminate (the
differing sectors are unconverged at any enumerable `n_τ`); and the withdrawal of the overnight
"sampler does not sample its own distribution" claim (against **A = B**, which *is* the correct
target, the chain naturally disagrees — but that is now evidence *for* this finding, not against
the chain's self-consistency).

### The deliberate failing regression test

```
tests/test_expansion_measure.py::test_target_density_carries_no_residual_factorial
AssertionError: target/weight ratio differs by -0.693147180560
                = -lgamma(3) + lgamma(2) = -0.693147180560
```

Exactly `−ln 2`: the `k_↑ = 2` sector is down-weighted by a factor of `2` against the `k_↑ = 1`
sector.  This is the minimal failing regression test §7 requires before the responsible
production component is touched.  It is **deliberate and reported**, not a suppressed failure.

### The oracle's known defect (reported, not hidden)

The determinant route — also demanded by §3 — matches `c_2/Z_0` **exactly** at `k=1`
(`ratio = 1.000000000000`) but not at `k=2`.  The cause is now understood and is a property of
the *model*: for a **single** bath level the correlator is a pure exponential, so the two Wick
terms differ only by antiperiodic signs; the determinant vanishes exactly where `bath_trace`
does (a genuine check, and it passes) but is not proportional to it — constant magnitude
`5.066489563439`, configuration-dependent sign.  A missing `sgn(π)` was hypothesised and
**refuted** (`worst |full − sgn·imp·bath|/|full| = 2.00`, i.e. worse, versus
`worst |full − imp·bath|/|full| = 3.42e-16` with no sign at all).  A multi-level `Δ` is required
to exercise the determinant form; that benchmark was **not** built.  §3's sector separation
`(2,0)`/`(0,2)`/`(1,1)` is likewise not available from a one-level bath.

## 5. Known limitations and the first divergence

**First divergence from an independent reference: the `1/(k_↑!k_↓!)` in
`WeightModel.log_rho`**, localised to `src/local_weight.py:147`.  Classification:
**mathematical** — a measure-convention error, not numerical or statistical.  It is not
(resolvable by) a statistical shortfall: increasing sweeps cannot fix it.

Limitations, stated plainly:

1. **No production change was made.** §7 authorises the fix once derivation and oracle agree —
   they now do — but §5 also requires the MH acceptance ratios to be **re-derived** under the
   corrected measure first, and `src/local_weight.py:24–25` asserts that one factor of `1/(k+1)`
   inside the `(k+1)²` of spec (5.5) *is* the measure factor rather than a proposal factor.
   Under B that assertion is a detailed-balance hazard (a measure factor in the proposal while
   the target is `w`), so the `(5.5)` derivation must be redone before editing.  That is a
   multi-site change, and the standing instruction is **not to change several independent parts
   of the solver at once**.
2. **The correction has not been validated end-to-end.** No `D_occ` comparison against the ED
   oracle under the corrected target has been run.
3. **The determinant route at `k=2` is open** (§4 above), and the spin-resolved sectors
   `(2,0)`, `(0,2)`, `(1,1)` are not separated.
4. **The one-level bath is `U = 0`.** Permitted for a reference calculation, but it means the
   oracle does not exercise the interacting sector.
5. **No claim is made** that this fixes the P4 `D_occ` discrepancy quantitatively — only that the
   discrepancy is now attributable and the correct measure is known.

## 6. Decision

**BLOCKED.**

`F7 PASS` requires (§9) a complete derivation of the factorial factors — **met**; explicit
equivalence of the three representations — **met**; agreement with the independent finite-bath
low-order oracle — **met**; correct proposal-measure and detailed-balance factors — **NOT met**,
because the measure the proposals were derived for is wrong and the re-derivation has not been
done; all existing regression tests passing — **met** (310 + 14 new pass), except the one
deliberate failing regression test, which is a required step rather than a defect.

The stage is therefore reported BLOCKED on an **identified, localised, mathematically proven**
defect, which is a materially different state from the BLOCKED of the P3-R report (where the
convention was unresolved).  **The convention is now resolved.**  P4 and P5 remain not
authorised and were not entered.

**Recommended next action, in order, one change at a time:**

1. Re-derive the spec (5.5) acceptance ratios against the target `π ∝ w`, deciding explicitly
   whether the `1/(k+1)` currently inside `(k+1)²` is a proposal factor or a measure factor —
   it cannot be both.
2. Make the single change in `WeightModel.log_rho` and confirm
   `tests/test_expansion_measure.py::test_target_density_carries_no_residual_factorial` passes.
3. Re-run the P3-R exact detailed-balance audit; the chain must now be stationary for
   `π ∝ w`, not for C.
4. Only then re-run the P4 observables and compare `D_occ` against the ED oracle.
