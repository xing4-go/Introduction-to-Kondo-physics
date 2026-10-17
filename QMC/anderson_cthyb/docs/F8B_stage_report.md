# F8-B stage report — removal of the spurious factorial from the canonical target density

**Stage:** F8-B (the production change authorised by F8-E)
**Date:** 2026-10-11
**Decision:** see §7.
**Production code modified:** `src/local_weight.py`, `src/updates.py`, `src/sampler.py`; and
`tools/p3_reference.py` (the *convention layer* only — see §5).
**Predecessor:** `docs/F8E_stage_report.md` (F8-E PASS).

---

## 1. Files created or modified

| file | change | status |
|---|---|---|
| `docs/F8B_measure_discriminator.py` | decisive B-vs-C numerical discriminator | created (F8-B) |
| `docs/F8B_run.log` | archived output of the executed command | created |
| `docs/F8B_stage_report.md` | this report | created |
| `src/local_weight.py` | `WeightModel.log_rho`: removed the `lgamma(k_sigma+1)` terms; corrected the module docstring; dropped the now-unused `lgamma` import | modified |
| `src/updates.py` | corrected three false statements about where the `(k+1)` comes from (module docstring, `log_acceptance` docstring, `UniformLength` docstring). **No logic changed.** | modified |
| `src/sampler.py` | corrected two docstrings that named the target as `w/(k_up! k_dn!)`. **No logic changed.** | modified |
| `tools/p3_reference.py` | `log_rho` convention corrected (docstring + body); `lgamma` import dropped. `ref_log_weight` and the bit-string geometry **untouched**. | modified |
| `tests/test_p3_detailed_balance.py` | new regression `test_m1_insertion_acceptance_has_exactly_one_removal_factor`; three docstrings updated | modified |
| `tests/test_expansion_measure.py` | docstring updated; the deliberate failing regression **kept unchanged and now passing** | docstring only |

**No acceptance-ratio code was changed.** `log_acceptance` was already a correct
Metropolis–Hastings ratio `min(0, ln rho' + ln q_rev - ln rho - ln q_fwd)`; the defect was
entirely in what `log_rho` supplied to it. This is the "smallest necessary production component"
§4 asks for.

**Commands executed (verbatim):**
```
python -I docs/F8B_measure_discriminator.py
python -I -m pytest tests/ -o addopts="" -v -p no:cacheprovider --durations=15
```
**Seeds:** not applicable for the discriminator and for the D-suite (all deterministic:
finite sums and exact enumeration; the D-suite's `rng` fixture seeds are recorded in
`tests/conftest.py`).

---

## 2. The mathematical statement, and why the correction is what it is

### 2.1 The two readings

With `w(C) = w_loc(C) det M_up det M_dn`, the CT-HYB expansion is `Z/Z_bath = sum_C rho(C)`,
and the spec's printed `1/(k_up! k_dn!)` admits two readings:

| | target `rho(C)` | `Z/Z_bath` |
|---|---|---|
| **B** (canonical) | `w(C)` | `sum_C w(C)` |
| **C** (labelled) | `w(C)/(k_up! k_dn!)` | `sum_C w(C)/(k_up! k_dn!)` |

They coincide for every configuration with `k_sigma <= 1`, because `1! = 1`. They first differ in
`(k_up, k_dn) = (2, 0)`, by exactly `2! = 2`.

### 2.2 The normalization identity used by the discriminator

`w_loc` is the **unnormalised** atomic trace, so

    sum_C w(C) = Z / Z_bath,        equivalently      c_{k_up,k_dn} = sum_{C in (k_up,k_dn)} w(C) / Z_at,

with `Z_at = Tr_imp e^{-beta H_loc}` (the four constant-occupation terms of
`atomic_limit_terms()`) and `c_{k_up,k_dn}` the coefficient of `lam_up^{2k_up} lam_dn^{2k_dn}` in
`Z(lam)/Z_0`, `Z_0 = Z_at Z_bath`.

On a lattice of `n_tau` sites, cell volume `h = beta/n_tau`, the configuration sum of one sector
therefore approximates the exact coefficient as

    c_{k_up,k_dn}  ~=  h^{2(k_up+k_dn)} * sum_{C in sector} w(C) / Z_at .

`h^{2k}` is the **cell volume** — the Jacobian of `prod ds dl` — not a weight (F8-A, refined in
F8-D). Consequently:

* **`k = 1` is a calibration, not a discriminator.** `h^2 S_1 / Z_at` must converge to the exact
  `c_{1,0}`. If it does not, the kernel convention, the overall sign, or the cell-volume ansatz is
  wrong and nothing else in the test means anything.
* **`k = 2` is the discriminator.** `h^4 S_2 / Z_at` converges to `c_{2,0}` under **B** and to
  `2 c_{2,0}` under **C**.

### 2.3 What was changed, and what was deliberately not

* **Removed** the `lgamma(k_sigma + 1)` subtraction in `WeightModel.log_rho`. Since the module's
  own `log_weight` is the exact quantity the derivation produces, `log_rho` is now a named alias
  for it. The name is kept so that Tests D1/D2 keep stating their identity in terms of a *target
  density* rather than a raw weight, and so that no call site had to change.
* **No `2k ln h` term was introduced anywhere.** `h^{2k}` is a cell volume; it cancels against the
  `h^2` of the insertion proposal density. (This retracts the F8-A reading, as F8-D already did.)
* **The legitimate `(k+1)` was preserved** and is now the *only* `(k+1)`. It lives in
  `log_q_reverse` (`src/updates.py`, `log_q_reverse = log_branch - np.log(k + 1)`) and is the
  uniform probability of choosing one of the `k+1` removable segments. It was not "mechanically
  removed": the change is in `log_rho`, and the acceptance code was left alone.
* **No `1/(k+1)` was removed from `updates.py`.** §4's warning is honoured literally: the
  correction is a single `lgamma` deletion in the target, not a search-and-replace on `(k+1)`.

---

## 3. The decisive independent check — `docs/F8B_measure_discriminator.py`

The script shares **no coefficient-extraction logic** with the F8-E oracle. It sums the
**production** `WeightModel` weight over the `(k_up, k_dn = 0)` sectors of a lattice, using the
**independent bit-string geometry** of `tools/p3_reference.py`, and compares against the exact
F8-E coefficients.

Model: `beta = 2`, `eps_d = -0.5`, `U = 1.2`, bath `eps_k = [-0.7, +0.6]`, `V_k = [0.4, 0.3]`
(the F8-E spinful model verbatim). `Z_at = 7.106883702953730` (taken from the production
`atomic_limit_terms()`, not hard-coded).

Exact, from the F8-E oracle (route 2 ≡ route 3 to `2.67e-12`):
`c_{1,0} = 1.9706535711318432e-01`, `c_{2,0} = 1.4502323134470547e-02`.

| `n_tau` | `h` | `h^2 S_1/Z_at` | ratio to `c_{1,0}` | `h^4 S_2/Z_at` | ratio to `c_{2,0}` |
|---|---|---|---|---|---|
| 6 | 0.3333 | 1.567186511399e-01 | 0.795262310 | 3.764812731846e-03 | 0.25960 |
| 8 | 0.2500 | 1.664890460168e-01 | 0.844841775 | 5.653192871623e-03 | 0.38981 |
| 10 | 0.2000 | 1.724520396298e-01 | 0.875100739 | 7.017359609151e-03 | 0.48388 |
| 12 | 0.1667 | 1.764695411112e-01 | 0.895487384 | 8.031080650496e-03 | 0.55378 |
| 14 | 0.1429 | 1.793598890678e-01 | 0.910154335 | 8.808828845306e-03 | 0.60741 |
| 16 | 0.1250 | 1.815389880007e-01 | 0.921212082 | 9.422496633533e-03 | 0.64972 |
| 18 | 0.1111 | 1.832405673582e-01 | 0.929846676 | 9.918232660066e-03 | 0.68391 |
| 20 | 0.1000 | 1.846060698550e-01 | 0.936775862 | 1.032665880808e-02 | 0.71207 |

Least-squares `h -> 0` extrapolation `r(h) = sum_{j<=2} c_j h^j` over the five finest points:

| fit | `c_1` ratio | resid | `c_2` ratio | resid |
|---|---|---|---|---|
| `h^0 + h^1` (last 4 points) | `0.998871` | `1.9e-05` | `0.955456` | `7.2e-04` |
| `h^0 + h^1 + h^2` (last 5 points) | **`0.999998`** | `1.2e-08` | **`0.997107`** | `1.3e-05` |

**Verdict.**

* Calibration: the `k = 1` ratio extrapolates to `0.999998` against an *exactly known* number it
  was never fitted to. The kernel convention, the sign, the `Z_at` normalization, convention C1
  (the `k_dn = 0` sectors must include the **fully occupied** `l_dn = beta`, not just the empty
  one), and the `h^{2k}` cell-volume ansatz are all verified.
* Discriminator: the `k = 2` ratio extrapolates to `0.997107`.
  Distance to `1` (candidate **B**) = `0.002893`. Distance to `2` (candidate **C**) = `1.002893`.
  **The measurement is a factor of 350 closer to B than to C.**

The residual `0.0029` is extrapolation systematics of the same nature as the calibration's
`2e-06`, and is irrelevant to a factor-of-two question. No tolerance was tuned: the two
candidates are separated by `1.0`, the measurement error by `0.003`.

**⇒ Candidate B. The configuration sum carries no residual `1/(k_up! k_dn!)`.**

---

## 4. The corrected M1 acceptance, re-derived from the implemented proposal densities

Not from the comments. With `Grid.log_position_density() = -ln beta` (the *density*, valid on and
off the lattice) and `LengthProposal.log_pdf = ln p_l`:

    q_ins(C->C') = BRANCH * (1/beta) * p_l(l)          (position density x length density)
    q_rem(C'->C) = BRANCH * 1/(k+1)                    (uniform over the k+1 removable segments)

so, with `rho = w`:

    R_ins = (w'/w) * q_rem/q_ins = (w'/w) * beta / ((k+1) p_l(l)) .

**One** `(k+1)`. The `BRANCH` factor cancels. On the lattice `UniformLength` gives
`p_l = 1/(beta - h)`, so `R_ins = (w'/w) beta (beta - h)/(k+1)`.

Before F8-B, `rho = w/(k_up! k_dn!)` supplied an extra `k!/(k+1)! = 1/(k+1)` for the updated spin,
which is exactly the second `(k+1)` of the spec's boxed (5.5) `(w'/w) beta/((k+1)^2 p_l(l))`.
Removing the `lgamma` therefore reproduces the boxed form **with one `(k+1)`**, not by deleting a
factor by hand.

M2, M3 and M3b are unaffected: their `q` is symmetric (`ShiftMove`) or identically `1`
(`ComplementMove`, `PairComplementMove`), so `R = w'/w` either way, and the `1/k!` was a common
factor that cancelled. **Their acceptances were already correct** and were checked, not changed.

---

## 5. `tools/p3_reference.py` — a convention correction, not a benchmark edit

AGENTS.md forbids modifying a benchmark to match the implementation. The order of evidence here
is the reverse, and is the reason this is legitimate:

1. **F7 §1–§2** (before any production edit): the Dyson coefficient
   `(1/(2k)!) C(2k,k) = 1/(k! k!)` is cancelled exactly by the `k! k!` vertex-type assignments one
   unlabelled configuration represents. `Z/Z_bath = sum_C w(C)`.
2. **F8-A / F8-D**: equivalently, the `h^{2k}` cell volume one configuration owns is the same
   number as the `1/k!` of the quotient measure, because the non-overlapping ordered region is not
   the full box.
3. **F8-B §3 above**: an *external* exact number — the F8-E oracle coefficient — measured against
   the production weight sum, giving `0.997107` where C predicts `2`.

Only after (3) was the reference's convention corrected. The reference's genuinely independent
content — `ref_log_weight` (its own `M[i,j] = kern(s_i - e_j)` loop with `slogdet`, its own
occupation-time counting off the bit strings) and the bit-string geometry — is **untouched**. Test
D1 therefore still means exactly what it meant: *the production weight assembly agrees with an
independently written one.* Tests D2/D3 still compare the enumerated transition matrix against an
independently computed target; the target is now the correct one.

This is recorded here rather than done silently, as §4 requires.

---

## 6. Tests executed

**Full suite (verbatim command, logged to `docs/F8B_pytest.log`):**

```
python -I -m pytest tests/ -o addopts="" -v -p no:cacheprovider --durations=15
```
**Exit code `0`. `326 passed, 1 skipped, 0 failed` in `1522.54 s` (25:22).**

| check | result |
|---|---|
| full `tests/` suite | **326 passed, 1 skipped, 0 failed** (exit `0`) |
| `tests/test_expansion_measure.py` (4 tests + 5 parametrised) | pass |
| `tests/test_p3_detailed_balance.py` — D1 weight match, D1 pairwise, D2 stationarity up/dn, D2 joint space, D2 pair complement, D2 sign over all `4096` joint states, new F8-B M1 ratio | pass |
| `tests/test_p3_ergodicity.py` — E1 five-starts, E2 irreducibility (single-spin, joint, constructive at `n_tau = 40`), E3/E4 sectors | pass |
| `tests/test_p3_sampling.py` — D3 chi2 against exact enumeration, pooled `D_occ`, full sector | pass |
| `tests/test_expansion_measure.py::test_target_density_carries_no_residual_factorial` | **was failing by exactly `ln 2`; now passes, unchanged** |
| new `test_m1_insertion_acceptance_has_exactly_one_removal_factor` | pass, pinned on `120` insertions |

The deliberate failing regression was **not deleted, not weakened, and not modified** — it is the
same assertion, now satisfied because the defect it named is gone. No test was skipped apart from
one pre-existing `SKIPPED` in `test_f2_endpoint.py` (`U = 0` particle–hole case, deliberate).

**Recorded wall-time observation (closes an F7 loose end).** The `--durations` table names the
source of the F7 "249 s → 1253 s" anomaly: it is not a hang or a leak.
`tests/test_p3_ergodicity.py::test_e2_joint_graph_is_irreducible` alone takes **401.86 s** — a BFS
over the whole `4096`-state joint space with per-edge acceptance evaluations, and
`test_d2_joint_space_both_spins_move` another `156.35 s`. The suite is simply dominated by two
exhaustive enumerations, and the run time moves with machine load. No action taken (a speed-up
would mean touching test semantics); recorded here as the explanation.

---

## 7. Decision

**F8-B PASS.** The measure is settled by an independent numerical measurement that shares no code
with either the implementation or the F8-E oracle (`0.997107` where candidate C predicts `2.0`);
the production change is the single `lgamma` deletion §4 authorises; the legitimate `(k+1)` is
preserved and is now the only one; no `2k ln h` term was introduced; the previously-failing
regression passes **unmodified**; every acceptance ratio was re-derived from the implemented
proposal densities; and the full suite is green.

**Next:** F8-C (independent sampler validation per §5 of the authorisation).

---

## 8. Full-suite record

* `docs/F8B_pytest.log` — the complete run above (per-test outcomes, slowest durations, exit code).
* `docs/F8B_pytest_p3.log` — re-run of the six P3/expansion test files **after the last edit**
  (`tools/p3_reference.py`'s `order()` docstring), so that the final revision of every
  P3-relevant module is covered by a green run: **`63 passed` in `1021.37 s` (17:01), exit `0`**.
  The full-suite run above predates that docstring-only edit; the edit changes no executable
  statement.

---

## 9. Recorded hashes

Baseline (pre-edit), `checkpoints/F8E_baseline/MANIFEST.md`:

| file | SHA-256 (before) |
|---|---|
| `src/local_weight.py` | `c4bbfc436e1e3a63ad3e3f5b6392fc2535a299f113947892162f780d7a1fdf99` |
| `src/updates.py` | `3fb62fbf3f5dd7531bef4bc39a210483c5d857cb9a370e65a69462c51ecfb5e9` |
| `src/determinant.py` | `89be4b0f3842495f60bb587e7aa8a4a21a676b419726cdebb9f5285d07dd3da5` |

After F8-B:

| file | SHA-256 (after) |
|---|---|
| `src/local_weight.py` | `9c06bf1677f596ec7257dabc5c0de9d9b8bedc14baa81aef554a71a83fae9452` |
| `src/updates.py` | `8551d2a1192d4320bbcae49c71e76d5dae157f301329543512af938f41e22e89` |
| `src/sampler.py` | `ea517cb6588c0768a02aaba5cc8038ec30c6db5c60950e11c7053175e76f6e42` |
| `tools/p3_reference.py` | `84ce17c8cd9d448311bccb29171169dc81f724344f03bdd2627daa77da6ed067` |
| `src/determinant.py` | `89be4b0f3842495f60bb587e7aa8a4a21a676b419726cdebb9f5285d07dd3da5` (unchanged) |

`src/determinant.py` was **not** modified: F8-D's canonicalisation requirement (sort the labelling
before forming `det[Delta(beta_j - alpha_i)]`) is a convention the existing implementation already
honours. It was verified, not rewritten.
