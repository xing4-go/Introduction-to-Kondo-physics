# P3 revalidation (F8-C → P3R2) — **PASS**

Authorisation: §6 of the FULL AUTONOMOUS RESEARCH AUTHORIZATION — *"re-run all original P3
acceptance criteria; audit M1, M2, M3, M3b.  Only restore P3 PASS if all required checks
succeed."*  This is the fourth stage of the authorized sequence
(`F8-E → F8-B → F8-C → P3 revalidation → P4 → P5`).

Date: 2026-10-11.  Predecessor: `docs/F8C_stage_report.md` (F8-C, PASS).  Production code was
**not modified** in this stage.

---

## 1. Why a revalidation was needed, and what it re-runs

P3 (`docs/P3_stage_report.md`) was accepted with **PASS**.  A later stage, P3-R
(`docs/P3R_stage_report.md`), then returned **BLOCKED** on a single unresolved question:

> 3. A genuine and unresolved question remains: **is the `1/k_σ!` in spec (5.1) physically
>    correct, or is it the same off-by-one-power of `k!` that F7 found in (3.1)?**  If it is, the
>    sampler is biased by `1/(k_up! k_dn!)` per configuration and every P4 observable inherits it.

F8-B answered exactly that question (candidate **B**; the `1/k_σ!` is spurious) and F8-C
independently confirmed it.  So the P3 acceptance criteria must be re-run against the corrected
target, and the M-move acceptance ratios re-derived from the *actual implemented* proposal
densities rather than from the superseded narrative — which is what this report does.

---

## 2. Files created or modified

| file | status | purpose |
|---|---|---|
| `docs/P3R2_stage_report.md` | created | this report |
| `docs/P3R2_pytest.log` | created | full-suite re-run output |
| `docs/P3_stage_report.md` | appended (§7 correction note + a bracketed pointer at §6 O1) | superseded `(k_σ+1)²` narrative; original text preserved |
| `docs/P3R_stage_report.md` | appended (resolution note) | records that its BLOCKED item 3 is resolved |
| `docs/AUTONOMOUS_PROGRESS.md` | updated | stage log |
| `src/**`, `tests/**`, `tools/**` | **unmodified** | — |

---

## 3. Acceptance-ratio audit — M1, M2, M3, M3b

Re-derived from the *implemented* proposal densities in `src/updates.py`, not from the spec's
printed formula.  The single acceptance function is
`log_acceptance = min(0, ln ρ' + ln q_rev − ln ρ − ln q_fwd)` (`src/updates.py:263–273`), which is
the Metropolis–Hastings ratio; every move below is correct **after** F8-B's removal of the spurious
`lgamma(k+1)` from `log_rho`, and none of them required a code change (F8-B's report: *"No
acceptance-ratio code was changed"*).

### M1 — `InsertRemoveMove` (insert/remove one segment)

Two branches, each with a complementary partner:

| direction | `log_q_forward` | `log_q_reverse` | lines |
|---|---|---|---|
| insert | `log_branch + log_position_density() + log_pdf(l)` | `log_branch − ln(k+1)` | `:349`/`:351`, `:389`/`:390` |
| remove | `log_branch − ln(k)` | `log_branch + log_position_density() + log_pdf(l)` | `:365`/`:366`, `:400`/`:401` |

Exactly **one** `(k+1)` exists, and it sits on the insertion branch's reverse — i.e. it is the
uniform choice of *which of the `k+1` segments to remove*, which is a genuine proposal factor and
is preserved, as §4 of the authorisation requires.  The second `(k+1)` of the spec's boxed (5.5)
came from the spurious `1/k!` measure factor and does not exist.  With the recorded densities,

    R_ins = (w'/w) · β / ((k+1) p_l(l))          (density convention)

and on the project's lattice (`p_l = 1/(β−h)`, `log_position_density = −ln β`) this evaluates to
`(w'/w)·β(β−h)/(k+1)`, which is the form `tests/test_p3_detailed_balance.py`'s D2 asserts.  The
two-direction reciprocity is exact by construction: the insertion's `q_fwd` and the removal's
`q_rev` are the *same* two expressions.

### M2 — `ShiftMove` (M2)

`log_q_forward == log_q_reverse` (the segment choice `1/k`, the kink choice `1/2` and the shift set
are each symmetric between directions), so the acceptance collapses to `min(1, w'/w)`.  The shift
set is drawn from `Grid.shift_values`/`log_shift_density = −ln(2m+1)` (`src/updates.py:125–139`) —
already written as a lattice *probability*, hence exactly symmetric.  An invalid draw (an interval
that would cross a kink) returns `Step(..., 0.0, 0.0, valid=False)`, for which `log_acceptance`
returns `0.0`, i.e. `A = 1` on a step whose target configuration *is* the current one — a
self-loop, as the invalid-draw convention requires.  `δ = 0` is likewise a self-loop.

### M3 — `ComplementMove`, and M3b — `PairComplementMove`

Both are deterministic, fixed-point-free involutions: applying the complement twice returns the
original configuration, and a configuration is never its own complement.  Being deterministic,
their proposal "densities" are 1 in both directions (`Step(..., 0.0, 0.0)`), so the acceptance is
`min(1, w'/w)` and no proposal factor enters.  The `1/3` selection among the three moves is
symmetric between a move and its reverse and therefore cancels in the ratio.

M3b exists because M3 is *not sufficient* at the particle–hole symmetric point: from
`(n_↑, n_↓) = (1, 0)` both single-spin complements are blocked with `ln R = −40.000` exactly
(`A = 4.2e−18`), while the both-spin complement has `ln R = 0.000` and maps `(1,0) → (0,1)`
(P3's finding **F10**).  Confirmed still present and still correct.

**Audit outcome: all four moves correct post-F8-B; no code change required.**

---

## 4. Full test suite re-run

```
python -I -m pytest tests/ -o addopts="" -q -p no:cacheprovider
```
→ `docs/P3R2_pytest.log`

**Exit code `0`.  `326 passed, 1 skipped, 0 failed` in `1309.65 s` (21:49).**

This reproduces F8-B's post-edit run (`326 passed, 1 skipped`, `1522.54 s`) exactly in count and
outcome.  The suite includes every P3 criterion test: D1, D2, D3, E1–E4, and the expansion
measure/determinant tests.

**The skip is identified, not left open** (§6: no unexplained discrepancy):

```
python -I -m pytest tests/test_f2_endpoint.py -o addopts="" -q -p no:cacheprovider -rs
→ 15 passed, 1 skipped in 0.16s
  SKIPPED [1] tests/test_f2_endpoint.py:244: this case is not particle-hole symmetric
```

That is the same conditional P3's report documents (a case that is not particle–hole symmetric),
**not a disabled test** — and it is the only skip in the suite.

---

## 5. The eight original P3 acceptance criteria, re-assessed

| # | Criterion | Re-run outcome |
|---|---|---|
| 1 | prior tests still pass | **326 passed, 1 skipped, 0 failed** (exit 0).  The one skip is the documented `test_f2_endpoint.py:244` conditional |
| 2 | new mandatory tests pass | D1 (weight match, pairwise reciprocity), D2 (stationarity up/dn + joint space + pair complement + sign over all `4096` joint states), D3 (χ²/dof against exact enumeration with the dof floor), E1 (five starts), E2 (irreducibility, single-spin/joint/constructive), E3/E4 (sectors) — all pass |
| 3 | no unexplained numerical discrepancy | none open.  P3's two prior items stay resolved (paired-estimator bias `t = −0.86`, classified statistical; the `τ_int` docstring error corrected).  No new discrepancy arose |
| 4 | physical limits vs independent references | `tools/p3_reference.py` still imports nothing from `src/`, and its `ref_log_weight` and bit-string geometry were **untouched** by F8-B (only its `log_rho` alias changed).  D2's enumeration and E3/E4's comparisons are unchanged and pass |
| 5 | statistical uncertainties reported | unchanged (block/`τ_int`-based; `measure_every = 400` ≈ 400× the measured correlation length) |
| 6 | tolerances not improperly relaxed | **audited explicitly — see §6.**  No gate was loosened; the only P3-era change of a gate was fixed by *adding samples*, and it predates F8-B |
| 7 | deviations from the spec documented | the `(k_σ+1)²` narrative in §6 O1 is now corrected by an appended note (F8-B: one `(k+1)`, not two) |
| 8 | complete stage report written | `docs/P3_stage_report.md`, with this revalidation report alongside it |

---

## 6. Test-integrity audit — were any tests weakened to reach PASS?

AGENTS.md forbids modifying a benchmark to match the implementation, and §9 forbids modifying
benchmarks to make tests pass.  Three test files carry mtimes later than P3's acceptance, so each is
accounted for individually:

| file | F8-B's report says | verified now | verdict |
|---|---|---|---|
| `tests/test_p3_detailed_balance.py` | *new* regression `test_m1_insertion_acceptance_has_exactly_one_removal_factor`; three docstrings updated | the new test asserts the **one-`(k+1)`** acceptance, i.e. it adds strictness | **strengthened** |
| `tests/test_expansion_measure.py` | docstring updated; "the deliberate failing regression **kept unchanged and now passing**" | `test_target_density_carries_no_residual_factorial` asserts `log_rho == log_weight` to `abs=1e-12` and was written as an *expected failure* that failed by exactly `ln 2` before the fix (its docstring still says "Expected failure (F7 §9, reported BLOCKED)") | **unchanged, and now passing — the decisive anti-weakening evidence** |
| `tests/test_p3_sampling.py` | **not listed** in F8-B's file table | mtime `12:21`, one minute *after* F8-B's report and its P3-focused re-run log (`12:20`).  The file does carry an F8-B citation at line 200, inside `test_d3_sampler_histograms_match_exact_enumeration`.  That edit is a **docstring parenthetical only**; the assertion gate `chi2/dof ∈ [0.5, 1.5]` is unchanged | **documentation discrepancy in F8-B's file table — recorded, not hidden** |

**The F8-B report under-reports one modified file.**  `tests/test_p3_sampling.py` was edited during
F8-B (docstring only) and is absent from that report's "Files created or modified" table.  The edit
is a citation of F8-B's conclusion in a docstring; it changes no assertion and no tolerance.  This
is recorded here rather than silently corrected in the earlier report (§12 preserves previous stage
reports).

**No pre-F8-B copy of the test files exists** (`checkpoints/` holds only `src/` and `tools/` files),
so a byte-level diff against P3's versions is **not possible from this repository**.  The evidence
above is therefore structural — a new test was added, a failing physics regression was kept
unchanged, and one docstring changed — rather than a hash comparison.  This limitation is stated
rather than papered over.

**The strongest single piece of evidence** is the kept-unchanged regression: a test that encoded the
correct physics, failed by exactly `ln 2` (the `1/2` down-weighting of the `k_↑ = 2` sector under
candidate C) before F8-B, and passes now.  A weakened benchmark cannot produce that.

---

## 7. Production delta since the P3-R frozen manifest

`docs/P3R_frozen_hashes.txt` (29 entries, frozen at P3-R) compared against the current tree:
**exactly three production files changed**, all in F8-B, none in F8-C or here.

| file | P3-R frozen | now | change |
|---|---|---|---|
| `src/local_weight.py` | `c4bbfc43…` | `9c06bf16…` | **functional**: `log_rho`'s `lgamma(k+1)` terms removed |
| `src/updates.py` | `3fb62fbf…` | `8551d2a1…` | docstrings only (three false statements about the `(k+1)`); no logic |
| `src/sampler.py` | `ace31109…` | `ea517cb6…` | docstrings only (two named the target as `w/(k_↑! k_↓!)`); no logic |
| all 26 others | — | unchanged | — |

So the **only functional production change** between P3-R and now is the removal of a spurious
factor, and it was validated three independent ways: F8-B's direct sum against the F8-E oracle, and
F8-C's exhaustive-enumeration and extrapolated legs.  `src/` is provably byte-identical to the
F8-B post-edit baseline (`9c06bf16`, `8551d2a1`, `ea517cb6`, `84ce17c8` for `tools/p3_reference.py`),
so nothing moved during F8-C or this stage.

---

## 8. Decision

**P3 PASS is restored.**  Every required check succeeds:

* all original P3 acceptance criteria re-run and passing (§5);
* M1, M2, M3, M3b audited against the implemented densities and all correct post-F8-B (§3);
* no unexplained numerical discrepancy, no tolerance relaxed, no negative weight (the full suite
  exercises the sign checks; F8-C measured `⟨sign⟩ = 1.00000` at every lattice);
* the spec-deviation narrative in P3 §6 O1 corrected by an appended note (§7 of that report);
* P3-R's BLOCKED item 3 — the `1/k_σ!` question — is **resolved** by F8-B and confirmed by F8-C,
  and a resolution note is appended to `docs/P3R_stage_report.md`.

**Carried forward into P4:**

1. P3's exact tests all run at `β = n_tau = 6` (`h = 1`), where the recorded proposal *densities*
   coincide numerically with the true lattice *probabilities*, so the measure/density question is
   out of P3's reach.  F8-C is what extends the validation to `h ≠ 1`, and P4's observables must be
   read from chains whose target is `h^{2k} w`, i.e. the discretised physical measure — the correct
   object.
2. No fast determinant update exists; every proposal is scored by direct recomputation (AGENTS.md
   forbids Sherman–Morrison until that reference passes).  This bounds affordable `β`, `n_tau` and
   sweep counts, and is the main reason P5 must stay coarse.
3. Two documentation discrepancies are recorded rather than fixed in place: F8-B's file table omits
   `tests/test_p3_sampling.py`; and no pre-F8-B test-file baseline exists, so test edits cannot be
   byte-diffed.
