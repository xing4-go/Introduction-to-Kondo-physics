# P6-G — decision report

**Stage:** P6-G, deliverable 3 of 3. **Scope:** verify the `M_loc²` estimator, then — only if a
genuine `h`-dependent approximation affects it — run a three-rung `h`-ladder at the P5 production
point, and stop at the decision gate. No Arm E, no E3, no P6-D, no P7, no multi-point scan.

**Outcome in one line:** `M_loc²` is computed correctly and compared against a physically equivalent
oracle; it carries a genuine, resolved, `h`-scaling lattice bias worth **≈ 4.5 %** at the production
lattice, which is the whole of the discrepancy from ED that P6-C/E2 flagged as unexplained; and
removing it costs **≈ 5 % more sampler wall-clock**.

Companion documents: `docs/P6_G_local_moment_estimator.md` (§2/§4, no sampling),
`docs/P6_G_local_moment_convergence.md` (the ladder), `docs/P6_G_criteria.md` (criteria, fixed
before the runs), `docs/P6_E2F_*` (the stage this one adjudicates).

---

## 1. Gates

| Gate | Question | Verdict | Basis |
|---|---|---|---|
| **G1** | Observable identity and normalisation | **PASS** | `M_loc² = n_up + n_dn − 2 D_occ` exact: residual **exactly `0.0`** on 678 constructed configurations covering all nine sector pairs (90 with both spins `k = 0`) and on all 96 000 stored measurements of arms A/C/D. Normalisation residual `0.0`. Definition read from the registry, not transcribed. |
| **G2** | ED model equivalence | **PASS** | Same `eps_k`/`V_k` **arrays** from the same single `flat_band_discretisation(D, γ, 4)` call; sampler kernel equals the discrete-bath sum bitwise on 129 lattice separations; same `β`, `μ = 0`, normalisation; `⟨sign⟩ = 1.0`. Comparison is lattice-versus-continuum in imaginary time **only**. |
| **G3** | Sampling and chain reliability | **PASS**, one recorded exception | All 6 rungs: `⟨sign⟩ = 1.000000`, zero negative signs, `N_eff ≥ 722`, stable `τ_int`, anchor bitwise on both arms. **Exception:** arm C at `n_tau = 32` — chains disagree, χ²/dof = 9.02 (`p = 0.003`) on `M_loc²`. Reported, not excluded: the predeclared test uses all three rungs and is reported on all three. |
| **G4** | Discretisation convergence | **PASS** | Applicable (not N/A). Arm D: `T1` slope resolved at **7.0σ** with the shrinking sign, `T2` rejects `h`-flatness at **6.9σ**. Offset ≈ 4.5 % at production `h`, consistent with zero at `n_tau = 128`. Arm C `T1` FAIL — a statement about arm C's resolution, not about `h`-independence. |
| **G5** | P5 baseline integrity | **PASS** (scope limited — see §3.1) | `python tools/p6_baseline_check.py` → **"133/133 files bit-identical, 44 P6 files added"**. Nothing new under `src/` or `tests/`. Log: `results/p6g_baseline_check.log`. All 133 recorded files hash correctly, **including the 84 `docs/` files** in the baseline, so the freeze on P5-era source *and* documentation is genuinely enforced. The check's *addition* reporting, however, cannot see `docs/` at all. |

---

## 2. The eight decision-gate questions

### Q1 — Is `M_loc²` computed correctly? **Yes.**

`M_loc² = l_single/β`, where `l_single` is the single-occupancy *time* taken from the configuration
by cutting the circle at every segment end of either spin (`src/segments.py:505`). It is
**measured, never reconstructed** — the `(l_up + l_dn − 2 l_up_dn)/β` route is algebraically
identical and numerically catastrophic, and is not the recorded one.

The identity `M_loc² = n_up + n_dn − 2 D_occ` is not merely tested but **provable**: with `A` and `B`
the up/down occupied sets, single occupancy is the symmetric difference `A Δ B`, so
`l_single = |A| + |B| − 2|A ∩ B|`. Both sides sum the *same* interval widths, so the residual is
required to be exactly zero — and it is, everywhere it was measured, including all 96 000 stored
measurements. Errors carry the covariance rather than assuming independence (§4 of the estimator
document), which matters: assuming independence would inflate `σ(M_loc²)` by **60.7–67.9 %**.

### Q2 — Is the ED comparison physically equivalent? **Yes (G2 PASS).**

The oracle consumes the *same* `(eps_k, V_k)` arrays, from the same one call, at the same `β`. There
is no quadrature in the comparison: `lattice_kernel` tabulates the exact `Δ` on the `2 n_tau` lattice
separations and refuses to evaluate off-lattice. The only difference is that the sampler's measure
lives on the lattice and the oracle's is `τ`-exact.

### Q3 — Does `M_loc²` have a genuine `h`-dependent discretisation error? **Yes — resolved, and it is the dominant systematic.**

This is the question the authorisation flagged as the pivot, and the answer is the one that is *not*
the convenient one. The estimator is `h`-free in form and the kernel is `h`-free in value, so the
authorisation's suspicion was well-founded — but the **measure** is not: `UniformLength`
(`src/updates.py:172`) draws segment lengths from `{h, 2h, …, (n_tau−1)h}`, so every configuration the
estimator sees has its segment ends on the lattice.

Measured (`δ = M_loc² − M_loc²_ED`):

| `h` | 0.3125 | 0.15625 | 0.078125 |
|---|---|---|---|
| arm D `δ` | +0.045152 ± 0.004976 | +0.013155 ± 0.004457 | −0.000790 ± 0.004405 |
| arm C `δ` | +0.031021 ± 0.013745 | −0.002128 ± 0.009573 | +0.005206 ± 0.008178 |

`T1` (arm D): slope **+0.196894 ± 0.028128, resolved at 7.0σ**, correct sign, magnitude clause met.
`T2` (arm D): flatness rejected at **6.9σ**. Mechanism visible in the same table — the coarse lattice
over-populates the fully-occupied sector (`P(full)_dn` = 0.104 → 0.041 → 0.014 as `n_tau` goes
32 → 64 → 128), and `full` is exactly the sector that trades single occupancy for double occupancy.

### Q4 — Does Arm D provide a statistically reliable `M_loc²`? **Yes.**

Anchor bitwise-identical to the accepted artifact; `N_eff` = 2465/2965/3210 across the three rungs
(vs arm C's 722/1378/1379); `τ_int` stable at 5.0–6.5; `⟨sign⟩ = 1.0` with no negative signs; error
2.1× smaller than arm C's. Cross-chain χ²/dof = 0.09 (`p = 0.77`), 0.06 (`p = 0.81`), 4.71
(`p = 0.030`) — the last is a mild, single-rung tension at `n_tau = 128` and is recorded rather than
smoothed over. Arm D's `T1` fit has χ²/dof = 0.06, which prompted a check that the rungs were not
secretly correlated; measured, `r` between rungs is −0.012 … +0.029, so the rungs are independent
and the tight fit is an ordinary draw (`p ≈ 0.19` at dof = 1), not a defect.

### Q5 — What explains the remaining discrepancy from ED? **The lattice. Nothing is left over.**

At `n_tau = 64` the discrepancy **is** the `O(h)` lattice gap, worth `+0.0132`. E2-F's unresolved
tension — arm C agreeing with ED on all five observables while arm D sat +2.95σ away on `M_loc²` —
resolves without either arm being wrong:

1. Both arms see the gap at the coarse lattice (+0.0310 and +0.0452, agreeing to **0.97σ**). Two
   different move sets agreeing on a large common offset is what a lattice artifact looks like.
2. Arm D resolves it because its error is **2.1× smaller**; the same 0.0132 gap is only 1.4σ against
   arm C's error, so **arm C's −0.22σ was non-resolution, not agreement**. E2-F read a larger error
   bar as a smaller discrepancy.
3. At `n_tau = 128` both arms sit at −0.18σ (D) and +0.64σ (C) from the oracle.

The four-level bath truncation is **shared by the sampler and the oracle**, so it cancels from every
arm-versus-ED comparison and is not part of this answer; it bounds only the physical interpretation
(measured: +0.452 % on the analytic `U = 0` occupation, saturating by `n_bath ≈ 16`).

### Q6 — Is an `h`-convergence ladder necessary for the final local-moment map? **Yes — and it is now nearly free to satisfy.**

`M_loc²` at production `h` is biased high by ≈ 4.5 %, resolved at 7σ, systematic and not statistical.
That cannot be assumed away, and it does not shrink because more sweeps are bought. But it **is**
removable rather than merely diagnosable, and cheaply: measured in this ladder, `n_tau = 128` cost
**+4.6 %** (arm C: 43.5 s → 45.5 s) and **+5.4 %** (arm D: 56.0 s → 59.0 s) against `n_tau = 64`,
because the sampler's cost is set by expansion order, not lattice size. *(Single measurements, two
workers concurrent.)*

So the recommendation is **not** an `h → 0` extrapolation — `docs/P6_G_criteria.md` §7 predeclared
that none would be presented as a measurement, and arm D's linear fit intercept
(`a = −0.0167 ± 0.0055`) must **not** be read as the `h → 0` value: `δ` is visibly not linear
(successive halvings of `h` reduce `δ_D` by factors 0.29 and −0.06, not 0.5), so `a` is a fit
parameter reflecting curvature. The recommendation is to **run production on the `n_tau = 128`
lattice**, which removes the bias by construction at ~5 % cost.

**What is not known and must not be implied:** whether the bias is *point-independent*. One point was
measured, deliberately. If the bias varies across the `(x, y)` plane — plausibly largest where the
crossover is steepest, since the bias tracks `P(full)` — then a per-point correction would be needed
rather than a single global one. That question is what Q8's experiment is for.

### Q7 — Is the project ready for Arm E production-shape validation? **Conditionally, and only at `n_tau = 128`.**

*(Answered as a recommendation. Arm E was not executed — the authorisation forbids it here.)*

**Ready:** the `M4` `split_merge` protocol (arm D) passes its anchor bitwise, has 2.1× better
statistics than arm C, is reliable at all three rungs, and its deviation from ED is now fully
accounted for as discretisation. Arm C's protocol is the weaker one, and on the evidence here there
is no reason to prefer it.

**Not ready as-is:** Arm E inherits whatever lattice it is run on. Run at the production
`n_tau = 64` it inherits a **resolved ≈ 4.5 % bias in the primary observable**, which would make a
"production-shape validation" validate a biased estimator. Two conditions: run at `n_tau = 128`, and
carry the `n_tau = 32` cross-chain check as a watchdog — it is the one diagnostic here that caught a
real reliability failure (arm C, `p = 0.003`), and it caught it where the routine diagnostics
(`τ_int`, `N_eff`, mutual chain agreement) did not.

### Q8 — What is the smallest next experiment? **One extra point, two lattices.**

The smallest experiment that resolves the one thing P6-G deliberately left open: **is the `h`-bias
point-independent?** Take **one new `(x, y)` in the steep part of the crossover** — where a bias in
`M_loc²` would move the apparent crossover most — and run `n_tau ∈ {64, 128}`, arms C and D, the same
protocols and sweep counts.

* Cost: ≈ 2 rungs × 2 arms ≈ **200 s** of sampler wall, well under this stage's 1200 s.
* It is **not** a multi-point scan (one point), and it is **not** an extrapolation (two measured
  lattices are compared, not fitted).
* Decision rule, which must be fixed *before* it runs: if `δ(64) − δ(128)` at the new point is
  consistent with the production point's after error propagation, the bias is point-independent and
  a single global fix (run the map at `n_tau = 128`) suffices; if it differs by more than 2σ, the map
  needs a per-point lattice specification and the crossover region needs its own ladder.

This is the smallest experiment because everything else is now either answered or blocked on it: the
estimator is verified, the oracle is equivalent, the bias is characterised at one point, and the only
remaining question is whether what was measured at `(1, 6)` generalises.

---

## 3. Provenance observations

### 3.1 `tools/p6_baseline_check.py` cannot see additions under `docs/` — including 35 P6 documents

Found while re-running G5 after writing this report, and reported because the G5 verdict is
otherwise read as broader than it is.

`p6_baseline_check.py` tracks six directories:

```python
TRACKED_DIRS = ("src", "tools", "tests", "config", "results", "logs")
```

**`docs/` is not among them**, so `scan_tree()` never enumerates it and no addition under `docs/`
can ever be reported. This contradicts the module's own docstring — *"133 files — every `src/`,
`tools/`, `tests/`, `config/`, `results/` and `logs/` file **plus the `docs/` text and scripts**"* —
and its `P6_PREFIXES` tuple, which explicitly anticipates `"docs/P6_"` and `"docs/_p6"`. The
baseline file itself contains **84 `docs/` entries**, so the intent to cover `docs/` is unambiguous;
only the scan is missing it.

The resulting asymmetry is the important part:

* **Modification and deletion of a baselined `docs/` file *are* caught.** The check loop hashes every
  baseline entry regardless of `TRACKED_DIRS`, so the 84 P5-era documents are genuinely frozen.
* **Creation of a new `docs/` file is *not* caught.** So a P6-era document can be silently edited,
  or rewritten outright, and the check will still print `P5 baseline intact`.

**35 `docs/` files created during P6 are invisible to it**, measured directly against the baseline —
including every document this project's gates rest on:

```
docs/P6_G_criteria.md          docs/P6_E2_criteria.md        docs/P6_E2F_criteria.md
docs/P6_G_decision_report.md   docs/P6_E2_report.md          docs/P6_E2F_decision_report.md
docs/P6_G_local_moment_*.md    docs/P6_E2_ed_oracle.json     docs/P6_E1_report.md   … (35 total)
```

**This is what `docs/P6_E2_ed_oracle.json` fell through.** Re-running `tools/p6_e2_ed_oracle.py`
during §2 to confirm the oracle's bath arrays regenerated that file. The change is proven benign by
differential re-run — two independent runs differ in exactly one field, `created_utc`; every
scientific field (`ed_bath`, `ed_observables`, `arm_hashes`, `ed_source_sha256`, …) is a
deterministic function of frozen `src/` plus the unmodified arm artifacts — but it was
**undetectable by construction, not by bad luck**: the file is not in the baseline (so it is never
hashed) and lives under `docs/` (so its creation is never reported). No hash of it was recorded
anywhere, so byte-restoration is impossible.

The gap that matters most is the **criteria documents**. The entire P6 discipline — *"do not change
acceptance criteria after observing results"* — rests on those files being fixed before the runs.
`docs/P6_G_criteria.md` carries its own sha256 inside the analysis output, which is what makes the
erratum in §3.2 checkable at all, and that self-recording was a choice made in the tool rather than
a property of the repository. Nothing in the repository enforces it; a criteria file could be edited
after the fact and no check would notice.

**The instrument is itself unprotected.** `tools/p6_baseline_check.py` is **not in the baseline** —
the only occurrence of its name in `p5_baseline_sha256.txt` is a comment line (*"Verify with: python
tools/p6_baseline_check.py"*); a strict entry match finds nothing. It is a P6-A addition, so it sits
in the `added by P6` list and is never hashed. Editing it would therefore be **invisible to its own
check** — the tool would go on reporting `P5 baseline intact` and go on listing itself as an
expected P6 addition. The thing that certifies the freeze is outside the freeze.

**Recommendation, not performed:** add `"docs"` to `TRACKED_DIRS` (`FROZEN_DIRS` need not change —
`docs/` is an addition-friendly directory), and record a hash manifest covering the P6 artifact set
so later stages can certify P6 documents and tools the way G5 certifies the P5 files. This is left
undone deliberately: the authorization's §6 forbids changing acceptance criteria after observing
results, and editing the baseline checker *after* reading its G5 verdict is that same act, whatever
the file's tracking status. Correcting the instrument belongs in a stage that can re-run G5 from a
clean start, not in the stage whose verdict it produced.

### 3.2 The P6-G criteria document is unamended, including its defect

`docs/P6_G_criteria.md` T1 says *"`b` and `δ_arm(h₆₄)` have opposite signs"*, which is arithmetically
wrong for the model the same sentence defines. The file was **not** edited after the runs; both
readings are computed and reported side by side (`t1()` returns `PASS_literal` and `PASS_intended`),
and no verdict rests on the clause in dispute. Its sha256 is recorded inside
`results/p6g_ladder_analysis.json` alongside the result it judged.

That self-recording is the only reason the erratum above is checkable. Per §3.1 the repository does
not enforce it and could not detect a criteria file edited quietly after the fact — the practice is
carried by the tooling, not by the freeze.

### 3.3 111 s of the authorised budget was lost to a process failure of my own making, and is charged

The first ladder attempt sampled successfully and then crashed in the diagnostics, discarding the
data, because the tool wrote output only after the whole analysis succeeded.

Charged spend: **401.84 s of the 1200 s authorised (33.5 %)** — the **290.84 s** recorded in
`results/p6g_ladder_analysis.json` (`budget.sampler_wall_seconds_total`: the surviving arm C + arm D
runs) **plus 110.99 s** for the discarded attempt, which that record cannot show because the crash
happened before anything was written. Two concurrent workers throughout. A reader reconciling the
budget against the JSON will find only the smaller number; the difference is this paragraph.

The tool now writes the sampler's arrays and metadata *before* analysis, and `analyse()` is separable
so it can be validated offline — `tools/p6g_ladder.py --dry-run-from-stored` replays the accepted
artifacts and reproduces all 16 estimates to `d = 0.0e+00` in both value and error. That validation
also caught two further defects before any budget was spent (a `np.interp` on a descending `h` axis
reading the wrong rung; acceptance keys that are tuples in memory and `"move/spin"` strings after
JSON). See `docs/P6_G_local_moment_convergence.md` §8.

---

## 4. What was not done

* No Arm E, no E3, no P6-D, no P7, no multi-point scan. One point, three lattices, two arms.
* No Hamiltonian, bath, point, seed, or sweep-count change. `src/` and `tests/` untouched; G5
  confirms it.
* No `chi_loc` convergence campaign. `chi_loc` appears only as a by-product of the same runs and in
  the cross-chain reliability check, per the authorisation's instruction to spend nothing on it
  beyond diagnosing a shared defect.
* No `h → 0` extrapolation presented as a measurement. `T1`'s fit is described as a two-parameter
  trend test on three points, and its intercept is explicitly not read as `δ(0)`.
* No acceptance criterion was altered after observing results.
* All accepted P5 files preserved — G5 verifies all 133, documentation included. All E1/E2/E2-F
  *results* artifacts preserved. One E2-F **documentation** artifact was rewritten and is disclosed
  in §3.1: `docs/P6_E2_ed_oracle.json`, proven benign by differential re-run, and undetectable by G5
  because `docs/` is outside the checker's scan.

**Stopping here as instructed.** The next experiment (Q8) and Arm E (Q7) both require authorisation
that P6-G does not carry.
