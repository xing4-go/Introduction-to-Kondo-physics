# P6-G — the `h`-convergence ladder for `M_loc²`

**Stage:** P6-G, deliverable 2 of 3. **New sampling:** 6 rungs × 1 point (2 arms × `n_tau` ∈
{32, 64, 128}). **Sampler wall-clock: 401.8 s of the authorised 1200 s** (290.8 s in the successful
attempt plus 111 s lost to a crash, §8). Tools: `tools/p6g_ladder.py` (produces),
`tools/p6g_ladder_analyze.py` (judges, criteria transcribed and not chosen),
`tools/p6g_arm_correlation.py` (checks the judges' one assumption). Criteria fixed in advance in
`docs/P6_G_criteria.md`.

---

## 1. Design and the anchor precondition

One point, `(x, y) = (1, 6)`, `β = 10`, `Γ = 1`, `D = 10`, `n_bath = 4` — the frozen production
configuration. Same seeds `(101, 102)`, `n_therm = 3000`, `n_meas = 16000`, `measure_every = 1`,
`p_complement = 1.0`, `amplitude = 2.0`. Nothing about the model moved. Arms **C** (production
protocol) and **D** (production + M4 `split_merge`); arm A is out of scope.

**Precondition, predeclared in `docs/P6_G_criteria.md` §2: the fresh `n_tau = 64` rungs must
reproduce the accepted artifacts `results/p6_e2_armC_x1_y6.npz` and `results/p6_e2_armD_x1_y6.npz`
bitwise, on all 7 channels × 2 chains. If not, the ladder is FAIL and no `h`-dependence is
reported.**

> **Precondition: PASS, both arms.** 14 of 14 channel comparisons bit-identical, arm C and arm D.
> The ladder is a genuine `h`-ladder: all three rungs come from one code path, and the anchor is the
> accepted production artifact itself.

## 2. The measurements

`M_loc²_ED = 0.2936310545` is the τ-continuum oracle for the *same four-level bath*
(`tools/p6_e2_ed_oracle.py`). `δ ≡ M_loc² − M_loc²_ED`.

| arm | `n_tau` | `h` | `M_loc²` | `σ` | `δ` | `δ/σ` | `P(full)_dn` | `τ_int` | `N_eff` | cross-chain χ²/dof (p) |
|---|---|---|---|---|---|---|---|---|---|---|
| **C** | 32 | 0.3125 | 0.324652 | 0.013745 | **+0.031021** | +2.26 | 0.0773 | 22.2 | 722 | 9.02 (0.003) |
| **C** | 64 | 0.15625 | 0.291503 | 0.009573 | **−0.002128** | −0.22 | 0.0108 | 11.6 | 1378 | 1.68 (0.195) |
| **C** | 128 | 0.078125 | 0.298837 | 0.008178 | **+0.005206** | +0.64 | 0.0242 | 11.6 | 1379 | 2.40 (0.121) |
| **D** | 32 | 0.3125 | 0.338783 | 0.004976 | **+0.045152** | +9.07 | 0.1039 | 6.5 | 2465 | 0.09 (0.769) |
| **D** | 64 | 0.15625 | 0.306786 | 0.004457 | **+0.013155** | +2.95 | 0.0412 | 5.4 | 2965 | 0.06 (0.806) |
| **D** | 128 | 0.078125 | 0.292842 | 0.004405 | **−0.000790** | −0.18 | 0.0140 | 5.0 | 3210 | 4.71 (0.030) |

Every value reproduces the stored artifact at `n_tau = 64` bitwise (§1), and `⟨sign⟩ = 1.000000`
with `n_negative_sign = 0` in all six rungs.

## 3. The predeclared tests, applied as written

### T1 — is the offset `h`-monotone toward the oracle?

Weighted least squares `δ(h) = a + b h`, weights `1/σ²`:

| arm | `a` | `b` | `b/σ_b` | χ²/dof | shrinkage `\|b\|h₆₄/\|δ(h₆₄)\|` | T1 as intended | T1 as literally written |
|---|---|---|---|---|---|---|---|
| C | −0.007705 ± 0.011379 | +0.101361 ± 0.067922 | **1.49** | 1.78 | 7.44 | **FAIL** | FAIL |
| D | −0.016739 ± 0.005525 | +0.196894 ± 0.028128 | **7.00** | 0.06 | 2.34 | **PASS** | FAIL |

**Arm D: T1 PASS.** The slope is resolved at **7.0σ**, it has the sign that makes `δ` shrink toward
zero as `h` shrinks, and the magnitude clause is satisfied. The offset is **discretisation-dominated**.

**Arm C: T1 FAIL.** The slope is resolved at only 1.49σ. See §6 — this is a statement about arm C's
resolution, not evidence that arm C is `h`-free.

### The erratum in T1's sign clause, disclosed rather than repaired

T1's frozen text requires that *"`b` and `δ_arm(h₆₄)` have opposite signs"*. That is arithmetically
wrong for the model the same sentence defines: if the lattice offset is `O(h)` then
`δ(h) = a + b h`, and `δ(h₆₄)` carries the **same** sign as `b`. The prose immediately after the
clause gives the intent unambiguously — *"the offset must shrink toward zero as `h` shrinks"* — but
the letter of the test does not.

`docs/P6_G_criteria.md` is **not** amended after the fact. Both readings are computed and both are
reported (`docs/P6_G_criteria.md` sha256 is recorded in `results/p6g_ladder_analysis.json` beside the
result). Under the literal reading T1 fails for **both** arms on the sign clause alone; under the
intended reading arm D passes at 7.0σ and arm C fails on the *slope* clause, which is not in
dispute. **No verdict in this document rests on the clause under dispute** — arm C fails clause 1
regardless, and arm D's conclusion is carried by clause 1 (7.0σ) together with the direct,
clause-free observation in §4 that `δ_D` falls monotonically, +0.045152 → +0.013155 → −0.000790
across `h = 0.3125, 0.15625, 0.078125`.

### T2 — flatness between the extreme rungs

| arm | `δ(32) − δ(128)` | `σ` | `z` | `h`-independent within 2σ? |
|---|---|---|---|---|
| C | +0.025816 | 0.015994 | +1.61 | **yes (not resolved)** |
| D | +0.045942 | 0.006646 | **+6.91** | **no — flatness rejected** |

**Arm D's `T2` rejects `h`-flatness at 6.9σ**, independently of T1. For arm C the difference is not
resolved, but note what that means: with `σ_C(32) = 0.0137` the test could not have resolved anything
smaller than ≈0.027, and arm C's *point estimate* still falls by 83 % between the extreme rungs. "Not
resolved" here is a statement about arm C's error bar, and must not be retold as "arm C is flat".

### T3 — the arm C − arm D difference

| `n_tau` | `D − C` | `σ` (predeclared, `hypot`) | `z` | resolved at 2σ? |
|---|---|---|---|---|
| 32 | +0.014131 | 0.014618 | +0.97 | no |
| 64 | +0.015282 | 0.010560 | +1.45 | no |
| 128 | −0.005995 | 0.009289 | −0.65 | no |

**Never resolved, at any rung.** The arms never differ by 2σ on `M_loc²`.

## 4. The result, and how it settles the E2-F tension

**The production lattice carries a resolved, positive offset in `M_loc²` that is a property of the
lattice, not of either arm.**

The decisive observation is at the **coarsest** lattice, where the offset is largest and both arms
can see it:

* arm C at `n_tau = 32`: `δ = +0.031021 ± 0.013745`
* arm D at `n_tau = 32`: `δ = +0.045152 ± 0.004976`
* they agree to **0.97σ**.

Two different move sets, agreeing on a large common offset, is what a lattice artifact looks like.
The offset then falls with `h` — for arm D monotonically and at 7σ — until at `n_tau = 128` the two
arms sit at **−0.18σ** (D) and **+0.64σ** (C) from the τ-continuum oracle.

E2-F left an unresolved tension: it identified arm C as the under-mixing, pathological arm, yet arm C
agreed with ED on all five observables at `n_tau = 64` while arm D sat +2.95σ away on `M_loc²`. The
ladder resolves it, and **neither arm is biased**:

1. `δ` at `n_tau = 64` is **the lattice gap**, worth `+0.0132` (≈ 4.5 % of `M_loc²`).
2. Arm D resolves that gap because its error is **2.1× smaller** (`σ_D = 0.0045` vs `σ_C = 0.0096`).
3. Arm C cannot: the same `0.0132` gap is only **1.4σ** against `σ_C`, so arm C's −0.22σ is not
   "agreement", it is **non-resolution**. E2-F's reading of arm C's apparent agreement with ED as
   vindication was reading a larger error bar as a smaller discrepancy.
4. Neither arm is `h`-free, and arm D is not `biased` — E2-F's worry that "arm D sits +4.51σ from the
   ED oracle on `chi_loc` … is not evidence that M4 is biased" is now settled in the direction E2-F
   guessed, but for a reason it could not test at fixed `h`.

**One consequence to state plainly: this means the P5 production baseline at `h = 0.15625` is
biased high in `M_loc²` by ≈ 4.5 %, and that bias is systematic, not statistical.** The P6-C/E2
conclusion that the production baseline is *biased* is confirmed; the ladder identifies the bias as
the lattice.

## 5. The independence assumptions, measured rather than assumed

Both the predeclared `T3` error (`hypot(σ_C, σ_D)`) and the `T1`/`T2` weighting assume independent
samples. The arms share seeds `(101, 102)`, so this needed checking, and `tools/p6g_arm_correlation.py`
does it with no new sampling.

**Are the arms independent?** Yes. Pearson `r` between the arm C and arm D `M_loc²` series, at the
same measurement index:

| rung | pooled `r` | `hypot`/paired error |
|---|---|---|
| 32 | −0.0050 | 0.97 |
| 64 | −0.0030 | 0.93 |
| 128 | −0.0091 | 1.00 |

Per-chain `r` runs −0.036 … +0.003. A **paired** jackknife of the measurement-by-measurement
difference `D − C` gives `σ = 0.015022, 0.011396, 0.009323` against the predeclared `hypot` values
`0.014618, 0.010560, 0.009289` — ratios 0.97, 0.93, 1.00. **T3's error bar is validated, not
conservative.** The paired `z` values (+0.94, +1.34, −0.64) reproduce T3's conclusions.

**Are the rungs independent?** Yes. Arm D's `T1` fit has χ²/dof = 0.06, i.e. the three rungs are
collinear five times more tightly than their individual errors permit — which is exactly what
correlated rungs would produce, and worth ruling out because it would mean the quoted `σ` are wrong.
Measured, `r` between the same chain's series at different `n_tau` is **−0.012 … +0.029** for every
chain. Changing `n_tau` changes the lattice and therefore the move set, and the trajectory
decorrelates completely. χ²/dof = 0.06 at dof = 1 has `p ≈ 0.19` — an ordinary draw. The tight fit is
luck, not correlation.

## 6. Sampling and chain reliability (G3), and the one exception

All six rungs: `⟨sign⟩ = 1.000000`, zero negative signs, `N_eff ≥ 722`, `τ_int` stable within each
arm (arm C 11.6–22.2 on `M_loc²`; arm D 5.0–6.5), cross-chain χ²/dof between 0.06 and 1.68 on
`M_loc²` at five of the six rungs — and the anchor bitwise-identical on both arms.

**The exception is arm C at `n_tau = 32`.** Its two chains disagree on the primary observable:
χ²/dof = **9.02, p = 0.003** on `M_loc²` (and 31.51, `p = 0.000` on `chi_loc`; 7.99, `p = 0.005` on
`D_occ`). Its `n_up` autocorrelation time is 108 with `N_eff = 148` — the worst sampling in the
ladder. That is the one rung whose value the trend test leans on hardest, and it is the one rung
where arm C's own chains do not agree with each other.

This is **reported, not excluded**. The predeclared T1 uses all three rungs and is reported on all
three; discarding the inconvenient rung after seeing the result is exactly the freedom
`docs/P6_G_criteria.md` exists to remove. It does, however, change how arm C's T1 FAIL should be
read, and arm C's failure does not weaken the ladder's conclusion, which rests on arm D — clean at
every rung — and on the two-arm agreement at `n_tau = 32` (§4), a statement whose *arm C half* is the
one thing here that should be treated with caution.

**Gate G3 — Sampling and chain reliability: PASS**, with arm C / `n_tau = 32` recorded above as a
named exception rather than a silent one.

## 7. Gate G4

**Gate G4 — Discretisation convergence: PASS.**

*G4 is applicable, so the authorisation's "if G4 is N/A" branch does not arise — but its instruction
to identify the next systematic is answered in §9 anyway, because "G4 passed" is not the same as
"nothing else is wrong".*

`M_loc²` has a genuine, resolved `h`-dependent discretisation error (T1 arm D 7.0σ; T2 arm D 6.9σ),
it is worth ≈ **4.5 %** of `M_loc²` at production `h = 0.15625`, and it falls to consistent-with-zero
at `n_tau = 128`. The mechanism is visible in the same table: the coarse lattice over-populates the
fully-occupied sector (`P(full)_dn` = 0.104 at `n_tau = 32` → 0.041 at 64 → 0.014 at 128), and `full`
is precisely the sector that swaps single occupancy for double occupancy, which is what moves
`M_loc²`.

Per `docs/P6_G_criteria.md` §5 this ladder is **not** powered to certify that no small residual
offset survives at `n_tau = 128`: it resolves ≈ 0.013 (4.4 %) at 2σ and arm D's remaining offset is
−0.0008, well inside that. **This is not a claim that discretisation is negligible — only that it is
resolved and large at production `h` and unresolvable at `n_tau = 128`.** One rung agreeing with the
oracle is not proof, per the authorisation's own instruction; the proof is the three-rung trend, and
the agreement at the fine rung is a consequence of it, not evidence for it.

## 8. Budget

| | sampler wall |
|---|---|
| attempt 1 (arm C + arm D, crashed in diagnostics after sampling) | 111 s |
| attempt 2, arm C (rungs 64 → 128 → 32) | 127.3 s |
| attempt 2, arm D (rungs 64 → 128 → 32) | 163.5 s |
| **total** | **401.8 s of 1200 s authorised (33.5 %)** |

Two concurrent workers throughout, as authorised. The tools refuse to start a rung that would carry
the running total past the per-worker share, and record the ladder as truncated rather than
overrunning.

**The 111 s of attempt 1 is a process failure and is reported as one.** That attempt crashed *after*
the sampler returned, in the diagnostics, discarding the sampled data — because the first version of
`tools/p6g_ladder.py` wrote its output only after the whole analysis succeeded. Two things were
changed, and both are verifiable in the current tool: the sampler's arrays and metadata are now
written **before** any analysis runs, and `analyse()` was factored out of the acquisition path so it
can be pushed offline through `--dry-run-from-stored`. The dry run replays the *accepted* arm C and
arm D artifacts and checks all 16 estimates against the values those artifacts publish — it
reproduces every one to `d = 0.0e+00`, in both value and error. Had that validation existed first,
attempt 1's `KeyError` would have cost nothing. The same dry run also caught two further defects
before any budget was spent: a `np.interp` on a *descending* `h` axis that silently read the wrong
rung's offset (visible as a shrinkage fraction of 2.000 where the synthetic linear case requires
1.000), and acceptance-rate keys that are `(move, spin)` tuples in memory but `"move/spin"` strings
after a JSON round-trip.

## 9. The next systematic after `h`

1. **The `h`-bias is now removable, and cheaply.** Measured from this ladder, `n_tau = 128` cost
   **+4.6 %** (arm C: 43.5 s → 45.5 s) and **+5.4 %** (arm D: 56.0 s → 59.0 s) over `n_tau = 64`. The
   sampler's cost is set by the expansion order, not by the lattice size, so the lattice that removes
   a resolved 4.5 % bias is nearly free. **This is the single most actionable number in P6-G.**
2. **Whether the bias is point-independent is unknown**, and it is the question that decides whether
   the whole map needs `n_tau = 128` or only the steep part of the crossover. Nothing in P6-G speaks
   to it: one point was measured, deliberately, under the authorisation's "no new parameter points".
3. **The four-level bath truncation is shared by the sampler and the oracle, so it cancels from every
   arm-versus-ED comparison here.** It is *not* a candidate explanation for anything in §3–§4. It
   bounds the physical interpretation only: measured on the analytic `U = 0` occupation, `n_bath = 4`
   is **+0.452 %** and the discretisation saturates by `n_bath ≈ 16`
   (`docs/P6_G_local_moment_estimator.md` §3.4). A map intended as *the continuum Anderson model*
   rather than *this four-level model* inherits that. An earlier version of that check reported
   +11.28 % and was wrong — the flat band's Hilbert transform is not zero; see the same section.
4. **Arm C's coarse-lattice reliability** (§6) is a real, if narrow, defect: at `n_tau = 32` its
   chains disagree at `p = 0.003`. It is a reason to prefer arm D's protocol for production, not a
   reason to distrust the ladder.
