# P6-I section 4 — targeted return-time experiment

**Status: complete.** This document reports the section-4 diagnostic of the P6-I authorization
against the readings **pre-declared and frozen** in `docs/P6_I_revised_criteria.md` §4.3, written
before this run existed. No threshold in that document was moved.

Raw artifacts (both on disk, hashed in the P6-I manifest):

| artifact | contents |
|---|---|
| `results/p6i_return_time_ntau128.npz` | the three raw trajectories: `a_k_{up,dn}`, `a_l_{up,dn}`, `a_sector`; `b_first_exit`, `b_reentry`; `c_first_hit` |
| `results/p6i_return_time.json` | counts, exit/return times, per-move acceptance totals, the frozen-law chi-square, the instrument record |
| `results/p6i_s4_analysis.json` | `tools/p6i_s4_analysis.py` — parts A/B/C re-derived from the raw arrays and read against S1–S6 |

Point: `(x, y) = (1, 6)` → `eps_d = -6`, `U = 6`, `D = 10`, `gamma = 1`, `beta = 10`,
`n_tau = 128`, `h = 0.078125`, `n_bath = 4`, `amplitude = 2.0`, `p_complement = 1.0`.
Sampler: `ArmE` (`M1_REPEATS = 1`). No thermalisation: the chains are *initialised* in the sector
under study, which is the point of the experiment.

**Total sampler wall-clock: 34.991 s of the 600 s section-7 budget.** Within budget.

---

## 1. What was run

| part | design | question |
|---|---|---|
| A | 1 chain × 2000 sweeps, seed 101, initialised at joint-full | does it leave, and does it come back? |
| B | 64 chains × 50 sweeps, seeds 5000–5063, initialised at joint-full | the full exit-time distribution (not just its mean) |
| C | 64 chains × 50 sweeps, seeds 6000–6063, initialised at `(empty, full)` | is joint-full reachable from its degenerate partner? |

Section 4's constraint is obeyed throughout: **no equilibrium observable is estimated from these
chains.** Only sector occupancy and times are analysed (`design.equilibrium_observables_reported
= false`). The run length was **not** extended after seeing any result; every censored quantity is
reported as censoring.

### 1.1 Instrument record

| item | value |
|---|---|
| repair | `run_replicated` gained a `mode="exit"` branch before this experiment ran |
| why | part-B chains start *inside* joint-full, so a time-to-first-hit statistic is identically 0 and measures nothing; exit mode records the departure time, which is what §4.3 pre-declares a distribution for |
| data seen before the repair | none — the repair preceded every section-4 chain |
| thresholds altered by the repair | none; the criteria document was frozen before it |

The section-3 prediction and the S3 enumeration were likewise fixed before part B was read.

---

## 2. Part A — the 2000-sweep diagnostic chain

Initialised at joint-full, seed 101.

| quantity | value |
|---|---|
| first exit sweep | **1** |
| sweeps spent in joint-full | 3, at measured indices 0, 3, 7 |
| residence runs at joint-full | `[1, 1, 1]` — never more than one sweep |
| last sweep in **any** joint `k_up = k_dn = 0` state | 9 |
| last sweep with **either** spin at `k = 0` | 403 |
| sweeps after the last joint `k = 0` state | **1990**, with zero joint-full in them |
| return after first exit | sweep 3, delay 2 sweeps, **not censored** |
| re-entries after the first exit | 2 |

Sector run-length encoding of the whole trajectory:

```
FF FE EF FF EF FE EF FF EF FE | FM×18 | MM×1 | FM×6 | MM×360 | FM×9 | MM×1596
```

Sector census: `MM` 1957, `FM` 33, `EF` 4, `FE` 3, `FF` 3.

**Reading.** The chain leaves joint-full essentially immediately and stays out. Everything
interesting happens in the opening excursion: sweeps 0–9 visit the whole four-configuration
`k = 0` corner, and by sweep 404 the chain has left *every* `k = 0` state and never returns to
one in the remaining 1596 sweeps. The two "re-entries" are therefore returns *inside* one
correlated excursion, **not** equilibrium returns — the correct reading of §4.3's "any return"
column, and the reason the column is not evidence about equilibrium visit frequency.

The clean 1990 sweeps at the end are exactly what section 3 predicts for a thermalised chain:
`P(joint-full) ≈ 1.02e-07` gives ≈ `2.0e-04` expected joint-full sweeps in that window. Observing
zero is the overwhelmingly likely outcome, so part A's tail is **consistent with**, and carries no
information against, the equilibrium weight.

---

## 3. Part B — the exit-time distribution, and a falsified pre-declaration

64 chains, 50 sweeps each. **All 64 exited** (`n_censored = 0`). 31 of the 64 re-entered
joint-full afterwards (re-entry delay median 2, mean 3.87, max 16 sweeps); the remaining 33
re-entries are censored at 50 sweeps and are reported as censoring, not chased.

Observed exit times: `{1: 52, 2: 11, 3: 1}`, mean **1.203125**, median 1.0, max 3.

### 3.1 The pre-declared law, and its falsification

`docs/P6_I_revised_criteria.md` §4.1 derives a closed-form escape law from the update set and
declares it "sharp and falsifiable". Its move table states, for M4 `SplitMergeMove`:

> | M4 `SplitMergeMove` | no segments to split, fewer than two to merge |

and concludes `P(exit on sweep 1) = 2/3`, `mean exit time = 1.5 sweeps`.

**That M4 row is false**, and the error is measurable. `SplitMergeMove` has two branches:
`BRANCH = 0.5` for a merge, and `0.5` for a split, where `_split_proposals` is documented as
"complete for ``full`` (the whole circle is one segment, so every lattice interval is
admissible)". The merge branch does have no work to do at joint-full — its invalid mass is
exactly 0.5 — but the split branch is fully populated. `tools/p6i_s3_structural.py` enumerates it
from `(full, full)`, per spin, using the Arm E `Move` objects themselves:

| move / spin | valid proposals | invalid mass | normalisation | max acceptance | n(α ≥ 1) | destinations |
|---|---|---|---|---|---|---|
| M1 `insert_remove` | 0 | 1.000000 | 1.000000000000 | — | 0 | — |
| M2 `shift` | 0 | 1.000000 | 1.000000000000 | — | 0 | — |
| M3a `complement` | 1 | 0.000000 | 1.000000000000 | 1.0 | 1 | `FE` / `EF` |
| M3b `pair_complement` | 1 | 0.000000 | 1.000000000000 | 8.76e-27 | 0 | `EE` |
| **M4 `split_merge`** | **16256** | **0.500000** | **1.000000000000** | **1.0** | **5120** | **`FM` / `MF`** |

So M4 is *not* inert at joint-full: it offers 16256 valid split proposals per spin, 5120 of them
accepted with probability exactly 1, emptying the complementary spin into the `FM`/`MF` sectors.
(The normalisation check `Σ_valid q + invalid_mass = 1` passes to 1e-12 for every table, so this
is not a bookkeeping artefact — the `insert`/`split` branches report `log_q_forward` as a density
over the lattice cell and are converted with `× h²` before summing.)

Composing the corrected per-move probabilities over the **real** Arm E sweep order (M1 up, M1 dn,
M2 up, M2 dn, one M3 variant at probability `1/3` each, M4 up, M4 dn) gives, exactly:

| from | stay one sweep | exit one sweep | mean first departure | M1+M2 stay | M3 stay | M4 per-call change |
|---|---|---|---|---|---|---|
| `FF` | **0.222078** | **0.777922** | **1.2855** sweeps | 1.0 | 1/3 | 0.183768 |
| `EF` / `FE` | 0.263369 | 0.736631 | 1.3575 sweeps | 0.816232 | 1/3 | 0.016003 |

### 3.2 Which law the data support

| law | mean | expected counts `{1, 2, 3, 4, tail}` | observed | χ² (4 dof) | p |
|---|---|---|---|---|---|
| frozen §4.1, `Geometric(2/3)` | 1.5 | 42.667, 14.222, 4.741, 1.580, 0.790 | 52, 11, 1, 0, 0 | **8.094** | 0.088 |
| corrected, from the S3 enumeration | 1.2855 | 49.787, 11.057, 2.455, 0.545, 0.156 | 52, 11, 1, 0, 0 | **1.662** | 0.798 |

`P(exit on sweep 1)`: observed 52/64 = 0.8125. Against the frozen law this is a **+2.47σ** pull;
against the corrected law it is **+0.67σ**.

**Reading.** The pre-declared law is falsified, and the miss is the one the enumeration predicts:
the frozen law under-counts fast exits because it deletes a live move from the sweep. The
*mechanism* of the falsification is identified and independently enumerated, not fitted — the
corrected law has no free parameter. The frozen `[1.2, 2.0]` mean window of §4.3 is nevertheless
**met** (observed 1.203125, inside the window, though only 0.003 above its lower edge — a margin
thinner than the window was designed to be generous about). Both readings are recorded here
because the criteria document forbids editing the pre-declaration after the fact; the discrepancy
is preserved rather than reconciled.

This is a defect in **the criteria document's derivation**, not in the sampler: the same
enumeration that falsifies §4.1 is the evidence that the sampler's M4 has more exit channels than
the document credited. Section 5's S4 is written in terms of outcomes (`does the chain exit?`,
`is the maximum residence the whole window?`), not in terms of the law, so S4 is unaffected; the
law's role was diagnostic.

### 3.3 Per-move acceptance, all parts (reproducibility record)

Format `[calls, calls with a valid proposal, accepted]`.

| move / spin | part A | part B | part C |
|---|---|---|---|
| `insert_remove/up` | 1999, 983, 11 | 3136, 1274, 113 | 3136, 1187, 96 |
| `insert_remove/dn` | 1999, 1012, 16 | 3136, 1192, 84 | 3136, 1242, 104 |
| `shift/up` | 1999, 783, 194 | 3136, 1645, 428 | 3136, 1462, 377 |
| `shift/dn` | 1999, 832, 242 | 3136, 1635, 344 | 3136, 1616, 370 |
| `complement/up` | 679, 679, 72 | 1055, 1055, 448 | 1010, 1010, 383 |
| `complement/dn` | 635, 635, 85 | 1025, 1025, 394 | 1068, 1068, 440 |
| `pair_complement/both` | 685, 685, 12 | 1056, 1056, 139 | 1058, 1058, 186 |
| `split_merge/up` | 1999, 1195, 135 | 3136, 1798, 265 | 3136, 1787, 239 |
| `split_merge/dn` | 1999, 1148, 139 | 3136, 1796, 222 | 3136, 1770, 208 |

Every M3 call has a valid proposal (the complement move always applies); M1/M2 have a valid
proposal roughly half the time here, which is the `k = 0` occupancy showing through. No move has
zero valid proposals on any part, and no `split_merge` call is inert — the same statement as §3.1,
seen from the acceptance counters.

---

## 4. Part C — return from the degenerate partner

64 chains initialised at `(empty, full)`, 50 sweeps each.

| quantity | value |
|---|---|
| reached joint-full | **44/64 = 68.75 %** (Wilson 95 % `[0.5661, 0.7877]`) |
| censored | 20/64 |
| first-hit histogram | `{1: 13, 2: 10, 3: 7, 4: 4, 5: 2, 7: 1, 8: 2, 9: 3, 10: 1, 22: 1}` |
| median first hit | 2.0 sweeps |
| mean of observed | 3.68 sweeps |
| pre-declared bar (§4.3) | ≥ 25 % |
| S4's half-bar | ≥ 50 % |

**Reading.** Both bars are cleared, by a wide margin: 68.75 % of chains reach joint-full inside 50
sweeps, with a median of 2. §4.2 pre-declared that hits should be **slower** than the idealised
`Geometric(1/3)` (mean 3) and "never faster in a systematic way"; the observed median of 2 with a
mean of 3.68 on the *uncensored* subset is consistent with that direction once censoring is
accounted for — the 20 censored chains are the slow tail, and dropping them can only make the
surviving mean look fast.

The raw part-C trajectories show why this works. Chain 0, for instance, is
`EF×1, FF×1, FE×1, FF×1, FE×1, MF×1, FF×1, EF×1, FM×1, MM×19, FM×2, EM×1, FM×5, MM×14`: the
degenerate corner `{FF, FE, EF, EE}` is cycled repeatedly and quickly, and joint-full is reached
through `FE → FF` (M3 variant `up`), whose exact ratio is 1. This is the structural fact S3
asserts, seen dynamically.

---

## 5. Censoring report (section 4: "do not automatically increase the run length")

| censored quantity | value | treatment |
|---|---|---|
| part A return | not censored (delay 2 sweeps) | reported |
| part B exits | 0 of 64 censored | — |
| part B re-entries | 33 of 64 censored at 50 sweeps | reported as censoring |
| part C first hits | 20 of 64 censored at 50 sweeps | reported as censoring; bars are met with the censoring counted against the arm |

No run was lengthened. The only statistic the censoring could flatter — part C's hit rate — is
computed with censored chains counted as failures, which is the conservative reading.

---

## 6. What section 4 establishes, and what it does not

**Establishes.**

1. Joint-full is **not a trap**: a chain placed in it leaves within 1–3 sweeps, 64 times out of 64,
   and the corrected one-sweep escape probability is 0.7779 with the exact closed form matching
   the data at χ² = 1.66 (4 dof).
2. Joint-full is **reachable from its degenerate partner**: 44/64 chains arrive within 50 sweeps,
   median 2, through a move whose exact acceptance ratio is 1.
3. The absence of joint-full in ordinary production trajectories is **not evidence of a mixing
   failure**: it is the section-3 weight, `P ≈ 1.0e-07`, and part A's clean 1990-sweep tail is the
   predicted behaviour.

**Does not establish.**

4. Nothing about equilibrium observables — these chains are not equilibrium samples, as §4 and the
   criteria document both require.
5. Nothing about the *rate* at which a thermalised chain finds joint-full, beyond the bound already
   in section 3 (`< 9.36e-05` at 95 %).
6. Nothing that repairs P6-H's C2 verdict. That verdict stays FAIL.

**One pre-declaration is falsified** (§3.1–3.2) and is reported as falsified rather than rewritten.
The falsification is confined to the diagnostic escape law; it does not enter any S-criterion.
