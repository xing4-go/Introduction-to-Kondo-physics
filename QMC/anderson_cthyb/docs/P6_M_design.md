# P6-M — pre-registration: independent validation point, exposure, budget and analysis plan

**Stage:** P6-M — independent validation of the frozen corrected criteria M1′ and M2′.
**Authority:** the P6-M authorization. One independent physical parameter point. No Tier-2, no P7, no
other Tier-1 point. Stop at the decision gate.
**Written and hashed before any chain is sampled.** Everything below that could be chosen with the
results in view is chosen here instead, and the pin is `--design-sha <sha256 of this file>`.

---

## 1. What this stage may and may not do

**May:** sample one point of the pre-registered Tier-1 trio at the frozen exposure, on both arms;
apply the frozen M1′/M2′ to it exactly; report.

**May not:** recalibrate M1′/M2′ on the new data; change any threshold; change the Hamiltonian,
bath, beta, grid, length proposal, sampler classes, exposure or seed list; sample a second point;
relabel any earlier verdict.

The whole point of the stage is that the criteria were **frozen before this data existed**
(`docs/P6_L2_revised_criteria.md` §6 names this stage as the thing that was owed). A threshold moved
after seeing these numbers would destroy the only property the stage is here to establish.

## 2. The point, and its verification against the frozen design

**Point: `x0_y6`, i.e. `(x, y) = (0.0, 6.0)`, i.e. `ε_d = 0`, `U = 6`, `Γ = 1`, `β = 10`,
`n_bath = 4`, `D = 10`.**

`docs/P6_L1_design.md` §4 fixes the Tier-1 point set and states it in a table. Quoted:

> | key | x | y | `ε_d` | `U` | `M_loc²` (ED) | `n_↑` (ED) | `D_occ` (ED) |
> | `x1_y6` | 1.0 | 6.0 | −6 | 6 | 0.293631054458 | 0.844643216 | 0.697827689 |
> | `x0_y6` | 0.0 | 6.0 | 0 | 6 | 0.293631054458 | 0.155356784 | 0.008541257 |
> | `x0_y1` | 0.0 | 1.0 | 0 | 1 | 0.489977323703 | 0.293438421 | 0.048449759 |

So `(0, 6)` **is** the pre-registered `x0_y6`, and `x = −ε_d/U` gives `ε_d = 0`. Its ED partner
value `M_loc²(0,6) = M_loc²(1,6) = 0.293631054458` is exact (particle–hole symmetry, verified to
`3.4e−14` in `docs/P6_L1_ed_oracle.json`).

**Is there a selection rule that would pick the other remaining point instead?** No. §3 of the same
document (A1) resolves the trio as `{(1,6), (0,6), (0,1)}` and §4 justifies *that trio* against a
rejected alternative; §12's ordering rule is a **cost** ordering of cells used to truncate scope,
and it is the authority's preferred candidate `(0, 6)` that it is applied to here. So the
authorization's preferred candidate and the frozen design agree, and this stage takes `x0_y6`.

**Is it previously unmeasured?** Yes, on both counts:

* `results/p6l1_x0_y6_*` does not exist — P6-L1's Branch B scope was the five remaining cells of
  `x1_y6`, and `x0_y6`/`x0_y1` were reported NOT EXECUTED (`docs/P6_L1_decision_report.md`).
* `x0_y6` is **not** among the P6-C/E1 five points, which are `{x0.25_y6, x0.5_y6, x1_y3, x1_y6,
  x0_y1}` (`results/p6_e1_*.npz`). So it is not in the calibration set of M1′/M2′ either — which is
  the property the stage needs, and the reason `x0_y1` is the weaker candidate: `x0_y1` **is** in the
  E1 set, so a non-production run at that point already exists.

**The character of the point, stated without reference to how easy it is to pass.** At `x0_y6` the
impurity is nearly empty (`D_occ = 0.0085` against `0.698` at the production point). The
double-occupancy sector is therefore visited about 1 % of the time, and a sampler that cannot
*propose* moves into the `full` sector will be exposed here in a way the production point does not
expose it: dropping the `full` sector entirely would move `M_loc² = n_↑ + n_↓ − 2 D_occ` by
`2 × 0.0085 = 0.017`, i.e. **5.8 %** of its own value — a defect far larger than any statistical
error at this exposure. P6-C/E2-F measured exactly this failure mode on arm C (0 of 4032 proposals
from the `full` sector) and arm D's `split_merge` was the fix. So the point is chosen because the
design names it, and it happens to be a **harder** test of the M4 move than the production point —
not an easier one.

## 3. A pre-sampling defect found in a frozen artifact, and the rule it forces

**`docs/P6_L1_ed_oracle.json` keys its `y = 6` entries with `x0_y6` and `x1_y6` exchanged.** The file
is internally consistent — each entry carries its own `x` and `eps_d` — and those fields contradict
the key names:

| dict key | its own `x` field | its own `eps_d` | `n_up` | `D_occ` | `M_loc²` |
|---|---|---|---|---|---|
| `tier1/x0_y6` | **1.0** | −6.0 | 0.844643216 | 0.697827689 | 0.293631054458 |
| `tier1/x1_y6` | **0.0** | −0.0 | 0.155356784 | 0.008541257 | 0.293631054458 |

Three independent things say the **content** is right and the **key** is wrong:

1. `docs/P6_L1_design.md` §4 gives `x1_y6 → ε_d = −6, n_↑ = 0.8446` and `x0_y6 → ε_d = 0,
   n_↑ = 0.1554`. That is the table quoted in §2 above.
2. `tools/p6l1_run.py` `POINTS = (("x1_y6", 1.0, 6.0), ("x0_y6", 0.0, 6.0), ("x0_y1", 0.0, 1.0))`,
   and `src/phase_scan.py::point_of` fixes `eps_d = -x*U`, so the runner's `x0_y6` is `ε_d = 0`.
3. The **executed** P6-L1 cells named `x1_y6` measured `n_up = 0.8497`, `D_occ = 0.7091` — the
   *full* impurity, matching the design table's `x1_y6` row and contradicting the oracle's
   `x1_y6` key.

**Why this had no effect on P6-L1, and would have had one here.** The only oracle field any frozen
gate consumes is `M_loc²` (`tools/p6l1_analyze.py` line 434, `m4`), and `M_loc²` is particle–hole
invariant, so the two entries are equal to `3.4e−14` and the exchange was invisible. But P6-M §6
requires a matched-ED comparison of `n_up`, `n_dn` and `D_occ` as well, and those differ by `0.689`
between the two entries.

**The rule, pre-declared.** The oracle is selected **by its own `x`/`eps_d` fields**, never by its
key. For `(0, 6)` that is the entry with `x = 0.0`, `eps_d = 0.0`:

```
M_loc² = 0.29363105445795123
n_up   = 0.15535678378395473
n_dn   = 0.1553567837839579
D_occ  = 0.00854125655498071
chi_loc = 0.20869259671198703
```

The defect is **reported, not repaired**: `docs/P6_L1_ed_oracle.json` is a frozen artifact and this
stage does not edit it (and may not — "Do not modify historical criteria"). It is recorded here
because the next stage to consume that file by key would be wrong by 0.689 in `D_occ`.

## 4. Sampling configuration

| quantity | value | source |
|---|---|---|
| point | `x0_y6` = `(0.0, 6.0)` | §2 |
| rung | `n_tau = 128` | authorization §3 |
| arms | `D` (`SplitMergeSampler`, `M1_REPEATS = 3`) and `E` (`ArmE`, `M1_REPEATS = 1` + M4) | authorization §3; `config/p6l1_tier1.json` through `tools/p6_e2_run.ARMS` |
| chains per arm | 12 | authorization §3 |
| seeds | `101 … 112` | frozen list; independent chains, never one chain run longer (P6-J S5′) |
| `beta` | 10.0 | frozen |
| `gamma`, `D`, `n_bath`, `amplitude`, `p_complement` | 1.0, 10.0, 4, 2.0, 1.0 | frozen |
| `n_therm`, `n_meas`, `measure_every` | 3000, 16000, 1 → **19 000 sweeps per chain** | frozen exposure |
| rng | `numpy.random.PCG64(SeedSequence(seed).spawn(n))` | frozen; `RandomState`/`seed` refused |

**Cells:** 2 — `x0_y6_ntau128_D`, `x0_y6_ntau128_E`. **24 chains, 456 000 sweeps.**

`config/p6m_validation.json` restates these numbers and is hashed into every sidecar. Its `x`/`y`
fields are carried only because `tools/p5_run.config_from_json` requires them; the point actually
sampled comes from the pre-registered `POINTS` tuple in the driver, not from the config.

**Sampler code is not modified.** The sampling path is the frozen `tools/p6l1_run.py::run_cell`,
called through `tools/p6m_run.py`, which changes **only** the provenance constants (which config,
which ledger, which pre-checkpoint manifest, which design document the sidecars point at). The
driver's own sha256 and the `src/` source digest are recorded in every P6-M sidecar, so a reader can
verify that the sampler that produced P6-M's chains is the sampler that produced P6-L1's.

**Anchor precondition — inapplicable here, and what replaces it.** P6-L1 §8 required chain 0 and
chain 1 of the anchor cells to reproduce `results/p6g_ladder_armD_ntau{64,128}.npz` and
`results/p6h_arm_e_ntau128.npz` **bitwise**. Those accepted arrays exist only at `x1_y6`, so there is
nothing at `x0_y6` to reproduce bitwise and the check cannot be run at the new point. What is
available instead, and is stronger for this purpose:

* the **L1-pH exact check**: `M_loc²(0,6)` must equal `M_loc²(1,6)` within the two points' own
  statistics. This compares **two independently sampled points** and is the class of check P6-C/E1
  showed is the only one that catches a per-point defect. It is reported separately from M1′/M2′,
  exactly as P6-L1 §9 (A7) requires.
* the frozen `tools/p6l1_run.py` hash and the `src/` source digest, recorded in the P6-M sidecars and
  comparable to the P6-L1 sidecars'.

## 5. Budget: the applicable record, the projection, and the stop rule

**The applicable frozen budget is the Tier-1 record, `15 948 s` (4.430 h) single-core**, and the
consumed part is P6-L1's `2 823.191 s`, recorded in `results/p6l1_run_ledger.json`. The **unspent
remainder is 13 125 s (3.646 h)**, and that remainder is this stage's budget:

```
P6M_BUDGET_SECONDS = 15948.0 - 2823.191 = 13124.809
```

**The projection, from P6-L1's own measured rates rather than the contaminated probe.** P6-L1's
`§12` budget rule was applied as written and produced a projection of 9.72 h; the run then took
2 823 s for six cells. The rule's input was a single probe chain inside a warm-up transient that
decayed 9.71 → 6.41 → 2.78 → 2.00 ms/sweep, and P6-L1 reported it as an instrument artifact
(`docs/P6_L1_decision_report.md`). The defensible basis is therefore the **settled measured median
per (arm, rung)** from the 72 completed chains of the same rung:

| arm | median ms/sweep at `n_tau = 128` | chains |
|---|---|---|
| D | 2.492 | 12 |
| E | 1.769 | 12 |

Projection for 2 cells × 12 chains × 19 000 sweeps:

```
12 × 19000 × (2.492 + 1.769) e-3 s = 971.5 s = 16.2 min
```

That is **7.4 %** of the unspent remainder and **6.1 %** of the original record. The projection is a
projection; the measured value is what the ledger will hold.

**The stop rule, pre-declared and binary.** Before every cell, the cumulative CPU in
`results/p6m_run_ledger.json` is compared with `P6M_BUDGET_SECONDS`; the run stops if the budget is
already reached, so the budget can be overshot by at most the one cell in flight. In addition:

* every chain's `ms_per_sweep` is recorded, and if any cell's measured cost exceeds **3×** its
  projection the run **stops before the next cell** and the excess is reported as a finding. This is
  the P6-L1 lesson stated as a rule rather than a post-mortem: a cost instrument that has not been
  checked against completed work is not an instrument.
* if the two cells cannot both be completed inside the budget, the cells are ordered `D` then `E`
  and the shortfall is reported **NOT EXECUTED**, never PASS and never FAIL.

## 6. Analysis plan, fixed here

1. **Reconstruct, then apply.** M1′ and M2′ are applied by `tools/p6m_validate.py`, which imports
   the *frozen* `m1_prime` and `m2_prime` from `tools/p6l2_readjudicate.py` and passes them this
   point's chains. No constant in them is retyped, and none is changed. `C_MAX_CHAIN = 3.0781`,
   `Z_POOL_CRIT = 2.4977`, `REL_SD_CERTIFY_MAX = 0.15`, `ALPHA_CELL = 0.05`, `boot = 300`.
2. **Legacy gates for comparability.** M1–M7 are also computed by the **frozen**
   `tools/p6l1_analyze.py`, so that the new point can be read against the P6-L1 record on the
   record's own terms. M1 and M2 will fail or pass there for the reasons P6-L2 diagnosed; that is
   expected and is reported as the demonstration of the defect, not as a result about the point.
3. **Power, stated.** One point at one rung gives 12 chains per arm and 24 tests per cell. A single
   point cannot estimate a population false-rejection rate. What it *can* do is falsify: a small
   p-value at a point not used for calibration is evidence the criterion is mis-sized. A pass is
   **not** evidence that the size is 0.05 — at `α = 0.05` the probability of seeing no rejection in
   one independent cell is 0.95 even if the criterion is perfectly sized, and the power of this
   design to detect a size of 0.20 instead of 0.05 is only ≈ 0.18. That arithmetic is reported with
   the result.
4. **Physical checks** (authorization §6): spin symmetry, the `l_single = l_up + l_dn − 2 l_up_dn`
   identity, independent-chain agreement, sector exploration and residence, matched-ED comparison on
   `M_loc²` **and** on `n_up`, `n_dn`, `D_occ` (selected by the rule of §3), arm D vs arm E, and the
   L1-pH cross-point equality. ED agreement is **not** taken as sufficient evidence of convergence.
5. **A failure is preserved.** If a check fails, the first divergent intermediate quantity is
   identified and reported; nothing is re-run to make it pass and no threshold is touched.

## 7. Ordering and the hash pin

1. This document written and hashed; `config/p6m_validation.json` written.
2. `tools/p6m_checkpoint.py --pre`: verify the P5 baseline, the P6-L1 and P6-L2 manifests, pin the
   frozen P6-L2 revised criteria, assert the preserved FAIL/INCONCLUSIVE verdicts, write
   `results/p6m_provenance.json`.
3. Sample the two cells, at most two workers, `--design-sha <sha256 of this file>`.
4. Analysis, deliverables, decision report, end-of-stage checkpoint (v1/v2), then **STOP**.

The pin is the sha256 of **this** file, passed explicitly on every sampling invocation.
