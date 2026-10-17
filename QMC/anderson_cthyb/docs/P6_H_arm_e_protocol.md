# P6-H Task 2 — the Arm E protocol

**Written before Arm E was sampled.** Where this document states a projection it is labelled as one;
every number that describes the *construction* is a mechanical fact read from the source, and every
number that describes the *reference* is read from an already-frozen artifact
(`results/p6g_ladder_armD.json`, rung `n_tau = 128`).

The acceptance criteria Arm E is judged by are **not** in this file. They are in
`docs/P6_H_criteria.md`, which was written and hashed before any sampling, and whose SHA-256 is
recorded in `results/p6h_arm_e.json` under `criteria_sha256`.

---

## 1. The physical point (unchanged from P5)

| quantity | value | source |
|---|---|---|
| `(x, y)` | `(1.0, 6.0)` | the authorization; P5 production point |
| `eps_d` | `-6.0` | `eps_d = -x·y` (spec §1.2), `y = U` with `Gamma = 1` |
| `U` | `6.0` | `U = y` |
| `Gamma` | `1.0` | energy unit (spec §1.1) |
| `D` | `10.0` | `config/p5_coarse.json` |
| `n_bath` | `4` | `config/p5_coarse.json` |
| `beta` | `10.0` | `config/p5_coarse.json` |
| `n_tau` | **`128`** (`h = 0.078125`) | the authorization; the P6-G ladder rung |
| `seeds` | `(101, 102)` | P5 production |
| `n_therm` | `3000` per chain | P5 production |
| `n_meas` | `16000` per chain, `measure_every = 1` | P5 production |
| `amplitude` | `2.0` | `config/p5_coarse.json` |
| `p_complement` | `1.0` | `config/p5_coarse.json` |

**No physical parameter changes.** `n_tau` is the only deviation from `config/p5_coarse.json`, and it
is a *lattice* parameter, not a Hamiltonian parameter: the same `U`, `eps_d`, `Gamma`, `D`, `n_bath`
and `beta` are used, and `phase_scan.point_of` builds the identical `(eps_k, V_k)` bath. The criterion
C5 comparison to the ED oracle is therefore a lattice-versus-continuum comparison in `tau` and nothing
else, which is the property P6-G established as G2.

`n_tau = 128` is chosen because it is the rung P6-G already measured for arm D, so the comparison of
Task 3 is a **controlled pair at one lattice**, not two lattices. Using `n_tau = 64` would have
confounded the arm difference with the ≈ +4.5 % lattice bias P6-G resolved at 7.0σ.

---

## 2. What Arm E is — the one-line difference from Arm D

```python
class ArmE(SplitMergeSampler):
    M1_REPEATS = 1
```

That is the entire delta. `SplitMergeSampler` (`tools/p6_e2f_updates.py:199`) is arm D and carries
`M1_REPEATS = 3` as a **class attribute**; its `sweep` reads `self.M1_REPEATS`, so a subclass
overriding that single attribute is production's sweep with the M4 kernel appended, and nothing else.

### 2.1 Why it is inherited rather than re-implemented

Arm E adds **no move code**. The M4 `split_merge` kernel, its `BRANCH = 1/2` proposal split, its
conjugate-insertion geometry, its `log_q_forward`/`log_q_reverse` bookkeeping and its dedicated
`m4_up`/`m4_dn` RNG substreams are the *same function objects* E2-F verified. A re-implemented
`sweep` would be new code that E2-F did not verify, so the construction is deliberately the
degenerate one.

### 2.2 The mechanical proof (criterion C1(a))

`source_diff_check()` (`tools/p6h_arm_e.py`) asserts three things without inspecting anything by eye,
and its verbatim output is:

```json
{"all_methods_inherited_unchanged": true,
 "arm_d_m1_repeats": 3,
 "arm_e_m1_repeats": 1,
 "arm_e_own_class_attributes": ["M1_REPEATS"],
 "arm_e_redefines_anything_besides_m1_repeats": false,
 "shared_sweep_source_sha256": "437e5708c0312156a6d216130234d03ba4986ab55884828b5006dbb3375f8b63",
 "unexpected_extra_attributes": {},
 "verdict": "Arm E differs from arm D by M1_REPEATS alone"}
```

`inherited_methods_are_the_parent_function_objects` records, for each of `sweep`, `__init__`,
`_reset_counters`, `_do`, `run` and `measure`, both `defined_on_ArmE: false` and
`same_function_object_as_parent: true`. The `shared_sweep_source_sha256` is recorded here so that a
later edit to the shared kernel changes this document's claim rather than silently invalidating it.

`unexpected_extra_attributes` is empty: `ArmE.__dict__` contains `M1_REPEATS` and the dunders, and
nothing else.

---

## 3. The sweep, decomposed

`SplitMergeSampler.sweep` (`tools/p6_e2f_updates.py:248-266`), which Arm E inherits byte-for-byte:

```
for spin in SPINS:
    for _ in range(self.M1_REPEATS):          # Arm E: 1, arm D: 3
        self._do(self.m1, spin, rng["m1_"+spin])       # M1 insert_remove
for spin in SPINS:
    self._do(self.m2, spin, rng["m2_"+spin])           # M2 shift
if p_complement > 0 and rng["sweep"].random() < p_complement:
    which = choice(("up", "dn", "both"))               # M3 complement variant
    self._do(self.m3_pair if which == "both" else self.m3, which, rng["sweep"])
for spin in SPINS:
    self._do(self.m4, spin, rng["m4_"+spin])           # M4 split_merge  (appended last)
```

M4 is placed **last** so that everything preceding it in the sweep is byte-identical to arm C's; its
only effect is the configuration it hands to the next sweep.

With `p_complement = 1.0` the M3 branch fires every sweep (`Generator.random()` returns on `[0, 1)`,
so the test is never false), which the arm D reference independently confirms: its three M3 counters
sum to `5272 + 5312 + 5415 = 15999` over 16000 sweeps, not to a fraction of that.

### 3.1 Attempts per sweep, and what "scored proposal" means

| move | arm E attempts/sweep | arm D attempts/sweep |
|---|---|---|
| M1 `insert_remove` | 2 (×1 per spin) | 6 (×3 per spin) |
| M2 `shift` | 2 | 2 |
| M3 `complement` | 1 | 1 |
| M4 `split_merge` | 2 | 2 |
| **total** | **7** | **11** |

The M3 count is 1 and not 0 because the complement move is *always applicable*: it is one `_do` call,
so it increments `attempted` and `proposed` once per sweep. That is also why it appears in the
efficiency denominator below — it costs a `log_rho` call like any other move, even though its
acceptance ratio is trivially one.

**Definition.** A *scored proposal* is one `_do` call that reaches `WeightModel.log_rho`, because
`Sampler._do` (`src/sampler.py:342-358`) returns **before** computing the determinant when
`step.valid` is false. The count therefore equals `sum(proposed)` over all `(move, spin)` rows of the
acceptance counters — a *measured* quantity, not a structural assumption. `attempted - proposed` is
the void mass (M1 and M2 at this point have 50 % and 57 % void mass respectively, so the distinction
is large and material).

This is what makes the C7 efficiency metric `eta = N_eff(M_loc^2) / scored proposals`
**session-independent**: both factors are counted, not timed.

---

## 4. Random numbers

`Sampler` spawns one substream per move and one for the accept/reject draws from
`SeedSequence(seed)` — `_STREAMS = ("m1_up", "m1_dn", "m2_up", "m2_dn", "sweep", "accept")`.
`SplitMergeSampler.__init__` re-spawns `len(_STREAMS) + len(_EXTRA_STREAMS)` children from the *same
root* and attaches the two new ones to `m4_up`/`m4_dn`. `SeedSequence.spawn` is pure — it does not
advance the parent — so the M1/M2/M3 substreams are reproduced byte for byte and Arm E's M1, M2 and
M3 draws are the **same sequence** arm D's would be for the same seed. The arm difference is confined
to the number of M1 repeats and the added M4 draws.

**The shared seeds do not pair the arms measurement by measurement.** With `M1_REPEATS` differing,
the two chains consume different numbers of draws per sweep and the configurations diverge
immediately. P6-G measured the analogous C/D pairing to be uncorrelated. The Task 3 comparison
therefore treats the arms as independent and *measures* the correlation rather than assuming either
way.

No `numpy.random.seed` and no legacy `RandomState` appears anywhere in `src/` (project rule).

---

## 5. Capture and output discipline

Sampler construction is `p6_e2_run.capture_arm("E", point, config)`, which builds `cls(model, grid,
lengths, config.amplitude, seed=int(seed), p_complement=config.p_complement)` and runs
`n_therm=3000`, `n_meas=16000`, `measure_every=1` — the same code path every arm has used, so there
is no second implementation of the physics.

The P6-G failure mode was a tool that wrote nothing until its whole analysis succeeded, and lost
111 s of sampler wall-clock to a crash *after* sampling. Here `_save_raw` writes the raw arrays and
the provenance record and `fsync`s them **the moment sampling returns, before any diagnostic reads
them**:

* `results/p6h_arm_e_ntau128.npz` — per chain, the raw channels
  `k_up, k_dn, l_up, l_dn, l_up_dn, l_single, sign` (the full measurement record; every observable
  below is a function of these, so nothing is lost by not storing derived series).
* `results/p6h_arm_e.json` — the provenance record: point, lattice, `h`, `gamma`, `D`, `n_bath`,
  `amplitude`, `p_complement`, seeds, `n_therm`, `n_meas`, `measure_every`, `n_chains`,
  `m1_repeats`, `sampler_class`, wall and cpu seconds, the per-chain acceptance counters, order
  histograms and negative-sign counts, the `source_diff` record of §2.2, and `criteria_sha256`.

`--dry-run-from-stored` replays the saved arrays through the same analysis, so a diagnostic bug costs
no sampler time.

---

## 6. The Arm D reference, and its compatibility check

Arm D at `n_tau = 128` already exists from P6-G. It is reused **iff every configuration field
matches**; a silent extra reference run would have cost wall-clock that the authorization does not
grant. The check is field by field:

| field | Arm E | Arm D reference | match |
|---|---|---|---|
| `point` | `(1.0, 6.0)` | `(1.0, 6.0)` | ✓ |
| `beta` | `10.0` | `10.0` | ✓ |
| `n_tau` | `128` | `128` | ✓ |
| `h` | `0.078125` | `0.078125` | ✓ |
| `gamma` | `1.0` | `1.0` | ✓ |
| `D` | `10.0` | `10.0` | ✓ |
| `n_bath` | `4` | `4` | ✓ |
| `n_chains` | `2` | `2` | ✓ |
| `seeds` | `(101, 102)` | `(101, 102)` | ✓ |
| `n_therm` | `3000` | `3000` | ✓ |
| `n_meas` per chain | `16000` | `16000` | ✓ |
| `measure_every` | `1` | `1` | ✓ |
| `amplitude` | `2.0` | *(not recorded)* | pinned by §6.1 |
| `p_complement` | `1.0` | *(not recorded)* | pinned by §6.1 |
| `sampler_class` | `ArmE` | arm D (`SplitMergeSampler`) | intended difference |
| `M1_REPEATS` | `1` | `3` | intended difference |

### 6.1 The two fields the reference does not record

The ladder's acquisition record has no `amplitude` or `p_complement` key. They are not *different* —
they are **absent**, and the distinction matters. They are pinned by construction rather than
assumed:

1. `results/p6_e2_armD_x1_y6.json` records `config.amplitude = 2.0` and `config.p_complement = 1.0`
   for arm D at this point.
2. `p6g_ladder.py` builds arm D from a **single** `cfg = p5_run.config_from_json("config/
   p5_coarse.json")` and varies only `n_tau` across rungs; the E2-F registration of arm D fixes the
   `n_tau=64` rung, and P6-G's `n_tau = 64` rung reproduces `results/p6_e2_armD_x1_y6.npz`
   **bitwise** on all 14 channels.
3. `amplitude` scales the length proposal and `p_complement` gates the M3 branch. Either differing
   would break that bitwise equality, and the M3 counters of §3 confirm `p_complement = 1.0`
   arithmetically (`5272 + 5312 + 5415 = 15999`).

So the two unrecorded fields are pinned by a chain of evidence, not by an assumption, and the
compatibility verdict is **compatible**.

### 6.2 The reference numbers Task 3 will compare against

Pooled over the two chains, from `results/p6g_ladder_armD.json` rung `n_tau = 128`:

| observable | estimate | error | `N_eff` |
|---|---|---|---|
| `M_loc^2` | 0.292842 | 0.004405 | 3210 |
| `n_up` | 0.848313 | 0.007699 | 858 |
| `n_dn` | 0.844836 | 0.007960 | 1048 |
| `D_occ` | 0.700154 | 0.004407 | 3228 |

`delta_vs_ED = -0.000790` on `M_loc^2`; `n_negative_sign = 0`; acceptance counters and sector
statistics as recorded in the same file.

---

## 7. What Arm E is *not*

* Not a new physical point. No `x` or `y` moves; no scan.
* Not a Hamiltonian change. `U`, `eps_d`, `Gamma`, `D`, `n_bath` and the bath arrays are untouched;
  `src/` is frozen and is not imported from in any modified form.
* Not a sweep-count increase. `n_therm`, `n_meas` and `measure_every` are P5 production values. If
  Arm E fails a criterion, the remedy is *not* more sweeps — see the criteria document.
* Not a change to any historical artifact. The verification re-run in `tools/p6h_verify_kernel.py`
  **imports** the E2-F check functions rather than running `tools/p6_e2f_verify.py` as a CLI, because
  that CLI unconditionally rewrites `results/p6_e2f_verify.json` and `docs/P6_E2F_verification.md`,
  both frozen. The P6-H tool hashes both before and after to demonstrate they were not touched.

---

## 8. Budget

The authorization allows **≤ 900 s** of additional sampler wall-clock, with ≤ 2 concurrent workers
(the two chains).

Projection from the arm D reference: `acquisition.cpu_seconds = 58.08` for 11 attempts/sweep, so Arm
E's 7 attempts/sweep projects to `58.08 × 7/11 ≈ 37 s`, and the scored-proposal ratio
(`3.98/5.98` estimated) gives `≈ 39 s`. The two routes agree: **≈ 38 s, against a 900 s budget**.
The budget is not a binding constraint, and its non-bindingness is recorded here *before* the run so
that a later overrun cannot be explained away as having been expected.

Wall-clock is reported but never compared across sessions: P6-C/E2 measured identical code varying
by **1.46×** between sessions, which is why C7's primary metric is the proposal-counted `eta` of §3.1
and the wall-clock is a secondary number with a same-session calibration.
