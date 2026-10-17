# P3-R stage report — CT-HYB sampler ergodicity recovery

Date: 2026-10-11.  Scope: the P3-R authorization (§§1–5).  Environment: Python 3.13.9,
numpy 2.3.5, scipy 1.16.3, Windows 11.  **Git is not available** (`Is a git repository: false`),
so no commit was made or attempted.  Nothing outside `anderson_cthyb/` was touched.

**Decision: BLOCKED.**  Production code was frozen and **not modified** (§1).  The measured
divergence is isolated to a *measure-factor convention*, and the two independent arguments I
can build point in opposite directions; per the protocol that is a STOP, not a patch.

---

## 1. Files created or modified

| File | Status | Purpose |
| --- | --- | --- |
| `docs/P3R_frozen_hashes.txt` | created | sha256 of every `src/*.py` and `tests/*.py` before any work |
| `docs/P3R_failing_output.txt` | created | saved output of the failing reproducer (exit 1) |
| `docs/P3R_graph_analysis.py` | created (§§2–5) | 4096-state enumeration, transition matrices, SCC/reachability, per-move DB |
| `docs/P3R_target_id.py` | created (§5) | which of four candidate targets the moves are stationary for |
| `docs/P3R_lattice_limit.py` | created, then **corrected** | convergence of three lattice weightings against the ED oracle |
| `docs/P3R_sampler_target.py` | created | empirical histogram vs the three candidate targets |
| `docs/P3R_ergodicity.py` | created (§4) | acceptance rates, visited-set growth, multi-start union |
| `docs/P3R_stage_report.md` | created | this report |
| `src/**`, `tests/**` | **UNCHANGED** | frozen per §1 |

The only corrected file is a *diagnostic* of mine: `P3R_lattice_limit.py` read
`np.linalg.slogdet(mat)[0]`, which in numpy 2.x returns the **sign**, not the log-abs-determinant.
This is the exact trap already recorded in `tools/p3_reference.py` (P2 finding F7's neighbourhood)
and in `docs/P3_stage_report.md`.  It is fixed to use `determinant.det_with_sign`.  No production
file was involved.

## 2. Mathematical formulas implemented

Nothing new in `src/`.  The scripts re-derive and check:

* the sampler's target, as a *probability*: `pi(C) ∝ rho(C) * h**(2k)` with
  `rho = w / (k_up! k_dn!)`, `k = k_up + k_dn`, `h = beta/n_tau`;
* the density-vs-probability conversion for an insertion step:
  `q_prob = q_density * h*h` (insert only; removal, shift and complement are already
  probabilities) — the trap the P3-R protocol names explicitly;
* the composed sweep operator
  `S = M1_up M1_dn M2_up M2_dn [(1-p) I + p (M3_up+M3_dn+M3_both)/3]`;
* the exhaustive lattice Boltzmann sums
  `A: Σ w`, `B: Σ w h**(2k)`, `C: Σ (w/k!) h**(2k)` over all `4**n_tau` configurations.

## 3. Tests executed

No project test was added, deleted, disabled, skipped or weakened.  The scripts are standalone
diagnostics (`python -I docs/P3R_*.py`), each inside the 5-minute diagnostic ceiling.

| Check | Result |
| --- | --- |
| mask round-trip `mask_of(spin_from_mask(m)) == m` | all 64 masks OK |
| `Σ model.weight` vs vectorised route, all 4096 configs | max relative difference **3.656e-15** |
| sweep matrix row sums | 1.0 to 1e-12, `nnz = 3373540` (20.1% dense) |
| strongly connected components of the sweep operator | **1**, containing all 4096 states |
| closed communicating classes | **1** |
| reachable from the empty configuration | **4096 / 4096** |
| reachable up-masks / dn-masks | 64 / 64 and 64 / 64 |
| sign of every weight on the enumerable space | **+1** (no negative weight anywhere) |
| multi-start reachability (8 chains × 5000 sweeps) | union **817 / 4096**, still growing |
| `sha256sum -c docs/P3R_frozen_hashes.txt` | **29 / 29 OK** — sources byte-identical to the §1 freeze |
| full suite on the frozen tree | **`310 passed, 1 skipped in 248.91 s`** (exit 0) |

## 4. Numerical results and uncertainties

### 4.1 §2 — the configuration space is complete

All **4096** configurations of the `n_tau = 6` lattice have **weight > 0**
(`Σ w = 6.043557658637e+02`).  **1695** wind (a segment crosses `beta`).  No configuration is
excluded on validity grounds.  So the state space is the full `64 × 64`, and nothing is
missing from it.

### 4.2 §4 — the 625 is NOT a closed communicating class (this retracts a P4 claim)

The composed sweep operator is a **single strongly connected component containing all 4096
states**, `nnz = 3373540` (20% of all entries strictly positive), with every row summing to 1.
A chain with that transition matrix cannot be confined to 625 states.  Measured on the running
chain (`docs/P3R_ergodicity.py`):

* acceptance rates, `seed=5`, `p_complement=1.0`:

| move | spin | attempted | proposed | accepted | void | rate |
| --- | --- | --- | --- | --- | --- | --- |
| insert_remove | up | 39999 | 12944 | 3900 | **27055** | 0.3013 |
| insert_remove | dn | 39999 | 12827 | 3766 | **27172** | 0.2936 |
| shift | up | 39999 | 7286 | 2231 | **32713** | 0.3062 |
| shift | dn | 39999 | 7350 | 2236 | **32649** | 0.3042 |
| complement | up | 13326 | 13326 | 680 | 0 | **0.0510** |
| complement | dn | 13245 | 13245 | 676 | 0 | **0.0510** |
| pair_complement | both | 13428 | 13428 | 13428 | 0 | **1.0000** |

* visited-set growth: `5000:204  10000:314  15000:381  20000:440  25000:480  30000:523
  35000:568  40000:625` — **still climbing at the end, no plateau**;
* eight independent chains started from eight *different* configurations each reach **12–40
  states outside** the seed run's 625; the union is **817 / 4096**.

**Conclusion:** the reachable set is the full 4096 (exact graph) and the 625 is an
occupancy/mixing effect, not an invariant.  The `625 = 25²` factorisation hypothesis is
**false** — the reachable up-mask set is 64/64 and the set does not factorise into 25 × 25
because there is nothing excluded.  The claim in `docs/P4_stage_report.md` and
`docs/MORNING_REPORT.md` that the chain "is not irreducible" is **withdrawn**.

The two `complement` rates are worth recording: single-spin complement is accepted only 5.1% of
the time while `pair_complement` is accepted 100% of the time.  Both are consistent with the
weights at this parameter point, but the asymmetry is large and is flagged for the next session.

### 4.3 §5 — detailed balance: the chain targets `C`, not `A`

Against candidate targets, `max |π(C)P(C→C') − π(C')P(C'→C)|` over every positive edge:

| move | `A: w` | `B: w·h^{2k}` | `C: (w/k!)·h^{2k}` | `w/k!` |
| --- | --- | --- | --- | --- |
| m1_up / m1_dn | 1.801e-03 | 5.293e-05 | **5.421e-20** | 1.865e-03 |
| m2_up / m2_dn | 4.619e-05 | 4.6e-05 | **2e-20** | 4.6e-05 |
| m3_up / m3_dn | 1.655e-03 | 1.7e-03 | **2e-20** | 1.7e-03 |
| m3_both | 2.030e-16 | 2.0e-16 | **2e-20** | 2.0e-16 |

The sampler is **exactly stationary for `C = (w/(k_up! k_dn!))·h**(2k)`** — machine precision, for
every move.  M2, M3 and M3b preserve `k`, so `ρ'/ρ = w'/w` and they cannot distinguish B from C;
M1 is the discriminating move, and it selects C over A and B by 15 orders of magnitude.

Confirmed on the *running* chain (`docs/P3R_sampler_target.py`, 40000 measurements after 3000
thermalisation sweeps, `seed=5`):

| candidate | exact `n_up` | exact `D_occ` | `max|Δp|` | `Σ|Δp|` | `D_occ` deviation |
| --- | --- | --- | --- | --- | --- |
| A: `w` | 0.500000 | 0.057484 | 6.128e-02 | 2.499e-01 | **−21.51 σ** |
| B: `w·h^{2k}` | 0.500000 | 0.043136 | 4.672e-03 | 7.617e-02 | −2.67 σ |
| C: `(w/k!)·h^{2k}` | 0.500000 | 0.040775 | 9.863e-03 | 7.433e-02 | **+0.43 σ** |
| sampler (measured) | 0.493454 ± 0.003197 | 0.041104 ± 0.000761 | — | — | — |

**The sampler reproduces its own documented target C**, at `+0.43σ` on `D_occ`, and misses the
bare Boltzmann sum `A` by `−21.5σ`.  The 40000-sample histogram cannot separate B from C (both
are within a few σ of the measured `max|Δp|`), so the exact DB audit above is the binding
evidence, not the histogram.

### 4.4 The convergence test, corrected

`docs/P4_repro_blocked.py` compares the sampler to `A`.  Per §4.3 that is the **wrong
reference**: A is not the sampler's target.  Re-running the convergence study after fixing the
`slogdet` bug (`docs/P3R_lattice_limit.py`), `beta = 5, D = 10, Gamma = 1, eps_d = -1, U = 2,
N_b = 4`, with the independent ED oracle as reference:

| `n_tau` | `h` | A: `w` | B: `w·h^{2k}` | C: `(w/k!)h^{2k}` |
| --- | --- | --- | --- | --- |
| 4 | 1.2500 | 0.013542 | 0.019057 | 0.018887 |
| 5 | 1.0000 | 0.031697 | 0.031697 | 0.030779 |
| 6 | 0.8333 | 0.057484 | 0.043136 | 0.040775 |
| 7 | 0.7143 | 0.085923 | 0.052535 | 0.048267 |
| 8 | 0.6250 | 0.112708 | 0.060053 | 0.053680 |
| 9 | 0.5556 | 0.135577 | 0.066065 | 0.057570 |
| 10 | 0.5000 | 0.153999 | 0.070917 | 0.060378 |
| 11 | 0.4545 | 0.168386 | 0.074882 | 0.062421 |
| 12 | 0.4167 | 0.179481 | 0.078164 | 0.063918 |
| **ED (exact)** | 0 | **0.109633153** | | |

`n_up = 0.500000` exactly at every `n_tau` for all three (particle–hole protected at
`eps_d = -U/2`, so it carries no information).

Deficit `ED − X`: A passes *through* the ED value near `n_tau ≈ 7.5` and then diverges upward
(−0.0031 at 8, −0.0699 at 12), so **A does not converge to ED at all** and is eliminated.
B and C both approach ED from below, B with a steeper apparent power than C.

**That last observation was withdrawn after the partition-function test (§4.5).**  An exponent
fitted to three points of a series that has not entered its convergence regime is not evidence,
and §4.5 shows that at `beta = 5` none of these series is anywhere near convergence at
`n_tau <= 12`.  The `D_occ` table is therefore *uninformative about B vs C*, not weakly
favourable to B.  It is retained only to document that A is eliminated.

### 4.5 The scalar partition-function test — run, and it does not discriminate

`docs/P3R_partition_test.py` and `docs/P3R_partition_by_k.py` compare the lattice sums against
the exact scalar `Z/Z_bath`, computed from the ED Hamiltonian (`2**10 = 1024` Fock space for
`N_b = 4`).  This shares no convention with the sampler and has no cancellation to hide behind.

**First, a genuine correctness result.**  The ED oracle reproduces the non-interacting
partition function from the eigenvalues of the *hybridised* `(N_b+1) x (N_b+1)` single-particle
matrix: `Z_ED(U=0)/Z_SP = 1.000000000000` to twelve digits.  (An earlier version of this script
compared against the *bare* `eps_k` and `eps_d` and produced a spurious ratio of 292.008; that
was my error, not the oracle's.)

**Second, the normalisation is pinned down.**  The `k = 0` sector of the lattice sum equals
`Z_at = 2.988263182e+02` **exactly**, and is constant in `n_tau`.  The four `k = 0`
configurations are the four atomic states with unnormalised Boltzmann weights
`1, e^{beta}, e^{beta}, 1`.  So the weight is *not* divided by `Z_at`, and the correct target of
the lattice sum is `Z/Z_bath = 1.011e+05`.

**Third — and this is the finding — no candidate is close to that target, and the gap widens.**
Per expansion order `k`, `sum w h**(2k)` (candidate B), `beta = 5, U = 2`:

| `n_tau` | `k=0` | `k=1` | `k=2` | `k=3` | total | total/T |
| --- | --- | --- | --- | --- | --- | --- |
| 4 | 2.988e+02 | 3.436e+01 | 4.329e+00 | 1.475e-01 | 3.377e+02 | 0.0033 |
| 6 | 2.988e+02 | 1.411e+02 | 3.955e+01 | 5.987e+00 | 4.860e+02 | 0.0048 |
| 8 | 2.988e+02 | 2.757e+02 | 1.294e+02 | 3.625e+01 | 7.473e+02 | 0.0074 |

with `T = Z/Z_bath = 1.011e+05`.  The `k=0` term is fixed; every `k >= 1` term **grows** with
`n_tau`; the total climbs by a nearly constant `~1.2x` per step and at `n_tau = 12` has reached
only `1.6e+03`, i.e. `1.6%` of the target.  The `k>=1` sum has to reach `~340x` the `k=0` term
and at `n_tau = 12` it has reached `4.3x`.  The same holds at `U = 0`, where the target is
independently known to be `6.519e+06` from the single-particle spectrum.

**Conclusion: the lattice expansion at `beta = 5` is not in its convergence regime anywhere in
the enumerable range, for any of the three weightings.**  A `1/(k_up! k_dn!)` is an `O(1)`
weight *between* `k`-sectors, so discriminating B from C requires the higher sectors to be
correct, which requires them to be converged — and they are not.  This is the strongest
statement the overnight run can make: **the question is not merely unresolved, it is
unresolvable by lattice summation at `n_tau <= 12` and `beta = 5`.**  Reaching the regime needs
much larger `n_tau` (extrapolating the `1.2x`-per-step growth suggests `n_tau ~ 30+`), which the
`4**n_tau` enumeration and the 4 GB ceiling forbid.

## 5. Known limitations, and the first divergence

**The first divergence is a measure-factor convention, and it is not resolved.**

`local_weight.py` carries `w` and the sampler applies `rho = w / (k_up! k_dn!)` on top of it,
exactly as spec (5.2) prescribes.  The DB audit shows the resulting chain is exactly stationary
for `pi ∝ rho·h**(2k)`.  The open question is whether the correct lattice discretisation of the
continuum measure is `rho·h**(2k)` (**C**) or `w·h**(2k)` (**B**) — i.e. whether the `1/k_σ!`
survives discretisation or is consumed by the `k_σ!` labellings.

Two independent arguments, pointing opposite ways:

* **For C (the implementation).**  Spec §5.1 states the `1/k_σ!` is *residual* after passing to
  the unordered kink set, and spec §5.3's flow-balance derivation of the boxed acceptance rule
  (5.5) is algebraically self-consistent with it.  The implementation matches the spec exactly;
  the convergence test cannot exclude C.
* **For B (a defect).**  Spec §3.1 itself says the integrand of (3.1) is symmetric under
  permutation of the labels — "a genuine symmetrisation factor".  A symmetrisation `1/k!` in
  front of a full-domain integral is **consumed** by the `k!`-fold redundancy, not residual.
  Counting the labelled tuples that map to one unordered configuration (orderings of creations
  × orderings of annihilations = `k!²`, with the index pairing free) gives
  `(1/k!²)·k!² = 1` for the full cube, equivalently `(1/k!)·k! = 1` for labelled `(s,l)`
  segments — **no residual `1/k!`** in either parametrisation, hence B.  This is the same
  off-by-one-power of `k!` that P2's **finding F7** already found in (3.1) and recorded as a
  spec clarification with independent numerical evidence.

**Why it was not resolved here:** the only physics arbiter is convergence to the ED oracle, and
at the reachable `n_tau` the discretisation error (`~0.03–0.07` on `D_occ`) is far larger than
the `1/(k!k!)` effect.  I attempted the derivation several times and obtained *both* answers by
different counting arguments before converging on B; that instability is itself the reason not
to patch production code on my own algebra.  Per the protocol this is a **BLOCKED**, not a fix.

**The escape route was tried and it is closed at this `beta`.**  The failure of Test D-style
checks to catch this is structural: the project's own stationarity tests use
`WeightModel.log_rho` as their reference, so they are circular with respect to (5.2) and cannot
detect a measure error.  The obvious way out is a **scalar** that shares no convention with the
sampler — `Z/Z_bath`, exactly computable from the ED Fock space — and that test was run
(§4.5).  It is sound (the ED reproduces the non-interacting `Z` to twelve digits, and the `k=0`
sector pins the normalisation), but it does **not** discriminate, because the lattice expansion
is still far from convergence at every enumerable `n_tau`.  Discriminating B from C needs the
`k >= 1` sectors converged; they are not, and they cannot be made so within the resource
ceiling.

Other limitations:  `n_tau <= 12` (enumeration ceiling); the ED oracle shares the
`flat_band_discretisation` bath construction with the sampler, so it is independent of the
*sampler* but not of the *bath*; no production scan was run; P5 was not started.

## 6. Decision

**BLOCKED.**  Specifically:

1. The P4 BLOCKED verdict as written is **wrong in its headline** and is corrected in
   `docs/P4_stage_report.md` and `docs/MORNING_REPORT.md`: the sampler does *not* fail to
   reproduce its own weight function at `−21.5σ`; it reproduces its documented target `C` at
   `+0.43σ`, and the `−21.5σ` figure is the distance to candidate `A`, which the sampler was
   never built to sample.
2. The "625 / 4096, therefore not irreducible" claim is **withdrawn** — disproved by both the
   exact graph (one SCC, all 4096 reachable) and the multi-start union (817 and climbing).
3. A genuine and unresolved question remains: **is the `1/k_σ!` in spec (5.1) physically
   correct, or is it the same off-by-one-power of `k!` that F7 found in (3.1)?**  If it is, the
   sampler is biased by `1/(k_up! k_dn!)` per configuration and every P4 observable inherits it.
   §4.5 shows this **cannot be settled by lattice summation** at the reachable `n_tau`, so the
   decision has to come from the combinatorics of the measure itself, resolved with the same
   kind of independent oracle that settled F7 — not from a converged number.
4. **No production code was modified.**  P4 remains BLOCKED; P5 is not authorized and was not
   started.

Minimal reproducer (from the project root, ~4 minutes, exits 1):

```
python -I docs/P4_repro_blocked.py
```

and the evidence scripts, each inside the diagnostic budget:

```
python -I docs/P3R_target_id.py        # exact DB: stationary for (w/k!)h**(2k), not w
python -I docs/P3R_sampler_target.py   # running chain: +0.43 sigma vs C, -21.5 sigma vs A
python -I docs/P3R_ergodicity.py       # acceptance rates; multi-start union 817/4096
```

**Recommended next action.**  The lattice route is exhausted (§4.5), so the remaining question
is purely combinatorial and should be attacked the way P2 attacked F7: derive the per-spin
prefactor of the measure from an independent oracle that never touches `updates.py` — the
Fredholm-determinant / elementary-symmetric-polynomial route of `tests/test_expansion_determinant.py`
— and state explicitly which of the two readings of (5.1) it supports.  Only then is a change to
`updates.py`/`local_weight.py` justified.  Do not edit them on the strength of the convergence
table, which §4.5 has shown to be uninformative.

---

## 7. Resolution note — appended 2026-10-11, stage P3R2 (this report is otherwise unchanged)

**Status: the BLOCKED verdict above is lifted.**  Item 3 of §6 — the only genuinely unresolved
item — is answered.  This report is preserved as written (§12); the resolution is appended.

### 7.1 The question, and its answer

> 3. … **is the `1/k_σ!` in spec (5.1) physically correct, or is it the same off-by-one-power of
>    `k!` that F7 found in (3.1)?**

**It is spurious.**  The canonical target is `rho(C) = w(C)` — no residual `1/(k_↑! k_↓!)`.  This
was settled by stage F8-B (`docs/F8B_stage_report.md`) on three grounds that share no code with the
sampler:

1. **Combinatorics (F7 §1–§2).**  The Dyson coefficient `(1/(2k)!) C(2k,k) = 1/(k! k!)` is
   cancelled *exactly* by the `k! k!` vertex-type assignments that one unlabelled configuration
   represents.
2. **Cell volume (F8-A / F8-D).**  The `h^{2k}` Jacobian one lattice configuration owns is the same
   number as the `1/k!` of the quotient measure, so the lattice sum carries the `1/k!` automatically.
3. **An external exact number (F8-B).**  `h^{2k} Σ_C w(C) / Z_at` summed over the `(k_↑,0)` sectors
   of an `n_tau`-site lattice extrapolates to `0.999998` against the independently computed exact
   `c_{1,0}` (it must be `1`), and the `k = 2` ratio to `0.997107` where the `1/k!` reading predicts
   `2`.  **350× closer to 1 than to 2.**

Stage F8-C then confirmed the same conclusion from the sampler's side, by two routes that do not use
the oracle: the chain's exact lattice stationary measure, obtained by exhaustive enumeration, is
`h^{2k} w` (worst |pull| **1.78**; candidate C rejected at **6.5–10.1 σ** on the discriminating
sectors), and the extrapolated sector ratios agree with the oracle coefficients (worst |pull|
**0.91**).  Full detail: `docs/F8C_stage_report.md`.

### 7.2 Consequence for this report's items

* **Item 3 — resolved.**  §4.5's conclusion that the question "cannot be settled by lattice
  summation at the reachable `n_tau`" was correct as stated, and is why the answer came from the
  combinatorics plus an independent oracle rather than from a converged number — exactly the route
  §4.5 prescribed.
* **The concern in item 3's second sentence** ("the sampler is biased by `1/(k_up! k_dn!)` per
  configuration and every P4 observable inherits it") **does not apply**: the bias was real, was
  in `WeightModel.log_rho`'s `lgamma(k_σ+1)` terms, and was removed in F8-B.  F8-C verified the
  corrected chain against exhaustive enumeration.  P4's observables must be measured from the
  corrected chain.
* **Items 1 and 2** were corrections of the earlier P4 verdict and were already recorded; nothing
  changes them.
* **Item 4** ("no production code was modified; P4 remains BLOCKED") described this stage only.  The
  production change came later, in F8-B, and is documented there and in
  `docs/P3R2_stage_report.md` §7.

### 7.3 Newly relevant limitation, carried forward

Every exact P3/P3-R test runs at `β = n_tau`, i.e. `h = 1`.  There the recorded proposal *densities*
are numerically equal to the true lattice *probabilities*, so the density-versus-probability
convention is invisible.  F8-C is what extended the validation to `h ≠ 1`, and it found the chain's
stationary measure to be `h^{2k} w` — the discretised physical measure `w(C) ds dl`.  Readers of this
report should not assume the `h = 1` tests alone pin the measure convention; they do not, and F8-C is
the evidence that does.

**P3 PASS is restored**; the revalidation is `docs/P3R2_stage_report.md`.
