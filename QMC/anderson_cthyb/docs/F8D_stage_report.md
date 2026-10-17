# F8-D stage report — the CT-HYB configuration measure

**Stage:** F8-D (measure resolution only)
**Date:** 2026-10-11
**Decision:** **F8-D BLOCKED / STOP** — §7 items 1, 2, 3, 4, 6 are **met**; §7 item 5 (independent
low-order oracle) **does not agree**, and its disagreement is inside the oracle itself.
**Production code modified:** none. See §6.
**Proceeding to F8-B/C:** **not authorised.** P4/P5 remain unauthorised.

---

## 1. Deliverables produced

| file | contents | status |
|---|---|---|
| `docs/F8D_measure_proof.md` | §1 canonical representation; §2 where the factorials cancel; §3 counting for `k = 0…3` | complete |
| `docs/F8D_proposal_audit.md` | §2 first-principles M1 derivation; §3 M2/M3; §4 the factor table | complete |
| `docs/F8D_discrete_continuum_mapping.md` | §4 discrete↔continuum; `h^{2k}`'s role; `h→0` limit | complete |
| `docs/F8D_stage_report.md` | this file | complete |
| `docs/F8D_sector_oracle.py` | the §5 independent oracle | **runs, but the ED side is self-inconsistent** (§5) |

## 2. The mathematics: what was resolved

**The factor table (`docs/F8D_proposal_audit.md` §4) answers the order's central question.** Every
factor in the current M1 acceptance ratio is now accounted for, with an identified origin:

```
R_code = (w'/w) · β / ( (k+1)² p_l(l) )      ← what the code computes
R_A    = (w'/w) · β / ( (k+1)  p_l(l) )      ← the correct rule; the order's boxed form
```

The extra `(k+1)` originates in exactly one place: **`log_rho`'s `1/k_σ!`** (`src/local_weight.py`,
`lgamma(k_σ+1)`). Both `(k+1)`'s are therefore localised:

| `(k+1)` | source | verdict |
|---|---|---|
| the one inside `(k+1)²` from `log_rho` | `1/k_σ!` = `k!/(k+1)!` | **spurious — remove** |
| the one from `log_q_reverse` | uniform choice of the `k+1` removable segments | **correct — keep** |

This is the derivation the order asked for ("等它给出每个 k+1 因子的来源"), and it does not rest on
any code comment — the two comments that assert otherwise (`local_weight.py:24–25`,
`updates.py:16–18`) are shown to be **false** under the canonical measure.

**Resolved on the order's own terms:**

* the canonical representation is the **unordered set of segments**; each physical configuration
  is counted exactly once (`docs/F8D_measure_proof.md` §1);
* `h^{2k}` is a **lattice cell volume**, not a weight — it is the Jacobian of `Π ds dl`, and it
  cancels the `h²` of the length proposal (`docs/F8D_discrete_continuum_mapping.md` §3). The
  order's warning is honoured literally: no cell volume was inserted into the physical weight;
* no residual `1/k_σ!` survives in the target, because the Dyson prefactor and the counting
  theorem cancel, and they live on **different spaces** (`docs/F8D_measure_proof.md` §2);
* the continuum-density and lattice-mass readings of the same move give the **same** `R_A`
  (`docs/F8D_proposal_audit.md` §2) — the density/mass ambiguity that blocked F8-A is closed;
* **M2, M3, M3b are correct as written** (`docs/F8D_proposal_audit.md` §3).

**Honest scope limits** (`docs/F8D_measure_proof.md` §3): the prefactor identity is covered by an
existing test for `k = 0…4`; the *counting* theorem has an existing brute-force test only for
`k = 1, 2`. For `k = 3` only the arithmetic was checked by hand — no brute-force enumeration was
run, and no file claims one.

## 3. Tests

| suite | outcome |
|---|---|
| `tests/test_expansion_measure.py` | `1 failed, 14 passed` — the same deliberate failure as F7 (`test_target_density_carries_no_residual_factorial`, off by exactly `ln 2`) |
| full Monte Carlo suite | **deliberately NOT run** — the order forbids it until the convention is settled |
| `docs/F8D_sector_oracle.py` | run; results in §5 |

No test was weakened, deleted, skipped, or modified. No tolerance was relaxed. No benchmark was
altered to match the implementation.

## 4. What was NOT touched

Per the order's first constraint — *"Do not modify production code yet."* — the frozen baseline
still holds, verified by SHA-256 at the time of writing:

| file | SHA-256 | matches F8 baseline |
|---|---|---|
| `src/local_weight.py` | `C4BBFC436E1E3A63AD3E3F5B6392FC2535A299F113947892162F780D7A1FDF99` | yes |
| `src/updates.py` | `3FB62FBF3F5DD7531BEF4BC39A210483C5D857CB9A370E65A69462C51ECFB5E9` | yes |
| `src/determinant.py` | `89BE4B0F3842495F60BB587E7AA8A4A21A676B419726CDEBB9F5285D07DD3DA5` | yes |

No hybridization kernel, determinant convention, or observable was altered. Git is unavailable
(`Is a git repository: false`), so there is nothing to commit.

## 5. The failure: §7 item 5

The oracle (`docs/F8D_sector_oracle.py`) uses a two-level bath (`ε_c = [−0.7, +0.6]`,
`V = [0.4, 0.3]`), `β = 2`, `ε_d = −0.5`, `U = 1.2`, and computes the spin-resolved coefficients
`(k_↑,k_↓)` by two routes that share no combinatorial logic. Latest run, `n_nodes = 12`:

```
  ED fit residual 2.346e-09

  sector |   ED exact        config route      ratio
  (1,0)  | +1.9706497968e-01  +1.8527093316e-01  0.94015148
  (0,1)  | +1.9706497968e-01  +1.8527093316e-01  0.94015148
  (2,0)  | +1.4529201830e-02  +5.2409721078e-02  3.60719891
  (0,2)  | +1.4529201831e-02  +5.2409721078e-02  3.60719891
  (1,1)  | +4.2134882920e-02  -3.5331416497e-02 -0.83853126

  node independence (m = 8,10,12,14): identical to 8 decimals
  worst |ratio - 1| = 2.607e+00
```

**Two things are established and one thing is not.**

*Established:* the config-side quadrature is **converged** — identical to 8 decimals across
`m = 8…14`, i.e. it is not a quadrature-accuracy artefact. And the `(1,0)` row is anchored
**absolutely**, not merely relatively, by a third route: the closed-form 1D integral
`∫ du (β−|u|) e^{−ε_d L} Δ(u)` gives `+1.852709331568392e-01`, agreeing with the quadrature to 15
digits. Two independent routes agree exactly on `(1,0)`.

*Not established:* the ED side. It is **internally inconsistent**: the least-squares fit in
`(λ_↑², λ_↓²)` gives `c_(2,0) = 1.9706497968e-01` (stable across `λ_max = 0.4/npts = 7` and
`λ_max = 0.2/npts = 9`, residual `2.3e-9` — so not a fitting artefact), while a direct correlator
integral on the same ED Hamiltonian gives `32.2717975691243` for the same quantity — a factor of
~174. **The two ED-side routes disagree with each other**, so the ED column in the table above
cannot be trusted, and the ratios in it cannot be used to accept or reject either convention.

*Diagnostics performed on the ED side (three, then stopped):*
1. direct `dblquad` correlator — too slow, killed;
2. vectorised correlator with `P = A2*B2` — returned exactly `0.0`; probing showed
   `|A2*B2| = 0.0` structurally (the two matrices have complementary support) while
   `|A2*B2.T| = 4.0`, so the trace pairing `Ã_ab B̃_ba` requires the transpose — the earlier exact
   zero is a bug, now explained;
3. vectorised correlator with `P = A2*B2.T` — gives `32.27`, which disagrees with the fit.

Per the standing rule — *"If the first divergence cannot be isolated within three distinct,
evidence-driven diagnostic attempts, mark the stage BLOCKED and STOP"* — I stop here rather than
keep guessing. **No conclusion about Candidate B vs C is drawn from this oracle.** (Candidate B is
supported by §2–§4 above and by the `(1,0)` agreement, not by this table.)

### A separate finding from this oracle

`(2,0)` initially returned exactly `0.0` because the integrand is **antisymmetric** under
exchanging two annihilation slots: `det Δ` flips sign on a column swap, while the `T`-product of
the operators `Σ_j V_j c†_{jσ}d_σ` is **symmetric** (these are bilinear, hence bosonic). Permutations
cancelled in exact pairs. **The fix — canonicalise (sort) the labelling before forming the
determinant — is a required convention, not a numerical trick**, and it must be stated in the
production kernel's documentation. This is recorded here because it is a genuine mathematical
constraint that F8-B must respect; it is *not* offered as evidence for the measure.

## 6. Six-point summary

1. **What was done.** Derived the configuration measure from first principles on the canonical
   (unordered) segment space; derived the M1/M2/M3 acceptance ratios from scratch; located the
   origin of every `k`-dependent factor; mapped the lattice mass to the continuum integral and
   verified the `h → 0` limit; built and ran an independent spin-resolved oracle.
2. **Central result.** The extra `(k+1)` in `R_code = (w'/w)β/((k+1)²p_l)` is exactly `log_rho`'s
   `1/k_σ!`; the correct rule is `R_A = (w'/w)β/((k+1)p_l)`. `h^{2k}` is a cell volume and cancels;
   no residual factorial belongs in the target. **§7 items 1–4 and 6 are met.**
3. **What failed.** §7 item 5. The oracle's ED side is **self-inconsistent** (`0.197` from the
   stable fit vs `32.27` from the direct correlator); its config side is sound and self-consistent
   to 15 digits, but an oracle whose two routes disagree cannot certify anything.
4. **What this implies.** F8-D is **BLOCKED**, not PASSED. Per the order's §7 — *"If any
   requirement fails, STOP. Do not modify production code or proceed to F8-B/C"* — no edit is
   authorised. The derived correction is **not** applied.
5. **Confidence in the correction.** High for the *origin* of the factor (it is a single, named
   expression, corroborated by two independent readings of the same move and by the closed-form
   `(1,0)` anchor). Not high enough to edit production code, because criterion 5 is unmet and
   because editing without an independent oracle is precisely the failure mode F8 exists to avoid.
6. **Next step to unblock.** Fix the oracle's ED side so its two routes agree with each other; the
   `P = A2*B2.T` pairing is already identified as one defect. Only then can the `k = 2` sectors
   `(2,0)`, `(0,2)`, `(1,1)` discriminate Candidate B from Candidate C, and only then can F8-B be
   requested.

## 7. Limitations on the record

* No full Monte Carlo suite was run; nothing here speaks to sampler correctness end-to-end.
* The oracle uses `U = 1.2 ≠ 0`, two non-degenerate bath levels, and `β = 2`; it is a low-order
  algebraic check, not a physical benchmark, and it does not exercise the τ-resolved observables.
* The `⟨sign⟩` question is untouched by F8-D.
* The F7 suite wall-time anomaly (249 s → 1253 s) remains **unattributed**. No regression is
  claimed, and no sampler optimisation was attempted.
* The `(k_↑,k_↓) = (1,1)` sector is the only one where the per-spin factorials enter separately;
  a single-spin audit could never have seen the defect this stage localises.

**Per the order: "现在只批准 F8-D." Nothing beyond F8-D was started.**
