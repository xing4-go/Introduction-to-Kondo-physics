# P6-G — the local-moment estimator `M_loc²`

**Stage:** P6-G, deliverable 1 of 3. **Sampling:** none. Everything here is read from the frozen
`src/`, from the accepted P5/E1/E2/E2-F artifacts, or is a zero-cost construction on
configurations. Tool: `tools/p6g_verify.py`; raw output: `results/p6g_verify.json`.

This document answers the authorisation's §2 questions (1–5) and its §4 covariance requirement. It
does **not** report any new dynamics; the ladder that does is `docs/P6_G_local_moment_convergence.md`.

---

## 1. Definitions, read from source rather than restated

The authorisation's §2.1 asks to *verify* the definitions. They are read out of the registry by the
tool (the source text is quoted verbatim into `results/p6g_verify.json` under `definitions.entries`)
rather than transcribed by hand, because a hand-copied definition is not a verification of anything.

| Quantity | Definition as implemented | Source |
|---|---|---|
| `n_up` | `ch.l_up / ch.beta` | `src/observables.py:188` |
| `n_dn` | `ch.l_dn / ch.beta` | `src/observables.py:189` |
| `D_occ` | `ch.l_up_dn / ch.beta` | `src/observables.py:190` |
| `M_loc^2` | `ch.l_single / ch.beta` | `src/observables.py:196` |
| `chi_loc` | `(ch.l_up − ch.l_dn)² / (4 β)` | `src/observables.py:198` |

`l_up` and `l_dn` are total segment lengths per spin; `l_up_dn` is `double_occupation_length()` and
`l_single` is `single_occupation_length()` (`src/segments.py:501,505`).

**`M_loc²` is measured, never reconstructed.** The channel written to the artifact is `l_single`, the
single-occupancy *time* obtained by cutting the imaginary-time circle at every segment end of either
spin and summing the positive interval widths. The `(l_up + l_dn − 2 l_up_dn)/β` route is
algebraically identical and is **not** the recorded one; `src/observables.py:191-195` records why
(it is a difference of `O(β)` terms and returns exactly `0.0` once the true value falls below their
round-off floor, which `AGENTS.md` measures as `8.5e−18` lost at the atomic limit). This matters for
§2.5 below: the estimator carries no `h`-dependent approximation of its own.

---

## 2. The identity `M_loc² = n_up + n_dn − 2 D_occ`

**It holds exactly, and it can be proved rather than tested.** Let `A` be the set of times where the
up spin is occupied and `B` the same for down, both finite unions of intervals in `[0, β]`. Then

* `l_up = |A|`, `l_dn = |B|`, `l_up_dn = |A ∩ B|`;
* single occupancy is the symmetric difference `A Δ B = (A ∪ B) \ (A ∩ B)`, so
  `l_single = |A Δ B| = |A| + |B| − 2|A ∩ B|`.

Dividing by `β` gives the identity. Because both sides are sums of the *same* interval widths, the
residual is required to be exactly zero, not merely small; a non-zero residual would mean the two
routes disagree about the geometry of the configuration, not that they disagree numerically.

**Verification, two independent ways.**

*On constructed configurations:* **678** randomly built configurations covering all nine
`(up-sector, dn-sector)` combinations — including **90** in which both spins are `k = 0`, the
degenerate corner the trap lives in — give worst residual **exactly `0.0`** (`tolerance = 0.0` set
before the run). 5322 proposals were rejected as geometrically invalid rather than tested, and that
count is reported rather than hidden.

*On every stored measurement of arms A, C and D:* **96 000** measurements, worst absolute difference
`0.0`, and the same for the normalisation check. Per-chain, `l_single` ranges over
`[0.0, 10.0]` in all six chains **except arm C chain 1, which ranges over `[0.15625, 9.84375]`** —
it never visits single-occupancy time `0` or `10`. That is the E2-F finding reproduced from the raw
arrays: arm C's chain 1 never enters the fully occupied sector.

*Power limit, stated honestly.* The identity is certified exactly because the residuals came out at
exactly zero. It would not be certified to better than the round-off of `O(β)` terms (≈ `2e−15`)
had any residual been non-zero, so this test would not have been able to see a `1e−16`-sized defect.

---

## 3. Is the ED comparison physically equivalent? (`G2`)

**PASS.** The oracle is not an independent model that happens to share parameters — it consumes the
*same bath arrays*.

* **One assembly site.** `phase_scan.build_model` (`src/phase_scan.py:282`) is the only place the
  Hamiltonian is built: it calls
  `flat_band_discretisation(point.D, point.gamma, config.n_bath)` (`src/small_bath_ed.py:40`, a
  Gauss–Legendre rule on `[−D, D]` with `eps_k = D·x`, `V_k = √(γ/π · D·w)`), and hands the resulting
  `(eps_k, V_k)` to `kernel = lattice_kernel(lambda t: hyb.tau_discrete(eps_k, V_k, t), beta, n_tau)`.
* **Same arrays.** `eps_k_equal = True` and `V_k_equal = True` against the oracle's own arrays.
  `eps_k = [−8.611363115940526, −3.399810435848563, 3.399810435848563, 8.611363115940526]`,
  `V_k = [1.052262496548190, 1.440778435498004, 1.440778435498004, 1.052262496548190]`.
* **Same kernel.** The sampler's kernel equals the explicit discrete-bath sum
  `Σ_k |V_k|² G_k(t)` on all **129** lattice separations, and `lattice_kernel`
  (`src/sampler.py:109`) is an *exact* table lookup that raises if asked off the lattice — "the table
  is exact, not an interpolation; it changes no value". So there is no quadrature in this comparison
  at all.
* **Same `β`, `μ = 0`, same normalisation**, and the sign is `⟨sign⟩ = 1.0` exactly
  (`mean_sign` error `0.0`), so no reweighting enters either side.

**Verdict, recorded in the JSON:** *"same Hamiltonian, same bath, same beta, same normalisation."*

### 3.4 What the four-level truncation costs — a separate systematic (§2.4 support)

The oracle's bath is truncated at `n_bath = 4`. This is a **shared** systematic, not an error in the
comparison, and it is quantified rather than waved away. The clean probe is the `U = 0` occupation,
where the answer is analytic:

| `n_bath` | `n_d(U=0)` | relative error vs continuum |
|---|---|---|
| 4 | 1.925727766 | **+4.5166e−3** |
| 16 | 1.917512510 | +2.3122e−4 |
| 32 | 1.917507261 | +2.2849e−4 |
| 128 | 1.917507261 | +2.2849e−4 |
| 512 | 1.917507261 | +2.2849e−4 |

τ-continuum reference `n_d(U=0) = 1.917507261`. So the production bath is **+0.452 %** on this
observable and the discretisation is saturated by `n_bath ≈ 16`.

**A trap this measurement walked into and out of, recorded because it nearly produced a false
finding.** The first version of this check compared the GL baths against a "continuum" computed with
`Δ` only, and got `+11.28 %`, which would have condemned the bath. The error was the check's: the
flat band's Hilbert transform `Re Δ(ω) = (Γ/π) ln((D+ω)/(D−ω))` is **not zero**, and omitting it
shifts the answer by 11 %. Redone with it, the gap is +0.45 %. The tool's docstring now carries the
correction. The lesson is general: a convergence check that appears to condemn the production setup
should first be suspected of being wrong, because the setup is what produced every other accepted
number.

**`Δ(iω₀)` is a misleading gauge and is reported as such.** The Matsubara comparison looks alarming
— `|Δ(iω₀)|` is 87.6 % low at `n = 0` — but the error on a *static* observable is 0.45 %. A
four-point Gauss–Legendre rule reproduces integrals of smooth functions well while badly
misrepresenting pointwise values of `Δ` at low frequency. Reporting the `Δ(iω₀)` number alone would
have been the same category of mistake as the 11 % artifact above, in the opposite direction.

### 3.5 The relative gap in `Δ(τ)` is deliberately not reported

Both kernels pass through zero at `τ = β/2`, so a pointwise *relative* gap is 100 % exactly where the
absolute gap is smallest. The tool refuses to compute it and reports instead
`max|Δ_gap| / max|Δ_continuum| = 8.30 %`, rms `5.14 %`, at `τ = 0.78125`. This is an earlier
version's artifact, retained here as a warning about the metric.

---

## 4. Do CT-HYB and ED differ in imaginary time or in bath discretisation? (§2.4)

**Imaginary time only.** Nothing else about them differs (§3).

`hybridization.tau_discrete(eps_k, V_k, t) = Σ_k |V_k|² G_k(t)` is evaluated directly from the
explicit discrete bath — an independent construction, with no integral over the band — and the
sampler's kernel agrees with it bitwise on the lattice. The ED oracle is exact in `τ`. So the
comparison is a lattice-versus-continuum comparison in `τ`, and the only quantity that can differ is
the one `h` controls.

---

## 5. Where `h` enters `M_loc²` (§2.5) — the question that decides whether §3 runs

The authorisation warns: *"Do not assume that `M_loc²` has the same discretization error as
`chi_loc`. If the observable is already evaluated without an `h`-dependent approximation, document
this and do not run an unnecessary `h`-convergence ladder."*

**Both halves of that sentence are true, and they point in opposite directions. The resolution is
that the *estimator* is `h`-free while the *measure* is not.**

* **The kernel is `h`-free in value.** `lattice_kernel` tabulates the exact `Δ` and refuses to
  evaluate off the lattice. No interpolation, no truncation.
* **The estimator is `h`-free in form.** `single_occupation_length()` cuts the circle at segment
  ends and sums exact interval widths. There is no `O(h)` truncation, no Riemann sum, no tolerance.
  This is why the authorisation's suspicion is well-founded: `M_loc²` really is *not* a discretised
  integral of a continuous density the way a `τ`-binned correlator would be.
* **But the measure is the lattice measure.** `UniformLength` (`src/updates.py:172`) draws segment
  lengths uniformly from `{h, 2h, …, (n_tau−1)h}`. Every configuration the estimator ever sees has all
  segment ends **on the lattice**. The ensemble average is therefore over a different measure than
  the `τ`-continuum one, for every observable, `M_loc²` included.

So `M_loc²` **is** affected by the `h` discretisation, by the same mechanism as `n_up`, `D_occ` and
`chi_loc`, and by no additional mechanism. The authorisation's §3 condition — *"only if a genuine
`h`-dependent approximation affects `M_loc²`"* — is met in that weaker sense, and the ladder is
authorised on that basis. It is the weakest possible reading of the condition, and it is worth
saying plainly that the `h`-dependence being tested is a property of the *sampler's move set*, not of
the estimator. That is a real distinction and it is the reason the ladder is run at all rather than
skipped.

---

## 6. Errors must carry the covariance (§4) — the independent form is inadmissible

The authorisation states: *"Do not assume that the three estimators are independent."* They are not.
`n_up`, `n_dn` and `D_occ` are read off the *same* configuration, and they are strongly
**anti**-correlated, so `hypot(σ_up, σ_dn, 2σ_D)` — the form the P5 artifact uses for `n_d` — badly
overstates the error.

Measured by the 32-bin jackknife `e1.bin_jackknife` binning the three channels *together*, so the
covariance carries automatically, versus the independent `hypot`:

| arm | chain | error, covariance carried | error, independence assumed | inflation |
|---|---|---|---|---|
| A | 0 | 0.017631 | 0.044844 | **−60.7 %** |
| A | 1 | 0.017139 | 0.043971 | **−61.0 %** |
| C | 0 | 0.011864 | 0.032182 | **−63.1 %** |
| C | 1 | 0.011553 | 0.031532 | **−63.4 %** |
| D | 0 | 0.006465 | 0.020163 | **−67.9 %** |
| D | 1 | 0.006778 | 0.020769 | **−67.4 %** |

Assuming independence inflates the error on `M_loc²` by **60.7–67.9 %**. The independent form is
therefore predeclared inadmissible in `docs/P6_G_criteria.md` §3, and every error quoted in this
stage's documents carries the covariance.

**The reconstruction is a check on the error, not on the value.** Since `M_loc²` is measured
directly, the propagated `n_up + n_dn − 2 D_occ` should agree with the direct route to round-off in
both value and error. It does: pooled value differences `0.0`, `−5.6e−17`, `3.3e−16`; error
differences `1.9e−16`, `2.5e−16`, `1.7e−16` — consistent with `double` round-off on sums of 32 000
terms, and not with two different estimators. Corroborates §2's exactness result.

---

## 7. Gate answers for the questions this document owns

| Gate | Question | Verdict | Basis |
|---|---|---|---|
| **G1** | Observable identity and normalisation | **PASS** | §2: residual exactly `0.0` on 678 constructed configurations and 96 000 stored measurements; normalisation residual `0.0` |
| **G2** | ED model equivalence | **PASS** | §3: same `eps_k`/`V_k` arrays, same kernel bitwise on 129 separations, same `β`, `⟨sign⟩ = 1.0` |

---

## 8. Known limitations

1. The identity test would not have detected a defect smaller than `≈ 2e−15` had any residual been
   non-zero (it was zero, so in fact it is certified exactly). §2.
2. The `n_bath = 4` truncation is a shared systematic of order **+0.45 %** on a `U = 0` occupation.
   It is *not* removed by any `h`-ladder, because both arms use the same bath. §3.4. This is the
   leading candidate for the "next relevant systematic" the authorisation asks for if `G4` is
   `N/A`.
3. `Δ(iω₀)` disagrees by 87.6 % while a static observable agrees to 0.45 %; the pointwise Matsubara
   gap is not a usable error gauge for this bath. §3.4.
4. The §2 verification reads accepted artifacts. It cannot detect a defect that is *common* to the
   sampler and the oracle, since both consume the same `build_model` output — that common-mode
   exposure is exactly what §3.4's analytic `U = 0` probe is for.
