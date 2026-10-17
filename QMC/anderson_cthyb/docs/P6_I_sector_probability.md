# P6-I section 3 — joint-sector probability analysis

Analysis only. No sampling was performed for this section; every number below is either read from
the frozen P6-H Arm E archive or computed from the Hamiltonian. Raw output:
`results/p6i_sector_probability.json`, produced by `tools/p6i_sector_prob.py`.

Point: `(x, y) = (1, 6)` → `eps_d = -6`, `U = 6`, `D = 10`, `gamma = 1`, `beta = 10`,
`n_tau = 128`, `h = 0.078125`, `n_bath = 4`, `amplitude = 2.0`, `p_complement = 1.0`.
Source archive: `results/p6h_arm_e_ntau128.npz` (2 chains × 16000 measurements).

---

## 1. The exact definition of the joint-full sector, from the code

The sector labels are not free choices — they are properties of `segments.SpinConfig`:

| symbol | definition in code | what it means physically |
|---|---|---|
| `k_sigma` | `int(self._starts.size)` | number of kink pairs, i.e. the size of the σ-spin hybridisation determinant |
| `l_sigma` | `int(self._lengths.sum())`, with `total_length` returning `beta if _full else 0.0` when `k == 0` | `∫₀^β n_σ(τ)dτ` |
| per-spin `full` | `k_sigma == 0 and l_sigma > 0` | `n_σ ≡ 1` for the whole circle, zero hybridisation events |
| per-spin `empty` | `k_sigma == 0 and l_sigma == 0` | `n_σ ≡ 0` |
| **joint-full** | `k_up == 0 and l_up > 0 and k_dn == 0 and l_dn > 0` | the impurity is `|↑↓⟩` for the whole imaginary-time circle with **zero** hybridisation events |

So `joint-full` is **one single configuration** of the CT-HYB expansion, not a set. `joint_k0` is
the four-configuration set `{k_up == 0 and k_dn == 0}` = `{(E,E), (E,F), (F,E), (F,F)}`.

It is **not** an occupation probability. `D_occ = P(doubly occupied in imaginary time)` is a
genuine observable ≈ 0.698 here; joint-full additionally demands that the doubly-occupied state
survive with no hybridisation event anywhere on the circle. Conflating the two was the error the
P6-H criterion audit identified, and the distinction is what makes the sector rare.

---

## 2. The exact reference: the continuum spinless partition function Z₁

### 2.1 Why the continuum, and not the finite bath

`src/phase_scan.py:295` builds the model with `hyb = Hybridization(point.beta, gamma=..., D=...)`,
i.e. the **exact continuum flat-band kernel** `Δ(iω_n) = -iΓ sgn(ω_n)[1 - (2/π)arctan(|ω_n|/D)]`.
A bath of `n_bath = 4` levels admits determinants of rank at most 4; the archive reaches
`k_up = 12` and `k_dn = 11` with smooth histograms beyond 4. The kernel is therefore the
continuum, and the reference must be too. `cfg.n_bath = 4` is a *reported* parameter of the run,
not the rank of the kernel.

### 2.2 What Z₁ is, and two independent routes

For a single spin species at level `e` coupled to the bath,

    Z₁(e) = Σ over that spin's configurations of  exp(-e · l) · det M .

Two routes, implemented in `tools/p6i_sector_prob.py`:

**(a) Single-particle eigen route.** Build the `(n+1)×(n+1)` matrix with the level's on-site
energy in the `(0,0)` entry and the bath nodes/couplings in the rest (`V_k² = (Γ/π)·w_k` on
Gauss–Legendre nodes of `[-D, D]`), diagonalise, and use

    Z₁(e) = Π_m (1 + e^{-βλ_m}) / Π_k (1 + e^{-βε_k}) .

**(b) Matsubara determinant route.** The exact identity

    Z₁(e)/Z_bath,1 = Π_{ω_n} (1 - Δ(iω_n)/(iω_n - e)) · (1 + e^{-βe}) ,

summed to `ncut = 4×10⁶` (tail ≈ 6.5/ncut ≈ 1.6×10⁻⁶), using the closed form for `Δ(iω_n)`.

**Agreement:** the two routes differ by `max|ΔlogZ₁| ≈ 1e-5` at both `e = -6` and `e = 0`.

    log Z₁(eps_d)   = log Z₁(-6) = 63.205417     (eigen)   / 63.2054xx (Matsubara)
    log Z₁(eps_d+U) = log Z₁( 0) = 11.129791     (eigen)   / 11.1298xx (Matsubara)

### 2.3 The rejected on-disk reference, and what the ED ladder actually is

The superseded on-disk run took `ladder[-1]`, the `n_bath = 5` ED rung, as "closest to the
continuum". That was wrong, and the reason is now pinned down precisely rather than described.

The `n_bath = 2..5` ED rungs **are** route (a) at `n = 2..5`: the eigen ladder reproduces every
rung to five decimals.

| n | log Z₁(-6) | log Z₁(0) | log Z₁(-6) − log Z₁(0) |
|---|---|---|---|
| 2 | 62.70339 | 5.96568 | 56.73770 |
| 3 | 65.01593 | 17.98511 | 47.03082 |
| 4 | 62.98293 | 7.50301 | 55.47992 |
| 5 | 64.11043 | 15.69457 | 48.41585 |
| 8 | 63.11347 | 8.89245 | 54.22102 |
| 16 | 63.16674 | 9.98977 | 53.17697 |
| 32 | 63.19050 | 10.73419 | 52.45631 |
| 64 | 63.20310 | 11.07625 | 52.12684 |
| 128 | 63.20537 | 11.12883 | 52.07655 |
| 256 | 63.20542 | 11.12979 | 52.07563 |
| 512 | 63.20542 | 11.12979 | 52.07563 |
| 1024 | 63.20542 | 11.12979 | 52.07563 |

At small `n` the quadrature alternates with parity — an odd node count places a node exactly at
`ε = 0`, inside the resonance — which is why 2, 3, 4, 5 do not decrease monotonically. Beyond
`n ≈ 8` the ladder converges monotonically and is **stationary to every printed digit from
`n = 256` on**. The converged value is `11.12979`.

Two consequences, both worth stating because they cut the earlier reasoning in *both* directions:

1. The choice `ladder[-1]` was wrong for a reason that is now demonstrated, not asserted: the
   rungs are a *quadrature convergence sequence*, and at `n = 5` it is still a factor `e^{4.56}`
   away from its limit in `log Z₁(0)`.
2. But the low rungs are also **not** an alternative reference to fall back on. The `n_bath = 4`
   rung is `3.63` low in `log Z₁(0)` and the `n_bath = 5` rung `4.56` high. Any single rung is
   wrong; only the limit is right. This matters in §6 below, where a measurement happens to land
   near a rung and it is tempting to conclude the rung was right.

*The earlier statement that the ladder "oscillates with node parity and its last rung is an
outlier" is accurate as far as it goes but understates the case: the ladder is not oscillating
about a different limit, it is a convergent quadrature sequence that was read too early.*

---

## 3. The exact Z-free ratio identities

Every prediction needed here is a **ratio** of probabilities, so the unknown `Z_imp` cancels and
nothing has to be assumed about the relative normalisation of the two spins. Writing
`w(C) = exp(-eps_d(l_up + l_dn) - U l_{up∩dn}) · det M_up · det M_dn` and summing over the dn
configurations at fixed up-sector:

| identity | value at this point |
|---|---|
| `π(up empty, k=0) / π(up full, k=0)` = `Z₁(eps_d) · e^{+β eps_d} / Z₁(eps_d+U)` | `3.618163e-04` |
| `π(joint-full) / π(up full, k=0)` = `1 / Z₁(eps_d+U)` | `1.466875e-05` |
| `π(both k=0) / π(up k=0)` = `(1 + 3e^{-β eps_d}) / (Z₁(eps_d) + e^{-β eps_d} Z₁(eps_d+U))` | `4.399034e-05` |

The first identity is the one that carries the physics of the `x = 1` degeneracy: the escape from
`(full, full)` into `(empty, full)` and the escape into `(full, empty)` both have exact ratio 1,
but only the *sum* over dn histories fixes the population balance, and `Z₁(eps_d+U) = Z₁(0)`
is `e^{52}` larger than `Z₁(eps_d)`, so the `k = 0` population is overwhelmingly the occupied one.

---

## 4. Measured against predicted

Counts are pooled over both chains, `N = 32000`. `⟨sign⟩ = 1.000000000000000` in **both** chains
(the P6-H invariant, re-read here).

| sector | up | dn | joint |
|---|---|---|---|
| `k = 0` total | 226 | 334 | 0 |
| … of which `full` (`l > 0`) | 223 | 334 | 0 (joint-full) |
| … of which `empty` (`l = 0`) | 3 | 0 | 0 |
| `both k = 0` | — | — | 0 |

Per chain: ch0 `up_full = 45`, `up_empty = 0`, `dn_full = 167`; ch1 `up_full = 178`,
`up_empty = 3`, `dn_full = 167`.

| test | predicted | measured | 95 % upper on the ratio | verdict |
|---|---|---|---|---|
| `P(up empty)/P(up full)` | `3.618e-04` | `3/223 = 1.345e-02` | `3.441e-02` | **37.2× above prediction — §5** |
| `P(joint-full)/P(up full)` | `1.467e-05` | `0/223 = 0` | `1.334e-02` | consistent |
| `P(both k=0)/P(up k=0)` | `4.399e-05` | `0/226 = 0` | `1.317e-02` | consistent |

The 95 % upper limits are one-sided **exact binomial** limits on the per-trial rate
(`poisson_upper`, bisection on the binomial CDF in log space), not the `(count+1)/n` Poisson
shortcut, which is not exact at these counts.

**The joint sector is empty in the expected way.** `both_k0 = 0` and `joint_full = 0` are
consistent with predictions three orders of magnitude below one observed count, and no
under-observation is involved: the predictions are the small numbers.

### 4.1 The three up-empty measurements are one correlated excursion, not three draws

The three `up_empty` sweeps are pooled indices `25375`, `25392`, `25393` — i.e. ch1 local
9375, 9392, 9393, all inside a 19-sweep window. Their `k_dn` are `4, 3, 3` and their `l_dn` are
`9.609, 9.688, 9.688`. They are within-residence M3 flips at `l_dn ≈ 0.97β`, adjacent samples of a
single visit, **not** independent equilibrium draws. They do not themselves establish anything
about a rate; they are the reason the two estimators in §5 disagree, and the reason the Poisson
error bar on `3` is not the right error bar.

### 4.2 Spin independence is not assumed, and is rejected

Assuming the two spins independent would predict `226 × 334 / 32000 = 2.36` joint-`k = 0`
configurations; `0` were observed. The conditional means move the same way in all four chains:
`E[k_dn | up full] > E[k_dn | up not full]`. So the two spins are anti-correlated in this sector
and no result here is derived from a product of per-spin rates. Every prediction in §3 is a
conditional sum, not a product.

---

## 5. The data-internal identity test, and the tension it exposes

There is an identity that uses **no** `Z₁` at all, so it tests the chain against the same
normalisation the §3 predictions rest on, without any ED, quadrature, or continuum input.

Across the M3 `up` complement involution `(empty, d) ↔ (full, d)`, the proposal is symmetric and
the exact acceptance ratio is `r(d) = w(empty,d)/w(full,d) = exp(β·eps_d + U·l_dn)`. Since
`l_dn ≤ β` and `U = -eps_d`, `r ≤ 1` **always** at this point, so the reverse move is accepted
with probability 1 and detailed balance collapses to the exact statement

    π(up empty, k_up=0) / π(up full, k_up=0) = E_{π(· | up full)}[ r ] .

Both sides are measurable from the raw archive. The right side's exact value follows from the same
`Z₁` as §3: `E_F[r] = e^{-60} Z₁(eps_d)/Z₁(0)`, and its second moment gives the exact single-draw
relative sd.

| quantity | value |
|---|---|
| predicted `E_F[r]` | `3.618163e-04` |
| predicted `E_F[r²]` | `1.050233e-04` |
| exact single-draw relative sd of `r` | **28.31** |
| measured `E_F[r]`, ch0 (45 F-sweeps) | `4.987e-03` (13.8×; top-5 share 0.850) |
| measured `E_F[r]`, ch1 (178 F-sweeps) | `5.154e-03` (14.2×; top-5 share 0.648) |
| measured `E_F[r]`, pooled (223 F-sweeps) | `5.120e-03` (14.2×; top-5 share 0.521) |
| measured count ratio `n_E/n_F`, ch0 | `0/45 = 0` |
| measured count ratio `n_E/n_F`, ch1 | `3/178 = 1.685e-02` (46.6×) |
| measured count ratio `n_E/n_F`, pooled | `3/223 = 1.345e-02` (37.2×) |

**This is a genuine discrepancy and it is not resolved here.** Stated as the divergent quantity:
the measured ratio `Z₁(-6)/Z₁(0)` is `e^{55.69}` from the count ratio and `e^{54.73}` from
`E_F[r]`, against the reference `e^{52.076}` — i.e. the two estimators sit a factor **37** and a
factor **14** respectively *above* the theory, and differ from each other by 2.6×.

What can and cannot be said about its size:

* The estimator is **heavy-tailed by construction**. `r` spans `e^{-60}` to `e^{0}`, and the top
  five of 223 sweeps carry 52 % of the mean; in ch0, with only 45 F-sweeps, the top five carry
  85 %. The delta-method error bar (`28.31/√N_eff`) is therefore not trustworthy in either
  direction, and the honest interval is roughly **2σ to 7σ** depending on what `N_eff` one is
  willing to assume (25–223).
* The count estimator rests on `n_E = 3` **correlated** sweeps (§4.1), so its nominal Poisson
  error is also wrong; but even taking it at face value it is 37× high, which no error bar of
  that size covers.
* Both estimators are evaluating the same channel — the `k_up = 0` population split between the
  empty and fully-occupied states — so the two agreeing on "high by an order of magnitude"
  is a consistent signal from two different statistics.

**Classification: INCONCLUSIVE.** It is not dismissed, and it is not explained away by the size of
the error bar. The smallest experiment that would settle it is named in §8.

---

## 6. The equilibrium probability of the joint-full sector

### 6.1 Point estimate

From the second identity of §3, with the measured `P(up full, k_up = 0) = 223/32000`:

    π(joint-full) = 6.9688e-03 × e^{-11.129791} = 1.0222e-07 .

The **spin-swapped** route is an independent check that uses neither the same numerator nor the
same spin: `π(joint-full)/π(dn full) = 1/Z₁(eps_d+U)` by the identical derivation, giving
`1.04375e-02 × e^{-11.129791} = 1.530e-07`.

| quantity | up route | dn route |
|---|---|---|
| π(joint-full) | `1.022e-07` | `1.530e-07` |
| expected count in 32000 | `0.00327` | `0.00490` |
| P(observe 0) | `0.99673` | `0.99511` |

### 6.2 Why the §5 tension does not touch this number

Both joint-full estimates are ratios **within one branch at fixed `k_up = 0`** (or `k_dn = 0`):
they need only the normalisation of the *down* marginal at `up = full`, which is `Z₁(0)`. The §5
discrepancy lives in the comparison **between** the `full` and `empty` branches, which is the only
place `Z₁(eps_d)` enters. So the two are structurally decoupled: the quantity that is in doubt is
not the quantity this estimate uses. That is a property of the derivation, not an argument from
the size of the error bar.

### 6.3 A bound that assumes nothing at all

`joint-full` was observed `0` times in 32000 measurements. An exact one-sided 95 % binomial
bound, with no Hamiltonian, no `Z₁` and no kernel input:

    π(joint-full) < 9.3612e-05   (95 %) .

### 6.4 Robustness to the reference choice

Even though the reference is settled, the conclusion should not be allowed to depend on it. The
expected count under every rung of the ED ladder:

| reference `Z₁(0)` | source | expected count in 32000 | P(observe 0) |
|---|---|---|---|
| `e^{5.9657}` | `n_bath = 2` | 0.5721 | 0.5644 |
| `e^{7.5030}` | `n_bath = 4` | 0.1230 | 0.8843 |
| `e^{9.9898}` | `n_bath = 3` | 0.0102 | 0.9898 |
| `e^{11.129791}` | converged continuum (used) | 0.0033 | 0.9967 |
| `e^{15.6946}` | `n_bath = 5` | 0.000034 | 1.000 |

The expected count is **below one under every rung**, including the coarsest. Observing zero is
therefore the statistically expected outcome, not evidence of a mixing failure, whichever
reference a reader prefers. This is the load-bearing robustness statement for the P6-H C2 audit.

### 6.5 Classification

* Equilibrium probability of the joint-full sector: **estimated**, `~1.0e-07` (up route),
  `~1.5e-07` (dn route), with the assumption-free bound `< 9.4e-05` at 95 %.
* The equilibrium probability itself is therefore **not** "unresolved". The sub-leading channel
  that shares its normalisation — the `up empty` population, §5 — **is** unresolved, and that is
  reported as INCONCLUSIVE rather than folded into the estimate.

---

## 7. What this section does and does not establish

**Establishes:**

1. The joint-full sector is a *single* CT-HYB configuration with exact weight `e^{60}` at this
   point, and the three occupied `k = 0` configurations are exactly degenerate
   (`log w_loc` equal for `(F,F)`, `(F,E)`, `(E,F)` to `< 1e-12`; `(E,E)` weight 1).
2. Its equilibrium probability is `~1e-07`, so its expected count in the P6-H archive is
   `0.003` — three orders of magnitude below one observation.
3. Its absence from 32000 production measurements has probability `≥ 0.56` under *every*
   candidate reference, and `0.997` under the converged one. The absence is expected.
4. Spin independence is **not** valid here and was not assumed.
5. The earlier on-disk reference (`ladder[-1]`, the `n_bath = 5` rung) was wrong, and the
   mechanism is a quadrature convergence sequence read before convergence — demonstrated, not
   asserted.

**Does not establish:**

* That Arm E is healthy. This section contains no sampler validation; that is §5 and §4.
* That P6-H's verdict should change. **P6-H remains FAIL at C2.**
* A resolution of the §5 discrepancy. It is flagged INCONCLUSIVE with a named next experiment.

---

## 8. The discrepancy, and the smallest experiment that would settle it

The channel is: the equilibrium population of `up empty` relative to `up full`, measured two
independent ways at `14×` and `37×` above the reference, with a heavy-tailed estimator and three
correlated observations.

The smallest discriminating experiment is **not** more sweeps of the production chain. It is to
sample the `up full` ensemble directly — the conditional distribution `π(· | up full, k_up = 0)` —
and estimate `E_F[r]` with a controlled sample, since that is the quantity that is heavy-tailed
and that is carrying the entire signal. That is a *new* experiment and is **not authorized** here;
it is named for the decision report's gate question 8 and nothing more is done about it.

---

## 9. Provenance

| item | value |
|---|---|
| analysis tool | `tools/p6i_sector_prob.py` (modified in P6-I: the reference was pinned to the converged continuum `Z₁` by two routes) |
| raw output | `results/p6i_sector_probability.json` |
| source archive | `results/p6h_arm_e_ntau128.npz` (unmodified) |
| sampling performed | **none** |
| superseded on-disk payload | the earlier run that took `ladder[-1] = n_bath = 5` as the reference; its `logZ_imp = 85.31731` and `P_joint_full = 1.011e-11` are **wrong** and are replaced, not reconciled |
| ED ladder in the output | retained as a documented systematic; explicitly **not** the reference |
