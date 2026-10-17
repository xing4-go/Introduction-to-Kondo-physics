# P0 — Physics specification: CT-HYB for the single-orbital Anderson impurity model

**Stage:** P0 (specification only — no production sampler is implemented at this stage)
**Status:** awaiting human review; see `P0_stage_report.md` for the PASS/STOP decision.
**Scope of this document:** model definition, sign conventions, the hybridization kernel, the
segment/kink representation, the determinant convention, the Monte Carlo move set with full
proposal-density derivations, observable estimators, and the exact reference formulas that
P1–P5 will be validated against.

Everything numerical in this document is a *closed-form target*, not a result. No Monte Carlo
has been run. Where a convention is a choice rather than a derivation, it is marked
**[CONVENTION]** and paired with the test that adjudicates it.

---

## 1. Model

### 1.1 Hamiltonian

$$
H=\sum_{k\sigma}\epsilon_k c^\dagger_{k\sigma}c_{k\sigma}
+\epsilon_d\sum_\sigma n_{d\sigma}
+U\,n_{d\uparrow}n_{d\downarrow}
+\sum_{k\sigma}\bigl(V_k c^\dagger_{k\sigma}d_\sigma+\text{h.c.}\bigr),
\qquad n_{d\sigma}=d^\dagger_\sigma d_\sigma .
$$

Assumptions (all held fixed throughout P0–P5):

| Assumption | Statement |
|---|---|
| Impurity | single orbital, spin-½ electrons |
| Interaction | density–density only, `U n↑n↓` (no exchange, no pair hopping) |
| Hybridization | spin-independent, `V_k` real |
| Field | zero magnetic field |
| Ensemble | grand canonical, equilibrium |
| Chemical potential | `μ = 0` (so `ε_k` and `ε_d` are measured from the Fermi level) |
| Conduction band | flat density of states `ρ(ε) = ρ₀` for `|ε| ≤ D`, zero otherwise |
| Broadening | `Γ ≡ π ρ₀ |V|²` |
| Temperature | finite inverse temperature `β` |

**Energy unit.** Unless stated otherwise `Γ = 1`. `D/Γ` and `βΓ` are free parameters.

**Notation discipline (mandatory).** `Δ(τ)` and `Δ(iω_n)` denote the hybridization kernel and
its Matsubara transform. Nothing else in the codebase may be called `Δ` or `delta`. The
impurity Green function is `G_σ`, the local self-energy is `Σ_σ`, the spectral function is
`A_σ(ω)`. Energies `ε_d`, `U`, `D` are always in units of `Γ` in output files (a `units` block
is written with every result).

### 1.2 Parameter dictionary and scan coordinates

The phase-diagram calculation scans

$$
x \;=\; -\frac{\epsilon_d}{U}, \qquad y \;=\; \frac{U}{\Gamma},
\qquad\text{i.e.}\qquad \epsilon_d = -xU,\quad \Gamma = U/y .
$$

`x = 1/2` is the particle–hole (p–h) symmetric line (§5.1). `x` is undefined at `U = 0`; the
scan must never construct `ε_d = -xU` when `U = 0`, and the `U = 0` slice is handled as its own
separate calculation (§5.2).

Internal parameters are always `(ε_d, U, Γ, D, β)`; `(x, y)` are derived labels only.

### 1.3 The physical claim being tested

The metallic single-impurity Anderson model has **no** spontaneous symmetry breaking at zero
field. The quantity mapped in the `(x, y)` plane is therefore a **local-moment crossover map**,
not a phase diagram, and its features must never be labelled as phase transitions, critical
points, or `T_c`/`U_c` lines. Concretely:

* At every parameter point, `⟨S_z⟩ = 0` exactly by symmetry and is never measured as an order
  parameter.
* What changes across the crossover is the **magnitude of the moment fluctuations**
  (`M_loc²`, `C_zz`, `χ_loc`) and the **double occupancy** `D_occ`. These vary smoothly.
* Where a feature looks sharp (e.g. the inflection of `C_eff` vs `y`), it is reported as a
  crossover scale with an uncertainty, never as a critical point.

An arbitrary colour threshold in a heatmap is **not** evidence of a transition.

---

## 2. Hybridization kernel

### 2.1 Definition chain (this fixes the sign convention)

The bath is integrated out. With `G_{k\sigma}(\tau) = -\langle T_\tau c_{k\sigma}(\tau)c^\dagger_{k\sigma}(0)\rangle`
the bare bath Green function, define

$$
\Delta(i\omega_n) \;\equiv\; \sum_k |V_k|^2\, G_k(i\omega_n) \;=\; \sum_k \frac{|V_k|^2}{i\omega_n-\epsilon_k},
\qquad \omega_n=\frac{(2n+1)\pi}{\beta}.
$$

For the flat band this is exactly

$$
\boxed{\;\Delta(i\omega_n)=\frac{\Gamma}{\pi}\int_{-D}^{D}\!\frac{d\epsilon}{i\omega_n-\epsilon}
\;=\;\frac{\Gamma}{\pi}\,\ln\!\frac{i\omega_n+D}{i\omega_n-D}\;}
$$

with the branch fixed by continuity in `ω_n`, giving the closed form used as a numerical target:

$$
\boxed{\;\Delta(i\omega_n)\;=\;-i\,\Gamma\,\operatorname{sgn}(\omega_n)
\left[1-\frac{2}{\pi}\arctan\!\frac{|\omega_n|}{D}\right]\;}
\tag{2.1}
$$

so that `Re Δ(iω_n) = 0` exactly for the symmetric flat band, and
`Im Δ(iω_n) = -Γ sgn(ω_n)` in the wide-band limit `|ω_n| ≪ D`.

**Fourier convention** (used everywhere):

$$
\Delta(i\omega_n)=\int_0^\beta\! d\tau\, e^{i\omega_n\tau}\Delta(\tau),
\qquad
\Delta(\tau)=\frac{1}{\beta}\sum_n e^{-i\omega_n\tau}\Delta(i\omega_n).
\tag{2.2}
$$

The Matsubara sum automatically makes `Δ(τ)` antiperiodic, `Δ(τ+β) = -Δ(τ)`.

### 2.2 The imaginary-time kernel and its numerically stable form

Inserting (2.1) into the second of (2.2) and using the standard Fermi sum
`(1/β)Σ_n e^{-iω_nτ}/(iω_n-ε) = -e^{-ετ}/(1+e^{-βε})` for `0<τ<β`:

$$
\boxed{\;\Delta(\tau)=-\frac{\Gamma}{\pi}\int_{-D}^{D}\! d\epsilon\,
\frac{e^{-\epsilon\tau}}{1+e^{-\beta\epsilon}},\qquad 0<\tau<\beta.\;}
\tag{2.3}
$$

This is **negative on the whole open interval** and has a jump at `τ = 0 (mod β)` (see §2.4).

Direct evaluation of (2.3) overflows: for `ε = -D` and small `τ`, `e^{-ετ} = e^{Dτ}`. Use the
split `∫_{-D}^{0} + ∫_{0}^{D}`, substitute `u = -ε` in the first piece and `u = ε` in the
second, and combine. Every exponential then has a non-positive exponent:

$$
\boxed{\;
\Delta(\tau)=-\frac{\Gamma}{\pi}\int_{0}^{D}\! du\;
\frac{e^{-u\tau}+e^{-u(\beta-\tau)}}{1+e^{-\beta u}},
\qquad 0<\tau<\beta .
\;}
\tag{2.4}
$$

This is the form the implementation must use. It is manifestly
(i) overflow-free, (ii) symmetric under `τ → β-τ`, (iii) negative-definite.

**Proof of the symmetric form.** In the first piece `ε = -u`, `dε = -du`, `ε: -D→0` maps to
`u: D→0`, so
`∫_{-D}^0 dε e^{-ετ}/(1+e^{-βε}) = ∫_0^D du\, e^{uτ}/(1+e^{βu}) = ∫_0^D du\, e^{-u(\beta-\tau)}/(1+e^{-\beta u})`.
In the second piece `ε = u` directly:
`∫_0^D dε e^{-ετ}/(1+e^{-βε}) = ∫_0^D du\, e^{-uτ}/(1+e^{-\beta u})`. Sum and multiply by
`-Γ/π`. ∎

### 2.3 Antiperiodic extension

`Δ(τ)` is defined on `(0,β)` by (2.4). It is extended to all real `τ` by

$$
\Delta(\tau+\beta)=-\Delta(\tau),\qquad
\Delta(\tau)=(-1)^n\Delta(\tau-n\beta),\quad \tau-n\beta\in(0,\beta).
$$

In particular for `x ∈ (0,β)`:

$$
\Delta(-x) = -\Delta(\beta-x) \;>\;0 .
$$

The implementation must expose exactly one function `delta(tau)` that performs this wrapping;
no other code may evaluate `Δ` at a `τ` outside `(0,β)` without it. **This is the single most
common source of sign errors in CT-HYB implementations** — the determinant arguments (§4.5)
are deliberately allowed outside `(0,β)`.

### 2.4 Limits, discontinuities, and exact properties

| Property | Value | Use |
|---|---|---|
| Symmetry | `Δ(τ) = Δ(β-τ)` | unit test |
| Antiperiodicity | `Δ(τ+β) = -Δ(τ)` | unit test |
| Right limit at `τ = 0` | `Δ(0⁺) = Δ(β⁻) = -(Γ/π)D` | unit test |
| Left limit at `τ = 0` | `Δ(0⁻) = +(Γ/π)D` | unit test |
| Jump at `τ=0` | `Δ(0⁺) - Δ(0⁻) = -2DΓ/π = -(Γ/π)∫_{-D}^{D}dε` | consistency |
| Large `β`, `Dτ ≫ 1`, `τ ≪ β` | `Δ(τ) → -(Γ/π)/τ` (the `1/τ` tail) | asymptotics |
| Large `β`, `Dτ ≪ 1` | `Δ(τ) → -(Γ/π)D` | asymptotics |
| `D → ∞` (wide band) | `Δ(τ) = -\frac{\Gamma}{\pi}\sum_{n\ge0}(-1)^n\left[\frac{1}{\tau+n\beta}+\frac{1}{(n+1)\beta-\tau}\right]` | independent kernel |
| `D → ∞` closed form | `Δ(τ) = -\frac{\Gamma}{2\pi\beta}\bigl[\psi(\tfrac{1+\tau/\beta}{2})-\psi(\tfrac{\tau}{2\beta})+\psi(\tfrac{2-\tau/\beta}{2})-\psi(\tfrac{1-\tau/\beta}{2})\bigr]` | independent kernel |

The jump is a real feature of a **finite** bandwidth; it is why the code must never assume
`Δ` is continuous at the origin, and why quadrature on `(0,β)` alone is not sufficient — the
discontinuity is carried by the extension rule of §2.3.

### 2.5 Numerical evaluation strategy

* Integrand in (2.4): `g(u) = (e^{-uτ}+e^{-u(β-τ)})/(1+e^{-βu})` on `u ∈ [0,D]`, smooth and
  positive, decaying on the scale `u ~ 1/min(τ, β-τ)`.
* Primary method: adaptive quadrature (`scipy.integrate.quad`) with
  `epsabs = epsrel = 1e-12`, `limit ≥ 200`, and `points=[1/τ, 1/(β-τ)]` when in range.
* **Forbidden:** evaluating `Δ` by a plain fixed grid in `τ` followed by spline interpolation
  *unless* the grid is refined geometrically near `τ = 0` and `τ = β`, because of the jump at
  the periodic boundary and the rapid variation for `τ ≲ 1/D`.
* **Node grading is mandatory in the quadrature variable too (finding F1, §9.1).** The
  integrand of (2.4) has effective support `u ≲ 1/τ` (from `e^{-uτ}`) and `u ≲ 1/(β-τ)` (from
  `e^{-u(β-τ)}`). A *uniform* Gauss–Legendre grid on `[0,D]` therefore fails when `1/τ ≪ D`:
  the split form is well conditioned, but that alone does **not** make a uniform grid accurate.
  Use `quad` with `points=[1/τ, 1/(β-τ), D/(βτ)]`, or split at `u = c/τ` and substitute;
  a uniform grid is acceptable only when `D·min(τ,β-τ) ≲ 10`. Measured: at `D=1000Γ`, `β=20/Γ`,
  a uniform 4000-node grid gives `Δ(τ=5)` as `-0.0707` (split) vs `-0.0365` (softplus form) —
  both wrong, and disagreeing with each other. **Disagreement between two valid forms of the
  same integral is the signature of this failure**, and is why Test B2's Matsubara round trip
  must be run at large `D/Γ` as well as small.
* Caching is allowed and expected (a determinant rebuild costs `O(k²)` evaluations). Any cache
  must key on `(τ mod β)` and must be invalidated when `β` or `D` changes. Interpolation error
  must be reported as part of the validation of the cache, not assumed.

### 2.6 Validation targets for the kernel (Tests B2, B3)

1. **Matsubara round trip.** Numerically compute `∫₀^β dτ e^{iω_nτ}Δ(τ)` and compare against
   (2.1) for `n = -50 … 50`. Required agreement: `< 1e-10` absolute.
2. **Discrete-bath cross-check.** Discretize `[-D,D]` into `N_b` levels with weights `w_k` and
   couplings `V_k` (`Γ/π = ρ₀|V|²`, so `|V_k|²w_k = Γ/π` per unit energy). Compute
   `Δ_disc(τ) = Σ_k |V_k|² G_k(τ)` with `G_k(τ) = -e^{-ε_kτ}/(1+e^{-βε_k})` directly, and
   compare with (2.4). Required agreement: better than the discretization error, which must
   itself be shown to decrease under refinement.
3. **Analytic limits.** `Δ(0⁺)`, `Δ(β⁻)`, symmetry, antiperiodicity, and the `D→∞` series
   against (2.4) at `D = 2000Γ`.

---

## 3. The Monte Carlo method: expansion, weights, representation

### 3.1 The exact expansion the sampler must reproduce

Expanding `exp(+\int\!\!\int d^\dagger_\sigma\Delta d_\sigma)` (the bath is integrated out with
this sign) and applying Wick's theorem in the atomic ensemble gives, for the single-orbital
model with a spin-diagonal `Δ`,

$$
\boxed{\;
\frac{Z}{Z_{\text{bath}}}
=\sum_{k_\uparrow,k_\downarrow}
\frac{1}{k_\uparrow!\,k_\downarrow!}
\int\prod_{\sigma}\prod_{i=1}^{k_\sigma}\! d\tau_{\sigma i}\,d\tau'_{\sigma i}\;
\det\!\bigl[\Delta_\sigma(\tau_{\sigma i}-\tau'_{\sigma j})\bigr]_{ij}\;
\operatorname{Tr}_{\text{imp}}\!\Bigl[T_\tau\,
e^{-\beta H_{\text{at}}}\prod_{\sigma}\prod_{i=1}^{k_\sigma}
d^\dagger_\sigma(\tau_{\sigma i})\,d_\sigma(\tau'_{\sigma i})\Bigr]
\;}
\tag{3.1}
$$

with `H_at = ε_d Σ_σ n_σ + U n↑n↓`. `Z_bath` is the free bath partition function. The trace is
taken over the four impurity states and is automatically `T_τ`-ordered.

**The ordering inside the trace is part of the definition**: the operator string is written in
the index order `i = 1,2,…,k_σ` for each spin, and `T_τ` sorts it. Permuting the `i` labels
permutes rows and columns of the determinant simultaneously and multiplies the operator string
by the same sign, so the integrand is symmetric — this is what makes the `1/k_σ!` a genuine
symmetrisation factor rather than an approximation.

**Verified consequence used below.** At `k=1`, `U=0`, one spin, with
`h(τ,τ') ≡ ⟨T d^\dagger(τ)d(τ')\rangle_at = -g_0(τ'-τ)` and
`g_0(iω_n) = 1/(iω_n-ε_d)`:

$$
\frac{Z^{(1)}}{Z_b} = \int d\tau\,d\tau'\, \Delta(\tau-\tau')\,h(\tau,\tau')
= -\,Z_{\text{at}}\,\beta\, f(\epsilon_d)\int_0^\beta\! dt\, e^{\epsilon_d t}\Delta(t),
\qquad f(\epsilon)=\frac{1}{e^{\beta\epsilon}+1},
\tag{3.2}
$$

which equals `Z_at` times the order-1 term of the exact Fredholm determinant
`det[1 - g_0(iω_n)Δ(iω_n)]` (§5.2). This analytic check is reproduced by **Test B0**, which
extends it to `k = 2` numerically. It pins the determinant argument ordering: the rows are
indexed by the **creation** times `τ_σi` and the columns by the **annihilation** times
`τ'_σj`, with the argument `τ_i - τ'_j`.

### 3.2 Segment / kink representation

Because `H_at` is diagonal in the occupation basis and the interaction is density–density, the
trace in (3.1) vanishes unless, for each spin, the operators alternate along the contour. The
non-vanishing configurations are therefore in one-to-one correspondence with **occupation
functions** `n_σ : [0,β) → {0,1}` having a finite number of kinks.

**[CONVENTION C1 — the configuration is the occupation function, not a labelled segment set.]**

For each spin σ the configuration is

* a set of `2k_σ` distinct **kink times** on the circle `[0,β)`, at which `n_σ` toggles, and
* the value `n_σ(0⁺) ∈ {0,1}` (equivalently: which kinks are creations).

The expansion order `k_σ` — and therefore the size of the determinant `M_σ` — is the **number
of kink pairs**:

$$
k_\sigma \;=\; \#\{\text{creation times}\} \;=\; \#\{\text{annihilation times}\}.
$$

Writing the kinks as `s_1 < e_1 < s_2 < e_2 < …` (cyclically), the `s_i` are the **creation**
times (where `n_σ` turns on) and the `e_i` the **annihilation** times (where `n_σ` turns off),
with

* **segment** `i`: `[s_i, e_i]` — the interval where `n_σ = 1`;
* **gap** `i`: `[e_i, s_{i+1}]` — the interval where `n_σ = 0`.

Two cases are special and are the ones most often implemented incorrectly:

| Case | `k_σ` | `l_σ` | determinant |
|---|---|---|---|
| `n_σ ≡ 0` (never occupied) | 0 | 0 | `1` (empty 0×0) |
| `n_σ ≡ 1` (always occupied) | 0 | `β` | `1` (empty 0×0) |
| general | `k_σ ≥ 1` | `Σ_i (e_i - s_i)` | `k_σ × k_σ` |

**The `n_σ ≡ 1` state has no kinks, hence `k_σ = 0` and determinant `1`.** It is *not*
represented by a segment of length `β`: a length-`β` segment would carry a spurious factor
`Δ(-β) = Δ(0⁻) = +(Γ/π)D ≠ 1`. Representing it as "one full segment" is a known wrong
implementation and is excluded by Test A (the atomic limit needs the four constant
occupations to sum to `Z_at`, §5.1).

The two `k_σ = 0` states plus the `k_σ ≥ 1` continuum are **not** in one-to-one correspondence
with "sets of segments", which is why C1 is stated in terms of the occupation function. All
moves in §6 are defined on kink pairs, which makes the `n_σ ≡ 1` sector reachable (§6.4).

### 3.3 Local Boltzmann weight

With `l_σ = ∫₀^β dτ\, n_σ(τ)` (total time spin σ is present, `∈ [0,β]`) and
`l_{↑↓} = ∫₀^β dτ\, n_↑(τ)n_↓(τ)` (total double-occupation time):

$$
w_{\text{loc}}(C) \;=\; \exp\!\Bigl(-\epsilon_d\,(l_\uparrow+l_\downarrow) \;-\; U\, l_{\uparrow\downarrow}\Bigr).
\tag{3.3}
$$

Equivalently `w_loc = exp(-∫₀^β dτ [ε_d(n↑+n↓) + U n↑n↓])`. This is exactly the
`T_τ`-ordered atomic trace `Tr[T_τ e^{-βH_at} …]` *up to the overall constant and the sign
convention fixed in §3.5*.

For the four constant occupations this gives `1`, `e^{-βε_d}`, `e^{-βε_d}`, `e^{-β(2ε_d+U)}` —
i.e. the four terms of `Z_at` (§5.1), which is the check that `l_σ` must return `β` for
`n_σ ≡ 1`.

### 3.4 The hybridization determinant: exact convention

**[CONVENTION C2]** For a spin-σ configuration with creation times `s_i ∈ [0,β)` and
annihilation times `e_j` **unwrapped** so that `e_j - s_j ∈ (0,β)` is the length of the
segment created at `s_j` (so `e_j` may exceed `β`):

$$
(M_\sigma)_{ij} \;=\; \Delta_\sigma\!\bigl(s_i - e_j\bigr),
\qquad
\det M_\sigma \text{ of size } k_\sigma\times k_\sigma .
\tag{3.4}
$$

The argument `s_i - e_j` is evaluated with the antiperiodic extension of §2.3; it is allowed to
lie outside `(0,β)`.

**Why `s - e` and not `e - s`.** For a single non-winding segment of length `l`,
`M = Δ(-l) = -Δ(β-l) > 0` because `Δ < 0` on `(0,β)`. For a single *winding* segment
(`n_σ(0⁺)=1`, kinks at `a` (off) and `b` (on), `b < a`): `s = b`, `e = a+β`, so
`s - e = b - a - β = -(β-(b-a))` and `M = Δ(-(β-(b-a))) = -Δ(b-a) > 0`. Both single-segment
cases give `det M > 0`, hence a positive total weight. The reversed convention `e - s` gives
`det M < 0` for `k=1` and a negative total weight — an immediate, detectable error.

### 3.5 Sign of the full weight and the sign problem

**Prediction to be verified, not assumed:**
`w(C) = w_loc(C) · det M_↑ · det M_↓` is **non-negative** for every valid configuration of this
model (`h = 0`, density–density interaction, real `ε_d, U, V_k`), so the average Monte Carlo
sign is `⟨sign⟩ = +1`.

The overall convention sign (whether the trace contributes `+1` or `(-1)^{k}` relative to
(3.3)) is fixed by requiring:

1. the `k=0` sector to sum to `+Z_at` (§5.1), and
2. the `k=1`, `U=0` term to equal (3.2) (§3.1).

The implementation must nevertheless:

* accumulate `sign(C) = sign(w(C))` and never silently discard a negative weight;
* if `⟨sign⟩ < 1-10^{-8}`, reweight every observable as
  `⟨O⟩ = Σ w O / Σ w` (which the sign-tracking form of the estimator already does), report
  `⟨sign⟩` with an error bar in every result file, and **stop** rather than proceed, because
  for this model `⟨sign⟩ < 1` indicates a convention or implementation error, not physics.

---

## 4. Exact reference formulas (the validation targets)

### 4.1 Atomic limit (`Γ = 0`, Test A)

$$
Z_{\text{at}}=1+2e^{-\beta\epsilon_d}+e^{-\beta(2\epsilon_d+U)},
$$

$$
n_d=\frac{2e^{-\beta\epsilon_d}+2e^{-\beta(2\epsilon_d+U)}}{Z_{\text{at}}},
\qquad
n_\uparrow=n_\downarrow=\frac{n_d}{2},
\qquad
D_{\text{occ}}=\frac{e^{-\beta(2\epsilon_d+U)}}{Z_{\text{at}}},
$$

$$
M_{\text{loc}}^2=\langle (n_\uparrow-n_\downarrow)^2\rangle = n_d - 2D_{\text{occ}}
=\frac{2e^{-\beta\epsilon_d}}{Z_{\text{at}}},
$$

$$
C_{zz}(\tau)=\langle S_z^2\rangle=\frac{e^{-\beta\epsilon_d}}{2Z_{\text{at}}}
\quad(\tau\text{-independent}),
\qquad
\chi_{\text{loc}}=\int_0^\beta C_{zz}\,d\tau=\frac{\beta\,e^{-\beta\epsilon_d}}{2Z_{\text{at}}} .
$$

At p–h symmetry (`ε_d = -U/2`) and `βU ≫ 1` this reduces to `χ_loc → β/4`, the free-spin Curie
value — the anchor for the crossover diagnostic of §7.4.

At `Γ = 0` every `k ≥ 1` determinant vanishes, so the sampler must reproduce these numbers with
**zero variance** (only the four constant configurations have nonzero weight) and to machine
precision.

### 4.2 Non-interacting limit (`U = 0`, Test B)

The exact non-interacting solution with the *same* finite-bandwidth `Δ`:

$$
G_\sigma(i\omega_n)=\frac{1}{i\omega_n-\epsilon_d-\Delta(i\omega_n)},
\qquad
A_\sigma(\omega)=-\frac{1}{\pi}\operatorname{Im}\frac{1}{\omega-\epsilon_d-\Delta(\omega+i0^+)}
=\frac{1}{\pi}\frac{\Gamma\,\theta(D-|\omega|)}
{\bigl[\omega-\epsilon_d-\frac{\Gamma}{\pi}\ln\bigl|\frac{\omega+D}{\omega-D}\bigr|\bigr]^2
+\bigl[\Gamma\,\theta(D-|\omega|)\bigr]^2},
$$

$$
n_\sigma=\int_{-\infty}^{\infty}\! d\omega\, f(\omega)A_\sigma(\omega),
\qquad
n_d=2n_\sigma \ (\text{no field}),
\qquad
D_{\text{occ}}=n_\uparrow n_\downarrow=n_\sigma^2 \quad(\text{spins decouple at } U=0),
$$

$$
M_{\text{loc}}^2 = 2n_\sigma(1-n_\sigma),
\qquad
C_{zz}(\tau)=\tfrac14\Bigl[(n_\uparrow-n_\downarrow)^2-\sum_\sigma G_\sigma(\tau)G_\sigma(-\tau)\Bigr],
$$

$$
\chi_{\text{loc}}=\int_0^\beta\! d\tau\,C_{zz}(\tau)
=\tfrac14\Bigl[\beta\,(n_\uparrow-n_\downarrow)^2-\frac{1}{\beta}\sum_{\sigma}\sum_n G_\sigma(i\omega_n)^2\Bigr],
\qquad
G_\sigma(\tau)=\frac{1}{\beta}\sum_n e^{-i\omega_n\tau}G_\sigma(i\omega_n).
$$

At p–h symmetry this simplifies to `C_zz(τ) = -½G(τ)G(-τ)` and

$$
\chi_{\text{loc}}^{U=0,\text{phs}}=\frac{1}{2\beta}\sum_n\frac{1}{(|\omega_n|+\Gamma_n)^2},
\qquad
\Gamma_n \equiv \Gamma\Bigl[1-\tfrac{2}{\pi}\arctan\tfrac{|\omega_n|}{D}\Bigr],
$$

whose `β→0`-temperature limit is `1/(2πΓ)`.

> **Endpoint caveat on `C_zz(τ)` (finding F2, §9.1).** The `C_zz(τ)` formula above is correct
> on the **open** interval `0 < τ < β`. At the endpoints it must return the equal-time value
> `C_zz(0⁺) = C_zz(β⁻) = ⟨S_z²⟩`, and a truncated Matsubara evaluation does **not**: `G(τ)` from
> a truncated sum converges to the *midpoint* of the jump at `τ = 0` (Gibbs), i.e. to `0` rather
> than to `G(0⁺) = -½`, so the product `G(τ)G(-τ)` is driven to `0` and the formula returns
> `0` instead of `⟨S_z²⟩`. Existence of `G(0⁺) ≠ G(0⁻)` is not optional — it is the same
> discontinuity as the spectral sum rule.
>
> Consequences, both mandatory:
> * Any **τ-resolved** tabulation or plot of `C_zz` must set the `τ = 0` and `τ = β` entries
>   explicitly to `⟨S_z²⟩ = ¼(n_d - 2D_occ)` rather than evaluating the sum there.
> * `χ_loc = ∫₀^β C_zz dτ` is **unaffected** in the continuum (the discrepancy is on a
>   measure-zero set), and this was verified: `0.14515174` (spec) vs `0.14515309` (ED). But a
>   *discrete* quadrature of `C_zz` on an `N_τ`-point grid inherits a spurious deficit of order
>   `2⟨S_z²⟩/N_τ` if the endpoints are included naively. **Test H must therefore compare
>   `χ_loc` against the τ-resolved integral computed with a trapezoidal rule that is consistent
>   with the endpoint treatment**, and the tolerance must account for this term.

**Independent thermodynamic check (Test B1a).** For any bath at `U = 0` the partition function
ratio is the exact product

$$
\frac{Z}{Z_{\text{bath}}}=\prod_n\Bigl[1-g_0(i\omega_n)\,\Delta(i\omega_n)\Bigr],
\qquad g_0(i\omega_n)=\frac{1}{i\omega_n-\epsilon_d},
\tag{4.1}
$$

which converges absolutely (the factors → 1). Equation (4.1) tests the kernel, the expansion
formula (3.1), and the determinant convention *simultaneously*, since the order-`k` coefficient
of its expansion defines the exact `k`-th order term of (3.1).

### 4.3 Particle–hole symmetry (Test C)

The model is p–h symmetric under
`d_σ → (-1)^σ d†_σ`, `ε_d → -ε_d - U`, `V_k → -V_k*` (with a symmetric band). Hence at
`ε_d = -U/2` and symmetric `D`:

$$
n_d = 1 \quad\text{exactly},\qquad
D_{\text{occ}} = \langle n_\uparrow n_\downarrow\rangle = \tfrac12 - \tfrac12 M_{\text{loc}}^2 ,
\qquad
C_{zz}(\tau) = C_{zz}(\beta-\tau).
$$

This must hold for every `U` and `β` and is a strong test of the symmetry of the determinant
convention and of the move set (asymmetric proposals show up as a symmetry violation long
before they show up in `n_d` elsewhere).

### 4.4 Hartree–Fock reference (unrestricted, Test HF)

Mean-field decoupling of the interaction (used **only** as a comparison benchmark; never inside
the CT-HYB solver):

$$
E_{d\sigma}=\epsilon_d+U\,n_{d,-\sigma},
\qquad
n_{d\sigma}=\int d\omega\, f(\omega)\,A_\sigma(\omega),
\qquad
A_\sigma(\omega)=-\frac{1}{\pi}\operatorname{Im}\frac{1}{\omega-E_{d\sigma}-\Delta(\omega+i0^+)} .
$$

Self-consistency is solved to tolerance `1e-12` in `|n↑-n↓|`. In the wide-band limit
(`D/Γ → ∞`), `T → 0`:

* Linearising about the p–h symmetric solution `n_σ = ½ + δ_σ` gives the Stoner-type condition
  `U·N_0 = 1` with `N_0 = ∫dω(-f'(ω))A(ω)`, and at `T=0` `N_0 = A(0) = 1/(πΓ)`. Hence

$$
\boxed{\;U_c = \pi\Gamma \quad\text{at}\quad \epsilon_d=-U/2\;}
$$

  recovering the required result.

* Away from p–h symmetry, with `E_d = ε_d + U/2 = U(1/2 - x)`, the same condition
  `U = \pi(E_d^2+\Gamma^2)/\Gamma` gives the **HF critical line**

$$
U_c(x)=\frac{1-\sqrt{1-4\pi^2(x-\tfrac12)^2}}{2\pi\,(x-\tfrac12)^2},
\qquad \text{real for } |x-\tfrac12| \le \frac{1}{2\pi}\approx 0.1592,
\qquad U_c(\tfrac12)=\pi .
$$

  So the mean-field instability occupies a *wedge* of half-width `1/(2π)` in `x`, not a single
  line. (Finite `D/Γ` and finite `β` shift `U_c` upward; the comparison must be made at large
  `D/Γ` and low `β^{-1}`, and any residual shift must be reported, not absorbed.)

**Why the HF and CT-HYB quantities are different objects** (required comparison, §8 of the
task):

| | Hartree–Fock | CT-HYB |
|---|---|---|
| order parameter | `m = ½⟨n_↑-n_↓⟩` — spontaneously nonzero, breaks `SU(2)` | `⟨S_z⟩ ≡ 0` by symmetry; *never* nonzero |
| what is computed | symmetry-broken mean field, an artefact of the decoupling | exact equilibrium averages |
| fluctuation measure | none — HF is a single Slater determinant | `M_loc² = ⟨(n↑-n↓)²⟩` (instantaneous), `C_zz(τ)`, `χ_loc` |
| character of the change | genuine (mean-field) phase transition | smooth crossover |
| meaning of `U_c` | where the mean-field solution becomes unstable | coincides with the scale where the exact local moment forms, but is *not* a transition |

A nonzero HF `m` does **not** predict a nonzero `⟨S_z⟩` in the exact solution; it predicts that
mean-field theory has failed. The correct exact-signature of the same physics is the growth of
`M_loc²` toward 1 and of `C_eff ≡ 4χ_loc/β` toward 1.

**Numerical guidance for the HF benchmark (finding F4, §9.1).** `U_c` must be located from the
**linear-stability condition**

$$
U_c=\frac{1}{N_0(E_d)},\qquad
N_0(E_d)=\int d\omega\,(-f'(\omega))\,A(\omega;E_d)\;\xrightarrow{T\to0}\;A(0;E_d),
\qquad E_d=\epsilon_d+\tfrac{U}{2},
\tag{4.4}
$$

or by a Newton solve for the polarised root with a **polarised seed**. It must **not** be located
by watching a damped fixed-point iteration starting from the symmetric solution: near `U_c` the
symmetric point is still a fixed point and the broken-symmetry root grows only algebraically
(critical slowing down), so an iteration cap makes the apparent threshold depend on the cap and
the damping. At `T=0` and p–h symmetry `N_0 = A(0) = \Gamma/(\pi\Gamma^2) = 1/(\pi\Gamma)`, so
`U_c = \pi\Gamma` — verified to machine precision (relative difference `0.00e+00`). At finite
`T`, `N_0 < A(0)` and `U_c` shifts **upward**, by `U_c \simeq \pi\Gamma[1 + (\pi^2/6)T^2(-A''(0)/A(0))]`;
this finite-`β` and finite-`D` shift is the systematic of open item O5 and must be reported with
the comparison, not absorbed into `U_c`.

---

## 5. Monte Carlo engine: state space, measure, and moves

### 5.1 Configuration space and measure

**[CONVENTION C3 — the measure.]** For a configuration with `k_σ` kink pairs per spin, the
unnormalised measure on configuration space is

$$
d\mu(C)=\frac{1}{k_\uparrow!\,k_\downarrow!}\prod_{\sigma}\prod_{i=1}^{k_\sigma} ds_i\,dl_i ,
\qquad\text{so}\qquad
Z \propto \int d\mu(C)\; w_{\text{loc}}(C)\,\det M_\uparrow \det M_\downarrow .
\tag{5.1}
$$

The `1/k_σ!` is the residual of the `1/k_σ!` in (3.1) after passing from the ordered tuple
`(τ_{σi}, τ'_{σi})` to the unordered kink set (the map is `k_σ!`-to-one). It is **not**
optional and it is exactly what the `(k+1)^{-2}` in the acceptance ratio of §5.2 encodes.
Working with the density

$$
\rho(C)\;=\;\frac{w_{\text{loc}}(C)\,\det M_\uparrow \det M_\downarrow}{k_\uparrow!\,k_\downarrow!}
\tag{5.2}
$$

with respect to the **labelled** measure `∏ ds dl` removes all `1/k!` bookkeeping from the
move derivations.

### 5.2 Metropolis–Hastings rule used

For a move proposing `C → C'` with forward *probability density* `q(C→C')` (probability per
unit labelled-measure at the destination) and reverse probability `q(C'→C)`:

$$
A(C\to C')=\min\Bigl(1,\;\frac{\rho(C')\,q(C'\to C)}{\rho(C)\,q(C\to C')}\Bigr).
\tag{5.3}
$$

Equivalently, in flow-balance form (which is the form used below because it is unambiguous when
the two spaces have different dimension):

$$
\rho(C)\,\bigl[\text{labelled measure at } C\bigr]\,q(C\to C')\,A(C\to C')
=
\rho(C')\,\bigl[\text{labelled measure at } C'\bigr]\,q(C'\to C)\,A(C'\to C).
\tag{5.4}
$$

**Every proposal-measure factor is written out explicitly below.** No factor may be dropped.

### 5.3 The move set

| # | Move | Changes `k_σ` | Purpose |
|---|---|---|---|
| M1 | insert / remove a kink pair | `k_σ → k_σ ± 1` | changes expansion order |
| M2 | shift a kink | `k_σ` unchanged | relaxes segment lengths |
| M3 | spin-σ complement (global) | `k_σ` unchanged | connects the `n_σ≡0` and `n_σ≡1` sectors |

**M1 — insert / remove a kink pair.**

*Forward (insert).* Pick spin σ with probability ½; draw `s` uniformly in `[0,β)` (density
`1/β`); draw a length `l` from a normalised density `p_l(l)` on `(0,β)` (recommended:
truncated exponential with mean `τ_prop`, `p_l(l) = e^{-l/τ_prop}/[\tau_prop(1-e^{-β/\tau_prop})]`).
Propose to toggle `n_σ` on the interval `[s, s+l]`. The proposal is **valid only if the
interval contains no existing kink of spin σ**; otherwise `C' = C` (rejected). Toggling adds
exactly two kinks, so `k_σ → k_σ+1`, whether the interval is inside a segment or inside a gap.

*Reverse (remove).* From `C'`, pick one of the `k_σ+1` kink pairs of spin σ uniformly
(probability `1/(k_σ+1)`) and delete it.

*Derivation of the acceptance.* Insertion at `k_σ = k`:
labelled measure grows by `ds\,dl`; `ρ(C')/ρ(C) = (w'/w)·(k!/(k+1)!) = (w'/w)/(k+1)`.
Flow balance (5.4):

$$
\rho(C)\,(\text{d}s\,\text{d}l)\, \underbrace{\tfrac12\tfrac1\beta p_l(l)\,\text{d}s\,\text{d}l}_{\text{proposal}}\;A
=
\rho(C')\,\Bigl(\text{d}s\,\text{d}l\cdot\text{d}s\,\text{d}l\Bigr)\,
\underbrace{\tfrac12\tfrac{1}{k+1}}_{\text{reverse}}\;A'
$$

$$
\Longrightarrow\quad
\frac{A(C\to C')}{A(C'\to C)}
=\frac{w'}{w}\cdot\frac{k!}{(k+1)!}\cdot\frac{1}{k+1}\cdot\frac{\beta}{p_l(l)}
=\frac{w'}{w}\,\frac{\beta}{(k_\sigma+1)^2\,p_l(l)} .
$$

Hence

$$
\boxed{\;
A_{\text{ins}}=\min\Bigl(1,\;\frac{w'}{w}\,
\frac{\beta}{(k_\sigma+1)^2\,p_l(l)}\Bigr),
\qquad
A_{\text{rem}}=\min\Bigl(1,\;\frac{w'}{w}\,
\frac{(k_\sigma)^2\,p_l(l')}{\beta}\Bigr)\;}
\tag{5.5}
$$

where for the removal the reverse move is the insertion of the deleted segment whose length
`l'` is known, so `p_l(l')` appears with the roles exchanged.

> **Highest-risk item in the whole project.** The factor `(k_σ+1)^{-2}` contains both
> `k!/(k+1)! = 1/(k+1)` (from the measure, C3) and `1/(k+1)` (from the uniform removal choice).
> Implementations that use `(k_σ+1)^{-1}` — i.e. that omit the `1/k!` from the configuration
> measure — are self-consistent *only if* the weights are normalised to match, and mixing the
> two conventions is the classic CT-HYB bug. **Test D decides this numerically**, by requiring
> the exact stationary distribution on a discretised configuration space. If Test D fails at
> `k ≥ 1`, this factor is the first suspect and P0's combinatorial derivation must be
> re-examined *before* any other debugging.

**M2 — shift a kink.**

*Proposal.* Pick spin σ with probability ½; pick one of the `k_σ` kink pairs uniformly
(`1/k_σ`); pick one of its two kinks (start / end) with probability ½; draw
`δ ~ Uniform(-a, a)` with density `1/(2a)`; move that kink by `δ`. Reject (set `C'=C`) if the
move would cross a neighbouring kink, make a segment length leave `(0,β)`, or create overlap.

*Acceptance.* `k_σ` is unchanged and the proposal is symmetric (the reverse move picks the same
pair/kink with density `1/(2a)` at shift `-δ`), so all factors cancel:

$$
\boxed{\;A_{\text{shift}}=\min\bigl(1,\;w'/w\bigr).\;}
\tag{5.6}
$$

Symmetry of the *valid* shift set is what makes (5.6) exact: if `C → C'` by `δ` is valid then
`C' → C` by `-δ` is valid, because validity depends only on `(C,C')` being free of overlap and
crossing. Any implementation that clamps rather than rejects must re-derive (5.6) — clamping
breaks the symmetry.

**M3 — complement move (ergodicity insurance).**

*Proposal.* With probability ½ pick σ, and propose the configuration in which `n_σ` is replaced
by `1 - n_σ` (segments ↔ gaps; the `n_σ≡0` and `n_σ≡1` states swap). This is an involution, so
`q(C→C') = q(C'→C) = ½` and

$$
\boxed{\;A_{\text{compl}}=\min\bigl(1,\;w'/w\bigr).\;}
\tag{5.7}
$$

M3 preserves `k_σ` (a configuration with `k` segments has `k` gaps). It is what makes the
`k_σ = 0, n_σ ≡ 1` sector reachable: under M1 alone, a fully occupied spin has no gap to insert
into and no kink pair to remove, so it is an absorbing state — a fatal ergodicity failure that
happens to be invisible in most test observables. Test E must prove that the state is visited
and left.

### 5.4 Ergodicity argument (to be confirmed by Test E)

With `(M1, M2, M3)`:

* any two configurations with the same `k_σ` are connected by `M2` (kinks can be walked around
  the circle, one at a time, without crossing);
* `M1` changes `k_σ` by ±1, so all orders are connected;
* `M3` connects the two `k_σ=0` states to the `k_σ ≥ 1` sector and back.

Both spin sectors are updated by drawing σ independently in each move, and the interaction
couples them through `l_{↑↓}`, so the joint space is connected. **This is an argument, not a
proof; Test E is the proof obligation.**

### 5.5 Random numbers and reproducibility

* Single `numpy.random.Generator` of type `PCG64` per chain, seeded explicitly.
* Recommended seeding: `seed = base_seed + 10^6·chain_id + point_index`, with `base_seed`,
  `chain_id`, `point_index` all written to the result file.
* Per-move-type substreams (`SeedSequence.spawn`) so that the acceptance-rate bookkeeping of
  one move cannot alter the random stream consumed by another — this makes acceptance rates
  reproducible across configuration changes.
* **Forbidden:** `numpy.random.seed`/legacy `RandomState`, any unseeded generator, and any
  re-seeding mid-chain except for the explicit "restart from stored configuration" feature.

### 5.6 Determinant handling

P3 must use **direct recomputation** of `det M_σ` for every accepted configuration. This is
`O(k³)`, which is acceptable for a reference implementation at the orders actually visited for
a single orbital (`⟨k_σ⟩ ≲ 30`). Fast updates (Sherman–Morrison / delayed update) are
**forbidden in P3 and P4** and may only be introduced after every mandatory validation has
passed, as a separate, separately-validated stage, with an explicit test that the fast update
agrees with direct recomputation on randomly generated configurations.

### 5.7 Sampling protocol

* Thermalisation `N_therm` sweeps from a cold start (empty configuration), discarded.
* `N_sweeps` sweeps between measurements; each "sweep" = one attempted M1 + one attempted M2 per
  spin (and one M3 with a configurable probability, e.g. attempted every 10th sweep).
* Measurements at the end of each sweep: `l_↑`, `l_↓`, `l_{↑↓}`, `k_↑`, `k_↓`, `sign`, and the
  τ-resolved correlator contributions (§6.4).
* `N_therm`, `N_sweeps`, `N_meas` are never adjusted to make a failing test pass. If a test
  fails, the failure is diagnosed; increasing sweeps is only allowed as a *stated* remedy for a
  statistical-accuracy failure, never for a systematic one.

---

## 6. Observables

All expectation values are computed with the sign-weighted estimator
`⟨O⟩ = Σ_C w(C)O(C) / Σ_C w(C)` (which reduces to the ordinary average when `⟨sign⟩ = 1`).

### 6.1 Occupation and double occupancy

$$
n_\sigma=\frac{\langle l_\sigma\rangle}{\beta},
\qquad
n_d=n_\uparrow+n_\downarrow,
\qquad
D_{\text{occ}}=\frac{\langle l_{\uparrow\downarrow}\rangle}{\beta}.
$$

### 6.2 Local moment

$$
\boxed{\;M_{\text{loc}}^2=\bigl\langle n_\uparrow+n_\downarrow-2D_{\text{occ}}\bigr\rangle
=\frac{\bigl\langle l_\uparrow+l_\downarrow-2\,l_{\uparrow\downarrow}\bigr\rangle}{\beta}
=\bigl\langle (n_\uparrow-n_\downarrow)^2\bigr\rangle.\;}
$$

Per-configuration estimator: `(l_↑ + l_↓ - 2l_{↑↓})/β`. At p–h symmetry this lies in `[½,1]`.

### 6.3 Spin correlation and local susceptibility

`S_z = ½(n_↑ - n_↓)`, so `C_zz(τ) = ¼⟨(n_↑(τ)-n_↓(τ))(n_↑(0)-n_↓(0))⟩`.

* **τ-resolved estimator (translation averaged).** Because the model is translation invariant,
  for each configuration average over the origin:

$$
C_{zz}(\tau)=\frac{1}{4\beta}\int_0^\beta\! dt\,
\bigl\langle (n_\uparrow(t{+}\tau)-n_\downarrow(t{+}\tau))(n_\uparrow(t)-n_\downarrow(t))\bigr\rangle ,
$$

  implemented as total overlaps between each spin's kink set and its `τ`-shift. This is exact
  (no `O(1/N)` noise from single-site sampling) and costs `O(k²)` per `τ` bin.
* **Zero-cost estimator for the integral.**

$$
\boxed{\;\chi_{\text{loc}}=\int_0^\beta\! d\tau\,C_{zz}(\tau)
=\frac{1}{\beta}\Bigl\langle\Bigl(\int_0^\beta\! d\tau\,S_z(\tau)\Bigr)^{\!2}\Bigr\rangle
=\frac{\bigl\langle (l_\uparrow-l_\downarrow)^2\bigr\rangle}{4\beta}.\;}
\tag{6.1}
$$

  (Proof: `∫₀^β dτ⟨S_z(τ)S_z(0)⟩ = (1/Z)Σ_{mn}e^{-βE_m}|S^z_{mn}|²(e^{β(E_m-E_n)}-1)/(E_m-E_n)`
  for `m≠n` and `β(S^z_{mm})²` for `m=n`; `(1/β)⟨(∫S_z)²⟩` gives the identical expression.)
  Equation (6.1) is an **independent, low-variance estimator** and gives a free consistency
  test against the binned `∫₀^β C_zz(τ)dτ` (Test H).

* Expected symmetries: `C_zz(τ) = C_zz(β-τ)`; `C_zz(0⁺) = ⟨S_z²⟩ > 0`.

### 6.4 Crossover diagnostics (notation: `C_eff`)

Define the dimensionless effective Curie weight

$$
C_{\text{eff}} \;\equiv\; \frac{4\chi_{\text{loc}}}{\beta} \;=\; 4\,\bigl\langle S_z^2\bigr\rangle_{\text{eff}}
\;\in\; [0,1],
$$

which → `1` for a free local moment (atomic p–h limit) and → `0` for a fully screened moment.
`C_eff` and `M_loc²` are the two primary crossover diagnostics, together with
`D_occ = (1-M_loc²)/2` at p–h symmetry. **None of them is an order parameter.**

### 6.5 Auxiliary diagnostics (every run)

expansion order `⟨k_↑⟩`, `⟨k_↓⟩` and their histograms; acceptance rate and attempt count per
move type; integrated autocorrelation time `τ_int` per observable; average sign `⟨sign⟩` with
error; number of negative-weight configurations encountered; effective sample size
`N_eff = N/(2τ_int)`.

---

## 7. Statistics

1. **Never** compute an error bar from `σ/√N` over raw correlated samples.
2. Binning: group the (post-thermalisation, post-sweep) time series into `n_b` bins of `b`
   samples; compute the bin-mean variance; the estimate `b·Var(bin means)` plotted against `b`
   must reach a **plateau**; use the plateau value as the squared error and report the plateau
   range.
3. Autocorrelation: estimate `τ_int = ½ + Σ_{t=1}^{W} ρ(t)` with Sokal's automatic window
   `W ≥ c·τ_int(W)`, `c ≈ 6`; require `W ≪ N/10` and report `τ_int` for every observable.
4. Cross-check: binning plateau and `τ_int` must agree within `20%`; disagreement means the
   chain is too short and the run is flagged `INSUFFICIENT`.
5. Derived quantities (ratios, `C_eff`, differences) use **jackknife** over bins, never naive
   error propagation.
6. Two independent chains agreeing within errors is not sufficient — Test G requires the
   reduced `χ²` over `≥10` chains to be `≈ 1` *and* the error to scale as `N^{-1/2}`.

---

## 8. Software architecture constraints

```text
anderson_cthyb/
├── AGENTS.md            stage protocol, PASS/STOP rules
├── README.md
├── pyproject.toml
├── config/default.yaml
├── docs/
│   ├── P0_physics_spec.md      <- this file
│   ├── P0_test_matrix.md
│   └── P0_stage_report.md
├── src/
│   ├── model.py          Parameters, derived coordinates, validation of input
│   ├── hybridization.py  Δ(τ), Δ(iω_n), discrete-bath mode, caching, quadrature
│   ├── segments.py       kink/occupation representation, l_σ, l_{↑↓}, overlaps
│   ├── local_weight.py   w_loc, atomic Boltzmann weights, four-state helpers
│   ├── determinant.py    M_σ build, det, sign tracking (direct recomputation only)
│   ├── updates.py        M1/M2/M3 proposals + acceptance (5.5)-(5.7)
│   ├── sampler.py        chain driver, RNG streams, thermalisation, measurement loop
│   ├── observables.py    §6 estimators, τ-resolved C_zz
│   ├── statistics.py     binning, τ_int, jackknife, result records
│   ├── hartree_fock.py   §4.4 self-consistency + critical line
│   └── phase_scan.py     (x,y) grid driver, per-point validation gate
├── tests/
│   ├── test_hybridization.py
│   ├── test_atomic.py
│   ├── test_noninteracting.py
│   ├── test_symmetry.py
│   ├── test_detailed_balance.py
│   ├── test_ergodicity.py
│   ├── test_exact_diagonalization.py
│   └── test_statistics.py
├── benchmarks/
└── results/
```

Rules:

* `src/` must not import `matplotlib`. Plotting lives in `benchmarks/` and `phase_scan`
  post-processing only. The Monte Carlo solver is independent of all plotting code.
* Every result file (`.json`) records: physical parameters **and** units, `(x,y)` coordinates,
  RNG generator/seed/streams, sampling counts, per-observable value ± error ± `τ_int` ± `N_eff`,
  `⟨sign⟩`, per-move acceptance rates, order statistics, the **validation status** of every
  mandatory test at that parameter point, and a git-commit hash or `null`.
* `config/default.yaml` is the single source of run defaults; every run writes the fully
  resolved config next to its results.
* Unit tests use fixed seeds and explicit tolerances. A test never adapts its tolerance to the
  implementation.

---

## 9. Analytic audit of this specification (performed during P0)

The closed forms fixed above were checked numerically against **independent** routes before
being frozen. Scripts were kept outside the project tree; no `src/` module was written. All
comparisons below are against a *different* expression for the same quantity, not against the
same expression re-evaluated.

| # | Check | Independent route | Result |
|---|---|---|---|
| A1 | `Δ(iω_n)` closed form (2.1) | direct `quad` of `(Γ/π)∫_{-D}^{D}dε/(iω_n-ε)` | **PASS**, max abs error `≤ 5.6e-16`, for `βΓ∈{5,20}`, `D/Γ∈{2,10,1000}`, `n=-50…50` |
| A2 | `Δ(τ)` split form (2.4) | softplus-stable form of (2.3), `-(Γ/π)∫_{-D}^{D}dε e^{-ετ-softplus(-βε)}` | **PASS** for `D/Γ ∈ {2,10}`: `≤1.8e-13`; both forms converge under node refinement. **FAIL at `D=1000Γ`** with a uniform grid — see §2.5, node grading is mandatory |
| A3 | `Δ(0⁺) = -(Γ/π)D`, `Δ(τ)=Δ(β-τ)` | direct evaluation of (2.4) | **PASS**, `Δ(ε→0⁺)` matches `-(Γ/π)D` to `1e-6` at `D=2,10`; symmetry to `5.3e-15` |
| A4 | Atomic-limit identities `M_loc²=n_d-2D_occ=2e^{-βε_d}/Z_at`, `χ_loc→β/4` | direct algebra over 36 `(β,ε_d,U)` points | **PASS** to `1e-14`; `χ_loc = β/4` at p–h symmetry for `βU ≫ 1` to 10 dp |
| A5 | `U=0`: `D_occ = n_σ²`, `M_loc² = 2n_σ(1-n_σ)` | exact diagonalization, `N_b = 3` discrete bath | **PASS** exactly (`D_occ = 0.25000000 = 0.5²`, `M_loc² = 0.50000000`) |
| A6 | `C_zz(τ)` (4.2) | exact diagonalization, same bath | **PASS in `0<τ<β`** (7–8 significant digits). **FAILS at `τ→0⁺, β⁻`**: returns `0` instead of `⟨S_z²⟩`. See the endpoint caveat in §4.2 |
| A7 | HF `U_c = πΓ` at p–h symmetry | `1/A(0)` with `A` from the exact HF Green function | **PASS**, `A(0)=0.3183098862=1/π` exactly, `1/A(0)=π` to `0.00e+00` relative; spectral sum rule `∫A dω = 1.0000000000` |

### 9.1 Findings that changed the specification

**F1 — node grading is required, not merely advisable (§2.5).** The split form (2.4) removes
overflow but does **not** by itself guarantee accuracy: at `D=1000Γ`, `β=20/Γ`, a uniform
4000-node Gauss–Legendre grid returns `Δ(τ=5) = -0.0707` from (2.4) and `-0.0365` from (2.3) —
two valid forms of the same integral disagreeing by a factor of two. Both are quadrature errors.
The diagnostic is the disagreement itself; §2.5 now mandates `points=[1/τ, 1/(β-τ), D/(βτ)]` or
an equivalent substitution.

**F2 — `C_zz(τ)` endpoint caveat (§4.2).** The ED reference gives
`C_zz(0⁺) = +0.12500000 = ⟨S_z²⟩` exactly, and the §4.2 formula reproduces the entire curve in
the open interval but returns `0` at the endpoints. The mechanism is the Gibbs phenomenon on the
`G(τ)` jump: a truncated Matsubara sum converges to the midpoint (`0`), not to the one-sided
limit (`G(0⁺) = -½`). Two consequences are now mandatory: τ-resolved output must over-write the
endpoint values with `⟨S_z²⟩`, and Test H's tolerance must absorb the `O(2⟨S_z²⟩/N_τ)` deficit of
a naive trapezoid. `χ_loc` itself is unaffected — confirmed against ED (`0.14515174` vs
`0.14515309`).

**F3 — a hypothesised "missing constant" in `C_zz` was REFUTED.** Re-deriving by hand suggested
the formula might be missing a `+½n(1-n)` term. The ED shows it is not: adding that term gives
`0.125` in the middle of the interval where ED gives `~0`. The formula as written is correct;
only its endpoint evaluation is not. Recorded because the wrong "fix" is superficially plausible
and would have silently corrupted the τ-resolved correlator.

**F4 — how to locate the HF `U_c` (§4.4).** A damped fixed-point iteration starting from the
symmetric solution cannot locate `U_c`: the symmetric point remains a fixed point, and near
criticality the polarised root grows only algebraically. A polarised-seed solve does show the
correct qualitative behaviour (`|m| = 0` at `U=3.0/Γ`, `0.065` at `U=3.15/Γ`, `βΓ=50`), but the
apparent threshold moves with the iteration cap. `U_c` must come from the linear-stability
condition (4.4).

## 10. Open items carried into P1–P5

| ID | Item | Status | Resolved by |
|---|---|---|---|
| O1 | Combinatorial factor `(k_σ+1)^{-2}` in (5.5) | **open — highest risk** | Test D2 (exact stationary distribution) |
| O2 | Overall sign convention of `w_loc·det M` (§3.5) | open | Test B0 (`k=1,2` vs (4.1)) and Test A |
| O3 | Ergodicity of the `n_σ≡1` sector | open | Test E1/E3 |
| O4 | τ-grid / interpolation error of the cached kernel | open; §2.5 now constrains the scheme | Test B2, at `D/Γ = 1000` **and** small |
| O5 | Finite `D/Γ`, `β` shift of HF `U_c = πΓ` | **quantified** (`U_c↑` as `1+O(T²)`, `T=0` value exact) | §4.4 |
| O6 | Whether `⟨sign⟩ = 1` holds at all `(x,y)` | open | Test G4 (recorded at every point) |

**No production scan may run until O1–O4 are closed.**
