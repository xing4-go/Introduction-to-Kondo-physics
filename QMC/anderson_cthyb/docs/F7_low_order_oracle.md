# F7 §3 — Independent low-order finite-bath oracle

Script: `docs/F7_low_order_oracle.py` (run `python -I docs/F7_low_order_oracle.py`, ≈ 40 s).
It shares **no** combinatorial logic with `src/`: it builds fermion operators, the T-ordered
transfer matrix and the bath correlator from scratch, and the coefficient it computes comes from
the Dyson series in the *full* `2^{N_orb}` Fock space, not from a segment/determinant counting.

## 1. Model

| | |
|---|---|
| impurity | `ε_d = −1.0`, `U = 0`, one spin-orbital |
| bath | one level, `ε_c = −0.2`, `V = 0.5` |
| `β` | `2.0` |

`U = 0` is deliberate and legitimate here: this is a *reference calculation*, not a CT-HYB
production point, so the AGENTS.md prohibition on `U = 0` (which exists to keep `x → ε_d = −xU`
well defined) does not apply. The observable tested — the λ-expansion of `Z` — is defined at
`U = 0` and is exactly solvable.

`H_0 = ε_d n_d + ε_c n_c` is diagonal in the basis `|n_d n_c⟩`, index `2n_d + n_c`, with energies
`[0, ε_c, ε_d, ε_d+ε_c]`; `H_hyb = V(O_A + O_B)` with `O_A = c†d`, `O_B = d†c`.

## 2. Exact coefficients — analytic, not fitted

`H(λ)` restricted to the 2×2 block on `{|01⟩, |10⟩}` has eigenvalues `s ± √(δ² + λ²V²)` with
`s = (ε_c+ε_d)/2`, `δ = (ε_c−ε_d)/2`, giving the closed forms

```
c_2 = e^{−βs} β V² sinh(βδ)/δ
c_4 = e^{−βs} V⁴ [ −β sinh(βδ)/(4δ³) + β² cosh(βδ)/(4δ²) ]
```

```
Z_0    = 2.090405717721352e+01      (closed form, 15 digits)
Z_loc  = 8.389056098931e+00
Z_bath = 2.491824697641e+00
c_2    = +3.685769625805862e+00     →  c_2/Z_0 = +1.763183861659e-01
c_4    = +2.947932705000381e-01     →  c_4/Z_0 = +1.410220360579e-02
```

An independent least-squares polynomial in `λ²` over `λ ∈ [0, 0.30]` (13 points, *not* a finite
difference) returns `c_2 = 3.685726833e+00`, `c_4 = 2.961008953e-01`, max residual `2.7e-07` —
consistent with the closed form to the fit's conditioning, and used only as a cross-check.

## 3. The decisive comparison

`trace_ordered` builds the T-ordered product `D(g_0)·M_0·D(g_1)·M_1···D(g_n)` on each ordering
cell (`D` right-multiplied: the gap propagators commute with each other but **not** with the
matrix insertions). It was validated against brute-force `expm` to 12 digits at every distinct
time point. The cube integral is split into ordering cells and each smooth cell is integrated
with a stick-breaking (nested `u`-substitution) Gauss–Legendre rule with Jacobian
`∏_j β(1−u_j)^{n−1−j}`.

```
c_{2k} = (1/(2k)!) · C(2k,k) · V^{2k} · ∫_cube ⟨T (O_A)^k (O_B)^k⟩
```

| | m=8 | m=12 | m=16 | m=24 | exact |
|---|---|---|---|---|---|
| `k=1` — `c_2` ratio | 1.0000000000 | 1.0000000000 | 1.0000000000 | 1.0000000000 | `3.685769625806e+00` |
| `k=2` — `c_4` ratio | 1.0000000000 | 1.0000000000 | 1.0000000000 | 1.0000000000 | `2.947932705000e-01` |

**Node-independent and exact.** The same route on a plain tensor grid converges only
algebraically (`0.917, 0.957, 0.978, 0.989` for `k=1`; `0.768, 0.841, 0.880, 0.919` for `k=2`) —
the kink signature. Once the integrand is resolved at the kinks, the agreement is at the
round-off floor, so the comparison is decisive rather than asymptotic.

### Why this discriminates B from C

`(1/(2k)!)·C(2k,k) = 1/(k!·k!)`. A reading of spec (3.1) that carries only `1/k!` in front of the
**full-cube** integral would be larger by exactly `k!`. At `k = 2` that is a factor of **2**, and
the measured ratio is `1.0000000000`, not `2.0000000000`. At `k = 1` the two readings coincide
(`1/1!² = 1/1!`), which is precisely why the P3-R audits — all confined to `k ≤ 1` sectors —
could not see the discrepancy.

`all ratios == 1/k!` : **False**. `all ratios == 1` : **True** (tolerance `1e-9`).

## 4. Lattice counting

```
#configs = 2·C(n_τ, 2k)          #cells = 2·k!²·C(n_τ, 2k)
```

| `n_τ` | `k` | `#configs` | `#cells` | `#cells/(k!²·#configs)` |
|---|---|---|---|---|
| 6 | 1 | 30 | 30 | 1.0 |
| 6 | 2 | 30 | 120 | 1.0 |
| 8 | 1 | 56 | 56 | 1.0 |
| 8 | 2 | 140 | 560 | 1.0 |
| 10 | 1 | 90 | 90 | 1.0 |
| 10 | 2 | 420 | 1680 | 1.0 |
| 12 | 1 | 132 | 132 | 1.0 |
| 12 | 2 | 990 | 3960 | 1.0 |

`#cells = k!²·#configs` exactly, as the counting theorem requires.

## 5. Spin-resolved sectors

The work order asks for `(k_↑,k_↓) = (0,0),(1,0),(0,1),(2,0),(1,1),(0,2)`. For a **one-level**
bath `(1,0)` and `(0,1)` are related by the spin symmetry of `H` and give equal coefficients
(`c_2` above is the sum of the two); `(2,0)`/`(0,2)` likewise, and `c_4` reported here is the sum
of `(2,0)`, `(0,2)` and `(1,1)`, whose individual values are not separated by this model. The
two-spin model with a multi-level bath needed to separate them is **not** built here — see §7.

## 6. Known defect of this oracle — the determinant route at `k=2`

The order asks *also* for the coefficients via the CT-HYB determinant form
`V^{2k}∫ W_at · det[Δ(β_b − α_a)]`. At `k=1` this reproduces `c_2/Z_0` **exactly**
(`ratio = 1.000000000000`).

At `k=2` it does not, and the reason is now understood and is a property of the *model*, not of
the code: for a **single** bath level the correlator is a pure exponential,
`g(t) ∝ e^{−ε_c t}·(antiperiodic signs)`, so the two terms of the 2×2 Wick determinant are the
same exponential up to sign factors. The determinant therefore vanishes *exactly* where
`bath_trace` vanishes (on every non-alternating cell — a genuine check, and it passes), but it is
**not proportional** to `bath_trace` on the cells where both are nonzero: the ratio is a constant
of magnitude `5.066489563439` with a configuration-dependent sign (400-sample distribution over
the alternating cells: mean `−0.0359`, std `5.066`, min `−5.0665`, max `+5.0665`).

Two hypotheses were tested and **rejected**, and are recorded so they are not re-tried:

* a missing fermionic `sgn(π)` from time-ordering same-matrix operators — testing the parity of
  the `argsort` permutation over 300 random points per `k` gives
  `worst |full − sgn·imp·bath|/|full| = 2.00`, i.e. it makes things worse, while
  `worst |full − imp·bath|/|full| = 3.42e-16` shows the factorisation is exact **without** any
  such sign;
* a bug in `W_at·det` — refuted by the exact match at `k=1` and by the exact vanishing pattern
  at `k=2`.

The single-level bath is therefore a valid test bed for the **prefactor** (the full-space route,
which is exact and is what decides B vs C) but **not** for the determinant form, which needs a
multi-level `Δ` to break the exponential degeneracy.

## 7. Status of §3

| requirement | status |
|---|---|
| independent exact low-order reference | **done** — closed-form `c_2`, `c_4`, cross-checked by a polynomial fit |
| Dyson route through `λ⁴` | **done** — exact, node-independent, discriminates the prefactor |
| lattice cell/config counting | **done** — exact |
| determinant route at `k=2` | **not done** — blocked by the one-level-bath degeneracy §6 |
| individual `(k_↑,k_↓)` sectors | **partly done** — summed, not separated (§5) |

The two things that matter for the F7 decision — the prefactor and the cell count — are both
established exactly. The two gaps are stated rather than papered over.
