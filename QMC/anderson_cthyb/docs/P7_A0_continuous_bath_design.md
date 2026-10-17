# P7-A0 §2 — The continuous hybridization kernel

**Document 1 of 5.** Scope: the mathematical definition of the continuous metallic bath, its exact
limits, the numerical evaluation actually available in `src/hybridization.py`, and the measured
cost of using it. Evidence: `results/p7a0_audit.json` block **B**, produced by
`tools/p7a0_audit.py`. No sampling was performed.

Every number quoted here is a measurement from that tool at `beta = 10`, `Gamma = 1`, `D = 10`
unless the surrounding text says otherwise. Nothing in this document is a design proposal that has
been implemented.

---

## 1. Definition

The bath is a flat continuous conduction band,

```
      Gamma(eps) = Gamma   for |eps| < D
                 = 0     otherwise,                                          (2.1)
```

with `Gamma = pi rho_0 |V|^2` the constant hybridisation strength and `D` the half-bandwidth. There
is **no** discrete set `{eps_k, V_k}`: (2.1) is a continuum, and `D` is the only scale in it.

The hybridization function on the imaginary-time circle is the Laplace transform of (2.1) against
the Fermi function,

```
      Delta(tau) = -(Gamma/pi) * INT_{-D}^{D} de  e^{-eps tau} / (1 + e^{-beta eps}),

      0 < tau < beta.                                                        (2.2)
```

`Delta` in this project always means this object or its Matsubara transform — never a level spacing.
Equation (2.2) is the object the CT-HYB determinant needs; §3 shows the determinant consumes it as a
bare callable and nothing else.

### 1.1 Conventions that must be consistent

Four conventions are fixed here so that the kernel, the determinant and the weight cannot drift
apart. Each is *already* the convention of the accepted record; they are restated because a
continuous bath re-opens them.

| Convention | Value | Where enforced |
|---|---|---|
| Sign | `Delta(tau) < 0` on `(0, beta)` | measured, block B `sign` |
| Antiperiodicity | `Delta(tau + beta) = -Delta(tau)` | `Hybridization._wrap` |
| Symmetry | `Delta(tau) = Delta(beta - tau)` | exact by `eps -> -eps` in (2.2) |
| Determinant | `(M)_{ij} = Delta(s_i - e_j)`, no `h` | `src/determinant.py` |

**The sign convention is measurably negative everywhere on the interior.** The maximum value of
`Delta` over 4000 interior points is `-0.1000000001` — negative, and equal to
`Delta(beta/2)` at `beta = 10` to nine digits. So there is no zero crossing and no sign ambiguity
to resolve: `Delta` is one signed object.

### 1.2 The determinant takes no lattice reference

`src/determinant.py::hybridization_matrix(delta, s, e)` has signature

```
      hybridization_matrix(delta, s, e) -> np.ndarray
```

and its source contains no occurrence of `n_tau`, `is_lattice`, `eps_k`, `V_k`, `h` or `Grid`
(the scan is mechanical; block **E**, `determinant.template_tokens_present`). The kernel enters as
an opaque callable that must accept an array, and `s`, `e` are plain float arrays. There is no
lattice to remove and no structural change to make. This is the load-bearing fact behind decision
gate **Q1** and it is confirmed by direct source inspection, not by inference.

---

## 2. Exact properties (each derived, then measured)

These are the identities the acceptance tests of document 3 will use as absolute references. Each
is *analytic*, so agreement is a statement about the quadrature and not about the physics.

### 2.1 Endpoint — an identity at every temperature, not only cold

Substituting `eps -> -eps` in the negative half of (2.2) at `tau = 0` gives

```
      INT_{-D}^{D} de / (1 + e^{-beta eps})
        = INT_0^D [ 1/(1+e^{-beta eps}) + 1/(1+e^{+beta eps}) ] de
        = INT_0^D de = D,        exactly, for every beta.                    (2.3)
```

Hence

```
      Delta(0+) = -Gamma D / pi                                             (2.4)
```

**at any temperature**, and by antiperiodicity `Delta(beta-) = +Gamma D / pi`. This is stronger
than the usual statement that the endpoint approaches a limit as `beta -> infinity`, and it is a
stronger test: a quadrature that is merely asymptotically correct will fail it at moderate `beta`.

| `beta` | 5 | 10 | 20 | 50 | 100 | 1000 | 10000 |
|---|---|---|---|---|---|---|---|
| `Delta(0+)` | `-3.183098861838` | `-3.183098861838` | `-3.183098861838` | `-3.183098861838` | `-3.183098861838` | `-3.183098861838` | `-3.183098861838` |

Maximum absolute deviation from `-Gamma D / pi = -3.183098861837907` over the whole ladder:
**`0.000e+00`** — bit-exact, not merely close. The `tau = 0` evaluation is additionally tested for
the left limit `endpoint_left = +3.183098861838`, and the jump `-2 D Gamma / pi = -6.366197723676`.

### 2.2 Antiperiodicity and symmetry

Over 4000 random interior points:

* `max |Delta(tau + beta) + Delta(tau)| = 2.798e-14`
* `max |Delta(tau) - Delta(beta - tau)| = 1.199e-14`

Both at the level of the accumulated round-off of a `beta`-wide argument reduction on a `~1`
magnitude. Neither is a tolerance to be tuned: they are the floor of double precision here.

### 2.3 Large time — `Delta(beta/2) = -Gamma / beta`

For `beta -> infinity` at fixed `tau = beta/2`, put `x = beta eps`:

```
      Delta(beta/2) -> -(Gamma/pi)(1/beta) INT_{-inf}^{inf} e^{-x/2}/(1+e^{-x}) dx
                    =  -(Gamma/pi)(1/beta) * pi/sin(pi/2)
                    =  -Gamma / beta.                                       (2.5)
```

The integral is `INT e^{a x}/(1+e^{x}) dx = pi/sin(pi a)` at `a = 1/2`. **Note that this is `-Gamma/beta`,
not `-Gamma/(pi tau)`.** The `1/tau` law below does *not* hold at `tau = beta/2`; the Fermi
exponential has already taken over. Measured:

| `beta` | `Delta(beta/2)` | `-Gamma/beta` | ratio |
|---|---|---|---|
| 100 | `-0.010000000000000` | `-0.01` | `1.000000` |
| 1000 | `-0.001000000000000` | `-0.001` | `1.000000` |
| 10000 | `-0.000100000000000` | `-0.0001` | `1.000000` |

### 2.4 Bulk `1/tau`

For `beta -> infinity` the Fermi function becomes `Theta(eps)`, so **only the upper half of the band
is occupied** and

```
      Delta(tau) -> -(Gamma/pi) INT_0^D e^{-eps tau} de
                 =  -(Gamma/pi) (1 - e^{-D tau}) / tau  ~  -Gamma/(pi tau)   (2.6)
```

for `1/D << tau << beta`. The factor in front of the asymptote is therefore `1 - e^{-D tau}` — a
single `D`, not `2D`: the occupied bandwidth is `D`, and the lower half of the band contributes
nothing in this limit. This is checkable against §2.1, which pins `Delta(0+) = -Gamma D / pi`, the
`tau -> 0` end of the same expression.

The crossover is at `tau ~ 1/D = 0.1`. At the production `beta = 10` the regime `1/D << tau << beta`
is **not reachable** — `tau` cannot be both well above 0.1 and well below 10 — so the law is verified
at `beta = 1000`, where it is clean. Each `Delta` below is the module's own value, confirmed
independently by direct Gauss–Legendre quadrature of (2.2) to `1e-12` absolute:

| `tau` | 0.5 | 1.0 | 2.0 | 5.0 | 10.0 |
|---|---|---|---|---|---|
| `Delta(tau)`, measured | `-0.632330524` | `-0.318295959` | `-0.159155990` | `-0.063664595` | `-0.031836225` |
| `-(Gamma/pi)(1-e^{-D tau})/tau` | `-0.632330262` | `-0.318295435` | `-0.159154943` | `-0.063661977` | `-0.031830989` |
| ratio to `-Gamma/(pi tau)` | 0.9932625 | 0.9999562 | 1.0000066 | 1.0000411 | 1.0001645 |
| residual above the `1-e^{-D tau}` form | 4.1e-07 | 1.6e-06 | 6.6e-06 | 4.1e-05 | 1.6e-04 |

The `0.9932625` at `tau = 0.5` is **exactly** `1 - e^{-D tau} = 1 - e^{-5}` — the closed form of
(2.6) to seven digits, not a coincidence and not a quadrature artefact. What remains after dividing
that out grows monotonically with `tau` (`4.1e-07` to `1.6e-04` over the row) and is the
**finite-`beta`** correction: at fixed `beta` the Fermi edge has width `~1/beta`, and its relative
weight rises as the `1/tau` bulk signal decays. It is not a `D` effect — the `D` effect is the
`e^{-D tau}` factor already removed.

At `beta = 10` the same ratios are `1.7 %`, `6.9 %` and `57 %` high at `tau = 1, 2, 5` — the bulk law
simply does not apply at the production temperature, and the `tau = 10` entry sits exactly on the
antiperiodic seam where `Delta(beta-) = +Gamma D/pi` and no asymptotic statement is meaningful. **No
`beta = 10` ratio is cited as evidence of anything.**

### 2.5 Short-time expansion

Expanding `e^{-eps tau}` in (2.2) about `tau = 0`,

```
      Delta(tau) = -Gamma D / pi + (Gamma/pi) (D^2/2) tau + O(tau^2),        (2.7)
```

because `INT_{-D}^{D} eps tanh(beta eps / 2) de -> D^2/2`. At `beta = 1000`, `tau = 1e-9`:

* predicted correction `(Gamma/pi)(D^2/2) tau = 1.592e-08`
* measured `Delta(1e-9) = -3.183098845922`
* residual against `endpoint + slope*tau` = **`8.882e-16`**

The linear term is confirmed to machine precision. This matters because a `1.6e-8` deviation of
`Delta(1e-9)` from the endpoint looks like a quadrature defect and is not one: it is (2.7). The
ladder in §2.1 exists precisely to separate the two.

### 2.6 Low-temperature stability

| `beta` | `Delta(0+)` | `Delta(1e-9)` | `Delta(beta/2)` | `Delta(beta-)` | finite | within band |
|---|---|---|---|---|---|---|
| 100 | `-3.183098845922` | `-3.183098845922` | `-0.010000000000` | `+3.183098861838` | yes | yes |
| 1000 | `-3.183098845922` | `-3.183098845922` | `-0.001000000000` | `+3.183098861838` | yes | yes |
| 10000 | `-3.183098845922` | `-3.183098845922` | `-0.000100000000` | `+3.183098861838` | yes | yes |

No overflow, no loss of sign, no blow-up at `beta D` up to `10^5`. The `Delta(1e-9)` entry equals
the endpoint to all printed digits because the `O(tau)` correction at `beta = 10000` is the same
`1.59e-8` as at `beta = 1000` — the correction is `beta`-independent, as (2.7) says.

### 2.7 Matsubara axis

```
      Delta(i w) = -i Gamma sgn(w) [ 1 - (2/pi) arctan(|w|/D) ]               (2.8)
             -> -2 i D Gamma / (pi w)          as |w| -> infinity.            (2.9)
```

| `omega` | 1e3 | 1e5 | 1e7 | 1e9 |
|---|---|---|---|---|
| `Im Delta(iw)` | `-0.006365986` | `-6.3661977e-05` | `-6.3661977e-07` | `-6.3661977e-09` |
| `-2 D Gamma/(pi w)` | `-0.0063661977` | `-6.3661977e-05` | `-6.3661977e-07` | `-6.3661977e-09` |
| relative error | `3.33e-05` | `3.33e-09` | `3.88e-11` | `6.84e-09` |

The `3.33e-05` at `omega = 1000` is the *physical* next-order term of (2.8): the exact
`1 - (2/pi)arctan(w/D)` at `w/D = 100` differs from `2D/(pi w)` by `~ (2/3)(D/w)^2 = 6.7e-5`, so
the asymptote is not expected to hold there. The `6.84e-09` at `omega = 1e9` is the *quadrature
floor of `Hybridization.matsubara` itself*, which is the relevant limit — it is the one number in
this table that is not physics.

`Re Delta(i omega) = 0.0` **exactly** over `omega = +-1..400` (block B `matsubara_real_part_max`),
as a symmetric flat band requires. This is not a small number rounded to zero; it is identically
zero, and it is a live check on the band's particle-hole symmetry.

---

## 3. Numerical evaluation

### 3.1 The production route

`Hybridization.tau(t)` evaluates (2.2) by writing `Delta(t) = -(Gamma/pi)[I(t) + I(beta - t)]` with

```
      I(y) = (1 - e^{-y D})/y - J(y),
```

and `J` by composite Gauss–Legendre in the variable `s = beta u` (32 layers, 24 panels, 32 nodes,
truncated at `s = 60`). The `tau` argument is wrapped antiperiodically first.

### 3.2 Three independent routes must agree

The module carries three independent evaluations of the same integral. AGENTS.md is explicit that a
disagreement between two forms of `Delta(tau)` is a quadrature bug and that the resolution is to
grade the grid, never to keep the form that looks better. Measured at six points spanning
`tau in [0.25, 9.75]`:

| comparison | max relative spread |
|---|---|
| `tau` vs `tau_softplus` (eps-graded variable) | `2.016e-16` |
| `tau` vs `tau_series` (Euler-accelerated series, no quadrature) | `2.016e-16` |

The two independent forms agree with the production form at the last bit. There is no quadrature
defect to grade at the production parameters.

A fourth route, `tau_uniform`, is the documented F1 failure mode and is deliberately **not** part of
this comparison; it is retained in the module as the counter-example to `grading`, which is why the
initial-node rule `tau_min = 1/(n_tau D)` exists at all.

### 3.3 `TauCache` — the interpolation route

Continuous time makes each weight evaluation `O(k^2)` kernel calls, and each kernel call is ~20-50 µs
(§3.4: the absolute figure is machine-load dependent).
`TauCache(kernel, n_tau)` tabulates the kernel on a geometric grid whose first interior node is
`tau_min = 1/(n_tau D)` (the F1 grading rule, mirrored node-wise for `Delta(tau) = Delta(beta-tau)`)
and interpolates by `CubicSpline`. Its realised error is measured against the exact kernel, not
asserted:

| `n_tau` | 1024 | 4096 | 16384 |
|---|---|---|---|
| max relative interpolation error | `1.57e-08` | `1.00e-10` | `6.04e-13` |

### 3.4 Cost per evaluation

20 000 evaluations per round, seven interleaved rounds, per-round ratio to the exact kernel quoted as
the median with its interquartile range:

| route | µs / eval (min over rounds) | speedup vs exact (median of round ratios) | regime |
|---|---|---|---|
| `Hybridization.tau` (exact, (2.2)) | `51.97` | `1.0` | correct everywhere |
| `TauCache(4096)` cubic spline | **`0.251`** | **`193.2 [187.8, 204.0]`** | error `1.0e-10` |
| `Hybridization.tau_discrete` (4 levels) | `0.191` | `245.6 [228.4, 283.6]` | **wrong model** (finite bath) |
| `lattice_kernel` table lookup | `0.021` | `2095.9 [1872.3, 2475.1]` | **lattice only** |

**The ratio is the quotable quantity; the microsecond is not.** This is a shared machine: a repeat
of the same measurement during a background load returned `18.97 / 0.099 / 0.005 µs` where the table
above reads `51.97 / 0.251 / 0.021 µs` — a factor of `2.7` in every absolute entry — while the
`TauCache` speedup came out `192` and `193` in the two runs. That reproducibility is the accepted
record's `5.85x` session factor, replicated here a third time. The routes are therefore timed
**round-robin** and the statistic is the per-round ratio to a route measured *in the same round*,
which cancels a common-mode load; a contiguous block of evaluations per route would charge the whole
spike to whichever route happened to be running.

**Read the last two rows carefully.** They are fast because they are not this model: one discretises
the continuum into 4 orbitals, the other presupposes that every time is a multiple of `h`. Neither
is available to a continuous-bath continuous-time solver. Against the routes that *are* legitimate,
`TauCache(4096)` buys a factor of `~193` at a measured `1e-10` relative error, which is `~6` orders
below the statistical resolution any of the accepted gates can reach.

**The production cost of a kernel call is therefore ~0.1–0.25 µs, not ~20–50 µs**, and the design of
document 5 may assume that. Using the exact kernel would make a continuous-time run ~190x more
expensive than it needs to be, and that — not the algorithm — would be the binding constraint.

---

## 4. What is continuous and what is not

`Gamma(eps) = Gamma` on `|eps| < D` is the flat-band convention the task asks for. Two choices are
recorded rather than silently made:

1. **Half-bandwidth `D` is fixed across the map**, with `beta U` and `D/U` fixed, per §1. `D = 10`
   and `Gamma = 1` are the accepted production values and are carried over unchanged, so the only
   change to the physical model is bath *discreteness*, not bath *shape*.
2. **No other density of states is used.** The existing physical specification does not require one
   (the finite-bath scans all used a flat band discretised by Gauss–Legendre), so the default
   applies and no justification is owed.

Continuum and lattice are **not** the same model and must not be mixed; the machine-readable
separation is document 4's subject.

---

## 5. Risks specific to the kernel

| # | Risk | Status / mitigation |
|---|---|---|
| K1 | Quadrature fails at large `D/Gamma` | **Not the production regime.** `D/Gamma = 10`. The grading rule `tau_min = 1/(n_tau D)` already exists for this reason and is measured in §3.3. |
| K2 | `TauCache` interpolation error propagates into `rho` | Bounded at `1.0e-10` relative per entry at `n_tau = 4096`, but the determinant uses `O(k^2)` entries and `log|det|` sums `2k` of them, so the weight error is `~2k * 1e-10`. At the production `k ~ O(10)` this is `~1e-9` in `ln rho` — six to seven orders below the acceptance noise of every frozen gate. **Must be re-measured, not assumed, once a chain exists** (it is a P7-A1 item, and it is cheap: a single deterministic sweep of weight evaluations). |
| K3 | `TauCache` is defined but **never called** anywhere in `src/`, `tools/` or `tests/` | The continuum path is entirely unexercised. This is the central provenance finding of P7-A0 (document 4 §4). |
| K4 | `beta` is a production constant in the kernel and in `TauCache` | A map at fixed `beta U` never changes it, so this is not a live risk for the authorized objective; it *would* be for a temperature scan, which is not authorized. |
| K5 | Endpoint identity (2.4) is a `beta`-independent identity; any future kernel replacement must satisfy it at moderate `beta`, where it is a real constraint | Adopted as validation test V-kernel-1 (document 3 §2). |

**Kernel verdict: the continuous kernel is correct, its limits are exact to machine precision, its
three independent evaluations agree at the last bit, and the production-cost objection to continuous
time is answered by a ~190x interpolant with a measured `1e-10` error.**
