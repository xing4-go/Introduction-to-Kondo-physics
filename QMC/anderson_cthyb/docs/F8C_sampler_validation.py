"""F8-C -- independent validation of the sampler against the physical Hamiltonian.

Why this stage exists
---------------------
F8-B removed the spurious ``1/k_sigma!`` from the target density, and the whole P3 suite passes.
But a suite that compares the implementation against the implementation's *own* enumeration cannot
detect a wrong target: under candidate C both sides would agree with each other and both would be
wrong.  Section 5 of the authorisation is explicit:

    "A sampler that reproduces its own stationary distribution but not the physical Hamiltonian
     must fail.  Do not use increased sweep counts to conceal an incorrect target distribution."

So the chain is measured here against a quantity that comes from the **Hamiltonian**: the exact
sector coefficients ``c_{k_up,k_dn}`` of ``Z(lam)/Z_0``, computed by the F8-E oracle -- four routes
sharing no coefficient-extraction logic, all hitting a closed-form toy to ``ratio 1.0000000000``.

The identity, and why the comparison is done as a RATIO
-------------------------------------------------------
``Z/Z_bath = sum_C w(C)``, so the probability of the ``(k_up, k_dn)`` sector is

    P(k_up,k_dn) = sum_{C in sector} w(C) / sum_C w(C) = c_{k_up,k_dn} / sum_k c_k .

The **ratio** ``P(k)/P(k_ref) = c_k / c_{k_ref}`` is therefore free of the normalisation
``sum_k c_k``, which matters for two reasons:

1. the lattice tail ``k > deg`` is a real (about 0.5 %) contribution that would otherwise have to
   be estimated;  in a ratio it cancels exactly;
2. it removes any dependence on how the oracle truncates its Legendre series.

The lattice correction, and why the extrapolation is honest
-----------------------------------------------------------
A sampler on ``n_tau`` sites targets the *lattice* measure, which converges to the continuum one
with an ``O(h)`` error, ``h = beta/n_tau`` (measured in F8-B: the ``k=1`` coefficient is 6.3 % low
at ``h = 0.1``).  The sampled ratios are therefore extrapolated in ``h`` by the same weighted
least-squares scheme that recovers an exactly known number to ``2e-6`` in the F8-B discriminator.

Why this discriminates
----------------------
Under candidate C the target is ``w/(k_up! k_dn!)``, so the ``(2,0)`` sector is down-weighted by
``2! = 2`` relative to ``(1,0)``.  The measured ``P(2,0)/P(1,0)`` therefore lands at half the
correct value -- a factor-of-two effect, hundreds of times the quoted errors.

Deliberate choices
------------------
* Errors are binning/``tau_int`` based, never ``std/sqrt(N)`` (project hard rule).
* Several seeds, so seed scatter can be checked against the quoted error rather than assumed.
* ``p_complement = 1``: the ``k = 0, n = 1`` sector is absorbing under M1/M2, so without M3 the
  chain samples a renormalised restriction of the target (measured in P3: ``<k_up>`` 0.759 vs
  0.282).
* No tolerance is tuned and no sweep count is chosen to make anything pass; the effect sought is
  a factor of 2 and the errors are percent-level.

Environment: numpy + the project's ``src/``.  Deterministic given the seeds.  Runtime: minutes.
"""

from __future__ import annotations

import math
import os
import sys

import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))
_ROOT = os.path.dirname(_HERE)
for _p in (_ROOT, os.path.join(_ROOT, "src"), os.path.join(_ROOT, "tools"), _HERE):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import p3_reference as ref  # noqa: E402  (tools/: independent geometry + statistics)
from hybridization import Hybridization  # noqa: E402
from local_weight import WeightModel  # noqa: E402
from model import Parameters  # noqa: E402
from sampler import Sampler, lattice_kernel  # noqa: E402
from updates import Grid, UniformLength  # noqa: E402

import F8E_oracle_repair as oracle  # noqa: E402  (docs/: the validated F8-E oracle)

# ---------------------------------------------------------------------------- model
# The F8-E spinful model, verbatim (docs/F8E_oracle_repair.py::spinful_model).
BETA = 2.0
EPS_D, U = -0.5, 1.2
GAMMA, D = 1.0, 10.0
E_K = [-0.7, 0.6]
V_K = [0.4, 0.3]

#: The reference sector for every ratio.  ``(1,0)`` is chosen because it is large
#: (``P ~ 0.134``), so a ratio against it has small relative error, and because it is the sector
#: whose ``c`` the F8-E report quotes to 16 digits from three independent routes.
REF = (1, 0)

#: Sectors compared.  ``k = 0`` means "no ``lam`` for that spin", which by convention C1 covers
#: **both** the empty and the fully occupied sector -- the trap that broke the first run of the
#: F8-B discriminator, reproduced here so the same mistake cannot recur silently.
SECTORS = [(0, 0), (0, 1), (1, 1), (2, 0), (0, 2)]

#: The finer points carry the extrapolation, so the grid is extended past the ``n_tau <= 20``
#: range F8-B used (which proved a quadratic in ``h`` extrapolates cleanly there) to ``32``.
N_TAU = (8, 12, 16, 20, 24, 32)
N_SEEDS = 8
SEED0 = 20261011
N_THERM = 2000
#: Sized by an explicit statistical argument, not by taste.  The decisive quantity is
#: ``R(2,0) = 0.0736``, which candidate C would put at ``0.0368``; resolving a factor of 2 at
#: 3 % needs ``sigma_R(2,0) ~ 0.002``.  A 4000-measurement pilot gave ``0.015``, so the required
#: factor is ``(0.015/0.002)**2 ~ 56``, i.e. ``~225 000`` measurements -- met here by
#: ``8 x 30 000 = 240 000``.  Errors are ``sigma ~ 1/sqrt(N)``, so this is a design target that
#: the run itself then checks via the quoted block errors.
N_MEAS = 30000
MEASURE_EVERY = 1
P_COMPLEMENT = 1.0
SHIFT_AMPLITUDE = 0.5
N_BLOCKS = 32

_HYB = Hybridization(BETA, gamma=GAMMA, D=D)
KERNEL = lambda t: _HYB.tau_discrete(E_K, V_K, t)  # noqa: E731 - adapter, not logic


# ---------------------------------------------------------------------------- exact oracle


#: The F8-E report's highest-precision values (route 3, many-body Dyson; route 2 agrees to
#: 2.7e-12 and shares no logic with it).  Used here as an *external* anchor: if my extraction from
#: ``route1`` disagrees with these, the defect is in my extraction and F8-C must not proceed.
#: Note ``route1`` itself is only good to ~2.6e-9 (its own measured round-off floor).
F8E_PUBLISHED = {
    (0, 0): 1.0,                        # exact by construction
    (1, 0): 1.9706535711318432e-01,
    (0, 1): 1.9706535711318432e-01,
    (1, 1): 4.2135047661965373e-02,
    (2, 0): 1.4502323134470547e-02,
    (0, 2): 1.4502323134470547e-02,
}


def exact_coefficients(deg: int = 8, tol: float = 1e-8):
    """``(c, resid)``: exact continuum ``c_{k_up,k_dn}`` from the F8-E oracle, anchored.

    ``route1`` already returns the coefficient of ``prod lam_l^{2 k_l}`` in ``Z(lam)/Z0`` -- it
    applies its own ``lam_max^{2|k|}`` Jacobian internally (see its source).  Dividing again here
    was a real bug in the first draft of this script: it multiplied every ratio by 4 and put the
    ``(0,0)`` coefficient at ``0.679`` instead of ``1``.  The check below is what caught it.

    ``route1``'s monomial extraction is accurate only for the low orders used here; its
    high-order coefficients are dominated by basis-change round-off, which is why the tail
    ``k > deg`` is never estimated from them and never used (every comparison is a ratio).
    """
    mdl = oracle.spinful_model()
    table, resid = mdl.route1([], deg=deg)
    c = {k: table[(2 * k[0], 2 * k[1])] for k in SECTORS + [REF]}
    for k, v in F8E_PUBLISHED.items():
        if k not in c:
            continue
        if abs(c[k] - v) > tol * max(1.0, abs(v)):
            raise AssertionError(
                f"c_{k} = {c[k]!r} but the F8-E report (route 3, cross-checked by route 2 to "
                f"2.7e-12) says {v!r}.  The defect is in this script's extraction, not in the "
                f"oracle.  Do not proceed."
            )
    return c, resid


def exact_ratios(c: dict):
    """``{sector: c_sector / c_REF}`` -- the normalization-free target of every measurement."""
    return {k: c[k] / c[REF] for k in SECTORS}


# ---------------------------------------------------------------------------- sampling


def _ratio_estimate(num: np.ndarray, den: np.ndarray) -> tuple:
    """``(ratio, error)`` of two indicator series, block-based so correlation is handled.

    Both series are split into the same ``N_BLOCKS`` contiguous blocks (blocks are far longer than
    the measured ``tau_int`` of about one sweep), the ratio is formed block by block, and the error
    is the standard error of those block ratios.  This is the only honest way to quote an error on
    a ratio of two correlated Monte Carlo means.
    """
    block = max(1, num.size // N_BLOCKS)
    bn = ref.block_means(num, block)
    bd = ref.block_means(den, block)
    r = bn / bd
    return float(r.mean()), float(r.std(ddof=1) / np.sqrt(r.size))


def measure_lattice(n_tau: int):
    """``(ratios, tau_int, sign, chi2_red)`` for one lattice, pooled over ``N_SEEDS`` chains."""
    grid = Grid(BETA, n_tau)
    kern = lattice_kernel(KERNEL, BETA, n_tau)
    model = WeightModel(Parameters(eps_d=EPS_D, U=U, beta=BETA, gamma=GAMMA, D=D), kern, kern)
    lengths = UniformLength(BETA, n_tau)

    series = {k: [] for k in SECTORS + [REF]}
    per_seed = {k: [] for k in SECTORS}
    tau_max, sign_min = 0.0, 1.0
    for j in range(N_SEEDS):
        sampler = Sampler(
            model, grid, lengths, SHIFT_AMPLITUDE,
            seed=SEED0 + 1000 * n_tau + j, p_complement=P_COMPLEMENT,
        )
        chain = sampler.run(n_therm=N_THERM, n_meas=N_MEAS, measure_every=MEASURE_EVERY)
        ku = chain.k_up.astype(np.int64)
        kd = chain.k_dn.astype(np.int64)
        if chain.n_negative_sign:
            raise AssertionError(
                f"negative weight sign at n_tau={n_tau}: <sign> = {chain.mean_sign}; "
                f"AGENTS.md: <sign> < 1 for this model is a bug, not physics"
            )
        sign_min = min(sign_min, chain.mean_sign)
        for k in series:
            s = ((ku == k[0]) & (kd == k[1])).astype(float)
            series[k].append(s)
            if k in per_seed:
                per_seed[k].append(float(s.mean()))
        tau_max = max(tau_max, ref.tau_int(series[REF][-1])[0])

    den = np.concatenate(series[REF])
    out, pulls = {}, []
    for k in SECTORS:
        num = np.concatenate(series[k])
        r, dr = _ratio_estimate(num, den)
        out[k] = (r, dr)
        vals = np.asarray(per_seed[k])
        #: each single chain's ratio carries N_SEEDS times the variance of the pooled one
        sigma_seed = dr * np.sqrt(N_SEEDS)
        if sigma_seed > 0 and N_SEEDS > 1:
            pulls.append((float(vals.std(ddof=1)) / sigma_seed) ** 2)
    chi2_red = float(np.mean(pulls)) if pulls else float("nan")
    return out, tau_max, sign_min, chi2_red


def extrapolate(hs, ys, dys, npts=4, degree=1):
    """Weighted least squares ``y(h) = sum_{j<=degree} c_j h^j``; returns ``(c_0, err(c_0))``."""
    hs = np.asarray(hs[-npts:]); ys = np.asarray(ys[-npts:]); dys = np.asarray(dys[-npts:])
    A = np.vstack([hs ** j for j in range(degree + 1)]).T
    W = 1.0 / dys
    AW = A * W[:, None]
    coef, *_ = np.linalg.lstsq(AW, ys * W, rcond=None)
    cov = np.linalg.inv(AW.T @ AW)
    return float(coef[0]), float(np.sqrt(cov[0, 0]))


# ---------------------------------------------------------------------------- main


def main() -> None:
    print("=" * 92)
    print("F8-C -- sampler sector ratios vs the exact Hamiltonian coefficients (F8-E oracle)")
    print("=" * 92)
    print(f"  beta = {BETA}   eps_d = {EPS_D}   U = {U}   eps_k = {E_K}   V_k = {V_K}")
    print(f"  reference sector for every ratio: {REF}")
    print()

    c, resid = exact_coefficients()
    target = exact_ratios(c)
    print(f"  exact, F8-E oracle (Legendre reconstruction resid {resid:.2e}):")
    print(f"    c_{REF} = {c[REF]:.15e}   c_(0,0) = {c[(0,0)]:.15e} (must be 1)")
    print()
    print(f"  {'sector':>9} {'c_sector':>18} {'c/c_ref (= target ratio)':>26}")
    for k in SECTORS:
        print(f"  {str(k):>9} {c[k]:18.12e} {target[k]:26.12e}")
    print()

    print(f"  samples per lattice: {N_SEEDS} seeds x {N_MEAS} measurements "
          f"(therm {N_THERM}, measurement every {MEASURE_EVERY} sweeps)")
    print()
    rows = {k: {"h": [], "y": [], "dy": []} for k in SECTORS}
    print(f"  {'n_tau':>6} {'h':>8} {'tau_int':>8} {'chi2_red':>9} {'<sign>':>8} | "
          + "  ".join(f"R{str(k)}" for k in SECTORS))
    print("  " + " " * 45 + "| " + "  ".join(f"{'exact=' + format(target[k], '.5f'):>16}"
                                              for k in SECTORS))
    for n_tau in N_TAU:
        h = BETA / n_tau
        ratios, tau, sign_min, chi2_red = measure_lattice(n_tau)
        print(f"  {n_tau:6d} {h:8.4f} {tau:8.2f} {chi2_red:9.2f} {sign_min:8.5f} | "
              + "  ".join(f"{ratios[k][0]:.5f}" for k in SECTORS))
        for k in SECTORS:
            rows[k]["h"].append(h)
            rows[k]["y"].append(ratios[k][0])
            rows[k]["dy"].append(max(ratios[k][1], 1e-12))
    print()

    print("  chi2_red = seed scatter of the ratios against the quoted block error; O(1) expected.")
    print("  <sign> must be exactly 1 (AGENTS.md: <sign> < 1 here is a bug, not physics).")
    print()

    #: What candidate C would give for each ratio.  Under ``rho = w/(k_up! k_dn!)`` the sector
    #: probability is ``c_k/(k_up! k_dn!)`` renormalised, so every ratio picks up ``1/(k_up! k_dn!)``
    #: -- which is 1 for all three sectors with ``k <= 1``.  Stated here explicitly because it means
    #: the power of this whole test rests on ``(2,0)`` and ``(0,2)`` alone: those two rows are the
    #: only ones that can distinguish B from C, and they are the two smallest sectors.
    cand_c = {k: target[k] / (math.factorial(k[0]) * math.factorial(k[1])) for k in SECTORS}

    print("  h -> 0 extrapolation (weighted least squares, last 4 points, linear + quadratic):")
    print(f"  {'sector':>9} {'R_sampled(0)':>18} {'+-':>11} {'R_exact (B)':>18} {'R_cand C':>12} "
          f"{'R/R_B':>8} {'pull_B':>8}")
    worst, failed = 0.0, []
    for k in SECTORS:
        c1, e1 = extrapolate(rows[k]["h"], rows[k]["y"], rows[k]["dy"], 4, 1)
        c2, e2 = extrapolate(rows[k]["h"], rows[k]["y"], rows[k]["dy"], 4, 2)
        c0, e0 = c2, max(e2, abs(c2 - c1))          # quadratic fit; systematic = lin/quad spread
        target_k = target[k]
        pull = (c0 - target_k) / e0
        worst = max(worst, abs(pull))
        flag = ""
        if abs(pull) >= 4.0:
            failed.append(k)
            flag = "   <-- OUTSIDE 4 sigma"
        print(f"  {str(k):>9} {c0:18.12e} {e0:11.3e} {target_k:18.12e} {cand_c[k]:12.6f} "
              f"{c0 / target_k:8.5f} {pull:8.2f}{flag}")
    print()
    print("  The (0,0), (0,1), (1,1) rows are degenerate between B and C (all factorials are 1!); "
          "they test the")
    print("  sampler against the Hamiltonian but cannot discriminate the two hypotheses.  The "
          "discriminating")
    print("  rows are (2,0) and (0,2), where C predicts exactly half -- the factor 2 of the "
          "original defect.")

    print()
    print(f"  worst |pull| vs candidate B = {worst:.2f}")
    if not failed:
        print("  => F8-C: every sampled sector ratio agrees with the exact Hamiltonian coefficient")
        print("     within 4 sigma after the h -> 0 extrapolation.  The chain samples the physical")
        print("     target, not merely its own stationary distribution.")
    else:
        print(f"  => F8-C FAILED at {failed}: beyond 4 sigma.  Per section 5 this must NOT be")
        print("     answered by more sweeps -- the target distribution would be wrong.  STOP.")


if __name__ == "__main__":
    main()
