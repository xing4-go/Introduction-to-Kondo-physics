"""P3 Test D3: the sampler's histograms against the exact enumeration.

D1 and D2 check the *move set*: pairwise detailed balance, and the stationary distribution of each
move's exactly enumerated transition matrix.  Neither of them runs the chain.  D3 closes that gap
by running the real :class:`~sampler.Sampler` and comparing the ``k_up``, ``l_up`` and ``l_up_dn``
histograms it produces against the exact marginals of ``pi`` computed independently in
:mod:`p3_reference`.

The parameter point is the particle--hole symmetric one, ``eps_d = -U/2 = -1``
-----------------------------------------------------------------------------
That is not a free choice.  The ``k = 0, n == 1`` sector is *absorbing* under M1 and M2 alone (no
gap to insert into, no kink to move) and *unreachable* from any other sector, so ``p_complement``
must be positive for the chain to have ``pi`` stationary at all -- an earlier version of the
sampler defaulted it to ``0`` and sampled ``pi`` restricted to "neither spin fully occupied",
renormalised (measured: ``<k_up>`` 0.759 vs 0.282 exact).  At ``eps_d = -1, U = 2`` the empty and
fully occupied sectors are *degenerate* (energies ``0`` and ``2 eps_d + U = 0``) and each carries
about 36 % of the weight, so the distinction is first order rather than a rounding-level
correction -- this is the parameter point that exercises it.

Sampling interval
-----------------
The spec requires decorrelated samples.  ``tau_int`` measured on chains of ``2000`` measurements at
unit separation (three seeds each, ``n_tau = 6``) is

| ``p_complement`` | ``tau_int(l_up)`` | ``tau_int(k_up)`` | ``tau_int(l_up_dn)`` |
|---|---|---|---|
| 1.0 | 1.0 sweeps | 3.5 sweeps | 1.0 sweeps |
| 0.5 | 2.3 sweeps | 6.5 sweeps | 0.9 sweeps |
| 0.2 | 6.7 sweeps | 10.5 sweeps | 1.7 sweeps |

so raising ``p_complement`` *shortens* the correlation, and the shipped ``p_complement = 1.0`` is
the best of the three.  ``measure_every = 400`` is therefore about ``400x`` the longest measured
correlation length: very generous, and deliberately so, because the χ² and t-tests below both
assume independent samples.  Being conservative here costs samples, not correctness, and the dof
floor is met anyway.

**Correction.**  An earlier version of this docstring quoted ``tau_int(l_up) = 84`` sweeps at
``p_complement = 1.0`` (with ``157`` and ``280`` at ``0.5`` and ``0.2``).  Those figures are
**superseded**: re-measuring at unit separation on three seeds gives ``1.0`` sweeps, and a
separation sweep (1, 5, 20, 50, 100, 400 sweeps) confirms it — ``tau_int`` is ``0.96`` samples at
unit separation, i.e. a correlation length of about one sweep, and falls to the decorrelated floor
``0.5`` by a separation of 5 sweeps.  The direction of the trend in the old figures was right
(higher ``p_complement`` → shorter correlation) but the magnitudes were wrong by two orders, and
the direct measurement is what is quoted now.  The design does not change: the correction makes
the samples *more* independent than claimed, not less.

Why the chi2 is summed over independent groups
----------------------------------------------
``chi2/dof`` has mean 1 and standard deviation ``sqrt(2/dof)`` *whatever the sample size*: more
samples do not concentrate it.  At the 7-bin ``l_up`` histogram (dof 6) the spec's ``[0.5, 1.5]``
band covers only about 64 % of its own null distribution, so a single-chain excursion is not
evidence of a defect and asserting the band on one histogram would be a coin flip.  The null
coverage at ``dof = D`` is ``2 Phi(0.354 sqrt(D)) - 1``, so the band becomes a real test only once
``D`` is large: ``D = 6`` gives 64 %, ``D = 12`` gives 76 %, ``D = 22`` gives 89 %, ``D = 50``
gives 99 %.  Summing the statistic over statistically independent groups of chains adds the dof
(``sum_i chi2_{d_i} = chi2_{sum d_i}``) without changing the band; the chains use different seeds
and different starting configurations, so the groups are independent.  ``MIN_DOF`` is set from the
coverage formula rather than chosen for convenience, and the per-observable values are printed
alongside so that a failure can be localised.
"""

from __future__ import annotations

import numpy as np
import pytest

import p3_reference as ref
from hybridization import Hybridization
from local_weight import WeightModel
from model import Parameters
from sampler import Sampler, lattice_kernel
from segments import Configuration, SpinConfig
from updates import Grid, UniformLength

BETA, N_TAU = 6.0, 6
EPS_D, U = -1.0, 2.0
GAMMA, D = 1.0, 10.0

E_K = np.array([-1.0, 1.0])
V_K = np.array([0.5, 0.5])

#: M3 must be attempted; see the module docstring.  Unity is used because the bottleneck it has to
#: tunnel through is the *single-spin* complement (each intermediate breaks particle--hole
#: symmetry), and the measured ``tau_int`` falls as it rises: 6.7 -> 2.3 -> 1.0 sweeps for
#: ``l_up`` at 0.2 -> 0.5 -> 1.0.  Unity is the best of the three and needs no tuning.
P_COMPLEMENT = 1.0

#: 16 chains in 8 independent groups of 2.  The count is set by the *power* the band assertion
#: needs, not by how long the chain has to be: ``chi2/dof`` does not concentrate with more samples,
#: so the only way to make the spec's ``[0.5, 1.5]`` band a meaningful test is to sum the statistic
#: over independent groups and add their dof.  At ``dof = D`` the band covers
#: ``2 Phi(0.354 sqrt(D)) - 1`` of its own null distribution, so ``D ~ 7`` is 64 % and ``D ~ 22`` is
#: 89 %; ``MIN_DOF`` below is set from that formula.  Adding chains rather than lengthening them is
#: also what makes the per-chain means statistically independent for the t-test below.
N_CHAINS = 16
CHAINS_PER_GROUP = 2
N_THERM = 1250
N_MEAS = 16
MEASURE_EVERY = 400
SEED0 = 20261011

#: Floor on the summed dof, i.e. on the test's power.  ``2 Phi(0.354 sqrt(20)) - 1 = 0.887``: below
#: this the band would fail a correct sampler often enough that a failure would not be evidence.
MIN_DOF = 20

_HYB = Hybridization(BETA, gamma=GAMMA, D=D)
KERNEL = lambda t: _HYB.tau_discrete(E_K, V_K, t)  # noqa: E731 - a one-line adapter, not logic
MODEL = WeightModel(Parameters(eps_d=EPS_D, U=U, beta=BETA, gamma=GAMMA, D=D), KERNEL, KERNEL)
GRID = Grid(BETA, N_TAU)
LENGTHS = UniformLength(BETA, N_TAU)
AMPLITUDE = 2.0

#: The observable -> (sampler accessor, reference marginal key).  ``l_up`` and ``l_up_dn`` are
#: integer multiples of ``h = 1`` on this lattice, so they bin exactly.
OBSERVABLES = {
    "k_up": (lambda ch: ch.k_up.astype(np.int64), "k_up"),
    "l_up": (lambda ch: np.rint(ch.l_up).astype(np.int64), "l_up"),
    "l_up_dn": (lambda ch: np.rint(ch.l_up_dn).astype(np.int64), "l_up_dn"),
}


# ---------------------------------------------------------------------------- fixtures


def _start(index: int) -> Configuration:
    """Alternate the two extremes: the empty sector and the sector that traps a chain without M3.

    Starting half the chains in the fully occupied configuration is deliberate.  It is the state
    that cannot move under M1 or M2, so a chain that reproduces the exact marginals *from there*
    is direct evidence that M3 is doing its job rather than evidence that the start was lucky.
    """
    if index % 2 == 0:
        return Configuration.empty(BETA)
    return Configuration(BETA, SpinConfig.occupied(BETA), SpinConfig.occupied(BETA))


@pytest.fixture(scope="module")
def chains() -> list:
    out = []
    for j in range(N_CHAINS):
        sampler = Sampler(
            MODEL,
            GRID,
            LENGTHS,
            AMPLITUDE,
            seed=SEED0 + j,
            p_complement=P_COMPLEMENT,
            initial=_start(j),
        )
        out.append(sampler.run(n_therm=N_THERM, n_meas=N_MEAS, measure_every=MEASURE_EVERY))
    return out


@pytest.fixture(scope="module")
def exact():
    """Exact marginals and the two fully-occupied-sector probabilities, from the enumeration."""
    pi = ref.normalised_pi(ref.joint_log_rho(KERNEL, KERNEL, EPS_D, U, BETA, N_TAU))
    full = (1 << N_TAU) - 1
    return {
        "marginals": ref.marginals(pi, BETA, N_TAU),
        "pi": pi,
        "p_full_up": float(pi[full, :].sum()),
        "p_full_dn": float(pi[:, full].sum()),
    }


# ---------------------------------------------------------------------------- helpers


def _counts(chs, key: str) -> np.ndarray:
    accessor, _ = OBSERVABLES[key]
    return np.bincount(
        np.concatenate([accessor(ch) for ch in chs]), minlength=N_TAU + 1
    ).astype(float)[: N_TAU + 1]


def _group_chi2(chs, exact_marg, min_expected: float = 5.0) -> dict:
    """Merged chi2/dof per observable and summed over the three, for one group of chains."""
    per, chi2_total, dof_total = {}, 0.0, 0
    for key in OBSERVABLES:
        got = _counts(chs, key)
        want = exact_marg[OBSERVABLES[key][1]]
        chi2, dof, nbins = ref.chi2_histogram_merged(got, want, min_expected=min_expected)
        per[key] = (chi2, dof, nbins, float(got.sum()))
        chi2_total += chi2
        dof_total += dof
    return {"per": per, "chi2": chi2_total, "dof": dof_total}


# ---------------------------------------------------------------------------- D3


def test_d3_sampler_histograms_match_exact_enumeration(chains, exact):
    """``chi2/dof`` in ``[0.5, 1.5]`` for the sum over independent groups, per observable reported.

    The sampled statistics are ``k_up`` (number of segments), ``l_up`` (occupied time) and
    ``l_up_dn`` (double-occupied time).  ``l_up`` and ``l_up_dn`` are the two that the weight's
    ``exp(-eps_d (l_up + l_dn) - U l_up_dn)`` and the target density act on directly, so a wrong
    measure factor or a wrong interaction term moves mass between their bins; ``k_up`` is the one
    the M1 acceptance's ``(k + 1)`` removal-choice factor acts on.  (F8-B: the target carries no
    ``1/k!``, so the acceptance has one ``(k + 1)``, not the ``(k + 1)^2`` spec (5.5) prints.)
    """
    marg = exact["marginals"]
    groups = [
        chains[i : i + CHAINS_PER_GROUP] for i in range(0, N_CHAINS, CHAINS_PER_GROUP)
    ]

    print(f"\n  D3 (beta={BETA:g}, n_tau={N_TAU}, eps_d={EPS_D:g}, U={U:g}, "
          f"p_complement={P_COMPLEMENT:g}, {N_CHAINS} chains, "
          f"n_therm={N_THERM}, n_meas={N_MEAS}, measure_every={MEASURE_EVERY})")
    print("    exact: " + "  ".join(
        f"<{k}>={float(np.dot(np.arange(N_TAU + 1), marg[v])):.4f}"
        for k, (_, v) in OBSERVABLES.items()
    ))
    print("    chain: " + "  ".join(
        f"<{k}>={float(np.mean(np.concatenate([OBSERVABLES[k][0](c) for c in chains]))):.4f}"
        for k in OBSERVABLES
    ))

    chi2_total, dof_total = 0.0, 0
    for gi, group in enumerate(groups):
        got = _group_chi2(group, marg)
        chi2_total += got["chi2"]
        dof_total += got["dof"]
        print(
            f"    group {gi}: chi2={got['chi2']:8.3f} dof={got['dof']:3d} "
            f"ratio={got['chi2'] / got['dof']:.3f}  ["
            + "  ".join(
                f"{k}: {v[0]:.2f}/{v[1]}" for k, v in got["per"].items()
            )
            + "]"
        )
    ratio = chi2_total / dof_total
    print(f"    TOTAL: chi2={chi2_total:.3f} dof={dof_total} chi2/dof={ratio:.4f}")

    assert dof_total >= MIN_DOF, (
        f"only {dof_total} dof after merging (floor {MIN_DOF}); the band would cover less than "
        f"~89% of its own null distribution, so this run is not evidence either way"
    )
    assert 0.5 <= ratio <= 1.5, (
        f"chi2/dof = {ratio:.4f} over dof={dof_total} is outside [0.5, 1.5]; per-group detail "
        f"printed above"
    )


def test_d3_pooled_double_occupancy_over_independent_chains(chains, exact):
    """``<l_up_dn>`` pooled over the chains against the exact value, as a t-test.

    The chains use different seeds **and** different starting configurations, so their means are
    independent draws and their spread is an honest standard error -- which is the point of running
    several short chains instead of one long one.  The alternative, dividing each chain's deviation
    by its own :func:`~p3_reference.binning_error`, was tried first and rejected: with 16 samples
    and block sizes 1, 2, 4 the blocked error is itself a noisy estimate, so the ratio has heavy
    tails and a "3.5 sigma" threshold is not a 3.5 sigma test (it fired at 3.58 on a correct
    sampler).  ``l_up_dn`` is used because it is the least autocorrelated of the three observables.
    """
    marg = exact["marginals"]
    want = float(np.dot(np.arange(N_TAU + 1), marg["l_up_dn"]))
    means = np.array([float(ch.l_up_dn.mean()) for ch in chains])
    pooled, se = float(means.mean()), float(means.std(ddof=1) / np.sqrt(means.size))
    t = (pooled - want) / se
    print(
        f"\n    per-chain <l_up_dn>: "
        + " ".join(f"{v:.3f}" for v in means)
        + f"\n    pooled {pooled:.4f} +- {se:.4f} vs exact {want:.4f}  ->  t = {t:.2f} "
        f"({means.size - 1} dof)"
    )
    # |t| < 3.5 is p = 0.0033 two-sided at 15 dof: a real discrepancy is caught, and a correct
    # sampler trips it about three times in a thousand runs.
    assert abs(t) < 3.5, (
        f"pooled <l_up_dn> = {pooled:.4f} +- {se:.4f} vs exact {want:.4f}: t = {t:.2f}"
    )


def test_d3_fully_occupied_sector_is_sampled_and_supplies_the_exact_fraction(exact):
    """``p_complement > 0`` is what makes ``n == 1`` reachable; the fraction must match exactly.

    This is the regression for the sampler's original default: with ``p_complement = 0`` a chain
    started empty *never* reaches the fully occupied sector (the bit string is absorbing under M1
    and M2 and no other move produces it), so its stationary distribution is ``pi`` conditioned on
    "neither spin full", renormalised -- not ``pi``.  Both halves are asserted: an uncomplemented
    chain must show *exactly* zero occupancy of the sector, and a complemented one must reproduce
    the enumerated fraction.
    """
    def fraction(ch) -> float:
        """Fraction of measurements in which the *up* sector is the fully occupied ``k = 0`` state.

        Identified as ``k_up == 0 and l_up == beta``, which is convention C1's definition and not
        ``l_up > beta/2``: a ``k = 1`` sector with one segment of length 5 on the 6-site lattice
        also has ``l_up > beta/2`` and would be miscounted by the latter.  What the measurement
        record carries is ``(k_up, l_up)``, and on a lattice the pair is enough to separate the two
        ``k = 0`` sectors (``l_up = 0`` empty, ``l_up = beta`` full) from everything else.
        """
        hits = int(np.count_nonzero((ch.k_up == 0) & (np.rint(ch.l_up) >= N_TAU)))
        return hits / ch.n

    broken = Sampler(
        MODEL, GRID, LENGTHS, AMPLITUDE, seed=SEED0 + 101, p_complement=0.0
    ).run(n_therm=N_THERM, n_meas=400, measure_every=20)
    assert fraction(broken) == 0.0, (
        "with p_complement = 0 the fully occupied sector must be unreachable from an empty start"
    )

    good = Sampler(
        MODEL,
        GRID,
        LENGTHS,
        AMPLITUDE,
        seed=SEED0 + 102,
        p_complement=P_COMPLEMENT,
        initial=Configuration(BETA, SpinConfig.occupied(BETA), SpinConfig.occupied(BETA)),
    ).run(n_therm=N_THERM, n_meas=100, measure_every=100)
    got = fraction(good)
    want = exact["p_full_up"]
    # The error is the tau_int-based one, never std/sqrt(N): the fullness indicator is a highly
    # autocorrelated series (its tau_int is of the same order as l_up's), so the naive binomial
    # sigma understates it by a factor sqrt(2 tau_int / measure_every) -- about 4 here.
    hits = ((good.k_up == 0) & (np.rint(good.l_up) >= N_TAU)).astype(float)
    tau, _ = ref.tau_int(hits)
    err = float(np.sqrt(2.0 * tau * hits.var() / hits.size))
    print(
        f"\n    p(full up): sampler {got:.4f} +- {err:.4f} (tau_int={tau:.1f}), exact {want:.4f}"
    )
    assert got > 0.0, "M3 did not populate the fully occupied sector"
    assert abs(got - want) < 4.0 * err, f"{got:.4f} vs {want:.4f} (4 x {err:.4f})"


# ------------------------------------------- finding F-P4b: the awkward slice width


#: ``beta = 6`` on 40 slices.  Every other test in this file runs at ``N_TAU = 6``, i.e.
#: ``h = 1.0``, where the lattice arithmetic is exact and the guard in ``SpinConfig`` happens to
#: be right; ``h = 0.15`` is not a binary fraction, which is what finding F-P4b is about.
AWKWARD_N_TAU = 40
AWKWARD_SEED = 909


def test_the_chain_never_reaches_a_degenerate_configuration():
    """Regression for finding F-P4b, on the exact chain that reported it.

    ``AWKWARD_SEED`` at ``beta = 6, n_tau = 40`` is the run that aborted during thermalisation
    with ``negative weight sign -1.0 for ... dn=SpinConfig(beta=6.0, k=1, [(5.1, 1.77636e-15)])``.
    The cause was not physical: ``SpinConfig``'s canonical form requires every segment length and
    every gap to be *strictly* positive, and it enforced that with strict float comparisons.  A
    lattice collision that is exact in real arithmetic leaves a few-ulp residual when ``h`` is not
    a binary fraction, so the comparison passed and a configuration outside the state space was
    handed to the weight.  Three construction paths were affected -- ``with_shifted`` twice (a
    kink colliding with its neighbour, and a segment grown across the wrap onto its own start) and
    ``with_inserted`` once (an interval abutting the gap boundary) -- which is why the correction
    went into ``SpinConfig`` rather than into the three call sites.

    The chain is run for a fraction of the sweeps the original failure needed (it aborted about 34
    sweeps in) but with the same seed, so this is the same trajectory, stopped early.

    What is asserted is the invariant rather than the symptom: the weight no longer raises, no
    measurement carries a negative sign, and **every** retained configuration has all of its
    lengths and gaps at a full lattice slice ``h``.  That last one is the sharp statement -- on
    this lattice the smallest possible legitimate value is exactly ``h``, so anything below it is
    a float artifact and nothing legitimate can be rejected by demanding it.
    """
    n_tau = AWKWARD_N_TAU
    h = BETA / n_tau
    hyb = Hybridization(BETA, gamma=GAMMA, D=D)
    kernel = lattice_kernel(lambda t: hyb.tau_discrete(E_K, V_K, t), BETA, n_tau)
    model = WeightModel(Parameters(eps_d=EPS_D, U=U, beta=BETA, gamma=GAMMA, D=D), kernel, kernel)
    chain = Sampler(
        model,
        Grid(BETA, n_tau),
        UniformLength(BETA, n_tau),
        AMPLITUDE,
        seed=AWKWARD_SEED,
        p_complement=P_COMPLEMENT,
    ).run(n_therm=200, n_meas=25, measure_every=1, keep_configs=True)

    assert chain.n_negative_sign == 0, f"{chain.n_negative_sign} negative weights"
    assert chain.mean_sign == 1.0, chain.mean_sign

    worst_len, worst_gap = np.inf, np.inf
    for config in chain.configs:
        for spin in ("up", "dn"):
            sector = config.spin(spin)
            if sector.k == 0:
                continue
            lengths = sector.lengths
            gaps = sector.gaps()[:, 1]
            worst_len = min(worst_len, float(lengths.min()))
            worst_gap = min(worst_gap, float(gaps.min()))
            # The sharp statement: every length and every gap is a whole number of lattice slices,
            # and at least one.  Asking only for "> 0" would have been satisfied by the degenerate
            # configurations too (1.8e-15 > 0), so it is the alignment that carries the content.
            slices = np.concatenate([lengths, gaps]) / h
            assert np.all(np.abs(slices - np.rint(slices)) < 1e-9), (spin, slices)
            assert np.rint(slices).min() >= 1.0, (spin, slices)
    print(f"\n    beta={BETA:g}, n_tau={n_tau} (h={h:g}), seed={AWKWARD_SEED}: "
          f"min length {worst_len:.6g}, min gap {worst_gap:.6g}, h = {h:g}")
    assert worst_len >= h * (1.0 - 1e-9), worst_len
    assert worst_gap >= h * (1.0 - 1e-9), worst_gap
