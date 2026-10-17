"""P4 observables: ``src/observables.py`` against an independent evaluation of ``C_zz``.

The module under test has two rules to keep, and both are tested here rather than trusted:

1. **The local moment and the spin correlator are measured, not reconstructed.**  ``M_loc^2`` comes
   off the segment lengths, and ``C_zz(tau)`` comes from the segment occupation functions.  The
   ``U = 0`` product identity that would let one build ``C_zz`` from impurity Green's functions is
   false at ``U > 0`` (finding F5, P1, measured wrong by up to 70 %), so a test that only checked
   ``C_zz`` against a Green's-function formula would be checking the wrong thing at this parameter
   point.

2. **The ``C_zz`` endpoints are a convention** (finding F2).  ``C_zz(0) = C_zz(beta) = <S_z^2>`` is
   written into the curve explicitly, and that is asserted directly rather than left implicit.

The independent reference used below shares no code with the module under test.  ``czz_series``
computes the correlator from *interval intersections* in the kink representation;
:func:`_brute_czz` instead samples the occupation function on a uniform time grid and evaluates the
circular correlation by FFT.  Neither calls the other, and neither calls
``SpinConfig.occupation`` -- the brute-force occupation indicator is rebuilt here from
``starts``/``lengths`` so that a bug in the geometry helper cannot hide in both paths at once.

The brute-force reference carries an ``O(dt)`` discretisation error, because the occupation
function jumps at kink positions that are not generally on the time grid.  That is why
:func:`test_czz_matches_a_fine_grid_brute_force` checks the *convergence rate* alongside the
agreement: an error that halves when the grid is halved is discretisation, whereas an error that
sits still is a bug.  The same technique, for the same reason, is applied to the Test H identity in
:func:`test_the_test_h_identity_is_exact_on_the_lattice_and_O_h_off_it`.
"""

from __future__ import annotations

from fractions import Fraction

import numpy as np
import pytest

from atomic_exact import local_moment_squared
from hybridization import Hybridization
from local_weight import WeightModel
from model import Parameters
from observables import (
    M_LOC_ENDPOINT_NOTE,
    PER_MEASUREMENT,
    _weighted,
    czz_series,
    observables_from_chains,
)
from sampler import Sampler, lattice_kernel
from segments import Configuration, SpinConfig
from statistics import estimate
from updates import Grid, UniformLength

# ---------------------------------------------------------------- parameter point

BETA, N_TAU = 6.0, 6
EPS_D, U = -1.0, 2.0
GAMMA, D = 1.0, 10.0
E_K = np.array([-1.0, 1.0])
V_K = np.array([0.5, 0.5])
AMPLITUDE = 2.0
P_COMPLEMENT = 1.0

#: The lattice is ``h = beta / N_TAU = 1.0``, which makes every kink position an exact multiple of
#: ``h``.  That is what makes the Test H identity below exact rather than discretised, and it is
#: also what every P3 exact test used.
H = BETA / N_TAU

SEED = 20261011


@pytest.fixture(scope="module")
def chain():
    """One real chain at the particle--hole symmetric point, configurations retained.

    Short on purpose: the assertions here are *identities* and *convergences*, not statistical
    comparisons, so the sample only has to be large enough to visit several configurations with
    different orders.  Any statistical claim is made elsewhere, against an error bar.
    """
    hyb = Hybridization(BETA, gamma=GAMMA, D=D)
    kernel = lattice_kernel(lambda t: hyb.tau_discrete(E_K, V_K, t), BETA, N_TAU)
    model = WeightModel(Parameters(eps_d=EPS_D, U=U, beta=BETA, gamma=GAMMA, D=D), kernel, kernel)
    return Sampler(
        model,
        Grid(BETA, N_TAU),
        UniformLength(BETA, N_TAU),
        AMPLITUDE,
        seed=SEED,
        p_complement=P_COMPLEMENT,
    ).run(n_therm=200, n_meas=64, measure_every=1, keep_configs=True)


# ---------------------------------------------------------------- independent reference


def _indicator(sector: SpinConfig, t: np.ndarray, beta: float) -> np.ndarray:
    """``n_sigma(t)`` on a time grid, rebuilt from ``starts``/``lengths``.

    Independent of :meth:`~segments.SpinConfig.occupation` on purpose: the point of this file is to
    evaluate ``C_zz`` a second way, and a shared geometry helper would be a shared place for a bug
    to live.  Each segment is tested for membership after unrolling by one period in each
    direction, which is what makes a segment winding past ``beta`` come out right.
    """
    t = np.atleast_1d(np.asarray(t, dtype=float))
    if sector.k == 0:
        return np.full(t.shape, 1.0 if sector.is_full else 0.0)
    starts = sector.starts[:, None]
    ends = (sector.starts + sector.lengths)[:, None]
    inside = np.zeros(t.shape, dtype=bool)
    for shift in (-beta, 0.0, beta):
        inside |= np.any((t[None, :] >= starts + shift) & (t[None, :] < ends + shift), axis=0)
    return inside.astype(float)


def _brute_czz(config: Configuration, beta: float, taus, n_t: int) -> np.ndarray:
    """``C_zz(tau)`` by sampling the occupation on ``n_t`` uniform times and correlating by FFT.

    ``C_zz(tau) = (1/4beta) int_0^beta dt (f(t+tau) f(t))`` with ``f = n_up - n_dn``.  The integral
    is the circular cross-correlation of ``f`` with itself, so a single FFT of length ``n_t`` gives
    every lag at once.  Exact for the sampled ``f``; ``O(dt)`` away from the true curve because the
    jumps are not on the grid.
    """
    t = np.arange(n_t, dtype=float) * (beta / n_t)
    dt = beta / n_t
    f = _indicator(config.spin("up"), t, beta) - _indicator(config.spin("dn"), t, beta)
    transform = np.fft.rfft(f)
    # corr[m] = sum_j f[(j+m) % n_t] f[j] * dt  -- the circular correlation at lag m
    corr = np.fft.irfft(transform * np.conj(transform), n_t) * dt
    return np.interp(np.asarray(taus, dtype=float), t, corr) / (4.0 * beta)


# ---------------------------------------------------------------- endpoint convention


def test_czz_endpoint_is_the_equal_time_local_moment(chain):
    """``C_zz(0) = <S_z^2> = M_loc^2 / 4`` for every configuration, not merely on average.

    Finding F2 makes the endpoint a *convention*: the truncated Matsubara sum returns ``0`` there,
    and a curve that inherits that value is wrong at exactly the two points a reader is most likely
    to look at.  The convention chosen here is written into the code explicitly (see
    :data:`~observables.M_LOC_ENDPOINT_NOTE`), and this asserts it holds per configuration.
    """
    matrix = czz_series(chain.configs, BETA, N_TAU)
    m_loc_sq = PER_MEASUREMENT["M_loc^2"](chain)
    assert matrix.shape == (len(chain.configs), N_TAU)
    np.testing.assert_allclose(matrix[:, 0], 0.25 * m_loc_sq, rtol=0.0, atol=1e-15)
    assert "C_zz(0)" in M_LOC_ENDPOINT_NOTE and "<S_z^2>" in M_LOC_ENDPOINT_NOTE


def test_czz_is_symmetric_about_beta_over_two(chain):
    """``C_zz(tau) = C_zz(beta - tau)``: the curve is periodic and even about ``beta/2``.

    Exercised on the bin centres, which is where the periodic continuation puts ``beta - tau_m``:
    ``beta - m h = (N_TAU - m) h``, so bin ``m`` must equal bin ``N_TAU - m``.  Bin 0 is the fixed
    point and is the endpoint convention already checked above.
    """
    matrix = czz_series(chain.configs, BETA, N_TAU)
    np.testing.assert_allclose(matrix[:, 1:], matrix[:, :0:-1], rtol=0.0, atol=1e-14)


# ---------------------------------------------------------------- independent numerics


def test_czz_equals_the_exact_segment_correlator():
    """``czz_series`` against the **closed-form** correlator of a single segment.

    For one spin fully occupied on an interval of length ``L`` and the other empty, the occupation
    product ``f(t+tau) f(t)`` integrates to the overlap of the interval with its own shift by
    ``tau``, which on a circle is

        C_zz(tau) = [max(0, L - tau) + max(0, L - beta + tau)] / (4 beta).

    A tent function.  This is an *exact* reference that shares nothing with the implementation --
    no interval arithmetic, no kink representation, no discretisation -- so agreement here is not
    limited by anybody's quadrature.  It is the off-lattice counterpart to the roundoff-level
    agreement the brute-force test below gets on the lattice, and it is what pins down that
    ``czz_series`` evaluates the correlator at the bin centres exactly rather than approximately.

    Several segment origins are used to show the correlator depends on the segment *length* only,
    which is the translation invariance the estimator is built on.
    """
    beta, length = 6.0, 1.7
    taus = np.arange(N_TAU, dtype=float) * H
    analytic = (np.maximum(0.0, length - taus)
                + np.maximum(0.0, length - beta + taus)) / (4.0 * beta)
    for start in (0.0, np.pi / 10.0, 2.0, 4.3):
        config = Configuration(
            beta, SpinConfig(beta, [start], [length]), SpinConfig.empty(beta)
        )
        got = czz_series([config], beta, N_TAU)[0]
        np.testing.assert_allclose(got, analytic, rtol=0.0, atol=1e-14,
                                   err_msg=f"segment start {start}")


def test_czz_matches_a_fine_grid_brute_force(chain):
    """A second, structurally different evaluation of the whole chain's correlator.

    The chain's configurations are drawn by the sampler on the ``h = 1`` lattice, so every kink is
    an exact multiple of ``h``.  The reference samples the occupation on a uniform grid and takes
    the FFT circular correlation: a rectangle rule for ``int dt f(t+tau) f(t)``.  A rectangle rule
    is *exact* for a piecewise-constant integrand whose jumps lie on the grid nodes, and here they
    do, provided the reference grid is a multiple of ``N_TAU`` so that the bin centres ``tau_m``
    also land on nodes.  So the two implementations must agree to roundoff, and that -- rather than
    a loose tolerance -- is what is asserted.

    (With a reference grid that is *not* a multiple of ``N_TAU`` the comparison mixes in an
    interpolation error at ``tau_m`` and the agreement degrades to the reference's own ``O(dt**2)``;
    the off-lattice convergence test below measures exactly that regime on purpose.)
    """
    taus = np.arange(N_TAU, dtype=float) * H
    exact = czz_series(chain.configs, BETA, N_TAU)
    n_t = N_TAU * 512
    worst = 0.0
    for i, config in enumerate(chain.configs):
        worst = max(worst, float(np.abs(_brute_czz(config, BETA, taus, n_t) - exact[i]).max()))
    print(f"\n    n_t={n_t}: worst |brute force - czz_series| = {worst:.3e} "
          f"(roundoff, jumps on grid nodes)")
    assert worst < 1e-12, worst


def test_brute_force_converges_to_czz_series_off_lattice():
    """Where the brute-force reference *is* approximate, its error must shrink at ``O(dt**2)``.

    The complement of the test above: an off-lattice configuration, so the reference's rectangle
    rule is no longer exact and the two implementations differ by the reference's discretisation
    error.  Measuring the *rate* is what makes the agreement meaningful -- a disagreement that did
    not shrink with ``dt`` would mean the two paths compute different quantities, not that one is
    coarser.  The measured ratios are close to the ideal 4 (halving ``dt`` quarters an ``O(dt**2)``
    error); the band below allows for the coefficient's dependence on where the kink falls inside a
    cell, which is why the raw sequence is not perfectly regular.
    """
    beta, length = 6.0, 1.7
    taus = np.arange(N_TAU, dtype=float) * H
    config = Configuration(
        beta, SpinConfig(beta, [np.pi / 10.0], [length]), SpinConfig.empty(beta)
    )
    exact = czz_series([config], beta, N_TAU)[0]
    errors = {}
    for k in (8, 10, 12):                       # n_t = 6 * 2**k, a multiple of N_TAU
        n_t = N_TAU * 2 ** k
        errors[n_t] = float(np.abs(_brute_czz(config, beta, taus, n_t) - exact).max())
    print("\n    brute-force error off-lattice: "
          + ", ".join(f"n_t={k}: {v:.3e}" for k, v in errors.items()))
    for coarse, fine in ((N_TAU * 2 ** 8, N_TAU * 2 ** 10), (N_TAU * 2 ** 10, N_TAU * 2 ** 12)):
        ratio = errors[coarse] / errors[fine]
        assert ratio > 3.0, f"error did not fall like dt**2 from n_t={coarse}: ratio {ratio:.2f}"
    assert errors[N_TAU * 2 ** 12] < 1e-5, errors[N_TAU * 2 ** 12]


# ---------------------------------------------------------------- Test H


def test_czz_integral_equals_the_segment_chi_loc_per_configuration(chain):
    """**Test H, in its exact form.**  ``h sum_m C_zz(tau_m) = (l_up - l_dn)^2 / (4 beta)``.

    This is an identity, not an approximation, and it is worth stating why.  With
    ``f = n_up - n_dn`` and ``F = int_0^beta f = l_up - l_dn``,

        int_0^beta dtau C_zz(tau) = (1/4beta) int dtau int dt f(t+tau) f(t)
                                  = (1/4beta) int dt f(t) * F
                                  = F^2 / (4 beta),

    because the inner ``tau`` integral of ``f(t+tau)`` over the whole circle is ``F`` for *every*
    ``t``.  On this lattice every kink sits on a multiple of ``h``, so the trapezoid
    ``h sum_m`` reproduces ``int dtau`` exactly and the identity survives discretisation.  That is
    a much stronger statement than Test H's 3-sigma agreement and is the reason Test H passes so
    tightly: the two sides are the same number computed two ways, not two estimates of one number.
    """
    matrix = czz_series(chain.configs, BETA, N_TAU)
    integral = H * matrix.sum(axis=1)
    chi_loc = PER_MEASUREMENT["chi_loc"](chain)
    # Zero is a legitimate value (a configuration with l_up = l_dn), so the guard only requires that
    # *some* configurations carry a nonzero difference -- otherwise 0 == 0 would satisfy the
    # identity vacuously for every configuration.
    assert np.any(np.abs(chi_loc) > 1e-3), "the test needs configurations with l_up != l_dn"
    np.testing.assert_allclose(integral, chi_loc, rtol=1e-13, atol=1e-14)


def test_the_off_lattice_test_h_deficit_is_the_euler_maclaurin_kink_term():
    """The identity off-lattice: it fails, by an amount an independent expansion predicts exactly.

    The companion that keeps the test above honest.  It shows the agreement there came from the
    lattice and not from a tolerance wide enough to absorb anything -- and, rather than merely
    showing the deficit *shrinks*, it shows what the deficit *is*.

    ``h sum_m g(m h)`` against ``int_0^beta g`` for a periodic ``g`` is the trapezoid rule (the left
    and right rules coincide when ``g(beta) = g(0)``).  Euler--Maclaurin for a function whose only
    singularities are kinks in the first derivative gives, per kink of slope jump ``dm`` at offset
    ``u`` inside its cell,

        error = dm * u * (h - u) / 2,        u = x mod h,

    which is ``O(h**2)`` with a coefficient that depends on where the kink falls.  Here
    ``g = C_zz`` is a tent of slope ``+-1/(4 beta)`` with kinks at ``tau = +-L`` (the peak at
    ``tau = 0`` sits on a grid node, where ``u = 0`` and the term vanishes identically);
    ``dm = +1/(4 beta)`` at both, so

        deficit = [u_1 (h - u_1) + u_2 (h - u_2)] / (8 beta).

    Two facts make this a sharp test rather than a plausible formula.  First, the kinks sit at the
    *correlator's* lags ``+-L`` and not at the segment's own endpoints, which is why the deficit is
    completely independent of where the segment is placed -- measured identical to four figures for
    segment origins from 0.5 to 1.0, and the reason the assertion below can drop the segment origin
    from the formula entirely.  Second, the prediction is not a fit: it is checked at six grid
    resolutions spanning a factor of 32 in ``h``, where the offsets ``u`` take six different values.
    """
    beta, length = 6.0, 1.7
    target = length ** 2 / (4.0 * beta)
    kinks = (length, beta - length)          # tau = 0 is a grid node: u(h - u) = 0 there
    for n_tau in (6, 12, 24, 48, 96, 192):
        h = beta / n_tau
        predicted = sum((x % h) * (h - x % h) for x in kinks) / (8.0 * beta)
        assert predicted > 0.0, "the prediction must be non-trivial at this grid"
        config = Configuration(
            beta, SpinConfig(beta, [np.pi / 10.0], [length]), SpinConfig.empty(beta)
        )
        measured = abs(float(h * czz_series([config], beta, n_tau).sum()) - target)
        print(f"\n    N_tau={n_tau:4d}  h={h:.5f}  measured={measured:.6e}  "
              f"predicted={predicted:.6e}")
        assert measured == pytest.approx(predicted, rel=1e-9), (n_tau, measured, predicted)


def test_test_h_agrees_through_the_public_container(chain):
    """Test H as the stage states it: the two estimators agree within three sigma of their errors.

    ``chi_loc`` from the segment estimator (spec 6.1) and the ``tau``-resolved integral come from
    different code paths and different measurement sets, so this is the statement that matters for
    the results file -- and the per-configuration identity above is what explains why it is tight.
    """
    obs = observables_from_chains([chain], n_tau=N_TAU)
    assert obs.czz_integral is not None
    assert not obs.notes, obs.notes      # the jackknife and direct-curve routes must agree
    a, b = obs.chi_loc_segments, obs.czz_integral
    combined = float(np.hypot(a.error, b.error))
    assert abs(a.value - b.value) < 3.0 * combined, (a.value, b.value, combined)
    print(f"\n    chi_loc(segments) = {a.value:.6f} +- {a.error:.2e}; "
          f"int C_zz dtau = {b.value:.6f} +- {b.error:.2e}; "
          f"difference {abs(a.value - b.value):.3e} vs 3 sigma {3.0 * combined:.3e}")


# ---------------------------------------------------------------- estimators


def test_weighted_reduces_to_the_ordinary_mean_when_every_sign_is_positive():
    """With ``sign = +1`` throughout, the sign-weighted mean is the plain mean and nothing else.

    The control that keeps the reweighting from being an unexamined constant factor.
    """
    values = np.linspace(-2.0, 3.0, 64)
    est = _weighted(np.ones(64), values)
    assert est.value == pytest.approx(float(values.mean()), rel=1e-15)
    assert est.error > 0.0


def test_weighted_reweights_negative_signs_rather_than_dropping_them():
    """A negative weight must enter with its sign, and the result is the analytic ratio.

    ``sum(sign * values) / sum(sign)`` on a hand-computable case.  Dropping the negative entries
    (the failure mode the project rules forbid) gives a visibly different number, so the assertion
    distinguishes the two rather than merely accepting a plausible one.
    """
    sign = np.array([1.0, 1.0, -1.0, 1.0] * 8)
    values = np.array([1.0, 2.0, 4.0, 3.0] * 8)
    est = _weighted(sign, values, n_bins=4)
    expected = float((sign * values).sum() / sign.sum())        # = 1/4 * 6 = 1.5
    dropped = float(values[sign > 0].mean())                    # = 2.0, the wrong answer
    assert est.value == pytest.approx(expected, rel=1e-12)
    assert abs(est.value - dropped) > 0.4


def test_observables_container_exposes_the_derived_quantities_consistently(chain):
    """``n_d``, ``C_eff`` and the particle--hole ``D_occ`` identity all hold on the container.

    ``D_occ = (1 - M_loc^2)/2`` is a *particle--hole symmetric* relation (spec 6.4), so it is
    checked at ``eps_d = -U/2`` where it applies.  It is a genuine consistency test between two
    independently measured quantities -- the double-occupation time ``l_{up dn}`` and the local
    moment ``l_single``, which the sampler records from the *single*-occupancy interval
    decomposition.  It is a stronger test than it was before P4-R2: when ``M_loc^2`` was derived as
    ``l_up + l_dn - 2 l_{up dn}`` the two sides shared the ``l_{up dn}`` term and part of the
    agreement was algebraic; now the two sides are different integrals over different interval
    sets, so agreement is a property of the configurations rather than of the arithmetic.
    """
    obs = observables_from_chains([chain], n_tau=N_TAU)
    assert obs.n_d == pytest.approx(obs.n_up.value + obs.n_dn.value, rel=1e-15)
    assert obs.c_eff == pytest.approx(4.0 * obs.chi_loc_segments.value / BETA, rel=1e-15)
    difference = abs(obs.d_occ_from_moment - obs.double_occupancy.value)
    combined = float(np.hypot(obs.local_moment_squared.error,
                              obs.double_occupancy.error))
    print(f"\n    D_occ(direct) = {obs.double_occupancy.value:.5f}, "
          f"(1 - M_loc^2)/2 = {obs.d_occ_from_moment:.5f}, "
          f"difference {difference:.2e} vs 3 sigma {3.0 * combined:.2e}")
    assert difference < 3.0 * combined


def test_local_moment_is_measured_from_the_segments_not_reconstructed(chain):
    """``M_loc^2`` is ``l_single/beta`` per configuration, straight off the segment lengths, and is
    never a product of Green's functions (which is a ``U = 0`` identity, finding F5).

    ``l_single`` is the time with exactly one spin occupied, recorded by the sampler from
    :meth:`~segments.Configuration.single_occupation_length` -- the cancellation-free route.  This
    test previously asserted **exact** float equality (``rtol=0, atol=0``) with the algebraically
    equal difference form ``(l_up + l_dn - 2 l_{up dn})/beta``, which held only because the two
    routes were the same expression.  They are now genuinely different float computations, so the
    agreement is asserted to a tolerance derived rather than chosen:

        |l_up + l_dn - 2 l_{up dn} - l_single|  <=  4 eps * beta      (numerator)

    from one rounding in ``l_up + l_dn``, one in the doubling, and one in the subtraction --
    i.e. ``atol = 4 * eps * BETA / BETA = 4 * eps ~ 8.9e-16`` in ``M_loc^2`` units.  The tolerance
    is *looser* than before and the assertion is correspondingly weaker in this regime; the new
    test :func:`test_single_occupancy_route_is_exact_where_the_differencing_form_cancels` is what
    replaces the lost strictness, in the small-moment regime where it matters.
    """
    m_loc_sq = PER_MEASUREMENT["M_loc^2"](chain)
    np.testing.assert_array_equal(m_loc_sq, chain.l_single / BETA)
    np.testing.assert_allclose(
        m_loc_sq,
        (chain.l_up + chain.l_dn - 2.0 * chain.l_up_dn) / BETA,
        rtol=0.0, atol=4.0 * float(np.finfo(float).eps),
    )
    assert np.all(m_loc_sq >= 0.0), "the measured local moment is a square and cannot be negative"
    assert np.all(m_loc_sq <= 1.0 + 1e-12), "and it cannot exceed 1 for this model"


def test_single_occupancy_route_is_exact_where_the_differencing_form_cancels():
    """The cancellation this route exists to avoid, with the error analysed rather than asserted.

    A configuration whose single-occupancy time is a sliver: ``up`` occupies ``[0, 0.5)`` and ``dn``
    occupies ``[0, 0.5 - delta)``, so ``l_single = 0.5 - (0.5 - delta)`` while ``l_up``, ``l_dn``
    and ``l_{up dn}`` are all ``O(beta)``.  The reference is **exact**: ``Fraction`` arithmetic on
    the *stored* endpoint doubles, so it is the true ``l_single`` of the configuration the code
    actually holds, with no discretisation or model error anywhere in the comparison.

    ``single_occupation_length`` cuts at that endpoint and subtracts two doubles within a factor of
    two of each other, where IEEE-754 subtraction is exact (Sterbenz).  It therefore reproduces the
    reference to the last bit.  The difference form must round ``l_up + l_dn`` (of order ``beta``,
    so one ulp is ``~1.1e-16``) before subtracting, and at ``delta = 1e-13`` that costs it a
    relative error of ``5.6e-4`` -- and the error grows as ``1/delta`` until the form returns
    exactly ``0.0``, which is the failure AGENTS.md records at ``M_loc^2 = 8.5e-18``.
    """
    beta = 1.0
    delta = 1e-13
    up = SpinConfig(beta, starts=(0.0,), lengths=(0.5,))
    dn = SpinConfig(beta, starts=(0.0,), lengths=(0.5 - delta,))
    config = Configuration(beta, up, dn)

    stored_end = float(np.asarray(dn.unwrapped_ends(), dtype=float)[0])
    exact = float(Fraction(0.5) - Fraction(stored_end))
    assert 0.0 < exact < delta, "the sliver must be positive and smaller than delta"

    direct = config.single_occupation_length()
    differenced = up.total_length + dn.total_length - 2.0 * config.double_occupation_length()

    assert direct == exact, (
        f"the single-occupancy route must be exact: got {direct!r}, exact {exact!r}"
    )
    assert abs(differenced - exact) / exact > 1e-4, (
        f"the differencing form was expected to lose >= 1e-4 relative here; it lost "
        f"{abs(differenced - exact) / exact:.3e}.  If this now passes, the cancellation argument "
        f"in the docstring has to be re-derived rather than the bound relaxed."
    )
    # And the sign of the failure mode: the difference form can go negative on a square.
    assert direct >= 0.0


def test_local_moment_matches_the_atomic_closed_form_without_hybridisation():
    """The atomic limit, where the answer is known in closed form (AGENTS.md, P4 requirement).

    At ``Gamma = 0`` the hybridization vanishes, so every configuration with a segment has weight
    ``0`` and the chain reduces exactly to the four atomic states.  There the local moment is the
    closed form ``M_loc^2 = 2 e^{-beta eps_d}/Z_at`` -- which is what AGENTS.md directs be used
    instead of the estimator in the regime where the moment is below the estimator's resolution.

    The chain's agreement here is what makes the *measured* quantity an atomic-limit check rather
    than a self-consistency check: the reference imports from ``atomic_exact``, which shares no
    code with ``segments``/``sampler``.
    """
    beta, eps_d, u, gamma, d, n_tau = 5.0, -1.0, 2.0, 0.0, 10.0, 6
    hyb = Hybridization(beta, gamma=gamma, D=d)
    kernel = lattice_kernel(lambda t: hyb.tau_discrete(E_K, np.zeros_like(E_K), t), beta, n_tau)
    model = WeightModel(
        Parameters(eps_d=eps_d, U=u, beta=beta, gamma=gamma, D=d), kernel, kernel
    )
    series = []
    for seed in (7, 8, 9, 10):
        series.append(Sampler(
            model, Grid(beta, n_tau), UniformLength(beta, n_tau), AMPLITUDE,
            seed=seed, p_complement=P_COMPLEMENT,
        ).run(n_therm=5000, n_meas=50_000, measure_every=1).l_single / beta)
    est = estimate(np.concatenate(series))
    reference = local_moment_squared(eps_d, u, beta)
    assert abs(est.value - reference) < 3.0 * est.error, (
        f"chain {est.value:.8f} +- {est.error:.8f} vs atomic closed form {reference:.8f} "
        f"(pull {(est.value - reference) / est.error:+.2f})"
    )
    # The closed form AGENTS.md names, written out, so the two cannot drift apart.
    z_at = 1.0 + 2.0 * np.exp(-beta * eps_d) + np.exp(-beta * (2.0 * eps_d + u))
    assert reference == pytest.approx(2.0 * np.exp(-beta * eps_d) / z_at, rel=0, abs=1e-15)


def test_cross_chain_statistic_is_populated_and_centred(chain):
    """The Test G1 statistic is computed per observable, and a single chain is not silently used.

    With one chain there is no cross-chain statistic to form; the container must simply not invent
    one.  The companion assertion runs two chains and requires the reduced ``chi2`` to be of order
    one -- a rough band, deliberately loose, because the sharp version of Test G1 needs many chains
    and belongs in the P4 statistics suite rather than here.
    """
    single = observables_from_chains([chain], n_tau=None)
    assert single.chi2_over_chains == {}

    hyb = Hybridization(BETA, gamma=GAMMA, D=D)
    kernel = lattice_kernel(lambda t: hyb.tau_discrete(E_K, V_K, t), BETA, N_TAU)
    model = WeightModel(Parameters(eps_d=EPS_D, U=U, beta=BETA, gamma=GAMMA, D=D), kernel, kernel)
    second = Sampler(
        model, Grid(BETA, N_TAU), UniformLength(BETA, N_TAU), AMPLITUDE,
        seed=SEED + 1, p_complement=P_COMPLEMENT,
    ).run(n_therm=200, n_meas=64, measure_every=1)
    obs = observables_from_chains([chain, second], n_tau=None)
    assert set(obs.chi2_over_chains) == {"n_up", "D_occ", "M_loc^2", "chi_loc"}
    for name, entry in obs.chi2_over_chains.items():
        assert entry["dof"] == 1
        print(f"\n    chi2/dof[{name}] = {entry['ratio']:.3f} (p = {entry['p']:.3f})")
        assert entry["ratio"] < 25.0, (name, entry)
    assert obs.n_chains == 2
