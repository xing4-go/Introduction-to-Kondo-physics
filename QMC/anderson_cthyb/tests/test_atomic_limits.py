"""Test A2 --- mandatory physics limits of the atomic-limit reference.

Each test compares an *exact analytic limit* against the reference implementation.  These are
not consistency checks between two implementations; they are independent closed forms derived
from the four-state partition function, so a failure localises the error to the formula.

Tolerances (fixed before the first run)
---------------------------------------
``LIMIT_ATOL = 1e-13`` for statements that are exact in exact arithmetic (``U = 0``, p-h
symmetry), since these reduce to ``logsumexp`` over four terms with exact coefficients.
``ASYMP_ATOL`` for the asymptotic limits is set per test from the *predicted* size of the
correction, never tuned after seeing the result: a limit approached with a correction of order
``x`` is asserted only to within a small multiple of that ``x``, and the multiple is stated.

Conditioning note
-----------------
The limits with ``beta * width >> 700`` (``beta U >> 1`` local-moment, ``beta -> inf``) are
asserted against Path A only.  Path B forms ``expm(-beta H')``, whose excited eigenvalues
underflow to exactly zero there, so it cannot resolve the ``O(e^{-beta U/2})`` corrections
these tests probe; that is a property of the matrix exponential, not a discrepancy, and it is
recorded as a known limitation rather than hidden by loosening the tolerance.
"""

from __future__ import annotations

import numpy as np
import pytest

import atomic_exact as A
import atomic_matrix as B

LIMIT_ATOL = 1e-13

#: Tolerance for the extreme-``beta`` limits.  This is set by *round-off in the log-domain
#: exponent*, not by the physics residual: the residual is ``e^{-beta U/2}`` (down to
#: ``e^{-600}``, i.e. exactly zero in double precision), but ``logsumexp`` over arguments of
#: size ``beta E ~ 600`` carries an absolute error of ``~600 * 2^-52 ~ 1.3e-13``, and
#: exponentiating turns that into the same *relative* error.  ``1e-12`` leaves a decade of
#: headroom over the round-off floor and is still many orders below any physically meaningful
#: deviation.  A quantity that scales with ``beta`` (``chi_loc = beta <S_z^2>``) is tested
#: against ``beta * LOGSUMEXP_ATOL`` for the same reason.
LOGSUMEXP_ATOL = 1e-12


# --------------------------------------------------------------------------- U = 0

@pytest.mark.parametrize("eps", [-2.0, -0.5, 0.0, 0.5, 2.0])
@pytest.mark.parametrize("beta", [0.5, 2.0, 10.0, 50.0])
def test_free_impurity_matches_fermi_function(eps, beta):
    """At ``U = 0`` the impurity is a free level: ``n_sigma = 1/(1 + e^{beta eps_d})``.

    The two spin species decouple, so ``D_occ = n_sigma^2``, ``M_loc^2 = 2 n (1 - n)`` and
    ``chi_loc = beta n (1 - n) / 2``.  Evaluated in the log domain on both sides so that
    ``beta eps_d = 50 * 2`` does not overflow.
    """
    log_n = -np.logaddexp(0.0, beta * eps)  # 1/(1+e^{beta eps}) without overflow
    n_ref = float(np.exp(log_n))

    n_up, n_dn = A.occupations(eps, 0.0, beta)
    assert abs(n_up - n_ref) <= LIMIT_ATOL, f"n_up={n_up!r} expected {n_ref!r}"
    assert abs(n_dn - n_ref) <= LIMIT_ATOL, f"n_dn={n_dn!r} expected {n_ref!r}"
    assert abs(A.double_occupancy(eps, 0.0, beta) - n_ref**2) <= LIMIT_ATOL
    assert abs(A.local_moment_squared(eps, 0.0, beta) - 2 * n_ref * (1 - n_ref)) <= LIMIT_ATOL
    assert abs(A.chi_loc(eps, 0.0, beta) - beta * n_ref * (1 - n_ref) / 2) <= LIMIT_ATOL
    # <S_z> vanishes identically at U=0 with no field
    assert abs(A.magnetization(eps, 0.0, beta)) <= LIMIT_ATOL


@pytest.mark.parametrize("eps", [-1.5, 0.0, 1.5])
@pytest.mark.parametrize("beta", [1.0, 5.0])
def test_u_zero_identity_42_holds(eps, beta):
    """At ``U = 0`` identity (4.2) of the spec is exact, endpoints included.

        C_zz(tau) = (1/4)[ (n_up - n_dn)^2 - sum_sigma G_sigma(tau) G_sigma(-tau) ] .

    This is the identity whose *truncated* evaluation produced finding F2, so it is pinned
    here in its exact form: on the open interval, and at ``tau = 0`` using the one-sided limits
    ``G(0+)`` and ``G(0-)``.  ``G(-tau)`` on ``(0, beta)`` is ``-G(beta - tau)`` by
    antiperiodicity.
    """
    taus = np.linspace(1e-4, beta - 1e-4, 33)
    n_up, n_dn = A.occupations(eps, 0.0, beta)
    lhs = np.zeros_like(taus)
    for spin in ("up", "dn"):
        g = A.greens_function_tau(taus, eps, 0.0, beta, spin=spin)
        g_neg = -A.greens_function_tau(beta - taus, eps, 0.0, beta, spin=spin)
        lhs -= g * g_neg
    lhs = 0.25 * ((n_up - n_dn) ** 2 + lhs)
    ref = A.czz(taus, eps, 0.0, beta)
    assert np.max(np.abs(lhs - ref)) <= 1e-12, (
        f"interior: max|diff|={np.max(np.abs(lhs - ref)):.3e}"
    )

    # endpoint, exact one-sided limits
    n_sig = n_up
    g0p = A.greens_function_zero_plus(eps, 0.0, beta)
    g0m = -A.greens_function_tau(np.array([beta]), eps, 0.0, beta)[0]
    end = 0.25 * ((n_up - n_dn) ** 2 - (g0p * g0m + g0p * g0m))
    assert abs(end - A.sz_squared(eps, 0.0, beta)) <= 1e-13, (
        f"endpoint: identity gives {end!r}, <Sz^2>={A.sz_squared(eps, 0.0, beta)!r}, "
        f"n_sigma={n_sig!r}"
    )


# ------------------------------------------------------------------- particle-hole

@pytest.mark.parametrize("u", [0.5, 1.0, 2.0, 4.0, 8.0])
@pytest.mark.parametrize("beta", [0.5, 2.0, 10.0, 30.0])
def test_particle_hole_symmetry(u, beta):
    """``eps_d = -U/2`` implies ``n_sigma = 1/2`` exactly, at every ``U`` and ``beta``.

    With ``E = (0, -U/2, -U/2, 0)`` the up and down sectors are degenerate and the empty and
    doubly-occupied states are degenerate, so ``n_sigma = (e^{beta U/2} + 1)/(2 + 2 e^{beta U/2})``
    is ``1/2`` identically -- not merely in the large-``beta U`` limit.
    """
    eps = -0.5 * u
    n_up, n_dn = A.occupations(eps, u, beta)
    assert abs(n_up - 0.5) <= LIMIT_ATOL, f"n_up={n_up!r}"
    assert abs(n_dn - 0.5) <= LIMIT_ATOL, f"n_dn={n_dn!r}"
    assert abs(A.magnetization(eps, u, beta)) <= LIMIT_ATOL

    # closed-form double occupancy and local moment at the symmetric point
    d_ref = 1.0 / (2.0 * (1.0 + np.exp(0.5 * beta * u)))
    m_ref = 1.0 / (1.0 + np.exp(-0.5 * beta * u))
    assert abs(A.double_occupancy(eps, u, beta) - d_ref) <= 1e-14
    assert abs(A.local_moment_squared(eps, u, beta) - m_ref) <= 1e-14
    assert abs(A.sz_squared(eps, u, beta) - 0.25 * m_ref) <= 1e-14
    # C_zz is tau-independent here, and continuous at both endpoints
    taus = np.array([0.0, 0.5 * beta, beta])
    assert np.max(np.abs(A.czz(taus, eps, u, beta) - 0.25 * m_ref)) <= 1e-14


@pytest.mark.parametrize("u", [1.0, 4.0])
def test_particle_hole_symmetry_both_paths(u):
    """The symmetric point is well conditioned at moderate ``beta U``; both paths must agree."""
    eps, beta = -0.5 * u, 4.0
    assert abs(A.sz_squared(eps, u, beta) - B.sz_squared(eps, u, beta)) <= 1e-13


# ------------------------------------------------------------------ orbital limits

@pytest.mark.parametrize("beta", [1.0, 5.0])
def test_empty_orbital_limit(beta):
    """``eps_d -> +inf`` with ``U`` fixed: the level empties.

    The exact leading behaviour is ``n_sigma ~ e^{-beta eps_d} =: r``, ``D_occ ~ r^2`` and
    ``M_loc^2 ~ 2 r``.  ``eps_d = 50`` gives ``r = e^{-50} = 1.9e-22`` at ``beta = 1`` and
    ``e^{-250}`` at ``beta = 5``, so ``ASYMP_ATOL = 1e-15`` is far above the predicted residual
    at either temperature.

    The Green's function does **not** vanish uniformly here: an empty level has
    ``n_sigma -> 0``, so ``G(0+) = -(1 - n_sigma) -> -1`` and only ``G(beta-) = -n_sigma -> 0``.
    Asserting ``G -> 0`` everywhere would be wrong physics; what vanishes is ``G`` for
    ``tau`` bounded away from 0, and the *jump* stays exactly 1.
    """
    eps, u, ASYMP_ATOL = 50.0, 2.0, 1e-15
    n_up, n_dn = A.occupations(eps, u, beta)
    assert abs(n_up) <= ASYMP_ATOL and abs(n_dn) <= ASYMP_ATOL
    assert abs(A.double_occupancy(eps, u, beta)) <= ASYMP_ATOL
    assert abs(A.local_moment_squared(eps, u, beta)) <= ASYMP_ATOL
    assert abs(A.sz_squared(eps, u, beta)) <= ASYMP_ATOL
    assert abs(A.chi_loc(eps, u, beta)) <= ASYMP_ATOL

    g0p = float(A.greens_function_tau(np.array([0.0]), eps, u, beta)[0])
    gbm = float(A.greens_function_tau(np.array([beta]), eps, u, beta)[0])
    assert abs(g0p + 1.0) <= ASYMP_ATOL, f"G(0+)={g0p!r}, expected -1"
    assert abs(gbm) <= ASYMP_ATOL, f"G(beta-)={gbm!r}, expected 0"
    # Away from the endpoint the Green's function is exponentially small *at rate eps_d*, not
    # at rate 1: at eps_d = 50 and tau = 0.1 it is still e^{-5} = 6.7e-3.  Compare against the
    # predicted form -e^{-eps_d tau} rather than against a bare threshold.
    taus = np.linspace(0.1, beta, 7)
    g = A.greens_function_tau(taus, eps, u, beta)
    assert np.max(np.abs(g + np.exp(-eps * taus))) <= ASYMP_ATOL, (
        f"G(tau) should equal -exp(-eps_d tau); residual "
        f"{np.max(np.abs(g + np.exp(-eps * taus))):.3e}"
    )


@pytest.mark.parametrize("beta", [1.0, 5.0])
def test_doubly_occupied_limit(beta):
    """``eps_d -> -inf`` with ``U`` fixed: the level fills.

    ``n_sigma -> 1``, ``D_occ -> 1``, ``M_loc^2 -> 0``.  The residual is
    ``O(e^{-beta|2eps_d+U|}) ``; at ``eps_d = -100`` that is ``e^{-98} = 2.7e-43`` at
    ``beta = 1``, so ``ASYMP_ATOL = 1e-15`` has twenty-eight decades of margin.
    """
    eps, u, ASYMP_ATOL = -100.0, 2.0, 1e-15
    n_up, n_dn = A.occupations(eps, u, beta)
    assert abs(n_up - 1.0) <= ASYMP_ATOL and abs(n_dn - 1.0) <= ASYMP_ATOL
    assert abs(A.double_occupancy(eps, u, beta) - 1.0) <= ASYMP_ATOL
    assert abs(A.local_moment_squared(eps, u, beta)) <= ASYMP_ATOL
    assert abs(A.sz_squared(eps, u, beta)) <= ASYMP_ATOL
    # G(0+) = -(1 - n_other) -> 0 and G(beta-) = -n_other -> -1
    assert abs(A.greens_function_zero_plus(eps, u, beta)) <= ASYMP_ATOL
    assert abs(A.greens_function_tau(np.array([beta]), eps, u, beta)[0] + 1.0) <= ASYMP_ATOL


@pytest.mark.parametrize("u", [4.0, 8.0])
@pytest.mark.parametrize("beta", [20.0, 60.0])
def test_local_moment_regime(u, beta):
    """``eps_d = -U/2`` with ``beta U >> 1``: the impurity is a free local moment.

    ``M_loc^2 = 1/(1 + e^{-beta U/2}) -> 1``, ``<S_z^2> -> 1/4`` and ``chi_loc -> beta/4``.
    The *physics* residual is ``e^{-beta U/2}`` (at the smallest ``beta U/2`` used here,
    ``60*4/2 = 120``, it is ``7e-53``), so the test is limited by ``LOGSUMEXP_ATOL`` instead --
    the round-off of the log-domain exponent, not by the asymptotic convergence.  Path A only:
    at ``beta U/2 >= 40`` Path B's ``expm`` has already underflowed the doubly-occupied weight.
    """
    eps, ASYMP_ATOL = -0.5 * u, LOGSUMEXP_ATOL
    assert abs(A.local_moment_squared(eps, u, beta) - 1.0) <= ASYMP_ATOL
    assert abs(A.sz_squared(eps, u, beta) - 0.25) <= ASYMP_ATOL
    assert abs(A.double_occupancy(eps, u, beta)) <= ASYMP_ATOL
    # chi_loc scales with beta, so its tolerance must too
    assert abs(A.chi_loc(eps, u, beta) - 0.25 * beta) <= beta * ASYMP_ATOL
    assert abs(A.magnetization(eps, u, beta)) <= ASYMP_ATOL


# ------------------------------------------------------------- temperature extremes

@pytest.mark.parametrize("eps", [-1.0, 0.0, 1.0])
@pytest.mark.parametrize("u", [0.0, 2.0])
def test_high_temperature_limit(eps, u):
    """``beta -> 0``: all four states are equally populated.

    Exact limits: ``n_sigma -> 1/2``, ``D_occ -> 1/4``, ``M_loc^2 -> 1/2``, ``<S_z^2> -> 1/8``,
    ``chi_loc -> beta/8``.  The approach is linear in ``beta``, so at ``beta = 1e-7`` the
    residual is ``O(1e-7)`` and ``ASYMP_ATOL = 1e-6`` is the predicted order, not a tuned value.
    """
    beta, ASYMP_ATOL = 1e-7, 1e-6
    n_up, n_dn = A.occupations(eps, u, beta)
    assert abs(n_up - 0.5) <= ASYMP_ATOL and abs(n_dn - 0.5) <= ASYMP_ATOL
    assert abs(A.double_occupancy(eps, u, beta) - 0.25) <= ASYMP_ATOL
    assert abs(A.local_moment_squared(eps, u, beta) - 0.5) <= ASYMP_ATOL
    assert abs(A.sz_squared(eps, u, beta) - 0.125) <= ASYMP_ATOL
    # chi_loc = beta <S_z^2>, and <S_z^2> = 1/8 + O(beta), so the residual is O(beta^2)
    assert abs(A.chi_loc(eps, u, beta) - beta / 8.0) <= beta * ASYMP_ATOL
    # at infinite temperature C_zz is flat and equals 1/8
    assert np.max(np.abs(A.czz(np.linspace(0, beta, 5), eps, u, beta) - 0.125)) <= ASYMP_ATOL


@pytest.mark.parametrize("u", [2.0, 6.0])
def test_low_temperature_limit_particle_hole(u):
    """``beta -> inf`` at ``eps_d = -U/2``: the ground state is the doublet ``|up>, |dn>``.

    ``n_sigma -> 1/2`` already holds exactly at the symmetric point; what is tested here is
    that the *excited* weight vanishes: ``D_occ -> 0`` and ``M_loc^2 -> 1``.  The physics
    residual is ``e^{-beta U/2} = e^{-600}`` at ``U = 6``, i.e. exactly zero in double
    precision; the test therefore measures ``LOGSUMEXP_ATOL``, the round-off of the exponent
    ``beta U/2`` (``600 * 2^-52 ~ 1.3e-13``), and nothing about the physics.
    """
    eps, beta, ASYMP_ATOL = -0.5 * u, 200.0, LOGSUMEXP_ATOL
    assert abs(A.double_occupancy(eps, u, beta)) <= ASYMP_ATOL
    assert abs(A.local_moment_squared(eps, u, beta) - 1.0) <= ASYMP_ATOL
    assert abs(A.sz_squared(eps, u, beta) - 0.25) <= ASYMP_ATOL


@pytest.mark.parametrize("eps", [-1.0, 0.0, 1.0])
def test_low_temperature_single_ground_state(eps):
    """``beta -> inf`` at ``U = 0``: with no interaction the *doubly occupied* state wins.

    The four energies are ``0, eps_d, eps_d, 2 eps_d``.  For ``eps_d < 0`` the ground state is
    therefore ``|up dn>`` at ``2 eps_d`` -- not the single-particle doublet, which sits
    ``|eps_d|`` higher, because at ``U = 0`` double occupancy costs nothing and gains a second
    ``eps_d``.  So ``eps_d < 0`` gives ``n_sigma -> 1`` (``D_occ -> 1``), ``eps_d > 0`` empties
    the level (``n_sigma -> 0``), and ``eps_d = 0`` makes all four states degenerate
    (``n_sigma = 1/2``, ``D_occ = 1/4``).  Residuals are ``e^{-beta|eps_d|} = e^{-200}``.
    """
    u, beta, ASYMP_ATOL = 0.0, 200.0, 1e-14
    n_up, n_dn = A.occupations(eps, u, beta)
    expected = 1.0 if eps < 0 else (0.0 if eps > 0 else 0.5)
    assert abs(n_up - expected) <= ASYMP_ATOL, f"n_up={n_up!r} expected {expected!r}"
    assert abs(n_dn - expected) <= ASYMP_ATOL, f"n_dn={n_dn!r} expected {expected!r}"
    d_expected = 1.0 if eps < 0 else (0.0 if eps > 0 else 0.25)
    assert abs(A.double_occupancy(eps, u, beta) - d_expected) <= ASYMP_ATOL
    # at eps_d = 0 all four states are degenerate, so the moment takes its infinite-temperature
    # value 1/2 rather than 0
    m_expected = 0.0 if eps != 0.0 else 0.5
    assert abs(A.local_moment_squared(eps, u, beta) - m_expected) <= ASYMP_ATOL
