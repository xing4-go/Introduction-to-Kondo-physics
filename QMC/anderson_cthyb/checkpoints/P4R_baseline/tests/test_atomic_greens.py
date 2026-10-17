"""Test A3 --- Green's-function verification for the atomic-limit reference.

Checks, in order of increasing subtlety:

1. fermionic antiperiodicity ``G(tau + beta) = -G(tau)``;
2. the equal-time limits ``G(0+) = -(1 - n_{-sigma})`` and ``G(beta-) = -n_{-sigma}``;
3. the spectral sum rule ``G(0+) - G(0-) = -1`` (equivalently ``int domega A(omega) = 1``);
4. high-frequency asymptotics, first and second moment;
5. the Lehmann representation against the direct 4x4 matrix evaluation;
6. the statistics of the Matsubara *reconstruction*: a truncated **fermionic** series
   converges to the midpoint of the jump at ``tau = 0``, i.e. to ``n_sigma - 1/2``.

Point 6 is not a defect of this implementation -- it is the Dirichlet/Gibbs behaviour of the
truncated Fourier series of a function with a jump, and it is exactly the mechanism behind
finding F2.  It is asserted here so that ``tests/test_f2_endpoint.py`` can rely on it.

Tolerances (fixed before the first run)
---------------------------------------
``ATOL = 1e-13`` for the exact algebraic identities (antiperiodicity, equal-time limits, sum
rule), which hold to round-off.

For point 4 the tolerance is *derived*, not chosen.  Expanding the two-pole form in ``1/z``,

    G_sigma(z) = 1/z + (E + n U)/z^2 + (E^2 + 2 n E U + n U^2)/z^3 + O(z^-4) ,

with ``E = E_sigma`` and ``n = n_{-sigma}``, so the truncation errors are ``|E + nU|/|z|`` and
``|E^2 + 2nEU + nU^2|/|z|``.  The test asserts the measured error against exactly those
expressions, with a factor of 1.5 of slack for the neglected next order -- it never compares
two implementations, so there is nothing to tune.

For point 6 the tolerances are the predicted ``O(1/M)`` Dirichlet envelope: at ``M = 2000``
frequencies ``1/M = 5e-4``, used for the value *at the jump*, and ``5e-3`` for the interior,
where the same ``1/M`` ringing has a larger constant.  These are order-of-magnitude bounds
stated in advance; they are deliberately not tightened to the observed values.
"""

from __future__ import annotations

import numpy as np
import pytest

import atomic_exact as A
import atomic_matrix as B
import matsubara as mb

ATOL = 1e-13
MIDPOINT_M = 2000
MIDPOINT_ATOL = 5e-4
INTERIOR_ATOL = 5e-3

CASES = [(-2.0, 0.0, 5.0), (-1.0, 2.0, 10.0), (-0.5, 4.0, 3.0),
         (0.0, 2.0, 7.0), (0.75, 3.0, 4.0), (2.0, 0.0, 2.0)]


@pytest.mark.parametrize("eps,u,beta", CASES)
@pytest.mark.parametrize("spin", ["up", "dn"])
def test_antiperiodicity(eps, u, beta, spin):
    """``G(tau + beta) = -G(tau)``, for integer shifts in both directions.

    Path A is defined on ``[0, beta]`` by the analytic branch and extended by the recursion;
    the check is that the recursion is implemented for arbitrary integer shifts, and that a
    negative shift (which lands on a different branch of ``floor``) obeys it too.
    """
    taus = np.linspace(0.05, 0.95, 19) * beta
    g = A.greens_function_tau(taus, eps, u, beta, spin=spin)
    for shift in (1, 2, -1, -2):
        g_shift = A.greens_function_tau(taus + shift * beta, eps, u, beta, spin=spin)
        assert np.max(np.abs(g_shift - (-1.0) ** shift * g)) <= ATOL, (
            f"shift {shift}: max|diff|={np.max(np.abs(g_shift - (-1.0)**shift*g)):.3e}"
        )


@pytest.mark.parametrize("eps,u,beta", CASES)
def test_equal_time_limits_and_sum_rule(eps, u, beta):
    """The one-sided limits, and the jump that is the spectral sum rule.

    ``G(0+) = -(1 - n_{-sigma})``, ``G(0-) = +n_{-sigma}``, so ``G(0+) - G(0-) = -1`` exactly.
    The jump is not optional: it is the same statement as ``int domega A(omega) = 1``, and it
    is what makes a truncated Matsubara sum converge to the midpoint rather than to either
    limit.
    """
    n_up, n_dn = A.occupations(eps, u, beta)
    for spin, n_other in (("up", n_dn), ("dn", n_up)):
        g0p = float(A.greens_function_tau(np.array([0.0]), eps, u, beta, spin=spin)[0])
        gbm = float(A.greens_function_tau(np.array([beta]), eps, u, beta, spin=spin)[0])
        g0m = -gbm
        assert abs(g0p - (-(1.0 - n_other))) <= ATOL, f"G(0+)={g0p!r} expected {-(1-n_other)!r}"
        assert abs(gbm - (-n_other)) <= ATOL, f"G(beta-)={gbm!r} expected {-n_other!r}"
        assert abs((g0p - g0m) + 1.0) <= ATOL, f"sum rule: G(0+)-G(0-)={g0p-g0m!r}"

        # the same statement from the matrix path
        gm0 = float(B.greens_function_tau(np.array([0.0]), eps, u, beta, spin=spin)[0])
        gmb = float(B.greens_function_tau(np.array([beta]), eps, u, beta, spin=spin)[0])
        assert abs(gm0 - g0p) <= ATOL and abs(gmb - gbm) <= ATOL
        assert abs((gm0 + gmb) + 1.0) <= ATOL, f"matrix sum rule: {gm0 + gmb!r}"


@pytest.mark.parametrize("eps,u,beta", CASES)
@pytest.mark.parametrize("spin", ["up", "dn"])
def test_high_frequency_asymptotics(eps, u, beta, spin):
    """The first two spectral moments, with the error bounded by the predicted next order.

        i omega G        ->  1
        (i omega)^2 (G - 1/(i omega))  ->  E_sigma + n_{-sigma} U
    """
    n_up, n_dn = A.occupations(eps, u, beta)
    n_other = n_dn if spin == "up" else n_up
    e_sigma = eps
    target = e_sigma + u * n_other
    next_order = abs(e_sigma**2 + 2.0 * n_other * e_sigma * u + n_other * u**2)

    n = np.array([100, 400, 1600, 6400])
    z = 1j * (2.0 * n + 1.0) * np.pi / beta
    g = A.greens_function_matsubara(z, eps, u, beta, spin=spin)

    # i omega G - 1 = target/z + next/z^2 + O(z^-3).  The *first* term may vanish identically
    # (E + n U = 0 happens, e.g. at eps_d = -1, U = 2 with n = 1/2), so the bound carries both
    # orders rather than assuming the leading one is present.
    m1 = np.abs(z * g - 1.0)
    bound1 = 1.5 * (abs(target) / np.abs(z) + next_order / np.abs(z) ** 2) + 1e-14
    assert np.all(m1 <= bound1), f"i omega G - 1: {m1} exceeds {bound1}"
    if m1[0] > 1e-13:
        assert m1[-1] < m1[0], "the first moment must improve as omega grows"

    m2 = np.abs(z**2 * (g - 1.0 / z) - target)
    assert np.all(m2 <= 1.5 * next_order / np.abs(z) + 1e-14), (
        f"second moment error {m2} exceeds 1.5*|E^2+2nEU+nU^2|/|omega| = "
        f"{1.5 * next_order / np.abs(z)}"
    )
    # and it really is the 1/omega order: quadrupling omega must cut it by about 4
    for i in range(n.size - 1):
        if m2[i] > 1e-12:
            assert m2[i + 1] <= 0.5 * m2[i], f"second moment not decaying as 1/omega: {m2}"


@pytest.mark.parametrize("eps,u,beta", CASES)
@pytest.mark.parametrize("spin", ["up", "dn"])
def test_lehmann_matches_closed_form_and_matrix(eps, u, beta, spin):
    """Lehmann representation (B) against the closed two-pole form (A), and ``G(-z) = conj(G(z))``."""
    n = np.arange(-20, 21)
    wn = 1j * (2.0 * n + 1.0) * np.pi / beta
    ga = A.greens_function_matsubara(wn, eps, u, beta, spin=spin)
    gb = B.greens_function_lehmann(wn, eps, u, beta, spin=spin)
    assert np.max(np.abs(ga - gb)) <= 1e-13, f"max|diff|={np.max(np.abs(ga - gb)):.3e}"
    back = A.greens_function_matsubara(-wn, eps, u, beta, spin=spin)
    assert np.max(np.abs(back - ga.conj())) <= 1e-15


@pytest.mark.parametrize("eps,u,beta", [(-1.0, 2.0, 10.0), (-0.3, 2.0, 10.0), (0.0, 0.0, 4.0)])
def test_reconstruction_midpoint_at_the_jump(eps, u, beta):
    """A truncated *fermionic* series converges to the midpoint ``n_sigma - 1/2`` at ``tau = 0``.

    This is the F2 mechanism, isolated.  ``G`` is antiperiodic with a jump of size ``-1``; its
    truncated Fourier series therefore converges at the jump to the average of the two
    one-sided limits, ``(G(0+) + G(0-))/2 = (-(1-n) + n)/2 = n - 1/2``, and *not* to either
    limit.  More frequencies move it towards that midpoint, never away from it.  In the
    interior the same series converges to ``G(tau)`` itself.
    """
    n = np.arange(-MIDPOINT_M, MIDPOINT_M + 1)
    wn = mb.fermionic_frequencies(n, beta)
    g = A.greens_function_matsubara(wn, eps, u, beta)
    n_up, n_dn = A.occupations(eps, u, beta)

    at_zero = float(mb.reconstruct_from_matsubara(np.array([0.0]), g, wn, beta)[0])
    assert abs(at_zero - (n_up - 0.5)) <= MIDPOINT_ATOL, (
        f"G_M(0)={at_zero!r} should approach the midpoint n-1/2={n_up - 0.5!r}"
    )
    # it is emphatically not either one-sided limit; those differ from the midpoint by 1/2
    g0p = -(1.0 - n_dn)
    assert abs(at_zero - g0p) >= 0.5 - MIDPOINT_ATOL, (
        f"G_M(0) must not converge to the right limit G(0+)={g0p!r}, got {at_zero!r}"
    )

    # interior: convergence to the true function, checked against the direct matrix path
    taus = np.linspace(0.1, 0.9, 9) * beta
    rec = mb.reconstruct_from_matsubara(taus, g, wn, beta)
    ref = B.greens_function_tau(taus, eps, u, beta)
    assert np.max(np.abs(rec - ref)) <= INTERIOR_ATOL, (
        f"interior reconstruction: max|diff|={np.max(np.abs(rec - ref)):.3e}"
    )
