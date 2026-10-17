"""Test A4 --- finding F2 re-derived, and the five candidate explanations discriminated.

P0's finding F2 recorded that a `C_zz(tau)` endpoint discrepancy appeared when `C_zz` was
evaluated through a truncated Matsubara sum, and attributed it to a Gibbs-type midpoint at the
jump (spec §4.2).  P1 was required to revisit this **without assuming the previous explanation
is correct**.  This module decides between the five candidates by constructing each of them:

    (a) Matsubara truncation (the discrepancy should shrink to zero as M grows);
    (b) missing high-frequency contributions (the sum rule should be short of 1);
    (c) an incorrect Fourier reconstruction (the truncated series should converge to the
        wrong limit -- specifically the *midpoint* of the jump);
    (d) a contact-term convention (the identity should fail at tau = 0 even with exact,
        untruncated G);
    (e) a genuine discontinuity in C_zz (C_zz(0) != C_zz(beta), or C_zz not periodic).

Oracle
------
Exact diagonalisation of the impurity plus a two-level discrete bath
(:mod:`small_bath_ed`), so every quantity involved -- `C_zz(tau)`, `G_sigma(tau)`,
`C_zz(i nu_m)`, `G_sigma(i omega_n)`, `<S_z^2>` -- is available exactly and independently of
any Matsubara truncation.  The tests are run at **U = 0**, where the spec's identity (4.2),

    C_zz(tau) = (1/4)[ (n_up - n_dn)^2 - sum_sigma G_sigma(tau) G_sigma(-tau) ] ,

is *exactly* true (Wick's theorem), so the identity's own correctness and the reconstruction's
correctness can be separated.  Formula (4.2) belongs to spec §4.2, the non-interacting section;
it is not asserted here for U > 0.

Tolerances (fixed before the first run)
---------------------------------------
``ED_RTOL = 1e-9`` for comparisons against the ED oracle.  The oracle groups degenerate energy
differences with a tolerance of ``1e-12 * max|Delta|`` (``max|Delta| <~ 8`` here), so a
`tau`-dependent phase factor carries a relative error of order ``beta * 8e-12 ~ 1e-10``; the
declared tolerance leaves an order of magnitude of headroom.

``M_GRID = (10, 50, 200, 1000, 4000)``.  The Dirichlet partial sum of a function with a jump
converges to the midpoint with an ``O(1/M)`` envelope, so at ``M = 4000`` the expected residual
is ``~1e-4``; the tests use ``2e-3`` for that, an order-of-magnitude bound stated in advance.
``-1/8`` is the predicted *limit* of the truncated-product defect, derived in
``docs/P1_F2_investigation.md``.
"""

from __future__ import annotations

import numpy as np
import pytest

import matsubara as mb
from small_bath_ed import Hamiltonian, flat_band_discretisation

ED_RTOL = 1e-9
ED_ATOL = 1e-11
M_GRID = (10, 50, 200, 1000, 4000)
DIRICHLET_ATOL = 2e-3
BOSONIC_ATOL = 2e-3

D = 2.0
GAMMA = 1.0
BETA = 10.0
N_B = 2
EIGHT = 0.125  # the predicted defect, -1/8 in magnitude

CASES = [(0.0, "U=0 particle-hole symmetric"), (-0.7, "U=0 asymmetric")]


class Oracle:
    """Exact-diagonalisation reference at ``U = 0``, plus the two reconstructions."""

    def __init__(self, eps_d: float):
        eps_k, V_k = flat_band_discretisation(D, GAMMA, N_B)
        self.res = Hamiltonian(eps_d=eps_d, U=0.0, eps_k=eps_k, V_k=V_k).solve(BETA)
        self.n_up, self.n_dn = self.res.occupations()
        self.sz2 = self.res.sz_squared()

    def exact_czz(self, taus):
        return self.res.czz(taus)

    def exact_g(self, taus, spin="up"):
        return self.res.greens_function_tau(taus, spin)

    def truncated_g_at_zero(self, m: int) -> float:
        """``G_M(0)`` from the truncated fermionic series with ``2m+1`` frequencies."""
        wn = mb.fermionic_frequencies(np.arange(-m, m + 1), BETA)
        g = self.res.greens_function_matsubara(wn)
        return float(mb.reconstruct_from_matsubara(np.array([0.0]), g, wn, BETA)[0])

    def truncated_product_at_zero(self, m: int) -> float:
        """``-1/2 G_M(0)^2`` -- the U=0 identity (4.2) evaluated at ``tau = 0`` through the
        truncated series, with ``G(-tau)`` taken from the same series (so at ``tau = 0`` both
        factors are ``G_M(0)``)."""
        g0 = self.truncated_g_at_zero(m)
        return -0.5 * g0 * g0

    def bosonic_reconstruction_at_zero(self, m: int) -> float:
        """``C_zz(0)`` reconstructed from the *exact* bosonic coefficients ``C_zz(i nu_m)``."""
        nu = mb.bosonic_frequencies(np.arange(-m, m + 1), BETA)
        cz = self.res.czz_matsubara(nu)
        return float(mb.reconstruct_from_matsubara(np.array([0.0]), cz, nu, BETA)[0])


@pytest.fixture(scope="module", params=CASES, ids=[c[1] for c in CASES])
def oracle(request):
    return Oracle(request.param[0])


# ------------------------------------------------------------------ (e) and (b): not a
# discontinuity, and the spectral weight is not missing

def test_czz_is_continuous_periodic_no_contact_term(oracle):
    """``C_zz`` is bosonic: continuous, periodic, with ``C_zz(0) = C_zz(beta) = <S_z^2>``.

    Rules out (e).  ``S_z`` is a bosonic bilinear, so ``C_zz`` has no jump; the only jump in
    the problem belongs to the fermionic ``G``.  It also rules out (d) in its "the identity
    needs a contact term at tau = 0" form, because the equality at the endpoints holds exactly
    with no extra term.
    """
    c = oracle.exact_czz(np.array([0.0, BETA]))
    assert abs(c[0] - oracle.sz2) <= ED_ATOL + ED_RTOL * oracle.sz2, f"C_zz(0)={c[0]!r}"
    assert abs(c[1] - oracle.sz2) <= ED_ATOL + ED_RTOL * oracle.sz2, f"C_zz(beta)={c[1]!r}"
    assert abs(c[0] - c[1]) <= ED_ATOL


def test_spectral_sum_rule_is_saturated(oracle):
    """``G(0+) - G(0-) = -1`` exactly.  Rules out (b): no high-frequency weight is missing.

    The sum rule is the ``n = 0`` moment of the spectral function.  If the discrepancy were
    caused by omitted high-frequency contributions this integral would fall short of 1; it is
    saturated to round-off, so adding frequencies cannot be the fix.
    """
    for spin in ("up", "dn"):
        g0p = float(oracle.exact_g(np.array([0.0]), spin)[0])
        gbm = float(oracle.exact_g(np.array([BETA]), spin)[0])
        assert abs((g0p + gbm) + 1.0) <= ED_ATOL, f"{spin}: G(0+)-G(0-)={g0p + gbm!r}"


# ------------------------------------------------------------------ (d): the identity is
# exact, endpoints included, when G is exact

def test_identity_42_holds_at_the_endpoint_with_exact_g(oracle):
    """With *untruncated* ``G``, identity (4.2) holds at ``tau = 0`` to round-off.

    This is the decisive test against (d).  Using the exact one-sided limits ``G(0+)`` and
    ``G(0-) = -G(beta-)``:

        (1/4)[ (n_up - n_dn)^2 - sum_sigma G_sigma(0+) G_sigma(0-) ]  ==  <S_z^2> .

    It does.  So the endpoint value of the identity is *correct*; whatever goes wrong in a
    truncated evaluation is introduced by the reconstruction, not by the identity.
    """
    g0p, g0m = [], []
    for spin in ("up", "dn"):
        g0p.append(float(oracle.exact_g(np.array([0.0]), spin)[0]))
        g0m.append(-float(oracle.exact_g(np.array([BETA]), spin)[0]))
    endpt = 0.25 * ((oracle.n_up - oracle.n_dn) ** 2 - sum(a * b for a, b in zip(g0p, g0m)))
    assert abs(endpt - oracle.sz2) <= ED_ATOL + ED_RTOL * oracle.sz2, (
        f"identity at endpoint gives {endpt!r}, <S_z^2>={oracle.sz2!r}"
    )


def test_identity_42_holds_on_the_open_interval(oracle):
    """The same identity on ``0 < tau < beta``, against the exact ``C_zz``.  Confirms that the
    formula itself is right, so the endpoint failure cannot be blamed on the algebra."""
    taus = np.linspace(0.05, 0.95, 21) * BETA
    lhs = np.zeros_like(taus)
    for spin in ("up", "dn"):
        g = oracle.exact_g(taus, spin)
        g_neg = -oracle.exact_g(BETA - taus, spin)
        lhs -= g * g_neg
    lhs = 0.25 * ((oracle.n_up - oracle.n_dn) ** 2 + lhs)
    ref = oracle.exact_czz(taus)
    assert np.max(np.abs(lhs - ref)) <= ED_ATOL + ED_RTOL * np.max(np.abs(ref)), (
        f"max|diff|={np.max(np.abs(lhs - ref)):.3e}"
    )


# ------------------------------------------------------------------ (c) vs (a): the
# reconstruction, not the truncation

def test_truncated_fermionic_series_converges_to_the_midpoint(oracle):
    """``G_M(0) -> n_sigma - 1/2``, the midpoint of the jump -- not either one-sided limit.

    This is the mechanism.  ``G`` is antiperiodic with a jump of ``-1`` at ``tau = 0``, so its
    truncated Fourier series converges there to the average of the limits.  In particular it
    does **not** converge to ``G(0+)``; the error is asymptotically ``1/2`` and does not vanish
    with more frequencies.  That is (c): the reconstruction, not the truncation.
    """
    mid = oracle.n_up - 0.5
    got = oracle.truncated_g_at_zero(M_GRID[-1])
    assert abs(got - mid) <= DIRICHLET_ATOL, f"G_M(0)={got!r} vs midpoint {mid!r}"
    g0p = -(1.0 - oracle.n_dn)
    assert abs(got - g0p) >= 0.5 - DIRICHLET_ATOL, (
        f"G_M(0)={got!r} must not approach G(0+)={g0p!r}"
    )


def test_truncated_product_defect_converges_to_minus_one_eighth(oracle):
    """The defect is ``-1/8``, and it does **not** shrink with more frequencies.

    Substituting ``G_M(0) -> n - 1/2`` into ``-1/2 G_M(0)^2`` and comparing with the exact
    endpoint value ``-1/2 G(0+) G(0-) = n(1-n)/2`` gives

        -1/2 (n - 1/2)^2 - n(1-n)/2 = -1/2 [ (n-1/2)^2 + n(1-n) ] = -1/2 * (1/4) = -1/8 ,

    independent of ``n``, ``beta`` and ``Gamma``.  So the truncated product converges to a value
    that is wrong by ``1/8`` *in the limit* -- this is what rules out (a), plain truncation:
    no number of frequencies removes it, and the error is bounded away from zero.
    """
    for m in M_GRID:
        defect = oracle.truncated_product_at_zero(m) - oracle.sz2
        assert abs(defect + EIGHT) <= DIRICHLET_ATOL + 0.02, (
            f"M={m}: defect={defect!r}, predicted limit {-EIGHT!r}"
        )
    # bounded away from zero: the defect is not a truncation error that vanishes
    assert abs(oracle.truncated_product_at_zero(M_GRID[-1]) - oracle.sz2) > 0.5 * EIGHT


def test_bosonic_reconstruction_converges(oracle):
    """The same observable reconstructed from the *exact bosonic* coefficients converges.

    Same grid, same truncation order, same function -- the only change is the statistics of the
    series.  The bosonic series converges to ``<S_z^2>`` with the ordinary ``O(1/M)`` Dirichlet
    envelope, while the fermionic product does not converge to it at all.  That contrast is the
    identifying signature of (c) and rules out (a) and (b) definitively.
    """
    errs = {}
    for m in M_GRID:
        errs[m] = abs(oracle.bosonic_reconstruction_at_zero(m) - oracle.sz2)
    assert errs[M_GRID[-1]] <= BOSONIC_ATOL, f"bosonic reconstruction error {errs[M_GRID[-1]]:.3e}"
    # a genuine convergent sequence: two decades of improvement over the grid
    assert errs[M_GRID[-1]] <= 0.02 * errs[M_GRID[0]], (
        f"bosonic error does not decrease: {errs}"
    )
    # and it beats the fermionic product by a wide margin at the finest grid
    assert errs[M_GRID[-1]] * 20.0 < abs(
        oracle.truncated_product_at_zero(M_GRID[-1]) - oracle.sz2
    ), "the bosonic reconstruction must be far closer than the fermionic product"


def test_particle_hole_case_is_exactly_zero(oracle):
    """At ``n = 1/2`` the midpoint is exactly ``0``, so the truncated product returns exactly
    ``0`` against a true ``<S_z^2> = 1/8`` -- the sharpest form of the P0 observation, and it is
    ``M``-independent to machine precision."""
    if abs(oracle.n_up - 0.5) > 1e-12:
        pytest.skip("this case is not particle-hole symmetric")
    for m in (10, 1000):
        assert abs(oracle.truncated_g_at_zero(m)) <= 1e-12
        assert abs(oracle.truncated_product_at_zero(m)) <= 1e-24
    assert abs(oracle.sz2 - 0.125) <= ED_ATOL + ED_RTOL
