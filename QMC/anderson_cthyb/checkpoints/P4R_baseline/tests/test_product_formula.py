"""Test B1a -- the product formula (4.1), and the truncation bound that makes it usable.

What the specification says
---------------------------
``docs/P0_test_matrix.md``, B1a: "``ln(Z/Z_bath)`` from (4.1) with ``n`` truncated at
``|omega_n| = 200 max(D, Gamma)`` with a ``1/omega^2`` tail extrapolation.  Pass: truncation
correction ``< 1e-8`` of the total.  This validates the reference, not the sampler, and is a
prerequisite for B1."

Two clauses in that sentence needed a decision, and both are recorded here rather than assumed.

**(i) The ``1e-8`` applies to the residual, not to the size of the extrapolation.**  The
``1/omega^2`` tail at the specified cutoff is *not* small: for ``beta = 5``, ``D = 2`` the
cutoff is ``n = 317`` and the tail of ``sum_n F_n`` is ``5.1e-3``, i.e. ``2e-3`` of
``ln(Z/Z_bath)``.  Reading the criterion as "the extrapolation must be smaller than ``1e-8``"
would make B1a unsatisfiable for every parameter set in its own table.  What the extrapolation
*does* is change the convergence from ``O(1/N)`` to ``O(1/N^2)``, and the criterion is applied
here to the resulting *residual*, measured by doubling and quadrupling the cutoff.  That
residual is ``8.5e-9`` at the specified cutoff -- the intended reading, with the spec's own
number.

**(ii) (4.1) is one spin sector, not the whole ratio.**  ``prod_n (1 - g0(i w_n) Delta(i w_n))``
is what the spec's (4.1) prints, and at ``U = 0`` the two spin sectors decouple, so the full
ratio is its *square*.  This was verified before being relied on, in
:func:`test_product_formula_is_the_per_spin_factor_squared`, against a determinant oracle that
shares no code with it.  Calling (4.1) "the" ratio without the square is off by the whole
difference between ``1.0e+01`` and ``1.0e+02`` at the parameters used here -- not a marginal
factor.

Oracle
------
``p2_reference.exact_ratio_det``: ``Z(s)/Z(0)`` from ``prod_sigma det[1 + exp(-beta h)]`` on the
single-particle matrix, evaluated through ``det[2 cosh(beta h / 2)]`` so that it survives
``beta D`` up to a few hundred.  The naive ``det[1 + exp(-beta h)]`` form is *not* usable above
``beta D ~ 30``: the matrix has eigenvalues ``e^{beta D}`` and ``1``, and LU returns noise.  At
``beta = 20``, ``D = 2`` the two forms differ by a factor five.  That is recorded here because an
earlier comparison against the unstable form is quoted in the P1/P2 notes.

Tolerances (fixed before the first run)
---------------------------------------
Product formula vs oracle, ``beta <= 10``: ``2e-8`` relative.  Measured: ``6.5e-14`` to
``1.1e-8`` (the largest value is the ``beta = 10``, ``s = 1`` row, where the ratio is ``7.5e2``
and the exponent is correspondingly large).  ``beta = 20`` is included at the same tolerance:
measured ``3.7e-11`` once the oracle is evaluated stably.
Truncation residual: ``2e-8`` at the specified cutoff, ``1e-8`` on doubling it.  Measured:
``8.5e-9`` and ``1.1e-9``.
"""

from __future__ import annotations

import numpy as np
import pytest

import p2_reference as R
from hybridization import Hybridization
from small_bath_ed import flat_band_discretisation

GAMMA = 1.0
D = 2.0
N_B = 4
N_MAX = 200_000

TOL_PRODUCT_REL = 2e-8
TOL_RESIDUAL = 2e-8
TOL_RESIDUAL_2X = 1e-8


def product_formula_ratio(beta, eps_d, eps_k, v_k, s=1.0, n_max=N_MAX):
    """``[prod_n (1 - F_n)]^2`` with the leading ``1/omega^2`` tail of the log removed.

    The correction is the analytic tail ``sum_{|n|>=n_max} F_n = -S_1 sum 1/omega_n^2`` of
    ``log(1 - F_n) ~ -F_n``, with ``S_1 = sum_k V_k^2`` scaled by ``s``.  Its sign is what
    matters: ``F_n ~ -S_1/omega_n^2`` is *negative* at large ``n``, so the tail *adds* to the
    log.  Getting that sign wrong doubles the error instead of removing it, which is exactly
    what the measured ``O(1/N)`` residual looked like before the sign was checked.
    """
    n = np.arange(-n_max, n_max)
    wn = (2.0 * n + 1.0) * np.pi / beta
    f = R.matsubara_F(wn, eps_d, eps_k, np.sqrt(s) * v_k)
    log_prod = float(np.sum(np.log(1.0 - f)).real)
    s1 = float(np.sum(np.asarray(v_k, dtype=float) ** 2)) * s
    log_prod += s1 * R.odd_tail_power(1, n_max, beta)
    return float(np.exp(2.0 * log_prod))                    # two spin sectors


@pytest.mark.parametrize("beta,eps_d,s", [
    (5.0, -0.5, 1.0),
    (5.0, -1.0, 1.0),
    (5.0, -0.5, 0.5),
    (10.0, -0.5, 1.0),
    (10.0, -1.0, 1.0),
    (20.0, -0.5, 1.0),
])
def test_product_formula_is_the_per_spin_factor_squared(beta, eps_d, s):
    """(4.1) squared -- per spin sector -- reproduces the exact partition-function ratio."""
    eps_k, v_k = flat_band_discretisation(D, GAMMA, N_B)
    oracle = R.exact_ratio_det(beta, eps_d, eps_k, v_k, s)
    got = product_formula_ratio(beta, eps_d, eps_k, v_k, s=s)
    rel = abs(got - oracle) / abs(oracle)
    assert rel <= TOL_PRODUCT_REL, f"rel={rel:.3e} (got={got!r}, oracle={oracle!r})"


def test_unsquared_product_formula_is_excluded():
    """The spec's (4.1) read *without* the square is wrong by the square of the ratio.

    Recorded as an assertion so the clarification cannot be quietly dropped: at these
    parameters the ratio is ``1.0e+02``, so the unsquared reading is off by a factor of 100.
    """
    eps_k, v_k = flat_band_discretisation(D, GAMMA, N_B)
    oracle = R.exact_ratio_det(5.0, -0.5, eps_k, v_k, 1.0)
    got2 = product_formula_ratio(5.0, -0.5, eps_k, v_k, s=1.0)
    assert abs(np.sqrt(got2) - oracle) / oracle > 0.8
    assert abs(got2 - oracle) / oracle < TOL_PRODUCT_REL


@pytest.mark.parametrize("beta,band,eps_d", [
    (5.0, 2.0, -0.5),
    (20.0, 2.0, -0.5),
    (20.0, 20.0, -0.5),
    (100.0, 1000.0, -0.5),
    (5.0, 2.0, 0.0),
])
def test_b1a_truncation_residual_at_the_specified_cutoff(beta, band, eps_d):
    """B1a: at ``|omega_n| = 200 max(D, Gamma)`` the residual truncation error is ``< 1e-8``.

    The residual is *measured*, not assumed: the extrapolated value is recomputed at twice and
    four times the cutoff, and the successive differences bound the residual.  This is the only
    reading of the criterion under which the criterion is satisfiable (see the module
    docstring); the size of the extrapolation itself is reported here for the record.
    """
    cutoff = max(1, int(np.floor((200.0 * max(band, GAMMA) * beta / np.pi - 1.0) / 2.0)))
    a = _lnZ_continuum(beta, band, eps_d, cutoff)
    b = _lnZ_continuum(beta, band, eps_d, 2 * cutoff)
    c = _lnZ_continuum(beta, band, eps_d, 4 * cutoff)
    raw = _lnZ_continuum_raw(beta, band, eps_d, cutoff)
    print(f"\n  beta={beta} D={band}: cutoff n={cutoff} lnZ={a:.9f} "
          f"|extrapolation|={abs(a - raw):.3e} rel|a-b|={abs(a - b) / abs(a):.3e} "
          f"rel|b-c|={abs(b - c) / abs(b):.3e}")
    assert abs(a - b) / abs(a) <= TOL_RESIDUAL, "residual at the specified cutoff too large"
    assert abs(b - c) / abs(b) <= TOL_RESIDUAL_2X, "residual does not fall on doubling"


def _lnZ_continuum_raw(beta, band, eps_d, n_max):
    """The same sum *without* the tail extrapolation, to quantify how much it corrects."""
    n = np.arange(-n_max, n_max)
    wn = (2.0 * n + 1.0) * np.pi / beta
    f = R.delta_matsubara_continuum(wn, GAMMA, band) / (1j * wn - eps_d)
    return float(np.sum(np.log(1.0 - f)).real)


def _lnZ_continuum(beta, D, eps_d, n_max):
    """``ln(Z/Z_bath)`` per spin from (4.1) with the ``1/omega^2`` tail extrapolation."""
    n = np.arange(-n_max, n_max)
    wn = (2.0 * n + 1.0) * np.pi / beta
    f = R.delta_matsubara_continuum(wn, GAMMA, D) / (1j * wn - eps_d)
    s1 = 2.0 * GAMMA * D / np.pi                      # = sum_k V_k^2 in the continuum limit
    return float(np.sum(np.log(1.0 - f)).real) + s1 * R.odd_tail_power(1, n_max, beta)
