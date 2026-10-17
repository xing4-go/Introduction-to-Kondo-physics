"""Path A --- closed-form statistical mechanics of the decoupled impurity (``Gamma = 0``).

The atomic limit is a four-state system.  With ``S_z = (n_up - n_dn)/2`` and a field ``h``
coupled to ``S_z`` the impurity Hamiltonian is

    H_at = (eps_d - h/2) n_up + (eps_d + h/2) n_dn + U n_up n_dn ,

whose eigenstates and eigenvalues are

    index   state        energy
    -----   ----------   --------------------
      0     |0>          0
      1     |up>         eps_d - h/2
      2     |dn>         eps_d + h/2
      3     |up dn>      2 eps_d + U

Everything in this module is a closed-form expression in ``(eps_d, U, beta, h)``.  No matrix
is built, and nothing from :mod:`atomic_matrix` is imported.  The two modules are deliberately
independent implementations of the same physics; they are compared in
``tests/test_atomic_paths.py``, and neither may be "fixed" to match the other.

Numerical convention
--------------------
All Boltzmann weights are formed in the log domain (``scipy.special.logsumexp`` /
``logaddexp``) so that ``beta * |E|`` up to ~700 causes no overflow and no loss of the small
weights.  Quantities are always returned as ``exp(log numerator - log Z)``, never as a ratio
of two exponentials.

Green's function convention
---------------------------
``G_sigma(tau) = -<T_tau d_sigma(tau) d^dag_sigma(0)>``.  Two exact properties are used as
tests and must not be "repaired" by hand:

* antiperiodicity ``G(tau + beta) = -G(tau)``;
* the spectral sum rule ``G(0+) - G(0-) = -1``, equivalently ``1 = int domega A(omega)``.

The closed form below is valid on ``0 < tau < beta``.  On that interval it is continuous, and
its one-sided limits are

    G(0+) = -(1 - n_{-sigma}) ,      G(beta-) = -n_{-sigma} .

It is *discontinuous* at the endpoints, with ``G(0+) - G(0-) = -1`` -- the spectral sum rule
``int domega A(omega) = 1``.  The two conventions that could be chosen there are not
interchangeable, so this module fixes one explicitly: the function is defined on the **closed**
interval ``[0, beta]`` by the analytic branch of the formula (right limit at 0, left limit at
beta), and extended to other periods by ``G(tau + beta) = -G(tau)``.  A ``tau`` that is an exact
non-zero multiple of ``beta`` is therefore evaluated as the left limit ``(-1)^n G(beta-)``, not
the right limit.

This matters: reducing ``tau`` into ``[0, beta)`` and multiplying by ``(-1)^{floor(tau/beta)}``
-- the obvious implementation, and the one this module originally had -- returns the *right*
limit at every wrap point and is off by exactly ``1`` at ``tau = beta``.  The matrix path in
:mod:`atomic_matrix` evaluates the trace for ``0 <= tau <= beta`` and returns the left limit,
so the two independent paths disagree by exactly ``1`` at ``tau = beta`` under the wrong
convention.  ``tests/test_atomic_greens.py`` pins this.
"""

from __future__ import annotations

import numpy as np
from scipy.special import logsumexp

__all__ = [
    "state_energies",
    "log_partition_function",
    "partition_function",
    "occupations",
    "double_occupancy",
    "local_moment_squared",
    "sz_squared",
    "magnetization",
    "chi_loc",
    "czz",
    "greens_function_tau",
    "greens_function_zero_plus",
    "greens_function_matsubara",
]

#: Spin labels accepted by the spin-resolved helpers.
SPINS = ("up", "dn")


def state_energies(eps_d: float, U: float, h: float = 0.0) -> np.ndarray:
    """The four atomic eigenvalues, in the fixed order ``|0>, |up>, |dn>, |up dn>``."""
    return np.array([0.0, eps_d - 0.5 * h, eps_d + 0.5 * h, 2.0 * eps_d + U])


def log_partition_function(eps_d: float, U: float, beta: float, h: float = 0.0) -> float:
    """``ln Z_at`` with ``Z_at = 1 + 2 e^{-beta eps_d} + e^{-beta(2 eps_d + U)}`` at ``h = 0``.

    Computed by ``logsumexp`` over the four eigenvalues rather than by the expanded
    polynomial, so that an extreme ``beta * eps_d`` does not produce ``inf - inf``.
    """
    return float(logsumexp(-beta * state_energies(eps_d, U, h)))


def partition_function(eps_d: float, U: float, beta: float, h: float = 0.0) -> float:
    """``Z_at`` itself.  Use :func:`log_partition_function` whenever ``Z`` is not needed."""
    return float(np.exp(log_partition_function(eps_d, U, beta, h)))


def occupations(
    eps_d: float, U: float, beta: float, h: float = 0.0
) -> tuple[float, float]:
    """Return ``(n_up, n_dn)``.

    ``n_up = (e^{-beta E_1} + e^{-beta E_3}) / Z_at`` and likewise for ``n_dn`` with ``E_2``.
    """
    E = state_energies(eps_d, U, h)
    lz = log_partition_function(eps_d, U, beta, h)
    n_up = float(np.exp(np.logaddexp(-beta * E[1], -beta * E[3]) - lz))
    n_dn = float(np.exp(np.logaddexp(-beta * E[2], -beta * E[3]) - lz))
    return n_up, n_dn


def double_occupancy(eps_d: float, U: float, beta: float, h: float = 0.0) -> float:
    """``D_occ = <n_up n_dn> = e^{-beta E_3} / Z_at``."""
    E = state_energies(eps_d, U, h)
    lz = log_partition_function(eps_d, U, beta, h)
    return float(np.exp(-beta * E[3] - lz))


def local_moment_squared(eps_d: float, U: float, beta: float, h: float = 0.0) -> float:
    """``M_loc^2 = <(n_up - n_dn)^2>``, evaluated in closed form rather than as ``n_d - 2 D_occ``.

    ``(n_up - n_dn)^2`` is ``1`` on the two singly-occupied states and ``0`` on ``|0>`` and
    ``|up dn>``, so the thermal average is just the singly-occupied Boltzmann weight over ``Z_at``:

        M_loc^2 = (e^{-beta E_1} + e^{-beta E_2}) / Z_at,   E_1,2 = eps_d -+ h/2,

    which at ``h = 0`` is ``2 e^{-beta eps_d} / Z_at``.  The algebraically equivalent
    ``n_up + n_dn - 2 D_occ`` computes three exponentials and cancels the ``e^{-beta E_3}`` term
    between them: exact in real arithmetic, but the cancellation is catastrophic in floating point
    whenever the doubly-occupied state dominates (``eps_d + U < 0``), where the result is a small
    difference of large numbers.  This form has no cancellation for any ``(eps_d, U, h, beta)``.
    Finding F-P4a; required by the P4 stage, not an optional tidy-up.

    The value is unchanged -- only its conditioning is -- and this is verified against the
    three-term expression in the atomic tests.
    """
    E = state_energies(eps_d, U, h)
    lz = log_partition_function(eps_d, U, beta, h)
    return float(np.exp(np.logaddexp(-beta * E[1], -beta * E[2]) - lz))



def sz_squared(eps_d: float, U: float, beta: float, h: float = 0.0) -> float:
    """``<S_z^2> = M_loc^2 / 4``."""
    return 0.25 * local_moment_squared(eps_d, U, beta, h)


def magnetization(eps_d: float, U: float, beta: float, h: float = 0.0) -> float:
    """``<S_z> = (n_up - n_dn)/2``.  Odd in ``h``; identically zero at ``h = 0``."""
    n_up, n_dn = occupations(eps_d, U, beta, h)
    return 0.5 * (n_up - n_dn)


def chi_loc(eps_d: float, U: float, beta: float) -> float:
    """Static local spin susceptibility.

    In the atomic limit ``S_z`` is conserved (``[H_at, S_z] = 0``), so the spin correlation
    function is ``tau``-independent and

        chi_loc = int_0^beta dtau C_zz(tau) = beta <S_z^2> = beta e^{-beta eps_d} / (2 Z_at) .

    This is the *exact* result, not a Curie approximation; ``beta/4`` at particle--hole
    symmetry is the free-spin value it approaches as ``beta U -> inf``.
    """
    return beta * sz_squared(eps_d, U, beta)


def czz(
    tau: np.ndarray | float, eps_d: float, U: float, beta: float, h: float = 0.0
) -> np.ndarray:
    """Local spin correlation function ``C_zz(tau) = <T_tau S_z(tau) S_z(0)>``.

    Constant in ``tau`` because ``S_z`` is conserved, and therefore continuous and periodic:
    ``C_zz(0) = C_zz(beta) = <S_z^2>`` with no jump at the endpoints.
    """
    tau_arr = np.atleast_1d(np.asarray(tau, dtype=float))
    return np.full(tau_arr.shape, sz_squared(eps_d, U, beta, h), dtype=float)


def greens_function_tau(
    tau: np.ndarray | float,
    eps_d: float,
    U: float,
    beta: float,
    h: float = 0.0,
    spin: str = "up",
) -> np.ndarray:
    """Atomic impurity Green's function on the imaginary-time circle.

        G_sigma(tau) = -(1/Z_at) [ e^{-tau E_sigma} + e^{-beta E_{-sigma}} e^{-tau (E_sigma + U)} ],
        0 < tau < beta,

    with ``E_up = eps_d - h/2``, ``E_dn = eps_d + h/2``.  Derived from the two Lehmann
    transitions that carry unit weight: ``<0|d_sigma|sigma>`` and
    ``<-sigma|d_sigma|sigma,-sigma>``.

    Convention at the discontinuity (see the module docstring): the function lives on the
    closed interval ``[0, beta]`` with the analytic branch of the formula -- right limit at
    ``tau = 0``, left limit at ``tau = beta`` -- and is extended by ``G(tau + beta) = -G(tau)``.
    An exact non-zero multiple of ``beta`` is evaluated as the left limit.
    """
    if spin not in SPINS:
        raise ValueError(f"spin must be one of {SPINS}, got {spin!r}")
    tau_arr = np.atleast_1d(np.asarray(tau, dtype=float))
    n_shift = np.floor(tau_arr / beta)
    t = tau_arr - n_shift * beta
    # At an exact multiple of beta the wrap lands on t == 0; step back one period so that the
    # formula is evaluated at t = beta (its left limit) instead of t = 0 (its right limit).
    at_wrap = (t == 0.0) & (n_shift > 0.0)
    n_shift = np.where(at_wrap, n_shift - 1.0, n_shift)
    t = np.where(at_wrap, beta, t)
    sign = np.where(n_shift.astype(np.int64) % 2 == 0, 1.0, -1.0)

    E = state_energies(eps_d, U, h)
    E_sigma, E_other = (E[1], E[2]) if spin == "up" else (E[2], E[1])
    lz = log_partition_function(eps_d, U, beta, h)

    log_first = -t * E_sigma
    log_second = -beta * E_other - t * (E_sigma + U)
    value = -np.exp(np.logaddexp(log_first, log_second) - lz)
    return value * sign


def greens_function_zero_plus(
    eps_d: float, U: float, beta: float, h: float = 0.0, spin: str = "up"
) -> float:
    """``G_sigma(0+) = -(1 - n_{-sigma})``, the right-hand limit at the origin."""
    _, n_dn = occupations(eps_d, U, beta, h)
    n_up = occupations(eps_d, U, beta, h)[0]
    n_other = n_dn if spin == "up" else n_up
    return -(1.0 - n_other)


def greens_function_matsubara(
    wn: np.ndarray | float,
    eps_d: float,
    U: float,
    beta: float,
    h: float = 0.0,
    spin: str = "up",
) -> np.ndarray:
    """Atomic impurity Green's function at fermionic Matsubara frequencies.

    The atomic limit has two poles, so the spectral function is a sum of two delta functions
    and the Green's function is a two-pole rational function:

        G_sigma(i omega_n) = (1 - n_{-sigma}) / (i omega_n - E_sigma)
                           +      n_{-sigma}  / (i omega_n - E_sigma - U) .

    ``beta`` is accepted for signature symmetry with :func:`greens_function_tau` but the
    result is temperature-independent given ``n_{-sigma}`` (which carries the temperature).
    """
    if spin not in SPINS:
        raise ValueError(f"spin must be one of {SPINS}, got {spin!r}")
    wn_arr = np.atleast_1d(np.asarray(wn, dtype=complex))
    E = state_energies(eps_d, U, h)
    E_sigma = E[1] if spin == "up" else E[2]
    n_up, n_dn = occupations(eps_d, U, beta, h)
    n_other = n_dn if spin == "up" else n_up
    return (1.0 - n_other) / (wn_arr - E_sigma) + n_other / (wn_arr - E_sigma - U)
