"""Matsubara frequency grids and Fourier transforms.

Pure bookkeeping: no physics, no model parameters.  The statistics of the frequency grid is
always explicit in the function name, because conflating the two is the error this module
exists to make impossible -- a fermionic correlator (antiperiodic, odd frequencies, jump at
``tau = 0``) and a bosonic correlator (periodic, even frequencies, continuous) are *not*
interchangeable, and several observables in this project are built from products of the
former while being, themselves, the latter.

Conventions
-----------
    fermionic:  omega_n = (2n + 1) pi / beta,   G(tau + beta) = -G(tau)
    bosonic:    nu_m    = 2m pi / beta,         C(tau + beta) = +C(tau)

Transform pair used throughout::

    f(i omega_n) = int_0^beta dtau e^{i omega_n tau} f(tau)
    f(tau)       = (1/beta) sum_n e^{-i omega_n tau} f(i omega_n)

with the sign of the exponent fixed as above.  ``f`` real implies
``f(-i omega_n) = conj(f(i omega_n))``; that is used as a consistency check in the tests.
"""

from __future__ import annotations

import numpy as np

__all__ = [
    "fermionic_frequencies",
    "bosonic_frequencies",
    "reconstruct_from_matsubara",
    "periodic_trapezoid_transform",
]


def fermionic_frequencies(n: np.ndarray | int, beta: float) -> np.ndarray:
    """``i omega_n = i (2n + 1) pi / beta`` for integer ``n`` (an array or a symmetric range)."""
    n_arr = np.atleast_1d(np.asarray(n, dtype=float))
    return 1j * (2.0 * n_arr + 1.0) * np.pi / beta


def bosonic_frequencies(n: np.ndarray | int, beta: float) -> np.ndarray:
    """``i nu_m = i 2m pi / beta`` for integer ``m``."""
    m_arr = np.atleast_1d(np.asarray(n, dtype=float))
    return 1j * 2.0 * m_arr * np.pi / beta


def reconstruct_from_matsubara(
    taus: np.ndarray,
    coefficients: np.ndarray,
    freqs: np.ndarray,
    beta: float,
) -> np.ndarray:
    """``f(tau) = (1/beta) sum_n e^{-i omega_n tau} f(i omega_n)``.

    ``coefficients`` and ``freqs`` must be the *same* statistics and must be a symmetric set
    ``-n ... n`` so that the sum is real to round-off for real ``coefficients``.
    """
    taus = np.atleast_1d(np.asarray(taus, dtype=float))
    coeffs = np.asarray(coefficients, dtype=complex)
    freqs = np.asarray(freqs, dtype=complex)
    if coeffs.shape != freqs.shape:
        raise ValueError("coefficients and freqs must have the same shape")
    phase = np.exp(-1j * np.outer(taus, freqs.imag))
    return np.real(phase @ coeffs) / beta


def periodic_trapezoid_transform(
    taus: np.ndarray, values: np.ndarray, freqs: np.ndarray, beta: float
) -> np.ndarray:
    """``int_0^beta dtau e^{i omega_n tau} f(tau)`` by the periodic trapezoid rule.

    ``taus`` must be a uniform grid on ``[0, beta)`` (the endpoint ``beta`` is *not* included;
    it is the same point as ``0``).  For a smooth periodic ``f`` the periodic trapezoid rule is
    spectrally accurate, so this is a legitimate reference.  For a function with a jump --
    a fermionic ``G(tau)``, say -- it is only first-order accurate near the jump and must not
    be used as a reference; supply the analytic or Lehmann coefficients instead.
    """
    taus = np.atleast_1d(np.asarray(taus, dtype=float))
    values = np.atleast_1d(np.asarray(values, dtype=float))
    freqs = np.atleast_1d(np.asarray(freqs, dtype=complex))
    if taus.shape != values.shape:
        raise ValueError("taus and values must have the same shape")
    h = beta / taus.size
    if not np.allclose(np.diff(taus), h, rtol=1e-12, atol=1e-14):
        raise ValueError("taus must be a uniform grid on [0, beta)")
    phase = np.exp(1j * np.outer(freqs.imag, taus))
    return h * (phase @ values)
