"""Path B --- direct matrix calculations in the four-dimensional impurity Hilbert space.

This module is the second, independent route to every atomic-limit observable.  It builds
explicit ``4 x 4`` matrices in the occupation basis ``|0>, |up>, |dn>, |up dn>`` and obtains
every quantity as a trace.  It does **not** import :mod:`atomic_exact`, and
:mod:`atomic_exact` does not import it: the two paths share no observable implementation, so
an algebraic slip in one closed form cannot be masked by the same slip in the other.

Fermionic sign convention (fixed, and checked in the tests)
-----------------------------------------------------------
With ``|up dn> = d^dag_up d^dag_dn |0>``:

    d_up |0>   = 0          d_up |up>       = |0>      d_up |dn>   = 0
    d_up |up dn> = |dn>     d_dn |dn>       = |0>      d_dn |up>   = 0
    d_dn |up dn> = -|up>    d_dn |0>        = 0

so the two ``d_dn`` matrix elements have opposite signs while all ``d_up`` elements are
``+1``.  Only ``|matrix element|^2`` enters the Green's function, so the sign of the state
convention cancels there; it is fixed anyway because a wrong relative sign would show up in
the anticommutator check ``{d_sigma, d^dag_sigma} = 1``.

Stability
---------
Every Boltzmann operator is formed from ``H`` shifted by its smallest eigenvalue, i.e. from
``H' = H - E_min * 1`` with all eigenvalues ``>= 0``.  Then ``expm(-s H')`` has eigenvalues in
``(0, 1]`` for ``s >= 0`` and cannot overflow, and every quantity returned here is a *ratio*
of traces in which the shift cancels exactly.  ``logZ`` is the only place the shift is undone.
"""

from __future__ import annotations

import numpy as np
from scipy.linalg import expm

__all__ = [
    "BASIS",
    "operators",
    "log_partition_function",
    "occupations",
    "double_occupancy",
    "local_moment_squared",
    "sz_squared",
    "magnetization",
    "chi_loc",
    "czz",
    "greens_function_tau",
    "greens_function_lehmann",
]

#: Occupation basis, in the fixed order used by ``atomic_exact.state_energies``.
BASIS = ("|0>", "|up>", "|dn>", "|up dn>")


def operators(
    eps_d: float, U: float, h: float = 0.0
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Return ``(H, n_up, n_dn, d_up, d_dn)`` as ``4 x 4`` matrices."""
    n_up = np.diag([0.0, 1.0, 0.0, 1.0])
    n_dn = np.diag([0.0, 0.0, 1.0, 1.0])

    d_up = np.zeros((4, 4))
    d_up[0, 1] = 1.0  # <0|  d_up |up>
    d_up[2, 3] = 1.0  # <dn| d_up |up dn>

    d_dn = np.zeros((4, 4))
    d_dn[0, 2] = 1.0  # <0|  d_dn |dn>
    d_dn[1, 3] = -1.0  # <up| d_dn |up dn>   (fermionic sign)

    H = (eps_d - 0.5 * h) * n_up + (eps_d + 0.5 * h) * n_dn + U * (n_up @ n_dn)
    return H, n_up, n_dn, d_up, d_dn


def _shift(H: np.ndarray) -> tuple[np.ndarray, float]:
    """Return ``(H - E_min * 1, E_min)``."""
    e_min = float(np.linalg.eigvalsh(H).min())
    return H - e_min * np.eye(H.shape[0]), e_min


def _boltzmann(H: np.ndarray, beta: float) -> tuple[np.ndarray, float, float]:
    """Return ``(W, logZ, E_min)`` with ``W = exp(-beta (H - E_min))`` and
    ``logZ = ln Tr exp(-beta H)``.  ``W / Tr W`` is the correct thermal density matrix."""
    Hs, e_min = _shift(H)
    W = expm(-beta * Hs)
    log_z = float(np.log(np.trace(W))) - beta * e_min
    return W, log_z, e_min


def log_partition_function(eps_d: float, U: float, beta: float, h: float = 0.0) -> float:
    """``ln Tr exp(-beta H)`` by matrix exponential."""
    H, *_ = operators(eps_d, U, h)
    _, log_z, _ = _boltzmann(H, beta)
    return log_z


def _average(O: np.ndarray, eps_d: float, U: float, beta: float, h: float = 0.0) -> float:
    """``Tr[W O] / Tr[W]`` -- the shift cancels, so this is ``<O>`` exactly."""
    H, *_ = operators(eps_d, U, h)
    W, _, _ = _boltzmann(H, beta)
    return float(np.trace(W @ O) / np.trace(W))


def occupations(eps_d: float, U: float, beta: float, h: float = 0.0) -> tuple[float, float]:
    """``(<n_up>, <n_dn>)`` as traces."""
    H, n_up, n_dn, _, _ = operators(eps_d, U, h)
    W, _, _ = _boltzmann(H, beta)
    Z = np.trace(W)
    return float(np.trace(W @ n_up) / Z), float(np.trace(W @ n_dn) / Z)


def double_occupancy(eps_d: float, U: float, beta: float, h: float = 0.0) -> float:
    """``<n_up n_dn>`` as a trace."""
    H, n_up, n_dn, _, _ = operators(eps_d, U, h)
    return _average(n_up @ n_dn, eps_d, U, beta, h)


def local_moment_squared(eps_d: float, U: float, beta: float, h: float = 0.0) -> float:
    """``<(n_up - n_dn)^2>`` built as the square of the operator, not from occupations."""
    H, n_up, n_dn, _, _ = operators(eps_d, U, h)
    return _average((n_up - n_dn) @ (n_up - n_dn), eps_d, U, beta, h)


def _sz_matrix(h: float = 0.0) -> np.ndarray:
    """``S_z = (n_up - n_dn)/2`` (independent of ``h``; ``h`` enters through ``H``)."""
    return np.diag([0.0, 0.5, -0.5, 0.0])


def sz_squared(eps_d: float, U: float, beta: float, h: float = 0.0) -> float:
    """``<S_z^2>`` as a trace of ``S_z @ S_z``."""
    S = _sz_matrix(h)
    return _average(S @ S, eps_d, U, beta, h)


def magnetization(eps_d: float, U: float, beta: float, h: float = 0.0) -> float:
    """``<S_z>`` as a trace."""
    return _average(_sz_matrix(h), eps_d, U, beta, h)


def chi_loc(eps_d: float, U: float, beta: float) -> float:
    """``chi_loc = int_0^beta dtau C_zz(tau)``.

    Computed as ``beta <S_z^2>``, exploiting ``[H_at, S_z] = 0`` at ``h = 0`` -- which is
    itself verified independently in the tests by integrating :func:`czz` numerically and by
    differencing :func:`magnetization` in ``h``.
    """
    return beta * sz_squared(eps_d, U, beta)


def czz(
    tau: np.ndarray | float, eps_d: float, U: float, beta: float, h: float = 0.0
) -> np.ndarray:
    """``C_zz(tau) = <T_tau S_z(tau) S_z(0)>`` directly from matrices:

        C_zz(tau) = Tr[ e^{-(beta - tau) H} S_z e^{-tau H} S_z ] / Tr[ e^{-beta H} ] .

    ``S_z`` is bosonic, so this is periodic and continuous; ``tau = 0`` gives
    ``Tr[e^{-beta H} S_z^2]/Z = <S_z^2>`` with no special handling.
    """
    H, *_ = operators(eps_d, U, h)
    Hs, _ = _shift(H)
    S = _sz_matrix(h)
    tau_arr = np.atleast_1d(np.asarray(tau, dtype=float)).astype(complex)
    # Every trace below uses the *shifted* H, so both numerator and denominator carry the
    # same factor exp(beta * E_min) and it cancels.  Use Z_shifted, not the true Z.
    minus_beta_h = expm(-beta * Hs)
    z_shifted = float(np.real(np.trace(minus_beta_h)))

    out = np.empty(tau_arr.shape, dtype=float)
    for i, t in enumerate(tau_arr):
        if t == 0.0:
            # S_z commutes with H, so this is exact and avoids one exponential.
            num = np.trace(minus_beta_h @ S @ S)
        else:
            num = np.trace(expm(-(beta - t) * Hs) @ S @ expm(-t * Hs) @ S)
        out[i] = float(np.real(num)) / z_shifted
    return out


def greens_function_tau(
    tau: np.ndarray | float,
    eps_d: float,
    U: float,
    beta: float,
    h: float = 0.0,
    spin: str = "up",
) -> np.ndarray:
    """``G_sigma(tau) = -Tr[ e^{-(beta - tau) H} d_sigma e^{-tau H} d^dag_sigma ] / Z``.

    A direct matrix evaluation for ``0 <= tau <= beta``; no Matsubara sum and no closed form
    is involved, so this is an independent reference for :func:`atomic_exact.greens_function_tau`
    and for any Fourier reconstruction of it.
    """
    if spin not in ("up", "dn"):
        raise ValueError(f"spin must be 'up' or 'dn', got {spin!r}")
    H, _, _, d_up, d_dn = operators(eps_d, U, h)
    d = d_up if spin == "up" else d_dn
    Hs, e_min = _shift(H)
    lz = log_partition_function(eps_d, U, beta, h)
    tau_arr = np.atleast_1d(np.asarray(tau, dtype=float))
    out = np.empty(tau_arr.shape, dtype=float)
    for i, t in enumerate(tau_arr):
        num = np.trace(expm(-(beta - t) * Hs) @ d @ expm(-t * Hs) @ d.T.conj())
        out[i] = -float(np.real(num)) / np.exp(lz + beta * e_min)
    return out


def greens_function_lehmann(
    wn: np.ndarray | float,
    eps_d: float,
    U: float,
    beta: float,
    h: float = 0.0,
    spin: str = "up",
) -> np.ndarray:
    """``G_sigma(i omega_n)`` from the Lehmann representation in the eigenbasis of ``H``.

        G_sigma(i omega_n) = (1/Z) sum_{mn} |<m|d_sigma|n>|^2
                             * (e^{-beta E_m} + e^{-beta E_n}) / (i omega_n + E_m - E_n) .

    The Boltzmann factors are combined with ``logaddexp`` in the log domain.  This is the
    "Lehmann representation" half of the Lehmann-vs-direct-matrix comparison; its partner is
    the quadrature of :func:`greens_function_tau` in the tests.
    """
    if spin not in ("up", "dn"):
        raise ValueError(f"spin must be 'up' or 'dn', got {spin!r}")
    H, _, _, d_up, d_dn = operators(eps_d, U, h)
    d = d_up if spin == "up" else d_dn
    wn_arr = np.atleast_1d(np.asarray(wn, dtype=complex))

    E, Uvec = np.linalg.eigh(H)
    lz = float(logsumexp_shifted(E, beta))
    # matrix elements |<m|d|n>|^2 in the eigenbasis
    Dm = Uvec.T.conj() @ d @ Uvec
    weight = np.abs(Dm) ** 2  # (m, n)

    out = np.zeros(wn_arr.shape, dtype=complex)
    for i, w in enumerate(wn_arr):
        denom = w + E[:, None] - E[None, :]
        log_boltz = np.array(
            [
                [np.logaddexp(-beta * E[m], -beta * E[n]) - lz for n in range(4)]
                for m in range(4)
            ]
        )
        contrib = np.exp(log_boltz) * weight / denom
        out[i] = contrib.sum()
    return out


def logsumexp_shifted(E: np.ndarray, beta: float) -> float:
    """``ln sum exp(-beta E)`` with the minimum eigenvalue removed first."""
    e = -beta * (E - E.min())
    return float(np.log(np.exp(e).sum()) - beta * E.min())
