"""Determinant of the hybridization matrix for one spin sector -- convention C2.

The expansion (3.1) of the partition function needs, for each spin ``sigma`` and each
configuration of ``k_sigma`` kink pairs ``(s_i, e_i)``, the ``k x k`` matrix

    ``(M_sigma)_{ij} = Delta_sigma(s_i - e_j)``,     rows indexed by creation (kink) times,
                                                      columns by annihilation (antikink) times,

with each pair unwrapped so that ``e_i - s_i`` lies in ``(0, beta)``.  The sign of the
determinant is what carries the fermionic antisymmetry, and the *reversed* convention
``Delta(e_j - s_i)`` flips it (it gives ``det M < 0`` already at ``k = 1``, because
``Delta(-l) = -Delta(beta - l) > 0`` for ``0 < l < beta``).  This module therefore exposes the
convention explicitly and pins it with a sign assertion.

``k = 0`` -- an empty spin sector, whether it means "never occupied" or "occupied throughout"
(occupation function conventions C1) -- has ``det M = 1`` by definition, and is handled without
building a matrix.

No fast determinant updates live here.  Everything is a direct factorisation of the assembled
matrix, which is the reference the P3 update rules must reproduce.
"""

from __future__ import annotations

import numpy as np

__all__ = [
    "hybridization_matrix",
    "det_with_sign",
    "log_abs_det",
    "assert_positive_weights",
]


def hybridization_matrix(delta, s, e) -> np.ndarray:
    """Assemble ``(M)_{ij} = Delta(s_i - e_j)``.

    Parameters
    ----------
    delta : callable
        The kernel, accepting an array of real arguments and wrapping them antiperiodically
        (``Hybridization.tau``).
    s, e : array_like
        Creation and annihilation times, same length ``k``, with ``e_i - s_i`` in ``(0, beta)``.
        ``e`` may lie outside ``[0, beta)`` for a segment that crosses the imaginary-time
        boundary; ``delta`` handles the wrap.

    Returns
    -------
    numpy.ndarray
        ``k x k`` real matrix.  Empty (shape ``(0, 0)``) when ``k = 0``.
    """
    s = np.atleast_1d(np.asarray(s, dtype=float)).ravel()
    e = np.atleast_1d(np.asarray(e, dtype=float)).ravel()
    if s.shape != e.shape:
        raise ValueError(f"creation and annihilation times must have equal length, got {s.shape} and {e.shape}")
    if s.size == 0:
        return np.zeros((0, 0))
    m = np.asarray(delta(s[:, None] - e[None, :]), dtype=float)
    if m.shape != (s.size, e.size):
        raise ValueError(f"delta returned shape {m.shape}, expected {(s.size, e.size)}")
    return m


def det_with_sign(matrix) -> tuple[float, float]:
    """Return ``(log|det|, sign)`` for a direct (un-updated) determinant.

    ``k = 0`` returns ``(0.0, 1.0)``: the empty product is one.  Otherwise
    ``numpy.linalg.slogdet`` is used, so the log is computed without overflow for large ``k``.
    A zero determinant returns ``(-inf, sign)`` rather than raising; callers decide whether that
    is a legal configuration (rank deficiency is possible for a *finite* bath, where
    ``Delta`` has only ``N_b`` poles).
    """
    m = np.asarray(matrix, dtype=float)
    if m.size == 0:
        return 0.0, 1.0
    if m.ndim != 2 or m.shape[0] != m.shape[1]:
        raise ValueError(f"determinant needs a square matrix, got shape {m.shape}")
    sign, logabs = np.linalg.slogdet(m)
    return float(logabs), float(sign)


def log_abs_det(matrix) -> float:
    """``log|det M|`` alone; see :func:`det_with_sign`."""
    return det_with_sign(matrix)[0]


def assert_positive_weights(kernels, configurations, rtol: float = 1e-10) -> None:
    """Check the §3.5 prediction that ``det M_up * det M_dn > 0`` at zero field.

    Parameters
    ----------
    kernels : mapping
        ``{"up": delta_up, "dn": delta_dn}``; at zero field the two kernels are identical and
        only the configuration differs.
    configurations : iterable of mapping
        Each item maps a spin label to ``(s, e)`` arrays.  A missing spin means ``k = 0``.

    Raises
    ------
    AssertionError
        With the offending configuration if a product of determinants is negative.  A negative
        product at ``h = 0`` would mean either a wrong sign convention here or a wrong
        antiperiodic extension in the kernel; it is never tolerated silently.
    """
    for cfg in configurations:
        sign = 1.0
        for spin, delta in kernels.items():
            if spin in cfg:
                s, e = cfg[spin]
                _, sd = det_with_sign(hybridization_matrix(delta, s, e))
                sign *= sd
        if sign < 0.0:
            raise AssertionError(f"negative weight sign {sign} for configuration {cfg!r}")
