"""The configuration weight ``w(C) = w_loc(C) det M_up det M_dn`` -- spec §3.3, §3.4, §3.5.

Two pieces, kept separate because they fail differently:

``w_loc`` (:func:`log_local_weight`)
    the ``T_tau``-ordered atomic trace, an exponential of the occupation times.  Exact, no
    quadrature, no conditioning issue -- ``exp(-eps_d (l_up + l_dn) - U l_up_dn)`` (3.3), with the
    Zeeman term ``-h (n_up - n_dn)/2`` added when ``h != 0``.

``det M_sigma`` (:class:`WeightModel`)
    the hybridization determinant in convention C2, computed by **direct recomputation** through
    :mod:`determinant`.  No Sherman--Morrison or delayed update exists anywhere in P3, as
    required: the direct value is the reference every later optimisation must reproduce.

Sign convention (§3.5)
----------------------
``w(C)`` is predicted to be **non-negative** for every configuration of this model (zero field,
density--density interaction, real parameters), so ``<sign> = +1``.  :class:`WeightModel`
therefore *asserts* the prediction instead of assuming it, and the sampler records
``<sign>`` in every result.  A negative weight here means a wrong determinant convention or a
wrong antiperiodic extension -- never physics (spec §3.5, AGENTS.md hard rule).

There is **no** ``1/k_sigma!`` anywhere in the target density (F8-B, correcting the earlier
reading of spec (5.1)).  The ``1/k!`` printed with the labelled measure is cancelled exactly by
the ``k!`` of vertex-type assignments for one unlabelled configuration (the Dyson coefficient
``(1/(2k)!)C(2k,k) = 1/(k!k!)`` times ``#cube-ordering-cells = k!k!`` per configuration, F7
§1--§2), equivalently by the ``h^{2k}`` lattice cell volume that one configuration owns (F8-A /
F8-D).  The surviving ``1/(k+1)`` in the M1 acceptance is **not** a measure factor: it is the
uniform probability of picking one of the ``k+1`` removable segments in the removal proposal,
and it appears exactly once, in ``log_q_reverse``, never in ``rho``.

So ``rho(C) = w(C)`` identically, and :meth:`log_rho` is an alias for :meth:`log_weight`; it is
retained so that the detailed-balance tests can keep referring to the target density by name.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from determinant import det_with_sign, hybridization_matrix
from model import Parameters
from segments import Configuration, SpinConfig, SPINS

__all__ = ["log_local_weight", "WeightModel"]


def log_local_weight(
    l_up: float,
    l_dn: float,
    l_up_dn: float,
    eps_d: float,
    U: float,
    h: float = 0.0,
) -> float:
    """``ln w_loc`` for occupation times ``l_up``, ``l_dn`` and double-occupation time ``l_up_dn``.

    Implements (3.3), ``w_loc = exp(-eps_d (l_up + l_dn) - U l_up_dn)``, extended by the Zeeman
    term of the ``h != 0`` slice: the impurity levels are ``eps_d -+ h/2`` for up/dn, so the
    exponent gains ``+(h/2)(l_up - l_dn)``.  At ``h = 0`` this is exactly (3.3).

    For the four constant occupations it returns ``0``, ``-beta eps_d``, ``-beta eps_d`` and
    ``-beta (2 eps_d + U)``, whose exponentials are the four terms of ``Z_at`` (spec §3.3) -- the
    check that ``l_sigma`` returns ``beta`` for ``n_sigma == 1``.
    """
    exponent = -eps_d * (l_up + l_dn) - U * l_up_dn
    if h != 0.0:
        exponent += 0.5 * h * (l_up - l_dn)
    return float(exponent)


@dataclass(frozen=True)
class WeightModel:
    """The unnormalised weight ``w(C)`` for one parameter point.

    Parameters
    ----------
    params : Parameters
        Physical parameters.  ``beta`` must match the configurations' circle.
    delta_up, delta_dn : callable
        Hybridization kernels for the two spins, each accepting an array of real arguments and
        wrapping antiperiodically (``Hybridization.tau``).  At ``h = 0`` the two are the same
        object; the Zeeman slice may pass different ones, since ``Delta`` stays spin-diagonal.
    check_sign : bool
        Assert ``det M_up det M_dn >= 0`` on every evaluation (spec §3.5).  On by default: the
        prediction is part of what P3 is validating, and a silently negative weight would
        corrupt every estimator downstream.
    """

    params: Parameters
    delta_up: object
    delta_dn: object
    check_sign: bool = True

    # ------------------------------------------------------------------ pieces

    def local_parts(self, config: Configuration) -> tuple:
        """``(l_up, l_dn, l_up_dn)`` for ``config``."""
        l_up, l_dn = config.lengths()
        return l_up, l_dn, config.double_occupation_length()

    def log_w_loc(self, config: Configuration) -> float:
        """``ln w_loc(C)`` (3.3)."""
        l_up, l_dn, l_up_dn = self.local_parts(config)
        p = self.params
        return log_local_weight(l_up, l_dn, l_up_dn, p.eps_d, p.U, p.h)

    def determinant(self, spin: str, sector: SpinConfig) -> tuple:
        """``(log|det M_sigma|, sign det M_sigma)`` by direct recomputation (C2).

        The ``k = 0`` case is the empty ``0 x 0`` determinant, ``(0.0, 1.0)`` -- which is what
        makes both ``n_sigma == 0`` and ``n_sigma == 1`` contribute ``1`` and the four constant
        occupations sum to ``Z_at``.
        """
        delta = self.delta_up if spin == "up" else self.delta_dn
        if sector.k == 0:
            return 0.0, 1.0
        m = hybridization_matrix(delta, sector.starts, sector.unwrapped_ends())
        return det_with_sign(m)

    # ------------------------------------------------------------------ total

    def log_weight(self, config: Configuration) -> tuple:
        """``(ln|w(C)|, sign w(C))`` with ``w = w_loc det M_up det M_dn``.

        The logarithm is returned rather than the weight so that large ``k`` cannot overflow;
        acceptances are formed from differences of these values.
        """
        log_abs = self.log_w_loc(config)
        sign = 1.0
        for spin in SPINS:
            log_det, s = self.determinant(spin, config.spin(spin))
            log_abs += log_det
            sign *= s
        if self.check_sign and sign < 0.0:
            raise AssertionError(
                f"negative weight sign {sign} for {config!r}: at h = 0 the spec §3.5 prediction "
                f"is w(C) >= 0 for every configuration, so this is a convention or kernel error, "
                f"not physics"
            )
        return float(log_abs), float(sign)

    def log_rho(self, config: Configuration) -> tuple:
        """``(ln|rho(C)|, sign rho(C))`` for the canonical target density ``rho(C) = w(C)``.

        **F8-B.**  This previously subtracted ``lgamma(k_sigma + 1)``, implementing the labelled
        reading ``rho = w/(k_up! k_dn!)``.  That factor is spurious: it double-counts a ``1/k!``
        that the labelled measure has *already* cancelled against the vertex-assignment /
        cell-volume counting (see the module docstring, and docs/F8B_stage_report.md §2).  At
        ``k <= 1`` the two readings coincide, which is why the defect survived every earlier
        audit; they first differ by ``2! = 2`` in the ``(k_up, k_dn) = (2, 0)`` sector.

        The independent discriminator ``docs/F8B_measure_discriminator.py`` settles it: on a
        lattice of ``n_tau`` sites the configuration sum satisfies
        ``h^{2(k_up+k_dn)} sum_C w(C) = c_{k_up,k_dn}`` with ``c_{k_up,k_dn}`` the exact
        ``lam_up^{2k_up} lam_dn^{2k_dn}`` coefficient of ``Z(lam)/Z_0`` from the F8-E oracle.
        The ``k=1`` calibration extrapolates to ``0.999998`` and the ``k=2`` ratio to
        ``0.997107`` -- the latter is a factor of 350 closer to ``1`` (this reading) than to
        ``2`` (the labelled one).

        Kept as a named alias rather than deleted so that the detailed-balance identity in
        Tests D1/D2 refers to the target density explicitly.  **No ``2k ln h`` term belongs
        here either**: ``h^{2k}`` is the lattice cell volume (the Jacobian of ``prod ds dl``),
        not a weight, and it cancels against the ``h^2`` of the insertion proposal density.
        """
        return self.log_weight(config)

    # ------------------------------------------------------------------ convenience

    def weight(self, config: Configuration) -> float:
        """``w(C)`` itself.  Only for small ``k`` in diagnostics; the sampler uses logs."""
        log_abs, sign = self.log_weight(config)
        return float(sign * np.exp(log_abs))

    def atomic_limit_terms(self) -> np.ndarray:
        """The four constant-occupation weights ``w_loc`` at ``l in {0, beta}``, i.e. ``Z_at``.

        Order: ``(n_up, n_dn) = (0,0), (1,0), (0,1), (1,1)``.  Used by the sampler tests as the
        ``Gamma -> 0`` anchor, and by P4 as the better-conditioned ``M_loc^2`` route.
        """
        p = self.params
        out = []
        for n_up, n_dn in ((0, 0), (1, 0), (0, 1), (1, 1)):
            out.append(
                np.exp(
                    log_local_weight(
                        n_up * p.beta, n_dn * p.beta, n_up * n_dn * p.beta, p.eps_d, p.U, p.h
                    )
                )
            )
        return np.asarray(out)
