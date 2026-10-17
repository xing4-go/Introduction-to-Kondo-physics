"""Model parameters and derived scan coordinates.

Single-orbital Anderson impurity model, density--density interaction, zero field,
equilibrium, ``mu = 0``:

    H = sum_{k,sigma} eps_k n_{k sigma}
      + eps_d sum_sigma n_{d sigma}
      + U n_{d up} n_{d dn}
      + sum_{k,sigma} (V_k c^dag_{k sigma} d_sigma + h.c.)

P1 uses only the atomic limit (``Gamma = 0``), i.e. the decoupled impurity.  The bath
parameters ``gamma`` and ``D`` are carried here anyway so that the parameter record does not
change shape between stages.

Conventions fixed by ``docs/P0_physics_spec.md`` and not negotiable downstream:

* ``Gamma = 1`` is the default energy unit; ``mu = 0``; flat band; zero field.
* ``Delta`` is reserved for the hybridization kernel and nothing else.
* ``x = -eps_d/U`` and ``y = U/Gamma`` are the scan coordinates.  ``x`` is undefined at
  ``U = 0``; converting ``x -> eps_d = -x U`` is forbidden at ``U = 0``.
"""

from __future__ import annotations

from dataclasses import dataclass, replace

__all__ = ["Parameters"]


@dataclass(frozen=True)
class Parameters:
    """Immutable parameter record for one parameter point.

    Attributes
    ----------
    eps_d : float
        Impurity level energy, in units of ``gamma``.
    U : float
        Density--density interaction ``U n_up n_dn``, same units.  ``U >= 0``.
    beta : float
        Inverse temperature ``1/T``, same units.
    gamma : float
        Hybridization strength ``Gamma``; the default energy unit (``gamma = 1``).
    D : float
        Conduction-band half-width.
    mu : float
        Chemical potential.  Fixed to ``0`` by the specification.
    h : float
        Zeeman field coupling to ``S_z = (n_up - n_dn)/2``, i.e. the impurity energies are
        ``eps_d -/+ h/2`` for up/dn.  Zero for every production point; nonzero only for the
        finite-difference check of the static spin susceptibility.
    """

    eps_d: float
    U: float
    beta: float
    gamma: float = 1.0
    D: float = 10.0
    mu: float = 0.0
    h: float = 0.0

    def __post_init__(self) -> None:
        if not self.beta > 0.0:
            raise ValueError(f"beta must be > 0, got {self.beta!r}")
        if self.U < 0.0:
            raise ValueError(f"U must be >= 0 (attractive case is out of scope), got {self.U!r}")
        if self.gamma < 0.0:
            raise ValueError(f"gamma must be >= 0, got {self.gamma!r}")
        if self.D <= 0.0:
            raise ValueError(f"D must be > 0, got {self.D!r}")
        if self.mu != 0.0:
            raise ValueError(f"mu is fixed to 0 by the specification, got {self.mu!r}")

    # ------------------------------------------------------------------ derived

    @property
    def x(self) -> float:
        """Particle--hole coordinate ``x = -eps_d/U``.  Undefined at ``U = 0``."""
        if self.U == 0.0:
            raise ZeroDivisionError(
                "x = -eps_d/U is undefined at U = 0; the U=0 slice is a separate calculation"
            )
        return -self.eps_d / self.U

    @property
    def y(self) -> float:
        """Interaction coordinate ``y = U/Gamma``.  Undefined at ``Gamma = 0``."""
        if self.gamma == 0.0:
            raise ZeroDivisionError("y = U/Gamma is undefined at Gamma = 0 (the atomic limit)")
        return self.U / self.gamma

    @property
    def is_atomic_limit(self) -> bool:
        """True when the impurity is decoupled, ``Gamma = 0``."""
        return self.gamma == 0.0

    def with_(self, **changes: float) -> "Parameters":
        """Return a copy with ``changes`` applied, revalidated."""
        return replace(self, **changes)

    @classmethod
    def from_scan_coordinates(
        cls,
        x: float,
        y: float,
        beta: float,
        gamma: float = 1.0,
        D: float = 10.0,
        h: float = 0.0,
    ) -> "Parameters":
        """Build a point from ``(x, y)``.

        ``eps_d = -x U`` and ``U = y Gamma``.  Refuses ``y = 0``: that is the ``U = 0``
        slice, where ``x`` carries no information and ``eps_d`` must be specified directly.
        """
        if y == 0.0:
            raise ValueError(
                "y = 0 means U = 0, where x = -eps_d/U is meaningless; "
                "specify eps_d directly for the U=0 slice"
            )
        if gamma == 0.0:
            raise ValueError("y = U/Gamma is undefined at Gamma = 0; specify U directly")
        U = y * gamma
        return cls(eps_d=-x * U, U=U, beta=beta, gamma=gamma, D=D, h=h)
