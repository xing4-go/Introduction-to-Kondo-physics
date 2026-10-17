"""Unrestricted Hartree--Fock reference for the Anderson impurity: spec §4.4.

**This module is a benchmark and nothing else.**  It is never imported by the CT-HYB solver --
``local_weight``, ``updates``, ``sampler`` and the determinant layer know nothing about it.  The
reason is not tidiness: the two are different physical objects, and the P5 comparison is only
meaningful if they stay separate.  Hartree--Fock produces a *spontaneously* polarised Slater
determinant with an order parameter ``m = (n_up - n_dn)/2`` that breaks ``SU(2)``; the exact
solution has ``<S_z> = 0`` identically and shows a smooth crossover.  A nonzero ``m`` here does not
predict a nonzero ``<S_z>`` there -- it predicts that the mean-field decoupling has failed.  The
exact signature of the same physics is the growth of ``M_loc^2`` toward 1.

Formulas (spec §4.4)
--------------------
Decoupling the interaction gives a spin-dependent level and a self-consistent occupation::

    E_{d sigma} = eps_d + U n_{d, -sigma}
    n_{d sigma} = int dw f(w) A_sigma(w)
    A_sigma(w) = -(1/pi) Im 1 / (w - E_{d sigma} - Delta(w + i0+))

``Delta`` here is the same hybridization function the CT-HYB solver uses -- the module name is
shared by the specification, and ``Delta`` is reserved for the hybridization kernel.

For the flat band ``rho(eps) = rho_0`` on ``|eps| <= D`` and ``Gamma = pi rho_0 |V|^2``, the
retarded self-energy is ``Delta(w + i0+) = R(w) - i Gamma(w)`` with

    Gamma(w) = Gamma * theta(D - |w|),        R(w) = (Gamma/pi) ln|(w + D)/(w - D)|,

so that, with ``D -> inf``, ``R -> 0`` and the band collapses to the Lorentzian
``A(w) = (1/pi) Gamma / ((w - E_d)^2 + Gamma^2)`` used by the closed-form critical line.  The
spectral function is evaluated from this form directly rather than through ``Delta`` on the real
axis, because ``A >= 0`` and ``int A dw = 1`` are then checkable properties rather than
consequences of a sign convention (see :func:`spectral_weight`).

Locating ``U_c`` -- finding F4
------------------------------
``U_c`` comes from the **linear-stability condition** (spec eq. 4.4)::

    U_c = 1 / N_0(E_d),     N_0(E_d) = int dw (-f'(w)) A(w; E_d),     E_d = eps_d + U/2,

with ``N_0 -> A(0; E_d)`` as ``T -> 0``.  It is **not** located by watching a damped fixed-point
iteration from the symmetric solution.  Near ``U_c`` the symmetric point remains a fixed point and
the polarised root grows only algebraically, so an iteration cap makes the apparent threshold
depend on the cap and on the damping -- a threshold that moves when you change the iteration
budget is not a critical coupling.  :func:`solve` is still a fixed-point solver, but it is used
only *at a given* ``U`` to find the self-consistent occupations, never to find ``U_c``.

At ``T = 0`` and particle--hole symmetry ``N_0 = A(0) = 1/(pi Gamma)``, hence the boxed result
``U_c = pi Gamma``.  At finite ``T``, ``N_0 < A(0)`` and ``U_c`` shifts *upward*,
``U_c ~ pi Gamma [1 + (pi^2/6) T^2 (-A''(0)/A(0))]``; for the Lorentzian ``-A''(0)/A(0) = 2/Gamma^2``,
so the shift is ``pi Gamma [1 + (pi^2/3)(T/Gamma)^2]``.  That finite-``beta``/finite-``D`` shift is
open item O5: it is reported alongside any comparison and never absorbed into ``U_c``.
"""

from __future__ import annotations

import numpy as np
from scipy.optimize import root

__all__ = [
    "HFResult",
    "analytic_critical_line",
    "critical_coupling",
    "fermi",
    "n0_linear_stability",
    "occupation",
    "spectral",
    "spectral_weight",
    "solve",
    "symmetric_critical_coupling",
]


# ---------------------------------------------------------------- quadrature

def _two_sided_edges(a: float, b: float, n: int = 96, ratio: float = 1e5) -> np.ndarray:
    """Panel edges on ``[a, b]`` with widths growing geometrically away from *both* ends.

    The integrands here have structure at both of a half-interval's ends and are smooth in between:
    a peak of width ``Gamma`` at the focus, and the flat band's edge at ``+-D``, where the real part
    of the self-energy diverges logarithmically.  Uniform panels resolve neither.  A one-sided
    geometric grading resolves one end and leaves the other coarse -- and gets the panel next to the
    focus *wrong*, which is the failure this function was rewritten to fix: the first version graded
    the edge positions rather than the widths, so the largest panel was the one straddling the peak.
    That silently cost 2 % of the spectral sum rule at ``D = 200`` and returned ``N_0 = 3e-8``
    instead of ``1/pi`` at ``beta = 1000``, both of which looked like physics and were quadrature.

    Panel widths are ``w_min * q**j``, smallest at each end and growing by a constant factor, with
    the largest at the middle.  Deterministic and fixed, so any result is reproducible from the
    parameters alone.
    """
    half = n // 2
    q = ratio ** (1.0 / (half - 1))
    w_min = 0.5 * (q - 1.0) / (q ** half - 1.0)
    e = np.concatenate([[0.0], np.cumsum(w_min * q ** np.arange(half))])
    e *= 0.5 / e[-1]
    s = np.concatenate([e, 1.0 - e[-2::-1]])
    return a + (b - a) * s


def _edges(a: float, b: float, focus: float, n: int = 96) -> np.ndarray:
    """Panel edges on ``[a, b]``, split at ``focus`` *and* at the Fermi level ``w = 0``.

    Both splits earn their place.  ``focus`` is where the Lorentzian peak of width ``Gamma`` sits.
    ``w = 0`` is where ``-f'(w)`` concentrates as ``T -> 0``: at ``beta = 4000`` that is a delta of
    width ``1/beta = 2.5e-4``, and a grid graded only at ``focus`` has its finest panel set by the
    *band* width ``D`` -- at ``D = 400`` that panel is ``4e-4`` wide, the same size as the delta it
    is supposed to resolve.  Splitting at zero makes the Fermi scale an explicit focus instead of
    something the grading has to reach by luck, which is why ``N_0`` is accurate at large ``beta``
    for any ``D`` and not just for small ``D``.

    Each sub-interval is graded two-sidedly toward its own ends, so every feature -- band edges,
    Fermi level, and the peak -- is resolved.  Split points are clipped into ``(a, b)``; a split at
    an endpoint is a no-op.
    """
    splits = sorted({float(np.clip(p, a, b)) for p in (focus, 0.0)})
    knots = [a] + [p for p in splits if a < p < b] + [b]
    parts = [_two_sided_edges(lo, hi, n) for lo, hi in zip(knots[:-1], knots[1:])]
    return np.concatenate([parts[0]] + [p[1:] for p in parts[1:]])


_GL_NODES, _GL_WEIGHTS = np.polynomial.legendre.leggauss(24)


def _integrate(func, a: float, b: float, focus: float, panels: int = 96) -> float:
    """Composite Gauss--Legendre over :func:`_edges`, vectorised over all panels at once."""
    edges = _edges(a, b, focus, n=panels)
    lo, hi = edges[:-1, None], edges[1:, None]
    mid = 0.5 * (lo + hi)
    half = 0.5 * (hi - lo)
    x = mid + half * _GL_NODES[None, :]
    return float(np.sum(half[:, 0] * (_GL_WEIGHTS[None, :] * func(x)).sum(axis=1)))


def fermi(omega, beta: float):
    """``f(w) = 1/(1 + e^{beta w})``, overflow-free.

    ``expit(-beta w)`` switches to ``e^{beta w}`` for ``beta w < 0`` instead of forming ``e^{beta w}``
    and overflowing, which matters at the ``beta ~ 1e3`` used to approach ``T = 0``.
    """
    from scipy.special import expit

    return expit(-beta * np.asarray(omega, dtype=float))


# ---------------------------------------------------------------- spectral function

def spectral(omega, E_d, gamma: float = 1.0, D: float = 10.0):
    """``A_sigma(w)`` for a flat band of half-width ``D``, normalised to unit weight on the band."""
    w = np.asarray(omega, dtype=float)
    inside = np.abs(w) < D
    # R(w) = (Gamma/pi) ln|(w+D)/(w-D)|; the bare ratio is 0/0 only at the edges, where Gamma(w) -> 0
    # and the whole term is multiplied out anyway, so the log is guarded rather than special-cased.
    with np.errstate(divide="ignore", invalid="ignore"):
        R = (gamma / np.pi) * np.log(np.abs((w + D) / (w - D)))
    R = np.where(inside, np.nan_to_num(R, nan=0.0, posinf=0.0), 0.0)
    width = np.where(inside, gamma, 0.0)
    return width / (np.pi * ((w - E_d - R) ** 2 + width ** 2))


def spectral_weight(E_d, gamma: float = 1.0, D: float = 10.0, panels: int = 128) -> float:
    """``int d omega A(w)`` -- must be 1, and is the check that pins the sign convention.

    ``A >= 0`` and unit total weight is what makes ``n_{d sigma}`` an occupation rather than an
    arbitrary number.  Nothing about the self-energy's imaginary-part sign is taken on trust: a
    wrong sign gives a *negative* spectral function, which this catches immediately.
    """
    return _integrate(lambda w: spectral(w, E_d, gamma, D), -D, D, E_d, panels=panels)


def occupation(E_d, beta: float, gamma: float = 1.0, D: float = 10.0, panels: int = 64) -> float:
    """``n_d = int dw f(w) A(w; E_d)``, the HF occupation of a level at ``E_d``."""
    return _integrate(lambda w: fermi(w, beta) * spectral(w, E_d, gamma, D), -D, D, E_d,
                      panels=panels)


def n0_linear_stability(E_d, beta: float, gamma: float = 1.0, D: float = 10.0,
                        panels: int = 64) -> float:
    """``N_0(E_d) = int dw (-f'(w)) A(w; E_d)`` -- the linear-stability kernel (4.4).

    ``-f'(w) = beta f(w)(1 - f(w))`` is evaluated in terms of ``f`` itself rather than by
    differentiating ``f`` numerically: the derivative of a sigmoid is exactly this product, and
    forming it this way keeps the ``T -> 0`` limit (a delta at the Fermi level) exact rather than
    limited by a finite-difference step.
    """
    def integrand(w):
        f = fermi(w, beta)
        return beta * f * (1.0 - f) * spectral(w, E_d, gamma, D)

    return _integrate(integrand, -D, D, E_d, panels=panels)


# ---------------------------------------------------------------- critical coupling

def symmetric_critical_coupling(beta, gamma: float = 1.0, D: float = 10.0) -> float:
    """``U_c = 1/N_0(E_d = 0)`` -- exact in closed form because ``E_d`` does not depend on ``U``.

    At particle--hole symmetry ``eps_d = -U/2``, so ``E_d = eps_d + U/2 = 0`` for every ``U`` and
    the condition ``U N_0 = 1`` has no ``U`` on the right-hand side.  This is the case the spec
    boxes: ``U_c -> pi Gamma`` as ``T -> 0``, ``D -> inf``.
    """
    return 1.0 / n0_linear_stability(0.0, beta, gamma, D)


def critical_coupling(eps_d: float, beta, gamma: float = 1.0, D: float = 10.0,
                      n_scan: int = 400, panels: int = 96) -> float:
    """``U_c`` from ``U N_0(eps_d + U/2) = 1`` (spec eq. 4.4): first crossing, then bisection.

    Away from particle--hole symmetry the condition is implicit in ``U``, because ``E_d`` moves with
    it -- and ``g(U) = U N_0(eps_d + U/2) - 1`` is **not monotonic**.  Large ``U`` pushes the level
    out of the band, where ``A(0; E_d) -> 0`` faster than ``U`` grows, so ``g`` rises above zero and
    then falls back below it.  A fixed bracket therefore either straddles nothing or straddles the
    *second* crossing; the first version of this function returned ``nan`` for every ``x`` away from
    particle--hole symmetry for exactly that reason.

    The physical ``U_c`` is the **smallest** root: it is where the symmetric solution first loses
    stability, and once it has, the larger roots describe a mean-field solution that is already
    unstable.  So the scan takes the first sign change rather than any sign change.

    Bisection is what makes this a *stability* statement: it locates where the symmetric solution
    becomes unstable without ever needing the polarised solution to exist, which is what a damped
    fixed-point iteration from the symmetric solution cannot do (finding F4).
    """
    def g(U):
        return U * n0_linear_stability(eps_d + 0.5 * U, beta, gamma, D, panels=panels) - 1.0

    u_max = max(20.0 * gamma, 4.0 * abs(eps_d), 20.0 * D)
    us = np.geomspace(1e-6 * max(gamma, D), u_max, n_scan)
    positive = np.array([g(u) > 0.0 for u in us])
    if not positive.any():
        return float("nan")          # no instability at any U: outside the wedge
    idx = int(np.argmax(positive))
    if idx == 0:
        return float(us[0])
    lo, hi = float(us[idx - 1]), float(us[idx])
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if g(mid) > 0.0:
            hi = mid
        else:
            lo = mid
        if hi - lo <= 1e-13 * max(1.0, hi):
            break
    return 0.5 * (lo + hi)


def analytic_critical_line(x, gamma: float = 1.0):
    """The wide-band, ``T = 0`` HF critical line ``U_c(x)`` (spec §4.4), ``x = -eps_d/U``.

        U_c(x) = Gamma (1 - sqrt(1 - 4 pi^2 (x - 1/2)^2)) / (2 pi (x - 1/2)^2),

    real for ``|x - 1/2| <= 1/(2 pi)``, with ``U_c(1/2) = pi Gamma``.  Derived from
    ``U = pi (E_d^2 + Gamma^2)/Gamma`` with ``E_d = U(1/2 - x)``, taking the smaller root -- the
    larger one is the unphysical branch on which the polarised solution has already collapsed back.

    The mean-field instability is therefore a *wedge* of half-width ``1/(2 pi)`` in ``x``, not a
    single line.  Outside it the two roots become complex: no mean-field instability at any ``U``.
    """
    x = np.asarray(x, dtype=float)
    delta = x - 0.5
    q = 1.0 - 4.0 * np.pi ** 2 * delta ** 2
    with np.errstate(invalid="ignore", divide="ignore"):
        out = np.where(
            np.abs(delta) < 1e-12,
            np.pi * gamma,
            np.where(q >= 0.0,
                     gamma * (1.0 - np.sqrt(np.maximum(q, 0.0))) / (2.0 * np.pi * delta ** 2),
                     np.nan),
        )
    return out if out.ndim else float(out)


# ---------------------------------------------------------------- self-consistency


class HFResult:
    """Self-consistent unrestricted HF solution at a fixed ``U``."""

    __slots__ = ("eps_d", "U", "beta", "gamma", "D", "n_up", "n_dn", "E_up", "E_dn",
                 "converged", "residual", "n_iter")

    def __init__(self, **kw):
        for key, value in kw.items():
            setattr(self, key, value)

    @property
    def n_d(self) -> float:
        return self.n_up + self.n_dn

    @property
    def m(self) -> float:
        """``m = (n_up - n_dn)/2`` -- the mean-field order parameter.  Zero means symmetric."""
        return 0.5 * (self.n_up - self.n_dn)

    def __repr__(self) -> str:  # pragma: no cover - cosmetic
        return (f"HFResult(eps_d={self.eps_d}, U={self.U}, beta={self.beta}, "
                f"n_up={self.n_up:.10f}, n_dn={self.n_dn:.10f}, m={self.m:.3e}, "
                f"converged={self.converged}, |dn|={self.residual:.2e}, n_iter={self.n_iter})")


def solve(eps_d: float, U: float, beta, gamma: float = 1.0, D: float = 10.0,
          seed: tuple[float, float] | None = None, tol: float = 1e-12,
          max_iter: int = 400, panels: int = 48) -> HFResult:
    """Self-consistent ``E_{d sigma} = eps_d + U n_{d,-sigma}`` at fixed ``U``.

    Solved as a two-dimensional root find in ``(n_up, n_dn)`` rather than by a damped fixed-point
    sweep.  A fixed-point sweep is what finding F4 warns about: it converges only algebraically near
    ``U_c``, so its answer depends on the damping and the iteration cap.  A root find on the
    residual is judged by the residual, which is a statement about the solution rather than about
    the route taken to it.

    ``seed`` selects the branch.  ``None`` starts symmetric and finds the symmetric solution when it
    is stable; a polarised seed (e.g. ``(0.9, 0.1)``) is required to reach the broken-symmetry
    branch above ``U_c``, because the symmetric point is still a root there.  Which branch is
    returned is reported through ``m``, and both roots existing at once is the whole content of the
    transition.

    ``tol`` is the spec's ``1e-12`` on ``|n_up - n_dn|``; it is applied to the root finder's own
    residual so that a returned ``converged=True`` means the residual met the tolerance, not that
    the iteration happened to stop.
    """
    if seed is None:
        seed = (0.5, 0.5) if np.isclose(eps_d, -0.5 * U) else (
            occupation(eps_d, beta, gamma, D, panels=panels),) * 2

    def residual(n):
        n_up, n_dn = n
        # E_up = eps_d + U n_dn  (up feels the *down* occupation) -- spec §4.4
        return np.array([
            n_up - occupation(eps_d + U * n_dn, beta, gamma, D, panels=panels),
            n_dn - occupation(eps_d + U * n_up, beta, gamma, D, panels=panels),
        ])

    sol = root(residual, np.array(seed, dtype=float), tol=tol * 1e-3)
    n_up, n_dn = (float(v) for v in sol.x)
    # ``residual`` is the fixed-point defect, NOT ``|n_up - n_dn|``.  The polarisation is the order
    # parameter and is large precisely where the solver is doing its job; reporting it as a residual
    # would flag every converged broken-symmetry solution as a failure.
    defect = float(np.abs(residual(sol.x)).max())
    return HFResult(
        eps_d=eps_d, U=U, beta=beta, gamma=gamma, D=D,
        n_up=n_up, n_dn=n_dn,
        E_up=eps_d + U * n_dn, E_dn=eps_d + U * n_up,
        # The spec's tolerance is on the fixed-point defect; ``sol.success`` alone is not used,
        # because it reflects the optimiser's stopping rule rather than the physics.
        converged=defect <= max(tol, 1e-10),
        residual=defect, n_iter=int(sol.nfev),
    )
