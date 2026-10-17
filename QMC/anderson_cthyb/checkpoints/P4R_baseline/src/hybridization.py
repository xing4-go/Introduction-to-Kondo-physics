"""Hybridization kernel ``Delta(tau)`` and ``Delta(i omega_n)`` for the flat conduction band.

Specification: ``docs/P0_physics_spec.md`` §2.  Everything here is one object, ``Hybridization``,
holding ``(beta, gamma, D)``.

Production path
    :meth:`Hybridization.tau` -- ``Delta(tau)``, the split overflow-free form (2.4)
    :meth:`Hybridization.matsubara` -- ``Delta(i omega_n)``, closed form (2.1)

Independent evaluations used to validate it
    :meth:`Hybridization.tau_softplus`   ``(2.3)`` in the ``eps`` variable, ``z = eps*y`` split
    :meth:`Hybridization.tau_discrete`   ``sum_k |V_k|^2 G_k(tau)`` from an explicit bath
    :meth:`Hybridization.tau_infinite_band`         ``D -> inf``, digamma closed form
    :meth:`Hybridization.tau_infinite_band_series`  ``D -> inf``, Euler-accelerated series
    :meth:`Hybridization.tau_uniform`    (2.4) on a *uniform* grid -- the F1 failure mode

Conventions, fixed by the specification and not negotiable:

* ``Delta`` denotes the hybridization kernel and nothing else.  (The P1 method
  ``small_bath_ed.Hamiltonian.delta_tau`` predates that rule; it is retained unchanged so that
  the validated P1 reference is not disturbed, and the deviation is recorded in the P2 report.)
* ``mu = 0``; flat band ``rho(eps) = rho_0`` on ``|eps| <= D``; ``Gamma = pi rho_0 |V|^2``.
* ``Delta(tau)`` is **negative** on ``0 < tau < beta``, antiperiodic, ``Delta(tau + beta) =
  -Delta(tau)``, and symmetric, ``Delta(tau) = Delta(beta - tau)``.
* Fourier pair (2.2): ``Delta(i w_n) = int_0^beta dtau e^{i w_n tau} Delta(tau)``.

Forms
-----
(2.3) is ``Delta(tau) = -(Gamma/pi) int_{-D}^{D} d eps e^{-eps tau}/(1 + e^{-beta eps})``.
Substituting ``eps -> -u`` on the negative half collapses it *exactly* to the symmetric form

    (2.4)  ``Delta(tau) = -(Gamma/pi) int_0^D du [e^{-u tau} + e^{-u (beta - tau)}]/(1 + e^{-beta u})``,

which is the form the production path evaluates.  (2.4) is overflow-free, because the fermi
factor supplies ``e^{-beta u}`` to whatever grows.  Note that (2.3) and (2.4) are therefore
*algebraically identical*, so "two independent forms" can only mean two independent
**quadratures**; that is what :meth:`tau_softplus` provides, and the distinction is recorded in
the P2 report.

Node grading (finding F1)
-------------------------
The integrand of (2.4) has two scales: the fermi factor switches on at ``u ~ 1/beta``, and the
rest decays at ``u ~ 1/tau`` and ``u ~ 1/(beta - tau)``.  When ``D >> max(1/tau, 1/(beta-tau))``
*all* of the weight sits in the first ``O(1/tau)`` of the interval ``[0, D]``.  A uniform
Gauss--Legendre grid on ``[0, D]`` then samples the wrong decades and returns a value that is
wrong by ``O(1)``; the failure is silent, so it must be *detected* rather than assumed away.  The
production path changes variable, ``u = s/beta`` (see :meth:`Hybridization._I`), so that the
fermi crossover sits at ``s ~ 1`` and the decay at ``s ~ beta/tau`` -- one scale is always
``O(1)``, and the other is a *decay*, which a fixed bounded range resolves.  ``tau_uniform``
keeps the failing discretisation available so the regression test can demonstrate the failure.
"""

from __future__ import annotations

import numpy as np
from scipy.interpolate import CubicSpline
from scipy.special import digamma

__all__ = ["Hybridization", "TauCache"]

_PI = float(np.pi)
#: Uniform sub-grid used by :func:`_tau_cache_grid` to resolve the ``1/D`` layer at each end.
_N_LAYER = 32

#: Composite Gauss--Legendre rule for the ``s`` variable of :meth:`Hybridization._I`.
_S_PANELS = 24
_S_NODES = 32
#: The ``s``-integrand is bounded by ``exp(-s)``: truncating at 60 loses less than ``1e-26``.
_S_MAX = 60.0
#: Row chunk for vectorised evaluation, bounding peak memory.
_CHUNK = 4096


def _gl_on_edges(edges, nodes: int):
    """Composite Gauss--Legendre nodes and weights on the panel list ``edges``."""
    x, w = np.polynomial.legendre.leggauss(nodes)
    e = np.asarray(edges, dtype=float)
    half = 0.5 * (e[1:] - e[:-1])
    mid = 0.5 * (e[1:] + e[:-1])
    return (half[:, None] * x[None, :] + mid[:, None]).ravel(), (half[:, None] * w[None, :]).ravel()


def _composite_gl(a: float, b: float, panels: int, nodes: int):
    """Composite Gauss--Legendre nodes and weights on ``[a, b]``."""
    return _gl_on_edges(np.linspace(a, b, max(panels, 1) + 1), nodes)


def _scalar_in(x) -> bool:
    """True when the caller passed a scalar (python float or 0-d array)."""
    return np.ndim(x) == 0


def _flat_args(t):
    """``(flat, shape, is_scalar)`` for a public kernel entry point.

    The entry points accept **any** array shape, not just 1-d.  That is a requirement, not a
    convenience: :func:`determinant.hybridization_matrix` evaluates ``Delta`` on the whole
    ``k x k`` matrix of kink-time differences in one call, so a method that silently flattens
    (or, worse, mis-broadcasts) a 2-d argument would corrupt every determinant.
    """
    arr = np.asarray(t, dtype=float)
    return arr.ravel(), arr.shape, arr.ndim == 0


def _log1pexp(x):
    """``log(1 + exp(x))`` without overflow, for real ``x``."""
    x = np.asarray(x, dtype=float)
    return np.log1p(np.exp(-np.abs(x))) + np.maximum(x, 0.0)


class Hybridization:
    """Hybridization kernel of a flat band, ``|eps| <= D``, strength ``Gamma``.

    Parameters
    ----------
    beta : float
        Inverse temperature, positive.
    gamma : float
        Hybridization strength ``Gamma = pi rho_0 |V|^2``; the default energy unit.
    D : float
        Conduction-band half-width, positive.

    Examples
    --------
    >>> h = Hybridization(beta=10.0, gamma=1.0, D=2.0)
    >>> round(float(h.tau(0.0)), 12)          # Delta(0+) = -(Gamma/pi) D
    -0.636619772367
    >>> round(float(h.tau(10.0)), 12)         # antiperiodic: Delta(beta) = +(Gamma/pi) D
    0.636619772367
    """

    def __init__(self, beta: float, gamma: float = 1.0, D: float = 10.0):
        if not beta > 0.0:
            raise ValueError(f"beta must be > 0, got {beta!r}")
        if gamma < 0.0:
            raise ValueError(f"gamma must be >= 0, got {gamma!r}")
        if D <= 0.0:
            raise ValueError(f"D must be > 0, got {D!r}")
        self.beta = float(beta)
        self.gamma = float(gamma)
        self.D = float(D)
        self._s_max = min(self.beta * self.D, _S_MAX)
        self._s, self._sw = _composite_gl(0.0, self._s_max, _S_PANELS, _S_NODES)
        # 1/(1 + e^s) on the node set; every s-integration carries one of these.
        self._fermi_s = 1.0 / (1.0 + np.exp(self._s))

    def __repr__(self) -> str:  # pragma: no cover - cosmetic
        return f"Hybridization(beta={self.beta!r}, gamma={self.gamma!r}, D={self.D!r})"

    # ------------------------------------------------------------------ wrapping

    def _wrap(self, t):
        """The one place where the antiperiodic extension happens.

        Decomposes ``t = n beta + x`` with ``x`` in ``[0, beta)`` and returns ``((-1)**n, x)``, so
        ``Delta(t) = (-1)**n Delta_on(x)``.  ``Delta_on(0)`` is the right limit
        ``Delta(0+) = -(Gamma/pi) D``; the left limit reappears because ``x -> beta`` carries
        ``n -> n - 1``.
        """
        t = np.asarray(t, dtype=float)
        n = np.floor(t / self.beta)
        x = t - n * self.beta
        sign = np.where(np.mod(n, 2.0) == 0.0, 1.0, -1.0)
        return sign, x

    # ------------------------------------------------------------------ production: (2.4)

    def _I(self, y):
        """``I(y) = int_0^D du e^{-u y} / (1 + e^{-beta u})`` for ``y`` in ``[0, beta]``.

        Split exactly as ``I(y) = (1 - e^{-yD})/y - J(y)`` with

            ``J(y) = int_0^D du e^{-u y}/(1 + e^{beta u})
                   = (1/beta) int_0^{beta D} ds e^{-s y / beta}/(1 + e^s)``    (``u = s/beta``).

        The first piece is evaluated with ``expm1`` (no cancellation as ``y -> 0``); the second
        has an integrand bounded by ``e^{-s}``, so truncating at ``s = 60`` loses ``< 1e-26``,
        and the fermi crossover sits at ``s ~ 1`` regardless of ``tau``.  Both halves of (2.4)
        go through this one routine, which is what makes the truncation cancel between them:
        exactly, ``I(0) + I(beta) = (1/beta) int_0^{beta D} e^{-s} ds = (1 - e^{-beta D})/beta``
        in the untruncated limit.
        """
        y = np.asarray(y, dtype=float)
        yf = np.atleast_1d(y).astype(float, copy=True)
        main = np.empty_like(yf)
        nz = yf > 0.0
        main[nz] = -np.expm1(-yf[nz] * self.D) / yf[nz]
        main[~nz] = self.D
        wf = self._sw * self._fermi_s
        out = np.empty_like(yf)
        for lo in range(0, yf.size, _CHUNK):
            hi = min(lo + _CHUNK, yf.size)
            ex = np.exp(-np.outer(yf[lo:hi], self._s) / self.beta)
            out[lo:hi] = main[lo:hi] - (ex @ wf) / self.beta
        return out if np.ndim(y) else float(out[0])

    def _tau_on(self, x):
        """``Delta(x)`` for ``x`` in ``[0, beta]`` -- form (2.4), both halves."""
        x = np.asarray(x, dtype=float)
        val = -(self.gamma / _PI) * (self._I(x) + self._I(self.beta - x))
        return val if np.ndim(x) else float(val)

    def tau(self, t):
        """``Delta(t)`` for arbitrary real ``t``, wrapped antiperiodically.

        The production path.  Accepts a scalar or an array; at an integer multiple of ``beta``
        the **right** limit is returned, matching ``Delta(0+) = -(Gamma/pi) D``.
        """
        flat, shape, scalar = _flat_args(t)
        sign, x = self._wrap(flat)
        val = (sign * self._tau_on(x)).reshape(shape)
        return float(val) if scalar else val

    # ------------------------------------------------------------------ (2.1)

    def matsubara(self, omega_n):
        """``Delta(i omega_n)`` from the closed form (2.1).

            ``Delta(i w_n) = -i Gamma sgn(w_n) [ 1 - (2/pi) arctan(|w_n| / D) ]``

        Exact for the symmetric flat band: ``Re Delta(i w_n) = 0`` for every ``w_n`` (up to
        roundoff).  The argument is the *real* Matsubara frequency ``w_n``.
        """
        w = np.asarray(omega_n, dtype=float)
        val = -1j * self.gamma * np.sign(w) * (1.0 - (2.0 / _PI) * np.arctan(np.abs(w) / self.D))
        return val if np.ndim(w) else complex(val)

    def matsubara_generic(self, z):
        """``Delta(z) = (Gamma/pi) log((z + D)/(z - D))`` for complex ``z`` off the cut.

        Confirms that (2.1) is the right branch of the logarithm on the imaginary axis.
        """
        z = np.asarray(z, dtype=complex)
        return (self.gamma / _PI) * np.log((z + self.D) / (z - self.D))

    # ------------------------------------------------------------------ independent quadratures

    def tau_softplus(self, t):
        """``Delta(t)`` from (2.3) itself, in the ``eps`` variable.

        The naive integrand of (2.3) overflows (``e^{+D tau}``) and hides the fermi edge; this
        route keeps the ``eps`` variable but substitutes ``z = eps y`` per half, which bounds the
        exponential by ``e^{-z}``, and splits the ``z`` range at the fermi crossover ``z = y/beta``
        so that both pieces are smooth.  Different variable, different split and different panel
        structure from :meth:`tau`; its purpose is to disagree if the production path is wrong.
        """
        flat, shape, scalar = _flat_args(t)
        sign, x = self._wrap(flat)
        out = np.empty(x.size)
        for i, xi in enumerate(x):
            y1, y2 = float(xi), float(self.beta - xi)
            out[i] = -(self.gamma / _PI) * (self._A(y1) + self._A(y2))
        val = (sign * out).reshape(shape)
        return float(val) if scalar else val

    def _A(self, y):
        """``int_0^D d eps e^{-eps y}/(1 + e^{-beta eps})`` by the ``z = eps y`` split rule.

        ``A(y) = (1/y) int_0^{yD} dz e^{-z}/(1 + e^{-beta z/y})``.  The fermi factor turns on
        over ``z ~ y/beta``; splitting there once is *not* enough, because the turn-on only
        completes at ``z ~ 10 y/beta``, so the split is placed at ``10 y/beta`` and the region
        beyond is covered by geometrically graded panels, each of which then carries a smooth
        ``e^{-z}``-like integrand.
        """
        if y <= 0.0:
            # A(0) = (1/beta)[log(1+e^{beta D}) - log 2], written without overflow.
            return (self.beta * self.D + np.log1p(np.exp(-self.beta * self.D)) - np.log(2.0)) / self.beta
        upper = min(y * self.D, _S_MAX)
        z0 = min(10.0 * y / self.beta, upper)
        total = 0.0
        if z0 > 0.0:
            z, w = _composite_gl(0.0, z0, 1, 96)
            total += float(w @ (np.exp(-z) / (1.0 + np.exp(-self.beta * z / y))))
        edges = [z0]
        while edges[-1] < upper and len(edges) < 256:
            edges.append(min(edges[-1] * 2.0, upper))
        if len(edges) > 1:
            z, w = _gl_on_edges(edges, 24)
            total += float(w @ (np.exp(-z) / (1.0 + np.exp(-self.beta * z / y))))
        return total / y

    def _I_series(self, y):
        """``I(y)`` exactly, from the substitution ``t = e^{-beta u}`` -- no quadrature.

        ``I(y) = (1/beta) int_{t0}^{1} dt t^{a-1}/(1+t)`` with ``a = y/beta`` and
        ``t0 = e^{-beta D}``.  Separating the ``t = 0`` endpoint (which is what makes the result
        large for small ``y``) from the convergent remainder,

            ``I(y) = (1 - e^{-yD})/y - [ S(a+1) - W ] / beta``,
            ``S(c) = sum_m (-1)^m/(c+m)``,   ``W = sum_m (-1)^m t0^{c+m}/(c+m)``,  ``c = a+1``.

        ``W`` vanishes geometrically in ``t0``, so for ``beta D >> 1`` this is
        ``(1 - e^{-yD})/y - S(a+1)/beta`` to machine precision, and the ``1/a`` singularity has
        been removed analytically rather than cancelled numerically.  ``S`` is evaluated by the
        Euler transformation, which is a different algorithm from every Gauss--Legendre route
        here; this is the kernel's primary independent reference.
        """
        a = y / self.beta
        c = a + 1.0
        main = self.D if y <= 0.0 else -np.expm1(-y * self.D) / y
        t0 = np.exp(-self.beta * self.D)
        if t0 > 0.0:
            m = np.arange(96, dtype=float)
            w = np.sum(((-1.0) ** m) * t0 ** (c + m) / (c + m))
        else:
            w = 0.0
        return main - (self._S_euler(c) - w) / self.beta

    def tau_series(self, t):
        """``Delta(t)`` from the exact ``t = e^{-beta u}`` substitution -- no quadrature at all.

        ``I(y)`` is the Euler-accelerated alternating series :meth:`_I_series`; the only
        approximation is the finite number of terms, which is checked by the convergence test
        inside :meth:`_S_euler`.  Independent of every Gauss--Legendre route here.
        """
        flat, shape, scalar = _flat_args(t)
        sign, x = self._wrap(flat)
        out = np.array([-(self.gamma / _PI) * (self._I_series(float(y)) + self._I_series(self.beta - float(y)))
                        for y in x], dtype=float)
        val = (sign * out).reshape(shape)
        return float(val) if scalar else val

    def tau_uniform(self, t, n_nodes: int):
        """``Delta(t)`` from (2.4) on a **uniform** Gauss--Legendre grid of ``[0, D]``.

        The discretisation that finding F1 identified as unreliable.  Kept so that the
        regression test can *demonstrate* the failure at ``D * min(tau, beta - tau) >> (2 n/pi)^2``
        rather than merely assert that the graded path agrees with a reference.  Never production.
        """
        flat, shape, scalar = _flat_args(t)
        sign, x = self._wrap(flat)
        nodes, weights = np.polynomial.legendre.leggauss(n_nodes)
        u = 0.5 * self.D * (nodes + 1.0)
        w = 0.5 * self.D * weights
        out = np.empty(x.size)
        for i, xi in enumerate(x):
            f = (np.exp(-u * xi) + np.exp(-u * (self.beta - xi))) / (1.0 + np.exp(-self.beta * u))
            out[i] = -(self.gamma / _PI) * float(w @ f)
        val = (sign * out).reshape(shape)
        return float(val) if scalar else val

    # ------------------------------------------------------------------ discrete bath

    def tau_discrete(self, eps_k, V_k, t):
        """``Delta(t)`` built from an explicit bath: ``sum_k |V_k|^2 G_k(t)``.

        ``G_k(t) = -e^{-eps_k x}/(1 + e^{-beta eps_k})`` on ``t = n beta + x``, extended
        antiperiodically.  An independent construction -- no integral over the band is evaluated
        -- so it is the reference for the continuum kernel in Test B3, where convergence is
        checked by refining ``N_b``.

        Evaluated in the log domain, ``-exp(-eps_k x - logaddexp(0, -beta eps_k))``.  The naive
        product ``exp(-eps x) * 1/(1 + exp(beta eps))`` overflows: at ``beta eps = -20`` the
        occupation factor rounds to exactly ``1.0``, so it silently drops the ``e^{-20}`` that
        makes the result small.  Measured at ``beta = 10``, ``D = 2``: the naive form returns
        ``1.333`` where the correct value is ``0.291``.

        Note that ``small_bath_ed.Hamiltonian.delta_tau`` states this same formula; the two are
        *not* independent of each other, and Test B3 therefore compares this discrete sum against
        the continuum quadrature, not against that method.
        """
        eps_k = np.atleast_1d(np.asarray(eps_k, dtype=float))
        V_k = np.atleast_1d(np.asarray(V_k, dtype=float))
        flat, shape, scalar = _flat_args(t)
        sign, x = self._wrap(flat)
        log_occ = -np.logaddexp(0.0, -self.beta * eps_k)
        w = V_k**2
        out = np.empty(x.size)
        for lo in range(0, x.size, _CHUNK):
            hi = min(lo + _CHUNK, x.size)
            out[lo:hi] = -(np.exp(-np.outer(x[lo:hi], eps_k) + log_occ[None, :])) @ w
        val = (sign * out).reshape(shape)
        return float(val) if scalar else val

    # ------------------------------------------------------------------ D -> infinity

    def _tau_infinite_on(self, x):
        """The ``D -> infinity`` kernel on ``0 <= x <= beta`` (digamma closed form)."""
        xs = np.atleast_1d(np.asarray(x, dtype=float))
        z = xs / self.beta
        with np.errstate(divide="ignore", invalid="ignore"):
            val = -(self.gamma / (2.0 * _PI * self.beta)) * (
                digamma((1.0 + z) / 2.0)
                - digamma(z / 2.0)
                + digamma((2.0 - z) / 2.0)
                - digamma((1.0 - z) / 2.0)
            )
        edge = (xs == 0.0) | (xs == self.beta)
        if np.any(edge):
            val = np.array(val, dtype=float, copy=True)
            val[edge] = self.endpoint
        return val

    def tau_infinite_band(self, t):
        """``Delta(t)`` for ``D = infinity``: digamma closed form.

        ``int_0^inf du e^{-u y}/(1 + e^{-beta u}) = (1/2beta)[psi((1 + y/beta)/2) - psi(y/2beta)]``
        (the alternating series ``sum_k (-1)^k/(a+k)`` in closed form), hence

            ``Delta(t) = -(Gamma/(2 pi beta)) [ psi((1+t/beta)/2) - psi(t/(2beta))
                                             + psi((2-t/beta)/2) - psi((1-t/beta)/2) ]``.

        Exact only at ``D = infinity``; finite-``D`` corrections are ``O(e^{-D min(t, beta-t)})``.
        """
        flat, shape, scalar = _flat_args(t)
        sign, x = self._wrap(flat)
        val = (sign * self._tau_infinite_on(x)).reshape(shape)
        return float(val) if scalar else val

    def tau_infinite_band_series(self, t, n_terms: int = 64):
        """``Delta(t)`` for ``D = infinity`` from the alternating series, Euler-accelerated.

        ``int_0^inf du e^{-u y}/(1+e^{-beta u}) = (1/beta) S(y/beta)`` with
        ``S(a) = sum_{k>=0} (-1)^k/(a+k)``.  The raw series converges like ``1/N``; the Euler
        transformation ``S = sum_j (Delta^j a_0)/2^{j+1}``, ``a_k = 1/(a+k)``, converges
        geometrically and needs only a few dozen terms.  Shares no code with the digamma route.
        """
        flat, shape, scalar = _flat_args(t)
        sign, x = self._wrap(flat)
        out = np.empty(x.size)
        for i, xi in enumerate(x):
            if xi <= 0.0 or xi >= self.beta:
                out[i] = self.endpoint
                continue
            out[i] = -(self.gamma / _PI) * (self._S_euler(xi / self.beta) + self._S_euler(1.0 - xi / self.beta)) / self.beta
        val = (sign * out).reshape(shape)
        return float(val) if scalar else val

    @staticmethod
    def _S_euler(a: float, n_terms: int = 96) -> float:
        """``sum_{k>=0} (-1)^k/(a+k)`` by the Euler transformation.

        ``sum_k (-1)^k a_k = sum_j (-1)^j (Delta^j a_0) / 2^{j+1}`` with ``a_k = 1/(a+k)``
        (checked on ``a = 1``, where it returns ``log 2``).  The raw series converges like
        ``1/N``; the transformed one geometrically, in a few dozen terms.
        """
        k = np.arange(n_terms + 1, dtype=float)
        d = 1.0 / (a + k)
        total = 0.0
        for j in range(n_terms + 1):
            term = ((-1.0) ** j) * d[0] * 0.5 ** (j + 1)
            total += term
            d = np.diff(d)
            if d.size == 0 or abs(term) < 1e-17 * max(abs(total), 1e-30):
                break
        return total

    # ------------------------------------------------------------------ limits table (§2.4)

    @property
    def endpoint(self) -> float:
        """``Delta(0+) = Delta(beta-) = -(Gamma/pi) D``."""
        return -(self.gamma / _PI) * self.D

    @property
    def endpoint_left(self) -> float:
        """``Delta(0-) = +(Gamma/pi) D``."""
        return (self.gamma / _PI) * self.D

    @property
    def jump(self) -> float:
        """``Delta(0+) - Delta(0-) = -2 D Gamma / pi``."""
        return -2.0 * self.D * self.gamma / _PI


def _tau_cache_grid(beta: float, D: float, n_tau: int) -> np.ndarray:
    """Grid for :class:`TauCache`, resolving both scales of ``Delta(tau)``.

    ``Delta(tau)`` has the ``1/D`` scale in the layer ``tau <~ 1/D`` at each end (where
    ``I(tau) ~ (1 - e^{-tau D})/tau`` is not yet ``1/tau``), and the ``tau`` scale in the bulk,
    where ``Delta ~ -(Gamma/pi)/tau``.  A **cosine** grid clusters at the ends but is coarse in
    the outer bulk, which is the wrong way round once ``beta D >> 1``: at ``beta = 100``,
    ``D = 1000`` it needs ``n ~ 1e6`` to reach ``1e-6`` relative, and is still ``3e-3`` wrong at
    ``n = 4096``.

    The grid used here is instead a single **geometric** sequence on ``(0, beta/2]`` with the
    first interior node at ``tau_min = 1/(n_tau D)``, plus ``tau = 0`` itself, mirrored onto
    ``[beta/2, beta]`` so that ``Delta(tau) = Delta(beta - tau)`` holds node-wise.  A geometric
    grid has constant *relative* spacing ``r - 1``, which is exactly the grading a ``1/tau``-like
    bulk wants, and it is also fine enough at ``tau ~ tau_min`` to resolve the ``1/D`` layer.

    Two failure modes were measured and are guarded here rather than assumed away: a *cosine*
    grid clusters at the ends but is too coarse in the outer bulk (``3e-3`` relative at
    ``beta = 100, D = 1000, n = 4096``), and a uniform *layer* ``[0, 1/D]`` followed by a
    geometric tail is limited by its first interval, ``(tau D)^2 / 6 = 1e-4`` at ``32`` layer
    points, which shows up as a ``4e-5`` relative floor **independent of** ``beta`` and ``D``.
    Starting the geometric sequence at ``tau_min`` removes both.  With cubic interpolation the
    residual error is ``O((r-1)^4)``, so ``n_tau = 4096`` reaches ``~1e-9`` relative across the
    whole ``beta Gamma x D/Gamma`` grid of Test B2.
    """
    half = 0.5 * beta
    n_half = max(n_tau // 2, 8)
    tau_min = 1.0 / (n_tau * D)
    if tau_min >= half:  # tiny beta*D: nothing to grade, the 1/D scale spans the whole domain
        g = np.linspace(0.0, half, n_half + 1)
    else:
        ratio = (half / tau_min) ** (1.0 / (n_half - 1))
        g = np.concatenate([[0.0], tau_min * ratio ** np.arange(n_half)])
    return np.concatenate([g, beta - g[::-1][1:]])


class TauCache:
    """Interpolated ``Delta`` on a fixed ``tau`` grid, with its interpolation error measured.

    Caching is allowed by the specification but the error it introduces must be reported, not
    assumed (open item O4).  The grid is :func:`_tau_cache_grid` and the interpolant is a cubic
    spline: a linear rule on the same grid is two to six orders of magnitude worse (measured,
    P2 report section on O4), and the extra cost is a fixed per-point work, not a search.

    :meth:`max_interpolation_error` measures the realised error against the exact kernel over
    points drawn uniformly in ``(0, beta)``; the P2 tests assert the measured bound rather than
    a number taken on faith.
    """

    def __init__(self, kernel: Hybridization, n_tau: int = 4096):
        if n_tau < 2:
            raise ValueError("n_tau must be >= 2")
        self.kernel = kernel
        self.n_tau = int(n_tau)
        self.grid = _tau_cache_grid(kernel.beta, kernel.D, self.n_tau)
        self.values = np.asarray(kernel._tau_on(self.grid), dtype=float)
        self._spline = CubicSpline(self.grid, self.values)

    def __call__(self, t):
        scalar = _scalar_in(t)
        sign, x = self.kernel._wrap(t)
        val = sign * self._spline(x)
        return float(val) if scalar else val

    def max_interpolation_error(self, n_probe: int = 20000, seed: int = 20261011):
        """``(max_abs, max_rel, at_abs, at_rel)`` over ``n_probe`` points uniform in ``(0, beta)``.

        Uses an explicit generator -- no global NumPy seeding anywhere in this project.
        """
        rng = np.random.default_rng(seed)
        x = rng.uniform(0.0, self.kernel.beta, size=n_probe)
        exact = np.asarray(self.kernel.tau(x), dtype=float)
        # Must go through the same path the sampler will use, not a stand-in: measuring a
        # *linear* rule here while ``__call__`` interpolates cubically would report the error of
        # a scheme that is not in use (that mismatch was found and fixed in P2).
        approx = np.asarray(self(x), dtype=float)
        diff = np.abs(approx - exact)
        i = int(np.argmax(diff))
        scale = np.maximum(np.abs(exact), np.finfo(float).tiny)
        j = int(np.argmax(diff / scale))
        return diff[i], float(diff[j] / scale[j]), float(x[i]), float(x[j])
