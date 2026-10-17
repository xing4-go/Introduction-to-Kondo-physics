"""Independent reference quantities for the P2 tests (B0, B1a, B2/B2b/B3 cross-checks).

Nothing in this module imports :mod:`hybridization`.  Everything here is either an exact
analytic expression or a quadrature written from the specification text, so that a test which
compares a ``src`` result against a value from here is comparing two independent evaluations
and not two spellings of one implementation.  (The authorisation's integrity rule: "Never
describe a benchmark as independent if it shares the same computational implementation.")

Contents
--------
``atomic_f``, ``g0_tau``, ``h_tau``
    The exact one-level atomic objects of spec Sec. 3.1 / Sec. 4.2 at ``U = 0``:

        g0(i w_n) = 1 / (i w_n - eps_d)          (the *Green's function* convention,
                                                  g0(0+) - g0(0-) = -1)
        h(t, t')  = <T d^dag(t) d(t')>_at = g0(t' - t)

    The second line is the one that matters for (3.2).  Spec Sec. 3.1 prints
    ``h = -g0(t' - t)``; that sign is *not* what the Heisenberg-picture correlator gives, and
    the convention actually used here is pinned numerically in
    ``tests/test_expansion_determinant.py::test_h_convention_is_the_heisenberg_correlator``
    and documented in ``docs/P2_stage_report.md`` Sec. 5.

``delta_tau_discrete``, ``delta_matsubara_discrete``
    The exact hybridization of a *discretised* bath, ``Delta(tau) = sum_k V_k^2 G_k(tau)`` and
    its Matsubara transform ``Delta(i w_n) = sum_k V_k^2 / (i w_n - eps_k)``.  Used for the
    finite-bath tests, where the comparison object is exact diagonalisation.

``delta_matsubara_continuum``, ``delta_tau_continuum``
    The flat-band kernel, written directly from spec (2.1) and (2.3) as separate expressions
    (``tau_continuum`` uses the split, overflow-free form (2.4)).

``exp_ordered``, ``elementary_symmetric``
    The exact per-spin expansion coefficients ``E_k`` of ``prod_n (1 - F_n)`` with
    ``F_n = g0(i w_n) Delta(i w_n)``, computed by the elementary-symmetric-polynomial recursion
    rather than by any integral.

``exact_ratio_det``
    The partition-function ratio from a Jordan-Wigner determinant of the *single-particle*
    Hamiltonian, ``Z/Z_bath = prod_sigma det[1 + exp(-beta h_sigma)]``.  This shares no code
    with the kernel or the determinant-of-Delta formulation and is the primary oracle.

``T1_reduction``, ``T1_nested_quad``, ``F3_C_reduction``, ``A2_from_algebra``
    The tau-space expansion integrals of (3.1) at ``k = 1`` and ``k = 2``.
"""

from __future__ import annotations

import numpy as np
from scipy.linalg import expm

__all__ = [
    "atomic_f",
    "g0_tau",
    "h_tau",
    "delta_tau_discrete",
    "delta_matsubara_discrete",
    "delta_matsubara_continuum",
    "delta_tau_continuum",
    "elementary_symmetric",
    "power_sums",
    "matsubara_F",
    "matsubara_moments",
    "odd_tail_power",
    "exact_ratio_det",
    "T1_reduction",
    "T1_nested_quad",
    "C_kernel",
    "F3_C_reduction",
    "A2_from_algebra",
]


# --------------------------------------------------------------------------------------------
# exact atomic (U = 0) one-body objects
# --------------------------------------------------------------------------------------------
def atomic_f(x, beta: float):
    """Fermi function ``1 / (1 + exp(beta x))``, overflow-free."""
    x = np.asarray(x, dtype=float)
    return np.exp(-np.logaddexp(0.0, beta * x))


def g0_tau(t, eps_d: float, beta: float):
    """Exact one-level Green's function, antiperiodically continued.

    ``g0(i w_n) = 1/(i w_n - eps_d)`` and ``g0(0+) - g0(0-) = -1`` (the *Green's function*
    convention, not the "hole" correlator).  On ``0 < tau < beta`` it is
    ``-exp(-eps_d tau) / (1 + exp(-beta eps_d))``; negative arguments are wrapped with
    ``g0(t) = -g0(t + beta)``.
    """
    t = np.asarray(t, dtype=float)
    k = np.floor(t / beta)
    w = t - k * beta
    val = -np.exp(-eps_d * w) / (1.0 + np.exp(-beta * eps_d))
    sign = np.where(np.mod(k, 2.0) == 0.0, 1.0, -1.0)
    return sign * val


def h_tau(t, tp, eps_d: float, beta: float):
    """``h(t, t') = <T d^dag(t) d(t')>_at`` for a single level at ``U = 0``.

    Equal to ``g0(tp - t)``.  On ``0 < t - t' < beta`` this is the *decaying* exponential
    ``exp(eps_d (t-t')) f(eps_d)`` for ``eps_d < 0``; on ``-beta < t - t' < 0`` it is
    ``(t-t') -> (t-t')+beta`` continued with the antiperiodic sign.  The jump is
    ``h(0+) - h(0-) = +1``.
    """
    return g0_tau(np.asarray(tp, dtype=float) - np.asarray(t, dtype=float), eps_d, beta)


# --------------------------------------------------------------------------------------------
# discretised-bath hybridization (exact for a finite bath)
# --------------------------------------------------------------------------------------------
def delta_tau_discrete(t, eps_k, V_k, beta: float):
    """``Delta(tau) = sum_k V_k^2 G_k(tau)`` for a finite bath, antiperiodically continued.

    ``G_k`` is the same convention as :func:`g0_tau` with ``eps_d -> eps_k``, so that
    ``Delta(i w_n) = sum_k V_k^2 / (i w_n - eps_k)``.  At ``tau -> 0+`` the value is negative
    (``sum_k V_k^2 G_k(0+) = -sum_k V_k^2 (1 - f_k)``), matching the flat-band limit
    ``Delta(0+) = -(Gamma/pi) D``.
    """
    t = np.asarray(t, dtype=float)
    eps_k = np.asarray(eps_k, dtype=float)
    v2 = np.asarray(V_k, dtype=float) ** 2
    shape = t.shape
    k = np.floor(t / beta)
    w = (t - k * beta).ravel()
    # G_k(w) = -exp(-eps_k w) (1 - f_k); group in the log domain to avoid overflow at large w.
    log_occ = -np.logaddexp(0.0, -beta * eps_k)          # log(1/(1+exp(-beta eps_k))) = log(1-f_k)
    val = -(np.exp(-np.outer(w, eps_k) + log_occ[None, :]) @ v2)
    val = val.reshape(shape) if shape else float(val)
    sign = np.where(np.mod(k, 2.0) == 0.0, 1.0, -1.0)
    return sign * val


def delta_matsubara_discrete(wn, eps_k, V_k):
    """``Delta(i w_n) = sum_k V_k^2 / (i w_n - eps_k)`` for real fermionic ``w_n``."""
    wn = np.asarray(wn, dtype=float)
    eps_k = np.asarray(eps_k, dtype=float)
    v2 = np.asarray(V_k, dtype=float) ** 2
    # 1/(i w - eps) = (-eps - i w) / (w^2 + eps^2)
    return np.sum(v2[None, :] * (-eps_k[None, :] - 1j * wn[:, None])
                  / (wn[:, None] ** 2 + eps_k[None, :] ** 2), axis=1)


# --------------------------------------------------------------------------------------------
# flat-band kernel, written from spec (2.1) and (2.4)
# --------------------------------------------------------------------------------------------
def delta_matsubara_continuum(wn, gamma: float = 1.0, D: float = 10.0):
    """Spec (2.1): the closed form, ``-i Gamma sgn(w)[1 - (2/pi) arctan(|w|/D)]``.

    ``Re Delta(i w_n) = 0`` for every ``n``; the ``w = 0`` branch returns ``-i Gamma``.
    """
    wn = np.asarray(wn, dtype=float)
    sgn = np.where(wn > 0, 1.0, np.where(wn < 0, -1.0, 0.0))
    return -1j * gamma * sgn * (1.0 - (2.0 / np.pi) * np.arctan(np.abs(wn) / D))


def delta_tau_continuum(t, gamma: float = 1.0, D: float = 10.0, beta: float = 10.0,
                        n_nodes: int = 200):
    """Spec (2.4): ``-(Gamma/pi) int_0^D du (e^{-u tau} + e^{-u(beta-tau)})/(1 + e^{-beta u})``.

    Written for ``0 <= tau <= beta`` (the caller wraps).  A single Gauss-Legendre panel is
    *not* enough at large ``beta D``; the substitution ``u = D * (x+1)/2`` under a 200-node
    rule is used because for the tests here ``beta D <= 2000`` and the integrand's variation is
    governed by ``tau`` and ``beta - tau``, which are resolved by the node count.  Tests that
    need higher accuracy use the series forms in ``src``; this function exists to give the
    (2.1) <-> (2.4) pair an independent quadrature.
    """
    t = np.asarray(t, dtype=float)
    x, w = np.polynomial.legendre.leggauss(n_nodes)
    u = 0.5 * D * (x + 1.0)
    wu = 0.5 * D * w
    log_half = -np.logaddexp(0.0, beta * u)              # log(1/(1+e^{beta u}))
    shape = t.shape
    tf = t.ravel()
    e1 = np.exp(-np.outer(tf, u) + log_half[None, :])
    e2 = np.exp(-np.outer(beta - tf, u) + log_half[None, :])
    out = -(gamma / np.pi) * ((e1 + e2) @ wu)
    return out.reshape(shape) if shape else float(out)


# --------------------------------------------------------------------------------------------
# exact per-spin expansion coefficients and the determinant oracle
# --------------------------------------------------------------------------------------------
def power_sums(f_vals, kmax: int) -> np.ndarray:
    """``p_k = sum_n f_n^k`` for ``k = 0 .. kmax`` (``p_0`` = number of terms)."""
    f = np.asarray(f_vals, dtype=complex).ravel()
    p = np.empty(kmax + 1, dtype=complex)
    p[0] = f.size
    acc = np.ones_like(f)
    for k in range(1, kmax + 1):
        acc = acc * f
        p[k] = np.sum(acc)
    return p


def elementary_symmetric(f_vals, kmax: int | None = None):
    """Elementary symmetric polynomials ``E_k`` of ``f_vals``, with ``prod_n (1 + f_n) = sum_k E_k``.

    Computed from the power sums by Newton's identity,
    ``k E_k = sum_{i=1..k} (-1)^{i-1} p_i E_{k-i}``, which is O(kmax * m) rather than the O(m^2)
    of the direct recursion.  The direct recursion is unusable here because the Matsubara
    truncation needs ``m`` in the 1e5-1e6 range; that is a real constraint, not a preference.

    Returns a list ``[E_0, E_1, ...]`` with ``E_0 = 1``.
    """
    f = np.asarray(f_vals, dtype=complex).ravel()
    kmax = f.size if kmax is None else min(kmax, f.size)
    p = power_sums(f, kmax)
    e = [1.0 + 0j]
    for k in range(1, kmax + 1):
        acc = 0.0 + 0j
        for i in range(1, k + 1):
            acc += (-1.0) ** (i - 1) * p[i] * e[k - i]
        e.append(acc / k)
    return e


def odd_tail_power(k: int, n_max: int, beta: float) -> float:
    """``sum_{|n| >= n_max} omega_n^{-2k}`` for ``omega_n = (2n+1) pi / beta``, exactly.

    The full sum over odd integers is ``sum_{n>=0} (2n+1)^{-2k} = (1 - 2^{-2k}) zeta(2k)``; the
    truncated part is summed directly, and the difference is the tail.  Both signs of ``n``
    contribute, hence the factor two, and the conjugate-closed set ``n in [-n_max, n_max-1]``
    contains exactly the odd integers with ``|2n+1| < 2 n_max``.
    """
    from scipy.special import zeta as _zeta
    full = (1.0 - 2.0 ** (-2 * k)) * float(_zeta(2 * k))
    j = np.arange(n_max, dtype=float)
    part = float(np.sum(1.0 / (2.0 * j + 1.0) ** (2 * k)))
    return 2.0 * (beta / np.pi) ** (2 * k) * (full - part)


def matsubara_F(wn, eps_d: float, eps_k, V_k):
    """``F_n = g0(i w_n) Delta(i w_n)`` for the discretised bath."""
    return delta_matsubara_discrete(wn, eps_k, V_k) / (1j * np.asarray(wn, dtype=float) - eps_d)


def matsubara_moments(eps_d: float, beta: float, eps_k, V_k, n_max: int = 200000,
                      kmax: int = 3):
    """``(E, p)`` -- elementary symmetric polynomials and tail-corrected power sums of ``F_n``.

    The mode set is the conjugate-closed ``n in [-n_max, n_max-1]``, so every moment is real.
    The truncation error is removed to leading order by adding the exact tail of the asymptotic
    form ``F_n ~ -S_1 / omega_n^2`` with ``S_1 = sum_k V_k^2``; the residual is ``O(n_max^-2)``,
    which at ``n_max = 2e5`` is below ``1e-10`` in absolute terms for the parameters used here.
    """
    n = np.arange(-n_max, n_max)
    wn = (2.0 * n + 1.0) * np.pi / beta
    f = matsubara_F(wn, eps_d, eps_k, V_k)
    s1 = float(np.sum(np.asarray(V_k, dtype=float) ** 2))
    kmax = min(kmax, 3)
    p = np.zeros(kmax + 1, dtype=complex)
    acc = np.ones_like(f)
    for k in range(1, kmax + 1):
        acc = acc * f
        p[k] = np.sum(acc) + (-s1) ** k * odd_tail_power(k, n_max, beta)
    e = [1.0 + 0j]
    for k in range(1, kmax + 1):
        tot = 0.0 + 0j
        for i in range(1, k + 1):
            tot += (-1.0) ** (i - 1) * p[i] * e[k - i]
        e.append(tot / k)
    return e, p, f


def exact_ratio_det(beta: float, eps_d: float, eps_k, V_k, s: float) -> float:
    """``Z(s)/Z(0)`` from the single-particle determinant, per *both* spin sectors.

    ``s`` scales the squared hybridisation ``V_k -> sqrt(s) V_k``.  For each spin,

        ``Z_sigma = det[ 1 + exp(-beta h_sigma) ] = e^{-beta tr h/2} det[2 cosh(beta h/2)]``,
    with ``h_sigma`` the ``(N_b+1) x (N_b+1)`` single-particle matrix of the impurity plus
    bath.  Exact for a quadratic Hamiltonian, and sharing no code with the kernel or with
    :mod:`determinant`.  The returned value is the **full two-spin ratio** ``Z(s)/Z(0)``,
    already normalised: forgetting that normalisation returns ``~1e13`` rather than ``O(1)``
    and is the single easiest way to misread this oracle.  It is evaluated through the ``cosh``
    form, not through ``1 + exp(-beta h)``; see ``log_cosh_det`` for why.
    """
    eps_k = np.asarray(eps_k, dtype=float)
    V_k = np.asarray(V_k, dtype=float)
    nb = eps_k.size

    def log_cosh_det(lam: float) -> float:
        """``log det[2 cosh(beta h / 2)]`` for one spin sector, ``h`` the single-particle matrix.

        The identity ``1 + e^{-beta h} = e^{-beta h/2} (e^{beta h/2} + e^{-beta h/2})
        = e^{-beta h/2} 2 cosh(beta h / 2)`` is what makes this usable at low temperature.
        Forming ``1 + e^{-beta h}`` directly and taking its determinant loses every digit once
        ``beta * D`` exceeds ~30: the matrix then has eigenvalues of order ``e^{beta D}`` and
        ``1``, a condition number of ``e^{beta D}``, and LU returns noise.  ``cosh`` has the
        *same* growth in both directions, so its determinant is well conditioned.
        """
        a = np.zeros((nb + 1, nb + 1), dtype=float)
        a[0, 0] = eps_d
        for k in range(nb):
            a[k + 1, k + 1] = eps_k[k]
            a[0, k + 1] = lam * V_k[k]
            a[k + 1, 0] = lam * V_k[k]
        c = (expm(0.5 * beta * a) + expm(-0.5 * beta * a)) * 0.5
        return float(np.linalg.slogdet(2.0 * c)[1])

    # Tr h is independent of lambda, so the ``e^{-beta h/2}`` prefactors cancel in the ratio.
    return float(np.exp(2.0 * (log_cosh_det(np.sqrt(s)) - log_cosh_det(0.0))))


# --------------------------------------------------------------------------------------------
# the tau-space expansion integrals of (3.1)
# --------------------------------------------------------------------------------------------
def T1_reduction(eps_d: float, beta: float, delta_of_t):
    """``T_1 = int_0^beta ds int_0^beta de  Delta(s-e) h(s,e)``, reduced to one dimension.

    Because both factors depend on the difference alone and the product ``Delta(t) h(t)`` is
    *periodic* (two antiperiodic factors), the two triangular halves of the square carry
    weights ``(beta - t)`` and ``t`` and cancel to give exactly

        ``T_1 = beta * int_0^beta dt  Delta(t) h(t)``.

    The reduced integrand is smooth on ``(0, beta)`` (each factor is a decaying exponential
    away from the jump), so Gauss-Legendre converges spectrally.  ``delta_of_t`` must accept an
    array of arguments in ``(0, beta)`` and return ``Delta`` there.
    """
    x, w = np.polynomial.legendre.leggauss(240)
    t = 0.5 * beta * (x + 1.0)
    wt = 0.5 * beta * w
    integrand = np.asarray(delta_of_t(t), dtype=float) * np.asarray(h_tau(t, 0.0, eps_d, beta),
                                                                   dtype=float)
    return float(beta * (integrand @ wt))


def T1_nested_quad(eps_d: float, beta: float, delta_callable, n_nodes: int = 200):
    """``T_1`` by an explicit two-dimensional quadrature, split at the diagonal ``s = e``.

    The literal nested integral the specification (B0) asks for, on the two triangles
    ``s > e`` and ``s < e``, each mapped to the unit square by ``e = s * v`` (Duffy) so the
    ``s = e`` jump surface is an edge and the rule converges.  This is deliberately a
    *different* evaluation path from :func:`T1_reduction`; the two must agree.
    """
    x, w = np.polynomial.legendre.leggauss(n_nodes)
    v = 0.5 * (x + 1.0)
    wv = 0.5 * w
    s = 0.5 * beta * (x + 1.0)
    ws = 0.5 * beta * w
    tot = 0.0
    s2 = s[:, None]
    v2 = v[None, :]
    # triangle s > e :  e = s * v,  de = s dv
    e = s2 * v2
    arg = s2 - e
    tot += float(np.einsum("i,j,ij,ij,ij->", ws, wv, delta_callable(arg),
                           h_tau(s2, e, eps_d, beta), s2))
    # triangle s < e :  s = e * v  (relabel),  ds = e dv ; equivalently e = beta - (beta-s)*v
    e_hi = beta - (beta - s2) * v2
    arg2 = s2 - e_hi                                   # negative
    tot += float(np.einsum("i,j,ij,ij,ij->", ws, wv, delta_callable(arg2),
                           h_tau(s2, e_hi, eps_d, beta), (beta - s2)))
    return tot


def C_kernel(x, y, eps_d: float, beta: float, delta_of_t, n_nodes: int = 40):
    """``C(x, y) = int_0^beta de  h(x, e) Delta(y - e)``, split at the two jump surfaces.

    ``h(x, e)`` jumps at ``e = x`` and ``Delta(y - e)`` at ``e = y``.  Between consecutive
    breakpoints both factors are smooth exponentials, so Gauss-Legendre converges spectrally
    on each sub-interval.  Broadcasts over arrays ``x``, ``y``.
    """
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    xg, wg = np.polynomial.legendre.leggauss(n_nodes)
    out = np.zeros(np.broadcast(x, y).shape, dtype=float)
    flat_x = np.broadcast_to(x, out.shape).ravel()
    flat_y = np.broadcast_to(y, out.shape).ravel()
    res = np.empty(flat_x.size)
    for idx, (xi, yi) in enumerate(zip(flat_x, flat_y)):
        br = np.array([0.0, xi, yi, beta])
        br = np.unique(np.clip(br, 0.0, beta))
        tot = 0.0
        for a, b in zip(br[:-1], br[1:]):
            if b <= a:
                continue
            g = 0.5 * (b - a) * xg + 0.5 * (a + b)
            ww = 0.5 * (b - a) * wg
            tot += float(np.sum(ww * h_tau(xi, g, eps_d, beta) * delta_of_t(yi - g)))
        res[idx] = tot
    return res.reshape(out.shape)


def F3_C_reduction(eps_d: float, beta: float, delta_of_t, n_nodes: int = 24,
                   grid: int = 40):
    """``F_3 = int_0^beta dx int_0^beta dy  C(x, y) C(y, x)``.

    The two integrands of ``det M det H`` that involve the "crossed" contraction are the *same*
    integral (they differ by the exchange ``e_1 <-> e_2``), and each equals this expression.
    The reduction is what makes the ``k = 2`` check practical: the direct four-dimensional
    quadrature of the same quantity converges only algebraically (four jump surfaces plus the
    kink where the breakpoint set reorders at ``x = y``), which is recorded as a measured
    limitation in ``docs/P2_stage_report.md`` Sec. 4.

    The outer integral is split at ``x = y`` as well, for the same reason.
    """
    xg, wg = np.polynomial.legendre.leggauss(grid)
    tot = 0.0
    # triangle x > y : y = x * v
    x = 0.5 * beta * (xg + 1.0)
    wxs = 0.5 * beta * wg
    v = 0.5 * (xg + 1.0)
    wv = 0.5 * wg
    xg2 = x[:, None]
    v2 = v[None, :]
    y = xg2 * v2
    cxy = C_kernel(xg2, np.broadcast_to(y, (grid, grid)), eps_d, beta, delta_of_t, n_nodes)
    cyx = C_kernel(np.broadcast_to(y, (grid, grid)), xg2, eps_d, beta, delta_of_t, n_nodes)
    tot += float(np.einsum("i,j,ij,ij,ij->", wxs, wv, cxy, cyx, xg2))
    # triangle x < y :  y = beta - (beta - x) * v
    y2 = beta - (beta - xg2) * v2
    cxy2 = C_kernel(xg2, np.broadcast_to(y2, (grid, grid)), eps_d, beta, delta_of_t, n_nodes)
    cyx2 = C_kernel(np.broadcast_to(y2, (grid, grid)), xg2, eps_d, beta, delta_of_t, n_nodes)
    tot += float(np.einsum("i,j,ij,ij,ij->", wxs, wv, cxy2, cyx2, (beta - xg2)))
    return tot


def A2_from_algebra(T1: float, F3: float) -> float:
    """``A_2 = int_{[0,beta]^4} det M det H`` from the exact factorisation.

    ``det M det H`` at ``k = 2`` splits into four contraction patterns.  Two of them factorise
    exactly, ``F_1 = F_2 = T_1^2`` (each is a product of two independent ``k = 1`` integrals),
    and the other two are the *same* integral ``F_3`` by the exchange ``e_1 <-> e_2``.  Hence

        ``A_2 = 2 T_1^2 - 2 F_3``,

    with no approximation.  Both ``T_1^2`` and ``F_3`` are separately checked against their
    Matsubara counterparts ``E_1^2`` and ``sum_n F_n^2`` before this is used.
    """
    return 2.0 * T1 * T1 - 2.0 * F3


# --------------------------------------------------------------------------------------------
# B2: the tau <-> Matsubara Fourier pair, by quadrature of the *sampled* kernel
# --------------------------------------------------------------------------------------------
def fourier_mesh(beta: float, n_max: int, panels_per_period: int = 16, n_nodes: int = 24,
                 h0_frac: float = 1e-13):
    """Nodes and weights on ``[0, beta]`` for ``int_0^beta dtau exp(i w_n tau) Delta(tau)``.

    The integrand has two disparate scales and no single uniform rule sees both:

    * the **oscillation**, of period ``2 beta / (2 n_max + 1)``.  This is what actually limits
      accuracy.  A rule whose panels are wider than a few periods fails *badly and in a
      grid-size-independent way* -- measured for ``beta = 5``, ``D = 2``: a mesh with widest
      panel ``1.25`` (about ten periods at ``n = 50``) gives ``2.2e-1``, while narrowing the
      widest panel to ``1.03`` drops it to ``1.0e-7``.  The failure looks like a wrong answer
      rather than a quadrature error, which is worth knowing before debugging it;
    * the **``1/D`` boundary layer** of ``Delta`` at each end.

    The construction is therefore a geometric head (widths ``h0 * 2^j``) grown up to the
    oscillation panel width, then uniform panels of that width.  It is deliberately *independent
    of ``D``*: because ``h0 = beta * 1e-13`` and the head is geometric, it spans every decade
    between ``1e-13 beta`` and the uniform width, so the ``1/D`` layer falls inside the graded
    region whenever ``1/D < beta/1600``, and is wide enough for the uniform panels to see
    otherwise.  ``D`` never has to be passed in.

    ``panels_per_period = 16`` was measured, not assumed: against ``Hybridization.matsubara``
    the worst error over the nine ``(beta, D/Gamma)`` combinations of Test B2 is ``6.3e-13`` at
    ``16`` panels per period and ``1.0e-12`` at ``64`` -- already at the round-off floor of a
    620k-point sum, so refining further *increases* the error.
    """
    b2 = 0.5 * beta
    w_mid = b2 / max(1.0, float(panels_per_period) * (2 * n_max + 1))
    h0 = beta * h0_frac
    edges: list[tuple[float, float]] = []
    widths: list[float] = []
    w = h0
    while w < w_mid:
        widths.append(w)
        w *= 2.0
    n_mid = max(1, int(np.ceil((b2 - sum(widths)) / w_mid)))
    widths.extend([w_mid] * n_mid)
    x = 0.0
    for wd in widths:
        wd = min(wd, b2 - x)
        if wd <= 0.0:
            break
        edges.append((x, x + wd))
        x += wd
    edges += [(beta - c, beta - a) for (a, c) in reversed(edges)]      # mirror half -> full

    xg, wg = np.polynomial.legendre.leggauss(n_nodes)
    xs = [0.5 * (c - a) * xg + 0.5 * (a + c) for (a, c) in edges]
    ws = [0.5 * (c - a) * wg for (a, c) in edges]
    return np.concatenate(xs), np.concatenate(ws)


def fourier_from_tau(kernel, nvals, mesh):
    """``int_0^beta dtau exp(i w_n tau) Delta(tau)`` for every ``n`` in ``nvals``, one mesh.

    ``kernel`` is anything with a ``tau(t)`` array interface (the implementation under test);
    ``mesh`` comes from :func:`fourier_mesh`.  Every frequency is contracted against a *single*
    evaluation of ``kernel.tau``, so the cost is one kernel call plus one matmul rather than one
    kernel call per ``n``.
    """
    xs, ws = mesh
    vals = np.asarray(kernel.tau(xs), dtype=float)
    w = (2.0 * np.asarray(nvals, dtype=float) + 1.0) * np.pi / kernel.beta
    return np.exp(1j * np.outer(w, xs)) @ (ws * vals)
