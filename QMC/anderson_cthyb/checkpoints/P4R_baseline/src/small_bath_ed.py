"""Exact diagonalisation of the single impurity coupled to a small discrete bath.

    H = sum_{k,sigma} eps_k n_{k sigma} + eps_d sum_sigma n_{d sigma} + U n_{d up} n_{d dn}
      + sum_{k,sigma} (V_k c^dag_{k sigma} d_sigma + h.c.)

This is the independent oracle used to check the atomic and non-interacting closed forms
(spec §4.2, Test F).  It is *not* a CT-HYB component: nothing in this module may be imported
by the sampler, and the sampler's weights are never compared against it except through
observables.

Bath discretisation
-------------------
For a flat band of half-width ``D`` and hybridisation ``Gamma`` the continuum is
``Delta(i omega) = (Gamma/pi) int_{-D}^{D} d eps / (i omega - eps)``.  Discretising the energy
integral with Gauss--Legendre nodes ``eps_k`` and weights ``w_k`` on ``[-D, D]`` gives
``|V_k|^2 = (Gamma/pi) w_k``, so that ``sum_k |V_k|^2 / (i omega - eps_k)`` reproduces the
continuum ``Delta`` as ``N_b`` grows.  ``Delta_disc(tau)`` is the same sum with the discrete
bath Green's function; Test F requires that *this* kernel, not the continuum one, is what the
solver is fed.

Basis
-----
Occupation-number bitmask over ``2 (N_b + 1)`` spin orbitals:
``[d_up, c_1up ... c_Nb up, d_dn, c_1dn ... c_Nb dn]``.  Fermionic signs come from the
occupation parity of the orbitals below the one being acted on.  Dense matrices are used, so
``N_b <= 4`` (dimension ``<= 1024``); this is a correctness oracle, not a performance path.
"""

from __future__ import annotations

import numpy as np

__all__ = [
    "flat_band_discretisation",
    "Hamiltonian",
    "EDResult",
]


def flat_band_discretisation(D: float, gamma: float, N_b: int):
    """Return ``(eps_k, V_k)`` reproducing a flat band of half-width ``D``.

    ``|V_k|^2 = (Gamma/pi) w_k`` with ``(eps_k, w_k)`` Gauss--Legendre nodes/weights on
    ``[-D, D]``.
    """
    x, w = np.polynomial.legendre.leggauss(N_b)
    eps_k = D * x
    V_k = np.sqrt(gamma / np.pi * (D * w))
    return eps_k, V_k


def _annihilation_operators(norb: int) -> list[np.ndarray]:
    """Dense ``c_i`` in the occupation basis, with fermionic signs."""
    dim = 1 << norb
    states = np.arange(dim)
    bits = (states[:, None] >> np.arange(norb)) & 1
    # number of occupied orbitals with index strictly below i
    below = np.cumsum(bits, axis=1) - bits

    ops = []
    for i in range(norb):
        M = np.zeros((dim, dim))
        empty = states[bits[:, i] == 0]
        target = empty | (1 << i)
        M[target, empty] = (-1.0) ** below[empty, i]
        ops.append(M)
    return ops


class Hamiltonian:
    """Dense Hamiltonian of the impurity plus a discrete bath.

    Parameters
    ----------
    eps_d, U : float
        Impurity level and interaction.
    eps_k, V_k : array
        Bath levels and hopping amplitudes, e.g. from :func:`flat_band_discretisation`.
    h : float
        Field on ``S_z``; splits the impurity level as ``eps_d -/+ h/2``.
    """

    def __init__(self, eps_d: float, U: float, eps_k: np.ndarray, V_k: np.ndarray, h: float = 0.0):
        self.N_b = int(np.size(eps_k))
        self.eps_d = float(eps_d)
        self.U = float(U)
        self.h = float(h)
        self.eps_k = np.asarray(eps_k, dtype=float)
        self.V_k = np.asarray(V_k, dtype=float)

        norb = 2 * (self.N_b + 1)
        self.norb = norb
        self.dim = 1 << norb
        c = _annihilation_operators(norb)

        self.i_dup = 0
        self.i_bath_up = list(range(1, self.N_b + 1))
        self.i_ddn = self.N_b + 1
        self.i_bath_dn = list(range(self.N_b + 2, norb))

        cd = [op.T for op in c]
        num = [cd[i] @ c[i] for i in range(norb)]

        H = np.zeros((self.dim, self.dim))
        H += (self.eps_d - 0.5 * h) * num[self.i_dup]
        H += (self.eps_d + 0.5 * h) * num[self.i_ddn]
        for k in range(self.N_b):
            H += self.eps_k[k] * (num[self.i_bath_up[k]] + num[self.i_bath_dn[k]])
        H += U * (num[self.i_dup] @ num[self.i_ddn])
        for k in range(self.N_b):
            H += self.V_k[k] * (cd[self.i_dup] @ c[self.i_bath_up[k]] + cd[self.i_bath_up[k]] @ c[self.i_dup])
            H += self.V_k[k] * (cd[self.i_ddn] @ c[self.i_bath_dn[k]] + cd[self.i_bath_dn[k]] @ c[self.i_ddn])

        self.H = H
        self.n_up = num[self.i_dup]
        self.n_dn = num[self.i_ddn]
        self.d_up = c[self.i_dup]
        self.d_dn = c[self.i_ddn]
        self.sz = 0.5 * (self.n_up - self.n_dn)

    # ---------------------------------------------------------------- solution

    def solve(self, beta: float) -> "EDResult":
        """Diagonalise and return a thermal :class:`EDResult` at inverse temperature ``beta``."""
        return EDResult(self, beta)

    def delta_tau(self, tau: np.ndarray, beta: float) -> np.ndarray:
        """Discrete-bath hybridisation ``Delta(tau) = sum_k |V_k|^2 G_k(tau)`` for ``0 < tau < beta``.

        The single-level Green's function on ``0 < tau < beta`` is

            G_k(tau) = -e^{-eps_k tau} (1 - f(eps_k)) = -e^{-eps_k tau} / (1 + e^{-beta eps_k}) ,

        which is antiperiodic: its ``tau -> beta-`` limit is ``-f(eps_k)`` and its
        ``tau -> 0-`` limit is ``+f(eps_k)``.  (A symmetric two-term form
        ``-e^{-eps tau}(1-f) + e^{-eps(beta-tau)} f`` is *not* antiperiodic and is wrong.)

        Evaluated in the log domain as ``-exp(-eps tau - logaddexp(0, -beta eps))`` so that
        ``beta |eps_k|`` of several hundred neither overflows nor loses the small factor.

        Provided so that Test F can feed the solver exactly the same kernel it uses internally.
        """
        tau = np.atleast_1d(np.asarray(tau, dtype=float))
        out = np.zeros_like(tau)
        for k in range(self.N_b):
            e = self.eps_k[k]
            log_norm = np.logaddexp(0.0, -beta * e)
            out += self.V_k[k] ** 2 * (-np.exp(-e * tau - log_norm))
        return out


class EDResult:
    """Thermal averages from the exact spectrum.

    All exponentials are taken relative to the ground-state energy, ``E - E_min``.  The
    ``tau``-dependent factors ``exp(tau (E_m - E_n))`` are invariant under that shift, and the
    Boltzmann ratios are unchanged, so every observable here is exact and overflow-free.

    Every ``tau``- and Matsubara-dependent quantity is evaluated from a *grouped spectral
    representation* built once at construction: pairs ``(m, n)`` are grouped by the energy
    difference ``Delta = E_n - E_m`` and their weights summed.  A dim of 1024 has ~10^6 pairs
    but only a few hundred distinct differences, so ``C_zz(tau)`` for an arbitrary grid costs
    a few hundred flops per point instead of a dense ``dim x dim`` matrix product.  This also
    removes any quadrature from ``chi_loc``, which is now exact.
    """

    def __init__(self, ham: Hamiltonian, beta: float):
        self.ham = ham
        self.beta = float(beta)
        E, Uvec = np.linalg.eigh(ham.H)
        self.E = E
        self.Uvec = Uvec
        self.Es = E - E.min()
        w = np.exp(-self.beta * self.Es)
        self.Z_scaled = float(w.sum())
        self.logZ = float(np.log(self.Z_scaled) - self.beta * E.min())
        self.w = w

        sz = Uvec.T.conj() @ ham.sz @ Uvec
        self.sz_eig = sz
        self.sz2_eig = np.abs(sz) ** 2

        self.d_up_eig = Uvec.T.conj() @ ham.d_up @ Uvec
        self.d_dn_eig = Uvec.T.conj() @ ham.d_dn @ Uvec

        dim = self.Es.size
        # Delta[m, n] = Es[n] - Es[m], so exp(tau*(E_m - E_n)) = exp(-tau*Delta).
        delta = self.Es[None, :] - self.Es[:, None]
        self._delta_flat = delta.ravel()

        # C_zz: weight of a pair is e^{-beta E_m} |<m|S_z|n>|^2.
        self._delta_c, self._spec_c = self._group(w[:, None] * self.sz2_eig)
        # Spectral weights may be exactly zero (symmetry-forbidden pairs); log(0) = -inf is the
        # wanted result and simply contributes nothing, so the divide-by-zero warning is muted.
        with np.errstate(divide="ignore"):
            self._log_spec_c = np.log(self._spec_c)
        self._logZ_scaled = float(np.log(self.Z_scaled))
        # G: raw weight is e^{-beta E_m} |<m|d|n>|^2, which serves both kernels below via
        #   w_m (1 + e^{-beta Delta}) = w_m + w_n            (Matsubara)
        #   w_m e^{-tau Delta}                               (imaginary time)
        # Using (w_m + w_n) directly as the tau weight double-counts and gives G(0+) = -2(1-n).
        self._delta_g = {}
        self._spec_g = {}
        self._log_spec_g = {}
        for spin, dmat in (("up", self.d_up_eig), ("dn", self.d_dn_eig)):
            b = np.abs(dmat) ** 2
            self._delta_g[spin], self._spec_g[spin] = self._group(w[:, None] * b)
            with np.errstate(divide="ignore"):
                self._log_spec_g[spin] = np.log(self._spec_g[spin])

    def _group(self, contrib: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """Sum ``contrib[m, n]`` over pairs sharing ``Delta = Es[n] - Es[m]``."""
        delta = self._delta_flat
        # Round the differences onto a common grid so that exactly degenerate pairs merge.
        order = np.argsort(delta, kind="stable")
        d_sorted = delta[order]
        c_sorted = contrib.ravel()[order]
        # boundaries where the difference changes beyond round-off
        scale = max(1.0, float(np.abs(delta).max()))
        new = np.empty(d_sorted.shape, dtype=bool)
        new[0] = True
        np.greater(np.abs(np.diff(d_sorted)), 1e-12 * scale, out=new[1:])
        starts = np.flatnonzero(new)
        sums = np.add.reduceat(c_sorted, starts)
        return d_sorted[starts], sums

    # ------------------------------------------------------------ thermodynamics

    def _average(self, op: np.ndarray) -> float:
        """``Tr[e^{-beta H} O] / Z``.

        ``op`` is given in the *occupation* basis and is rotated into the eigenbasis first.
        Taking ``diag(op)`` directly and contracting it with the Boltzmann weights would be
        wrong whenever ``op`` is not diagonal in the eigenbasis -- and ``O(n_up n_dn)`` and
        ``(n_up - n_dn)^2`` are diagonal in the occupation basis but not in the eigenbasis.
        """
        w = np.exp(-self.beta * self.Es)
        op_eig = self.Uvec.T.conj() @ op @ self.Uvec
        return float(np.real(np.sum(w * np.diag(op_eig))) / self.Z_scaled)

    def occupations(self) -> tuple[float, float]:
        return self._average(self.ham.n_up), self._average(self.ham.n_dn)

    def double_occupancy(self) -> float:
        return self._average(self.ham.n_up @ self.ham.n_dn)

    def local_moment_squared(self) -> float:
        op = self.ham.n_up - self.ham.n_dn
        return self._average(op @ op)

    def sz_squared(self) -> float:
        """``<S_z^2>``.

        Must be ``sum_{mn} e^{-beta E_m} |<m|S_z|n>|^2 / Z``, i.e. it includes the
        off-diagonal matrix elements.  Using only the diagonal ``|<m|S_z|m>|^2`` is *not*
        ``<S_z^2>`` once ``S_z`` fails to commute with ``H`` (which it does as soon as the
        bath is coupled).  Equals ``czz(0)`` by construction; the tests check that.
        """
        return self._average(self.ham.sz @ self.ham.sz)

    def chi_loc(self) -> float:
        """``int_0^beta dtau C_zz(tau)`` = ``C_zz(i nu_0)``, exact from the spectral weights.

        ``beta <S_z^2>`` holds only when ``S_z`` commutes with ``H`` (the atomic limit); with
        the bath coupled it does not, so this integrates the exact correlator instead of
        assuming conservation.  For each ``Delta`` the integral of ``e^{-tau Delta}`` is
        ``(1 - e^{-beta Delta})/Delta``, or ``beta`` when ``Delta = 0``.
        """
        d = self._delta_c
        with np.errstate(divide="ignore", invalid="ignore"):
            integral = np.where(np.abs(d) > 1e-300, (1.0 - np.exp(-self.beta * d)) / np.where(d == 0, 1.0, d), self.beta)
        integral = np.where(np.abs(d) < 1e-12, self.beta, integral)
        return float(np.sum(self._spec_c * integral) / self.Z_scaled)

    # ------------------------------------------------------------------- tau

    def czz(self, tau: np.ndarray) -> np.ndarray:
        """``C_zz(tau) = <T_tau S_z(tau) S_z(0)> = (1/Z) sum_Delta W(Delta) e^{-tau Delta}``.

        For bosonic ``S_z`` this is periodic and *continuous*, with
        ``C_zz(0) = C_zz(beta) = <S_z^2>``.  That value is reproduced here with no special
        handling, which is the point: the endpoints are not a convention for this object.
        """
        tau = np.atleast_1d(np.asarray(tau, dtype=float))
        return self._evaluate(tau, self._delta_c, self._log_spec_c)

    def czz_matsubara(self, freqs: np.ndarray) -> np.ndarray:
        """``C_zz(i nu_m) = int_0^beta dtau e^{i nu_m tau} C_zz(tau)``, exact.

        With ``Delta = E_n - E_m`` and the bosonic ``e^{i nu_m beta} = +1``,

            C_zz(i nu_m) = (1/Z) sum_Delta W(Delta) (e^{-beta Delta} - 1) / (i nu_m - Delta) ,

        and at ``nu_0 = 0`` the bracket is ``(1 - e^{-beta Delta})/Delta`` -- which is exactly
        :meth:`chi_loc`.  The two must agree; the tests check it.
        """
        freqs = np.atleast_1d(np.asarray(freqs, dtype=complex))
        d = self._delta_c
        out = np.empty(freqs.shape, dtype=complex)
        nonzero = np.abs(freqs) >= 1e-300
        with np.errstate(divide="ignore", invalid="ignore"):
            kern0 = (1.0 - np.exp(-self.beta * d)) / np.where(d == 0, 1.0, d)
        kern0 = np.where(np.abs(d) < 1e-12, self.beta, kern0)
        out[~nonzero] = np.sum(self._spec_c * kern0) / self.Z_scaled
        nz = freqs[nonzero]
        for s in range(0, nz.size, 512):
            blk = nz[s : s + 512]
            kern = (np.exp(-self.beta * d)[None, :] - 1.0) / (blk[:, None] - d[None, :])
            out[np.flatnonzero(nonzero)[s : s + 512]] = (
                kern @ self._spec_c
            ) / self.Z_scaled
        return out

    def greens_function_tau(self, tau: np.ndarray, spin: str = "up") -> np.ndarray:
        """``G_sigma(tau) = -(1/Z) sum_Delta W_sigma(Delta) e^{-tau Delta}`` for ``0 < tau < beta``.

        The ``tau -> 0+`` limit is ``-(1 - n_sigma)`` and the ``tau -> beta-`` limit is
        ``-n_sigma``; the jump ``G(0+) - G(0-) = -1`` is the spectral sum rule.
        """
        tau = np.atleast_1d(np.asarray(tau, dtype=float))
        return -self._evaluate(tau, self._delta_g[spin], self._log_spec_g[spin])

    def _evaluate(self, tau: np.ndarray, delta: np.ndarray, log_spec: np.ndarray) -> np.ndarray:
        """``sum_Delta exp(log_spec(Delta) - tau Delta) / Z`` in the log domain.

        The individual factors are wildly disparate -- ``exp(-tau Delta)`` alone can overflow
        at ``tau = beta`` -- but every *product* is bounded by ``~Z``, so evaluating
        ``exp(log_spec - tau Delta - log Z)`` is stable.  The row maximum is removed before
        exponentiating purely as a guard; for these weights every exponent is already ``<= 0``.
        """
        expo = log_spec[None, :] - np.outer(tau, delta) - self._logZ_scaled
        m = expo.max(axis=1, keepdims=True)
        m = np.where(np.isfinite(m), m, 0.0)
        return np.exp(m).ravel() * np.exp(expo - m).sum(axis=1)

    def greens_function_matsubara(self, wn: np.ndarray, spin: str = "up") -> np.ndarray:
        """``G_sigma(i omega_n)``, exact.

            G_sigma(i omega_n) = (1/Z) sum_Delta W(Delta) (1 + e^{-beta Delta}) / (i omega_n - Delta)

        with ``W(Delta) = sum_{m,n: E_n - E_m = Delta} e^{-beta E_m} |<m|d_sigma|n>|^2``.  The
        factor ``1 + e^{-beta Delta}`` is the Matsubara kernel ``e^{-beta E_m} + e^{-beta E_n}``
        expressed through the same weights, so no second grouping is needed.
        """
        wn = np.atleast_1d(np.asarray(wn, dtype=complex))
        d = self._delta_g[spin]
        spec = self._spec_g[spin] * (1.0 + np.exp(-self.beta * d))
        out = np.empty(wn.shape, dtype=complex)
        # Chunked over frequency: a whole-grid broadcast is (N_freq x N_Delta) complex128,
        # which is several GiB once N_Delta reaches ~2e4 (a dim = 1024 bath) and the caller
        # asks for thousands of frequencies.  The sum over Delta is a single mat-vec.
        for s in range(0, wn.size, 512):
            blk = wn[s : s + 512]
            out[s : s + 512] = (spec[None, :] / (blk[:, None] - d[None, :])).sum(axis=1)
        return out / self.Z_scaled
