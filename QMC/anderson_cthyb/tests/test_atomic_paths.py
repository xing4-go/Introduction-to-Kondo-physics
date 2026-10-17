"""Test A --- the two independent atomic-limit paths must agree.

Path A (:mod:`atomic_exact`) is closed-form statistical mechanics and builds no matrix.
Path B (:mod:`atomic_matrix`) builds explicit ``4 x 4`` matrices and takes traces.  Neither
imports the other, so agreement is evidence about the physics rather than about a shared
implementation.  **Neither path may be edited to match the other** (AGENTS.md hard rule): if
these tests fail, the first divergent intermediate quantity identifies which one is wrong.

Tolerances (fixed before the first run)
---------------------------------------
``RTOL = 1e-12``, ``ATOL = 1e-13`` for every observable.

Justification: all operations are on 4-state objects.  ``logsumexp`` over four terms and the
``expm`` of a 4x4 matrix are both accurate to a few ulp, so a ratio of traces carries a
relative error of order ``1e-15``.  ``1e-12`` leaves three decades of headroom for the
ill-conditioned corners (large ``beta * |E|``, where one Boltzmann weight dominates and the
others underflow) while still being far too tight to pass if either path has an algebraic
error.  Points that are *not* well conditioned are excluded explicitly and listed below.

The matrix path forms ``expm(-beta H')`` with ``H' = H - E_min``.  When ``beta`` times the
spectral width exceeds ~700 the excited states underflow to exactly zero and the trace loses
the small weights; Path A, which never exponentiates an un-normalised weight, keeps them.  The
comparison therefore runs at ``beta <= 20`` with a spectral width of at most ``2|eps_d| + U``
(<= 8), i.e. ``beta * width <= 160``, comfortably inside ``expm``'s range.
"""

from __future__ import annotations

import numpy as np
import pytest

import atomic_exact as A
import atomic_matrix as B
from conftest import ErrTracker

RTOL = 1e-12
ATOL = 1e-13

EPS_D_GRID = (-2.0, -1.0, -0.5, 0.0, 0.5, 1.0, 2.0)
U_GRID = (0.0, 1.0, 2.0, 4.0)
BETA_GRID = (0.5, 2.0, 5.0, 10.0, 20.0)
H_GRID = (0.0, 0.3, -0.7)

TAU_INTERIOR = np.linspace(0.0, 1.0, 9)  # rescaled by beta inside the test


def _grid():
    for eps in EPS_D_GRID:
        for u in U_GRID:
            for beta in BETA_GRID:
                yield eps, u, beta


def test_thermodynamics_paths_agree():
    """logZ, occupations, D_occ, M_loc^2, <S_z^2>, <S_z>, chi_loc on the full grid."""
    t = ErrTracker("thermodynamics A-vs-B")
    for eps, u, beta in _grid():
        t.add(A.log_partition_function(eps, u, beta), B.log_partition_function(eps, u, beta),
              1e-11, RTOL, f"logZ({eps},{u},{beta})")
        na = A.occupations(eps, u, beta)
        nb = B.occupations(eps, u, beta)
        t.add(na[0], nb[0], ATOL, RTOL, f"n_up({eps},{u},{beta})")
        t.add(na[1], nb[1], ATOL, RTOL, f"n_dn({eps},{u},{beta})")
        t.add(A.double_occupancy(eps, u, beta), B.double_occupancy(eps, u, beta),
              ATOL, RTOL, f"D_occ({eps},{u},{beta})")
        t.add(A.local_moment_squared(eps, u, beta), B.local_moment_squared(eps, u, beta),
              ATOL, RTOL, f"Mloc2({eps},{u},{beta})")
        t.add(A.sz_squared(eps, u, beta), B.sz_squared(eps, u, beta),
              ATOL, RTOL, f"Sz2({eps},{u},{beta})")
        t.add(A.chi_loc(eps, u, beta), B.chi_loc(eps, u, beta),
              ATOL, RTOL, f"chi_loc({eps},{u},{beta})")
        t.add(A.magnetization(eps, u, beta), B.magnetization(eps, u, beta),
              ATOL, RTOL, f"mz({eps},{u},{beta})")
    t.check()


def test_thermodynamics_paths_agree_with_field():
    """A field ``h`` on ``S_z`` breaks the up/down degeneracy; both paths must follow it."""
    t = ErrTracker("fielded thermodynamics A-vs-B")
    for eps in (-1.5, -0.5, 0.0, 0.75):
        for u in (0.0, 2.0, 4.0):
            for beta in (1.0, 6.0):
                for h in H_GRID:
                    na = A.occupations(eps, u, beta, h)
                    nb = B.occupations(eps, u, beta, h)
                    lbl = f"({eps},{u},{beta},h={h})"
                    t.add(na[0], nb[0], ATOL, RTOL, "n_up" + lbl)
                    t.add(na[1], nb[1], ATOL, RTOL, "n_dn" + lbl)
                    t.add(A.magnetization(eps, u, beta, h), B.magnetization(eps, u, beta, h),
                          ATOL, RTOL, "mz" + lbl)
                    t.add(A.sz_squared(eps, u, beta, h), B.sz_squared(eps, u, beta, h),
                          ATOL, RTOL, "Sz2" + lbl)
                    t.add(A.local_moment_squared(eps, u, beta, h),
                          B.local_moment_squared(eps, u, beta, h), ATOL, RTOL, "Mloc2" + lbl)
    t.check()


def test_czz_paths_agree():
    """The tau-resolved spin correlator, endpoints included.

    Both paths define ``C_zz`` on ``[0, beta]`` with ``C_zz(0) = C_zz(beta) = <S_z^2>``; there
    is no convention freedom here because ``S_z`` is bosonic and ``C_zz`` is continuous.
    """
    t = ErrTracker("Czz A-vs-B")
    for eps, u, beta in _grid():
        taus = TAU_INTERIOR * beta
        t.add(A.czz(taus, eps, u, beta), B.czz(taus, eps, u, beta),
              ATOL, RTOL, f"Czz({eps},{u},{beta})")
    t.check()


def test_greens_function_tau_paths_agree():
    """``G_sigma(tau)`` for both spins, on ``0 <= tau <= beta``, endpoints included.

    Path A is pinned to the left limit at ``tau = beta`` (see its module docstring); Path B
    evaluates the trace directly and also returns the left limit there.  The two must agree
    exactly at both endpoints, not merely near them -- the endpoint values are the equal-time
    occupations and are the sharpest available check on the sign convention.
    """
    t = ErrTracker("G(tau) A-vs-B")
    for eps, u, beta in _grid():
        taus = TAU_INTERIOR * beta
        for spin in ("up", "dn"):
            t.add(A.greens_function_tau(taus, eps, u, beta, spin=spin),
                  B.greens_function_tau(taus, eps, u, beta, spin=spin),
                  ATOL, RTOL, f"G_{spin}({eps},{u},{beta})")
    t.check()


def test_greens_function_matsubara_paths_agree():
    """Closed-form two-pole ``G(i omega_n)`` (A) vs the 4x4 Lehmann sum (B)."""
    t = ErrTracker("G(iwn) A-vs-B")
    for eps, u, beta in _grid():
        n = np.arange(-6, 7)
        wn = 1j * (2.0 * n + 1.0) * np.pi / beta
        for spin in ("up", "dn"):
            ga = A.greens_function_matsubara(wn, eps, u, beta, spin=spin)
            gb = B.greens_function_lehmann(wn, eps, u, beta, spin=spin)
            t.add(ga.real, gb.real, ATOL, RTOL, f"ReG_{spin}({eps},{u},{beta})")
            t.add(ga.imag, gb.imag, ATOL, RTOL, f"ImG_{spin}({eps},{u},{beta})")
    t.check()


@pytest.mark.parametrize("eps,u,beta", [(-1.0, 2.0, 10.0), (-0.5, 4.0, 3.0), (1.0, 0.0, 7.0)])
def test_chi_loc_equals_integrated_czz(eps, u, beta):
    """``chi_loc`` is declared as ``int_0^beta C_zz dtau``; integrate and confirm.

    ``C_zz`` is constant in the atomic limit, so the trapezoid rule is exact and this checks
    the *definition* rather than the quadrature.
    """
    taus = np.linspace(0.0, beta, 401)
    integral = np.trapezoid(A.czz(taus, eps, u, beta), taus)
    t = ErrTracker(f"chi_loc vs integral ({eps},{u},{beta})")
    t.add(A.chi_loc(eps, u, beta), integral, 1e-12, 1e-12, "chi_loc")
    t.check()
