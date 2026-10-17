"""Regenerate every number quoted in ``docs/P1_F2_investigation.md``.

    python tools/f2_report.py

The unit tests in ``tests/test_f2_endpoint.py`` assert the same physics on a minimal grid; this
script is the wider sweep whose output is transcribed into the investigation document, so the
document is reproducible rather than transcribed from an interactive session.

It is deliberately **not** part of ``src``: it is a reporting tool, and nothing in the solver
may import it.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import matsubara as mb  # noqa: E402
from small_bath_ed import Hamiltonian, flat_band_discretisation  # noqa: E402

D, GAMMA, BETA = 2.0, 1.0, 10.0
M_GRID = (10, 50, 200, 1000, 4000, 8000)


def section(title: str) -> None:
    print(f"\n{'=' * 78}\n{title}\n{'=' * 78}")


def identity_domain() -> None:
    """§3.1 — identity (4.2) is a U=0 identity."""
    section("§3.1  Does identity (4.2) hold for U > 0?")
    eps_k, V_k = flat_band_discretisation(D, GAMMA, 2)
    print(f"{'eps_d':>7} {'U':>5} {'max|diff|':>12} {'max|Czz|':>12} {'ratio':>10}")
    for eps_d, u in [(-1.0, 0.0), (-1.0, 1.0), (-1.0, 2.0), (-0.5, 2.0), (-1.0, 4.0), (0.0, 0.0)]:
        r = Hamiltonian(eps_d=eps_d, U=u, eps_k=eps_k, V_k=V_k).solve(BETA)
        n_up, n_dn = r.occupations()
        taus = np.linspace(0.05, BETA - 0.05, 25)
        lhs = np.zeros_like(taus)
        for spin in ("up", "dn"):
            g = r.greens_function_tau(taus, spin)
            g_neg = -r.greens_function_tau(BETA - taus, spin)
            lhs -= g * g_neg
        lhs = 0.25 * ((n_up - n_dn) ** 2 + lhs)
        ref = r.czz(taus)
        diff = np.max(np.abs(lhs - ref))
        scale = np.max(np.abs(ref))
        print(f"{eps_d:7.2f} {u:5.1f} {diff:12.3e} {scale:12.3e} {diff / scale:10.2e}")


def endpoint_and_reconstruction(n_b: int, eps_d: float, tag: str) -> None:
    """§3.2–§3.4 — exact endpoint value, midpoint convergence, and the bosonic contrast."""
    section(f"§3.2-3.4  {tag}: eps_d={eps_d} U=0 beta={BETA} Gamma={GAMMA} D={D} N_b={n_b}")
    eps_k, V_k = flat_band_discretisation(D, GAMMA, n_b)
    r = Hamiltonian(eps_d=eps_d, U=0.0, eps_k=eps_k, V_k=V_k).solve(BETA)
    n_up, n_dn = r.occupations()
    sz2 = r.sz_squared()

    # (1) exact identity on the open interval
    taus = np.linspace(1e-3, BETA - 1e-3, 41)
    lhs = np.zeros_like(taus)
    for spin in ("up", "dn"):
        lhs -= r.greens_function_tau(taus, spin) * (-r.greens_function_tau(BETA - taus, spin))
    lhs = 0.25 * ((n_up - n_dn) ** 2 + lhs)
    print(f"  identity (4.2) vs exact Czz on 0<tau<beta: max|diff|={np.max(np.abs(lhs - r.czz(taus))):.3e}")

    # (2) exact endpoint, and the sum rule
    g0p = float(r.greens_function_tau(np.array([0.0]))[0])
    g0m = -float(r.greens_function_tau(np.array([BETA]))[0])
    endpt = 0.25 * ((n_up - n_dn) ** 2 - 2.0 * g0p * g0m)
    print(f"  G(0+)={g0p:+.12f}  G(0-)={g0m:+.12f}  sum rule G(0+)-G(0-)={g0p - g0m:+.12f}")
    print(f"  identity at tau=0, exact G = {endpt:.12f}   <Sz^2> = {sz2:.12f}   diff = {endpt - sz2:+.2e}")

    # (3) truncated fermionic product, and (4) bosonic reconstruction
    print(f"  midpoint prediction n-0.5 = {n_up - 0.5:+.9f}     -0.5(n-0.5)^2 = {-0.5 * (n_up - 0.5) ** 2:+.9f}")
    print(f"  {'M':>6} {'G_M(0)':>16} {'-0.5G_M(0)^2':>16} {'defect vs Sz2':>16} {'bosonic err':>14}")
    for m in M_GRID:
        w = mb.fermionic_frequencies(np.arange(-m, m + 1), BETA)
        g0 = float(mb.reconstruct_from_matsubara(np.array([0.0]), r.greens_function_matsubara(w), w, BETA)[0])
        prod = -0.5 * g0 * g0
        nu = mb.bosonic_frequencies(np.arange(-m, m + 1), BETA)
        b0 = float(mb.reconstruct_from_matsubara(np.array([0.0]), r.czz_matsubara(nu), nu, BETA)[0])
        print(f"  {m:6d} {g0:+16.9f} {prod:+16.9f} {prod - sz2:+16.9f} {b0 - sz2:+14.3e}")

    # (5) continuity
    c = r.czz(np.array([0.0, BETA]))
    print(f"  Czz(0)={c[0]:.12f}  Czz(beta)={c[1]:.12f}  |Czz(0)-<Sz^2>|={abs(c[0] - sz2):.2e}")
    print(f"  chi_loc(spectral)={r.chi_loc():.12f}   czz_matsubara(0)={r.czz_matsubara(np.array([0j]))[0].real:.12f}")


def interacting_midpoint() -> None:
    """§3.3 — the same mechanism with a bath and U > 0 (identity (4.2) no longer applies)."""
    section("§3.3  Interacting case: eps_d=-0.5 U=2 beta=10 Gamma=1 D=2 N_b=4")
    eps_k, V_k = flat_band_discretisation(D, GAMMA, 4)
    r = Hamiltonian(eps_d=-0.5, U=2.0, eps_k=eps_k, V_k=V_k).solve(BETA)
    n_up, n_dn = r.occupations()
    sz2 = r.sz_squared()
    print(f"  n_up={n_up:.10f} n_dn={n_dn:.10f}  <Sz^2>={sz2:.12f}")
    print(f"  midpoint prediction n-0.5 = {n_up - 0.5:+.9f}    -0.5(n-0.5)^2 = {-0.5 * (n_up - 0.5) ** 2:+.9f}")
    for m in (10, 1000, 8000):
        w = mb.fermionic_frequencies(np.arange(-m, m + 1), BETA)
        g0 = float(mb.reconstruct_from_matsubara(np.array([0.0]), r.greens_function_matsubara(w), w, BETA)[0])
        nu = mb.bosonic_frequencies(np.arange(-m, m + 1), BETA)
        b0 = float(mb.reconstruct_from_matsubara(np.array([0.0]), r.czz_matsubara(nu), nu, BETA)[0])
        print(f"  M={m:5d}: G_M(0)={g0:+.9f}  -0.5G_M(0)^2={-0.5 * g0 * g0:+.9f}  bosonic err={b0 - sz2:+.3e}")


def interacting_continuity() -> None:
    """§3.5 — ``C_zz(0) = C_zz(beta) = <Sz^2>`` survives a coupled bath and U > 0.

    Cheap (spectral sums only, no frequency sweep), so it covers both the particle-hole
    symmetric and the asymmetric point.
    """
    section("§3.5  Interacting continuity: Czz(0)=Czz(beta)=<Sz^2>")
    eps_k, V_k = flat_band_discretisation(D, GAMMA, 4)
    print(
        f"{'eps_d':>7} {'U':>4} {'n_sigma':>13} {'<Sz^2>':>15} {'Czz(0)':>15} "
        f"{'Czz(beta)':>15} {'|Czz(0)-<Sz^2>|':>16} {'chi_loc':>15} {'czzM(0)':>15}"
    )
    for eps_d in (-1.0, -0.5):
        r = Hamiltonian(eps_d=eps_d, U=2.0, eps_k=eps_k, V_k=V_k).solve(BETA)
        n_up, _ = r.occupations()
        sz2 = r.sz_squared()
        c = r.czz(np.array([0.0, BETA]))
        cm0 = float(r.czz_matsubara(np.array([0j]))[0].real)
        print(
            f"{eps_d:7.2f} {2.0:4.1f} {n_up:13.10f} {sz2:15.12f} {c[0]:15.12f} "
            f"{c[1]:15.12f} {abs(c[0] - sz2):16.2e} {r.chi_loc():15.12f} {cm0:15.12f}"
        )
    print("  (chi_loc = int_0^beta Czz dtau; it is NOT beta*<Sz^2> once S_z of the *impurity*")
    print("   alone is no longer conserved: 0.7158 vs 1.7229 and 0.5928 vs 1.5978 above.)")


if __name__ == "__main__":
    identity_domain()
    endpoint_and_reconstruction(2, 0.0, "U=0 particle-hole symmetric")
    endpoint_and_reconstruction(2, -0.7, "U=0 asymmetric")
    interacting_continuity()
    interacting_midpoint()
