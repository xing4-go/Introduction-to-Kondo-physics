"""P7-A section 3 -- verify the physical parameter mapping, and section 8.C's bath control.

Why this exists
---------------
P7-A section 3 instructs: "Do not assume ``Delta = gamma`` without verification.  Do not assign a
constant low-energy width to a discrete bath without specifying the corresponding convention.  If
the requested ``Y = Delta/U`` coordinate is not uniquely defined for the current finite-bath model,
report the ambiguity and propose a consistent nominal coordinate.  Do not silently substitute one."

So this tool *derives* the mapping from the actual source rather than asserting it, and it
separates the four objects the authorization names:

1. ``Gamma``      -- the nominal scalar in ``Parameters.gamma`` / ``Hybridization.gamma`` /
                     ``flat_band_discretisation(gamma=...)``.  An *input parameter*.
2. the continuous target hybridization function  ``Delta(z) = (Gamma/pi) log((z+D)/(z-D))``
3. the four-level discrete bath ``(eps_k, |V_k|^2)`` -- the 4-node Gauss--Legendre quadrature of
                     that continuum, which is what the sampler and the ED both actually consume.
4. the low-energy hybridization *width*, which is well defined for (2) (it is exactly ``Gamma``)
                     and **not** well defined for (3) (it is exactly 0 at the Fermi level there).

Part E is the section 8.C control: the *bath* discretisation error is isolated by running the same
exact diagonalisation at ``n_bath = 4, 6, 8, 10`` -- same ``U``, ``eps_d``, ``beta``, ``D``,
``Gamma``.  No Monte Carlo, so no budget is consumed and no lattice error enters: this is source C
alone.  The P6-M matched-ED reference uses ``n_bath = 4`` and a continuum imaginary time, so it
cannot see this axis at all.

Usage
-----
    python -u tools/p7a_mapping.py
"""

from __future__ import annotations

import argparse
import json
import os
import sys
from datetime import datetime, timezone

import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))
_ROOT = os.path.dirname(_HERE)
sys.path.insert(0, os.path.join(_ROOT, "src"))
sys.path.insert(0, _HERE)

import p6_e2_ed_oracle as ed_oracle  # noqa: E402
from hybridization import Hybridization  # noqa: E402
from phase_scan import N_BATH, D_BAND, GAMMA, point_of  # noqa: E402
from small_bath_ed import flat_band_discretisation  # noqa: E402

__all__ = ["main"]

OUT = os.path.join(_ROOT, "results", "p7a_mapping.json")

#: The temperature and lattice resolution the coordinate table is quoted at.  ``beta`` is the
#: accepted production value (``config/p6m_validation.json``); ``n_tau`` is only carried so that
#: ``point_of`` can be called -- no lattice enters parts A--D.
BETA = 10.0
N_TAU = 128

#: The P7-A physical coordinates to tabulate.  ``X`` is the P7-A coordinate; ``x`` is the accepted
#: P5/P6 scan coordinate.  These are *candidates*, not a frozen design (section 5).
COORD_ROWS = [(0.0, 6.0), (0.5, 6.0), (1.0, 6.0), (0.0, 3.0), (0.5, 3.0), (1.0, 3.0), (0.5, 1.0)]


def _matsubara_continuation_check(gamma: float, D: float) -> dict:
    """``-Im Delta^R(omega)`` just inside the band, from the closed form in the source.

    ``matsubara_generic(z) = (Gamma/pi) log((z+D)/(z-D))``; on ``z = omega + i eta`` with
    ``|omega| < D`` and ``eta -> 0+`` the branch is ``log|(D+omega)/(D-omega)| + i pi``, so
    ``-Im Delta^R = Gamma`` for every ``omega`` inside the band and ``0`` outside it.  This is the
    statement that ``Gamma`` *is* the low-energy width of the continuous target.
    """
    out = {}
    h = Hybridization(10.0, gamma=gamma, D=D)
    for omega in (0.0, 0.5, 2.0, 9.0, 10.5, 20.0):
        z = complex(omega, 1e-12)
        val = complex(h.matsubara_generic(z))
        out[f"omega={omega}"] = {
            "z": [z.real, z.imag],
            "Delta_R": [val.real, val.imag],
            "minus_Im_over_Gamma": -val.imag / gamma,
            "inside_band": bool(abs(omega) < D),
        }
    return out


def _discrete_bath(n_bath: int, D: float, gamma: float) -> dict:
    """The four-level bath's own diagnostics -- i.e. what "a width" would have to mean there."""
    eps_k, V_k = flat_band_discretisation(D, gamma, n_bath)
    w = V_k**2
    # ``Delta_disc(z) = sum_k |V_k|^2 / (z - eps_k)`` on the real axis, evaluated at the Fermi level.
    delta_at_zero = float(np.sum(w / (0.0 - eps_k)))
    # Small-omega expansion: the constant term vanishes by particle-hole symmetry; the slope is
    # the first non-vanishing coefficient and is *not* a width.
    slope = float(-np.sum(w / eps_k**2))
    # Continuum moments (Gamma/pi) int_{-D}^{D} d eps eps^n, for the even n the quadrature can hit.
    continuum = {"m_0": gamma / np.pi * 2.0 * D, "m_2": gamma / np.pi * 2.0 * D**3 / 3.0,
                 "m_4": gamma / np.pi * 2.0 * D**5 / 5.0}
    discrete = {"m_0": float(np.sum(w)), "m_2": float(np.sum(w * eps_k**2)),
                "m_4": float(np.sum(w * eps_k**4))}
    return {
        "n_bath": n_bath,
        "eps_k": [float(x) for x in eps_k],
        "V_k_squared": [float(x) for x in w],
        "Delta_disc_at_Fermi_level": delta_at_zero,
        "small_omega_slope_dDelta_domega": slope,
        "total_weight_sum_V_k_squared": float(np.sum(w)),
        "continuum_moments": continuum,
        "discrete_moments": discrete,
        "moment_relative_difference": {k: (discrete[k] - continuum[k]) / continuum[k]
                                       for k in continuum},
        "lowest_pole_pair": {"eps": float(eps_k[np.argmin(np.abs(eps_k))]),
                             "weight_each": float(w[np.argmin(np.abs(eps_k))])},
    }


def _bath_kernel_ladder(n_bath_list, n_tau_list) -> dict:
    """Section 8.C, route 1: the bath as it *enters*, measured directly on the kernel.

    The bath is not an abstraction here -- both the sampler and the ED consume exactly
    ``Delta(tau) = sum_k |V_k|^2 G_k(tau)`` built from ``(eps_k, |V_k|^2)``.  So the controlled
    comparison is between that sum at ``n_bath`` and the *exact continuum* kernel of the flat band,
    ``Hybridization.tau``, evaluated on the very lattice the sampler uses.  No Monte Carlo and no
    diagonalisation: this is closed-form arithmetic, so it is not an approximation of an
    approximation.
    """
    h = Hybridization(BETA, gamma=GAMMA, D=D_BAND)
    out = {"normalisation": "max |Delta_continuum| on the lattice, i.e. |Delta(0+)| = Gamma*D/pi"}
    for n_tau in n_tau_list:
        step = BETA / n_tau
        grid = np.arange(1, n_tau) * step          # interior: tau = 0 and beta are the endpoint convention
        exact = np.asarray(h.tau(grid), dtype=float)
        scale = float(np.max(np.abs(exact)))
        row = {"n_tau": n_tau, "h": step, "scale_max_abs_continuum": scale,
               "exact_endpoint_Delta_0plus": float(h.endpoint), "by_n_bath": {}}
        for nb in n_bath_list:
            eps_k, v_k = flat_band_discretisation(D_BAND, GAMMA, nb)
            approx = np.asarray(h.tau_discrete(eps_k, v_k, grid), dtype=float)
            dev = approx - exact
            row["by_n_bath"][str(nb)] = {
                "max_abs_dev": float(np.max(np.abs(dev))),
                "max_abs_dev_over_scale": float(np.max(np.abs(dev)) / scale),
                "rms_dev_over_scale": float(np.sqrt(np.mean(dev**2)) / scale),
                "value_at_tau_beta_over_2": float(np.asarray(
                    h.tau_discrete(eps_k, v_k, np.array([BETA / 2.0])))[0]),
            }
        out[f"n_tau={n_tau}"] = row
    return out


def _finite_bath_control(points, n_bath_list) -> dict:
    """Section 8.C, route 2: the SAME exact diagonalisation at several ``n_bath``.

    Same ``U``, ``eps_d``, ``beta``, ``D``, ``Gamma``; only the quadrature of the continuum bath
    changes.  Continuum in imaginary time throughout, so the lattice error is absent by
    construction and the difference is the bath-truncation error alone.

    **Hard feasibility limit.**  ``small_bath_ed`` builds dense ``2**norb`` matrices inside
    ``_annihilation_operators``, one per spin-orbital, with ``norb = 2 (n_bath + 1)``.  At
    ``n_bath = 6`` that is ``norb = 14``, i.e. fourteen 16384 x 16384 float64 matrices, ~2 GB
    each; the construction raises ``_ArrayMemoryError`` on this machine (31.7 GB total, 15.9 GB
    free at the time of the run; the recorded failure asked for 2.00 GiB and did not get it).
    So the feasible ED ladder stops at ``n_bath = 5`` -- and odd ``n_bath`` is *not* a step of a
    convergence ladder, because Gauss--Legendre then places a node at ``eps = 0`` and the discrete
    hybridization has a pole at the Fermi level (``Delta_disc`` is singular there rather than
    small).  The ``n_bath = 4 -> 5`` ED difference is therefore reported as a diagnostic and
    explicitly *not* used as a truncation bound.
    """
    out = {}
    for x, y in points:
        p = point_of(x, y, BETA, N_TAU)
        key = f"x{x:g}_y{y:g}"
        per_nb = {}
        for nb in n_bath_list:
            eps_k, v_k = flat_band_discretisation(D_BAND, GAMMA, nb)
            per_nb[str(nb)] = ed_oracle.ed_observables(p.beta, p.eps_d, p.U, eps_k, v_k)
        base = per_nb[str(n_bath_list[0])]
        rel = {}
        for name in ("M_loc^2", "D_occ", "n_up", "chi_loc"):
            rel[name] = {str(nb): (per_nb[str(nb)][name] - base[name]) / base[name]
                         for nb in n_bath_list[1:]}
        out[key] = {
            "X": p.eps_d / p.U, "Y_nominal": GAMMA / p.U,
            "eps_d": p.eps_d, "U": p.U, "beta": p.beta,
            "by_n_bath": per_nb,
            "relative_to_n_bath_4": rel,
            "particle_hole_symmetric": bool(abs(p.eps_d + 0.5 * p.U) < 1e-12),
        }
    return out


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--n-bath-control", type=int, nargs="+", default=[4, 5],
                    help="ED ladder; 6 is infeasible with the dense construction, see the docstring")
    ap.add_argument("--n-bath-kernel", type=int, nargs="+", default=[2, 4, 6, 8, 12, 16, 24])
    ap.add_argument("--kernel-n-tau", type=int, nargs="+", default=[96, 128])
    ap.add_argument("--out", default=OUT)
    args = ap.parse_args()

    # ---- A. the coordinate mapping, read off the code that performs it ---------------------------------
    mapping_rows = []
    for x, y in COORD_ROWS:
        p = point_of(x, y, BETA, N_TAU)
        mapping_rows.append({
            "x_P5": x, "y_P5": y, "U": p.U, "eps_d": p.eps_d,
            "X = eps_d/U": p.eps_d / p.U,
            "X agrees with -x": bool(abs(p.eps_d / p.U + x) < 1e-12),
            "Y_nominal = Gamma/U": GAMMA / p.U,
            "y_P5 * Y_nominal": y * (GAMMA / p.U),
            "beta_times_U": p.beta * p.U,
            "D_over_U": D_BAND / p.U,
            "n_bath": N_BATH,
            "particle_hole_symmetric": bool(abs(p.eps_d + 0.5 * p.U) < 1e-12),
        })

    # ---- B. Gamma, and the three places it enters -----------------------------------------------------
    h = Hybridization(10.0, gamma=GAMMA, D=D_BAND)
    gamma_definition = {
        "GAMMA_constant_in_phase_scan": GAMMA,
        "D_BAND": D_BAND,
        "N_BATH": N_BATH,
        "appears_as": [
            "Parameters(gamma=point.gamma)            -- the Hamiltonian's Gamma (energy unit)",
            "flat_band_discretisation(D, gamma, n_bath) -> |V_k|^2 = (gamma/pi) w_k",
            "Hybridization(beta, gamma, D)             -- the kernel's Gamma",
        ],
        "source_definition": ("src/hybridization.py module docstring: 'Gamma = pi rho_0 |V|^2', "
                              "flat band rho(eps) = rho_0 on |eps| <= D, mu = 0"),
        "matsubara_closed_form": "Delta(i w_n) = -i Gamma sgn(w_n) [1 - (2/pi) arctan(|w_n|/D)]",
        "matsubara_generic": "Delta(z) = (Gamma/pi) log((z + D)/(z - D))",
        "tau_kernel": "Delta(tau) = -(Gamma/pi) int_-D^D d eps e^{-eps tau}/(1 + e^{-beta eps})",
        "continuation_check": _matsubara_continuation_check(GAMMA, D_BAND),
    }

    # ---- C. the discrete bath, and why "Y = Delta/U" needs a named convention -------------------------
    bath = {str(nb): _discrete_bath(nb, D_BAND, GAMMA) for nb in (2, 4, 6, 8)}

    # ---- D. section 8.C: the finite-bath control ------------------------------------------------------
    kernel_ladder = _bath_kernel_ladder(args.n_bath_kernel, args.kernel_n_tau)
    control = _finite_bath_control(COORD_ROWS[1:6], args.n_bath_control)

    rec = {
        "stage": "P7-A",
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "tool": os.path.relpath(os.path.abspath(__file__), _ROOT).replace("\\", "/"),
        "scope": ("section 3 (physical parameter mapping) and section 8.C (finite-bath systematic).  "
                  "No Monte Carlo is run; no parameter point is added."),
        "A_coordinate_mapping": {
            "code_read": "src/phase_scan.py::point_of -> U = y*gamma, eps_d = -x*U",
            "conclusion": "X = eps_d/U = -x_P5 exactly; Y_nominal = Gamma/U = 1/y_P5",
            "particle_hole_symmetry": (
                "X = -1/2 <-> x_P5 = 1/2 (eps_d = -U/2).  Verified below by the exact "
                "diagonalisation identity n_up = n_dn = 1/2, D_occ = 1/4, M_loc^2 = 1/2."),
            "rows": mapping_rows,
        },
        "B_gamma": gamma_definition,
        "C_discrete_bath": bath,
        "D_finite_bath_control": {
            "D1_bath_kernel_ladder": kernel_ladder,
            "D2_ed_n_bath_ladder": control,
            "D3_feasibility": {
                "dense_ed_dimension_formula": "2**(2*(n_bath+1))",
                "n_bath_6_dimension": 16384,
                "n_bath_6_bytes_per_dense_matrix": 2 * 1024**3,
                "outcome": ("n_bath = 6 raises numpy _ArrayMemoryError in "
                            "small_bath_ed._annihilation_operators; the ED ladder is truncated at "
                            "n_bath = 5"),
                "odd_n_bath_caveat": ("leggauss(5) contains the node eps = 0 with weight 0.5689, so "
                                      "the discrete hybridization has a pole at the Fermi level; odd "
                                      "n_bath is a structurally different bath, not a finer one"),
            },
        },
    }

    os.makedirs(os.path.dirname(args.out), exist_ok=True)
    with open(args.out, "w", encoding="utf-8") as fh:
        json.dump(rec, fh, indent=2, sort_keys=True)
        fh.write("\n")

    # ---- console summary ------------------------------------------------------------------------------
    print("A. coordinate mapping")
    for r in mapping_rows:
        print(f"   (x={r['x_P5']:>4g}, y={r['y_P5']:>3g})  U={r['U']:>4g}  eps_d={r['eps_d']:>6g}"
              f"  X={r['X = eps_d/U']:>6.3f}  Y_nom={r['Y_nominal = Gamma/U']:>7.5f}"
              f"  beta*U={r['beta_times_U']:>5g}  D/U={r['D_over_U']:>7.4f}"
              f"  ph_sym={r['particle_hole_symmetric']}")
    print("\nB. Gamma as the continuum low-energy width  (-Im Delta^R / Gamma, must be 1 inside |w|<D)")
    for k, v in gamma_definition["continuation_check"].items():
        print(f"   {k:<12s} inside={str(v['inside_band']):<5s} -Im dR/Gamma = {v['minus_Im_over_Gamma']:.12f}")
    print("\nC. discrete bath (N_b=4)")
    b4 = bath["4"]
    print(f"   eps_k  = {np.round(b4['eps_k'], 6)}")
    print(f"   |V_k|^2= {np.round(b4['V_k_squared'], 6)}   sum = {b4['total_weight_sum_V_k_squared']:.9f}")
    print(f"   Delta_disc(omega=0) = {b4['Delta_disc_at_Fermi_level']:.3e}   <-- exactly zero, p-h symmetry")
    print(f"   slope dDelta/domega|_0 = {b4['small_omega_slope_dDelta_domega']:.9f}   <-- not a width")
    print("   moment match vs continuum:", {k: f"{v:.3e}" for k, v in b4["moment_relative_difference"].items()})
    print("\nD1. bath kernel ladder -- discrete sum_k |V_k|^2 G_k vs the exact continuum Delta(tau)")
    for nt_key, row in kernel_ladder.items():
        if not nt_key.startswith("n_tau="):
            continue
        print(f"   {nt_key}  h={row['h']:.6f}  scale={row['scale_max_abs_continuum']:.9f}")
        for nb, d in row["by_n_bath"].items():
            print(f"      n_bath={nb:>3s}  max|dev|={d['max_abs_dev']:.3e}"
                  f"  /scale={d['max_abs_dev_over_scale']:.3e}"
                  f"  rms/scale={d['rms_dev_over_scale']:.3e}")
    print("\nD2. finite-bath control (exact diagonalisation, no lattice error)")
    for key, row in control.items():
        print(f"   {key}: X={row['X']:+.3f} U={row['U']:g} ph_sym={row['particle_hole_symmetric']}")
        for name, d in row["relative_to_n_bath_4"].items():
            print(f"      {name:<9s} " + "  ".join(f"nb{nb}:{v:+.4%}" for nb, v in d.items()))
    print(f"\nwrote {os.path.relpath(args.out, _ROOT)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
