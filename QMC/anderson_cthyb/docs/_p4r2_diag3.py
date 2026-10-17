"""P4-R2 diagnostic 3 -- converge the P4 observables to the finite-bath ED oracle.

`tests/test_f2_endpoint.py` validates the ``C_zz`` *physics* against a finite-bath ED oracle, but
its cases are both ``U = 0``.  Spec section 7 requires the P4 observables -- ``n_sigma``,
``D_occ``, ``M_loc^2``, ``chi_loc`` -- to be validated against a finite-bath ED at ``U > 0`` too,
and AGENTS.md's P4 row lists an "ED benchmark".

The comparison is not exact at finite ``n_tau``: the chain samples a *lattice* measure
(``pi ∝ h**(2k) w``, F8-C) built from a lattice-wrapped kernel, both of which are ``O(h)``
approximations to the continuum.  So the test has to extrapolate ``h -> 0``, which means the
convergence rate and its size have to be *measured* before any tolerance is chosen -- that is
what this script does.  Choosing a tolerance without this measurement would be guessing.

Both sides describe the same Hamiltonian: ``eps_k``/``V_k`` come from the one
``flat_band_discretisation`` call, the chain's kernel is ``Hybridization.tau_discrete`` on those
same levels, and the oracle is ``small_bath_ed.Hamiltonian`` on them.  Nothing here is taken
from the implementation side.
"""

from __future__ import annotations

import os
import sys

import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))
_ROOT = os.path.dirname(_HERE)
for _p in (_ROOT, os.path.join(_ROOT, "src"), _HERE):
    if _p not in sys.path:
        sys.path.insert(0, _p)

from hybridization import Hybridization  # noqa: E402
from local_weight import WeightModel  # noqa: E402
from model import Parameters  # noqa: E402
from sampler import Sampler, lattice_kernel  # noqa: E402
from small_bath_ed import Hamiltonian, flat_band_discretisation  # noqa: E402
from statistics import estimate  # noqa: E402
from updates import Grid, UniformLength  # noqa: E402

BETA = 5.0
GAMMA, D, N_B = 1.0, 2.0, 2
U = 2.0                       # U > 0: the case the existing ED oracle does not cover
EPS_D = -0.5 * U              # particle-hole symmetric
AMPLITUDE = 2.0
SEEDS = (11, 12, 13, 14)
N_THERM, N_MEAS = 2000, 20000
N_TAU_GRID = (8, 16, 32)


def main() -> None:
    eps_k, v_k = flat_band_discretisation(D, GAMMA, N_B)
    ed = Hamiltonian(EPS_D, U, eps_k, v_k).solve(BETA)
    n_up_ed, n_dn_ed = ed.occupations()
    oracle = {
        "n_up": n_up_ed,
        "D_occ": ed.double_occupancy(),
        "M_loc^2": ed.local_moment_squared(),
        "chi_loc": ed.chi_loc(),
    }
    print("=" * 100)
    print("P4-R2 diagnostic 3 -- P4 observables vs finite-bath ED, h -> 0")
    print("=" * 100)
    print(f"  beta = {BETA}, eps_d = {EPS_D}, U = {U}, Gamma = {GAMMA}, D = {D}, N_b = {N_B}")
    print(f"  bath levels eps_k = {np.array2string(eps_k, precision=6)}, "
          f"V_k = {np.array2string(v_k, precision=6)}")
    print(f"  ED oracle: n_up = {oracle['n_up']:.10f}, D_occ = {oracle['D_occ']:.10f}, "
          f"M_loc^2 = {oracle['M_loc^2']:.10f}, chi_loc = {oracle['chi_loc']:.10f}")
    print(f"  n_up - n_dn = {n_up_ed - n_dn_ed:+.3e}  (particle-hole symmetry of the oracle)")
    print()

    rows = {}
    for n_tau in N_TAU_GRID:
        hyb = Hybridization(BETA, gamma=GAMMA, D=D)
        kernel = lattice_kernel(lambda t: hyb.tau_discrete(eps_k, v_k, t), BETA, n_tau)
        model = WeightModel(Parameters(eps_d=EPS_D, U=U, beta=BETA, gamma=GAMMA, D=D),
                            kernel, kernel)
        series = {k: [] for k in ("n_up", "D_occ", "M_loc^2", "chi_loc")}
        signs = []
        for seed in SEEDS:
            ch = Sampler(model, Grid(BETA, n_tau), UniformLength(BETA, n_tau), AMPLITUDE,
                         seed=seed, p_complement=1.0).run(
                             n_therm=N_THERM, n_meas=N_MEAS, measure_every=1)
            series["n_up"].append(ch.l_up / BETA)
            series["D_occ"].append(ch.l_up_dn / BETA)
            series["M_loc^2"].append(ch.l_single / BETA)
            series["chi_loc"].append((ch.l_up - ch.l_dn) ** 2 / (4.0 * BETA))
            signs.append(ch.sign)
        if not all(np.all(s > 0) for s in signs):
            raise SystemExit("negative weight -- stop (AGENTS.md)")
        rows[n_tau] = {k: estimate(np.concatenate(v)) for k, v in series.items()}

    print(f"  {'n_tau':>6} {'h':>8}  " + "  ".join(f"{k:>22}" for k in oracle))
    for n_tau in N_TAU_GRID:
        h = BETA / n_tau
        cells = []
        for k in ("n_up", "D_occ", "M_loc^2", "chi_loc"):
            e = rows[n_tau][k]
            cells.append(f"{e.value:.8f}+-{e.error:.1e}")
        print(f"  {n_tau:>6} {h:>8.4f}  " + "  ".join(f"{c:>22}" for c in cells))
    print()
    print(f"  {'observable':>10} {'ED oracle':>14} {'h=8':>12} {'h=16':>12} {'h=32':>12} "
          f"{'linear-in-h -> 0':>18} {'pull vs ED':>11}")
    for k in ("n_up", "D_occ", "M_loc^2", "chi_loc"):
        v8, v16, v32 = (rows[n][k].value for n in N_TAU_GRID)
        #: Richardson/linear extrapolation in h using the two finest lattices.
        h16, h32 = BETA / 16, BETA / 32
        slope = (v32 - v16) / (h32 - h16)
        extrap = v32 - slope * h32
        #: error on the extrapolation from the two chain errors alone (the slope amplifies them)
        e16, e32 = rows[16][k].error, rows[32][k].error
        e_extrap = float(np.hypot(e32, (h32 / (h16 - h32)) * np.hypot(e32, e16)))
        pull = (extrap - oracle[k]) / e_extrap if e_extrap > 0 else float("nan")
        print(f"  {k:>10} {oracle[k]:>14.10f} {v8:>12.8f} {v16:>12.8f} {v32:>12.8f} "
              f"{extrap:>13.8f}+-{e_extrap:.1e} {pull:>+11.2f}")
    print()
    print("=" * 100)
    print("  Read the 'linear-in-h -> 0' column against the oracle.  If the extrapolated values")
    print("  land on the oracle within the extrapolation error, the P4 observables are validated")
    print("  against an independent finite-bath ED at U > 0, and the residual h-dependence is")
    print("  the lattice discretisation rather than a target-density error.")
    print("=" * 100)


if __name__ == "__main__":
    main()
