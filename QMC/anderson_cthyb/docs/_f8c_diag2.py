"""F8-C diagnostic 2 -- test the hypothesis that the lattice stationary measure is ``h^(2k) w``.

Diagnostic 1 established (a) the chain is equilibrated (10x the sweeps moved ``<k_up>`` by
0.0001) and (b) its sector frequencies track ``h^(2k) S_k``, not ``S_k``.  This diagnostic makes
that quantitative against the *exact* total ``sum_k h^(2k) S_k`` from the enumeration, and it
checks the analytic prediction for where the ``h^(2k)`` comes from.

Analytic prediction (derived in the report).  ``Grid.log_position_density`` returns the continuum
density ``1/beta`` where the lattice proposal probability is ``1/n_tau = h/beta``, and
``UniformLength.pdf`` returns the density ``1/(beta-h)`` where the probability of one lattice
length is ``1/(n_tau-1) = h/(beta-h)``.  So the *recorded* ``q_forward`` for an insertion is the
true probability divided by ``h^2``, while the recorded ``q_reverse`` (a removal, ``1/(k+1)``) is
exact.  The recorded acceptance is therefore ``h^2`` times the true Metropolis ratio, per
insertion, and the stationary distribution of the chain is

    pi(C)  ∝  rho(C) * h^(2 k(C)).

This is exactly the discretised physical measure ``w(C) ds dl`` -- the cell volume times the
weight -- so the chain is *physically correct* and the mislabelling is in ``log_rho``'s
documentation, not in the sampling.  This script tests that prediction rather than asserting it:

  * the exact ``sum_k h^(2k) S_k`` must equal ``Z/Z_bath = Z_at * sum_k c_k`` from the F8-E oracle;
  * the chain's sector frequencies must match ``h^(2k) S_k`` normalised by that total;
  * and the alternative ``pi ∝ rho = w`` must be rejected.

Nothing here is fitted, and no tolerance is chosen to make a comparison succeed.
"""

from __future__ import annotations

import os
import sys

import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))
_ROOT = os.path.dirname(_HERE)
for _p in (_ROOT, os.path.join(_ROOT, "src"), os.path.join(_ROOT, "tools"), _HERE):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import p3_reference as ref  # noqa: E402
import F8C_lattice_stationarity as L  # noqa: E402
from sampler import Sampler  # noqa: E402
from updates import Grid, UniformLength  # noqa: E402

BETA = L.BETA
SECTORS = [(0, 0), (0, 1), (1, 0), (1, 1), (2, 0), (0, 2), (2, 1), (1, 2)]


def main() -> None:
    # Z/Z_bath from the F8-E oracle ED traces: independent of the sampler and of my enumeration.
    z_over_zbath = z_over_zbath_exact() * L_Z_AT
    print("=" * 100)
    print("F8-C diagnostic 2 -- is the lattice stationary measure h^(2k) w ?")
    print("=" * 100)
    print(f"  F8-E oracle (ED traces): Z(1)/Z_0 = {z_over_zbath / L_Z_AT:.12f}, "
          f"Z_at = {L_Z_AT:.10f}  =>  Z/Z_bath = {z_over_zbath:.10f}")
    print()

    for n_tau in (6, 8):
        h = BETA / n_tau
        model = L.build_model(n_tau)
        S, total, S_c, total_c = L.exact_lattice_sectors(model, n_tau)
        tot_h = sum(S[k] * h ** (2 * (k[0] + k[1])) for k in S)
        print(f"  n_tau = {n_tau}  (h = {h:.4f})")
        print(f"    sum_C w(C)                = {total:14.6f}      (not Z/Z_bath)")
        print(f"    sum_C h^(2k) w(C)         = {tot_h:14.6f}      vs Z/Z_bath = {z_over_zbath:.6f}"
              f"   ratio {tot_h / z_over_zbath:.6f}")
        print()

        grid, lengths = Grid(BETA, n_tau), UniformLength(BETA, n_tau)
        sampler = Sampler(model, grid, lengths, L.SHIFT_AMPLITUDE,
                          seed=L.SEED0 + 7 * n_tau, p_complement=L.P_COMPLEMENT)
        chain = sampler.run(n_therm=20000, n_meas=400000, measure_every=1)
        ku, kd = chain.k_up.astype(np.int64), chain.k_dn.astype(np.int64)
        print(f"    {'sector':>8} {'chain P':>14} {'h^2k S / tot':>14} {'pull':>8} "
              f"{'S / tot':>14} {'pull(w)':>9}")
        worst_h, worst_w = 0.0, 0.0
        for k in SECTORS:
            obs = np.mean((ku == k[0]) & (kd == k[1]))
            n = obs * chain.n
            sigma = np.sqrt(max(obs * (1 - obs), 1e-30) / chain.n)
            p_h = S[k] * h ** (2 * (k[0] + k[1])) / tot_h
            p_w = S[k] / total
            pull_h = (obs - p_h) / sigma
            pull_w = (obs - p_w) / sigma
            worst_h = max(worst_h, abs(pull_h))
            worst_w = max(worst_w, abs(pull_w))
            print(f"    {str(k):>8} {obs:14.6e} {p_h:14.6e} {pull_h:8.2f} "
                  f"{p_w:14.6e} {pull_w:9.2f}")
        print(f"    worst |pull|:  h^(2k)w -> {worst_h:8.2f}      w -> {worst_w:8.2f}")
        print()


def L_ORACLE_coefficients():
    """``(c, resid)`` from the F8-E oracle, plus ``sum_k c_k`` evaluated exactly.

    ``sum_k c_k = Z(lam=1)/Z_0`` is available in closed form from the ED traces, so it does not
    need the Legendre coefficient table at all -- and must not use it, since ``route1``'s
    high-order coefficients are round-off limited.  The table is returned only for the low-order
    rows this script does not actually need.
    """
    import F8E_oracle_repair as oracle
    mdl = oracle.spinful_model()
    table, resid = mdl.route1([], deg=8)
    c = {(0, 0): table[(0, 0)], (1, 0): table[(2, 0)], (0, 1): table[(0, 2)],
         (1, 1): table[(2, 2)], (2, 0): table[(4, 0)], (0, 2): table[(0, 4)]}
    return c, resid


def z_over_zbath_exact() -> float:
    """``Z(lam=1)/Z_0`` from the ED traces -- the exact normalising total, no Legendre involved."""
    import F8E_oracle_repair as oracle
    mdl = oracle.spinful_model()
    return float(mdl.Z_ed([1.0, 1.0]) / mdl.Z0)


L_Z_AT = 7.106883702953730


if __name__ == "__main__":
    main()
