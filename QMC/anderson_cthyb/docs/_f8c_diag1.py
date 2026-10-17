"""F8-C diagnostic 1 -- why does the chain's sector histogram not match the exact lattice measure?

Steps 1-3 of the section 9 protocol: reproduce deterministically, find the first divergent
intermediate quantity, and separate mathematical / numerical / statistical causes.

Both sides are the same lattice and the same ``log_weight``, so there are only three candidate
explanations and they are distinguishable by construction:

  H1  the chain is not equilibrated (insertions too rare to build the high-k configurations that
      dominate the lattice sum) -- a *statistical/ergodic* cause;
  H2  the chain's stationary distribution is not ``w`` because some proposal density is
      inconsistent -- a *mathematical* cause, which detailed balance would have to be blind to;
  H3  my sector label or enumeration does not correspond to the chain's configurations.

The discriminator between H1 and H2 is sweep count: H1 improves without bound as sweeps grow,
H2 does not move.  Everything here is small and fast on purpose.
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

N_TAU = 6
BETA = L.BETA


def main() -> None:
    model = L.build_model(N_TAU)
    S, total, S_c, total_c = L.exact_lattice_sectors(model, N_TAU)
    print(f"n_tau = {N_TAU}, h = {BETA / N_TAU}")
    print(f"  sum_C w(C) = {total:.10e}    sum_C w/k! = {total_c:.10e}")
    print()

    ks = sorted(S)
    print("  exact lattice measure, marginal over k_up and over k_dn:")
    ku_marg: dict = {}
    kd_marg: dict = {}
    for (a, b), v in S.items():
        ku_marg[a] = ku_marg.get(a, 0.0) + v
        kd_marg[b] = kd_marg.get(b, 0.0) + v
    print("    k :", "  ".join(f"{k:>10d}" for k in sorted(ku_marg)))
    print("    P :", "  ".join(f"{ku_marg[k] / total:10.3e}" for k in sorted(ku_marg)))
    print(f"    <k_up> = {sum(k * v for k, v in ku_marg.items()) / total:.4f}")
    print()
    print("  exact P(sector) for the largest sectors:")
    for k in sorted(S, key=lambda k: -S[k])[:10]:
        print(f"    {str(k):>8}  S={S[k]:14.6e}  P={S[k] / total:12.6e}")
    print()

    grid, lengths = Grid(BETA, N_TAU), UniformLength(BETA, N_TAU)
    print(f"  {'therm':>8} {'meas':>9} | {'<k_up>':>8} {'P(0,0)':>10} {'P(1,0)':>10} "
          f"{'P(1,1)':>10} {'P(2,0)':>10} | {'acc M1':>8} {'acc M2':>8} {'acc M3':>8}")
    for n_therm, n_meas in ((2000, 20000), (20000, 200000), (200000, 1000000)):
        sampler = Sampler(model, grid, lengths, L.SHIFT_AMPLITUDE,
                          seed=L.SEED0 + N_TAU, p_complement=L.P_COMPLEMENT)
        chain = sampler.run(n_therm=n_therm, n_meas=n_meas, measure_every=1)
        ku, kd = chain.k_up, chain.k_dn
        n = ku.size
        #: ``chain.accept`` is keyed by ``(move.name, spin)`` with ``(attempted, proposed,
        #: accepted)``; the first draft of this script guessed flat string keys and printed nan.
        #: Pool over spins per move so the printed rate is ``sum accepted / sum proposed``.
        pooled: dict = {}
        for (name, _spin), (att, prop, acc_n) in chain.accept.items():
            t = pooled.setdefault(name, [0, 0, 0])
            t[0] += att
            t[1] += prop
            t[2] += acc_n
        acc = {m: (v[2] / v[1] if v[1] else float("nan")) for m, v in pooled.items()}
        print(f"  {n_therm:8d} {n_meas:9d} | {ku.mean():8.4f} "
              f"{np.mean((ku == 0) & (kd == 0)):10.3e} {np.mean((ku == 1) & (kd == 0)):10.3e} "
              f"{np.mean((ku == 1) & (kd == 1)):10.3e} {np.mean((ku == 2) & (kd == 0)):10.3e} | "
              + " ".join(f"{acc.get(m, float('nan')):8.4f}"
                         for m in ("insert_remove", "shift", "complement", "pair_complement")))
    print()
    print("  exact, for comparison:")
    print(f"  {'exact':>8} {'':>9} | {sum(k * v for k, v in ku_marg.items()) / total:8.4f} "
          f"{S[(0, 0)] / total:10.3e} {S[(1, 0)] / total:10.3e} {S[(1, 1)] / total:10.3e} "
          f"{S[(2, 0)] / total:10.3e}")


if __name__ == "__main__":
    main()
