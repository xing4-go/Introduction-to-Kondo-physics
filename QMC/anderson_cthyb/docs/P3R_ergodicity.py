"""P3-R §4, empirical form: is the chain actually confined to 625 configurations?

``P3R_graph_analysis.py`` builds the composed sweep matrix *by enumeration* and finds a single
strongly connected component containing all 4096 states, with ~20% of all entries strictly
positive.  A chain with that transition matrix cannot visit only 625 states in 40000 sweeps unless
acceptance is negligible somewhere.  This script measures, on the running chain:

  1. the per-move acceptance rates, which the transition matrix alone does not reveal;
  2. the growth of the visited set with sweeps -- a closed class plateaus, slow mixing keeps rising;
  3. the union of visited sets over independent chains started from *different* configurations.
     If a state outside the 625 is reachable at all, some start will find it.

The last is the decisive one: a closed communicating class is closed from every starting point,
whereas a slowly-mixing chain is not.

    python -I docs/P3R_ergodicity.py
"""

from __future__ import annotations

import itertools
import sys

import numpy as np

sys.path.insert(0, "src")

from local_weight import WeightModel
from model import Parameters
from sampler import Sampler, lattice_kernel
from segments import Configuration, SpinConfig
from small_bath_ed import flat_band_discretisation
from updates import Grid, UniformLength

BETA, D, GAMMA, EPS_D, U, N_B, N_TAU = 5.0, 10.0, 1.0, -1.0, 2.0, 4, 6
AMPLITUDE = 2.0 * BETA / N_TAU
H = BETA / N_TAU
N = 1 << N_TAU


def discrete_kernel(beta):
    eps_k, V_k = flat_band_discretisation(D, GAMMA, N_B)

    def kern(t):
        t = np.asarray(t, dtype=float)
        n = np.floor(t / beta)
        x = t - n * beta
        val = np.zeros_like(x)
        for e, v in zip(eps_k, V_k):
            val += v * v * (-np.exp(-e * x - np.logaddexp(0.0, -beta * e)))
        return np.where(np.mod(n, 2.0) == 0.0, 1.0, -1.0) * val

    return kern


def spin_from_mask(mask: int, n_tau: int, beta: float) -> SpinConfig:
    bits = [(mask >> i) & 1 for i in range(n_tau)]
    if all(b == 0 for b in bits):
        return SpinConfig.empty(beta)
    if all(b == 1 for b in bits):
        return SpinConfig.occupied(beta)
    h = beta / n_tau
    starts, lengths = [], []
    for i in range(n_tau):
        if bits[i] == 1 and bits[i - 1] == 0:
            j = i
            while bits[j % n_tau] == 1 and (j - i) < n_tau:
                j += 1
            starts.append(i * h)
            lengths.append((j - i) * h)
    return SpinConfig.from_segments(beta, starts, lengths)


def mask_of(spin: SpinConfig, n_tau: int, beta: float) -> int:
    if spin.k == 0:
        return (1 << n_tau) - 1 if spin.is_full else 0
    h = beta / n_tau
    out = 0
    for s, l in zip(spin.starts, spin.lengths):
        i0, cnt = int(round(s / h)), int(round(l / h))
        for j in range(cnt):
            out |= 1 << ((i0 + j) % n_tau)
    return out


def states_of(chain):
    return {mask_of(c.spin("up"), N_TAU, BETA) * N + mask_of(c.spin("dn"), N_TAU, BETA)
            for c in chain.configs}


def main() -> int:
    params = Parameters(eps_d=EPS_D, U=U, beta=BETA, gamma=GAMMA, D=D)
    lk = lattice_kernel(discrete_kernel(BETA), BETA, N_TAU)
    model = WeightModel(params, lk, lk)

    def build(seed, initial=None):
        return Sampler(model, Grid(BETA, N_TAU), UniformLength(BETA, N_TAU), AMPLITUDE,
                       seed=seed, p_complement=1.0, initial=initial)

    # ---- 1. acceptance rates and visited-set growth
    chain = build(5).run(n_therm=3000, n_meas=40000, measure_every=1, keep_configs=True)
    print(f"§4.1  acceptance rates (seed 5, n_therm=3000, n_meas=40000, p_complement=1.0)")
    print(f"      {'move':>14} {'spin':>5} {'attempted':>10} {'proposed':>10} {'accepted':>10} "
          f"{'void':>10} {'rate':>9}")
    for (name, spin), d in chain.acceptance_rates().items():
        print(f"      {name:>14} {spin:>5} {d['attempted']:>10d} {d['proposed']:>10d} "
              f"{d['accepted']:>10d} {d['void']:>10d} {d['rate']:>9.4f}")

    seen, marks = set(), []
    for i, c in enumerate(chain.configs, start=1):
        seen.add(mask_of(c.spin("up"), N_TAU, BETA) * N + mask_of(c.spin("dn"), N_TAU, BETA))
        if i % 5000 == 0:
            marks.append((i, len(seen)))
    print("\n§4.2  visited-set growth (a closed class plateaus; slow mixing keeps climbing)")
    print("      " + "  ".join(f"{i}:{n}" for i, n in marks))
    base = seen
    print(f"      visited at end: {len(base)} / {N * N}")

    # ---- 2. multi-start union: a closed class is closed from every start
    print("\n§4.3  independent chains from different initial configurations (5000 sweeps each)")
    union = set(base)
    starts = [(0, 0), (63, 0), (0, 63), (63, 63), (21, 42), (42, 21), (7, 56), (56, 7)]
    for s, (a, b) in enumerate(starts):
        init = Configuration(BETA, spin_from_mask(a, N_TAU, BETA), spin_from_mask(b, N_TAU, BETA))
        ch = build(100 + s, initial=init).run(n_therm=0, n_meas=5000, measure_every=1,
                                              keep_configs=True)
        got = states_of(ch)
        union |= got
        print(f"      start (up={a:2d}, dn={b:2d}): visited {len(got):4d}, "
              f"new outside the seed run: {len(got - base):4d}")

    print(f"\n      union over all starts: {len(union)} / {N * N}")
    print(f"      states never seen anywhere: {N * N - len(union)}")
    print("\nA state outside the seed run's set that some other start reaches proves the set is not")
    print("a closed communicating class, and the 625 is then a mixing/occupancy effect.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
