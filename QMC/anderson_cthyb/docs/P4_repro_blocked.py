"""Minimal reproducer for the P4 BLOCKED finding: the sampler does not sample its own weight.

Run from the project root:

    python -I docs/P4_repro_blocked.py

Why this is the *minimal* reproducer
------------------------------------
It mentions no exact diagonalisation, no continuum model and no physics reference of any kind.
The reference is the sampler's **own** weight function, summed exhaustively over a configuration
space small enough to enumerate (``n_tau = 6``, so ``2**6 = 64`` spin sectors per spin and
``64**2 = 4096`` configurations).  A correct Metropolis chain must reproduce that sum.  It does
not, and the failure is in the double occupancy ``<l_up_dn>/beta`` and nothing else.

Measured at ``beta = 5, D = 10, Gamma = 1, eps_d = -1, U = 2, N_b = 4``:

    exact (lattice Boltzmann sum)   n_up = 0.500000   D_occ = 0.057484
    sampler                         n_up = 0.494947   D_occ = 0.041336  (-24.8 sigma)

and the chain visits only **625 of the 4096** configurations, so it is not irreducible.

This is a *P3-core* defect.  It is not a discretisation artefact (refining ``n_tau`` to 1600 does
not remove it), not a sign problem (``<sign> = 1`` exactly), and not a short-run artefact (four
independent seeds agree, ``tau_int ~ 1`` at the particle--hole symmetric point).
"""

from __future__ import annotations

import itertools
import sys

import numpy as np

sys.path.insert(0, "src")

from model import Parameters
from local_weight import WeightModel
from sampler import Sampler, lattice_kernel
from segments import Configuration, SpinConfig
from small_bath_ed import flat_band_discretisation
from statistics import estimate
from updates import Grid, UniformLength

BETA, D, GAMMA, EPS_D, U, N_B, N_TAU = 5.0, 10.0, 1.0, -1.0, 2.0, 4, 6
AMPLITUDE = 2.0 * BETA / N_TAU  # two lattice slices; ShiftMove needs at least one


def discrete_kernel(beta):
    """The antiperiodic kernel of the *discrete* bath, wrapped as ``Hybridization.tau`` does."""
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
    """Every non-constant binary string on the circle is a valid set of arcs."""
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


def main() -> int:
    n_sectors = 1 << N_TAU
    params = Parameters(eps_d=EPS_D, U=U, beta=BETA, gamma=GAMMA, D=D)
    # The sampler's *own* kernel, so the reference below is literally the sampler's weight.
    lk = lattice_kernel(discrete_kernel(BETA), BETA, N_TAU)
    model = WeightModel(params, lk, lk)
    sectors = [spin_from_mask(m, N_TAU, BETA) for m in range(n_sectors)]

    # ---- exact: sum the sampler's own weight over the whole configuration space
    configs = [Configuration(BETA, sectors[mu], sectors[nu])
               for mu, nu in itertools.product(range(n_sectors), repeat=2)]
    weights = np.array([model.weight(c) for c in configs])
    p_exact = weights / weights.sum()
    n_exact = float(np.dot(p_exact, [c.lengths()[0] / BETA for c in configs]))
    d_exact = float(np.dot(p_exact, [c.double_occupation_length() / BETA for c in configs]))

    # ---- the sampler on the identical lattice, from the identical weight function
    chain = Sampler(
        model, Grid(BETA, N_TAU), UniformLength(BETA, N_TAU), AMPLITUDE,
        seed=5, p_complement=1.0,
    ).run(n_therm=3000, n_meas=40000, measure_every=1, keep_configs=True)
    n_s = estimate(chain.occupation("up"))
    d_s = estimate(chain.double_occupancy())

    index = {(mu, nu): i for i, (mu, nu) in enumerate(itertools.product(range(n_sectors), repeat=2))}
    visits = np.bincount(
        [index[(mask_of(c.spin("up"), N_TAU, BETA), mask_of(c.spin("dn"), N_TAU, BETA))]
         for c in chain.configs],
        minlength=len(configs),
    )
    p_samp = visits / visits.sum()

    print(f"lattice n_tau={N_TAU}: {len(configs)} configurations")
    print(f"  exact   n_up = {n_exact:.6f}          D_occ = {d_exact:.6f}")
    print(f"  sampler n_up = {n_s.value:.6f}+-{n_s.error:.6f}  "
          f"D_occ = {d_s.value:.6f}+-{d_s.error:.6f}")
    print(f"  deviation   dn = {n_s.value - n_exact:+.6f}   "
          f"dD = {d_s.value - d_exact:+.6f}  ({(d_s.value - d_exact) / d_s.error:+.1f} sigma)")
    print(f"  configurations visited: {int(np.count_nonzero(visits))} / {len(configs)}")
    worst = int(np.argmax(np.abs(p_samp - p_exact)))
    print(f"  max |p_sampler - p_exact| = {np.abs(p_samp - p_exact).max():.3e}  "
          f"at (up={worst // n_sectors:2d}, dn={worst % n_sectors:2d}): "
          f"exact {p_exact[worst]:.3e}, sampler {p_samp[worst]:.3e}")
    return 0 if abs(d_s.value - d_exact) < 5 * d_s.error else 1


if __name__ == "__main__":
    raise SystemExit(main())
