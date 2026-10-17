"""P3-R §5, empirical form: which distribution does the *running* chain actually produce?

``P3R_target_id.py`` settles this analytically -- it audits detailed balance against four
candidate targets and finds the sampler exactly stationary for ``(w/k!) h**(2k)``.  That is a
statement about the transition matrix.  This script checks the same claim about the chain's
*output*, which is the thing the P4 observables are actually computed from, and it is the check
that decides whether the P4 BLOCKED verdict was correct.

The three candidates differ by the measure factors that a Riemann sum over lattice configurations
introduces:

    A:  pi ∝ w                    (bare Boltzmann weight; what ``P4_repro_blocked.py`` compares to)
    B:  pi ∝ w * h**(2k)          (Riemann sum of  int w)
    C:  pi ∝ (w/k!) * h**(2k)     (what the detailed-balance audit says the chain targets)

Whichever candidate the measured histogram reproduces is the distribution the chain samples; the
question of which candidate is the *correct discretisation of the continuum model* is separate and
is the subject of ``P3R_lattice_limit.py``.  Conflating the two is exactly the error that produced
the withdrawn P4 verdict.

    python -I docs/P3R_sampler_target.py
"""

from __future__ import annotations

import itertools
import sys

import numpy as np

sys.path.insert(0, "src")

from determinant import det_with_sign, hybridization_matrix
from local_weight import WeightModel
from model import Parameters
from sampler import Sampler, lattice_kernel
from segments import Configuration, SpinConfig
from small_bath_ed import flat_band_discretisation
from statistics import estimate
from updates import Grid, UniformLength

BETA, D, GAMMA, EPS_D, U, N_B, N_TAU = 5.0, 10.0, 1.0, -1.0, 2.0, 4, 6
AMPLITUDE = 2.0 * BETA / N_TAU
H = BETA / N_TAU
SEED = 5
N_THERM, N_MEAS = 3000, 40000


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


def per_spin_tables(lk, n_tau, beta):
    """``(length, logdet, sign, k, bits)`` for all ``2**n_tau`` binary occupation strings."""
    n = 1 << n_tau
    h = beta / n_tau
    length = np.zeros(n)
    logdet = np.zeros(n)
    sgn = np.ones(n)
    kmask = np.zeros(n, dtype=int)
    bits = np.zeros((n, n_tau), dtype=np.int8)
    for m in range(n):
        sec = spin_from_mask(m, n_tau, beta)
        bits[m] = [(m >> i) & 1 for i in range(n_tau)]
        length[m] = sec.total_length
        kmask[m] = sec.k
        if sec.k:
            ld, sg = det_with_sign(hybridization_matrix(lk, sec.starts, sec.unwrapped_ends()))
            logdet[m] = ld
            sgn[m] = sg
    return length, logdet, sgn, kmask, bits


def main() -> int:
    from math import lgamma

    n = 1 << N_TAU
    params = Parameters(eps_d=EPS_D, U=U, beta=BETA, gamma=GAMMA, D=D)
    lk = lattice_kernel(discrete_kernel(BETA), BETA, N_TAU)
    model = WeightModel(params, lk, lk)

    # ---- self-check: the mask bookkeeping used everywhere below must round-trip
    bad = [m for m in range(n) if mask_of(spin_from_mask(m, N_TAU, BETA), N_TAU, BETA) != m]
    if bad:
        raise SystemExit(f"mask round-trip FAILED for {bad} -- visit counts would be meaningless")
    print(f"mask round-trip: all {n} masks OK")

    length, logdet, sgn, kmask, bits = per_spin_tables(lk, N_TAU, BETA)
    overlap = H * (bits.astype(np.float64) @ bits.astype(np.float64).T)
    logw = (-EPS_D * (length[:, None] + length[None, :])
            - U * overlap + logdet[:, None] + logdet[None, :])
    sign_w = sgn[:, None] * sgn[None, :]
    w = sign_w * np.exp(logw)
    print(f"sign of every weight is +1: {bool(np.all(sign_w > 0))}")

    kk = kmask[:, None] + kmask[None, :]
    kf = np.array([[np.exp(lgamma(a + 1) + lgamma(b + 1)) for b in kmask] for a in kmask])
    cands = {
        "A: w              ": w,
        "B: w * h**(2k)    ": w * H ** (2 * kk),
        "C: (w/k!) * h**(2k)": w * H ** (2 * kk) / kf,
    }
    cands = {k: v / v.sum() for k, v in cands.items()}

    docc = (overlap / BETA).ravel()
    nup = np.repeat(length / BETA, n)
    exact = {k: (float(p.ravel() @ nup), float(p.ravel() @ docc)) for k, p in cands.items()}

    # cross-check the vectorised route against the sampler's own weight, config by config
    worst = 0.0
    for mu, nu in itertools.product(range(n), repeat=2):
        c = Configuration(BETA, spin_from_mask(mu, N_TAU, BETA), spin_from_mask(nu, N_TAU, BETA))
        worst = max(worst, abs(model.weight(c) - w[mu, nu]) / max(abs(model.weight(c)), 1e-300))
    print(f"vectorised weight vs WeightModel.weight: max relative difference {worst:.3e}\n")

    # ---- the running chain
    chain = Sampler(model, Grid(BETA, N_TAU), UniformLength(BETA, N_TAU), AMPLITUDE,
                    seed=SEED, p_complement=1.0).run(
        n_therm=N_THERM, n_meas=N_MEAS, measure_every=1, keep_configs=True)
    d_s = estimate(chain.double_occupancy())
    n_s = estimate(chain.occupation("up"))

    index = {(a, b): a * n + b for a, b in itertools.product(range(n), repeat=2)}
    visits = np.bincount(
        [index[(mask_of(c.spin("up"), N_TAU, BETA), mask_of(c.spin("dn"), N_TAU, BETA))]
         for c in chain.configs],
        minlength=n * n,
    )
    p_samp = visits / visits.sum()

    print(f"chain: seed={SEED}, n_therm={N_THERM}, n_meas={N_MEAS}, p_complement=1.0")
    print(f"  visited {int(np.count_nonzero(visits))} / {n * n} configurations")
    print(f"  sampled n_up = {n_s.value:.6f}+-{n_s.error:.6f}   "
          f"D_occ = {d_s.value:.6f}+-{d_s.error:.6f}\n")

    print(f"{'candidate':>22} {'n_up':>10} {'D_occ':>10} | {'max|dp|':>10} {'sum|dp|':>10} "
          f"| {'D_occ dev':>12}")
    print("-" * 88)
    for name, p in cands.items():
        dp = p_samp - p.ravel()
        dev = (d_s.value - exact[name][1]) / d_s.error
        print(f"{name:>22} {exact[name][0]:10.6f} {exact[name][1]:10.6f} | "
              f"{np.abs(dp).max():10.3e} {np.abs(dp).sum():10.3e} | {dev:+9.2f} sigma")
    print("-" * 88)
    print(f"{'sampler (measured)':>22} {n_s.value:10.6f} {d_s.value:10.6f}")

    print("\nThe candidate whose histogram and D_occ the chain reproduces is the distribution it")
    print("actually samples.  This says nothing about which candidate is physically correct.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
