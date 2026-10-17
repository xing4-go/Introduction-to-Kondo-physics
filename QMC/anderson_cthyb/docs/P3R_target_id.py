"""P3-R §5 (decisive form): which distribution does the sampler actually target?

The DB audit in ``P3R_graph_analysis.py`` used ``pi ∝ w(C)`` and reported violations on every move
except ``m3_both``.  A move-by-move violation pattern like that has two possible explanations --
broken moves, or a broken *reference* -- and they are distinguished by trying the other candidate
targets.  A correctly implemented Metropolis move satisfies detailed balance **exactly** (to
floating point) against the distribution it was constructed for, and not at all against any other.

The candidates differ by the multiplicity of a lattice configuration.  A configuration with ``k``
segments occupies a cell of volume ``h**(2k)`` in the (start, length) space of ``k`` segments, so a
Riemann sum of the continuum integral weights it by ``h**(2k)``, while a sum over lattice
configurations as bare combinatorial objects does not.  Which one the sampler targets is a
question of fact, settled here by measurement.

    python -I docs/P3R_target_id.py
"""

from __future__ import annotations

import sys

import numpy as np
import scipy.sparse as sp

sys.path.insert(0, "src")

from local_weight import WeightModel
from model import Parameters
from sampler import lattice_kernel
from segments import Configuration, SpinConfig
from updates import (
    ComplementMove,
    Grid,
    InsertRemoveMove,
    PairComplementMove,
    ShiftMove,
    UniformLength,
    log_acceptance,
)

BETA, D, GAMMA, EPS_D, U, N_B, N_TAU = 5.0, 10.0, 1.0, -1.0, 2.0, 4, 6
AMPLITUDE = 2.0 * BETA / N_TAU
H = BETA / N_TAU
FULL = (1 << N_TAU) - 1


def discrete_kernel(beta):
    from small_bath_ed import flat_band_discretisation

    eps_k, v_k = flat_band_discretisation(D, GAMMA, N_B)

    def kern(t):
        t = np.asarray(t, dtype=float)
        n = np.floor(t / beta)
        x = t - n * beta
        val = np.zeros_like(x)
        for e, v in zip(eps_k, v_k):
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


def mask_of(sector, n_tau, beta):
    if sector.k == 0:
        return FULL if sector.is_full else 0
    h = beta / n_tau
    out = 0
    for s, l in zip(sector.starts, sector.lengths):
        i0, cnt = int(round(s / h)), int(round(l / h))
        for j in range(cnt):
            out |= 1 << ((i0 + j) % n_tau)
    return out


def prob_of(step):
    q = float(np.exp(step.log_q_forward))
    return q * H * H if step.kind == "insert" else q


def main() -> int:
    import itertools
    from math import lgamma

    n = 1 << N_TAU
    params = Parameters(eps_d=EPS_D, U=U, beta=BETA, gamma=GAMMA, D=D)
    lk = lattice_kernel(discrete_kernel(BETA), BETA, N_TAU)
    model = WeightModel(params, lk, lk)
    keys = list(itertools.product(range(n), repeat=2))
    states = [Configuration(BETA, spin_from_mask(a, N_TAU, BETA), spin_from_mask(b, N_TAU, BETA))
              for a, b in keys]
    index = {k: i for i, k in enumerate(keys)}
    w = np.array([model.weight(c) for c in states])
    ku = np.array([c.orders[0] for c in states])
    kd = np.array([c.orders[1] for c in states])
    ktot = ku + kd
    rho = w / np.array([np.exp(lgamma(a + 1) + lgamma(b + 1)) for a, b in zip(ku, kd)])

    cands = {
        "w                 ": w,
        "w * h**(2k)       ": w * H ** (2 * ktot),
        "(w/k!) * h**(2k)  ": rho * H ** (2 * ktot),
        "w / k!            ": rho,
    }
    cands = {k: v / v.sum() for k, v in cands.items()}

    grid = Grid(BETA, N_TAU)
    lengths = UniformLength(BETA, N_TAU)
    moves = {
        "m1_up": (InsertRemoveMove(grid, lengths), "up"),
        "m1_dn": (InsertRemoveMove(grid, lengths), "dn"),
        "m2_up": (ShiftMove(grid, AMPLITUDE), "up"),
        "m2_dn": (ShiftMove(grid, AMPLITUDE), "dn"),
        "m3_up": (ComplementMove(), "up"),
        "m3_dn": (ComplementMove(), "dn"),
        "m3_both": (PairComplementMove(), "both"),
    }

    # transition matrices (accepted edges only are enough for the DB ratio)
    mats = {}
    for name, (mv, spn) in moves.items():
        rows, cols, vals = [], [], []
        for i, c in enumerate(states):
            for st in mv.transitions(c, spn)[0]:
                if not st.valid:
                    continue
                j = index[(mask_of(st.config.spin("up"), N_TAU, BETA),
                           mask_of(st.config.spin("dn"), N_TAU, BETA))]
                a = float(np.exp(log_acceptance(st, float(np.log(rho[i])), float(np.log(rho[j])))))
                rows.append(i)
                cols.append(j)
                vals.append(prob_of(st) * a)
        mats[name] = sp.coo_matrix((vals, (rows, cols)),
                                   shape=(len(states), len(states))).tocsr()

    print("Detailed-balance residual  max|pi(C)P(C->C') - pi(C')P(C'->C)|  per candidate target\n")
    header = "  move     " + "".join(f"{k:>20s}" for k in cands)
    print(header)
    print("  " + "-" * (len(header) - 2))
    for name, m in mats.items():
        coo = sp.triu(m, k=1).tocoo()
        back = np.asarray(m[coo.col, coo.row]).ravel()
        cells = []
        for p in cands.values():
            lhs = p[coo.row] * coo.data
            rhs = p[coo.col] * back
            cells.append(np.abs(lhs - rhs).max())
        print(f"  {name:8s} " + "".join(f"{c:20.3e}" for c in cells))

    print("\nThe target is the column whose residual is at machine precision for *every* move.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
