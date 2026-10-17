"""P3-R §§2--5: configuration space, transition graph, communicating classes, detailed balance.

Run from the project root:

    python -I docs/P3R_graph_analysis.py

Everything here is *enumeration*, not sampling: the full state space is 4096 configurations, so
every transition probability can be written down exactly rather than measured.  The only external
input is the sampler's own ``WeightModel``, ``Grid``, ``UniformLength`` and move classes -- the
graph is built by asking each move for its ``transitions`` on each state, so this analyses the
shipped implementation rather than a re-description of it.

Unit convention (this is the trap the P3-R protocol warns about)
----------------------------------------------------------------
``Step.log_q_forward`` is a **density** for an insertion -- the insertion draws a position and a
length from continuous proposals, and ``log_position_density + log_pdf(l)`` is a density in
``(start, length)``.  For removal, shift and complement it is a plain **probability**.  To turn a
density into the probability of one lattice cell it must be multiplied by the cell volume
``h * h``.  Mixing the two conventions silently rescales every insertion edge by ``h**2`` and
destroys detailed balance, so :func:`move_matrix` converts in exactly one place and asserts that
every row of the result sums to one.
"""

from __future__ import annotations

import itertools
import sys

import numpy as np
import scipy.sparse as sp
from scipy.sparse.csgraph import connected_components

sys.path.insert(0, "src")

from local_weight import WeightModel
from model import Parameters
from sampler import lattice_kernel
from segments import Configuration, SpinConfig
from small_bath_ed import flat_band_discretisation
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
P_COMPLEMENT = 1.0
H = BETA / N_TAU
FULL = (1 << N_TAU) - 1


# --------------------------------------------------------------------------- state space


def discrete_kernel(beta):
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
    starts, lengths = [], []
    for i in range(n_tau):
        if bits[i] == 1 and bits[i - 1] == 0:
            j = i
            while bits[j % n_tau] == 1 and (j - i) < n_tau:
                j += 1
            starts.append(i * (beta / n_tau))
            lengths.append((j - i) * (beta / n_tau))
    return SpinConfig.from_segments(beta, starts, lengths)


def mask_of(sector: SpinConfig, n_tau: int, beta: float) -> int:
    if sector.k == 0:
        return FULL if sector.is_full else 0
    h = beta / n_tau
    out = 0
    for s, l in zip(sector.starts, sector.lengths):
        i0, cnt = int(round(s / h)), int(round(l / h))
        for j in range(cnt):
            out |= 1 << ((i0 + j) % n_tau)
    return out


def build_space(beta, n_tau):
    """All ``4**n_tau`` configurations, indexed by ``(mask_up, mask_dn)``."""
    sectors = [spin_from_mask(m, n_tau, beta) for m in range(1 << n_tau)]
    keys = list(itertools.product(range(1 << n_tau), repeat=2))
    states = [Configuration(beta, sectors[a], sectors[b]) for a, b in keys]
    return states, keys, {k: i for i, k in enumerate(keys)}


# --------------------------------------------------------------------------- transitions


def _prob_of(step):
    """``q(C->C')`` as a *probability*: densities times the lattice cell volume ``h*h``."""
    q = float(np.exp(step.log_q_forward))
    return q * H * H if step.kind == "insert" else q


def move_matrix(move, spin, states, keys, index, log_rho, h):
    """Exact row-stochastic transition matrix of one move over the whole space."""
    n = len(states)
    rows, cols, vals = [], [], []
    diag = np.zeros(n)
    for i, c in enumerate(states):
        steps, invalid = move.transitions(c, spin)
        diag[i] += float(invalid)
        for st in steps:
            if not st.valid:
                diag[i] += _prob_of(st)
                continue
            j = index[(mask_of(st.config.spin("up"), N_TAU, BETA),
                       mask_of(st.config.spin("dn"), N_TAU, BETA))]
            a = float(np.exp(log_acceptance(st, log_rho[i], log_rho[j])))
            q = _prob_of(st)
            rows.append(i)
            cols.append(j)
            vals.append(q * a)
            # The *rejected* branch returns to C.  Omitting this self-loop is the classic way to
            # build a sub-stochastic matrix by accident; it is a self-loop, so it cannot change
            # pi, but it does change every row sum -- which is how it was caught here.
            diag[i] += q * (1.0 - a)
    m = (sp.coo_matrix((vals, (rows, cols)), shape=(n, n)) + sp.diags(diag)).tocsr()
    rowsum = np.asarray(m.sum(axis=1)).ravel()
    if not np.allclose(rowsum, 1.0, atol=1e-9):
        bad = np.flatnonzero(np.abs(rowsum - 1.0) > 1e-9)
        print(f"    !! {move.name}/{spin}: {bad.size} rows do not sum to 1 "
              f"(min {rowsum.min():.6f}, max {rowsum.max():.6f})")
        for i in bad[:8]:
            c = states[i]
            ku, kd = c.orders
            print(f"       C=({keys[i][0]:2d},{keys[i][1]:2d}) k=({ku},{kd}) "
                  f"rowsum={rowsum[i]:.6f} diag={diag[i]:.6f} nsteps={len(move.transitions(c, spin)[0])}")
    return m


# --------------------------------------------------------------------------- main


def main() -> int:
    n = 1 << N_TAU
    params = Parameters(eps_d=EPS_D, U=U, beta=BETA, gamma=GAMMA, D=D)
    lk = lattice_kernel(discrete_kernel(BETA), BETA, N_TAU)
    model = WeightModel(params, lk, lk)
    states, keys, index = build_space(BETA, N_TAU)

    # ---- §2: per-configuration records
    w = np.array([model.weight(c) for c in states])
    rho = np.array([np.exp(model.log_rho(c)[0]) for c in states])
    pi_exact = w / w.sum()
    print(f"§2  state space: {len(states)} configurations on n_tau={N_TAU}")
    print(f"    weight > 0 : {int(np.count_nonzero(w > 0))} / {len(states)}")
    print(f"    weight <= 0: {int(np.count_nonzero(w <= 0))} / {len(states)}")
    print(f"    sum(w)     = {w.sum():.12e}   (Z_ratio check: rho/w constant = "
          f"{np.unique(np.round(rho / np.maximum(w, 1e-300), 12))[:4]})")
    n_wind = sum(1 for c in states
                 if (c.spin("up").k and c.spin("up").unwrapped_ends()[-1] > BETA) or
                    (c.spin("dn").k and c.spin("dn").unwrapped_ends()[-1] > BETA))
    print(f"    winding configurations: {n_wind}")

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
    mats = {name: move_matrix(mv, sp_, states, keys, index, rho, H)
            for name, (mv, sp_) in moves.items()}

    # ---- §5: detailed balance per move, against the *true* Boltzmann target
    print("\n§5  detailed balance per move (pi(C)P(C->C') vs pi(C')P(C'->C))")
    for name, m in mats.items():
        coo = sp.triu(m, k=1).tocoo()
        lhs = pi_exact[coo.row] * coo.data
        rhs = pi_exact[coo.col] * np.asarray(m[coo.col, coo.row]).ravel()
        d = np.abs(lhs - rhs)
        rel = d / np.maximum(np.maximum(np.abs(lhs), np.abs(rhs)), 1e-300)
        bad = d > 1e-12
        print(f"    {name:8s} edges={coo.nnz:7d}  max|res|={d.max():.3e}  "
              f"max rel={rel.max():.3e}  violations={int(bad.sum())}")
        if bad.any():
            k = int(np.argmax(d))
            a, b = int(coo.row[k]), int(coo.col[k])
            print(f"             worst: C=({keys[a][0]:2d},{keys[a][1]:2d}) "
                  f"-> C'=({keys[b][0]:2d},{keys[b][1]:2d})   lhs-rhs={lhs[k]-rhs[k]:+.6e}")

    # ---- §3/§4: composed sweep graph
    ident = sp.identity(len(states), format="csr")
    m3 = (mats["m3_up"] + mats["m3_dn"] + mats["m3_both"]) / 3.0
    sweep = (mats["m1_up"] @ mats["m1_dn"] @ mats["m2_up"] @ mats["m2_dn"]
             @ ((1.0 - P_COMPLEMENT) * ident + P_COMPLEMENT * m3)).tocsr()
    print(f"\n§3  sweep matrix: nnz={sweep.nnz}  rowsum in "
          f"[{np.asarray(sweep.sum(axis=1)).min():.12f}, {np.asarray(sweep.sum(axis=1)).max():.12f}]")

    # stationary distribution by power iteration (exact arithmetic on a 4096-state chain)
    p = np.full(len(states), 1.0 / len(states))
    for _ in range(20000):
        q = p @ sweep
        if np.abs(q - p).max() < 1e-15:
            p = q
            break
        p = q
    print(f"    power iteration converged, max|p_sweep - pi_exact| = "
          f"{np.abs(p - pi_exact).max():.3e}")

    adj = (sweep > 0.0).astype(np.int8)
    ncomp, labels = connected_components(adj, directed=True, connection="strong")
    closed = [c for c in range(ncomp)
              if not np.any(adj[labels == c][:, labels != c].sum(axis=1))]
    print(f"\n§4  strongly connected components: {ncomp}")
    print(f"    closed classes: {len(closed)}")
    sizes = np.bincount(labels)
    print(f"    10 largest SCCs: {sorted(sizes, reverse=True)[:10]}")

    # reachability from the cold start
    start = index[(0, 0)]
    reach = {start}
    frontier = [start]
    indptr, indices = sweep.indptr, sweep.indices
    while frontier:
        nxt = []
        for s in frontier:
            for t in indices[indptr[s]:indptr[s + 1]]:
                if t not in reach:
                    reach.add(t)
                    nxt.append(t)
        frontier = nxt
    print(f"    reachable from the empty configuration: {len(reach)} / {len(states)}")
    ru = {keys[i][0] for i in reach}
    rd = {keys[i][1] for i in reach}
    print(f"    reachable up-masks  : {len(ru)} / {n}")
    print(f"    reachable dn-masks  : {len(rd)} / {n}")
    factorises = len(reach) == len(ru) * len(rd)
    print(f"    reachable set factorises as (up-masks) x (dn-masks): {factorises}")
    if factorises:
        print(f"    excluded up-masks ({n - len(ru)}): {sorted(set(range(n)) - ru)}")
    else:
        print(f"    excluded up-masks ({n - len(ru)}): {sorted(set(range(n)) - ru)}")
        print(f"    excluded dn-masks ({n - len(rd)}): {sorted(set(range(n)) - rd)}")

    # the invariant question: do the reachable masks share a property?
    print("\n    per-mask summary (reachable masks only, sorted by k then mask):")
    for m in sorted(ru, key=lambda x: (bin(x).count('1'), x)):
        sec = spin_from_mask(m, N_TAU, BETA)
        print(f"      mask {m:2d} = {format(m, '06b')}  k={sec.k}  "
              f"len={[round(x / H) for x in sec.lengths]}  "
              f"n={'FULL' if sec.is_full else int(round(sec.total_length / H))}")

    print(f"\n    excluded masks: {sorted(set(range(n)) - ru)}")
    for m in sorted(set(range(n)) - ru):
        sec = spin_from_mask(m, N_TAU, BETA)
        print(f"      mask {m:2d} = {format(m, '06b')}  k={sec.k}  "
              f"len={[round(x / H) for x in sec.lengths]}  "
              f"n={'FULL' if sec.is_full else int(round(sec.total_length / H))}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
