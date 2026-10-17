"""P3-R: which lattice weighting reproduces the exact answer as n_tau grows?

The DB audit shows the *sampler* is stationary for ``pi ∝ (w/k!) h**(2k)``.  That is a statement
about the implementation's self-consistency, not about whether that weighting is the correct
discretisation of the continuum model.  A ``1/k!`` is an O(1) relative weight between the k=0, k=1,
k=2 sectors, so it cannot be a lattice artefact: at most one of the candidates can converge to the
exact answer as ``n_tau -> inf``.

Candidates (all over unordered lattice configurations, i.e. binary strings):

    A:  pi ∝ w
    B:  pi ∝ w * h**(2k)                 -- Riemann sum of  int w  (no 1/k!)
    C:  pi ∝ (w/k!) * h**(2k)            -- Riemann sum of  (1/k!) int w ; what the sampler targets

``B`` and ``C`` are the two readings of the continuum integral
``Z_k = (1/k!) int_{labelled} w  =  sum_{unordered} w h^{2k}`` -- the ``1/k!`` cancels against the
``k!`` orderings of a labelled tuple, which is exactly the term in dispute.

The comparison target is the independent ED oracle ``small_bath_ed`` on the same 4-level bath.

    python -I docs/P3R_lattice_limit.py
"""

from __future__ import annotations

import sys

import numpy as np

sys.path.insert(0, "src")

from determinant import det_with_sign, hybridization_matrix
from model import Parameters
from sampler import lattice_kernel
from segments import SpinConfig
from small_bath_ed import EDResult, flat_band_discretisation, Hamiltonian
from updates import Grid

BETA, D, GAMMA, EPS_D, U, N_B = 5.0, 10.0, 1.0, -1.0, 2.0, 4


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


def sector_from_mask(mask: int, n_tau: int, beta: float):
    bits = np.array([(mask >> i) & 1 for i in range(n_tau)], dtype=np.int8)
    if bits.all():
        return SpinConfig.occupied(beta), bits
    if not bits.any():
        return SpinConfig.empty(beta), bits
    h = beta / n_tau
    starts, lengths = [], []
    for i in range(n_tau):
        if bits[i] and not bits[i - 1]:
            j = i
            while bits[j % n_tau] and (j - i) < n_tau:
                j += 1
            starts.append(i * h)
            lengths.append((j - i) * h)
    return SpinConfig.from_segments(beta, starts, lengths), bits


def main() -> int:
    from math import lgamma

    eps_k, v_k = flat_band_discretisation(D, GAMMA, N_B)
    ed = EDResult(Hamiltonian(EPS_D, U, eps_k, v_k), BETA)
    d_ed, n_ed = ed.double_occupancy(), ed.occupations()[0]
    print(f"ED oracle (N_b={N_B}, beta={BETA}, U={U}, eps_d={EPS_D}):")
    print(f"    n_up = {n_ed:.9f}   D_occ = {d_ed:.9f}\n")

    print(f"{'n_tau':>5} {'h':>8} | {'A: w':>10} {'B: w h^2k':>11} {'C: (w/k!)h^2k':>14} "
          f"| {'A':>10} {'B':>11} {'C':>14}")
    print(f"{'':>5} {'':>8} | {'n_up':>10} {'n_up':>11} {'n_up':>14} "
          f"| {'D_occ':>10} {'D_occ':>11} {'D_occ':>14}")
    print("-" * 96)

    kern0 = discrete_kernel(BETA)
    for n_tau in (4, 5, 6, 7, 8, 9, 10, 11, 12):
        grid = Grid(BETA, n_tau)
        h = BETA / n_tau
        lk = lattice_kernel(kern0, BETA, n_tau)
        ms = 1 << n_tau

        length = np.zeros(ms)
        logdet = np.zeros(ms)
        sgn = np.ones(ms)
        bits = np.zeros((ms, n_tau), dtype=np.int8)
        kmask = np.zeros(ms, dtype=int)
        for m in range(ms):
            sec, b = sector_from_mask(m, n_tau, BETA)
            bits[m] = b
            length[m] = sec.total_length
            kmask[m] = sec.k
            if sec.k:
                mat = hybridization_matrix(lk, sec.starts, sec.unwrapped_ends())
                # ``slogdet`` returns ``(sign, logabsdet)`` -- indexing ``[0]`` takes the *sign*,
                # which is silent and catastrophic (every sector then weighs ``exp(+-1)``).  This
                # is the same trap already recorded in ``tools/p3_reference.py``; use ``det_with_sign``
                # so there is one unpacking convention in the project.
                ld, sg = det_with_sign(mat)
                logdet[m] = ld
                sgn[m] = sg

        overlap = h * (bits.astype(np.float64) @ bits.astype(np.float64).T)
        logw = (-EPS_D * (length[:, None] + length[None, :])
                - U * overlap + logdet[:, None] + logdet[None, :])
        sign_w = sgn[:, None] * sgn[None, :]
        if np.any(sign_w < 0):
            raise SystemExit(f"negative weight at n_tau={n_tau}: the sign is not +1 everywhere")
        w = sign_w * np.exp(logw)
        kk = kmask[:, None] + kmask[None, :]
        kf = np.exp(np.array([[lgamma(a + 1) + lgamma(b + 1) for b in kmask] for a in kmask]))
        docc = overlap / BETA
        nup = length[:, None] / BETA

        out = []
        for weight in (w, w * h ** (2 * kk), w * h ** (2 * kk) / kf):
            p = weight / weight.sum()
            out.append((float(np.sum(p * nup)), float(np.sum(p * docc))))
        print(f"{n_tau:5d} {h:8.4f} | {out[0][0]:10.6f} {out[1][0]:11.6f} {out[2][0]:14.6f} "
              f"| {out[0][1]:10.6f} {out[1][1]:11.6f} {out[2][1]:14.6f}")

    print(f"\nED                                          | {n_ed:10.6f} {'':>11} {'':>14} "
          f"| {d_ed:10.6f}")
    print("\nThe column that approaches the ED row is the correct lattice model.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
