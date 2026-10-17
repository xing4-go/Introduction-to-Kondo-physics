"""P3-R: the scalar test that decides B vs C.

Every check run so far has been a *ratio* of observables on the lattice.  A ratio cancels the
overall normalisation, and -- much worse -- the k-dependent weights partly cancel against each
other, which is why a ``1/(k_up! k_dn!)`` error survives in ``D_occ`` as a shift smaller than the
``O(h)`` discretisation error.  This script removes both problems by comparing a **scalar**.

For ``N_b = 4`` the AIM lives in a ``2**10 = 1024`` dimensional Fock space, so

    Z_full = Tr e^{-beta H},     Z_bath = prod_k (1 + e^{-beta eps_k})^2,
    Z_at   = 1 + 2 e^{-beta eps_d} + e^{-beta (2 eps_d + U)}

are all *exact*, and the quantity the CT-HYB expansion computes is the pure number

    T = Z_full / (Z_bath * Z_at).

The lattice sums ``A``, ``B``, ``C`` are computed independently of the sampler and compared
against ``T``.  A scalar has no cancellation to hide behind: if the ``1/k!`` is wrong the sums
differ from ``T`` by an ``O(1)`` factor that does not shrink with ``h``, whereas a correct
measure converges to ``T`` as ``O(h)``.

Nothing here imports the sampler, and nothing here uses ``WeightModel``: the weights are rebuilt
from ``det_with_sign`` and the lattice kernel.  That is deliberate -- a test that reuses the
implementation's own weight function cannot detect an error in it.

    python -I docs/P3R_partition_test.py
"""

from __future__ import annotations

import sys

import numpy as np

sys.path.insert(0, "src")

from determinant import det_with_sign, hybridization_matrix
from sampler import lattice_kernel
from segments import SpinConfig
from small_bath_ed import EDResult, Hamiltonian, flat_band_discretisation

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
    ham = Hamiltonian(EPS_D, U, eps_k, v_k)
    ed = EDResult(ham, BETA)

    z_full = float(np.exp(ed.logZ))
    z_bath = float(np.prod((1.0 + np.exp(-BETA * eps_k)) ** 2))
    z_at = 1.0 + 2.0 * np.exp(-BETA * EPS_D) + np.exp(-BETA * (2.0 * EPS_D + U))
    target = z_full / (z_bath * z_at)

    print(f"exact scalars (N_b={N_B}, beta={BETA}, U={U}, eps_d={EPS_D}):")
    print(f"    Z_full = {z_full:.12e}")
    print(f"    Z_bath = {z_bath:.12e}")
    print(f"    Z_at   = {z_at:.12e}")
    print(f"    T = Z_full/(Z_bath Z_at) = {target:.12e}\n")
    print("U = 0 cross-check (non-interacting; exact from the single-particle spectrum):")
    ham0 = Hamiltonian(EPS_D, 0.0, eps_k, v_k)
    ed0 = EDResult(ham0, BETA)
    z_bath0 = np.prod((1.0 + np.exp(-BETA * eps_k)) ** 2)
    sp = np.concatenate([eps_k, [EPS_D]])
    z_sp = float(np.prod(1.0 + np.exp(-BETA * sp)) ** 2)
    print(f"    Z_full(U=0)   = {float(np.exp(ed0.logZ)):.12e}")
    print(f"    prod(1+e^-bh) = {z_sp:.12e}   ratio = {float(np.exp(ed0.logZ)) / z_sp:.12f}")
    print(f"    (Z_full/Z_bath)|U=0 = {float(np.exp(ed0.logZ)) / z_bath0:.12e}\n")

    kern0 = discrete_kernel(BETA)
    print(f"{'n_tau':>5} {'h':>7} | {'A: sum w':>13} {'B: sum w h^2k':>14} {'C: sum w/k! h^2k':>16} "
          f"| {'B/T':>8} {'C/T':>8}")
    print("-" * 92)

    for n_tau in range(4, 13):
        beta = BETA
        h = beta / n_tau
        ms = 1 << n_tau
        lk = lattice_kernel(kern0, beta, n_tau)

        length = np.zeros(ms)
        logdet = np.zeros(ms)
        sgn = np.ones(ms)
        bits = np.zeros((ms, n_tau), dtype=np.int8)
        kmask = np.zeros(ms, dtype=int)
        for m in range(ms):
            sec, b = sector_from_mask(m, n_tau, beta)
            bits[m] = b
            length[m] = sec.total_length
            kmask[m] = sec.k
            if sec.k:
                ld, sg = det_with_sign(
                    hybridization_matrix(lk, sec.starts, sec.unwrapped_ends())
                )
                logdet[m] = ld
                sgn[m] = sg

        if np.any(sgn <= 0):
            raise SystemExit(f"negative weight at n_tau={n_tau}")

        overlap = h * (bits.astype(np.float64) @ bits.astype(np.float64).T)
        logw = (-EPS_D * (length[:, None] + length[None, :])
                - U * overlap + logdet[:, None] + logdet[None, :])
        w = np.exp(logw)

        kk = (kmask[:, None] + kmask[None, :]).astype(np.float64)
        kf = np.exp(np.array([[lgamma(a + 1) + lgamma(b + 1) for b in kmask] for a in kmask]))

        a_sum = float(w.sum())
        b_sum = float((w * h ** (2.0 * kk)).sum())
        c_sum = float((w * h ** (2.0 * kk) / kf).sum())
        print(f"{n_tau:5d} {h:7.4f} | {a_sum:13.6e} {b_sum:14.6e} {c_sum:16.6e} "
              f"| {b_sum / target:8.4f} {c_sum / target:8.4f}")
        del w, logw, overlap, kf

    print("-" * 92)
    print(f"target T = {target:.6e}")
    print("\nThe winner's ratio tends to 1.0 as h -> 0; the loser's does not, because a 1/k! is")
    print("an O(1) relative weight between k-sectors and cannot be a lattice artefact.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
