"""P3-R: per-expansion-order breakdown of the lattice partition sum.

``P3R_partition_test.py`` found that all three lattice weightings *diverge* with ``n_tau`` rather
than converging to the exact scalar ``T = Z_full/(Z_bath Z_at)``.  A smooth divergence is a
different symptom from a measure-factor error (which would be an ``O(1)`` offset), so before
reading anything into B vs C the divergence itself has to be located.  This script splits the sum
by expansion order ``k = k_up + k_dn`` so the first offending sector is visible.

Two further checks are included because ``P3R_partition_test.py``'s U=0 cross-check was wrong:

* the non-interacting partition function must come from the eigenvalues of the **hybridised**
  ``(N_b+1) x (N_b+1)`` single-particle matrix, not from the bare ``eps_k`` and ``eps_d``;
* the atomic limit (``V_k = 0``) must give ``T = 1`` and a lattice sum of exactly 1, since
  ``det M = 0`` for every ``k >= 1``.

    python -I docs/P3R_partition_by_k.py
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


def discrete_kernel(beta, eps_k, V_k):
    def kern(t):
        t = np.asarray(t, dtype=float)
        n = np.floor(t / beta)
        x = t - n * beta
        val = np.zeros_like(x)
        for e, v in zip(eps_k, V_k):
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

    # --- sanity: the non-interacting Z from the *hybridised* single-particle spectrum
    sp = np.zeros((N_B + 1, N_B + 1))
    sp[:N_B, :N_B] = np.diag(eps_k)
    sp[N_B, N_B] = EPS_D
    sp[:N_B, N_B] = v_k
    sp[N_B, :N_B] = v_k
    eig = np.linalg.eigvalsh(sp)
    z_sp = float(np.prod(1.0 + np.exp(-BETA * eig)) ** 2)
    ham0 = Hamiltonian(EPS_D, 0.0, eps_k, v_k)
    z_ed0 = float(np.exp(EDResult(ham0, BETA).logZ))
    print("non-interacting consistency (U=0):")
    print(f"    Z from hybridised single-particle spectrum = {z_sp:.12e}")
    print(f"    Z from ED of the many-body H(U=0)          = {z_ed0:.12e}")
    print(f"    ratio = {z_ed0 / z_sp:.12f}   (must be 1)\n")

    # --- atomic limit: V = 0 must give T = 1 and a lattice sum of exactly 1
    ham = Hamiltonian(EPS_D, U, eps_k, v_k)
    ed = EDResult(ham, BETA)
    z_full = float(np.exp(ed.logZ))
    z_bath = float(np.prod((1.0 + np.exp(-BETA * eps_k)) ** 2))
    z_at = 1.0 + 2.0 * np.exp(-BETA * EPS_D) + np.exp(-BETA * (2.0 * EPS_D + U))
    target = z_full / (z_bath * z_at)
    print(f"target T = Z_full/(Z_bath Z_at) = {target:.9e}")
    print(f"    Z_full={z_full:.9e}  Z_bath={z_bath:.9e}  Z_at={z_at:.9e}\n")

    kern0 = discrete_kernel(BETA, eps_k, v_k)

    for label, ntaus in (("U = 2 (physical point)", (4, 5, 6, 7, 8)),
                         ("U = 0 (Gaussian cross-check)", (4, 6, 8))):
        uu = U if label.startswith("U = 2") else 0.0
        e_ed = EDResult(Hamiltonian(EPS_D, uu, eps_k, v_k), BETA)
        zf = float(np.exp(e_ed.logZ))
        zat = 1.0 + 2.0 * np.exp(-BETA * EPS_D) + np.exp(-BETA * (2.0 * EPS_D + uu))
        tt = zf / (z_bath * zat)
        print(f"=== {label}   (T = {tt:.9e}) ===")
        print(f"{'n_tau':>5} {'k':>2} {'#configs':>9} {'sum w h^2k':>14} {'sum (w/k!)h^2k':>16} "
              f"{'B_k/T':>9}")
        for n_tau in ntaus:
            h = BETA / n_tau
            ms = 1 << n_tau
            lk = lattice_kernel(kern0, BETA, n_tau)
            length = np.zeros(ms)
            logdet = np.zeros(ms)
            kk1 = np.zeros(ms, dtype=int)
            bits = np.zeros((ms, n_tau), dtype=np.int8)
            for m in range(ms):
                sec, b = sector_from_mask(m, n_tau, BETA)
                bits[m] = b
                length[m] = sec.total_length
                kk1[m] = sec.k
                if sec.k:
                    ld, sg = det_with_sign(
                        hybridization_matrix(lk, sec.starts, sec.unwrapped_ends()))
                    logdet[m] = ld
                    if sg <= 0:
                        raise SystemExit(f"negative weight at n_tau={n_tau}")
            overlap = h * (bits.astype(np.float64) @ bits.astype(np.float64).T)
            logw = (-EPS_D * (length[:, None] + length[None, :])
                    - uu * overlap + logdet[:, None] + logdet[None, :])
            w = np.exp(logw)
            kk = kk1[:, None] + kk1[None, :]
            kf = np.exp(np.array([[lgamma(a + 1) + lgamma(b + 1) for b in kk1] for a in kk1]))
            wb = w * h ** (2.0 * kk)
            wc = wb / kf
            for k in range(0, n_tau + 1):
                sel = kk == k
                nsel = int(sel.sum())
                if nsel == 0:
                    continue
                sb = float(wb[sel].sum())
                sc = float(wc[sel].sum())
                print(f"{n_tau:5d} {k:2d} {nsel:9d} {sb:14.6e} {sc:16.6e} {sb / tt:9.2e}")
            print(f"{'':5} {'tot':>2} {'':9} {float(wb.sum()):14.6e} {float(wc.sum()):16.6e} "
                  f"{float(wb.sum()) / tt:9.2e}")
            print()
        print()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
