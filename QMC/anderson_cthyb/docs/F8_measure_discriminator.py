"""F8-A discriminator: does the lattice configuration sum carry a residual 1/k! ?

Both readings agree that the continuum partition function is a sum of integrals over the
*physical* configuration domain (a set of k segments), and both agree on the weights w(C).
They differ only in the volume that one lattice configuration represents:

    B:  Z = sum_C w(C) * h**(2k)          (each config owns volume h**(2k))
    C:  Z = sum_C w(C) * h**(2k) / k!     (each config owns volume h**(2k)/k!, i.e. the
                                           quotient measure of an *unordered* set of segments)

Since ``A_{2k} * Z_loc = sum_C integral_physical[w]`` for the exact model, and the lattice sum
approximates that integral, the dimensionless ratio

    R(k) = S_k / (S_1 * h**(2k-2))      with  S_k = sum over k-sector configs of w(C)

must approach ``(A_4/A_2)`` under B and ``(A_4/A_2)/2`` under C for k = 2.  The leading O(h)
corrections largely cancel in the ratio, so this discriminates without needing the absolute
sum to converge -- which is what defeated the P3-R partition test.

Nothing here touches src/: the ED Hamiltonian, the bath Green's function and the determinant
are all built locally.
"""
from __future__ import annotations

import itertools

import numpy as np

BETA = 2.0
EPS_D = -0.5
EPS_C = np.array([-0.7, 0.6])
V_K = np.array([0.4, 0.3])
N_ORB = 1 + len(EPS_C)


# --------------------------------------------------------------------------- ED reference
def annihilation(bit: int) -> np.ndarray:
    dim = 1 << N_ORB
    M = np.zeros((dim, dim))
    for s in range(dim):
        if s & bit:
            sign = -1.0 if bin(s >> bit.bit_length()).count("1") % 2 else 1.0
            M[s ^ bit, s] = sign
    return M


D_OP = annihilation(1 << (N_ORB - 1))          # impurity is the highest bit
C_OPS = [annihilation(1 << j) for j in range(len(EPS_C))]
DAG_D, DAG_C = D_OP.T, [c.T for c in C_OPS]

_H0 = np.zeros(1 << N_ORB)
for s in range(1 << N_ORB):
    e = EPS_D * ((s >> (N_ORB - 1)) & 1)
    for j, ec in enumerate(EPS_C):
        e += ec * ((s >> j) & 1)
    _H0[s] = e

O_A = sum(V_K[j] * (DAG_C[j] @ D_OP) for j in range(len(EPS_C)))
O_B = sum(V_K[j] * (C_OPS[j] @ DAG_D) for j in range(len(EPS_C)))


def z_exact(lam: float) -> float:
    return float(np.exp(-BETA * np.linalg.eigvalsh(np.diag(_H0) + lam * (O_A + O_B))).sum())


def exact_coefficients(lam_max: float = 0.5, npts: int = 25) -> tuple:
    """Least-squares polynomial in lam**2 -- a fit, not a finite difference."""
    z0 = z_exact(0.0)
    lam = np.linspace(0.0, lam_max, npts)
    y = np.array([z_exact(x) / z0 for x in lam])
    A = np.vstack([np.ones_like(lam), lam**2, lam**4, lam**6]).T
    coef, *_ = np.linalg.lstsq(A, y, rcond=None)
    resid = float(np.max(np.abs(A @ coef - y)))
    # Z_loc from the same H0
    z_loc = float(np.exp(-BETA * _H0[: 1 << len(EPS_C)] * 0 + 0).sum())
    z_loc = float(np.exp(-BETA * EPS_D)) + 1.0
    return float(coef[1]), float(coef[2]), resid, z_loc


# --------------------------------------------------------------------------- bath kernel
def bath_gf(eps: float, tau: np.ndarray) -> np.ndarray:
    tau = np.asarray(tau, dtype=float)
    t = tau - BETA * np.floor(tau / BETA)
    occ = 1.0 / (1.0 + np.exp(BETA * eps))
    return -np.exp(-eps * t) * occ * ((-1.0) ** np.floor(tau / BETA).astype(int))


def delta(tau: np.ndarray) -> np.ndarray:
    return sum(V_K[j] ** 2 * bath_gf(EPS_C[j], tau) for j in range(len(EPS_C)))


# --------------------------------------------------------------------------- lattice sums
def sector_sum(k: int, n_tau: int) -> float:
    """S_k = sum over all k-segment configurations on n_tau sites of w(C)."""
    h = BETA / n_tau
    total = 0.0
    for sites in itertools.combinations(range(n_tau), 2 * k):
        t = np.array([s * h for s in sites])
        for pattern in (0, 1):
            # occupied runs (t[p], t[p+1]), (t[p+2], t[p+3]), ... with indices mod 2k, so the
            # second phase's last run wraps the circle.
            idx_s = [(pattern + 2 * i) % (2 * k) for i in range(k)]
            idx_e = [(pattern + 2 * i + 1) % (2 * k) for i in range(k)]
            starts = np.array([t[i] for i in idx_s])
            ends = np.array([t[i] for i in idx_e])
            # O_B = c d^dag sits at a segment START, O_A = c^dag d at its END, and the Wick
            # argument is (bath annihilation) - (bath creation) = start - end = -L.
            alpha, beta_t = ends, starts
            length = float(np.sum((ends - starts) % BETA))
            mat = np.empty((k, k))
            for i in range(k):
                for j in range(k):
                    mat[i, j] = delta(beta_t[j] - alpha[i])
            # The V_j**2 already sit inside Delta, and each segment contributes one
            # creation/annihilation pair, so the weight is exp(-eps_d L) * det[Delta].
            det = float(np.linalg.det(mat))
            total += np.exp(-EPS_D * length) * det
    return total


def main() -> None:
    A2, A4, resid, z_loc = exact_coefficients()
    print("=" * 78)
    print("F8-A discriminator -- residual 1/k! in the lattice configuration sum")
    print("=" * 78)
    print(f"  exact A_2 = {A2:+.12e}   A_4 = {A4:+.12e}   (fit resid {resid:.2e})")
    print(f"  A_4/A_2   = {A4/A2:+.12e}   -> B predicts this, C predicts half")
    print()
    print("  n_tau |   S_1         S_2         R = S_2/(S_1 h^2) |  R/(A_4/A_2)")
    for n_tau in (6, 8, 10, 12, 16, 20, 24, 32):
        h = BETA / n_tau
        s1 = sector_sum(1, n_tau)
        s2 = sector_sum(2, n_tau)
        r = s2 / (s1 * h**2)
        print(f"  {n_tau:5d} | {s1:+.6e} {s2:+.6e}  {r:+.8f}      {r/(A4/A2):.6f}")
    print()
    print("  ratio -> 1.000000 means B (no residual 1/k!);  -> 0.5 means C.")


if __name__ == "__main__":
    main()
