"""Scratch: isolate route-3 (many-body Dyson) against a brute-force cube integral."""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from F8E_oracle_repair import toy_model, toy_exact, BETA  # noqa: E402

toy = toy_model()
E, V, Z0 = toy.H0, toy.V[0], toy.Z0
print("Z0 =", Z0, " exact c2 =", toy_exact())


def Vt(t):
    d = np.exp(np.outer(t, E))
    return d[:, :, None] * V[None, :, :] * np.exp(np.outer(-t, E))[:, None, :]


def brute(n=400):
    """(1/2) int_{cube} Tr[e^{-bH0} T V(t1)V(t2)]/Z0 by ordered split at t1=t2."""
    u = np.polynomial.legendre.leggauss(n)[0]
    u, w = 0.5 * (u + 1) * BETA, 0.5 * np.polynomial.legendre.leggauss(n)[1] * BETA
    T1, T2 = np.meshgrid(u, u, indexing="ij")
    W1, W2 = np.meshgrid(w, w, indexing="ij")
    acc = 0.0
    for a in range(n):
        for b in range(n):
            t1, t2 = T1[a, b], T2[a, b]
            V1, V2 = Vt(np.array([t1]))[0], Vt(np.array([t2]))[0]
            if t1 > t2:
                prod = V1 @ V2
            else:
                prod = V2 @ V1
            rho = np.diag(np.exp(-BETA * E))
            acc += W1[a, b] * W2[a, b] * np.trace(rho @ prod)
    return 0.5 * acc / Z0


print("brute cube  =", brute(300))
print("route3 m=8  =", toy.route3([0, 0], n_nodes=8))
print("route3 m=12 =", toy.route3([0, 0], n_nodes=12))

# what does each piece look like?  int over t1>t2 only
def half(n=300):
    u = np.polynomial.legendre.leggauss(n)[0]
    u, w = 0.5 * (u + 1) * BETA, 0.5 * np.polynomial.legendre.leggauss(n)[1] * BETA
    acc = 0.0
    rho = np.diag(np.exp(-BETA * E))
    for a in range(n):
        for b in range(n):
            if u[a] <= u[b]:
                continue
            V1, V2 = Vt(np.array([u[a]]))[0], Vt(np.array([u[b]]))[0]
            acc += w[a] * w[b] * np.trace(rho @ (V1 @ V2))
    return acc / Z0


print("int_{t1>t2} (should be c2, since symmetric) =", half(300))
