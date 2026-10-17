"""Scratch 2: is _chain right?  Is the stick-breaking measure right?"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from F8E_oracle_repair import toy_model, toy_exact, BETA  # noqa: E402

toy = toy_model()
E, V, Z0 = toy.H0, toy.V[0], toy.Z0

# --- 1. _chain on a single ordered pair vs the direct matrix product
t = np.array([[0.3, 1.1]])
got = toy._chain(t, [0, 0])[0]


def direct(t1, t2):
    V1 = np.diag(np.exp(t1 * E)) @ V @ np.diag(np.exp(-t1 * E))
    V2 = np.diag(np.exp(t2 * E)) @ V @ np.diag(np.exp(-t2 * E))
    return np.trace(np.diag(np.exp(-BETA * E)) @ V1 @ V2)


print(f"_chain  {got:+.14e}")
print(f"direct  {direct(0.3, 1.1):+.14e}   diff {abs(got-direct(0.3,1.1)):.2e}")

# --- 2. one stick-breaking permutation alone, vs a fine brute force of the simplex
m = 2
n = 40
u1, w1 = np.polynomial.legendre.leggauss(n)[0], np.polynomial.legendre.leggauss(n)[1]
u, w = 0.5 * (u1 + 1), 0.5 * w1
U0, U1 = np.meshgrid(u, u, indexing="ij")
t1 = BETA * U0
t2 = BETA * U0 + BETA * U1 * (1 - U0)
jac = BETA * (1 - U0) ** 1 * BETA * (1 - U1) ** 0
val = np.zeros_like(t1)
for a in range(n):
    for b in range(n):
        val[a, b] = toy._chain(np.array([[t1[a, b], t2[a, b]]]), [0, 0])[0]
W0, W1 = np.meshgrid(w, w, indexing="ij")
simplex = float(np.sum(W0 * W1 * jac * val))
print(f"route3-style simplex  {simplex:+.12e}")

# brute simplex, exact (no kink): parametrise by (t1, s) with s in [0, beta-t1]
acc2 = 0.0
for a in range(n):
    for b in range(n):
        s_ = (BETA - t1[a, b]) * U1[a, b]          # s in [0, beta-t1]
        tt2 = t1[a, b] + s_
        jac2 = (BETA - t1[a, b])                   # dt2 = (beta-t1) ds
        acc2 += W0[a, b] * W1[a, b] * jac2 * toy._chain(
            np.array([[t1[a, b], tt2]]), [0, 0])[0]
print(f"brute simplex (clean) {acc2:+.12e}")
print(f"exact c2              {toy_exact():+.12e}")
print(f"2*brute simplex       {2*acc2:+.12e}")
print(f"route3/brute          {toy.route3([0, 0], n_nodes=10)/acc2:.8f}")
