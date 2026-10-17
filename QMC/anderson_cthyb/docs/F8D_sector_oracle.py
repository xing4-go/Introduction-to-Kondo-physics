"""F8-D independent oracle: spin-resolved hybridisation expansion coefficients.

Purpose
-------
F7's oracle used a *one-level* bath, for which the correlator is a pure exponential and the
determinant route never got exercised (F7 §4, "the oracle's known defect").  This oracle fixes
that AND resolves the spin sectors the F8-D order asks for:

    (k_up, k_dn) = (1,0), (0,1)          at order 2
    (k_up, k_dn) = (2,0), (0,2), (1,1)   at order 4

Two non-degenerate bath levels, a spinful impurity with U > 0, and **two independent
couplings** L_up, L_dn, so the sector (k_up, k_dn) is the coefficient of L_up**(2k_up) *
L_dn**(2k_dn) in Z(L_up, L_dn)/Z(0).

Two routes, sharing no combinatorial logic:

  (A) ED.  Exact diagonalisation of the 6-orbital Fock space (1 impurity + 2 bath levels, x2
      spins, dim 64); coefficients by least squares in (L_up**2, L_dn**2).

  (B) Config-space Dyson integral.  The kink-resolved stick-breaking quadrature of F7 (verified
      there to ten digits), extended to spins and to a two-level kernel, with the derived
      prefactor

          (1/(2k)!) * C(2k, 2k_up) * C(2k_up, k_up) * C(2k_dn, k_dn) = 1/(k_up! k_up! k_dn! k_dn!)

      i.e. **no residual 1/k!**.  The alternative reading (a residual per-spin 1/k!) is computed
      and printed alongside, so both numbers are on the record.

Self-contained: imports nothing from src/, and reuses no combinatorial logic from it.
"""
from __future__ import annotations

from itertools import permutations
from math import comb, factorial

import numpy as np

BETA = 2.0
EPS_D = -0.5
U_INT = 1.2
EPS_C = np.array([-0.7, 0.6])          # two non-degenerate bath levels
V_K = np.array([0.4, 0.3])
SPINS = (0, 1)                         # 0 = up, 1 = down


# ------------------------------------------------------------------ ED on the full Fock space
# orbital order: d_up, d_dn, c_{0,up}, c_{0,dn}, c_{1,up}, c_{1,dn}
N_ORB = 2 + 2 * len(EPS_C)
DIM = 1 << N_ORB


def orb(spin: int, level: int | None = None) -> int:
    return spin if level is None else 2 + 2 * level + spin


def annihilation(bit: int) -> np.ndarray:
    M = np.zeros((DIM, DIM))
    for s in range(DIM):
        if s & (1 << bit):
            sign = -1.0 if bin(s >> (bit + 1)).count("1") % 2 else 1.0
            M[s ^ (1 << bit), s] = sign
    return M


_C = {(spin, lev): annihilation(orb(spin, lev)) for spin in SPINS
      for lev in range(len(EPS_C))}
_D = {spin: annihilation(orb(spin)) for spin in SPINS}

_H0 = np.zeros(DIM)
for s in range(DIM):
    e = 0.0
    for spin in SPINS:
        e += EPS_D * ((s >> orb(spin)) & 1)
        for lev in range(len(EPS_C)):
            e += EPS_C[lev] * ((s >> orb(spin, lev)) & 1)
    if ((s >> orb(0)) & 1) and ((s >> orb(1)) & 1):
        e += U_INT
    _H0[s] = e

_O = {}
for spin in SPINS:                              # O_sigma = sum_j V_j (c^dag d + d^dag c)
    acc = np.zeros((DIM, DIM))
    for lev in range(len(EPS_C)):
        acc += V_K[lev] * (_C[(spin, lev)].T @ _D[spin] + _D[spin].T @ _C[(spin, lev)])
    _O[spin] = acc


def z_ed(lam_up: float, lam_dn: float) -> float:
    H = np.diag(_H0) + lam_up * _O[0] + lam_dn * _O[1]
    return float(np.exp(-BETA * np.linalg.eigvalsh(H)).sum())


def ed_coefficients(lam_max: float = 0.2, npts: int = 9) -> tuple:
    """c[(a,b)] = coefficient of L_up**a L_dn**b, by least squares in (L**2)."""
    z0 = z_ed(0.0, 0.0)
    grid = np.linspace(0.0, lam_max, npts)
    powers = [(a, b) for a in (0, 2, 4) for b in (0, 2, 4)]
    rows, rhs = [], []
    for lu in grid:
        for ld in grid:
            rows.append([lu**a * ld**b for a, b in powers])
            rhs.append(z_ed(lu, ld) / z0)
    A = np.array(rows)
    coef, *_ = np.linalg.lstsq(A, np.array(rhs), rcond=None)
    resid = float(np.max(np.abs(A @ coef - np.array(rhs))))
    return {p: float(v) for p, v in zip(powers, coef)}, resid


# ------------------------------------------------------------------ bath kernel (antiperiodic)
def bath_gf(eps: float, tau: np.ndarray) -> np.ndarray:
    """g(tau) = -<T c(tau) c^dag(0)>_0, antiperiodic; valid for |tau| < beta.

        tau > 0 : -(1-f) exp(-eps*tau)
        tau < 0 :        f  exp(-eps*tau)

    Both branches are explicit.  Reducing tau mod beta and multiplying by f unconditionally is
    WRONG for tau < 0 -- that defect (a spurious factor exp(beta*eps)) is what made the earlier
    F8-A discriminator fail to converge, and it is not repeated here.
    """
    tau = np.asarray(tau, dtype=float)
    f = 1.0 / (1.0 + np.exp(BETA * eps))
    pref = np.where(tau >= 0.0, -(1.0 - f), f)
    return pref * np.exp(-eps * tau)


def delta(tau: np.ndarray) -> np.ndarray:
    return sum(V_K[j] ** 2 * bath_gf(EPS_C[j], tau) for j in range(len(EPS_C)))


def closed_form_k1() -> float:
    """Exact (1,0) coefficient: int du (beta-|u|) exp(-eps_d L) Delta(u), with L = u for u > 0
    and u + beta for u < 0, split at the antiperiodic jump of Delta.

    This is a third route, independent of both the ED fit and the quadrature, and it anchors
    the (1,0) row of the table absolutely rather than relatively.
    """
    from scipy.integrate import quad
    f_pos = lambda u: (BETA - u) * np.exp(-EPS_D * u) * float(delta(np.array([u]))[0])
    f_neg = lambda u: (BETA + u) * np.exp(-EPS_D * (u + BETA)) * float(delta(np.array([u]))[0])
    return quad(f_neg, -BETA, 0.0, limit=200)[0] + quad(f_pos, 0.0, BETA, limit=200)[0]


# ------------------------------------------------------------------ integrand (vectorised)
def _spin_factors(times: np.ndarray, cols_a: list, cols_b: list):
    """(A, L, det) for one spin, over the whole point axis.

    A: creation times (P,k); L: length of the segment opened at each creation, i.e. the cyclic
    distance to the next annihilation; det: det[Delta(beta_j - alpha_i)].
    """
    # Canonicalise the labelling before forming the determinant.  The T-product of these
    # bosonic bilinears is symmetric under exchanging two creation (or two annihilation)
    # slots, but det flips sign on a row/column swap -- so an unsorted labelling makes the
    # integrand antisymmetric and the cube integral cancels permutation-by-permutation to
    # exactly zero.  Sorting is the canonical choice; its SIGN is validated against ED below.
    A = np.sort(times[:, cols_a], axis=1)
    B = np.sort(times[:, cols_b], axis=1)
    D = (B[:, None, :] - A[:, :, None]) % BETA
    D = np.where(D < 1e-13, BETA, D)                 # skip coincident kinks (measure zero)
    L = D.min(axis=2)
    M = delta(B[:, None, :] - A[:, :, None])
    return A, L, np.linalg.det(M)


def _occupied(A: np.ndarray, L: np.ndarray, tau: np.ndarray) -> np.ndarray:
    d = (tau[:, None, :] - A[:, :, None]) % BETA
    return (d < L[:, :, None]).any(axis=1)


def integrand(times: np.ndarray, kinds: list) -> np.ndarray:
    """<T prod_i O_{kinds[i]}(times[i])>_0 * (atomic trace), spinful two-level model.

    kinds[i] = (type, spin), type in {"A" (c^dag d), "B" (c d^dag)}.
    Weight = exp(-eps_d (L_up + L_dn) - U * overlap) * det_up * det_dn.
    """
    npts = times.shape[0]
    cols = {s: {"A": [], "B": []} for s in SPINS}
    for i, (typ, spin) in enumerate(kinds):
        cols[spin][typ].append(i)

    fac, L_tot, det = {}, np.zeros(npts), np.ones(npts)
    for spin in SPINS:
        ca, cb = cols[spin]["A"], cols[spin]["B"]
        if len(ca) != len(cb):
            raise ValueError("unbalanced kinks in sector")
        if not ca:
            fac[spin] = None
            continue
        fac[spin] = _spin_factors(times, ca, cb)
        L_tot += fac[spin][1].sum(axis=1)
        det *= fac[spin][2]

    # arcs delimited by the kink times; both spins' occupations are constant on each arc
    ts = np.sort(times, axis=1)
    arcs_len = np.diff(np.concatenate([ts, ts[:, :1] + BETA], axis=1), axis=1)
    mid = ts + 0.5 * arcs_len
    if fac[0] is None or fac[1] is None:
        overlap = np.zeros(npts)
    else:
        occ0 = _occupied(fac[0][0], fac[0][1], mid)
        occ1 = _occupied(fac[1][0], fac[1][1], mid)
        overlap = ((occ0 & occ1) * arcs_len).sum(axis=1)

    return np.exp(-EPS_D * L_tot - U_INT * overlap) * det


def full_region_integral(kinds: list, n_nodes: int) -> float:
    """int_{[0,beta]^n} integrand, kink-resolved stick-breaking over all n! slot orderings.

    For each ordering the ordered gaps are drawn with the exact Jacobian, so every point of the
    cube is covered exactly once.  A plain tensor grid on this integrand is the "kink signature"
    that drifts and never converges (F7 §4).
    """
    n = len(kinds)
    u, w = np.polynomial.legendre.leggauss(n_nodes)
    u, w = 0.5 * (u + 1.0), 0.5 * w
    U = np.meshgrid(*([u] * n), indexing="ij")
    W = np.ones(U[0].shape)
    for wg in np.meshgrid(*([w] * n), indexing="ij"):
        W = W * wg
    us = [g.ravel() for g in U]
    wts = W.ravel()
    total = 0.0
    for perm in permutations(range(n)):
        remaining = np.ones_like(us[0])
        gaps = []
        for j in range(n):
            gaps.append(BETA * remaining * us[j])
            remaining = remaining * (1.0 - us[j])
        gaps.append(BETA * remaining)
        jac = np.ones_like(us[0])
        for j in range(n):
            jac = jac * BETA * (1.0 - us[j]) ** (n - 1 - j)
        times = np.empty((us[0].size, n))
        acc = np.zeros_like(us[0])
        for j in range(n):
            times[:, perm[j]] = acc + gaps[j]
            acc = acc + gaps[j]
        total += float(np.sum(wts * jac * integrand(times, kinds)))
    return total


def config_coefficient(k_up: int, k_dn: int, n_nodes: int, residual_factorial: bool = False) -> float:
    """(1/(2k)!) C(2k,2k_up) C(2k_up,k_up) C(2k_dn,k_dn) * integral  [= 1/(k_up!^2 k_dn!^2)].

    residual_factorial=True divides by k_up! k_dn! on top -- the ALTERNATIVE reading, printed for
    contrast only.  Its k=2 ratio is what distinguishes the two conventions.
    """
    n_ev = 2 * (k_up + k_dn)
    kinds = [("A", 0)] * k_up + [("B", 0)] * k_up + [("A", 1)] * k_dn + [("B", 1)] * k_dn
    pref = comb(n_ev, 2 * k_up) * comb(2 * k_up, k_up) * comb(2 * k_dn, k_dn) / factorial(n_ev)
    if residual_factorial:
        pref /= factorial(k_up) * factorial(k_dn)
    return pref * full_region_integral(kinds, n_nodes)


def main() -> None:
    print("=" * 88)
    print("F8-D sector oracle -- spin-resolved hybridisation coefficients, two-level bath")
    print(f"  eps_d={EPS_D}  U={U_INT}  eps_c={list(EPS_C)}  V={list(V_K)}  beta={BETA}")
    print("=" * 88, flush=True)
    c, resid = ed_coefficients()
    print(f"  ED fit residual {resid:.3e}")
    print(f"  (1,0) closed form (third route, absolute anchor) = {closed_form_k1():+.15e}")
    print()
    print("  sector |   ED exact        config route      ratio       (with residual 1/k!)")
    worst = 0.0
    for ku, kd in [(1, 0), (0, 1), (2, 0), (0, 2), (1, 1)]:
        exact = c[(2 * ku, 2 * kd)]
        got = config_coefficient(ku, kd, 12)
        alt = config_coefficient(ku, kd, 12, residual_factorial=True)
        ratio = got / exact
        worst = max(worst, abs(ratio - 1.0))
        print(f"  ({ku},{kd})  | {exact:+.10e}  {got:+.10e}  {ratio:.8f}   {alt:+.10e}", flush=True)
    print()
    print("  node independence, config route:")
    for ku, kd in [(1, 0), (2, 0), (1, 1)]:
        exact = c[(2 * ku, 2 * kd)]
        line = f"    ({ku},{kd})"
        for m in (8, 10, 12, 14):
            line += f"  m={m}: {config_coefficient(ku, kd, m) / exact:.8f}"
        print(line, flush=True)
    print()
    print(f"  worst |ratio - 1| = {worst:.3e}")
    print("  ratio 1.0 supports 'no residual 1/k!'; 0.5 at k=2 would support the residual reading.")


if __name__ == "__main__":
    main()
