"""F8-E: repair the independent oracle.

Goal: settle c_(k_up,k_dn) -- the coefficient of lam_up**(2k_up) lam_dn**(2k_dn) in
Z(lam)/Z(0) -- by routes that share NO coefficient-extraction logic, and locate the F8-D
disagreement (ED fit 0.19706 vs config route 0.18527 for (1,0)).

Routes
------
 1. ED + polynomial fit   : Z via eigvalsh, coefficient by least squares in a SCALED basis
                            (x=(lam/lam_max)**2), which removes the conditioning problem that
                            the F8-D fit had.
 2. expm + Cauchy contour : Z(lam) via scipy.linalg.expm at COMPLEX lam, coefficient by a 2-D
                            trapezoid contour integral.  A matrix-exponential derivative; no
                            eigendecomposition, no fitting; spectrally exact (aliasing
                            ~ r**(2M) = 0.3**32 ~ 1e-17).
 3. many-body Dyson       : int_{[0,beta]^m} Tr[e^{-beta H0} T prod_i V_{s_i}(t_i)]/Z0 by
                            kink-resolved stick-breaking over all m! orderings.  Full 64-dim
                            Fock space: transport, U, both spins and every fermionic sign are
                            handled by explicit matrix products, with NO Wick theorem, NO
                            determinant and NO segment picture.

Toy anchor: the same three routes on a spinless 2-orbital model, where
    c_2 = exp(-beta*ebar) * beta * v**2 * sinh(beta*delta) / (delta * Z0)
is exact and is an ABSOLUTE check of the whole machinery.

Every route uses the same operators in the same basis.  Nothing is tuned to force agreement.
"""
from __future__ import annotations

from collections import Counter
from itertools import permutations
from math import comb, factorial

import numpy as np
from scipy.linalg import expm

BETA = 2.0


# --------------------------------------------------------------------------- model builder
class Model:
    """H = sum_orb eps_orb n_orb + U n_d0 n_d1 + sum_l lam_l V_l,  V_l = c^dag d + d^dag c."""

    def __init__(self, eps, ud, hyb, beta=BETA):
        """eps: dict orbital->energy ; ud: dict (i,j)->U.

        hyb: list of COUPLINGS.  Each coupling is a list of (orb_c, orb_d, V) terms and is
        summed into ONE matrix V_l = sum_j V_j (c^dag_{j} d + d^dag c_{j}).  The number of
        couplings -- not the number of bath levels -- is the number of independent lam_l, so
        this grouping is what makes the spinful (two-coupling) comparison well posed.
        """
        self.beta = beta
        self.orbitals = sorted(eps)
        self.index = {o: i for i, o in enumerate(self.orbitals)}
        self.norb = len(self.orbitals)
        self.dim = 1 << self.norb
        ann = {o: self._annihilation(self.index[o]) for o in self.orbitals}
        self.H0 = np.zeros(self.dim)
        for s in range(self.dim):
            e = 0.0
            for o in self.orbitals:
                if (s >> self.index[o]) & 1:
                    e += eps[o]
            for (i, j), u in ud.items():
                if ((s >> self.index[i]) & 1) and ((s >> self.index[j]) & 1):
                    e += u
            self.H0[s] = e
        self.V = []
        for coupling in hyb:
            M = np.zeros((self.dim, self.dim))
            for (oc, od, v) in coupling:
                c, d = ann[oc], ann[od]
                M += v * (c.T @ d + d.T @ c)
            self.V.append(M)
        self.Z0 = float(np.exp(-beta * self.H0).sum())

    def _annihilation(self, bit):
        M = np.zeros((self.dim, self.dim))
        for s in range(self.dim):
            if s & (1 << bit):
                sign = -1.0 if bin(s >> (bit + 1)).count("1") % 2 else 1.0
                M[s ^ (1 << bit), s] = sign
        return M

    # -- route 1 ---------------------------------------------------------------------
    def Z_ed(self, lams):
        H = np.diag(self.H0) + sum(l * V for l, V in zip(lams, self.V))
        return float(np.exp(-self.beta * np.linalg.eigvalsh(H)).sum())

    def route1(self, orders, lam_max=0.5, deg=None):
        """Coefficient of prod_l lam_l**orders[l] in Z(lam)/Z0, from ED eigenvalues ONLY.

        The coefficient is obtained by projecting f(x) = Z(lam_max*sqrt(x))/Z0 onto the
        ORTHONORMAL shifted-Legendre basis in x_l = (lam_l/lam_max)**2, then changing basis to
        monomials.  Both steps are well conditioned.  A monomial least-squares fit instead is
        not: it is what lost 4-6 digits in the (2,0) sector of the F8-D oracle and produced the
        apparent 'ED side' discrepancy there.  Z is entire and EVEN in each lam_l, hence entire
        in x_l, so the Legendre series converges super-geometrically.

        Returns (dict keyed by (2p_1,...,2p_nv) -> coefficient of prod lam_l**(2p_l), resid),
        where resid is the worst reconstruction error on the Gauss grid.
        """
        nv = len(self.V)
        deg = 8 if deg is None else deg
        npts = deg + 2
        x, w = np.polynomial.legendre.leggauss(npts)
        x, w = 0.5 * (x + 1.0), 0.5 * w
        cl = "abcdefghij"[:nv]          # x-grid axes
        nl = "klmnopqrst"[:nv]          # Legendre-degree axes
        pl = "uvwxyzABCD"[:nv]          # monomial axes
        X = np.meshgrid(*([x] * nv), indexing="ij")
        W = np.meshgrid(*([w] * nv), indexing="ij")
        wts = np.ones_like(X[0])
        for ww in W:
            wts = wts * ww
        vals = np.empty_like(X[0])
        it = np.nditer(X[0], flags=["multi_index"])
        for _ in it:
            idx = it.multi_index
            vals[idx] = self.Z_ed([lam_max * np.sqrt(X[l][idx]) for l in range(nv)]) / self.Z0

        P = np.array([np.sqrt(2 * n + 1.0) * np.polynomial.legendre.legval(2 * x - 1, [0] * n + [1])
                      for n in range(deg + 1)])                       # (deg+1, npts), orthonormal
        C = np.array([np.sqrt(2 * n + 1.0) * self._shifted_legendre(n, deg)
                      for n in range(deg + 1)])        # (deg+1, deg+1): [x^p] of the ORTHONORMAL P_n

        subs = ",".join(f"{nl[i]}{cl[i]}" for i in range(nv))        # e.g. "ka,lb"
        L = np.einsum(subs + "," + "".join(cl) + "->" + "".join(nl), *([P] * nv), wts * vals)
        recon = np.einsum(subs + "," + "".join(nl) + "->" + "".join(cl), *([P] * nv), L)
        resid = float(np.max(np.abs(recon - vals)))

        subs2 = ",".join(f"{nl[i]}{pl[i]}" for i in range(nv))
        coef = np.einsum("".join(nl) + "," + subs2 + "->" + "".join(pl), L, *([C] * nv))
        out = {}
        for pw in np.ndindex(*([deg + 1] * nv)):
            out[tuple(2 * p for p in pw)] = float(coef[pw]) / lam_max ** (2 * sum(pw))
        return out, resid

    @staticmethod
    def _shifted_legendre(n, deg):
        """Coefficients c_p of P_n(2x-1) in powers of x, p = 0..deg."""
        cy = np.polynomial.legendre.leg2poly([0] * n + [1])
        c = np.zeros(deg + 1)
        for k, a in enumerate(cy):
            for p in range(min(k, deg) + 1):
                c[p] += a * comb(k, p) * 2.0 ** p * (-1.0) ** (k - p)
        return c

    # -- route 2 ---------------------------------------------------------------------
    def Z_expm(self, lams):
        H = np.diag(self.H0) + sum(l * V for l, V in zip(lams, self.V))
        return complex(np.trace(expm(-self.beta * H)))

    def route2(self, orders, ncirc=16, r=0.3):
        """c = (1/M^nv) r^{-sum orders} sum_{j} [Z(lam_j)/Z0] prod e^{-i o_j th_j}.

        The contour extracts the coefficient of prod_l lam_l^{orders[l]} in Z(lam)/Z(0), so the
        ratio must carry the /Z0 -- omitting it leaves the whole result multiplied by Z0.
        """
        nv = len(self.V)
        th = 2.0 * np.pi * np.arange(ncirc) / ncirc
        lam = r * np.exp(1j * th)
        grid = np.array(np.meshgrid(*([np.arange(ncirc)] * nv), indexing="ij")).reshape(nv, -1).T
        out = {}
        for key in orders:
            acc = 0.0 + 0.0j
            for idx in grid:
                lams = [lam[i] for i in idx]
                w = np.prod([np.exp(-1j * key[l] * th[i]) for l, i in enumerate(idx)])
                acc += self.Z_expm(lams) / self.Z0 * w
            out[key] = float(np.real(acc / ncirc ** nv / r ** sum(key)))
        return out

    # -- route 3 ---------------------------------------------------------------------
    def _chain(self, t_sorted, s_seq, chunk=2048):
        """Tr[e^{-beta H0} V_{s[m-1]}(t[m-1]) ... V_{s[0]}(t[0])]   -- LATEST TIME ON THE LEFT.

        t_sorted columns are increasing in time.  The T-product places the LATER time to the
        LEFT (T(A(t1)B(t2)) = A(t1)B(t2) for t1 > t2), and these V are bilinear, hence bosonic,
        so no fermionic sign accompanies the ordering.  Building the product earliest-on-left
        instead is a different number (it is the mirror under tau -> -tau) and was the F8-E bug.
        """
        N, m = t_sorted.shape
        out = np.empty(N)
        E = self.H0
        for a in range(0, N, chunk):
            b = min(a + chunk, N)
            tt = t_sorted[a:b]
            Dm = np.exp(np.outer(tt[:, m - 1] - self.beta, E))
            M = Dm[:, :, None] * self.V[s_seq[m - 1]][None, :, :]
            for j in range(m - 2, -1, -1):
                Dm = np.exp(np.outer(tt[:, j] - tt[:, j + 1], E))
                M = M * Dm[:, None, :]
                M = M @ self.V[s_seq[j]]
            Dm = np.exp(np.outer(-tt[:, 0], E))
            M = M * Dm[:, None, :]
            out[a:b] = np.trace(M, axis1=1, axis2=2)
        return out

    def route3(self, slots, n_nodes=8, chunk=2048):
        """int_{[0,beta]^m} Tr[e^{-beta H0} T prod_i V_{s_i}(t_i)]/Z0, slots=[V-index,...].

        The V_l are bosonic bilinears, so the T-product carries NO permutation sign: every
        ordering contributes with +.  The m! orderings of the stick-breaking therefore tile
        the cube exactly.
        """
        m = len(slots)
        u, w = np.polynomial.legendre.leggauss(n_nodes)
        u, w = 0.5 * (u + 1.0), 0.5 * w
        ug = np.meshgrid(*([u] * m), indexing="ij")
        wg = np.meshgrid(*([w] * m), indexing="ij")
        us = [g.ravel() for g in ug]
        wts = np.ones(us[0].size)
        for ww in wg:
            wts = wts * ww.ravel()
        N = us[0].size
        total = 0.0
        for perm in permutations(range(m)):
            rem = np.ones(N)
            t_sorted = np.empty((N, m))
            jac = np.ones(N)
            acc = np.zeros(N)
            for j in range(m):
                g = self.beta * rem * us[j]
                t_sorted[:, j] = acc + g
                acc = acc + g
                rem = rem * (1.0 - us[j])
                jac = jac * self.beta * (1.0 - us[j]) ** (m - 1 - j)
            s_seq = [slots[perm[j]] for j in range(m)]
            total += float(np.sum(wts * jac * self._chain(t_sorted, s_seq, chunk)))
        pref = (-1.0) ** m
        for c in Counter(slots).values():
            pref /= factorial(c)
        return pref * total / self.Z0


# --------------------------------------------------------------------------- models
def spinful_model():
    """d_up=0, d_dn=1, c_{lev,spin} = 2+2*lev+spin.  Two couplings: lam_up, lam_dn."""
    eps = {"du": -0.5, "dd": -0.5, "c0u": -0.7, "c0d": -0.7, "c1u": 0.6, "c1d": 0.6}
    hyb = [[("c0u", "du", 0.4), ("c1u", "du", 0.3)],      # V_up
           [("c0d", "dd", 0.4), ("c1d", "dd", 0.3)]]      # V_dn
    return Model(eps, {("du", "dd"): 1.2}, hyb)


def toy_model(eps_d=-0.7, eps_c=0.4, v=0.5):
    return Model({"d": eps_d, "c": eps_c}, {}, [[("c", "d", v)]])


def toy_exact(eps_d=-0.7, eps_c=0.4, v=0.5, beta=BETA):
    ebar, delta = 0.5 * (eps_d + eps_c), 0.5 * (eps_d - eps_c)
    z0 = 1 + np.exp(-beta * (eps_d + eps_c)) + np.exp(-beta * eps_d) + np.exp(-beta * eps_c)
    return np.exp(-beta * ebar) * beta * v ** 2 * np.sinh(beta * delta) / (delta * z0)


def toy_brute(n=60, beta=BETA):
    """Independent 4th check on the toy: int_{cube} T V(t1)V(t2), split at t1 = t2.

    Builds V(t1)V(t2) from scratch -- no _chain, no stick-breaking, no permutation bookkeeping
    -- so it shares no ordering logic with route 3.  Splitting at the kink makes each triangle's
    integrand smooth, so the tensor Gauss rule converges spectrally.
    """
    toy = toy_model()
    E, V, Z0 = toy.H0, toy.V[0], toy.Z0
    x, wl = np.polynomial.legendre.leggauss(n)
    u, w = 0.5 * (x + 1.0), 0.5 * wl          # nodes/weights on [0, 1]
    rho = np.diag(np.exp(-beta * E))
    U0, U1 = np.meshgrid(u, u, indexing="ij")
    W0, W1 = np.meshgrid(w, w, indexing="ij")

    def F(t1, t2):
        V1 = np.diag(np.exp(t1 * E)) @ V @ np.diag(np.exp(-t1 * E))
        V2 = np.diag(np.exp(t2 * E)) @ V @ np.diag(np.exp(-t2 * E))
        return np.trace(rho @ V1 @ V2)

    total = 0.0
    for swap in (False, True):              # the two triangles of the square
        a, b = (U1, U0) if swap else (U0, U1)
        t_first = beta * a
        t_second = t_first + (beta - t_first) * b
        jac = beta * (beta - t_first)
        # T-product puts the LATER time on the left, in BOTH triangles.
        val = np.array([[F(t_second[i, j], t_first[i, j]) for j in range(n)] for i in range(n)])
        total += float(np.sum(W0 * W1 * jac * val))
    return 0.5 * total / Z0


def main():
    print("=" * 92)
    print("F8-E oracle repair")
    print("=" * 92, flush=True)

    # ---- toy anchor: validates the machinery absolutely
    toy = toy_model()
    exact = toy_exact()
    r1 = toy.route1((2,))[0][(2,)]
    r2 = toy.route2([(2,)])[(2,)]
    r3 = toy.route3([0, 0], n_nodes=10)
    rb = toy_brute()
    print("\nTOY (spinless 2-orbital, dim 4) -- absolute anchor")
    print(f"  analytic    {exact:+.12e}")
    print(f"  route1 ED   {r1:+.12e}   ratio {r1/exact:.10f}")
    print(f"  route2 ctr  {r2:+.12e}   ratio {r2/exact:.10f}")
    print(f"  route3 Dys  {r3:+.12e}   ratio {r3/exact:.10f}")
    print(f"  brute cube  {rb:+.12e}   ratio {rb/exact:.10f}", flush=True)

    # route1 truncation check: the Legendre degree must not be limiting the coefficient
    for dg in (6, 8, 10, 12):
        print(f"    route1 deg={dg:<3} c2 = {toy.route1((2,), deg=dg)[0][(2,)]:+.14e}"
              f"   resid {toy.route1((2,), deg=dg)[1]:.2e}", flush=True)

    # ---- spinful model
    mdl = spinful_model()
    sectors = [(2, 0), (0, 2), (2, 2), (4, 0), (0, 4)]
    labels = {(2, 0): (1, 0), (0, 2): (0, 1), (2, 2): (1, 1), (4, 0): (2, 0), (0, 4): (0, 2)}
    print(f"\nSPINFUL model, dim {mdl.dim}, Z0 = {mdl.Z0:.10e}")
    c1, resid = mdl.route1((4, 4))
    print(f"  route1 fit residual {resid:.3e}")
    c2 = mdl.route2(sectors)
    print("\n  sector |   route1 (ED+fit)   route2 (expm+contour)    rel.diff")
    for key in sectors:
        a, b = c1.get(key, float("nan")), c2[key]
        d = abs(a - b) / max(abs(b), 1e-300)
        print(f"  {str(labels[key]):>7} | {a:+.12e}   {b:+.12e}   {d:.3e}", flush=True)

    print("\n  route1 Legendre-degree convergence (route2 is the reference):")
    for key in sectors:
        line = f"    {str(labels[key]):>7}"
        for dg in (8, 12, 16, 20):
            a = mdl.route1((4, 4), deg=dg)[0][key]
            line += f"   d={dg}: {abs(a - c2[key])/abs(c2[key]):.2e}"
        print(line, flush=True)

    print("\n  route1 internal spread over lam_max (its own round-off floor):")
    for key in sectors:
        vals = [mdl.route1((4, 4), lam_max=lm)[0][key] for lm in (0.4, 0.5, 0.6, 0.7)]
        spread = (max(vals) - min(vals)) / abs(c2[key])
        print(f"    {str(labels[key]):>7}   spread {spread:.2e}", flush=True)

    print("\n  route2 internal convergence over contour parameters (its own floor):")
    for ncirc, r in ((16, 0.3), (20, 0.25), (24, 0.2)):
        row = mdl.route2(sectors, ncirc=ncirc, r=r)
        line = f"    M={ncirc:<3} r={r:<5}"
        for key in sectors:
            line += f"  {abs(row[key]-c2[key])/abs(c2[key]):.2e}"
        print(line, flush=True)

    print("\n  route3 (many-body Dyson), node independence:")
    for key in sectors:
        ku, kd = labels[key]
        slots = [0] * (2 * ku) + [1] * (2 * kd)
        line = f"    {str((ku,kd)):>7}"
        for nn in (5, 6, 7):
            line += f"   m={nn}: {mdl.route3(slots, n_nodes=nn):+.10e}"
        print(line, flush=True)

    print("\n" + "=" * 92)
    print("F8-E RESULT: c_(k_up,k_dn) -- coefficient of lam_up^(2k_up) lam_dn^(2k_dn) in Z/Z0")
    print("=" * 92)
    c3 = {}
    for key in sectors:
        ku, kd = labels[key]
        c3[key] = mdl.route3([0] * (2 * ku) + [1] * (2 * kd), n_nodes=8)
    print(f"  {'sector':>8} | {'route1 (ED+Legendre)':>22} | {'route2 (expm+contour)':>22} |"
          f" {'route3 (Dyson m! orderings)':>28}")
    for key in sectors:
        print(f"  {str(labels[key]):>8} | {c1[key]:+.16e} | {c2[key]:+.16e} | {c3[key]:+.16e}")
    print("\n  worst |route2-route3|/|route3| = "
          f"{max(abs(c2[k]-c3[k])/abs(c3[k]) for k in sectors):.2e}   <- two routes sharing no logic")
    print("  worst |route1-route3|/|route3| = "
          f"{max(abs(c1[k]-c3[k])/abs(c3[k]) for k in sectors):.2e}   <- bounded by route1's own floor")

    print("\n  F8-D oracle values, for the record (docs/F8D_sector_oracle.py):")
    f8d_ed = {(1, 0): 1.9706497968e-01, (0, 1): 1.9706497968e-01, (1, 1): 4.2134882920e-02,
              (2, 0): 1.4529201830e-02, (0, 2): 1.4529201831e-02}
    f8d_cfg = {(1, 0): 1.8527093316e-01, (0, 1): 1.8527093316e-01, (1, 1): -3.5331416497e-02,
               (2, 0): 5.2409721078e-02, (0, 2): 5.2409721078e-02}
    print(f"  {'sector':>8} | {'F8-D ED fit':>18} | {'rel.err':>9} | {'F8-D config':>18} |"
          f" {'rel.err':>10}")
    for key in sectors:
        kk = labels[key]
        print(f"  {str(kk):>8} | {f8d_ed[kk]:+.12e} |"
              f" {abs(f8d_ed[kk]-c3[key])/abs(c3[key]):.3e} | {f8d_cfg[kk]:+.12e} |"
              f" {abs(f8d_cfg[kk]-c3[key])/abs(c3[key]):.3e}")


if __name__ == "__main__":
    main()
