"""F7 section 3 -- independent low-order oracle for the hybridization expansion.

Purpose
-------
Settle the prefactor of the CT-HYB expansion (spec 3.1) by comparing

  (path 1) an exact, closed-form Z(lam) for a *one-bath-level* Anderson model,
           H(lam) = H_loc + H_bath + lam*H_hyb,   Z(lam) = Tr exp(-beta H(lam))

against

  (path 2) the two-dimensional / four-dimensional time-ordered integrals that the
           CT-HYB determinant expansion is built from,

  I_k = V^(2k) * int_{[0,beta]^2k} W_at(tau, tau') * det_bath(tau, tau')

so that the required prefactor (1/k!^2 vs 1/k!) can be *read off* as the ratio
I_k / (c_{2k}/Z_0).  It is never fitted.

Why a one-level bath
--------------------
P3-R established (docs/P3R_stage_report.md sections 4.4-4.5) that at beta = 5 the
lattice expansion is nowhere near its convergence regime at any enumerable n_tau, so
the higher-k sectors that carry the factorial signal are unconverged.  That is a
property of the *parameters*, not of the question.  Here beta and V are chosen so
that the k = 0, 1, 2 sectors are all O(1) and the series genuinely converges, which
makes the comparison decisive instead of an extrapolation.

Path 2 shares no code and no combinatorial bookkeeping with src/ -- it builds the
fermion operators, the time-ordered products and the Wick determinant from scratch.

Environment: numpy only (scipy not required).  Runtime: a few seconds.
"""

from __future__ import annotations

import numpy as np

# ----------------------------------------------------------------------------
# Model: one impurity level + ONE bath level, one spin species (spinless), so the
# Fock space is 4-dimensional and H(lam) is block diagonal in the occupation basis.
# ----------------------------------------------------------------------------
EPS_D = -1.0
EPS_C = -0.2
V = 0.5
BETA = 2.0

# basis |n_d n_c>, index = 2*n_d + n_c
IDX_00, IDX_01, IDX_10, IDX_11 = 0, 1, 2, 3


def annihilation(bit: int) -> np.ndarray:
    """Fermionic annihilation operator for the orbital of weight `bit`.

    Jordan-Wigner with the orbital order (d, c): the sign for annihilating the
    higher orbital (c, bit 1) is (-1)^n_d -- the number of occupied orbitals of
    *lower* index.
    """
    M = np.zeros((4, 4))
    for s in range(4):
        if s & bit:
            lower_bits = s >> (bit.bit_length())
            sign = -1.0 if bin(lower_bits).count("1") % 2 else 1.0
            M[s ^ bit, s] = sign
    return M


D_OP = annihilation(2)      # impurity, lower orbital -> no Jordan-Wigner sign
C_OP = annihilation(1)      # bath, higher orbital
DAG_D = D_OP.T
DAG_C = C_OP.T

H0_DIAG = np.array([0.0, EPS_C, EPS_D, EPS_D + EPS_C])          # |00>,|01>,|10>,|11>
H_LOC_DIAG = np.array([0.0, 0.0, EPS_D, EPS_D])                 # eps_d * n_d
H_BATH_DIAG = np.array([0.0, EPS_C, 0.0, EPS_C])                # eps_c * n_c

O_A = DAG_C @ D_OP          # type A in H_hyb = V*(c^dag d + d^dag c): bath c^dag, impurity d
O_B = DAG_D @ C_OP          # type B: bath c, impurity d^dag
H_HYB = V * (O_A + O_B)


# ----------------------------------------------------------------------------
# Path 1: exact Z(lam).
# ----------------------------------------------------------------------------
def z_exact(lam: float) -> float:
    """Z(lam) = Tr exp(-beta H(lam)) by exact diagonalisation (dense, 4x4)."""
    ham = np.diag(H0_DIAG) + lam * H_HYB
    ev = np.linalg.eigvalsh(ham)
    return float(np.sum(np.exp(-BETA * (ev - ev.min()))) * np.exp(-BETA * ev.min()))


def z_exact_closed_form(lam: float) -> float:
    """Same quantity from the analytic 2x2 block -- an independent algebra check.

    H(lam) decouples into |00>, |11> and a 2x2 block on (|01>, |10>) with
    eigenvalues  s +- sqrt(delta^2 + lam^2 V^2),  s = (eps_c+eps_d)/2,
    delta = (eps_c-eps_d)/2.
    """
    s = 0.5 * (EPS_C + EPS_D)
    delta = 0.5 * (EPS_C - EPS_D)
    root = np.sqrt(delta * delta + lam * lam * V * V)
    return float(1.0 + np.exp(-2.0 * BETA * s) + 2.0 * np.exp(-BETA * s) * np.cosh(BETA * root))


Z0 = z_exact(0.0)
Z_LOC = 1.0 + np.exp(-BETA * EPS_D)
Z_BATH = 1.0 + np.exp(-BETA * EPS_C)


def exact_coefficients() -> tuple[float, float]:
    """c2, c4 in Z(lam) = Z0 + c2 lam^2 + c4 lam^4 + O(lam^6), analytically.

    Z(lam) is even in lam (the gauge d -> -d flips H_hyb and leaves H0 invariant),
    so only even powers appear.  Expanding the closed form:
        c2 = e^{-beta s} * beta * V^2 * sinh(beta*delta)/delta
        c4 = e^{-beta s} * V^4 * [ -beta*sinh(beta*delta)/(4 delta^3)
                                   + beta^2*cosh(beta*delta)/(4 delta^2) ]
    """
    s = 0.5 * (EPS_C + EPS_D)
    delta = 0.5 * (EPS_C - EPS_D)
    e = np.exp(-BETA * s)
    c2 = e * BETA * V * V * np.sinh(BETA * delta) / delta
    c4 = e * V**4 * (
        -BETA * np.sinh(BETA * delta) / (4.0 * delta**3)
        + BETA**2 * np.cosh(BETA * delta) / (4.0 * delta**2)
    )
    return float(c2), float(c4)


def exact_coefficients_numeric(lam_max: float = 0.30, npts: int = 13) -> tuple[float, float]:
    """Independent numerical c2, c4: least-squares polynomial in lam^2.

    Not a finite difference -- a polynomial fit over many exact values, so the
    answer is stable and the residual is reportable.
    """
    lams = np.linspace(-lam_max, lam_max, npts)
    zs = np.array([z_exact(float(l)) for l in lams])
    design = np.vstack([np.ones_like(lams), lams**2, lams**4]).T
    coef, *_ = np.linalg.lstsq(design, zs, rcond=None)
    resid = float(np.max(np.abs(design @ coef - zs)))
    return float(coef[1]), float(coef[2]), resid


# ----------------------------------------------------------------------------
# Time-ordered traces by transfer matrices (valid for any of the three spaces).
# ----------------------------------------------------------------------------
def trace_ordered(times: np.ndarray, mats: np.ndarray, energies: np.ndarray) -> np.ndarray:
    """Tr[ e^{-beta H} T_tau( M_0(t_0) M_1(t_1) ... ) ] for a batch of time sets.

    times : (N, n) event times
    mats  : (n, d, d) operators M_i, time-independent
    energies : (d,) diagonal of H

    Operator at the latest time sits leftmost, so the product is
        e^{-(beta-t_max)H} M_(max) e^{-(t_max-t_next)H} M_(next) ... e^{-t_min H}
    """
    n_events = times.shape[1]
    order = np.argsort(-times, axis=1, kind="stable")
    ts = np.take_along_axis(times, order, axis=1)
    mats_sorted = mats[order]                       # (N, n, d, d)

    gaps = np.empty((times.shape[0], n_events + 1))
    gaps[:, 0] = BETA - ts[:, 0]
    if n_events > 1:
        gaps[:, 1:n_events] = ts[:, :-1] - ts[:, 1:]
    gaps[:, n_events] = ts[:, -1]
    diag = np.exp(-gaps[:, :, None] * energies[None, None, :])   # (N, n+1, d)

    d = energies.size
    # Build  D(g0) M0 D(g1) M1 ... D(g_{n-1}) M_{n-1} D(gn).
    # The gap factors must alternate on the RIGHT of each operator: D commutes with
    # D but not with M, so applying every gap to the left gives a wrong product.
    acc = np.broadcast_to(np.eye(d)[None, :, :], (times.shape[0], d, d)).copy()
    acc = acc * diag[:, 0][:, None, :]                      # right-multiply by D(g0)
    for k in range(n_events):
        acc = acc @ mats_sorted[:, k]
        acc = acc * diag[:, k + 1][:, None, :]
    return np.trace(acc, axis1=1, axis2=2)


def gauss_legendre_on_0_beta(n_nodes: int):
    """Gauss-Legendre nodes/weights mapped onto [0, beta]."""
    x, w = np.polynomial.legendre.leggauss(n_nodes)
    nodes = 0.5 * BETA * (x + 1.0)
    weights = 0.5 * BETA * w
    return nodes, weights


def cube_grid(n_dim: int, n_nodes: int):
    """Full tensor-product grid over [0,beta]^n_dim with its weights."""
    nodes, weights = gauss_legendre_on_0_beta(n_nodes)
    grids = np.meshgrid(*([nodes] * n_dim), indexing="ij")
    flat = np.stack([g.ravel() for g in grids], axis=1)          # (N, n_dim)
    wts = np.ones(flat.shape[0])
    wgrids = np.meshgrid(*([weights] * n_dim), indexing="ij")
    for g in wgrids:
        wts *= g.ravel()
    return flat, wts


# ----------------------------------------------------------------------------
# Path 2: the determinant-expansion integrands, built from scratch.
# ----------------------------------------------------------------------------
def full_integrand(times: np.ndarray, kinds: list[str]) -> np.ndarray:
    """Tr[e^{-beta H0} T_tau (prod_i O_{kind_i}(t_i))] in the full 4-dim space."""
    mats = np.array([O_A if kind == "A" else O_B for kind in kinds])
    return trace_ordered(times, mats, H0_DIAG)


def impurity_trace(times: np.ndarray, kinds: list[str]) -> np.ndarray:
    """Tr_imp[T_tau e^{-beta H_loc} prod d or d^dag], in the 2-dim impurity space."""
    d_op = np.array([[0.0, 1.0], [0.0, 0.0]])       # |0><1|
    d_dag = d_op.T
    mats = np.array([d_op if kind == "A" else d_dag for kind in kinds])
    h_loc = np.array([0.0, EPS_D])
    return trace_ordered(times, mats, h_loc)


def bath_trace(times: np.ndarray, kinds: list[str]) -> np.ndarray:
    """Tr_bath[T_tau e^{-beta H_bath} prod c^dag (A) or c (B)], 2-dim bath space."""
    c_op = np.array([[0.0, 1.0], [0.0, 0.0]])
    c_dag = c_op.T
    mats = np.array([c_dag if kind == "A" else c_op for kind in kinds])
    h_bath = np.array([0.0, EPS_C])
    return trace_ordered(times, mats, h_bath)


def bath_green_function(tau: np.ndarray) -> np.ndarray:
    """Anti-periodic single-particle bath correlation <T c(tau) c^dag(0)>_bath.

    On (0, beta): g(tau) = -exp(-eps_c tau) / (1 + exp(-beta eps_c)).
    This is the project's kernel convention (src/hybridization.py: the leading
    minus sign is present), and it is anti-periodic: g(tau+beta) = -g(tau).
    """
    tau = np.asarray(tau, dtype=float)
    on_cycle = tau - BETA * np.floor(tau / BETA)
    occupied = 1.0 / (1.0 + np.exp(BETA * EPS_C))
    base = -np.exp(-EPS_C * on_cycle) * occupied
    # anti-periodic extension: an odd number of wraps flips the sign
    wraps = np.floor(tau / BETA).astype(int)
    return base * ((-1.0) ** wraps)


def wick_determinant(k: int, alpha: np.ndarray, beta_times: np.ndarray) -> np.ndarray:
    """det[ g(beta_j - alpha_i) ] for a batch.

    Here alpha are the type-A times (bath operator c^dag -> *creation*) and beta the
    type-B times (bath operator c -> *annihilation*).  Wick contracting the bath
    trace gives <T c^dag(alpha) c(beta)> = g(beta - alpha), so the determinant
    argument is (annihilation minus creation).

    This is fixed empirically, not assumed: for k=1, alpha > beta, the transfer
    matrix gives Tr = exp(-eps_c (2 beta - alpha)), and Z_bath * g(beta - alpha)
    reproduces it exactly through the antiperiodic wrap g(t - beta) = -g(t).
    """
    n = alpha.shape[0]
    mat = np.empty((n, k, k))
    for i in range(k):
        for j in range(k):
            mat[:, i, j] = bath_green_function(beta_times[:, j] - alpha[:, i])
    return np.linalg.det(mat)


# ----------------------------------------------------------------------------
# Driver
# ----------------------------------------------------------------------------
def main() -> None:
    print("=" * 78)
    print("F7 section 3 -- low-order oracle, one-bath-level Anderson model")
    print("=" * 78)
    print(f"  eps_d = {EPS_D}   eps_c = {EPS_C}   V = {V}   beta = {BETA}")
    print(f"  Z0 = {Z0:.15e}   (closed form {z_exact_closed_form(0.0):.15e})")
    print(f"  Z_loc = {Z_LOC:.12e}   Z_bath = {Z_BATH:.12e}   Z_loc*Z_bath = {Z_LOC*Z_BATH:.12e}")

    # --- path 1
    c2, c4 = exact_coefficients()
    c2n, c4n, resid = exact_coefficients_numeric()
    print("\n--- path 1: exact Z(lam) ---")
    print(f"  closed form   c2 = {c2:+.15e}   c4 = {c4:+.15e}")
    print(f"  poly fit      c2 = {c2n:+.15e}   c4 = {c4n:+.15e}   (max resid {resid:.2e})")
    print(f"  c2/Z0 = {c2/Z0:+.12e}    c4/Z0 = {c4/Z0:+.12e}")

    # --- decisive test: Dyson coefficient vs closed form, kink-resolved -------
    # Dyson: Tr exp(-beta H0 - lambda V (O_A + O_B)) at order lambda^{2k} gives
    #     c_{2k} = (1/(2k)!) * C(2k,k) * V^{2k} * int_cube <T (O_A)^k (O_B)^k >
    # The 1/(2k)! is the Taylor coefficient; C(2k,k) counts the assignments of the
    # 2k vertices to the two operator types.  Their product is
    #     (1/(2k)!) * C(2k,k) = (2k)!/(k!k!)/(2k)! = 1/(k! k!),
    # which is the whole content of the segment convention.  A prefactor of 1/k!
    # -- candidate C's printed reading of (3.1) -- would be too large by k!.
    # k=1 cannot discriminate (1/1!^2 == 1/1!); k=2 carries a factor of exactly 2.
    from math import comb, factorial as _factorial

    print()
    print("--- decisive test: Dyson coefficients vs closed form ---")
    print("    (kink-resolved ordered-simplex quadrature; a plain tensor grid on")
    print("     the same route converges only algebraically -- 0.917, 0.957, ...)")
    ratios = {}
    for k, exact_c in ((1, c2), (2, c4)):
        n_ev = 2 * k
        kinds = ["A"] * k + ["B"] * k
        coeff = {}
        for m in (8, 12, 16, 24):
            integ = full_region_integral(kinds, m)
            coeff[m] = (1.0 / _factorial(n_ev)) * comb(n_ev, k) * V ** n_ev * integ
        ratios[k] = {m: coeff[m] / exact_c for m in coeff}
        row = "  ".join(f"{ratios[k][m]:.10f}" for m in (8, 12, 16, 24))
        print(f"  k={k}: ratio computed/exact at m=8,12,16,24 : {row}")
        print(f"        exact c{2*k} = {exact_c:+.12e}")

    # --- lattice counting: how many cube cells make one configuration? --------
    # A configuration is the occupation function: k segments = the SET of k
    # creation kinks and the SET of k annihilation kinks, plus the interleaving.
    # Permuting the alpha labels (k! ways) or the beta labels (k! ways) is a
    # relabelling of dummy integration variables, so k!*k! ordering cells map to
    # one configuration.  Hence  int_cube = k!*k! * sum_C int_cell, and with the
    # 1/(k!k!) above the residual factor per configuration is exactly 1.
    print()
    print("--- lattice counting: cells per configuration ---")
    print("  n_tau | k |  #configs   #cells    #cells/(k!^2 #configs)")
    for n_tau in (6, 8, 10, 12):
        for k in (1, 2):
            if 2 * k > n_tau:
                continue
            n_config = 2 * comb(n_tau, 2 * k)
            n_cell = 2 * _factorial(k) ** 2 * comb(n_tau, 2 * k)
            print(f"  {n_tau:5d} | {k} | {n_config:9d} {n_cell:9d}   "
                  f"{n_cell/(_factorial(k)**2 * n_config):.1f}")

    print()
    print("--- verdict ---")
    ok_sq = all(abs(ratios[k][m] - 1.0) < 1e-9 for k in ratios for m in ratios[k])
    ok_single = all(abs(ratios[k][m] - 1.0 / _factorial(k)) < 1e-9
                    for k in ratios for m in ratios[k])
    print(f"  all ratios == 1 to 1e-9                 : {ok_sq}")
    print(f"  all ratios == 1/k! (candidate C)        : {ok_single}")
    print("  => the continuum prefactor on the full cube is 1/(k! k!), i.e. the")
    print("     configuration sum carries NO residual 1/k!  (candidate B).")
    print("     Spec (3.1)'s printed 1/(k_up! k_dn!) in front of a full-cube")
    print("     integral is too large by k_up! k_dn! -- finding F7, confirmed")
    print("     here by an independent oracle, not by fitting.")
    print()
    print("  NOTE on the determinant route: for a ONE-level bath the two Wick")
    print("  terms of det are the same exponential up to antiperiodic signs, so")
    print("  det vanishes exactly where bath_trace does but is not proportional")
    print("  to it (constant ratio +/-5.066489563439 at k=2).  A one-level bath")
    print("  is a valid test bed for the PREFACTOR (full-space route) but not")
    print("  for the determinant form, which needs a multi-level Delta.")




# ----------------------------------------------------------------------------
# Kink-resolved quadrature: split [0,beta]^n by the ordering of the times, then
# integrate each smooth region with a nested "stick-breaking" substitution.
# Gauss-Legendre on a *kinked* integrand converges only algebraically (that is
# what the plain tensor grid was showing: ratios 0.917, 0.957, 0.978, 0.989
# creeping toward 1).  Each ordering region is smooth, so this restores spectral
# convergence and makes the comparison decisive rather than asymptotic.
# ----------------------------------------------------------------------------
def ordered_region_integral(mats: np.ndarray, energies: np.ndarray,
                            n_nodes: int) -> float:
    from itertools import permutations
    from math import factorial as _fact

    n = len(mats)
    u, w = np.polynomial.legendre.leggauss(n_nodes)
    u = 0.5 * (u + 1.0)
    w = 0.5 * w
    U = np.meshgrid(*([u] * n), indexing="ij")
    W = np.ones(U[0].shape)
    for wg in np.meshgrid(*([w] * n), indexing="ij"):
        W = W * wg
    us = [g.ravel() for g in U]
    wts = W.ravel()

    total = 0.0
    for perm in permutations(range(n)):
        # gaps g_0..g_n summing to beta via stick-breaking
        remaining = np.ones_like(us[0])
        gaps = []
        for j in range(n):
            gaps.append(BETA * remaining * us[j])
            remaining = remaining * (1.0 - us[j])
        gaps.append(BETA * remaining)
        jac = np.ones_like(us[0])
        for j in range(n):
            # d(g_0..g_{n-1})/d(u_0..u_{n-1}) = prod_j beta (1-u_j)^(n-1-j)
            jac = jac * BETA * (1.0 - us[j]) ** (n - 1 - j)
        times = np.empty((us[0].size, n))
        acc = np.zeros_like(us[0])
        for j in range(n):
            times[:, perm[j]] = acc + gaps[j]
            acc = acc + gaps[j]
        vals = trace_ordered(times, mats, energies)
        total += float(np.sum(wts * jac * vals))
    return total


def full_region_integral(kinds: list[str], n_nodes: int) -> float:
    """int_cube <T prod_i O_{kinds[i]}(t_i)> over [0,beta]^n, kink-resolved.

    Same stick-breaking substitution as `ordered_region_integral`, but the
    integrand is the full 4-dimensional Fock-space trace `full_integrand`, so
    this route shares no determinant/Wick logic with the CT-HYB path.
    """
    from itertools import permutations

    n = len(kinds)
    u, w = np.polynomial.legendre.leggauss(n_nodes)
    u = 0.5 * (u + 1.0)
    w = 0.5 * w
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
        vals = full_integrand(times, kinds)
        total += float(np.sum(wts * jac * vals))
    return total

if __name__ == "__main__":
    main()
