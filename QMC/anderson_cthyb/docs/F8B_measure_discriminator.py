"""F8-B section 4 -- decisive B-vs-C discriminator, independent of the sampler.

The question
------------
The CT-HYB configuration expansion is

    Z/Z_bath = sum_C rho(C) * dmu(C),

with ``w(C) = w_loc det M_up det M_dn`` the per-configuration weight that
``src/local_weight.py`` computes.  Two readings of the spec's printed factorial
are on the table:

    B (canonical):   rho(C) = w(C)              -> Z/Z_bath = sum_C w(C)
    C (labelled):    rho(C) = w(C)/(k_up! k_dn!) -> Z/Z_bath = sum_C w(C)/(k!k!)

At ``k_up <= 1`` the two coincide (``1! = 1``), which is why every earlier audit
confined to ``k <= 1`` missed it.  At ``(k_up,k_dn) = (2,0)`` they differ by
exactly ``2! = 2``.

The test
--------
``c_{k_up,k_dn}`` is the coefficient of ``lam_up^(2k_up) lam_dn^(2k_dn)`` in
``Z(lam)/Z_0`` -- the *exact sector sum* of the physical model.  On a lattice of
``n_tau`` sites with cell volume ``h = beta/n_tau`` per configuration
(F8-A: the ``h^(2k)`` cell volume, not a weight), the configuration sum
approximates it as

    c_{k_up,k_dn}  ~=  h^(2(k_up+k_dn)) * sum_{configs in that sector} w(C).

So:

  * ``k_up = 1`` is the *calibration*: it fixes the kernel convention, the
    overall sign, and the ``h^2`` cell-volume ansatz.  If ``h^2 S_1`` does not
    converge to the exact ``c_{1,0}``, nothing below means anything.
  * ``k_up = 2`` is the *discriminator*: ``h^4 S_2`` converges to ``c_{2,0}``
    under B and to ``2 c_{2,0}`` under C.

The exact ``c`` are NOT recomputed here.  They are taken from the F8-E oracle
(``docs/F8E_oracle_repair.py``), which was validated on a closed-form toy to
``ratio 1.0000000000`` by four routes sharing no coefficient-extraction logic,
and whose two strongest routes agree to ``2.67e-12``.  The present script shares
no code with it: it uses the *production* ``WeightModel`` on *production*
``segments``/``determinant``, and an independent bit-string enumeration from
``tools/p3_reference.py``.

Nothing here is fitted and no tolerance is tuned: the two candidates differ by a
factor of 2 at ``k_up = 2``, far above the ``O(h)`` lattice error.

Environment: numpy only.  Runtime: seconds.
"""

from __future__ import annotations

import os
import sys

import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))
_ROOT = os.path.dirname(_HERE)
for _p in (os.path.join(_ROOT, "src"), os.path.join(_ROOT, "tools")):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import p3_reference as ref  # noqa: E402  (tools/, independent geometry)
from hybridization import Hybridization  # noqa: E402
from local_weight import WeightModel  # noqa: E402
from model import Parameters  # noqa: E402
from segments import Configuration, SpinConfig  # noqa: E402

# ---------------------------------------------------------------------------- model
# The F8-E spinful model, verbatim (docs/F8E_oracle_repair.py::spinful_model):
# dim 64, beta = 2, U = 1.2, eps_d = -0.5, two non-degenerate bath levels.
BETA = 2.0
EPS_D, U = -0.5, 1.2
GAMMA, D = 1.0, 10.0
E_K = [-0.7, 0.6]
V_K = [0.4, 0.3]

#: exact sector sums, from the F8-E oracle (route 2 == route 3 to 2.67e-12)
C_EXACT = {(1, 0): 1.9706535711318432e-01, (2, 0): 1.4502323134470547e-02}

_HYB = Hybridization(BETA, gamma=GAMMA, D=D)
KERNEL = lambda t: _HYB.tau_discrete(E_K, V_K, t)  # noqa: E731 - adapter, not logic
MODEL = WeightModel(Parameters(eps_d=EPS_D, U=U, beta=BETA, gamma=GAMMA, D=D), KERNEL, KERNEL)


def spin_of_bits(bits) -> SpinConfig:
    """Bit string -> ``SpinConfig``, honouring convention C1 for the full sector."""
    if all(int(b) for b in bits):
        return SpinConfig.occupied(BETA)
    starts, ends = ref.segments_of_bits(bits, BETA, len(bits))
    if starts.size == 0:
        return SpinConfig.empty(BETA)
    return SpinConfig(BETA, starts=tuple(starts), lengths=tuple(ends - starts))


def sector_sums(n_tau: int) -> dict:
    """``{k_up: sum of w(C)}`` over the ``(k_up, k_dn = 0)`` sectors.

    ``k_dn = 0`` does *not* mean "down spin empty": by convention C1 the fully
    occupied sector also has ``k = 0``, determinant ``1``, and carries **no**
    ``lam_dn``.  Both must be summed, or the ``(1,0)`` calibration comes out low
    by a factor that is *not* a factorial -- which is exactly what the first run of
    this script measured (ratio 3.42 instead of 1) before the omission was found.

    The two down sectors are the extremes ``l_dn = 0`` and ``l_dn = beta``, i.e.
    the only two ``k_dn = 0`` configurations, so nothing is dropped.
    """
    dn_options = (SpinConfig.empty(BETA), SpinConfig.occupied(BETA))
    out: dict = {}
    for state in range(1 << n_tau):
        bits = ref.bits_of(state, n_tau)
        k = ref.order(bits)
        if k > 2:
            continue
        up = spin_of_bits(bits)
        for dn in dn_options:
            log_abs, sign = MODEL.log_weight(Configuration(BETA, up, dn))
            if sign < 0.0:
                raise AssertionError(f"negative weight at n_tau={n_tau} state={state}: {bits}")
            out[k] = out.get(k, 0.0) + float(np.exp(log_abs))
    return out


def main() -> None:
    print("=" * 78)
    print("F8-B section 4 -- B-vs-C discriminator (production weight vs F8-E oracle)")
    print("=" * 78)
    print(f"  beta = {BETA}   eps_d = {EPS_D}   U = {U}   eps_k = {E_K}   V_k = {V_K}")
    print("  exact, F8-E oracle:")
    for key, val in sorted(C_EXACT.items()):
        print(f"    c_{key} = {val:+.16e}")
    print()

    # ``w_loc`` is the unnormalised atomic trace, so ``sum_C w(C) = Z/Z_bath``
    # and the F8-E coefficients -- which are coefficients of ``Z/Z_0`` with
    # ``Z_0 = Z_at Z_bath`` -- are recovered by dividing by ``Z_at``.  Z_at is
    # taken from the production model, not hard-coded:
    z_at = float(MODEL.atomic_limit_terms().sum())
    print(f"  Z_at (production atomic_limit_terms().sum()) = {z_at:.15e}")
    print()
    print("  calibration (k=1) and discriminator (k=2):  c_k ~= h^(2k) * S_k / Z_at")
    print()
    header = (
        f"  {'n_tau':>5} {'h':>7} | {'h^2 S_1/Z_at':>16} {'ratio to c_1':>13} | "
        f"{'h^4 S_2/Z_at':>16} {'/c_2':>9}"
    )
    print(header)
    print("  " + "-" * (len(header) - 2))

    rows = []
    for n_tau in (6, 8, 10, 12, 14, 16, 18, 20):
        h = BETA / n_tau
        sums = sector_sums(n_tau)
        est1 = h**2 * sums.get(1, 0.0) / z_at
        est2 = h**4 * sums.get(2, 0.0) / z_at
        r1 = est1 / C_EXACT[(1, 0)]
        r2 = est2 / C_EXACT[(2, 0)]
        rows.append((n_tau, h, est1, r1, est2, r2))
        print(
            f"  {n_tau:5d} {h:7.4f} | {est1:16.12e} {r1:13.9f} | "
            f"{est2:16.12e} {r2:9.5f}"
        )

    print()
    print("  reading the /c_2 column (last column):")
    print("     -> 1  means  rho = w                      (candidate B)")
    print("     -> 2  means  rho = w/(k_up! k_dn!)        (candidate C)")
    print()

    # h -> 0 extrapolation of both ratios: fit r(h) = r0 + a h (+ b h^2) on the
    # finest points.  The k=1 ratio must extrapolate to 1 for the machinery to be
    # trusted; only then does the k=2 extrapolation mean anything.
    def extrapolate(col: int, npts: int, degree: int) -> tuple:
        """least-squares fit of r(h) = sum_{j<=degree} c_j h^j; returns (c_0, max|resid|)."""
        sel = rows[-npts:]
        hs = np.array([r[1] for r in sel])
        rs = np.array([r[col] for r in sel])
        design = np.vstack([hs**j for j in range(degree + 1)]).T
        coef, *_ = np.linalg.lstsq(design, rs, rcond=None)
        resid = float(np.max(np.abs(design @ coef - rs)))
        return float(coef[0]), resid

    print("  h -> 0 extrapolation (least squares on the finest points):")
    for npts, degree in ((4, 1), (5, 2)):
        e1, s1 = extrapolate(3, npts, degree)
        e2, s2 = extrapolate(5, npts, degree)
        print(
            f"    fit {'+'.join('h^' + str(j) for j in range(degree + 1)):<9} "
            f"over last {npts} points:  c_1 ratio -> {e1:.6f} (resid {s1:.1e})   "
            f"c_2 ratio -> {e2:.6f} (resid {s2:.1e})"
        )
    n_last, h_last, _, r1_last, _, r2_last = rows[-1]
    r1_inf, _ = extrapolate(3, 5, 2)
    r2_inf, _ = extrapolate(5, 5, 2)

    print()
    print("--- verdict ---")
    print(f"  n_tau = {n_last}:  c_1 ratio = {r1_last:.6f}   c_2 ratio = {r2_last:.6f}")
    print(f"  extrapolated (h -> 0):  c_1 ratio = {r1_inf:.6f}   c_2 ratio = {r2_inf:.6f}")
    print()
    if not (0.97 < r1_inf < 1.03):
        print("  CALIBRATION FAILED: h^2 S_1 does not extrapolate to the exact c_{1,0}.")
        print("  The kernel convention, the sign, or the cell-volume ansatz is wrong;")
        print("  the k=2 row is therefore meaningless.  STOP.")
        return
    print(f"  calibration OK: the k=1 ratio extrapolates to {r1_inf:.6f} (exact c_1),")
    print("  so the kernel convention, the sign and the h^(2k) cell-volume ansatz are")
    print("  all verified by an *independent* exact number.")
    print()
    close1 = abs(r2_inf - 1.0)
    close2 = abs(r2_inf - 2.0)
    print(f"  discriminator (h -> 0): h^4 S_2 / c_2 = {r2_inf:.6f}")
    print(f"    distance to 1 (candidate B) = {close1:.6f}")
    print(f"    distance to 2 (candidate C) = {close2:.6f}")
    if close1 < close2:
        print("  => CANDIDATE B: the configuration sum carries NO residual 1/(k_up! k_dn!).")
        print("     The spurious factor is the lgamma(k_sigma + 1) in WeightModel.log_rho.")
    else:
        print("  => CANDIDATE C: the configuration sum carries 1/(k_up! k_dn!).")
        print("     STOP -- this contradicts F7/F8-A/F8-D and must not be patched over.")


if __name__ == "__main__":
    main()
