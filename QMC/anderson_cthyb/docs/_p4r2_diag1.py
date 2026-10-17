"""P4-R2 diagnostic 1 -- is ``docs/P4_repro_blocked.py`` blaming the sampler for its own target?

``docs/P4_repro_blocked.py`` compares the chain's visited frequencies against
``p_exact = w / sum(w)`` on a ``n_tau = 6`` lattice and reports a ``-16.8 sigma`` deviation in
``D_occ``.  F8-C part 1 passed the *same kind* of comparison -- chain frequencies against
exhaustive enumeration of the same lattice -- but its target included the **cell volume**
``h**(2k)``, and it ran at ``n_tau = 10`` with ``h = 0.2``.

The reproducer runs at ``beta = 5, n_tau = 6``, i.e. ``h = 5/6``, where ``h**(2k)`` is far from 1
(``h**2 = 0.694``, ``h**4 = 0.482``).  So if the chain's measure really is ``h**(2k) w`` (F8-C
diagnostic 3 measured the mechanism with no Monte Carlo at all), the reproducer's failure is a
property of its *reference*, not of the sampler, and the P4 block resting on it dissolves.

This script decides that by comparing one chain against **both** targets at once, on the
reproducer's own model.  Nothing is fitted.  The exact observables are computed two ways:

* from the enumerated weight sums under target A (``pi = w``) and target B (``pi = h**(2k) w``);
* from the chain, with ``tau_int``-aware errors from ``statistics.estimate``.

The chain's ``l_single`` is the difference form ``l_up + l_dn - 2 l_up_dn`` (what
``observables.PER_MEASUREMENT`` uses today); that is good enough to test the *measure* question,
which is all this script is for.  The exact ``l_single`` is computed the cancellation-free way --
by decomposing the circle into intervals on which both occupations are constant -- so the
reference side does not inherit any cancellation error of its own.

If B matches and A does not, the reproducer's premise is refuted and P4's blocker 1 is gone.
"""

from __future__ import annotations

import itertools
import os
import sys

import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))
_ROOT = os.path.dirname(_HERE)
for _p in (_ROOT, os.path.join(_ROOT, "src"), _HERE):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import P4_repro_blocked as R  # noqa: E402  -- the model under test, imported, not re-typed
from segments import Configuration  # noqa: E402
from statistics import estimate  # noqa: E402

BETA, N_TAU = R.BETA, R.N_TAU
H = BETA / N_TAU
SEEDS = (5, 6, 7, 8)
N_THERM, N_MEAS = 3000, 40000


def boundaries(spin, beta: float) -> np.ndarray:
    """All kink positions of one spin on ``[0, beta)``; empty for the ``k = 0`` sectors."""
    if spin.k == 0:
        return np.empty(0)
    s = np.asarray(spin.starts, dtype=float)
    l = np.asarray(spin.lengths, dtype=float)
    return np.concatenate([s % beta, (s + l) % beta])


def single_occupancy_time(cfg, beta: float) -> float:
    """``int dtau [n_up XOR n_dn]`` -- the local-moment time, with no cancellation.

    The circle is cut at every kink of either spin.  On each resulting interval both occupations
    are constant, so the integrand is constant and the integral is a sum of *positive* lengths.
    Nothing is subtracted from anything, so the answer is exact to round-off at any magnitude --
    including the ``M_loc^2 ~ 1e-17`` regime where the difference form returns exactly ``0.0``.
    """
    up, dn = cfg.spin("up"), cfg.spin("dn")
    b = np.unique(np.mod(np.concatenate([boundaries(up, beta), boundaries(dn, beta), [0.0]]), beta))
    total = 0.0
    n = b.size
    for i in range(n):
        a = float(b[i])
        c = float(b[(i + 1) % n]) + (beta if i == n - 1 else 0.0)
        width = c - a
        if width <= 0.0:
            continue
        if bool(up.occupation(0.5 * (a + c))) != bool(dn.occupation(0.5 * (a + c))):
            total += width
    return total


def main() -> None:
    n_sectors = 1 << N_TAU
    model = R.WeightModel(
        R.Parameters(eps_d=R.EPS_D, U=R.U, beta=BETA, gamma=R.GAMMA, D=R.D),
        R.lattice_kernel(R.discrete_kernel(BETA), BETA, N_TAU),
        R.lattice_kernel(R.discrete_kernel(BETA), BETA, N_TAU),
    )
    sectors = [R.spin_from_mask(m, N_TAU, BETA) for m in range(n_sectors)]
    configs = [Configuration(BETA, mu, nu) for mu, nu in itertools.product(sectors, repeat=2)]

    w = np.array([model.weight(c) for c in configs])
    ks = np.array([c.spin("up").k + c.spin("dn").k for c in configs], dtype=float)
    cell = H ** (2.0 * ks)

    #: cancellation-free exact observables, per configuration
    l_single = np.array([single_occupancy_time(c, BETA) for c in configs])
    n_up = np.array([c.spin("up").total_length / BETA for c in configs])
    d_occ = np.array([c.double_occupation_length() / BETA for c in configs])
    #: cross-check the cancellation-free route against the difference form on the exact side
    diff_form = n_up + np.array([c.spin("dn").total_length / BETA for c in configs]) - 2.0 * d_occ
    gap = np.max(np.abs(l_single / BETA - diff_form))
    print("=" * 100)
    print("P4-R2 diagnostic 1 -- chain vs target A (pi = w) and target B (pi = h^(2k) w)")
    print("=" * 100)
    print(f"  beta = {BETA}   n_tau = {N_TAU}   h = {H:.6f}   h^2 = {H ** 2:.6f}   "
          f"h^4 = {H ** 4:.6f}")
    print(f"  {len(configs)} configurations;  sum w = {w.sum():.12e}")
    print(f"  k histogram: " + ", ".join(
        f"k={k}: {int(np.count_nonzero(ks == k))}" for k in range(int(ks.max()) + 1)))
    print(f"  exact-side agreement of the two l_single routes: max |diff| = {gap:.3e} "
          f"(both exact interval arithmetic; a nonzero value would be ordinary round-off)")
    print()

    target = {}
    for name, dens in (("A (pi=w)", w), ("B (pi=h^2k w)", w * cell)):
        p = dens / dens.sum()
        target[name] = {
            "p": p,
            "n_up": float(p @ n_up),
            "D_occ": float(p @ d_occ),
            "M_loc^2": float(p @ (l_single / BETA)),
            "k_mean": float(p @ ks),
        }
    print(f"  target A: <k> = {target['A (pi=w)']['k_mean']:.6f}   "
          f"<n_up> = {target['A (pi=w)']['n_up']:.6f}   "
          f"<D_occ> = {target['A (pi=w)']['D_occ']:.6f}   "
          f"<M_loc^2> = {target['A (pi=w)']['M_loc^2']:.6e}")
    print(f"  target B: <k> = {target['B (pi=h^2k w)']['k_mean']:.6f}   "
          f"<n_up> = {target['B (pi=h^2k w)']['n_up']:.6f}   "
          f"<D_occ> = {target['B (pi=h^2k w)']['D_occ']:.6f}   "
          f"<M_loc^2> = {target['B (pi=h^2k w)']['M_loc^2']:.6e}")
    print()

    # ---- the chain, on the identical model
    l_up_all, l_dn_all, l_ud_all, sign_all, k_all = [], [], [], [], []
    for seed in SEEDS:
        ch = R.Sampler(
            model, R.Grid(BETA, N_TAU), R.UniformLength(BETA, N_TAU), R.AMPLITUDE,
            seed=seed, p_complement=1.0,
        ).run(n_therm=N_THERM, n_meas=N_MEAS, measure_every=1, keep_configs=False)
        l_up_all.append(ch.l_up)
        l_dn_all.append(ch.l_dn)
        l_ud_all.append(ch.l_up_dn)
        sign_all.append(np.asarray(ch.sign, dtype=float))
        k_all.append(ch.k_up + ch.k_dn)
    l_up = np.concatenate(l_up_all) / BETA
    l_dn = np.concatenate(l_dn_all) / BETA
    l_ud = np.concatenate(l_ud_all) / BETA
    sign = np.concatenate(sign_all)
    kk = np.concatenate(k_all).astype(float)

    if not np.all(sign > 0):
        raise SystemExit("negative weight encountered -- stop (AGENTS.md)")
    print(f"  chain: {sign.size} measurements over {len(SEEDS)} seeds;  "
          f"<sign> = {sign.mean():.10f}  (exactly 1 expected)")
    print()

    measured = {
        "n_up": l_up,
        "D_occ": l_ud,
        "M_loc^2": (l_up + l_dn - 2.0 * l_ud),
        "k_mean": kk,
    }
    print("  observable      measured (chain)          target A (pi=w)          "
          "target B (pi=h^2k w)     pull A     pull B")
    worst = {"A (pi=w)": 0.0, "B (pi=h^2k w)": 0.0}
    for name, series in measured.items():
        est = estimate(series)
        row = f"  {name:<14s} {est.value: .8e} +- {est.error:.3e}"
        pulls = {}
        for tname in ("A (pi=w)", "B (pi=h^2k w)"):
            ref = target[tname][name]
            pull = (est.value - ref) / est.error if est.error > 0 else float("inf")
            pulls[tname] = pull
            worst[tname] = max(worst[tname], abs(pull))
            row += f"   {ref: .8e}"
        row += f"   {pulls['A (pi=w)']:+8.2f}   {pulls['B (pi=h^2k w)']:+8.2f}"
        print(row)
    print()
    print(f"  worst |pull| against A: {worst['A (pi=w)']:.2f}")
    print(f"  worst |pull| against B: {worst['B (pi=h^2k w)']:.2f}")
    print()

    # ---- and the configuration that the reproducer flagged as worst
    ch0 = R.Sampler(
        model, R.Grid(BETA, N_TAU), R.UniformLength(BETA, N_TAU), R.AMPLITUDE,
        seed=5, p_complement=1.0,
    ).run(n_therm=N_THERM, n_meas=N_MEAS, measure_every=1, keep_configs=True)
    pA, pB = target["A (pi=w)"]["p"], target["B (pi=h^2k w)"]["p"]
    for label, p in (("A", pA), ("B", pB)):
        j = int(np.argmax(np.abs(pA if label == "A" else pB)))
        print(f"  largest single-configuration probability under {label}: index {j} "
              f"({j // n_sectors},{j % n_sectors})  p_{label} = {p[j]:.6e}  "
              f"k = {int(ks[j])}  cell = {cell[j]:.4f}")
    print()
    print("=" * 100)
    if worst["B (pi=h^2k w)"] < 3.0 < worst["A (pi=w)"]:
        print("  => The chain reproduces target B and not target A.  The reproducer's deviation is")
        print("     a defect of ITS REFERENCE, which omits the lattice cell volume h^(2k).")
        print("     P4's blocker 1 (the measure convention) is therefore closed, and")
        print("     docs/P4_repro_blocked.py must be re-targeted, not the sampler.")
    elif worst["A (pi=w)"] < 3.0:
        print("  => Target A matches.  F8-C's cell-volume conclusion does NOT extend to this")
        print("     lattice parameter set -- stop and re-derive before touching anything.")
    else:
        print("  => Neither target matches.  A genuine sampler defect exists.  STOP.")
    print("=" * 100)


if __name__ == "__main__":
    main()
