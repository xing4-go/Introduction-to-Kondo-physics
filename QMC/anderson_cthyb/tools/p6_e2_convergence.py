"""P6-C / E2 -- is arm A a converged draw from pi at (1, 6)?  A premise check on V3.

Why this exists
---------------
V3 (``docs/P6_E2_criteria.md`` §4) compares arm C's physical values against arm A's and treats a
failure as proof of an implementation error, on the grounds that §2.2 proves the arm-C kernel cannot
change the target.  E2's V3 *failed* at 3.2-5.0 sigma on five observables, and V2 failed too -- the
**unchanged** M2 move's own per-proposal acceptance rate moved by 6 sigma.  Since an acceptance rate
is an equilibrium average over the states the chain visits, two arms whose unchanged move disagrees
cannot both be sampling pi, or one of them is not converged.

V3 has a premise that was never tested: that arm A's 16 000-measurement series *is* a draw from pi.
At this point ``tau_int(order_dn) = 1664``, so a 16 000-measurement chain is ~9.6 correlation times
long, and the per-chain gap in ``<k_dn>`` was already measured at 3.8 sigma by E1.  This tool tests
the premise with four diagnostics that use only data already on disk:

1. **Halves, with tau-aware errors.**  Split each chain in half, pool the two chains' first halves and
   their second halves, and ask whether the two halves agree.  For arm B the first half *is* arm A
   exactly (V5), so this is a direct test of arm A's stationarity: if arm B's halves disagree, arm A
   is not a stationary draw.  This is the only test here whose error bars are the project's own
   estimator rather than a naive SEM.
2. **Block-mean profile.**  Ten contiguous block means per chain, the rawest view of a chain that
   moves between sectors rather than within them.  A profile that swings by many times its own
   quoted error, or trends, is a chain that has not explored.
3. **Cross-chain gap per arm.**  Two independent chains (seeds 101, 102) must agree if the sampler is
   sampling a unique stationary distribution and both are converged.  The arm whose two chains agree
   is the arm that is better converged, whatever the values are.
4. **Exact spin symmetry.**  The Hamiltonian and the lattice kernel are both invariant under
   exchange of the two spins, so ``<n_up> - <n_dn>`` is zero up to statistical error *at any h*.
   This is the only diagnostic here that needs no oracle and no convergence assumption: the
   symmetry is exact on the lattice, so a resolved violation cannot be blamed on the
   discretisation or on a convention.

None of this is a new criterion: it cannot change V3's verdict, which stands as measured.  It
determines what V3's verdict *means* -- whether the discrepancy is a change of distribution (arm C
is wrong) or an unconverged baseline (arm A is wrong), which are the two readings E2's decision gate
has to choose between.

Usage
-----
    python tools/p6_e2_convergence.py --results results --out docs
"""

from __future__ import annotations

import argparse
import json
import os
import sys
from datetime import datetime, timezone

import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))
_ROOT = os.path.dirname(_HERE)
sys.path.insert(0, os.path.join(_ROOT, "src"))
sys.path.insert(0, _HERE)

import p6_e1_run as e1  # noqa: E402
import p6_e2_analyze as an  # noqa: E402
from observables import PER_MEASUREMENT, _weighted  # noqa: E402

__all__ = ["halves", "block_profile", "main"]

#: The observables examined.  ``order_up``/``order_dn`` are the sector telegraphs, ``chi_loc`` the
#: one the P5 audit named as slowest, ``n_up`` a representative of the smooth observables.
OBSERVABLES = ("order_up", "order_dn", "chi_loc", "n_up", "n_dn", "D_occ", "M_loc^2")

#: The npz stores *raw channels*, so a per-chain observable series has to go back through the
#: frozen ``observables.PER_MEASUREMENT`` table.  The observable names differ from the channel names
#: for the two order observables, and that mapping is written out rather than guessed.
CHANNEL_OF = {"order_up": "k_up", "order_dn": "k_dn"}

#: Blocks per chain for the profile.  10 keeps each block long enough to mean something at
#: ``tau_int`` of order 500-1700 at this point, and matches E1's thermalisation table.
N_BLOCKS = 10


class _Shim:
    """The minimum of ``Chain`` that ``PER_MEASUREMENT`` touches, backed by the stored npz.

    Using the frozen estimator table rather than re-deriving ``chi_loc = (l_up - l_dn)^2/(4 beta)``
    here is deliberate: a second copy of the formula is how a "measured" quantity quietly becomes a
    different one (``observables.py:184-186`` says so).
    """

    def __init__(self, arrays: dict, i: int, beta: float):
        self.beta = beta
        for name in ("k_up", "k_dn", "l_up", "l_dn", "l_up_dn", "l_single", "sign"):
            setattr(self, name, np.asarray(arrays[f"ch{i}_{name}"]))


def series_of(arrays: dict, i: int, name: str, beta: float) -> np.ndarray:
    """One observable's per-measurement series for chain ``i``, via the frozen table."""
    return np.asarray(PER_MEASUREMENT[CHANNEL_OF.get(name, name)](_Shim(arrays, i, beta)),
                      dtype=float)


def _pooled(arrays: dict, nch: int, name: str, beta: float, sl) -> np.ndarray:
    """The chains' series for one observable, sliced, concatenated."""
    return np.concatenate([series_of(arrays, i, name, beta)[sl] for i in range(nch)])


def halves(arrays: dict, nch: int, name: str, beta: float) -> dict:
    """First-half versus second-half agreement, with tau-aware errors.

    The two halves are pooled across chains and each is reduced with ``observables._weighted`` --
    the production estimator -- so the error quoted is the project's own, including its ``tau_int``.
    The comparison is ``difference / hypot(err_first, err_second)``.  The halves are *not*
    independent (they are two segments of the same chain), so this ratio is a lower bound on the
    disagreement: any positive excess over ~1 is real, and the errors themselves are optimistic
    because each half's ``tau_int`` is estimated from half the data.
    """
    half = None
    for i in range(nch):
        n = series_of(arrays, i, name, beta).size
        half = n // 2 if half is None else min(half, n // 2)
    first = _pooled(arrays, nch, name, beta, slice(0, half))
    second = _pooled(arrays, nch, name, beta, slice(half, 2 * half))
    e1st = _weighted(np.ones_like(first), first)
    e2nd = _weighted(np.ones_like(second), second)
    comb = float(np.hypot(e1st.error, e2nd.error))
    diff = float(e2nd.value - e1st.value)
    return {
        "n_per_half_per_chain": int(half),
        "first_mean": float(e1st.value), "first_error": float(e1st.error),
        "first_tau_int": float(e1st.tau_int),
        "second_mean": float(e2nd.value), "second_error": float(e2nd.error),
        "second_tau_int": float(e2nd.tau_int),
        "difference": diff, "combined_error": comb,
        "difference_over_error": diff / comb if comb > 0 else float("nan"),
    }


def block_profile(arrays: dict, nch: int, name: str, beta: float) -> dict:
    """Ten contiguous block means per chain, and the spread of the pooled profile.

    ``spread_over_naive_sem`` is the ratio of the standard deviation *of the block means* to the
    naive SEM of a block mean.  For a converged chain with blocks much longer than ``tau_int`` this
    is ~1; for a chain that sits in one sector for thousands of measurements it is large.  It is
    deliberately a blunt statistic: the point is the order of magnitude, and unlike a chi-square it
    needs no assumption about block independence to be read as "this profile swings".
    """
    per_chain = {}
    for i in range(nch):
        series = series_of(arrays, i, name, beta)
        edges = np.linspace(0, series.size, N_BLOCKS + 1).astype(int)
        bm = np.array([series[a:b].mean() for a, b in zip(edges[:-1], edges[1:])])
        sem = series.std(ddof=1) / np.sqrt(series.size / N_BLOCKS)
        per_chain[f"chain{i}"] = {
            "block_means": [float(v) for v in bm],
            "block_length": int(edges[1] - edges[0]),
            "block_std": float(bm.std(ddof=1)),
            "naive_sem": float(sem),
            "spread_over_naive_sem": float(bm.std(ddof=1) / sem) if sem > 0 else None,
            "range_over_naive_sem": float((bm.max() - bm.min()) / sem) if sem > 0 else None,
        }
    return per_chain


def cross_chain(arrays: dict, nch: int, name: str, beta: float) -> dict:
    """The two independent chains' means and their gap, tau-aware."""
    vals, errs, taus = [], [], []
    for i in range(nch):
        series = series_of(arrays, i, name, beta)
        est = _weighted(np.ones_like(series), series)
        vals.append(float(est.value))
        errs.append(float(est.error))
        taus.append(float(est.tau_int))
    gap = vals[1] - vals[0] if nch >= 2 else float("nan")
    comb = float(np.hypot(*errs)) if nch >= 2 else float("nan")
    return {
        "chain_values": vals, "chain_errors": errs, "chain_tau_int": taus,
        "gap": gap, "combined_error": comb,
        "gap_over_error": gap / comb if comb and comb > 0 else float("nan"),
        "chi2": (gap / comb) ** 2 if comb and comb > 0 else float("nan"),
    }


def spin_symmetry(arrays: dict, nch: int, beta: float) -> dict:
    """The exact ``<n_up> == <n_dn>`` symmetry -- the one test here that needs no oracle.

    Neither the Hamiltonian nor the lattice kernel distinguishes the two spins, so every
    configuration and its spin-swap partner carry the same weight and ``<n_up> - <n_dn>`` is zero
    **up to statistical error at any h**.  This is not an O(h) statement and it is not a
    continuum-vs-lattice statement: it holds on the lattice itself, so a resolved non-zero value
    cannot be blamed on the discretisation, on a convention, or on the target density.  It says
    the chain has not sampled the two spin sectors according to their common weight.

    The error is taken on the *difference series*, not by combining the two published errors: the
    two occupations are strongly anti-correlated (their sum is nearly fixed), so a ``hypot`` would
    be the wrong error for this quantity.
    """
    diffs = [(np.asarray(arrays[f"ch{i}_l_up"], dtype=float)
              - np.asarray(arrays[f"ch{i}_l_dn"], dtype=float)) / beta for i in range(nch)]
    pooled = _weighted(np.ones_like(np.concatenate(diffs)), np.concatenate(diffs))
    per_chain = {}
    for i, d in enumerate(diffs):
        e = _weighted(np.ones_like(d), d)
        per_chain[f"chain{i}"] = {"value": float(e.value), "error": float(e.error),
                                  "tau_int": float(e.tau_int)}
    return {
        "difference_value": float(pooled.value), "difference_error": float(pooled.error),
        "difference_over_error": float(pooled.value / pooled.error) if pooled.error > 0 else None,
        "tau_int": float(pooled.tau_int), "per_chain": per_chain,
    }


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--results", default=os.path.join(_ROOT, "results"))
    ap.add_argument("--out", default=os.path.join(_ROOT, "docs"))
    ap.add_argument("--safe", default="x1_y6")
    args = ap.parse_args(argv)

    loaded = {arm: an.load_arm(arm, args.safe, args.results) for arm in ("A", "B", "C")}
    out = {"halves": {}, "block_profile": {}, "cross_chain": {}, "spin_symmetry": {}}
    for arm in ("A", "B", "C"):
        arrays = loaded[arm]["arrays"]
        nch = an.n_chains(loaded[arm]["payload"])
        beta = float(loaded[arm]["payload"]["params"]["beta"])
        out["halves"][arm] = {nm: halves(arrays, nch, nm, beta) for nm in OBSERVABLES}
        out["block_profile"][arm] = {nm: block_profile(arrays, nch, nm, beta)
                                     for nm in OBSERVABLES}
        out["cross_chain"][arm] = {nm: cross_chain(arrays, nch, nm, beta) for nm in OBSERVABLES}
        out["spin_symmetry"][arm] = spin_symmetry(arrays, nch, beta)

    print("Halves test: is the second half of the chain consistent with the first?")
    print(f"  {'observable':<10} " + "".join(f"{'arm ' + a:>26}" for a in "ABC"))
    for nm in OBSERVABLES:
        cells = []
        for arm in "ABC":
            h = out["halves"][arm][nm]
            cells.append(f"{h['difference']:+.5f}/{h['combined_error']:.5f}"
                         f"={h['difference_over_error']:+.2f}")
        print(f"  {nm:<10} " + "".join(f"{c:>26}" for c in cells))
    print("  (arm B's first half IS arm A, bitwise: B's row is a stationarity test of arm A)")

    print("\nCross-chain gap (two seeds) -- the arm whose chains agree is the better-converged one:")
    print(f"  {'observable':<10} " + "".join(f"{'arm ' + a:>26}" for a in "ABC"))
    for nm in OBSERVABLES:
        cells = [f"{out['cross_chain'][a][nm]['gap']:+.5f}"
                 f" (chi2={out['cross_chain'][a][nm]['chi2']:.2f})" for a in "ABC"]
        print(f"  {nm:<10} " + "".join(f"{c:>26}" for c in cells))

    print("\nBlock-mean spread / naive SEM (10 blocks per chain; ~1 for a converged chain):")
    for arm in "ABC":
        cells = []
        for i in range(an.n_chains(loaded[arm]["payload"])):
            v = out["block_profile"][arm]["order_dn"][f"chain{i}"]
            cells.append(f"ch{i}={v['spread_over_naive_sem']:.1f}x")
        print(f"  arm {arm} order_dn: " + "  ".join(cells))

    print("\nExact spin symmetry, <n_up> - <n_dn> (zero at any h; the only oracle-free test here):")
    for arm in "ABC":
        s = out["spin_symmetry"][arm]
        print(f"  arm {arm}: {s['difference_value']:+.5f} +- {s['difference_error']:.5f}"
              f"  = {s['difference_over_error']:+.2f} sigma"
              f"   (tau_int={s['tau_int']:.1f})")

    payload = {
        "experiment": "P6-C/E2",
        "check": "premise check on V3 -- is arm A a converged draw from pi?",
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "point": loaded["A"]["payload"]["params"],
        "inputs": {arm: {"json_sha256": loaded[arm]["json_sha256"],
                         "npz_sha256": loaded[arm]["npz_sha256"]} for arm in ("A", "B", "C")},
        "n_blocks": N_BLOCKS,
        "observables": list(OBSERVABLES),
        "results": out,
        "note": ("Diagnostic, not a criterion.  V3's verdict stands as measured; this determines "
                 "which of its two readings holds -- arm C changed the distribution, or arm A is "
                 "not converged."),
    }
    path = os.path.join(args.out, "P6_E2_convergence_check.json")
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(e1.plain(payload), fh, indent=2, sort_keys=True)
    print(f"\nwrote {e1.rel_to_root(path)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
