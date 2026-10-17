"""P6-G -- does the predeclared T3 error actually hold?  A post-hoc check of its one assumption.

`docs/P6_G_criteria.md` section 4 defines T3's error as `hypot(sigma_C, sigma_D)`, which is correct
only if the two arms are statistically independent.  They are not obviously so: arms C and D run the
*same two seeds* (`101`, `102`) from the same `SeedSequence` spawn, over the same number of sweeps at
the same point.  The move sets differ -- that is the entire difference between the arms -- so the
trajectories differ, but the underlying random streams are shared, and nothing in the P6 record has
ever measured whether that leaves a correlation behind.

The ladders' own cross-chain chi-squared already hints that it does: arm D's `chi2/dof` for
`M_loc^2` is **0.06** at `n_tau = 64` (two chains agreeing far better than their quoted errors
permit, which is what correlation looks like) and arm C's is **9.02** at `n_tau = 32`.

This tool settles it without new sampling, using the rungs already on disk.  For every rung it

1. correlates the arm C and arm D `l_single` series measurement-by-measurement, and
2. computes the *paired* difference `M_C - M_D` at each measurement index and jackknifes its mean.

(2) is the estimator T3 should have used if the arms are correlated.  Both arms ran the same sweep
schedule with the same seeds, so measurement index `i` is the same sweep count in both, and the
pairing is meaningful rather than nominal.  Sign-weighting is carried throughout even though
`mean_sign` is exactly `1.0` here, so that the estimator is the same functional as everywhere else.

**This changes no predeclared criterion.** T3 is reported exactly as `docs/P6_G_criteria.md` fixed
it; this tool measures how much its error bar is worth.  If the paired error is much smaller, T3's
`z` values are conservative and a "not resolved" verdict is weaker than it looks.

Usage
-----
    python tools/p6g_arm_correlation.py
"""

from __future__ import annotations

import argparse
import json
import os
import sys

import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))
_ROOT = os.path.dirname(_HERE)
sys.path.insert(0, os.path.join(_ROOT, "src"))
sys.path.insert(0, _HERE)

import p6_e1_run as e1  # noqa: E402

RUNGS = (32, 64, 128)


def _load(arm: str, n_tau: int, results: str) -> tuple:
    """`(beta, per-chain l_single series)`.  `M_loc^2 = l_single / beta`, and the division is done
    here so that every number this tool prints is in `M_loc^2` units and directly comparable with
    the ladder's own table -- the first version compared raw `l_single` against `M_loc^2` values and
    was off by a factor of beta."""
    with open(os.path.join(results, f"p6g_ladder_arm{arm}.json"), encoding="utf-8") as fh:
        ladder = json.load(fh)
    rung = [r for r in ladder["rungs"] if r["n_tau"] == n_tau]
    if not rung:
        raise KeyError(f"arm {arm}: no rung n_tau={n_tau} in the ladder record")
    beta = float(rung[0]["acquisition"]["beta"])
    with np.load(os.path.join(results, f"p6g_ladder_arm{arm}_ntau{n_tau}.npz")) as npz:
        return beta, [np.asarray(npz[f"ch{i}_l_single"], dtype=float) / beta for i in range(2)]


def paired_difference(c: list, d: list) -> dict:
    """Correlation and paired-vs-hypot error for one rung.  Every series is `M_loc^2`."""
    out = {"per_chain": {}}
    pooled_diffs = []
    for i, (mc, md) in enumerate(zip(c, d)):
        if mc.shape != md.shape:
            raise ValueError(f"chain {i}: arms have different measurement counts "
                             f"{mc.shape} vs {md.shape}; the pairing is not meaningful")
        diff = md - mc                               # D - C, the sign T3 uses
        s = np.ones_like(diff)                       # mean_sign is exactly 1.0 for every arm here
        paired_val, paired_err = e1.bin_jackknife([diff], s, lambda v: v[0])
        # Each arm's own error, taken with the *same* single-channel jackknife `_weighted` uses, so
        # that hypot(sep_c, sep_d) is the predeclared T3 error and not an approximation to it.
        _, sep_c = e1.bin_jackknife([mc], s, lambda v: v[0])
        _, sep_d = e1.bin_jackknife([md], s, lambda v: v[0])
        sep_c, sep_d = float(sep_c), float(sep_d)
        out["per_chain"][f"chain{i}"] = {
            "pearson_r_M_C_M_D": float(np.corrcoef(mc, md)[0, 1]),
            "sigma_C": sep_c, "sigma_D": sep_d,
            "sigma_D_minus_C_if_independent_hypot": float(np.hypot(sep_c, sep_d)),
            "mean_D_minus_C_paired": float(paired_val),
            "sigma_D_minus_C_paired": float(paired_err),
            "hypot_over_paired": float(np.hypot(sep_c, sep_d) / paired_err) if paired_err else None,
        }
        pooled_diffs.append(diff)
    allc = np.concatenate(c)
    alld = np.concatenate(d)
    s_all = np.ones_like(allc)
    pv, pe = e1.bin_jackknife([np.concatenate(pooled_diffs)], s_all, lambda v: v[0])
    _, sc = e1.bin_jackknife([allc], s_all, lambda v: v[0])
    _, sd = e1.bin_jackknife([alld], s_all, lambda v: v[0])
    sc, sd = float(sc), float(sd)
    out["pooled"] = {
        "pearson_r_M_C_M_D": float(np.corrcoef(allc, alld)[0, 1]),
        "M_C": float(allc.mean()), "M_D": float(alld.mean()),
        "sigma_C": sc, "sigma_D": sd,
        "sigma_if_independent_hypot": float(np.hypot(sc, sd)),
        "mean_D_minus_C_paired": float(pv), "sigma_D_minus_C_paired": float(pe),
        "z_paired": float(pv / pe) if pe else None,
        "hypot_over_paired": float(np.hypot(sc, sd) / pe) if pe else None,
    }
    return out


def _separate(mc, md, s):
    """Each arm's own error on this chain, so the hypot comparison uses the same estimator."""
    _, ec = e1.bin_jackknife([mc], s, lambda v: v[0])
    _, ed = e1.bin_jackknife([md], s, lambda v: v[0])
    return float(ec), float(ed)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--results", default=os.path.join(_ROOT, "results"))
    ap.add_argument("--out", default=os.path.join(_ROOT, "results"))
    args = ap.parse_args(argv)

    out = {"experiment": "P6-G", "task": "post-hoc check of the T3 independence assumption",
           "note": "does not modify any predeclared criterion; measures the worth of T3's error bar",
           "rungs": {}}

    print("P6-G -- is the C-D difference actually independent?  (post-hoc, no sampling)\n")
    print("  rung     r(C,D)   sigma_hypot  sigma_paired   ratio   mean(D-C)   z_paired")
    for n_tau in RUNGS:
        beta, c = _load("C", n_tau, args.results)
        _, d = _load("D", n_tau, args.results)
        r = paired_difference(c, d)
        r["beta"] = beta
        r["units"] = "M_loc^2 = l_single/beta"
        out["rungs"][str(n_tau)] = r
        p = r["pooled"]
        print(f"  {n_tau:>4}    {p['pearson_r_M_C_M_D']:+.5f}   {p['sigma_if_independent_hypot']:.6f}"
              f"    {p['sigma_D_minus_C_paired']:.6f}   {p['hypot_over_paired']:.2f}"
              f"    {p['mean_D_minus_C_paired']:+.6f}   {p['z_paired']:+.2f}")
        for k, v in r["per_chain"].items():
            print(f"          {k}: r={v['pearson_r_M_C_M_D']:+.4f} "
                  f"hypot={v['sigma_D_minus_C_if_independent_hypot']:.6f} "
                  f"paired={v['sigma_D_minus_C_paired']:.6f} "
                  f"ratio={v['hypot_over_paired']:.2f}")
        print()

    # ------------------------------------------------------------------ rung-to-rung
    # T1 and T2 also assume the three rungs are independent, via hypot in T2 and via the WLS
    # weights in T1.  The same seeds (101, 102) drive every rung, so this is not obvious a priori,
    # and arm D's T1 fit has chi2/dof = 0.06 -- a fit five times tighter than the per-rung errors
    # permit, which is exactly what correlated rungs would produce.  Measured, it is not what is
    # happening: changing n_tau changes the lattice and therefore the move set, and the trajectory
    # decorrelates completely.  So the tight fit is an ordinary draw (chi2/dof = 0.06 at dof = 1 has
    # p ~ 0.19), not a sign that the errors are wrong or that the rungs share samples.
    print("Within-arm rung-to-rung correlation of the same chain's l_single series")
    print("  (same seed, same sweeps, different lattice -- tests T1/T2's independence assumption)\n")
    print("   arm   chain   r(64,128)   r(64,32)")
    out["rung_correlation"] = {}
    for arm in ("C", "D"):
        _, s64 = _load(arm, 64, args.results)
        _, s128 = _load(arm, 128, args.results)
        _, s32 = _load(arm, 32, args.results)
        per = {}
        for i in range(2):
            per[f"chain{i}"] = {
                "r_64_128": float(np.corrcoef(s64[i], s128[i])[0, 1]),
                "r_64_32": float(np.corrcoef(s64[i], s32[i])[0, 1]),
            }
            print(f"   {arm}     {i}      {per[f'chain{i}']['r_64_128']:+.4f}     "
                  f"{per[f'chain{i}']['r_64_32']:+.4f}")
        out["rung_correlation"][arm] = per
    print()

    path = os.path.join(args.out, "p6g_arm_correlation.json")
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(e1.plain(out), fh, indent=2, sort_keys=True)
        fh.flush()
        os.fsync(fh.fileno())
    print(f"wrote {e1.rel_to_root(path)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
