"""P6-B: the statistical audit of the accepted 25-point P5 scan.

Read-only over ``results/p5_coarse.jsonl``.  Writes ``docs/P6_point_diagnostics.csv`` -- one row
per ``(point, observable)`` -- and prints the summary the P6-B report is built from.

What this can and cannot do is fixed by what P5 serialised, and that boundary is the audit's most
important result, so it is stated here rather than buried:

**Available per point.**  value, the jackknife error, the blocking-curve error, ``tau_int``,
``N_eff``, the sample count, the ``OK``/``INSUFFICIENT`` flag, per-move acceptance counters, a
per-spin order histogram, and cross-chain ``chi2`` for four observables.

**Not available.**  The measurement series itself.  ``phase_scan`` never wrote it, so the
autocorrelation function, the Sokal window, the thermalisation transient, the binning *curve*, the
per-chain means, and the covariance between observables cannot be computed from the artifact.
:func:`absences` enumerates them with the reason each matters.  Nothing here estimates a quantity
that is not in the file: where a number cannot be obtained, the row says so instead of carrying a
guess.

Two inferences this script *does* make, both from recorded code constants and therefore checkable
rather than assumed:

* **The window branch of the flag cannot have fired for most pairs.**  ``tau_int`` stops at
  ``t >= SOKAL_C * total``, so ``window <= SOKAL_C * tau_int``, and the window branch needs
  ``window > WINDOW_FRACTION * n_samples``.  With ``SOKAL_C = 6.0`` and ``n = 32000`` that needs
  ``tau_int > 533.33``.  A pair below that threshold was flagged by the estimator-disagreement
  branch, not the window branch -- not "probably", but necessarily.
* **The ``error`` field is not ``max(err_tau, err_bin)``.**  ``observables._weighted`` overwrites
  ``error`` with its own jackknife over 32 bins.  ``max(err_tau, err_bin) >= err_bin`` always, so a
  single pair with ``error < binning_error`` falsifies the claim outright; this script counts them.

Usage
-----
    python tools/p6_audit.py                       # summary to stdout
    python tools/p6_audit.py --csv docs/P6_point_diagnostics.csv
"""

from __future__ import annotations

import argparse
import collections
import csv
import json
import math
import os
import statistics
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "src"))

SCAN = os.path.join(ROOT, "results", "p5_coarse.jsonl")

#: Copied from ``src/statistics.py`` so the audit can state the thresholds it reasons about without
#: importing the module.  If these ever drift from the source, the audit's inference about which
#: branch fired is void -- ``constants_agree()`` checks them against the live module.
SOKAL_C = 6.0
WINDOW_FRACTION = 0.10
AGREEMENT_TOL = 0.20

#: The per-measurement observables the record carries an ``Estimate`` for.
PHYSICS = ("n_up", "n_dn", "D_occ", "M_loc^2", "chi_loc")
ORDER = ("order_up", "order_dn")
ESTIMATED = PHYSICS + ORDER

#: The four names the solver computes a cross-chain chi2 for (``src/observables.py``).  The other
#: observables have no chain-consistency check at all; see P6-B finding F6.
CHI2_NAMES = ("n_up", "D_occ", "M_loc^2", "chi_loc")


def constants_agree() -> list:
    """Compare the copied constants with the live module; return a list of disagreements.

    ``src/statistics.py`` shadows the standard library's ``statistics``, and this module needs the
    standard one (for ``median``), so the standard one is already in ``sys.modules`` by the time
    this runs and a plain ``import statistics`` would silently return the wrong file.  Loading the
    solver module from its path under a private name avoids the collision entirely -- and avoiding
    it matters, because a check that quietly compared the audit against the stdlib would pass while
    verifying nothing.
    """
    import importlib.util
    path = os.path.join(ROOT, "src", "statistics.py")
    spec = importlib.util.spec_from_file_location("_p6_solver_statistics", path)
    live = importlib.util.module_from_spec(spec)
    # ``@dataclass`` looks its own module up in ``sys.modules``, so the module must be registered
    # before it executes.  The private name keeps it from displacing the stdlib ``statistics``.
    sys.modules[spec.name] = live
    spec.loader.exec_module(live)
    out = []
    for name, mine in (("SOKAL_C", SOKAL_C), ("WINDOW_FRACTION", WINDOW_FRACTION),
                       ("AGREEMENT_TOL", AGREEMENT_TOL)):
        theirs = getattr(live, name, None)
        if theirs is None:
            out.append(f"{name}: not found in src/statistics.py")
        elif float(theirs) != float(mine):
            out.append(f"{name}: audit says {mine}, src/statistics.py says {theirs}")
    return out


def load(path: str = SCAN) -> list:
    with open(path, encoding="utf-8") as f:
        rows = [json.loads(line) for line in f if line.strip()]
    return [r for r in rows if "key" in r]


def rows_for_point(rec: dict) -> list:
    """One flat row per (point, observable), plus the derived columns the report reasons about."""
    obs = rec["observables"]
    cfg = rec["config"]
    n_pooled = cfg["n_meas"] * len(cfg["seeds"])
    # window <= SOKAL_C * tau_int, and the window branch needs window > WINDOW_FRACTION * n.
    tau_threshold = WINDOW_FRACTION * n_pooled / SOKAL_C
    hist = rec.get("order_histogram", {})
    hist_n = {sp: sum(hist[sp]) for sp in hist} if hist else {}

    out = []
    for name in ESTIMATED:
        d = obs[name]
        err, binerr, tau = d["error"], d["binning_error"], d["tau_int"]
        row = {
            "point": rec["key"],
            "x": rec["params"]["x"],
            "y": rec["params"]["y"],
            "U": rec["params"]["U"],
            "eps_d": rec["params"]["eps_d"],
            "observable": name,
            "group": "physics" if name in PHYSICS else "order",
            "value": d["value"],
            "error": err,
            "binning_error": binerr,
            "tau_int": tau,
            "n_eff": d["n_eff"],
            "n_samples": d["n_samples"],
            "status": d["status"],
            "error_over_binning": err / binerr if binerr else float("nan"),
            # falsifies "error == max(err_tau, err_bin)", since that max is always >= binning_error
            "max_of_two_claim_holds": err >= binerr,
            # the window branch is *impossible* here, so the flag must be the agreement branch
            "window_branch_impossible": tau <= tau_threshold,
            "chi2": "",
            "chi2_p": "",
            "note": "",
        }
        if name in rec.get("chi2_over_chains", {}):
            row["chi2"] = rec["chi2_over_chains"][name]["chi2"]
            row["chi2_p"] = rec["chi2_over_chains"][name]["p"]
        out.append(row)

    # Single-chain histogram against the two-chain pooled value, for the order observables only.
    for name, spin in (("order_up", "up"), ("order_dn", "dn")):
        if spin not in hist:
            continue
        h = hist[spin]
        n = hist_n[spin]
        hmean = sum(i * c for i, c in enumerate(h)) / n
        pooled = obs[name]["value"]
        gap = 2.0 * (pooled - hmean)  # == mean(chain 1) - mean(chain 0)
        for row in out:
            if row["observable"] != name:
                continue
            row["hist_n"] = n
            row["hist_mean"] = hmean
            row["implied_chain_gap"] = gap
            row["implied_chain_gap_rel"] = abs(gap) / hmean if hmean else float("nan")
            if n != n_pooled // 2:
                row["note"] += f"histogram holds {n} samples, not {n_pooled // 2}; "
            if abs(hmean - pooled) > 1e-12:
                row["note"] += ("histogram mean != pooled value: the histogram is chain 0 alone "
                                "(src/phase_scan.py:340), the value is the two-chain pooled mean; ")
    return out


def absences(rec: dict) -> list:
    """Diagnostics P6-B asks for that the artifact cannot supply, with why each matters."""
    return [
        ("autocorrelation function rho(t)",
         "not serialised",
         "tau_int and its window are summaries of it; a multi-exponential or very slow tail is "
         "invisible, and that is exactly the regime the flags point at"),
        ("Sokal window W",
         "omitted by _estimate_dict (src/phase_scan.py)",
         "decides which branch of the INSUFFICIENT flag fired; can be bounded but not read"),
        ("binning plateau (b_lo, b_hi)",
         "omitted by _estimate_dict",
         "says whether the blocking curve actually flattened, or whether err_bin is just its last "
         "unconverged point"),
        ("err_tau",
         "not serialised (only its max with err_bin, and that only in estimate())",
         "needed to see the sign and size of the tau_int-vs-binning disagreement"),
        ("per-chain means and errors",
         "computed by observables.py, dropped by the phase_scan serialiser",
         "turns the chain-disagreement analysis from an inference into a read; four floats per "
         "observable per point"),
        ("covariance of n_up and n_dn",
         "not serialised",
         "the stored n_d error is hypot(...), which assumes zero covariance"),
        ("the measurement series l_up, l_dn, l_up_dn, l_single, k_up, k_dn",
         "not serialised",
         "blocks any independent recomputation of the error bars or the equilibration check"),
    ]


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--scan", default=SCAN)
    ap.add_argument("--csv", default=os.path.join(ROOT, "docs", "P6_point_diagnostics.csv"))
    args = ap.parse_args(argv)

    bad = constants_agree()
    if bad:
        print("CONSTANT DRIFT -- the audit's inference about the flag is void:")
        for b in bad:
            print("  " + b)
        return 2

    pts = load(args.scan)
    all_rows = [r for rec in pts for r in rows_for_point(rec)]

    # Explicit column order rather than "whatever the first row happened to carry": the order
    # observables gain four histogram columns that the physics observables do not have, so a
    # field list taken from row 0 would drop them.
    cols = ["point", "x", "y", "U", "eps_d", "observable", "group", "value", "error",
            "binning_error", "tau_int", "n_eff", "n_samples", "status", "error_over_binning",
            "max_of_two_claim_holds", "window_branch_impossible", "chi2", "chi2_p",
            "hist_n", "hist_mean", "implied_chain_gap", "implied_chain_gap_rel", "note"]
    with open(args.csv, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=cols, restval="")
        w.writeheader()
        w.writerows(all_rows)

    n_pooled = pts[0]["config"]["n_meas"] * len(pts[0]["config"]["seeds"])
    tau_threshold = WINDOW_FRACTION * n_pooled / SOKAL_C

    print(f"scan            : {args.scan}")
    print(f"points          : {len(pts)}   (pooled samples per point: {n_pooled})")
    print(f"rows written    : {len(all_rows)}  -> {args.csv}")
    print(f"constants       : SOKAL_C={SOKAL_C}  WINDOW_FRACTION={WINDOW_FRACTION}  "
          f"AGREEMENT_TOL={AGREEMENT_TOL}  (agree with src/statistics.py)")

    # ---------------------------------------------------------------- flag census
    flagged = [r for r in all_rows if r["status"] == "INSUFFICIENT"]
    print(f"\n--- flag census ---")
    print(f"flagged (point, observable) pairs : {len(flagged)} of {len(all_rows)}")
    per = collections.Counter(r["observable"] for r in flagged)
    for name in ESTIMATED:
        print(f"  {name:10s} {per[name]:2d}/25 points")
    pts_flag_physics = {r["point"] for r in flagged if r["group"] == "physics"}
    pts_flag_all = {r["point"] for r in flagged}
    print(f"points with >=1 flagged physics observable : {len(pts_flag_physics)}/25")
    print(f"points with >=1 flagged observable at all  : {len(pts_flag_all)}/25")

    # ---------------------------------------------------------------- trigger branch
    win_imposs = [r for r in flagged if r["window_branch_impossible"]]
    print(f"\n--- which branch of the flag fired ---")
    print(f"window branch needs tau_int > {tau_threshold:.2f}; "
          f"flagged pairs below it: {len(win_imposs)}/{len(flagged)}")
    print(f"  => for {len(win_imposs)} pairs the flag is the estimator-disagreement branch, "
          f"necessarily")
    maybe = [r for r in flagged if not r["window_branch_impossible"]]
    for r in maybe:
        print(f"  possibly the window branch: {r['point']} {r['observable']} "
              f"(tau_int={r['tau_int']:.0f})")

    # ---------------------------------------------------------------- max-of-two claim
    viol = [r for r in all_rows if not r["max_of_two_claim_holds"]]
    ratios = [r["error_over_binning"] for r in all_rows]
    print(f"\n--- is error == max(err_tau, err_bin)? ---")
    print(f"pairs with error < binning_error : {len(viol)}/{len(all_rows)}  "
          f"(the claim is falsified if this is non-zero)")
    print(f"error/binning_error: min {min(ratios):.3f}  median {statistics.median(ratios):.3f}  "
          f"max {max(ratios):.3f}")

    # ---------------------------------------------------------------- chi2
    tests = [(r["point"], r["observable"], r["chi2"], r["chi2_p"])
             for r in all_rows if r["chi2"] != ""]
    print(f"\n--- cross-chain chi2 (dof=1), {len(tests)} tests ---")
    for a in (0.05, 0.01, 0.001):
        obs = sum(1 for *_, p in tests if p < a)
        print(f"  p < {a:<5}: observed {obs:2d}, expected under the null {len(tests) * a:.1f}")
    tests.sort(key=lambda t: t[3])
    print("  most discrepant:")
    for k, o, c, p in tests[:5]:
        print(f"    {k:22s} {o:9s} chi2={c:8.3f} p={p:.3e}")
    covered = {o for _, o, _, _ in tests}
    print(f"  observables with a chain check   : {sorted(covered)}")
    print(f"  observables with NO chain check  : "
          f"{[n for n in ESTIMATED if n not in covered]}  <- the two flagged at 25/25")

    # ---------------------------------------------------------------- single-chain histogram
    hr = [r for r in all_rows if "hist_mean" in r]
    gaps = sorted(hr, key=lambda r: -r["implied_chain_gap_rel"])
    print(f"\n--- order histogram is chain 0 only (src/phase_scan.py:340) ---")
    print(f"  histogram sample counts: {sorted({r['hist_n'] for r in hr})} "
          f"(pooled is {n_pooled})")
    print(f"  implied relative chain gap in <k>: median "
          f"{statistics.median([r['implied_chain_gap_rel'] for r in hr]):.1%}, "
          f"max {gaps[0]['implied_chain_gap_rel']:.1%} at "
          f"{gaps[0]['point']} {gaps[0]['observable']}")
    print(f"  pairs with a gap above 20%: "
          f"{sum(1 for r in hr if r['implied_chain_gap_rel'] > 0.20)}/{len(hr)}")

    # ---------------------------------------------------------------- fields with no uncertainty
    print(f"\n--- observables stored without an uncertainty or a flag ---")
    print(f"  C_eff    : bare float -- no error, no tau_int, no status")
    print(f"  n_d      : value + error only, error = hypot(err_n_up, err_n_dn) (zero covariance "
          f"assumed), no tau_int / n_eff / status")

    # ---------------------------------------------------------------- bottlenecks
    print(f"\n--- ranked statistical bottlenecks ---")
    rank = sorted(
        ESTIMATED,
        key=lambda n: -max(r["tau_int"] for r in all_rows if r["observable"] == n),
    )
    print(f"  {'observable':10s} {'flagged':>8s} {'tau_int range':>18s} {'N_eff range':>18s} "
          f"{'chain check':>11s}")
    for n in rank:
        rs = [r for r in all_rows if r["observable"] == n]
        tau = [r["tau_int"] for r in rs]
        neff = [r["n_eff"] for r in rs]
        print(f"  {n:10s} {per[n]:3d}/25   {min(tau):7.1f} - {max(tau):7.1f}   "
              f"{min(neff):7.1f} - {max(neff):8.1f}   "
              f"{'yes' if n in CHI2_NAMES else 'NO':>11s}")

    print(f"\n--- what the artifact cannot answer ---")
    for what, why, matters in absences(pts[0]):
        print(f"  {what}\n      absent because: {why}\n      matters because: {matters}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
