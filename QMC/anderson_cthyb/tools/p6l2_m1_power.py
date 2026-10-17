"""P6-L2 task 4 support -- the out-of-sample power check for M1'.

``tools/p6l2_m1.py`` calibrates the corrected denominator on the frozen 72-chain dataset.  Task 4
forbids using that same dataset as both calibration and validation evidence, so the corrected
criterion has to be checked against data it was not fitted to.  The P6-C/E1 five-point run is that
data: it is a *different* dataset (different chains, different seeds, a different sampler
configuration, two chains of 16 000 samples at each of five points) and four of its five points are
points the 72-chain dataset does not contain at all.

What it can and cannot show, stated up front so the result is not over-read:

* It **can** show that M1' retains the two failures the frozen M1 was credited with detecting.
  This is the property that is actually at risk when a denominator is corrected: fixing a
  too-small sigma necessarily weakens the test, and the question is whether it is weakened past
  the true positives it was built to catch.  P6-K records those true positives at -5.64 sigma
  and +5.26 sigma, both at the P6-C/E1 points, so this file is the direct evidence.
* It **cannot** serve as a null-calibration sample.  Two of its ten chains carry the defect it
  was selected for, so the spread of z over the ten chains is a *power* sample, not a size sample.
  The size calibration comes from the 72 chains (`results/p6l2_m1.json`).
* It measures rho = sigma(difference) / sigma_hypot at five physically very different points,
  spanning tau_int from ~1 to ~410 and n_up from 0.29 to 0.81.  That is the evidence for whether a
  single conservative constant may be transferred across the map, or whether rho has to be
  estimated point by point.

Read-only with respect to every input.  Writes results/p6l2_m1_power.json.
"""

from __future__ import annotations

import json
import math
import os
import sys
from datetime import datetime, timezone

import numpy as np

_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
for _p in (os.path.join(_ROOT, "src"), os.path.join(_ROOT, "tools")):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import p6l1_analyze as L1  # noqa: E402

BETA = 10.0
OUT = os.path.join(_ROOT, "results", "p6l2_m1_power.json")

# The five P6-C/E1 points, named as their result files are named.
POINTS = ("x0.25_y6", "x0.5_y6", "x1_y3", "x1_y6", "x0_y1")
# (x, y) as recorded in the file names and in P6-K.
POINT_XY = {"x0.25_y6": (0.25, 6.0), "x0.5_y6": (0.5, 6.0), "x1_y3": (1.0, 3.0),
            "x1_y6": (1.0, 6.0), "x0_y1": (0.0, 1.0)}
# P6-K's recorded M1 true positives, so the check is against a frozen number and not against
# whatever this script happens to reproduce.
RECORDED_TRUE_POSITIVES = {
    (0.25, 6.0): {"z_hypot": +5.26, "n_up": 0.7194, "n_dn": 0.9120, "_note": "P6-K table line (0.25,6)"},
    (1.00, 6.0): {"z_hypot": -5.64, "n_up": 0.7194, "n_dn": 0.9120, "_note": "P6-K eq. line (1.00,6)"},
}
# Only one of the two recorded rows carries n_up/n_dn (the (1,6) row); the (0.25,6) row is recorded
# by its asymmetry alone.  Reproducing both z's is the check; the n's are a secondary tie-out.


def sha256_file(path: str) -> str:
    import hashlib
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def pooled_pair(path: str) -> tuple:
    """The pooled two-chain series for one E1 point.

    ``pooled_n_up`` is the concatenation of the two chains' ``l_up`` (extensive) series, and its
    mean is the level n_up, so it is already in the right units and is divided by nothing.  That
    was verified against the recorded 0.71944384765625 at (1,6) before this file was written.
    """
    z = np.load(path, allow_pickle=True)
    return z["pooled_n_up"].astype(float), z["pooled_n_dn"].astype(float)


def measure(path: str) -> dict:
    up, dn = pooled_pair(path)
    eu, ed = L1.est(up), L1.est(dn)
    gap = up - dn
    eg = L1.est(gap)
    sigma_hypot = float(math.hypot(eu["error"], ed["error"]))
    sigma_paired = float(eg["error"])
    g = float(eu["value"] - ed["value"])
    return {
        "n_samples": int(up.size),
        "n_up": float(eu["value"]), "n_dn": float(ed["value"]), "gap": g,
        "sigma_hypot": sigma_hypot, "sigma_paired": sigma_paired,
        "rho": sigma_paired / sigma_hypot,
        "z_hypot": g / sigma_hypot, "z_paired": g / sigma_paired,
        "tau_int_gap": eg["tau_int"], "tau_int_up": eu["tau_int"], "tau_int_dn": ed["tau_int"],
        "status_up": eu["status"], "status_dn": ed["status"], "status_gap": eg["status"],
        "window_gap": eg["window"], "n_eff_gap": eg["n_eff"],
        # rho is what the hypot denominator omits; the share of the paired variance that the
        # covariance term supplies is the same fact in the other direction.
        "share_of_variance_from_covariance": 1.0 - (sigma_hypot / sigma_paired) ** 2,
    }


def per_chain(path: str) -> list:
    """The same measurement chain by chain, so the max-statistic route is available too."""
    z = np.load(path, allow_pickle=True)
    out = []
    for ci in (0, 1):
        up = z[f"ch{ci}_l_up"].astype(float) / BETA
        dn = z[f"ch{ci}_l_dn"].astype(float) / BETA
        eu, ed = L1.est(up), L1.est(dn)
        eg = L1.est(up - dn)
        sh = float(math.hypot(eu["error"], ed["error"]))
        sp = float(eg["error"])
        g = float(eu["value"] - ed["value"])
        out.append({"chain": ci, "n_up": float(eu["value"]), "n_dn": float(ed["value"]),
                    "sigma_hypot": sh, "sigma_paired": sp, "rho": sp / sh,
                    "z_hypot": g / sh, "z_paired": g / sp,
                    "tau_int_gap": eg["tau_int"], "status_gap": eg["status"]})
    return out


def main(argv=None) -> int:
    print("P6-L2 task 4 support -- out-of-sample power check for M1' on the P6-C/E1 five-point run")
    results = {}
    inputs = {}
    for pt in POINTS:
        path = os.path.join(_ROOT, "results", f"p6_e1_{pt}.npz")
        if not os.path.exists(path):
            print(f"  !! missing {path}")
            return 1
        inputs[pt] = {"path": os.path.relpath(path, _ROOT), "sha256": sha256_file(path)}
        m = measure(path)
        m["per_chain"] = per_chain(path)
        m["x"], m["y"] = POINT_XY[pt]
        results[pt] = m
        print(f"  {pt:10s} n_up={m['n_up']:.4f} n_dn={m['n_dn']:.4f} gap={m['gap']:+.5f} "
              f"rho={m['rho']:.4f} z_hypot={m['z_hypot']:+.3f} z_paired={m['z_paired']:+.3f} "
              f"| tau_gap={m['tau_int_gap']:.1f} n_eff={m['n_eff_gap']:.0f}")

    # Tie out the two recorded true positives.  Both are *pooled* statistics of the two chains;
    # checking them as such is the only comparison that is apples to apples with P6-K's record.
    tie_out = {}
    for (x, y), rec in RECORDED_TRUE_POSITIVES.items():
        pt = next(p for p in POINTS if POINT_XY[p] == (x, y))
        got = results[pt]["z_hypot"]
        tie_out[f"({x},{y})"] = {
            "recorded_z_hypot": rec["z_hypot"], "reproduced_z_hypot": got,
            "difference": got - rec["z_hypot"],
            "reproduced": bool(abs(got - rec["z_hypot"]) <= 0.01),
            "corrected_z_paired": results[pt]["z_paired"],
            "survives_a_3_sigma_cut": bool(abs(results[pt]["z_paired"]) > 3.0),
        }
    print()
    for k, v in tie_out.items():
        print(f"  true positive {k}: recorded {v['recorded_z_hypot']:+.2f} -> reproduced "
              f"{v['reproduced_z_hypot']:+.2f} (diff {v['difference']:+.3f}, "
              f"tie-out {v['reproduced']}); corrected {v['corrected_z_paired']:+.3f} "
              f"-> survives 3-sigma: {v['survives_a_3_sigma_cut']}")

    rhos = [results[p]["rho"] for p in POINTS]
    taus = [results[p]["tau_int_gap"] for p in POINTS]
    # The five points, plus the six cells of the 72-chain set, are the whole of the measured
    # evidence for whether rho may be treated as a constant across the map.
    print()
    print(f"  rho over the 5 E1 points : min {min(rhos):.4f} median {np.median(rhos):.4f} "
          f"max {max(rhos):.4f}")
    print(f"  tau_int(gap) spans {min(taus):.2f} .. {max(taus):.2f} "
          f"({max(taus)/max(min(taus), 1e-9):.0f}x dynamic range)")

    payload = {
        "stage": "P6-L2", "task": "4 support -- out-of-sample power check for M1'",
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "new_sampling": False,
        "why_this_file_exists": (
            "Task 4 forbids using the 72 chains as both calibration and validation evidence.  The "
            "72 chains calibrate the corrected denominator (results/p6l2_m1.json); this file "
            "validates the corrected criterion against chains and points it was not fitted to.  "
            "It is a POWER sample (two of its ten chains carry the defect), not a size sample."),
        "recorded_true_positives_source": ("docs/P6_K_production_criteria.md line 48 and "
                                           "docs/P6_K_decision_report.md line 339/353"),
        "inputs": inputs,
        "points": results,
        "true_positive_tie_out": tie_out,
        "rho_across_e1_points": {"min": float(min(rhos)), "median": float(np.median(rhos)),
                                 "max": float(max(rhos)), "n_points": len(rhos)},
        "tau_int_gap_dynamic_range": {"min": float(min(taus)), "max": float(max(taus))},
    }
    with open(OUT, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(payload, fh, indent=1, sort_keys=False)
        fh.write("\n")
    print(f"  -> {os.path.relpath(OUT, _ROOT)}")
    return 0 if all(v["reproduced"] for v in tie_out.values()) else 1


if __name__ == "__main__":
    raise SystemExit(main())
