"""P6-L2 task 4 support -- the operating characteristic of M2' in the sample size.

A corrected criterion that never fires is not a correction, it is a deletion.  This file shows that
M2' still refuses to certify an error when the error cannot be certified, by truncating the frozen
chains to progressively shorter prefixes -- existing data, no new sampling -- and recording what
M2' says at each length.

The shape it is looking for is specific and it is the whole point of the redesign:

* **Clause (a) must fire as N falls.**  rel_sd(sigma) is a function of the effective sample
  N/(2 tau), so truncating a chain must drive it up without limit, and the fraction of chains M2'
  refuses to certify must go to 1.
* **The verdict it fires must be UNCERTIFIED, not FAIL.**  The frozen M2 reported the same
  situation as a gate failure, which invalidated a map point for a reason that was about the
  sweep count and not about the impurity.  M2' reports it as a stated statistical shortfall and
  says how many sweeps it would take.

The second column of the table is therefore the answer to "what is the minimum effective sample
requirement", measured rather than asserted.

Read-only with respect to every input.  Writes results/p6l2_m2_power.json.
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
OUT = os.path.join(_ROOT, "results", "p6l2_m2_power.json")
CELL = "x1_y6_ntau128_D"
N_FULL = 16000
LADDER = (500, 1000, 2000, 4000, 8000, 16000)
REL_SD_CERTIFY_MAX = 0.15
SERIES = ("M_loc2", "n_up", "n_dn", "D_occ", "occ_gap", "order_gap")


def rel_sd_of_sigma(e: dict) -> float:
    w = e["window"] or 0
    n = e["n_samples"]
    n_eff = max(e["n_eff"] or 1.0, 1.0)
    return 0.5 * math.sqrt(2.0 * (2.0 * w + 1.0) / n + 2.0 / n_eff)


def main(argv=None) -> int:
    print(f"P6-L2 task 4 support -- M2' operating characteristic vs sample size (cell {CELL})")
    arrs = []
    for i in range(12):
        z = np.load(os.path.join(_ROOT, "results", f"p6l1_{CELL}_ch{i:02d}.npz"),
                    allow_pickle=True)
        arrs.append(z)

    rows = {}
    for n in LADDER:
        per_series = {}
        for s in SERIES:
            recs = []
            for z in arrs:
                a = z
                ser = {"M_loc2": a["l_single"], "n_up": a["l_up"], "n_dn": a["l_dn"],
                       "D_occ": a["l_up_dn"],
                       "occ_gap": a["l_up"].astype(float) - a["l_dn"].astype(float),
                       "order_gap": a["k_up"].astype(float) - a["k_dn"].astype(float)}[s]
                ser = np.asarray(ser, dtype=float) / (BETA if s not in ("order_gap",) else 1.0)
                e = L1.est(ser[:n])
                recs.append({"q": abs(e["tau_int_error"] - e["binning_error"]) / e["binning_error"],
                             "rel_sd": rel_sd_of_sigma(e), "n_eff": e["n_eff"],
                             "tau_int": e["tau_int"], "window": e["window"],
                             "window_ok": bool(e["window"] is not None
                                               and e["window"] <= 0.10 * e["n_samples"]),
                             "frozen_status": e["status"]})
            unc = sum(1 for r in recs if r["rel_sd"] > REL_SD_CERTIFY_MAX)
            per_series[s] = {
                "n": n,
                "n_eff_median": float(np.median([r["n_eff"] for r in recs])),
                "rel_sd_median": float(np.median([r["rel_sd"] for r in recs])),
                "rel_sd_max": float(max(r["rel_sd"] for r in recs)),
                "q_median": float(np.median([r["q"] for r in recs])),
                "n_uncertified": unc, "frac_uncertified": unc / len(recs),
                "n_window_clause_fail": sum(1 for r in recs if not r["window_ok"]),
                "n_frozen_insufficient": sum(1 for r in recs
                                             if r["frozen_status"] != "OK"),
                "m2_prime_verdict": "CERTIFIED" if unc == 0 else "UNCERTIFIED",
            }
        rows[n] = per_series
        core = per_series["M_loc2"]
        og = per_series["order_gap"]
        print(f"  N={n:6d}  M_loc2: n_eff={core['n_eff_median']:8.0f} "
              f"rel_sd={core['rel_sd_median']:.4f} q={core['q_median']:.4f} "
              f"uncert={core['n_uncertified']:2d}/12 -> {core['m2_prime_verdict']:12s}"
              f" | order_gap: n_eff={og['n_eff_median']:7.0f} rel_sd={og['rel_sd_median']:.4f} "
              f"uncert={og['n_uncertified']:2d}/12")

    # The measured minimum-N curve: the sweep count at which the median chain of each series
    # becomes certifiable at the stated bar.
    minima = {}
    for s in SERIES:
        vals = [(n, rows[n][s]["rel_sd_median"]) for n in LADDER]
        ok = [n for n, r in vals if r <= REL_SD_CERTIFY_MAX]
        minima[s] = {
            "certifiable_at_min_N": (min(ok) if ok else None),
            "rel_sd_at_full_N": rows[N_FULL][s]["rel_sd_median"],
            "verdict_at_full_N": rows[N_FULL][s]["m2_prime_verdict"],
            "_reading": ("the smallest ladder rung whose MEDIAN chain meets the certification bar; "
                         "None means no rung in the ladder does, which for order_gap is the "
                         "measured statement that 16000 sweeps is not enough for it"),
        }
    print()
    for s, v in minima.items():
        print(f"  {s:10s} certifiable at N >= {v['certifiable_at_min_N']} "
              f"(rel_sd at full N = {v['rel_sd_at_full_N']:.4f}, {v['verdict_at_full_N']})")

    payload = {
        "stage": "P6-L2", "task": "4 support -- M2' operating characteristic",
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "new_sampling": False,
        "method": ("prefix truncation of the frozen chain at rung 128, arm D; the criterion is "
                   "re-evaluated on each prefix.  Clause (b), the bootstrap family-wise p-value, "
                   "is not evaluated here because clause (a) is designed to decide first at short "
                   "N and the two are not independent statements."),
        "cell": CELL, "ladder": list(LADDER), "rel_sd_certify_max": REL_SD_CERTIFY_MAX,
        "series": list(SERIES),
        "table": {str(n): rows[n] for n in LADDER},
        "measured_minimum_n": minima,
    }
    with open(OUT, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(payload, fh, indent=1, sort_keys=False)
        fh.write("\n")
    print(f"  -> {os.path.relpath(OUT, _ROOT)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
