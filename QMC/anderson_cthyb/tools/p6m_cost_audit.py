"""P6-M cost audit -- the pre-declared cost rule, checked against completed work before it is used.

Why this exists
---------------
``docs/P6_M_design.md`` section 5 pre-declares a stop rule: if a cell's measured cost exceeds 3x its
projection the run stops before the next cell.  The same section states the condition under which
that rule is allowed to mean anything:

    "a cost instrument that has not been checked against completed work is not an instrument."

That is the lesson of P6-L1, whose section-12 budget rule was applied as written to a single probe
chain inside a warm-up transient and projected 9.72 h for work that took 2 823 s.  So this tool does
the checking *first* and reports it, and it does so on the **accepted** P6-L1 record -- work that is
not P6-M's to reinterpret -- as well as on P6-M's own chains.

What is reported
----------------
1. **The projection's own basis.**  ``tools/p6m_run.py`` projects a cell from the *settled median*
   per-chain rate at the same arm and rung.  The median of a heavy-tailed per-chain distribution is
   not the cell total, and the ratio between them is measured here rather than assumed.
2. **The calibration of the 3x rule on the accepted record.**  Each accepted P6-L1 cell against the
   extrapolation of *its own* measured median rate at *its own* rung and chain count -- i.e. the same
   estimator the P6-M projection uses, applied to work whose cost is already known.  A rule that
   fires on the accepted reference is a statement about the rule, not about the new point.
3. **The per-chain spread.**  The accepted arm-D rung-128 cell contains chains from 2.005 to
   9.710 ms/sweep -- a factor 4.84 -- so a *per-chain* 3x test would have fired on accepted work.
4. **Whether per-chain cost is configurational.**  Correlations of per-chain ms/sweep with the
   accepted-M1 count, the M1 proposal count, the split/merge acceptance and the mean expansion
   order.  If cost were set by the physics these would be strong; this is the measurement that
   decides whether a per-chain cost excursion is a fact about the point or about the process.
5. **P6-M's own chains**, the same quantities, so the two points are read on one basis.

Read-only with respect to every input.  Writes ``results/p6m_cost_audit.json``.
"""

from __future__ import annotations

import argparse
import json
import os
from datetime import datetime, timezone

import numpy as np

_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

P6M_LEDGER = os.path.join(_ROOT, "results", "p6m_run_ledger.json")
OUT = os.path.join(_ROOT, "results", "p6m_cost_audit.json")

#: The P6-M projection, restated from tools/p6m_run.py so the arithmetic is auditable:
#: P6-L1's settled measured medians at n_tau = 128.
PROJECTION_MS = {"D": 2.492, "E": 1.769}
SWEEPS = 19000
CHAINS = 12
COST_FACTOR_STOP = 3.0

#: The six accepted P6-L1 cells of the same point, from the frozen Tier-1 exposure.
REFERENCE_CELLS = (
    ("x1_y6_ntau64_D", "D"), ("x1_y6_ntau96_D", "D"), ("x1_y6_ntau128_D", "D"),
    ("x1_y6_ntau64_E", "E"), ("x1_y6_ntau96_E", "E"), ("x1_y6_ntau128_E", "E"),
)
P6M_CELLS = (("x0_y6_ntau128_D", "D"), ("x0_y6_ntau128_E", "E"))


def sidecar_stats(path: str) -> dict:
    """Per-chain timing plus the configuration statistics cost could be a function of."""
    sc = json.load(open(path, encoding="utf-8"))
    sweeps = sc.get("sweeps_per_chain")
    rows = {}
    for name, c in sorted(sc.get("per_chain", {}).items()):
        t = c.get("attempt_accept_table", {})
        m1 = {k: v for k, v in t.items() if k.startswith("insert_remove")}
        sm = {k: v for k, v in t.items() if k.startswith("split_merge")}
        oh = c.get("order_histogram", {})
        orders = []
        for s in ("up", "dn"):
            a = np.asarray(oh.get(s, []), dtype=float)
            if a.sum():
                orders.append(float((np.arange(a.size) * a).sum() / a.sum()))
        rows[name] = {
            "seed": c.get("seed"),
            "wall_seconds": c.get("wall_seconds"), "cpu_seconds": c.get("cpu_seconds"),
            "ms_per_sweep_wall": (1000.0 * c["wall_seconds"] / sweeps) if sweeps else None,
            "ms_per_sweep_cpu": (1000.0 * c["cpu_seconds"] / sweeps) if sweeps else None,
            "wall_over_cpu": ((c["wall_seconds"] / c["cpu_seconds"])
                              if c.get("cpu_seconds") else None),
            "insert_remove_attempted": int(sum(v["attempted"] for v in m1.values())),
            "insert_remove_proposed": int(sum(v["proposed"] for v in m1.values())),
            "insert_remove_accepted": int(sum(v["accepted"] for v in m1.values())),
            "split_merge_proposed": int(sum(v["proposed"] for v in sm.values())),
            "split_merge_accepted": int(sum(v["accepted"] for v in sm.values())),
            "mean_order": float(np.mean(orders)) if orders else None,
            "mean_sign": c.get("mean_sign"),
        }
    first = next(iter(sc.get("per_chain", {}).values()), {})
    return {"cell": sc.get("cell"), "sampler_class": sc.get("sampler_class"),
            "arm": sc.get("arm"), "n_tau": sc.get("n_tau"),
            "m1_repeats": first.get("m1_repeats"),
            "sweeps_per_chain": sweeps, "per_chain": rows}


def correlations(rows: dict) -> dict:
    """Correlate per-chain cost with the configuration statistics it could be a function of.

    ``None`` when a series is constant (fewer than three chains, or no spread) -- reported as
    ``null``, never as 0, because a correlation that cannot be computed is not a correlation of zero.
    """
    keys = ("insert_remove_accepted", "insert_remove_proposed", "split_merge_accepted",
            "split_merge_proposed", "mean_order")
    ms = np.array([r["ms_per_sweep_wall"] for r in rows.values()], dtype=float)
    out = {"n_chains": int(ms.size)}
    for k in keys:
        v = np.array([r[k] for r in rows.values()], dtype=float)
        out[f"corr_ms_per_sweep_vs_{k}"] = (
            float(np.corrcoef(ms, v)[0, 1])
            if ms.size > 2 and ms.std() > 0 and v.std() > 0 else None)
    if ms.size:
        out["ms_per_sweep_min"] = float(ms.min())
        out["ms_per_sweep_median"] = float(np.median(ms))
        out["ms_per_sweep_max"] = float(ms.max())
        out["max_over_median"] = (float(ms.max() / np.median(ms)) if np.median(ms) > 0 else None)
    return out


def cost_row(cell: str, stats: dict, arm: str, projection_ms: float,
             chains_declared: int = CHAINS) -> dict:
    """One cell against a projection stated as a per-sweep rate.

    ``projection_ms`` is the rate the projection is built from: for P6-M it is P6-L1's settled median
    at the same arm and rung (the rule as pre-declared); for a reference cell it is that cell's own
    measured median rate, so the reference is judged by the same estimator rather than by a number
    taken from a different rung.
    """
    rows = stats["per_chain"]
    sweeps = stats["sweeps_per_chain"] or SWEEPS
    cpu = np.array([r["cpu_seconds"] for r in rows.values()], dtype=float)
    wall = np.array([r["wall_seconds"] for r in rows.values()], dtype=float)
    proj = projection_ms * sweeps * chains_declared / 1000.0
    complete = len(rows) == chains_declared
    return {
        "cell": cell, "arm": arm, "n_chains_present": len(rows),
        "n_chains_declared": chains_declared, "complete": bool(complete),
        "n_tau": stats["n_tau"], "m1_repeats": stats["m1_repeats"],
        "measured_cpu_seconds": float(cpu.sum()) if cpu.size else 0.0,
        "measured_wall_seconds": float(wall.sum()) if wall.size else 0.0,
        "projection_ms_per_sweep": projection_ms,
        "projected_seconds": proj,
        # The rule as written in the design document, evaluated on the cell total exactly as the
        # frozen driver evaluates it (tools/p6m_run.py line 342: cell cpu_seconds vs cell_seconds).
        "ratio_cpu_to_projection": (float(cpu.sum() / proj) if complete else None),
        "ratio_wall_to_projection": (float(wall.sum() / proj) if complete else None),
        "stop_threshold_ratio": COST_FACTOR_STOP,
        "would_trigger_stop": (bool(cpu.sum() / proj > COST_FACTOR_STOP) if complete else None),
        # A projection extrapolates a median; a complete cell has a measured rate to compare with.
        "effective_rate_ms_per_sweep_cpu": (float(1000.0 * cpu.sum() / (sweeps * len(rows)))
                                            if rows else None),
        "effective_rate_ms_per_sweep_wall": (float(1000.0 * wall.sum() / (sweeps * len(rows)))
                                             if rows else None),
        "spread": correlations(rows),
        "per_chain": rows,
    }


def median_rate_ms(stats: dict) -> float | None:
    rates = [r["ms_per_sweep_wall"] for r in stats["per_chain"].values()
             if r["ms_per_sweep_wall"] is not None]
    return float(np.median(rates)) if rates else None


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", default=OUT)
    args = ap.parse_args(argv)

    ref_cells, p6m_cells = {}, {}
    for cell, arm in REFERENCE_CELLS:
        p = os.path.join(_ROOT, "results", f"p6l1_{cell}.json")
        if not os.path.isfile(p):
            continue
        stats = sidecar_stats(p)
        med = median_rate_ms(stats)
        ref_cells[cell] = cost_row(cell, stats, arm, med)
        ref_cells[cell]["projection_ms_per_sweep_is_own_median"] = True

    for cell, arm in P6M_CELLS:
        p = os.path.join(_ROOT, "results", f"p6m_{cell}.json")
        if not os.path.isfile(p):
            continue
        stats = sidecar_stats(p)
        p6m_cells[cell] = cost_row(cell, stats, arm, PROJECTION_MS[arm])
        p6m_cells[cell]["projection_ms_per_sweep_is_own_median"] = False
        p6m_cells[cell]["frozen_ledger_entries"] = None  # filled below if the ledger is present

    ledger = (json.load(open(P6M_LEDGER, encoding="utf-8"))
              if os.path.isfile(P6M_LEDGER) else {})
    if ledger:
        for cell, row in p6m_cells.items():
            row["frozen_ledger_entries"] = [e for e in ledger.get("entries", [])
                                            if e.get("cell") == cell]

    payload = {
        "stage": "P6-M", "kind": "cost audit",
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "rule": {
            "text": ("docs/P6_M_design.md section 5: every chain's ms_per_sweep is recorded, and if "
                     "any cell's measured cost exceeds 3x its projection the run stops before the "
                     "next cell and the excess is reported as a finding."),
            "implemented_at": ("tools/p6m_run.py line 342: the CELL total of per_chain cpu_seconds "
                               "against cell_seconds(cell, sweeps), evaluated after a cell completes "
                               "and before the next cell starts."),
            "threshold": COST_FACTOR_STOP,
            "purpose": ("budget protection -- the same section: 'the run stops if the budget is "
                        "already reached, so the budget can be overshot by at most the one cell in "
                        "flight'"),
            "projection_ms_per_sweep": PROJECTION_MS,
            "projection_seconds_per_cell": {a: PROJECTION_MS[a] * SWEEPS * CHAINS / 1000.0
                                            for a in PROJECTION_MS},
        },
        "accepted_reference_P6_L1": ref_cells,
        "P6_M": p6m_cells,
        "budget": {
            "p6m_ledger_present": bool(ledger),
            "cpu_seconds_single_core_so_far": ledger.get("cpu_seconds_single_core_so_far"),
            "p6m_budget_seconds": ledger.get("p6m_budget_seconds"),
            "ratio_of_p6m_budget": ledger.get("ratio_of_p6m_budget"),
            "tier1_record_seconds": ledger.get("tier1_record_seconds"),
            "p6l1_consumed_seconds": ledger.get("p6l1_consumed_seconds"),
        },
    }
    with open(args.out, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(payload, fh, indent=1, default=str)
        fh.write("\n")

    print("P6-M cost audit")
    print("  accepted P6-L1 reference cells, each against ITS OWN median rate at its own rung:")
    for cell, r in ref_cells.items():
        s = r["spread"]
        print(f"    {cell:22s} cpu={r['measured_cpu_seconds']:7.1f}s  ms/sweep "
              f"{s['ms_per_sweep_min']:.3f}-{s['ms_per_sweep_max']:.3f} (max/med "
              f"{s['max_over_median']:.2f})  ratio={r['ratio_cpu_to_projection']:.2f}x")
    print("  P6-M cells, against the pre-declared projection (P6-L1 settled median at rung 128):")
    for cell, r in p6m_cells.items():
        s = r["spread"]
        print(f"    {cell:22s} cpu={r['measured_cpu_seconds']:7.1f}s  "
              f"n={r['n_chains_present']}/{r['n_chains_declared']}  ms/sweep "
              f"{s['ms_per_sweep_min']:.3f}-{s['ms_per_sweep_max']:.3f}  "
              f"ratio={r['ratio_cpu_to_projection']}  stop={r['would_trigger_stop']}")
    print(f"  -> {os.path.relpath(args.out, _ROOT)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
