"""P6-M task 3 -- the independent-validation sampling driver: ONE point, TWO cells, 24 chains.

What it runs
------------
``x0_y6`` = ``(0.0, 6.0)`` at the production rung ``n_tau = 128``, on both arms, 12 chains each,
with the frozen production exposure (``n_therm = 3000``, ``n_meas = 16000``, ``measure_every = 1``),
the frozen model, bath, grid and length proposal, and the frozen seeds 101-112.

The point, the rung, the arms, the chain count, the budget rule and the analysis plan are fixed in
``docs/P6_M_design.md``, which this tool refuses to run against unless its recorded hash matches the
file on disk (``--design-sha``).  No threshold is chosen here.

Why a wrapper rather than a copy
--------------------------------
The sampler that produced the P6-L1 chains is the sampler that must produce these, or the criteria
are being validated against a different instrument.  So this tool does **not** re-implement the
sampling path: it imports the frozen ``tools/p6l1_run.py``, rebinds only that module's provenance
constants and output paths in memory (the config it reads, the ledger it writes, the pre-sampling
manifest the sidecars point at, the design document they pin, the ``p6m_`` filename prefix, the
P6-M cost model for the dry-run report), and calls the *same* ``run_cell``.  Nothing on disk is
modified: ``tools/p6l1_run.py`` and everything under ``src/`` keep the hashes recorded in every
P6-L1 sidecar, and each P6-M sidecar records both the driver's own hash and the ``src/`` digest, so
that equality is checkable rather than asserted.

Two consequences of the same discipline:

* the **P6-L1 ledger** ``results/p6l1_run_ledger.json`` is a manifest-covered historical artifact.
  It is not written to here; P6-M keeps its own ledger, and this stage's budget is the unspent
  remainder of the frozen Tier-1 record, restated in it.
* the **anchor precondition** of P6-L1 (bitwise reproduction of the accepted ``x1_y6`` arrays) has
  no analogue at ``x0_y6``: there is nothing there to reproduce.  ``tools/p6l1_run.py --verify-anchor``
  is therefore not exposed here -- running it would also rewrite a historical result file.  Its
  substitute is the particle-hole cross-point equality, evaluated by ``tools/p6m_validate.py``.

Concurrency
-----------
The frozen ledger write is a read-modify-write, so two concurrent workers can lose an entry.
P6-M's whole audit trail is two cells whose cpu cost is checked against a budget, so the ledger is
written by a **single** process here.  ``--workers`` is capped at 2 as the authorization allows, but
the default plan is sequential and the projected cost (about 16 min) does not justify trading the
audit trail for it.

Usage
-----
    python -I tools/p6m_run.py --dry-run
    python -I tools/p6m_run.py --design-sha <sha256 of docs/P6_M_design.md>
    python -I tools/p6m_run.py --cells x0_y6_ntau128_D,x0_y6_ntau128_E --design-sha <...> \\
        --budget-stop-seconds 13124.809
    python -I tools/p6m_run.py --status
"""

from __future__ import annotations

import argparse
import json
import os
import sys
import time
from datetime import datetime, timezone

_HERE = os.path.dirname(os.path.abspath(__file__))
_ROOT = os.path.dirname(_HERE)
sys.path.insert(0, os.path.join(_ROOT, "src"))
sys.path.insert(0, _HERE)

import p6_e1_run as e1  # noqa: E402
import p6_e2_run as e2  # noqa: E402
import p6_e2f_arm_d as armd  # noqa: E402
import p6h_arm_e as arme  # noqa: E402
import p5_run  # noqa: E402
import p6l1_run as L  # noqa: E402

__all__ = ["POINTS", "RUNGS", "ARMS", "plan", "run_cell", "status", "P6M_BUDGET_SECONDS"]

CONFIG = os.path.join(_ROOT, "config", "p6m_validation.json")
DESIGN = os.path.join(_ROOT, "docs", "P6_M_design.md")
CRITERIA = os.path.join(_ROOT, "docs", "P6_K_production_criteria.md")
REVISED = os.path.join(_ROOT, "docs", "P6_L2_revised_criteria.md")
PROBE = os.path.join(_ROOT, "results", "p6l1_probe.json")
CHECKPOINT_PRE = os.path.join(_ROOT, "checkpoints", "P6_M_manifest",
                              "p6m_artifacts_sha256_pre.txt")
LEDGER = os.path.join(_ROOT, "results", "p6m_run_ledger.json")
RECORD = os.path.join(_ROOT, "results", "p6m_run_record.json")

#: The one authorized point.  Taken verbatim from docs/P6_M_design.md section 2.
POINTS = (("x0_y6", 0.0, 6.0),)
RUNGS = (128,)
ARMS = ("D", "E")
PREFIX = "p6m"

#: The frozen Tier-1 record, the part P6-L1 consumed, and the remainder this stage may spend.
TIER1_RECORD_SECONDS = 3 * 88.6 * 60.0                       # 15948.0
P6L1_CONSUMED_SECONDS = 2823.191                             # results/p6l1_run_ledger.json
P6M_BUDGET_SECONDS = TIER1_RECORD_SECONDS - P6L1_CONSUMED_SECONDS   # 13124.809

#: The P6-M cost model: the settled measured medians at n_tau = 128 from P6-L1's 24 chains at that
#: rung, not the probe.  docs/P6_M_design.md section 5 states why the probe is not the basis.
P6M_RATE_MS = {"D": 2.492, "E": 1.769}
#: If a cell costs more than this multiple of its projection, the run stops before the next cell.
COST_FACTOR_STOP = 3.0


# ------------------------------------------------------------------ rebinding the frozen driver
#
# Only names that p6l1_run looks up in its own module namespace at call time are rebound, and only
# those that are provenance or output-location.  Every name that decides what is sampled -- the
# model, the bath, the grid, the length proposal, the exposure, the sampler class, the seeds, the
# RNG -- is left exactly as the frozen module defines it.

def _rel(p: str) -> str:
    return os.path.relpath(p, _ROOT).replace(os.sep, "/")


def _sha256(path: str) -> str:
    return L.sha256_file(path)


def chain_path(cell: str, i: int) -> str:
    return os.path.join(_ROOT, "results", f"{PREFIX}_{cell}_ch{i:02d}.npz")


def sidecar_path(cell: str) -> str:
    return os.path.join(_ROOT, "results", f"{PREFIX}_{cell}.json")


def plan() -> list:
    return [{"id": L.cell_id(k, nt, a), "point_key": k, "x": x, "y": y, "n_tau": int(nt), "arm": a}
            for k, x, y in POINTS for nt in RUNGS for a in ARMS]


def cell_seconds(cell: dict, sweeps_per_chain: int) -> float:
    """Expected single-core seconds for one cell, from P6-L1's measured medians at this rung."""
    return P6M_RATE_MS[cell["arm"]] * sweeps_per_chain * len(SEEDS) / 1000.0


def _anchors() -> dict:
    """The frozen driver's anchors, plus the two artifacts that are P6-M's alone.

    ``design_document`` keeps its name and its meaning (the pre-registration the run is pinned to);
    the frozen driver compares it against the sidecar on resume, so renaming it would break the
    resume check rather than record anything new.
    """
    a = _ORIG_ANCHORS()
    a["revised_criteria"] = {"path": _rel(REVISED),
                             "sha256": _sha256(REVISED) if os.path.isfile(REVISED) else None}
    a["runner"] = {"path": _rel(os.path.abspath(__file__)),
                   "sha256": _sha256(os.path.abspath(__file__))}
    a["budget"] = {"tier1_record_seconds": TIER1_RECORD_SECONDS,
                   "p6l1_consumed_seconds": P6L1_CONSUMED_SECONDS,
                   "p6m_budget_seconds": P6M_BUDGET_SECONDS}
    return a


def _cell_payload(cell: dict, cfg, anchors: dict, per_chain: dict, sweeps: int) -> dict:
    """The frozen driver's per-cell record, restamped as P6-M without altering its content."""
    p = _ORIG_CELL_PAYLOAD(cell, cfg, anchors, per_chain, sweeps)
    p["stage"] = "P6-M"
    p["kind"] = "independent-validation cell raw capture"
    p["stage_note"] = (
        "One authorized point of the frozen Tier-1 design, both arms, 12 chains.  Sampled by the "
        "frozen tools/p6l1_run.py::run_cell with only its provenance constants rebound; see "
        "docs/P6_M_design.md.")
    p["pre_registration"] = _rel(DESIGN)
    p["tier1_budget"] = anchors.get("budget")
    return p


def _append_ledger(cell: dict, i: int, wall: float, cpu: float, sweeps: int) -> None:
    """Cumulative cost record for P6-M, fsynced after every chain.

    The budget it is audited against is the *unspent* remainder of the frozen Tier-1 record, and
    the consumed part is P6-L1's measured total, recorded alongside so the arithmetic is checkable
    from this file alone.
    """
    rec = []
    if os.path.isfile(LEDGER):
        try:
            with open(LEDGER, encoding="utf-8") as fh:
                rec = json.load(fh).get("entries", [])
        except Exception:
            rec = []
    rec.append({"utc": datetime.now(timezone.utc).isoformat(), "cell": cell["id"], "chain": int(i),
                "wall_seconds": round(wall, 3), "cpu_seconds": round(cpu, 3),
                "sweeps": int(sweeps), "ms_per_sweep": 1000.0 * wall / sweeps})
    cpu_total = float(sum(e["cpu_seconds"] for e in rec))
    payload = {"stage": "P6-M",
               "entries": rec,
               "cpu_seconds_single_core_so_far": cpu_total,
               "tier1_record_seconds": TIER1_RECORD_SECONDS,
               "p6l1_consumed_seconds": P6L1_CONSUMED_SECONDS,
               "p6m_budget_seconds": P6M_BUDGET_SECONDS,
               "ratio_of_p6m_budget": cpu_total / P6M_BUDGET_SECONDS,
               "ratio_of_tier1_record": (P6L1_CONSUMED_SECONDS + cpu_total) / TIER1_RECORD_SECONDS}
    tmp = LEDGER + ".tmp"
    with open(tmp, "w", encoding="utf-8") as fh:
        json.dump(payload, fh, indent=2)
        fh.flush()
        os.fsync(fh.fileno())
    os.replace(tmp, LEDGER)


def status() -> dict:
    """Progress from the sidecars and the ledger."""
    rows, done = [], 0
    for cell in plan():
        sc = None
        p = sidecar_path(cell["id"])
        if os.path.isfile(p):
            with open(p, encoding="utf-8") as fh:
                sc = json.load(fh)
        n = len(sc["per_chain"]) if sc else 0
        done += n
        rows.append({"cell": cell["id"], "chains": n, "complete": n == len(SEEDS),
                     "sidecar": os.path.isfile(p)})
    led = {}
    if os.path.isfile(LEDGER):
        with open(LEDGER, encoding="utf-8") as fh:
            led = json.load(fh)
    return {"stage": "P6-M", "cells": rows,
            "cells_complete": sum(1 for r in rows if r["complete"]),
            "chains_done": done, "chains_total": len(plan()) * len(SEEDS),
            "cpu_seconds_single_core": led.get("cpu_seconds_single_core_so_far"),
            "p6m_budget_seconds": P6M_BUDGET_SECONDS}


def _cost_report(assigned: list, sweeps: int) -> dict:
    """Per-cell projection and, once a cell is done, its measured cost against that projection."""
    out = []
    for a in assigned:
        proj = cell_seconds(a, sweeps)
        sc_p = sidecar_path(a["id"])
        meas = None
        if os.path.isfile(sc_p):
            with open(sc_p, encoding="utf-8") as fh:
                sc = json.load(fh)
            cs = [c.get("cpu_seconds", 0.0) for c in sc.get("per_chain", {}).values()]
            if len(cs) == len(SEEDS):
                meas = float(sum(cs))
        out.append({"cell": a["id"], "projected_seconds": round(proj, 1),
                    "measured_seconds": None if meas is None else round(meas, 1),
                    "ratio": None if meas is None else round(meas / proj, 3),
                    "stop_threshold_ratio": COST_FACTOR_STOP})
    return {"cells": out,
            "projected_total_seconds": round(sum(r["projected_seconds"] for r in out), 1),
            "basis": "P6-L1 settled medians at n_tau=128: " + json.dumps(P6M_RATE_MS)}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--cells", help="comma-separated cell ids (default: all of the design)")
    ap.add_argument("--design-sha", default=None,
                    help="expected sha256 of docs/P6_M_design.md (pre-registration pin)")
    ap.add_argument("--force", action="store_true")
    ap.add_argument("--workers", type=int, default=1,
                    help="accepted for interface parity; P6-M's default plan is sequential")
    ap.add_argument("--budget-stop-seconds", type=float, default=None,
                    help="stop before a cell if cumulative CPU already exceeds this")
    ap.add_argument("--dry-run", action="store_true")
    ap.add_argument("--status", action="store_true")
    args = ap.parse_args(argv)

    armd.register_arm_d()
    arme.register_arm_e()

    if args.status:
        print(json.dumps(status(), indent=2))
        return 0

    cfg, _x, _y = p5_run.config_from_json(CONFIG)
    if list(cfg.seeds) != list(SEEDS):
        raise SystemExit(f"{CONFIG}: seeds {list(cfg.seeds)} do not match the frozen P6-M list "
                         f"{list(SEEDS)}")
    if args.workers > 2:
        raise SystemExit("the authorization permits at most two concurrent workers")

    cells = plan()
    by_id = {c["id"]: c for c in cells}
    if args.cells:
        want = [c for c in args.cells.split(",") if c]
        unknown = [c for c in want if c not in by_id]
        if unknown:
            raise SystemExit(f"unknown cells {unknown}; known: {sorted(by_id)}")
        todo = [by_id[c] for c in want]
    else:
        todo = cells

    sweeps = cfg.n_therm + cfg.n_meas * cfg.measure_every
    assigned = L.assign(todo, 1, sweeps)

    if args.dry_run:
        print(f"config: {_rel(CONFIG)}  seeds={list(cfg.seeds)} "
              f"n_therm={cfg.n_therm} n_meas={cfg.n_meas} n_tau={cfg.n_tau}")
        print(f"design: {_rel(DESIGN)}")
        print(f"cells: {len(todo)}  chains/cell: {len(SEEDS)}  sweeps/chain: {sweeps}")
        rep = _cost_report(assigned, sweeps)
        for r in rep["cells"]:
            print(f"  {r['cell']:22s} projected {r['projected_seconds'] / 60.0:6.1f} min")
        print(f"projected total: {rep['projected_total_seconds'] / 60.0:.1f} min "
              f"= {rep['projected_total_seconds'] / 3600.0:.2f} h")
        print(f"P6-M budget (Tier-1 record {TIER1_RECORD_SECONDS / 3600.0:.3f} h minus P6-L1's "
              f"{P6L1_CONSUMED_SECONDS:.1f} s = {P6M_BUDGET_SECONDS / 3600.0:.3f} h)")
        print(f"cost basis: {rep['basis']}")
        print(f"anchors: {json.dumps(_anchors(), indent=2, default=str)[:1200]}")
        return 0

    design_sha = args.design_sha
    if not design_sha:
        prev = None
        for a in assigned:
            p = sidecar_path(a["id"])
            if os.path.isfile(p):
                with open(p, encoding="utf-8") as fh:
                    prev = json.load(fh)
                break
        design_sha = ((prev or {}).get("anchors", {}).get("design_document", {})
                      .get("sha256") or _sha256(DESIGN))
        print(f"pinning {_rel(DESIGN)} at {design_sha}")
    elif _sha256(DESIGN) != design_sha:
        raise SystemExit(f"refusing to sample: {_rel(DESIGN)} is {_sha256(DESIGN)}, the run was "
                         f"pre-registered against {design_sha}")

    rep = _cost_report(assigned, sweeps)
    print(f"P6-M: {len(assigned)} cells, {len(SEEDS)} chains each, sweeps/chain {sweeps}; "
          f"projected {rep['projected_total_seconds'] / 60.0:.1f} min "
          f"({100.0 * rep['projected_total_seconds'] / P6M_BUDGET_SECONDS:.1f} % of budget)")
    t_run0 = time.time()
    for a in assigned:
        if args.budget_stop_seconds is not None:
            st = status()
            used = st.get("cpu_seconds_single_core") or 0.0
            if used > args.budget_stop_seconds:
                print(f"BUDGET STOP: cumulative CPU {used:.0f} s exceeds the pre-declared stop "
                      f"{args.budget_stop_seconds:.0f} s.  Stopping before {a['id']}.")
                return 3
        print(f"[{datetime.now(timezone.utc).strftime('%H:%M:%S')}] cell {a['id']}")
        payload = L.run_cell(a, cfg, design_sha, force=args.force)
        print(f"    cell complete: {payload['chains_complete']}/{len(SEEDS)} chains")
        cost = _cost_report([a], sweeps)["cells"][0]
        if cost["measured_seconds"] is not None:
            print(f"    cost: {cost['measured_seconds']:.0f} s measured vs "
                  f"{cost['projected_seconds']:.0f} s projected (x{cost['ratio']})")
            if cost["ratio"] is not None and cost["ratio"] > COST_FACTOR_STOP:
                print(f"COST STOP: {a['id']} cost x{cost['ratio']} its projection exceeds the "
                      f"pre-declared x{COST_FACTOR_STOP} threshold.  Stopping.")
                return 4

    cpu_total = (status().get("cpu_seconds_single_core") or 0.0)
    out = {"stage": "P6-M", "kind": "run record",
           "created_utc": datetime.now(timezone.utc).isoformat(),
           "design_sha256": design_sha, "config": _rel(CONFIG),
           "cells": [a["id"] for a in assigned], "chains_per_cell": len(SEEDS),
           "sweeps_per_chain": sweeps,
           "cost": _cost_report(assigned, sweeps),
           "cpu_seconds_single_core": cpu_total,
           "p6m_budget_seconds": P6M_BUDGET_SECONDS,
           "wall_seconds_this_invocation": round(time.time() - t_run0, 2),
           "status": status()}
    with open(RECORD, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(out, fh, indent=2, default=str)
        fh.write("\n")
    print(f"done: cpu {cpu_total:.1f} s of the {P6M_BUDGET_SECONDS:.1f} s P6-M budget "
          f"({100.0 * cpu_total / P6M_BUDGET_SECONDS:.2f} %)")
    return 0


# ---------------------------------------------------------------- rebind, then wire the globals

#: The frozen seeds, read from the P6-M config rather than retyped, so the two cannot drift.
with open(CONFIG, encoding="utf-8") as _fh:
    SEEDS = tuple(int(s) for s in json.load(_fh)["seeds"])

_ORIG_ANCHORS = L._anchors
_ORIG_CELL_PAYLOAD = L._cell_payload

L.CONFIG = CONFIG
L.DESIGN = DESIGN
L.CRITERIA = CRITERIA
L.PROBE = PROBE
L.CHECKPOINT_PRE = CHECKPOINT_PRE
L.LEDGER = LEDGER
L.POINTS, L.RUNGS, L.ARMS = POINTS, RUNGS, ARMS
L.chain_path = chain_path
L.sidecar_path = sidecar_path
L.plan = plan
L.cell_seconds = cell_seconds
L.FROZEN_BUDGET_SECONDS = P6M_BUDGET_SECONDS
L._anchors = _anchors
L._cell_payload = _cell_payload
L._append_ledger = _append_ledger
L.verify_anchor = lambda: (_ for _ in ()).throw(
    SystemExit("the P6-L1 anchor check is inapplicable at x0_y6 (nothing there to reproduce) and "
               "would overwrite a historical result file; use tools/p6m_validate.py --cross-check"))


if __name__ == "__main__":
    raise SystemExit(main())
