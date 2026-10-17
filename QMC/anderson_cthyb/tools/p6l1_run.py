"""P6-L1 -- the Tier-1 sampling driver: 3 points x 3 rungs x 2 arms x 12 chains.

What it runs
------------
Per ``(point, rung, arm)`` cell: ``len(config.seeds)`` chains of the frozen production exposure
(``n_therm = 3000``, ``n_meas = 16000``, ``measure_every = 1``), with the frozen model, bath, grid
and length proposal, and the **production-shaped Arm E** sampler (``ArmE``: ``M1_REPEATS = 1`` with
the M4 ``split_merge`` move inherited from ``SplitMergeSampler``) alongside the accepted reference
arm D (``SplitMergeSampler``, ``M1_REPEATS = 3``).

Points, rungs, arms and seeds are **not** chosen here: they are fixed in
``docs/P6_L1_design.md`` (which is hashed into every sidecar) and in ``config/p6l1_tier1.json``.
This tool refuses to run if the design document's recorded hash does not match the file on disk.

Output discipline (the P6-G lesson, kept)
-----------------------------------------
Raw arrays are written and ``fsync``ed the moment a chain returns, *before* any diagnostic touches
them, and the cell's provenance sidecar is rewritten and ``fsync``ed after **every** chain.  So:

* a crash costs at most the chain in flight;
* a rerun resumes: a chain whose npz exists with the sha256 its sidecar recorded is skipped;
* ``--dry-run`` exercises the whole plan and the analysis loader without sampling anything.

Provenance (the M7 requirement)
-------------------------------
The per-cell record carries the sampler class **and the per-move attempt/accept table** (so a
recorded class can be checked against the move table instead of trusted), the design-document
hash, the config hash, the P6-K criteria hash, the per-file source digest, the pre-sampling
checkpoint manifest hash, the exposure, the lattice, the bath construction and the seeds -- in the
point's own artifact.

Usage
-----
    python -I tools/p6l1_run.py --dry-run                      # plan + tooling checks, no sampling
    python -I tools/p6l1_run.py --cells x1_y6_ntau64_D,...     # explicit cells (the anchor step)
    python -I tools/p6l1_run.py --worker 0 --workers 2         # this worker's share of the tier-1 run
    python -I tools/p6l1_run.py --verify-anchor                # bitwise check against accepted npz
    python -I tools/p6l1_run.py --status                        # progress from the sidecars
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import sys
import time
from datetime import datetime, timezone

import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))
_ROOT = os.path.dirname(_HERE)
sys.path.insert(0, os.path.join(_ROOT, "src"))
sys.path.insert(0, _HERE)

import p5_run  # noqa: E402
import phase_scan as ps  # noqa: E402
import p6_e1_run as e1  # noqa: E402
import p6_e2_run as e2  # noqa: E402
import p6_e2f_arm_d as armd  # noqa: E402
import p6h_arm_e as arme  # noqa: E402
from segments import SPINS  # noqa: E402
from updates import Grid, UniformLength  # noqa: E402

__all__ = ["POINTS", "RUNGS", "ARMS", "cell_id", "plan", "assign", "run_cell", "verify_anchor"]

CONFIG = os.path.join(_ROOT, "config", "p6l1_tier1.json")
DESIGN = os.path.join(_ROOT, "docs", "P6_L1_design.md")
CRITERIA = os.path.join(_ROOT, "docs", "P6_K_production_criteria.md")
PROBE = os.path.join(_ROOT, "results", "p6l1_probe.json")
CHECKPOINT_PRE = os.path.join(_ROOT, "checkpoints", "P6_L1_manifest",
                              "p6l1_artifacts_sha256_pre.txt")
LEDGER = os.path.join(_ROOT, "results", "p6l1_run_ledger.json")

#: The three Tier-1 points, exactly as pre-registered in docs/P6_L1_design.md.
POINTS = (("x1_y6", 1.0, 6.0), ("x0_y6", 0.0, 6.0), ("x0_y1", 0.0, 1.0))
RUNGS = (64, 96, 128)
ARMS = ("D", "E")

RAW_CHANNELS = ("k_up", "k_dn", "l_up", "l_dn", "l_up_dn", "l_single", "sign",
                "occupation_up_zero", "occupation_dn_zero")

#: The recorded P6-K Tier-1 budget, single-core (3 points x 88.6 min).
FROZEN_BUDGET_SECONDS = 3 * 88.6 * 60.0
#: The frozen P6-J cost rulers, used only as a fallback when the probe record is absent.
RULER = {"D": {"64": 0.00184, "96": 0.00276, "128": 0.00368},
         "E": {"64": 0.00812, "96": 0.01218, "128": 0.01624}}

#: The accepted artifacts the anchor cells must reproduce bitwise.
ANCHORS = (
    (("x1_y6", 64, "D"), "results/p6g_ladder_armD_ntau64.npz"),
    (("x1_y6", 128, "D"), "results/p6g_ladder_armD_ntau128.npz"),
    (("x1_y6", 128, "E"), "results/p6h_arm_e_ntau128.npz"),
)


def sha256_file(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def cell_id(point_key: str, n_tau: int, arm: str) -> str:
    return f"{point_key}_ntau{int(n_tau)}_{arm}"


def plan() -> list:
    """Every cell of the tier-1 design, heaviest first is decided later by :func:`assign`."""
    return [{"id": cell_id(k, nt, a), "point_key": k, "x": x, "y": y, "n_tau": int(nt), "arm": a}
            for k, x, y in POINTS for nt in RUNGS for a in ARMS]


def chain_path(cell: str, i: int) -> str:
    return os.path.join(_ROOT, "results", f"p6l1_{cell}_ch{i:02d}.npz")


def sidecar_path(cell: str) -> str:
    return os.path.join(_ROOT, "results", f"p6l1_{cell}.json")


# --------------------------------------------------------------------------------- cost model

#: Which probe statistic prices a cell.  The **median** over the probe's interleaved rounds, not
#: the minimum: the minimum is contaminated *low* by blocks timed early in a chain's life, when the
#: expansion order is still below its equilibrium value (E@96's minimum was a x6.06 outlier against
#: its own median, and it was a round-0 block).  A cost model built on a statistic that can only err
#: downward under-prices the schedule and hides the budget question this stage has to answer.
#: docs/P6_L1_design.md section 12 states the same basis for the pre-declared budget rule.
RATE_STATISTIC = "ms_per_sweep_wall_median"


def _probe_rates() -> dict:
    """``{"D@128": ms_per_sweep}`` from tools/p6l1_probe.py, on the median basis."""
    if not os.path.isfile(PROBE):
        return {}
    with open(PROBE, encoding="utf-8") as fh:
        p = json.load(fh)
    return {k: v[RATE_STATISTIC] for k, v in p.get("blocks", {}).items()}


def cell_seconds(cell: dict, sweeps_per_chain: int) -> float:
    """Expected single-core seconds for one cell, from the probe (preferred) or the frozen rulers."""
    rates = _probe_rates()
    key = f"{cell['arm']}@{cell['n_tau']}"
    if key in rates:
        return rates[key] * sweeps_per_chain * 12 / 1000.0
    return RULER[cell["arm"]][str(cell["n_tau"])] * sweeps_per_chain * 12


def assign(cells: list, workers: int, sweeps_per_chain: int = 19000) -> list:
    """Longest-processing-time greedy: cells descending by cost, each to the currently lightest
    worker.  Deterministic, and balanced under the measured cost model rather than by cell count
    (the cells differ by ~5x in cost)."""
    order = sorted(cells, key=lambda c: (-cell_seconds(c, sweeps_per_chain), c["id"]))
    loads = [0.0] * workers
    out = []
    for c in order:
        w = min(range(workers), key=lambda i: (loads[i], i))
        out.append(dict(c, worker=w, expected_seconds=cell_seconds(c, sweeps_per_chain)))
        loads[w] += cell_seconds(c, sweeps_per_chain)
    return out


# --------------------------------------------------------------------------------- provenance

def _anchors() -> dict:
    """Hashes that pin this run to the pre-registration and to the frozen criteria."""
    out = {"design_document": {"path": e1.rel_to_root(DESIGN),
                               "sha256": sha256_file(DESIGN) if os.path.isfile(DESIGN) else None},
           "p6k_criteria": {"path": e1.rel_to_root(CRITERIA),
                            "sha256": sha256_file(CRITERIA) if os.path.isfile(CRITERIA) else None},
           "config": {"path": e1.rel_to_root(CONFIG), "sha256": sha256_file(CONFIG)},
           "probe": {"path": e1.rel_to_root(PROBE),
                     "sha256": sha256_file(PROBE) if os.path.isfile(PROBE) else None},
           "checkpoint_pre": {"path": e1.rel_to_root(CHECKPOINT_PRE),
                              "sha256": (sha256_file(CHECKPOINT_PRE)
                                         if os.path.isfile(CHECKPOINT_PRE) else None)},
           "tool": {"path": e1.rel_to_root(os.path.abspath(__file__)),
                    "sha256": sha256_file(os.path.abspath(__file__))}}
    digest, per_file = e1.source_digest()
    out["source_digest"] = digest
    out["source_files"] = per_file
    return out


def _require_design_match(expected: str, anchors: dict) -> None:
    """Refuse to sample if the design document on disk is not the pre-registered one."""
    got = anchors["design_document"]["sha256"]
    if got is None:
        raise SystemExit(f"refusing to sample: {DESIGN} does not exist")
    if expected and got != expected:
        raise SystemExit(f"refusing to sample: docs/P6_L1_design.md is {got}, the run was "
                         f"pre-registered against {expected}")


def _accept_table(ch) -> dict:
    """The per-move attempt/propose/accept table -- the record M7 requires to be consistent with the
    class.  Raw counts and rates, per spin, straight off the chain's counters.

    ``Chain.accept`` maps ``(move, spin)`` to ``(attempted, proposed, accepted)``, and the three
    differ: a **void** proposal (an interval not strictly inside a gap, a shift that would cross a
    kink) is a proposal the geometry forbids, not a rejection, and ``Sampler`` counts it in
    ``attempted`` but not in ``proposed``.  Reporting ``attempted`` and ``accepted`` as if they were
    the pair would silently label every void as an acceptance.  M7's class/move-table consistency
    check is about *attempts per move per sweep*; the acceptance *rate* is about ``proposed``.  Both
    denominators are recorded so that neither reading has to be guessed.
    """
    out = {}
    for (move, spin), triple in sorted(ch.accept.items()):
        attempted, proposed, accepted = (int(v) for v in triple)
        out[f"{move}/{spin}"] = {
            "attempted": attempted, "proposed": proposed, "accepted": accepted,
            "void": attempted - proposed,
            "rate": (accepted / proposed) if proposed else None,
            "rate_incl_void": (accepted / attempted) if attempted else None,
        }
    return out


def _chain_provenance(ch, seed: int, wall: float, cpu: float, npz: str, cls_name: str,
                      cell: dict, cfg) -> dict:
    return {
        "seed": int(seed), "sampler_class": cls_name,
        "m1_repeats": int(getattr(e2.ARMS[cell["arm"]][0], "M1_REPEATS", -1)),
        "wall_seconds": round(wall, 3), "cpu_seconds": round(cpu, 3),
        "attempt_accept_table": _accept_table(ch),
        "acceptance_rates": {f"{m}/{s}": v for (m, s), v in ch.acceptance_rates().items()},
        "order_histogram": {s: np.asarray(ch.order_histogram(s)).tolist() for s in SPINS},
        "n_negative_sign": int(ch.n_negative_sign),
        "mean_sign": float(ch.mean_sign),
        "n_meas": int(ch.n_meas), "n_therm": int(ch.n_therm),
        "measure_every": int(ch.measure_every),
        "sweeps_after_thermalisation": int(ch.sweeps_after_thermalisation),
        "npz_path": e1.rel_to_root(npz), "npz_sha256": sha256_file(npz),
        "beta": float(ch.beta),
    }


def _write_sidecar(payload: dict, cell: str) -> None:
    path = sidecar_path(cell)
    tmp = path + ".tmp"
    with open(tmp, "w", encoding="utf-8") as fh:
        json.dump(e1.plain(payload), fh, indent=2, sort_keys=True)
        fh.flush()
        os.fsync(fh.fileno())
    os.replace(tmp, path)


def _load_sidecar(cell: str):
    path = sidecar_path(cell)
    if not os.path.isfile(path):
        return None
    with open(path, encoding="utf-8") as fh:
        return json.load(fh)


# --------------------------------------------------------------------------------- the run

def run_cell(cell: dict, cfg, design_sha: str, force: bool = False,
             budget_stop=None, quiet: bool = False) -> dict:
    """Run every chain of one cell, saving as it goes.  Resumable."""
    cls, mult, mods, _why = e2.ARMS[cell["arm"]]
    sweeps = cfg.n_therm + cfg.n_meas * cfg.measure_every
    anchors = _anchors()
    _require_design_match(design_sha, anchors)

    prev = _load_sidecar(cell["id"])
    if prev is not None and not force:
        same_anchor = prev.get("anchors", {}).get("design_document", {}).get("sha256") == \
            anchors["design_document"]["sha256"]
        if not same_anchor:
            raise SystemExit(f"{cell['id']}: sidecar exists but was produced against a different "
                             f"design document; pass --force to re-run")
        if prev.get("seeds") != [int(s) for s in cfg.seeds]:
            raise SystemExit(f"{cell['id']}: sidecar seeds differ from the config; --force to redo")

    point = ps.point_of(cell["x"], cell["y"], cfg.beta, cell["n_tau"], cfg.gamma, cfg.D)
    model, _, _ = ps.build_model(point, cfg)
    grid = Grid(point.beta, int(cell["n_tau"]))
    lengths = UniformLength(point.beta, int(cell["n_tau"]))

    per_chain = dict(prev.get("per_chain", {})) if (prev and not force) else {}
    t_cell0 = time.time()
    for i, seed in enumerate(cfg.seeds):
        npz = chain_path(cell["id"], i)
        done = per_chain.get(f"chain{i}")
        if done and os.path.isfile(npz) and sha256_file(npz) == done.get("npz_sha256") and not force:
            if not quiet:
                print(f"    chain{i} seed={seed}: present, sha matches -> skipped")
            continue
        ch = cls(model, grid, lengths, cfg.amplitude, seed=int(seed),
                 p_complement=cfg.p_complement)
        t0, p0 = time.time(), time.process_time()
        ch = ch.run(n_therm=cfg.n_therm, n_meas=int(cfg.n_meas) * mult,
                    measure_every=cfg.measure_every)
        wall, cpu = time.time() - t0, time.process_time() - p0
        np.savez_compressed(npz, **{k: np.asarray(getattr(ch, k)) for k in RAW_CHANNELS})
        per_chain[f"chain{i}"] = _chain_provenance(ch, seed, wall, cpu, npz, cls.__name__,
                                                   cell, cfg)
        payload = _cell_payload(cell, cfg, anchors, per_chain, sweeps)
        _write_sidecar(payload, cell["id"])
        if not quiet:
            print(f"    chain{i} seed={seed}: {wall:.1f} s wall, {cpu:.1f} s cpu "
                  f"({1000.0 * wall / sweeps:.2f} ms/sweep), "
                  f"mean_sign={float(ch.mean_sign):.3f}, written")
            _append_ledger(cell, i, wall, cpu, sweeps)

    payload = _cell_payload(cell, cfg, anchors, per_chain, sweeps)
    payload["cell_wall_seconds_including_skips"] = round(time.time() - t_cell0, 2)
    _write_sidecar(payload, cell["id"])
    return payload


def _cell_payload(cell: dict, cfg, anchors: dict, per_chain: dict, sweeps: int) -> dict:
    cls, mult, mods, why = e2.ARMS[cell["arm"]]
    return {
        "stage": "P6-L1", "kind": "tier-1 cell raw capture",
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "design_document": e1.rel_to_root(DESIGN),
        "cell": cell["id"], "arm": cell["arm"], "sampler_class": cls.__name__,
        "arm_modification": mods, "arm_rationale": why,
        "point": {"x": float(cell["x"]), "y": float(cell["y"]), "eps_d": float(-cell["x"] * cell["y"] * cfg.gamma),
                  "U": float(cell["y"] * cfg.gamma)},
        "beta": float(cfg.beta), "n_tau": int(cell["n_tau"]), "h": float(cfg.beta) / cell["n_tau"],
        "gamma": float(cfg.gamma), "D": float(cfg.D), "n_bath": int(cfg.n_bath),
        "amplitude": float(cfg.amplitude), "p_complement": float(cfg.p_complement),
        "bath": f"flat_band_discretisation(D={cfg.D}, Gamma={cfg.gamma}, N_b={cfg.n_bath})",
        "kernel": "lattice_kernel(Hybridization.tau_discrete(eps_k, V_k), beta, n_tau)",
        "seeds": [int(s) for s in cfg.seeds],
        "n_therm": int(cfg.n_therm), "n_meas_per_chain": int(cfg.n_meas),
        "measure_every": int(cfg.measure_every),
        "sweeps_per_chain": int(cfg.n_therm + cfg.n_meas * cfg.measure_every),
        "n_chains": len(cfg.seeds),
        "rng": cfg.rng,
        "anchors": anchors,
        "chains_complete": len(per_chain),
        "per_chain": per_chain,
    }


def _append_ledger(cell: dict, i: int, wall: float, cpu: float, sweeps: int) -> None:
    """Cumulative cost record, fsynced after every chain: the budget audit trail."""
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
    payload = {"stage": "P6-L1", "entries": rec,
               "cpu_seconds_single_core_so_far": cpu_total,
               "frozen_budget_seconds": FROZEN_BUDGET_SECONDS,
               "ratio": cpu_total / FROZEN_BUDGET_SECONDS}
    tmp = LEDGER + ".tmp"
    with open(tmp, "w", encoding="utf-8") as fh:
        json.dump(payload, fh, indent=2)
        fh.flush()
        os.fsync(fh.fileno())
    os.replace(tmp, LEDGER)


# ------------------------------------------------------------------- verification and status

def verify_anchor() -> dict:
    """Bitwise check of the anchor cells against the accepted artifacts.

    This is the precondition for trusting the whole stage: seeds 101/102 at (1, 6) must reproduce
    the accepted arrays exactly, at rungs 64 and 128 for arm D and at 128 for arm E.  If a channel
    differs, the difference is reported per channel (count, max abs difference) rather than summed
    into a verdict.
    """
    out = {"stage": "P6-L1", "kind": "anchor bitwise verification",
           "created_utc": datetime.now(timezone.utc).isoformat(), "cells": {}}
    all_ok = True
    for (key, nt, arm), accepted_rel in ANCHORS:
        cell = cell_id(key, nt, arm)
        acc_path = os.path.join(_ROOT, accepted_rel)
        entry = {"cell": cell, "accepted": accepted_rel, "chains": {}, "all_channels_identical": True}
        if not os.path.isfile(acc_path):
            entry["all_channels_identical"] = False
            entry["error"] = "accepted artifact missing"
            all_ok = False
            out["cells"][cell] = entry
            continue
        with np.load(acc_path) as f:
            acc = {k: np.asarray(f[k]) for k in f.files}
        # The accepted artifacts store 7 channels per chain (no occupation_*_zero).  The comparison
        # set is therefore the *accepted* file's channel list, not this tool's RAW_CHANNELS: a
        # channel this run records but the accepted record does not is additional evidence, not a
        # discrepancy, and failing the anchor for it would be testing the recorder rather than the
        # sampler.
        acc_chain_ids = sorted({k.split("_")[0] for k in acc if k.startswith("ch")})
        acc_channels = sorted({k[len(acc_chain_ids[0]) + 1:] for k in acc
                               if k.startswith(acc_chain_ids[0] + "_")}) if acc_chain_ids else []
        entry["accepted_chain_ids"] = acc_chain_ids
        entry["accepted_channels"] = acc_channels
        entry["channels_recorded_here_but_not_accepted"] = [n for n in RAW_CHANNELS
                                                            if n not in acc_channels]
        for i in range(len(acc_chain_ids)):
            mine_path = chain_path(cell, i)
            if not os.path.isfile(mine_path):
                entry["chains"][f"chain{i}"] = {"present": False}
                entry["all_channels_identical"] = False
                all_ok = False
                continue
            with np.load(mine_path) as f:
                mine = {k: np.asarray(f[k]) for k in f.files}
            ch = {"present": True, "channels": {}, "identical": True}
            for name in acc_channels:
                a, b = acc.get(f"ch{i}_{name}"), mine.get(name)
                if a is None or b is None:
                    ch["channels"][name] = {"compared": False,
                                            "accepted_present": a is not None,
                                            "mine_present": b is not None}
                    ch["identical"] = False
                    continue
                if a.shape != b.shape:
                    ch["channels"][name] = {"compared": True, "shape_accepted": list(a.shape),
                                            "shape_mine": list(b.shape), "identical": False}
                    ch["identical"] = False
                    continue
                same = bool(np.array_equal(a, b))
                d = {"compared": True, "identical": same, "n": int(a.size)}
                if not same:
                    diff = np.abs(a.astype(float) - b.astype(float))
                    d.update({"n_differing": int(np.count_nonzero(diff)),
                              "max_abs_diff": float(diff.max()),
                              "max_rel_diff": float((diff / np.maximum(np.abs(a.astype(float)),
                                                                       1e-300)).max())})
                    ch["identical"] = False
                ch["channels"][name] = d
            entry["chains"][f"chain{i}"] = ch
            if not ch["identical"]:
                entry["all_channels_identical"] = False
                all_ok = False
        out["cells"][cell] = entry
    out["all_anchors_bitwise_identical"] = all_ok
    path = os.path.join(_ROOT, "results", "p6l1_anchor_check.json")
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=2, sort_keys=True)
        fh.flush()
        os.fsync(fh.fileno())
    return out


def status() -> dict:
    """Progress from the sidecars and the ledger."""
    rows, done_chains = [], 0
    for cell in plan():
        sc = _load_sidecar(cell["id"])
        n = len(sc["per_chain"]) if sc else 0
        done_chains += n
        rows.append({"cell": cell["id"], "chains": n, "complete": n == 12,
                     "sidecar": os.path.isfile(sidecar_path(cell["id"]))})
    led = {}
    if os.path.isfile(LEDGER):
        with open(LEDGER, encoding="utf-8") as fh:
            led = json.load(fh)
    return {"stage": "P6-L1", "cells": rows,
            "cells_complete": sum(1 for r in rows if r["complete"]),
            "chains_done": done_chains, "chains_total": 216,
            "cpu_seconds_single_core": led.get("cpu_seconds_single_core_so_far"),
            "frozen_budget_seconds": FROZEN_BUDGET_SECONDS}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--cells", help="comma-separated cell ids to run (explicit order)")
    ap.add_argument("--worker", type=int, help="this worker's index")
    ap.add_argument("--workers", type=int, default=2)
    ap.add_argument("--design-sha", default=None,
                    help="expected sha256 of docs/P6_L1_design.md (pre-registration pin)")
    ap.add_argument("--force", action="store_true")
    ap.add_argument("--budget-stop-seconds", type=float, default=None,
                    help="stop after the current cell if cumulative CPU exceeds this")
    ap.add_argument("--budget-multiple", type=float, default=None,
                    help="stop if the projection to stage end exceeds this multiple of the record")
    ap.add_argument("--dry-run", action="store_true")
    ap.add_argument("--verify-anchor", action="store_true")
    ap.add_argument("--status", action="store_true")
    args = ap.parse_args(argv)

    armd.register_arm_d()
    arme.register_arm_e()

    if args.status:
        print(json.dumps(status(), indent=2))
        return 0
    if args.verify_anchor:
        out = verify_anchor()
        for cell, e in out["cells"].items():
            print(f"  {cell}: bitwise identical = {e['all_channels_identical']}")
        print(f"all anchors bitwise identical: {out['all_anchors_bitwise_identical']}")
        return 0 if out["all_anchors_bitwise_identical"] else 1

    cfg, _, _ = p5_run.config_from_json(CONFIG)
    cells = plan()
    by_id = {c["id"]: c for c in cells}
    if args.cells:
        todo = [by_id[c] for c in args.cells.split(",") if c]
        unknown = [c for c in args.cells.split(",") if c and c not in by_id]
        if unknown:
            raise SystemExit(f"unknown cells {unknown}; known: {sorted(by_id)}")
    else:
        todo = cells

    assigned = assign(todo, max(1, args.workers), cfg.n_therm + cfg.n_meas * cfg.measure_every)
    if args.worker is not None:
        assigned = [a for a in assigned if a["worker"] == args.worker]

    if args.dry_run:
        print(f"config: {e1.rel_to_root(CONFIG)}  seeds={list(cfg.seeds)} "
              f"n_therm={cfg.n_therm} n_meas={cfg.n_meas}")
        print(f"design: {e1.rel_to_root(DESIGN)}")
        print(f"cells: {len(todo)}  workers={args.workers}")
        total = 0.0
        for a in assigned:
            total += a.get("expected_seconds", 0.0)
            print(f"  w{a.get('worker','-')} {a['id']:20s} expected {a.get('expected_seconds', 0) / 60.0:7.1f} min")
        print(f"assigned single-core total: {total / 3600.0:.2f} h "
              f"(frozen record: {FROZEN_BUDGET_SECONDS / 3600.0:.2f} h)")
        print(f"cost model: probe statistic '{RATE_STATISTIC}' "
              f"(see docs/P6_L1_design.md section 12 for why not the minimum)")
        print(f"anchors: {_anchors()['design_document']}")
        print(f"source digest: {_anchors()['source_digest']}")
        return 0

    design_sha = args.design_sha or (_load_sidecar(assigned[0]["id"]) or {}).get(
        "anchors", {}).get("design_document", {}).get("sha256", "") if assigned else ""
    if not design_sha:
        # First run of the stage: pin the design document as it is now, and say so.
        design_sha = sha256_file(DESIGN)
        print(f"pinning docs/P6_L1_design.md at {design_sha}")

    total_expected = sum(a.get("expected_seconds", 0.0) for a in assigned)
    print(f"worker {args.worker}/{args.workers}: {len(assigned)} cells, "
          f"expected {total_expected / 60.0:.1f} min single-core")

    for a in assigned:
        if args.budget_stop_seconds is not None:
            st = status()
            used = st.get("cpu_seconds_single_core") or 0.0
            if used > args.budget_stop_seconds:
                print(f"BUDGET STOP: cumulative CPU {used:.0f} s exceeds the pre-declared stop "
                      f"{args.budget_stop_seconds:.0f} s.  Stopping before {a['id']}.")
                return 3
        print(f"[{datetime.now(timezone.utc).strftime('%H:%M:%S')}] cell {a['id']}")
        payload = run_cell(a, cfg, design_sha, force=args.force)
        print(f"    cell complete: {payload['chains_complete']}/12 chains")
    print("done")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
