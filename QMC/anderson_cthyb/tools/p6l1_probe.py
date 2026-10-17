"""P6-L1 -- the pre-sampling cost probe.  **Timings only; no observable is recorded.**

Why this exists
---------------
The P6-K Tier-1 budget (``docs/P6_K_production_criteria.md`` section 5) is a *projection*: it
multiplies the P6-J cost rulers (``0.00184`` s/measurement on arm D, ``0.00812`` on arm E) by
``12 chains x 16000 measurements`` and a rung weight set.  Three things about that projection are
known to be loose, and one is unknowable in advance:

* the recorded sweep count is ``16000``, which **omits the ``3000`` thermalisation sweeps** the
  frozen exposure actually spends (``n_therm + n_meas * measure_every = 19000``);
* the recorded rung weights ``(0.83 + 0.95 + 1.00)`` do not scale with ``n_tau`` (a ladder's cost is
  dominated by ``O(n_tau)`` segment bookkeeping), and no ``{32, 64, 128}`` ladder can have weights
  that close to 1 at its coarsest rung;
* the authorization replaces the ladder ``{32, 64, 128}`` with ``{64, 96, 128}``, which is the
  **more expensive** of the two: the 32-rung is the cheapest rung in the ladder and the 96-rung is
  not much cheaper than the 128-rung;
* and P6-H measured a **5.85x session factor** between eras, larger than every other uncertainty in
  the plan.  A projection taken in one minute of wall-clock is a projection taken at one point in a
  distribution that this project has already seen move by a factor of six.

So the cost is measured here, on this machine, in this session, with the frozen construction, before
any production sampling starts.  The measurement protocol is built for a **shared, variable machine**
rather than for an idle one:

* one sampler per ``(arm, rung)`` is constructed and equilibrated once (``N_THERM_PROBE`` sweeps,
  untimed: a sweep's cost grows with the configuration's expansion order, so timing from the empty
  configuration understates it by a rung-dependent amount);
* timed blocks then run **interleaved over rounds** -- every ``(arm, rung)`` is timed once per round
  -- so that a slow period is spread across all cells instead of being charged to whichever cell
  happened to be running;
* both wall and CPU seconds are recorded per block, so contention (``wall >> cpu``) is *visible*
  rather than being absorbed into the rate;
* the reported rate per ``(arm, rung)`` is the **minimum** over rounds, which is the standard robust
  estimator of the uncontended cost, and the spread is reported alongside it so that the
  uncertainty of the projection is not hidden.

Discipline
----------
This tool constructs the samplers and runs them, and therefore *is* sampling in the physical sense.
It is written so that it cannot inform a single acceptance threshold:

* it records **wall and CPU seconds and nothing else** -- no ``l_single``, no ``n_up``, no ``D_occ``,
  no order histogram, no acceptance rate, no sign;
* every array the chains produce is dropped at the end of the run;
* the point is the already-published production point ``(1, 6)``, whose ED oracle is on the record
  (``docs/P6_L1_ed_oracle.json``), so nothing here is a new measurement of anything;
* ``docs/P6_L1_design.md`` -- the pre-registration -- is written and hashed *after* this probe and
  *before* any production chain, and it states this ordering.

Usage
-----
    python -I tools/p6l1_probe.py              # a few minutes, prints the projection
    python -I tools/p6l1_probe.py --rounds 6 --no-write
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
import p6_e2_run as e2  # noqa: E402
import p6_e2f_arm_d as armd  # noqa: E402
import p6h_arm_e as arme  # noqa: E402
from updates import Grid, UniformLength  # noqa: E402

CONFIG = os.path.join(_ROOT, "config", "p5_coarse.json")
POINT = (1.0, 6.0)          # the published production point
RUNGS = (64, 96, 128)
ARMS = ("D", "E")

N_THERM_PROBE = 200                 # untimed equilibration per (arm, rung)
N_MEAS_PROBE = {"D": 800, "E": 600}  # sweeps per timed block
ROUNDS = 4                          # timed rounds; blocks are interleaved over rounds

#: The frozen exposure this projection is for (config/p5_coarse.json).
N_THERM_PROD = 3000
N_MEAS_PROD = 16000
SWEEPS_PER_CHAIN = N_THERM_PROD + N_MEAS_PROD
CHAINS_PER_ARM = 12

#: The recorded P6-K Tier-1 budget, single-core: 3 points x 88.6 min.
FROZEN_BUDGET_SECONDS = 3 * 88.6 * 60.0
#: The frozen P6-K cost rulers (P6-J), in seconds per measurement.
RULER = {"D": 0.00184, "E": 0.00812}


def _median(xs):
    """Median of a short list, without importing the stdlib ``statistics``.

    ``src/statistics.py`` shadows the stdlib module inside this project's tools (``src`` is on
    ``sys.path``), so importing the stdlib one breaks ``src/observables.py``.  Use numpy.
    """
    return float(np.median(np.asarray(xs, dtype=float)))


def build_chain(arm: str, n_tau: int, cfg):
    """One equilibrated sampler at ``(POINT, n_tau)``.  Returns the chain object."""
    point = ps.point_of(POINT[0], POINT[1], cfg.beta, n_tau, cfg.gamma, cfg.D)
    model, _, _ = ps.build_model(point, cfg)
    grid = Grid(point.beta, int(point.n_tau))
    lengths = UniformLength(point.beta, int(point.n_tau))
    cls, _, _, _ = e2.ARMS[arm]
    ch = cls(model, grid, lengths, cfg.amplitude, seed=int(cfg.seeds[0]),
             p_complement=cfg.p_complement)
    ch.run(n_therm=N_THERM_PROBE, n_meas=20, measure_every=1)   # warm-up, not timed
    return ch


def timed_block(ch, n_meas: int) -> dict:
    """Run ``n_meas`` further sweeps of the same chain and return timings only."""
    t0, p0 = time.perf_counter(), time.process_time()
    ch.run(n_therm=0, n_meas=n_meas, measure_every=1)   # continues this chain
    wall = time.perf_counter() - t0
    cpu = time.process_time() - p0
    return {"n_meas": int(n_meas), "wall_seconds": round(wall, 4), "cpu_seconds": round(cpu, 4),
            "ms_per_sweep_wall": 1000.0 * wall / n_meas,
            "ms_per_sweep_cpu": 1000.0 * cpu / n_meas,
            "cpu_over_wall": (cpu / wall) if wall > 0 else None}


def project(blocks: list) -> dict:
    """Cost per point and per stage from the measured ms/sweep, per rung (measured, not scaled)."""
    sec_per_chain = {}
    for arm in ARMS:
        for nt in RUNGS:
            ms = blocks[f"{arm}@{nt}"]["ms_per_sweep_wall_min"]
            sec_per_chain[f"{arm}@{nt}"] = ms * SWEEPS_PER_CHAIN / 1000.0
    point_seconds = sum(sec_per_chain.values()) * CHAINS_PER_ARM
    total_seconds = point_seconds * 3.0
    # The same design priced with the frozen P6-J rulers, for the comparison.
    frozen_units = sum(RULER[arm] * SWEEPS_PER_CHAIN for arm in ARMS for _ in RUNGS)
    frozen_ruler_seconds = frozen_units * CHAINS_PER_ARM * 3.0
    return {
        "seconds_per_chain": sec_per_chain,
        "minutes_per_arm_rung_cell": {k: v * CHAINS_PER_ARM / 60.0
                                      for k, v in sec_per_chain.items()},
        "minutes_per_point": point_seconds / 60.0,
        "hours_for_three_points_single_core": total_seconds / 3600.0,
        "frozen_budget_hours_single_core": FROZEN_BUDGET_SECONDS / 3600.0,
        "ratio_of_projection_to_frozen_budget": total_seconds / FROZEN_BUDGET_SECONDS,
        "within_frozen_budget": bool(total_seconds <= FROZEN_BUDGET_SECONDS),
        "wall_hours_on_two_workers": total_seconds / 3600.0 / 2.0,
        "frozen_ruler_hours_for_this_ladder_single_core": frozen_ruler_seconds / 3600.0,
        "frozen_ruler_hours_for_the_frozen_ladder_32_64_128": (
            sum(RULER[arm] * SWEEPS_PER_CHAIN for arm in ARMS) * (0.25 + 0.5 + 1.0)
            * CHAINS_PER_ARM * 3.0 / 3600.0),
    }


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--rounds", type=int, default=ROUNDS)
    ap.add_argument("--no-write", action="store_true")
    ap.add_argument("--results", default=os.path.join(_ROOT, "results"))
    args = ap.parse_args(argv)

    armd.register_arm_d()      # e2.ARMS["D"]
    arme.register_arm_e()      # e2.ARMS["E"]
    cfg, _, _ = p5_run.config_from_json(CONFIG)
    cells = [(arm, nt) for nt in RUNGS for arm in ARMS]
    print(f"probe: point={POINT} rungs={RUNGS} exposure={N_THERM_PROD}+{N_MEAS_PROD} sweeps/chain")
    print(f"       arms={ARMS} chains/arm={CHAINS_PER_ARM} rounds={args.rounds} "
          f"blocks={N_MEAS_PROBE}")
    print(f"       frozen budget = {FROZEN_BUDGET_SECONDS:.0f} s single-core "
          f"({FROZEN_BUDGET_SECONDS / 3600.0:.2f} h)\n")

    print("equilibrating one sampler per (arm, rung) ...")
    chains = {c: build_chain(c[0], c[1], cfg) for c in cells}

    sequence, per_cell = [], {c: [] for c in cells}
    for r in range(args.rounds):
        for c in cells:
            b = timed_block(chains[c], N_MEAS_PROBE[c[0]])
            b["arm"], b["n_tau"], b["round"] = c[0], c[1], r
            sequence.append(b)
            per_cell[c].append(b)
        line = "  ".join(f"{c[0]}@{c[1]}:{per_cell[c][-1]['ms_per_sweep_wall']:6.3f}"
                         for c in cells)
        print(f"  round {r}: {line}")

    blocks = {}
    for c in cells:
        walls = [b["ms_per_sweep_wall"] for b in per_cell[c]]
        cpus = [b["ms_per_sweep_cpu"] for b in per_cell[c]]
        ratios = [b["cpu_over_wall"] for b in per_cell[c] if b["cpu_over_wall"] is not None]
        blocks[f"{c[0]}@{c[1]}"] = {
            "arm": c[0], "n_tau": c[1], "sampler_class": e2.ARMS[c[0]][0].__name__,
            "n_rounds": len(walls),
            "ms_per_sweep_wall_all_rounds": walls,
            "ms_per_sweep_wall_min": min(walls),
            "ms_per_sweep_wall_median": _median(walls),
            "ms_per_sweep_cpu_min": min(cpus),
            "ms_per_sweep_cpu_median": _median(cpus),
            "cpu_over_wall_min": min(ratios) if ratios else None,
            "cpu_over_wall_median": _median(ratios) if ratios else None,
            "load_spread_ratio_max_over_min": max(walls) / min(walls),
        }

    proj = project(blocks)
    print("\nper (arm, rung): min / median ms per sweep over rounds, and the load spread")
    for k in sorted(blocks):
        b = blocks[k]
        print(f"  {k:8s} min {b['ms_per_sweep_wall_min']:7.4f}  "
              f"med {b['ms_per_sweep_wall_median']:7.4f}  "
              f"spread x{b['load_spread_ratio_max_over_min']:.2f}  "
              f"cpu/wall min {b['cpu_over_wall_min']:.3f}")
    print("\nprojection from the measured rates (19000 sweeps/chain, 12 chains/arm, 3 rungs):")
    for k in sorted(proj["minutes_per_arm_rung_cell"]):
        print(f"  {k:8s}: {proj['seconds_per_chain'][k]:8.1f} s/chain   "
              f"cell {proj['minutes_per_arm_rung_cell'][k]:6.1f} min")
    print(f"  per point: {proj['minutes_per_point']:.1f} min single-core")
    print(f"  3 points : {proj['hours_for_three_points_single_core']:.2f} h single-core "
          f"({proj['wall_hours_on_two_workers']:.2f} h wall on 2 workers)")
    print(f"  frozen budget: {proj['frozen_budget_hours_single_core']:.2f} h single-core -> "
          f"ratio {proj['ratio_of_projection_to_frozen_budget']:.3f}, "
          f"within budget: {proj['within_frozen_budget']}")
    print(f"  the same ladder priced with the frozen P6-J rulers: "
          f"{proj['frozen_ruler_hours_for_this_ladder_single_core']:.2f} h single-core")
    print(f"  the frozen {{32,64,128}} ladder priced with the frozen rulers: "
          f"{proj['frozen_ruler_hours_for_the_frozen_ladder_32_64_128']:.2f} h")

    payload = {
        "stage": "P6-L1", "task": "pre-sampling cost probe",
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "records": ("wall and CPU seconds only; NO observable, histogram, acceptance rate or sign"),
        "why": ("P6-K's Tier-1 budget omits the 3000 thermalisation sweeps and uses rung weights "
                "that do not scale with n_tau; the authorization's {64,96,128} ladder is more "
                "expensive than the frozen {32,64,128}; P6-H measured a 5.85x session factor"),
        "point": list(POINT), "rungs": list(RUNGS), "arms": list(ARMS),
        "n_therm_probe_untimed": N_THERM_PROBE, "n_meas_per_block": N_MEAS_PROBE,
        "rounds": args.rounds, "cell_order_within_round": [f"{a}@{n}" for n in RUNGS for a in ARMS],
        "n_therm_production": N_THERM_PROD, "n_meas_production": N_MEAS_PROD,
        "sweeps_per_chain": SWEEPS_PER_CHAIN, "chains_per_arm": CHAINS_PER_ARM,
        "frozen_rulers_s_per_measurement": RULER,
        "blocks": blocks, "sequence": sequence, "projection": proj,
        "config_sha256": None, "tool_sha256": None,
    }
    for key, path in (("config_sha256", CONFIG), ("tool_sha256", os.path.abspath(__file__))):
        with open(path, "rb") as fh:
            payload[key] = hashlib.sha256(fh.read()).hexdigest()

    if not args.no_write:
        out = os.path.join(args.results, "p6l1_probe.json")
        with open(out, "w", encoding="utf-8") as fh:
            json.dump(payload, fh, indent=2, sort_keys=True)
            fh.flush()
            os.fsync(fh.fileno())
        print(f"\nwrote {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
