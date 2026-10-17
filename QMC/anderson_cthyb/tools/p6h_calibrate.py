"""P6-H criterion C7 -- same-session cost calibration of arms C, D and E.

Why this exists
---------------
Arm E sampled in **259.8 s wall / 224.4 s cpu**, against a projection of ~38 s derived from arm D's
stored `cpu_seconds = 58.08` at the same lattice, same sweep counts, same seeds.  The discrepancy is
a factor of 4.4 and it has two possible explanations that are *not* interchangeable:

1. **The session is slower.**  P6-C/E2 measured per-sweep cost varying by 1.46x between sessions with
   identical code, and this session has heavy unrelated load (browsers, a LaTeX editor, a PDF
   viewer).
2. **Arm E is genuinely more expensive per sweep**, which would be a real finding and would change
   the C7 verdict.

Guessing between them is not acceptable, and C7's own text already demands "an explicit same-session
calibration".  This runs arms C, D and E back to back, in one process, at one point, on one lattice,
and times them.  The C/D pair pins the session factor, because both were timed in the P6-G session
too (45.55 s and 59.00 s wall); the D/E pair then gives the arm effect **within** this session, where
the session factor cancels.

This is a cost measurement, not a physics run
---------------------------------------------
`n_meas = 800` per chain with `tau_int ~ 30` leaves `N_eff ~ 27`, so none of the means printed here
is a physics result and none is compared with anything.  The only outputs that mean anything are
seconds per sweep, scored proposals per sweep, and the mean order -- the last because per-move cost
is `O(k)`, so a large order difference between arms would explain a cost difference and must be
checked rather than assumed away.

**This short sweep is not a valid instrument for the absolute cost**, and the mean order is why.
With `n_therm = 200` the chains are nowhere near equilibrium and sit at low order, so they are
cheaper per sweep than production is; the run is a *lower* bound on the equilibrium per-sweep cost.
It is sound only for the **D/E ratio within one process**, where that bias largely cancels, and even
there it must be read with the C/D session-factor pair, which is a consistency check on the method
itself: two arms whose true session factor is one number must return the same number here.  For the
absolute question use `replay`, which runs the production protocol in this session.

One chain (seed 101), not two: the quantity is a per-sweep cost and a second chain would only double
the wall-clock without adding information.

Usage
-----
    python tools/p6h_calibrate.py
"""

from __future__ import annotations

import argparse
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
import p6_e1_run as e1  # noqa: E402
import p6_e2_run as e2  # noqa: E402
import p6_e2f_arm_d as arm_d  # noqa: E402
import p6h_arm_e as ae  # noqa: E402
import phase_scan as ps  # noqa: E402
from segments import SPINS  # noqa: E402
from updates import Grid, UniformLength  # noqa: E402

__all__ = ["calibrate", "N_THERM", "N_MEAS", "SEED"]

#: Short by design -- this is a per-sweep cost measurement.  Counters are reset after thermalisation
#: by `Sampler.run`, so the scored-proposal total covers exactly `N_MEAS` sweeps.
N_THERM = 200
N_MEAS = 800
SEED = 101

#: Stored P6-G timings at this lattice, same sweep counts, for the session-factor comparison.
#: Two chains x (3000 + 16000) sweeps each.  Compared **per chain-sweep** -- an earlier draft of this
#: file divided an 800-sweep wall-clock by a 19000-sweep reference and produced a "0.024x session
#: factor", which is a unit error, not a measurement.
REFERENCE_WALL = {"C": 45.55, "D": 59.00}
REFERENCE_SWEEPS_PER_CHAIN = 19000
REFERENCE_CHAINS = 2
REFERENCE_MS_PER_SWEEP = {k: 1000.0 * v / REFERENCE_CHAINS / REFERENCE_SWEEPS_PER_CHAIN
                          for k, v in REFERENCE_WALL.items()}


def _scored(ch) -> tuple:
    """``(attempted, proposed)`` summed over every (move, spin) row of the acceptance counters."""
    att = pro = 0
    for _key, d in ch.acceptance_rates().items():
        att += int(d["attempted"])
        pro += int(d["proposed"])
    return att, pro


def _one_arm(name, cls, point, config, n_therm, n_meas) -> dict:
    model, _, _ = ps.build_model(point, config)
    grid = Grid(point.beta, int(point.n_tau))
    lengths = UniformLength(point.beta, int(point.n_tau))
    t0, p0 = time.time(), time.process_time()
    ch = cls(model, grid, lengths, config.amplitude, seed=SEED,
             p_complement=config.p_complement).run(n_therm=n_therm, n_meas=n_meas,
                                                   measure_every=1)
    wall, cpu = time.time() - t0, time.process_time() - p0
    att, pro = _scored(ch)
    #: The run performs `n_therm + n_meas` sweeps, and the reference below divides by the same total
    #: (`REFERENCE_SWEEPS_PER_CHAIN = 3000 + 16000`).  Dividing by `n_meas` alone -- as an earlier
    #: draft did -- inflates every per-sweep figure by `(n_therm + n_meas) / n_meas`, i.e. by 1.25x at
    #: the short counts and by 1.19x at the replay counts, and would have biased the session factor.
    n_sweeps = n_therm + n_meas
    hist = {s: np.asarray(ch.order_histogram(s), dtype=float) for s in SPINS}
    #: Mean order is a *diagnostic*, not decoration: per-move cost is O(k), so a run that has not
    #: equilibrated sits at atypically low order and is cheaper per sweep than production.  A short
    #: run's per-sweep cost is therefore a lower bound on the equilibrium cost, which is exactly the
    #: bias the `replay` path exists to remove.
    mean_order = {s: float(h.dot(np.arange(h.size)) / n_meas) for s, h in hist.items()}
    return {"arm": name, "sampler_class": cls.__name__, "m1_repeats": int(cls.M1_REPEATS),
            "wall_seconds": round(wall, 3), "cpu_seconds": round(cpu, 3),
            "n_sweeps_timed": int(n_sweeps),
            "ms_per_sweep_wall": round(1000.0 * wall / n_sweeps, 4),
            "attempts_per_sweep": round(att / n_meas, 3),
            "scored_per_sweep": round(pro / n_meas, 3),
            "us_per_scored_wall": round(1e6 * wall / pro, 2) if pro else None,
            "mean_order": {s: round(v, 3) for s, v in mean_order.items()},
            "max_order": {s: int(np.max(np.nonzero(h)[0])) for s, h in hist.items()},
            "reference_ms_per_sweep_P6G": (round(REFERENCE_MS_PER_SWEEP[name], 4)
                                           if name in REFERENCE_WALL else None),
            "session_factor": (round((1000.0 * wall / n_sweeps) / REFERENCE_MS_PER_SWEEP[name], 3)
                               if name in REFERENCE_WALL else None)}


def calibrate(results: str = None, n_therm: int = N_THERM, n_meas: int = N_MEAS) -> dict:
    results = results or os.path.join(_ROOT, "results")
    arm_d.register_arm_d()
    ae.register_arm_e()
    cfg, _, _ = p5_run.config_from_json(ae.CONFIG)
    point = ps.point_of(ae.POINT[0], ae.POINT[1], cfg.beta, ae.N_TAU, cfg.gamma, cfg.D)

    arms = (("C", e2.ARMS["C"][0]), ("D", e2.ARMS["D"][0]), ("E", e2.ARMS["E"][0]))
    print(f"C7 same-session calibration: point={ae.POINT} n_tau={ae.N_TAU} h={cfg.beta/ae.N_TAU:.6f}")
    print(f"  one chain (seed {SEED}), n_therm={n_therm}, n_meas={n_meas}, measure_every=1")
    print(f"  this is a COST measurement; {n_meas} measurements is far too few for any physics\n")
    rows = []
    for name, cls in arms:
        r = _one_arm(name, cls, point, cfg, n_therm, n_meas)
        rows.append(r)
        sf = f"  session factor vs P6-G: {r['session_factor']:.3f}x" if r["session_factor"] else ""
        print(f"  arm {name} ({r['sampler_class']}, M1_REPEATS={r['m1_repeats']}): "
              f"{r['wall_seconds']:.2f} s wall / {r['cpu_seconds']:.2f} s cpu")
        print(f"        {r['ms_per_sweep_wall']:.3f} ms/sweep   "
              f"{r['attempts_per_sweep']:.2f} attempts/sweep   "
              f"{r['scored_per_sweep']:.3f} scored/sweep   "
              f"{r['us_per_scored_wall']:.1f} us/scored{sf}")
        print(f"        mean order up={r['mean_order']['up']:.2f} dn={r['mean_order']['dn']:.2f}\n")

    by = {r["arm"]: r for r in rows}
    sf_c = by["C"]["session_factor"]
    sf_d = by["D"]["session_factor"]
    within = by["E"]["ms_per_sweep_wall"] / by["D"]["ms_per_sweep_wall"]
    within_c = by["E"]["ms_per_sweep_wall"] / by["C"]["ms_per_sweep_wall"]
    print(f"session factor (this session / P6-G), arms C and D: {sf_c:.3f}x and {sf_d:.3f}x")
    print(f"arm E / arm D, within this session: {within:.3f}x wall per sweep")
    print(f"arm E / arm C, within this session: {within_c:.3f}x wall per sweep")

    payload = {
        "experiment": "P6-H", "task": "criterion C7 -- same-session cost calibration",
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "point": [float(ae.POINT[0]), float(ae.POINT[1])], "n_tau": int(ae.N_TAU),
        "h": float(cfg.beta) / ae.N_TAU, "n_therm": int(n_therm), "n_meas": int(n_meas),
        "seed": SEED, "n_chains": 1,
        "caveat": (f"{n_meas} measurements per chain leaves N_eff ~ {n_meas//30}; the means are not "
                   "physics results and are not reported as such.  Only the timings, the proposal "
                   "counts and the mean order are used."),
        "rows": rows,
        "session_factor_armC": sf_c, "session_factor_armD": sf_d,
        "armE_over_armD_within_session": round(within, 3),
        "armE_over_armC_within_session": round(within_c, 3),
    }
    path = os.path.join(results, "p6h_calibration.json")
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(e1.plain(payload), fh, indent=2, sort_keys=True)
        fh.flush()
        os.fsync(fh.fileno())
    print(f"\nwrote {e1.rel_to_root(path)}")
    return payload


def replay(arm: str, results: str = None, n_therm: int = 3000, n_meas: int = 16000,
           seed: int = SEED) -> dict:
    """One arm, **one chain**, at the production sweep counts, timed in this session.

    The short calibration above is the wrong instrument for the absolute question, because 800
    sweeps is too few to amortise interpreter and cache warm-up and the chains are nowhere near
    equilibrium.  This replays the reference protocol exactly -- `n_therm = 3000`, `n_meas = 16000`,
    `measure_every = 1` -- with a single chain, so its wall-clock is directly comparable with arm
    E's measured 259.8 s **divided by two**, since arm E ran two chains sequentially.

    Arm E's own two-chain run is not repeated: it is already on disk with its provenance, and
    re-running it would spend wall-clock to re-measure something already measured.
    """
    results = results or os.path.join(_ROOT, "results")
    arm_d.register_arm_d()
    ae.register_arm_e()
    cfg, _, _ = p5_run.config_from_json(ae.CONFIG)
    point = ps.point_of(ae.POINT[0], ae.POINT[1], cfg.beta, ae.N_TAU, cfg.gamma, cfg.D)
    cls = e2.ARMS[arm][0]
    print(f"production replay: arm {arm} ({cls.__name__}, M1_REPEATS={cls.M1_REPEATS}), "
          f"1 chain seed {seed}, n_therm={n_therm}, n_meas={n_meas}")
    r = _one_arm(arm, cls, point, cfg, n_therm, n_meas)
    per_chain_E = 259.78 / 2.0
    r.update({"n_chains": 1, "seed": seed,
              "armE_two_chain_wall_seconds": 259.78,
              "armE_wall_seconds_per_chain": round(per_chain_E, 3),
              "replay_over_armE_per_chain": round(r["wall_seconds"] / per_chain_E, 3)})
    print(f"  {r['wall_seconds']:.2f} s wall / {r['cpu_seconds']:.2f} s cpu for one chain")
    print(f"  arm E per chain was {per_chain_E:.2f} s, so this replay is "
          f"{r['replay_over_armE_per_chain']:.3f}x arm E per chain")
    path = os.path.join(results, f"p6h_replay_arm{arm}.json")
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(e1.plain({"experiment": "P6-H",
                            "task": "C7 production replay of a reference arm",
                            "created_utc": datetime.now(timezone.utc).isoformat(),
                            "n_tau": int(ae.N_TAU), "h": float(cfg.beta) / ae.N_TAU,
                            "point": [float(ae.POINT[0]), float(ae.POINT[1])], **r}),
                  fh, indent=2, sort_keys=True)
        fh.flush()
        os.fsync(fh.fileno())
    print(f"  wrote {e1.rel_to_root(path)}")
    return r


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--results", default=os.path.join(_ROOT, "results"))
    ap.add_argument("--n-therm", type=int, default=N_THERM)
    ap.add_argument("--n-meas", type=int, default=N_MEAS)
    ap.add_argument("--replay", choices=("B", "C", "D", "E"),
                    help="production-count, one-chain replay of one arm instead of the short sweep")
    ap.add_argument("--replay-n-therm", type=int, default=3000)
    ap.add_argument("--replay-n-meas", type=int, default=16000)
    args = ap.parse_args(argv)
    if args.replay:
        replay(args.replay, args.results, args.replay_n_therm, args.replay_n_meas)
        return 0
    calibrate(args.results, args.n_therm, args.n_meas)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
