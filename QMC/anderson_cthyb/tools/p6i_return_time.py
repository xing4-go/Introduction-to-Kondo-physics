"""P6-I section 4 -- targeted return-time experiment in the joint-full sector.

The question
------------
P6-H's C2 failed because the joint-full sector -- ``k_up == 0, l_up > 0, k_dn == 0, l_dn > 0``
-- was never entered in 32000 production measurements.  That is consistent with two very
different readings:

  (a) the sector is a genuine near-trap: the chain cannot get there, or cannot leave once it
      is there, so production is not sampling the target distribution; or
  (b) the sector is an ordinary rare equilibrium state whose *weight* is small, and the zero is
      a counting outcome, not an ergodicity failure.

Section 4 asks for the experiment that separates them: initialise a chain **inside** the sector
and watch the clock.  A chain that leaves within a few sweeps is not trapped.  A chain that
stays for thousands of sweeps is.

Design, fixed before the run
----------------------------
Point, lattice, sampler class and configuration are production's, unchanged: ``(1, 6)``,
``beta = 10``, ``n_tau = 128``, ``p_complement = 1.0``, ``amplitude = 2.0``, Arm E
(``M1_REPEATS = 1`` + M4), the same ``config/p5_coarse.json``.  Nothing is thermalised: the
initial configuration *is* the point of the experiment.

Three parts, all inside the authorization's 10-minute sampler budget:

* **A -- the specified experiment.**  One chain, seed 101, **2000 sweeps**, initialised at
  joint-full, every sweep recorded.  Measures the first exit time and any return.
* **B -- exit-time distribution.**  64 independent chains, 50 sweeps each, all initialised at
  joint-full, seeds 5000..5063.  Part A gives one draw from the exit-time distribution; this
  gives 64, so "leaves within a few sweeps" can be a distribution rather than a single number.
  This is a *separate pre-declared diagnostic*, not a lengthening of A: no chain in B is longer
  than 50 sweeps and A is not extended.
* **C -- re-entry from the degenerate partner.**  At this point ``x = 1`` means ``eps_d = -U``,
  so ``(full, full)``, ``(full, empty)`` and ``(empty, full)`` -- the three occupied ``k = 0``
  configurations -- have *exactly* equal weight ``exp(-beta eps_d)``.  By detailed balance the
  rate out of joint-full therefore equals the rate *into* it from its degenerate partners.
  64 chains, 50 sweeps each, initialised at ``(empty, full)``, measuring the time to reach
  ``(full, full)``.  This is the return time that is actually measurable: the return from the
  *rest* of configuration space is governed by the equilibrium weight and is censored here.

What is deliberately not done
-----------------------------
* No equilibrium observable is estimated from any of these chains.  A chain initialised in a
  rare sector is not an equilibrium sample, and section 4 says so explicitly.  The raw arrays are
  stored for provenance; the analyser reads only sectors and times.
* No sweep count is increased after seeing a result.  Part A is 2000 sweeps as specified, and a
  censored return in A is reported as censoring rather than chased.

Usage
-----
    python tools/p6i_return_time.py --run
    python tools/p6i_return_time.py --dry-run-from-stored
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
import p6h_arm_e as arm  # noqa: E402
import phase_scan as ps  # noqa: E402

from updates import Grid, UniformLength  # noqa: E402
from segments import Configuration, SpinConfig  # noqa: E402

__all__ = ["SECTOR_OF", "sector_series", "run_experiment", "run_part_a", "run_replicated",
           "geometric_test"]

POINT = (1.0, 6.0)
N_TAU = 128
CONFIG = os.path.join(_ROOT, "config", "p5_coarse.json")

N_SWEEPS_A = 2000        # section 4: "approximately 2000 diagnostic sweeps"
N_REP = 64               # replicates for parts B and C
N_SWEEPS_BC = 50
SEED_A = 101             # the production seed, so part A is production's own chain
SEED_B0 = 5000
SEED_C0 = 6000

WALL_BUDGET_S = 600.0    # authorization: 10 minutes of additional sampler wall-clock


def _classify(k: int, l: float) -> str:
    """One spin's sector letter.  ``k == 0`` splits into full / empty; anything else is mixed."""
    if k != 0:
        return "M"
    return "F" if l > 0.0 else "E"


def sector_series(k_up, k_dn, l_up, l_dn) -> np.ndarray:
    """Per-sweep two-letter sector labels, e.g. ``'FF'`` is joint-full and ``'EE'`` both empty."""
    k_up, k_dn = np.asarray(k_up), np.asarray(k_dn)
    l_up, l_dn = np.asarray(l_up), np.asarray(l_dn)
    u = np.where(k_up != 0, "M", np.where(l_up > 0.0, "F", "E"))
    d = np.where(k_dn != 0, "M", np.where(l_dn > 0.0, "F", "E"))
    return np.char.add(u.astype(str), d.astype(str))


SECTOR_OF = {"FF": "joint-full", "FE": "up-full/dn-empty", "EF": "up-empty/dn-full",
             "EE": "both-empty"}


def _make_sampler(model, grid, lengths, cfg, seed, initial):
    return arm.ArmE(model, grid, lengths, cfg.amplitude, seed=int(seed),
                    p_complement=cfg.p_complement, initial=initial)


def run_part_a(model, grid, lengths, cfg, beta) -> dict:
    init = Configuration.empty(beta).with_spin("up", SpinConfig.occupied(beta)) \
                                    .with_spin("dn", SpinConfig.occupied(beta))
    t0 = time.time()
    ch = _make_sampler(model, grid, lengths, cfg, SEED_A, init).run(
        n_therm=0, n_meas=N_SWEEPS_A, measure_every=1)
    wall = time.time() - t0
    sec = sector_series(ch.k_up, ch.k_dn, ch.l_up, ch.l_dn)
    ff = np.flatnonzero(sec == "FF")
    away = np.flatnonzero(sec != "FF")
    first_exit = None if away.size == 0 else int(away[0])
    # Return time: the first sweep strictly after the exit at which joint-full recurs.  Censored
    # (None) when it never does inside the window -- reported as censoring, not chased.
    after = np.flatnonzero(sec[first_exit:] == "FF") if first_exit is not None else np.array([])
    return_sweep = None if after.size == 0 else int(first_exit + after[0])
    reentries = int(np.sum((sec[1:] == "FF") & (sec[:-1] != "FF")))
    runs = _run_lengths(sec == "FF")
    return {
        "seed": SEED_A, "n_sweeps": N_SWEEPS_A, "wall_seconds": round(wall, 3),
        "initial_sector": sec[0],
        "first_exit_sweep": first_exit,
        "return_sweep_after_exit": return_sweep,
        "return_delay_sweeps": (None if return_sweep is None
                                else int(return_sweep - first_exit)),
        "return_censored": return_sweep is None,
        "censoring_window_sweeps": (N_SWEEPS_A - first_exit
                                    if return_sweep is None and first_exit is not None else None),
        "entered_joint_full_total": int(np.sum(sec == "FF")),
        "reentry_events_after_exit": reentries,
        "residence_runs_joint_full": runs,
        "sector_counts": {s: int(np.sum(sec == s)) for s in np.unique(sec)},
        "sector_trajectory_rle": _rle(sec),
        "accept": {f"{m}/{s}": [int(x) for x in v] for (m, s), v in ch.accept.items()},
        "raw": {"k_up": ch.k_up.tolist(), "k_dn": ch.k_dn.tolist(),
                "l_up": ch.l_up.tolist(), "l_dn": ch.l_dn.tolist()},
    }


def _run_lengths(mask: np.ndarray) -> list:
    """Lengths of maximal True runs."""
    out, n = [], 0
    for v in mask:
        if v:
            n += 1
        elif n:
            out.append(n)
            n = 0
    if n:
        out.append(n)
    return out


def _rle(seq: np.ndarray) -> list:
    """Run-length encode a label sequence as ``[[label, count], ...]``."""
    out = []
    for v in seq:
        if out and out[-1][0] == v:
            out[-1][1] += 1
        else:
            out.append([str(v), 1])
    return out


def run_replicated(model, grid, lengths, cfg, beta, initial, seed0, target, label,
                   mode: str = "hit") -> dict:
    """``N_REP`` independent chains from ``initial``, each of ``N_SWEEPS_BC`` sweeps.

    ``mode = "hit"`` records the first sweep at which ``target`` is occupied (part C: the chain
    starts outside it).  ``mode = "exit"`` records the first sweep at which the chain *leaves*
    the sector it was initialised in (part B: every chain starts inside ``target``, so a
    first-hit time would be identically 0 and would measure nothing).  Exit mode additionally
    records whether ``target`` is re-entered after that exit, so the part-B chains still report
    the return channel -- censored, and labelled as censored.
    """
    if mode not in ("hit", "exit"):
        raise ValueError(f"mode must be 'hit' or 'exit', got {mode!r}")
    first = []
    reentry = []
    walls = []
    accept_tot: dict = {}
    all_rle = []
    for i in range(N_REP):
        t0 = time.time()
        ch = _make_sampler(model, grid, lengths, cfg, seed0 + i, initial).run(
            n_therm=0, n_meas=N_SWEEPS_BC, measure_every=1)
        walls.append(time.time() - t0)
        sec = sector_series(ch.k_up, ch.k_dn, ch.l_up, ch.l_dn)
        if mode == "hit":
            idx = np.flatnonzero(sec == target)
        else:
            idx = np.flatnonzero(sec != target)
        first.append(int(idx[0]) if idx.size else None)
        if mode == "exit" and idx.size:
            back = np.flatnonzero(sec[int(idx[0]):] == target)
            reentry.append(int(idx[0] + back[0]) if back.size else None)
        else:
            reentry.append(None)
        all_rle.append(_rle(sec))
        for kk, v in ch.accept.items():
            key = f"{kk[0]}/{kk[1]}"
            cur = accept_tot.setdefault(key, [0, 0, 0])
            for j in range(3):
                cur[j] += int(v[j])
    observed = [f for f in first if f is not None]
    back = [f for f in reentry if f is not None]
    time_key = "first_exit_sweeps" if mode == "exit" else "first_hit_sweeps"
    return {
        "label": label, "mode": mode, "target": target, "n_rep": N_REP,
        "n_sweeps_each": N_SWEEPS_BC, "seed0": seed0,
        time_key: first,
        "n_observed": len(observed),
        "n_censored": N_REP - len(observed),
        "observed_min": min(observed) if observed else None,
        "observed_mean": (float(np.mean(observed)) if observed else None),
        "observed_median": (float(np.median(observed)) if observed else None),
        "observed_max": max(observed) if observed else None,
        "observed_histogram": ({str(v): observed.count(v) for v in sorted(set(observed))}
                               if observed else {}),
        "reentry_sweeps": reentry,
        "n_reentered": len(back),
        "reentry_censored": N_REP - len(back),
        "accept_totals": accept_tot,
        "wall_seconds_total": round(float(np.sum(walls)), 3),
        "trajectories_rle": all_rle,
    }


def geometric_test(observed: list, p: float = 2.0 / 3.0, kmax: int = 4,
                   n_rep: int = N_REP) -> dict:
    """Compare an exit-time sample with ``Geometric(p)``.

    The frozen prediction (docs/P6_I_revised_criteria.md section 4.1) is that leaving
    ``(full, full)`` is exactly geometric with ``p = 2/3``, because only the M3 'up' and 'dn'
    variants escape and each is proposed with probability 1/3.  Bins are exit times ``1..kmax``
    plus a pooled ``> kmax`` tail; chains that never left are censored into that tail and flagged,
    never dropped.  The chi-square is reported with its pre-declared caveat: with 64 chains and a
    censored tail the small-count bins make it indicative, which is why the pre-declared decision
    rule is stated on the *mean* (in ``[1.2, 2.0]``) rather than on the chi-square.
    """
    counts = {k: 0 for k in range(1, kmax + 1)}
    tail = 0
    for v in observed:
        if v is None or v > kmax:
            tail += 1
        else:
            counts[v] += 1
    # Geometric(p) on {1,2,...}: P(X = k) = (1-p)^(k-1) p; P(X > kmax) = (1-p)^kmax.
    exp = {k: n_rep * p * (1.0 - p) ** (k - 1) for k in range(1, kmax + 1)}
    exp["tail"] = n_rep * (1.0 - p) ** kmax
    obs = dict(counts)
    obs["tail"] = tail
    chi2 = sum((obs[k] - exp[k]) ** 2 / exp[k] for k in list(counts) + ["tail"] if exp[k] > 0)
    obs_values = [v for v in observed if v is not None]
    mean = float(np.mean(obs_values)) if obs_values else None
    return {
        "hypothesis": "exit time ~ Geometric(p = 2/3), mean 1.5",
        "p": p, "kmax": kmax,
        "observed_counts": {str(k): obs[k] for k in list(counts) + ["tail"]},
        "expected_counts": {str(k): exp[k] for k in list(counts) + ["tail"]},
        "chi2": chi2, "dof": kmax,          # kmax bins + tail, minus 1 for the fixed p
        "observed_mean_exit": mean,
        "predeclared_mean_window": [1.2, 2.0],
        "mean_in_predeclared_window": (None if mean is None else bool(1.2 <= mean <= 2.0)),
    }


def _paths(results: str) -> tuple:
    return (os.path.join(results, f"p6i_return_time_ntau{N_TAU}.npz"),
            os.path.join(results, "p6i_return_time.json"))


def run_experiment(results: str = None) -> dict:
    results = results or os.path.join(_ROOT, "results")
    cfg, _, _ = p5_run.config_from_json(CONFIG)
    point = ps.point_of(POINT[0], POINT[1], cfg.beta, N_TAU, cfg.gamma, cfg.D)
    model, _, _ = ps.build_model(point, cfg)
    grid = Grid(point.beta, int(point.n_tau))
    lengths = UniformLength(point.beta, int(point.n_tau))
    beta = float(point.beta)

    init_ff = Configuration.empty(beta).with_spin("up", SpinConfig.occupied(beta)) \
                                       .with_spin("dn", SpinConfig.occupied(beta))
    init_ef = Configuration.empty(beta).with_spin("dn", SpinConfig.occupied(beta))
    for cfg_, name, want in ((init_ff, "arm-E initial = joint-full", "FF"),
                             (init_ef, "arm-E initial = (empty, full)", "EF")):
        sec = sector_series([cfg_.spin("up").k], [cfg_.spin("dn").k],
                            [cfg_.spin("up").total_length], [cfg_.spin("dn").total_length])
        got = str(sec[0])            # np.str_ == tuple is elementwise, so compare plain strings
        assert got == want, f"{name}: initial sector is {got}, expected {want}"
        print(f"  {name}: sector {sec[0]}, log_rho = {model.log_rho(cfg_)[0]:.6f}")

    t_start = time.time()
    print(f"\nPart A: 1 chain x {N_SWEEPS_A} sweeps from joint-full (seed {SEED_A})")
    part_a = run_part_a(model, grid, lengths, cfg, beta)
    print(f"  exit at sweep {part_a['first_exit_sweep']}, "
          f"{part_a['entered_joint_full_total']} sweeps in joint-full, "
          f"{part_a['reentry_events_after_exit']} re-entries, {part_a['wall_seconds']} s")

    print(f"\nPart B: {N_REP} chains x {N_SWEEPS_BC} sweeps from joint-full (exit times)")
    part_b = run_replicated(model, grid, lengths, cfg, beta, init_ff, SEED_B0, "FF",
                            "exit-time distribution from joint-full", mode="exit")
    geo = geometric_test(part_b["first_exit_sweeps"])
    print(f"  exited joint-full: {part_b['n_observed']}/{N_REP}, "
          f"mean exit {part_b['observed_mean']} (Geometric(2/3) mean 1.5), "
          f"re-entered it: {part_b['n_reentered']}/{N_REP}; "
          f"total {part_b['wall_seconds_total']} s")

    print(f"\nPart C: {N_REP} chains x {N_SWEEPS_BC} sweeps from (empty, full) -> (full, full)")
    part_c = run_replicated(model, grid, lengths, cfg, beta, init_ef, SEED_C0, "FF",
                            "re-entry into joint-full from its degenerate partner", mode="hit")
    print(f"  reached joint-full: {part_c['n_observed']}/{N_REP} "
          f"(median first hit {part_c['observed_median']}); total {part_c['wall_seconds_total']} s")

    total_wall = time.time() - t_start
    payload = {
        "experiment": "P6-I", "section": "4 -- targeted return-time experiment",
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "point": [float(POINT[0]), float(POINT[1])], "eps_d": float(point.eps_d),
        "U": float(point.U), "beta": beta, "n_tau": N_TAU, "h": beta / N_TAU,
        "gamma": float(cfg.gamma), "D": float(cfg.D), "n_bath": int(cfg.n_bath),
        "amplitude": float(cfg.amplitude), "p_complement": float(cfg.p_complement),
        "sampler_class": arm.ArmE.__name__, "m1_repeats": int(arm.ArmE.M1_REPEATS),
        "n_therm": 0, "measure_every": 1,
        "design": {
            "part_a": f"1 chain x {N_SWEEPS_A} sweeps, seed {SEED_A}, initial joint-full",
            "part_b": f"{N_REP} chains x {N_SWEEPS_BC} sweeps, seeds {SEED_B0}.."
                      f"{SEED_B0 + N_REP - 1}, initial joint-full",
            "part_c": f"{N_REP} chains x {N_SWEEPS_BC} sweeps, seeds {SEED_C0}.."
                      f"{SEED_C0 + N_REP - 1}, initial (empty, full)",
            "equilibrium_observables_reported": False,
            "note": "chains initialised in a rare sector are not equilibrium samples; only "
                    "sector occupancy and times are analysed",
        },
        "proposal_structure": {
            "M1_insert_remove": "once per spin per sweep (M1_REPEATS = 1); no valid insertion "
                                "exists on a k = 0, fully occupied spin",
            "M2_shift": "once per spin per sweep; no segments to shift on a k = 0 spin",
            "M3_complement": "attempted with probability p_complement = 1.0 per sweep, variant "
                             "drawn uniformly from ('up', 'dn', 'both'), so each variant has "
                             "proposal probability 1/3",
            "M4_split_merge": "once per spin per sweep, appended last",
        },
        "part_a": part_a, "part_b": part_b, "part_c": part_c,
        "part_b_geometric_test": geo,
        "instrument_repair": {
            "what": "run_replicated gained a mode='exit' branch before this experiment was run.",
            "why": "Part B's chains are initialised INSIDE joint-full, so a time-to-first-hit "
                   "statistic is identically 0 and measures nothing.  Exit mode records the "
                   "departure time, which is the quantity section 4.3 pre-declares a distribution "
                   "for.  No threshold, tolerance or decision rule was altered: "
                   "docs/P6_I_revised_criteria.md was frozen before this repair and still fixes "
                   "Geometric(2/3), the mean window [1.2, 2.0] and the 25 %% part-C bar.",
            "data_seen_before_repair": "none -- the repair was made before any section-4 chain "
                                       "was run; the only prior sampling of this sector was the "
                                       "5-sweep-per-chain setup probe reported separately.",
        },
        "total_sampler_wall_seconds": round(total_wall, 3),
        "wall_budget_seconds": WALL_BUDGET_S,
        "within_budget": bool(total_wall <= WALL_BUDGET_S),
    }

    npz, js = _paths(results)
    np.savez_compressed(
        npz,
        a_k_up=np.asarray(part_a["raw"]["k_up"]), a_k_dn=np.asarray(part_a["raw"]["k_dn"]),
        a_l_up=np.asarray(part_a["raw"]["l_up"]), a_l_dn=np.asarray(part_a["raw"]["l_dn"]),
        a_sector=np.asarray(part_a["sector_trajectory_rle"], dtype=object),
        b_first_exit=np.asarray([-1 if v is None else v for v in part_b["first_exit_sweeps"]]),
        b_reentry=np.asarray([-1 if v is None else v for v in part_b["reentry_sweeps"]]),
        c_first_hit=np.asarray([-1 if v is None else v for v in part_c["first_hit_sweeps"]]),
    )
    with open(js, "w", encoding="utf-8") as fh:
        json.dump(e1.plain(payload), fh, indent=2, sort_keys=True)
        fh.flush()
        os.fsync(fh.fileno())
    print(f"\nwrote {e1.rel_to_root(npz)} and {e1.rel_to_root(js)}")
    print(f"total sampler wall {total_wall:.1f} s of {WALL_BUDGET_S:.0f} s budget")
    return payload


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--results", default=os.path.join(_ROOT, "results"))
    ap.add_argument("--run", action="store_true")
    ap.add_argument("--dry-run-from-stored", action="store_true")
    args = ap.parse_args(argv)
    if args.run:
        run_experiment(args.results)
        return 0
    if args.dry_run_from_stored:
        _, js = _paths(args.results)
        with open(js, encoding="utf-8") as fh:
            p = json.load(fh)
        print(f"part A: exit {p['part_a']['first_exit_sweep']}, "
              f"re-entries {p['part_a']['reentry_events_after_exit']}")
        print(f"part B: {p['part_b']['n_observed']}/{p['part_b']['n_rep']}")
        print(f"part C: {p['part_c']['n_observed']}/{p['part_c']['n_rep']}")
        return 0
    ap.print_help()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
