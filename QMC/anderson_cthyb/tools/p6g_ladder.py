"""P6-G, section 3 -- the conditional `h`-ladder, one arm, three lattices.

Only runs if the pre-sampling verification (`tools/p6g_verify.py`) found a genuine `h`-dependence
in the ensemble `M_loc^2` is averaged over.  It did: the estimator is exact on a configuration, but
`UniformLength` draws segment lengths from `{h, 2h, ...}`, so the *measure* is the lattice measure.

This is the whole conditional experiment, and it is deliberately narrow:

* one point, `(x, y) = (1, 6)`, the frozen production configuration;
* one arm per process (`--arm C` or `--arm D`), so that at most two workers run concurrently;
* three lattices, `n_tau in {64, 128, 32}` -- the stored `n_tau` first because it is the anchor and
  is checked bitwise against the accepted artifact, then the two extremes;
* same seeds, same `n_therm`, same `n_meas`, same proposal set.  Nothing about the model moves.

No fit, no verdict, no extrapolation happens here.  The rungs are written out and
`tools/p6g_ladder_analyze.py` applies the criteria that `docs/P6_G_criteria.md` fixed *before* this
file was run.  Keeping the two apart is the point: a tool that both produced and judged the numbers
would make the predeclaration unverifiable.

Two structural decisions, both forced by the 1200 s ceiling in `docs/P6_G_criteria.md` section 6:

1. **Sampling and analysis are separate.**  :func:`analyse` takes chains and returns the record; it
   does not know or care whether they were sampled or replayed.  That is what makes
   ``--dry-run-from-stored`` a real validation rather than a smoke test: the dry run pushes the
   *accepted* arm C and arm D artifacts through the identical analysis path and checks the numbers
   against the values already published in those artifacts.
2. **The sampler's output is saved the moment it exists.**  The npz and a provenance sidecar are
   written immediately after ``capture_arm`` returns, before any analysis runs.  The first attempt
   at this tool crashed *after* sampling finished, in the diagnostics, and discarded 111 s of
   sampler wall time with it -- an avoidable loss against a hard budget.  Now a crash in the
   analysis costs nothing, because ``--reuse`` (the default) replays the saved arrays.

Usage
-----
    python tools/p6g_ladder.py --dry-run-from-stored      # no sampling, validates the path
    python tools/p6g_ladder.py --arm C --wall-budget 520
    python tools/p6g_ladder.py --arm D --wall-budget 520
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

import observables as obs  # noqa: E402
import p6_e1_run as e1  # noqa: E402
import p6_e2_analyze as an  # noqa: E402
import p6_e2_run as e2  # noqa: E402
import phase_scan as ps  # noqa: E402
from p5_run import config_from_json  # noqa: E402

__all__ = ["RUNGS", "analyse", "main"]

SAFE = "x1_y6"
POINT = (1.0, 6.0)

#: The per-chain arrays the sampler writes.  These are the npz keys, and they are **not** the keys
#: of `observables.PER_MEASUREMENT` -- that table holds `n_up`, `k_up`, ... but no `l_up`.  So the
#: raw channels are read by attribute off the chain, never through `e1.series_of`, which would raise
#: `KeyError: 'l_up'`.  Getting this wrong is exactly what killed the first attempt.
RAW_CHANNELS = ("k_up", "k_dn", "l_up", "l_dn", "l_up_dn", "l_single", "sign")

#: The P5 record's estimator names are not the attribute names on `Observables`.  The mapping is
#: written out so that a rename on either side fails loudly here rather than silently estimating a
#: different observable.
ATTR = {"n_up": "n_up", "n_dn": "n_dn", "D_occ": "double_occupancy",
        "M_loc^2": "local_moment_squared", "chi_loc": "chi_loc_segments",
        "order_up": "order_up", "order_dn": "order_dn", "mean_sign": "mean_sign"}

#: Anchor first: if the budget truncates the ladder, the rung that is lost should be an extreme,
#: not the rung the whole comparison is anchored to.  Fixed in `docs/P6_G_criteria.md` section 6.
RUNGS = (64, 128, 32)

#: This process's share of the authorised 20 minutes.  The ceiling is on *total* sampler
#: wall-clock.  The first attempt spent 111 s (arm C 47 s + arm D 64 s, as measured from the launch
#: and crash timestamps) before crashing, so each worker's remaining share is
#: (1200 - 111) / 2 ~ 545 s.  Rounded down to 520 s: the worst case is then 111 + 2*520 = 1151 s,
#: inside the authorised 1200 s.
WALL_BUDGET_SECONDS = 520.0

#: Measured from the crashed attempt (arm C total process time 47.2 s, arm D 63.6 s, both including
#: interpreter start-up and the model build), rounded up generously.  Used only by the guard that
#: refuses to *start* a rung it cannot afford.
PROJECTED_SECONDS = {"64": 90.0, "128": 180.0, "32": 70.0}

#: The tau-continuum oracle for the same four-level bath, from `tools/p6_e2_ed_oracle.py`.
M_LOC_ED = 0.2936310545


class ReplayedChain:
    """A chain rebuilt from saved arrays plus its metadata block.

    Exposes exactly the surface the analysis reads: the seven per-measurement channels by
    attribute, ``acceptance_rates()``, ``order_histogram()`` and ``n_negative_sign``.  Nothing
    downstream can tell this from a sampled chain, which is the point -- the replay carries the
    *numbers* forward, and the numbers are the sampler's own, saved bit-identically.

    The metadata block is the same shape in both places it is read from: the accepted E2-F arm
    payload (``payload["per_chain"]["chain0"]``) and this tool's own provenance sidecar.
    """

    def __init__(self, beta: float, arrays: dict, meta: dict):
        self.beta = float(beta)
        for name in RAW_CHANNELS:
            setattr(self, name, np.asarray(arrays[name]))
        self.n_negative_sign = int(meta.get("n_negative_sign", 0))
        # `SamplerChain.acceptance_rates` keys on the *(move, spin) tuple*, but a tuple key cannot
        # survive JSON, so `e1.plain` flattens it to "move/spin" on the way out.  A replay must undo
        # that: leave the keys as strings and `analyse`'s tuple unpack raises, and -- worse -- a
        # replayed rung would carry a different record shape from a sampled one.
        self._acceptance = {}
        for k, v in (meta.get("acceptance") or {}).items():
            key = tuple(k.split("/", 1)) if isinstance(k, str) else tuple(k)
            self._acceptance[key] = dict(v)
        self._hist = {s: np.asarray(v) for s, v in (meta.get("order_histogram") or {}).items()}

    def acceptance_rates(self) -> dict:
        return self._acceptance

    def order_histogram(self, spin: str) -> np.ndarray:
        return self._hist[spin]


def chains_from_arrays(beta: float, arrays: dict, per_chain: dict) -> list:
    """Wrap ``ch{i}_{channel}`` arrays plus a ``chain{i}`` metadata dict into replayable chains."""
    return [ReplayedChain(beta, {n: arrays[f"ch{i}_{n}"] for n in RAW_CHANNELS},
                          per_chain[f"chain{i}"])
            for i in range(len(per_chain))]


# ---------------------------------------------------------------------------- analysis


def _sector_mixture(raw: dict, beta: float) -> dict:
    """The `k_sigma = 0` sector split per spin, plus how often and how long it is held.

    ``full`` is ``k = 0`` with ``l = beta`` and ``empty`` is ``k = 0`` with ``l = 0``;
    ``SpinConfig.total_length`` returns exactly those values, never anything between, so the
    identification needs no tolerance.  The convention is `tools/p6_e2f_compare.py`'s
    (``full = (k == 0) & (l > 0.0)``) so that the fractions here are directly comparable with the
    ones already published in `docs/P6_E2F_transition_analysis.md`.

    The `full` sector is the quantity E2-F found arm A over-samples and arm C under-samples; the
    ladder reports it because the C-D difference in `M_loc^2` is carried by it, so an `h`-ladder on
    `M_loc^2` that did not also report the mixture could not say *why* the observable moved.

    ``leave``/``enter`` are counts of a rare event, so their errors would be Poisson, not
    `tau_int`-based; none is quoted here.
    """
    out = {}
    for spin in ("up", "dn"):
        k = np.asarray(raw[f"k_{spin}"], dtype=np.int64)
        l = np.asarray(raw[f"l_{spin}"], dtype=float)
        is_zero = (k == 0)
        full = is_zero & (l > 0.0)
        empty = is_zero & (l <= 0.0)
        ends = np.flatnonzero(np.diff(full.astype(np.int8)) != 0) + 1
        starts = np.concatenate([[0], ends])
        stops = np.concatenate([ends, [k.size]])
        runs = [int(b - a) for a, b in zip(starts, stops) if full[a]]
        out[spin] = {
            "P_zero_order": float(is_zero.mean()),
            "P_full": float(full.mean()),
            "P_empty": float(empty.mean()),
            "leave_full": int(np.count_nonzero(full[:-1] & ~full[1:])),
            "enter_full": int(np.count_nonzero(~full[:-1] & full[1:])),
            "n_runs_full": len(runs),
            "mean_residence_full": float(np.mean(runs)) if runs else None,
            "max_residence_full": int(max(runs)) if runs else None,
            "order_transitions": int(np.count_nonzero(np.diff(is_zero.astype(np.int8)) != 0)),
            "max_order": int(k.max()),
            "mean_order": float(k.mean()),
            "full_occupancy_conservation": float(empty.mean() + full.mean()),
        }
    return out


def analyse(arm: str, n_tau: int, beta: float, chains: list) -> dict:
    """Everything the rung reports, from chains whose origin this function does not know."""
    o = obs.observables_from_chains(chains)
    sign = np.concatenate([np.asarray(ch.sign, dtype=float) for ch in chains])
    series = {name: np.concatenate([e1.series_of(ch, name) for ch in chains])
              for name in e1.ESTIMATED}
    raw = {n: np.concatenate([np.asarray(getattr(ch, n), dtype=float) for ch in chains])
           for n in ("k_up", "k_dn", "l_up", "l_dn")}

    estimates = {name: e1.full_estimate(getattr(o, ATTR[name]), series[name])
                 for name in e1.ESTIMATED}

    # The identity, carried with its covariance rather than assumed independent.  `M_loc^2` is
    # measured directly, so the reconstruction is a cross-check on the *error*, not the value.
    direct = e1.bin_jackknife([series["M_loc^2"]], sign, lambda v: v[0])
    recon = e1.bin_jackknife([series["n_up"], series["n_dn"], series["D_occ"]], sign,
                             lambda v: v[0] + v[1] - 2.0 * v[2])
    indep = float(np.sqrt(estimates["n_up"]["error"] ** 2 + estimates["n_dn"]["error"] ** 2
                          + (2.0 * estimates["D_occ"]["error"]) ** 2))

    # Spin symmetry: the trap's fingerprint in arm A was |n_up - n_dn| large and resolved.
    asym, asym_err = e1.bin_jackknife([series["n_up"], series["n_dn"]], sign,
                                      lambda v: v[0] - v[1])

    return {
        "arm": arm, "n_tau": int(n_tau), "h": beta / int(n_tau), "point": [POINT[0], POINT[1]],
        "n_chains": len(chains),
        "estimates": estimates,
        "M_loc^2_reconstruction": {
            "direct": [float(direct[0]), float(direct[1])],
            "propagated_with_covariance": [float(recon[0]), float(recon[1])],
            "value_difference": float(direct[0] - recon[0]),
            "error_if_independent_hypot": indep,
            "covariance_effect_on_error": float(recon[1] / indep - 1.0) if indep else None,
        },
        "spin_asymmetry_n_up_minus_n_dn": [float(asym), float(asym_err)],
        "sectors": _sector_mixture(raw, beta),
        "order_histogram": {spin: [int(v) for v in chains[0].order_histogram(spin)]
                            for spin in ("up", "dn")},
        "acceptance": {f"{m}/{s}": {k: (int(v) if isinstance(v, (int, np.integer)) else float(v))
                                    for k, v in d.items()}
                       for (m, s), d in o.acceptance.items()},
        "chi2_over_chains": {n: {"ratio": float(d["ratio"]), "p": float(d["p"]),
                                 "dof": int(d["dof"])} for n, d in o.chi2_over_chains.items()},
        "n_negative_sign": int(sum(ch.n_negative_sign for ch in chains)),
        "M_loc^2_ED_continuum": M_LOC_ED,
        "delta_vs_ED": float(estimates["M_loc^2"]["value"] - M_LOC_ED),
    }


# ---------------------------------------------------------------------------- acquisition


def _paths(arm: str, n_tau: int, results: str) -> tuple:
    base = f"p6g_ladder_arm{arm}_ntau{int(n_tau)}"
    return (os.path.join(results, base + ".npz"),
            os.path.join(results, base + ".provenance.json"))


def one_rung(arm: str, n_tau: int, config, results: str, reuse: bool = True) -> dict:
    """Acquire one (arm, lattice) cell -- from the cache if it is there, else by sampling -- then
    analyse it.  The sampler's arrays and metadata are written before the analysis starts."""
    npz_path, side_path = _paths(arm, n_tau, results)
    beta = float(config.beta)

    if reuse and os.path.exists(npz_path) and os.path.exists(side_path):
        with open(side_path, encoding="utf-8") as fh:
            prov = json.load(fh)
        with np.load(npz_path) as npz:
            arrays = {k: npz[k] for k in npz.files}
        chains = chains_from_arrays(beta, arrays, prov["per_chain"])
        record = analyse(arm, n_tau, beta, chains)
        record["acquisition"] = dict(prov, replayed_from_cache=True)
        record["npz"] = e1.rel_to_root(npz_path)
        record["npz_sha256"] = e1.sha256_file(npz_path)
        return record

    point = ps.point_of(POINT[0], POINT[1], config.beta, n_tau, config.gamma, config.D)
    chains, wall, cpu, cls = e2.capture_arm(arm, point, config)

    # Save before analysing.  This ordering is the whole reason a diagnostics crash is cheap now.
    arrays = {f"ch{i}_{n}": np.asarray(getattr(ch, n))
              for i, ch in enumerate(chains) for n in RAW_CHANNELS}
    np.savez(npz_path, **arrays)
    prov = {
        "arm": arm, "n_tau": int(n_tau), "h": beta / int(n_tau), "beta": beta,
        "point": [POINT[0], POINT[1]], "sampler_class": cls,
        "wall_seconds": round(wall, 2), "cpu_seconds": round(cpu, 2),
        "n_chains": len(chains), "n_therm": int(config.n_therm),
        "n_meas_per_chain": int(config.n_meas), "measure_every": int(config.measure_every),
        "seeds": [int(s) for s in config.seeds], "n_bath": int(config.n_bath),
        "gamma": float(config.gamma), "D": float(config.D),
        "per_chain": {f"chain{i}": {
            "seed": int(config.seeds[i]),
            "acceptance": {f"{m}/{s}": {k: (int(v) if isinstance(v, (int, np.integer))
                                            else float(v)) for k, v in d.items()}
                           for (m, s), d in ch.acceptance_rates().items()},
            "n_negative_sign": int(ch.n_negative_sign),
            "order_histogram": {s: [int(v) for v in ch.order_histogram(s)] for s in ("up", "dn")},
        } for i, ch in enumerate(chains)},
    }
    with open(side_path, "w", encoding="utf-8") as fh:
        json.dump(e1.plain(prov), fh, indent=2, sort_keys=True)
        fh.flush()
        os.fsync(fh.fileno())

    record = analyse(arm, n_tau, beta, chains)
    record["acquisition"] = dict(prov, replayed_from_cache=False)
    record["npz"] = e1.rel_to_root(npz_path)
    record["npz_sha256"] = e1.sha256_file(npz_path)
    return record


def bitwise_against_stored(arm: str, n_tau: int, results: str, fresh: dict) -> dict:
    """Precondition: the fresh `n_tau = 64` rung must equal the accepted artifact bitwise."""
    if n_tau != 64:
        return {"applicable": False}
    loaded = an.load_arm(arm, SAFE, results)
    stored = loaded["arrays"]
    with np.load(os.path.join(_ROOT, fresh["npz"])) as npz:
        got = {k: npz[k] for k in npz.files}
    channels, all_same = {}, True
    for i in range(len(loaded["payload"]["per_chain"])):
        for name in RAW_CHANNELS:
            key = f"ch{i}_{name}"
            same = bool(key in stored and key in got and got[key].shape == stored[key].shape
                        and np.array_equal(got[key], stored[key]))
            channels[key] = same
            all_same &= same
    return {"applicable": True, "stored_npz": loaded["npz"],
            "stored_npz_sha256": loaded["npz_sha256"], "channels": channels,
            "n_compared": len(channels), "all_bitwise": bool(all_same)}


# ---------------------------------------------------------------------------- dry run


def dry_run_from_stored(results: str) -> int:
    """Push the *accepted* arm C and arm D artifacts through :func:`analyse` and check the result
    against the values those artifacts already publish.  No sampling, nothing written.

    This is the validation that the first attempt at this tool never had.  Every number `analyse`
    produces for `n_tau = 64` must equal the number in `results/p6_e2_arm{C,D}_x1_y6.json`, because
    the arrays are the same arrays and the estimator is the same estimator.  A disagreement is a
    defect in this tool, not a finding.
    """
    print("P6-G dry run -- replaying the accepted arm artifacts through analyse()\n")
    from p6_e2f_arm_d import register_arm_d  # arm D lives in the E2-F registry, not E2's
    register_arm_d()
    bad = 0
    for arm in ("C", "D"):
        L = an.load_arm(arm, SAFE, results)
        payload, arrays = L["payload"], L["arrays"]
        beta = float(payload["config"]["beta"])
        chains = chains_from_arrays(beta, arrays, payload["per_chain"])
        rec = analyse(arm, 64, beta, chains)
        print(f"arm {arm}  ({L['json']}, sha256 {L['json_sha256'][:16]}...)")
        for name in e1.ESTIMATED:
            want = payload["estimates"][name]
            got = rec["estimates"][name]
            dv = abs(float(got["value"]) - float(want["value"]))
            de = abs(float(got["error"]) - float(want["error"]))
            flag = "" if (dv == 0.0 and de == 0.0) else "   <-- MISMATCH"
            bad += 1 if flag else 0
            print(f"    {name:<10} value {got['value']:.12f} (stored {want['value']:.12f}, d={dv:.1e})"
                  f"  error {got['error']:.12f} (d={de:.1e}){flag}")
        d = rec["M_loc^2_reconstruction"]
        print(f"    identity: direct {d['direct'][0]:.12f} vs propagated "
              f"{d['propagated_with_covariance'][0]:.12f}  (d={d['value_difference']:.2e});"
              f" covariance shrinks the error by {d['covariance_effect_on_error']:+.1%} vs hypot")
        for spin in ("up", "dn"):
            s = rec["sectors"][spin]
            print(f"    sector {spin}: P(full)={s['P_full']:.5f} P(empty)={s['P_empty']:.5f} "
                  f"leave={s['leave_full']} enter={s['enter_full']} "
                  f"mean_residence={s['mean_residence_full']}")
        a = rec["acceptance"]
        print(f"    acceptance entries: {len(a)}  first {sorted(a)[0]} -> {a[sorted(a)[0]]}")
        print(f"    chi2/dof: " + "  ".join(f"{n}={v['ratio']:.2f}"
                                            for n, v in rec["chi2_over_chains"].items()))
        print()
    verdict = ("PASS -- every estimate reproduces the stored artifact" if not bad
               else f"FAIL -- {bad} mismatches")
    print(f"dry run: {verdict}")
    return 0 if not bad else 1


# ---------------------------------------------------------------------------- driver


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--arm", choices=("C", "D"))
    ap.add_argument("--results", default=os.path.join(_ROOT, "results"))
    ap.add_argument("--wall-budget", type=float, default=WALL_BUDGET_SECONDS)
    ap.add_argument("--dry-run-from-stored", action="store_true")
    ap.add_argument("--reuse", action="store_true", default=True,
                    help="replay a rung whose npz and provenance already exist (default)")
    ap.add_argument("--no-reuse", dest="reuse", action="store_false")
    args = ap.parse_args(argv)

    if args.dry_run_from_stored:
        return dry_run_from_stored(args.results)
    if not args.arm:
        ap.error("--arm is required unless --dry-run-from-stored is given")

    if args.arm == "D":
        from p6_e2f_arm_d import register_arm_d
        register_arm_d()

    cfg, _, _ = config_from_json(os.path.join(_ROOT, "config", "p5_coarse.json"))
    print(f"P6-G section 3 -- h-ladder, arm {args.arm}, point {POINT}, beta={cfg.beta} "
          f"n_bath={cfg.n_bath}")
    print(f"  sampler wall budget for this worker: {args.wall_budget:.0f} s "
          f"(criteria: 1200 s total across <=2 workers)")

    record = {"experiment": "P6-G", "task": "section 3 (conditional h-ladder)", "arm": args.arm,
              "point": {"x": POINT[0], "y": POINT[1], "beta": float(cfg.beta),
                        "gamma": float(cfg.gamma), "D": float(cfg.D), "n_bath": int(cfg.n_bath)},
              "criteria": "docs/P6_G_criteria.md (written before this run)",
              "created_utc": datetime.now(timezone.utc).isoformat(),
              "rungs_planned": list(RUNGS), "rungs": []}

    spent, truncated = 0.0, False
    for n_tau in RUNGS:
        npz_path, side_path = _paths(args.arm, n_tau, args.results)
        cached = args.reuse and os.path.exists(npz_path) and os.path.exists(side_path)
        if not cached:
            projected = spent + PROJECTED_SECONDS[str(n_tau)]
            if projected > args.wall_budget:
                print(f"\n  SKIP n_tau={n_tau}: projected cumulative {projected:.0f} s would exceed "
                      f"this worker's {args.wall_budget:.0f} s")
                truncated = True
                continue
            print(f"\n[{n_tau}] sampling (h = {cfg.beta / n_tau:.5f}) ... ", end="", flush=True)
        else:
            print(f"\n[{n_tau}] replaying from cache ... ", end="", flush=True)

        t0 = time.time()
        rung = one_rung(args.arm, n_tau, cfg, args.results, reuse=args.reuse)
        spent += rung["acquisition"]["wall_seconds"]
        rung["cumulative_wall_seconds"] = round(spent, 2)
        rung["criterion_sha256"] = e1.sha256_file(os.path.join(_ROOT, "docs", "P6_G_criteria.md"))
        chk = bitwise_against_stored(args.arm, n_tau, args.results, rung)
        rung["bitwise_vs_stored_artifact"] = chk
        record["rungs"].append(rung)
        print(f"done in {time.time() - t0:.1f} s "
              f"(sampler {rung['acquisition']['wall_seconds']:.1f} s, cumulative {spent:.1f} s)"
              f"{' [replayed]' if rung['acquisition']['replayed_from_cache'] else ''}")
        print(f"    M_loc^2 = {rung['estimates']['M_loc^2']['value']:.6f} "
              f"+- {rung['estimates']['M_loc^2']['error']:.6f}   "
              f"delta vs ED = {rung['delta_vs_ED']:+.6f}")
        print(f"    P(full) up {rung['sectors']['up']['P_full']:.5f} "
              f"dn {rung['sectors']['dn']['P_full']:.5f}   "
              f"n_up-n_dn = {rung['spin_asymmetry_n_up_minus_n_dn'][0]:+.5f}")
        if chk["applicable"]:
            print(f"    bitwise vs stored artifact: {chk['all_bitwise']} "
                  f"({chk['n_compared']} channel comparisons)")
            if not chk["all_bitwise"]:
                print("\nSTOP: the fresh n_tau=64 rung does not reproduce the accepted artifact. "
                      "Per docs/P6_G_criteria.md section 2 the ladder is FAIL and no h-dependence "
                      "may be reported from it.")
                record["status"] = "FAILED_ANCHOR_PRECONDITION"
                record["wall_seconds"] = round(spent, 2)
                with open(os.path.join(args.results, f"p6g_ladder_arm{args.arm}.json"), "w",
                          encoding="utf-8") as fh:
                    json.dump(e1.plain(record), fh, indent=2, sort_keys=True)
                return 1

    record["wall_seconds"] = round(spent, 2)
    record["truncated_by_budget"] = truncated
    record["rungs_completed"] = [r["n_tau"] for r in record["rungs"]]
    record["status"] = "TRUNCATED" if truncated else "complete"
    out = os.path.join(args.results, f"p6g_ladder_arm{args.arm}.json")
    with open(out, "w", encoding="utf-8") as fh:
        json.dump(e1.plain(record), fh, indent=2, sort_keys=True)
        fh.flush()
        os.fsync(fh.fileno())
    print(f"\narm {args.arm}: {spent:.1f} s of sampler wall, rungs {record['rungs_completed']}, "
          f"status {record['status']}")
    print(f"wrote {e1.rel_to_root(out)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
