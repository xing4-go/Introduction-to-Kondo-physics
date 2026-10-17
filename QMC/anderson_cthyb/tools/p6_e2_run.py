"""P6-C / E2 -- the two new arms at ``(x, y) = (1, 6)``.

Arm A is E1's data and is not produced here.  This tool runs:

* **arm B** -- production, verbatim, but ``n_meas`` doubled (16000 -> 32000 per chain).  Same seeds,
  same ``n_therm``, same proposal, same measurement definitions.
* **arm C** -- production, verbatim, but the sweep attempts ``insert_remove`` (M1) **three times per
  spin** instead of once.  Everything else -- ``n_meas``, seeds, ``n_therm``, ``measure_every``,
  ``p_complement``, the shift amplitude, the length proposal, the Hamiltonian -- is unchanged.

The arm-C modification is a **subclass in this file**.  ``src/`` is not modified: ``sweep`` is
overridden and duplicated rather than edited, so the frozen source stays byte-identical and the
entire behavioural delta is the loop bound on M1.  The predeclared design and the verification
criteria (V1-V5) are in ``docs/P6_E2_criteria.md``, written before this ran.

Why repeating M1 is legitimate rather than a reweighting
-------------------------------------------------------
``Sampler``'s own docstring (``src/sampler.py:3-9``) states the sweep is *only a bookkeeping unit*:
each move individually satisfies detailed balance with respect to the same target ``pi(C) ∝ w(C)``,
so any composition of them does too.  Repeating a ``pi``-invariant kernel three times leaves ``pi``
stationary (``pi P1^3 = pi``), and ``InsertRemoveMove`` chooses its insert/remove branch *inside* the
move at ``BRANCH = 0.5`` with ``log_branch`` in both ``log_q_forward`` and ``log_q_reverse``
(``src/updates.py``), so the branch probability cancels in the acceptance ratio and none of it
depends on how often the move is attempted.  No estimator reweighting is needed because the sampler
does not importance-sample over move types.

RNG streams are untouched: arm C draws *more* values from ``m1_up``/``m1_dn`` and exactly the same
from every other substream, so no other move's stream shifts and the two chains still differ only in
their seed.

Series layout
-------------
The ``.npz`` uses exactly E1's array names (``ch{i}_{channel}``, ``pooled_{name}``, ``rho_*``,
``binning_*``, ``therm_*``) and the ``.json`` the same key structure, so the analyzer reads arm A
(``results/p6_e1_x1_y6.json``) and arms B/C through one code path.  Per-chain estimates are computed
with ``observables._weighted`` -- the estimator production used -- not with a second implementation.

Verification performed elsewhere
--------------------------------
* V1 (exact lattice stationarity of ``P_M2 P_M1`` vs ``P_M2 P_M1^3``): ``tools/p6_e2_verify_kernel.py``.
* V5 (arm B's first 16000 measurements are bitwise arm A's): ``tools/p6_e2_analyze.py``.

Usage
-----
    python tools/p6_e2_run.py --arm B --config config/p5_coarse.json --out results
    python tools/p6_e2_run.py --arm C --config config/p5_coarse.json --out results
"""

from __future__ import annotations

import argparse
import json
import os
import platform
import sys
import time
from datetime import datetime, timezone

import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))
_ROOT = os.path.dirname(_HERE)
sys.path.insert(0, os.path.join(_ROOT, "src"))
sys.path.insert(0, _HERE)

import p6_e1_run as e1  # noqa: E402  - reuse the accepted E1 capture helpers verbatim
import phase_scan as ps  # noqa: E402
from observables import _weighted, observables_from_chains  # noqa: E402
from p5_run import config_from_json  # noqa: E402
from sampler import M3_CHOICES, Sampler  # noqa: E402
from segments import SPINS  # noqa: E402
from statistics import autocorrelation, binning_curve  # noqa: E402
from updates import Grid, UniformLength  # noqa: E402

__all__ = ["ArmC", "ARMS", "E2_POINT", "capture_arm", "main"]

#: The one authorized point: the worst case identified by P6-B and measured by E1.
E2_POINT = (1.0, 6.0, "worst case: tau_int(order_dn)=1664, N_eff~10, insert_remove rate 0.003, "
                     "largest measured chain gap (+1.29, +3.8 sigma)")


class ArmC(Sampler):
    """``Sampler`` with M1 attempted ``M1_REPEATS`` times per spin per sweep; nothing else differs.

    ``sweep`` is a copy of ``Sampler.sweep`` with one loop added, rather than a call to
    ``super().sweep()``, because the extra attempts have to be *interleaved* with the existing
    order (three M1, then M2, then M3) rather than appended as a second sweep -- appending would
    change the M1:M2:M3 ratio differently and would no longer be "insert_remove x3".
    """

    #: Insert/remove attempts per spin per sweep.  Production is 1; the authorization specifies a
    #: factor of three.
    M1_REPEATS = 3

    def sweep(self) -> None:
        for spin in SPINS:
            for _ in range(self.M1_REPEATS):
                self._do(self.m1, spin, self._rng[f"m1_{spin}"])
        for spin in SPINS:
            self._do(self.m2, spin, self._rng[f"m2_{spin}"])
        if self.p_complement > 0.0 and float(self._rng["sweep"].random()) < self.p_complement:
            which = M3_CHOICES[int(self._rng["sweep"].integers(len(M3_CHOICES)))]
            if which == "both":
                self._do(self.m3_pair, "both", self._rng["sweep"])
            else:
                self._do(self.m3, which, self._rng["sweep"])
        self.sweeps += 1


#: arm -> (sampler class, n_meas multiplier, what changed, one-line rationale).
ARMS = {
    "B": (Sampler, 2, {"n_meas": "x2 (16000 -> 32000 per chain)"},
          "is the sample too short?  buys precision linearly in time"),
    "C": (ArmC, 1, {"insert_remove_attempts_per_spin_per_sweep": 3,
                    "other_moves": "unchanged",
                    "n_meas": "unchanged (16000 per chain)"},
          "is the move set the limiter?  aims at tau_int, not at N"),
}


def capture_arm(arm: str, point: ps.Point, config: ps.ScanConfig):
    """Run one arm at one point; return ``(chains, wall_seconds, cpu_seconds, class_name)``.

    The construction is ``p6_e1_run.capture``'s, with two deliberate differences: the sampler class
    comes from :data:`ARMS`, and ``n_meas`` is scaled by the arm's multiplier.  Nothing else about
    the model, grid, length proposal, seeds, thermalisation or measurement cadence differs from the
    accepted production path.

    Both a wall time and a ``time.process_time`` (CPU time, summed over threads) are returned.
    ``eta = N_eff / t`` is defined on wall time because that is what a future scan costs, but numpy
    here is MKL-backed and may use several threads, so CPU time is recorded as a
    threading-independent cross-check on any wall-time-based efficiency claim.
    """
    cls, mult, _, _ = ARMS[arm]
    model, _, _ = ps.build_model(point, config)
    grid = Grid(point.beta, int(point.n_tau))
    lengths = UniformLength(point.beta, int(point.n_tau))
    t0, p0 = time.time(), time.process_time()
    chains = []
    for seed in config.seeds:
        chains.append(
            cls(model, grid, lengths, config.amplitude,
                seed=int(seed), p_complement=config.p_complement)
            .run(n_therm=config.n_therm, n_meas=int(config.n_meas) * mult,
                 measure_every=config.measure_every)
        )
    return chains, time.time() - t0, time.process_time() - p0, cls.__name__


def _derived(obs, pooled: dict, sign: np.ndarray, beta: float) -> dict:
    """The covariance-carrying derived quantities, by E1's exact route (``p6_e1_run`` §derived).

    Repeated here rather than imported because E1's version is inline inside ``one_point``; the
    arithmetic is identical, including the single-channel control that must reproduce the stored
    ``chi_loc`` error or the jackknife is a different estimator.
    """
    n_d_value, n_d_error = e1.bin_jackknife(
        [pooled["n_up"], pooled["n_dn"]], sign, lambda v: v[0] + v[1])
    c_eff_value, c_eff_error = e1.bin_jackknife(
        [pooled["chi_loc"]], sign, lambda v: 4.0 * v[0] / beta)
    chi_check_value, chi_check_error = e1.bin_jackknife(
        [pooled["chi_loc"]], sign, lambda v: v[0])
    cov = float(np.cov(pooled["n_up"], pooled["n_dn"], ddof=1)[0, 1])
    return {
        "n_d": {"value": n_d_value, "error_bin_jackknife": n_d_error,
                "value_stored_route": float(obs.n_d),
                "error_stored_route_hypot": float(np.hypot(obs.n_up.error, obs.n_dn.error)),
                "cov_n_up_n_dn": cov, "corr_n_up_n_dn": e1.safe_corr(pooled["n_up"],
                                                                     pooled["n_dn"]),
                "covariance_term_2cov": 2.0 * cov},
        "C_eff": {"value": c_eff_value, "error_bin_jackknife": c_eff_error,
                  "value_stored_route": float(obs.c_eff)},
        "chi_loc_jackknife_control": {"value": chi_check_value, "error": chi_check_error},
    }


def one_arm(arm: str, point: ps.Point, config: ps.ScanConfig, out_dir: str) -> dict:
    """Run one arm, write its series/provenance, and return the manifest entry."""
    npz_path = os.path.join(out_dir, f"p6_e2_arm{arm}_{e1.safe_key(point)}.npz")
    json_path = os.path.join(out_dir, f"p6_e2_arm{arm}_{e1.safe_key(point)}.json")
    digest, per_file = e1.source_digest()
    started = datetime.now(timezone.utc).isoformat()

    chains, wall, cpu, cls_name = capture_arm(arm, point, config)
    record = e1.reproduce_record(point, config, chains, wall)
    obs = observables_from_chains(chains)

    sign = np.concatenate([np.asarray(ch.sign, dtype=float) for ch in chains])
    pooled = {name: np.concatenate([e1.series_of(ch, name) for ch in chains])
              for name in e1.ESTIMATED}

    # ---------------------------------------------------------------- raw series (npz)
    arrays = {}
    for i, ch in enumerate(chains):
        for name in e1.CHANNELS:
            arrays[f"ch{i}_{name}"] = np.asarray(getattr(ch, name))
        arrays[f"ch{i}_occupation_up_zero"] = np.asarray(ch.occupation_up_zero)
        arrays[f"ch{i}_occupation_dn_zero"] = np.asarray(ch.occupation_dn_zero)
        arrays[f"ch{i}_order_histogram_up"] = np.asarray(ch.order_histogram("up"), dtype=np.int64)
        arrays[f"ch{i}_order_histogram_dn"] = np.asarray(ch.order_histogram("dn"), dtype=np.int64)
    for name in e1.ESTIMATED:
        arrays[f"pooled_{name}"] = pooled[name]
    rho_lags = min(e1.RHO_LAGS, sign.size - 1)
    arrays["rho_lags"] = np.arange(rho_lags + 1)
    for name in ("n_up", "n_dn", "D_occ", "M_loc^2", "chi_loc", "order_up", "order_dn"):
        arrays[f"rho_{name}"] = autocorrelation(pooled[name])[: rho_lags + 1]
    for i, ch in enumerate(chains):
        for name in ("order_up", "order_dn"):
            arrays[f"rho_ch{i}_{name}"] = autocorrelation(e1.series_of(ch, name))[: rho_lags + 1]
    for name in ("n_up", "n_dn", "D_occ", "M_loc^2", "chi_loc", "order_up", "order_dn"):
        curve = binning_curve(pooled[name], blocks=e1.BIN_BLOCKS)
        arrays[f"binning_blocks_{name}"] = np.array([b for b, _ in curve], dtype=np.int64)
        arrays[f"binning_var_{name}"] = np.array([v for _, v in curve], dtype=float)
    for i, ch in enumerate(chains):
        for name in ("order_up", "order_dn", "n_up", "n_dn"):
            arrays[f"therm_ch{i}_{name}"] = np.array(e1.block_means(e1.series_of(ch, name)))
    np.savez_compressed(npz_path, **arrays)

    # ---------------------------------------------------------------- estimates (json)
    per_chain = {
        f"chain{i}": {
            "seed": int(ch.seed),
            "n_therm": int(ch.n_therm), "n_meas": int(ch.n_meas),
            "measure_every": int(ch.measure_every),
            "mean_sign": float(ch.mean_sign),
            "n_negative_sign": int(ch.n_negative_sign),
            "order_histogram": {spin: [int(v) for v in ch.order_histogram(spin)]
                                for spin in ("up", "dn")},
            "acceptance": ps._acceptance_dict(ch.acceptance_rates()),
            # e1.series_of + observables._weighted is E1's own per-chain route: the estimator
            # production stored, not a second implementation that happens to be similar.
            "estimates": {
                name: e1.full_estimate(
                    _weighted(np.asarray(ch.sign, dtype=float), e1.series_of(ch, name)),
                    e1.series_of(ch, name))
                for name in e1.ESTIMATED
            },
        }
        for i, ch in enumerate(chains)
    }
    estimates = {name: e1.full_estimate(_weighted(sign, pooled[name]), pooled[name])
                 for name in e1.ESTIMATED}

    payload = e1.plain({
        "experiment": "P6-C/E2",
        "arm": arm,
        "arm_description": ARMS[arm][3],
        "proposal_modification": ARMS[arm][2],
        "sampler_class": cls_name,
        "key": point.key,
        "safe_key": e1.safe_key(point),
        "params": point.as_dict(),
        "config": config.as_dict(),
        "n_meas_per_chain": int(chains[0].n_meas),
        "reproduced_record": record,
        "estimates": estimates,
        "per_chain": per_chain,
        "derived": _derived(obs, pooled, sign, float(point.beta)),
        "provenance": {
            "source_digest": digest,
            "source_files": per_file,
            "started_utc": started,
            "finished_utc": datetime.now(timezone.utc).isoformat(),
            "wall_seconds": round(wall, 2),
            "sampler_wall_seconds": round(wall, 2),
            "cpu_seconds": round(cpu, 2),
            "cpu_over_wall": round(cpu / wall, 3) if wall > 0 else None,
            "python": sys.version.split()[0],
            "numpy": np.__version__,
            "platform": platform.platform(),
            "criteria": "docs/P6_E2_criteria.md (written before this run)",
            "note": "arm A is results/p6_e1_x1_y6.{npz,json}; nothing in src/ was modified",
        },
    })
    with open(json_path, "w", encoding="utf-8") as fh:
        json.dump(payload, fh, indent=2, sort_keys=True)
        fh.flush()
        os.fsync(fh.fileno())

    return {
        "arm": arm,
        "safe_key": e1.safe_key(point),
        "key": point.key,
        "n_meas_per_chain": int(chains[0].n_meas),
        "wall_seconds": round(wall, 2),
        "cpu_seconds": round(cpu, 2),
        "npz": e1.rel_to_root(npz_path),
        "json": e1.rel_to_root(json_path),
        "npz_sha256": e1.sha256_file(npz_path),
        "json_sha256": e1.sha256_file(json_path),
        "source_digest": digest,
        "proposal_modification": ARMS[arm][2],
        "sampler_class": cls_name,
        "order_up_pooled": estimates["order_up"]["value"],
        "order_dn_pooled": estimates["order_dn"]["value"],
        "mean_sign": estimates["mean_sign"]["value"],
    }


def arm_a_entry(point: ps.Point, out_dir: str) -> dict:
    """Arm A's manifest entry, read from E1's artifacts (no simulation is run for arm A).

    Hash-only: the file is not copied, so E1's data cannot be modified by an E2 run.  A missing or
    unreadable arm A is an error rather than a silent skip, because every E2 comparison is against
    it.
    """
    npz_path = os.path.join(out_dir, f"p6_e1_{e1.safe_key(point)}.npz")
    json_path = os.path.join(out_dir, f"p6_e1_{e1.safe_key(point)}.json")
    for path in (npz_path, json_path):
        if not os.path.exists(path):
            raise FileNotFoundError(
                f"arm A (E1) artifact missing: {path}; E2 cannot form a ratio without it")
    with open(json_path, "r", encoding="utf-8") as fh:
        payload = json.load(fh)
    return {
        "arm": "A",
        "safe_key": e1.safe_key(point),
        "key": point.key,
        "n_meas_per_chain": int(payload["per_chain"]["chain0"]["n_meas"]),
        "wall_seconds": float(payload["provenance"]["wall_seconds"]),
        "npz": e1.rel_to_root(npz_path),
        "json": e1.rel_to_root(json_path),
        "npz_sha256": e1.sha256_file(npz_path),
        "json_sha256": e1.sha256_file(json_path),
        "source_digest": payload["provenance"]["source_digest"],
        "proposal_modification": {"note": "production Sampler.sweep, unmodified"},
        "sampler_class": "Sampler",
        "origin": "reused from P6-C/E1; not re-run, not copied, not modified",
    }


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--arm", required=True, choices=sorted(ARMS))
    ap.add_argument("--config", default=os.path.join(_ROOT, "config", "p5_coarse.json"))
    ap.add_argument("--out", default=os.path.join(_ROOT, "results"))
    args = ap.parse_args(argv)

    config, _, _ = config_from_json(args.config)
    x, y, why = E2_POINT
    point = ps.point_of(x, y, config.beta, config.n_tau, config.gamma, config.D)
    print(f"E2 arm {args.arm}: {point.key}  ({why})")
    print(f"  config           : {args.config}")
    print(f"  modification     : {ARMS[args.arm][2]}")
    print(f"  n_meas per chain : {int(config.n_meas) * ARMS[args.arm][1]}")
    print(f"  seeds            : {list(config.seeds)}")
    sys.stdout.flush()

    os.makedirs(args.out, exist_ok=True)
    entry = one_arm(args.arm, point, config, args.out)
    print(f"  wall             : {entry['wall_seconds']:.2f} s")
    print(f"  <k_up>={entry['order_up_pooled']:.4f} <k_dn>={entry['order_dn_pooled']:.4f} "
          f"<sign>={entry['mean_sign']:.12f}")
    print(f"  npz              : {entry['npz']}  sha256 {entry['npz_sha256'][:16]}")
    print(f"  json             : {entry['json']}  sha256 {entry['json_sha256'][:16]}")

    # Arm A's entry is recorded alongside, so the manifest states the arm-A file hashes the run was
    # actually compared against -- E1's artifacts are read, hashed and never written.
    a_entry = arm_a_entry(point, args.out)
    print(f"  arm A (E1)       : {a_entry['json']}  sha256 {a_entry['json_sha256'][:16]}")

    man_path = os.path.join(args.out, f"p6_e2_manifest_arm{args.arm}.json")
    with open(man_path, "w", encoding="utf-8") as fh:
        json.dump(e1.plain({
            "experiment": "P6-C/E2", "arm": args.arm,
            "created_utc": datetime.now(timezone.utc).isoformat(),
            "point": {"x": x, "y": y, "criterion": why},
            "criteria": "docs/P6_E2_criteria.md",
            "source_digest": entry["source_digest"],
            "baseline_manifest": "checkpoints/P6_baseline/p5_baseline_sha256.txt",
            "arm_a_reference": a_entry,
            "points": [entry],
        }), fh, indent=2, sort_keys=True)
    print(f"  manifest         : {e1.rel_to_root(man_path)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
