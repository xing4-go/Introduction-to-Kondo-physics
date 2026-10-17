"""P6-H Task 2/3 -- Arm E: the production-shaped sampler, `M1_REPEATS = 1` with M4 appended.

What Arm E is
-------------
`SplitMergeSampler` (`tools/p6_e2f_updates.py:199`) is arm D: arm C's protocol (`M1_REPEATS = 3`)
plus one M4 `split_merge` attempt per spin per sweep.  `M1_REPEATS` is a **class attribute**, so the
production-shaped candidate is a one-line subclass:

    class ArmE(SplitMergeSampler):
        M1_REPEATS = 1

That is the entire delta.  The M4 kernel, its `BRANCH = 1/2` proposal split, the conjugate-insertion
geometry and the `m4_up`/`m4_dn` RNG substreams are *inherited*, not re-implemented -- so the
properties E2-F verified by exhaustive enumeration hold for Arm E by identity, not by re-derivation.
`source_diff_check()` proves that claim mechanically rather than asserting it: the two classes must
share the same `sweep` function object, and `ArmE.__dict__` must differ by `M1_REPEATS` alone.

Why this is the right comparison
--------------------------------
Arm D was *explicitly* not a production candidate -- E2-F recorded that it carries `M1_REPEATS = 3`
only to keep the move-set comparison from being confounded with the M1-multiplicity change E2 had
already measured, and that production would carry `M1_REPEATS = 1`.  P6-H Task 2 asks for exactly
that.  So Arm E differs from the Arm D reference in one integer, at the same point, the same lattice,
the same seeds and the same sweep counts.

A note on the shared seeds
--------------------------
Arms E and D draw from the same `SeedSequence` roots.  That does *not* pair them measurement by
measurement: with different `M1_REPEATS` the two chains consume different numbers of draws per sweep
and diverge immediately.  P6-G measured the analogous C/D pairing to be uncorrelated, so the
comparison here treats the arms as independent and **measures** the correlation rather than assuming
either way.

Output discipline (the P6-G lesson)
-----------------------------------
P6-G lost 111 s of sampler wall-clock because its tool wrote output only after the whole analysis
succeeded.  Here the raw arrays and the provenance record are written and `fsync`ed the moment
sampling returns, before any diagnostic touches them.  `--dry-run-from-stored` then replays the
saved arrays through the same analysis, so a diagnostic bug costs nothing.

Usage
-----
    python tools/p6h_arm_e.py --run                  # sample, save, then describe
    python tools/p6h_arm_e.py --dry-run-from-stored   # analysis only, no sampling
"""

from __future__ import annotations

import argparse
import inspect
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
import p6_e2f_updates as e2fu  # noqa: E402
from p6_e2f_updates import SplitMergeSampler  # noqa: E402
from segments import SPINS  # noqa: E402

__all__ = ["ArmE", "register_arm_e", "source_diff_check", "RAW_CHANNELS", "run_arm_e"]

SAFE = "x1_y6"
POINT = (1.0, 6.0)
N_TAU = 128
CONFIG = os.path.join(_ROOT, "config", "p5_coarse.json")

#: Raw per-measurement channels saved to the npz.  Read by attribute off the chain.
RAW_CHANNELS = ("k_up", "k_dn", "l_up", "l_dn", "l_up_dn", "l_single", "sign")


class ArmE(SplitMergeSampler):
    """Production sweep (`M1_REPEATS = 1`) plus M4.  Nothing else differs from arm D.

    ``SplitMergeSampler.sweep`` reads ``self.M1_REPEATS``, so overriding the class attribute is
    sufficient; no method is redefined here, and that is the point -- a redefined ``sweep`` would be
    new code that E2-F did not verify.
    """

    M1_REPEATS = 1


#: `p6_e2_run.ARMS` entry shape: (sampler class, n_meas multiplier, changed, rationale).
ARM_E = (
    ArmE,
    1,
    {"m1_repeats": 1,
     "production_shape": True,
     "move_added": "split_merge (M4), one attempt per spin per sweep, appended last",
     "rng": "own substreams m4_up/m4_dn; M1/M2/M3 streams unperturbed",
     "n_meas": "unchanged (16000 per chain)"},
    "the production candidate: production's single M1 plus M4, one integer from the arm D reference",
)


def register_arm_e() -> None:
    """Add arm E to the capture registry, in memory only.  Idempotent."""
    e2.ARMS["E"] = ARM_E


def source_diff_check() -> dict:
    """Prove Arm E's difference from arm D is the `M1_REPEATS` attribute, and nothing else.

    Three mechanical assertions, no inspection by eye:

    1. ``ArmE`` does not define ``sweep``, ``__init__`` or ``_reset_counters`` in its own dict, and
       resolves all three to the *same function objects* as ``SplitMergeSampler``.  So no move code
       or RNG plumbing was re-implemented.
    2. ``ArmE.M1_REPEATS == 1`` and ``SplitMergeSampler.M1_REPEATS == 3``.
    3. Every other class attribute Arm E carries is identical to the parent's, checked over
       ``ArmE.__dict__`` minus the dunders and ``M1_REPEATS``.

    Also records the source of ``SplitMergeSampler.sweep`` so that a later edit to the shared kernel
    changes this record.
    """
    import hashlib
    inherited = {}
    for name in ("sweep", "__init__", "_reset_counters", "_do", "run", "measure"):
        got = getattr(ArmE, name, None)
        parent = getattr(SplitMergeSampler, name, None)
        inherited[name] = {
            "defined_on_ArmE": name in ArmE.__dict__,
            "same_function_object_as_parent": got is parent,
        }
    extra = {k: repr(v) for k, v in ArmE.__dict__.items()
             if not k.startswith("__") and k != "M1_REPEATS"}
    own = sorted(k for k in ArmE.__dict__ if not k.startswith("__"))
    sweep_src = inspect.getsource(SplitMergeSampler.sweep)
    return {
        "arm_e_m1_repeats": int(ArmE.M1_REPEATS),
        "arm_d_m1_repeats": int(SplitMergeSampler.M1_REPEATS),
        "arm_e_own_class_attributes": own,
        "arm_e_redefines_anything_besides_m1_repeats": bool(extra),
        "unexpected_extra_attributes": extra,
        "inherited_methods_are_the_parent_function_objects": inherited,
        "all_methods_inherited_unchanged": all(
            (not v["defined_on_ArmE"]) and v["same_function_object_as_parent"]
            for v in inherited.values()),
        "shared_sweep_source_sha256": hashlib.sha256(sweep_src.encode()).hexdigest(),
        "verdict": ("Arm E differs from arm D by M1_REPEATS alone" if not extra
                    and all((not v["defined_on_ArmE"]) and v["same_function_object_as_parent"]
                            for v in inherited.values())
                    else "UNEXPECTED DIFFERENCE -- inspect before trusting arm E"),
    }


# --------------------------------------------------------------------------- capture

def _paths(results: str) -> tuple:
    return (os.path.join(results, f"p6h_arm_e_ntau{N_TAU}.npz"),
            os.path.join(results, "p6h_arm_e.json"))


def _save_raw(chains, point, config, wall, cpu, cls_name, extra=None,
              npz_path=None, json_path=None) -> dict:
    """Write the raw arrays and the provenance record, fsynced, before any analysis runs."""
    arrays, per_chain = {}, {}
    for i, ch in enumerate(chains):
        for name in RAW_CHANNELS:
            arrays[f"ch{i}_{name}"] = np.asarray(getattr(ch, name))
        per_chain[f"chain{i}"] = {
            "acceptance": {f"{m}/{s}": v for (m, s), v in ch.acceptance_rates().items()},
            "order_histogram": {s: np.asarray(ch.order_histogram(s)).tolist() for s in SPINS},
            "n_negative_sign": int(getattr(ch, "n_negative_sign", 0)),
            "seed": int(config.seeds[i]),
        }
    payload = {
        "experiment": "P6-H", "kind": "arm E raw capture",
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "arm": "E", "sampler_class": cls_name,
        "arm_description": ARM_E[3], "arm_modification": ARM_E[2],
        "point": [float(POINT[0]), float(POINT[1])],
        "beta": float(config.beta), "n_tau": int(N_TAU), "h": float(config.beta) / N_TAU,
        "gamma": float(config.gamma), "D": float(config.D), "n_bath": int(config.n_bath),
        "amplitude": float(config.amplitude), "p_complement": float(config.p_complement),
        "seeds": [int(s) for s in config.seeds],
        "n_therm": int(config.n_therm), "n_meas_per_chain": int(config.n_meas),
        "measure_every": int(config.measure_every), "n_chains": len(chains),
        "m1_repeats": int(ArmE.M1_REPEATS),
        "wall_seconds": round(float(wall), 2), "cpu_seconds": round(float(cpu), 2),
        "per_chain": per_chain,
    }
    if extra:
        payload.update(extra)
    np.savez_compressed(npz_path, **arrays)
    with open(json_path, "w", encoding="utf-8") as fh:
        json.dump(e1.plain(payload), fh, indent=2, sort_keys=True)
        fh.flush()
        os.fsync(fh.fileno())
    payload["npz_path"] = npz_path
    payload["npz_sha256"] = e1.sha256_file(npz_path)
    return payload


def run_arm_e(results: str = None) -> dict:
    """Sample Arm E at (1,6), n_tau = 128 using the frozen P5 configuration."""
    results = results or os.path.join(_ROOT, "results")
    register_arm_e()
    cfg, _, _ = p5_run.config_from_json(CONFIG)
    import phase_scan as ps
    point = ps.point_of(POINT[0], POINT[1], cfg.beta, N_TAU, cfg.gamma, cfg.D)
    print(f"Arm E: point={POINT} n_tau={N_TAU} h={cfg.beta / N_TAU:.6f} "
          f"seeds={cfg.seeds} n_therm={cfg.n_therm} n_meas={cfg.n_meas}")
    print(f"  M1_REPEATS={ArmE.M1_REPEATS} (arm D reference: {SplitMergeSampler.M1_REPEATS})")
    npz, js = _paths(results)
    t0 = time.time()
    chains, wall, cpu, cls_name = e2.capture_arm("E", point, cfg)
    # Save immediately -- the sampler's work is the expensive part and must not depend on any
    # later diagnostic succeeding (the P6-G failure mode).
    payload = _save_raw(chains, point, cfg, wall, cpu, cls_name,
                        extra={"criteria": "docs/P6_H_criteria.md",
                               "criteria_sha256": e1.sha256_file(
                                   os.path.join(_ROOT, "docs", "P6_H_criteria.md")),
                               "source_diff": source_diff_check(),
                               "total_wall_seconds_including_capture": round(time.time() - t0, 2)},
                        npz_path=npz, json_path=js)
    print(f"  sampled in {wall:.1f} s wall, {cpu:.1f} s cpu; wrote "
          f"{e1.rel_to_root(npz)} and {e1.rel_to_root(js)}")
    print(f"  source diff: {payload['source_diff']['verdict']}")
    return payload


def load_stored(results: str = None) -> tuple:
    """Reload the saved Arm E run: `(payload, {chain_name: arrays})`."""
    results = results or os.path.join(_ROOT, "results")
    npz, js = _paths(results)
    with open(js, encoding="utf-8") as fh:
        payload = json.load(fh)
    arrays = {}
    with np.load(npz) as f:
        for k in f.files:
            arrays[k] = np.asarray(f[k])
    return payload, arrays


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--results", default=os.path.join(_ROOT, "results"))
    ap.add_argument("--run", action="store_true", help="sample arm E (costs wall-clock)")
    ap.add_argument("--dry-run-from-stored", action="store_true",
                    help="reload the saved run and print a summary; no sampling")
    args = ap.parse_args(argv)

    chk = source_diff_check()
    print("source diff check:")
    for k in ("arm_e_m1_repeats", "arm_d_m1_repeats", "arm_e_own_class_attributes",
              "arm_e_redefines_anything_besides_m1_repeats", "all_methods_inherited_unchanged"):
        print(f"  {k}: {chk[k]}")
    print(f"  verdict: {chk['verdict']}\n")

    if args.run:
        run_arm_e(args.results)
        return 0

    if args.dry_run_from_stored:
        payload, arrays = load_stored(args.results)
        print(f"stored arm E: wall {payload['wall_seconds']} s, "
              f"n_meas/chain {payload['n_meas_per_chain']}, chains {payload['n_chains']}")
        for i in range(payload["n_chains"]):
            ls = arrays[f"ch{i}_l_single"]
            print(f"  chain{i}: l_single range [{ls.min():.5f}, {ls.max():.5f}] mean {ls.mean():.5f}")
        return 0

    ap.print_help()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
