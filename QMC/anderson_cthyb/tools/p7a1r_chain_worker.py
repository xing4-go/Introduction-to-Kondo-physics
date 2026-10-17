"""One continuous-bath CT-HYB chain, as a separate process, for the P7-A1R section 6 smoke test.

Split out from :mod:`p7a1r_smoke` for one reason: the frozen protocol
(``config/p7a1r_smoke.json``) says **two workers**, and the way to honour a worker cap is to
actually run two processes.  ``tools/p7a1_smoke.py`` recorded ``workers`` from its config while
running its chains sequentially, so its "concurrent_workers: 1" was a declaration about wall clock
rather than a description of it.  Here each process runs whole chains and writes **raw
measurements** to its own ``.npz``, so a crash loses one chain rather than the run, and the
orchestrator can hash each file individually.

This process samples.  It does no analysis, holds no gate, and decides nothing: its only job is to
produce a byte-identical-when-rerun chain record with its own provenance attached, so that the
orchestrator's gates are evaluated on data produced by a program that never saw a criterion.

Usage (invoked by ``tools/p7a1r_smoke.py``, not by hand)::

    python -I tools/p7a1r_chain_worker.py --seed 20261017 --out-npz <path> --out-json <path>
"""

from __future__ import annotations

import argparse
import json
import os
import platform
import sys
import time

import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))
_ROOT = os.path.dirname(_HERE)
for _p in (os.path.join(_ROOT, "src"), _HERE):
    if _p not in sys.path:
        sys.path.insert(0, _p)

from continuum import ModelSpec, assemble, default_tau_prop, record_manifest  # noqa: E402


def _finite(x: float):
    """``x`` as a float, or ``None`` when it is not finite.

    ``rate`` is ``accepted / proposed`` and is ``nan`` by construction when a move was never
    proposed.  ``json.dump`` would emit the bare token ``NaN``, which is not JSON; ``None`` is.
    """
    x = float(x)
    return x if x == x and x not in (float("inf"), float("-inf")) else None


def run_one(seed: int, cfg: dict) -> tuple[dict, dict]:
    """Run one chain; return ``(raw arrays, scalar record)``.

    ``cfg`` is the **resolved** config built by :mod:`p7a1r_smoke`: the physical point and the
    sampler settings come from the hash-frozen P7-A1 config (the P7-A1R config says "unchanged --
    X = 0, Y = 1/6, beta = 10, D = 10" rather than restating them, which is the right way for a
    protocol document to behave and the wrong way to configure a program), and the exposure comes
    from the P7-A1R protocol.  The orchestrator writes that merge and this process reads it, so
    there is exactly one config file in play per chain and it is in the provenance record.
    """
    from p6_e2f_updates import SplitMergeSampler

    point = cfg["point"]
    proto = cfg["protocol"]
    beta = float(point["beta"])
    n_therm = int(proto["n_therm"])
    n_meas = int(proto["n_meas_per_chain"])
    every = int(proto["measure_every"])

    spec = ModelSpec(cfg["bath_type"], cfg["time_domain"], beta,
                     float(point["gamma"]), float(point["D"]), float(point["U"]),
                     float(point["eps_d"]),
                     tau_prop=float(cfg["tau_prop"]), cache_nodes=int(cfg["cache_nodes"]))
    a = assemble(spec)

    # The smoke point is a *continuous* bath.  Asserted here rather than trusted, because a
    # quietly substituted finite bath is the failure mode that made the P7-A1 U = 0 benchmark
    # wrong, and this is the only place the sampler's own model is visible.
    if a.eps_k is not None or a.v_k is not None:
        raise SystemExit("refusing to sample: the assembled model has a discretised bath")

    sampler = SplitMergeSampler(a.model, a.grid, a.lengths, float(cfg["shift_amplitude"]),
                               int(seed), p_complement=float(cfg["p_complement"]))
    t0 = time.perf_counter()
    chain = sampler.run(n_therm, n_meas, measure_every=every, keep_configs=False)
    wall = time.perf_counter() - t0

    raw = {
        "k_up": np.asarray(chain.k_up, dtype=np.int64),
        "k_dn": np.asarray(chain.k_dn, dtype=np.int64),
        "l_up": np.asarray(chain.l_up, dtype=np.float64),
        "l_dn": np.asarray(chain.l_dn, dtype=np.float64),
        "l_up_dn": np.asarray(chain.l_up_dn, dtype=np.float64),
        "l_single": np.asarray(chain.l_single, dtype=np.float64),
        "sign": np.asarray(chain.sign, dtype=np.float64),
        "occupation_up_zero": np.asarray(chain.occupation_up_zero),
        "occupation_dn_zero": np.asarray(chain.occupation_dn_zero),
    }
    # Only the four integer counters are coerced to int.  An earlier version wrote
    # ``{f: int(v) for f, v in rates.items()}``, which ran over ``rate`` and ``rate_incl_void``
    # too: those are floats, so the payload silently carried a truncated ``rate`` -- and
    # ``rate`` is ``float("nan")`` whenever ``proposed == 0``, where ``int(nan)`` raises
    # ``ValueError`` *after* the chain has finished sampling.  A move that is never proposed is
    # exactly what G7c is there to catch, so the crash would have replaced a reportable failed
    # gate with a dead worker.  Found by pre-flighting this contract against `rebuild_chains`.
    accept = [
        {"move": str(k[0]), "spin": str(k[1]),
         "attempted": int(v["attempted"]), "proposed": int(v["proposed"]),
         "accepted": int(v["accepted"]), "void": int(v["void"]),
         "rate": _finite(v["rate"]), "rate_incl_void": _finite(v["rate_incl_void"])}
        for k, v in sorted(chain.acceptance_rates().items(), key=lambda kv: (str(kv[0][0]),
                                                                            str(kv[0][1])))
    ]
    scalars = {
        "seed": int(seed),
        "beta": float(beta),
        "n_therm": int(chain.n_therm),
        "n_meas": int(chain.n_meas),
        "measure_every": int(chain.measure_every),
        "sweeps_after_thermalisation": int(chain.sweeps_after_thermalisation),
        "n_measurements": int(chain.n),
        "wall_seconds": float(wall),
        "mean_sign": float(chain.mean_sign),
        "n_negative_sign": int(chain.n_negative_sign),
        "accept": accept,
        "tau_prop": float(spec.tau_prop),
        "tau_prop_default": float(default_tau_prop(beta)),
        "cache_nodes": int(spec.cache_nodes),
        "bath_type": str(spec.bath_type),
        "time_domain": str(spec.time_domain),
        "eps_k_is_none": a.eps_k is None,
        "v_k_is_none": a.v_k is None,
        "manifest": record_manifest(spec, stage="P7-A1R",
                                    tool="tools/p7a1r_chain_worker.py",
                                    config_file="config/p7a1r_smoke.json"),
        "environment": {
            "python": sys.version.split()[0],
            "numpy": np.__version__,
            "platform": platform.platform(),
            "machine": platform.machine(),
            "pid": os.getpid(),
        },
    }
    return raw, scalars


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--config", required=True,
                    help="the RESOLVED config written by tools/p7a1r_smoke.py")
    ap.add_argument("--seed", type=int, required=True)
    ap.add_argument("--out-npz", required=True)
    ap.add_argument("--out-json", required=True)
    args = ap.parse_args(argv)

    with open(args.config, encoding="utf-8") as fh:
        cfg = json.load(fh)

    raw, scalars = run_one(int(args.seed), cfg)

    os.makedirs(os.path.dirname(os.path.abspath(args.out_npz)), exist_ok=True)
    np.savez_compressed(args.out_npz, **raw)
    with open(args.out_json, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(scalars, fh, indent=2, default=str)
    print(f"seed {args.seed}: n={scalars['n_measurements']} sign={scalars['mean_sign']!r} "
          f"neg={scalars['n_negative_sign']} wall={scalars['wall_seconds']:.1f}s")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
