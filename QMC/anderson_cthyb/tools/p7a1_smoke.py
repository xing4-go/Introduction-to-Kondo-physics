"""P7-A1 authorization section 7 -- the controlled smoke test.

Authorization, section 7, verbatim::

    Only after V1-V7 and V10 pass: run a small continuous-time Monte Carlo smoke test at one
    parameter point.  Requirements: no parameter scan; at least two independent chains; fixed
    and recorded random seeds; raw chain-level measurements retained; spin-symmetry diagnostic;
    sector-transition diagnostic; acceptance statistics; autocorrelation estimate; direct
    local-moment estimator.  This smoke test establishes that the new implementation runs and
    produces internally consistent data.  It is not production certification.  If V1-V7 or V10
    fails, do not launch the smoke test.

The precondition is checked, not assumed: :func:`gate_preconditions` runs the V1-V7 and V10 test
modules and refuses to sample if any of them fails.  That check is cheap next to a chain, and the
authorization makes it a precondition rather than a suggestion.

What "internally consistent" is taken to mean here, since the phrase is doing the work.  No
physical benchmark is available for the interacting continuum (P7-A0 V9 remains BLOCKED), so
nothing below compares a number to a reference.  Every check is either an identity that must hold
exactly (the estimator identity; ``<sign> = 1``; finiteness) or a diagnostic that must be *present
and sane* (both ``k = 0`` sectors visited; every move firing; a resolved autocorrelation).  The
gates are all of that form, and the report says so rather than implying more.

This tool is deliberately single-worker.  Authorization section 8 caps concurrent workers at two;
one is within the cap, and running the chains in one process keeps the recorded wall clock an
honest aggregate.  Sweep counts come from ``config/p7a1_smoke.json`` and are not adjusted after
looking at results.

Usage::

    python -I tools/p7a1_smoke.py [--config config/p7a1_smoke.json]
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

#: Exactness tolerance for deciding that a ``k = 0`` sector is ``empty`` or ``full``.  ``k = 0``
#: is the only case that can be either, and there the length is set to exactly ``0`` or exactly
#: ``beta`` by construction, so this bound only guards against a future change that computes it
#: by subtraction.
SECTOR_TOL = 1e-9

#: The test modules authorization section 7 makes a precondition of sampling.
PRECONDITION_TESTS = (
    "tests/test_p7a1_kernel.py",       # V1, V2
    "tests/test_p7a1_proposals.py",    # V3, V4
    "tests/test_p7a1_geometry.py",     # V6, V7
    "tests/test_p7a1_regression.py",   # V10
)


def _rel(path: str) -> str:
    """Repository-relative if possible, otherwise the path as given.

    ``os.path.relpath`` raises ``ValueError`` when the two paths are on different Windows drives,
    and a caller passing ``--config`` or ``--out`` an absolute path outside the repository is a
    legitimate invocation rather than an error.  Recording the absolute path in that case keeps the
    provenance field meaningful instead of aborting the run at the point of writing the record.
    """
    try:
        return os.path.relpath(path, _ROOT)
    except ValueError:
        return os.path.abspath(path)


def gate_preconditions() -> dict:
    """Run the V1-V7 and V10 modules; return ``{"pass": bool, ...}``.

    Run in a subprocess so the smoke tool's own imports cannot mask a collection error in a test
    module.  A non-zero exit is reported with the tail of the output rather than swallowed: the
    authorization's instruction is *do not launch* on failure, which requires knowing *what*
    failed.
    """
    import subprocess

    cmd = [sys.executable, "-I", "-m", "pytest", *PRECONDITION_TESTS, "-p", "no:cacheprovider",
           "--tb=short"]
    t0 = time.time()
    proc = subprocess.run(cmd, cwd=_ROOT, capture_output=True, text=True)
    out = (proc.stdout or "") + (proc.stderr or "")
    return {
        "pass": proc.returncode == 0,
        "returncode": proc.returncode,
        "tests": list(PRECONDITION_TESTS),
        "summary_line": out.strip().splitlines()[-1] if out.strip() else "",
        "tail": out.strip().splitlines()[-12:],
        "wall_seconds": time.time() - t0,
    }


def sector_labels(k: np.ndarray, length: np.ndarray, beta: float) -> np.ndarray:
    """``"empty" | "full" | "partial"`` per measurement for one spin.

    ``k = 0`` is the two constant occupations, distinguished only by the ``full`` flag --
    ``k`` alone cannot tell them apart, which is why the length is carried here.  For ``k > 0``
    the label is ``"partial"`` regardless of the length, so a zero-length segment cannot be
    mistaken for the empty sector.
    """
    k = np.asarray(k)
    length = np.asarray(length, dtype=float)
    out = np.full(k.shape, "partial", dtype=object)
    k0 = k == 0
    out[k0 & (length <= SECTOR_TOL)] = "empty"
    out[k0 & (length >= beta - SECTOR_TOL)] = "full"
    return out


def transition_counts(labels: np.ndarray) -> dict:
    """Counts of sector-to-sector moves between consecutive measurements."""
    names = ("empty", "partial", "full")
    counts = {f"{a}->{b}": 0 for a in names for b in names}
    for a, b in zip(labels[:-1], labels[1:]):
        counts[f"{a}->{b}"] += 1
    return counts


def run_chain(a, cfg, seed: int):
    """One independent chain, with the raw per-measurement record retained."""
    from p6_e2f_updates import SplitMergeSampler

    s = SplitMergeSampler(a.model, a.grid, a.lengths, cfg["shift_amplitude"], seed,
                          p_complement=cfg["p_complement"])
    t0 = time.perf_counter()
    chain = s.run(cfg["n_therm"], cfg["n_meas"], measure_every=cfg["measure_every"],
                  keep_configs=bool(cfg.get("keep_configs", False)))
    return chain, time.perf_counter() - t0


def diagnostics(chains, beta: float) -> dict:
    """Every diagnostic section 7 names, computed from the retained chain records."""
    from observables import observables_from_chains

    obs = observables_from_chains(chains, n_bins=32)

    # --- acceptance statistics, pooled over chains -------------------------------------
    accept = {}
    for ch in chains:
        for key, rate in ch.acceptance_rates().items():
            name = f"{key[0]}:{key[1]}"
            slot = accept.setdefault(name, {"attempted": 0, "proposed": 0, "accepted": 0,
                                            "void": 0})
            for f in ("attempted", "proposed", "accepted", "void"):
                slot[f] += int(rate[f])
    for slot in accept.values():
        slot["rate_incl_void"] = (slot["accepted"] / slot["attempted"]) if slot["attempted"] else None
        slot["rate"] = (slot["accepted"] / slot["proposed"]) if slot["proposed"] else None

    # --- sector-transition diagnostic --------------------------------------------------
    sectors = {}
    for spin in ("up", "dn"):
        k = np.concatenate([getattr(ch, f"k_{spin}") for ch in chains])
        l = np.concatenate([getattr(ch, f"l_{spin}") for ch in chains])
        lab = sector_labels(k, l, beta)
        vals, counts = np.unique(lab, return_counts=True)
        # transitions are counted *within* each chain, never across the join
        trans = {f"{a}->{b}": 0 for a in ("empty", "partial", "full")
                 for b in ("empty", "partial", "full")}
        for ch in chains:
            c = transition_counts(sector_labels(getattr(ch, f"k_{spin}"),
                                                getattr(ch, f"l_{spin}"), beta))
            for key, n in c.items():
                trans[key] += n
        sectors[spin] = {
            "counts": {str(v): int(c) for v, c in zip(vals, counts)},
            "fraction": {str(v): float(c) / lab.size for v, c in zip(vals, counts)},
            "transitions": trans,
            "both_k0_sectors_visited": bool("empty" in set(vals) and "full" in set(vals)),
        }

    # --- raw chain-level arrays, concatenated for the identity checks -------------------
    l_up = np.concatenate([ch.l_up for ch in chains])
    l_dn = np.concatenate([ch.l_dn for ch in chains])
    l_up_dn = np.concatenate([ch.l_up_dn for ch in chains])
    l_single = np.concatenate([ch.l_single for ch in chains])
    sign = np.concatenate([ch.sign for ch in chains])

    def est(e):
        return {"value": float(e.value), "error": float(e.error), "tau_int": float(e.tau_int),
                "n_eff": float(e.n_eff), "status": str(e.status), "binning_error": float(e.binning_error)}

    n_up, n_dn = obs.n_up, obs.n_dn
    spin_gap = abs(n_up.value - n_dn.value)
    spin_sigma = float(np.hypot(n_up.error, n_dn.error))
    k_up = obs.order_up
    k_dn = obs.order_dn

    return {
        "observables": {
            "n_up": est(n_up), "n_dn": est(n_dn),
            "double_occupancy": est(obs.double_occupancy),
            "local_moment_squared": est(obs.local_moment_squared),
            "chi_loc_segments": est(obs.chi_loc_segments),
            "order_up": est(k_up), "order_dn": est(k_dn),
            "mean_sign": est(obs.mean_sign),
        },
        "n_d": obs.n_d,
        "c_eff": obs.c_eff,
        "acceptance": accept,
        "sectors": sectors,
        "chi2_over_chains": obs.chi2_over_chains,
        "notes": obs.notes,
        "raw": {"l_up": l_up, "l_dn": l_dn, "l_up_dn": l_up_dn, "l_single": l_single,
                "sign": sign},
        "spin_symmetry": {
            "n_gap": spin_gap, "n_sigma": spin_sigma,
            "n_z": (spin_gap / spin_sigma) if spin_sigma > 0 else None,
            "k_gap": abs(k_up.value - k_dn.value),
            "k_sigma": float(np.hypot(k_up.error, k_dn.error)),
        },
        "estimator_identity": {
            "l_single_over_beta": float(np.mean(l_single) / beta),
            "l_up_plus_l_dn_minus_2l_updn_over_beta":
                float((np.mean(l_up) + np.mean(l_dn) - 2.0 * np.mean(l_up_dn)) / beta),
        },
    }


def gates(diag: dict, chains, wall_seconds: float, budget: float) -> dict:
    """Section 10 gate G7, plus the section-7 checklist.  Criteria fixed before sampling."""
    g = {}
    obs = diag["observables"]

    signs = [ch.mean_sign for ch in chains]
    neg = sum(ch.n_negative_sign for ch in chains)
    g["G7a_sign_is_unity"] = {
        "value": {"per_chain": signs, "n_negative": neg},
        "pass": all(abs(s - 1.0) <= 1e-12 for s in signs) and neg == 0,
        "criterion": "every chain <sign> = 1 to 1e-12 and no negative weight anywhere",
    }

    raw = diag["raw"]
    finite = all(bool(np.all(np.isfinite(v))) for v in raw.values())
    g["G7b_all_measurements_finite"] = {
        "value": finite,
        "pass": finite,
        "criterion": "no NaN or Inf in any retained per-measurement array",
    }

    fired = {k: v for k, v in diag["acceptance"].items() if v["accepted"] > 0}
    g["G7c_every_move_fires"] = {
        "value": sorted(fired),
        "pass": len(fired) == len(diag["acceptance"]) and len(fired) >= 6,
        "criterion": "every recorded move accepted at least one proposal; at least 6 move:spin "
                     "streams recorded (insert_remove, shift, complement, pair_complement, "
                     "split_merge, x up/dn)",
    }

    both = {s: diag["sectors"][s]["both_k0_sectors_visited"] for s in ("up", "dn")}
    g["G7d_both_k0_sectors_visited"] = {
        "value": both,
        "pass": all(both.values()),
        "criterion": "the empty and full sectors are both reached, per spin -- the P6-E2-F "
                     "bottleneck (0 of 4032 proposals from full) is the failure this detects",
    }

    trans = {s: diag["sectors"][s]["transitions"] for s in ("up", "dn")}
    needed = ("empty->partial", "partial->empty", "full->partial", "partial->full")
    got = {s: {k: trans[s][k] for k in needed} for s in ("up", "dn")}
    g["G7e_sector_transitions_observed"] = {
        "value": got,
        "pass": all(all(v > 0 for v in got[s].values()) for s in ("up", "dn")),
        "criterion": "both k = 0 sectors are reachable from and return to the partial sector",
    }

    spin = diag["spin_symmetry"]
    g["G7f_spin_symmetry_within_errors"] = {
        "value": spin,
        "pass": spin["n_z"] is not None and spin["n_z"] < 4.0,
        "criterion": "|<n_up> - <n_dn>| < 4 combined binned standard errors (h = 0)",
    }

    resolved = all(
        obs[k]["error"] > 0.0 and np.isfinite(obs[k]["tau_int"]) and obs[k]["n_eff"] > 0
        for k in ("n_up", "n_dn", "local_moment_squared")
    )
    g["G7g_autocorrelation_resolved"] = {
        "value": {k: {"tau_int": obs[k]["tau_int"], "n_eff": obs[k]["n_eff"],
                      "error": obs[k]["error"], "status": obs[k]["status"]}
                  for k in ("n_up", "n_dn", "local_moment_squared")},
        "pass": resolved,
        "criterion": "binned error > 0 and tau_int finite for the occupation and the direct "
                     "local-moment estimator",
    }

    ident = diag["estimator_identity"]
    gap = abs(ident["l_single_over_beta"] - ident["l_up_plus_l_dn_minus_2l_updn_over_beta"])
    inside = 0.0 <= obs["local_moment_squared"]["value"] <= 1.0
    g["G7h_local_moment_estimator_identity"] = {
        "value": {"gap": gap, "M_loc^2": obs["local_moment_squared"]["value"], "in_range": inside},
        "pass": gap <= 1e-12 and inside,
        "criterion": "chain-mean <l_single>/beta equals "
                     "<l_up + l_dn - 2 l_updn>/beta to 1e-12, and M_loc^2 lies in [0, 1]",
    }

    g["G7i_within_wall_clock_budget"] = {
        "value": {"aggregate_sampler_seconds": wall_seconds, "budget_seconds": budget},
        "pass": wall_seconds <= budget,
        "criterion": f"aggregate sampler wall clock <= {budget:g} s (authorization section 8)",
    }
    return g


def environment() -> dict:
    """Versions and host, so a reader can tell a numeric difference from a code difference."""
    import scipy

    env = {
        "python": sys.version.split()[0],
        "numpy": np.__version__,
        "scipy": scipy.__version__,
        "platform": platform.platform(),
        "machine": platform.machine(),
        "processor": platform.processor(),
    }
    try:
        import mpmath
        import mpmath.libmp as lm
        env["mpmath"] = mpmath.__version__
        env["mpmath_backend"] = str(getattr(lm, "BACKEND", "?"))
        env["mpmath_gmpy"] = str(getattr(lm, "gmpy", None))
    except Exception as exc:  # pragma: no cover - provenance only
        env["mpmath"] = f"unavailable: {exc!r}"
    return env


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--config", default=os.path.join(_ROOT, "config", "p7a1_smoke.json"))
    ap.add_argument("--out", default=os.path.join(_ROOT, "results", "p7a1_smoke.json"))
    ap.add_argument("--chains-npz", default=os.path.join(_ROOT, "results",
                                                        "p7a1_smoke_chains.npz"))
    ap.add_argument("--skip-preconditions", action="store_true",
                    help="only for re-analysis; the authorization makes the check a precondition")
    args = ap.parse_args(argv)

    with open(args.config, encoding="utf-8") as fh:
        cfg = json.load(fh)
    point = cfg["point"]
    beta = float(point["beta"])

    report = {
        "record": "p7a1_smoke",
        "stage": "P7-A1",
        "purpose": "section 7 controlled smoke test -- runs and is internally consistent; "
                   "NOT production certification",
        "config_file": _rel(args.config),
        "point": point,
        "seeds": cfg["seeds"],
        "sweeps": {"n_therm": cfg["n_therm"], "n_meas": cfg["n_meas"],
                   "measure_every": cfg["measure_every"]},
        "environment": environment(),
    }

    p0 = time.perf_counter()
    pre = {"pass": True, "skipped": True} if args.skip_preconditions else gate_preconditions()
    report["preconditions"] = pre
    if not pre["pass"]:
        report["decision"] = "NOT LAUNCHED"
        report["reason"] = ("V1-V7/V10 precondition failed; authorization section 7 forbids "
                            "launching the smoke test")
        os.makedirs(os.path.dirname(args.out), exist_ok=True)
        with open(args.out, "w", encoding="utf-8") as fh:
            json.dump(report, fh, indent=2, default=str)
        print("PRECONDITION FAILED:")
        print("\n".join(pre["tail"]))
        print(f"wrote {args.out}")
        return 1

    spec = ModelSpec(cfg["bath_type"], cfg["time_domain"], beta, float(point["gamma"]),
                     float(point["D"]), float(point["U"]), float(point["eps_d"]),
                     tau_prop=float(cfg["tau_prop"]), cache_nodes=cfg["cache_nodes"])
    a = assemble(spec)
    report["manifest"] = record_manifest(spec, stage="P7-A1", tool="tools/p7a1_smoke.py",
                                         config_file=_rel(args.config))
    report["tau_prop_default"] = default_tau_prop(beta)
    report["no_finite_bath_substitution"] = {
        "eps_k_is_none": a.eps_k is None,
        "v_k_is_none": a.v_k is None,
        "kernel_note": a.note,
    }

    t0 = time.perf_counter()
    chains, per_chain = [], []
    for seed in cfg["seeds"]:
        chain, wall = run_chain(a, cfg, int(seed))
        chains.append(chain)
        per_chain.append({"seed": int(seed), "wall_seconds": wall, "n_meas": chain.n,
                          "mean_sign": chain.mean_sign,
                          "n_negative_sign": chain.n_negative_sign,
                          "sweeps_after_thermalisation": chain.sweeps_after_thermalisation})
    wall_total = time.perf_counter() - t0
    report["chains"] = per_chain
    report["aggregate_sampler_wall_seconds"] = wall_total
    report["concurrent_workers"] = int(cfg.get("workers", 1))

    diag = diagnostics(chains, beta)
    report["diagnostics"] = {k: v for k, v in diag.items() if k != "raw"}

    # ``gates()`` reads ``diag["raw"]`` for the finiteness check, so this must not consume the key.
    raw = diag["raw"]
    os.makedirs(os.path.dirname(args.chains_npz), exist_ok=True)
    np.savez_compressed(args.chains_npz, **raw,
                        seeds=np.array(cfg["seeds"], dtype=np.int64))
    report["raw_measurements_file"] = _rel(args.chains_npz)
    report["raw_measurements_n"] = int(raw["sign"].size)

    budget = float(cfg["limits"]["max_aggregate_sampler_wall_seconds"])
    g = gates(diag, chains, wall_total, budget)
    report["gates"] = g
    report["all_gates_pass"] = all(v["pass"] for v in g.values())
    report["decision"] = "PASS" if report["all_gates_pass"] else "FAIL"
    report["wall_seconds"] = time.perf_counter() - p0

    print()
    for k, v in g.items():
        val = v["value"]
        shown = f"{val:.6e}" if isinstance(val, float) else str(val)
        if len(shown) > 160:
            shown = shown[:157] + "..."
        print(f"  {'PASS' if v['pass'] else 'FAIL'}  {k:38s} {shown}")
    print(f"\nALL GATES PASS: {report['all_gates_pass']}")
    print(f"aggregate sampler wall clock {wall_total:.1f} s of {budget:g} s budget")

    os.makedirs(os.path.dirname(args.out), exist_ok=True)
    with open(args.out, "w", encoding="utf-8") as fh:
        json.dump(report, fh, indent=2, default=str)
    print(f"wrote {args.out}")
    return 0 if report["all_gates_pass"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
