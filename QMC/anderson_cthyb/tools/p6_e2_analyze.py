"""P6-C / E2 -- arm comparison, V2-V5, and the predeclared classification.

Reads arm A from E1's artifacts and arms B/C from the E2 artifacts, computes every diagnostic the
authorization's §2 requires, runs the distribution-preservation checks V2-V5, and applies the
classification rule fixed in ``docs/P6_E2_criteria.md`` §5 **before** the arms were run.  This tool
does not choose a criterion: it evaluates the one that was written down, and where a criterion turns
out to be ill-posed the result is reported as measured plus an erratum in the report.

Diagnostics per arm and observable
----------------------------------
``tau_int`` + ``tau_int_error`` (Wolff), ``N_eff``, **``N_eff`` per second** ``eta = N_eff / t``,
independent-chain mean differences (gap, combined error, ``gap/error``, and a two-chain ``chi^2``),
expansion-order distributions (normalised histograms plus mean/variance), sector-transition counts
and residence-time distributions, acceptance by move type with the void counts kept separate, the
full binning ladder, and the three error routes (``err_tau``, ``binning_error``, jackknife ``error``).

Why ``eta`` is the primary statistic
------------------------------------
``eta = N_eff / t = (1 / (2 tau_int)) * (N / t)``.  ``N/t`` is fixed by the configuration, so ``eta``
can only move through ``tau_int`` -- which is precisely the "more measurements or better moves"
question.  Arm B doubles ``N`` and therefore cannot improve ``eta``; arm C buys more M1 attempts with
more wall time, and that extra time is charged against it here rather than hidden.

``eta`` is defined on wall time, as predeclared.  numpy here is MKL-backed, so a CPU-time ``eta`` is
reported alongside for arms whose ``cpu_seconds`` was recorded (B and C); arm A's E1 artifacts
predate that field, so the wall-time ratio is the one that decides and the CPU route is a
cross-check that cannot be formed for A.

Usage
-----
    python tools/p6_e2_analyze.py --results results --out docs
"""

from __future__ import annotations

import argparse
import json
import math
import os
import sys
from datetime import datetime, timezone

import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))
_ROOT = os.path.dirname(_HERE)
sys.path.insert(0, os.path.join(_ROOT, "src"))
sys.path.insert(0, _HERE)

import p6_e1_run as e1  # noqa: E402
import p6_e2_run as e2  # noqa: E402

__all__ = ["ARMS", "load_arm", "diagnostics", "main"]

#: arms -> (json basename template, npz basename template).  Arm A is E1's; its files are read and
#: hashed, never written.
ARMS = {
    "A": ("p6_e1_{safe}.json", "p6_e1_{safe}.npz"),
    "B": ("p6_e2_armB_{safe}.json", "p6_e2_armB_{safe}.npz"),
    "C": ("p6_e2_armC_{safe}.json", "p6_e2_armC_{safe}.npz"),
}

#: The three the classification is evaluated on (authorization §2, criteria §5).
HIGHLIGHTED = ("order_up", "order_dn", "chi_loc")

#: Channels pooled for the sector analysis.
SPIN_OF = {"order_up": "up", "order_dn": "dn"}


# ---------------------------------------------------------------------------- loading


def load_arm(arm: str, safe: str, results: str) -> dict:
    """Load one arm's artifacts plus the raw arrays, and hash everything it read."""
    js_t, npz_t = ARMS[arm]
    json_path = os.path.join(results, js_t.format(safe=safe))
    npz_path = os.path.join(results, npz_t.format(safe=safe))
    with open(json_path, "r", encoding="utf-8") as fh:
        payload = json.load(fh)
    with np.load(npz_path) as npz:
        arrays = {k: npz[k] for k in npz.files}
    return {
        "arm": arm,
        "json": e1.rel_to_root(json_path),
        "npz": e1.rel_to_root(npz_path),
        "json_sha256": e1.sha256_file(json_path),
        "npz_sha256": e1.sha256_file(npz_path),
        "payload": payload,
        "arrays": arrays,
    }


def n_chains(payload: dict) -> int:
    return len(payload["per_chain"])


def n_meas_per_chain(payload: dict) -> int:
    return int(payload["per_chain"]["chain0"]["n_meas"])


def wall_seconds(payload: dict) -> float:
    return float(payload["provenance"]["wall_seconds"])


# ---------------------------------------------------------------------------- diagnostics


def residence_stats(series: np.ndarray) -> dict:
    """Sector-transition count and residence times for the ``k_sigma = 0`` / ``k_sigma > 0`` split.

    The split is at ``k_sigma = 0`` because that is the boundary E1 found the chains crossing only
    10-16 times in 16000 measurements at this point: the order observable is a two-sector process and
    ``N_eff`` for it is essentially the number of crossings.  Counting crossings is therefore a
    *higher-power* mixing statistic than ``tau_int`` here -- counts of order 10 carry ~30 % Poisson
    error against the 72 % on the pooled baseline ``tau_int`` -- which is why it is reported and
    used as confirmatory evidence.

    A "residence time" is a run of consecutive measurements in one sector.  Reported for both sectors
    pooled and separately, because an asymmetric dwell (one sector visited briefly) is a different
    pathology from a symmetric slow one.
    """
    occupied = np.asarray(series) > 0
    if occupied.size < 2:
        return {"n_transitions": 0, "transitions_per_1000": float("nan")}
    change = np.flatnonzero(occupied[1:] != occupied[:-1]) + 1
    n_trans = int(change.size)

    runs, values = [], []
    start, cur = 0, bool(occupied[0])
    for idx in change:
        runs.append(idx - start)
        values.append(cur)
        start, cur = int(idx), bool(occupied[idx])
    runs.append(occupied.size - start)
    values.append(cur)

    arr = np.asarray(runs, dtype=float)
    val = np.asarray(values, dtype=bool)
    out = {
        "n_transitions": n_trans,
        "transitions_per_1000": 1000.0 * n_trans / occupied.size,
        "poisson_error_per_1000": (1000.0 / occupied.size) * math.sqrt(n_trans) if n_trans else 0.0,
        "n_runs": int(arr.size),
        "resident_fraction_occupied": float(occupied.mean()),
        "residence_mean": float(arr.mean()),
        "residence_median": float(np.median(arr)),
        "residence_max": float(arr.max()),
    }
    for label, flag in (("occupied", True), ("empty", False)):
        sub = arr[val == flag]
        out[f"residence_{label}_n_runs"] = int(sub.size)
        out[f"residence_{label}_mean"] = float(sub.mean()) if sub.size else float("nan")
        out[f"residence_{label}_max"] = float(sub.max()) if sub.size else float("nan")
    return out


def order_stats(hists) -> dict:
    """Mean and variance of ``k_sigma`` from per-chain histograms, pooled over chains.

    ``Chain.order_histogram`` is ``np.bincount(k, minlength=1)``, so its length is the largest
    ``k_sigma`` that chain reached plus one -- which differs between chains, and between arms, at
    this point (the slow chains sit in different sectors).  The histograms are therefore right-padded
    to a common length before summing; a shorter histogram contributes zero counts above its top,
    which is what "that chain never reached that order" means.
    """
    arrs = [np.asarray(h, dtype=float).ravel() for h in hists]
    width = max(a.size for a in arrs)
    total = np.zeros(width)
    for a in arrs:
        total[: a.size] += a
    n = total.sum()
    if n <= 0:
        return {"order_mean": float("nan"), "order_var": float("nan")}
    k = np.arange(total.size, dtype=float)
    mean = float((k * total).sum() / n)
    var = float(((k - mean) ** 2 * total).sum() / n)
    return {"order_mean": mean, "order_var": var, "order_n": int(n),
            "order_histogram": [float(v / n) for v in total]}


def binning_summary(arrays: dict, name: str) -> dict:
    """``sigma(b)`` on the stored ladder, with the ratios E1 found still rising at the top rung."""
    key_b, key_v = f"binning_blocks_{name}", f"binning_var_{name}"
    if key_b not in arrays:
        return {}
    blocks = np.asarray(arrays[key_b], dtype=int)
    var = np.asarray(arrays[key_v], dtype=float)
    sigma = np.sqrt(var)
    out = {f"sigma_{b}": float(s) for b, s in zip(blocks, sigma)}
    by_block = {int(b): float(s) for b, s in zip(blocks, sigma)}
    for hi, lo in ((512, 256), (256, 128), (128, 64)):
        if hi in by_block and lo in by_block and by_block[lo] > 0:
            out[f"sigma_{hi}_over_{lo}"] = by_block[hi] / by_block[lo]
    out["binning_blocks"] = [int(b) for b in blocks]
    out["binning_sigma"] = [float(s) for s in sigma]
    return out


def arm_diagnostics(loaded: dict) -> dict:
    """Every per-arm, per-observable diagnostic the authorization asks for."""
    payload, arrays = loaded["payload"], loaded["arrays"]
    nch = n_chains(payload)
    t_wall = wall_seconds(payload)
    cpu = payload["provenance"].get("cpu_seconds")
    per_chain = payload["per_chain"]

    rows = {}
    for name in e1.ESTIMATED:
        est = payload["estimates"][name]
        tau = float(est["tau_int"])
        tau_err = float(est.get("tau_int_error", float("nan")))
        n_eff = float(est["n_eff"])
        row = {
            "arm": loaded["arm"],
            "observable": name,
            "value": float(est["value"]),
            "error_jackknife": float(est["error"]),
            "err_tau": float(est["err_tau"]),
            "binning_error": float(est["binning_error"]),
            "tau_int": tau,
            "tau_int_error": tau_err,
            "tau_int_rel_error": tau_err / tau if tau > 0 else float("nan"),
            "n_eff": n_eff,
            "n_samples": int(est["n_samples"]),
            "wall_seconds": t_wall,
            "cpu_seconds": float(cpu) if cpu is not None else None,
            # eta is the primary arm-independent efficiency measure (criteria §3.1).
            "eta_per_second": n_eff / t_wall if t_wall > 0 else float("nan"),
            "eta_per_cpu_second": (n_eff / float(cpu)) if cpu else None,
            "window": int(est["window"]),
            "window_branch": bool(est["window_branch"]),
            "estimator_branch": bool(est["estimator_branch"]),
            "status": str(est["status"]),
            "max_of_two_holds": bool(est["max_of_two_holds"]),
            "err_below_binning": bool(float(est["error"]) < float(est["binning_error"])),
        }
        # Per-chain estimates: the independent-chain comparison.
        ch_vals, ch_errs = [], []
        for i in range(nch):
            ce = per_chain[f"chain{i}"]["estimates"][name]
            ch_vals.append(float(ce["value"]))
            ch_errs.append(float(ce["error"]))
        row["chain_values"] = ch_vals
        row["chain_errors"] = ch_errs
        row["chain_tau_int"] = [float(per_chain[f"chain{i}"]["estimates"][name]["tau_int"])
                                for i in range(nch)]
        row["chain_n_eff"] = [float(per_chain[f"chain{i}"]["estimates"][name]["n_eff"])
                              for i in range(nch)]
        if nch >= 2:
            gap = ch_vals[1] - ch_vals[0]
            comb = float(np.hypot(ch_errs[0], ch_errs[1]))
            row.update({
                "chain0_mean": ch_vals[0], "chain0_error": ch_errs[0],
                "chain1_mean": ch_vals[1], "chain1_error": ch_errs[1],
                "chain_gap": gap, "chain_gap_combined_error": comb,
                "chain_gap_over_error": gap / comb if comb > 0 else float("nan"),
                # Two chains, one difference: dof = 1.  The frozen Observables.chi2_over_chains
                # loops only (n_up, D_occ, M_loc^2, chi_loc); computing it here for every observable
                # closes the gap P6-B found for order_up/order_dn, the two that are flagged 25/25.
                "chain_chi2": (gap / comb) ** 2 if comb > 0 else float("nan"),
                "chain_chi2_dof": 1,
            })
        row.update(order_stats([arrays[f"ch{i}_order_histogram_{SPIN_OF[name]}"]
                                for i in range(nch)])
                   if name in SPIN_OF else {})
        if name in ("order_up", "order_dn"):
            spin = SPIN_OF[name]
            pooled = np.concatenate([arrays[f"ch{i}_k_{spin}"] for i in range(nch)])
            row.update(residence_stats(pooled))
            for i in range(nch):
                rs = residence_stats(arrays[f"ch{i}_k_{spin}"])
                row[f"chain{i}_n_transitions"] = rs["n_transitions"]
                row[f"chain{i}_transitions_per_1000"] = rs["transitions_per_1000"]
                row[f"chain{i}_residence_mean"] = rs["residence_mean"]
                row[f"chain{i}_residence_max"] = rs["residence_max"]
        row.update(binning_summary(arrays, name))
        rows[name] = row

    # Acceptance by move type, pooled over chains (counters are per chain).
    acceptance = {}
    keys = set()
    for i in range(nch):
        keys |= set(per_chain[f"chain{i}"]["acceptance"])
    for key in sorted(keys):
        tot = {"attempted": 0, "proposed": 0, "accepted": 0, "void": 0}
        for i in range(nch):
            d = per_chain[f"chain{i}"]["acceptance"].get(key, {})
            for f in tot:
                tot[f] += int(d.get(f, 0))
        tot["rate"] = tot["accepted"] / tot["proposed"] if tot["proposed"] else float("nan")
        tot["rate_incl_void"] = (tot["accepted"] / tot["attempted"] if tot["attempted"]
                                 else float("nan"))
        # Binomial error on the per-proposal acceptance rate: the denominator is the number of
        # *proposals*, since a void proposal is not a rejection (Chain.acceptance_rates).
        p = tot["rate"]
        tot["rate_binomial_error"] = (math.sqrt(p * (1.0 - p) / tot["proposed"])
                                      if tot["proposed"] and 0.0 <= p <= 1.0 else float("nan"))
        acceptance[key] = tot

    return {
        "arm": loaded["arm"],
        "json": loaded["json"], "npz": loaded["npz"],
        "json_sha256": loaded["json_sha256"], "npz_sha256": loaded["npz_sha256"],
        "n_chains": nch,
        "n_meas_per_chain": n_meas_per_chain(payload),
        "wall_seconds": t_wall,
        "cpu_seconds": float(cpu) if cpu is not None else None,
        "mean_sign": float(payload["estimates"]["mean_sign"]["value"]),
        "n_negative_sign": int(sum(per_chain[f"chain{i}"]["n_negative_sign"] for i in range(nch))),
        "validation": payload["reproduced_record"]["validation"],
        "stored_chi2_over_chains": payload["reproduced_record"]["chi2_over_chains"],
        "derived": payload.get("derived", {}),
        "acceptance": acceptance,
        "rows": rows,
    }


# ---------------------------------------------------------------------------- checks


def check_v2(arms: dict) -> dict:
    """M1's per-proposal acceptance rate agrees between A and C, and the counts scale by ~3."""
    a, c = arms["A"]["acceptance"], arms["C"]["acceptance"]
    rows, checks = {}, {}
    for move in ("insert_remove", "shift"):
        for spin in ("up", "dn"):
            key = f"{move}/{spin}"
            ra, rc = a.get(key), c.get(key)
            if not ra or not rc:
                continue
            diff = rc["rate"] - ra["rate"]
            err = float(np.hypot(ra["rate_binomial_error"], rc["rate_binomial_error"]))
            rows[key] = {
                "rate_A": ra["rate"], "rate_C": rc["rate"], "difference": diff,
                "combined_binomial_error": err,
                "difference_over_error": diff / err if err > 0 else float("nan"),
                "proposed_A": ra["proposed"], "proposed_C": rc["proposed"],
                "proposed_ratio_C_over_A": rc["proposed"] / ra["proposed"] if ra["proposed"] else None,
                "attempted_A": ra["attempted"], "attempted_C": rc["attempted"],
                "attempted_ratio_C_over_A": (rc["attempted"] / ra["attempted"]
                                             if ra["attempted"] else None),
            }
            if move == "insert_remove":
                checks[f"{key}_rate_agrees_within_3sigma"] = abs(diff) <= 3.0 * err
                checks[f"{key}_attempts_scaled_x3"] = (
                    2.8 <= rows[key]["attempted_ratio_C_over_A"] <= 3.2)
    # M2 and M3 must be untouched: their attempt counts should match arm A (same n_meas) except for
    # the M3 draw, which is unchanged, and their rates must not move either.
    for key in ("shift/up", "shift/dn", "complement/up", "complement/dn", "pair_complement/both"):
        if key in rows:
            if key.startswith("shift"):
                checks[f"{key}_attempts_unchanged"] = (
                    abs(rows[key]["attempted_A"] - rows[key]["attempted_C"])
                    <= 0.01 * rows[key]["attempted_A"])
            checks[f"{key}_rate_agrees_within_3sigma"] = (
                abs(rows[key]["difference_over_error"]) <= 3.0)
    return {"check": "V2", "description": "acceptance structure: M1 rate unchanged, M1 attempts x3",
            "rows": rows, "checks": checks, "passed": bool(checks) and all(checks.values())}


def check_v3(arms: dict) -> dict:
    """The physical values are unchanged between A and C, within 3 sigma."""
    rows, checks = {}, {}
    for name in e1.ESTIMATED:
        ra, rc = arms["A"]["rows"][name], arms["C"]["rows"][name]
        diff = rc["value"] - ra["value"]
        err = float(np.hypot(ra["error_jackknife"], rc["error_jackknife"]))
        # The conservative variant: E1 found the stored jackknife can fall below binning_error, so
        # the same comparison is repeated against max(err_tau, binning_error) for each arm.
        cons = max(ra["err_tau"], ra["binning_error"]), max(rc["err_tau"], rc["binning_error"])
        err_cons = float(np.hypot(*cons))
        rows[name] = {
            "value_A": ra["value"], "value_C": rc["value"], "difference": diff,
            "combined_error": err, "difference_over_error": diff / err if err > 0 else float("nan"),
            "combined_error_conservative": err_cons,
            "difference_over_error_conservative": (diff / err_cons if err_cons > 0
                                                   else float("nan")),
        }
        checks[f"{name}_within_3sigma"] = (abs(diff) <= 3.0 * err) if err > 0 else (diff == 0.0)
    return {"check": "V3", "description": "physical distribution preserved (3 sigma, all 8 "
                                          "estimated observables)",
            "rows": rows, "checks": checks, "passed": bool(checks) and all(checks.values())}


def check_v4(arms: dict) -> dict:
    """Solver invariants per arm: sign exactly one, no negative weights, all moves proposing."""
    rows, checks = {}, {}
    for arm, d in arms.items():
        v = d["validation"]
        rows[arm] = {
            "mean_sign": d["mean_sign"],
            "n_negative_sign": d["n_negative_sign"],
            "sign_is_exactly_one": bool(v["sign_is_exactly_one"]),
            "moves_all_proposing": bool(v["moves_all_proposing"]),
            "order_covers_zero": bool(v["order_covers_zero"]),
            "chi2_max_ratio": v["chi2_max_ratio"],
        }
        # sign_is_exactly_one is the hard rule (AGENTS.md): a negative weight is a bug, not physics.
        checks[f"{arm}_sign_exactly_one"] = bool(v["sign_is_exactly_one"])
        checks[f"{arm}_no_negative_weights"] = d["n_negative_sign"] == 0
        checks[f"{arm}_all_moves_proposing"] = bool(v["moves_all_proposing"])
    return {"check": "V4", "description": "solver invariants: <sign> = 1 exactly, no negative "
                                          "weights, every move proposing",
            "rows": rows, "checks": checks, "passed": bool(checks) and all(checks.values())}


def check_v5(arms: dict) -> dict:
    """Arm B's first ``n_meas(A)`` measurements must equal arm A's series bitwise, all channels.

    Arm B shares arm A's seeds and differs only in ``n_meas``; ``Sampler.run`` draws thermalisation
    and the measurement loop from the same substreams in the same order, so the first ``n_meas(A)``
    measurements are the same sweeps of the same chain.  This re-verifies E1's determinism
    independently of A1, and it is also the reason a B-versus-A ratio is *descriptive*: B is nested
    on A, not an independent sample.
    """
    a_arrays, b_arrays = arms["A"]["arrays"], arms["B"]["arrays"]
    n_a = arms["A"]["n_meas_per_chain"]
    nch = arms["A"]["n_chains"]
    rows, checks = {}, {}
    for i in range(nch):
        for name in e1.CHANNELS:
            key = f"ch{i}_{name}"
            sa = np.asarray(a_arrays[key])
            sb = np.asarray(b_arrays[key])
            same = bool(sb.size >= n_a and np.array_equal(sa, sb[:n_a]))
            rows[key] = {
                "n_A": int(sa.size), "n_B": int(sb.size), "n_compared": int(min(sa.size, n_a)),
                "prefix_identical": same,
                "n_differing_in_prefix": int(np.count_nonzero(sa != sb[:n_a]))
                if sb.size >= n_a else None,
            }
            checks[f"{key}_prefix_identical"] = same
    return {"check": "V5", "description": "arm B's first n_meas(A) measurements are bitwise arm A's "
                                          "(B is a strict extension of A's chain, not an "
                                          "independent sample)",
            "n_meas_A": n_a, "rows": rows, "checks": checks,
            "passed": bool(checks) and all(checks.values())}


def classify(arms: dict) -> dict:
    """Apply the classification rule fixed in ``docs/P6_E2_criteria.md`` §5, as written."""
    ratios, checks = {}, {}
    for name in HIGHLIGHTED:
        ra, rc = arms["A"]["rows"][name], arms["C"]["rows"][name]
        eta_a, eta_c = ra["eta_per_second"], rc["eta_per_second"]
        r = eta_c / eta_a if eta_a > 0 else float("nan")
        rel_a = ra["tau_int_rel_error"]
        rel_c = rc["tau_int_rel_error"]
        rel = math.sqrt(rel_a ** 2 + rel_c ** 2) if all(
            isinstance(v, float) and not math.isnan(v) for v in (rel_a, rel_c)) else float("nan")
        sigma_r = abs(r) * rel if not math.isnan(rel) else float("nan")
        ratios[name] = {
            "eta_A": eta_a, "eta_C": eta_c, "r": r,
            "tau_int_A": ra["tau_int"], "tau_int_C": rc["tau_int"],
            "tau_int_A_rel_error": rel_a, "tau_int_C_rel_error": rel_c,
            "sigma_r_over_r": rel, "sigma_r": sigma_r,
            "r_lower_2sigma": r - 2.0 * sigma_r, "r_upper_2sigma": r + 2.0 * sigma_r,
            "tau_int_ratio": rc["tau_int"] / ra["tau_int"] if ra["tau_int"] > 0 else float("nan"),
            "n_eff_A": ra["n_eff"], "n_eff_C": rc["n_eff"],
            "n_eff_ratio": rc["n_eff"] / ra["n_eff"] if ra["n_eff"] > 0 else float("nan"),
        }
        checks[f"{name}_lower_bound_exceeds_1"] = ratios[name]["r_lower_2sigma"] > 1.0
        checks[f"{name}_upper_bound_below_1"] = ratios[name]["r_upper_2sigma"] < 1.0
        checks[f"{name}_upper_bound_below_2"] = ratios[name]["r_upper_2sigma"] < 2.0

    n_improved = sum(checks[f"{n}_lower_bound_exceeds_1"] for n in HIGHLIGHTED)
    n_worse = sum(checks[f"{n}_upper_bound_below_1"] for n in HIGHLIGHTED)
    n_bounded = sum(checks[f"{n}_upper_bound_below_2"] for n in HIGHLIGHTED)

    if n_improved >= 2 and n_worse == 0:
        outcome = "IMPROVED"
    elif n_bounded >= 2:
        outcome = "NO IMPROVEMENT"
    else:
        outcome = "INCONCLUSIVE"
    return {
        "outcome": outcome,
        "basis": {
            "n_highlighted_resolved_above_1": n_improved,
            "n_highlighted_resolved_below_1": n_worse,
            "n_highlighted_upper_bound_below_2": n_bounded,
            "rule": "IMPROVED needs >=2 of 3 with lower 2sigma > 1 and none with upper 2sigma < 1; "
                    "NO IMPROVEMENT needs >=2 of 3 with upper 2sigma < 2; else INCONCLUSIVE",
        },
        "ratios": ratios, "checks": checks,
    }


def descriptive_arm_b(arms: dict) -> dict:
    """Arm B's scaling, descriptive only (criteria §3.3; authorization: not decisive).

    Arm B is nested on arm A (V5), so these ratios compare a chain with itself extended, not two
    independent samples.  They say whether doubling ``N`` doubled ``N_eff`` and left ``eta`` alone --
    the signature of a chain longer than its own correlation time -- or whether ``tau_int`` grew with
    ``N``, which is the signature of the opposite.
    """
    rows = {}
    for name in e1.ESTIMATED:
        ra, rb = arms["A"]["rows"][name], arms["B"]["rows"][name]
        rows[name] = {
            "tau_int_A": ra["tau_int"], "tau_int_B": rb["tau_int"],
            "tau_int_ratio_B_over_A": (rb["tau_int"] / ra["tau_int"] if ra["tau_int"] > 0
                                       else float("nan")),
            "n_eff_A": ra["n_eff"], "n_eff_B": rb["n_eff"],
            "n_eff_ratio_B_over_A": (rb["n_eff"] / ra["n_eff"] if ra["n_eff"] > 0
                                     else float("nan")),
            "eta_A": ra["eta_per_second"], "eta_B": rb["eta_per_second"],
            "eta_ratio_B_over_A": (rb["eta_per_second"] / ra["eta_per_second"]
                                   if ra["eta_per_second"] > 0 else float("nan")),
            "wall_A": ra["wall_seconds"], "wall_B": rb["wall_seconds"],
            "tau_int_rel_error_A": ra["tau_int_rel_error"],
            "tau_int_rel_error_B": rb["tau_int_rel_error"],
        }
    return {
        "description": "arm B (2x n_meas) versus arm A: precision scaling, descriptive only -- B is "
                       "nested on A (see V5), so these are not independent-sample ratios",
        "n_meas_A": arms["A"]["n_meas_per_chain"], "n_meas_B": arms["B"]["n_meas_per_chain"],
        "rows": rows,
    }


# ---------------------------------------------------------------------------- output


def write_csv(path: str, arms: dict, ratios_by_arm: dict) -> int:
    """``docs/P6_E2_arm_comparison.csv``: one row per (arm, observable)."""
    cols = [
        "arm", "observable", "value", "error_jackknife", "err_tau", "binning_error",
        "tau_int", "tau_int_error", "tau_int_rel_error", "n_eff", "n_samples",
        "wall_seconds", "cpu_seconds", "eta_per_second", "eta_per_cpu_second",
        "status", "window", "window_branch", "estimator_branch", "max_of_two_holds",
        "err_below_binning", "n_negative_sign",
        "chain0_mean", "chain0_error", "chain1_mean", "chain1_error",
        "chain_gap", "chain_gap_combined_error", "chain_gap_over_error", "chain_chi2",
        "chain_tau_int", "chain_n_eff",
        "order_mean", "order_var", "order_n",
        "n_transitions", "transitions_per_1000", "poisson_error_per_1000",
        "n_runs", "resident_fraction_occupied", "residence_mean", "residence_median",
        "residence_max", "residence_occupied_mean", "residence_empty_mean",
        "chain0_n_transitions", "chain1_n_transitions",
        "chain0_transitions_per_1000", "chain1_transitions_per_1000",
        "sigma_128", "sigma_256", "sigma_512", "sigma_512_over_256", "sigma_256_over_128",
        "ratio_vs_A_eta", "ratio_vs_A_lower_2sigma", "ratio_vs_A_upper_2sigma",
        "tau_int_ratio_vs_A", "n_eff_ratio_vs_A",
    ]

    def fmt(v):
        if v is None:
            return ""
        if isinstance(v, bool):
            return "true" if v else "false"
        if isinstance(v, float):
            if math.isnan(v):
                return "nan"
            return f"{v:.10g}"
        if isinstance(v, (list, tuple)):
            return "|".join(fmt(x) for x in v)
        return str(v)

    lines = [",".join(cols)]
    for arm in ("A", "B", "C"):
        for name in e1.ESTIMATED:
            row = dict(arms[arm]["rows"][name])
            if arm != "A":
                rat = ratios_by_arm.get(arm, {}).get(name)
                if rat:
                    row["ratio_vs_A_eta"] = rat["r"] if arm == "C" else rat["eta_ratio_B_over_A"]
                    row["ratio_vs_A_lower_2sigma"] = rat.get("r_lower_2sigma")
                    row["ratio_vs_A_upper_2sigma"] = rat.get("r_upper_2sigma")
                    row["tau_int_ratio_vs_A"] = rat.get("tau_int_ratio") or \
                        rat.get("tau_int_ratio_B_over_A")
                    row["n_eff_ratio_vs_A"] = rat.get("n_eff_ratio") or \
                        rat.get("n_eff_ratio_B_over_A")
            lines.append(",".join(fmt(row.get(c)) for c in cols))
    with open(path, "w", encoding="utf-8") as fh:
        fh.write("\n".join(lines) + "\n")
    return len(lines) - 1


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--results", default=os.path.join(_ROOT, "results"))
    ap.add_argument("--out", default=os.path.join(_ROOT, "docs"))
    ap.add_argument("--safe", default="x1_y6")
    args = ap.parse_args(argv)

    loaded = {arm: load_arm(arm, args.safe, args.results) for arm in ("A", "B", "C")}
    arms = {arm: arm_diagnostics(loaded[arm]) for arm in ("A", "B", "C")}
    for arm in ("A", "B", "C"):
        arms[arm]["arrays"] = loaded[arm]["arrays"]
        arms[arm]["payload"] = loaded[arm]["payload"]

    v2, v3, v4 = check_v2(arms), check_v3(arms), check_v4(arms)
    v5 = check_v5(arms)
    kernel_path = os.path.join(args.out, "P6_E2_kernel_verification.json")
    v1 = None
    if os.path.exists(kernel_path):
        with open(kernel_path, "r", encoding="utf-8") as fh:
            v1 = json.load(fh)
    cls = classify(arms)
    arm_b = descriptive_arm_b(arms)

    print(f"E2 analysis at {args.safe}")
    for arm in ("A", "B", "C"):
        d = arms[arm]
        print(f"  arm {arm}: n_meas={d['n_meas_per_chain']} wall={d['wall_seconds']:.1f}s "
              f"cpu={d['cpu_seconds']}  eta(order_dn)={d['rows']['order_dn']['eta_per_second']:.4g}/s")
    print("  V1 kernel verification : "
          f"{'PASS' if v1 and v1['passed'] else 'FAIL'}"
          + ("" if v1 else "  (docs/P6_E2_kernel_verification.json missing)"))
    for v in (v2, v3, v4, v5):
        n_fail = sum(1 for ok in v["checks"].values() if not ok)
        print(f"  {v['check']}: {'PASS' if v['passed'] else 'FAIL'}  "
              f"({len(v['checks']) - n_fail}/{len(v['checks'])} sub-checks)")
    print(f"  classification on {HIGHLIGHTED}: {cls['outcome']}")
    for name in HIGHLIGHTED:
        r = cls["ratios"][name]
        print(f"    {name:<9} r = {r['r']:.4f}  2sigma [{r['r_lower_2sigma']:.4f}, "
              f"{r['r_upper_2sigma']:.4f}]  tau {r['tau_int_A']:.1f} -> {r['tau_int_C']:.1f}")
    for name in ("order_up", "order_dn"):
        a, c = arms["A"]["rows"][name], arms["C"]["rows"][name]
        print(f"    {name} transitions/1000: A={a['transitions_per_1000']:.3f} "
              f"C={c['transitions_per_1000']:.3f}")

    csv_path = os.path.join(args.out, "P6_E2_arm_comparison.csv")
    n_rows = write_csv(csv_path, arms, {"B": arm_b["rows"], "C": cls["ratios"]})
    print(f"  wrote {e1.rel_to_root(csv_path)} ({n_rows} rows)")

    summary = e1.plain({
        "experiment": "P6-C/E2",
        "safe_key": args.safe,
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "criteria": "docs/P6_E2_criteria.md (written before the runs)",
        "point": arms["A"]["payload"]["params"],
        "inputs": {arm: {k: arms[arm][k] for k in
                         ("json", "npz", "json_sha256", "npz_sha256")} for arm in ("A", "B", "C")},
        "arms": {arm: {"n_chains": arms[arm]["n_chains"],
                       "n_meas_per_chain": arms[arm]["n_meas_per_chain"],
                       "wall_seconds": arms[arm]["wall_seconds"],
                       "cpu_seconds": arms[arm]["cpu_seconds"],
                       "mean_sign": arms[arm]["mean_sign"],
                       "n_negative_sign": arms[arm]["n_negative_sign"],
                       "acceptance": arms[arm]["acceptance"],
                       "validation": arms[arm]["validation"],
                       "stored_chi2_over_chains": arms[arm]["stored_chi2_over_chains"],
                       "derived": arms[arm]["derived"]}
               for arm in ("A", "B", "C")},
        "checks": {"V1": v1, "V2": v2, "V3": v3, "V4": v4, "V5": v5},
        "classification": cls,
        "arm_b_descriptive": arm_b,
        "rows": {arm: arms[arm]["rows"] for arm in ("A", "B", "C")},
    })
    sum_path = os.path.join(args.results, "p6_e2_summary.json")
    with open(sum_path, "w", encoding="utf-8") as fh:
        json.dump(summary, fh, indent=2, sort_keys=True)
    print(f"  wrote {e1.rel_to_root(sum_path)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
