"""P6-C / E2-F, Task 3 -- the predeclared statistical comparison of arm C against arm D.

No sampling.  Every number here comes from stored artifacts plus the exact-diagonalisation oracle,
and the classification is the one fixed in ``docs/P6_E2F_criteria.md`` §5 before arm D was run.

Two things this module is careful about
---------------------------------------
**Timing is a measurement, not a payload field.**  `p6_e2_analyze.arm_diagnostics` computes
`eta_per_second` from the wall time *recorded inside each payload*, which for arm C is E2's
190.38 s from an E2 process under E2's load and for arm D is this session's.  Dividing one by the
other would compare two machines' afternoons, not two protocols.  The ratio is therefore formed
from timings measured in this session and passed in explicitly, with both timing choices of
criteria §3.2 evaluated (`--t-c-cold` / `--t-c-warm`).

**The rule is E2's, relabelled.**  Criteria §5 reuses E2's thresholds verbatim precisely so the two
classifications are commensurable, so `classify_pair` below is `p6_e2_analyze.classify` with the arm
names made arguments.  It is a separate function rather than a call to that one because E2's version
hardcodes the (A, C) pair; the arithmetic and the outcome labels are identical.

Usage
-----
    python tools/p6_e2f_compare.py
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
import p6_e2_analyze as an  # noqa: E402
from p6_e2f_arm_d import register_arm_d  # noqa: E402
from p6_e2_ed_oracle import E2 as ED_POINT, ed_observables, p4_validation  # noqa: E402
from small_bath_ed import flat_band_discretisation  # noqa: E402

__all__ = ["classify_pair", "p5_distribution", "spin_symmetry", "full_sector_flux", "main"]

SAFE = "x1_y6"
ARMS = ("A", "C", "D")
HIGHLIGHTED = ("order_up", "order_dn", "chi_loc")


# ---------------------------------------------------------------------------- the rule


def classify_pair(rows_c: dict, rows_d: dict, t_c: float, t_d: float) -> dict:
    """Criteria §5, on `r = eta_D / eta_C`, with `eta = N_eff / t` and `N` identical by design.

    `N_eff = N/(2 tau)` and `N` is the same 16000 x 2 for both arms, so
    `r = (tau_C t_C) / (tau_D t_D)` and `sigma_r/r` is the quadrature of the two `tau` relative
    errors, the wall times being taken as exact -- E2's convention (criteria §3.2), kept so the
    two experiments' ratios mean the same thing.
    """
    ratios, checks = {}, {}
    for name in HIGHLIGHTED:
        rc, rd = rows_c[name], rows_d[name]
        tau_c, tau_d = rc["tau_int"], rd["tau_int"]
        rel_c, rel_d = rc["tau_int_rel_error"], rd["tau_int_rel_error"]
        r = (tau_c / tau_d) * (t_c / t_d)
        rel = (math.sqrt(rel_c ** 2 + rel_d ** 2)
               if all(isinstance(v, float) and not math.isnan(v) for v in (rel_c, rel_d))
               else float("nan"))
        sigma_r = abs(r) * rel if not math.isnan(rel) else float("nan")
        ratios[name] = {
            "tau_int_C": tau_c, "tau_int_D": tau_d,
            "tau_int_rel_error_C": rel_c, "tau_int_rel_error_D": rel_d,
            "n_eff_C": rc["n_eff"], "n_eff_D": rd["n_eff"],
            "n_eff_ratio": rd["n_eff"] / rc["n_eff"] if rc["n_eff"] else float("nan"),
            "tau_int_ratio_D_over_C": tau_d / tau_c if tau_c else float("nan"),
            "t_C": t_c, "t_D": t_d, "t_ratio_D_over_C": t_d / t_c if t_c else float("nan"),
            "r": r, "sigma_r": sigma_r, "sigma_r_over_r": rel,
            "r_lower_2sigma": r - 2.0 * sigma_r, "r_upper_2sigma": r + 2.0 * sigma_r,
        }
        checks[f"{name}_lower_bound_exceeds_1"] = bool(ratios[name]["r_lower_2sigma"] > 1.0)
        checks[f"{name}_upper_bound_below_1"] = bool(ratios[name]["r_upper_2sigma"] < 1.0)
        checks[f"{name}_upper_bound_below_2"] = bool(ratios[name]["r_upper_2sigma"] < 2.0)

    n_improved = sum(checks[f"{n}_lower_bound_exceeds_1"] for n in HIGHLIGHTED)
    n_worse = sum(checks[f"{n}_upper_bound_below_1"] for n in HIGHLIGHTED)
    n_bounded = sum(checks[f"{n}_upper_bound_below_2"] for n in HIGHLIGHTED)
    if n_improved >= 2 and n_worse == 0:
        outcome = "IMPROVED"
    elif n_bounded >= 2:
        outcome = "NO IMPROVEMENT"
    else:
        outcome = "INCONCLUSIVE"
    return {"outcome": outcome,
            "basis": {"n_highlighted_resolved_above_1": n_improved,
                      "n_highlighted_resolved_below_1": n_worse,
                      "n_highlighted_upper_bound_below_2": n_bounded,
                      "rule": ("IMPROVED needs >=2 of 3 with lower 2sigma > 1 and none with "
                               "upper 2sigma < 1; NO IMPROVEMENT needs >=2 of 3 with upper "
                               "2sigma < 2; else INCONCLUSIVE  (E2's rule, arms relabelled)")},
            "ratios": ratios, "checks": checks}


# ---------------------------------------------------------------------------- preconditions


def p5_distribution(rows_c: dict, rows_d: dict) -> dict:
    """Criteria §4 P5: the physical distribution is preserved, 3 sigma on all eight observables.

    Same arithmetic as E2's V3, with the conservative repeat against `max(err_tau, binning_error)`
    that E1's finding about the stored jackknife motivated.  A failure is BLOCKED, not a physical
    statement: the kernel argument in criteria §2.2 proves the target cannot move under a correct
    implementation, so a resolved shift means an implementation error or an unconverged chain.
    """
    rows, checks = {}, {}
    for name in e1.ESTIMATED:
        rc, rd = rows_c[name], rows_d[name]
        diff = rd["value"] - rc["value"]
        err = float(np.hypot(rc["error_jackknife"], rd["error_jackknife"]))
        cons = (max(rc["err_tau"], rc["binning_error"]), max(rd["err_tau"], rd["binning_error"]))
        err_cons = float(np.hypot(*cons))
        rows[name] = {
            "value_C": rc["value"], "value_D": rd["value"], "difference": diff,
            "combined_error": err,
            "difference_over_error": diff / err if err > 0 else float("nan"),
            "difference_over_error_conservative": diff / err_cons if err_cons > 0 else float("nan"),
        }
        checks[f"{name}_within_3sigma"] = bool(abs(diff) <= 3.0 * err) if err > 0 else diff == 0.0
    critical = ("n_up", "n_dn", "D_occ", "M_loc^2", "chi_loc")
    return {"check": "P5", "rows": rows, "checks": checks,
            "critical_failures": [n for n in critical if not checks[f"{n}_within_3sigma"]],
            "passed": bool(checks) and all(checks.values())}


def spin_symmetry(rows: dict, name_up: str = "n_up", name_dn: str = "n_dn") -> dict:
    """Criteria §3.7: `E[n_up] = E[n_dn]` exactly, per chain and pooled.

    The model at (1, 6) has no field and no spin-dependent parameter, and the ED oracle returns
    `n_up == n_dn` to 13 digits, so this is an exact symmetry and any resolved violation is a
    sampling failure -- not a physical asymmetry.  (The point is *not* particle-hole symmetric;
    that is `x = 0.5`, and `n_sigma != 0.5` is expected here.)
    """
    ru, rd = rows[name_up], rows[name_dn]
    out = {"pooled": {
        "n_up": ru["value"], "n_dn": rd["value"],
        "error_up": ru["error_jackknife"], "error_dn": rd["error_jackknife"],
        "z": ((ru["value"] - rd["value"])
              / float(np.hypot(ru["error_jackknife"], rd["error_jackknife"]))
              if (ru["error_jackknife"] and rd["error_jackknife"]) else float("nan")),
    }, "per_chain": {}}
    for i, (vu, vd, eu, ed) in enumerate(zip(ru.get("chain_values", []), rd.get("chain_values", []),
                                             ru.get("chain_errors", []), rd.get("chain_errors", []))):
        out["per_chain"][f"chain{i}"] = {
            "n_up": vu, "n_dn": vd, "error_up": eu, "error_dn": ed,
            "z": (vu - vd) / float(np.hypot(eu, ed)) if (eu and ed) else float("nan"),
        }
    worst = max([abs(out["pooled"]["z"])] + [abs(v["z"]) for v in out["per_chain"].values()])
    out["worst_abs_z"] = float(worst)
    out["within_3sigma"] = bool(worst <= 3.0)
    return out


def full_sector_flux(arrays: dict, nch: int, spin: str, beta: float) -> dict:
    """Criteria §3.4: the mechanism axis -- how often the fully occupied sector is left, and for how
    long it is held.

    `full` is `k_sigma = 0` with `l_sigma = beta`, which `SpinConfig.total_length` returns exactly
    (it is `beta` for `full` and `0.0` for `empty`, never anything between), so `k == 0 and l > 0`
    identifies it without a tolerance.  These are counts of a rare event, so the error quoted is
    Poisson and not a `tau_int` error -- a `tau_int`-based error on a count of 5 would be circular.
    """
    out = {"per_chain": {}}
    tot_exit = tot_enter = tot_full = 0
    runs_all = []
    for i in range(nch):
        k = np.asarray(arrays[f"ch{i}_k_{spin}"], dtype=np.int64)
        l = np.asarray(arrays[f"ch{i}_l_{spin}"], dtype=float)
        full = (k == 0) & (l > 0.0)
        leave = int(np.count_nonzero(full[:-1] & ~full[1:]))
        enter = int(np.count_nonzero(~full[:-1] & full[1:]))
        ends = np.flatnonzero(np.diff(full.astype(np.int8)) != 0) + 1
        starts = np.concatenate([[0], ends])
        stops = np.concatenate([ends, [k.size]])
        runs = [int(b - a) for a, b in zip(starts, stops) if full[a]]
        out["per_chain"][f"chain{i}"] = {
            "n_full_measurements": int(np.count_nonzero(full)),
            "fraction_full": float(np.count_nonzero(full) / k.size),
            "leave": leave, "enter": enter, "n_runs": len(runs),
            "mean_residence": float(np.mean(runs)) if runs else None,
            "max_residence": int(max(runs)) if runs else None,
        }
        tot_exit += leave
        tot_enter += enter
        tot_full += int(np.count_nonzero(full))
        runs_all += runs
    out["pooled"] = {
        "leave": tot_exit, "enter": tot_enter, "n_full_measurements": tot_full,
        "n_runs": len(runs_all),
        "mean_residence": float(np.mean(runs_all)) if runs_all else None,
        "median_residence": float(np.median(runs_all)) if runs_all else None,
        "max_residence": int(max(runs_all)) if runs_all else None,
        "leave_poisson_error": math.sqrt(tot_exit) if tot_exit else 0.0,
        "fraction_full": float(tot_full / (beta and np.asarray(
            arrays[f"ch0_k_{spin}"]).size * nch)) if nch else None,
    }
    return out


def mechanism_verdict(flux_c: dict, flux_d: dict, spin: str) -> dict:
    """Criteria §3.4: both directional predictions, each at 2 sigma on the Poisson error."""
    ec, ed = flux_c["pooled"]["leave"], flux_d["pooled"]["leave"]
    err = math.sqrt(ec + ed) if (ec + ed) else 0.0
    z_exit = (ed - ec) / err if err else float("nan")
    mc, md = flux_c["pooled"]["mean_residence"], flux_d["pooled"]["mean_residence"]
    # The residence times are means of a skewed run-length distribution, so the comparison is
    # reported as a ratio with the run counts as the only honest error scale available: with
    # single-digit run counts no interval on a mean residence is meaningfully calibrated, and
    # saying so is better than quoting one.
    return {
        "spin": spin,
        "leave_C": ec, "leave_D": ed, "z_exit": z_exit,
        "exit_increases": bool(z_exit >= 2.0),
        "mean_residence_C": mc, "mean_residence_D": md,
        "residence_ratio_D_over_C": (md / mc) if (mc and md) else None,
        "residence_decreases": bool(mc is not None and md is not None and md < mc),
        "n_runs_C": flux_c["pooled"]["n_runs"], "n_runs_D": flux_d["pooled"]["n_runs"],
        "low_power_warning": bool(min(flux_c["pooled"]["n_runs"], flux_d["pooled"]["n_runs"]) < 5),
    }


# ---------------------------------------------------------------------------- ED oracle


def ed_pulls(arms: dict) -> dict:
    """The exact-diagonalisation oracle, as a diagnostic (criteria §3.5, §7).

    The P4 driver check runs first: if the ED code does not reproduce the accepted P4 oracle column
    to 1e-9, no pull is reported.  Agreement is *not* treated as proof of convergence -- the chain
    samples an O(h) lattice measure and the oracle is the continuum, so the O(h) gap puts a floor of
    a few percent on how well any chain can match, and a chain can agree by accident.
    """
    val = p4_validation()
    if not val["all_reproduced"]:
        return {"status": "STOP: the ED driver does not reproduce the accepted P4 oracle",
                "p4_driver_validation": val}
    eps_k, v_k = flat_band_discretisation(ED_POINT["D"], ED_POINT["gamma"], ED_POINT["n_bath"])
    ed = ed_observables(ED_POINT["beta"], ED_POINT["eps_d"], ED_POINT["U"], eps_k, v_k)
    out = {"status": "ok", "p4_driver_validation_all_reproduced": True, "ed": ed, "pulls": {}}
    for name in ("n_up", "n_dn", "D_occ", "M_loc^2", "chi_loc"):
        row = {"ed": ed[name]}
        for arm in ARMS:
            r = arms[arm]["rows"][name]
            err = r["error_jackknife"]
            row[arm] = {"value": r["value"], "error": err,
                        "pull": (r["value"] - ed[name]) / err if err else float("nan")}
        out["pulls"][name] = row
    out["caveat"] = ("diagnostic only: the lattice-versus-continuum O(h) gap is a few percent, so "
                     "the oracle discriminates differences far larger than that and cannot resolve "
                     "smaller ones; it also cannot certify that a chain has converged")
    return out


# ---------------------------------------------------------------------------- driver


def binning_stability(arrays: dict, name: str) -> dict:
    """Criteria §3.5: the error estimate's plateau, reported and not classified."""
    blocks = np.asarray(arrays[f"binning_blocks_{name}"], dtype=float)
    sig = np.sqrt(np.asarray(arrays[f"binning_var_{name}"], dtype=float))
    sig = np.where(sig > 0, sig, np.nan)
    tail = sig[blocks >= 128]
    return {
        "blocks": [int(b) for b in blocks],
        "sigma": [None if not np.isfinite(v) else float(v) for v in sig],
        "sigma_ratio_512_over_1": (float(sig[-1] / sig[0])
                                   if np.isfinite(sig[0]) and np.isfinite(sig[-1]) and sig[0] else None),
        "max_relative_drift_over_tail": (float(np.nanmax(np.abs(np.diff(tail)) / tail[:-1]))
                                         if np.count_nonzero(np.isfinite(tail)) >= 2 else None),
    }


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--results", default=os.path.join(_ROOT, "results"))
    ap.add_argument("--out", default=os.path.join(_ROOT, "docs"))
    ap.add_argument("--t-c-cold", type=float, default=60.9,
                    help="arm C wall seconds, first pass in its process (least favourable to D)")
    ap.add_argument("--t-c-warm", type=float, default=65.4,
                    help="arm C wall seconds, second pass in its process (like-for-like with D)")
    args = ap.parse_args(argv)
    register_arm_d()

    loaded = {arm: an.load_arm(arm, SAFE, args.results) for arm in ARMS}
    arms = {arm: an.arm_diagnostics(loaded[arm]) for arm in ARMS}
    rows = {arm: arms[arm]["rows"] for arm in ARMS}

    manifest_path = os.path.join(args.results, "p6_e2f_armD_manifest.json")
    manifest = json.load(open(manifest_path, encoding="utf-8"))
    t_d = float(manifest["arm_d"]["wall_seconds"])
    t_c_cold, t_c_warm = args.t_c_cold, args.t_c_warm
    beta = float(loaded["A"]["payload"]["params"]["beta"])

    payload = {
        "experiment": "P6-C/E2-F", "task": 3,
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "criteria": "docs/P6_E2F_criteria.md (written before arm D was run)",
        "note": "no sampling: stored artifacts plus the exact-diagonalisation oracle",
        "inputs": {arm: {"json_sha256": loaded[arm]["json_sha256"],
                         "npz_sha256": loaded[arm]["npz_sha256"]} for arm in ARMS},
        "timing": {"t_C_cold": t_c_cold, "t_C_warm": t_c_warm, "t_D": t_d,
                   "t_C_source": "instrumentation run, both passes (results/p6_e2f_instrument.json)",
                   "t_D_source": "results/p6_e2f_armD_manifest.json"},
    }

    print("=" * 78)
    print("P6-C/E2-F  Task 3 — arm C vs arm D, predeclared criteria, no sampling")
    print("=" * 78)

    # ------------------------------------------------------------------ preconditions
    print("\n[preconditions]")
    ver = json.load(open(os.path.join(args.results, "p6_e2f_verify.json"), encoding="utf-8"))
    p1 = {"verdict": ver.get("verdict"), "all_bitwise": bool(ver.get("bitwise_verification",
                                                                     {}).get("all_bitwise", False))}
    payload["P1_verification"] = p1
    print(f"  P1 exact kernel verification: {p1['verdict']}")

    p3 = {}
    for arm in ARMS:
        p3[arm] = {"mean_sign": arms[arm]["mean_sign"], "n_negative_sign": arms[arm]["n_negative_sign"]}
    payload["P3_solver_invariants"] = p3
    print("  P3 sign: " + "  ".join(
        f"{a}: <sign>={v['mean_sign']:.6f} n_neg={v['n_negative_sign']}" for a, v in p3.items()))

    # P4: M4 must actually fire, on both chains, or the comparison is vacuous.
    acc_d = arms["D"]["acceptance"]
    m4_keys = sorted(k for k in acc_d if "split_merge" in k)
    p4 = {"m4_keys": m4_keys, "by_move": {k: acc_d[k] for k in m4_keys}}
    m4_accepted = sum(acc_d[k]["accepted"] for k in m4_keys)
    m4_proposed = sum(acc_d[k]["proposed"] for k in m4_keys)
    p4.update({"accepted_total": m4_accepted, "proposed_total": m4_proposed,
               "valid_rate": (m4_proposed / sum(acc_d[k]["attempted"] for k in m4_keys)
                              if m4_keys else 0.0),
               "passed": bool(m4_accepted > 0 and m4_proposed > 0)})
    payload["P4_m4_fires"] = p4
    print(f"  P4 M4 fires: {p4['passed']}  (proposed {m4_proposed}, accepted {m4_accepted}, "
          f"valid rate {p4['valid_rate']:.4f})")
    for k in m4_keys:
        print(f"      {k:<26} attempted={acc_d[k]['attempted']:>7} proposed={acc_d[k]['proposed']:>7}"
              f" accepted={acc_d[k]['accepted']:>7} rate={acc_d[k]['rate']:.4f}")

    p5 = p5_distribution(rows["C"], rows["D"])
    payload["P5_distribution"] = p5
    print(f"  P5 distribution preserved: {p5['passed']}"
          + (f"  critical failures: {p5['critical_failures']}" if not p5["passed"] else ""))

    # ------------------------------------------------------------------ classification
    print("\n[efficiency: eta = N_eff / sampler second, r = eta_D / eta_C]")
    payload["classification_warm"] = classify_pair(rows["C"], rows["D"], t_c_warm, t_d)
    payload["classification_cold"] = classify_pair(rows["C"], rows["D"], t_c_cold, t_d)
    for k, cl in (("warm", payload["classification_warm"]), ("cold", payload["classification_cold"])):
        print(f"  --- timing choice: {k} (t_C="
              f"{t_c_warm if k == 'warm' else t_c_cold:.1f} s, t_D={t_d:.1f} s)")
        for name in HIGHLIGHTED:
            r = cl["ratios"][name]
            print(f"      {name:<9} tau {r['tau_int_C']:8.1f} -> {r['tau_int_D']:8.1f}  "
                  f"N_eff {r['n_eff_C']:7.1f} -> {r['n_eff_D']:7.1f}  "
                  f"r = {r['r']:.3f} [{r['r_lower_2sigma']:.3f}, {r['r_upper_2sigma']:.3f}]")
        print(f"      outcome: {cl['outcome']}  ({cl['basis']})")

    # The mechanism axis is evaluated on the timing-free quantity: it is a statement about the
    # chain's trajectory, not about cost, so it is robust to the wall-clock question above.
    flux = {}
    for arm in ARMS:
        arrays, nch = loaded[arm]["arrays"], an.n_chains(loaded[arm]["payload"])
        flux[arm] = {spin: full_sector_flux(arrays, nch, spin, beta) for spin in ("up", "dn")}
    payload["mechanism"] = {spin: mechanism_verdict(flux["C"][spin], flux["D"][spin], spin)
                            for spin in ("up", "dn")}
    payload["mechanism"]["full_flux"] = flux
    print("\n[mechanism axis: the full sector's exit rate and residence]")
    for spin in ("up", "dn"):
        m = payload["mechanism"][spin]
        print(f"  {spin}: leave C={m['leave_C']} D={m['leave_D']} (z={m['z_exit']:+.2f}) "
              f"residence C={m['mean_residence_C']} D={m['mean_residence_D']} "
              f"runs C={m['n_runs_C']} D={m['n_runs_D']}"
              + ("  LOW POWER" if m["low_power_warning"] else ""))

    # ------------------------------------------------------------------ diagnostics
    print("\n[diagnostics]")
    payload["spin_symmetry"] = {arm: spin_symmetry(rows[arm]) for arm in ARMS}
    for arm in ARMS:
        s = payload["spin_symmetry"][arm]
        print(f"  spin symmetry {arm}: pooled z={s['pooled']['z']:+.2f} "
              f"worst |z|={s['worst_abs_z']:.2f} within3sigma={s['within_3sigma']}")

    payload["chain_agreement"] = {}
    for arm in ARMS:
        bad = []
        for name in e1.ESTIMATED:
            if name == "mean_sign":
                continue
            z = rows[arm][name].get("chain_gap_over_error")
            payload["chain_agreement"].setdefault(arm, {})[name] = z
            if z is not None and abs(z) > 3.0:
                bad.append(name)
        print(f"  chain agreement {arm}: |z|>3 on {bad if bad else 'none'}")

    payload["ed_oracle"] = ed_pulls(arms)
    if payload["ed_oracle"]["status"] == "ok":
        print("\n  ED oracle pulls  (positive = chain above the exact value)")
        print(f"    {'observable':<10}{'ED':>11}{'arm A':>18}{'arm C':>18}{'arm D':>18}")
        for name, row in payload["ed_oracle"]["pulls"].items():
            cells = "".join(f"{row[a]['value']:>11.6f}{row[a]['pull']:>+7.2f}"
                            for a in ARMS)
            print(f"    {name:<10}{row['ed']:>11.6f}{cells}")
    else:
        print(f"  ED oracle: {payload['ed_oracle']['status']}")

    payload["binning"] = {arm: {name: binning_stability(loaded[arm]["arrays"], name)
                                for name in ("n_up", "n_dn", "D_occ", "M_loc^2", "chi_loc",
                                             "order_up", "order_dn")} for arm in ARMS}

    # ------------------------------------------------------------------ write
    out_json = os.path.join(args.results, "p6_e2f_comparison.json")
    with open(out_json, "w", encoding="utf-8") as fh:
        json.dump(e1.plain(payload), fh, indent=2, sort_keys=True)
    print(f"\nwrote {e1.rel_to_root(out_json)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
