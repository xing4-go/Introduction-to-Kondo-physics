"""P6-I -- analysis of the stored section-4 and section-5 artifacts against the frozen S1-S6.

Reads only artifacts that already exist on disk and writes one JSON.  No sampling, no kernel
access, so a diagnostic bug here cannot cost sampler wall-clock (the P6-G lesson).

Inputs
------
results/p6i_return_time.json            section 4 (parts A, B, C) + the frozen-law chi-square
results/p6i_return_time_ntau128.npz     the raw part-A/A-B/C trajectories
results/p6i_s3_structural.json          section 5 S3 deterministic enumeration
results/p6h_arm_e_ntau128.npz           the Arm E production archive C2 was evaluated on
results/p6g_ladder_armD_ntau128.npz     the accepted Arm D reference
results/p6h_comparison.json             C1-C7 as frozen, for S1/S2/S5/S6's inputs

Applies `docs/P6_I_revised_criteria.md` **as frozen**, including S5 verbatim from C2.A5.  It
reports what the frozen rules return; it does not choose a reading that suits the outcome.

Usage
-----
    python tools/p6i_s4_analysis.py
"""

from __future__ import annotations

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

from p6i_return_time import N_REP, N_SWEEPS_A, N_SWEEPS_BC, sector_series  # noqa: E402

__all__ = ["main"]

RESULTS = os.path.join(_ROOT, "results")
RT_JSON = os.path.join(RESULTS, "p6i_return_time.json")
RT_NPZ = os.path.join(RESULTS, "p6i_return_time_ntau128.npz")
S3_JSON = os.path.join(RESULTS, "p6i_s3_structural.json")
ARME_NPZ = os.path.join(RESULTS, "p6h_arm_e_ntau128.npz")
ARMD_NPZ = os.path.join(RESULTS, "p6g_ladder_armD_ntau128.npz")
COMPARE = os.path.join(RESULTS, "p6h_comparison.json")

CH = ("ch0", "ch1")
SPINS = ("up", "dn")

#: S5's reference, read from the frozen P6-H record rather than recomputed.
PART_C_BAR = 0.25          # docs/P6_I_revised_criteria.md section 4.3
S4_HALF_BAR = 0.50         # ... section 3 S4, third FAIL condition


def chi2_sf_even(x: float, dof: int) -> float:
    """Survival function of chi-square with even ``dof`` (exact, no scipy)."""
    if dof % 2:
        raise ValueError("even dof only")
    m, term, total = dof // 2, 1.0, 1.0
    for i in range(1, m):
        term *= x / (2.0 * i)
        total += term
    return float(math.exp(-x / 2.0) * total)


def binomial_ci(k: int, n: int, z: float = 1.959963984540054) -> tuple:
    """Wilson score interval -- reported alongside every proportion used for a bar."""
    if n == 0:
        return None, None
    p = k / n
    d = 1.0 + z * z / n
    centre = (p + z * z / (2 * n)) / d
    half = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return max(0.0, centre - half), min(1.0, centre + half)


def part_b_against_law(observed: dict, n_rep: int, p: float, kmax: int = 4) -> dict:
    """Chi-square of the part-B exit-time histogram against ``Geometric(p)``."""
    exp, obs = {}, {}
    for k in range(1, kmax + 1):
        exp[str(k)] = n_rep * p * (1 - p) ** (k - 1)
        obs[str(k)] = int(observed.get(str(k), 0))
    exp["tail"] = n_rep * (1 - p) ** kmax
    obs["tail"] = int(sum(v for k, v in observed.items() if int(k) > kmax))
    chi2 = sum((obs[k] - exp[k]) ** 2 / exp[k] for k in exp if exp[k] > 0)
    return {"p": p, "expected_counts": exp, "observed_counts": obs, "chi2": chi2, "dof": kmax,
            "chi2_sf": chi2_sf_even(chi2, kmax)}


def main() -> int:
    rt = json.load(open(RT_JSON))
    s3 = json.load(open(S3_JSON))
    cmp_ = json.load(open(COMPARE))
    npz = np.load(RT_NPZ)
    out: dict = {
        "experiment": "P6-I",
        "section": "analysis of sections 4 and 5 against the frozen S1-S6",
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "inputs": [os.path.relpath(p, _ROOT) for p in
                   (RT_JSON, RT_NPZ, S3_JSON, ARME_NPZ, ARMD_NPZ, COMPARE)],
        "sampling_performed": False,
        "criteria_applied": "docs/P6_I_revised_criteria.md, as frozen, S5 verbatim from C2.A5",
    }

    # ------------------------------------------------------------------ part A, in detail
    ku, kd = npz["a_k_up"], npz["a_k_dn"]
    lu, ld = npz["a_l_up"], npz["a_l_dn"]
    sec = sector_series(ku, kd, lu, ld)
    corner = np.isin(sec, ["FF", "FE", "EF", "EE"])
    any_k0 = (ku == 0) | (kd == 0)
    last_corner = int(np.flatnonzero(corner)[-1]) if corner.any() else None
    ff_idx = np.flatnonzero(sec == "FF")
    part_a = {
        "n_sweeps": int(sec.size),
        "first_exit_sweep": int(np.flatnonzero(sec != "FF")[0]) if (sec != "FF").any() else None,
        "joint_full_sweeps": [int(i) for i in ff_idx],
        "joint_full_residence_runs": [int(x) for x in rt["part_a"]["residence_runs_joint_full"]],
        "last_sweep_in_any_joint_k0_state": last_corner,
        "last_sweep_with_either_spin_k0": int(np.flatnonzero(any_k0)[-1]),
        "sweeps_after_the_last_joint_k0_state": int(sec.size - 1 - last_corner),
        "joint_full_after_the_opening_excursion": int(np.sum(np.flatnonzero(sec == "FF")
                                                             > last_corner)),
        "sector_counts": rt["part_a"]["sector_counts"],
        "interpretation": (
            "Every joint k = 0 sweep lies at or before the end of a single opening excursion; "
            "after it the chain records no joint k = 0 state at all.  The two 're-entries' are "
            "therefore returns *inside* one correlated excursion, not equilibrium returns, and "
            "the 1989+ clean sweeps that follow are consistent with the section-3 equilibrium "
            "prediction of ~2e-4 expected joint-full sweeps in that window."),
    }
    out["part_a"] = part_a
    print(f"part A: joint-full at sweeps {part_a['joint_full_sweeps']}, last joint k=0 state at "
          f"sweep {last_corner}, {part_a['sweeps_after_the_last_joint_k0_state']} clean sweeps after")

    # ------------------------------------------------------------------ part B, both laws
    obs_hist = rt["part_b"]["observed_histogram"]
    frozen = dict(rt["part_b_geometric_test"])
    frozen["chi2_sf"] = chi2_sf_even(frozen["chi2"], frozen["dof"])
    p_exact = float(s3["exact_one_sweep_law"]["FF"]["exit_probability_full_sweep"])
    corrected = part_b_against_law(obs_hist, N_REP, p_exact)
    n1 = int(obs_hist.get("1", 0))
    se_p1_frozen = math.sqrt((2 / 3) * (1 / 3) / N_REP)
    se_p1_exact = math.sqrt(p_exact * (1 - p_exact) / N_REP)
    out["part_b"] = {
        "observed_mean_exit": rt["part_b"]["observed_mean"],
        "observed_histogram": obs_hist,
        "observed_P_exit_on_sweep_1": n1 / N_REP,
        "n_exited": rt["part_b"]["n_observed"],
        "n_reenetered_after_exit": rt["part_b"]["n_reentered"],
        "reentry_censored": rt["part_b"]["reentry_censored"],
        "frozen_law": frozen,
        "corrected_law_from_S3_enumeration": corrected,
        "P_exit_on_sweep_1_pull_vs_frozen": (n1 / N_REP - 2 / 3) / se_p1_frozen,
        "P_exit_on_sweep_1_pull_vs_corrected": (n1 / N_REP - p_exact) / se_p1_exact,
        "predeclared_mean_window": rt["part_b_geometric_test"]["predeclared_mean_window"],
        "mean_in_predeclared_window": rt["part_b_geometric_test"]["mean_in_predeclared_window"],
        "predeclared_window_margin_sweeps":
            rt["part_b"]["observed_mean"] - rt["part_b_geometric_test"]["predeclared_mean_window"][0],
    }
    b = out["part_b"]
    print(f"part B: mean {b['observed_mean_exit']:.6f} (frozen law 1.5, corrected "
          f"{1/p_exact:.4f}); chi2 frozen {frozen['chi2']:.4f} (p={frozen['chi2_sf']:.4f}), "
          f"corrected {corrected['chi2']:.4f} (p={corrected['chi2_sf']:.4f})")

    # ------------------------------------------------------------------ part C
    lo, hi = binomial_ci(rt["part_c"]["n_observed"], N_REP)
    out["part_c"] = {
        "n_observed": rt["part_c"]["n_observed"], "n_rep": N_REP,
        "rate": rt["part_c"]["n_observed"] / N_REP,
        "wilson_95": [lo, hi],
        "median_first_hit": rt["part_c"]["observed_median"],
        "histogram": rt["part_c"]["observed_histogram"],
        "predeclared_bar": PART_C_BAR,
        "bar_met": bool(rt["part_c"]["n_observed"] / N_REP >= PART_C_BAR),
        "s4_half_bar": S4_HALF_BAR,
        "s4_half_bar_met": bool(rt["part_c"]["n_observed"] / N_REP >= S4_HALF_BAR),
    }
    print(f"part C: {rt['part_c']['n_observed']}/{N_REP} = {out['part_c']['rate']:.4f} "
          f"(Wilson 95% [{lo:.4f}, {hi:.4f}]); bar 0.25 met {out['part_c']['bar_met']}, "
          f"S4 half bar met {out['part_c']['s4_half_bar_met']}")

    # ------------------------------------------------------------------ S1, S2 from the archive
    ae = np.load(ARME_NPZ)
    s12 = {}
    for ch in CH:
        ku, kd = ae[f"{ch}_k_up"], ae[f"{ch}_k_dn"]
        lu, ld = ae[f"{ch}_l_up"], ae[f"{ch}_l_dn"]
        s12[ch] = {}
        for spin, k, l in (("up", ku, lu), ("dn", kd, ld)):
            s12[ch][spin] = {
                "n": int(k.size),
                "k0_count": int((k == 0).sum()),
                "full_count": int(((k == 0) & (l > 0)).sum()),
                "empty_count": int(((k == 0) & (l <= 0)).sum()),
                "max_order": int(k.max()),
                "k12_count": int((k == 12).sum()),
            }
    out["S1_S2_per_chain_per_spin"] = s12
    s1_ok = all(s12[c][s]["k0_count"] > 0 for c in CH for s in SPINS)
    s2_ok = all(s12[c][s]["full_count"] > 0 for c in CH for s in SPINS)
    print(f"S1 per-spin k=0 present in every chain/spin: {s1_ok};  S2 per-spin full: {s2_ok}")

    # ------------------------------------------------------------------ S5, read verbatim
    s5 = {"reference_arm": "D", "candidate_arm": "E", "per_spin": {}}
    for spin in SPINS:
        d_max = int(max(ad := np.load(ARMD_NPZ)[f"{c}_k_{spin}"].max() for c in CH))
        e_max = int(max(ae[f"{c}_k_{spin}"].max() for c in CH))
        s5["per_spin"][spin] = {
            "arm_d_pooled_range": [0, d_max], "arm_e_pooled_range": [0, e_max],
            "pass": bool(e_max >= d_max),
        }
    s5["reference_recorded_in_P6_H"] = cmp_["criteria"]["C2"]["a5_order_coverage"]
    s5["pass"] = all(v["pass"] for v in s5["per_spin"].values())
    s5["failing_spins"] = [s for s, v in s5["per_spin"].items() if not v["pass"]]
    s5["note"] = ("S5 is retained verbatim from C2.A5 and is applied as written.  The P6-H record "
                  "says A5 'was never the failing part'; that is wrong -- C2.A5 failed on dn for "
                  "both Arm E chains.  The deciding quantity is the count in the top order bin "
                  "(k = 12), which R3 of the same document excludes from the statistical tier "
                  "when the expected count is below 5.")
    out["S5_order_coverage"] = s5
    print(f"S5 order coverage: {s5['per_spin']} -> {'PASS' if s5['pass'] else 'FAIL'}")

    # ------------------------------------------------------------------ S3, S4, S6
    out["S3"] = {"verdict": s3["S3_verdict"],
                 "normalisation_all_pass": s3["normalisation_all_pass"],
                 "normalisation_failures": s3["normalisation_failures"],
                 "per_config": {k: v["S3_1to3"] for k, v in s3["S3_checks"].items()
                                if k != "joint_rate_consistency"},
                 "joint_rate": s3["S3_checks"]["joint_rate_consistency"]}
    s4_fail = {
        "part_a_no_exit_within_2000": rt["part_a"]["first_exit_sweep"] is None,
        "residence_equals_whole_window":
            rt["part_a"]["residence_runs_joint_full"] == [N_SWEEPS_A],
        "fewer_than_half_part_c_and_below_bound": bool(
            out["part_c"]["rate"] < S4_HALF_BAR),
    }
    out["S4"] = {
        "fail_conditions": s4_fail,
        "pass": not any(s4_fail.values()),
        "mean_window_pass": bool(rt["part_b_geometric_test"]["mean_in_predeclared_window"]),
    }
    out["S6"] = {
        "sign_pooled_mean": cmp_["criteria"]["C1"]["pooled_mean_sign"],
        "sign_pooled_n_negative": cmp_["criteria"]["C1"]["pooled_n_negative"],
        "chain_agreement_C3_arm_e_failing": cmp_["criteria"]["C3"]["arm_e_failing"],
        "chain_agreement_max_jackknife_pull": max(
            v["pull_sigma_jackknife"] for v in cmp_["criteria"]["C3"]["arm_e"].values()),
        "pass": bool(cmp_["criteria"]["C1"]["c_pass"] and not
                     cmp_["criteria"]["C3"]["arm_e_failing"]),
    }
    print(f"S3 {out['S3']['verdict']};  S4 {'PASS' if out['S4']['pass'] else 'FAIL'};  "
          f"S6 {'PASS' if out['S6']['pass'] else 'FAIL'}")

    # ------------------------------------------------------------------ the frozen decision rule
    verdicts = {
        "S1": "PASS" if s1_ok else "FAIL",
        "S2": "PASS" if s2_ok else "FAIL",
        "S3": out["S3"]["verdict"],
        "S4": "PASS" if out["S4"]["pass"] else "FAIL",
        "S5": "PASS" if s5["pass"] else "FAIL",
        "S6": "PASS" if out["S6"]["pass"] else "FAIL",
    }
    out["S_criteria"] = verdicts
    out["decision"] = {
        "rule": "PASS iff S1 and S2 and S3 and S4 and S5 and S6",
        "verdict": "PASS" if all(v == "PASS" for v in verdicts.values()) else "FAIL",
        "failing": [k for k, v in verdicts.items() if v != "PASS"],
        "first_failing": next((k for k in ("S1", "S2", "S3", "S4", "S5", "S6")
                               if verdicts[k] != "PASS"), None),
    }
    print(f"\nfrozen decision rule: {out['decision']['verdict']} "
          f"(failing {out['decision']['failing']})")

    path = os.path.join(RESULTS, "p6i_s4_analysis.json")
    with open(path, "w") as fh:
        json.dump(out, fh, indent=1, sort_keys=True)
    print(f"wrote {path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
