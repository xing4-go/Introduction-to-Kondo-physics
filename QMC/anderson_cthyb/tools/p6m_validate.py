"""P6-M tasks 4-6 -- apply the FROZEN M1'/M2' to the new point, plus the physical checks.

The rule this tool obeys
------------------------
M1' and M2' were frozen in ``docs/P6_L2_revised_criteria.md`` and made executable in
``tools/p6l2_readjudicate.py`` (clause (a) and M1') and ``tools/p6l2_m2.py`` (clause (b)) **before
this point existed**.  This tool therefore *imports* those functions and passes them this point's
chains; it does not retype a constant, re-derive a formula, or re-calibrate anything.  Where the
frozen executable and the frozen document disagree, the document is normative and both readings are
reported rather than one being chosen.

What is reported
----------------
1. **M1'**, per arm and per sub-test (occupation, order): ``max|z|``, ``Z_pool``, ``Q`` vs
   ``chi2_{m-1}``, the admissibility bar, and -- for any INCONCLUSIVE -- the required ``N``.
2. **M2'**, per arm and per observable: clause (a) certification, clause (b) the joint block
   bootstrap family-wise p-value, and the combined verdict of the frozen table in section 3.5.
3. **The frozen legacy gates M1-M7**, computed by the frozen ``tools/p6l1_analyze.py`` with only its
   file naming rebound, so the new point can be read against the P6-L1 record on the record's own
   terms.  M1 and M2 are expected to behave as P6-L2 measured them; that is the demonstration of the
   defect, not a result about the point.
4. **The physical checks of the authorization's section 6**, including the cross-point
   particle-hole equality that stands in for the inapplicable anchor check.
5. **The power arithmetic**, so that a PASS is not over-read.

Read-only with respect to every input.  Writes results/p6m_validation.json and its parts.
"""

from __future__ import annotations

import argparse
import json
import math
import os
import sys
from datetime import datetime, timezone

import numpy as np

_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
for _p in (os.path.join(_ROOT, "src"), os.path.join(_ROOT, "tools")):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import p6l1_analyze as L1  # noqa: E402
import p6l2_m2 as M2  # noqa: E402
import p6l2_readjudicate as R  # noqa: E402
from scipy.stats import norm as _norm  # noqa: E402

BETA = 10.0
POINT = "x0_y6"
X, Y = 0.0, 6.0
RUNG = 128
ARMS = ("D", "E")
M_CHAINS = 12
CELLS = tuple(f"{POINT}_ntau{RUNG}_{a}" for a in ARMS)
PREFIX = "p6m"

#: The frozen calibration constant of docs/P6_L2_revised_criteria.md section 3.4 item 4.
BOOT = 300
#: The bootstrap RNG.  Declared here rather than inherited, because p6l2_m2.main() seeds from
#: ``CELLS.index(cell)`` over the P6-L1 cell list and that index does not exist for these cells.
#: The rule is the frozen one -- a deterministic function of the cell's position in the declared
#: cell order -- evaluated on P6-M's declared order.
BOOT_SEED_BASE = 20261013
BOOT_SEED_STEP = 7919

ORACLE = os.path.join(_ROOT, "docs", "P6_L1_ed_oracle.json")
L1_ANALYSIS = os.path.join(_ROOT, "results", "p6l1_analysis.json")
CONFIG = os.path.join(_ROOT, "config", "p6m_validation.json")
DESIGN = os.path.join(_ROOT, "docs", "P6_M_design.md")
OUT = os.path.join(_ROOT, "results", "p6m_validation.json")

#: The frozen P6-K criteria's own rung (the production rung), used for the cross-point check.
CROSS_POINT = "x1_y6"
CROSS_RUNG = 128


def sha256_file(path: str) -> str:
    import hashlib
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def npz_path(cell: str, i: int) -> str:
    return os.path.join(_ROOT, "results", f"{PREFIX}_{cell}_ch{i:02d}.npz")


def sidecar_path(cell: str) -> str:
    return os.path.join(_ROOT, "results", f"{PREFIX}_{cell}.json")


# --------------------------------------------------------------------------------- the oracle

def oracle_by_content(x: float, y: float) -> dict:
    """The ED oracle entry for ``(x, y)``, selected by the entry's OWN fields, never by its key.

    ``docs/P6_L1_ed_oracle.json`` keys its ``y = 6`` entries with ``x0_y6`` and ``x1_y6`` exchanged
    (``docs/P6_M_design.md`` section 3).  Selecting by key would compare the nearly empty sampler
    against the full impurity's numbers.  ``M_loc^2`` is particle-hole invariant so the only frozen
    gate that reads the oracle never saw the exchange; ``n_up``/``n_dn``/``D_occ`` differ by 0.689.
    """
    doc = json.load(open(ORACLE, encoding="utf-8"))
    hits = []
    for grp in ("tier1", "partners", "context"):
        for key, v in (doc.get(grp) or {}).items():
            try:
                vx, vy = float(v["x"]), float(v["y"])
            except (KeyError, TypeError, ValueError):
                continue
            if abs(vx - x) < 1e-12 and abs(vy - y) < 1e-12:
                hits.append({"group": grp, "key": key, "entry": v})
    if not hits:
        raise SystemExit(f"no oracle entry with x = {x}, y = {y} in {ORACLE}")
    chosen = next((h for h in hits if h["group"] == "tier1"), hits[0])
    out = dict(chosen["entry"])
    out["_selected_by"] = "content (own x/y fields)"
    out["_oracle_group"] = chosen["group"]
    out["_oracle_key"] = chosen["key"]
    out["_other_entries_with_the_same_point"] = [f"{h['group']}/{h['key']}" for h in hits
                                                 if h is not chosen]
    out["_entries_under_the_key_" + str(chosen["key"])] = [
        f"{g}/{k} (x={v.get('x')}, eps_d={v.get('eps_d')})"
        for g in ("tier1", "partners", "context")
        for k, v in (doc.get(g) or {}).items() if k == chosen["key"]]
    return out


# --------------------------------------------------------------------------------- data loading

def load_cell(cell: str) -> list:
    """The 12 chains of a cell in the shape the frozen M1'/M2' functions consume.

    The shape is ``p6l2_readjudicate.load_cell``'s, deliberately: the frozen gates read
    ``chain["arrays"]``, ``chain["index"]``, ``chain["seed"]``.  Every chain is hash-checked against
    the ``npz_sha256`` its own sidecar recorded at write time, so a file altered after the run cannot
    enter the analysis silently.
    """
    sc_path = sidecar_path(cell)
    sc = json.load(open(sc_path, encoding="utf-8")) if os.path.isfile(sc_path) else {}
    chains = []
    for i, seed in enumerate(sc.get("seeds", []) or range(M_CHAINS)):
        path = npz_path(cell, i)
        rec = {"index": i, "seed": int(seed), "path": os.path.relpath(path, _ROOT)}
        if not os.path.isfile(path):
            raise SystemExit(f"{cell}: chain{i} missing on disk ({path})")
        declared = (sc.get("per_chain", {}).get(f"chain{i}") or {}).get("npz_sha256")
        rec["npz_sha256_matches"] = bool(declared == sha256_file(path))
        with np.load(path) as f:
            rec["arrays"] = {k: np.asarray(f[k]) for k in f.files}
        chains.append(rec)
    if len(chains) != M_CHAINS:
        raise SystemExit(f"{cell}: {len(chains)} chains, expected {M_CHAINS} -- a partial cell must "
                         f"never be gated")
    return chains


# ------------------------------------------------------------------------ M2' clause (b), frozen

def clause_b(cell: str, chains: list, obs: dict, idx: int) -> dict:
    """The joint block bootstrap family-wise p-value, exactly as the frozen procedure specifies.

    Procedure, from docs/P6_L2_revised_criteria.md section 3.4: one common block index per replicate
    across all tested channels; block length ``ceil(4 tau_hat)``; ``q`` and ``t`` recomputed through
    the estimator pipeline via ``p6l2_m2._joint_max``; 300 replicates; the null of the cell is the
    distribution of ``max|t*|`` over its 4m tests.  The p-value is exact counting on the replicates.
    """
    rng = np.random.default_rng(BOOT_SEED_BASE + BOOT_SEED_STEP * idx)
    jm = M2._joint_max(cell, chains, BOOT, rng)
    per = obs[cell]
    # The observed cell statistic.  The DOCUMENT says max|t|; the frozen EXECUTABLE
    # (tools/p6l2_m2.py line 473) takes max(t) without the absolute value.  Both are computed.
    # The discrepancy is vacuous here -- q >= 0 and s > 0, so t >= 0 on every test -- and that is
    # checked rather than assumed.
    ts = [per[k]["per_observable"][o]["t_analytic"]
          for k in per for o in M2.OBSERVABLES if per[k]["per_observable"][o]["t_analytic"] is not None]
    t_abs = max(abs(v) for v in ts)
    t_raw = max(ts)
    samp = np.asarray(jm["t_max_samples"], dtype=float)
    return {
        "boot": BOOT, "block_length": jm["block_length"], "n_tests": jm["n_tests"],
        "seed": BOOT_SEED_BASE + BOOT_SEED_STEP * idx, "cell_index": idx,
        "t_max_observed_abs": float(t_abs),
        "t_max_observed_signed": float(t_raw),
        "absolute_value_is_vacuous_here": bool(abs(t_abs - t_raw) < 1e-12),
        "p_cell_familywise": float((np.sum(samp >= t_abs) + 1) / (samp.size + 1)),
        "p_cell_familywise_script_convention": float((np.sum(samp >= t_raw) + 1) / (samp.size + 1)),
        "t_max_null_p50": jm["t_max_p50"], "t_max_null_p90": jm["t_max_p90"],
        "t_max_null_p95": jm["t_max_p95"], "t_max_null_p99": jm["t_max_p99"],
        "corr_log_err_tau_log_err_bin": jm["corr_log_err_tau_log_err_bin"],
        # Diagnostics only, and labelled as such: section 3.4 forbids using the closed form as the
        # null, so these are reported to show the size of the forbidden alternative and nothing else.
        "DIAGNOSTIC_analytic_sd_of_q_median": jm["analytic_sd_of_q_median"],
        "DIAGNOSTIC_q_pooled_p50": jm["q_pooled_p50"], "DIAGNOSTIC_q_pooled_p95": jm["q_pooled_p95"],
        "DIAGNOSTIC_t_pooled_p95": jm["t_pooled_p95"],
        "verdict_clause_b": "CONSISTENT" if float((np.sum(samp >= t_abs) + 1) / (samp.size + 1)) > 0.05
                            else "INCONSISTENT",
    }


def m2_prime_cell(cell: str, chains: list, obs: dict, idx: int) -> dict:
    """M2' for one cell: clause (a) from the frozen script, clause (b) from the frozen procedure."""
    clause_a = R.m2_prime(chains)
    cb = clause_b(cell, chains, obs, idx)
    out = {"clause_a": clause_a, "clause_b": cb, "per_observable": {}}
    for o, rec in clause_a.items():
        if rec["n_uncertified"]:
            verdict = "UNCERTIFIED"
            meaning = ("a stated statistical shortfall: some chains cannot certify this error at "
                       "this exposure")
        elif cb["p_cell_familywise"] <= 0.05:
            verdict = "INCONSISTENT"
            meaning = ("the two estimators disagree beyond noise at an adequate sample size")
        else:
            verdict = "CERTIFIED"
            meaning = "the quoted error may be used"
        out["per_observable"][o] = {
            "verdict": verdict, "meaning": meaning,
            "verdict_from": ("clause (a)" if rec["n_uncertified"] else "clause (b)"),
            "n_uncertified": rec["n_uncertified"],
            "rel_sd_of_sigma_median": rec["rel_sd_of_sigma_median"],
            "q_median": rec["q_median"], "q_max": rec["q_max"],
            "n_eff_median": rec["n_eff_median"],
            "family_wise_p": cb["p_cell_familywise"],
            "clause_a_status_per_chain": [r["status"] for r in rec["per_chain"]],
            "clause_a_uncertified_chains": [r["chain"] for r in rec["per_chain"]
                                            if not r["certified"]],
            "window_vs_ceiling": [{"chain": r["chain"], "window": r["window"],
                                   "n_samples": int(chains[0]["arrays"]["l_up"].size)}
                                  for r in rec["per_chain"]],
        }
    out["cell_verdict"] = ("INCONSISTENT" if any(v["verdict"] == "INCONSISTENT"
                                                 for v in out["per_observable"].values())
                           else "UNCERTIFIED" if any(v["verdict"] == "UNCERTIFIED"
                                                     for v in out["per_observable"].values())
                           else "CERTIFIED")
    return out


# ------------------------------------------------------------------------------ the legacy gates

def _rebind_l1_paths() -> None:
    """Point the frozen analyzer's two file-name helpers at the P6-M artifacts.

    ``tools/p6l1_analyze.py`` hardcodes the ``p6l1_`` prefix in ``chain_path``/``sidecar_path``
    (lines 106, 110), which is the only place in it that is specific to the P6-L1 run.  Every gate
    that reads a chain resolves them as module globals at call time (``load_chains`` line 165/169,
    ``analyse_cell`` line 668/670), so rebinding the two functions here -- and nothing else --
    makes the *frozen* M1-M7 read P6-M's chains while leaving the frozen source byte-identical.
    Without this, ``analyse_cell`` looks for ``results/p6l1_x0_y6_ntau128_D.json``, finds nothing,
    and returns ``None`` -- an "unavailable" cell that would read as a missing result rather than
    as the gate failure it may be.
    """
    L1.chain_path = lambda cell_, i: npz_path(cell_, i)
    L1.sidecar_path = sidecar_path


def legacy_cell(cell: str, arm: str, ed: dict):
    """M1-M7 via the frozen analyzer, with only its file naming rebound to the P6-M artifacts."""
    _rebind_l1_paths()
    L1._CHAIN_CACHE.clear()
    rec = L1.analyse_cell(POINT, RUNG, arm, ed, quiet=True)
    if rec is None:
        return {"cell": cell, "available": False,
                "why": L1.INCOMPLETE_REASONS.get(cell, "sidecar or chains not available")}
    keep = ("cell", "point", "x", "y", "eps_d", "U", "n_tau", "h", "arm", "sampler_class",
            "n_chains", "n_therm", "n_meas_per_chain", "measure_every", "seeds", "wall_seconds",
            "cpu_seconds", "mean_sign", "n_negative_sign", "pooled_concat",
            "chain_weighted_mean_M_loc2")
    out = {k: rec[k] for k in keep}
    out["available"] = True
    for g in ("M1", "M2", "M3", "M4", "M5", "M7"):
        out[g] = {"pass": rec[g]["pass"]}
    # The full gate records are large; keep the verdicts plus the fields a reader needs to check them.
    out["M1"]["worst_abs_z"] = rec["M1"].get("worst_abs_z")
    out["M1"]["worst_abs_mean_k_z"] = rec["M1"].get("worst_abs_mean_k_z")
    out["M1"]["threshold"] = rec["M1"].get("threshold")
    out["M1"]["DIAGNOSTIC_size_of_m1_as_frozen"] = rec["M1"].get("DIAGNOSTIC_size_of_m1_as_frozen")
    out["M1"]["per_chain"] = rec["M1"].get("per_chain")
    out["M2"]["unit"] = rec["M2"].get("unit")
    out["M2"]["threshold"] = rec["M2"].get("threshold")
    out["M2"]["per_chain"] = rec["M2"].get("per_chain")
    out["M3"]["chi2"] = rec["M3"].get("chi2")
    out["M3"]["dof"] = rec["M3"].get("dof")
    out["M3"]["p"] = rec["M3"].get("p")
    out["M3"]["R"] = rec["M3"].get("R")
    out["M3"]["per_chain"] = rec["M3"].get("per_chain")
    out["M4"]["a_identity"] = rec["M4"].get("a_identity")
    out["M4"]["b_ed"] = rec["M4"].get("b_ed")
    out["M5"]["pass_a"] = rec["M5"].get("pass_a")
    out["M5"]["per_chain"] = rec["M5"].get("per_chain")
    out["M5"]["claim_support"] = rec["M5"].get("claim_support")
    out["M7"]["per_move_table_agrees"] = rec["M7"].get("per_move_table_agrees")
    out["M7"]["declared"] = rec["M7"].get("declared")
    return out


# ------------------------------------------------------------------------------- physical checks

def physical(chains_by_cell: dict, ed: dict, legacy: dict) -> dict:
    out = {}

    # (1) spin symmetry, and (2) the local-moment estimator identity.
    per_cell = {}
    for cell, chains in chains_by_cell.items():
        rows = {}
        ident = []
        for ch in chains:
            a = ch["arrays"]
            up = a["l_up"].astype(float) / BETA
            dn = a["l_dn"].astype(float) / BETA
            eu, edn = L1.est(up), L1.est(dn)
            gap = up - dn
            eg = L1.est(gap)
            resid = float(np.max(np.abs(a["l_single"].astype(float)
                                     - (a["l_up"].astype(float) + a["l_dn"].astype(float)
                                        - 2.0 * a["l_up_dn"].astype(float)))))
            ident.append(resid)
            rows[f"chain{ch['index']}"] = {
                "seed": ch["seed"],
                "n_up": eu["value"], "n_dn": edn["value"],
                "n_gap": eu["value"] - edn["value"],
                "sigma_paired": eg["error"],
                "sigma_hypot": float(math.hypot(eu["error"], edn["error"])),
                "z_paired": (eu["value"] - edn["value"]) / eg["error"],
                "z_hypot_frozen": (eu["value"] - edn["value"])
                                   / float(math.hypot(eu["error"], edn["error"])),
                "k_up_mean": float(np.mean(a["k_up"])), "k_dn_mean": float(np.mean(a["k_dn"])),
                "M_loc2": L1.est(a["l_single"].astype(float) / BETA)["value"],
                "D_occ": L1.est(a["l_up_dn"].astype(float) / BETA)["value"],
                "mean_sign": float(np.mean(a["sign"])),
                "n_negative_sign": int(np.count_nonzero(a["sign"] < 0.0)),
                "identity_max_abs_residual": resid,
            }
        pooled = legacy.get(cell, {}).get("pooled_concat", {})
        per_cell[cell] = {
            "per_chain": rows,
            "identity_max_abs_residual": float(max(ident)),
            "identity_exactly_zero_on_every_chain": bool(max(ident) == 0.0),
            "mean_sign": float(np.mean([r["mean_sign"] for r in rows.values()])),
            "n_negative_sign_total": int(sum(r["n_negative_sign"] for r in rows.values())),
            "pooled": pooled,
        }
    out["spin_symmetry_and_identity"] = per_cell

    # (3) arm D vs arm E consistency on the primary observable.
    arm_pool = {}
    for cell, arm in zip(CELLS, ARMS):
        p = per_cell[cell]["pooled"].get("M_loc2")
        arm_pool[arm] = p
    if all(arm_pool.get(a) for a in ARMS):
        d, e = arm_pool["D"], arm_pool["E"]
        z = L1.zpull(d["value"] - e["value"], d["error"], e["error"])
        out["arm_D_vs_arm_E"] = {
            "M_loc2_D": d["value"], "err_D": d["error"],
            "M_loc2_E": e["value"], "err_E": e["error"],
            "difference": d["value"] - e["value"], "z": float(z),
            "separation_in_sigma": float(abs(d["value"] - e["value"])
                                         / math.hypot(d["error"], e["error"])),
            "consistent_within_2_sigma": bool(abs(z) <= 2.0),
            "why_2_sigma": ("the two arms are separate samplers at the same point, so this is a "
                            "two-sided comparison of two estimates, not a one-sided gate"),
        }

    # (4) matched ED, on every field the authorization names -- selected by content, per section 3.
    ed_cmp = {}
    for cell, arm in zip(CELLS, ARMS):
        p = per_cell[cell]["pooled"]
        row = {}
        for obs_key, ed_key in (("M_loc2", "M_loc2"), ("n_up", "n_up"), ("n_dn", "n_dn"),
                                ("D_occ", "D_occ")):
            m = p.get(obs_key)
            if m is None or ed.get(ed_key) is None:
                continue
            z = L1.zpull(m["value"] - float(ed[ed_key]), m["error"], 0.0)
            row[obs_key] = {"ED": float(ed[ed_key]), "measured": m["value"], "error": m["error"],
                            "difference": m["value"] - float(ed[ed_key]),
                            "rel_difference_pct": (100.0 * (m["value"] - float(ed[ed_key]))
                                                   / float(ed[ed_key])),
                            "z": float(z), "within_3_sigma": bool(abs(z) <= 3.0)}
        ed_cmp[arm] = row
    out["matched_ed"] = {"by_content_rule": {k: ed.get(k) for k in
                                             ("M_loc2", "n_up", "n_dn", "D_occ", "chi_loc")},
                         "oracle_group": ed.get("_oracle_group"),
                         "oracle_key_actually_used": ed.get("_oracle_key"),
                         "other_entries_with_the_same_point":
                             ed.get("_other_entries_with_the_same_point"),
                         "entries_under_the_key_actually_used":
                             ed.get("_entries_under_the_key_" + str(ed.get("_oracle_key"))),
                         "cells": ed_cmp,
                         "caveat": ("ED agreement is NOT taken as sufficient evidence of "
                                    "convergence (authorization section 6); the oracle shares the "
                                    "n_bath = 4 truncation and is the continuum-in-tau limit")}

    # (5) the cross-point particle-hole check: M_loc2(0, 6) == M_loc2(1, 6), exactly.
    cross = {"identity": "M_loc^2(x, y) = M_loc^2(1 - x, y), exact by particle-hole symmetry",
             "points": [f"{POINT} (this stage)", f"{CROSS_POINT} (P6-L1, rung {CROSS_RUNG})"],
             "relation_used": "M_loc^2 = n_up + n_dn - 2 D_occ, particle-hole invariant"}
    if os.path.isfile(L1_ANALYSIS):
        a = json.load(open(L1_ANALYSIS, encoding="utf-8"))
        per_arm = {}
        for arm in ARMS:
            ref = a.get("cells", {}).get(f"{CROSS_POINT}_ntau{CROSS_RUNG}_{arm}")
            mine = per_cell[f"{POINT}_ntau{RUNG}_{arm}"]["pooled"]
            if not ref or not mine.get("M_loc2"):
                continue
            r = ref["pooled_concat"]["M_loc2"]
            m = mine["M_loc2"]
            z = L1.zpull(m["value"] - r["value"], m["error"], r["error"])
            per_arm[arm] = {
                "M_loc2_new_point": m["value"], "err_new": m["error"],
                "M_loc2_production_point": r["value"], "err_production": r["error"],
                "difference": m["value"] - r["value"],
                "rel_difference_pct": 100.0 * (m["value"] - r["value"]) / r["value"],
                "z": float(z), "within_2_sigma": bool(abs(z) <= 2.0),
                "reference": f"results/p6l1_analysis.json::{CROSS_POINT}_ntau{CROSS_RUNG}_{arm}",
            }
        cross["per_arm"] = per_arm
        cross["both_points_differ_from_ED_by_the_same_sign"] = (
            bool(per_arm) and all(v["difference"] > 0 for v in per_arm.values()))
    out["cross_point_particle_hole"] = cross
    return out


# ----------------------------------------------------------------------------------- the power

def power(alpha_cell: float = R.ALPHA_CELL) -> dict:
    """The arithmetic that stops a PASS being over-read.  One point cannot size a criterion.

    Two numbers, both stated in the design document and both restated here rather than remembered:
    the false-alarm rate the design's own test count implies when the criterion is perfectly sized,
    and the probability of detecting a criterion that is really four times too permissive.  They are
    different questions and the design document conflated them (it quoted the false-alarm figure
    under the label "power"); the correction is recorded here and in the decision report.
    """
    n_tests_occ = len(ARMS)                    # the adjudicable sub-test, per arm
    n_tests_all = len(ARMS) * len(R.SUBTESTS)  # if the order sub-test were also adjudicable
    p_rej_alt = 0.20
    return {
        "alpha_cell": alpha_cell,
        "n_adjudicable_cell_tests_expected": n_tests_occ,
        "n_cell_tests_if_all_subtests_adjudicable": n_tests_all,
        "false_alarm_rate_if_perfectly_sized": {
            "one_test": alpha_cell,
            "over_2_tests": 1.0 - (1.0 - alpha_cell) ** n_tests_occ,
            "over_4_tests": 1.0 - (1.0 - alpha_cell) ** n_tests_all,
        },
        "probability_of_detecting_a_size_of_0.20": {
            "one_test": p_rej_alt,
            "over_2_tests": 1.0 - (1.0 - p_rej_alt) ** n_tests_occ,
            "over_4_tests": 1.0 - (1.0 - p_rej_alt) ** n_tests_all,
        },
        "statement": ("A single independent point cannot estimate a population false-rejection "
                      "rate.  A PASS here is NOT evidence that the size is 0.05.  What the design "
                      "can do is falsify: a rejection at a point outside the calibration set is "
                      "evidence that the criterion is mis-sized, and the p-value says how strong "
                      "that evidence is."),
    }


# ------------------------------------------------------------------------------------------ main

def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--quick", action="store_true", help="fewer bootstrap replicates (diagnostic)")
    ap.add_argument("--out", default=OUT)
    args = ap.parse_args(argv)
    global BOOT
    if args.quick:
        BOOT = 40

    print("P6-M tasks 4-6 -- apply the frozen M1'/M2' to the validation point")
    ed = oracle_by_content(X, Y)
    print(f"  oracle (by content, not by key): {ed['_oracle_group']}/{ed['_oracle_key']}  "
          f"M_loc2={ed['M_loc2']:.12f}  n_up={ed['n_up']:.12f}  D_occ={ed['D_occ']:.12f}")

    chains_by_cell, hash_ok = {}, {}
    for cell in CELLS:
        chains_by_cell[cell] = load_cell(cell)
        hash_ok[cell] = all(c["npz_sha256_matches"] for c in chains_by_cell[cell])
    print(f"  chains loaded: {sum(len(v) for v in chains_by_cell.values())}; "
          f"sidecar hash agreement on every chain: {all(hash_ok.values())}")

    print("  M1' (frozen: paired-difference sigma, c_m = "
          f"{R.C_MAX_CHAIN:.4f}, z_crit = {R.Z_POOL_CRIT:.4f}, admissibility rel_sd <= "
          f"{R.REL_SD_CERTIFY_MAX}):")
    m1_out = {}
    for cell in CELLS:
        ch = chains_by_cell[cell]
        m1_out[cell] = {s: R.m1_prime(ch, s) for s in R.SUBTESTS}
        for s in R.SUBTESTS:
            r = m1_out[cell][s]
            print(f"    {cell:20s} {s:11s} {r['verdict']:12s} max|z|={r['max_abs_z']:6.4f} "
                  f"Z_pool={r['z_pool']:+7.4f} Q={r['q_heterogeneity']:6.2f} "
                  f"(p={r['p_heterogeneity']:.3f}) uncert={r['n_uncertified']}/12 "
                  f"rho_med={r['rho_median']:.4f}")

    print("  M2' (clause (a) frozen script; clause (b) joint block bootstrap, boot = "
          f"{BOOT}):")
    obs = M2.observed(chains_by_cell)
    m2_out = {}
    for idx, cell in enumerate(CELLS):
        m2_out[cell] = m2_prime_cell(cell, chains_by_cell[cell], obs, idx)
        cb = m2_out[cell]["clause_b"]
        print(f"    {cell:20s} p_cell={cb['p_cell_familywise']:.3f} "
              f"t_obs={cb['t_max_observed_abs']:.3f} t*_p95={cb['t_max_null_p95']:.3f} "
              f"b={cb['block_length']} cell_verdict={m2_out[cell]['cell_verdict']}")

    print("  legacy gates M1-M7 (frozen analyzer, P6-M file naming only):")
    legacy = {}
    for cell, arm in zip(CELLS, ARMS):
        legacy[cell] = legacy_cell(cell, arm, ed)
        g = legacy[cell]
        if g.get("available"):
            print(f"    {cell:20s} " + " ".join(
                f"{k}={'P' if g[k]['pass'] else 'F'}" for k in ("M1", "M2", "M3", "M4", "M5", "M7")))
        else:
            print(f"    {cell:20s} UNAVAILABLE ({g.get('why')})")

    print("  physical checks:")
    phys = physical(chains_by_cell, ed, legacy)
    for cell in CELLS:
        pc = phys["spin_symmetry_and_identity"][cell]
        print(f"    {cell:20s} identity_max_resid={pc['identity_max_abs_residual']:.3e} "
              f"sign={pc['mean_sign']:.6f} neg={pc['n_negative_sign_total']}")
    if "arm_D_vs_arm_E" in phys:
        a = phys["arm_D_vs_arm_E"]
        print(f"    arm D vs E: M_loc2 {a['M_loc2_D']:.9f} vs {a['M_loc2_E']:.9f} "
              f"-> z={a['z']:+.3f} (sep {a['separation_in_sigma']:.2f} sigma)")
    for arm, row in phys["matched_ed"]["cells"].items():
        bits = "  ".join(f"{k}: z={v['z']:+.3f} ({v['rel_difference_pct']:+.3f} %)"
                         for k, v in row.items())
        print(f"    ED[{arm}] {bits}")
    if phys["cross_point_particle_hole"].get("per_arm"):
        for arm, v in phys["cross_point_particle_hole"]["per_arm"].items():
            print(f"    pH[{arm}] {v['M_loc2_new_point']:.9f} vs {v['M_loc2_production_point']:.9f}"
                  f" -> z={v['z']:+.3f} ({v['rel_difference_pct']:+.3f} %)")

    pw = power()
    print(f"  power: at alpha_cell = {pw['alpha_cell']}, false alarm over "
          f"{pw['n_adjudicable_cell_tests_expected']} adjudicable tests = "
          f"{pw['false_alarm_rate_if_perfectly_sized']['over_2_tests']:.4f}; "
          f"probability of detecting a size of 0.20 = "
          f"{pw['probability_of_detecting_a_size_of_0.20']['over_2_tests']:.3f}")

    ledger = os.path.join(_ROOT, "results", "p6m_run_ledger.json")
    budget = json.load(open(ledger, encoding="utf-8")) if os.path.isfile(ledger) else {}
    sidecars = {}
    for cell in CELLS:
        sidecars[cell] = json.load(open(sidecar_path(cell), encoding="utf-8"))

    payload = {
        "stage": "P6-M",
        "tasks": "4-6 -- apply the frozen M1'/M2' to the validation point, plus the physical checks",
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "point": {"key": POINT, "x": X, "y": Y, "n_tau": RUNG, "arms": list(ARMS),
                  "chains_per_arm": M_CHAINS},
        "inputs": {
            "config": {"path": os.path.relpath(CONFIG, _ROOT), "sha256": sha256_file(CONFIG)},
            "design": {"path": os.path.relpath(DESIGN, _ROOT), "sha256": sha256_file(DESIGN)},
            "revised_criteria": {"path": os.path.relpath(
                os.path.join(_ROOT, "docs", "P6_L2_revised_criteria.md"), _ROOT),
                "sha256": sha256_file(os.path.join(_ROOT, "docs", "P6_L2_revised_criteria.md"))},
            "executable_m1_prime": {"path": "tools/p6l2_readjudicate.py",
                                    "sha256": sha256_file(os.path.join(_ROOT, "tools",
                                                                       "p6l2_readjudicate.py"))},
            "executable_clause_b": {"path": "tools/p6l2_m2.py",
                                    "sha256": sha256_file(os.path.join(_ROOT, "tools",
                                                                       "p6l2_m2.py"))},
            "legacy_analyzer": {"path": "tools/p6l1_analyze.py",
                                "sha256": sha256_file(os.path.join(_ROOT, "tools",
                                                                   "p6l1_analyze.py"))},
            "ed_oracle": {"path": os.path.relpath(ORACLE, _ROOT), "sha256": sha256_file(ORACLE)},
        },
        "criterion_constants_reused_not_retyped": {
            "c_max_chain": R.C_MAX_CHAIN, "z_pool_crit": R.Z_POOL_CRIT,
            "rel_sd_certify_max": R.REL_SD_CERTIFY_MAX, "alpha_cell": R.ALPHA_CELL,
            "boot": BOOT, "alpha_subtest": R.ALPHA_SUBTEST, "alpha_stat": R.ALPHA_STAT,
        },
        "chain_hash_agreement_with_sidecars": hash_ok,
        "ed_oracle_by_content": ed,
        "m1_prime": m1_out,
        "m2_prime": m2_out,
        "legacy_gates": legacy,
        "physical_checks": phys,
        "power": pw,
        "budget": {"run_ledger": os.path.relpath(ledger, _ROOT) if os.path.isfile(ledger) else None,
                   "cpu_seconds_single_core": budget.get("cpu_seconds_single_core_so_far"),
                   "p6m_budget_seconds": budget.get("p6m_budget_seconds"),
                   "ratio_of_p6m_budget": budget.get("ratio_of_p6m_budget"),
                   "tier1_record_seconds": budget.get("tier1_record_seconds"),
                   "p6l1_consumed_seconds": budget.get("p6l1_consumed_seconds")},
        "per_chain_provenance": {c: {k: sidecars[c].get(k) for k in
                                     ("cell", "arm", "sampler_class", "point", "beta", "n_tau",
                                      "seeds", "n_therm", "n_meas_per_chain", "measure_every",
                                      "sweeps_per_chain", "n_chains", "rng", "bath", "kernel")}
                                 for c in CELLS},
        "acceptance_statistics": {c: {k: v.get(k) for k in
                                      ("per_chain", "chains_complete", "cell_wall_seconds_including_skips")}
                                  for c, v in sidecars.items()},
    }
    with open(args.out, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(payload, fh, indent=1, default=str)
        fh.write("\n")
    print(f"  -> {os.path.relpath(args.out, _ROOT)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
