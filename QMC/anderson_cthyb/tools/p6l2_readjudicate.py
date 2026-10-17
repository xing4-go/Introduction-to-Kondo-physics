"""P6-L2 tasks 4 and 5 -- apply M1' and M2' to the frozen 72-chain dataset.

This file is the executable statement of the corrected criteria.  `docs/P6_L2_revised_criteria.md`
is the normative text; this file must implement exactly what that text says, and where the two
disagree the document is right and this file is a bug.

Two things are deliberately kept apart, because conflating them is the defect being repaired:

* **M2' asks whether the ERROR can be certified.**  Its answer is CERTIFIED / UNCERTIFIED /
  INCONSISTENT.  UNRECERTIFIED is a statement about the chains (a stated *statistical* shortfall,
  with the sweep count it would take to fix it); INCONSISTENT is a statement about the code (the
  two error estimators disagree beyond noise when the sample is adequate).  Neither is a statement
  about the physics, and the frozen M2's error was to report the first of these as a failure.
* **M1' asks whether the PHYSICS is symmetric.**  Its answer is PASS / FAIL / INCONCLUSIVE, and it
  returns INCONCLUSIVE -- not FAIL -- when the sigma it would have to divide by is not certified.
  A test cannot fail for lack of an instrument.

Read-only with respect to every input.  Writes results/p6l2_readjudication.json.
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
from scipy.stats import chi2 as _chi2, norm as _norm  # noqa: E402

BETA = 10.0
OUT = os.path.join(_ROOT, "results", "p6l2_readjudication.json")
ANALYSIS = os.path.join(_ROOT, "results", "p6l1_analysis.json")

CELLS = tuple(f"x1_y6_ntau{r}_{a}" for r in (64, 96, 128) for a in ("D", "E"))
M_CHAINS = 12
N_SUBTESTS = 2
ALPHA_CELL = 0.05

# Certification bar on the relative uncertainty of the error estimate itself.  Derivation, stated
# so the number is auditable and not a preference: with sigma known to a relative precision r, a
# nominal 3-sigma cut is really somewhere in 3(1 -+ r).  At r = 0.15 that is 2.55..3.45 sigma; over
# the 24 tests of one cell the family-wise false-alarm rate therefore lies between 0.010 and 0.20.
# Demanding r <= 0.15 is what makes the phrase "3 sigma" mean something at cell level.  The closed
# form is rel_sd(sigma) = 0.5*sqrt(2(2W+1)/N + 2/n_eff) (Wolff's tau_int error plus the n_eff term),
# the same expression tools/p6l2_m1.py uses.
REL_SD_CERTIFY_MAX = 0.15

# Critical values.  Per cell the family is 2 sub-tests; within a sub-test it is the pair
# {max over m chains, pooled Z}, each getting half of the sub-test's alpha.  The union bound then
# gives total per-cell FWER <= 2 * (0.0125 + 0.0125) = 0.05, with no independence assumption
# (the chains are independent, but the two sub-tests of one chain are not, and Bonferroni does not
# need them to be).
ALPHA_SUBTEST = ALPHA_CELL / N_SUBTESTS
ALPHA_STAT = ALPHA_SUBTEST / 2.0
C_MAX_CHAIN = float(_norm.isf(ALPHA_STAT / M_CHAINS))   # 3.0793 at m = 12
Z_POOL_CRIT = float(_norm.isf(ALPHA_STAT / 2.0))        # 2.4977

OBSERVABLES = ("M_loc2", "n_up", "n_dn", "D_occ")
SUBTESTS = ("occupation", "order")


def sha256_file(path: str) -> str:
    import hashlib
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def rel_sd_of_sigma(e: dict) -> float:
    """Relative uncertainty of the error estimate itself (Wolff + effective-sample term)."""
    w = e["window"] or 0
    n = e["n_samples"]
    n_eff = max(e["n_eff"] or 1.0, 1.0)
    return 0.5 * math.sqrt(2.0 * (2.0 * w + 1.0) / n + 2.0 / n_eff)


def load_cell(cell: str) -> list:
    """The 12 chains of a cell, as raw arrays, hash-checked against each sidecar."""
    chains = []
    for i in range(M_CHAINS):
        path = os.path.join(_ROOT, "results", f"p6l1_{cell}_ch{i:02d}.npz")
        side = path[:-4] + ".json"
        rec = {"index": i, "path": os.path.relpath(path, _ROOT)}
        if os.path.exists(side):
            with open(side, encoding="utf-8") as fh:
                meta = json.load(fh)
            rec["seed"] = meta.get("seed")
            rec["npz_sha256_matches"] = bool(meta.get("npz_sha256") == sha256_file(path))
        z = np.load(path, allow_pickle=True)
        rec["arrays"] = {k: z[k] for k in z.files}
        chains.append(rec)
    return chains


def pair_series(ch: dict, which: str) -> tuple:
    """(up, dn) series for a sub-test, in the units the criterion is stated in."""
    a = ch["arrays"]
    if which == "occupation":
        return a["l_up"].astype(float) / BETA, a["l_dn"].astype(float) / BETA
    return a["k_up"].astype(float), a["k_dn"].astype(float)


def m1_prime(chains: list, which: str) -> dict:
    """M1' for one cell and one sub-test."""
    zs, sig, det = [], [], []
    for ch in chains:
        up, dn = pair_series(ch, which)
        eu, ed = L1.est(up), L1.est(dn)
        eg = L1.est(up - dn)
        sigma_h = float(math.hypot(eu["error"], ed["error"]))
        sigma_p = float(eg["error"])
        gap = float(eu["value"] - ed["value"])
        rel = rel_sd_of_sigma(eg)
        zs.append(gap / sigma_p)
        sig.append({"sigma_hypot": sigma_h, "sigma_paired": sigma_p,
                    "rho": sigma_p / sigma_h if sigma_h > 0 else None,
                    "rel_sd_of_sigma": rel, "certified": bool(rel <= REL_SD_CERTIFY_MAX),
                    "n_eff": eg["n_eff"], "tau_int": eg["tau_int"], "window": eg["window"],
                    "status": eg["status"]})
        det.append({"chain": ch["index"], "seed": ch.get("seed"), "gap": gap,
                    "z": zs[-1], "z_hypot_frozen": gap / sigma_h,
                    "q_of_difference_series": (abs(eg["tau_int_error"] - eg["binning_error"])
                                               / eg["binning_error"])})
    z = np.asarray(zs, dtype=float)
    m = z.size
    z_pool = float(z.sum() / math.sqrt(m))
    q_het = float((z ** 2).sum())
    p_het = float(_chi2.sf(q_het, m))
    max_abs = float(np.abs(z).max())
    uncertified = [d["chain"] for d, s in zip(det, sig) if not s["certified"]]
    if uncertified:
        verdict = "INCONCLUSIVE"
        why = (f"{len(uncertified)} of {m} chains have an uncertified sigma for the "
               f"{which} difference series (rel_sd(sigma) > {REL_SD_CERTIFY_MAX}); the test has no "
               f"instrument on those chains and cannot fail for that reason")
    elif abs(max_abs) > C_MAX_CHAIN or abs(z_pool) > Z_POOL_CRIT:
        verdict = "FAIL"
        why = (f"max|z| = {max_abs:.4f} vs {C_MAX_CHAIN:.4f} and |Z_pool| = {abs(z_pool):.4f} "
               f"vs {Z_POOL_CRIT:.4f}")
    else:
        verdict = "PASS"
        why = (f"max|z| = {max_abs:.4f} <= {C_MAX_CHAIN:.4f} and |Z_pool| = {abs(z_pool):.4f} "
               f"<= {Z_POOL_CRIT:.4f}")
    # The sweep count at which the uncertified chains would become certifiable, from the measured
    # tau: rel_sd(sigma) ~ 0.5*sqrt(11/n_eff) with n_eff = N/(2 tau), so N ~ 2 tau (11/(4 r^2)).
    fix = None
    if uncertified:
        taus = [s["tau_int"] for s in sig if not s["certified"] and s["tau_int"]]
        if taus:
            need = [2.0 * t * (11.0 / (4.0 * REL_SD_CERTIFY_MAX ** 2)) for t in taus]
            fix = {"worst_chain_tau_int": float(max(taus)),
                   "max_required_n_samples": float(max(need)),
                   "current_n_samples": int(chains[0]["arrays"]["l_up"].size),
                   "multiple_of_current": float(max(need) / chains[0]["arrays"]["l_up"].size)}
    return {"subtest": which, "verdict": verdict, "why": why,
            "m_chains": m, "max_abs_z": max_abs, "c_max_chain": C_MAX_CHAIN,
            "z_pool": z_pool, "z_pool_crit": Z_POOL_CRIT, "q_heterogeneity": q_het,
            "p_heterogeneity": p_het, "uncertified_chains": uncertified,
            "n_uncertified": len(uncertified),
            "rho_median": float(np.median([s["rho"] for s in sig if s["rho"]])),
            "rel_sd_of_sigma_median": float(np.median([s["rel_sd_of_sigma"] for s in sig])),
            "per_chain": det, "per_chain_sigma": sig,
            "uncertified_fix": fix}


def m2_prime(chains: list) -> dict:
    """M2' for one cell: can the errors of the observables the gates rely on be certified?"""
    out = {}
    for o in OBSERVABLES:
        recs = []
        for ch in chains:
            a = ch["arrays"]
            ser = {"M_loc2": a["l_single"], "n_up": a["l_up"],
                   "n_dn": a["l_dn"], "D_occ": a["l_up_dn"]}[o].astype(float) / BETA
            e = L1.est(ser)
            rel = rel_sd_of_sigma(e)
            recs.append({"chain": ch["index"], "q": (abs(e["tau_int_error"] - e["binning_error"])
                                                     / e["binning_error"]),
                         "rel_sd_of_sigma": rel, "certified": bool(rel <= REL_SD_CERTIFY_MAX),
                         "n_eff": e["n_eff"], "tau_int": e["tau_int"], "window": e["window"],
                         "status": e["status"]})
        unc = [r["chain"] for r in recs if not r["certified"]]
        out[o] = {
            "verdict": "CERTIFIED" if not unc else "UNCERTIFIED",
            "n_uncertified": len(unc),
            "rel_sd_of_sigma_median": float(np.median([r["rel_sd_of_sigma"] for r in recs])),
            "q_median": float(np.median([r["q"] for r in recs])),
            "q_max": float(max(r["q"] for r in recs)),
            "n_eff_median": float(np.median([r["n_eff"] for r in recs])),
            "per_chain": recs,
        }
    # The cell-level clause (b) -- the joint family-wise p-value -- lives in results/p6l2_m2.json,
    # because it needs the block bootstrap.  It is merged in by main() so that this file does not
    # silently report half of M2' as if it were the whole of it.
    return out


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", default=OUT)
    args = ap.parse_args(argv)

    print("P6-L2 tasks 4/5 -- apply M1' and M2' to the frozen 72-chain dataset")
    print(f"  critical values: per-chain max |z| <= {C_MAX_CHAIN:.4f}; |Z_pool| <= {Z_POOL_CRIT:.4f}"
          f"; sigma certified if rel_sd <= {REL_SD_CERTIFY_MAX}")

    # Merge in the bootstrap family-wise p-values if the M2 calibration has been run.
    m2_json = os.path.join(_ROOT, "results", "p6l2_m2.json")
    boot_p = {}
    if os.path.exists(m2_json):
        with open(m2_json, encoding="utf-8") as fh:
            m2d = json.load(fh)
        for arm in ("D", "E"):
            for c, r in m2d.get("calibration", {}).get("bootstrap_null_validation", {}) \
                    .get(arm, {}).get("per_cell", {}).items():
                boot_p[c] = r["p_cell_familywise"]
        print(f"  loaded bootstrap family-wise p-values for {len(boot_p)} cells from "
              f"{os.path.relpath(m2_json, _ROOT)}")
    else:
        print("  !! results/p6l2_m2.json absent -- clause (b) of M2' cannot be evaluated here")

    cells_out = {}
    for cell in CELLS:
        chains = load_cell(cell)
        bad = [c["index"] for c in chains if c.get("npz_sha256_matches") is False]
        rec = {"arm": cell[-1], "rung": int(cell.split("ntau")[1].split("_")[0]),
               "npz_hash_mismatches": bad,
               "m1_prime": {s: m1_prime(chains, s) for s in SUBTESTS},
               "m2_prime": m2_prime(chains),
               "m2_prime_clause_b_p_cell": boot_p.get(cell)}
        for o, r in rec["m2_prime"].items():
            p = boot_p.get(cell)
            if p is None:
                r["consistency_verdict"] = "NOT EVALUATED"
            elif p <= 0.05:
                r["consistency_verdict"] = "INCONSISTENT"
            else:
                r["consistency_verdict"] = "CONSISTENT"
            r["family_wise_p"] = p
        cells_out[cell] = rec
        occ = rec["m1_prime"]["occupation"]
        orders = rec["m1_prime"]["order"]
        m2v = {o: r["verdict"] for o, r in rec["m2_prime"].items()}
        print(f"  {cell:16s} M1'occ={occ['verdict']:12s} M1'ord={orders['verdict']:12s} "
              f"(uncert {orders['n_uncertified']:2d}/12) M2'={sorted(set(m2v.values()))} "
              f"p_cell={boot_p.get(cell)}")
        print(f"      occ max|z|={occ['max_abs_z']:6.4f} Z_pool={occ['z_pool']:+7.4f} "
              f"Q={occ['q_heterogeneity']:6.2f} (p={occ['p_heterogeneity']:.3f}) "
              f"rho_med={occ['rho_median']:.4f}")

    # What the frozen gates said, so the re-classification table is exact and not remembered.
    frozen = {}
    if os.path.exists(ANALYSIS):
        with open(ANALYSIS, encoding="utf-8") as fh:
            a = json.load(fh)
        for cell in CELLS:
            c = a.get("cells", {}).get(cell, {})
            m1 = c.get("M1", {})
            m2 = c.get("M2", {})
            pc = m2.get("per_chain", {})
            failing_obs = sorted({o for ch in pc.values()
                                  for o, r in (ch.get("per_observable") or {}).items()
                                  if r.get("status") != "OK"}) if pc else []
            frozen[cell] = {
                "m1_pass": bool(m1.get("pass")),
                "m2_pass": bool(m2.get("pass")),
                "m1_worst_abs_z": m1.get("worst_abs_z"),
                "m1_worst_abs_mean_k_z": m1.get("worst_abs_mean_k_z"),
                "m2_failing_observables": failing_obs,
                "m2_unit": m2.get("unit"), "m2_threshold": m2.get("threshold"),
            }
        print(f"  frozen gate verdicts read from {os.path.relpath(ANALYSIS, _ROOT)}")
        n_m1 = sum(1 for v in frozen.values() if not v["m1_pass"])
        n_m2 = sum(1 for v in frozen.values() if not v["m2_pass"])
        print(f"  frozen M1 fails {n_m1}/6 cells, frozen M2 fails {n_m2}/6 cells")
    print()
    print("  frozen vs revised, per cell:")
    for cell in CELLS:
        f = frozen.get(cell, {})
        r = cells_out[cell]
        f_m1 = "PASS" if f.get("m1_pass") else "FAIL"
        f_m2 = "PASS" if f.get("m2_pass") else "FAIL"
        print(f"    {cell:16s} M1 {f_m1:4s} -> occ {r['m1_prime']['occupation']['verdict']:12s} "
              f"ord {r['m1_prime']['order']['verdict']:12s} | M2 {f_m2:4s} -> "
              f"{sorted(set(v['verdict'] for v in r['m2_prime'].values()))}")

    payload = {
        "stage": "P6-L2", "task": "4/5 -- apply the corrected criteria to the frozen dataset",
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "new_sampling": False,
        "retrospective_only": ("Task 5: this is a retrospective diagnostic re-adjudication.  It "
                               "does not relabel P6-L1, whose verdict stands as recorded in "
                               "docs/P6_L1_decision_report.md."),
        "criterion": {
            "m1_prime": ("per cell and sub-test: z_i = (up_i - dn_i)/sigma_paired_i with "
                         "sigma_paired the tau_int/binning error of the paired difference series; "
                         f"FAIL iff max|z_i| > {C_MAX_CHAIN:.4f} or |Z_pool| > {Z_POOL_CRIT:.4f}; "
                         f"INCONCLUSIVE if any sigma_paired is uncertified "
                         f"(rel_sd > {REL_SD_CERTIFY_MAX})"),
            "m2_prime": ("per cell: clause (a) every observable the gates rely on has a certified "
                         f"error (rel_sd <= {REL_SD_CERTIFY_MAX}); clause (b) the joint block "
                         "bootstrap family-wise p-value over the cell's 4m tests exceeds 0.05"),
            "rel_sd_certify_max": REL_SD_CERTIFY_MAX,
            "c_max_chain": C_MAX_CHAIN, "z_pool_crit": Z_POOL_CRIT,
            "alpha_cell": ALPHA_CELL,
        },
        "inputs": {"p6l1_analysis": {"path": os.path.relpath(ANALYSIS, _ROOT),
                                     "sha256": sha256_file(ANALYSIS)},
                   "p6l2_m2": ({"path": os.path.relpath(m2_json, _ROOT),
                                "sha256": sha256_file(m2_json)} if os.path.exists(m2_json)
                               else None)},
        "frozen_gates_for_comparison": frozen,
        "cells": cells_out,
    }
    with open(args.out, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(payload, fh, indent=1, sort_keys=False)
        fh.write("\n")
    print(f"  -> {os.path.relpath(args.out, _ROOT)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
