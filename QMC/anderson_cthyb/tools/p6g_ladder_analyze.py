"""P6-G, section 3 -- apply the criteria fixed in `docs/P6_G_criteria.md` to the ladder rungs.

Nothing here decides anything the criteria did not already fix.  The tests are transcribed, not
chosen: T1 is the weighted three-point trend test on `delta(h) = M_loc^2(h) - M_loc^2_ED`, T2 is the
flatness comparison between the two extreme rungs, T3 is the significance of the arm C - arm D
difference at each rung.

**Erratum, recorded rather than repaired.**  The frozen criteria state T1's sign clause as *"`b` and
`delta_arm(h_64)` have opposite signs"*.  That is arithmetically wrong for the model the same
sentence describes: if the lattice offset is `O(h)` then `delta(h) = a + b h` with `delta(h_64)`
carrying the **same** sign as `b`.  The intent is unambiguous in the prose that follows it -- *"the
offset must shrink toward zero as `h` shrinks"* -- but the letter of the test is not.  The
criteria file is **not** amended after the fact; both readings are computed and both are reported,
and neither the pass nor the fail is allowed to rest on the clause in dispute.

Usage
-----
    python tools/p6g_ladder_analyze.py
"""

from __future__ import annotations

import argparse
import json
import os
import sys
from datetime import datetime, timezone

import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))
_ROOT = os.path.dirname(_HERE)
sys.path.insert(0, os.path.join(_ROOT, "src"))
sys.path.insert(0, _HERE)

import p6_e1_run as e1  # noqa: E402

__all__ = ["fit_trend", "t1", "main"]

M_LOC_ED = 0.2936310545


def fit_trend(h: np.ndarray, y: np.ndarray, sigma: np.ndarray) -> dict:
    """Weighted least squares `y = a + b h`.  Returns the fit and the errors on both coefficients."""
    w = 1.0 / sigma ** 2
    S, Sx = w.sum(), (w * h).sum()
    Sy, Sxx, Sxy = (w * y).sum(), (w * h * h).sum(), (w * h * y).sum()
    denom = S * Sxx - Sx * Sx
    b = (S * Sxy - Sx * Sy) / denom
    a = (Sxx * Sy - Sx * Sxy) / denom
    sigma_b = float(np.sqrt(S / denom))
    sigma_a = float(np.sqrt(Sxx / denom))
    chi2 = float((w * (y - (a + b * h)) ** 2).sum())
    return {"a": float(a), "b": float(b), "sigma_a": sigma_a, "sigma_b": sigma_b,
            "chi2": chi2, "dof": int(y.size - 2),
            "chi2_per_dof": chi2 / max(1, y.size - 2)}


def t1(rungs: list, key: str = "delta_vs_ED", err_key: str = "error") -> dict:
    """The predeclared trend test, evaluated under both readings of its sign clause."""
    h = np.array([r["h"] for r in rungs])
    y = np.array([r[key] for r in rungs])
    s = np.array([r["estimates"]["M_loc^2"][err_key] for r in rungs])
    fit = fit_trend(h, y, s)
    h64 = 10.0 / 64.0
    # The anchor offset is read off the n_tau = 64 rung directly.  `np.interp` is not used: the
    # rungs reach here sorted by n_tau, i.e. with h *descending*, and `np.interp` silently returns
    # the wrong rung for a descending `xp` -- it did, giving a shrinkage fraction of 2.000 where the
    # synthetic linear case requires 1.000.
    anchor = [r["delta_vs_ED"] for r in rungs if r["n_tau"] == 64]
    if not anchor:
        return {"applicable": False, "why": "the n_tau = 64 anchor rung is required for T1"}
    delta64 = float(anchor[0])
    b, sb = fit["b"], fit["sigma_b"]
    resolved = bool(abs(b) >= 2.0 * sb)
    magnitude = bool(abs(b) * h64 >= 0.5 * abs(delta64))
    same_sign = bool(np.sign(b) == np.sign(delta64))
    opposite_sign = bool(np.sign(b) == -np.sign(delta64))
    return {
        "fit": fit, "h": h.tolist(), "delta": y.tolist(), "sigma": s.tolist(),
        "delta_at_h64": delta64,
        "clause_1_slope_resolved_2sigma": resolved,
        "clause_2_as_written_opposite_signs": opposite_sign,
        "clause_2_as_intended_same_sign": same_sign,
        "clause_3_half_the_offset": magnitude,
        "PASS_literal": bool(resolved and opposite_sign and magnitude),
        "PASS_intended": bool(resolved and same_sign and magnitude),
        "shrinkage_fraction": float(abs(b) * h64 / abs(delta64)) if delta64 else None,
        "reading_disagrees": bool((resolved and magnitude)
                                  and (opposite_sign != same_sign)),
    }


def t2(rungs: list) -> dict:
    """Flatness: is the offset the same at the two extreme rungs, within 2 sigma?"""
    by_n = {r["n_tau"]: r for r in rungs}
    if 32 not in by_n or 128 not in by_n:
        return {"applicable": False, "why": "the two extreme rungs are both required"}
    d32 = by_n[32]["delta_vs_ED"]
    d128 = by_n[128]["delta_vs_ED"]
    s32 = by_n[32]["estimates"]["M_loc^2"]["error"]
    s128 = by_n[128]["estimates"]["M_loc^2"]["error"]
    diff = d32 - d128
    sd = float(np.hypot(s32, s128))
    return {"applicable": True, "delta_h32": d32, "delta_h128": d128,
            "difference": diff, "sigma_difference": sd,
            "z": float(diff / sd) if sd else None,
            "h_independent_within_2sigma": bool(abs(diff) < 2.0 * sd)}


def t3(arm_c: list, arm_d: list) -> dict:
    """Is arm D - arm C resolved at any rung, and does it move with h?"""
    c = {r["n_tau"]: r for r in arm_c}
    d = {r["n_tau"]: r for r in arm_d}
    rows, any_resolved = {}, False
    for n in sorted(set(c) & set(d)):
        cv, ce = c[n]["estimates"]["M_loc^2"]["value"], c[n]["estimates"]["M_loc^2"]["error"]
        dv, de = d[n]["estimates"]["M_loc^2"]["value"], d[n]["estimates"]["M_loc^2"]["error"]
        diff = dv - cv
        sd = float(np.hypot(ce, de))       # the two arms use the same seeds but different move
        z = diff / sd if sd else None      # sets, so the trajectories are not paired; E2-F used
        rows[str(n)] = {"M_C": cv, "sigma_C": ce, "M_D": dv, "sigma_D": de,   # the same assumption
                        "difference": diff, "sigma_difference": sd, "z": float(z),
                        "resolved_2sigma": bool(abs(z) >= 2.0)}
        any_resolved |= bool(abs(z) >= 2.0)
    return {"per_rung": rows, "resolved_at_some_rung": any_resolved}


def _fmt_row(r: dict) -> str:
    e = r["estimates"]
    return (f"  {r['n_tau']:>4}  {r['h']:.6f}  {e['M_loc^2']['value']:.6f} +- "
            f"{e['M_loc^2']['error']:.6f}  {r['delta_vs_ED']:+.6f}  "
            f"{r['sectors']['dn']['P_full']:.5f}  {r['spin_asymmetry_n_up_minus_n_dn'][0]:+.5f}  "
            f"{e['M_loc^2']['tau_int']:8.1f}  {e['M_loc^2']['n_eff']:8.1f}  "
            f"{r['chi2_over_chains']['M_loc^2']['ratio']:.2f}  "
            f"{r['acquisition']['wall_seconds']:.0f}s")


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--results", default=os.path.join(_ROOT, "results"))
    ap.add_argument("--out", default=os.path.join(_ROOT, "results"))
    args = ap.parse_args(argv)

    ladders = {}
    for arm in ("C", "D"):
        path = os.path.join(args.results, f"p6g_ladder_arm{arm}.json")
        with open(path, encoding="utf-8") as fh:
            ladders[arm] = json.load(fh)
        ladders[arm]["_sha256"] = e1.sha256_file(path)

    out = {"experiment": "P6-G", "task": "section 3 analysis",
           "criteria": "docs/P6_G_criteria.md",
           "criteria_sha256": e1.sha256_file(os.path.join(_ROOT, "docs", "P6_G_criteria.md")),
           "created_utc": datetime.now(timezone.utc).isoformat(),
           "M_loc^2_ED_continuum": M_LOC_ED,
           "ladder_sha256": {a: ladders[a]["_sha256"] for a in ladders},
           "budget": {"sampler_wall_seconds_total":
                      round(sum(l["wall_seconds"] for l in ladders.values()), 2),
                      "authorised_max_seconds": 1200.0, "workers": 2}}

    print("P6-G section 3 -- h-ladder analysis against the predeclared criteria")
    print(f"  wall clock: {out['budget']['sampler_wall_seconds_total']:.1f} s of "
          f"{out['budget']['authorised_max_seconds']:.0f} s authorised, "
          f"{out['budget']['workers']} workers\n")

    for arm in ("C", "D"):
        L = ladders[arm]
        L["rungs"].sort(key=lambda r: r["n_tau"])
        print(f"arm {arm}  ({L['status']}, rungs {L['rungs_completed']})")
        print(f"  ntau       h   M_loc^2        sigma    delta_vs_ED  P(full)_dn  n_up-n_dn   "
              f"tau_int     N_eff   chi2/dof  wall")
        for r in L["rungs"]:
            print(_fmt_row(r))
        anchor = [r for r in L["rungs"] if r["n_tau"] == 64]
        if anchor:
            chk = anchor[0].get("bitwise_vs_stored_artifact", {})
            print(f"  anchor precondition (fresh n_tau=64 == stored artifact, bitwise): "
                  f"{chk.get('all_bitwise')} ({chk.get('n_compared')} comparisons)")
        print()

    print("T1 -- trend of the offset with h (discretisation-dominated iff resolved and shrinking)")
    for arm in ("C", "D"):
        r = t1(ladders[arm]["rungs"])
        out[f"T1_arm{arm}"] = r
        if not r.get("applicable", True):
            print(f"  arm {arm}: not applicable ({r['why']})")
            continue
        print(f"  arm {arm}: delta(h) = {r['fit']['a']:+.6f} + ({r['fit']['b']:+.4f} "
              f"+- {r['fit']['sigma_b']:.4f}) h   chi2/dof {r['fit']['chi2_per_dof']:.2f}")
        print(f"    slope resolved at 2sigma: {r['clause_1_slope_resolved_2sigma']}   "
              f"shrinks by >=half: {r['clause_3_half_the_offset']} "
              f"({r['shrinkage_fraction']:.2f})")
        print(f"    sign clause as WRITTEN (opposite): {r['clause_2_as_written_opposite_signs']}"
              f"   as INTENDED (same): {r['clause_2_as_intended_same_sign']}")
        print(f"    -> T1 PASS literal: {r['PASS_literal']}   T1 PASS intended: "
              f"{r['PASS_intended']}")
    print()

    print("T2 -- flatness between the two extreme rungs")
    for arm in ("C", "D"):
        r = t2(ladders[arm]["rungs"])
        out[f"T2_arm{arm}"] = r
        if r["applicable"]:
            print(f"  arm {arm}: delta(32) - delta(128) = {r['difference']:+.6f} "
                  f"+- {r['sigma_difference']:.6f}  (z = {r['z']:+.2f})  "
                  f"h-independent within 2sigma: {r['h_independent_within_2sigma']}")
        else:
            print(f"  arm {arm}: not applicable ({r['why']})")
    print()

    print("T3 -- arm D minus arm C")
    r = t3(ladders["C"]["rungs"], ladders["D"]["rungs"])
    out["T3"] = r
    for n, row in r["per_rung"].items():
        print(f"  n_tau {n:>4}: D - C = {row['difference']:+.6f} +- {row['sigma_difference']:.6f} "
              f"(z = {row['z']:+.2f})  resolved: {row['resolved_2sigma']}")
    print(f"  resolved at some rung: {r['resolved_at_some_rung']}\n")

    path = os.path.join(args.out, "p6g_ladder_analysis.json")
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(e1.plain(out), fh, indent=2, sort_keys=True)
        fh.flush()
        os.fsync(fh.fileno())
    print(f"wrote {e1.rel_to_root(path)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
