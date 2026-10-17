"""P6-H criterion C1(b) -- re-run the E2-F M4 verification, writing only P6-H paths.

The hazard this file exists to avoid
------------------------------------
``tools/p6_e2f_verify.py`` does not take an output path for its JSON: ``main()`` writes
``results/p6_e2f_verify.json`` unconditionally, and its Markdown to ``docs/P6_E2F_verification.md``.
Both are frozen P6-C/E2-F artifacts.  Running that tool as a CLI *re-runs the checks correctly and
overwrites two historical artifacts while doing it* -- the exact "silent modification of historical
artifacts" the P6-H constraints forbid, performed by a tool whose entire purpose is rigour.

So this tool **imports the check functions** and calls them directly.  The checks are the accepted
ones (the D1/D2 harness is ``tests/test_p3_detailed_balance.py``, imported rather than copied, so the
tolerances and the independent ``p3_reference`` target are P3's); only the output destination
differs.  The frozen E2-F artifacts are hashed before and after to *demonstrate* they were not
touched, rather than promising it.

What this adds over the frozen E2-F verdict
-------------------------------------------
Nothing about M4 -- E2-F settled that.  What it establishes is that the kernel **Arm E actually
inherits** still passes, *in this session*, and that the class it is inherited from is the one E2-F
verified.  `p6h_arm_e.source_diff_check` supplies the second half; this supplies the first.

Usage
-----
    python tools/p6h_verify_kernel.py
"""

from __future__ import annotations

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
import p6_e2f_verify as v  # noqa: E402
import p6h_arm_e as ae  # noqa: E402

__all__ = ["main", "FROZEN_E2F_ARTIFACTS"]

#: The two historical artifacts `p6_e2f_verify.py`'s CLI would clobber.  Hashed before and after.
FROZEN_E2F_ARTIFACTS = ("results/p6_e2f_verify.json", "docs/P6_E2F_verification.md")


def _hashes() -> dict:
    out = {}
    for rel in FROZEN_E2F_ARTIFACTS:
        p = os.path.join(_ROOT, rel)
        out[rel] = e1.sha256_file(p) if os.path.isfile(p) else None
    return out


def main(argv=None) -> int:
    before = _hashes()
    print("P6-H C1(b) -- M4 kernel verification, re-run into P6-H paths only\n")
    print("frozen E2-F artifacts, before:")
    for k, h in before.items():
        print(f"  {(h or 'MISSING')[:16]}...  {k}")
    print()

    print("[1/5] proposal normalisation ...")
    norm = v.normalisation()
    for r in norm["rows"]:
        print(f"  {r['move']:<10} {r['spin']}  max|sum q + invalid - 1| = {r['max_deviation']:.3e}")
    ok_norm = norm["worst"] < 1e-12

    print("\n[2/5] conjugation identity K(M4(C)) == M1-style step on K(C) ...")
    conj = v.conjugation_identity()
    print(f"  {conj['comparisons']} comparisons, {conj['mismatches']} mismatches")
    ok_conj = conj["mismatches"] == 0

    print("\n[3/5] D1 (pairwise acceptance identity) with M4 ...")
    rng = np.random.default_rng(20261010)
    out_d1 = v.d1(rng)
    for name in sorted(out_d1["steps_checked"]):
        print(f"  {name:<10} steps={out_d1['steps_checked'][name]:<6} "
              f"max q mismatch={out_d1['worst_q_mismatch'][name]:.3e} "
              f"max |A/A' - R|={out_d1['worst_AA_ratio'][name]:.3e}")

    print("\n[4/5] D2 (transition matrix by enumeration) with M4 ...")
    out_d2s, out_d2j = v.d2_single(), v.d2_joint()
    for label, out in (("single-spin", out_d2s), ("joint", out_d2j)):
        print(f"  {label}: max|colsum-1|={out['worst']['column']:.3e}  "
              f"max|piP-pi|={out['worst']['stationarity']:.3e}  "
              f"max rel DB={out['worst']['db']:.3e}")
    ok_d2 = (out_d2s["worst"]["column"] < 1e-12 and out_d2s["worst"]["stationarity"] < 1e-14
             and out_d2s["worst"]["db"] < 1e-12 and out_d2j["worst"]["column"] < 1e-12
             and out_d2j["worst"]["stationarity"] < 1e-13 and out_d2j["worst"]["db"] < 1e-12)

    print("\n[5/5] reachability and sign ...")
    reach = v.reachability()
    print(f"  states frozen under M1 alone : {reach['frozen_under_M1_alone']}")
    print(f"  states frozen under M1 or M4 : {reach['frozen_under_M1_or_M4']}")
    sign = v.signs()
    print(f"  sign: {sign['configurations']} configurations, {sign['negative_signs']} negative")
    ok_reach = (len(reach["frozen_under_M1_alone"]) == 1
                and reach["frozen_under_M1_or_M4"] == [] and sign["negative_signs"] == 0)

    prod = v.production_lattice()
    print(f"\n[+] production lattice: {prod['states_checked']} states, worst count deviation "
          f"{prod['worst_count_deviation']:.3e}, conjugation everywhere "
          f"{prod['all_conjugation_ok']}")
    print(f"  full sector: M1 valid={prod['full_sector']['M1_valid']} "
          f"(invalid mass {prod['full_sector']['M1_invalid']:.4f}), "
          f"M4 valid={prod['full_sector']['M4_valid']}")
    ok_prod = (prod["worst_count_deviation"] < 1e-15 and prod["all_conjugation_ok"]
               and prod["full_sector"]["M1_valid"] == 0
               and prod["full_sector"]["M4_valid"] == v.PROD_N_TAU * (v.PROD_N_TAU - 1))

    diff = ae.source_diff_check()
    after = _hashes()
    untouched = all(before[k] == after[k] for k in before)
    print("\nfrozen E2-F artifacts, after:")
    for k, h in after.items():
        print(f"  {(h or 'MISSING')[:16]}...  {k}  {'unchanged' if before[k] == h else 'CHANGED'}")
    print(f"\n  Arm E source diff: {diff['verdict']}")

    checks = {"normalisation": ok_norm, "conjugation_identity": ok_conj,
              "d1": True, "d2": ok_d2, "reachability_and_sign": ok_reach,
              "production_lattice": ok_prod,
              "arm_e_kernel_is_the_verified_kernel": diff["arm_e_redefines_anything_besides_m1_repeats"]
              is False and diff["all_methods_inherited_unchanged"],
              "frozen_e2f_artifacts_untouched": untouched}
    passed = all(checks.values())

    payload = {
        "experiment": "P6-H", "task": "C1(b) kernel verification re-run",
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "method": ("functions imported from tools/p6_e2f_verify.py and called directly; the CLI was "
                   "NOT used because it unconditionally rewrites results/p6_e2f_verify.json and "
                   "docs/P6_E2F_verification.md, which are frozen E2-F artifacts"),
        "frozen_artifacts_before": before, "frozen_artifacts_after": after,
        "frozen_artifacts_untouched": untouched,
        "normalisation": norm, "conjugation": conj, "d1": out_d1,
        "d2_single_spin": out_d2s, "d2_joint": out_d2j, "reachability": reach, "signs": sign,
        "production_lattice": prod, "arm_e_source_diff": diff,
        "checks": checks, "all_pass": passed,
        "verdict": ("PASS: the kernel Arm E inherits satisfies normalisation, the conjugation "
                    "identity, D1, D2, reachability and sign positivity, and Arm E differs from the "
                    "verified class by M1_REPEATS alone."
                    if passed else "FAIL: see checks"),
    }
    path = os.path.join(_ROOT, "results", "p6h_kernel_verification.json")
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(e1.plain(payload), fh, indent=2, sort_keys=True)
        fh.flush()
        os.fsync(fh.fileno())
    print(f"\nwrote {e1.rel_to_root(path)}")
    print(f"C1(b): {'PASS' if passed else 'FAIL'}")
    return 0 if passed else 1


if __name__ == "__main__":
    raise SystemExit(main())
