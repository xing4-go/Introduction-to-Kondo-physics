"""P6-C / E2-F, Task 2/3 -- run the alternative proposal (arm D) at the one authorized point.

What this does, in order
------------------------
1. **Preconditions that cost no sampler time.**  Verify `results/p6_e2_armC_x1_y6.npz` against the
   `npz_sha256` E2 recorded, and run the frozen baseline check so the 133-file P5 baseline and
   `src/` are known unmodified.
2. **Re-run arm C and compare bitwise** against E2's stored arrays, all seven channels, both chains.
   This is precondition P2 of `docs/P6_E2F_criteria.md`: it proves the arm the comparison is drawn
   against is still reproducible from this tree.  It is done through :func:`p6_e2_run.capture_arm`,
   which runs the chain but writes nothing -- `one_arm` would have written
   `results/p6_e2_armC_x1_y6.*` and overwritten an accepted E2 result.
3. **Run arm D** through :func:`p6_e2_run.one_arm`, i.e. E2's own payload builder, so the artifact
   is shaped identically to arm C's and the comparison is between two runs of one writer rather
   than between two writers.  The artifact keeps the name that builder gives it,
   `results/p6_e2_armD_x1_y6.{npz,json}`; see :func:`register_arm_d` for why renaming it would
   have been the bug rather than the fix.

Erratum: the first execution of this tool ran the sampling to completion and then died in step 4,
because step 4 rebuilt the JSON path from a name invented here instead of using the path
`one_arm` returned.  The arrays on disk are that run's, unmodified -- the crash was after both
files had been written and fsynced.  No re-sampling was performed to repair it; the bookkeeping
was completed by `tools/p6_e2f_finalize_arm_d.py`, which calls the same
:func:`patch_provenance` and :func:`build_manifest` used here.

Why arm D is registered by monkey-patching
------------------------------------------
`tools/p6_e2_run.py` is an accepted E2 result and is not edited.  Both registries it consults are
module-level dicts -- `p6_e2_run.ARMS` for the sampler class and multiplier,
`p6_e2_analyze.ARMS` for the file names -- so arm D is added to them in memory from here.  Nothing
on disk under `tools/p6_e2_*.py` or `src/` changes, which is checkable: the arm D payload carries
E2's `source_digest`, and it must equal arm C's.

The two payload fields that are patched, and why
------------------------------------------------
`one_arm` hardcodes `"experiment": "P6-C/E2"` and
`"criteria": "docs/P6_E2_criteria.md (written before this run)"`.  Both are false for arm D -- it
ran under `docs/P6_E2F_criteria.md` -- and leaving them would put a misleading provenance claim
inside a generated artifact.  Those two fields are rewritten and the E2 builder's original values
are kept beside them under `provenance.rewritten_by_e2f`, with the pre-patch and post-patch sha256
both recorded in the manifest.  No scientific number is touched.

Usage
-----
    python tools/p6_e2f_arm_d.py
"""

from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys
from datetime import datetime, timezone

import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))
_ROOT = os.path.dirname(_HERE)
sys.path.insert(0, os.path.join(_ROOT, "src"))
sys.path.insert(0, _HERE)

import p6_e1_run as e1  # noqa: E402
import p6_e2_analyze as an  # noqa: E402
import p6_e2_run as e2  # noqa: E402
import phase_scan as ps  # noqa: E402
from p5_run import config_from_json  # noqa: E402
from p6_e2f_updates import SplitMergeSampler  # noqa: E402

__all__ = ["register_arm_d", "check_arm_c_reference", "rerun_arm_c", "patch_provenance",
           "build_manifest", "main"]

SAFE = "x1_y6"
POINT = (1.0, 6.0)
CHANNELS = ("k_up", "k_dn", "l_up", "l_dn", "l_up_dn", "l_single", "sign")

#: What arm D changes, in the shape `p6_e2_run.ARMS` expects:
#: ``(sampler class, n_meas multiplier, changed, one-line rationale)``.
ARM_D = (
    SplitMergeSampler,
    1,
    {"move_added": "split_merge (M4), one attempt per spin per sweep, appended last",
     "insert_remove_attempts_per_spin_per_sweep": 3,
     "rng": "own substreams m4_up/m4_dn; M1/M2/M3 streams unperturbed",
     "n_meas": "unchanged (16000 per chain)"},
    "does giving the full sector an O(1) exit improve mixing?  M4 = insert_remove conjugated by "
    "the complement involution",
)


def register_arm_d() -> None:
    """Add arm D to both registries, in memory only.  Idempotent.

    The file names are the ones :func:`p6_e2_run.one_arm` itself writes, which are keyed on the arm
    letter (`p6_e2_armD_x1_y6.*`).  Naming them differently here would have made
    :func:`p6_e2_analyze.load_arm` look for a file that no builder produces -- the defect that made
    the first arm D run fail after its sampling had already been written.  Arm D is identified as an
    E2-F product by the `experiment` field inside the payload, by `rewritten_by_e2f`, and by the
    manifest, not by the file name.
    """
    e2.ARMS["D"] = ARM_D
    an.ARMS["D"] = ("p6_e2_armD_{safe}.json", "p6_e2_armD_{safe}.npz")


def check_arm_c_reference(results: str) -> dict:
    """Precondition P2(a)+(b): the arm C artifact is E2's, and `src/` is untouched.  No sampling."""
    manifest = json.load(open(os.path.join(results, "p6_e2_manifest_armC.json"), encoding="utf-8"))
    # The manifest records one entry per point under "points"; pick arm C's by name rather than by
    # position, so a reordered manifest fails loudly instead of hashing the wrong file.
    entry = [p for p in manifest["points"] if p.get("arm") == "C"]
    if len(entry) != 1:
        raise SystemExit(f"expected exactly one arm C entry in the manifest, found {len(entry)}")
    recorded = entry[0]["npz_sha256"]
    npz_path = os.path.join(results, f"p6_e2_armC_{SAFE}.npz")
    actual = e1.sha256_file(npz_path)
    arm_a = manifest["arm_a_reference"]
    baseline = subprocess.run([sys.executable, "-I", os.path.join(_HERE, "p6_baseline_check.py")],
                              capture_output=True, text=True, cwd=_ROOT)
    return {
        "arm_c_npz_sha256_recorded": recorded,
        "arm_c_npz_sha256_actual": actual,
        "arm_c_npz_unmodified": bool(recorded == actual),
        "arm_a_npz_sha256_recorded": arm_a["npz_sha256"],
        "arm_a_npz_sha256_actual": e1.sha256_file(os.path.join(results, f"p6_e1_{SAFE}.npz")),
        "arm_a_npz_unmodified": bool(
            arm_a["npz_sha256"] == e1.sha256_file(os.path.join(results, f"p6_e1_{SAFE}.npz"))),
        "baseline_check_exit_code": int(baseline.returncode),
        "baseline_check_ok": bool(baseline.returncode == 0),
        "baseline_check_tail": (baseline.stdout or "").strip().splitlines()[-3:],
    }


def rerun_arm_c(point, config) -> dict:
    """Run arm C again and compare bitwise with E2's stored arrays.  Precondition P2(c).

    Uses :func:`p6_e2_run.capture_arm`, not `one_arm`: the latter writes the arm C artifact and
    would overwrite an accepted E2 result.
    """
    chains, wall, cpu, cls = e2.capture_arm("C", point, config)
    stored = an.load_arm("C", SAFE, os.path.join(_ROOT, "results"))["arrays"]
    channels, all_same = {}, True
    for i, ch in enumerate(chains):
        for name in CHANNELS:
            got = np.asarray(getattr(ch, name))
            want = np.asarray(stored[f"ch{i}_{name}"])
            same = bool(got.shape == want.shape and np.array_equal(got, want))
            channels[f"ch{i}/{name}"] = same
            all_same &= same
    return {"class": cls, "wall_seconds": round(wall, 2), "cpu_seconds": round(cpu, 2),
            "channels": channels, "all_bitwise": bool(all_same),
            "n_compared": len(channels)}


def patch_provenance(json_path: str) -> dict:
    """Correct the two payload fields ``one_arm`` hardcodes for E2.

    Returns ``{"pre_sha256", "post_sha256", "payload", "as_written_by_e2_builder"}``.  Refuses to
    run twice: a second pass would record the already-corrected values as E2's originals and lose
    them, and the manifest's `before` hash would then describe a file this tool wrote.
    """
    with open(json_path, encoding="utf-8") as fh:
        payload = json.load(fh)
    if "rewritten_by_e2f" in payload.get("provenance", {}):
        raise SystemExit(f"{json_path} already carries provenance.rewritten_by_e2f; refusing to "
                         "patch a second time (it would overwrite E2's original field values)")
    pre_sha = e1.sha256_file(json_path)
    original = {"experiment": payload.get("experiment"),
                "criteria": payload.get("provenance", {}).get("criteria")}
    payload["experiment"] = "P6-C/E2-F"
    payload["provenance"]["criteria"] = "docs/P6_E2F_criteria.md (written before this run)"
    payload["provenance"]["rewritten_by_e2f"] = {
        "why": ("e2.one_arm hardcodes the E2 experiment name and E2's criteria path; both are "
                "false for arm D and are corrected here.  No scientific value is touched."),
        "as_written_by_e2_builder": original,
    }
    with open(json_path, "w", encoding="utf-8") as fh:
        json.dump(payload, fh, indent=2, sort_keys=True)
        fh.flush()
        os.fsync(fh.fileno())
    return {"pre_sha256": pre_sha, "post_sha256": e1.sha256_file(json_path),
            "payload": payload, "as_written_by_e2_builder": original}


def build_manifest(point, entry, payload, p2, p2c, pre_sha, post_sha, results, extra=None) -> dict:
    """The arm D manifest.  Shared by the fresh-run path and by the completion path, so the two
    cannot describe the same experiment differently."""
    acc = payload["per_chain"]["chain0"]["acceptance"]
    acc1 = payload["per_chain"]["chain1"]["acceptance"]
    manifest = {
        "experiment": "P6-C/E2-F", "task": "2 and 3",
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "criteria": "docs/P6_E2F_criteria.md (written before this run)",
        "point": {"x": POINT[0], "y": POINT[1], "beta": float(point.beta),
                  "n_tau": int(point.n_tau), "U": float(point.U), "eps_d": float(point.eps_d)},
        "preconditions": {"P2_artifact_and_baseline": p2, "P2_arm_c_bitwise_rerun": p2c},
        "arm_d": entry,
        "arm_d_json_sha256_before_patch": pre_sha,
        "arm_d_json_sha256_after_patch": post_sha,
        "arm_d_acceptance_keys_with_split_merge":
            sorted(k for k in set(acc) | set(acc1) if "split_merge" in k),
        "arm_c_reference": {
            "npz": "results/p6_e2_armC_x1_y6.npz",
            "npz_sha256": p2["arm_c_npz_sha256_actual"],
            "wall_seconds_this_process_first_pass": p2c["wall_seconds"],
            "note": ("measured first in this process, so it carries the warm-up; the comparative "
                     "timing uses the second-pass figure from the instrumentation run"),
        },
        "source_digest": payload["provenance"]["source_digest"],
        "source_digest_equals_arm_c": bool(
            payload["provenance"]["source_digest"]
            == an.load_arm("C", SAFE, results)["payload"]["provenance"]["source_digest"]),
    }
    if extra:
        manifest.update(extra)
    return manifest


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--results", default=os.path.join(_ROOT, "results"))
    args = ap.parse_args(argv)
    register_arm_d()

    cfg, _, _ = config_from_json(os.path.join(_ROOT, "config", "p5_coarse.json"))
    point = ps.point_of(POINT[0], POINT[1], cfg.beta, cfg.n_tau, cfg.gamma, cfg.D)
    print(f"point (x, y) = {POINT}; n_therm={cfg.n_therm} n_meas={cfg.n_meas} seeds={cfg.seeds}")

    # ---------------------------------------------------------------- 1. free preconditions
    print("\n[1/4] precondition P2(a,b): arm C artifact hash + baseline check (no sampling) ...")
    p2 = check_arm_c_reference(args.results)
    print(f"  arm C npz unmodified: {p2['arm_c_npz_unmodified']}")
    print(f"  baseline check exit {p2['baseline_check_exit_code']} "
          f"ok={p2['baseline_check_ok']}")
    print(f"  arm A npz unmodified: {p2['arm_a_npz_unmodified']}")
    if not (p2["arm_c_npz_unmodified"] and p2["arm_a_npz_unmodified"] and p2["baseline_check_ok"]):
        print("\nSTOP: the arm C reference is not E2's artifact, or the baseline is modified.  "
              "P2 fails and no arm D comparison may be drawn against it.")
        return 1

    # ---------------------------------------------------------------- 2. arm C rerun (P2c)
    print("\n[2/4] precondition P2(c): re-run arm C and compare bitwise with E2's arrays ...")
    p2c = rerun_arm_c(point, cfg)
    print(f"  {p2c['class']}  {p2c['n_compared']} channel comparisons, all bitwise: "
          f"{p2c['all_bitwise']}  (wall {p2c['wall_seconds']} s, cpu {p2c['cpu_seconds']} s)")
    for k, v in p2c["channels"].items():
        if not v:
            print(f"    DIFFERS: {k}")
    if not p2c["all_bitwise"]:
        print("\nSTOP: re-run arm C does not reproduce E2's stored trajectory.  P2 fails.")
        return 1

    # ---------------------------------------------------------------- 3. arm D
    print("\n[3/4] arm D: split_merge added to the arm C protocol ...")
    entry = e2.one_arm("D", point, cfg, args.results)

    # ---------------------------------------------------------------- 4. provenance patch
    print("\n[4/4] recording provenance ...")
    # Take the path from the entry `one_arm` returned, never from a name built here: the builder
    # owns the file name, and reconstructing it is how the first arm D run came to patch a file
    # that did not exist after its sampling had already been written.
    json_path = os.path.join(_ROOT, entry["json"])
    patched = patch_provenance(json_path)
    payload, pre_sha, post_sha = patched["payload"], patched["pre_sha256"], patched["post_sha256"]
    entry["json_sha256"] = post_sha

    # The added move must be visible in the payload, or P4 cannot be evaluated.
    for cname in ("chain0", "chain1"):
        for k in sorted(payload["per_chain"][cname]["acceptance"]):
            print(f"  {cname} {k:<28} {payload['per_chain'][cname]['acceptance'][k]}")

    manifest = build_manifest(point, entry, payload, p2, p2c, pre_sha, post_sha, args.results)
    out = os.path.join(args.results, "p6_e2f_armD_manifest.json")
    with open(out, "w", encoding="utf-8") as fh:
        json.dump(e1.plain(manifest), fh, indent=2, sort_keys=True)
    print(f"\n  source digest equals arm C's (src/ and tools/ unchanged by construction): "
          f"{manifest['source_digest_equals_arm_c']}")
    print(f"wrote {e1.rel_to_root(out)}")
    print(f"wrote {e1.rel_to_root(json_path)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
