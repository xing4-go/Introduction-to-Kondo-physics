"""P6-C / E2-F -- complete the arm D run whose sampling succeeded but whose bookkeeping crashed.

Why this file exists
--------------------
`tools/p6_e2f_arm_d.py` ran its 73.5 s of sampling to completion -- `one_arm` wrote
`results/p6_e2_armD_x1_y6.npz` and `.json` and fsynced both -- and then died in step 4 with
`FileNotFoundError`, because step 4 rebuilt the JSON path from a name invented in the tool rather
than using the path `one_arm` had returned.  The bug is fixed in that tool; this one exists so the
already-paid-for sampling is not run a second time.

What it does **not** do
-----------------------
It does not sample.  Re-running arm D would spend 73.5 s of an authorized 15-minute budget to
reproduce arrays that are already on disk, byte for byte, from a deterministic seed.  It calls
:func:`p6_e2f_arm_d.patch_provenance` and :func:`p6_e2f_arm_d.build_manifest` -- the same two
functions the fresh-run path calls -- so the artifact and the manifest cannot describe the
experiment differently depending on which path produced them, and it refuses to patch an artifact
that has already been patched.

Precondition P2, honestly split
-------------------------------
P2(a) and P2(b) -- the arm C artifact hash, the arm A artifact hash, the frozen baseline check --
are recomputed here from scratch, because they cost no sampler time.  P2(c), the bitwise re-run of
arm C, **is** sampler time and was already executed by the crashed run; its outcome is read from
that run's stdout, saved verbatim as `results/_p6_e2f_armD_run.log`, and the log's sha256 is
recorded in the manifest.  The parse is strict: a log that does not match the expected lines is a
hard failure, so a wrong or truncated log cannot silently yield a manifest asserting P2(c) passed.

Usage
-----
    python tools/p6_e2f_finalize_arm_d.py
"""

from __future__ import annotations

import argparse
import json
import os
import re
import sys
from datetime import datetime, timezone

_HERE = os.path.dirname(os.path.abspath(__file__))
_ROOT = os.path.dirname(_HERE)
sys.path.insert(0, os.path.join(_ROOT, "src"))
sys.path.insert(0, _HERE)

import p6_e1_run as e1  # noqa: E402
import p6_e2_analyze as an  # noqa: E402
import phase_scan as ps  # noqa: E402
from p5_run import config_from_json  # noqa: E402
from p6_e2f_arm_d import (POINT, SAFE, build_manifest, check_arm_c_reference,  # noqa: E402
                          patch_provenance, register_arm_d)

__all__ = ["parse_p2c_from_log", "main"]

#: The lines the crashed run printed for P2(c), matched exactly.  Anchored and strict on purpose:
#: a log missing or reworded is a hard failure, never a silently absent precondition.
_P2C_RE = re.compile(
    r"^\s*(?P<cls>\S+)\s+(?P<n>\d+) channel comparisons, all bitwise: (?P<ok>True|False)"
    r"\s+\(wall (?P<wall>[\d.]+) s, cpu (?P<cpu>[\d.]+) s\)\s*$",
    re.MULTILINE)

CHANNELS = ("k_up", "k_dn", "l_up", "l_dn", "l_up_dn", "l_single", "sign")


def parse_p2c_from_log(log_path: str) -> dict:
    """Read the arm C re-run verdict out of the crashed run's stdout.  Fails loudly on any miss."""
    with open(log_path, encoding="utf-8") as fh:
        text = fh.read()
    hits = list(_P2C_RE.finditer(text))
    if len(hits) != 1:
        raise SystemExit(f"expected exactly one arm C bitwise line in {log_path}, found "
                         f"{len(hits)}; refusing to assert P2(c) from this log")
    m = hits[0]
    if m["ok"] != "True":
        raise SystemExit(f"{log_path} records a FAILED bitwise comparison; P2(c) fails and no "
                         "arm D comparison may be drawn")
    n_compared = int(m["n"])
    if n_compared != 2 * len(CHANNELS):
        raise SystemExit(f"{log_path} reports {n_compared} channel comparisons, expected "
                         f"{2 * len(CHANNELS)}; the log is not from the arm D run")
    return {
        "class": m["cls"],
        "n_compared": n_compared,
        "all_bitwise": True,
        "wall_seconds": float(m["wall"]),
        "cpu_seconds": float(m["cpu"]),
        "source": "results/_p6_e2f_armD_run.log",
        "source_sha256": e1.sha256_file(log_path),
        "note": ("executed by the crashed arm D run, not by this tool: it is sampler time and is "
                 "not spent twice.  The per-channel booleans are not in the log and are reported "
                 "as the aggregate verdict the run printed."),
    }


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--results", default=os.path.join(_ROOT, "results"))
    args = ap.parse_args(argv)
    register_arm_d()

    arm_d_json = os.path.join(args.results, f"p6_e2_armD_{SAFE}.json")
    arm_d_npz = os.path.join(args.results, f"p6_e2_armD_{SAFE}.npz")
    log_path = os.path.join(args.results, "_p6_e2f_armD_run.log")
    manifest_path = os.path.join(args.results, "p6_e2f_armD_manifest.json")

    for path in (arm_d_json, arm_d_npz, log_path):
        if not os.path.exists(path):
            raise SystemExit(f"missing {e1.rel_to_root(path)}; nothing to complete")
    if os.path.exists(manifest_path):
        raise SystemExit(f"{e1.rel_to_root(manifest_path)} already exists; refusing to overwrite "
                         "an existing manifest")

    # The artifact must be the one this tool believes it is: arm D, and not yet patched.
    with open(arm_d_json, encoding="utf-8") as fh:
        pre = json.load(fh)
    if pre.get("arm") != "D" or pre.get("sampler_class") != "SplitMergeSampler":
        raise SystemExit(f"{arm_d_json} is arm {pre.get('arm')!r} class "
                         f"{pre.get('sampler_class')!r}, not arm D / SplitMergeSampler")
    if "rewritten_by_e2f" in pre.get("provenance", {}):
        raise SystemExit(f"{arm_d_json} is already patched; use the manifest it implies")

    # ------------------------------------------------------------ P2, split by cost
    print("[1/3] P2(a,b): arm C / arm A artifact hashes + frozen baseline check (no sampling) ...")
    p2 = check_arm_c_reference(args.results)
    print(f"  arm C npz unmodified: {p2['arm_c_npz_unmodified']}")
    print(f"  arm A npz unmodified: {p2['arm_a_npz_unmodified']}")
    print(f"  baseline check exit {p2['baseline_check_exit_code']} ok={p2['baseline_check_ok']}")
    if not (p2["arm_c_npz_unmodified"] and p2["arm_a_npz_unmodified"] and p2["baseline_check_ok"]):
        print("\nSTOP: precondition P2(a,b) fails.")
        return 1

    print("\n[2/3] P2(c): arm C bitwise re-run, read from the crashed run's log ...")
    p2c = parse_p2c_from_log(log_path)
    print(f"  {p2c['class']}  {p2c['n_compared']} channel comparisons, all bitwise: "
          f"{p2c['all_bitwise']}  (wall {p2c['wall_seconds']} s, cpu {p2c['cpu_seconds']} s)")
    print(f"  log sha256 {p2c['source_sha256'][:16]}...")

    # ------------------------------------------------------------ provenance patch
    print("\n[3/3] provenance patch + manifest ...")
    patched = patch_provenance(arm_d_json)
    payload = patched["payload"]
    print(f"  experiment: {patched['as_written_by_e2_builder']['experiment']!r} -> "
          f"{payload['experiment']!r}")
    print(f"  criteria:   ... -> {payload['provenance']['criteria']!r}")

    entry = {
        "arm": "D", "safe_key": SAFE, "key": payload["key"],
        "n_meas_per_chain": payload["n_meas_per_chain"],
        "wall_seconds": payload["provenance"]["wall_seconds"],
        "cpu_seconds": payload["provenance"]["cpu_seconds"],
        "npz": e1.rel_to_root(arm_d_npz), "json": e1.rel_to_root(arm_d_json),
        "npz_sha256": e1.sha256_file(arm_d_npz), "json_sha256": patched["post_sha256"],
        "source_digest": payload["provenance"]["source_digest"],
        "proposal_modification": payload["proposal_modification"],
        "sampler_class": payload["sampler_class"],
        "order_up_pooled": payload["estimates"]["order_up"]["value"],
        "order_dn_pooled": payload["estimates"]["order_dn"]["value"],
        "mean_sign": payload["estimates"]["mean_sign"]["value"],
    }
    cfg, _, _ = config_from_json(os.path.join(_ROOT, "config", "p5_coarse.json"))
    point = ps.point_of(POINT[0], POINT[1], cfg.beta, cfg.n_tau, cfg.gamma, cfg.D)

    manifest = build_manifest(point, entry, payload, p2, p2c,
                              patched["pre_sha256"], patched["post_sha256"], args.results,
                              extra={
        "completed_by": "tools/p6_e2f_finalize_arm_d.py",
        "completion_note": (
            "arm D's sampling and both artifacts were written by tools/p6_e2f_arm_d.py, which then "
            "crashed in its step 4 on a path it had built itself.  This manifest was written by "
            "the completion tool, without re-sampling.  Step 4 of p6_e2f_arm_d.py is fixed; both "
            "paths call the same patch_provenance/build_manifest."),
        "arm_d_json_sha256_unpatched": patched["pre_sha256"],
        "arm_d_json_sha256_patched": patched["post_sha256"],
        "arm_d_json_sha256_after_patch": patched["post_sha256"],
        "arm_d_payload_as_written_by_e2_builder": patched["as_written_by_e2_builder"],
        "arm_d_run_log": {"path": "results/_p6_e2f_armD_run.log",
                          "sha256": p2c["source_sha256"]},
        "created_utc": datetime.now(timezone.utc).isoformat(),
    })
    with open(manifest_path, "w", encoding="utf-8") as fh:
        json.dump(e1.plain(manifest), fh, indent=2, sort_keys=True)
        fh.flush()
        os.fsync(fh.fileno())
    print(f"\n  artifact + manifest written; source digest equals arm C's: "
          f"{manifest['source_digest_equals_arm_c']}")
    print(f"  wrote {e1.rel_to_root(manifest_path)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
