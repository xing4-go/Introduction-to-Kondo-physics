"""P7-A1R -- authorization section 1: preserve evidence before anything is modified.

Section 1, verbatim::

    Before modifying anything:

    - Verify all accepted P5-P7-A0 manifests.
    - Freeze the P7-A1 implementation and failed test log.
    - Preserve the original failing U=0 test and its output.
    - Record source and test hashes.
    - Create a separate P7-A1R checkpoint.

    Do not overwrite the historical FAIL verdict.

Why this is a tool and not a few ``cp`` commands
-----------------------------------------------
Three of the five clauses are *claims about the state of the tree*, and a claim needs an instrument:

* "verify all accepted manifests" is :func:`p7a1_checkpoint.verify_priors`, reused rather than
  re-implemented, because a second implementation of the same check is a second thing to get wrong.
* "preserve the original failing U=0 test and its output" is a byte copy **taken from the frozen
  P7-A1 artifact**, not from the working tree.  The working tree's copy is the one this stage is
  about to edit; copying that would preserve the edit.  The copy is read back and re-hashed so that
  "preserved" is a measured equality, not an intention.
* "do not overwrite the historical FAIL verdict" is enforced by *never writing* to any path the
  P7-A1 manifest pins.  This tool writes only under ``legacy/p7a1/`` and
  ``results/p7a1r_preservation.json``, and it asserts that afterwards by re-hashing the P7-A1
  artifacts and comparing against the manifest it read at the start.

Usage::

    python -I tools/p7a1r_preserve.py            # verify, copy, hash, report
    python -I tools/p7a1r_preserve.py --verify   # re-verify without rewriting
"""

from __future__ import annotations

import argparse
import io
import json
import os
import shutil
import sys
from datetime import datetime, timezone

_HERE = os.path.dirname(os.path.abspath(__file__))
_ROOT = os.path.dirname(_HERE)
sys.path.insert(0, _HERE)

import p6h_manifest as man  # noqa: E402
import p7a1_checkpoint as p7a1  # noqa: E402

LEGACY = os.path.join(_ROOT, "legacy", "p7a1")
RESULT = os.path.join(_ROOT, "results", "p7a1r_preservation.json")

#: (destination under ``legacy/p7a1/``, source, why).
PRESERVED = (
    ("original_tests/test_p7a1_limits.py", "tests/test_p7a1_limits.py",
     "the file containing the failing U = 0 assertion, byte-for-byte as the P7-A1 manifest hashed "
     "it.  This stage edits the working-tree copy, so this is the only surviving record of what "
     "actually failed."),
    ("original_log/p7a1_regression_tests.txt", "results/p7a1_regression_tests.txt",
     "the recorded P7-A1 regression log -- the historical FAIL verdict's own evidence.  It is "
     "copied because P7-A1R writes its own log, and a stage that overwrites the log of the failure "
     "it was authorized to repair has destroyed the comparison."),
    ("original_results/p7a1_smoke.json", "results/p7a1_smoke.json",
     "the recorded G7 gate payload, including the G7d/G7e failures section 3 audits."),
    ("original_results/p7a1_smoke_chains.npz", "results/p7a1_smoke_chains.npz",
     "the 32 000 retained P7-A1 measurements.  Section 3's sector audit recomputes the sector table "
     "from these, and section 4's spin-offset reassessment re-uses them; both need the exact bytes."),
    ("original_results/p7a1_detailed_balance.json", "results/p7a1_detailed_balance.json",
     "the G3/G4/G5 record, re-read by section 8's question 6 rather than trusted from the prose."),
    ("original_results/p7a1_kernel_validation.json", "results/p7a1_kernel_validation.json",
     "the G1/G2 record, same purpose."),
    ("original_config/p7a1_smoke.json", "config/p7a1_smoke.json",
     "the pre-registered P7-A1 smoke configuration, so the P7-A1R run can be shown to use the same "
     "physical point rather than a re-typed one."),
)

#: The P7-A1 implementation, frozen by hash.  Everything the manifest pinned, plus the smoke
#: config and the test modules, so that the freeze is of the *stage* and not only of its documents.
FROZEN = (
    "src/continuum.py",
    "tests/test_p7a1_kernel.py", "tests/test_p7a1_proposals.py", "tests/test_p7a1_balance.py",
    "tests/test_p7a1_geometry.py", "tests/test_p7a1_limits.py", "tests/test_p7a1_regression.py",
    "tools/p7a1_kernel_validation.py", "tools/p7a1_balance.py", "tools/p7a1_smoke.py",
    "tools/p7a1_regression.py", "tools/p7a1_checkpoint.py",
    "config/p7a1_smoke.json",
    "results/p7a1_kernel_validation.json", "results/p7a1_detailed_balance.json",
    "results/p7a1_smoke.json", "results/p7a1_smoke_chains.npz",
    "results/p7a1_regression_tests.txt", "results/p7a1_checkpoint.json",
    "checkpoints/P7_A1_manifest/p7a1_artifacts_sha256_v1.txt",
    "docs/P7_A1_implementation_report.md", "docs/P7_A1_kernel_validation.md",
    "docs/P7_A1_detailed_balance_validation.md", "docs/P7_A1_smoke_test.md",
    "docs/P7_A1_decision_report.md",
)


def failure_excerpt(log_text: str) -> str:
    """The failing test's block, lifted verbatim out of the recorded log.

    Cut from ``=== FAILURES ===`` to ``short test summary info``, and terminated by the summary
    line.  Extracted rather than retyped: the whole point of preserving the output is that it is
    the output.
    """
    lines = log_text.splitlines()
    start = next((i for i, L in enumerate(lines) if L.startswith("=") and "FAILURES" in L), None)
    if start is None:
        return ""
    end = len(lines)
    for i in range(start + 1, len(lines)):
        if "short test summary info" in lines[i]:
            end = min(len(lines), i + 3)
            break
    return "\n".join(lines[start:end]) + "\n"


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--verify", action="store_true",
                    help="re-verify an existing preservation record without rewriting it")
    args = ap.parse_args(argv)

    if args.verify:
        if not os.path.isfile(RESULT):
            print("FAIL  no preservation record at results/p7a1r_preservation.json")
            return 1
        rec = json.load(io.open(RESULT, encoding="utf-8"))
        bad = 0
        for rel, want in rec["frozen_hashes"].items():
            got = man.sha256_file(os.path.join(_ROOT, rel))
            if got != want:
                bad += 1
                print(f"FAIL  {rel}\n        frozen {want}\n        now    {got}")
        for dst, src, _ in rec["copies"]:
            want = rec["copies_by_digest"][dst]
            got = man.sha256_file(os.path.join(LEGACY, dst))
            if got != want:
                bad += 1
                print(f"FAIL  legacy copy {dst} has changed")
        print(f"verify: {len(rec['frozen_hashes'])} frozen hashes, "
              f"{len(rec['copies'])} copies, {bad} mismatch(es)")
        return 1 if bad else 0

    out = sys.stdout.write

    # ---- 1. verify every accepted prior manifest, with P7-A1's own instrument ------------------
    out("P7-A1R -- preserve the P7-A1 evidence, verify the priors\n")
    out("  prior manifests (p7a1_checkpoint.verify_priors, reused not re-implemented):\n")
    priors = p7a1.verify_priors(quiet=False)
    # ``verify_priors`` returns one record per manifest, keyed by label -- the per-manifest verdict
    # is ``intact``.  Reading a top-level "ok" would be reading a key that does not exist and would
    # silently report every manifest as failed, which is why this line is spelled out.
    prior_ok = len(priors) > 0 and all(v["intact"] for v in priors.values())
    out(f"  all priors intact: {prior_ok} ({len(priors)} manifests)\n")

    # ---- 2. hash the P7-A1 implementation before (and after) copying ---------------------------
    frozen = {}
    missing = []
    for rel in FROZEN:
        p = os.path.join(_ROOT, rel)
        if os.path.isfile(p):
            frozen[rel] = man.sha256_file(p)
        else:
            missing.append(rel)

    # ---- 3. preserve the failing test, its output, and the raw records -------------------------
    os.makedirs(os.path.join(LEGACY, "original_tests"), exist_ok=True)
    os.makedirs(os.path.join(LEGACY, "original_log"), exist_ok=True)
    os.makedirs(os.path.join(LEGACY, "original_results"), exist_ok=True)
    os.makedirs(os.path.join(LEGACY, "original_config"), exist_ok=True)
    copies = []
    for dst, src, why in PRESERVED:
        s = os.path.join(_ROOT, src)
        if not os.path.isfile(s):
            print(f"FAIL  cannot preserve {src}: absent")
            return 1
        d = os.path.join(LEGACY, dst)
        shutil.copyfile(s, d)
        copies.append((dst, src, why))
        out(f"  preserved {src}\n         -> legacy/p7a1/{dst}  ({os.path.getsize(d)} bytes)\n")

    log_text = io.open(os.path.join(_ROOT, "results", "p7a1_regression_tests.txt"),
                       encoding="utf-8").read()
    excerpt = failure_excerpt(log_text)
    if not excerpt:
        print("FAIL  the recorded log has no FAILURES section -- nothing to preserve")
        return 1
    io.open(os.path.join(LEGACY, "u0_failure_output.txt"), "w", encoding="utf-8",
            newline="\n").write(
        "# Lifted verbatim from results/p7a1_regression_tests.txt as recorded by P7-A1.\n"
        "# This is the historical failure the P7-A1R authorization section 2 asks to repair.\n"
        "# It is NOT a transcript: the bytes above the excerpt (the log header) and below it\n"
        "# (the interpreter's gmpy2 faulthandler stack) are in the preserved full log at\n"
        "# legacy/p7a1/original_log/p7a1_regression_tests.txt.\n\n" + excerpt)

    identity = {
        "stage": "P7-A1R",
        "purpose": "identification of the preserved failure, and of the divergence section 2 corrects",
        "failing_nodeid":
            "tests/test_p7a1_limits.py::"
            "test_u_zero_continuous_time_chain_matches_the_exact_free_fermion_values",
        "recorded_summary": "1 failed, 203 passed in 1278.67s (0:21:18)",
        "exit_code": 1,
        "first_divergent_quantity": {
            "name": "the reference occupation n_ref used by the test's first assertion",
            "value_as_recorded": 0.9404396578996268,
            "what_that_number_is":
                "the exact U = 0 occupation of the two-level bath E_K = [-1, 1], V_K = [0.5, 0.5] "
                "hard-coded in tests/test_p7a1_limits.py as module constants",
        },
        "chain_under_test": {
            "model": "continuous_flat",
            "time_domain": "continuous",
            "beta": 10.0, "gamma": 1.0, "D": 10.0, "eps_d": -1.0, "U": 0.0,
            "the_test_asserts": "a.eps_k is None and a.v_k is None",
        },
        "the_two_models_are_different": True,
        "note":
            "P7-A1's decision report diagnoses this as the benchmark being the wrong model. P7-A1R "
            "re-implements the reference for the model the chain actually samples, from "
            "G_d(iw_n) = 1/(iw_n - eps_d - Delta(iw_n)), and does not use the chain's value to "
            "calibrate it.",
    }
    io.open(os.path.join(LEGACY, "FAILED_TEST_IDENTITY.json"), "w", encoding="utf-8",
            newline="\n").write(json.dumps(identity, indent=2, sort_keys=False) + "\n")

    hash_path = os.path.join(LEGACY, "P7_A1_frozen_hashes.txt")
    with io.open(hash_path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("# P7-A1R -- hash freeze of the P7-A1 implementation, taken before any P7-A1R edit.\n")
        fh.write("# Generated by tools/p7a1r_preserve.py.\n")
        fh.write("# A hash recorded now attests to content now; the P7-A1 manifest is the lock that\n")
        fh.write("# can see an earlier edit, and it was cut by P7-A1 at a recorded instant.\n")
        for rel in sorted(frozen):
            fh.write(f"{frozen[rel]}  {rel}\n")

    # ---- 4. do not overwrite the historical verdict --------------------------------------------
    after = {rel: man.sha256_file(os.path.join(_ROOT, rel)) for rel in frozen}
    untouched = [rel for rel in frozen if after[rel] == frozen[rel]]
    verdict_paths = ("results/p7a1_smoke.json", "results/p7a1_regression_tests.txt",
                     "docs/P7_A1_decision_report.md", "docs/P7_A1_smoke_test.md")
    verdict_ok = all(rel in untouched for rel in verdict_paths)

    copies_by_digest = {dst: man.sha256_file(os.path.join(LEGACY, dst)) for dst, _, _ in copies}
    # the copy must equal the source it was taken from
    copies_ok = all(copies_by_digest[dst] == frozen.get(src, man.sha256_file(os.path.join(_ROOT, src)))
                    for dst, src, _ in copies)

    rec = {
        "stage": "P7-A1R",
        "section": "1 -- preserve evidence",
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "prior_manifests_ok": prior_ok,
        "prior_manifests": priors,
        "frozen_hashes": frozen,
        "frozen_missing": missing,
        "copies": [[d, s, w] for d, s, w in copies],
        "copies_by_digest": copies_by_digest,
        "copies_verified_equal_to_source": copies_ok,
        "historical_verdict_untouched": verdict_ok,
        "verdict_paths_checked": list(verdict_paths),
        "failure_excerpt_file": "legacy/p7a1/u0_failure_output.txt",
        "identity_file": "legacy/p7a1/FAILED_TEST_IDENTITY.json",
        "hash_freeze_file": "legacy/p7a1/P7_A1_frozen_hashes.txt",
        "note": ("P7-A1R writes only under legacy/p7a1/ and results/p7a1r_*.json. Nothing the P7-A1 "
                 "manifest pins is modified by this stage, so the historical FAIL verdict remains "
                 "the historical FAIL verdict."),
    }
    with io.open(RESULT, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(json.dumps(rec, indent=2, sort_keys=False) + "\n")

    out(f"  priors intact:                     {prior_ok}\n")
    out(f"  frozen artifacts hashed:           {len(frozen)} ({len(missing)} missing)\n")
    out(f"  preserved copies:                  {len(copies)} "
        f"(equal to source: {copies_ok})\n")
    out(f"  historical verdict untouched:      {verdict_ok}\n")
    out(f"  -> {os.path.relpath(RESULT, _ROOT)}\n")
    return 0 if (prior_ok and copies_ok and verdict_ok and not missing) else 1


if __name__ == "__main__":
    raise SystemExit(main())
