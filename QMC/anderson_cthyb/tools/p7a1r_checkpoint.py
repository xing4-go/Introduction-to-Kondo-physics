"""P7-A1R -- certify that the repair preserved the historical FAIL, then cut this stage's checkpoint.

Authorization, section 1, verbatim::

    Before modifying anything: - Verify all accepted P5-P7-A0 manifests. - Freeze the P7-A1
    implementation and failed test log. - Preserve the original failing U=0 test and its output. -
    Record source and test hashes. - Create a separate P7-A1R checkpoint. **Do not overwrite the
    historical FAIL verdict.**

and section 7's "provenance manifest".

Why this stage's central instrument is a *backward* lock, and why it is not the same one P7-A1 cut
--------------------------------------------------------------------------------------------------
P7-A1's checkpoint asked "is the accepted solver unchanged?" and answered it by re-hashing every
``src/*.py`` recorded in the **P7-A0** manifest, which was cut before any P7-A1 code existed.  That
works because P7-A0's manifest predates the thing being measured.

P7-A1R's question is harder, because P7-A1R edits something P7-A1 created: the active ``U = 0``
assertion in ``tests/test_p7a1_limits.py``.  A manifest P7-A1R cuts at the end of this stage cannot
see that edit.  The **P7-A1** manifest can: it was cut at ``2026-10-13T13:13:52Z``, before P7-A1R
existed, and it recorded the test module *in its failing form*.  So :func:`historical_fail_verdict_intact`
re-hashes the P7-A1-era artifacts against the P7-A1 manifest's own record, and
:func:`changes_since_p7a1_are_declared` names every file this stage touched.  Between them, "we
replaced the assertion and preserved the verdict" becomes a measurable claim instead of a promise.

Three further instruments are specific to this stage:

1. :func:`regression_instrument_fixed` -- re-runs section 5's parser self-test **on the preserved
   P7-A1 log bytes** and checks that the old last-line rule returns a traceback frame while the new
   parser returns the real summary.  The section 5 defect is thereby demonstrated, on the recorded
   evidence, every time the checkpoint is cut or verified; a fix asserted in prose is a fix nobody
   can check.
2. :func:`criteria_frozen_before_sampling` -- reads the smoke payload's own freeze-gate block and
   requires that the run either never launched (a refusal is a valid outcome and is recorded as
   one) or that every freeze gate passed *before* it did.
3. :func:`smoke_postflight` -- section 6's artifacts, with the measured sampler wall clock and the
   worker count read **back from the payload** and compared against the authorization's 15-minute
   and two-worker caps rather than believed from the document that quotes them.

The honest limitation
---------------------
A hash recorded now attests to content now.  ``historical_fail_verdict_intact`` and
``changes_since_p7a1_are_declared`` are stronger than that only because the P7-A1 manifest was cut
first, by a different stage, at a recorded instant.  For files P7-A1R creates, this manifest is a
forward lock and nothing more.

Usage
-----
    python -I tools/p7a1r_checkpoint.py            # verify, freeze, cut the checkpoint
    python -I tools/p7a1r_checkpoint.py --verify   # re-verify without rewriting
"""

from __future__ import annotations

import argparse
import json
import os
import sys
from datetime import datetime, timezone

_HERE = os.path.dirname(os.path.abspath(__file__))
_ROOT = os.path.dirname(_HERE)
sys.path.insert(0, _HERE)

import p6h_manifest as man  # noqa: E402
import p6h_provenance_check as prov  # noqa: E402
import p6i_checkpoint as p6i  # noqa: E402
import p7a1_checkpoint as p7a1  # noqa: E402
import p7a1r_regression as reg  # noqa: E402  (section 5's parser, exercised rather than described)

__all__ = ["build", "verify", "verify_priors", "historical_fail_verdict_intact",
           "changes_since_p7a1_are_declared", "regression_instrument_fixed",
           "criteria_frozen_before_sampling", "smoke_postflight", "freeze_deliverables",
           "DELIVERABLES"]

ROOT = _ROOT
MANIFEST_DIR = os.path.join(ROOT, "checkpoints", "P7_A1R_manifest")
CHECKPOINT = os.path.join(MANIFEST_DIR, "p7a1r_artifacts_sha256_v1.txt")
RECORD = os.path.join(ROOT, "results", "p7a1r_checkpoint.json")
P5_BASELINE = p7a1.P5_BASELINE
P7A1_MANIFEST = p7a1.CHECKPOINT

LEGACY = os.path.join(ROOT, "legacy", "p7a1")
LEGACY_TEST = os.path.join(LEGACY, "original_tests", "test_p7a1_limits.py")
LEGACY_LOG = os.path.join(LEGACY, "original_log", "p7a1_regression_tests.txt")
LEGACY_FAIL = os.path.join(LEGACY, "u0_failure_output.txt")
LEGACY_IDENTITY = os.path.join(LEGACY, "FAILED_TEST_IDENTITY.json")
FROZEN_HASHES = os.path.join(LEGACY, "P7_A1_frozen_hashes.txt")

#: This stage's four section-7 documents, plus the files that carry its numbers.  The documents are
#: the authorization's own list, one per section of the request that required one.
DELIVERABLES = (
    "docs/P7_A1R_reference_correction.md",        # section 7 / section 2
    "docs/P7_A1R_smoke_gate_audit.md",            # section 7 / section 3
    "docs/P7_A1R_statistical_validation.md",      # section 7 / section 4
    "docs/P7_A1R_decision_report.md",             # section 7 / section 8
    "config/p7a1r_smoke.json",
    "tests/test_p7a1r_reference.py",
    "tools/p7a1r_reference.py",
    "tools/p7a1r_preserve.py",
    "tools/p7a1r_regression.py",
    "tools/p7a1r_sector_audit.py",
    "tools/p7a1r_spin_offset.py",
    "tools/p7a1r_chain_worker.py",
    "tools/p7a1r_smoke.py",
    "results/p7a1r_reference.json",
    "results/p7a1r_preservation.json",
    "results/p7a1r_sector_audit.json",
    "results/p7a1r_spin_offset.json",
    "results/p7a1r_smoke.json",
    "results/p7a1r_smoke_chains.npz",
    "results/p7a1r_regression_tests.txt",
)

#: Every accepted manifest before P7-A1R, in order.  P7-A1's own manifest comes last: it is the
#: artifact the two backward locks below measure against, so it is the one this stage's central
#: preservation claim rests on.
PRIOR_MANIFESTS = tuple(p7a1.PRIOR_MANIFESTS) + (("p7a1_v1", P7A1_MANIFEST),)

#: Earlier stages' declared edits, carried forward BY IMPORT -- without this, P7-A0's recorded tool
#: edit and P7-A1's declared modules would reappear here as fresh, unexplained violations.
PRIOR_DECLARED_EDITS = dict(p7a1.PRIOR_DECLARED_EDITS)
PRIOR_DECLARED_EDITS["p7a1_v1"] = dict(p7a1.DECLARED_STAGE_EDITS)
SUCCESSOR_ARTIFACTS = dict(p7a1.SUCCESSOR_ARTIFACTS)

#: Files the P7-A1 manifest recorded that **P7-A1R is expected to change**, each with the reason.
#: This is the stage's whole edit surface: one test module's active assertion.  Everything else the
#: manifest recorded must still hash to the manifest's value, and a hit outside this map is a
#: violation rather than a slightly longer list.
DECLARED_P7A1_EDITS = {
    "tests/test_p7a1_limits.py":
        "authorization section 2: the active U = 0 assertion is re-pointed from the two-level-bath "
        "exact answer to the continuous-bath reference.  The test's seeds, sweep counts, sign "
        "assertion, binned error route, M_loc^2 comparison and unchanged 0.15 bound are the "
        "original ones.  The module as it failed is preserved byte-for-byte at "
        "legacy/p7a1/original_tests/test_p7a1_limits.py and re-hashed by the suite.",
}

#: This stage's declared edits, indexed by the **accepted-era manifest** they diverge from.
#:
#: ``verify_priors`` decides "intact" as "no *undeclared* change to the accepted record", and its
#: vocabulary for a declared one is the ``prior`` dict.  The P7-A1-era half of that vocabulary
#: arrives by import (P7-A1's own tool declared its own edit); the P7-A1R half is
#: :data:`DECLARED_P7A1_EDITS`, which has to be added here or it never reaches ``prior``.  Without
#: this entry the one file authorization section 2 *orders* re-pointed is reported as an
#: undeclared divergence from the P7-A1 manifest, and ``all_checks_pass`` is False on a stage that
#: did exactly what it was told.  The reading is the sibling labels' own -- ``p6i_v1`` carries two
#: declared changes and is intact -- and it does not weaken preservation, because the claim that
#: the original survived is made independently, by ``historical_fail_verdict_intact`` against the
#: byte-for-byte copy under ``legacy/`` and the literal sha256 pinned in this module.
THIS_STAGE_EDITS_TO_A_PRIOR_ERA = {"p7a1_v1": DECLARED_P7A1_EDITS}

#: Files under ``src/`` that are allowed to be new relative to the **P7-A0** accepted solver -- the
#: manifest :func:`no_accepted_src_module_modified` actually re-hashes against.  This stage repairs
#: *validation instruments* and adds no solver module of its own, so the set is exactly the one
#: P7-A1 already declared, carried across by reference rather than restated.
#:
#: It is **not** empty, and that is a correction rather than a convenience.  ``src/continuum.py``
#: was created by P7-A1 and is new relative to P7-A0, so a literal ``()`` here did not mean "P7-A1R
#: adds nothing" -- it meant "P7-A1R disowns the module P7-A1 declared", and it drove
#: ``p7a1r_accepted_solver_preserved`` to ``False`` on an untouched solver.  The delegated P7-A1
#: check still runs first and still requires ``changed == []``, so inheriting the declaration
#: cannot launder an edit: it only stops the wrapper from reporting an inherited file as an
#: undeclared one.
DECLARED_NEW_SRC = tuple(p7a1.DECLARED_NEW_SRC)

#: ``src/`` modules this stage declares as new **of its own making**.  Named separately from
#: :data:`DECLARED_NEW_SRC` so the two claims stay distinguishable in the payload: the inherited
#: list says what the accepted record already covers, this one says what P7-A1R added, and the
#: honest value here is empty.
DECLARED_NEW_SRC_BY_THIS_STAGE = ()

#: The P7-A1-era files that **state** the verdict.  The P7-A1 manifest recorded these, so re-hashing
#: them against it is a genuine backward lock: the manifest was cut at ``2026-10-13T13:13:52Z``,
#: before any P7-A1R file existed, so an edit made now shows up as a difference now.  Each entry is
#: ``(path, substrings that must still be present)`` -- "the verdict is untouched" means the text
#: that states it is still there, not merely that a file of the right size exists.
PRESERVED_BY_THE_P7A1_MANIFEST = (
    ("docs/P7_A1_decision_report.md", ("FAIL", "STOP")),
    ("results/p7a1_regression_tests.txt", ("1 failed, 203 passed", "NO SUMMARY LINE")),
)

#: The artifacts this stage **created** as the preservation copy.  The P7-A1 manifest cannot lock
#: these -- they did not exist when it was cut -- so pretending otherwise would be exactly the
#: forward-lock-as-backward-lock confusion this repository has been careful about.  They are locked
#: three other ways instead: a literal sha256 pinned in this module (which the manifest then
#: covers, so moving the literal is itself visible), substring assertions on the content, and a
#: test in the active suite that re-hashes the copy on every run
#: (``tests/test_p7a1r_reference.py``).  Entry is ``(path, pinned sha256 or None, substrings)``.
PRESERVED_BY_THIS_STAGE = (
    ("legacy/p7a1/original_tests/test_p7a1_limits.py",
     "c8cfb72e703fa998d5121c4e5df82b62f5fc95e30167c3484736ff820fdb2b2d",
     ("_free_fermion_reference", "E_K", "V_K")),
    ("legacy/p7a1/u0_failure_output.txt", None, ("0.940440", "36.51 sigma")),
    ("legacy/p7a1/original_log/p7a1_regression_tests.txt", None, ("1 failed, 203 passed",
                                                                 "NO SUMMARY LINE")),
    ("legacy/p7a1/FAILED_TEST_IDENTITY.json", None,
     ("test_u_zero_continuous_time_chain_matches_the_exact_free_fermion_values",)),
)

#: The original failing test module's sha256.  Pinned as a literal so that a simultaneous edit to the
#: preserved copy and to the file recording its hash cannot pass by moving both sides.
LEGACY_TEST_SHA256 = "c8cfb72e703fa998d5121c4e5df82b62f5fc95e30167c3484736ff820fdb2b2d"

#: (document, heading prefixes, what the freeze is for).
FROZEN_TEXT = (
    ("docs/P7_A1R_reference_correction.md", ("## ", "### "),
     "section 2 / section 7: the divergence located, the corrected continuous-bath reference, the "
     "R1-R8 gates, and the statement that the benchmark was not calibrated on the Monte Carlo."),
    ("docs/P7_A1R_smoke_gate_audit.md", ("## ", "### "),
     "section 3 / section 7: the G7d and G7e decomposition into structural accessibility, "
     "equilibrium sector probability, expected and observed counts, spin symmetry and statistical "
     "power, with the revised criteria defined before any new data existed."),
    ("docs/P7_A1R_statistical_validation.md", ("## ", "### "),
     "section 4 / section 7: the covariance-aware paired spin-difference analysis, the "
     "autocorrelation and independent-chain variability, and the four-way classification of the "
     "offset."),
    ("docs/P7_A1R_decision_report.md", ("## ", "### "),
     "section 8 / section 7: the eight decision-gate answers and the AGENTS.md end-of-stage report. "
     "Frozen with its verdict so that the verdict cannot be edited without the edit being visible."),
)

#: Substrings that must be present before a freeze is recorded.  Each is a claim this stage makes,
#: checked in the document that makes it.
REQUIRED_SUBSTRINGS = (
    ("docs/P7_A1R_reference_correction.md", "# P7-A1R section 2"),
    ("docs/P7_A1R_reference_correction.md", "0.7618846834377085"),
    ("docs/P7_A1R_reference_correction.md", "0.9404396578996268"),
    ("docs/P7_A1R_reference_correction.md", "Do not use the Monte Carlo result to calibrate"),
    ("docs/P7_A1R_smoke_gate_audit.md", "structural accessibility"),
    ("docs/P7_A1R_smoke_gate_audit.md", "expected_full_count"),
    ("docs/P7_A1R_statistical_validation.md", "paired"),
    ("docs/P7_A1R_statistical_validation.md", "INCONCLUSIVE"),
    ("docs/P7_A1R_decision_report.md", "# P7-A1R"),
    ("docs/P7_A1R_decision_report.md", "STOP"),
)

#: Pins this stage reads its own conclusions through: the instruments it wrote, the records they
#: produced, the preserved failure, and the earlier verdicts it must not have disturbed.
PINS = (
    ("p7a1r_reference_correction", "docs/P7_A1R_reference_correction.md"),
    ("p7a1r_smoke_gate_audit", "docs/P7_A1R_smoke_gate_audit.md"),
    ("p7a1r_statistical_validation", "docs/P7_A1R_statistical_validation.md"),
    ("p7a1r_decision", "docs/P7_A1R_decision_report.md"),
    ("reference_tool", "tools/p7a1r_reference.py"),
    ("reference_tests", "tests/test_p7a1r_reference.py"),
    ("reference_results", "results/p7a1r_reference.json"),
    ("preserve_tool", "tools/p7a1r_preserve.py"),
    ("preservation_results", "results/p7a1r_preservation.json"),
    ("sector_audit_tool", "tools/p7a1r_sector_audit.py"),
    ("sector_audit_results", "results/p7a1r_sector_audit.json"),
    ("spin_offset_tool", "tools/p7a1r_spin_offset.py"),
    ("spin_offset_results", "results/p7a1r_spin_offset.json"),
    ("regression_tool", "tools/p7a1r_regression.py"),
    ("regression_log", "results/p7a1r_regression_tests.txt"),
    ("smoke_tool", "tools/p7a1r_smoke.py"),
    ("smoke_worker", "tools/p7a1r_chain_worker.py"),
    ("smoke_config", "config/p7a1r_smoke.json"),
    ("smoke_results", "results/p7a1r_smoke.json"),
    ("smoke_chains", "results/p7a1r_smoke_chains.npz"),
    ("checkpoint_tool", "tools/p7a1r_checkpoint.py"),
    ("preserved_test", "legacy/p7a1/original_tests/test_p7a1_limits.py"),
    ("preserved_log", "legacy/p7a1/original_log/p7a1_regression_tests.txt"),
    ("preserved_failure", "legacy/p7a1/u0_failure_output.txt"),
    ("p7a1_frozen_hashes", "legacy/p7a1/P7_A1_frozen_hashes.txt"),
    ("p7a1_manifest", "checkpoints/P7_A1_manifest/p7a1_artifacts_sha256_v1.txt"),
    ("p7a1_decision", "docs/P7_A1_decision_report.md"),
    ("p7a1_smoke_config", "config/p7a1_smoke.json"),
    ("p5_baseline", "checkpoints/P6_baseline/p5_baseline_sha256.txt"),
    ("measure_instrument", "tests/test_lattice_measure_convention.py"),
    ("finite_bath_reference", "tools/p3_reference.py"),
)

#: Files whose development history is declared, with the reason.  Hashes are recomputed and
#: reported, never declared.
DECLARED_STAGE_EDITS = {
    "tools/p7a1r_checkpoint.py":
        "this tool itself: written once, content fixed before the manifest is cut, so it CAN be "
        "hashed by its own manifest.  Declared so that a later edit is visible as drift.",
}

#: Results-tree names P7-A1R is allowed to have created.  Anything else beginning ``p7a1r_`` is an
#: unexplained artifact -- which for *this* stage most plausibly means an unreported run.
ALLOWED_RESULTS = ("p7a1r_reference.json", "p7a1r_preservation.json", "p7a1r_sector_audit.json",
                   "p7a1r_spin_offset.json", "p7a1r_smoke.json", "p7a1r_smoke_chains.npz",
                   "p7a1r_regression_tests.txt", "p7a1r_checkpoint.json")

CAPS = {"max_sampler_wall_clock_seconds": 900.0, "max_workers": 2}

#: The frozen criteria name six gates as one block; the smoke tool emits them individually under the
#: names on the right.  Without this expansion a payload that had silently stopped computing ``G7b``
#: would still report ``all_gates_pass: true`` -- the block key would be "covered" by whichever of
#: the six survived, and the missing one would never be looked for.
GATE_NAME_EXPANSION = {
    "G7a_G7b_G7c_G7g_G7h_G7i": ("G7a_sign_is_unity", "G7b_all_measurements_finite",
                                "G7c_every_move_fires", "G7g_autocorrelation_resolved",
                                "G7h_local_moment_estimator_identity",
                                "G7i_within_wall_clock_budget"),
}

#: The caps above are read from the frozen P7-A1R protocol when it is present, so that the number
#: compared against is the one the run was authorized under rather than a constant retyped here.
_cfg_path = os.path.join(ROOT, "config", "p7a1r_smoke.json")
if os.path.isfile(_cfg_path):
    _proto = json.load(open(_cfg_path, encoding="utf-8")).get("protocol", {})
    if _proto.get("wall_clock_cap_seconds"):
        CAPS["max_sampler_wall_clock_seconds"] = float(_proto["wall_clock_cap_seconds"])
    if _proto.get("workers"):
        CAPS["max_workers"] = int(_proto["workers"])


def expected_gate_names() -> list:
    """Every gate the frozen criteria require the smoke payload to carry, block keys expanded."""
    names = []
    for key in json.load(open(_cfg_path, encoding="utf-8"))["criteria"]:
        names.extend(GATE_NAME_EXPANSION.get(key, (key,)))
    return sorted(names)


# ---------------------------------------------------------------------------------------
def historical_fail_verdict_intact(quiet: bool = True) -> dict:
    """The P7-A1 FAIL verdict and the evidence for it must be exactly what they were.

    Three independent locks, because they fail differently:

    * the **P7-A1 manifest's own record** for the two files that state the verdict, re-hashed now.
      That manifest was cut before P7-A1R existed, so a difference is an edit made by this stage or
      after it.
    * the **preserved copies** this stage created, re-hashed against literals pinned in this module.
      The pin matters: if both a preserved copy and the file recording its hash had been rewritten
      together, the first lock would pass, whereas a literal can only be moved by editing this file,
      which the manifest then reports.
    * the **preserved log copy** against the P7-A1 manifest-locked original, byte for byte.  This is
      what makes "the failed test log was frozen" mean the copy is the log and not a tidied retelling
      of it.
    """
    recorded = prov.read_manifest(P7A1_MANIFEST)
    watched = [rel for rel, _ in PRESERVED_BY_THE_P7A1_MANIFEST]
    now = {}
    for rel in watched:
        p = os.path.join(ROOT, rel)
        now[rel] = man.sha256_file(p) if os.path.isfile(p) else None
    changed = sorted(rel for rel in watched
                     if now[rel] is not None and rel in recorded and now[rel] != recorded[rel])
    unrecorded = sorted(rel for rel in watched if rel not in recorded)
    missing = sorted(rel for rel in watched if now[rel] is None)

    absent_text, copies = [], {}
    for rel, needles in PRESERVED_BY_THE_P7A1_MANIFEST:
        p = os.path.join(ROOT, rel)
        if not os.path.isfile(p):
            continue
        text = open(p, encoding="utf-8", errors="replace").read()
        absent_text += [{"document": rel, "required": n} for n in needles if n not in text]
    for rel, pin, needles in PRESERVED_BY_THIS_STAGE:
        p = os.path.join(ROOT, rel)
        have = man.sha256_file(p) if os.path.isfile(p) else None
        text = open(p, encoding="utf-8", errors="replace").read() if have else ""
        copies[rel] = {
            "present": have is not None,
            "sha256": have,
            "pinned_sha256": pin,
            "matches_pin": (pin is None) or have == pin,
            "absent_substrings": [n for n in needles if n not in text],
            "why": ("created by this stage; the P7-A1 manifest cannot lock it because it did not "
                    "exist when that manifest was cut"),
        }
        absent_text += [{"document": rel, "required": n} for n in copies[rel]["absent_substrings"]]

    original_log = os.path.join(ROOT, "results", "p7a1_regression_tests.txt")
    copy_log = os.path.join(LEGACY, "original_log", "p7a1_regression_tests.txt")
    log_copy_identical = bool(os.path.isfile(original_log) and os.path.isfile(copy_log)
                              and man.sha256_file(original_log) == man.sha256_file(copy_log))

    legacy_hash = man.sha256_file(LEGACY_TEST) if os.path.isfile(LEGACY_TEST) else None
    frozen = {}
    if os.path.isfile(FROZEN_HASHES):
        for line in open(FROZEN_HASHES, encoding="utf-8"):
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            digest, _, path = line.partition("  ")
            frozen[path.strip().replace("\\", "/").lstrip("./")] = digest.strip()
    declared_in_frozen = {k: v for k, v in frozen.items() if k.endswith("test_p7a1_limits.py")}

    copies_ok = all(c["present"] and c["matches_pin"] and not c["absent_substrings"]
                    for c in copies.values())
    out = {
        "manifest_used": os.path.relpath(P7A1_MANIFEST, ROOT).replace(os.sep, "/"),
        "manifest_cut_utc": (json.load(open(os.path.join(ROOT, "results", "p7a1_checkpoint.json"),
                                            encoding="utf-8")).get("checkpoint", {})
                             .get("created_utc")
                             if os.path.isfile(os.path.join(ROOT, "results",
                                                            "p7a1_checkpoint.json")) else None),
        "locked_by_the_p7a1_manifest": watched,
        "changed_since_the_p7a1_manifest": changed,
        "missing_from_disk": missing,
        "not_recorded_by_the_p7a1_manifest": unrecorded,
        "preserved_copies": copies,
        "preserved_log_identical_to_the_manifest_locked_original": log_copy_identical,
        "legacy_tree_covered_by_this_manifest": sorted(
            os.path.relpath(os.path.join(r, n), ROOT).replace(os.sep, "/")
            for r, _d, ns in os.walk(LEGACY) for n in ns) if os.path.isdir(LEGACY) else [],
        "required_verdict_text_absent": absent_text,
        "preserved_original_test_sha256": legacy_hash,
        "frozen_hashes_entry_for_the_original_test": declared_in_frozen,
        "verdict_preserved": bool(not changed and not missing and not unrecorded and not absent_text
                                  and log_copy_identical and copies_ok
                                  and legacy_hash == LEGACY_TEST_SHA256),
        "why": ("Authorization section 1: 'Do not overwrite the historical FAIL verdict.'  The "
                "P7-A1 manifest was cut at the instant P7-A1 ended, before any P7-A1R file "
                "existed, so re-hashing against it is the one comparison here that can see an "
                "edit made *now* -- a manifest cut at the end of P7-A1R cannot.  The copies this "
                "stage created are locked by pinned literals instead, and the distinction is "
                "stated rather than blurred."),
    }
    if not quiet:
        print(f"    historical FAIL verdict: {len(watched) - len(changed) - len(missing)}/"
              f"{len(watched)} manifest-locked file(s) byte-identical, {len(changed)} changed, "
              f"{len(unrecorded)} unrecorded, {len(missing)} missing; preserved copies "
              f"{'OK' if copies_ok else 'BROKEN'}; log copy identical to the locked original: "
              f"{log_copy_identical}; {len(absent_text)} missing assertion(s) -> "
              f"{'PRESERVED' if out['verdict_preserved'] else 'OVERWRITTEN'}")
    return out


# ---------------------------------------------------------------------------------------
def changes_since_p7a1_are_declared(quiet: bool = True) -> dict:
    """Every file P7-A1R touched, named.  An undeclared change is a violation.

    The mirror of the preservation check: one says nothing outside the declared set moved, this one
    says what the declared set is.  Reported separately because "the solver is untouched" and "here
    is the complete list of what we did touch" are different claims, and a stage that reported only
    the first would be asking to be trusted about the second.
    """
    recorded = prov.read_manifest(P7A1_MANIFEST)
    # `man.collect` is given the path of the manifest that is about to be cut -- that is how it
    # derives which tree to walk -- so it must NOT be gated on that file already existing, or the
    # first cut would report that this stage created nothing.
    on_disk = set(man.collect(CHECKPOINT))
    # every path in the P7-A1 manifest that exists now and hashes differently
    changed, missing = [], []
    for rel, digest in sorted(recorded.items()):
        p = os.path.join(ROOT, rel)
        if not os.path.isfile(p):
            missing.append(rel)
            continue
        if man.sha256_file(p) != digest:
            changed.append(rel)
    undeclared = sorted(rel for rel in changed if rel not in DECLARED_P7A1_EDITS)

    # files that exist now and were not in the P7-A1 manifest at all -- a new file cannot have
    # altered the accepted solver, but an *undeclared* one is still a finding, so it is listed.
    created = sorted(rel for rel in on_disk if rel not in recorded)
    out = {
        "n_in_p7a1_manifest": len(recorded),
        "changed_since_p7a1": changed,
        "declared_changes": {rel: DECLARED_P7A1_EDITS[rel] for rel in changed
                             if rel in DECLARED_P7A1_EDITS},
        "undeclared_changes": undeclared,
        "missing_since_p7a1": missing,
        "created_since_p7a1": created,
        "n_created_since_p7a1": len(created),
        "edit_surface_is_as_declared": bool(not undeclared),
        "why": ("Authorization section 1 asks for a freeze of the P7-A1 implementation and a record "
                "of source and test hashes.  Naming the complete edit surface is what makes the "
                "preservation claim in the previous function non-vacuous: a stage that had touched "
                "nothing at all could not have repaired anything, and one that touched more than it "
                "says is the failure mode this reports."),
    }
    if not quiet:
        print(f"    edit surface: {len(changed)} of {len(recorded)} P7-A1 files changed "
              f"({len(out['declared_changes'])} declared, {len(undeclared)} undeclared), "
              f"{len(created)} created, {len(missing)} missing -> "
              f"{'AS DECLARED' if out['edit_surface_is_as_declared'] else 'UNDECLARED EDITS'}")
    return out


# ---------------------------------------------------------------------------------------
def no_accepted_src_module_modified(quiet: bool = True) -> dict:
    """Re-hash every ``src/`` module against the **P7-A0** manifest -- P7-A1's own backward lock.

    Delegated rather than re-derived, and then extended: the delegated call is the **backward** lock
    against P7-A0 (every accepted module unchanged, every new module declared by P7-A1), and the
    extension is the question P7-A1R has to answer for itself -- did *this* stage add a solver
    module?  The answer is no, and the two claims are reported separately so that "no new module"
    cannot be discharged by quietly widening the inherited declaration.
    """
    src = p7a1.no_accepted_src_module_modified(quiet=quiet)
    undeclared_new = sorted(set(src["new_src_files"]) - set(DECLARED_NEW_SRC))
    src["p7a1r_declared_new_src_files"] = list(DECLARED_NEW_SRC)
    src["p7a1r_declared_new_src_by_this_stage"] = list(DECLARED_NEW_SRC_BY_THIS_STAGE)
    src["p7a1r_added_no_src_module_of_its_own"] = bool(not DECLARED_NEW_SRC_BY_THIS_STAGE)
    src["p7a1r_undeclared_new_src_files"] = undeclared_new
    src["p7a1r_accepted_solver_preserved"] = bool(
        not src["changed"] and not src["missing_from_disk"] and not undeclared_new)
    return src


# ---------------------------------------------------------------------------------------
def regression_instrument_fixed(quiet: bool = True) -> dict:
    """Section 5's parser defect, demonstrated on the preserved P7-A1 log rather than described.

    The old rule was ``(stdout + stderr).strip().splitlines()[-1]``.  Because pytest's faulthandler
    writes to stderr and stderr was concatenated last, the rule never saw the summary line.  This
    function runs both rules over the recorded bytes and requires the old one to return a traceback
    frame while the new one returns the real summary -- so the claim "the defect is fixed" is
    re-verified on every checkpoint rather than asserted once.
    """
    selftest_rc = reg.selftest(verbose=False)
    text = open(LEGACY_LOG, encoding="utf-8", errors="replace").read()
    header, body = reg.split_recorded_log(text)
    old = reg.historical_last_line_rule(body)
    try:
        parsed = reg.parse_summary(body)["counts"]
        new, err = reg.parse_summary(body)["line"], None
    except reg.ParseError as exc:
        new, parsed, err = None, {}, str(exc)
    agrees = bool(new and "failed" in new and "passed" in new)
    old_is_traceback = bool(old) and ('File "' in old or "thread" in old or "line " in old)
    out = {
        "selftest_returncode": selftest_rc,
        "selftest_pass": selftest_rc == 0,
        "recorded_log": os.path.relpath(LEGACY_LOG, ROOT).replace(os.sep, "/"),
        "recorded_header_lines": len(header),
        "historical_last_line_rule_returns": old,
        "historical_rule_returns_a_frame": old_is_traceback,
        "repaired_parser_returns": new,
        "repaired_parser_counts": parsed,
        "repaired_parser_error": err,
        "repaired_parser_recovers_the_summary": agrees,
        "fix_demonstrated_on_the_recorded_bytes": bool(agrees and old_is_traceback),
        "why": ("Authorization section 5: 'Ensure the regression parser recognizes the actual "
                "pytest summary regardless of stderr ordering.'  The recorded P7-A1 log is the only "
                "evidence that shows the old rule failing, and it is preserved, so the demonstration "
                "can be repeated by anyone and is repeated here on every checkpoint."),
    }
    if not quiet:
        print(f"    section 5 parser: self-test "
              f"{'PASS' if out['selftest_pass'] else 'FAIL'}; on the recorded log the old rule "
              f"returns {'a traceback frame' if old_is_traceback else 'something else'} and the "
              f"repaired parser returns {new!r} -> "
              f"{'DEMONSTRATED' if out['fix_demonstrated_on_the_recorded_bytes'] else 'NOT DEMONSTRATED'}")
    return out


# ---------------------------------------------------------------------------------------
def criteria_frozen_before_sampling(quiet: bool = True) -> dict:
    """Section 6's own freeze gates, read back from the payload that recorded them.

    A refusal to launch is a **valid outcome of this instrument** and is recorded as one: the
    authorization's requirement is that the criteria be frozen *before* sampling, and a run that
    never started because the freeze gate fired satisfies it trivially.  The failure this must catch
    is the other one -- sampling that happened while a freeze gate was unhappy, or sampling with no
    freeze-gate record at all.
    """
    path = os.path.join(ROOT, "results", "p7a1r_smoke.json")
    smoke = json.load(open(path, encoding="utf-8")) if os.path.isfile(path) else {}
    gates = smoke.get("freeze_gates") or []
    failed = sorted(g.get("gate") for g in gates if not g.get("pass"))
    decision = smoke.get("decision")
    launched = decision != "NOT LAUNCHED" and bool(smoke.get("chains"))
    out = {
        "payload": os.path.relpath(path, ROOT).replace(os.sep, "/"),
        "present": bool(smoke),
        "decision": decision,
        "n_freeze_gates": len(gates),
        "failed_freeze_gates": failed,
        "sampling_launched": launched,
        "criteria_definition": next((g.get("criteria_identical_to_audit") for g in gates
                                     if g.get("criteria_identical_to_audit") is not None), None),
        "criteria_superseded_by_section_4": next(
            (g.get("criteria_superseded_by_section_4") for g in gates
             if g.get("criteria_superseded_by_section_4") is not None), None),
        "protocol_reductions_after_the_freeze": next(
            (g.get("protocol_reductions_after_the_freeze") for g in gates
             if g.get("protocol_reductions_after_the_freeze") is not None), None),
        "preconditions": (smoke.get("preconditions") or {}),
        "holds": bool(smoke) and (not launched or (not failed and len(gates) >= 1)),
        "why": ("Authorization section 6: 'Only after the corrected tests and revised criteria are "
                "frozen.'  The payload carries the freeze gates' own verdicts, so whether the "
                "criteria were frozen before the sampling is read off the record rather than "
                "recalled from the order in which the work was done."),
    }
    if not quiet:
        print(f"    criteria frozen before sampling: {len(gates)} freeze gate(s), "
              f"{len(failed)} failed, decision {decision!r}, launched={launched} -> "
              f"{'HOLDS' if out['holds'] else 'DOES NOT HOLD'}")
    return out


# ---------------------------------------------------------------------------------------
def smoke_postflight(quiet: bool = True) -> dict:
    """Section 6's artifacts must exist if it ran, and its budget is read back, not believed.

    Symmetric with P7-A0's pre-flight in the way that matters: that checkpoint asserted the absence
    of sampling artifacts, and an absence check that is not inverted becomes an absence check that
    silently passes a stage which never ran.
    """
    res = os.path.join(ROOT, "results")
    present = sorted(f for f in os.listdir(res) if f.startswith("p7a1r_")) if os.path.isdir(res) else []
    stray = [f for f in present if f not in ALLOWED_RESULTS]

    smoke_path = os.path.join(ROOT, "results", "p7a1r_smoke.json")
    smoke = json.load(open(smoke_path, encoding="utf-8")) if os.path.isfile(smoke_path) else {}
    gates = smoke.get("gates") or {}
    failed = sorted(k for k, v in gates.items() if isinstance(v, dict) and not v.get("pass"))
    chains_rel = smoke.get("raw_measurements_file", "results/p7a1r_smoke_chains.npz")
    chains_path = os.path.join(ROOT, chains_rel)

    wall = smoke.get("aggregate_sampler_wall_seconds")
    workers = smoke.get("concurrent_workers")
    launched = smoke.get("decision") != "NOT LAUNCHED" and bool(smoke.get("chains"))
    within_budget = (wall is None) or (wall <= CAPS["max_sampler_wall_clock_seconds"])
    within_workers = (workers is None) or (workers <= CAPS["max_workers"])

    want = expected_gate_names()
    got = sorted(gates)
    absent_gates = [n for n in want if n not in got]
    extra_gates = [n for n in got if n not in want]

    out = {
        "result_files_present": present,
        "stray_p7a1r_results_files": stray,
        "smoke_payload": {
            "path": "results/p7a1r_smoke.json", "present": bool(smoke),
            "decision": smoke.get("decision"), "all_gates_pass": smoke.get("all_gates_pass"),
            "failed_gates": failed, "n_gates": len(gates),
            "n_chains": len(smoke.get("chains") or []), "seeds": smoke.get("seeds"),
            "raw_measurements_n": smoke.get("raw_measurements_n"),
            "preconditions_passed": (smoke.get("preconditions") or {}).get("pass"),
            "parser_selftest_pass": ((smoke.get("preconditions") or {}).get("parser_selftest")
                                     or {}).get("all_pass"),
            "gates_required_by_the_frozen_criteria": want,
            "gates_absent_from_the_payload": absent_gates,
            "gates_present_but_not_frozen": extra_gates,
        },
        "raw_chains_file": {
            "path": chains_rel, "present": os.path.isfile(chains_path),
            "bytes": os.path.getsize(chains_path) if os.path.isfile(chains_path) else None,
        },
        "section_6_caps": {
            "aggregate_sampler_wall_seconds": wall,
            "cap_seconds": CAPS["max_sampler_wall_clock_seconds"],
            "within_budget": within_budget,
            "concurrent_workers": workers,
            "max_workers": CAPS["max_workers"],
            "within_worker_cap": within_workers,
        },
        "why": ("Authorization section 6 authorizes ONE bounded smoke test and caps it at 15 minutes "
                "and two workers; the caps are gates here rather than notes, and the wall clock is "
                "read from the payload rather than from the document that quotes it."),
    }
    out["accounted_for"] = bool(
        (not launched) or (out["smoke_payload"]["present"]
                           and out["raw_chains_file"]["present"] and not stray
                           and not absent_gates
                           and within_budget and within_workers))
    if not quiet:
        sp = out["smoke_payload"]
        print(f"    section 6 post-flight: payload {'present' if sp['present'] else 'ABSENT'}, "
              f"decision {sp['decision']!r}, {len(sp['failed_gates'])} failed gate(s), "
              f"{len(got)}/{len(want)} frozen gate(s) emitted, "
              f"raw chains {'present' if out['raw_chains_file']['present'] else 'ABSENT'}, "
              f"{len(stray)} stray file(s), wall {wall} s of "
              f"{CAPS['max_sampler_wall_clock_seconds']:g} s -> "
              f"{'ACCOUNTED FOR' if out['accounted_for'] else 'INCOMPLETE'}")
        if absent_gates:
            print(f"      GATES REQUIRED BUT ABSENT FROM THE PAYLOAD: {absent_gates}")
    return out


# ---------------------------------------------------------------------------------------
def verify_priors(quiet: bool = True) -> dict:
    """Re-hash every accepted manifest.  A manifest with 0 entries is a violation, not a pass."""
    out = {}
    for label, path in PRIOR_MANIFESTS:
        rec = (prov.verify()["p5"] if label == "p5_baseline"
               else prov.verify(manifest=path)["p6"])
        prior = dict(PRIOR_DECLARED_EDITS.get(label, {}))
        for p, why in SUCCESSOR_ARTIFACTS.get(label, {}).items():
            prior.setdefault(p, why)
        prior.update(THIS_STAGE_EDITS_TO_A_PRIOR_ERA.get(label, {}))
        declared = [dict(c, declared_by=label, reason=prior[c["path"]])
                    for c in rec["changed"] if c["path"] in prior]
        undeclared = [c for c in rec["changed"] if c["path"] not in prior]
        clean = (not undeclared and not rec["missing"] and rec["recorded"] > 0)
        out[label] = {"path": os.path.relpath(path, ROOT).replace(os.sep, "/"),
                      "sha256": man.sha256_file(path) if os.path.isfile(path) else None,
                      "recorded": rec["recorded"], "ok": rec["ok"],
                      "changed": rec["changed"], "missing": rec["missing"],
                      "declared_changes": declared, "undeclared_changes": undeclared,
                      "intact": clean}
        if not quiet:
            print(f"    {label:12s} {rec['ok']}/{rec['recorded']} OK, "
                  f"{len(rec['changed'])} changed ({len(declared)} declared, "
                  f"{len(undeclared)} undeclared), {len(rec['missing'])} missing -> "
                  f"{'intact' if clean else 'VIOLATION'}")
    return out


def freeze_deliverables() -> tuple:
    """Per-section hashes of the four deliverables, plus presence assertions on their claims."""
    frozen, missing, absent = {}, [], []
    for rel, prefixes, why in FROZEN_TEXT:
        path = os.path.join(ROOT, rel)
        if not os.path.isfile(path):
            absent.append(rel)
            continue
        secs = p6i.extract_sections(path, prefixes=prefixes)
        frozen[rel] = {"why": why, "sha256": man.sha256_file(path),
                       "n_sections": len(secs),
                       "sections": {h: p6i.sha256_text(t) for h, t in secs.items()}}
    for rel, needle in REQUIRED_SUBSTRINGS:
        p = os.path.join(ROOT, rel)
        if not os.path.isfile(p) or needle not in open(p, encoding="utf-8").read():
            missing.append({"document": rel, "required": needle})
    return frozen, missing, absent


def _frozen_pins() -> dict:
    pins = {}
    for key, rel in PINS:
        p = os.path.join(ROOT, rel)
        pins[key] = {"path": rel,
                     "sha256": man.sha256_file(p) if os.path.isfile(p) else None,
                     "bytes": os.path.getsize(p) if os.path.isfile(p) else None}
    return pins


def _check_deliverables_exist() -> dict:
    absent = [rel for rel in DELIVERABLES if not os.path.isfile(os.path.join(ROOT, rel))]
    return {"n_deliverables": len(DELIVERABLES), "absent": absent, "all_present": not absent}


def _legacy_files() -> list:
    """Every file under ``legacy/``, which ``p6h_manifest.SCOPE_DIRS`` does not walk.

    This stage's preservation copies live there, and ``SCOPE_DIRS`` is ``(src, tools, tests, config,
    results, logs, docs, checkpoints)`` -- the same class of blind spot the manifest itself exists to
    close, one directory deeper.  Recorded as an extra section of *this* manifest rather than by
    editing ``SCOPE_DIRS``: that constant is an accepted instrument which five earlier manifests were
    cut under, and widening it would change what every one of them means.  ``prov.read_manifest``
    parses the extra section identically, so the self-check covers it without further changes.
    """
    full = os.path.join(ROOT, "legacy")
    found = []
    if not os.path.isdir(full):
        return found
    for root, _dirs, names in os.walk(full):
        for n in names:
            p = os.path.join(root, n)
            rel = os.path.relpath(p, ROOT).replace(os.sep, "/")
            if man._excluded(rel):
                continue
            found.append(rel)
    return sorted(set(found))


def _write_manifest(out_path: str, baseline: set, title: str, chains_sampled: int,
                    exclude=()) -> tuple:
    """Write a checkpoint in the repository's manifest format: ``<sha256>  <relpath>``."""
    skip = {os.path.relpath(p, ROOT).replace(os.sep, "/") for p in exclude}
    files = [rel for rel in man.collect(out_path) if rel not in skip]
    legacy = [rel for rel in _legacy_files() if rel not in skip]
    created = datetime.now(timezone.utc).isoformat()
    entries = [(rel, man.sha256_file(os.path.join(ROOT, rel))) for rel in files]
    in_base = [(r, h) for r, h in entries if r in baseline]
    new = [(r, h) for r, h in entries if r not in baseline]
    legacy_entries = [(rel, man.sha256_file(os.path.join(ROOT, rel))) for rel in legacy]

    os.makedirs(os.path.dirname(out_path), exist_ok=True)
    with open(out_path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(
            f"# P7-A1R -- {title}\n"
            "# Generated by tools/p7a1r_checkpoint.py.\n"
            "#\n"
            "# Same limitation as every earlier manifest, restated so it cannot be forgotten: a hash\n"
            "# recorded now attests to content NOW.  It is not evidence that the file was never\n"
            "# modified earlier.  For files created during P7-A1R this manifest is a forward lock and\n"
            "# nothing more.\n"
            "#\n"
            "# Two claims below ARE backward locks, and they are the only two this stage can make:\n"
            "# the historical P7-A1 FAIL verdict and the preserved original failing test are\n"
            "# re-verified against the P7-A1 manifest, which was cut before any P7-A1R file existed.\n"
            "# Between them they make 'the assertion was replaced and the verdict was not' a\n"
            "# measurable claim.  See historical_fail_verdict_intact().\n"
            "#\n"
            "# This manifest exists because the P5 baseline checker cannot see files added after the\n"
            "# P5 baseline.  Six generations of artifacts have now fallen in that blind spot --\n"
            "# including all four P7-A1R documents and the corrected benchmark test.  This is the\n"
            "# coverage for P7-A1R.\n"
            "#\n"
            "# FORMAT:  <sha256>  <relpath>\n"
            f"# Generated: {created}\n"
            f"# Files: {len(entries) + len(legacy_entries)} total "
            f"({len(in_base)} already in the P5 baseline, {len(new)} previously uncovered, "
            f"{len(legacy_entries)} under legacy/, which no manifest has covered before)\n"
            f"# Chains sampled by this stage at creation: {chains_sampled}\n"
            f"# Model changes to accepted src/ modules by this stage: 0 "
            f"({len(DECLARED_NEW_SRC_BY_THIS_STAGE)} new module added by this stage; "
            f"{len(DECLARED_NEW_SRC)} declared new relative to P7-A0, inherited from P7-A1: "
            f"{', '.join(DECLARED_NEW_SRC) or 'none'})\n"
            f"# P7-A1-era files edited by this stage: {len(DECLARED_P7A1_EDITS)} "
            f"({', '.join(sorted(DECLARED_P7A1_EDITS)) or 'none'})\n"
            "\n"
            f"# --- covered by the P5 baseline ({len(in_base)}) ---\n")
        for rel, h in in_base:
            fh.write(f"{h}  {rel}\n")
        fh.write(f"\n# --- NOT covered before this checkpoint ({len(new)}) ---\n")
        for rel, h in new:
            fh.write(f"{h}  {rel}\n")
        fh.write(f"\n# --- legacy/ preservation copies ({len(legacy_entries)}) ---\n"
                 "# This section exists because p6h_manifest.SCOPE_DIRS does not walk legacy/, so\n"
                 "# the artifacts this stage preserved -- the original failing test module, its\n"
                 "# output, and the P7-A1 log -- would otherwise sit outside every manifest in the\n"
                 "# repository, which is the same blind spot this manifest was written to close.\n"
                 "# The shared instrument was deliberately NOT widened: five earlier manifests were\n"
                 "# cut under that constant, and widening it would change what an accepted record\n"
                 "# means.  prov.read_manifest parses this section identically, so the self-check\n"
                 "# below covers it with no further changes.\n")
        for rel, h in legacy_entries:
            fh.write(f"{h}  {rel}\n")
        fh.flush()
        os.fsync(fh.fileno())
    return created, len(entries) + len(legacy_entries), len(in_base), len(new)


def _self_check(manifest_path: str) -> dict:
    rec = prov.verify(manifest=manifest_path)["p6"]
    return {"recorded": rec["recorded"], "ok": rec["ok"], "changed": rec["changed"],
            "missing": rec["missing"],
            "clean": not (rec["changed"] or rec["missing"]) and rec["recorded"] > 0}


def _payload(priors: dict, frozen: dict, missing: list, absent: list, src: dict, verdict: dict,
             edits: dict, parser: dict, criteria: dict, post: dict) -> dict:
    return {
        "stage": "P7-A1R",
        "section": ("sections 1-8 -- preserve the historical FAIL, correct the U = 0 reference, audit "
                    "the smoke gates, validate the spin offset statistically, repair the regression "
                    "parser, run one bounded smoke test, produce the four deliverables and this "
                    "checkpoint, and answer the eight decision-gate questions"),
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "sampling_performed_by_this_stage": bool(post.get("smoke_payload", {}).get("n_chains")),
        "note": (
            "P7-A1R is a validation-repair stage.  It replaces the active U = 0 assertion's "
            "*reference* -- which compared a continuous-bath chain against a two-level-bath exact "
            "answer -- with the exact occupation of the same continuum, and it audits the smoke "
            "gates and the spin-offset statistic.  The accepted solver is untouched: no src/ module "
            "was modified and none was added.  The P7-A1 historical verdict remains FAIL / STOP and "
            "is re-verified against the P7-A1 manifest rather than restated.  P7-A2, P7-B, P7-C and "
            "any two-dimensional scan remain NOT AUTHORIZED."
        ),
        "authorization_constraints": {
            "p7a2_independent_physical_validation": "NOT AUTHORIZED",
            "p7b_two_dimensional_pilot": "NOT AUTHORIZED",
            "p7c_production_phase_map_scan": "NOT AUTHORIZED",
            "two_dimensional_parameter_scan": "NOT AUTHORIZED",
            "relabelling_of_the_p7a1_fail_verdict": "FORBIDDEN",
            "overwriting_the_historical_fail_verdict": "FORBIDDEN",
            "modification_of_accepted_p5_p6_p7a0_baselines": "FORBIDDEN",
            "editing_AUTONOMOUS_PROGRESS_md": "FORBIDDEN",
            "increasing_the_sampling_budget_to_obtain_a_pass": "FORBIDDEN",
            "more_than_two_workers": "FORBIDDEN",
            "more_than_15_minutes_of_additional_sampler_wall_clock": "FORBIDDEN",
            "re_cutting_a_frozen_cut": "FORBIDDEN",
            "requirements_beyond_the_authorization": "NOT PERFORMED",
            "stops_at": "the P7-A1R decision gate",
        },
        "historical_verdict_preservation": verdict,
        "edit_surface_since_p7a1": edits,
        "accepted_solver_preservation": src,
        "regression_instrument": parser,
        "criteria_frozen_before_sampling": criteria,
        "smoke_postflight": post,
        "frozen_pins": _frozen_pins(),
        "prior_manifests": priors,
        "frozen_deliverables": frozen,
        "required_substrings_missing": missing,
        "required_substrings_present": (not missing and not absent),
        "deliverables_absent": absent,
        "this_stage_declared_edits": DECLARED_STAGE_EDITS,
        "declared_p7a1_edits": DECLARED_P7A1_EDITS,
        "declared_new_src_modules": list(DECLARED_NEW_SRC),
        "declared_new_src_modules_by_this_stage": list(DECLARED_NEW_SRC_BY_THIS_STAGE),
        "caps": CAPS,
    }


def build(quiet: bool = False) -> dict:
    """Verify everything, freeze the deliverables, cut the checkpoint.

    Order matters and it is the same ordering P6-M through P7-A1 used: the manifest is cut *before*
    the provenance record is written, so the record can name the manifest's hash and the manifest
    cannot contain a hash of a file that does not exist yet.
    """
    if not quiet:
        print("P7-A1R -- verify priors, certify the historical verdict, prove the parser repair, "
              "account for the sampling, cut the checkpoint")
        print("  verifying prior manifests:")
    priors = verify_priors(quiet=quiet)
    if not quiet:
        print("  historical FAIL verdict preservation (backward lock against the P7-A1 manifest):")
    verdict = historical_fail_verdict_intact(quiet=quiet)
    if not quiet:
        print("  edit surface since P7-A1:")
    edits = changes_since_p7a1_are_declared(quiet=quiet)
    if not quiet:
        print("  accepted solver preservation (backward lock against the P7-A0 manifest):")
    src = no_accepted_src_module_modified(quiet=quiet)
    if not quiet:
        print("  section 5 regression parser:")
    parser = regression_instrument_fixed(quiet=quiet)
    if not quiet:
        print("  section 6 freeze gates and post-flight:")
    criteria = criteria_frozen_before_sampling(quiet=quiet)
    post = smoke_postflight(quiet=quiet)

    frozen, missing, absent = freeze_deliverables()
    payload = _payload(priors, frozen, missing, absent, src, verdict, edits, parser, criteria, post)

    pins = payload["frozen_pins"]
    payload["all_priors_intact"] = all(v["intact"] for v in priors.values())
    payload["deliverables_pinned"] = all(
        pins[k]["sha256"] for k in ("p7a1r_reference_correction", "p7a1r_smoke_gate_audit",
                                    "p7a1r_statistical_validation", "p7a1r_decision"))
    payload["deliverables_exist"] = _check_deliverables_exist()
    payload["pins_present"] = all(v["sha256"] is not None for v in pins.values())

    chains_sampled = int(post["smoke_payload"].get("n_chains") or 0)
    baseline = set(prov.read_manifest(P5_BASELINE)) if os.path.isfile(P5_BASELINE) else set()
    exclude = [CHECKPOINT, RECORD]
    created, n_total, n_base, n_new = _write_manifest(
        CHECKPOINT, baseline,
        "end-of-stage checkpoint.  Single cut: the smoke exposure is fixed in "
        "config/p7a1r_smoke.json before the run, so there is no pre/post pair to take.",
        chains_sampled=chains_sampled, exclude=exclude)
    payload["checkpoint"] = {
        "path": os.path.relpath(CHECKPOINT, ROOT).replace(os.sep, "/"),
        "created_utc": created, "n_files": n_total, "n_in_p5_baseline": n_base,
        "n_previously_uncovered": n_new,
        "excluded_self_references": [os.path.relpath(p, ROOT).replace(os.sep, "/")
                                     for p in exclude],
        "chains_sampled_at_creation": chains_sampled,
        "self_check": _self_check(CHECKPOINT),
    }
    payload["all_checks_pass"] = bool(
        payload["all_priors_intact"] and payload["required_substrings_present"]
        and payload["deliverables_pinned"] and payload["deliverables_exist"]["all_present"]
        and payload["pins_present"] and src["p7a1r_accepted_solver_preserved"]
        and verdict["verdict_preserved"] and edits["edit_surface_is_as_declared"]
        and parser["fix_demonstrated_on_the_recorded_bytes"] and criteria["holds"]
        and post["accounted_for"] and payload["checkpoint"]["self_check"]["clean"])

    with open(RECORD, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(payload, fh, indent=2, sort_keys=False)
        fh.write("\n")

    if not quiet:
        print(f"  priors intact: {payload['all_priors_intact']}")
        print(f"  historical FAIL verdict preserved: {verdict['verdict_preserved']}")
        print(f"  edit surface as declared: {edits['edit_surface_is_as_declared']}")
        print(f"  accepted solver preserved: {src['p7a1r_accepted_solver_preserved']}")
        print(f"  parser fix demonstrated: {parser['fix_demonstrated_on_the_recorded_bytes']}")
        print(f"  criteria frozen before sampling: {criteria['holds']}")
        print(f"  deliverables present: {payload['deliverables_exist']['all_present']}"
              + (f"  ABSENT: {absent}" if absent else ""))
        print(f"  required substrings present: {not missing}"
              + (f"  MISSING: {missing}" if missing else ""))
        print(f"  section 6 accounted for: {post['accounted_for']} "
              f"(decision {post['smoke_payload']['decision']!r}, {chains_sampled} chains)")
        print(f"  checkpoint: {n_total} files ({n_base} in P5 baseline, {n_new} new), "
              f"self-check {'clean' if payload['checkpoint']['self_check']['clean'] else 'DIRTY'}")
        print(f"  ALL CHECKS PASS: {payload['all_checks_pass']}")
        print(f"  -> {os.path.relpath(RECORD, ROOT)}")
    return payload


def verify(quiet: bool = False) -> dict:
    """Re-verify an existing checkpoint without rewriting it."""
    man_rec = _self_check(CHECKPOINT)
    p5 = prov.verify()["p5"]
    priors = {}
    for label, path in PRIOR_MANIFESTS:
        rec = prov.verify()["p5"] if label == "p5_baseline" else prov.verify(manifest=path)["p6"]
        prior = dict(PRIOR_DECLARED_EDITS.get(label, {}))
        for p, why in SUCCESSOR_ARTIFACTS.get(label, {}).items():
            prior.setdefault(p, why)
        prior.update(THIS_STAGE_EDITS_TO_A_PRIOR_ERA.get(label, {}))
        undeclared = [c for c in rec["changed"] if c["path"] not in prior]
        priors[label] = {"recorded": rec["recorded"], "ok": rec["ok"], "missing": rec["missing"],
                         "undeclared_changes": undeclared,
                         "intact": (not undeclared and not rec["missing"] and rec["recorded"] > 0)}
    rec = json.load(open(RECORD, encoding="utf-8")) if os.path.isfile(RECORD) else {}
    frozen_ok = True
    for rel, entry in (rec.get("frozen_deliverables") or {}).items():
        p = os.path.join(ROOT, rel)
        if not os.path.isfile(p) or man.sha256_file(p) != entry.get("sha256"):
            frozen_ok = False
    pins_ok = all(v["sha256"] is not None for v in (rec.get("frozen_pins") or {}).values())
    verdict = historical_fail_verdict_intact(quiet=quiet)
    edits = changes_since_p7a1_are_declared(quiet=quiet)
    parser = regression_instrument_fixed(quiet=quiet)
    src = no_accepted_src_module_modified(quiet=quiet)
    criteria = criteria_frozen_before_sampling(quiet=quiet)
    post = smoke_postflight(quiet=quiet)
    out = {"checkpoint_manifest": man_rec, "p5_baseline_ok": p5["ok"],
           "p5_baseline_recorded": p5["recorded"], "priors": priors,
           "frozen_documents_unchanged": frozen_ok, "pins_present": pins_ok,
           "historical_verdict_preserved": verdict["verdict_preserved"],
           "edit_surface_as_declared": edits["edit_surface_is_as_declared"],
           "parser_fix_demonstrated": parser["fix_demonstrated_on_the_recorded_bytes"],
           "criteria_frozen_before_sampling": criteria["holds"],
           "accepted_solver_preserved": src["p7a1r_accepted_solver_preserved"],
           "smoke_accounted_for": post["accounted_for"],
           "all_checks_pass": bool(man_rec["clean"] and p5["ok"] and frozen_ok and pins_ok
                                   and verdict["verdict_preserved"]
                                   and edits["edit_surface_is_as_declared"]
                                   and parser["fix_demonstrated_on_the_recorded_bytes"]
                                   and criteria["holds"]
                                   and src["p7a1r_accepted_solver_preserved"]
                                   and post["accounted_for"]
                                   and all(v["intact"] for v in priors.values()))}
    if not quiet:
        print(f"checkpoint manifest: {man_rec['recorded']} recorded, "
              f"{len(man_rec['changed'])} changed, {len(man_rec['missing'])} missing -> "
              f"{'clean' if man_rec['clean'] else 'DIRTY'}")
        for label, v in priors.items():
            print(f"  {label:12s} {v['ok']}/{v['recorded']} OK, "
                  f"{len(v['undeclared_changes'])} undeclared change(s) -> "
                  f"{'intact' if v['intact'] else 'VIOLATION'}")
        print(f"  historical FAIL verdict preserved: {verdict['verdict_preserved']}")
        print(f"  edit surface as declared: {edits['edit_surface_is_as_declared']}")
        print(f"  parser fix demonstrated: {parser['fix_demonstrated_on_the_recorded_bytes']}")
        print(f"  criteria frozen before sampling: {criteria['holds']}")
        print(f"  accepted solver preserved: {src['p7a1r_accepted_solver_preserved']}")
        print(f"  frozen documents unchanged: {frozen_ok};  pins present: {pins_ok}")
        print(f"  ALL CHECKS PASS: {out['all_checks_pass']}")
    return out


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--verify", action="store_true",
                    help="re-verify an existing checkpoint without rewriting it")
    ap.add_argument("--quiet", action="store_true")
    args = ap.parse_args(argv)
    if args.verify:
        return 0 if verify(quiet=args.quiet)["all_checks_pass"] else 1
    return 0 if build(quiet=args.quiet)["all_checks_pass"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
