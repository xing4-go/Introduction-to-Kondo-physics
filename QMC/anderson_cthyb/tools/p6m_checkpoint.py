"""P6-M task 1 -- preserve historical evidence, verify the pre-registration, record provenance.

The P6-M authorization asks, *before any new simulation*, for five things:

1. **Verify the P5 baseline** -- re-hashed against ``checkpoints/P6_baseline/p5_baseline_sha256.txt``.
2. **Verify the accepted P6-L1 and P6-L2 manifests** -- every accepted manifest from P6-H through
   P6-L2, each re-hashed against its own manifest, with each earlier stage's declared edits carried
   forward by *importing* that stage's declaration rather than retyping it.
3. **Record the exact hash of the frozen P6-L2 revised criteria** -- ``docs/P6_L2_revised_criteria.md``
   hashed whole and section by section, with assertions that the defining strings are present.  A
   preservation claim about text that is not there is worthless.
4. **Preserve all previous FAIL and INCONCLUSIVE verdicts** -- the P6-L1 FAIL/BLOCKED strings, the
   P6-L2 STOP, the P6-L1 experiment report's NOT EXECUTED scope, asserted present, and hashed.
5. **Create the P6-M checkpoint** -- the pre-registration (``docs/P6_M_design.md``) and the resolved
   config (``config/p6m_validation.json``) pinned, and the two cells' raw files recorded as
   **absent**, which is what "previously unmeasured" means and is the reason this stage can validate
   the criteria rather than re-calibrate them.

Everything lands in ``results/p6m_provenance.json`` before a sweep is taken.

The pre-flight dataset check
----------------------------
P6-L2 could freeze a dataset that existed: its 72 chains were P6-L1's.  P6-M's 24 chains do not
exist yet at ``--pre``, and that absence is not an omission to be tolerated -- it is the property the
authorization demands ("one previously unmeasured Tier-1 point") and the property that makes the
validation independent of the calibration.  So the ``--pre`` step asserts the absence explicitly and
records it, and the end-of-stage ``--v2`` step asserts the presence and cross-checks each npz against
the sha256 its own sidecar recorded at write time.

Nothing here edits any historical artifact.  In particular ``docs/P6_L1_ed_oracle.json`` is hashed
and pinned but **not** repaired: its ``y = 6`` entries are keyed with ``x0_y6``/``x1_y6`` exchanged
(diagnosed in ``docs/P6_M_design.md`` section 3), and the rule that follows from it -- select the
oracle by its own ``x``/``eps_d`` fields, never by its key -- is a *reading* rule for P6-M, declared
in the pre-registration, not a change to the frozen file.

Usage
-----
    python tools/p6m_checkpoint.py --pre    # BEFORE any sampling: verify priors, pin, assert absence
    python tools/p6m_checkpoint.py          # end of stage: v1
    python tools/p6m_checkpoint.py --v2     # end of stage: verify against v1, write v2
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
import p6l2_checkpoint as p6l2  # noqa: E402

__all__ = ["build_pre", "build", "build_v2", "verify_priors", "freeze_text",
           "dataset_preflight", "freeze_dataset"]

ROOT = _ROOT
MANIFEST_DIR = os.path.join(ROOT, "checkpoints", "P6_M_manifest")
CHECKPOINT_PRE = os.path.join(MANIFEST_DIR, "p6m_artifacts_sha256_pre.txt")
CHECKPOINT = os.path.join(MANIFEST_DIR, "p6m_artifacts_sha256_v1.txt")
CHECKPOINT_V2 = os.path.join(MANIFEST_DIR, "p6m_artifacts_sha256_v2.txt")
RECORD_PRE = os.path.join(ROOT, "results", "p6m_provenance.json")
RECORD = os.path.join(ROOT, "results", "p6m_checkpoint.json")
RECORD_V2 = os.path.join(ROOT, "results", "p6m_checkpoint_v2.json")

#: Every accepted manifest before P6-M, in order.  P6-L2's two end-of-stage manifests come last:
#: they are what attest the frozen revised criteria and the preserved P6-L1 verdicts.
PRIOR_MANIFESTS = tuple(p6l2.PRIOR_MANIFESTS) + (
    ("p6l2_v1", os.path.join(ROOT, "checkpoints", "P6_L2_manifest",
                             "p6l2_artifacts_sha256_v1.txt")),
    ("p6l2_v2", os.path.join(ROOT, "checkpoints", "P6_L2_manifest",
                             "p6l2_artifacts_sha256_v2.txt")),
)

#: P6-L2's own declared edits, carried forward by import.  Without this, P6-L2's documented tool
#: edit would reappear at P6-M as a fresh, unexplained violation.
PRIOR_DECLARED_EDITS = dict(p6l2.PRIOR_DECLARED_EDITS)
PRIOR_DECLARED_EDITS["p6l2_v1"] = p6l2.DECLARED_STAGE_EDITS
PRIOR_DECLARED_EDITS["p6l2_v2"] = p6l2.DECLARED_STAGE_EDITS

#: Files a stage's v1 manifest necessarily recorded before that stage's own v2 step rewrote them.
SUCCESSOR_ARTIFACTS = dict(p6l2.SUCCESSOR_ARTIFACTS)
SUCCESSOR_ARTIFACTS["p6l2_v1"] = {
    "checkpoints/P6_L2_manifest/p6l2_artifacts_sha256_v2.txt":
        "written by P6-L2's own --v2 run, after the v1 manifest that recorded its earlier state. "
        "Its final content is the P6-L2 v2 manifest, which verifies clean.",
    "results/p6l2_checkpoint_v2.json":
        "the P6-L2 v2 record, rewritten by the run that produced it, after the v1 manifest recorded "
        "its earlier state.  Attested by p6l2_artifacts_sha256_v2.txt, which verifies clean.",
}

SUCCESSOR_EVIDENCE = dict(p6l2.SUCCESSOR_EVIDENCE)
SUCCESSOR_EVIDENCE["p6l2_v1"] = {
    "record": "results/p6l2_checkpoint_v2.json",
    "manifest": "checkpoints/P6_L2_manifest/p6l2_artifacts_sha256_v2.txt",
    "record_flag": "all_checks_pass",
}

#: (document, heading prefixes, what the freeze is for).
FROZEN_TEXT = (
    ("docs/P6_L2_revised_criteria.md", ("## ", "### "),
     "the FROZEN corrected criteria M1' and M2' this stage validates.  Hashed whole and section by "
     "section BEFORE the validation data exists, which is the only ordering in which 'the criteria "
     "were not recalibrated on the new point' is a checkable claim."),
    ("docs/P6_L1_decision_report.md", ("## ", "### "),
     "the P6-L1 FAIL verdict, preserved verbatim.  P6-M does NOT relabel it."),
    ("docs/P6_L1_experiment_report.md", ("## ",),
     "the P6-L1 record of what was executed, including the NOT EXECUTED status of x0_y6 and x0_y1 -- "
     "the fact that this stage's point was previously unmeasured."),
    ("docs/P6_L2_decision_report.md", ("## ", "### "),
     "the P6-L2 STOP decision, preserved verbatim, including its statement of the validation gap "
     "this stage closes."),
    ("docs/P6_M_design.md", ("## ",),
     "THIS stage's pre-registration: the point and its verification against the frozen design, the "
     "oracle-selection rule, the exposure, the budget stop and the analysis plan.  Pinned here so "
     "that the plan cannot drift after the results are in."),
    ("docs/P6_L1_design.md", ("## ",),
     "the frozen Tier-1 design the point is drawn from (section 4, the point table)."),
)

#: Substrings that must be present before a freeze is recorded.
REQUIRED_SUBSTRINGS = (
    ("docs/P6_L2_revised_criteria.md", "# P6-L2 — Revised criteria M1′ and M2′ (FROZEN)"),
    ("docs/P6_L2_revised_criteria.md", "## 2. Gate M1′ — spin symmetry"),
    ("docs/P6_L2_revised_criteria.md", "## 3. Gate M2′ — certification of the reported errors"),
    ("docs/P6_L2_revised_criteria.md", "rel_sd(σ̂_i) = ½·√( 2(2W_i + 1)/N + 2/n_eff,i )  ≤  0.15"),
    ("docs/P6_L1_decision_report.md", "# FAIL"),
    ("docs/P6_L1_decision_report.md", "**for the executed scope**"),
    ("docs/P6_L1_decision_report.md", "**BLOCKED**"),
    ("docs/P6_L1_experiment_report.md", "**NOT EXECUTED**"),
    ("docs/P6_L2_decision_report.md", "# STOP"),
    ("docs/P6_M_design.md", "**Point: `x0_y6`"),
    ("docs/P6_M_design.md", "The oracle is selected **by its own `x`/`eps_d` fields**"),
)

#: This stage's deliverables, for the v2 record.
DELIVERABLES = (
    "docs/P6_M_independent_validation.md",
    "docs/P6_M_statistical_results.md",
    "docs/P6_M_decision_report.md",
)

#: Paths whose development history is declared, with the reason.  Hashes are recomputed and
#: reported, never declared.  Any drift outside this table fails the verification.
DECLARED_STAGE_EDITS = {
    "tools/p6m_checkpoint.py":
        "this tool itself: the --v2 mode cannot be hashed by its own v1 run, because the manifest "
        "cannot contain a hash of the checker in a state that does not exist yet.  Its final hash "
        "is in the v2 manifest.",
}

#: The frozen pins this stage reads the criteria and the oracle through.
PINS = (
    ("p6l2_revised_criteria", "docs/P6_L2_revised_criteria.md"),
    ("p6l2_readjudicate", "tools/p6l2_readjudicate.py"),
    ("p6k_criteria", "docs/P6_K_production_criteria.md"),
    ("p6l1_analyze", "tools/p6l1_analyze.py"),
    ("p6l1_run_driver", "tools/p6l1_run.py"),
    ("ed_oracle", "docs/P6_L1_ed_oracle.json"),
    ("p6m_design", "docs/P6_M_design.md"),
    ("p6m_config", "config/p6m_validation.json"),
    ("p6l1_config", "config/p6l1_tier1.json"),
)

#: This stage's cells: one point, the production rung, both arms.
DATASET_POINT = "x0_y6"
DATASET_RUNG = 128
DATASET_ARMS = ("D", "E")
DATASET_CHAINS = tuple(range(12))
EXPECTED_NPZ = len(DATASET_ARMS) * len(DATASET_CHAINS)


def dataset_files() -> list:
    """The explicit expected file list.  Explicit, not a glob, so a missing file is a recorded
    absence rather than a silently shorter list -- the defect class P6-L1's analyzer guards."""
    out = []
    for arm in DATASET_ARMS:
        cell = f"p6m_{DATASET_POINT}_ntau{DATASET_RUNG}_{arm}"
        out.append(f"results/{cell}.json")
        for i in DATASET_CHAINS:
            out.append(f"results/{cell}_ch{i:02d}.npz")
    return out


def dataset_preflight(quiet: bool = True) -> dict:
    """Assert the 24 chains are ABSENT.  This is the pre-registration's central claim.

    "One previously unmeasured Tier-1 point" is what makes this a *validation* of the criteria
    rather than a second calibration of them.  If any of these files already existed, the point
    would be a re-measurement and the independence claim would be false -- so the claim is checked
    against the filesystem here, before sampling, instead of being asserted in prose.
    """
    present = [rel for rel in dataset_files() if os.path.isfile(os.path.join(ROOT, rel))]
    stale_ledger = os.path.join(ROOT, "results", "p6m_run_ledger.json")
    out = {"expected_files": dataset_files(), "n_expected": len(dataset_files()),
           "n_expected_npz": EXPECTED_NPZ,
           "present_before_sampling": present,
           "n_present_before_sampling": len(present),
           "ledger_present_before_sampling": os.path.isfile(stale_ledger),
           "unmeasured": not present and not os.path.isfile(stale_ledger),
           "why": ("The 24 chains of P6-M's two cells must not exist before this stage samples "
                   "them, and no P6-M ledger may exist either.  Both absences are what make the "
                   "point independent of the M1'/M2' calibration set.")}
    if not quiet:
        print(f"    pre-flight: {len(present)} of {len(dataset_files())} expected files already "
              f"present -> {'UNMEASURED (as required)' if out['unmeasured'] else 'ALREADY MEASURED'}")
    return out


def freeze_dataset(quiet: bool = True) -> dict:
    """End of stage: hash the 24 chains and re-verify each against its sidecar's ``npz_sha256``.

    Two independent claims, deliberately separated:

    * the **hash recorded now** says the file is what this stage analysed;
    * the **sidecar cross-check** says the file is what the sampling driver wrote -- the driver
      records ``npz_sha256`` at write time and resumes only when it matches, so a file that still
      matches cannot have been substituted or edited after the run.
    """
    files, mismatches, missing = {}, [], []
    for rel in dataset_files():
        p = os.path.join(ROOT, rel)
        if not os.path.isfile(p):
            missing.append(rel)
            continue
        files[rel] = {"sha256": man.sha256_file(p), "bytes": os.path.getsize(p)}
    for arm in DATASET_ARMS:
        cell = f"p6m_{DATASET_POINT}_ntau{DATASET_RUNG}_{arm}"
        sc_rel = f"results/{cell}.json"
        sc_p = os.path.join(ROOT, sc_rel)
        if not os.path.isfile(sc_p):
            continue
        sc = json.load(open(sc_p, encoding="utf-8"))
        for i, _seed in enumerate(sc["seeds"]):
            rec = sc["per_chain"].get(f"chain{i}")
            rel = f"results/{cell}_ch{i:02d}.npz"
            if rec is None:
                mismatches.append({"file": rel, "why": "not declared complete by the sidecar"})
                continue
            got = files.get(rel, {}).get("sha256")
            if got != rec.get("npz_sha256"):
                mismatches.append({"file": rel, "sidecar_npz_sha256": rec.get("npz_sha256"),
                                   "on_disk_sha256": got,
                                   "why": "hash differs from the sidecar record"})
    n_npz = sum(1 for r in files if r.endswith(".npz"))
    out = {"n_files_recorded": len(files), "n_npz": n_npz,
           "n_sidecars": len(files) - n_npz, "expected_npz": EXPECTED_NPZ,
           "missing": missing, "sidecar_mismatches": mismatches, "files": files,
           "frozen": (not missing and not mismatches and n_npz == EXPECTED_NPZ)}
    if not quiet:
        print(f"    dataset: {n_npz} npz + {len(files) - n_npz} sidecars, "
              f"{len(mismatches)} sidecar mismatch(es), {len(missing)} missing -> "
              f"{'FROZEN' if out['frozen'] else 'INCOMPLETE'}")
    return out


def verify_priors(quiet: bool = True) -> dict:
    """Re-hash every accepted manifest.  A manifest with 0 entries is a violation, not a pass."""
    out = {}
    for label, path in PRIOR_MANIFESTS:
        rec = prov.verify(manifest=path)["p6"] if label != "p5_baseline" else prov.verify()["p5"]
        prior = dict(PRIOR_DECLARED_EDITS.get(label, {}))
        for p, why in SUCCESSOR_ARTIFACTS.get(label, {}).items():
            prior.setdefault(p, why)
        declared = [dict(c, declared_by=label, reason=prior[c["path"]])
                    for c in rec["changed"] if c["path"] in prior]
        undeclared = [c for c in rec["changed"] if c["path"] not in prior]
        clean = (not undeclared and not rec["missing"] and rec["recorded"] > 0)
        out[label] = {"path": os.path.relpath(path, ROOT).replace(os.sep, "/"),
                      "sha256": man.sha256_file(path) if os.path.isfile(path) else None,
                      "recorded": rec["recorded"], "ok": rec["ok"],
                      "changed": rec["changed"], "missing": rec["missing"],
                      "declared_changes": declared, "undeclared_changes": undeclared,
                      "successor_artifacts_evidence": p6l2._successor_evidence(label),
                      "intact": clean}
        if not quiet:
            print(f"    {label:12s} {rec['ok']}/{rec['recorded']} OK, "
                  f"{len(rec['changed'])} changed ({len(declared)} declared, "
                  f"{len(undeclared)} undeclared), {len(rec['missing'])} missing -> "
                  f"{'intact' if clean else 'VIOLATION'}")
    return out


def freeze_text() -> tuple:
    """Per-section hashes of the frozen criteria and preserved verdicts, plus assertions."""
    frozen, missing = {}, []
    for rel, prefixes, why in FROZEN_TEXT:
        path = os.path.join(ROOT, rel)
        text = open(path, encoding="utf-8").read()
        secs = p6i.extract_sections(path, prefixes=prefixes)
        frozen[rel] = {"why": why, "sha256": man.sha256_file(path),
                       "n_sections": len(secs),
                       "sections": {h: p6i.sha256_text(t) for h, t in secs.items()}}
        for rel2, needle in REQUIRED_SUBSTRINGS:
            if rel2 == rel and needle not in text:
                missing.append({"document": rel, "required": needle})
    return frozen, missing


def _frozen_pins() -> dict:
    pins = {}
    for key, rel in PINS:
        p = os.path.join(ROOT, rel)
        pins[key] = {"path": rel,
                     "sha256": man.sha256_file(p) if os.path.isfile(p) else None,
                     "bytes": os.path.getsize(p) if os.path.isfile(p) else None}
    return pins


def _oracle_rule() -> dict:
    """The pre-declared oracle-selection rule, with the defect it resolves recorded as data.

    ``docs/P6_L1_ed_oracle.json`` keys its ``y = 6`` entries with ``x0_y6`` and ``x1_y6`` exchanged.
    P6-M reads that file by its own ``x``/``eps_d`` fields instead, and records here which entry it
    will use and which adjacent entry would have been picked by key -- so that the comparison is
    auditable and the defect is a finding rather than a silent correction.
    """
    path = os.path.join(ROOT, "docs", "P6_L1_ed_oracle.json")
    doc = json.load(open(path, encoding="utf-8"))
    flat = {}
    for grp in ("tier1", "partners", "context"):
        for k, v in (doc.get(grp) or {}).items():
            flat.setdefault(k, dict(v, _group=grp))
    by_content = {k: v for k, v in flat.items()
                  if abs(float(v.get("x", 1e9)) - 0.0) < 1e-12 and abs(float(v.get("y", 1e9)) - 6.0) < 1e-12}
    keyed = flat.get("x0_y6")
    pick = None
    if by_content:
        pick = next(iter(by_content.values()))
    return {
        "rule": "select by the entry's own x and eps_d fields, never by its dict key",
        "target": {"x": 0.0, "y": 6.0},
        "selected_by_content": pick,
        "selected_by_content_key": next(iter(by_content), None) if by_content else None,
        "entry_under_the_key_x0_y6": keyed,
        "defect": ("the tier1/partners y=6 entries have their keys exchanged: the entry keyed "
                   "x0_y6 carries x = 1.0, eps_d = -6 (the FULL impurity) and the entry keyed "
                   "x1_y6 carries x = 0.0, eps_d = 0 (the nearly empty one).  M_loc^2 is "
                   "particle-hole invariant so the exchange is invisible to the only oracle field "
                   "P6-L1's gates consume, but n_up/n_dn/D_occ differ by 0.689 between the two.  "
                   "Recorded here; the frozen file is NOT modified."),
    }


def _payload(kind: str, priors: dict, frozen: dict, missing: list, preflight: dict) -> dict:
    return {
        "stage": "P6-M",
        "section": ("task 1 -- preserve historical evidence, verify the pre-registration, record "
                    "provenance"),
        "kind": kind,
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "sampling_performed_before_this_record": False,
        "note": (
            "P6-M validates the FROZEN corrected criteria M1' and M2' on ONE previously unmeasured "
            "Tier-1 point (x0_y6, both arms, 12 chains each at n_tau=128).  The criteria are hashed "
            "here before the validation data exists, so that 'they were not recalibrated on the new "
            "point' is checkable.  No historical criterion, threshold, verdict or benchmark is "
            "modified."
        ),
        "authorization_constraints": {
            "one_point_only": True,
            "other_tier1_points": "NOT AUTHORIZED",
            "tier2_validation": "NOT AUTHORIZED",
            "p7_two_dimensional_scan": "NOT AUTHORIZED",
            "recalibration_on_new_data": "FORBIDDEN",
            "post_hoc_threshold_changes": "FORBIDDEN",
            "does_not_relabel": ("P6-L1 remains FAIL for the executed scope; P6-L2 remains STOP; no "
                                 "earlier cell or criterion is relabelled by this stage"),
            "max_concurrent_workers": 2,
        },
        "frozen_pins": _frozen_pins(),
        "ed_oracle_rule": _oracle_rule(),
        "prior_manifests": priors,
        "frozen_accepted_text": frozen,
        "required_substrings_missing": missing,
        "required_substrings_present": not missing,
        "dataset_preflight": preflight,
        "this_stage_declared_edits": DECLARED_STAGE_EDITS,
    }


def build_pre(quiet: bool = False) -> dict:
    """The pre-sampling cut: verify everything, pin the pre-registration, cut the checkpoint.

    Order matters and is the authorization's: the manifest is cut *before* the provenance record is
    written, so the record can name the manifest's hash, and the manifest cannot contain a hash of
    a file that does not exist yet.  The record is therefore excluded from its own manifest by
    construction, and the exclusion is recorded rather than hidden.
    """
    if not quiet:
        print("P6-M task 1 -- verify priors, pin the pre-registration, assert the point is unmeasured")
        print("  verifying prior manifests:")
    priors = verify_priors(quiet=quiet)
    frozen, missing = freeze_text()
    if not quiet:
        print("  pre-flight dataset check:")
    preflight = dataset_preflight(quiet=quiet)
    payload = _payload("pre-sampling provenance record (written before a single sweep is taken)",
                       priors, frozen, missing, preflight)
    payload["all_priors_intact"] = all(v["intact"] for v in priors.values())
    payload["pre_registration_pinned"] = (
        payload["frozen_pins"]["p6m_design"]["sha256"] is not None
        and payload["frozen_pins"]["p6m_config"]["sha256"] is not None)

    baseline = _baseline_of(os.path.join(ROOT, "checkpoints", "P6_baseline",
                                         "p5_baseline_sha256.txt"))
    exclude = [CHECKPOINT, CHECKPOINT_V2, RECORD_PRE]
    created, n_total, n_base, n_new = _write_manifest(
        CHECKPOINT_PRE, baseline, "pre-sampling checkpoint (cut before the first chain).",
        exclude=exclude)
    payload["checkpoint"] = {
        "path": os.path.relpath(CHECKPOINT_PRE, ROOT).replace(os.sep, "/"),
        "created_utc": created, "n_files": n_total, "n_in_p5_baseline": n_base,
        "n_previously_uncovered": n_new,
        "excluded_self_references": [os.path.relpath(p, ROOT).replace(os.sep, "/")
                                     for p in exclude],
        "chains_sampled_at_creation": 0,
        "self_check": _self_check(CHECKPOINT_PRE)}
    with open(RECORD_PRE, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(payload, fh, indent=2, sort_keys=False)
        fh.write("\n")
    if not quiet:
        print(f"  priors intact: {payload['all_priors_intact']}")
        print(f"  required substrings present: {not missing}")
        print(f"  pre-registration pinned: {payload['pre_registration_pinned']}")
        print(f"  point unmeasured: {preflight['unmeasured']}")
        print(f"  pre-sampling checkpoint: {n_total} files ({n_base} in baseline, {n_new} new), "
              f"self-check {'clean' if payload['checkpoint']['self_check']['clean'] else 'DIRTY'}")
        print(f"  -> {os.path.relpath(RECORD_PRE, ROOT)}")
    return payload


def _baseline_of(manifest_path: str) -> set:
    """The repo-relative paths a prior manifest covers.

    ``prov.read_manifest`` returns ``{relpath: sha256}``; only the key set is wanted here, because
    ``_write_manifest`` uses the baseline purely as a membership test to split "already covered"
    from "previously uncovered".
    """
    return set(prov.read_manifest(manifest_path)) if os.path.isfile(manifest_path) else set()


def _write_manifest(out_path: str, baseline: set, title: str, exclude=()) -> tuple:
    """Write a checkpoint in the repository's manifest format: ``<sha256>  <relpath>``."""
    skip = {os.path.relpath(p, ROOT).replace(os.sep, "/") for p in exclude}
    files = [rel for rel in man.collect(out_path) if rel not in skip]
    created = datetime.now(timezone.utc).isoformat()
    entries = [(rel, man.sha256_file(os.path.join(ROOT, rel))) for rel in files]
    in_base = [(r, h) for r, h in entries if r in baseline]
    new = [(r, h) for r, h in entries if r not in baseline]

    os.makedirs(os.path.dirname(out_path), exist_ok=True)
    with open(out_path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(
            f"# P6-M -- {title}\n"
            "# Generated by tools/p6m_checkpoint.py.\n"
            "#\n"
            "# Same limitation as every earlier manifest, restated so it cannot be forgotten: a\n"
            "# hash recorded now attests to content NOW.  It is not evidence that the file was\n"
            "# never modified earlier.\n"
            "#\n"
            "# FORMAT:  <sha256>  <relpath>\n"
            f"# Generated: {created}\n"
            f"# Files: {len(entries)} total ({len(in_base)} already in the P5 baseline, "
            f"{len(new)} previously uncovered)\n"
            "\n"
            f"# --- covered by the P5 baseline ({len(in_base)}) ---\n")
        for rel, h in in_base:
            fh.write(f"{h}  {rel}\n")
        fh.write(f"\n# --- NOT covered before this checkpoint ({len(new)}) ---\n")
        for rel, h in new:
            fh.write(f"{h}  {rel}\n")
        fh.flush()
        os.fsync(fh.fileno())
    return created, len(entries), len(in_base), len(new)


def _self_check(manifest_path: str) -> dict:
    rec = prov.verify(manifest=manifest_path)["p6"]
    return {"recorded": rec["recorded"], "ok": rec["ok"], "changed": rec["changed"],
            "missing": rec["missing"],
            "clean": not (rec["changed"] or rec["missing"]) and rec["recorded"] > 0}


def _frozen_text_unchanged(pre: dict) -> bool:
    """Re-hash every document the pre-sampling record froze; any drift is a violation."""
    frozen = pre.get("frozen_accepted_text") or {}
    if not frozen:
        return False
    for rel, rec in frozen.items():
        p = os.path.join(ROOT, rel)
        if not os.path.isfile(p) or man.sha256_file(p) != rec.get("sha256"):
            return False
    return True


def build(quiet: bool = False) -> dict:
    """End of stage: v1 manifest over everything this stage wrote."""
    baseline = _baseline_of(os.path.join(ROOT, "checkpoints", "P6_baseline",
                                         "p5_baseline_sha256.txt"))
    exclude = [CHECKPOINT, CHECKPOINT_V2]
    created, n, nb, nn = _write_manifest(CHECKPOINT, baseline,
                                        "end-of-stage manifest (v1)", exclude=exclude)
    rec = _self_check(CHECKPOINT)
    out = {"stage": "P6-M", "created_utc": created, "manifest": os.path.relpath(CHECKPOINT, ROOT),
           "n_files": n, "n_in_p5_baseline": nb, "n_previously_uncovered": nn,
           "checkpoint_v1": {"self_check": rec},
           "deliverables": {d: ("v1" if os.path.isfile(os.path.join(ROOT, d)) else None)
                            for d in DELIVERABLES}}
    with open(RECORD, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(out, fh, indent=2, sort_keys=False)
        fh.write("\n")
    if not quiet:
        print(f"P6-M v1: {n} files ({nb} in baseline, {nn} new); self-check "
              f"{'clean' if rec['clean'] else 'DIRTY'}")
    return out


def build_v2(quiet: bool = False) -> dict:
    """Verify the v1 manifest, then write v2 covering the files v1 could not cover."""
    v1 = json.load(open(RECORD, encoding="utf-8"))
    v1_check = _self_check(CHECKPOINT)
    baseline = _baseline_of(os.path.join(ROOT, "checkpoints", "P6_baseline",
                                         "p5_baseline_sha256.txt"))
    exclude = [CHECKPOINT_V2]
    created, n, nb, nn = _write_manifest(CHECKPOINT_V2, baseline,
                                        "end-of-stage manifest (v2)", exclude=exclude)
    rec = _self_check(CHECKPOINT_V2)
    pre = json.load(open(RECORD_PRE, encoding="utf-8")) if os.path.isfile(RECORD_PRE) else {}
    dataset = freeze_dataset(quiet=quiet)
    frozen_ok = all(v == "v1" for v in v1["deliverables"].values()) if v1.get("deliverables") else None
    out = {"stage": "P6-M", "created_utc": created, "manifest": os.path.relpath(CHECKPOINT_V2, ROOT),
           "n_files": n, "n_in_p5_baseline": nb, "n_previously_uncovered": nn,
           "checkpoint_v2": {"self_check": rec},
           "v1_manifest_verification": v1_check,
           "verified_against": {"manifest": v1["manifest"], "n_files": v1["n_files"],
                                "all_deliverables_covered_by_v1": bool(frozen_ok)},
           "dataset_freeze": dataset,
           "dataset_frozen": dataset["frozen"],
           "frozen_text_unchanged": _frozen_text_unchanged(pre),
           "all_checks_pass": bool(rec["clean"] and v1_check["clean"] and frozen_ok
                                   and dataset["frozen"] and _frozen_text_unchanged(pre)),
           "deliverables": {d: ("v2" if os.path.isfile(os.path.join(ROOT, d)) else None)
                            for d in DELIVERABLES}}
    with open(RECORD_V2, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(out, fh, indent=2, sort_keys=False)
        fh.write("\n")
    if not quiet:
        print(f"P6-M v2: {n} files ({nn} new); v1 self-check "
              f"{'clean' if v1_check['clean'] else 'DIRTY'}; v2 self-check "
              f"{'clean' if rec['clean'] else 'DIRTY'}; all_checks_pass={out['all_checks_pass']}")
    return out


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--pre", action="store_true",
                    help="run the pre-sampling provenance step (verify priors, pin, assert absence)")
    ap.add_argument("--v2", action="store_true", help="verify v1 and write the v2 manifest")
    args = ap.parse_args(argv)
    if args.v2:
        out = build_v2()
        return 0 if out["all_checks_pass"] else 1
    if args.pre:
        p = build_pre()
        return 0 if (p["all_priors_intact"] and p["required_substrings_present"]
                     and p["pre_registration_pinned"]
                     and p["dataset_preflight"]["unmeasured"]
                     and p["checkpoint"]["self_check"]["clean"]) else 1
    build()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
