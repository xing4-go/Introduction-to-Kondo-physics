"""P7-A0 -- preserve the suspended Pilot, freeze the five deliverables, record provenance.

The P7-A0 authorization is an **architecture audit and design stage**.  It asks for five documents
(documents 1-5 of the set ``docs/P7_A0_*.md``), for the *previously authorized* finite-bath P7-A
Pilot to be **suspended** rather than deleted, and for no sampling to be launched.  This tool is the
provenance half of that, and it does four things:

1. **Re-hash every accepted manifest** -- the P5 baseline, every P6-era manifest from P6-H through
   P6-M, and the P7-A Pilot's own manifest, each against its own recorded hashes, with each earlier
   stage's declared edits carried forward by *importing that stage's declaration* rather than
   retyping it.
2. **Record the suspension as data.**  The Pilot is preserved, not withdrawn and not failed.  Its
   artifacts are re-hashed against the Pilot's own manifest, so "preserved" is a bit-level claim
   about files on disk rather than an assurance in prose.
3. **Freeze the five deliverables** -- each hashed whole and section by section, with assertions that
   the defining strings are present.  A freeze of text that is not there is worthless, so a missing
   substring fails the checkpoint rather than warning.
4. **Create the P7-A0 checkpoint** -- one cut, no v1/v2 second pass.

Why one cut and not two
-----------------------
P6-M needed a ``--pre``/``--v2`` pair because it *sampled*: its central claim was about 24 chain
files that had to be absent before and present after.  P7-A0 samples nothing and is forbidden to.
There is therefore no second state to take a cut of, and no window between the design and the data
in which the design could be influenced by the data.  The structural assertion here is the mirror of
P6-M's: not "the 24 chains are absent" but **"no sampling artifact of this stage exists at all"**.
That absence is checked against the filesystem, and the audit payload's own ``sampling_performed``
flag is read back and cross-checked, so "P7-A0 did not sample" is a fact about files rather than a
sentence in a document.

The Pilot's own provenance record is absent, and is recorded rather than repaired
--------------------------------------------------------------------------------------
``tools/p7a_checkpoint.py::build`` writes ``results/p7a_checkpoint.json`` immediately after the
manifest it cuts.  The manifest is present (538 entries, cut 2026-10-13T08:12:25Z) and verifies
538/538 bit-identical; the record is **not on disk**.  Its absence is not explained by the tool's
own control flow and the cause is not recoverable from the repository, so it is recorded here as an
open observation, not repaired:

* re-running ``tools/p7a_checkpoint.py`` would **re-cut** the Pilot's manifest at a later instant,
  re-hashing every file as it stands *now* and thereby destroying the only evidence that anything
  changed between the two instants.  That is precisely the operation a checkpoint exists to prevent,
  and it is not performed.
* writing the record by hand from the existing manifest would fabricate a contemporaneous provenance
  record with a timestamp it did not have.  That is worse than its absence, and it is not performed.

The consequence is bounded and stated: the Pilot's preservation claim in this checkpoint rests on
**this checkpoint's direct re-verification of the Pilot's manifest** (538/538), not on the absent
record.  The absent record is exactly the artefact whose job was to assert ``all_checks_pass`` for
the Pilot; this checkpoint asserts the stronger thing itself and names the gap.

Nothing here edits any historical artifact, and nothing here generates Monte Carlo data.

Usage
-----
    python tools/p7a0_checkpoint.py            # verify priors, record the suspension, write the checkpoint
    python tools/p7a0_checkpoint.py --verify   # re-verify an existing checkpoint without rewriting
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
import p7a_checkpoint as p7a  # noqa: E402

__all__ = ["build", "verify", "verify_priors", "freeze_deliverables", "sampling_preflight",
           "pilot_preservation", "SUSPENSION", "DELIVERABLES"]

ROOT = _ROOT
MANIFEST_DIR = os.path.join(ROOT, "checkpoints", "P7_A0_manifest")
CHECKPOINT = os.path.join(MANIFEST_DIR, "p7a0_artifacts_sha256_v1.txt")
RECORD = os.path.join(ROOT, "results", "p7a0_checkpoint.json")
P5_BASELINE = os.path.join(ROOT, "checkpoints", "P6_baseline", "p5_baseline_sha256.txt")
P7A_MANIFEST = os.path.join(ROOT, "checkpoints", "P7_A_manifest", "p7a_artifacts_sha256_v1.txt")
P6H_MANIFEST = os.path.join(ROOT, "checkpoints", "P6_H_manifest", "p6_artifacts_sha256.txt")

#: This stage's five deliverables plus the two evidence files that carry its numbers.  The documents
#: are the authorization's section 7 list, one per section of the request; the two non-document files
#: are what makes every number in them checkable.
DELIVERABLES = (
    "docs/P7_A0_continuous_bath_design.md",       # authorization section 2
    "docs/P7_A0_continuous_time_updates.md",      # authorization section 3
    "docs/P7_A0_validation_plan.md",              # authorization section 5
    "docs/P7_A0_migration_plan.md",               # authorization section 6
    "docs/P7_A0_decision_report.md",              # authorization section 7/8
    "tools/p7a0_audit.py",
    "results/p7a0_audit.json",
)

#: The suspension, as data.  The point of recording it here rather than only in prose is that a
#: reader of the results tree can tell that the finite-bath Pilot was *stopped by an authorization
#: change* and not by a failed gate, a budget stop or a defect -- the three reasons every earlier
#: STOP in this project had.
SUSPENSION = {
    "superseded_authorization": (
        "P7-A -- Statistically controlled 2D local-moment map: frozen Pilot design.  Its section 11 "
        "was received truncated at 'G4 -- Primary-observable statistical diagnostics', so its own "
        "precondition (a frozen design AND frozen acceptance criteria) was unmet and it never "
        "sampled; see tools/p7a_checkpoint.py::AUTHORIZATION_STATUS."),
    "superseding_authorization": (
        "P7-A0 -- Continuous-Bath, Continuous-Time CT-HYB Architecture.  Verbatim: 'Suspend the "
        "previously authorized finite-bath P7-A Pilot.  Execute P7-A0 only.'"),
    "status": "SUSPENDED -- not withdrawn, not failed, not superseded by a better result",
    "why": (
        "The ultimate physical target changed: the researcher requires a continuous metallic "
        "conduction bath, not a finite-bath approximation.  The Pilot's four new points, its chain "
        "count, its budget and its arm choice were all designed around a four-level discretised "
        "bath; a map drawn on that bath answers a question about a different Hamiltonian.  The "
        "Pilot is therefore not wrong, it is aimed at a superseded target."),
    "was_ever_executed": False,
    "chains_sampled_by_the_pilot": 0,
    "consequence_for_its_design": (
        "Its physics conclusions remain valid for the finite-bath model, which is still a supported "
        "model: docs/P7_A0_migration_plan.md section 2 keeps the finite-bath production path "
        "executable as the 'finite_discrete' branch, and section 3 makes an unknown model key raise "
        "rather than fall back.  Its two coordinate findings -- that the ED four-level bath has no "
        "constant low-energy width while the continuous target does, and that the two therefore "
        "differ in Delta(tau) by 12 % max / 7.4 % rms at n_bath = 4 -- are what P7-A0 documents 4 "
        "and 5 read through."),
    "artifact_policy": (
        "preserved byte-identical; nothing deleted, nothing moved, nothing re-cut.  Hashes are "
        "re-verified against the Pilot's own manifest in pilot_preservation()."),
}

#: Every accepted manifest before P7-A0, in order.  The Pilot's own manifest comes last: it is the
#: artifact this stage's preservation claim is measured against.
PRIOR_MANIFESTS = tuple(p7a.PRIOR_MANIFESTS) + (("p7a_v1", P7A_MANIFEST),)

#: Earlier stages' declared edits, carried forward BY IMPORT.  Without this, P6-L2's documented tool
#: edit and its v1->v2 record rewrite would reappear at P7-A0 as fresh, unexplained violations.
PRIOR_DECLARED_EDITS = dict(p7a.PRIOR_DECLARED_EDITS)
PRIOR_DECLARED_EDITS["p7a_v1"] = p7a.DECLARED_STAGE_EDITS

SUCCESSOR_ARTIFACTS = dict(p7a.SUCCESSOR_ARTIFACTS)

#: The Pilot's artifacts, whose preservation this stage claims.  Explicit, not a glob: a glob would
#: make a *deleted* file a silently shorter list rather than a recorded absence.
PILOT_ARTIFACTS = (
    "docs/P7_A_design.md",
    "tools/p7a_mapping.py",
    "tools/p7a_registry.py",
    "tools/p7a_checkpoint.py",
    "results/p7a_mapping.json",
    "results/p7a_point_registry.json",
    "checkpoints/P7_A_manifest/p7a_artifacts_sha256_v1.txt",
)

#: The Pilot's own provenance record, which ``tools/p7a_checkpoint.py::build`` writes.  Recorded as
#: an explicit path so that its absence is a recorded observation rather than an omission.
PILOT_RECORD = "results/p7a_checkpoint.json"

#: Files the authorization requires to be *unchanged* by this stage: the shared solver the migration
#: plan says is time-domain agnostic, and the finite-bath model's own modules.  P7-A0 modified no
#: file under ``src/``; these pins are what makes that checkable rather than asserted.
SHARED_UNCHANGED = (
    "src/determinant.py", "src/hybridization.py", "src/local_weight.py", "src/segments.py",
    "src/sampler.py", "src/updates.py", "src/phase_scan.py", "src/small_bath_ed.py",
    "tools/p6_e2f_updates.py",
)

#: (document, heading prefixes, what the freeze is for).
FROZEN_TEXT = (
    ("docs/P7_A0_continuous_bath_design.md", ("## ", "### "),
     "deliverable 1: the exact definition of Gamma(epsilon) and Delta(tau), the derived properties, "
     "the graded quadrature, and the CORRECTED closed form.  Its section 2.4 carried an erroneous "
     "e^{-2 D tau} bulk law before this stage's direct quadrature cross-check; the corrected "
     "statement is what is frozen here, and the error is recorded in the document rather than "
     "quietly overwritten."),
    ("docs/P7_A0_continuous_time_updates.md", ("## ", "### "),
     "deliverable 2: the component audit, the measure and Jacobian argument, the five acceptance "
     "ratios derived, the detailed-balance proofs and the fate of M4 split_merge.  This is the "
     "document a later implementer must satisfy, so it is pinned before any implementation exists."),
    ("docs/P7_A0_validation_plan.md", ("## ", "### "),
     "deliverable 3: V1-V10 with independence classes, the replacement instruments for the two "
     "accepted lattice instruments, and the stated V9 blockage.  A validation plan that could be "
     "edited after the validation runs is not a plan."),
    ("docs/P7_A0_migration_plan.md", ("## ", "### "),
     "deliverable 4: the preservation table, the three-function/one-dataclass migration surface and "
     "the configuration schema.  The schema is the mechanism that keeps finite-bath and "
     "continuous-bath results from ever being pooled, so it is frozen before either exists."),
    ("docs/P7_A0_decision_report.md", ("## ", "### "),
     "deliverable 5: the nine decision-gate answers, the AGENTS.md end-of-stage report and the "
     "verdict.  Frozen with its verdict so that the verdict cannot be edited without the edit being "
     "visible."),
)

#: Substrings that must be present before a freeze is recorded.  Each is a claim this stage makes in
#: the document it is checked against; a freeze of text that is not there is worthless.
REQUIRED_SUBSTRINGS = (
    ("docs/P7_A0_continuous_bath_design.md", "# P7-A0 §2 — The continuous hybridization kernel"),
    ("docs/P7_A0_continuous_bath_design.md", "-(Gamma/pi)(1-e^{-D tau})/tau"),
    ("docs/P7_A0_continuous_bath_design.md", "The `0.9932625` at `tau = 0.5` is"),
    ("docs/P7_A0_continuous_bath_design.md", "Half-bandwidth `D` is fixed across the map"),
    ("docs/P7_A0_continuous_time_updates.md",
     "# P7-A0 §3 — The continuous-time configuration space and its updates"),
    ("docs/P7_A0_continuous_time_updates.md", "### 4.4 M4 `split_merge`"),
    ("docs/P7_A0_continuous_time_updates.md", "The Jacobian contains no"),
    ("docs/P7_A0_continuous_time_updates.md", "Detailed balance holds"),
    ("docs/P7_A0_validation_plan.md",
     "# P7-A0 §5 — Validation architecture for a continuous-bath, continuous-time solver"),
    ("docs/P7_A0_validation_plan.md",
     "**Do not use the existing four-level ED oracle as an exact benchmark for the continuous bath.**"),
    ("docs/P7_A0_validation_plan.md", "No reference has been identified for V9"),
    ("docs/P7_A0_migration_plan.md",
     "# P7-A0 §6 — Provenance, schema and the minimum migration path"),
    ("docs/P7_A0_migration_plan.md", "**Do not silently replace the existing physical model.**"),
    ("docs/P7_A0_migration_plan.md", "**No `else` branch and no default.**"),
    ("docs/P7_A0_migration_plan.md", "and conflating them is the error the schema exists to"),
    ("docs/P7_A0_decision_report.md",
     "# P7-A0 §7/§8 — Decision report: continuous-bath, continuous-time CT-HYB"),
    ("docs/P7_A0_decision_report.md",
     "**Decision: PASS** for the P7-A0 architecture audit and design stage."),
    ("docs/P7_A0_decision_report.md", "## 12. Provenance"),
    ("docs/P7_A0_decision_report.md", "for the scope P7-A1 can actually cover"),
    ("docs/P7_A0_decision_report.md", "**V9 has no reference.**"),
    ("docs/P7_A0_decision_report.md", "### 12.1 The obligation, discharged"),
    ("docs/P7_A0_decision_report.md", "**One gap is recorded rather than repaired.**"),
    ("docs/P7_A0_decision_report.md", "this manifest is the stage's **only** cut"),
)

#: The pins this stage reads its own conclusions through: the solver interfaces it audits, the
#: finite-bath reference it preserves, and the pilot it suspends.
PINS = (
    ("p7a0_bath_design", "docs/P7_A0_continuous_bath_design.md"),
    ("p7a0_updates", "docs/P7_A0_continuous_time_updates.md"),
    ("p7a0_validation", "docs/P7_A0_validation_plan.md"),
    ("p7a0_migration", "docs/P7_A0_migration_plan.md"),
    ("p7a0_decision", "docs/P7_A0_decision_report.md"),
    ("p7a0_audit_tool", "tools/p7a0_audit.py"),
    ("p7a0_audit_results", "results/p7a0_audit.json"),
    ("p7a0_checkpoint_tool", "tools/p7a0_checkpoint.py"),
    ("pilot_design", "docs/P7_A_design.md"),
    ("pilot_manifest", "checkpoints/P7_A_manifest/p7a_artifacts_sha256_v1.txt"),
    ("p5_baseline", "checkpoints/P6_baseline/p5_baseline_sha256.txt"),
    ("p6h_manifest", "checkpoints/P6_H_manifest/p6_artifacts_sha256.txt"),
    ("manifest_tool", "tools/p6h_manifest.py"),
    ("provenance_checker", "tools/p6h_provenance_check.py"),
) + tuple((os.path.basename(p).replace(".py", ""), p) for p in SHARED_UNCHANGED)

#: Files whose development history is declared, with the reason.  Hashes are recomputed and
#: reported, never declared.  Any drift outside this table fails the verification.
DECLARED_STAGE_EDITS = {
    "tools/p7a0_checkpoint.py":
        "this tool itself: it is written once and its content is fixed before the manifest is cut, "
        "so unlike P6-M's --v2 step it CAN be hashed by its own manifest.  Declared here only so "
        "that any later edit to it is visible as drift rather than silent.",
}

#: Results-tree names P7-A0 is allowed to have created.  Anything else beginning ``p7a0_`` is an
#: unexplained artifact -- most plausibly the signature of sampling that the authorization forbids.
ALLOWED_RESULTS = ("p7a0_audit.json", "p7a0_checkpoint.json")
RUN_LEDGER = "results/p7a0_run_ledger.json"


def sampling_preflight(quiet: bool = True) -> dict:
    """Assert that no sampling artifact of this stage exists.  This stage's central structural claim.

    Two independent checks, because they fail differently:

    * the **filesystem** -- no run ledger, no chain file, no sidecar;
    * the **audit payload** -- ``results/p7a0_audit.json`` states its own ``sampling_performed``
      flag, and the flag is read back here rather than believed from the document that quotes it.

    The Pilot's own absence is re-checked through ``p7a_checkpoint.sampling_preflight`` for a
    different reason: not because this stage might have sampled it, but because "the Pilot was
    suspended before it ever ran" is part of the suspension record, and it should be a fact about
    the filesystem too.
    """
    res = os.path.join(ROOT, "results")
    stray = sorted(f for f in os.listdir(res)
                   if f.startswith("p7a0_") and f not in ALLOWED_RESULTS)
    ledger_present = os.path.isfile(os.path.join(ROOT, RUN_LEDGER))

    audit_rel = ALLOWED_RESULTS[0]
    audit_path = os.path.join(ROOT, "results", audit_rel)
    audit = json.load(open(audit_path, encoding="utf-8")) if os.path.isfile(audit_path) else {}
    audit_flags = {
        "path": audit_rel,
        "present": bool(audit),
        "stage": audit.get("stage"),
        "sampling_performed": audit.get("sampling_performed"),
        "declares_no_sampling": (audit.get("sampling_performed") is False),
    }

    pilot = p7a.sampling_preflight(quiet=True)
    out = {
        "allowed_results_files": list(ALLOWED_RESULTS),
        "stray_p7a0_results_files": stray,
        "ledger_path": RUN_LEDGER,
        "ledger_present": ledger_present,
        "audit_payload": audit_flags,
        "pilot_preflight_rechecked": {
            "n_present_before_sampling": pilot["n_present_before_sampling"],
            "ledger_present_before_sampling": pilot["ledger_present_before_sampling"],
            "stray_p7a_results_files": pilot["stray_p7a_results_files"],
            "no_sampling_has_occurred": pilot["no_sampling_has_occurred"],
        },
        "no_sampling_by_this_stage": bool(not stray and not ledger_present
                                          and audit_flags["declares_no_sampling"]),
        "why": ("P7-A0 is an architecture audit and design stage: 'Do not launch new Monte Carlo "
                "production sampling' is an explicit authorization constraint, so the absence "
                "checked here is what makes 'no sampling' a fact about the filesystem rather than a "
                "sentence in a document.  The third check -- reading the audit payload's own flag "
                "back -- is what prevents the absence of *files* from standing in for the absence "
                "of *runs*."),
    }
    if not quiet:
        print(f"    pre-flight: {len(stray)} stray p7a0 result file(s), ledger "
              f"{'PRESENT' if ledger_present else 'absent'}, audit declares no sampling: "
              f"{audit_flags['declares_no_sampling']} -> "
              f"{'NO SAMPLING (as required)' if out['no_sampling_by_this_stage'] else 'SAMPLING DETECTED'}")
    return out


def pilot_preservation(quiet: bool = True) -> dict:
    """Re-verify the suspended Pilot's artifacts against the Pilot's OWN manifest.

    The claim being checked is bit-level: every Pilot artifact still hashes to what the Pilot's
    checkpoint recorded.  A changed file would mean the suspension was not a preservation, so this
    is a gate rather than a report.  Two files cannot be checked this way and are named rather than
    passed over: the manifest itself (a manifest cannot contain its own hash) and the Pilot's
    provenance record, which is absent from disk.
    """
    recorded = prov.read_manifest(P7A_MANIFEST)
    files, changed, missing = {}, [], []
    for rel in PILOT_ARTIFACTS:
        p = os.path.join(ROOT, rel)
        now = man.sha256_file(p) if os.path.isfile(p) else None
        was = recorded.get(rel)
        entry = {"recorded_sha256": was, "sha256_now": now, "bytes": (
            os.path.getsize(p) if os.path.isfile(p) else None)}
        if now is None:
            missing.append(rel)
            entry["status"] = "MISSING FROM DISK"
        elif was is None:
            entry["status"] = ("not covered by the Pilot's own manifest (a manifest cannot contain "
                              "its own hash); present on disk, hash recorded here")
        elif was != now:
            changed.append(rel)
            entry["status"] = "CHANGED SINCE THE PILOT'S CHECKPOINT"
        else:
            entry["status"] = "byte-identical to the Pilot's recorded hash"
        files[rel] = entry

    record_present = os.path.isfile(os.path.join(ROOT, PILOT_RECORD))
    manifest_rec = prov.verify(manifest=P7A_MANIFEST)["p6"]
    out = {
        "artifacts": files,
        "n_artifacts": len(PILOT_ARTIFACTS),
        "n_byte_identical": sum(1 for v in files.values()
                                if v["status"].startswith("byte-identical")),
        "changed": changed,
        "missing_from_disk": missing,
        "pilot_manifest": {
            "path": os.path.relpath(P7A_MANIFEST, ROOT).replace(os.sep, "/"),
            "recorded": manifest_rec["recorded"], "ok": manifest_rec["ok"],
            "changed": len(manifest_rec["changed"]), "missing": len(manifest_rec["missing"]),
            "verifies_clean": bool(manifest_rec["ok"] == manifest_rec["recorded"]
                                   and manifest_rec["recorded"] > 0
                                   and not manifest_rec["changed"]
                                   and not manifest_rec["missing"]),
        },
        "pilot_provenance_record": {
            "path": PILOT_RECORD,
            "present": record_present,
            "written_by": "tools/p7a_checkpoint.py::build, immediately after the manifest it cuts",
            "status": ("present" if record_present else
                       "ABSENT ON DISK -- recorded, not repaired; see this tool's module docstring "
                       "for why neither re-running the tool nor hand-writing the record is "
                       "acceptable"),
            "does_the_preservation_claim_depend_on_it": False,
            "what_carries_the_claim_instead":
                "this checkpoint's direct re-verification of the Pilot's manifest, reported above",
        },
        "preserved": bool(not changed and not missing
                          and manifest_rec["ok"] == manifest_rec["recorded"]),
    }
    if not quiet:
        print(f"    pilot: {out['n_byte_identical']}/{out['n_artifacts']} artifacts "
              f"byte-identical, manifest {manifest_rec['ok']}/{manifest_rec['recorded']} OK, "
              f"record {'present' if record_present else 'ABSENT'} -> "
              f"{'PRESERVED' if out['preserved'] else 'ALTERED'}")
    return out


def verify_priors(quiet: bool = True) -> dict:
    """Re-hash every accepted manifest.  A manifest with 0 entries is a violation, not a pass."""
    out = {}
    for label, path in PRIOR_MANIFESTS:
        rec = (prov.verify()["p5"] if label == "p5_baseline"
               else prov.verify(manifest=path)["p6"])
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
                      "intact": clean}
        if not quiet:
            print(f"    {label:12s} {rec['ok']}/{rec['recorded']} OK, "
                  f"{len(rec['changed'])} changed ({len(declared)} declared, "
                  f"{len(undeclared)} undeclared), {len(rec['missing'])} missing -> "
                  f"{'intact' if clean else 'VIOLATION'}")
    return out


def freeze_deliverables() -> tuple:
    """Per-section hashes of the five deliverables, plus presence assertions on their claims."""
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


def _baseline_of(manifest_path: str) -> set:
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
            f"# P7-A0 -- {title}\n"
            "# Generated by tools/p7a0_checkpoint.py.\n"
            "#\n"
            "# Same limitation as every earlier manifest, restated so it cannot be forgotten: a\n"
            "# hash recorded now attests to content NOW.  It is not evidence that the file was\n"
            "# never modified earlier.\n"
            "#\n"
            "# This manifest exists because the P5 baseline checker cannot see files added after the\n"
            "# P5 baseline.  That blind spot has now swallowed four generations of artifacts: the 35\n"
            "# P6-era documents and decision records, the P7-A Pilot design and its two tools, and\n"
            "# the five P7-A0 deliverables plus their audit tool and evidence file.  Each generation\n"
            "# needed its own checkpoint because the previous one could not cover what came after\n"
            "# it.  This is that coverage for P7-A0.\n"
            "#\n"
            "# FORMAT:  <sha256>  <relpath>\n"
            f"# Generated: {created}\n"
            f"# Files: {len(entries)} total ({len(in_base)} already in the P5 baseline, "
            f"{len(new)} previously uncovered)\n"
            "# Chains sampled at creation: 0\n"
            "# Model changes to src/ by this stage: 0\n"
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


def _payload(priors: dict, frozen: dict, missing: list, preflight: dict, pilot: dict) -> dict:
    return {
        "stage": "P7-A0",
        "section": ("sections 6 and 7 -- preserve the suspended finite-bath Pilot, separate the two "
                    "physical models, produce the five deliverables, create the P7-A0 checkpoint"),
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "sampling_performed_before_this_record": False,
        "note": (
            "P7-A0 is an architecture audit and design stage for a continuous-bath, "
            "continuous-time CT-HYB solver.  No Monte Carlo sampling was launched, no file under "
            "src/ was modified, and no P5/P6 baseline artifact was touched.  The finite-bath P7-A "
            "Pilot is SUSPENDED -- preserved byte-identical, not deleted, not failed.  Every claim "
            "in the five deliverables is either an exact identity evaluated in "
            "results/p7a0_audit.json or a mechanical read of the source recorded there."
        ),
        "authorization_constraints": {
            "p7a1_implementation": "NOT AUTHORIZED",
            "new_monte_carlo_production_sampling": "NOT AUTHORIZED",
            "modification_of_accepted_p5_p6_baselines": "FORBIDDEN",
            "editing_AUTONOMOUS_PROGRESS_md": "FORBIDDEN",
            "relabelling_of_any_earlier_verdict": "FORBIDDEN",
            "four_level_ed_oracle_as_a_continuous_bath_benchmark": "FORBIDDEN",
            "finite_bath_discretisation_in_the_production_kernel": "FORBIDDEN",
            "stops_at": "the P7-A0 decision gate",
        },
        "pilot_suspension": SUSPENSION,
        "pilot_preservation": pilot,
        "frozen_pins": _frozen_pins(),
        "prior_manifests": priors,
        "frozen_deliverables": frozen,
        "required_substrings_missing": missing,
        "required_substrings_present": not missing,
        "sampling_preflight": preflight,
        "this_stage_declared_edits": DECLARED_STAGE_EDITS,
    }


def build(quiet: bool = False) -> dict:
    """Verify everything, record the suspension, freeze the five deliverables, cut the checkpoint.

    Order matters and it is the same ordering P6-M and P7-A used for the same reason: the manifest is
    cut *before* the provenance record is written, so the record can name the manifest's hash, and
    the manifest cannot contain a hash of a file that does not exist yet.  The record is therefore
    excluded from its own manifest by construction, and the exclusion is recorded rather than hidden.
    """
    if not quiet:
        print("P7-A0 -- verify priors, record the suspension, freeze the five deliverables, "
              "assert no sampling")
        print("  verifying prior manifests:")
    priors = verify_priors(quiet=quiet)
    frozen, missing = freeze_deliverables()
    if not quiet:
        print("  sampling pre-flight:")
    preflight = sampling_preflight(quiet=quiet)
    if not quiet:
        print("  pilot preservation:")
    pilot = pilot_preservation(quiet=quiet)
    payload = _payload(priors, frozen, missing, preflight, pilot)

    pins = payload["frozen_pins"]
    payload["all_priors_intact"] = all(v["intact"] for v in priors.values())
    payload["deliverables_pinned"] = all(pins[k]["sha256"] for k in
                                         ("p7a0_bath_design", "p7a0_updates", "p7a0_validation",
                                          "p7a0_migration", "p7a0_decision", "p7a0_audit_tool",
                                          "p7a0_audit_results"))
    payload["src_unchanged_pins_present"] = all(pins[os.path.basename(p).replace(".py", "")]["sha256"]
                                                for p in SHARED_UNCHANGED)

    baseline = _baseline_of(P5_BASELINE)
    exclude = [CHECKPOINT, RECORD]
    created, n_total, n_base, n_new = _write_manifest(
        CHECKPOINT, baseline,
        "end-of-stage checkpoint (single cut; this stage takes no samples, so there is no second "
        "state to cut).", exclude=exclude)
    payload["checkpoint"] = {
        "path": os.path.relpath(CHECKPOINT, ROOT).replace(os.sep, "/"),
        "created_utc": created, "n_files": n_total, "n_in_p5_baseline": n_base,
        "n_previously_uncovered": n_new,
        "excluded_self_references": [os.path.relpath(p, ROOT).replace(os.sep, "/")
                                     for p in exclude],
        "chains_sampled_at_creation": 0,
        "self_check": _self_check(CHECKPOINT),
    }
    payload["all_checks_pass"] = bool(
        payload["all_priors_intact"] and payload["required_substrings_present"]
        and payload["deliverables_pinned"] and payload["src_unchanged_pins_present"]
        and preflight["no_sampling_by_this_stage"] and pilot["preserved"]
        and payload["checkpoint"]["self_check"]["clean"])

    with open(RECORD, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(payload, fh, indent=2, sort_keys=False)
        fh.write("\n")

    if not quiet:
        print(f"  priors intact: {payload['all_priors_intact']}")
        print(f"  required substrings present: {not missing}"
              + (f"  MISSING: {missing}" if missing else ""))
        print(f"  deliverables pinned: {payload['deliverables_pinned']}; "
              f"shared src/ pins present: {payload['src_unchanged_pins_present']}")
        print(f"  pilot preserved: {pilot['preserved']}"
              f"{'' if pilot['pilot_provenance_record']['present'] else '  (pilot record absent)'}")
        print(f"  no sampling by this stage: {preflight['no_sampling_by_this_stage']}")
        print(f"  checkpoint: {n_total} files ({n_base} in P5 baseline, {n_new} new), "
              f"self-check {'clean' if payload['checkpoint']['self_check']['clean'] else 'DIRTY'}")
        print(f"  ALL CHECKS PASS: {payload['all_checks_pass']}")
        print(f"  -> {os.path.relpath(RECORD, ROOT)}")
    return payload


def verify(quiet: bool = False) -> dict:
    """Re-verify an existing checkpoint without rewriting it."""
    man_rec = _self_check(CHECKPOINT)
    p5 = prov.verify()["p5"]
    p6h = prov.verify(manifest=P6H_MANIFEST)["p6"]
    priors = {}
    for label, path in PRIOR_MANIFESTS:
        rec = prov.verify()["p5"] if label == "p5_baseline" else prov.verify(manifest=path)["p6"]
        prior = dict(PRIOR_DECLARED_EDITS.get(label, {}))
        for p, why in SUCCESSOR_ARTIFACTS.get(label, {}).items():
            prior.setdefault(p, why)
        undeclared = [c for c in rec["changed"] if c["path"] not in prior]
        priors[label] = {"recorded": rec["recorded"], "ok": rec["ok"],
                         "missing": rec["missing"], "undeclared_changes": undeclared,
                         "intact": (not undeclared and not rec["missing"] and rec["recorded"] > 0)}
    rec = json.load(open(RECORD, encoding="utf-8")) if os.path.isfile(RECORD) else {}
    frozen_ok = True
    for rel, entry in (rec.get("frozen_deliverables") or {}).items():
        p = os.path.join(ROOT, rel)
        if not os.path.isfile(p) or man.sha256_file(p) != entry.get("sha256"):
            frozen_ok = False
    pins_ok = all(v["sha256"] is not None for v in (rec.get("frozen_pins") or {}).values())
    pilot = pilot_preservation(quiet=quiet)
    out = {"checkpoint_manifest": man_rec, "p5_baseline_ok": p5["ok"],
           "p5_baseline_recorded": p5["recorded"],
           "p6h_manifest_ok": bool(p6h["ok"] == p6h["recorded"] and p6h["recorded"] > 0),
           "priors": priors, "frozen_documents_unchanged": frozen_ok, "pins_present": pins_ok,
           "pilot_preserved": pilot["preserved"],
           "pilot_record_present": pilot["pilot_provenance_record"]["present"],
           "all_checks_pass": bool(man_rec["clean"] and p5["ok"] and p6h["ok"] == p6h["recorded"]
                                   and frozen_ok and pins_ok and pilot["preserved"]
                                   and all(v["intact"] for v in priors.values()))}
    if not quiet:
        print(f"checkpoint manifest: {man_rec['recorded']} recorded, "
              f"{len(man_rec['changed'])} changed, {len(man_rec['missing'])} missing -> "
              f"{'clean' if man_rec['clean'] else 'DIRTY'}")
        print(f"P5 baseline: {p5['ok']}/{p5['recorded']} OK")
        print(f"frozen deliverables unchanged: {frozen_ok}; pins present: {pins_ok}")
        print(f"pilot preserved: {pilot['preserved']} (record "
              f"{'present' if pilot['pilot_provenance_record']['present'] else 'absent'})")
        print(f"ALL CHECKS PASS: {out['all_checks_pass']}")
    return out


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--verify", action="store_true",
                    help="re-verify the existing checkpoint without rewriting it")
    args = ap.parse_args(argv)
    if args.verify:
        return 0 if verify()["all_checks_pass"] else 1
    out = build()
    return 0 if out["all_checks_pass"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
