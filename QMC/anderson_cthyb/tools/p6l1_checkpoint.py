"""P6-L1 section 1 -- preserve the accepted record and create the P6-L1 checkpoint.

The authorization's section 1 asks for four things before any sampling:

1. **Verify the P5 baseline.**  Re-hashed against ``checkpoints/P6_baseline/p5_baseline_sha256.txt``.
2. **Verify the accepted P6 manifests.**  P6-H v1/v2, P6-I v1/v2, P6-J v1/v2 **and now P6-K
   v1/v2**, each re-hashed against its own manifest, with each earlier stage's declared edits
   carried forward by importing that stage's declaration rather than retyping it.
3. **Record the exact hash of ``docs/P6_K_production_criteria.md``** and preserve every historical
   FAIL / PASS / INCONCLUSIVE verdict as written.
4. **Create a new P6-L1 checkpoint**, which for this stage has a **pre-sampling** cut as well:
   ``--pre`` writes ``p6l1_artifacts_sha256_pre.txt`` *before* the first production chain, so that
   the design document, the config, the tools and the accepted references are attested in their
   pre-registration state.  The end-of-stage v1/v2 manifests are written later, after the
   deliverables are final.

Why the pre-sampling cut matters here specifically
--------------------------------------------------
The standing limitation of every manifest in this repository is that "a hash recorded now attests to
content NOW; it is not evidence that the file was never modified earlier".  For P6-L1 that limitation
has teeth: the stage's whole claim is that its design was fixed before its results were seen.  A v1
manifest written at the end cannot support that claim, because it cannot distinguish a design
written first from a design edited afterwards.  ``--pre`` is the only artefact in this project that
can, and it is therefore the stage's most load-bearing provenance record.

The P6-K-era checker cannot see this: ``tools/p6h_provenance_check.py`` reads the manifests it is
given, and no manifest before P6-L1 covers any ``docs/`` file written after P6-K.  So the pre
manifest is also the first record that covers ``docs/P6_L1_design.md`` at all.

No sampling is performed anywhere in this tool.

Usage
-----
    python tools/p6l1_checkpoint.py --pre    # BEFORE the first chain: verify priors, freeze, cut
    python tools/p6l1_checkpoint.py          # end of stage: v1
    python tools/p6l1_checkpoint.py --v2     # end of stage: verify against v1, write v2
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
import p6j_checkpoint as p6j  # noqa: E402
import p6k_checkpoint as p6k  # noqa: E402

__all__ = ["build_pre", "build", "build_v2", "verify_priors", "freeze_text"]

ROOT = _ROOT
MANIFEST_DIR = os.path.join(ROOT, "checkpoints", "P6_L1_manifest")
CHECKPOINT_PRE = os.path.join(MANIFEST_DIR, "p6l1_artifacts_sha256_pre.txt")
CHECKPOINT = os.path.join(MANIFEST_DIR, "p6l1_artifacts_sha256_v1.txt")
CHECKPOINT_V2 = os.path.join(MANIFEST_DIR, "p6l1_artifacts_sha256_v2.txt")
RECORD_PRE = os.path.join(ROOT, "results", "p6l1_checkpoint_pre.json")
RECORD = os.path.join(ROOT, "results", "p6l1_checkpoint.json")
RECORD_V2 = os.path.join(ROOT, "results", "p6l1_checkpoint_v2.json")

#: Every accepted manifest before P6-L1, in order.  The P5 baseline first because every later
#: manifest assumes it; the P6-K pair last because P6-K is the stage whose criteria P6-L1 applies.
PRIOR_MANIFESTS = tuple(p6k.PRIOR_MANIFESTS) + (
    ("p6k_v1", os.path.join(ROOT, "checkpoints", "P6_K_manifest", "p6k_artifacts_sha256_v1.txt")),
    ("p6k_v2", os.path.join(ROOT, "checkpoints", "P6_K_manifest", "p6k_artifacts_sha256_v2.txt")),
)

#: Declarations made by earlier stages, imported from the stage that made them.  P6-K's own
#: declaration is carried forward as well: without it, P6-K's documented edits to its own two tools
#: would reappear as a fresh, unexplained violation at P6-L1.
PRIOR_DECLARED_EDITS = dict(p6k.PRIOR_DECLARED_EDITS)
PRIOR_DECLARED_EDITS["p6k_v1"] = p6k.DECLARED_STAGE_EDITS

#: Files a stage's own v1 manifest necessarily records **before that stage's own v2 step rewrites
#: them**.  This is structural rather than a violation, and it is written down rather than silently
#: tolerated because "the checker was run before the thing it describes was final" is exactly the
#: class of explanation that has to be on the record to be checkable.  The claim made for each entry
#: is not "trust me": it is that the stage's **later** manifest attests the final content, and that
#: later manifest is itself verified in ``verify_priors``.  ``_successor_evidence`` checks the
#: second half of that claim instead of asserting it.
SUCCESSOR_ARTIFACTS = {
    "p6k_v1": {
        "checkpoints/P6_K_manifest/p6k_artifacts_sha256_v2.txt":
            "written by P6-K's own --v2 run, after the v1 manifest that recorded its earlier state. "
            "Its final content is the P6-K v2 manifest, which verifies clean.",
        "results/p6k_checkpoint_v2.json":
            "the P6-K v2 record, rewritten by the run that produced it, after the v1 manifest "
            "recorded its earlier state.  Attested by p6k_artifacts_sha256_v2.txt, which verifies "
            "clean.",
    },
}

#: The later record/manifest pairs that carry the evidence for SUCCESSOR_ARTIFACTS, by stage label.
SUCCESSOR_EVIDENCE = {
    "p6k_v1": {"record": "results/p6k_checkpoint_v2.json",
               "manifest": "checkpoints/P6_K_manifest/p6k_artifacts_sha256_v2.txt",
               "record_flag": "all_checks_pass"},
}

#: (document, heading prefixes, what the freeze is for).  The frozen P6-K criteria are frozen here
#: because P6-L1's authorization forbids modifying them and applies their thresholds verbatim: a
#: freeze makes a later edit *locatable* rather than merely detectable.  The P6-L1 design document is
#: frozen for the same reason from the other direction -- it is the pre-registration.
FROZEN_TEXT = (
    ("docs/P6_K_production_criteria.md", ("## ",),
     "the frozen M1-M7 gates, the diagnostic checks O1-O3, the two-tier budget and the failure "
     "handling that P6-L1 applies verbatim and may not modify"),
    ("docs/P6_K_decision_report.md", ("## ",),
     "the P6-K STOP decision and its preserved FAIL verdicts (P6-H at C2, P6-I at S5)"),
    ("docs/P6_L1_design.md", ("## ",),
     "the P6-L1 pre-registration: the points, rungs, seeds, exposure, anchor precondition, per-rung "
     "gate conventions and the pre-declared binary budget rule"),
)

#: Substrings that must be present before a freeze is recorded.  A preservation claim about text
#: that is not there is worthless, and this is the check that makes the claim non-vacuous: every
#: gate heading, the budget line P6-L1 re-prices, P6-K's STOP, and P6-L1's own branch rule.
REQUIRED_SUBSTRINGS = (
    ("docs/P6_K_production_criteria.md", "### M1 — Spin symmetry"),
    ("docs/P6_K_production_criteria.md", "### M2 — Autocorrelation-aware uncertainty"),
    ("docs/P6_K_production_criteria.md", "### M3 — Independent-chain consistency"),
    ("docs/P6_K_production_criteria.md", "### M4 — Matched ED benchmark"),
    ("docs/P6_K_production_criteria.md", "### M5 — Sector accessibility and residence-time diagnostics"),
    ("docs/P6_K_production_criteria.md", "### M6 — Imaginary-time lattice convergence"),
    ("docs/P6_K_production_criteria.md", "### M7 — Provenance and reproducibility"),
    ("docs/P6_K_production_criteria.md",
     "**Tier 1 — certification (3 points: the production point and the two extremes of the "
     "intended map).**"),
    ("docs/P6_K_production_criteria.md", "88.6 min"),
    ("docs/P6_K_production_criteria.md", "**≈ 4.4 h**"),
    ("docs/P6_K_decision_report.md", "**Decision: STOP.**"),
    ("docs/P6_L1_design.md", "**Branch B — `T > 4.43 h`:**"),
    ("docs/P6_L1_design.md", "**THE RULE (binary, pre-declared).**"),
)

#: This stage's deliverables, for the v2 record.
DELIVERABLES = (
    "docs/P6_L1_experiment_report.md",
    "docs/P6_L1_statistical_validation.md",
    "docs/P6_L1_decision_report.md",
)

#: Paths whose development history is declared, with the reason.  Hashes are recomputed and
#: reported, never declared.  Any drift outside this table fails the verification.
DECLARED_STAGE_EDITS = {
    "tools/p6l1_checkpoint.py":
        "this tool itself: the --v2 mode cannot be hashed by its own v1 run, because the manifest "
        "cannot contain a hash of the checker in a state that does not exist yet.  Its final hash "
        "is in the v2 manifest.",
    "tools/p6l1_run.py":
        "the sampling driver, amended BEFORE the first chain was sampled and therefore before any "
        "P6-L1 result existed: (a) Chain.accept maps (move, spin) -> (attempted, proposed, "
        "accepted), and the first draft read pair[0]/pair[1] as attempted/accepted, which would "
        "have recorded every geometry-forbidden void proposal as an acceptance in the M7 move "
        "table; (b) the anchor check iterated this tool's RAW_CHANNELS instead of the CHANNELS "
        "PRESENT IN THE ACCEPTED FILE, so the two occupation_*_zero channels -- which the accepted "
        "P6-G/P6-H npz files do not store -- would have failed the anchor check for recording "
        "MORE than the accepted run.  Both are recorder defects, not sampler defects, and both "
        "were fixed before sampling.  The pre-sampling manifest records the amended hash.",
}


def _successor_evidence(label: str) -> dict:
    """The record that carries the evidence for a ``SUCCESSOR_ARTIFACTS`` declaration.

    Declaring "the later manifest attests it" is worth nothing unless the later record actually says
    so, so this reads that flag.  The later manifest is verified independently by
    :func:`verify_priors`, so between the two the declaration is checkable rather than asserted.
    """
    spec = SUCCESSOR_EVIDENCE.get(label)
    if spec is None:
        return {}
    rec_path = os.path.join(ROOT, spec["record"])
    man_path = os.path.join(ROOT, spec["manifest"])
    out = {"record": spec["record"], "manifest": spec["manifest"],
           "manifest_sha256": man.sha256_file(man_path) if os.path.isfile(man_path) else None}
    if os.path.isfile(rec_path):
        rec = json.load(open(rec_path, encoding="utf-8"))
        out[spec["record_flag"]] = rec.get(spec["record_flag"])
        out["manifest_verified_clean_in_that_record"] = bool(
            (rec.get("checkpoint_v2") or {}).get("self_check", {}).get("clean"))
    else:
        out[spec["record_flag"]] = None
        out["manifest_verified_clean_in_that_record"] = None
    out["holds"] = bool(out.get(spec["record_flag"]) and
                        out.get("manifest_verified_clean_in_that_record"))
    return out


def verify_priors(quiet: bool = True) -> dict:
    """Re-hash every accepted manifest.  A manifest with 0 entries is a violation, not a pass."""
    out = {}
    for label, path in PRIOR_MANIFESTS:
        rec = prov.verify(manifest=path)["p6"] if label != "p5_baseline" else prov.verify()["p5"]
        prior = dict(PRIOR_DECLARED_EDITS.get(label, {}))
        reason_only = SUCCESSOR_ARTIFACTS.get(label, {})
        for p, why in reason_only.items():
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
                      "successor_artifacts_evidence": _successor_evidence(label),
                      "intact": clean}
        if not quiet:
            print(f"    {label:12s} {rec['ok']}/{rec['recorded']} OK, "
                  f"{len(rec['changed'])} changed ({len(declared)} declared by an earlier stage, "
                  f"{len(undeclared)} undeclared), {len(rec['missing'])} missing -> "
                  f"{'intact' if clean else 'VIOLATION'}")
    return out


def freeze_text() -> tuple:
    """Per-section hashes of the frozen criteria, verdicts and pre-registration, plus assertions."""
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


def _write_manifest(out_path: str, baseline: dict, title: str, exclude=()) -> tuple:
    """Write a checkpoint in the repository's manifest format: ``<sha256>  <relpath>``, ``#``
    comments, split into "covered by the P5 baseline" and "NOT covered before this checkpoint".

    The format is the contract, not a detail: ``tools/p6h_provenance_check.py::read_manifest``
    parses it, so a manifest written in a different shape would verify as empty.  The P6-I version
    of this function hard-codes a "P6-I section 2" heading, which is why the format is reproduced
    here rather than reused (the same reason P6-K gives).
    """
    skip = {os.path.relpath(p, ROOT).replace(os.sep, "/") for p in exclude}
    files = [rel for rel in man.collect(out_path) if rel not in skip]
    created = datetime.now(timezone.utc).isoformat()
    entries = [(rel, man.sha256_file(os.path.join(ROOT, rel))) for rel in files]
    in_base = [(r, h) for r, h in entries if r in baseline]
    new = [(r, h) for r, h in entries if r not in baseline]

    os.makedirs(os.path.dirname(out_path), exist_ok=True)
    with open(out_path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(
            f"# P6-L1 -- {title}\n"
            "# Generated by tools/p6l1_checkpoint.py.\n"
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


def _frozen_pins() -> dict:
    """The two hashes the authorization names, plus the design pin, taken here independently."""
    pins = {}
    for key, rel in (("p6k_criteria", "docs/P6_K_production_criteria.md"),
                     ("design_document", "docs/P6_L1_design.md"),
                     ("config", "config/p6l1_tier1.json"),
                     ("ed_oracle", "docs/P6_L1_ed_oracle.json"),
                     ("probe", "results/p6l1_probe.json"),
                     ("run_tool", "tools/p6l1_run.py")):
        p = os.path.join(ROOT, rel)
        pins[key] = {"path": rel,
                     "sha256": man.sha256_file(p) if os.path.isfile(p) else None,
                     "bytes": os.path.getsize(p) if os.path.isfile(p) else None}
    return pins


def _payload(kind: str, priors: dict, frozen: dict) -> dict:
    return {
        "stage": "P6-L1", "section": "1 -- preserve the accepted record",
        "kind": kind,
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "new_sampling": False,
        "note": (
            "P6-L1 applies the frozen P6-K gates M1-M7 to the production-shaped Arm E sampler at "
            "three Tier-1 points.  Nothing here edits the frozen criteria or any accepted verdict. "
            "P6-H remains FAIL at C2, P6-I remains FAIL at S5, P6-J remains STOP, P6-K remains "
            "STOP.  Their text is hashed so that a later edit is locatable."
        ),
        "frozen_pins": _frozen_pins(),
        "prior_manifests": priors,
        "frozen_accepted_text": frozen,
        "required_substrings_present": True,
        "this_stage_declared_edits": DECLARED_STAGE_EDITS,
    }


def build_pre(quiet: bool = False) -> dict:
    """The pre-sampling cut.  Verify everything, freeze the text, attest the design."""
    print("[1] prior manifests, re-verified:")
    priors = verify_priors(quiet)
    frozen, missing = freeze_text()
    if missing:
        raise SystemExit("refusing to record a preservation claim for text that is not present: "
                         + json.dumps(missing))
    if not quiet:
        print("[2] frozen text, per level-2 section:")
        for rel, blk in frozen.items():
            print(f"    {rel}  ({blk['n_sections']} sections, {blk['sha256'][:16]})")

    payload = _payload("pre-sampling checkpoint (written before the first production chain)", priors,
                       frozen)
    bad = [k for k, v in priors.items() if not v["intact"]]
    payload["all_priors_intact"] = not bad
    if bad:
        raise SystemExit(f"prior manifests not intact: {bad}")

    created, n_total, n_base, n_new = _write_manifest(
        CHECKPOINT_PRE, man.p5_baseline(), "pre-sampling checkpoint.", exclude=(RECORD_PRE,))
    payload["checkpoint"] = {
        "path": os.path.relpath(CHECKPOINT_PRE, ROOT).replace(os.sep, "/"),
        "created_utc": created, "files": n_total, "in_p5_baseline": n_base,
        "beyond_p5_baseline": n_new,
        "excluded_self_reference": [os.path.relpath(RECORD_PRE, ROOT).replace(os.sep, "/")],
        "sampled_chains_at_creation": 0}
    payload["checkpoint"]["self_check"] = _self_check(CHECKPOINT_PRE)
    if not payload["checkpoint"]["self_check"]["clean"]:
        raise SystemExit("the pre-sampling manifest does not verify against itself")
    with open(RECORD_PRE, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(payload, fh, indent=2, sort_keys=True, default=str)
        fh.flush()
        os.fsync(fh.fileno())
    if not quiet:
        print(f"[3] P6-L1 pre-sampling checkpoint: {os.path.relpath(CHECKPOINT_PRE, ROOT)} "
              f"({n_total} files: {n_base} baseline, {n_new} beyond)")
        print(f"    record: {os.path.relpath(RECORD_PRE, ROOT)}")
    return payload


def build(quiet: bool = False) -> dict:
    """End of stage, v1.  Re-verify, re-freeze, and report the drift relative to the pre cut."""
    print("[1] prior manifests, re-verified:")
    priors = verify_priors(quiet)
    frozen, missing = freeze_text()
    if missing:
        raise SystemExit("refusing to record a preservation claim for text that is not present: "
                         + json.dumps(missing))
    payload = _payload("end-of-stage checkpoint (v1)", priors, frozen)
    bad = [k for k, v in priors.items() if not v["intact"]]
    payload["all_priors_intact"] = not bad
    if bad:
        raise SystemExit(f"prior manifests not intact: {bad}")

    if os.path.isfile(RECORD_PRE):
        pre = json.load(open(RECORD_PRE, encoding="utf-8"))
        drift = {}
        for rel, blk in frozen.items():
            then = pre["frozen_accepted_text"].get(rel, {})
            changed = sorted(h for h in set(blk["sections"]) | set(then.get("sections", {}))
                             if blk["sections"].get(h) != then.get("sections", {}).get(h))
            drift[rel] = {"changed_sections": changed,
                          "whole_file_changed": blk["sha256"] != then.get("sha256")}
            if not quiet:
                print(f"[2] {rel}: drift {changed or 'none'}"
                      f"{' (file hash changed)' if drift[rel]['whole_file_changed'] else ''}")
        payload["pre_sampling_checkpoint"] = {
            "path": os.path.relpath(RECORD_PRE, ROOT).replace(os.sep, "/"),
            "manifest": os.path.relpath(CHECKPOINT_PRE, ROOT).replace(os.sep, "/"),
            "manifest_sha256": man.sha256_file(CHECKPOINT_PRE),
            "frozen_text_drift": drift,
            "design_document_unchanged_since_pre": not drift.get("docs/P6_L1_design.md",
                                                                 {}).get("whole_file_changed", True)}
        diff = prov.verify(manifest=CHECKPOINT_PRE)["p6"]
        declared = [dict(c, reason=DECLARED_STAGE_EDITS[c["path"]])
                    for c in diff["changed"] if c["path"] in DECLARED_STAGE_EDITS]
        undeclared = [c for c in diff["changed"] if c["path"] not in DECLARED_STAGE_EDITS]
        payload["pre_sampling_checkpoint"]["verification"] = {
            "recorded": diff["recorded"], "ok": diff["ok"], "missing": diff["missing"],
            "declared_changes": declared, "undeclared_changes": undeclared,
            "n_undeclared": len(undeclared)}
        if not quiet:
            print(f"[3] pre-sampling manifest: {diff['ok']}/{diff['recorded']} bit-identical, "
                  f"{len(diff['changed'])} changed ({len(declared)} declared, "
                  f"{len(undeclared)} undeclared), {len(diff['missing'])} missing")
    else:
        payload["pre_sampling_checkpoint"] = {"path": None,
                                              "warning": "no pre-sampling checkpoint on record"}

    created, n_total, n_base, n_new = _write_manifest(
        CHECKPOINT, man.p5_baseline(), "end-of-stage checkpoint (v1).", exclude=(RECORD,))
    payload["checkpoint"] = {
        "path": os.path.relpath(CHECKPOINT, ROOT).replace(os.sep, "/"),
        "created_utc": created, "files": n_total, "in_p5_baseline": n_base,
        "beyond_p5_baseline": n_new,
        "excluded_self_reference": [os.path.relpath(RECORD, ROOT).replace(os.sep, "/")]}
    payload["checkpoint"]["self_check"] = _self_check(CHECKPOINT)
    with open(RECORD, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(payload, fh, indent=2, sort_keys=True, default=str)
        fh.flush()
        os.fsync(fh.fileno())
    if not quiet:
        print(f"[4] P6-L1 v1 checkpoint: {n_total} files "
              f"({n_base} baseline, {n_new} beyond), self-check "
              f"{'clean' if payload['checkpoint']['self_check']['clean'] else 'FAILED'}")
    return payload


def build_v2(quiet: bool = False) -> dict:
    """End of stage.  Verify against the v1 record; write the v2 manifest."""
    if not os.path.isfile(RECORD):
        raise SystemExit(f"{RECORD} does not exist: there is no v1 record to verify against.")
    v1 = json.load(open(RECORD, encoding="utf-8"))
    payload = {"stage": "P6-L1", "section": "provenance hashes (end of stage, v2)",
               "created_utc": datetime.now(timezone.utc).isoformat(),
               "verified_against": os.path.relpath(RECORD, ROOT).replace(os.sep, "/")}
    print("[1] prior manifests, re-verified:")
    priors = verify_priors(quiet)
    for label, blk in priors.items():
        blk["unchanged_since_v1"] = (
            blk["intact"] and blk["sha256"] == v1["prior_manifests"].get(label, {}).get("sha256"))
    payload["prior_manifests"] = priors

    frozen_now, missing = freeze_text()
    drift = {}
    for rel, blk in frozen_now.items():
        then = v1["frozen_accepted_text"].get(rel, {}).get("sections", {})
        changed = sorted(h for h in set(blk["sections"]) | set(then)
                         if blk["sections"].get(h) != then.get(h))
        drift[rel] = changed
        if not quiet:
            print(f"[2] {rel}: {blk['n_sections']} sections, drift {changed or 'none'}")
    payload["frozen_accepted_text"] = frozen_now
    payload["frozen_accepted_text_drift"] = drift
    payload["required_substrings_present"] = not missing
    payload["frozen_text_unchanged"] = not missing and not any(drift.values())

    v1diff = prov.verify(manifest=CHECKPOINT)["p6"]
    declared = [dict(c, reason=DECLARED_STAGE_EDITS[c["path"]])
                for c in v1diff["changed"] if c["path"] in DECLARED_STAGE_EDITS]
    undeclared = [c for c in v1diff["changed"] if c["path"] not in DECLARED_STAGE_EDITS]
    payload["v1_manifest_verification"] = {
        "path": os.path.relpath(CHECKPOINT, ROOT).replace(os.sep, "/"),
        "recorded": v1diff["recorded"], "ok": v1diff["ok"], "changed": v1diff["changed"],
        "missing": v1diff["missing"], "declared_changes": declared,
        "undeclared_changes": undeclared,
        "intact": not undeclared and not v1diff["missing"]}
    if not quiet:
        print(f"[3] v1 manifest: {v1diff['ok']}/{v1diff['recorded']} bit-identical, "
              f"{len(v1diff['changed'])} changed ({len(declared)} declared, "
              f"{len(undeclared)} undeclared), {len(v1diff['missing'])} missing")

    created, n_total, n_base, n_new = _write_manifest(
        CHECKPOINT_V2, man.p5_baseline(), "end-of-stage checkpoint (v2).",
        exclude=(RECORD, RECORD_V2))
    covered = set(prov.read_manifest(CHECKPOINT))
    payload["checkpoint_v2"] = {
        "path": os.path.relpath(CHECKPOINT_V2, ROOT).replace(os.sep, "/"),
        "created_utc": created, "files": n_total, "in_p5_baseline": n_base,
        "beyond_p5_baseline": n_new,
        "excluded_self_reference": [os.path.relpath(p, ROOT).replace(os.sep, "/")
                                    for p in (RECORD, RECORD_V2)],
        "files_not_in_v1": sorted(
            rel for rel in man.collect(CHECKPOINT_V2)
            if rel not in covered and rel not in {os.path.relpath(p, ROOT).replace(os.sep, "/")
                                                  for p in (RECORD, RECORD_V2)}),
        "deliverables": {rel: ("v1" if rel in covered else "v2") for rel in DELIVERABLES}}
    payload["checkpoint_v2"]["self_check"] = _self_check(CHECKPOINT_V2)
    payload["all_checks_pass"] = (
        all(v["intact"] for v in priors.values())
        and payload["frozen_text_unchanged"]
        and payload["v1_manifest_verification"]["intact"]
        and payload["checkpoint_v2"]["self_check"]["clean"])
    with open(RECORD_V2, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(payload, fh, indent=2, sort_keys=True, default=str)
        fh.flush()
        os.fsync(fh.fileno())
    if not quiet:
        print(f"[4] v2 manifest: {n_total} files ({n_base} baseline, {n_new} beyond), self-check "
              f"{'clean' if payload['checkpoint_v2']['self_check']['clean'] else 'FAILED'}")
        print(f"    record: {os.path.relpath(RECORD_V2, ROOT)}")
    return payload


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--pre", action="store_true",
                    help="pre-sampling cut: run BEFORE the first production chain")
    ap.add_argument("--v2", action="store_true", help="end-of-stage verification + v2 manifest")
    ap.add_argument("--quiet", action="store_true")
    args = ap.parse_args(argv)
    if args.pre and args.v2:
        raise SystemExit("--pre and --v2 are different moments in the stage; pick one")
    if args.pre:
        payload = build_pre(quiet=args.quiet)
        print("P6-L1 pre-sampling preservation complete: "
              f"priors intact = {payload['all_priors_intact']}, "
              f"design pinned at {payload['frozen_pins']['design_document']['sha256']}")
        return 0
    if args.v2:
        payload = build_v2(quiet=args.quiet)
        if not payload["all_checks_pass"]:
            print("VERIFICATION FAILED (P6-L1 v2): see results/p6l1_checkpoint_v2.json",
                  file=sys.stderr)
            return 1
        print("P6-L1 end-of-stage verification: all checks pass")
        return 0
    payload = build(quiet=args.quiet)
    print(f"P6-L1 v1 checkpoint complete: priors intact = {payload['all_priors_intact']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
