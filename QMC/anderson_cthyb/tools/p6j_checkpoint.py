"""P6-J Task 1 -- preserve evidence, and freeze the P6-I criteria and verdict.

P6-J is an audit of P6-I's S5 failure, so before any analysis this tool establishes that the
objects being audited are exactly the ones on record:

1. **Verify the P5 baseline and every accepted P6 manifest** -- P5 baseline, P6-H v1, P6-H v2,
   P6-I v1, P6-I v2.  Each is re-hashed against its own manifest.
2. **Freeze the P6-I criteria and verdict.**  The level-2 sections of
   ``docs/P6_I_revised_criteria.md`` (which contain the S1-S6 text, including S5 and the decision
   rule) and of ``docs/P6_I_decision_report.md`` (including the S5 FAIL line and the stage verdict)
   are hashed individually, so a later edit to any one of them is locatable rather than merely
   detectable.  The tool *asserts* that the S5 failure statement and the stage FAIL are present
   before it will record a freeze -- a preservation claim about text that is not there is
   worthless.
3. **Create the P6-J checkpoint** over the current tree.

``--v2`` is the end-of-stage counterpart: it re-verifies everything against the v1 record and the
v1 manifest, then writes the v2 manifest.  Files that must differ (this checker, which cannot hash
its own final state) are declared by path and reason in ``DECLARED_STAGE_EDITS``; undeclared drift
still fails.

No sampling is performed anywhere in this tool, by P6-J's authorization.

Usage
-----
    python tools/p6j_checkpoint.py          # Task 1: verify, freeze the P6-I text, write v1
    python tools/p6j_checkpoint.py --v2     # end of stage: verify against v1, write v2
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

__all__ = ["build", "build_v2"]

ROOT = _ROOT
CHECKPOINT = os.path.join(ROOT, "checkpoints", "P6_J_manifest", "p6j_artifacts_sha256_v1.txt")
CHECKPOINT_V2 = os.path.join(ROOT, "checkpoints", "P6_J_manifest", "p6j_artifacts_sha256_v2.txt")
RECORD = os.path.join(ROOT, "results", "p6j_checkpoint.json")
RECORD_V2 = os.path.join(ROOT, "results", "p6j_checkpoint_v2.json")

#: Every accepted manifest before P6-J, in order.  The P5 baseline is verified first because every
#: later manifest assumes it.
PRIOR_MANIFESTS = (
    ("p5_baseline", os.path.join(ROOT, "checkpoints", "P6_baseline", "p5_baseline_sha256.txt")),
    ("p6h_v1", os.path.join(ROOT, "checkpoints", "P6_H_manifest", "p6_artifacts_sha256.txt")),
    ("p6h_v2", os.path.join(ROOT, "checkpoints", "P6_H_manifest", "p6_artifacts_sha256_v2.txt")),
    ("p6i_v1", os.path.join(ROOT, "checkpoints", "P6_I_manifest", "p6i_artifacts_sha256_v1.txt")),
    ("p6i_v2", os.path.join(ROOT, "checkpoints", "P6_I_manifest", "p6i_artifacts_sha256_v2.txt")),
)

#: (document, heading prefixes, what the freeze is for)
FROZEN_TEXT = (
    ("docs/P6_I_revised_criteria.md", ("## ",),
     "the S1-S6 definitions, the decision rule and the pre-declared section-4 numbers"),
    ("docs/P6_I_decision_report.md", ("## ",),
     "the S5 FAIL statement, the stage verdict and the eight gate answers"),
)

#: The exact substrings that must be present before a freeze is recorded.  A preservation claim
#: about text that is absent would be vacuous, so these are asserted, not assumed.
REQUIRED_SUBSTRINGS = (
    ("docs/P6_I_revised_criteria.md", "S5 — order coverage (relative, unchanged from C2's A5)"),
    ("docs/P6_I_revised_criteria.md", "PASS iff S1 ∧ S2 ∧ S3 ∧ S4 ∧ S5 ∧ S6"),
    ("docs/P6_I_decision_report.md", "arm D pooled `[0, 12]` vs arm E pooled `[0, 11]`"),
    ("docs/P6_I_decision_report.md", "**S5**"),
)

#: Edits a *previous* stage declared in its own tool, carried forward here.  Without this, P6-I's
#: two known, documented edits would show up as a fresh violation at every later stage for ever --
#: a declaration that is not carried forward is indistinguishable from an unexplained change.  The
#: table is imported from the stage that made the declaration, never retyped.
PRIOR_DECLARED_EDITS = {
    "p6i_v1": p6i.DECLARED_STAGE_EDITS,
}

#: Files that must differ from the v1 manifest, by path, with the reason.  Hashes are recomputed
#: and reported, never declared.  Any drift outside this table fails the verification.
DECLARED_STAGE_EDITS = {
    "tools/p6j_checkpoint.py":
        "this tool itself: the --v2 mode was added after the v1 run, because a manifest cannot "
        "contain a hash of the checker's final state.  Its final hash is in the v2 manifest.",
    "tools/p6j_tail_audit.py":
        "the P6-J Task 2/3 audit tool, extended while the audit was being developed.  Two "
        "instrument fixes were found by running it, both before any P6-J document was declared "
        "final: (a) the resample drew within each arm's own observed cells, inheriting the "
        "observed asymmetry rather than being a null distribution, and was replaced by the "
        "stratified excursion-level construction; (b) the permutation test computed "
        "P(m < 0) instead of applying S5's own pass rule to each assignment -- the two differ, "
        "and the observed data is the case that separates them (m = 0 with one spin each way, "
        "S5 = FAIL), so the reported size moved from 0.333 to 0.750.  Any number this tool "
        "produced is in results/p6j_tail_audit.json and is reproduced from the stored "
        "trajectories, not from a cached intermediate.",
}

DELIVERABLES = (
    "docs/P6_J_tail_count_audit.md",
    "docs/P6_J_revised_criterion.md",
    "docs/P6_J_decision_report.md",
    "results/p6j_tail_audit.json",
)


def verify_priors(quiet: bool = True) -> dict:
    """Re-hash every accepted manifest.  Vacuously clean is not enough: a manifest with 0
    entries is reported as a violation."""
    out = {}
    for label, path in PRIOR_MANIFESTS:
        rec = prov.verify(manifest=path)["p6"] if label != "p5_baseline" else prov.verify()["p5"]
        prior = PRIOR_DECLARED_EDITS.get(label, {})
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
                  f"{len(rec['changed'])} changed ({len(declared)} declared by an earlier stage, "
                  f"{len(undeclared)} undeclared), {len(rec['missing'])} missing -> "
                  f"{'intact' if clean else 'VIOLATION'}")
    return out


def freeze_text() -> tuple:
    """Per-section hashes of the P6-I criterion and verdict text, plus the assertion result."""
    frozen, missing = {}, []
    for rel, prefixes, why in FROZEN_TEXT:
        path = os.path.join(ROOT, rel)
        text = open(path, encoding="utf-8").read()
        secs = p6i.extract_sections(path, prefixes=prefixes)
        frozen[rel] = {"why": why, "n_sections": len(secs),
                       "sections": {h: p6i.sha256_text(t) for h, t in secs.items()}}
        for rel2, needle in REQUIRED_SUBSTRINGS:
            if rel2 == rel and needle not in text:
                missing.append({"document": rel, "required": needle})
    return frozen, missing


def _self_check(manifest_path: str) -> dict:
    rec = prov.verify(manifest=manifest_path)["p6"]
    return {"recorded": rec["recorded"], "ok": rec["ok"], "changed": rec["changed"],
            "missing": rec["missing"],
            "clean": not (rec["changed"] or rec["missing"]) and rec["recorded"] > 0}


def build(quiet: bool = False) -> dict:
    """Task 1.  Verify the priors, freeze the P6-I text, write the P6-J v1 checkpoint."""
    print("[1] prior manifests, re-verified:")
    priors = verify_priors(quiet)
    frozen, missing = freeze_text()
    if missing:
        raise SystemExit(
            "refusing to record a preservation claim for text that is not present: "
            + json.dumps(missing))
    if not quiet:
        print("[2] P6-I text frozen, per level-2 section:")
        for rel, blk in frozen.items():
            print(f"    {rel}  ({blk['n_sections']} sections)")
            for h in sorted(blk["sections"]):
                print(f"      {blk['sections'][h][:16]}  {h}")

    payload = {
        "stage": "P6-J", "section": "1 -- preserve evidence",
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "new_sampling": False,
        "note": "P6-J audits P6-I's S5 failure.  Nothing here edits S5, and P6-I is not relabelled "
                "PASS.  The P6-I criteria and verdict are hashed so that a later edit is locatable.",
        "prior_manifests": priors,
        "frozen_p6i_text": frozen,
        "required_substrings_present": True,
    }
    bad = [k for k, v in priors.items() if not v["intact"]]
    payload["all_priors_intact"] = not bad
    if bad:
        raise SystemExit(f"prior manifests not intact: {bad}")

    created, n_total, n_base, n_new = p6i._write_checkpoint(
        CHECKPOINT, man.p5_baseline(), exclude=(RECORD,))
    payload["checkpoint"] = {
        "path": os.path.relpath(CHECKPOINT, ROOT).replace(os.sep, "/"),
        "created_utc": created, "files": n_total,
        "in_p5_baseline": n_base, "beyond_p5_baseline": n_new,
        "excluded_self_reference": [os.path.relpath(RECORD, ROOT).replace(os.sep, "/")]}
    payload["checkpoint"]["self_check"] = _self_check(CHECKPOINT)
    os.makedirs(os.path.dirname(RECORD), exist_ok=True)
    with open(RECORD, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(payload, fh, indent=2, sort_keys=True, default=str)
        fh.flush()
        os.fsync(fh.fileno())
    if not quiet:
        print(f"[3] P6-J v1 checkpoint: {os.path.relpath(CHECKPOINT, ROOT)} "
              f"({n_total} files: {n_base} baseline, {n_new} beyond), "
              f"self-check {'clean' if payload['checkpoint']['self_check']['clean'] else 'FAILED'}")
        print(f"    record: {os.path.relpath(RECORD, ROOT)}")
    return payload


def build_v2(quiet: bool = False) -> dict:
    """End of stage.  Verify everything against the v1 record; write the v2 manifest."""
    if not os.path.isfile(RECORD):
        raise SystemExit(f"{RECORD} does not exist: there is no v1 record to verify against.")
    v1 = json.load(open(RECORD, encoding="utf-8"))
    payload = {"stage": "P6-J", "section": "provenance hashes (end of stage)",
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
        then = v1["frozen_p6i_text"].get(rel, {}).get("sections", {})
        changed = sorted(h for h in set(blk["sections"]) | set(then)
                         if blk["sections"].get(h) != then.get(h))
        drift[rel] = changed
        if not quiet:
            print(f"[2] {rel}: {blk['n_sections']} sections, drift {changed or 'none'}")
    payload["frozen_p6i_text"] = frozen_now
    payload["frozen_p6i_text_drift"] = drift
    payload["required_substrings_present"] = not missing
    payload["frozen_text_unchanged"] = not missing and not any(drift.values())

    v1diff = prov.verify(manifest=CHECKPOINT)["p6"]
    declared = [c for c in v1diff["changed"] if c["path"] in DECLARED_STAGE_EDITS]
    undeclared = [c for c in v1diff["changed"] if c["path"] not in DECLARED_STAGE_EDITS]
    for c in declared:
        c["reason"] = DECLARED_STAGE_EDITS[c["path"]]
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

    created, n_total, n_base, n_new = p6i._write_checkpoint(
        CHECKPOINT_V2, man.p5_baseline(), exclude=(RECORD, RECORD_V2))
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
    if not quiet:
        print(f"[4] v2 manifest: {n_total} files ({n_base} baseline, {n_new} beyond), "
              f"self-check {'clean' if payload['checkpoint_v2']['self_check']['clean'] else 'FAILED'}")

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
        print(f"    record: {os.path.relpath(RECORD_V2, ROOT)}")
    return payload


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--v2", action="store_true", help="end-of-stage verification + v2 manifest")
    ap.add_argument("--quiet", action="store_true")
    args = ap.parse_args(argv)
    if args.v2:
        payload = build_v2(quiet=args.quiet)
        if not payload["all_checks_pass"]:
            print("VERIFICATION FAILED (P6-J v2): see results/p6j_checkpoint_v2.json",
                  file=sys.stderr)
            return 1
        print("P6-J end-of-stage verification: all checks pass")
        return 0
    payload = build(quiet=args.quiet)
    print(f"P6-J Task 1 complete: priors intact = {payload['all_priors_intact']}, "
          f"P6-I text frozen with the S5 FAIL statement asserted present")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
