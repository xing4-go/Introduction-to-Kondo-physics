"""P6-K Task 1 -- preserve evidence, and freeze the accepted P6-G/H/I/J criteria and verdicts.

P6-K's own evidence review found something that makes this preservation step more than a formality:
the P6-C/E1 scan disagrees with the accepted point by 4.5 sigma on the observable and violates the
model's exact spin symmetry at 5.6 sigma (`docs/P6_K_evidence_review.md` section 5).  A stage that
can find an unusable scan in the record should also make sure it cannot accidentally *rewrite* the
record it is reviewing.  So before any P6-K analysis is treated as final:

1. **Verify the P5 baseline and every accepted P6 manifest** -- P6-H v1/v2, P6-I v1/v2, P6-J v1/v2.
   Each is re-hashed against its own manifest, with earlier stages' declared edits carried forward.
2. **Freeze the P6-G, P6-H, P6-I and P6-J criteria and verdict text.**  The level-2 sections of the
   eight documents that carry those stages' frozen criteria and verdicts are hashed individually,
   so a later edit is *locatable* rather than merely detectable.  The verdict-bearing substrings are
   asserted present before a freeze is recorded -- a preservation claim about text that is not there
   is worthless.
3. **Create the P6-K checkpoint** over the current tree.

``--v2`` is the end-of-stage counterpart: re-verify everything against the v1 record and the v1
manifest, then write the v2 manifest.  The v1 checkpoint is re-taken once the deliverables are final
(the first v1 was written while this report was still being drafted), so v1 attests the FINAL text of
every P6-K artifact and v2 is a no-drift proof over it.  Paths whose development history is known are
declared in ``DECLARED_STAGE_EDITS`` with the reason; undeclared drift fails.

No sampling is performed anywhere in this tool, by P6-K's authorization.

Usage
-----
    python tools/p6k_checkpoint.py          # verify, freeze the accepted text, write v1
    python tools/p6k_checkpoint.py --v2     # end of stage: verify against v1, write v2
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

__all__ = ["build", "build_v2"]

ROOT = _ROOT
CHECKPOINT = os.path.join(ROOT, "checkpoints", "P6_K_manifest", "p6k_artifacts_sha256_v1.txt")
CHECKPOINT_V2 = os.path.join(ROOT, "checkpoints", "P6_K_manifest", "p6k_artifacts_sha256_v2.txt")
RECORD = os.path.join(ROOT, "results", "p6k_checkpoint.json")
RECORD_V2 = os.path.join(ROOT, "results", "p6k_checkpoint_v2.json")

#: Every accepted manifest before P6-K, in order.  The P5 baseline is verified first because every
#: later manifest assumes it.
PRIOR_MANIFESTS = (
    ("p5_baseline", os.path.join(ROOT, "checkpoints", "P6_baseline", "p5_baseline_sha256.txt")),
    ("p6h_v1", os.path.join(ROOT, "checkpoints", "P6_H_manifest", "p6_artifacts_sha256.txt")),
    ("p6h_v2", os.path.join(ROOT, "checkpoints", "P6_H_manifest", "p6_artifacts_sha256_v2.txt")),
    ("p6i_v1", os.path.join(ROOT, "checkpoints", "P6_I_manifest", "p6i_artifacts_sha256_v1.txt")),
    ("p6i_v2", os.path.join(ROOT, "checkpoints", "P6_I_manifest", "p6i_artifacts_sha256_v2.txt")),
    ("p6j_v1", os.path.join(ROOT, "checkpoints", "P6_J_manifest", "p6j_artifacts_sha256_v1.txt")),
    ("p6j_v2", os.path.join(ROOT, "checkpoints", "P6_J_manifest", "p6j_artifacts_sha256_v2.txt")),
)

#: (document, heading prefixes, what the freeze is for)
FROZEN_TEXT = (
    ("docs/P6_G_criteria.md", ("## ",),
     "the predeclared h-ladder criteria and the decision rule"),
    ("docs/P6_G_local_moment_estimator.md", ("## ",),
     "the M_loc^2 definition, the identity and the lattice-bias analysis"),
    ("docs/P6_G_decision_report.md", ("## ",),
     "the five gate verdicts and the eight decision-gate answers"),
    ("docs/P6_H_criteria.md", ("## ",),
     "the frozen C1-C7 acceptance criteria, including C2 and C3"),
    ("docs/P6_H_decision_report.md", ("## ",),
     "the C2 FAIL statement and the verdict line"),
    ("docs/P6_I_revised_criteria.md", ("## ",),
     "the frozen S1-S6 definitions, the decision rule and the pre-declared section-4 numbers"),
    ("docs/P6_I_decision_report.md", ("## ",),
     "the S5 FAIL statement, the stage verdict and the eight gate answers"),
    ("docs/P6_J_revised_criterion.md", ("## ",),
     "the frozen S5' replacement and the pre-declared m = 32"),
    ("docs/P6_J_decision_report.md", ("## ",),
     "the eight gate answers, the STOP decision and the provenance table"),
)

#: The exact substrings that must be present before a freeze is recorded.  These are the lines that
#: carry each stage's verdict; if one of them is absent the freeze is refused rather than recorded
#: vacuously.
REQUIRED_SUBSTRINGS = (
    ("docs/P6_G_decision_report.md", "## 1. Gates"),
    ("docs/P6_H_criteria.md", "# P6-H — frozen acceptance criteria"),
    ("docs/P6_H_decision_report.md",
     "**Verdict: FAIL.** First failing criterion: **C2, sector accessibility**"),
    ("docs/P6_I_revised_criteria.md", "PASS iff S1 ∧ S2 ∧ S3 ∧ S4 ∧ S5 ∧ S6"),
    ("docs/P6_I_decision_report.md", "| S1 | S2 | S3 | S4 | S5 | S6 | rule | result |"),
    ("docs/P6_J_revised_criterion.md", "## 1. Why S5 is replaced"),
    ("docs/P6_J_decision_report.md", "**Decision: STOP.**"),
)

#: Edits a *previous* stage declared in its own tool, carried forward here.  Without this, the
#: earlier stages' known, documented edits would show up as a fresh violation at every later stage
#: for ever -- a declaration that is not carried forward is indistinguishable from an unexplained
#: change.  Each table is imported from the stage that made the declaration, never retyped.
PRIOR_DECLARED_EDITS = {
    "p6i_v1": p6i.DECLARED_STAGE_EDITS,
    "p6j_v1": p6j.DECLARED_STAGE_EDITS,
}

#: Files whose development history is declared, by path, with the reason.  Hashes are recomputed and
#: reported, never declared.  P6-K's v1 checkpoint is re-taken *after* the three deliverables are
#: final, so no drift is expected here and in practice this table should contribute nothing to
#: ``declared_changes``; it exists so that if one of these paths does drift, the reason is on the
#: record rather than unexplained.  Any drift outside this table fails the verification.
DECLARED_STAGE_EDITS = {
    "tools/p6k_checkpoint.py":
        "this tool itself: the --v2 mode was added after the v1 run, because a manifest cannot "
        "contain a hash of the checker's final state.  Its final hash is in the v2 manifest.",
    "tools/p6k_evidence.py":
        "the P6-K Tasks 1-2 analysis tool, extended while the analysis was being developed.  Two "
        "corrections were made before any P6-K document was declared final: (a) section 11 was "
        "rewritten from a 'range of the observable' observation into the cross-era check, because "
        "checking the P6-C/E1 files against the accepted arm D rung at the same model and lattice "
        "showed they disagree by 4.47 sigma and violate the exact spin symmetry at 5.64 sigma -- "
        "the original use of those files was not supported by the data; (b) the chain-consistency "
        "spec-agreement flag divided by the wrong reference error, so it could never fail in one "
        "branch; it now reproduces the frozen statistics.py condition "
        "abs(err_tau - err_bin) <= AGREEMENT_TOL * err_bin, and the reported status comes from the "
        "frozen estimator in every case.  Every number this tool produced is in "
        "results/p6k_evidence.json, re-derived from the stored trajectories on each run.",
}

DELIVERABLES = (
    "docs/P6_K_evidence_review.md",
    "docs/P6_K_production_criteria.md",
    "docs/P6_K_decision_report.md",
    "results/p6k_evidence.json",
)


def verify_priors(quiet: bool = True) -> dict:
    """Re-hash every accepted manifest.  Vacuously clean is not enough: a manifest with 0 entries
    is reported as a violation."""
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
    """Per-section hashes of the accepted criteria and verdict text, plus the assertion result."""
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


def _write_manifest_k(out_path: str, baseline: dict, exclude=()) -> tuple:
    """Write a checkpoint in the manifest format, headed for P6-K.

    ``tools/p6i_checkpoint.py::_write_checkpoint`` is reused verbatim by P6-J and hard-codes a
    "P6-I section 2" heading, so a P6-K manifest written through it would describe itself as a
    P6-I artifact.  p6i_checkpoint.py is itself covered by the accepted P6-I and P6-J manifests,
    so it is not edited here; the format is reproduced instead.  The format is the contract --
    ``<sha256>  <relpath>``, comments with ``#`` -- and is what
    ``tools/p6h_provenance_check.py::read_manifest`` parses.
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
            "# P6-K -- immutable P6-K artifact checkpoint.  "
            "Generated by tools/p6k_checkpoint.py.\n"
            "#\n"
            "# This is the P6-K analogue of checkpoints/P6_J_manifest/p6j_artifacts_sha256_v2.txt.\n"
            "# It is written at the END of P6-K, after the three P6-K deliverables were written\n"
            "# and after the provenance verifications below.  P6-K performs no sampling, so there\n"
            "# is no pre-sampling cut to make.\n"
            "#\n"
            "# Same limitation as every earlier manifest, restated so it cannot be forgotten: a\n"
            "# hash recorded now attests to content NOW.  It is not evidence that the file was\n"
            "# never modified earlier.  For P6-A..P6-J that earlier period remains unprovable.\n"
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


def build(quiet: bool = False) -> dict:
    """Verify the priors, freeze the accepted P6-G/H/I/J text, write the P6-K v1 checkpoint."""
    print("[1] prior manifests, re-verified:")
    priors = verify_priors(quiet)
    frozen, missing = freeze_text()
    if missing:
        raise SystemExit(
            "refusing to record a preservation claim for text that is not present: "
            + json.dumps(missing))
    if not quiet:
        print("[2] accepted P6-G/H/I/J text frozen, per level-2 section:")
        for rel, blk in frozen.items():
            print(f"    {rel}  ({blk['n_sections']} sections)")

    payload = {
        "stage": "P6-K", "section": "1 -- preserve evidence",
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "new_sampling": False,
        "note": "P6-K reviews P6-G/H/I/J and proposes production criteria.  Nothing here edits the "
                "accepted criteria or verdicts, and nothing is relabelled: P6-H stays FAIL at C2 "
                "and P6-I stays FAIL at S5.  Their text is hashed so that a later edit is "
                "locatable.",
        "prior_manifests": priors,
        "frozen_accepted_text": frozen,
        "required_substrings_present": True,
    }
    bad = [k for k, v in priors.items() if not v["intact"]]
    payload["all_priors_intact"] = not bad
    if bad:
        raise SystemExit(f"prior manifests not intact: {bad}")

    created, n_total, n_base, n_new = _write_manifest_k(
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
        print(f"[3] P6-K v1 checkpoint: {os.path.relpath(CHECKPOINT, ROOT)} "
              f"({n_total} files: {n_base} baseline, {n_new} beyond), "
              f"self-check {'clean' if payload['checkpoint']['self_check']['clean'] else 'FAILED'}")
        print(f"    record: {os.path.relpath(RECORD, ROOT)}")
    return payload


def build_v2(quiet: bool = False) -> dict:
    """End of stage.  Verify everything against the v1 record; write the v2 manifest."""
    if not os.path.isfile(RECORD):
        raise SystemExit(f"{RECORD} does not exist: there is no v1 record to verify against.")
    v1 = json.load(open(RECORD, encoding="utf-8"))
    payload = {"stage": "P6-K", "section": "provenance hashes (end of stage)",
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

    created, n_total, n_base, n_new = _write_manifest_k(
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
            print("VERIFICATION FAILED (P6-K v2): see results/p6k_checkpoint_v2.json",
                  file=sys.stderr)
            return 1
        print("P6-K end-of-stage verification: all checks pass")
        return 0
    payload = build(quiet=args.quiet)
    print(f"P6-K evidence preservation complete: priors intact = {payload['all_priors_intact']}, "
          f"accepted text frozen with all {len(REQUIRED_SUBSTRINGS)} verdict substrings asserted")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
