"""P6-L2 task 1 -- preserve historical evidence, freeze the 72-chain dataset, record provenance.

The P6-L2 authorization (task 1) asks for six things before any analysis:

1. **Verify the P5 baseline** -- re-hashed against ``checkpoints/P6_baseline/p5_baseline_sha256.txt``.
2. **Verify the P6 manifests** -- every accepted manifest from P6-H through P6-K, plus P6-L1's own
   v1/v2, each re-hashed against its own manifest, with each earlier stage's declared edits carried
   forward by *importing* that stage's declaration rather than retyping it.
3. **Preserve the original P6-K criteria** -- hashed, section by section.
4. **Preserve the P6-L1 FAIL verdict** -- all three P6-L1 deliverables hashed, and the verdict
   strings asserted present so that the preservation claim is non-vacuous.
5. **Freeze the existing 72-chain dataset** -- every ``.npz`` hashed *and* re-verified against the
   ``npz_sha256`` its own sidecar recorded, which is the driver's own resume criterion.  A hash
   recorded now proves the file is what we are about to analyse; the sidecar cross-check proves the
   file is what the *run* produced.
6. **Record provenance hashes before analysis** -- everything above lands in
   ``results/p6l2_provenance.json`` before a single estimator is called on it.

No Monte Carlo sampling is performed anywhere in this tool, and none is performed anywhere in
P6-L2 (authorization: "No new Monte Carlo sampling").  The 72 chains analysed here are the arrays
P6-L1 already produced; this stage reads them and nothing else.

What this stage is allowed to do that P6-L1 was not
---------------------------------------------------
P6-L1 measured the size of two frozen gates and was forbidden to act on the measurement --
"rewriting a frozen gate is not within this stage's authority".  P6-L2's whole purpose is that
act: diagnose the miscalibration and re-specify the criteria.  The discipline that replaces the old
prohibition is the one the authorization names explicitly -- the revised criteria must be **frozen
before independent validation** and the calibration data must not double as the validation data.
This tool is the "before": it fixes and hashes the evidence base the calibration will read.

Usage
-----
    python tools/p6l2_checkpoint.py --pre    # BEFORE any analysis: verify priors, freeze, cut
    python tools/p6l2_checkpoint.py          # end of stage: v1
    python tools/p6l2_checkpoint.py --v2     # end of stage: verify against v1, write v2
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
import p6l1_checkpoint as p6l1  # noqa: E402

__all__ = ["build_pre", "build", "build_v2", "verify_priors", "freeze_text", "freeze_dataset"]

ROOT = _ROOT
MANIFEST_DIR = os.path.join(ROOT, "checkpoints", "P6_L2_manifest")
CHECKPOINT_PRE = os.path.join(MANIFEST_DIR, "p6l2_artifacts_sha256_pre.txt")
CHECKPOINT = os.path.join(MANIFEST_DIR, "p6l2_artifacts_sha256_v1.txt")
CHECKPOINT_V2 = os.path.join(MANIFEST_DIR, "p6l2_artifacts_sha256_v2.txt")
RECORD_PRE = os.path.join(ROOT, "results", "p6l2_provenance.json")
RECORD = os.path.join(ROOT, "results", "p6l2_checkpoint.json")
RECORD_V2 = os.path.join(ROOT, "results", "p6l2_checkpoint_v2.json")

#: Every accepted manifest before P6-L2, in order.  P6-L1's two end-of-stage manifests come last:
#: they are what attest the 72-chain dataset this stage freezes.
PRIOR_MANIFESTS = tuple(p6l1.PRIOR_MANIFESTS) + (
    ("p6l1_v1", os.path.join(ROOT, "checkpoints", "P6_L1_manifest", "p6l1_artifacts_sha256_v1.txt")),
    ("p6l1_v2", os.path.join(ROOT, "checkpoints", "P6_L1_manifest", "p6l1_artifacts_sha256_v2.txt")),
)

#: P6-L1's own declared edits, carried forward.  Without this, P6-L1's two documented tool edits
#: would reappear at P6-L2 as fresh, unexplained violations -- the same reason every earlier stage's
#: declaration is imported rather than retyped.
PRIOR_DECLARED_EDITS = dict(p6l1.PRIOR_DECLARED_EDITS)
PRIOR_DECLARED_EDITS["p6l1_v1"] = p6l1.DECLARED_STAGE_EDITS
PRIOR_DECLARED_EDITS["p6l1_v2"] = p6l1.DECLARED_STAGE_EDITS

#: Files a stage's v1 manifest necessarily recorded before that stage's own v2 step rewrote them.
SUCCESSOR_ARTIFACTS = dict(p6l1.SUCCESSOR_ARTIFACTS)
SUCCESSOR_ARTIFACTS["p6l1_v1"] = {
    "checkpoints/P6_L1_manifest/p6l1_artifacts_sha256_v2.txt":
        "written by P6-L1's own --v2 run, after the v1 manifest that recorded its earlier state. "
        "Its final content is the P6-L1 v2 manifest, which verifies clean.",
    "results/p6l1_checkpoint_v2.json":
        "the P6-L1 v2 record, rewritten by the run that produced it, after the v1 manifest recorded "
        "its earlier state.  Attested by p6l1_artifacts_sha256_v2.txt, which verifies clean.",
}

SUCCESSOR_EVIDENCE = dict(p6l1.SUCCESSOR_EVIDENCE)
SUCCESSOR_EVIDENCE["p6l1_v1"] = {
    "record": "results/p6l1_checkpoint_v2.json",
    "manifest": "checkpoints/P6_L1_manifest/p6l1_artifacts_sha256_v2.txt",
    "record_flag": "all_checks_pass",
}

#: (document, heading prefixes, what the freeze is for).
FROZEN_TEXT = (
    ("docs/P6_K_production_criteria.md", ("## ", "### "),
     "the ORIGINAL M1 and M2 definitions this stage diagnoses.  They are hashed so that the "
     "statement 'M1 and M2 as written are miscalibrated' can be checked against the text that was "
     "actually applied, and so that a later edit to them is locatable."),
    ("docs/P6_K_decision_report.md", ("## ",),
     "the P6-K STOP decision and its preserved FAIL verdicts"),
    ("docs/P6_L1_design.md", ("## ",),
     "the P6-L1 pre-registration, including the rung resolution A2 and the M4(b) adjudication A8"),
    ("docs/P6_L1_experiment_report.md", ("## ",),
     "the P6-L1 record of what was executed: 6 of 18 cells, the cost-instrument defect and the "
     "NOT EXECUTED status of the 12 remaining Tier-1 cells"),
    ("docs/P6_L1_statistical_validation.md", ("## ", "### "),
     "the P6-L1 gate-by-gate adjudication and its measured gate sizes -- the primary input to "
     "P6-L2's calibration"),
    ("docs/P6_L1_decision_report.md", ("## ", "### "),
     "the P6-L1 FAIL verdict, preserved verbatim.  P6-L2 does NOT relabel it."),
)

#: Substrings that must be present before a freeze is recorded.  A preservation claim about text
#: that is not there is worthless; this is the check that makes the claim non-vacuous.
REQUIRED_SUBSTRINGS = (
    ("docs/P6_K_production_criteria.md", "### M1 — Spin symmetry"),
    ("docs/P6_K_production_criteria.md", "### M2 — Autocorrelation-aware uncertainty"),
    ("docs/P6_K_production_criteria.md", "`|n_up − n_dn| ≤ 3σ` with `σ = hypot(σ_up, σ_dn)`"),
    ("docs/P6_K_production_criteria.md", "the binning error and the\n`tau_int` error agree within 20 %"),
    ("docs/P6_L1_decision_report.md", "# FAIL"),
    ("docs/P6_L1_decision_report.md", "**for the executed scope**"),
    ("docs/P6_L1_decision_report.md", "**BLOCKED**"),
    ("docs/P6_L1_experiment_report.md", "**NOT EXECUTED**"),
    ("docs/P6_L1_statistical_validation.md", "0.78"),
)

#: This stage's deliverables, for the v2 record.
DELIVERABLES = (
    "docs/P6_L2_M1_analysis.md",
    "docs/P6_L2_M2_analysis.md",
    "docs/P6_L2_revised_criteria.md",
    "docs/P6_L2_decision_report.md",
)

#: Paths whose development history is declared, with the reason.  Hashes are recomputed and
#: reported, never declared.  Any drift outside this table fails the verification.
DECLARED_STAGE_EDITS = {
    "tools/p6l2_checkpoint.py":
        "this tool itself: the --v2 mode cannot be hashed by its own v1 run, because the manifest "
        "cannot contain a hash of the checker in a state that does not exist yet.  Its final hash "
        "is in the v2 manifest.",
}

#: The frozen dataset: the 72 chains P6-L1 produced at x1_y6, plus their sidecars.  Frozen as an
#: explicit list rather than a glob so that a *missing* file is a recorded absence, not a silently
#: shorter list -- the same defect class P6-L1's analyzer guards against.
DATASET_ARMS = ("D", "E")
DATASET_RUNGS = (64, 96, 128)
DATASET_CHAINS = tuple(range(12))
DATASET_POINT = "x1_y6"


def dataset_files() -> list:
    out = []
    for rung in DATASET_RUNGS:
        for arm in DATASET_ARMS:
            cell = f"p6l1_{DATASET_POINT}_ntau{rung}_{arm}"
            out.append(f"results/{cell}.json")
            for i in DATASET_CHAINS:
                out.append(f"results/{cell}_ch{i:02d}.npz")
    return out


def freeze_dataset(quiet: bool = True) -> dict:
    """Hash the 72 chains and re-verify each against its sidecar's own ``npz_sha256``.

    Two independent claims, deliberately separated:

    * the **hash recorded now** says the file is what this stage analysed;
    * the **sidecar cross-check** says the file is what the sampling driver wrote -- the driver
      records ``npz_sha256`` at write time and resumes only when it matches, so a file that still
      matches cannot have been substituted or edited after the run.

    Reporting them as one number would lose which of the two failed.
    """
    files, mismatches, missing = {}, [], []
    for rel in dataset_files():
        p = os.path.join(ROOT, rel)
        if not os.path.isfile(p):
            missing.append(rel)
            continue
        files[rel] = {"sha256": man.sha256_file(p), "bytes": os.path.getsize(p)}
    for rung in DATASET_RUNGS:
        for arm in DATASET_ARMS:
            cell = f"p6l1_{DATASET_POINT}_ntau{rung}_{arm}"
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
           "n_sidecars": len(files) - n_npz,
           "expected_npz": len(DATASET_RUNGS) * len(DATASET_ARMS) * len(DATASET_CHAINS),
           "missing": missing, "sidecar_mismatches": mismatches,
           "files": files,
           "frozen": (not missing and not mismatches
                      and n_npz == len(DATASET_RUNGS) * len(DATASET_ARMS) * len(DATASET_CHAINS))}
    if not quiet:
        print(f"    dataset: {n_npz} npz + {len(files) - n_npz} sidecars, "
              f"{len(mismatches)} sidecar mismatch(es), {len(missing)} missing -> "
              f"{'FROZEN' if out['frozen'] else 'INCOMPLETE'}")
    return out


def _successor_evidence(label: str) -> dict:
    return p6l1._successor_evidence(label)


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
            f"# P6-L2 -- {title}\n"
            "# Generated by tools/p6l2_checkpoint.py.\n"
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
    pins = {}
    for key, rel in (("p6k_criteria", "docs/P6_K_production_criteria.md"),
                     ("p6l1_design", "docs/P6_L1_design.md"),
                     ("p6l1_decision", "docs/P6_L1_decision_report.md"),
                     ("p6l1_validation", "docs/P6_L1_statistical_validation.md"),
                     ("p6l1_analysis", "results/p6l1_analysis.json"),
                     ("config", "config/p6l1_tier1.json"),
                     ("ed_oracle", "docs/P6_L1_ed_oracle.json"),
                     ("analyzer", "tools/p6l1_analyze.py")):
        p = os.path.join(ROOT, rel)
        pins[key] = {"path": rel,
                     "sha256": man.sha256_file(p) if os.path.isfile(p) else None,
                     "bytes": os.path.getsize(p) if os.path.isfile(p) else None}
    return pins


def _payload(kind: str, priors: dict, frozen: dict, missing: list, dataset: dict) -> dict:
    return {
        "stage": "P6-L2",
        "section": "task 1 -- preserve historical evidence, freeze the dataset, record provenance",
        "kind": kind,
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "new_sampling": False,
        "note": (
            "P6-L2 diagnoses and re-specifies the two frozen gates M1 and M2 whose sizes P6-L1 "
            "measured, using ONLY the 72 chains P6-L1 already produced.  No Monte Carlo sampling "
            "is performed.  Nothing here edits the frozen P6-K criteria or any accepted verdict: "
            "the ORIGINAL M1/M2 text is preserved and hashed, and P6-L1 remains FAIL for its "
            "executed scope.  The revised criteria this stage proposes are frozen in a separate "
            "artifact, docs/P6_L2_revised_criteria.md, together with the data split that keeps "
            "their calibration evidence separate from their validation evidence."
        ),
        "authorization_constraints": {
            "no_new_monte_carlo_sampling": True,
            "not_executed": ["the 12 remaining Tier-1 cells", "Tier-2 validation",
                             "P7 phase-map production"],
            "calibration_data": "arm D chains (the accepted reference arm), 3 rungs x 12 chains",
            "validation_data": "arm E chains (the sampler under test), withheld from calibration",
            "does_not_relabel": "P6-L1 remains FAIL for the executed scope; no cell is relabelled "
                                "PASS by this stage",
        },
        "frozen_pins": _frozen_pins(),
        "prior_manifests": priors,
        "frozen_accepted_text": frozen,
        "required_substrings_missing": missing,
        "required_substrings_present": not missing,
        "dataset_freeze": dataset,
        "this_stage_declared_edits": DECLARED_STAGE_EDITS,
    }


def build_pre(quiet: bool = False) -> dict:
    if not quiet:
        print("P6-L2 task 1 -- verify priors, freeze the dataset, record provenance")
        print("  verifying prior manifests:")
    priors = verify_priors(quiet=quiet)
    frozen, missing = freeze_text()
    if not quiet:
        print("  freezing the 72-chain dataset:")
    dataset = freeze_dataset(quiet=quiet)
    payload = _payload("pre-analysis provenance record (written before any estimator is run)",
                       priors, frozen, missing, dataset)
    with open(RECORD_PRE, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(payload, fh, indent=2, sort_keys=False)
        fh.write("\n")
    all_priors = all(v["intact"] for v in priors.values())
    payload["all_priors_intact"] = all_priors
    if not quiet:
        print(f"  priors intact: {all_priors}")
        print(f"  required substrings present: {not missing}")
        print(f"  dataset frozen: {dataset['frozen']}")
        print(f"  -> {os.path.relpath(RECORD_PRE, ROOT)}")
    return payload


def _baseline_of(manifest_path: str) -> set:
    """The repo-relative paths a prior manifest covers.

    ``prov.read_manifest`` returns ``{relpath: sha256}``; only the key set is wanted here, because
    ``_write_manifest`` uses the baseline purely as a membership test to split "already covered"
    from "previously uncovered".
    """
    return set(prov.read_manifest(manifest_path)) if os.path.isfile(manifest_path) else set()


def build(quiet: bool = False) -> dict:
    """End of stage: v1 manifest over everything this stage wrote."""
    baseline = _baseline_of(os.path.join(ROOT, "checkpoints", "P6_baseline",
                                         "p5_baseline_sha256.txt"))
    exclude = [CHECKPOINT, CHECKPOINT_V2]
    created, n, nb, nn = _write_manifest(CHECKPOINT, baseline,
                                        "end-of-stage manifest (v1)", exclude=exclude)
    rec = _self_check(CHECKPOINT)
    out = {"stage": "P6-L2", "created_utc": created, "manifest": os.path.relpath(CHECKPOINT, ROOT),
           "n_files": n, "n_in_p5_baseline": nb, "n_previously_uncovered": nn,
           "checkpoint_v1": {"self_check": rec},
           "deliverables": {d: ("v1" if os.path.isfile(os.path.join(ROOT, d)) else None)
                            for d in DELIVERABLES}}
    with open(RECORD, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(out, fh, indent=2, sort_keys=False)
        fh.write("\n")
    if not quiet:
        print(f"P6-L2 v1: {n} files ({nb} in baseline, {nn} new); self-check "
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
    ds = pre.get("dataset_freeze", {})
    frozen_ok = all(v == "v1" for v in v1["deliverables"].values()) if v1.get("deliverables") else None
    out = {"stage": "P6-L2", "created_utc": created, "manifest": os.path.relpath(CHECKPOINT_V2, ROOT),
           "n_files": n, "n_in_p5_baseline": nb, "n_previously_uncovered": nn,
           "checkpoint_v2": {"self_check": rec},
           "v1_manifest_verification": v1_check,
           "verified_against": {"manifest": v1["manifest"], "n_files": v1["n_files"],
                                "all_deliverables_covered_by_v1": bool(frozen_ok)},
           "dataset_freeze_still_true": ds.get("frozen"),
           "frozen_text_unchanged": _frozen_text_unchanged(pre),
           "all_checks_pass": bool(rec["clean"] and v1_check["clean"] and frozen_ok
                                   and ds.get("frozen") and _frozen_text_unchanged(pre)),
           "deliverables": {d: ("v2" if os.path.isfile(os.path.join(ROOT, d)) else None)
                            for d in DELIVERABLES}}
    with open(RECORD_V2, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(out, fh, indent=2, sort_keys=False)
        fh.write("\n")
    if not quiet:
        print(f"P6-L2 v2: {n} files ({nn} new); v1 self-check "
              f"{'clean' if v1_check['clean'] else 'DIRTY'}; v2 self-check "
              f"{'clean' if rec['clean'] else 'DIRTY'}; all_checks_pass={out['all_checks_pass']}")
    return out


def _frozen_text_unchanged(pre: dict) -> bool:
    """Re-hash every document the pre-analysis record froze; any drift is a violation."""
    frozen = pre.get("frozen_accepted_text") or {}
    if not frozen:
        return False
    for rel, rec in frozen.items():
        p = os.path.join(ROOT, rel)
        if not os.path.isfile(p) or man.sha256_file(p) != rec.get("sha256"):
            return False
    return True


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--pre", action="store_true",
                    help="run the pre-analysis provenance step (verify priors, freeze, cut)")
    ap.add_argument("--v2", action="store_true", help="verify v1 and write the v2 manifest")
    args = ap.parse_args(argv)
    if args.v2:
        out = build_v2()
        return 0 if out["all_checks_pass"] else 1
    if args.pre:
        p = build_pre()
        return 0 if (p["all_priors_intact"] and p["required_substrings_present"]
                     and p["dataset_freeze"]["frozen"]) else 1
    build()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
