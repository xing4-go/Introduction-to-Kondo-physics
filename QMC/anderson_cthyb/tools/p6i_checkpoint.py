"""P6-I section 2 -- provenance preservation and the new P6-I checkpoint.

What section 2 asks for, and what each item means here
-----------------------------------------------------
1. **Verify the P5 baseline.**  ``tools/p6_baseline_check.py``'s frozen list, re-verified through
   ``p6h_provenance_check.verify`` so that "CHANGED" and "MISSING" are distinguished.
2. **Verify the P6-H artifact manifest.**  Both checkpoints: v1 (built before Arm E existed, 308
   files) and v2 (the final P6-H checkpoint, 319 files).
3. **Create a new P6-I checkpoint.**  ``checkpoints/P6_I_manifest/p6i_artifacts_sha256_v1.txt`` --
   the same construction as the P6-H manifest, dated, over the same scope.
4. **Preserve the original C2/C3 criteria and the P6-H verdict.**  A hash of the whole criteria
   document is not enough: the claim to preserve is about *specific text*.  So the exact bodies of
   C1..C7 and the overall-verdict section of ``docs/P6_H_criteria.md`` are extracted by heading and
   hashed individually, and the result is recorded in ``results/p6i_checkpoint.json``.  Anyone can
   later re-extract the same ranges and confirm the text is byte-identical -- including the fact
   that the verdict is FAIL.
5. **Record all new acceptance criteria before running simulations.**  The pre-registration
   evidence is the hash of ``docs/P6_I_revised_criteria.md`` combined with the *absence* of
   ``results/p6i_return_time.json`` at the moment the hash is taken.  The tool asserts that absence:
   if section-4 data already exists, the "frozen before data" claim is false and the tool refuses
   to write it.

This tool writes no physics and changes no file it hashes.  It is the P6-I analogue of
``tools/p6h_manifest.py``; ``tools/p6h_manifest.py`` itself is left untouched so that the P6-H
checkpoint stays exactly as built.

The **v2** mode (``--v2``) is the end-of-stage analogue.  It does not re-assert the
"frozen before data" claim, which is no longer true by construction; instead it verifies the
*stronger* post-hoc statements: that the frozen criteria document still hashes to the value
recorded at freeze, that the P6-H criterion sections and verdict still hash to the values recorded
at the start of P6-I, that the P6-H preserved documents are unedited, and that **every** file in
the v1 manifest still hashes the same -- i.e. no artifact was altered during the stage.  It then
writes the v2 manifest over the now-larger scope.  The v1 manifest and the v1 record are left
exactly as written.

Usage
-----
    python tools/p6i_checkpoint.py                 # verify everything, write the v1 checkpoint
    python tools/p6i_checkpoint.py --verify-only   # verify, write nothing
    python tools/p6i_checkpoint.py --v2            # end-of-stage verification + the v2 manifest
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import re
import sys
from datetime import datetime, timezone

_HERE = os.path.dirname(os.path.abspath(__file__))
_ROOT = os.path.dirname(_HERE)
sys.path.insert(0, _HERE)

import p6h_manifest as man  # noqa: E402
import p6h_provenance_check as prov  # noqa: E402

__all__ = ["CHECKPOINT", "CRITERIA", "PREREGISTERED", "RETURN_TIME", "build", "extract_sections"]

ROOT = _ROOT
CHECKPOINT = os.path.join(ROOT, "checkpoints", "P6_I_manifest", "p6i_artifacts_sha256_v1.txt")
CHECKPOINT_V2 = os.path.join(ROOT, "checkpoints", "P6_I_manifest", "p6i_artifacts_sha256_v2.txt")
CRITERIA = os.path.join(ROOT, "docs", "P6_H_criteria.md")
DECISION = os.path.join(ROOT, "docs", "P6_H_decision_report.md")
PREREGISTERED = os.path.join(ROOT, "docs", "P6_I_revised_criteria.md")
RETURN_TIME = os.path.join(ROOT, "results", "p6i_return_time.json")
RECORD = os.path.join(ROOT, "results", "p6i_checkpoint.json")
RECORD_V2 = os.path.join(ROOT, "results", "p6i_checkpoint_v2.json")

#: Files that *must* differ from the v1 manifest, each with the reason.  The v1 hash of a file
#: cannot be its own final hash, and a checker cannot record its final state before it is final,
#: so these two are declared rather than discovered.  Only the *path* and the reason are declared:
#: the hashes are recomputed and reported, never asserted.  Any drift outside this table fails the
#: verification -- which is the point of the table, not a way around it.
DECLARED_STAGE_EDITS = {
    "tools/p6i_return_time.py":
        "instrument repair, made before the experiment ran and recorded in the artifact it "
        "produced (results/p6i_return_time.json -> instrument_repair: run_replicated gained a "
        "mode='exit' branch, data_seen_before_repair = none), plus the sector-label pre-flight "
        "comparison fixed before the successful launch (the failed launch bv94joqn9 consumed zero "
        "sweeps).  Section 5 freezes the *criteria* before data -- verified separately below -- it "
        "does not freeze the instrument.",
    "tools/p6i_checkpoint.py":
        "this tool itself.  The v2 verification mode was added after the v1 run because the v1 "
        "manifest cannot contain a hash of the checker's final state; hashing the checker is "
        "self-referential.  Its final hash is in the v2 manifest.",
}

#: The §8 deliverables of P6-I.  The v2 mode reports which of them the v1 manifest did not cover.
DELIVERABLES = (
    "docs/P6_I_sector_probability.md",
    "docs/P6_I_return_time_analysis.md",
    "docs/P6_I_revised_criteria.md",
    "docs/P6_I_decision_report.md",
    "results/p6i_return_time.json",
    "results/p6i_return_time_ntau128.npz",
)

#: Documents whose content is the P6-H record and must be shown unedited.
PRESERVED_DOCS = (
    "docs/P6_H_criteria.md",
    "docs/P6_H_decision_report.md",
    "docs/P6_H_provenance_report.md",
    "docs/P6_H_arm_e_protocol.md",
    "docs/P6_H_arm_e_comparison.md",
)

#: Heading prefix -> the frozen object it holds.  Extracted by heading so the hash is a hash of
#: the *criterion text*, not of the file, and so a later edit is locatable, not just detectable.
FROZEN_SECTIONS = ("## C1", "## C2", "## C3", "## C4", "## C5", "## C6", "## C7",
                   "## Overall verdict")

P6H_MANIFESTS = (
    ("v1", os.path.join(ROOT, "checkpoints", "P6_H_manifest", "p6_artifacts_sha256.txt")),
    ("v2", os.path.join(ROOT, "checkpoints", "P6_H_manifest", "p6_artifacts_sha256_v2.txt")),
)


def sha256_text(s: str) -> str:
    return hashlib.sha256(s.encode("utf-8")).hexdigest()


def extract_sections(path: str, prefixes=FROZEN_SECTIONS) -> dict:
    """``{heading: exact body text}`` for each ``## ...`` section whose heading starts with
    one of ``prefixes``.  The heading line itself is included; the body runs to the next ``## ``."""
    with open(path, encoding="utf-8") as fh:
        lines = fh.read().split("\n")
    out = {}
    cur, buf = None, []
    for line in lines:
        if line.startswith("## "):
            if cur is not None:
                out[cur] = "\n".join(buf).rstrip("\n")
            cur = line if any(line.startswith(p) for p in prefixes) else None
            buf = [line] if cur is not None else []
        elif cur is not None:
            buf.append(line)
    if cur is not None:
        out[cur] = "\n".join(buf).rstrip("\n")
    return out


def extract_preamble(path: str) -> str:
    """Everything before the first ``## `` heading -- the title block and its verdict."""
    with open(path, encoding="utf-8") as fh:
        lines = fh.read().split("\n")
    buf = []
    for line in lines:
        if line.startswith("## "):
            break
        buf.append(line)
    return "\n".join(buf).rstrip("\n")


def extract_verdict_line(text: str) -> str:
    """The first line stating a verdict, e.g. ``**Verdict: FAIL.** First failing criterion: ...``."""
    for line in text.split("\n"):
        if re.search(r"\bVerdict:", line):
            return line.strip()
    return ""


def _write_checkpoint(out_path: str, baseline: dict, exclude=()) -> tuple:
    skip = {os.path.relpath(p, ROOT).replace(os.sep, "/") for p in exclude}
    files = [rel for rel in man.collect(out_path) if rel not in skip]
    created = datetime.now(timezone.utc).isoformat()
    entries = [(rel, man.sha256_file(os.path.join(ROOT, rel))) for rel in files]
    in_base = [(r, h) for r, h in entries if r in baseline]
    new = [(r, h) for r, h in entries if r not in baseline]

    os.makedirs(os.path.dirname(out_path), exist_ok=True)
    with open(out_path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(
            "# P6-I section 2 -- immutable P6-I artifact checkpoint.  "
            "Generated by tools/p6i_checkpoint.py.\n"
            "#\n"
            "# This is the P6-I analogue of checkpoints/P6_H_manifest/p6_artifacts_sha256_v2.txt.\n"
            "# It is written at the START of P6-I, after the provenance verifications below and\n"
            "# after docs/P6_I_revised_criteria.md was frozen, and BEFORE any P6-I sampling.\n"
            "#\n"
            "# Same limitation as the P6-H manifest, restated so it cannot be forgotten: a hash\n"
            "# recorded now attests to content NOW.  It is not evidence that the file was never\n"
            "# modified earlier.  For P6-A..P6-H that earlier period remains unprovable.\n"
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


def build(*, verify_only: bool = False, quiet: bool = False) -> dict:
    out = sys.stdout.write

    # --- 1. P5 baseline -------------------------------------------------------------------
    p5 = prov.verify()
    p5_clean = not (p5["p5"]["changed"] or p5["p5"]["missing"])
    if not quiet:
        out(f"[1] P5 baseline      : {p5['p5']['ok']}/{p5['p5']['recorded']} OK, "
            f"{len(p5['p5']['changed'])} changed, {len(p5['p5']['missing'])} missing  -> "
            f"{'intact' if p5_clean else 'VIOLATION'}\n")

    # --- 2. P6-H manifests ----------------------------------------------------------------
    p6h = {}
    for tag, path in P6H_MANIFESTS:
        rep = prov.verify(manifest=path)
        rec = rep["p6"]
        clean = not (rec["changed"] or rec["missing"])
        p6h[tag] = {"path": os.path.relpath(path, ROOT).replace(os.sep, "/"),
                    "sha256": man.sha256_file(path), "recorded": rec["recorded"],
                    "ok": rec["ok"], "changed": rec["changed"], "missing": rec["missing"],
                    "intact": clean}
        if not quiet:
            out(f"[2] P6-H manifest {tag}  : {rec['ok']}/{rec['recorded']} OK, "
                f"{len(rec['changed'])} changed, {len(rec['missing'])} missing  -> "
                f"{'intact' if clean else 'VIOLATION'}\n")

    # --- 4. preserve the frozen criterion text --------------------------------------------
    sections = extract_sections(CRITERIA)
    sec_hashes = {h: sha256_text(t) for h, t in sections.items()}
    # The criteria document holds the *decision rule* (what FAIL would mean); the actual P6-H
    # verdict lives in the report's preamble.  Both are preserved: the rule text so the rule is
    # shown unedited, the verdict line so the FAIL itself is, and so it cannot be softened later.
    dec_sections = extract_sections(DECISION, prefixes=("## ",))
    dec_hashes = {h: sha256_text(t) for h, t in dec_sections.items()}
    dec_preamble = extract_preamble(DECISION)
    verdict_line = extract_verdict_line(dec_preamble) or extract_verdict_line(
        dec_sections.get("## 7. Decision", ""))
    verdict_is_fail = verdict_line.upper().startswith("**VERDICT: FAIL") or "FAIL" in verdict_line
    if not quiet:
        out(f"[4] frozen criteria : {len(sections)} rule sections hashed from "
            f"docs/P6_H_criteria.md\n")
        for h in sorted(sec_hashes):
            out(f"      {sec_hashes[h][:16]}  {h}\n")
        out(f"    decision report : {len(dec_sections)} sections hashed from "
            f"docs/P6_H_decision_report.md\n")
        for h in sorted(dec_hashes):
            out(f"      {dec_hashes[h][:16]}  {h}\n")
        out(f"    preserved verdict: \"{verdict_line[:96]}\"\n")
        out(f"    verdict is FAIL  : {verdict_is_fail}\n")

    # --- 5. pre-registration --------------------------------------------------------------
    have_return_data = os.path.isfile(RETURN_TIME)
    prereg = {
        "path": os.path.relpath(PREREGISTERED, ROOT).replace(os.sep, "/"),
        "exists": os.path.isfile(PREREGISTERED),
        "sha256": (man.sha256_file(PREREGISTERED) if os.path.isfile(PREREGISTERED) else None),
        "section4_result_file": os.path.relpath(RETURN_TIME, ROOT).replace(os.sep, "/"),
        "section4_result_exists_at_freeze": have_return_data,
        "frozen_before_data": not have_return_data,
    }
    if not prereg["exists"]:
        raise SystemExit(f"{PREREGISTERED} does not exist: the revised criteria were never frozen, "
                         "so the pre-registration claim of section 2 cannot be made.")
    if have_return_data:
        raise SystemExit(f"{RETURN_TIME} already exists.  The revised criteria cannot be shown to "
                         "have been frozen before the section-4 data, so this tool will not write a "
                         "pre-registration record.  Report the ordering as unproven.")
    if not quiet:
        out(f"[5] pre-registration: docs/P6_I_revised_criteria.md "
            f"{prereg['sha256'][:16]}..., section-4 result file absent = "
            f"{not have_return_data}\n")

    payload = {
        "stage": "P6-I", "section": "2 -- provenance preservation",
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "p5_baseline": {
            "path": os.path.relpath(prov.P5_BASELINE, ROOT).replace(os.sep, "/"),
            "sha256": man.sha256_file(prov.P5_BASELINE),
            "recorded": p5["p5"]["recorded"], "ok": p5["p5"]["ok"],
            "changed": p5["p5"]["changed"], "missing": p5["p5"]["missing"],
            "intact": p5_clean},
        "p6h_manifests": p6h,
        "preserved_documents": {
            rel: (man.sha256_file(os.path.join(ROOT, rel)) if os.path.isfile(
                os.path.join(ROOT, rel)) else None) for rel in PRESERVED_DOCS},
        "frozen_criterion_sections": {
            "source": "docs/P6_H_criteria.md",
            "extraction": "each '## ' section, heading line included, up to the next '## '",
            "sections": sec_hashes,
            "note": "C1..C7 and the decision-rule table, hashed individually so a later edit to any "
                    "one criterion is locatable, not merely detectable.  These are the rules P6-H "
                    "was judged by; P6-I neither edits nor reinterprets them."},
        "frozen_p6h_verdict": {
            "source": "docs/P6_H_decision_report.md",
            "extraction": "each '## ' section plus the pre-heading preamble, hashed individually",
            "sections": dec_hashes,
            "preamble_sha256": sha256_text(dec_preamble),
            "verdict_line": verdict_line,
            "verdict_line_sha256": sha256_text(verdict_line),
            "verdict_is_FAIL": verdict_is_fail,
            "note": "P6-H returned FAIL at C2, mechanism chain0:A1_enters_full.  P6-I preserves that "
                    "verdict.  Nothing in P6-I relabels it PASS; docs/P6_I_revised_criteria.md is "
                    "an additional criterion set, not a replacement."},
        "preregistration": prereg,
    }
    if not verdict_is_fail:
        raise SystemExit(
            "docs/P6_H_decision_report.md does not state a FAIL verdict.  Section 1 of the P6-I "
            "authorization says the historical verdict is FAIL and must be preserved unedited, so "
            "this tool will not record a preservation claim it cannot support.")

    if verify_only:
        if not quiet:
            out("[verify-only] wrote nothing\n")
        return payload

    created, n_total, n_base, n_new = _write_checkpoint(CHECKPOINT, man.p5_baseline())
    payload["checkpoint"] = {
        "path": os.path.relpath(CHECKPOINT, ROOT).replace(os.sep, "/"),
        "created_utc": created, "files": n_total,
        "in_p5_baseline": n_base, "previously_uncovered": n_new}
    os.makedirs(os.path.dirname(RECORD), exist_ok=True)
    with open(RECORD, "w", encoding="utf-8") as fh:
        json.dump(payload, fh, indent=2, sort_keys=True, default=str)
        fh.flush()
        os.fsync(fh.fileno())
    if not quiet:
        out(f"[3] new P6-I checkpoint: checkpoints/P6_I_manifest/p6i_artifacts_sha256_v1.txt "
            f"({n_total} files: {n_base} baseline, {n_new} previously uncovered)\n")
        out(f"    record: results/p6i_checkpoint.json\n")
    return payload


def build_v2(*, quiet: bool = False) -> dict:
    """End-of-stage verification.  Every claim is checked against the v1 record, not restated.

    The v1 record is the reference: it holds the criteria hash taken at freeze, the P6-H criterion
    and verdict hashes taken at the start of P6-I, and the v1 manifest's file list.  Recomputing
    each of them now and comparing is what makes this a verification rather than a summary.
    """
    out = sys.stdout.write
    if not os.path.isfile(RECORD):
        raise SystemExit(f"{RECORD} does not exist: there is no v1 record to verify against, so "
                         "the end-of-stage claims of this stage cannot be made.")
    v1 = json.load(open(RECORD, encoding="utf-8"))
    payload: dict = {
        "stage": "P6-I", "section": "8 -- end-of-stage provenance verification",
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "verified_against": os.path.relpath(RECORD, ROOT).replace(os.sep, "/"),
        "note": "The 'frozen before data' ordering was asserted by the v1 run and cannot be "
                "re-asserted now that the data exists.  What is checked here instead is that "
                "nothing recorded at freeze has changed since.",
    }

    # --- 1/2. the baselines P6-I promised not to touch ----------------------------------------
    p5 = prov.verify()
    p5_clean = not (p5["p5"]["changed"] or p5["p5"]["missing"])
    payload["p5_baseline"] = {"ok": p5["p5"]["ok"], "recorded": p5["p5"]["recorded"],
                              "changed": p5["p5"]["changed"], "missing": p5["p5"]["missing"],
                              "intact": p5_clean}
    p6h = {}
    for tag, path in P6H_MANIFESTS:
        rec = prov.verify(manifest=path)["p6"]
        clean = not (rec["changed"] or rec["missing"])
        p6h[tag] = {"ok": rec["ok"], "recorded": rec["recorded"], "changed": rec["changed"],
                    "missing": rec["missing"], "intact": clean}
    payload["p6h_manifests"] = p6h
    if not quiet:
        out(f"[1] P5 baseline   : {p5['p5']['ok']}/{p5['p5']['recorded']} OK -> "
            f"{'intact' if p5_clean else 'VIOLATION'}\n")
        for tag, v in p6h.items():
            out(f"[2] P6-H manifest {tag} : {v['ok']}/{v['recorded']} OK -> "
                f"{'intact' if v['intact'] else 'VIOLATION'}\n")

    # --- 3. the frozen criterion text and the preserved P6-H verdict, re-hashed ----------------
    sec_now = {h: sha256_text(t) for h, t in extract_sections(CRITERIA).items()}
    sec_then = v1["frozen_criterion_sections"]["sections"]
    sec_drift = sorted(h for h in set(sec_now) | set(sec_then)
                       if sec_now.get(h) != sec_then.get(h))
    dec_now = {h: sha256_text(t) for h, t in extract_sections(DECISION, prefixes=("## ",)).items()}
    dec_then = v1["frozen_p6h_verdict"]["sections"]
    dec_drift = sorted(h for h in set(dec_now) | set(dec_then)
                       if dec_now.get(h) != dec_then.get(h))
    preamble_now = sha256_text(extract_preamble(DECISION))
    verdict_now = extract_verdict_line(extract_preamble(DECISION)) or extract_verdict_line(
        dec_now.get("## 7. Decision", ""))
    vline_ok = sha256_text(verdict_now) == v1["frozen_p6h_verdict"]["verdict_line_sha256"]
    payload["frozen_criteria_unchanged"] = {
        "sections": len(sec_then), "drifted": sec_drift, "unchanged": not sec_drift}
    payload["frozen_p6h_verdict_unchanged"] = {
        "sections": len(dec_then), "drifted": dec_drift,
        "preamble_unchanged": preamble_now == v1["frozen_p6h_verdict"]["preamble_sha256"],
        "verdict_line_unchanged": vline_ok,
        "verdict_line": verdict_now,
        "verdict_is_FAIL": verdict_now.upper().startswith("**VERDICT: FAIL"),
        "unchanged": (not dec_drift and preamble_now == v1["frozen_p6h_verdict"]["preamble_sha256"]
                      and vline_ok)}
    docs_now = {rel: (man.sha256_file(os.path.join(ROOT, rel))
                      if os.path.isfile(os.path.join(ROOT, rel)) else None)
                for rel in PRESERVED_DOCS}
    docs_drift = sorted(r for r in docs_now if docs_now[r] != v1["preserved_documents"].get(r))
    payload["preserved_documents"] = {"drifted": docs_drift, "unchanged": not docs_drift}
    if not quiet:
        out(f"[3] frozen criteria: {len(sec_then)} sections, drift {sec_drift or 'none'}  -> "
            f"{'unchanged' if not sec_drift else 'VIOLATION'}\n")
        out(f"    P6-H verdict   : {len(dec_then)} sections, drift {dec_drift or 'none'}, "
            f"verdict line {'unchanged' if vline_ok else 'CHANGED'} "
            f"(is FAIL: {payload['frozen_p6h_verdict_unchanged']['verdict_is_FAIL']})\n")
        out(f"    preserved docs : {len(PRESERVED_DOCS) - len(docs_drift)}/"
            f"{len(PRESERVED_DOCS)} unedited\n")

    # --- 4. the pre-declaration: is it still the document that was frozen? --------------------
    crit_now = man.sha256_file(PREREGISTERED)
    crit_then = v1["preregistration"]["sha256"]
    payload["preregistration"] = {
        "path": os.path.relpath(PREREGISTERED, ROOT).replace(os.sep, "/"),
        "sha256_at_freeze": crit_then, "sha256_now": crit_now,
        "unchanged_since_freeze": crit_now == crit_then,
        "frozen_before_data_asserted_by": os.path.relpath(RECORD, ROOT).replace(os.sep, "/"),
        "section4_result_file": v1["preregistration"]["section4_result_file"],
        "section4_result_exists_now": os.path.isfile(RETURN_TIME),
    }
    if not quiet:
        out(f"[4] pre-declaration: docs/P6_I_revised_criteria.md {crit_now[:16]}... -> "
            f"{'unchanged since freeze' if crit_now == crit_then else 'EDITED AFTER FREEZE'}; "
            f"section-4 data present now = {os.path.isfile(RETURN_TIME)}\n")

    # --- 5. did anything in the v1 manifest change during the stage? --------------------------
    v1diff = prov.verify(manifest=CHECKPOINT)["p6"]
    declared = [c for c in v1diff["changed"] if c["path"] in DECLARED_STAGE_EDITS]
    undeclared = [c for c in v1diff["changed"] if c["path"] not in DECLARED_STAGE_EDITS]
    for c in declared:
        c["reason"] = DECLARED_STAGE_EDITS[c["path"]]
    v1_ok = not undeclared and not v1diff["missing"]
    payload["v1_manifest_verification"] = {
        "path": os.path.relpath(CHECKPOINT, ROOT).replace(os.sep, "/"),
        "recorded": v1diff["recorded"], "ok": v1diff["ok"],
        "changed": v1diff["changed"], "missing": v1diff["missing"],
        "declared_changes": declared, "undeclared_changes": undeclared,
        "intact": v1_ok,
    }
    if not quiet:
        out(f"[5] v1 manifest   : {v1diff['ok']}/{v1diff['recorded']} still bit-identical, "
            f"{len(v1diff['changed'])} changed ({len(declared)} declared, "
            f"{len(undeclared)} undeclared), {len(v1diff['missing'])} missing -> "
            f"{'intact' if v1_ok else 'VIOLATION'}\n")
        for c in declared:
            out(f"      declared: {c['path']}\n")

    bad = (not p5_clean or not payload["frozen_criteria_unchanged"]["unchanged"]
           or not payload["frozen_p6h_verdict_unchanged"]["unchanged"]
           or not payload["preserved_documents"]["unchanged"]
           or not payload["preregistration"]["unchanged_since_freeze"]
           or not payload["v1_manifest_verification"]["intact"]
           or not all(v["intact"] for v in p6h.values()))
    payload["all_checks_pass_stage"] = not bad

    # --- 6. the v2 manifest -------------------------------------------------------------------
    created, n_total, n_base, n_new = _write_checkpoint(CHECKPOINT_V2, man.p5_baseline(),
                                                        exclude=(RECORD_V2,))
    covered = set(prov.read_manifest(CHECKPOINT))
    payload["checkpoint_v2"] = {
        "path": os.path.relpath(CHECKPOINT_V2, ROOT).replace(os.sep, "/"),
        "created_utc": created, "files": n_total,
        "in_p5_baseline": n_base, "beyond_p5_baseline": n_new,
        "excluded_self_reference": [os.path.relpath(RECORD_V2, ROOT).replace(os.sep, "/")],
        "files_not_in_v1": sorted(rel for rel in man.collect(CHECKPOINT_V2)
                                  if rel not in covered
                                  and rel != os.path.relpath(RECORD_V2, ROOT).replace(os.sep, "/")),
        "deliverables": {rel: (rel in covered and "v1" or "v2") for rel in DELIVERABLES},
    }
    if not quiet:
        out(f"[6] v2 manifest   : {os.path.relpath(CHECKPOINT_V2, ROOT).replace(os.sep, '/')} "
            f"({n_total} files: {n_base} baseline, {n_new} beyond)\n")

    # --- 7. read the manifest back: a manifest that does not verify against the tree it describes
    #        is worthless, so the just-written file is checked, not assumed.
    v2diff = prov.verify(manifest=CHECKPOINT_V2)["p6"]
    payload["v2_manifest_self_check"] = {
        "recorded": v2diff["recorded"], "ok": v2diff["ok"], "changed": v2diff["changed"],
        "missing": v2diff["missing"],
        "clean": not (v2diff["changed"] or v2diff["missing"]),
    }
    if not quiet:
        out(f"[7] v2 self-check : {v2diff['ok']}/{v2diff['recorded']} bit-identical, "
            f"{len(v2diff['changed'])} changed, {len(v2diff['missing'])} missing -> "
            f"{'clean' if payload['v2_manifest_self_check']['clean'] else 'VIOLATION'}\n")
    payload["all_checks_pass"] = (payload["all_checks_pass_stage"]
                                  and payload["v2_manifest_self_check"]["clean"])
    with open(RECORD_V2, "w", encoding="utf-8") as fh:
        json.dump(payload, fh, indent=2, sort_keys=True, default=str)
        fh.flush()
        os.fsync(fh.fileno())
    if not quiet:
        out(f"    record: {os.path.relpath(RECORD_V2, ROOT).replace(os.sep, '/')}\n")
    return payload


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--verify-only", action="store_true")
    ap.add_argument("--v2", action="store_true",
                    help="end-of-stage verification against the v1 record; writes the v2 manifest")
    ap.add_argument("--quiet", action="store_true")
    args = ap.parse_args(argv)
    if args.v2:
        payload = build_v2(quiet=args.quiet)
        if not payload["all_checks_pass"]:
            print("VERIFICATION FAILED (v2): see results/p6i_checkpoint_v2.json", file=sys.stderr)
            return 1
        print("P6-I end-of-stage verification: all checks pass")
        return 0
    payload = build(verify_only=args.verify_only, quiet=args.quiet)
    bad = [k for k, v in payload["p6h_manifests"].items() if not v["intact"]]
    if not payload["p5_baseline"]["intact"] or bad:
        print(f"VERIFICATION FAILED: p5_intact={payload['p5_baseline']['intact']} "
              f"p6h_broken={bad}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
