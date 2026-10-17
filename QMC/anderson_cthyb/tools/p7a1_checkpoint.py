"""P7-A1 -- freeze the source tree, certify the accepted solver unchanged, cut the stage checkpoint.

Authorization, section 2, verbatim::

    Before modifying code: 1. Verify the P5 baseline. 2. Verify all accepted P6 and P7-A0
    manifests. 3. Freeze the current source tree. 4. Create a separate implementation branch or
    versioned module. 5. Preserve the finite-bath lattice solver unchanged. 6. Record the exact
    P7-A0 design and acceptance-ratio derivations.

and gate **G6**, "existing finite-bath solver remains unchanged", and gate **G8**, "complete
provenance and reproducibility".

What this tool adds beyond P7-A0's, and why each addition exists
----------------------------------------------------------------
P7-A0's checkpoint had a *negative* structural claim: "no sampling artifact exists".  P7-A1 is the
first stage since P5 that is authorized to sample, so the structural claim **inverts**.  Its mirror
is :func:`sampling_postflight`, and the inversion is not cosmetic -- an absence check that is not
inverted becomes an absence check that silently passes a stage which never ran.

Three instruments are specific to this stage:

1. :func:`no_accepted_src_module_modified` -- the **backward half** of authorization V10.  V10's test
   module carries a *forward* lock on the accepted solver's output (a recorded digest) and says so
   honestly: a digest computed after an edit cannot see the edit.  This function is the other
   direction -- every ``src/*.py`` file the P7-A0 manifest hashed is re-hashed **now** and compared
   against that manifest's own record, which was cut *before* any P7-A1 code existed.  A file that
   changed since is reported by name.  ``src/continuum.py`` is expected to be *new* rather than
   changed, and the two cases are reported separately because they mean different things.
2. :func:`sampling_postflight` -- the positive existence claim, with the section 8 budget read back
   from the smoke payload rather than believed from the document that quotes it.
3. :func:`freeze_deliverables` -- the five section-9 documents, hashed whole and per section, with
   presence assertions on the claims they make.  A freeze of text that is not there is worthless.

The honest limitation, restated because it is the same one every manifest in this repository carries
--------------------------------------------------------------------------------------------
A hash recorded now attests to content now.  :func:`no_accepted_src_module_modified` is stronger than
that *only because* the P7-A0 manifest was cut first, at a recorded instant, by a different stage.
For files created during P7-A1 the manifest is a forward lock and nothing more.

Usage
-----
    python tools/p7a1_checkpoint.py            # verify priors, freeze, cut the checkpoint
    python tools/p7a1_checkpoint.py --verify   # re-verify an existing checkpoint without rewriting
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
import p7a0_checkpoint as p7a0  # noqa: E402

__all__ = ["build", "verify", "verify_priors", "freeze_deliverables", "sampling_postflight",
           "no_accepted_src_module_modified", "DELIVERABLES"]

ROOT = _ROOT
MANIFEST_DIR = os.path.join(ROOT, "checkpoints", "P7_A1_manifest")
CHECKPOINT = os.path.join(MANIFEST_DIR, "p7a1_artifacts_sha256_v1.txt")
RECORD = os.path.join(ROOT, "results", "p7a1_checkpoint.json")
P5_BASELINE = p7a0.P5_BASELINE
P7A0_MANIFEST = p7a0.CHECKPOINT

#: This stage's five section-9 deliverables plus the files that carry its numbers.  The documents
#: are the authorization's own list, one per section of the request.
DELIVERABLES = (
    "docs/P7_A1_implementation_report.md",         # section 9
    "docs/P7_A1_detailed_balance_validation.md",   # section 9, gates G3/G4
    "docs/P7_A1_kernel_validation.md",             # section 9, gate G1
    "docs/P7_A1_smoke_test.md",                    # section 9, section 7
    "docs/P7_A1_decision_report.md",               # section 9 / 10 / 11
    "config/p7a1_smoke.json",
    "tools/p7a1_kernel_validation.py",
    "tools/p7a1_balance.py",
    "tools/p7a1_regression.py",
    "tools/p7a1_smoke.py",
    "results/p7a1_kernel_validation.json",
    "results/p7a1_detailed_balance.json",
    "results/p7a1_smoke.json",
    "results/p7a1_smoke_chains.npz",
    "results/p7a1_regression_tests.txt",
)

#: Every accepted manifest before P7-A1, in order.  P7-A0's own manifest comes last: it is the
#: artifact ``no_accepted_src_module_modified`` measures the accepted solver against, and therefore
#: the one this stage's central preservation claim rests on.
PRIOR_MANIFESTS = tuple(p7a0.PRIOR_MANIFESTS) + (("p7a0_v1", P7A0_MANIFEST),)

#: Earlier stages' declared edits, carried forward BY IMPORT.  Without this, P7-A0's own recorded
#: tool edit would reappear here as a fresh, unexplained violation.
PRIOR_DECLARED_EDITS = dict(p7a0.PRIOR_DECLARED_EDITS)
PRIOR_DECLARED_EDITS["p7a0_v1"] = p7a0.DECLARED_STAGE_EDITS
SUCCESSOR_ARTIFACTS = dict(p7a0.SUCCESSOR_ARTIFACTS)

#: The **only** ``src/`` file P7-A1 is allowed to add.  Explicit rather than inferred: the point of
#: naming it is that a *second* new module under ``src/`` becomes a violation this checkpoint
#: reports, rather than a slightly longer list nobody reads.
DECLARED_NEW_SRC = ("src/continuum.py",)

#: Files the authorization requires to be unchanged, beyond the whole of ``src/``.  The finite-bath
#: solver's own reference implementation and the accepted measure instrument are the two that a
#: well-meaning "fix" during P7-A1 would most plausibly touch.
PRESERVED_UNCHANGED = (
    "tools/p3_reference.py",
    "tests/test_lattice_measure_convention.py",
    "docs/P7_A0_decision_report.md",
    "docs/P7_A0_validation_plan.md",
    "checkpoints/P7_A0_manifest/p7a0_artifacts_sha256_v1.txt",
)

#: (document, heading prefixes, what the freeze is for).
FROZEN_TEXT = (
    ("docs/P7_A1_implementation_report.md", ("## ", "### "),
     "deliverable 1: the module surface, the formulas implemented, and the V-numbering "
     "reconciliation between the authorization's section 6 and the P7-A0 plan's section 2.  It is "
     "the map a reader needs before any other P7-A1 document makes sense, and it is frozen so that "
     "the map cannot be redrawn after the campaign it describes."),
    ("docs/P7_A1_kernel_validation.md", ("## ", "### "),
     "deliverable 3 / gate G1: the continuous-bath kernel against two independent references, with "
     "the reference itself graded before it is used."),
    ("docs/P7_A1_detailed_balance_validation.md", ("## ", "### "),
     "deliverable 2 / gates G3, G4, G5: the enumerated proposal kernels, the Metropolis-Hastings "
     "acceptance as implemented, stationarity and pairwise balance, and the move reversibility."),
    ("docs/P7_A1_smoke_test.md", ("## ", "### "),
     "deliverable 4 / gate G7: the section 7 smoke test, its preconditions, its raw chain records, "
     "and -- stated in the document itself -- what it does and does not establish."),
    ("docs/P7_A1_decision_report.md", ("## ", "### "),
     "deliverable 5: the gate-by-gate verdicts, the eight decision-gate answers and the AGENTS.md "
     "end-of-stage report.  Frozen with its verdict so that the verdict cannot be edited without "
     "the edit being visible."),
)

#: Substrings that must be present before a freeze is recorded.  Each is a claim this stage makes,
#: checked in the document that makes it.
REQUIRED_SUBSTRINGS = (
    ("docs/P7_A1_implementation_report.md", "# P7-A1"),
    ("docs/P7_A1_implementation_report.md", "V-numbering"),
    ("docs/P7_A1_implementation_report.md", "no finite-bath orbital discretisation"),
    ("docs/P7_A1_kernel_validation.md", "# P7-A1"),
    ("docs/P7_A1_kernel_validation.md", "G1f_external_reference"),
    ("docs/P7_A1_kernel_validation.md", "BLOCKED"),
    ("docs/P7_A1_detailed_balance_validation.md", "# P7-A1"),
    ("docs/P7_A1_detailed_balance_validation.md", "h**(2k)"),
    ("docs/P7_A1_detailed_balance_validation.md", "M4"),
    ("docs/P7_A1_smoke_test.md", "# P7-A1"),
    ("docs/P7_A1_smoke_test.md", "not production certification"),
    ("docs/P7_A1_decision_report.md", "# P7-A1"),
    ("docs/P7_A1_decision_report.md", "The P7-A0 V9 interacting continuum reference remains"),
    ("docs/P7_A1_decision_report.md", "STOP"),
)

#: Pins this stage reads its own conclusions through: the solver interfaces it did not modify, the
#: design documents it had to satisfy, and the reference it preserves.
PINS = (
    ("p7a1_implementation", "docs/P7_A1_implementation_report.md"),
    ("p7a1_kernel", "docs/P7_A1_kernel_validation.md"),
    ("p7a1_balance", "docs/P7_A1_detailed_balance_validation.md"),
    ("p7a1_smoke_doc", "docs/P7_A1_smoke_test.md"),
    ("p7a1_decision", "docs/P7_A1_decision_report.md"),
    ("continuum_module", "src/continuum.py"),
    ("kernel_tool", "tools/p7a1_kernel_validation.py"),
    ("kernel_results", "results/p7a1_kernel_validation.json"),
    ("balance_tool", "tools/p7a1_balance.py"),
    ("balance_results", "results/p7a1_detailed_balance.json"),
    ("smoke_tool", "tools/p7a1_smoke.py"),
    ("smoke_config", "config/p7a1_smoke.json"),
    ("smoke_results", "results/p7a1_smoke.json"),
    ("smoke_chains", "results/p7a1_smoke_chains.npz"),
    ("regression_log", "results/p7a1_regression_tests.txt"),
    ("checkpoint_tool", "tools/p7a1_checkpoint.py"),
    ("p7a0_validation_plan", "docs/P7_A0_validation_plan.md"),
    ("p7a0_manifest", "checkpoints/P7_A0_manifest/p7a0_artifacts_sha256_v1.txt"),
    ("p5_baseline", "checkpoints/P6_baseline/p5_baseline_sha256.txt"),
    ("measure_instrument", "tests/test_lattice_measure_convention.py"),
    ("finite_bath_reference", "tools/p3_reference.py"),
)

#: Files whose development history is declared, with the reason.  Hashes are recomputed and
#: reported, never declared.
DECLARED_STAGE_EDITS = {
    "tools/p7a1_checkpoint.py":
        "this tool itself: written once, content fixed before the manifest is cut, so it CAN be "
        "hashed by its own manifest.  Declared so that a later edit is visible as drift.",
}

#: Results-tree names P7-A1 is allowed to have created.  Anything else beginning ``p7a1_`` is an
#: unexplained artifact -- which for *this* stage most plausibly means an unreported run.
ALLOWED_RESULTS = ("p7a1_kernel_validation.json", "p7a1_detailed_balance.json", "p7a1_smoke.json",
                   "p7a1_smoke_chains.npz", "p7a1_regression_tests.txt", "p7a1_checkpoint.json",
                   "p7a1_run_ledger.json")
RUN_LEDGER = "results/p7a1_run_ledger.json"


# ---------------------------------------------------------------------------------------
def no_accepted_src_module_modified(quiet: bool = True) -> dict:
    """Every ``src/`` module the P7-A0 manifest hashed must still hash to the same value.

    The instrument P7-A0 could not have: it needed a *later* stage to make the comparison.
    ``src/continuum.py`` is expected to be new -- it is the P7-A1 layer itself -- and new files are
    separated from changed ones because a new module cannot have altered the accepted solver's
    behaviour, whereas a changed one can.
    """
    recorded = prov.read_manifest(P7A0_MANIFEST)
    accepted = {rel: h for rel, h in recorded.items() if rel.startswith("src/")}
    now = {}
    for rel in sorted(accepted):
        p = os.path.join(ROOT, rel)
        now[rel] = man.sha256_file(p) if os.path.isfile(p) else None

    changed = sorted(rel for rel in accepted if now[rel] is not None and now[rel] != accepted[rel])
    missing = sorted(rel for rel in accepted if now[rel] is None)
    unchanged = sorted(rel for rel in accepted if now[rel] == accepted[rel])

    on_disk = sorted(os.path.relpath(p, ROOT).replace(os.sep, "/")
                     for p in (os.path.join(ROOT, "src", f)
                               for f in os.listdir(os.path.join(ROOT, "src")) if f.endswith(".py")))
    new_files = sorted(set(on_disk) - set(accepted))
    undeclared_new = sorted(set(new_files) - set(DECLARED_NEW_SRC))

    out = {
        "manifest_used": os.path.relpath(P7A0_MANIFEST, ROOT).replace(os.sep, "/"),
        "n_accepted_src_modules": len(accepted),
        "n_unchanged": len(unchanged),
        "unchanged": unchanged,
        "changed": changed,
        "missing_from_disk": missing,
        "new_src_files": new_files,
        "declared_new_src_files": list(DECLARED_NEW_SRC),
        "undeclared_new_src_files": undeclared_new,
        "accepted_solver_preserved": bool(not changed and not missing and not undeclared_new),
        "why": ("Authorization section 2.5 and gate G6.  The P7-A0 manifest was cut before any "
                "P7-A1 code existed, so comparing against it is a *backward* check in a way that a "
                "digest recorded at the end of this stage could never be: a hash taken now cannot "
                "see an edit that happened between the two instants, but a hash taken then can."),
    }
    if not quiet:
        print(f"    accepted src/: {len(unchanged)}/{len(accepted)} byte-identical to the P7-A0 "
              f"manifest, {len(changed)} changed, {len(missing)} missing, "
              f"{len(new_files)} new ({len(undeclared_new)} undeclared) -> "
              f"{'PRESERVED' if out['accepted_solver_preserved'] else 'MODIFIED'}")
    return out


# ---------------------------------------------------------------------------------------
def sampling_postflight(quiet: bool = True) -> dict:
    """The mirror of P7-A0's pre-flight: this stage's sampling artifacts must **exist**.

    Authorization sections 7 and 8.  Two independent checks, because they fail differently:

    * the **filesystem** -- the smoke payload and its raw chain file are on disk, and no *stray*
      ``p7a1_`` result file exists that the documents do not account for;
    * the **payload's own accounting** -- the smoke report states its gate verdicts, its aggregate
      sampler wall clock and its worker count, and each is read back here and compared against the
      section 8 caps rather than believed from the prose that quotes it.

    A ``decision`` of anything other than ``PASS`` is reported, not raised: a failed gate is a
    finding this stage must record, and a checkpoint that refused to record a failure would be
    worse than one that records nothing.
    """
    res = os.path.join(ROOT, "results")
    present = sorted(f for f in os.listdir(res) if f.startswith("p7a1_"))
    stray = [f for f in present if f not in ALLOWED_RESULTS]

    smoke_path = os.path.join(ROOT, "results", "p7a1_smoke.json")
    smoke = json.load(open(smoke_path, encoding="utf-8")) if os.path.isfile(smoke_path) else {}
    gates = smoke.get("gates") or {}
    failed = sorted(k for k, v in gates.items() if not v.get("pass"))

    chains_rel = smoke.get("raw_measurements_file", "results/p7a1_smoke_chains.npz")
    chains_path = os.path.join(ROOT, chains_rel)
    cfg_limits = {}
    cfg_path = os.path.join(ROOT, "config", "p7a1_smoke.json")
    if os.path.isfile(cfg_path):
        cfg_limits = json.load(open(cfg_path, encoding="utf-8")).get("limits", {})

    wall = smoke.get("aggregate_sampler_wall_seconds")
    workers = smoke.get("concurrent_workers")
    budget = cfg_limits.get("max_aggregate_sampler_wall_seconds")
    max_workers = cfg_limits.get("max_workers")

    out = {
        "result_files_present": present,
        "stray_p7a1_results_files": stray,
        "smoke_payload": {
            "path": "results/p7a1_smoke.json",
            "present": bool(smoke),
            "decision": smoke.get("decision"),
            "all_gates_pass": smoke.get("all_gates_pass"),
            "failed_gates": failed,
            "n_gates": len(gates),
            "n_chains": len(smoke.get("chains") or []),
            "seeds": smoke.get("seeds"),
            "preconditions_passed": (smoke.get("preconditions") or {}).get("pass"),
            "preconditions_skipped": bool((smoke.get("preconditions") or {}).get("skipped")),
            "raw_measurements_n": smoke.get("raw_measurements_n"),
        },
        "raw_chains_file": {
            "path": chains_rel, "present": os.path.isfile(chains_path),
            "bytes": os.path.getsize(chains_path) if os.path.isfile(chains_path) else None,
        },
        "section_8_limits": {
            "aggregate_sampler_wall_seconds": wall,
            "budget_seconds": budget,
            "within_budget": (wall is not None and budget is not None and wall <= budget),
            "concurrent_workers": workers,
            "max_workers": max_workers,
            "within_worker_cap": (workers is not None and max_workers is not None
                                  and workers <= max_workers),
        },
        "why": ("Authorization section 7 authorizes sampling at one parameter point and section 8 "
                "caps it; P7-A0's checkpoint asserted the absence of sampling artifacts and this "
                "one must assert their presence, or a stage that never ran would pass it.  The "
                "budget is read back from the payload rather than from the document that quotes "
                "it, for the same reason the section 8 caps are gates rather than notes."),
    }
    out["sampling_occurred_and_is_accounted_for"] = bool(
        out["smoke_payload"]["present"] and out["raw_chains_file"]["present"]
        and not stray and out["section_8_limits"]["within_budget"]
        and out["section_8_limits"]["within_worker_cap"])
    if not quiet:
        sp = out["smoke_payload"]
        print(f"    post-flight: smoke payload {'present' if sp['present'] else 'ABSENT'}, "
              f"decision {sp['decision']!r}, {len(sp['failed_gates'])} failed gate(s), "
              f"raw chains {'present' if out['raw_chains_file']['present'] else 'ABSENT'}, "
              f"{len(stray)} stray result file(s), wall {wall} s of {budget} s -> "
              f"{'ACCOUNTED FOR' if out['sampling_occurred_and_is_accounted_for'] else 'INCOMPLETE'}")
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
    frozen, missing, absent = {}, [], []
    for rel, prefixes, why in FROZEN_TEXT:
        path = os.path.join(ROOT, rel)
        if not os.path.isfile(path):
            absent.append(rel)
            continue
        text = open(path, encoding="utf-8").read()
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
    return {"n_deliverables": len(DELIVERABLES), "absent": absent,
            "all_present": not absent}


def _write_manifest(out_path: str, baseline: set, title: str, chains_sampled: int,
                    exclude=()) -> tuple:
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
            f"# P7-A1 -- {title}\n"
            "# Generated by tools/p7a1_checkpoint.py.\n"
            "#\n"
            "# Same limitation as every earlier manifest, restated so it cannot be forgotten: a hash\n"
            "# recorded now attests to content NOW.  It is not evidence that the file was never\n"
            "# modified earlier.  For files created during P7-A1 this manifest is a forward lock and\n"
            "# nothing more.\n"
            "#\n"
            "# One claim below IS a backward lock, and it is the only one in the repository that is:\n"
            "# every src/*.py entry the P7-A0 manifest recorded is re-verified against THAT manifest,\n"
            "# which was cut before any P7-A1 code existed.  See no_accepted_src_module_modified().\n"
            "#\n"
            "# This manifest exists because the P5 baseline checker cannot see files added after the\n"
            "# P5 baseline.  Five generations of artifacts have now fallen in that blind spot.  This\n"
            "# is the coverage for P7-A1.\n"
            "#\n"
            "# FORMAT:  <sha256>  <relpath>\n"
            f"# Generated: {created}\n"
            f"# Files: {len(entries)} total ({len(in_base)} already in the P5 baseline, "
            f"{len(new)} previously uncovered)\n"
            f"# Chains sampled by this stage at creation: {chains_sampled}\n"
            f"# Model changes to accepted src/ modules by this stage: 0 "
            f"({len(DECLARED_NEW_SRC)} declared new module)\n"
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


def _payload(priors: dict, frozen: dict, missing: list, absent: list, src: dict,
             post: dict) -> dict:
    return {
        "stage": "P7-A1",
        "section": ("sections 2 and 9 -- preserve the accepted solver, implement and validate a "
                    "continuous-bath continuous-time CT-HYB solver, run the section 7 smoke test, "
                    "produce the five deliverables, cut the stage checkpoint"),
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "sampling_performed_by_this_stage": True,
        "note": (
            "P7-A1 implements the continuous-bath, continuous-time CT-HYB solver the P7-A0 design "
            "specified, validates it against independently implemented references, and runs the "
            "authorization's section 7 smoke test at one parameter point.  The smoke test is "
            "explicitly NOT production certification.  No accepted P5/P6/P7-A0 artifact was "
            "modified.  The finite-bath lattice solver is byte-identical to the P7-A0 manifest's "
            "record, which is a backward check rather than a forward lock."
        ),
        "authorization_constraints": {
            "p7a2_independent_physical_benchmark_campaign": "NOT AUTHORIZED",
            "p7b_two_dimensional_pilot": "NOT AUTHORIZED",
            "p7c_production_phase_map_scan": "NOT AUTHORIZED",
            "unrestricted_parameter_sweep": "NOT AUTHORIZED",
            "kondo_spectral_function_or_susceptibility_campaign": "NOT AUTHORIZED",
            "parameter_scan_in_the_smoke_test": "FORBIDDEN -- one point only",
            "modification_of_accepted_p5_p6_baselines": "FORBIDDEN",
            "editing_AUTONOMOUS_PROGRESS_md": "FORBIDDEN",
            "relabelling_of_any_earlier_verdict": "FORBIDDEN",
            "finite_bath_orbitals_in_the_production_kernel": "FORBIDDEN",
            "rounding_to_a_hidden_time_grid": "FORBIDDEN",
            "hartree_fock_inside_the_solver": "FORBIDDEN",
            "increasing_sweeps_after_seeing_results": "FORBIDDEN",
            "stops_at": "the P7-A1 decision gate",
        },
        "accepted_solver_preservation": src,
        "sampling_postflight": post,
        "frozen_pins": _frozen_pins(),
        "prior_manifests": priors,
        "frozen_deliverables": frozen,
        "required_substrings_missing": missing,
        "required_substrings_present": (not missing and not absent),
        "deliverables_absent": absent,
        "this_stage_declared_edits": DECLARED_STAGE_EDITS,
    }


def build(quiet: bool = False) -> dict:
    """Verify everything, freeze the deliverables, cut the checkpoint.

    Order matters and it is the same ordering P6-M, P7-A and P7-A0 used: the manifest is cut
    *before* the provenance record is written, so the record can name the manifest's hash and the
    manifest cannot contain a hash of a file that does not exist yet.
    """
    if not quiet:
        print("P7-A1 -- verify priors, certify the accepted solver, freeze the deliverables, "
              "account for the sampling")
        print("  verifying prior manifests:")
    priors = verify_priors(quiet=quiet)
    if not quiet:
        print("  accepted solver preservation (backward lock against the P7-A0 manifest):")
    src = no_accepted_src_module_modified(quiet=quiet)
    if not quiet:
        print("  sampling post-flight:")
    post = sampling_postflight(quiet=quiet)
    frozen, missing, absent = freeze_deliverables()
    payload = _payload(priors, frozen, missing, absent, src, post)

    pins = payload["frozen_pins"]
    payload["all_priors_intact"] = all(v["intact"] for v in priors.values())
    payload["deliverables_pinned"] = all(pins[k]["sha256"] for k in
                                         ("p7a1_implementation", "p7a1_kernel", "p7a1_balance",
                                          "p7a1_smoke_doc", "p7a1_decision"))
    payload["deliverables_exist"] = _check_deliverables_exist()
    payload["pins_present"] = all(v["sha256"] is not None for v in pins.values())

    # recorded in the manifest header so that a reader can tell a sampled stage from a design stage
    # without opening the payload: this is the number P7-A0's manifest printed as 0.
    chains_sampled = int(post["smoke_payload"].get("n_chains") or 0)

    baseline = set(prov.read_manifest(P5_BASELINE)) if os.path.isfile(P5_BASELINE) else set()
    exclude = [CHECKPOINT, RECORD]
    created, n_total, n_base, n_new = _write_manifest(
        CHECKPOINT, baseline,
        "end-of-stage checkpoint (single cut; the smoke test's exposure is fixed in "
        "config/p7a1_smoke.json before it runs, so there is no pre/post pair to take).",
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
        and payload["pins_present"] and src["accepted_solver_preserved"]
        and post["sampling_occurred_and_is_accounted_for"]
        and payload["checkpoint"]["self_check"]["clean"])

    with open(RECORD, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(payload, fh, indent=2, sort_keys=False)
        fh.write("\n")

    if not quiet:
        print(f"  priors intact: {payload['all_priors_intact']}")
        print(f"  accepted solver preserved: {src['accepted_solver_preserved']}")
        print(f"  deliverables present: {payload['deliverables_exist']['all_present']}"
              + (f"  ABSENT: {absent}" if absent else ""))
        print(f"  required substrings present: {not missing}"
              + (f"  MISSING: {missing}" if missing else ""))
        print(f"  sampling accounted for: {post['sampling_occurred_and_is_accounted_for']} "
              f"(decision {post['smoke_payload']['decision']!r})")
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
    src = no_accepted_src_module_modified(quiet=quiet)
    out = {"checkpoint_manifest": man_rec, "p5_baseline_ok": p5["ok"],
           "p5_baseline_recorded": p5["recorded"],
           "priors": priors, "frozen_documents_unchanged": frozen_ok, "pins_present": pins_ok,
           "accepted_solver_preserved": src["accepted_solver_preserved"],
           "all_checks_pass": bool(man_rec["clean"] and p5["ok"] and frozen_ok and pins_ok
                                   and src["accepted_solver_preserved"]
                                   and all(v["intact"] for v in priors.values()))}
    if not quiet:
        print(f"checkpoint manifest: {man_rec['recorded']} recorded, "
              f"{len(man_rec['changed'])} changed, {len(man_rec['missing'])} missing -> "
              f"{'clean' if man_rec['clean'] else 'DIRTY'}")
        for label, v in priors.items():
            print(f"  {label:12s} {v['ok']}/{v['recorded']} OK, "
                  f"{len(v['undeclared_changes'])} undeclared change(s) -> "
                  f"{'intact' if v['intact'] else 'VIOLATION'}")
        print(f"  accepted solver preserved: {src['accepted_solver_preserved']}")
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
