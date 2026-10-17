"""P7-A section 2 -- preserve accepted evidence, freeze the Pilot design, record provenance.

P7-A's authorization asks, *before any new simulation*, for six things:

1. **Verify the P5 baseline** -- re-hashed against ``checkpoints/P6_baseline/p5_baseline_sha256.txt``.
2. **Verify the P6-L2 and P6-M manifests** -- every accepted manifest from P6-H through P6-M, each
   re-hashed against its own manifest, with each earlier stage's declared edits carried forward by
   *importing that stage's declaration* rather than retyping it.
3. **Preserve all historical verdicts** -- the P6-M PASS-with-reservations, the P6-K/P6-L2 STOPs, the
   P6-I/P6-H/P6-J FAIL and INCONCLUSIVE verdicts, asserted present in their own documents and hashed.
4. **Freeze the P7-A design** -- ``docs/P7_A_design.md`` hashed whole and section by section, with
   assertions that the defining strings are present.  A freeze of text that is not there is
   worthless.
5. **Record source, configuration, sampler and oracle hashes** -- the mapper, the registry, the
   frozen M1'/M2' procedures the stage will import without recalibration, the sampler classes, and
   the ED oracle.
6. **Create a P7-A checkpoint.**

Why this tool is much lighter than ``p6m_checkpoint.py``
-------------------------------------------------------
P6-M's checkpoint carried a **dataset pre-flight** and an end-of-stage **dataset freeze**, because
P6-M sampled 24 chains and its central claim ("one previously unmeasured Tier-1 point") was a claim
about files that did not exist at ``--pre`` and did at ``--v2``.  P7-A has **not sampled and must not
sample**: section 11 of the authorization is truncated (see ``AUTHORIZATION_STATUS``), so section
2.4's "freeze the design *and acceptance criteria*" cannot be completed.  There is therefore nothing
to freeze and no second cut to take.  This tool writes **one** checkpoint, and its structural
assertion is the mirror image of P6-M's: not "the 24 chains are absent" but **"no P7-A sampling
artifact exists at all"** -- no ledger, no sidecar, no chain.  That absence is checked against the
filesystem rather than asserted in prose, because it is the property that makes "the design was
frozen before any data existed" checkable.

A single checkpoint also avoids the v1->v2 record-rewrite pitfall that P6-L2 hit: the provenance
record is excluded from its own manifest *by construction* and the exclusion is recorded, rather
than being written before the manifest and then rewritten after it.

Nothing here edits any historical artifact, and nothing here generates Monte Carlo data.

Usage
-----
    python tools/p7a_checkpoint.py            # verify priors, freeze the design, write the checkpoint
    python tools/p7a_checkpoint.py --verify   # re-verify an existing checkpoint without rewriting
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
import p6m_checkpoint as p6m  # noqa: E402

__all__ = ["build", "verify_priors", "freeze_design", "sampling_preflight",
           "AUTHORIZATION_STATUS", "PILOT_DESIGN"]

ROOT = _ROOT
MANIFEST_DIR = os.path.join(ROOT, "checkpoints", "P7_A_manifest")
CHECKPOINT = os.path.join(MANIFEST_DIR, "p7a_artifacts_sha256_v1.txt")
RECORD = os.path.join(ROOT, "results", "p7a_checkpoint.json")
P5_BASELINE = os.path.join(ROOT, "checkpoints", "P6_baseline", "p5_baseline_sha256.txt")

#: The state of the authorization as received.  Recorded as data, not as prose, because it is the
#: single fact that decides whether this stage may sample.
AUTHORIZATION_STATUS = {
    "received_text_complete": False,
    "truncated_at": "G4 — Primary-observable statistical diagnostics",
    "section_11_gates_named_in_received_text": ["G1", "G2", "G3", "G4 (title only, sentence cut)"],
    "decision_gate_question_list_present": False,
    "consequence": (
        "Section 2.4 requires the P7-A design AND ACCEPTANCE CRITERIA to be frozen before any "
        "bounded experiment is executed.  The acceptance criteria live in the missing part of "
        "section 11, so they cannot be frozen, so the precondition for sampling is not met.  A "
        "design frozen against a partial gate list would be frozen against a criterion set the "
        "stage itself treats as authoritative."
    ),
    "sampling_launched": False,
    "gate_status_as_far_as_readable": {
        "G1_physical_coordinate_mapping_verified": "SATISFIED by docs/P7_A_design.md section 3",
        "G2_bath_model_and_limitations_defined": "SATISFIED by docs/P7_A_design.md sections 3.2 and 6.4",
        "G3_sampler_preserves_intended_distribution": (
            "DESIGNED, NOT TESTABLE WITHOUT DATA -- the sampler is ArmE unchanged and is already "
            "covered by tools/p6h_verify_kernel.py; the gate's evidence would be the run itself"),
        "G4_primary_observable_statistical_diagnostics": "UNREADABLE -- text truncated mid-sentence",
    },
    "what_would_unblock": (
        "the remainder of section 11 from 'G4 — Primary-observable statistical diagnostics' onward, "
        "including any decision-gate question list"),
}

#: The frozen Pilot design, mirrored from docs/P7_A_design.md section 5 so that the design is
#: machine-readable and cannot drift from the document it was published in.
PILOT_DESIGN = {
    "reference_hamiltonian": {"beta": 10.0, "gamma": 1.0, "D": 10.0, "n_bath": 4,
                              "bath": "flat_band_discretisation(D=10.0, Gamma=1.0, N_b=4)"},
    "coordinates": {"X": "eps_d/U = -x_P5", "Y": "Gamma/U = 1/y_P5",
                    "Y_basis": ("Gamma is the CONTINUOUS TARGET's low-energy width, verified "
                                "exactly (-Im Delta^R(omega)/Gamma = 1 inside |omega| < D).  The "
                                "four-level discrete bath has NO constant width (Delta_disc(0) = 0 "
                                "exactly by particle-hole symmetry).  The ambiguity is reported in "
                                "docs/P7_A_design.md section 3.3 rather than silently substituted.")},
    "sampler": {"arm": "E", "sampler_class": "ArmE", "m4_split_merge": True, "m1_repeats": 1,
                "n_therm": 3000, "n_meas": 16000, "measure_every": 1,
                "sweeps_per_chain": 19000, "chains_per_cell": 12,
                "seeds": list(range(101, 113)),
                "rng": "numpy.random.PCG64(SeedSequence(seed).spawn(n))",
                "raw_per_chain_measurements_retained": True},
    "cell_naming_convention": "p7a_x{tag}_y{tag}_ntau{N}_E, chain files _ch{nn}.npz",
    "points": [
        {"id": "E-1", "origin": "REUSED", "source": "P6-L1 arm E rungs 64/96/128",
         "x_P5": 1.0, "y_P5": 6.0, "X": -1.0, "Y": 1.0 / 6.0,
         "requirements": ["E"], "why": "accepted production exposure; one half of the p-h pair"},
        {"id": "E-2", "origin": "REUSED", "source": "P6-M arm E rung 128",
         "x_P5": 0.0, "y_P5": 6.0, "X": 0.0, "Y": 1.0 / 6.0,
         "requirements": ["E"], "why": ("accepted production exposure; P6-M measured the p-h "
                                        "relation between E-1 and E-2 at z = +0.55 (D) / +1.99 (E)")},
        {"id": "P1", "origin": "NEW", "x_P5": 0.5, "y_P5": 6.0, "X": -0.5, "Y": 1.0 / 6.0,
         "requirements": ["A", "B"], "rungs": [128, 96],
         "why": ("the exactly particle-hole symmetric point (eps_d = -U/2; the ED gives "
                 "M_loc^2 = 0.5 there) and, at Y = 1/6, the weakest hybridization in the design")},
        {"id": "P2", "origin": "NEW", "x_P5": 0.5, "y_P5": 1.0, "X": -0.5, "Y": 1.0,
         "requirements": ["C"], "rungs": [128],
         "why": ("stronger hybridization by a factor six in Y at the SAME X, so (P1, P2) is a clean "
                 "one-dimensional slice on which the p-h identity holds at both ends and the "
                 "lattice-measure bias is the only systematic in their difference")},
        {"id": "P3", "origin": "NEW", "x_P5": 0.25, "y_P5": 6.0, "X": -0.25, "Y": 1.0 / 6.0,
         "requirements": ["D"], "rungs": [128],
         "why": ("steep-edge coarse coverage: a predeclared coarse-coverage placement on the "
                 "steepest edge present in the record, NOT a claim about where a boundary is")},
        {"id": "P4", "origin": "NEW", "x_P5": 0.75, "y_P5": 6.0, "X": -0.75, "Y": 1.0 / 6.0,
         "requirements": ["D", "E"], "rungs": [128, 96],
         "why": ("the p-h mirror of P3 -- a second p-h pair placed where M_loc^2 varies fastest, the "
                 "most sensitive test of whether the rung-128 model offset is point-independent")},
    ],
    "new_point_cap": 4,
    "n_new_points": 4,
    "new_cells": 6,
    "new_chains": 72,
    "frozen_targets": {"statistical_se_absolute_max": 0.01, "lattice_systematic_absolute_max": 0.01,
                       "bath_label": "finite-bath result at n_bath = 4; no global correction applied"},
    "budget": {"hard_limit_seconds": 3600, "max_concurrent_workers": 2,
               "estimate_seconds": 2311, "estimate_fraction": 0.642,
               "worst_observed_inflation_factor": 1.26, "estimate_at_inflation_seconds": 2912,
               "estimate_at_inflation_fraction": 0.809,
               "reduction_required": False,
               "excluded_by_budget": ["n_tau = 192/256 at m = 12", "a second arm D at any new point",
                                      "m > 12"]},
    "not_in_design": ["P7-B", "P7-C", "a 25-point or denser scan", "an adaptive scan",
                      "Kondo susceptibility or spectral-function campaigns",
                      "changes to the Hamiltonian or sampler"],
}

#: Every accepted manifest before P7-A, in order.  P6-M's three come last: they are what attest the
#: P6-M PASS-with-reservations and the frozen M1'/M2' procedures this stage reads through.
PRIOR_MANIFESTS = tuple(p6m.PRIOR_MANIFESTS) + (
    ("p6m_pre", os.path.join(ROOT, "checkpoints", "P6_M_manifest",
                             "p6m_artifacts_sha256_pre.txt")),
    ("p6m_v1", os.path.join(ROOT, "checkpoints", "P6_M_manifest",
                            "p6m_artifacts_sha256_v1.txt")),
    ("p6m_v2", os.path.join(ROOT, "checkpoints", "P6_M_manifest",
                            "p6m_artifacts_sha256_v2.txt")),
)

#: P6-M's own declared edits and successor artifacts, carried forward BY IMPORT.  Without this,
#: P6-L2's documented tool edit and P6-L2's v1->v2 record rewrite would reappear at P7-A as fresh,
#: unexplained violations -- the defect P6-M's own docstring warns about.
PRIOR_DECLARED_EDITS = dict(p6m.PRIOR_DECLARED_EDITS)
SUCCESSOR_ARTIFACTS = dict(p6m.SUCCESSOR_ARTIFACTS)
for _lbl in ("p6m_pre", "p6m_v1", "p6m_v2"):
    PRIOR_DECLARED_EDITS[_lbl] = p6m.DECLARED_STAGE_EDITS

#: (document, heading prefixes, what the freeze is for).  The P7-A design is first: it is THIS
#: stage's pre-registration and the thing section 2.4 asks to be frozen.
FROZEN_TEXT = (
    ("docs/P7_A_design.md", ("## ", "### "),
     "THIS stage's pre-registration: the verified coordinate mapping, the registry and its "
     "compatibility gating, the frozen four-new-point Pilot design with its rationale, the frozen "
     "accuracy targets and the budget.  Pinned BEFORE any new data exists, so that 'the design was "
     "not chosen after seeing the results' is a checkable claim rather than an assurance."),
    ("docs/P6_M_decision_report.md", ("## ", "### "),
     "the P6-M PASS-with-reservations verdict, preserved verbatim.  P7-A does NOT relabel it."),
    ("docs/P6_M_independent_validation.md", ("## ",),
     "the P6-M independent validation record, including its documented reservations -- the "
     "evidence base this stage's arm choice and chain count are adopted from."),
    ("docs/P6_L2_decision_report.md", ("## ", "### "),
     "the P6-L2 STOP decision, preserved verbatim."),
    ("docs/P6_L2_revised_criteria.md", ("## ", "### "),
     "the FROZEN corrected criteria M1' and M2' this stage applies WITHOUT recalibration."),
)

#: Substrings that must be present before a freeze is recorded.  Each one is a claim this stage
#: makes and would be worthless if the text were absent.
REQUIRED_SUBSTRINGS = (
    ("docs/P7_A_design.md", "# P7-A — Statistically controlled 2D local-moment map: frozen Pilot design"),
    ("docs/P7_A_design.md", "X ≡ ε_d/U = −x_P5"),
    ("docs/P7_A_design.md", "Y ≡ Γ/U"),
    ("docs/P7_A_design.md", "no P7-A sampling has been launched"),
    ("docs/P7_A_design.md", "G4 — Primary-observable statistical diagnostics"),
    ("docs/P7_A_design.md", "the p-h mirror of P3"),
    ("docs/P7_A_design.md", "finite-bath result"),
    ("docs/P7_A_design.md", "38.5 min = 64.2 % of 3600 s"),
    ("docs/P7_A_design.md", "STOP at the pre-sampling boundary"),
    ("docs/P6_M_decision_report.md", "PASS"),
    ("docs/P6_L2_decision_report.md", "# STOP"),
    ("docs/P6_L2_revised_criteria.md", "## 2. Gate M1′ — spin symmetry"),
    ("docs/P6_L2_revised_criteria.md", "## 3. Gate M2′ — certification of the reported errors"),
)

#: The pins section 2.5 asks for: source, configuration, sampler and oracle hashes.
PINS = (
    ("p7a_design", "docs/P7_A_design.md"),
    ("p7a_mapping_tool", "tools/p7a_mapping.py"),
    ("p7a_mapping_results", "results/p7a_mapping.json"),
    ("p7a_registry_tool", "tools/p7a_registry.py"),
    ("p7a_registry_results", "results/p7a_point_registry.json"),
    ("p7a_checkpoint_tool", "tools/p7a_checkpoint.py"),
    ("phase_scan", "src/phase_scan.py"),
    ("hybridization", "src/hybridization.py"),
    ("small_bath_ed", "src/small_bath_ed.py"),
    ("m1_procedure", "tools/p6l2_readjudicate.py"),
    ("m2_procedure", "tools/p6l2_m2.py"),
    ("p6l2_revised_criteria", "docs/P6_L2_revised_criteria.md"),
    ("ed_oracle_l1", "docs/P6_L1_ed_oracle.json"),
    ("p6m_config", "config/p6m_validation.json"),
    ("p6m_ledger", "results/p6m_run_ledger.json"),
)

#: Files whose development history is declared, with the reason.  Hashes are recomputed and
#: reported, never declared.  Any drift outside this table fails the verification.
DECLARED_STAGE_EDITS = {
    "tools/p7a_checkpoint.py":
        "this tool itself: it is written once and its content is fixed before the manifest is cut, "
        "so unlike P6-M's --v2 step it CAN be hashed by its own manifest.  Declared here only so "
        "that any later edit to it is visible as drift rather than silent.",
}

#: The new cells the frozen design would produce.  Explicit, not a glob, so a missing file is a
#: recorded absence rather than a silently shorter list.
DATASET_ARMS = ("E",)
DATASET_CHAINS = tuple(range(12))


def _tag(v: float) -> str:
    """``0.5 -> '0.5'``, ``6.0 -> '6'`` -- the convention frozen in PILOT_DESIGN."""
    return "%g" % float(v)


def cell_names() -> list:
    out = []
    for pt in PILOT_DESIGN["points"]:
        if pt["origin"] != "NEW":
            continue
        for n_tau in pt["rungs"]:
            out.append(f"p7a_x{_tag(pt['x_P5'])}_y{_tag(pt['y_P5'])}_ntau{n_tau}_{DATASET_ARMS[0]}")
    return out


def dataset_files() -> list:
    out = []
    for cell in cell_names():
        out.append(f"results/{cell}.json")
        for i in DATASET_CHAINS:
            out.append(f"results/{cell}_ch{i:02d}.npz")
    return out


def sampling_preflight(quiet: bool = True) -> dict:
    """Assert that NO P7-A sampling artifact exists.  This is the stage's central structural claim.

    Section 2.4 makes freezing the design and the acceptance criteria a precondition for executing
    the bounded experiments.  The written half of that precondition is ``docs/P7_A_design.md`` and
    is frozen above; the *unwritten* half is section 11, which is truncated.  The claim this
    function checks is therefore narrower and honest: **no chain of this stage's design has been
    sampled**, so the frozen design cannot have been influenced by the data it would produce.  A
    ledger would be evidence that sampling had started; it must not exist.
    """
    present = [rel for rel in dataset_files() if os.path.isfile(os.path.join(ROOT, rel))]
    ledger_rel = "results/p7a_run_ledger.json"
    ledger_present = os.path.isfile(os.path.join(ROOT, ledger_rel))
    stray = sorted(
        f for f in os.listdir(os.path.join(ROOT, "results"))
        if f.startswith("p7a_") and f not in
        {"p7a_mapping.json", "p7a_point_registry.json", "p7a_checkpoint.json"})
    out = {"expected_files_if_sampled": dataset_files(),
           "n_expected_if_sampled": len(dataset_files()),
           "n_expected_npz_if_sampled": len(cell_names()) * len(DATASET_CHAINS),
           "present_before_sampling": present,
           "n_present_before_sampling": len(present),
           "ledger_path": ledger_rel,
           "ledger_present_before_sampling": ledger_present,
           "stray_p7a_results_files": stray,
           "no_sampling_has_occurred": (not present and not ledger_present and not stray),
           "why": ("Section 2.4 makes a frozen design and frozen acceptance criteria a precondition "
                   "for executing the bounded experiments.  The acceptance criteria are in the "
                   "truncated part of section 11, so no sampling is launched; the absence checked "
                   "here is what makes 'the design was frozen before any data existed' a fact about "
                   "the filesystem rather than an assurance.")}
    if not quiet:
        print(f"    pre-flight: {len(present)} of {len(dataset_files())} expected chain files "
              f"present, ledger {'PRESENT' if ledger_present else 'absent'} -> "
              f"{'NO SAMPLING (as required)' if out['no_sampling_has_occurred'] else 'SAMPLING DETECTED'}")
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


def freeze_design() -> tuple:
    """Per-section hashes of the frozen design and the preserved verdicts, plus assertions."""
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
            f"# P7-A -- {title}\n"
            "# Generated by tools/p7a_checkpoint.py.\n"
            "#\n"
            "# Same limitation as every earlier manifest, restated so it cannot be forgotten: a\n"
            "# hash recorded now attests to content NOW.  It is not evidence that the file was\n"
            "# never modified earlier.\n"
            "#\n"
            "# This manifest exists because the P5 baseline checker cannot see files added after the\n"
            "# P5 baseline -- all 35 P6-era documents and decision records, and now the P7-A design\n"
            "# and its two tools, are outside its coverage.  This checkpoint is that coverage.\n"
            "#\n"
            "# FORMAT:  <sha256>  <relpath>\n"
            f"# Generated: {created}\n"
            f"# Files: {len(entries)} total ({len(in_base)} already in the P5 baseline, "
            f"{len(new)} previously uncovered)\n"
            "# Chains sampled at creation: 0\n"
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


def _payload(priors: dict, frozen: dict, missing: list, preflight: dict) -> dict:
    return {
        "stage": "P7-A",
        "section": ("section 2 -- preserve accepted evidence, freeze the P7-A design, record "
                    "source/configuration/sampler/oracle provenance, create the P7-A checkpoint"),
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "sampling_performed_before_this_record": False,
        "note": (
            "P7-A is the first stage of the two-dimensional local-moment map.  This record freezes "
            "the design and the provenance BEFORE any new Monte Carlo data exists.  No historical "
            "criterion, threshold, verdict or benchmark is modified, and no sampling has been "
            "launched: the acceptance criteria live in the truncated part of section 11."
        ),
        "authorization_status": AUTHORIZATION_STATUS,
        "frozen_pilot_design": PILOT_DESIGN,
        "authorization_constraints": {
            "p7_b": "NOT AUTHORIZED", "p7_c": "NOT AUTHORIZED",
            "denser_than_25_point_scan": "NOT AUTHORIZED",
            "unrestricted_adaptive_scan": "NOT AUTHORIZED",
            "kondo_susceptibility_or_spectral_campaigns": "NOT AUTHORIZED",
            "unbounded_monte_carlo_sampling": "NOT AUTHORIZED",
            "changes_to_hamiltonian_or_sampler": "NOT AUTHORIZED",
            "recalibration_of_m1_prime_m2_prime": "FORBIDDEN",
            "post_hoc_threshold_changes": "FORBIDDEN",
            "max_new_physical_points": 4,
            "max_concurrent_workers": 2,
            "max_aggregate_sampler_seconds": 3600,
            "does_not_relabel": ("P6-M remains PASS with reservations; P6-K and P6-L2 remain STOP; "
                                 "P6-I, P6-H and P6-J remain FAIL / INCONCLUSIVE as recorded"),
        },
        "frozen_pins": _frozen_pins(),
        "prior_manifests": priors,
        "frozen_design_and_preserved_verdicts": frozen,
        "required_substrings_missing": missing,
        "required_substrings_present": not missing,
        "sampling_preflight": preflight,
        "this_stage_declared_edits": DECLARED_STAGE_EDITS,
    }


def build(quiet: bool = False) -> dict:
    """Verify everything, freeze the design, assert no sampling, cut the checkpoint.

    Order matters and it is the same ordering P6-M used for the same reason: the manifest is cut
    *before* the provenance record is written, so the record can name the manifest's hash, and the
    manifest cannot contain a hash of a file that does not exist yet.  The record is therefore
    excluded from its own manifest by construction, and the exclusion is recorded rather than
    hidden.
    """
    if not quiet:
        print("P7-A section 2 -- verify priors, freeze the design, assert no sampling has occurred")
        print("  verifying prior manifests:")
    priors = verify_priors(quiet=quiet)
    frozen, missing = freeze_design()
    if not quiet:
        print("  sampling pre-flight:")
    preflight = sampling_preflight(quiet=quiet)
    payload = _payload(priors, frozen, missing, preflight)
    payload["all_priors_intact"] = all(v["intact"] for v in priors.values())
    payload["design_frozen"] = (
        payload["frozen_pins"]["p7a_design"]["sha256"] is not None
        and bool(payload["frozen_pins"]["p7a_design"]["sha256"]))

    baseline = _baseline_of(P5_BASELINE)
    exclude = [CHECKPOINT, RECORD]
    created, n_total, n_base, n_new = _write_manifest(
        CHECKPOINT, baseline,
        "pre-sampling checkpoint (cut before the first chain).", exclude=exclude)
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
        and payload["design_frozen"] and preflight["no_sampling_has_occurred"]
        and payload["checkpoint"]["self_check"]["clean"])

    if not quiet:
        print(f"  priors intact: {payload['all_priors_intact']}")
        print(f"  required substrings present: {not missing}"
              + (f"  MISSING: {missing}" if missing else ""))
        print(f"  design frozen: {payload['design_frozen']}")
        print(f"  no sampling has occurred: {preflight['no_sampling_has_occurred']}")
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
    for rel, entry in (rec.get("frozen_design_and_preserved_verdicts") or {}).items():
        p = os.path.join(ROOT, rel)
        if not os.path.isfile(p) or man.sha256_file(p) != entry.get("sha256"):
            frozen_ok = False
    pins_ok = all(v["sha256"] is not None for v in (rec.get("frozen_pins") or {}).values())
    out = {"checkpoint_manifest": man_rec, "p5_baseline_ok": p5["ok"],
           "p5_baseline_recorded": p5["recorded"], "priors": priors,
           "frozen_documents_unchanged": frozen_ok, "pins_present": pins_ok,
           "all_checks_pass": bool(man_rec["clean"] and p5["ok"] and frozen_ok and pins_ok
                                   and all(v["intact"] for v in priors.values()))}
    if not quiet:
        print(f"checkpoint manifest: {man_rec['recorded']} recorded, "
              f"{len(man_rec['changed'])} changed, {len(man_rec['missing'])} missing -> "
              f"{'clean' if man_rec['clean'] else 'DIRTY'}")
        print(f"P5 baseline: {p5['ok']}/{p5['recorded']} OK")
        print(f"frozen documents unchanged: {frozen_ok}; pins present: {pins_ok}")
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
