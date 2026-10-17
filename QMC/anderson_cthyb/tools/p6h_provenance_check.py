"""P6-H Task 1 -- versioned provenance checker.  Fixes the ``docs/`` blind spot, adds self-tests.

Why a new file rather than an edit
----------------------------------
``tools/p6_baseline_check.py`` is the P6-A instrument that produced the G5 verdict P6-G reported.
Editing it *after* reading that verdict is the same act P6's rule against changing acceptance
criteria post hoc forbids, so P6-H authors a **versioned** replacement instead (the authorization
permits "a new, versioned checker").  The original is left byte-identical and still runs; this file
supersedes it and says why.  ``--compare-legacy`` runs both and prints where they disagree -- the
disagreement is exactly the ``docs/`` addition scan.

What changed relative to P6-A
-----------------------------
1. ``docs/`` is scanned for **additions**.  P6-A's ``TRACKED_DIRS`` omitted it, so 35 P6-era
   ``docs/`` files were invisible; its own docstring claimed the opposite.
2. A second, independent attestation: the **P6 manifest** from ``tools/p6h_manifest.py``, which
   covers the P6-era artifacts the P5 baseline never listed.
3. ``--self-test``, which proves the detection actually works rather than asserting it, on a
   synthetic tree in a temporary directory -- including the two cases Task 1 names explicitly
   ("modifications ... are detected", "new files under ``docs/`` are reported correctly").

What it still cannot do
-----------------------
It cannot make the historical gap go away.  Files modified before the P6 manifest existed hash
correctly today and always will; see the manifest header.

Usage
-----
    python tools/p6h_provenance_check.py                # full verification
    python tools/p6h_provenance_check.py --quiet        # summary lines only
    python tools/p6h_provenance_check.py --self-test    # prove the checks fire (temp dir, no writes here)
    python tools/p6h_provenance_check.py --compare-legacy
"""

from __future__ import annotations

import argparse
import hashlib
import os
import shutil
import sys
import tempfile

_HERE = os.path.dirname(os.path.abspath(__file__))
_ROOT = os.path.dirname(_HERE)

__all__ = ["verify", "sha256_file", "read_manifest", "scan_tree", "self_test"]

ROOT = _ROOT
P5_BASELINE = os.path.join(ROOT, "checkpoints", "P6_baseline", "p5_baseline_sha256.txt")
P6_MANIFEST = os.path.join(ROOT, "checkpoints", "P6_H_manifest", "p6_artifacts_sha256.txt")

#: Scanned for *additions*.  ``docs`` is the P6-H addition to this tuple and the reason for the file.
SCOPE_DIRS = ("src", "tools", "tests", "config", "results", "logs", "docs", "checkpoints")

#: A new unlisted file under these is a constraint violation, not a permitted addition.
FROZEN_DIRS = ("src", "tests")

#: Prefixes a P6 stage is expected to create, so the report can separate intended additions from
#: unexplained ones instead of leaving the reader to guess.
EXPECTED_PREFIXES = ("tools/p6", "docs/P6_", "docs/_p6", "results/p6", "results/_p6",
                     "checkpoints/P6_", "logs/p6")


def sha256_file(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def read_manifest(path: str) -> dict:
    """``{relpath: sha256}`` from a ``<sha256>  <relpath>`` manifest, ignoring ``#`` comments."""
    out = {}
    if not os.path.isfile(path):
        return out
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            digest, _, rel = line.partition("  ")
            if len(digest) != 64 or not rel:
                raise SystemExit(f"{path}: cannot parse line {line!r}")
            out[rel.strip()] = digest
    return out


def scan_tree(root: str, dirs=SCOPE_DIRS) -> set:
    """Every file currently under the scanned directories, repo-relative POSIX paths."""
    found = set()
    for d in dirs:
        full = os.path.join(root, d)
        if not os.path.isdir(full):
            continue
        for walk_root, _sub, names in os.walk(full):
            if "__pycache__" in walk_root:
                continue
            for n in names:
                if n.endswith((".pyc", ".pyo")):
                    continue
                p = os.path.join(walk_root, n)
                found.add(os.path.relpath(p, root).replace(os.sep, "/"))
    return found


def _diff(root: str, recorded: dict) -> dict:
    """CHANGED / MISSING against one recorded mapping."""
    changed, missing, ok = [], [], 0
    for rel, want in sorted(recorded.items()):
        full = os.path.join(root, rel)
        if not os.path.isfile(full):
            missing.append(rel)
            continue
        got = sha256_file(full)
        if got == want:
            ok += 1
        else:
            changed.append({"path": rel, "recorded": want, "now": got})
    return {"recorded": len(recorded), "ok": ok, "changed": changed, "missing": missing}


def verify(root: str = None, baseline: str = None, manifest: str = None) -> dict:
    """Full verification.  Returns a report dict; ``violations`` empty means clean."""
    root = os.path.abspath(root or ROOT)
    baseline_path = baseline or os.path.join(root, "checkpoints", "P6_baseline",
                                             "p5_baseline_sha256.txt")
    manifest_path = manifest or os.path.join(root, "checkpoints", "P6_H_manifest",
                                             "p6_artifacts_sha256.txt")

    p5 = _diff(root, read_manifest(baseline_path))
    p6 = _diff(root, read_manifest(manifest_path))

    known = set(read_manifest(baseline_path)) | set(read_manifest(manifest_path))
    added = sorted(scan_tree(root) - known)
    expected = [a for a in added if a.startswith(EXPECTED_PREFIXES)]
    surprising = [a for a in added if not a.startswith(EXPECTED_PREFIXES)]
    frozen_added = [a for a in added if a.split("/")[0] in FROZEN_DIRS]

    violations = []
    if p5["changed"]:
        violations.append(f"P5 baseline: {len(p5['changed'])} CHANGED")
    if p5["missing"]:
        violations.append(f"P5 baseline: {len(p5['missing'])} MISSING")
    if p6["changed"]:
        violations.append(f"P6 manifest: {len(p6['changed'])} CHANGED")
    if p6["missing"]:
        violations.append(f"P6 manifest: {len(p6['missing'])} MISSING")
    if frozen_added:
        violations.append(f"frozen dir: {len(frozen_added)} new files")

    return {"root": root, "p5": p5, "p6": p6, "added": added, "expected_added": expected,
            "surprising_added": surprising, "frozen_added": frozen_added,
            "violations": violations, "clean": not violations,
            "docs_additions_visible": [a for a in added if a.startswith("docs/")]}


def _report(rep: dict, quiet: bool = False, out=sys.stdout) -> None:
    w = out.write
    w(f"root: {rep['root']}\n")
    w(f"  P5 baseline : {rep['p5']['ok']}/{rep['p5']['recorded']} bit-identical\n")
    w(f"  P6 manifest : {rep['p6']['ok']}/{rep['p6']['recorded']} bit-identical\n")
    if not quiet:
        for label, key in (("P5 baseline", "p5"), ("P6 manifest", "p6")):
            for c in rep[key]["changed"]:
                w(f"\n  CHANGED [{label}]: {c['path']}\n"
                  f"    recorded {c['recorded']}\n    now      {c['now']}\n")
            for m in rep[key]["missing"]:
                w(f"\n  MISSING [{label}]: {m}\n")
        if rep["frozen_added"]:
            w(f"\n  FROZEN-DIR VIOLATION ({len(rep['frozen_added'])}):\n")
            for a in rep["frozen_added"]:
                w(f"    {a}\n")
        if rep["surprising_added"]:
            w(f"\n  added, not matching an expected prefix ({len(rep['surprising_added'])}):\n")
            for a in rep["surprising_added"]:
                w(f"    {a}\n")
        w(f"\n  additions visible to the docs/ scan: {len(rep['docs_additions_visible'])} "
          f"(P6-A's checker could not see any)\n")
        for a in rep["docs_additions_visible"]:
            w(f"    {a}\n")
    verdict = ("PROVENANCE INTACT" if rep["clean"]
               else "PROVENANCE ALTERED -- " + "; ".join(rep["violations"]))
    w(f"\nVERDICT: {verdict}\n")


# --------------------------------------------------------------------------- self-test

_PLANT_BASELINE = """\
# synthetic P5 baseline for the P6-H self-test
{a1}  src/alpha.py
{a2}  docs/p5_old.md
{a3}  results/p5_data.json
"""

_PLANT_MANIFEST = """\
# synthetic P6 manifest for the P6-H self-test
# NOTE: a manifest created now cannot prove earlier immutability.
{b1}  docs/P6_G_criteria.md
{b2}  tools/p6_ladder.py
{b3}  results/p6g_ladder_analysis.json
"""


def self_test(verbose: bool = True) -> dict:
    """Plant a synthetic tree and prove each detector fires.  Writes only inside a temp dir.

    The five cases are the ones Task 1 names, plus the frozen-dir rule: modify a baseline file,
    modify a manifest-protected P6 artifact, add a file under ``docs/``, delete a baseline file,
    and add a file under ``src/``.  A checker that reports "clean" for any of these is worthless,
    so this runs before the real verification rather than after it.
    """
    tmp = tempfile.mkdtemp(prefix="p6h_selftest_")
    results = {}
    try:
        os.makedirs(os.path.join(tmp, "src"))
        os.makedirs(os.path.join(tmp, "docs"))
        os.makedirs(os.path.join(tmp, "tools"))
        os.makedirs(os.path.join(tmp, "results"))
        os.makedirs(os.path.join(tmp, "checkpoints", "P6_baseline"))
        os.makedirs(os.path.join(tmp, "checkpoints", "P6_H_manifest"))

        def put(rel, text):
            p = os.path.join(tmp, rel)
            with open(p, "w", encoding="utf-8", newline="\n") as fh:
                fh.write(text)
            return sha256_file(p)

        a1 = put("src/alpha.py", "SOLVER = 1\n")
        a2 = put("docs/p5_old.md", "P5 notes\n")
        a3 = put("results/p5_data.json", '{"x": 1}\n')
        b1 = put("docs/P6_G_criteria.md", "frozen criteria\n")
        b2 = put("tools/p6_ladder.py", "print('ladder')\n")
        b3 = put("results/p6g_ladder_analysis.json", '{"z": 2}\n')

        base_path = os.path.join(tmp, "checkpoints", "P6_baseline", "p5_baseline_sha256.txt")
        man_path = os.path.join(tmp, "checkpoints", "P6_H_manifest", "p6_artifacts_sha256.txt")
        with open(base_path, "w", encoding="utf-8", newline="\n") as fh:
            fh.write(_PLANT_BASELINE.format(a1=a1, a2=a2, a3=a3))
        with open(man_path, "w", encoding="utf-8", newline="\n") as fh:
            fh.write(_PLANT_MANIFEST.format(b1=b1, b2=b2, b3=b3))

        # Case 0 -- the planted tree is clean.  Without this the other cases prove nothing: a
        # checker that always fails would pass cases 1..5 for the wrong reason.
        rep = verify(tmp, base_path, man_path)
        results["0_clean_tree_is_clean"] = {"detected": rep["clean"] is True,
                                            "detail": rep["violations"]}

        # Case 1 -- modify a file the P5 baseline covers.
        put("src/alpha.py", "SOLVER = 2\n")
        rep = verify(tmp, base_path, man_path)
        results["1_baseline_modification_detected"] = {
            "detected": any(c["path"] == "src/alpha.py" for c in rep["p5"]["changed"]),
            "detail": [c["path"] for c in rep["p5"]["changed"]]}
        put("src/alpha.py", "SOLVER = 1\n")

        # Case 2 -- modify a P6 artifact the *manifest* protects but the baseline never listed.
        # This is the class of file P6-A could not see at all.
        put("docs/P6_G_criteria.md", "frozen criteria -- EDITED\n")
        rep = verify(tmp, base_path, man_path)
        results["2_manifest_protected_modification_detected"] = {
            "detected": any(c["path"] == "docs/P6_G_criteria.md" for c in rep["p6"]["changed"]),
            "detail": [c["path"] for c in rep["p6"]["changed"]]}
        put("docs/P6_G_criteria.md", "frozen criteria\n")

        # Case 3 -- add a NEW file under docs/ (Task 1 item 7).
        put("docs/P6_H_new_report.md", "new report\n")
        rep = verify(tmp, base_path, man_path)
        results["3_new_docs_file_reported"] = {
            "detected": "docs/P6_H_new_report.md" in rep["added"],
            "detail": rep["docs_additions_visible"]}

        # Case 4 -- delete a baseline file.
        os.remove(os.path.join(tmp, "results", "p5_data.json"))
        rep = verify(tmp, base_path, man_path)
        results["4_deletion_detected"] = {
            "detected": "results/p5_data.json" in rep["p5"]["missing"],
            "detail": rep["p5"]["missing"]}
        put("results/p5_data.json", '{"x": 1}\n')

        # Case 5 -- add a file under a frozen dir.
        put("src/new_solver.py", "def solve(): pass\n")
        rep = verify(tmp, base_path, man_path)
        results["5_frozen_dir_addition_detected"] = {
            "detected": "src/new_solver.py" in rep["frozen_added"],
            "detail": rep["frozen_added"]}
    finally:
        shutil.rmtree(tmp, ignore_errors=True)

    all_ok = all(v["detected"] for v in results.values())
    if verbose:
        print("P6-H provenance checker self-test (synthetic tree in a temp dir)\n")
        for name, v in sorted(results.items()):
            print(f"  [{'PASS' if v['detected'] else 'FAIL'}] {name}")
            if not v["detected"]:
                print(f"         detail: {v['detail']}")
        print(f"\n  {'ALL SELF-TESTS PASS' if all_ok else 'SELF-TEST FAILURE'}")
        print("  The detectors fire, so a clean real run is informative.\n")
    return {"cases": results, "all_pass": all_ok}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--root", default=ROOT)
    ap.add_argument("--baseline", default=None)
    ap.add_argument("--manifest", default=None)
    ap.add_argument("--quiet", action="store_true")
    ap.add_argument("--self-test", action="store_true")
    ap.add_argument("--compare-legacy", action="store_true")
    args = ap.parse_args(argv)

    if args.self_test:
        return 0 if self_test()["all_pass"] else 1

    if args.compare_legacy:
        import subprocess
        legacy = os.path.join(_HERE, "p6_baseline_check.py")
        print("=" * 78)
        print("legacy checker (P6-A, unmodified):")
        print("=" * 78)
        subprocess.run([sys.executable, legacy], check=False)
        print()
        print("=" * 78)
        print("versioned checker (P6-H):")
        print("=" * 78)

    rep = verify(args.root, args.baseline, args.manifest)
    _report(rep, quiet=args.quiet)
    return 0 if rep["clean"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
