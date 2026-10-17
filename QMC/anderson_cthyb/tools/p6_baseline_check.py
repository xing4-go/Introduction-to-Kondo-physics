"""P6-A: is the accepted P5 baseline still exactly what P5 was accepted on?

P6's constraint 1 is *"Freeze the accepted P5 baseline.  Do not modify P5 results, logs, reports,
or accepted source files."*  That is a claim about the repository, and a claim about the repository
is only worth what the check behind it is worth.  This is the check.

The baseline is ``checkpoints/P6_baseline/p5_baseline_sha256.txt``: 133 files -- every ``src/``,
``tools/``, ``tests/``, ``config/``, ``results/`` and ``logs/`` file plus the ``docs/`` text and
scripts, each with its SHA-256.  There is no git commit to point at (git is unavailable in this
repository), so that file *is* the commit.

Three verdicts, and the distinction between them matters:

``OK``
    the file is present and hashes to its recorded value.
``CHANGED`` / ``MISSING``
    a violation of constraint 1.  Exit 1.
``ADDED``
    a file under a tracked directory that the baseline does not list.  Reported, and by itself
    **not** a failure: P6 is expected to add ``tools/p6_*.py``, ``docs/P6_*.md``,
    ``results/p6_*`` and ``checkpoints/P6_baseline/``.  What it may not do is add a file to
    ``src/`` or ``tests/`` -- a new solver module or a new test is a change to the deliverable,
    not an addition beside it -- so additions under those two directories *are* a failure.

Exit code 0 means the P5 baseline is intact; 1 means it is not, and the offending paths are
printed.

Usage
-----
    python tools/p6_baseline_check.py
    python tools/p6_baseline_check.py --quiet     # summary line only
"""

from __future__ import annotations

import argparse
import hashlib
import os
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
BASELINE = os.path.join(ROOT, "checkpoints", "P6_baseline", "p5_baseline_sha256.txt")

#: Directories whose *contents* are tracked.  A new file here that the baseline does not list is
#: an addition to the deliverable rather than a file beside it; see the module docstring.
TRACKED_DIRS = ("src", "tools", "tests", "config", "results", "logs")

#: Of those, the two where an unlisted new file is a constraint-1 failure.
FROZEN_DIRS = ("src", "tests")

#: Path prefixes P6 is expected to create.  Listed so the report can say "these are the P6 files"
#: rather than leaving the reader to guess which additions are intended.
P6_PREFIXES = ("tools/p6_", "docs/P6_", "results/p6_", "checkpoints/P6_baseline/",
               "docs/_p6", "tools/_p6")


def sha256(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def read_baseline(path: str = BASELINE) -> dict:
    """``{relative path: sha256}`` from the baseline file, ignoring ``#`` comments."""
    out = {}
    with open(path, encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            digest, _, rel = line.partition("  ")
            if len(digest) != 64 or not rel:
                raise SystemExit(f"{path}: cannot parse line {line!r}")
            out[rel.strip()] = digest
    return out


def scan_tree() -> set:
    """Every file currently under a tracked directory (one level deep, as the baseline is)."""
    found = set()
    for d in TRACKED_DIRS:
        full = os.path.join(ROOT, d)
        if not os.path.isdir(full):
            continue
        for name in os.listdir(full):
            p = os.path.join(full, name)
            if os.path.isfile(p):
                found.add(f"{d}/{name}")
    return found


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--baseline", default=BASELINE)
    ap.add_argument("--quiet", action="store_true")
    args = ap.parse_args(argv)

    baseline = read_baseline(args.baseline)

    changed, missing, ok = [], [], 0
    for rel, want in sorted(baseline.items()):
        full = os.path.join(ROOT, rel)
        if not os.path.isfile(full):
            missing.append(rel)
            continue
        got = sha256(full)
        if got == want:
            ok += 1
        else:
            changed.append((rel, want, got))

    added = sorted(scan_tree() - set(baseline))
    p6_added = [a for a in added if a.startswith(P6_PREFIXES)]
    surprising = [a for a in added if not a.startswith(P6_PREFIXES)]
    fatal_added = [a for a in surprising if a.split("/")[0] in FROZEN_DIRS]

    if not args.quiet:
        print(f"baseline: {args.baseline}")
        print(f"  {len(baseline)} files recorded, {ok} verified unchanged")
        if changed:
            print(f"\n  CHANGED ({len(changed)}) -- constraint 1 violated:")
            for rel, want, got in changed:
                print(f"    {rel}\n      recorded {want}\n      now      {got}")
        if missing:
            print(f"\n  MISSING ({len(missing)}) -- constraint 1 violated:")
            for rel in missing:
                print(f"    {rel}")
        if p6_added:
            print(f"\n  added by P6 ({len(p6_added)}), expected:")
            for rel in p6_added:
                print(f"    {rel}")
        if surprising:
            print(f"\n  added, not matching a P6 prefix ({len(surprising)}):")
            for rel in surprising:
                print(f"    {rel}{'   <-- FROZEN DIR, FAILURE' if rel in fatal_added else ''}")

    bad = bool(changed or missing or fatal_added)
    print(
        "\nVERDICT: " + ("P5 BASELINE ALTERED -- P6 constraint 1 violated" if bad
                          else "P5 baseline intact")
        + f"  ({ok}/{len(baseline)} files bit-identical"
        + (f", {len(p6_added)} P6 files added" if p6_added else "")
        + ")"
    )
    return 1 if bad else 0


if __name__ == "__main__":
    raise SystemExit(main())
