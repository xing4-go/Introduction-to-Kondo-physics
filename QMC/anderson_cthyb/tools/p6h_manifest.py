"""P6-H Task 1 -- build the immutable P6 artifact manifest.

What this is for
----------------
P6-G found that ``tools/p6_baseline_check.py`` cannot see *additions* under ``docs/``: its
``TRACKED_DIRS`` omits that directory, so although the 84 P5-era ``docs/`` files *in* the baseline
are hashed and protected, every one of the 35 ``docs/`` files created during P6 -- criteria,
decision reports, the ED oracle JSON -- fell outside the freeze entirely.  A P6-era document could
be edited, or rewritten outright, and the check would still print ``P5 baseline intact``.

The P5 baseline covers what P5 *was*.  Nothing covered what P6 *added*.  This manifest is the
missing half: it records the SHA-256 of every P6-era artifact, so that later stages can certify the
P6 documents and tools the way the existing check certifies the P5 files.

Scope
-----
Every file under the repository's tracked directories that the P5 baseline does **not** already
list -- i.e. everything P6 created or modified into existence -- plus the P5 baseline file itself,
which is the trust root.  ``src/`` and ``tests/`` are covered by the existing check's frozen-dir
rule and are included here as well, so a single verification pass reports both halves.

What this manifest can and cannot claim
---------------------------------------
**It cannot retroactively prove that earlier criteria were immutable.**  A hash recorded *now*
attests to the file's content *now*.  If ``docs/P6_G_criteria.md`` had been edited between the P6-G
runs and this manifest's creation, the hash below would faithfully record the edited bytes and give
no sign that anything happened.  The P6-G criteria file's own self-recorded ``criteria_sha256``
(inside ``results/p6g_ladder_analysis.json``, written *before* the analysis ran) is the only
evidence in the repository that it was fixed at the time, and it is evidence about that one file.

The historical gap is therefore **open and unfixable**: for the P6-A..P6-G criteria and reports
there is no contemporaneous hash anywhere.  The manifest converts an *unbounded* gap into a *dated*
one -- from its creation onwards, tampering is detectable; before it, tampering would have been
undetectable and remains unprovable either way.  This distinction is stated in the manifest header
itself so that a reader of the file cannot mistake it for a stronger claim.

Usage
-----
    python tools/p6h_manifest.py                  # write the manifest
    python tools/p6h_manifest.py --list           # print scope, write nothing
    python tools/p6h_manifest.py --out PATH
"""

from __future__ import annotations

import argparse
import hashlib
import os
import sys
from datetime import datetime, timezone

_HERE = os.path.dirname(os.path.abspath(__file__))
_ROOT = os.path.dirname(_HERE)

__all__ = ["ROOT", "DEFAULT_MANIFEST", "SCOPE_DIRS", "sha256_file", "p5_baseline", "collect"]

ROOT = _ROOT
DEFAULT_MANIFEST = os.path.join(ROOT, "checkpoints", "P6_H_manifest", "p6_artifacts_sha256.txt")
P5_BASELINE = os.path.join(ROOT, "checkpoints", "P6_baseline", "p5_baseline_sha256.txt")

#: Directories walked for the manifest.  ``docs`` is here and is the point of the exercise.
SCOPE_DIRS = ("src", "tools", "tests", "config", "results", "logs", "docs", "checkpoints")

#: Never manifest these.  The manifest cannot contain its own hash, and ``__pycache__`` is not an
#: artifact.  Everything else in scope is recorded, including the P5 baseline (the trust root).
EXCLUDE_SUFFIXES = (".pyc", ".pyo")
EXCLUDE_DIR_PARTS = ("__pycache__",)


def sha256_file(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def p5_baseline(path: str = None) -> dict:
    """``{relpath: sha256}`` for the frozen P5 baseline."""
    path = path or P5_BASELINE
    out = {}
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


def _excluded(rel: str) -> bool:
    if any(part in EXCLUDE_DIR_PARTS for part in rel.split("/")):
        return True
    return rel.endswith(EXCLUDE_SUFFIXES)


def collect(manifest_path: str = None) -> list:
    """Every in-scope file, as sorted repository-relative POSIX paths.

    The P5 baseline's own 133 entries are *included*: they are what the other checker verifies, and
    recording them here means a single manifest describes the whole repository state at creation.
    The new-file distinction is preserved by the ``in_p5_baseline`` flag in the written file.
    """
    manifest_path = os.path.abspath(manifest_path or DEFAULT_MANIFEST)
    found = []
    for d in SCOPE_DIRS:
        full = os.path.join(ROOT, d)
        if not os.path.isdir(full):
            continue
        for root, _dirs, names in os.walk(full):
            for n in names:
                p = os.path.join(root, n)
                rel = os.path.relpath(p, ROOT).replace(os.sep, "/")
                if _excluded(rel):
                    continue
                if os.path.abspath(p) == manifest_path:
                    continue          # a manifest cannot contain its own hash
                found.append(rel)
    return sorted(set(found))


HEADER = """\
# P6-H Task 1 -- immutable P6 artifact manifest.  Generated by tools/p6h_manifest.py.
#
# WHAT THIS ATTESTED TO AT CREATION: the SHA-256 of every file below, as of the timestamp on the
# next line.  Verify with:  python tools/p6h_provenance_check.py
#
# WHAT IT CANNOT CLAIM -- read before citing this file.
#   A hash recorded now attests to the file's content NOW.  It is NOT evidence that the file was
#   never modified earlier.  If a criteria document had been edited between the P6-G runs and the
#   creation of this manifest, the hash below would faithfully record the edited bytes and give no
#   indication that anything had happened.
#
#   This matters because of a gap found in P6-G: tools/p6_baseline_check.py does not walk docs/, so
#   the 35 docs/ files created during P6 were never covered by any freeze, and neither were the
#   tools/p6_*.py scripts.  For those files there is no contemporaneous hash anywhere in the
#   repository, so their immutability during P6-A..P6-G is UNPROVABLE -- not disproved, unprovable.
#   The only partial exception is docs/P6_G_criteria.md, whose hash was self-recorded inside
#   results/p6g_ladder_analysis.json at analysis time (see that file's "criteria_sha256").
#
#   The manifest converts an unbounded gap into a dated one: from the timestamp below onward,
#   modification of any listed file is detectable.  Before it, it is not, and no reader should
#   treat the two periods as equally attested.
#
# FORMAT:  <sha256>  <relpath>
#   Files are grouped by whether the P5 baseline already covered them.  Both groups are verified;
#   the split records which half of the repository was previously unprotected.
#
# Generated: {created}
# Files: {n_total} total ({n_baseline} already in the P5 baseline, {n_new} previously uncovered)
# Repository root (absolute paths are NOT recorded: the manifest is portable across checkouts)
"""


def build(out_path: str = None, *, quiet: bool = False) -> dict:
    out_path = os.path.abspath(out_path or DEFAULT_MANIFEST)
    baseline = p5_baseline()
    files = collect(out_path)
    created = datetime.now(timezone.utc).isoformat()

    entries = [(rel, sha256_file(os.path.join(ROOT, rel))) for rel in files]
    in_base = [(r, h) for r, h in entries if r in baseline]
    new = [(r, h) for r, h in entries if r not in baseline]

    os.makedirs(os.path.dirname(out_path), exist_ok=True)
    with open(out_path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(HEADER.format(created=created, n_total=len(entries),
                               n_baseline=len(in_base), n_new=len(new)))
        fh.write(f"\n# --- covered by the P5 baseline ({len(in_base)}) ---\n")
        for rel, h in in_base:
            fh.write(f"{h}  {rel}\n")
        fh.write(f"\n# --- NOT covered before this manifest ({len(new)}) ---\n")
        for rel, h in new:
            fh.write(f"{h}  {rel}\n")
        fh.flush()
        os.fsync(fh.fileno())

    info = {"created_utc": created, "path": out_path, "files": len(entries),
            "in_p5_baseline": len(in_base), "previously_uncovered": len(new)}
    if not quiet:
        print(f"wrote {os.path.relpath(out_path, ROOT).replace(os.sep, '/')}")
        print(f"  {len(entries)} files: {len(in_base)} already in the P5 baseline, "
              f"{len(new)} previously uncovered")
    return info


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", default=DEFAULT_MANIFEST)
    ap.add_argument("--list", action="store_true", help="print the scope and exit")
    ap.add_argument("--quiet", action="store_true")
    args = ap.parse_args(argv)

    if args.list:
        baseline = p5_baseline()
        files = collect(args.out)
        new = [f for f in files if f not in baseline]
        print(f"scope: {', '.join(SCOPE_DIRS)}")
        print(f"  {len(files)} files in scope, {len(new)} not in the P5 baseline")
        for f in new:
            print(f"    {f}")
        return 0

    build(args.out, quiet=args.quiet)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
