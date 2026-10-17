"""P5-R2: does the repaired scan reproduce the pre-repair scan's solver output bit for bit?

Why this exists
---------------
P5's first gate run failed on
``tests/test_p4_hartree_fock.py::test_the_ct_hyb_solver_does_not_import_hartree_fock``:
``src/phase_scan.py`` imported ``hartree_fock`` and embedded an ``hf`` block in every scan record
(``AssertionError: the solver imports the HF benchmark: ['phase_scan.py']``).  The repair moved the
comparison to ``tools/p5_hf.py`` and removed the ``hf`` key from the record, which changes
``run_point``'s output and therefore invalidates the delivered artifact: the file on disk was
produced by a revision that no longer exists.

Re-running the scan makes the delivered file come from the delivered code, but on its own that
would leave an open question -- did anything else move?  A key was removed from a dict; the Monte
Carlo underneath it was not touched.  This script answers that with a comparison rather than with a
claim: it diffs the two files field by field, ignoring only ``hf``, and asserts **bitwise** equality
of every remaining number.  Bitwise, not approximate, because the chains are seeded explicitly and
the sampler consumes no wall-clock or OS entropy -- if the solver is deterministic then two runs at
the same seeds must agree in every bit, and if they do not, that is the finding, not noise to be
tolerated with a tolerance.

The pre-repair file is preserved at
``checkpoints/P5R_baseline/pre_repair_artifacts/p5_coarse.jsonl``.

Usage
-----
    python docs/P5R2_reproducibility_check.py \
        --before checkpoints/P5R_baseline/pre_repair_artifacts/p5_coarse.jsonl \
        --after  results/p5_coarse.jsonl
"""

from __future__ import annotations

import argparse
import json
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "src"))

import phase_scan as ps  # noqa: E402

#: Fields present before the repair and deliberately absent now.  Naming them one by one rather
#: than dropping every key that differs means an *unexpected* disappearance is a failure.
REMOVED = ("hf",)

#: Fields excluded for a different reason: they are not computed quantities at all.  ``wall_seconds``
#: is ``time.time()`` around the point's sampler run -- a measurement of the machine and of how
#: loaded it was, not of the model.  Two runs of a deterministic sampler on a busy machine *must*
#: disagree here, and a check that flagged it would be reporting the weather.
#:
#: Excluded by name, and both names are printed in the result, so the scope of the comparison is
#: visible rather than implied.  This is the only exclusion besides ``REMOVED``: on the first run
#: of this script the diff was 25 differences across 25 points, exactly one per point, all of them
#: this field -- which is itself the evidence that nothing else moved.
NOT_COMPUTED = ("wall_seconds",)

IGNORED = REMOVED + NOT_COMPUTED


def load(path: str) -> dict:
    scan = ps.read_scan(path)
    if scan["manifest"] is None:
        raise SystemExit(f"{path}: no manifest")
    return scan["points"]


def leaves(obj, skip=()) -> int:
    """How many scalar values a record holds, ignoring ``skip``.  Counted, not estimated, so the
    reported scope of the comparison is the real one rather than the number of top-level keys."""
    if isinstance(obj, dict):
        return sum(leaves(v, ()) for k, v in obj.items() if k not in skip)
    if isinstance(obj, list):
        return sum(leaves(v, ()) for v in obj)
    return 1


def diff(a, b, path: str, out: list, counted: list) -> None:
    """Recursively record every difference between ``a`` and ``b`` at ``path``.

    ``counted`` is a one-element accumulator holding the number of scalar values compared; it is a
    list rather than an int so the recursion can mutate it without a return value.
    """
    if type(a) is not type(b) and not (isinstance(a, (int, float)) and isinstance(b, (int, float))):
        out.append((path, f"type {type(a).__name__} -> {type(b).__name__}"))
        return
    if isinstance(a, dict):
        for k in sorted(set(a) | set(b)):
            if k in IGNORED and k in a and k in b:
                continue
            if k in REMOVED and k not in b:
                continue
            if k not in a:
                out.append((f"{path}.{k}", "added"))
            elif k not in b:
                out.append((f"{path}.{k}", "removed"))
            else:
                diff(a[k], b[k], f"{path}.{k}", out, counted)
    elif isinstance(a, list):
        if len(a) != len(b):
            out.append((f"{path}[]", f"length {len(a)} -> {len(b)}"))
            return
        for i, (x, y) in enumerate(zip(a, b)):
            diff(x, y, f"{path}[{i}]", out, counted)
    else:
        counted[0] += 1
        if a != b:
            if isinstance(a, float) and isinstance(b, float):
                out.append((path, f"{a!r} -> {b!r}  (|d| = {abs(a - b):.3e})"))
            else:
                out.append((path, f"{a!r} -> {b!r}"))


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--before", required=True)
    ap.add_argument("--after", required=True)
    args = ap.parse_args(argv)

    before, after = load(args.before), load(args.after)
    print(f"before: {args.before}  ({len(before)} points)")
    print(f"after : {args.after}  ({len(after)} points)")

    only_before = sorted(set(before) - set(after))
    only_after = sorted(set(after) - set(before))
    if only_before or only_after:
        print(f"POINT SETS DIFFER: only-before={only_before} only-after={only_after}")
        return 1

    differences: list = []
    counted = [0]
    for key in sorted(before):
        diff(before[key], after[key], key, differences, counted)

    if differences:
        print(f"\n{len(differences)} FIELD DIFFERENCE(S) -- not a bitwise reproduction:")
        for path, what in differences[:60]:
            print(f"  {path}: {what}")
        if len(differences) > 60:
            print(f"  ... and {len(differences) - 60} more")
        return 1

    top_before = {k for rec in before.values() for k in rec}
    top_after = {k for rec in after.values() for k in rec}
    total = sum(leaves(rec, NOT_COMPUTED) for rec in before.values())
    print(
        f"\nBITWISE IDENTICAL: {counted[0]} scalar values compared over {len(before)} points, "
        f"every one of them equal to the bit."
    )
    print(f"  ({total} scalars are present in the two files; the difference is the "
          f"{len(before)} ``wall_seconds`` values, one per point.)")
    print(f"  excluded, deliberately absent now : {list(REMOVED)}")
    print(f"  excluded, not a computed quantity : {list(NOT_COMPUTED)}")
    print(
        "  The repair removed a benchmark block and changed no solver number.  Every observable,\n"
        "  error, tau_int, N_eff, acceptance rate, order histogram, sign, validation flag and\n"
        "  parameter is identical in every bit."
    )
    print(f"  before, top-level keys: {sorted(top_before)}")
    print(f"  after , top-level keys: {sorted(top_after)}")
    print(f"  the only difference is {sorted(top_before - top_after)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
