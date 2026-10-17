"""P7-A1 -- one recorded regression log for the whole stage, plus the accepted-instrument control.

Authorization section 9 asks for "automated tests; regression test logs".  This tool produces the
single recorded log, so that the numbers quoted in the stage documents come from one run with one
header rather than from whichever terminal scrollback happened to survive.

Two things it does that a bare ``pytest`` invocation does not
------------------------------------------------------------
1. **It records the accepted instrument alongside the new tests.**  ``test_lattice_measure_convention.py``
   is the accepted baseline's own measure-convention check -- the file the authorization's section 2.5
   preservation claim is really about.  Running it in the same process as the P7-A1 suite makes
   "the accepted instrument still passes" a line in the log rather than an assurance.
2. **It refuses to record a run that did not produce a summary line.**  ``pyproject.toml`` sets
   ``addopts = "-q"``; adding another ``-q`` on the command line would give ``-qq``, which suppresses
   pytest's terminal summary.  A log with no summary line looks like a clean run to a reader scanning
   for "failed" and is in fact a log whose result is unknown.  This tool detects that and fails.

The header records the environment because a P7-A1 numeric difference and a numpy-version difference
are not the same finding, and the log is the only place both can be seen together.

Usage::

    python -I tools/p7a1_regression.py [--out results/p7a1_regression_tests.txt]
"""

from __future__ import annotations

import argparse
import os
import platform
import subprocess
import sys
import time
from datetime import datetime, timezone

_HERE = os.path.dirname(os.path.abspath(__file__))
_ROOT = os.path.dirname(_HERE)

#: The P7-A1 suite, in authorization section-6 order, followed by the accepted control.
MODULES = (
    ("tests/test_p7a1_kernel.py", "auth V1, V2 -- continuous-bath kernel accuracy and "
                                  "antiperiodicity/endpoint conventions"),
    ("tests/test_p7a1_proposals.py", "auth V3, V4 -- proposal normalisation and "
                                     "forward/reverse consistency"),
    ("tests/test_p7a1_balance.py", "auth V5 -- detailed balance"),
    ("tests/test_p7a1_geometry.py", "auth V6, V7 -- complement and split_merge reversibility, "
                                    "segment-overlap identities"),
    ("tests/test_p7a1_limits.py", "auth V8, V9 -- spin and particle-hole symmetry, U = 0 and "
                                  "atomic limits"),
    ("tests/test_p7a1_regression.py", "auth V10 -- regression isolation from the accepted "
                                      "finite-bath solver"),
    ("tests/test_lattice_measure_convention.py", "CONTROL -- the accepted baseline's own "
                                                 "measure-convention instrument, unchanged"),
)


def environment() -> str:
    import numpy
    import scipy

    lines = [
        f"python       {sys.version.split()[0]}  ({platform.python_implementation()})",
        f"numpy        {numpy.__version__}",
        f"scipy        {scipy.__version__}",
        f"platform     {platform.platform()}",
        f"machine      {platform.machine()}",
    ]
    try:
        import mpmath
        import mpmath.libmp as lm
        lines.append(f"mpmath       {mpmath.__version__}  backend={getattr(lm, 'BACKEND', '?')}  "
                     f"gmpy={getattr(lm, 'gmpy', None)}")
        lines.append("")
        lines.append("NOTE  mpmath runs on its pure-Python libmp backend on this host: importing")
        lines.append("      gmpy2 raises ImportError (DLL load failed, 0xc0000139,")
        lines.append("      STATUS_ENTRYPOINT_NOT_FOUND).  This is a SPEED difference only -- libmp")
        lines.append("      is exact at the requested dps either way -- but it makes every")
        lines.append("      arbitrary-precision reference slow, and it is why pytest's faulthandler")
        lines.append("      prints a 'Windows fatal exception' stack at import.  That stack is NOT a")
        lines.append("      test failure.  It is left in this log rather than suppressed, because")
        lines.append("      -p no:faulthandler would also hide a genuine hard crash.")
    except Exception as exc:  # pragma: no cover - provenance only
        lines.append(f"mpmath       unavailable: {exc!r}")
    return "\n".join(lines)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", default=os.path.join(_ROOT, "results", "p7a1_regression_tests.txt"))
    ap.add_argument("--extra", nargs="*", default=[],
                    help="additional pytest arguments, recorded verbatim in the header")
    args = ap.parse_args(argv)

    modules = [m for m, _ in MODULES]
    # No -q: pyproject.toml already supplies one, and a second would suppress the summary line.
    cmd = [sys.executable, "-m", "pytest", *modules, "-p", "no:cacheprovider", "--tb=short",
           *args.extra]

    t0 = time.perf_counter()
    proc = subprocess.run(cmd, cwd=_ROOT, capture_output=True, text=True)
    wall = time.perf_counter() - t0
    out = (proc.stdout or "") + (proc.stderr or "")

    last = out.strip().splitlines()[-1] if out.strip() else ""
    has_summary = any(w in last for w in ("passed", "failed", "error", "no tests ran"))

    header = [
        "# P7-A1 regression log",
        "# Generated by tools/p7a1_regression.py",
        f"# Generated:  {datetime.now(timezone.utc).isoformat()}",
        f"# Command:    {' '.join(cmd)}",
        f"# CWD:        {_ROOT}",
        f"# Exit code:  {proc.returncode}",
        f"# Wall clock: {wall:.2f} s",
        f"# Summary:    {last if has_summary else '*** NO SUMMARY LINE -- RESULT UNKNOWN ***'}",
        "#",
        "# Modules, in authorization section-6 order:",
    ]
    for m, why in MODULES:
        header.append(f"#   {m:44s} {why}")
    header += [
        "#",
        "# Environment:",
    ]
    header += ["#   " + line if line else "#" for line in environment().splitlines()]
    header += [
        "#",
        "# Read the summary line, not the traceback at the top of the body: pytest's faulthandler",
        "# dumps the gmpy2 import failure on every run, and it is benign (see the NOTE above).",
        "#",
        "# This log covers the P7-A1 suite and the accepted measure instrument.  It is NOT the",
        "# provenance evidence: file-level immutability is certified by",
        "# tools/p7a1_checkpoint.py::no_accepted_src_module_modified against the P7-A0 manifest,",
        "# which is the only backward lock in this repository.  A test log cannot see an edit.",
        "",
    ]

    os.makedirs(os.path.dirname(args.out), exist_ok=True)
    with open(args.out, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\n".join(header))
        fh.write(out)
        if not out.endswith("\n"):
            fh.write("\n")

    print(f"exit code      {proc.returncode}")
    print(f"wall clock     {wall:.2f} s")
    print(f"summary line   {last if has_summary else '*** NONE -- RESULT UNKNOWN ***'}")
    print(f"wrote          {os.path.relpath(args.out, _ROOT)}")

    if proc.returncode != 0:
        print("\nlast 40 lines of the body:")
        for line in out.strip().splitlines()[-40:]:
            print("  " + line)
    return 0 if (proc.returncode == 0 and has_summary) else 1


if __name__ == "__main__":
    raise SystemExit(main())
