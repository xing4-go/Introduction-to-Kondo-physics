"""P7-A1R section 5 -- run the COMPLETE test suite and parse its summary order-independently.

Why this tool exists (the recorded defect)
------------------------------------------
``tools/p7a1_regression.py`` (the P7-A1 instrument) built its body as ``stdout + stderr`` and
then took **the last line of that concatenation** as the summary::

    last = out.strip().splitlines()[-1]
    has_summary = any(w in last for w in ("passed", "failed", "error", "no tests ran"))

On this host that rule fails.  ``import gmpy2`` raises ``ImportError`` (DLL load failed,
``0xc0000139``), pytest's faulthandler prints a fatal-exception **stack** to stderr, and stderr is
concatenated *after* stdout -- so the last line is always a frame of that stack.  The recorded log
``results/p7a1_regression_tests.txt`` is the proof rather than the claim: its body contains

    line 55:  1 failed, 203 passed in 1278.67s (0:21:18)

and its header, written by that very run, says::

    # Exit code:  1
    # Summary:    *** NO SUMMARY LINE -- RESULT UNKNOWN ***

So the P7-A1 record contains its own summary and, in the same file, declares the summary unknown.
The run's *result* was never in doubt (the exit code is 1 either way) -- what was lost is the
count, and a log whose result is unknown is not evidence.

What this tool does differently
-------------------------------
1. **The parser cannot miss the summary and does not care about stream order.**
   ``parse_summary`` never looks "at the end".  It scans *every* line of the text it is given and
   accepts a line only if, after removing the duration (``in 12.34s``), the parenthetical wall
   clock (``(0:21:18)``), every ``N <status>`` token and all separators, **nothing is left**.  A
   traceback frame, a ``FAILED tests/x.py::y - assert 1 == 2`` line and a
   ``==== warnings summary ====`` header all fail that test; the real summary line passes it.
   The last qualifying line wins, which is where pytest puts it.
   The tool then parses stdout+stderr, stderr+stdout and stdout alone and **requires all three to
   agree** -- so "regardless of stderr ordering" is a checked property of the run, not a claim
   about the code.
2. **No quiet flag, no truncated traceback.**  ``pyproject.toml`` sets ``addopts = "-q"``; this
   tool passes ``-o addopts=`` to clear it and adds ``-ra``, so the per-test progress line, the
   file headers, the short summary (with every skip reason) and the decorated final summary are
   all present.  ``--tb=short`` is *not* passed, so a failure prints its traceback in full.
   (To be exact about the record: ``-q`` alone does **not** suppress pytest's summary line -- the
   historical log shows the summary survived it.  The defect was purely the parser's last-line
   rule.  ``-q`` is dropped here because section 5 asks for the full terminal summary, not because
   it was the cause.)
3. **It runs the complete suite**, ``tests/`` -- all of it, not the P7-A1 subset.  The authorization
   says "the complete test suite"; a subset is not the suite.
4. **It records the environment and the file hashes of every test module**, because a numeric
   difference and a numpy-version difference are not the same finding, and because the log is the
   only place both can be seen together.

The log is written in labelled sections: header, the parser gates, stdout verbatim, stderr
verbatim, and finally the historical ordering ``stdout + stderr`` for continuity with the
P7-A1 record.  Both streams are preserved *in their own order* rather than only as an anonymous
concatenation, so a reader can always tell which stream a line came from.

Usage::

    python -I tools/p7a1r_regression.py --selftest          # parser proofs, no pytest (~seconds)
    python -I tools/p7a1r_regression.py                     # the complete suite
    python -I tools/p7a1r_regression.py --extra -x         # extra pytest args, recorded verbatim
"""

from __future__ import annotations

import argparse
import hashlib
import os
import platform
import re
import subprocess
import sys
import time
from datetime import datetime, timezone

_HERE = os.path.dirname(os.path.abspath(__file__))
_ROOT = os.path.dirname(_HERE)

HISTORICAL = os.path.join(_ROOT, "results", "p7a1_regression_tests.txt")
DEFAULT_OUT = os.path.join(_ROOT, "results", "p7a1r_regression_tests.txt")

#: ``583 passed``, ``1 failed``, ``2 errors``, ``3 warnings``, ``1 deselected``, ...
COUNT_TOKEN_RE = re.compile(
    r"(\d+)\s+(passed|failed|errors?|skipped|xfailed|xpassed|deselected|warnings?)\b"
)
CANONICAL = {
    "passed": "passed", "failed": "failed", "error": "errors", "errors": "errors",
    "skipped": "skipped", "xfailed": "xfailed", "xpassed": "xpassed",
    "deselected": "deselected", "warning": "warnings", "warnings": "warnings",
}
DURATION_RE = re.compile(r"\bin\s+\d+(?:\.\d+)?\s*s\b")
#: pytest appends the wall clock to the summary when the run was long: ``... (0:21:18)``.
PAREN_TIME_RE = re.compile(r"\(\s*\d+:\d{2}:\d{2}\s*\)")
COLLECTED_RE = re.compile(r"collected\s+(\d+)\s+items?\b")
NO_TESTS_RE = re.compile(r"\bno tests ran\b")
STATUS_WORDS = ("passed", "failed", "error", "no tests ran", "deselected", "skipped")

#: Section-5 statuses, in the order the authorization lists them.
STATUS_ORDER = ("passed", "failed", "skipped", "errors", "xfailed", "xpassed", "deselected",
                "warnings")


class ParseError(AssertionError):
    """Raised when a text contains no line that can be a pytest summary."""


def _canon_counts(tokens) -> dict:
    out: dict[str, int] = {}
    for count, word in tokens:
        out[CANONICAL[word.lower()]] = out.get(CANONICAL[word.lower()], 0) + int(count)
    return out


def _residue(s: str) -> str:
    """Everything on a candidate summary line that is *not* a count, a duration or a separator."""
    body = PAREN_TIME_RE.sub("", s)
    body = DURATION_RE.sub("", body)
    body = COUNT_TOKEN_RE.sub("", body)
    return re.sub(r"[\s,;:.]+", "", body)


def parse_summary(text: str, *, require: bool = True) -> dict:
    """Find pytest's terminal summary in ``text`` **without reference to line position**.

    A line qualifies iff it carries at least one ``N <status>`` token *and* nothing survives
    removal of the duration, the parenthetical wall clock, those tokens and all separators.
    ``no tests ran`` is accepted on the same terms with no count tokens.

    Returns a dict with the chosen line, its index, the counts, the duration, the collected count
    and the number of lines that qualified (a well-formed pytest run has exactly one).
    """
    candidates: list[tuple[int, str, dict, str]] = []
    for i, raw in enumerate(text.splitlines()):
        s = raw.strip().strip("=").strip()
        if not s:
            continue
        if NO_TESTS_RE.search(s) and _residue(s) == "":
            candidates.append((i, s, {}, "no-tests-ran"))
            continue
        tokens = COUNT_TOKEN_RE.findall(s)
        if not tokens:
            continue
        if _residue(s) == "":
            candidates.append((i, s, _canon_counts(tokens), "bare-count-line"))

    if not candidates:
        if require:
            raise ParseError(
                "no pytest summary line found: no line in this text reduces to nothing after "
                "removing the duration, the wall clock, the N <status> tokens and separators"
            )
        return {"found": False, "line": None, "line_index": None, "counts": {},
                "duration_s": None, "collected": None, "no_tests_ran": False,
                "n_qualified_lines": 0, "qualified_line_indices": []}

    idx, line, counts, rule = candidates[-1]
    m = DURATION_RE.search(line)
    duration = float(re.search(r"\d+(?:\.\d+)?", m.group(0)).group(0)) if m else None
    m = COLLECTED_RE.search(text)
    return {
        "found": True,
        "line": line,
        "line_index": idx,
        "rule": rule,
        "counts": counts,
        "total_counted": sum(counts.values()),
        "duration_s": duration,
        "collected": int(m.group(1)) if m else None,
        "no_tests_ran": rule == "no-tests-ran",
        "n_qualified_lines": len(candidates),
        "qualified_line_indices": [c[0] for c in candidates],
    }


def historical_last_line_rule(text: str) -> str:
    """The P7-A1 rule, reproduced verbatim: the last line of the concatenation."""
    stripped = text.strip()
    return stripped.splitlines()[-1] if stripped else ""


def _last_line_rule_recognised(text: str) -> bool:
    last = historical_last_line_rule(text)
    return any(w in last for w in STATUS_WORDS)


def stream_blocks(body: str) -> tuple[str, str]:
    """Split a recorded log body into (stdout block, stderr block) at the first blank-line break
    that is followed by a line which cannot be pytest progress output.

    Only used for the historical file, whose two streams were concatenated without a marker.  The
    live run keeps the streams apart and does not need this.
    """
    lines = body.splitlines()
    for i, line in enumerate(lines):
        s = line.strip()
        if s.startswith("File \"") or s.startswith("Current thread") or \
                "Windows fatal exception" in s or "Fatal Python error" in s:
            return "\n".join(lines[:i]), "\n".join(lines[i:])
    return body, ""


def split_recorded_log(recorded: str) -> tuple[str, str]:
    """Split a recorded log into (header block, run body).

    The header is the leading run of lines that begin with ``#``.  Partitioning on a blank line
    is **wrong** for these logs -- pytest's own stdout contains blank lines, so the first
    ``"\\n\\n"`` can fall inside the run output and would silently drop the summary line out of
    the body.  That failure mode is exactly how a "the parser cannot find the summary" result
    could be manufactured by the harness rather than observed in the parser.
    """
    lines = recorded.splitlines()
    i = 0
    while i < len(lines) and lines[i].lstrip().startswith("#"):
        i += 1
    while i < len(lines) and not lines[i].strip():
        i += 1
    return "\n".join(lines[:i]), "\n".join(lines[i:])


# --------------------------------------------------------------------------- gates

def gate_stream_order(stdout: str, stderr: str) -> dict:
    """The section-5 requirement: the summary is found whatever the stderr ordering.

    Parses ``stdout+stderr``, ``stderr+stdout`` and ``stdout`` and requires all three to select
    the *same* summary line and the same counts.
    """
    orderings = {
        "stdout": stdout,
        "stdout+stderr": stdout + stderr,
        "stderr+stdout": stderr + stdout,
    }
    parsed = {}
    for name, text in orderings.items():
        try:
            parsed[name] = parse_summary(text)
        except ParseError as exc:
            parsed[name] = {"found": False, "error": str(exc), "line": None, "counts": {}}

    found = {k: v.get("found", False) for k, v in parsed.items()}
    lines = {k: v.get("line") for k, v in parsed.items()}
    counts = {k: v.get("counts") for k, v in parsed.items()}
    agree = (
        all(found.values())
        and len({v for v in lines.values()}) == 1
        and len({tuple(sorted(c.items())) for c in counts.values()}) == 1
    )
    return {
        "gate": "summary is recognised regardless of stderr ordering",
        "pass": bool(agree),
        "per_ordering": {k: {"found": v.get("found", False), "line": v.get("line"),
                             "counts": v.get("counts")} for k, v in parsed.items()},
        "stderr_is_non_empty": bool(stderr.strip()),
        "vacuous_if_stderr_empty": not bool(stderr.strip()),
    }


def gate_last_line_rule(stdout: str, stderr: str) -> dict:
    """Demo/regression hook for the historical defect: does the old rule work on this run?"""
    last = historical_last_line_rule(stdout + stderr)
    ok = _last_line_rule_recognised(stdout + stderr)
    return {
        "gate": "the historical last-line rule is recorded, not used",
        "pass": True,          # never a failure condition: this run may legitimately end on stdout
        "old_rule_would_have_recognised_the_summary": bool(ok),
        "old_rule_last_line": last[:160],
    }


def gate_exit_code(exit_code: int, summary: dict, collected: int | None) -> dict:
    """The exit code must be explainable by the counts, or the run is anomalous."""
    counts = summary.get("counts", {})
    failed = counts.get("failed", 0) + counts.get("errors", 0)
    if exit_code == 0:
        explanation = "no failures and no errors, as the counts say" if failed == 0 else \
            f"ANOMALOUS: exit 0 but the counts report {failed} failed/errored"
        ok = failed == 0
    elif exit_code == 1:
        ok = failed > 0
        explanation = ("failures or errors present, as the counts say" if ok else
                       "ANOMALOUS: exit 1 but the counts report no failure and no error")
    elif exit_code == 5:
        ok = bool(summary.get("no_tests_ran")) or collected == 0
        explanation = ("no tests were collected" if ok else
                       "ANOMALOUS: exit 5 (no tests ran) but the summary is not 'no tests ran'")
    else:
        ok = False
        explanation = f"ANOMALOUS: exit {exit_code} is not a documented pytest outcome"
    return {"gate": "exit code is explained by the summary counts", "pass": bool(ok),
            "exit_code": exit_code, "failed_plus_errors": failed, "explanation": explanation}


def gate_counts_vs_collected(summary: dict) -> dict:
    """``passed + failed + errors + skipped + deselected + xfailed + xpassed`` vs ``collected``."""
    collected = summary.get("collected")
    counted = sum(summary.get("counts", {}).get(k, 0)
                  for k in ("passed", "failed", "errors", "skipped", "deselected",
                            "xfailed", "xpassed"))
    if collected is None:
        return {"gate": "test counts account for every collected test", "pass": True,
                "collected": None, "counted": counted,
                "note": "no 'collected N items' line (usually a collection error); not checked"}
    residual = collected - counted
    return {"gate": "test counts account for every collected test", "pass": residual == 0,
            "collected": collected, "counted": counted, "residual": residual}


# --------------------------------------------------------------------------- self-test

def selftest(verbose: bool = True) -> int:
    """Prove the parser on the recorded P7-A1 log -- the file the old rule failed on."""
    if not os.path.isfile(HISTORICAL):
        print(f"self-test FAIL: historical log not found at {HISTORICAL}")
        return 1
    with open(HISTORICAL, encoding="utf-8") as fh:
        recorded = fh.read()
    header, body = split_recorded_log(recorded)
    if not body.strip():
        print("self-test FAIL: could not locate the run body in the recorded log")
        return 1
    stdout_block, stderr_block = stream_blocks(body)

    checks: list[tuple[str, bool, str]] = []

    # (1) the old run declared its own result unknown, in a file that contains the result.
    declared_unknown = "NO SUMMARY LINE -- RESULT UNKNOWN" in header
    checks.append(("the recorded header declares the summary UNKNOWN", declared_unknown,
                   "found in results/p7a1_regression_tests.txt" if declared_unknown
                   else "string absent"))

    # (2) the old rule fails on it, and here is the line it returns instead.
    old_ok = _last_line_rule_recognised(body)
    old_line = historical_last_line_rule(body)
    checks.append(("the historical last-line rule fails on the same bytes", not old_ok,
                   f"it returned {old_line[:90]!r}"))
    checks.append(("the old rule's returned line is a traceback frame, not a summary",
                   ("File " in old_line or "line " in old_line),
                   f"{old_line[:90]!r}"))

    # (3) the fixed parser recovers the summary from those bytes.
    try:
        got = parse_summary(body)
    except ParseError as exc:
        checks.append(("the fixed parser recovers the summary", False, str(exc)))
        got = {"counts": {}, "line": None}
    else:
        want = {"failed": 1, "passed": 203}
        checks.append(("the fixed parser recovers the summary as 1 failed / 203 passed",
                       got["counts"] == want, f"parsed {got['counts']} from {got['line']!r}"))
        checks.append(("the parsed duration is 1278.67 s",
                       abs((got["duration_s"] or 0.0) - 1278.67) < 1e-6,
                       f"duration_s={got['duration_s']}"))

    # (4) order independence on those bytes: stdout-block-first and stderr-block-first.
    try:
        a = parse_summary(stdout_block + "\n" + stderr_block)
        b = parse_summary(stderr_block + "\n" + stdout_block)
        same = a["counts"] == b["counts"] and a["line"] == b["line"]
        checks.append(("both stream orderings of the historical body give the same summary", same,
                       f"A={a['counts']}  B={b['counts']}"))
    except ParseError as exc:
        checks.append(("both stream orderings of the historical body give the same summary", False,
                       str(exc)))

    # (5) negative controls: lines that must NOT be mistaken for a summary.
    negatives = [
        'FAILED tests/test_x.py::test_y - assert 1 == 2, got 3 errors',
        '  File "D:\\anaconda\\Lib\\site-packages\\pluggy\\_hooks.py", line 513 in __call__',
        "=========================== warnings summary ===========================",
        "=================================== FAILURES ===================================",
        "E   AssertionError: 4 of 583 tests failed",
    ]
    fps = []
    for line in negatives:
        try:
            parse_summary(line, require=True)
        except ParseError:
            continue
        fps.append(line)
    checks.append(("negative controls are not mistaken for a summary", not fps,
                   f"{len(negatives)} controls, {len(fps)} false positives: {fps}"))

    ok = all(c[1] for c in checks)
    if verbose:
        print("P7-A1R section 5 -- parser self-test against the recorded P7-A1 log")
        print(f"  file: {os.path.relpath(HISTORICAL, _ROOT)}")
        print(f"  body: {len(body.splitlines())} lines, stdout block "
              f"{len(stdout_block.splitlines())}, stderr block {len(stderr_block.splitlines())}")
        for name, passed, detail in checks:
            print(f"  [{'PASS' if passed else 'FAIL'}] {name}")
            print(f"         {detail}")
        print(f"\n  self-test: {'PASS' if ok else 'FAIL'} ({sum(c[1] for c in checks)}/{len(checks)})")
    return 0 if ok else 1


# --------------------------------------------------------------------------- provenance

def environment() -> str:
    import numpy
    import scipy

    lines = [
        f"python       {sys.version.split()[0]}  ({platform.python_implementation()})",
        f"numpy        {numpy.__version__}",
        f"scipy        {scipy.__version__}",
        f"pytest       {_pytest_version()}",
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
        lines.append("      STATUS_ENTRYPOINT_NOT_FOUND).  That is a SPEED difference only -- libmp")
        lines.append("      is exact at the requested dps either way -- and it is the reason pytest's")
        lines.append("      faulthandler prints a fatal-exception stack AT IMPORT on every run.  That")
        lines.append("      stack goes to STDERR and is NOT a test failure.  It is preserved verbatim")
        lines.append("      below rather than suppressed, because -p no:faulthandler would also hide")
        lines.append("      a genuine hard crash.  It is also exactly what defeated the P7-A1")
        lines.append("      parser, which read the last line of stdout + stderr.")
    except Exception as exc:   # pragma: no cover - provenance only
        lines.append(f"mpmath       unavailable: {exc!r}")
    return "\n".join(lines)


def _pytest_version() -> str:
    try:
        import pytest
        return pytest.__version__
    except Exception:   # pragma: no cover
        return "unavailable"


def sha256_of(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 16), b""):
            h.update(block)
    return h.hexdigest()


def test_module_hashes() -> list[tuple[str, str]]:
    tests_dir = os.path.join(_ROOT, "tests")
    out = []
    for name in sorted(os.listdir(tests_dir)):
        if name.endswith(".py"):
            out.append((f"tests/{name}", sha256_of(os.path.join(tests_dir, name))))
    return out


# --------------------------------------------------------------------------- main

def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", default=DEFAULT_OUT)
    ap.add_argument("--selftest", action="store_true",
                    help="run only the parser proofs against the recorded P7-A1 log")
    ap.add_argument("--extra", nargs="*", default=[],
                    help="extra pytest arguments, recorded verbatim in the header")
    ap.add_argument("--target", default="tests",
                    help="pytest target; defaults to the complete suite")
    args = ap.parse_args(argv)

    if args.selftest:
        return selftest()

    # -o addopts= clears pyproject's "-q"; -ra prints every skip/xfail reason.  No -q, no
    # --tb=short: section 5 forbids quiet flags and output truncation.
    cmd = [sys.executable, "-m", "pytest", args.target,
           "-p", "no:cacheprovider", "-o", "addopts=", "-ra", *args.extra]

    t0 = time.perf_counter()
    proc = subprocess.run(cmd, cwd=_ROOT, capture_output=True, text=True)
    wall = time.perf_counter() - t0
    stdout, stderr = proc.stdout or "", proc.stderr or ""

    # --- parse and gate
    gates: list[dict] = []
    try:
        summary = parse_summary(stdout)
        parse_error = None
    except ParseError as exc:
        summary, parse_error = {"found": False, "counts": {}, "collected": None,
                                "no_tests_ran": False, "line": None}, str(exc)
    gates.append({"gate": "the summary is found in stdout", "pass": summary["found"],
                  "detail": summary.get("line") or parse_error})
    gates.append(gate_stream_order(stdout, stderr))
    gates.append(gate_last_line_rule(stdout, stderr))
    gates.append(gate_exit_code(proc.returncode, summary, summary.get("collected")))
    gates.append(gate_counts_vs_collected(summary))

    # the self-test must also hold on the recorded file, on every run, not only on request
    gates.append({"gate": "the parser still recovers the recorded P7-A1 summary",
                  "pass": selftest(verbose=False) == 0,
                  "detail": "tools/p7a1r_regression.py --selftest"})

    all_pass = all(g["pass"] for g in gates)

    counts = summary.get("counts", {})
    status_line = ", ".join(f"{counts.get(k, 0)} {k}" for k in STATUS_ORDER if k in counts) \
        or "(no counts)"

    header = [
        "# P7-A1R section 5 -- COMPLETE regression suite",
        "# Generated by tools/p7a1r_regression.py",
        f"# Generated:      {datetime.now(timezone.utc).isoformat()}",
        f"# Command:        {' '.join(cmd)}",
        f"# Target:         {args.target}   (the complete suite, not a subset)",
        f"# CWD:            {_ROOT}",
        f"# Exit code:      {proc.returncode}",
        f"# Wall clock:     {wall:.2f} s",
        f"# Summary line:   {summary.get('line') if summary['found'] else '*** NOT FOUND ***'}",
        f"# Collected:      {summary.get('collected')}",
        f"# Passed:         {counts.get('passed', 0)}",
        f"# Failed:         {counts.get('failed', 0)}",
        f"# Errors:         {counts.get('errors', 0)}",
        f"# Skipped:        {counts.get('skipped', 0)}",
        f"# xfailed:        {counts.get('xfailed', 0)}",
        f"# xpassed:        {counts.get('xpassed', 0)}",
        f"# Deselected:     {counts.get('deselected', 0)}",
        f"# Warnings:       {counts.get('warnings', 0)}",
        "#",
        "# What changed relative to tools/p7a1_regression.py:",
        "#   * the target is tests/ -- the complete suite, not the seven P7-A1 modules;",
        "#   * -o addopts= removes pyproject's '-q' and -ra adds every skip/xfail reason,",
        "#     so the per-test progress line, the file headers and the decorated final",
        "#     summary are all present (--tb=short is gone, so failures print in full);",
        "#   * the summary is parsed by line CONTENT, not by line POSITION, and the tool",
        "#     requires stdout+stderr, stderr+stdout and stdout alone to agree.",
        "#   NOTE ON THE RECORD: '-q' was NOT the cause of the P7-A1 result being lost --",
        "#     its summary line survived -q and is present in that log at body line 55.",
        "#     The cause was the last-line rule, which read the faulthandler stack on",
        "#     stderr.  -q is dropped here because section 5 asks for the full summary.",
        "#",
        "# Parser gates:",
    ]
    for g in gates:
        header.append(f"#   [{'PASS' if g['pass'] else 'FAIL'}] {g['gate']}")
        for k, v in g.items():
            if k in ("gate", "pass"):
                continue
            header.append(f"#          {k}: {v}")
    header += [
        "#",
        f"# ALL PARSER GATES: {'PASS' if all_pass else 'FAIL'}",
        "#",
        "# Environment:",
    ]
    header += ["#   " + line if line else "#" for line in environment().splitlines()]
    header += ["#", "# Test module hashes (sha256), so that the suite under test is identified:"]
    for name, digest in test_module_hashes():
        header.append(f"#   {digest}  {name}")
    header += [
        "#",
        "# This log is the section-5 evidence.  It is NOT the provenance lock: file-level",
        "# immutability is certified against the accepted manifests by the checkpoint tool.",
        "# A test log cannot see an edit.",
        "",
        "#" + "=" * 78,
        "# STDOUT, verbatim, in its own order",
        "#" + "=" * 78,
    ]
    doc = "\n".join(header) + "\n"
    doc += stdout
    if not stdout.endswith("\n"):
        doc += "\n"
    doc += "\n#" + "=" * 78 + "\n# STDERR, verbatim, in its own order\n#" + "=" * 78 + "\n"
    doc += stderr if stderr else "(empty)\n"
    if stderr and not stderr.endswith("\n"):
        doc += "\n"
    doc += ("\n#" + "=" * 78 + "\n"
            "# stdout + stderr, the historical ordering, for continuity with\n"
            "# results/p7a1_regression_tests.txt\n#" + "=" * 78 + "\n")
    doc += stdout + stderr

    os.makedirs(os.path.dirname(args.out), exist_ok=True)
    with open(args.out, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(doc)

    print(f"command        {' '.join(cmd)}")
    print(f"exit code      {proc.returncode}")
    print(f"wall clock     {wall:.2f} s")
    print(f"collected      {summary.get('collected')}")
    print(f"summary line   {summary.get('line') if summary['found'] else '*** NOT FOUND ***'}")
    print(f"counts         {status_line}")
    for g in gates:
        print(f"  [{'PASS' if g['pass'] else 'FAIL'}] {g['gate']}")
    print(f"ALL GATES      {'PASS' if all_pass else 'FAIL'}")
    try:
        shown_out = os.path.relpath(args.out, _ROOT)
    except ValueError:          # --out on another drive (e.g. a TEMP probe); show it absolute
        shown_out = os.path.abspath(args.out)
    print(f"wrote          {shown_out}")

    if not all_pass:
        print("\nlast 60 lines of stdout:")
        for line in stdout.strip().splitlines()[-60:]:
            print("  " + line)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
