"""Shared test fixtures.

``src`` is put on ``sys.path`` here so that every test module can ``import model``,
``import atomic_exact``, ... without the package being installed.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest

SRC = Path(__file__).resolve().parents[1] / "src"
if str(SRC) not in sys.path:
    sys.path.insert(0, str(SRC))

# ``tools`` holds the independent reference implementations (e.g. ``p2_reference``) that the
# P2 tests compare against.  It is deliberately *not* ``src``: those modules must not be
# importable as part of the solver, so that "the benchmark shares no code with the
# implementation" stays checkable by reading the import graph.
TOOLS = Path(__file__).resolve().parents[1] / "tools"
if str(TOOLS) not in sys.path:
    sys.path.insert(0, str(TOOLS))

__all__ = ["ErrTracker", "assert_close", "SRC", "TOOLS"]


class ErrTracker:
    """Collect pointwise discrepancies for one comparison and assert them at the end.

    Every test that compares two independent evaluations routes its numbers through one of
    these, so the stage report can quote *the worst case and where it occurred* rather than an
    assertion that merely passed.  The criterion is pointwise,
    ``|got - ref| <= atol + rtol * max(|got|, |ref|)``, matching ``np.allclose``'s convention;
    the reported relative error is only meaningful where ``|ref|`` is well above ``atol``.
    """

    def __init__(self, name: str):
        self.name = name
        self._diff: list[np.ndarray] = []
        self._allowed: list[np.ndarray] = []
        self._labels: list[str] = []
        self.abs_max = 0.0
        self.rel_max = 0.0
        self.abs_at = "<none>"
        self.rel_at = "<none>"

    def add(self, got, ref, atol: float, rtol: float, label: str = "") -> None:
        got = np.atleast_1d(np.asarray(got, dtype=float))
        ref = np.atleast_1d(np.asarray(ref, dtype=float))
        if got.shape != ref.shape:
            raise AssertionError(f"{self.name}: shape mismatch {got.shape} vs {ref.shape}")
        diff = np.abs(got - ref)
        allowed = atol + rtol * np.maximum(np.abs(got), np.abs(ref))
        self._diff.append(diff)
        self._allowed.append(allowed)
        self._labels.append(label)

        i = int(np.argmax(diff))
        if not self._diff[:-1] or diff[i] > self.abs_max:
            self.abs_max = float(diff[i])
            self.abs_at = f"{label}[{i}] got={got[i]!r} ref={ref[i]!r}"
        # The relative error is only meaningful where the value is resolved above the absolute
        # tolerance.  At a point where both values sit at the noise floor (e.g. 0 vs 8e-18)
        # the ratio is meaningless and would swamp the report; those points are still asserted
        # on by ``check``, via the ``atol`` term.
        scale = max(float(np.abs(ref[i])), float(np.abs(got[i])))
        if scale > atol:
            rel = float(diff[i]) / scale
            if not self._diff[:-1] or rel > self.rel_max:
                self.rel_max = rel
                self.rel_at = f"{label}[{i}] got={got[i]!r} ref={ref[i]!r}"

    def report(self) -> str:
        return (
            f"{self.name}: n={sum(d.size for d in self._diff)} "
            f"max|abs|={self.abs_max:.3e} at {self.abs_at} | "
            f"max|rel|={self.rel_max:.3e} at {self.rel_at}"
        )

    def check(self) -> None:
        """Print the summary and assert every recorded point, else fail naming the worst."""
        print("\n  " + self.report())
        bad_total = 0
        worst = (0.0, "")
        for diff, allowed, label in zip(self._diff, self._allowed, self._labels):
            excess = diff - allowed
            bad_total += int((excess > 0).sum())
            i = int(np.argmax(excess))
            if excess[i] > worst[0]:
                worst = (
                    float(excess[i]),
                    f"{self.name}/{label}[{i}]: got={diff[i]:.3e} above allowed "
                    f"{allowed[i]:.3e}",
                )
        assert bad_total == 0, f"{bad_total} point(s) outside tolerance; worst: {worst[1]}"


def assert_close(got, ref, atol: float, rtol: float, what: str, label: str = "") -> None:
    """``|got - ref| <= atol + rtol * max(|got|, |ref|)`` pointwise, with a useful message."""
    got = np.atleast_1d(np.asarray(got, dtype=float))
    ref = np.atleast_1d(np.asarray(ref, dtype=float))
    assert got.shape == ref.shape, f"{what}: shape {got.shape} != {ref.shape}"
    diff = np.abs(got - ref)
    allowed = atol + rtol * np.maximum(np.abs(got), np.abs(ref))
    bad = diff > allowed
    if np.any(bad):
        i = int(np.argmax(diff - allowed))
        raise AssertionError(
            f"{what} {label}: {int(bad.sum())}/{diff.size} points outside "
            f"(atol={atol:g}, rtol={rtol:g}); worst at index {i}: "
            f"got={got[i]!r} ref={ref[i]!r} |diff|={diff[i]:.3e} allowed={allowed[i]:.3e}"
        )


@pytest.fixture(scope="session")
def rng():
    """A seeded generator for any test that needs randomness.

    ``numpy.random.seed`` and the legacy ``RandomState`` are forbidden project-wide; tests use
    the same explicit-generator discipline as the solver.
    """
    return np.random.default_rng(20261010)
