"""P5: the Hartree--Fock comparison, which lives in ``tools/`` and not in the solver.

``AGENTS.md``: "**No Hartree--Fock inside the CT-HYB solver.**  HF lives in ``hartree_fock.py`` and
is a benchmark only."  These tests were originally in ``tests/test_p5_phase_scan.py`` and called
``phase_scan.hf_comparison``; they moved here when the function did.

**Why the move was forced, and what these tests now also pin.**  An earlier revision of
``src/phase_scan.py`` imported ``hartree_fock`` and called ``hf_comparison`` inside ``run_point``, so
every scan record carried an ``hf`` block.  ``tests/test_p4_hartree_fock.py::
test_the_ct_hyb_solver_does_not_import_hartree_fock`` failed on it, correctly: with the exact solver
and the mean-field benchmark in one module, "the two agree" stops being an independent check.  The
last test below is the regression for that specific defect -- it asserts the scan record carries no
``hf`` key -- because the architecture test would still pass if someone reintroduced the comparison
through a path that does not literally spell ``import hartree_fock``.

The distinction these tests exist to protect is the one between *a criterion* and *a root*:
``U_c_linear_stability`` comes from spec eq. 4.4 and is the only thing the maps may use as a
boundary; ``polarised_root_exists`` is a property of a seed and is not a boundary at all.
"""

from __future__ import annotations

import numpy as np
import pytest

import p5_hf
import phase_scan as ps

BETA, N_TAU = 10.0, 32
TINY = dict(seeds=(101,), n_therm=100, n_meas=300)


@pytest.fixture(scope="module")
def tiny_config():
    return ps.ScanConfig(beta=BETA, n_tau=N_TAU, **TINY)


@pytest.fixture(scope="module")
def corner_points(tiny_config):
    """(symmetric, strongly interacting) and (empty-orbital, weakly interacting)."""
    return (
        ps.point_of(0.5, 2.0, BETA, N_TAU),
        ps.point_of(0.0, 6.0, BETA, N_TAU),
    )


# ---------------------------------------------------------------------------- the benchmark


def test_the_hf_reference_is_evaluated_at_the_same_hamiltonian(tiny_config, corner_points):
    """The comparison is between identical Hamiltonians -- the reason both go through ``build_model``.

    At ``x = 1/2``, ``U = 2`` and ``Gamma = 1``, the analytic mean-field ``U_c`` is ``pi Gamma``, so
    this point is *below* it and both seeds must return the symmetric root.  The polarised seed is
    checked explicitly, because a reference that only reported the branch its seed started on would
    make ``m`` an artefact.
    """
    point = corner_points[0]
    _model, eps_k, v_k = ps.build_model(point, tiny_config)
    assert eps_k.shape == (tiny_config.n_bath,) and v_k.shape == (tiny_config.n_bath,)
    assert point.eps_d == -1.0 and point.U == 2.0

    hf = p5_hf.comparison(point)
    assert hf["U_c_linear_stability"] == pytest.approx(np.pi, rel=1e-12)
    assert hf["above_U_c"] is False
    for branch in ("symmetric", "polarised_seed"):
        assert hf[branch]["converged"] is True
        assert abs(hf[branch]["m"]) < 1e-9, (branch, hf[branch]["m"])
    # the reference's own closed form for the local moment, not an imported one
    s = hf["symmetric"]
    assert s["M_loc^2"] == pytest.approx(s["n_up"] + s["n_dn"] - 2 * s["n_up"] * s["n_dn"], rel=1e-15)
    assert s["D_occ"] == pytest.approx(s["n_up"] * s["n_dn"], rel=1e-15)


def test_the_hf_reference_finds_both_roots_above_u_c(tiny_config):
    """Above the linear-stability ``U_c`` the symmetric point is *still* a root.

    ``x = 1/2`` is the centre of the mean-field wedge where ``U_c = pi Gamma``.  At ``U = 6`` both
    roots exist, and the polarised one is reachable only from a polarised seed -- which is why the
    symmetric seed alone would report ``m = 0`` everywhere and a comparison built on it would show
    no mean-field ordering at all.  Both roots at once is the content of the mean-field transition
    (finding F4).
    """
    point = ps.point_of(0.5, 6.0, BETA, N_TAU)
    assert point.U > np.pi
    hf = p5_hf.comparison(point)
    assert hf["above_U_c"] is True
    assert hf["polarised_root_exists"] is True
    assert hf["polarised_seed"]["m"] > 0.1
    assert hf["symmetric"]["converged"] is True


def test_the_hf_criterion_and_the_polarised_root_are_kept_apart(tiny_config):
    """The counterexample that makes ``polarised_root_exists`` unusable as a phase criterion.

    At ``x = 0.25``, ``U = 6`` the spec eq. 4.4 expression has a negative radicand -- no
    linear instability at any ``U`` -- yet the polarised seed converges to a self-consistent root
    with ``m = 0.343``.  ``AGENTS.md`` forbids treating a criterion as a phase boundary; here the
    temptation is the reverse, treating a *root* as a boundary.  The record must keep the two
    statements in separate fields so neither can be read as the other, and the map must use
    ``above_U_c``.

    Why ``x = 0.25`` is genuinely outside the wedge, since it looks like it should not be: eq. 4.4
    is a *self-consistency* condition, ``U_c = pi (E_d^2 + Gamma^2)/Gamma`` with
    ``E_d = U_c (1/2 - x)``.  Moving away from ``x = 1/2`` moves ``E_d`` away from the Fermi level
    *as* ``U`` grows, so ``U N_0(E_d)`` has a maximum in ``U``; at ``x = 0.25`` that maximum is
    ``0.588``, below 1.  The polarised root exists nonetheless.
    """
    point = ps.point_of(0.25, 6.0, BETA, N_TAU)
    hf = p5_hf.comparison(point)
    assert hf["U_c_linear_stability"] is None
    assert hf["above_U_c"] is False
    assert hf["polarised_root_exists"] is True
    assert hf["polarised_seed"]["m"] == pytest.approx(0.342555, abs=1e-5)
    assert "NOT a transition" in hf["caveat"]


@pytest.mark.parametrize("x", [0.0, 0.25, 1.0])
def test_the_analytic_critical_line_is_none_outside_its_wedge(x, tiny_config):
    """The mean-field instability is a band of half-width ``1/(2 pi)`` in ``x``, not a line.

    Outside it the spec §4.4 radicand goes negative and there is no instability at any ``U``.
    Recorded as an explicit ``None`` in the artifact -- asserted here so that the ``None`` path is
    exercised rather than discovered later inside a plotting routine.
    """
    hf = p5_hf.comparison(ps.point_of(x, 2.0, BETA, N_TAU))
    assert hf["U_c_linear_stability"] is None
    assert hf["above_U_c"] is False


def test_the_wedge_half_width_is_one_over_two_pi(tiny_config):
    """The two ends of the wedge, from the 1/(2 pi) half-width rather than from the grid.

    ``x = 1/2 +- 1/(2 pi)`` is where the radicand vanishes, so just inside it ``U_c`` is finite and
    just outside it is ``None``.  The limit is *not* zero: with ``delta = 1/(2 pi)`` the expression
    ``(1 - sqrt(1 - 4 pi^2 delta^2)) / (2 pi delta^2)`` tends to ``2 pi``, so the reference line
    rises from ``pi Gamma`` at ``x = 1/2`` to ``2 pi Gamma`` at the wedge edges and then stops.  A
    line drawn from a mis-remembered half-width would look plausible everywhere except at its ends,
    which is why the ends are what is asserted.
    """
    inside, outside = 0.5 + 1.0 / (2.0 * np.pi) - 1e-9, 0.5 + 1.0 / (2.0 * np.pi) + 1e-9
    hf_in = p5_hf.comparison(ps.point_of(inside, 2.0, BETA, N_TAU))
    hf_out = p5_hf.comparison(ps.point_of(outside, 2.0, BETA, N_TAU))
    assert hf_in["U_c_linear_stability"] == pytest.approx(2.0 * np.pi, abs=1e-3)
    assert hf_out["U_c_linear_stability"] is None


# ---------------------------------------------------------------------------- the separation


def test_the_hf_benchmark_is_not_on_the_solver_import_graph():
    """``tools/p5_hf.py`` may import the solver; the solver must not import it.

    The reverse direction is checked here in the import graph rather than in a docstring, because
    the offending revision satisfied every other test in this file: the comparison was correct, it
    was simply in the wrong module.
    """
    import ast
    from pathlib import Path

    src = Path(ps.__file__).parent
    for path in sorted(src.glob("*.py")):
        tree = ast.parse(path.read_text(encoding="utf-8"))
        for node in ast.walk(tree):
            names = []
            if isinstance(node, ast.Import):
                names = [a.name for a in node.names]
            elif isinstance(node, ast.ImportFrom) and node.module:
                names = [node.module]
            assert not any(n.split(".")[0] in {"hartree_fock", "p5_hf"} for n in names), (
                f"{path.name} imports {names}; the HF benchmark must not be reachable from the "
                f"solver (AGENTS.md)"
            )


def test_the_scan_record_carries_no_hf_block(tiny_config):
    """The regression for the defect itself: a scan record is solver output and nothing else.

    Asserted on the record shape, not only on the import graph.  A future revision could reintroduce
    the comparison through an injected callable or a post-processing hook and still pass an
    import-graph test, while the artifact went back to mixing a mean-field approximation into the
    solver's own output.
    """
    point = ps.point_of(0.5, 2.0, BETA, N_TAU)
    record = ps.run_point(point, tiny_config)
    assert "hf" not in record
    assert not [k for k in record if "hf" in k.lower() or "hartree" in k.lower()]
