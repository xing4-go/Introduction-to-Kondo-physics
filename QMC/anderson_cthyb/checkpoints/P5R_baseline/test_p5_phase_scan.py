"""P5: the scan driver's coordinate map, checkpointing and reference comparison.

``src/phase_scan.py`` adds no physics -- it drives the modules P3 and P4 validated -- so what needs
testing here is not a target density but the layer that can silently invalidate a map while every
underlying module stays correct:

1. **the coordinate map**, including its domain.  ``x = -eps_d/U`` is undefined at ``U = 0``
   (``AGENTS.md``), and a scan that quietly accepted ``y = 0`` would produce a whole row of
   identical Hamiltonians wearing different ``y`` labels.
2. **the checkpoint.**  A scan is the one thing here that runs long enough to be interrupted, and a
   resume that silently redoes or drops points corrupts the map without any single number being
   wrong.
3. **the shards.**  The resource rules allow two workers; the shards must partition the grid
   exactly, or the merged map has gaps no per-point output would reveal.
4. **the reference's parameter identity.**  The CT-HYB chain and the Hartree--Fock reference must
   describe the same Hamiltonian, which is why both go through :func:`build_model`.

The sampler-touching tests run at 100/300 sweeps with one seed: they are checking plumbing
(determinism, serialisation, the sign) and none of those statements needs statistics.  The
physics numbers themselves are P4's, already validated.
"""

from __future__ import annotations

import json

import numpy as np
import pytest

import phase_scan as ps

#: Tiny settings, deliberately: every assertion below is about plumbing.  ``beta = 10`` and
#: ``n_tau = 32`` are kept at the production values, because a checkpoint test run at production
#: lattice settings is the test that actually exercises the file being written.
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


# ---------------------------------------------------------------------------- coordinate map


def test_the_coordinate_map_round_trips():
    """``x = -eps_d/U`` and ``y = U/Gamma`` come back exactly as they went in."""
    for x in ps.X_VALUES:
        for y in ps.Y_VALUES:
            p = ps.point_of(x, y, BETA, N_TAU)
            assert p.U == pytest.approx(y * ps.GAMMA, rel=0, abs=1e-15)
            assert -p.eps_d / p.U == pytest.approx(x, rel=0, abs=1e-15)
            assert p.U / p.gamma == pytest.approx(y, rel=0, abs=1e-15)
            assert p.h == pytest.approx(BETA / N_TAU, rel=0, abs=1e-15)


@pytest.mark.parametrize("x", [-0.001, 1.001, 2.0, -1.0])
def test_x_outside_the_unit_interval_is_refused(x):
    """``x`` is a control parameter on ``[0, 1]``; outside it the axis label would be a fiction."""
    with pytest.raises(ValueError, match=r"x = -eps_d/U must lie in \[0, 1\]"):
        ps.point_of(x, 2.0, BETA, N_TAU)


@pytest.mark.parametrize("y", [0.0, -1.0])
def test_y_zero_is_refused_so_the_scan_cannot_contain_the_u_zero_slice(y):
    """``AGENTS.md``: avoid ``U = 0`` when converting ``x -> eps_d = -x U``.

    The rule exists because the map degenerates there -- every ``x`` gives ``eps_d = 0`` -- so a
    ``y = 0`` row would be five copies of one Hamiltonian.  Refused at construction, and the
    message says why rather than just that.
    """
    with pytest.raises(ValueError, match="the U = 0 slice is a separate calculation"):
        ps.point_of(0.5, y, BETA, N_TAU)


@pytest.mark.parametrize("x, n_atomic", [(0.0, 2.0 / 3.0), (0.5, 1.0), (1.0, 4.0 / 3.0)])
def test_the_axis_landmarks_are_where_the_map_docstring_says_they_are(x, n_atomic):
    """Pin the ``x``-axis table numerically, in the atomic limit, where it is exact.

    The docstring claims ``x = 0`` is the empty/single degeneracy (``n_d = 2/3``), ``x = 1/2`` the
    particle--hole symmetric point (``n_d = 1``) and ``x = 1`` the single/double degeneracy
    (``n_d = 4/3``).  All three are exact in the atomic limit ``Gamma -> 0`` with ``beta U -> inf``:
    a Boltzmann sum over the three charge states with ``E_0 = 0``, ``E_1 = eps_d``,
    ``E_2 = 2 eps_d + U`` and ``eps_d = -x U``.

    It matters because the labels are easy to get wrong in exactly the way this module's first draft
    did -- calling ``x = 0`` particle--hole symmetric and ``x = 1`` the empty-orbital limit -- and a
    map drawn against a mislabelled axis is wrong everywhere while looking plausible everywhere.
    Checked in the atomic limit so the test needs no sampler and no statistics.
    """
    U, beta = 1.0, 400.0  # beta U = 400: e^{-400} is below round-off, so this is the ground state
    eps_d = -x * U
    energies = np.array([0.0, eps_d, 2.0 * eps_d + U])
    degeneracy = np.array([1.0, 2.0, 1.0])
    weights = degeneracy * np.exp(-beta * (energies - energies.min()))
    n_d = float((weights * np.array([0.0, 1.0, 2.0])).sum() / weights.sum())
    assert n_d == pytest.approx(n_atomic, abs=1e-12)


def test_the_coarse_grid_is_the_cartesian_product_and_contains_no_u_zero():
    grid = ps.coarse_grid(beta=BETA, n_tau=N_TAU)
    assert len(grid) == len(ps.X_VALUES) * len(ps.Y_VALUES)
    assert all(p.U > 0.0 for p in grid)
    assert {(p.x, p.y) for p in grid} == {(x, y) for x in ps.X_VALUES for y in ps.Y_VALUES}
    # keys are the checkpoint identity, so they must be unique across the grid
    assert len({p.key for p in grid}) == len(grid)


# ---------------------------------------------------------------------------- shards


def test_the_shards_partition_the_grid():
    """Two workers, exact partition: no point run twice, none dropped."""
    points = ps.coarse_grid(beta=BETA, n_tau=N_TAU)
    shards = [ps._shard(points, i, 2) for i in range(2)]
    keys = [p.key for s in shards for p in s]
    assert len(keys) == len(points)
    assert len(set(keys)) == len(points)
    assert set(keys) == {p.key for p in points}
    # interleaved, not contiguous: each shard spans the whole y range
    for s in shards:
        assert {p.y for p in s} == set(ps.Y_VALUES)


def test_shard_bounds_are_enforced():
    points = ps.coarse_grid(beta=BETA, n_tau=N_TAU)
    with pytest.raises(ValueError, match="shard index"):
        ps._shard(points, 2, 2)
    with pytest.raises(ValueError, match="shard count"):
        ps._shard(points, 0, 0)


# ---------------------------------------------------------------------------- one point


def test_one_point_records_everything_the_reproducibility_rule_names(tiny_config, corner_points):
    """The record's *content*, not just its existence: names, sign, status, resolved config."""
    record = ps.run_point(corner_points[0], tiny_config)
    val = record["validation"]
    assert val["sign_is_exactly_one"] is True
    assert val["moves_all_proposing"] is True
    assert val["n_negative_sign"] == 0
    assert record["n_negative_sign"] == 0
    assert record["sign"]["value"] == 1.0
    # the plain statement of what this block can and cannot certify
    assert "not of the parameter point" in val["suite"]

    cfg = record["config"]
    for field in ("beta", "n_tau", "h", "gamma", "D", "n_bath", "amplitude", "p_complement",
                  "seeds", "n_therm", "n_meas", "measure_every", "rng", "bath", "kernel",
                  "convention"):
        assert field in cfg, field
    assert cfg["seeds"] == list(tiny_config.seeds)

    obs = record["observables"]
    for name in ("n_up", "n_dn", "n_d", "D_occ", "M_loc^2", "chi_loc", "order_up", "order_dn"):
        assert name in obs, name
    # the per-observable quartet the rule requires
    for name in ("n_up", "D_occ", "M_loc^2", "chi_loc"):
        for field in ("value", "error", "tau_int", "n_eff"):
            assert field in obs[name], (name, field)
    # order statistics and acceptance rates
    assert record["order_histogram"]["up"] and record["order_histogram"]["dn"]
    assert "insert_remove/up" in record["acceptance"]
    assert record["params"]["x"] == 0.5 and record["params"]["y"] == 2.0

    json.dumps(record)  # the record must be serialisable, not merely dict-shaped


def test_the_chain_is_deterministic_in_its_seed(tiny_config, corner_points):
    """Same seed, byte-identical numbers.  A scan whose points are not reproducible is not a scan.

    Asserted exactly rather than to a tolerance: the two runs share the same RNG substreams and the
    same deterministic kernel, so anything other than bitwise equality is a hidden source of state
    (a module-level cache feeding back into the chain, an ordering that depends on a dict) and is
    worth failing on.
    """
    a = ps.run_point(corner_points[0], tiny_config)
    b = ps.run_point(corner_points[0], tiny_config)
    for name in ("n_up", "n_dn", "D_occ", "M_loc^2", "chi_loc"):
        assert a["observables"][name]["value"] == b["observables"][name]["value"], name
        assert a["observables"][name]["error"] == b["observables"][name]["error"], name
    assert a["order_histogram"] == b["order_histogram"]


def test_particle_hole_symmetry_makes_the_pair_complement_accept_every_time(
    tiny_config, corner_points
):
    """At ``x = 1/2`` the both-spin complement *is* the particle--hole transformation.

    ``w(C_bar) == w(C)`` identically there, so the Metropolis ratio is exactly 1 and the move is
    accepted at rate 1 -- a theorem, and one P4-R2 established independently
    (``docs/_p4r2_diag2.py``, max relative deviation 1.06e-14 over 4096 states).  Seeing ``rate ==
    1.0`` exactly, not merely near 1, is the production-side corroboration that it is a symmetry
    and not a strongly favoured move.  The single-spin complement is *not* a symmetry and must not
    show this, which is the discriminating half of the assertion.
    """
    record = ps.run_point(corner_points[0], tiny_config)  # x = 1/2
    assert record["acceptance"]["pair_complement/both"]["rate"] == 1.0
    assert record["acceptance"]["complement/up"]["rate"] < 1.0
    assert record["acceptance"]["complement/dn"]["rate"] < 1.0


# ---------------------------------------------------------------------------- checkpoint


def test_the_checkpoint_resumes_without_redoing_or_dropping_points(tmp_path, tiny_config):
    """``limit`` advances the scan in bounded increments; the file is the only state."""
    path = str(tmp_path / "scan.jsonl")
    points = ps.coarse_grid(beta=BETA, n_tau=N_TAU)

    first = ps.run_scan(points, tiny_config, path, limit=1, progress=False)
    assert first["completed"] == 1 and first["total_in_file"] == 1

    # a second call must skip the completed point and run the next one
    second = ps.run_scan(points, tiny_config, path, limit=1, progress=False)
    assert second["completed"] == 1 and second["total_in_file"] == 2

    scan = ps.read_scan(path)
    assert scan["manifest"] is not None
    assert scan["manifest"]["config"]["n_tau"] == N_TAU
    assert len(scan["points"]) == 2
    assert set(scan["points"]) == {points[0].key, points[1].key}

    # and running the whole thing again adds nothing
    third = ps.run_scan(points, tiny_config, path, limit=len(points), progress=False)
    assert third["completed"] == len(points) - 2
    assert ps.read_scan(path)["manifest"]["config"]["convention"] == ps.CONVENTION_NOTE


def test_the_manifest_mode_does_not_truncate_an_existing_scan(tmp_path, tiny_config):
    """A resume opens in append mode.  Opening in ``w`` would erase the work being resumed."""
    path = str(tmp_path / "scan.jsonl")
    points = ps.coarse_grid(beta=BETA, n_tau=N_TAU)
    ps.run_scan(points, tiny_config, path, limit=2, progress=False)
    before = ps.read_scan(path)["points"]
    ps.run_scan(points, tiny_config, path, limit=1, progress=False)
    after = ps.read_scan(path)["points"]
    assert set(before) <= set(after)
    assert len(after) == 3
    for key, rec in before.items():
        assert after[key] == rec


def test_a_truncated_trailing_line_does_not_make_the_file_unreadable(tmp_path, tiny_config):
    """Why the file is line-delimited: a scan killed mid-write must still load."""
    path = str(tmp_path / "scan.jsonl")
    points = ps.coarse_grid(beta=BETA, n_tau=8)
    cfg = ps.ScanConfig(beta=BETA, n_tau=8, **TINY)
    ps.run_scan(points, cfg, path, limit=1, progress=False)
    with open(path, "a", encoding="utf-8") as fh:
        fh.write('{"key": "x=0.25,y=1.0", "observab')  # killed mid-record
    scan = ps.read_scan(path)
    assert len(scan["points"]) == 1
    assert scan["manifest"] is not None


def test_reading_a_missing_file_is_empty_not_an_error(tmp_path):
    scan = ps.read_scan(str(tmp_path / "nope.jsonl"))
    assert scan == {"manifest": None, "points": {}}


def test_a_negative_weight_stops_the_scan_instead_of_being_recorded(tiny_config, corner_points):
    """``AGENTS.md``: ``<sign> < 1`` means a bug, not physics -- **stop**.

    No parameter of this model produces a negative weight (spec §3.5 predicts ``w(C) >= 0`` for
    every configuration at ``h = 0``), so the guard is tested directly rather than by waiting for a
    violation that should never come.  Recording the violation and continuing would be the silent
    half of "never silently discard negative weights": the map would still be produced, with some
    points reweighted by a sign that should not exist.
    """
    point = corner_points[0]
    ps._check_sign(point, 0, 1.0)  # the clean case does not raise
    with pytest.raises(AssertionError, match="bug, not physics"):
        ps._check_sign(point, 1, 0.999)
    with pytest.raises(AssertionError, match="stop"):
        ps._check_sign(point, 0, -1.0)


# ---------------------------------------------------------------------------- HF reference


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

    hf = ps.hf_comparison(point, tiny_config)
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
    hf = ps.hf_comparison(point, tiny_config)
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
    hf = ps.hf_comparison(point, tiny_config)
    assert hf["U_c_linear_stability"] is None
    assert hf["above_U_c"] is False
    assert hf["polarised_root_exists"] is True
    assert hf["polarised_seed"]["m"] == pytest.approx(0.342555, abs=1e-5)
    assert "NOT a transition" in hf["caveat"]


@pytest.mark.parametrize("x", [0.0, 0.25, 1.0])
def test_the_analytic_critical_line_is_none_outside_its_wedge(x, tiny_config):
    """The mean-field instability is a band of half-width ``1/(2 pi)`` in ``x``, not a line.

    Outside it the spec §4.4 radicand goes negative and there is no instability at any ``U``.
    Recorded as an explicit ``None`` in the scan record -- asserted here so that the ``None`` path
    is exercised rather than discovered later inside a plotting routine.
    """
    hf = ps.hf_comparison(ps.point_of(x, 2.0, BETA, N_TAU), tiny_config)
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
    hf_in = ps.hf_comparison(ps.point_of(inside, 2.0, BETA, N_TAU), tiny_config)
    hf_out = ps.hf_comparison(ps.point_of(outside, 2.0, BETA, N_TAU), tiny_config)
    assert hf_in["U_c_linear_stability"] == pytest.approx(2.0 * np.pi, abs=1e-3)
    assert hf_out["U_c_linear_stability"] is None
