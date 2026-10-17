"""P3 Tests E1--E4: ergodicity of the sampler (O3 in the spec's open-issues list).

What each test answers
----------------------
* **E1** -- do chains started from *very* different configurations converge to the same
  distribution?  This is the test that O3 is about, and it is the only one that can detect a
  disconnected sector at production parameters, where exact enumeration is impossible.
* **E2** -- is the move set actually irreducible?  Proved two ways: an exhaustive breadth-first
  search of the transition graph on the largest lattice that can be enumerated, and an explicit
  constructive path at ``n_tau = 40``.
* **E3** -- are the four ``k = 0`` sectors all populated, with the right probabilities?
* **E4** -- does ``n_sigma(0+)`` take both values?

The reduction that makes E2 cheap and rigorous
----------------------------------------------
``A > 0`` holds for **every** geometrically valid proposal of this model, because every proposal's
acceptance is ``min(1, exp(log R))`` with a finite ``log R`` and every configuration has a
*positive* weight (D2's ``test_d2_sign_is_positive_for_every_configuration`` establishes that on
the whole enumerable space).  So a chain is irreducible exactly when the *proposal* graph is
connected, and the graph can be searched without evaluating a single determinant per edge.  That is
why E2 can afford to search the ``4096``-state joint space rather than argue about it.

Why E3 and E4 are not redundant with D3
---------------------------------------
D3 compares the ``k_up``, ``l_up`` and ``l_up_dn`` marginals.  The four ``k = 0`` sectors are
*one bin each* in those histograms and they are the bins the measure factor and the complement move
act on most sharply, so they are asserted separately and by name.
"""

from __future__ import annotations

from collections import deque

import numpy as np
import pytest

import p3_reference as ref
from hybridization import Hybridization
from local_weight import WeightModel
from model import Parameters
from sampler import Sampler, lattice_kernel
from segments import Configuration, SPINS, SpinConfig
from updates import (
    ComplementMove,
    Grid,
    InsertRemoveMove,
    PairComplementMove,
    ShiftMove,
    UniformLength,
    log_acceptance,
)

# ---------------------------------------------------------------------------- E1 point

#: ``beta Gamma = 20``, ``U / Gamma = 4``, ``D / Gamma = 10`` and ``eps_d = -U/2`` (particle--hole
#: symmetric), as the P3 task list specifies.  On a lattice of ``n_tau = beta`` sites the kernel is
#: tabulated exactly by :func:`~sampler.lattice_kernel`, which is what makes a ``n_tau = 20`` chain
#: affordable; the parameters are coarse relative to the continuum, which is irrelevant here
#: because E1 compares chains *against each other*, not against a continuum reference.
E1_BETA, E1_N, E1_U = 20.0, 20, 4.0
E1_EPS_D = -0.5 * E1_U
E1_EK = np.array([-1.0, 1.0])
E1_VK = np.array([0.5, 0.5])


def _e1_model():
    hyb = Hybridization(E1_BETA, gamma=1.0, D=10.0)
    kern = lattice_kernel(lambda t: hyb.tau_discrete(E1_EK, E1_VK, t), E1_BETA, E1_N)
    return WeightModel(
        Parameters(eps_d=E1_EPS_D, U=E1_U, beta=E1_BETA, gamma=1.0, D=10.0), kern, kern
    )


def _e1_starts():
    """Five starts spanning the sectors, including the two that trap a chain without M3."""
    b = E1_BETA
    return {
        "empty": Configuration.empty(b),
        "occupied": Configuration(
            b, SpinConfig.occupied(b), SpinConfig.occupied(b)
        ),
        # one winding segment per spin: the topology that M1 and M2 cannot create from empty
        # without first passing through a non-winding state
        "winding": Configuration(
            b, SpinConfig(b, [b - 2.0], [3.0]), SpinConfig(b, [b - 5.0], [7.0])
        ),
        # spec E1 (iv): a genuinely random configuration, from an explicit seed
        "random": _random_lattice_config(b, E1_N, E1_RANDOM_SEED),
        # a high-order state, to check that the chain also comes *down* in order.  The times are
        # integer multiples of ``h = 1`` because the E1 kernel is a lattice kernel: it refuses an
        # off-lattice argument rather than silently interpolating, which is how the first version
        # of this start set was caught.
        "k8": Configuration(
            b,
            SpinConfig(b, [2.0 * i for i in range(8)], [1.0] * 8),
            SpinConfig(b, [2.0 * i + 1.0 for i in range(8)], [1.0] * 8),
        ),
    }


E1_THERM, E1_MEAS, E1_EVERY = 2000, 100, 50

#: Five chains, one seed each.  Distinct seeds matter: with a shared seed the five starts would be
#: five windows of streams that differ only by their initial configuration, and ``sigma`` in the
#: comparison below would be a within-stream fluctuation, not a two-chain one.
E1_SEED0 = 20261101

#: Seed for the *random* start of spec E1 (iv); explicit, so that start is reproducible.
E1_RANDOM_SEED = 20261102


def _random_lattice_config(beta: float, n: int, seed: int) -> Configuration:
    """A configuration drawn at random on the lattice: independent occupancy bits per spin.

    Occupying each of the ``n`` sites independently with probability one half and reading the runs
    of ones off the bit string is the cheapest way to get a genuinely random configuration that is
    still *lattice aligned* -- which the E1 kernel requires, since
    :func:`~sampler.lattice_kernel` refuses an off-lattice argument rather than interpolating.  The
    seed is a parameter rather than a module global so the caller's reproducibilty does not depend
    on import order.
    """
    rng = np.random.default_rng(seed)
    spins = []
    for _ in SPINS:
        bits = rng.integers(0, 2, size=n)
        if all(bits):
            spins.append(SpinConfig.occupied(beta))
            continue
        starts, ends = ref.segments_of_bits(bits, beta, n)
        spins.append(
            SpinConfig.empty(beta) if starts.size == 0 else SpinConfig(beta, starts, ends - starts)
        )
    return Configuration(beta, *spins)



def _indicator_mean(series) -> tuple:
    """``(mean, error)`` of a 0/1 series with the ``tau_int``-based error (never ``std/sqrt(N)``)."""
    x = np.asarray(series, dtype=float)
    tau, _ = ref.tau_int(x)
    return float(x.mean()), float(np.sqrt(2.0 * tau * x.var() / x.size))


def _e1_observables(ch: object) -> dict:
    return {
        "k_up": (float(ch.k_up.mean()), ref.binning_error(ch.k_up, n_bins=16)),
        "l_up": (float(ch.l_up.mean()), ref.binning_error(ch.l_up, n_bins=16)),
        "l_up_dn": (float(ch.l_up_dn.mean()), ref.binning_error(ch.l_up_dn, n_bins=16)),
        "n_up_zero": _indicator_mean(ch.occupation_up_zero),
    }


# ---------------------------------------------------------------------------- E1


def test_e1_chains_from_five_starts_agree():
    """Every start reaches the same distribution, within 3 combined sigma on four observables.

    The starts include the fully occupied configuration and a single winding segment per spin.
    Both are states a naive move set cannot leave -- the fully occupied sector is *absorbing* under
    M1 and M2 (no gap, no kink) -- so a sampler that reproduces this chain of agreements has
    demonstrated the O3 property at a parameter point where no enumeration is available.
    """
    model = _e1_model()
    grid, lengths = Grid(E1_BETA, E1_N), UniformLength(E1_BETA, E1_N)
    chains = {}
    for i, (name, start) in enumerate(_e1_starts().items()):
        # One seed *per start*: gives five independent chains, so the comparison against the
        # "empty" reference is a clean two-sample test rather than two windows of one stream.
        sampler = Sampler(
            model, grid, lengths, 3.0, seed=E1_SEED0 + i, p_complement=1.0, initial=start
        )
        chains[name] = sampler.run(n_therm=E1_THERM, n_meas=E1_MEAS, measure_every=E1_EVERY)

    obs = {name: _e1_observables(ch) for name, ch in chains.items()}
    print(f"\n  E1 (beta={E1_BETA:g}, U={E1_U:g}, eps_d={E1_EPS_D:g}, n_tau={E1_N}, "
          f"n_therm={E1_THERM}, n_meas={E1_MEAS}, measure_every={E1_EVERY})")
    for name, values in obs.items():
        print(f"    {name:>8s}: " + "  ".join(f"<{k}>={v[0]:.4f}+-{v[1]:.4f}" for k, v in values.items()))

    refname = "empty"
    worst = ("", 0.0)
    for name, values in obs.items():
        if name == refname:
            continue
        for key, (value, err) in values.items():
            rvalue, rerr = obs[refname][key]
            sigma = abs(value - rvalue) / np.hypot(err, rerr)
            if sigma > worst[1]:
                worst = (f"{name}/{key}", sigma)
            assert sigma < 3.0, (
                f"{name} and {refname} disagree on <{key}>: {value:.4f}+-{err:.4f} vs "
                f"{rvalue:.4f}+-{rerr:.4f} ({sigma:.2f} sigma)"
            )
    print(f"    worst: {worst[0]} at {worst[1]:.2f} sigma")
    assert worst[1] > 0.0  # the comparison must have actually been made


# ---------------------------------------------------------------------------- E2

E2_BETA, E2_N = 8.0, 8
E2_EPS_D, E2_U = -1.0, 2.0
E2_EK = np.array([-1.0, 1.0])
E2_VK = np.array([0.5, 0.5])
E2_HYB = Hybridization(E2_BETA, gamma=1.0, D=10.0)
E2_KERNEL = lambda t: E2_HYB.tau_discrete(E2_EK, E2_VK, t)  # noqa: E731
E2_MODEL = WeightModel(
    Parameters(eps_d=E2_EPS_D, U=E2_U, beta=E2_BETA, gamma=1.0, D=10.0), E2_KERNEL, E2_KERNEL
)
E2_GRID = Grid(E2_BETA, E2_N)
#: The move set of the *single-spin* BFS.  The both-spin complement (finding F10) is deliberately
#: absent: it is not a single-spin move, and the single-spin graph is already irreducible without
#: it (``256/256`` below).  The joint BFS uses its own local move tuple, which *does* include it --
#: that is the search the move set the sampler actually runs has to pass.
E2_MOVES = (
    InsertRemoveMove(E2_GRID, UniformLength(E2_BETA, E2_N)),
    ShiftMove(E2_GRID, 2.0),
    ComplementMove(),
)


def _spin_of(state: int) -> SpinConfig:
    bits = ref.bits_of(state, E2_N)
    if all(bits):
        return SpinConfig.occupied(E2_BETA)
    starts, ends = ref.segments_of_bits(bits, E2_BETA, E2_N)
    if starts.size == 0:
        return SpinConfig.empty(E2_BETA)
    return SpinConfig(E2_BETA, starts, ends - starts)


def _successors(cfg: Configuration, spin: str) -> set:
    """Configuration keys reachable from ``cfg`` in one *geometrically valid* proposal."""
    out = set()
    for move in E2_MOVES:
        steps, _invalid = move.transitions(cfg, spin)
        for step in steps:
            up, dn = step.config.spin("up"), step.config.spin("dn")
            out.add((_key(up), _key(dn)))
    return out


def _key(sp: SpinConfig) -> tuple:
    return ref.bits_of_segments(sp.starts, sp.unwrapped_ends(), E2_BETA, E2_N, full=sp.is_full)


def _bfs(start: Configuration, spins) -> set:
    seen = {(_key(start.spin("up")), _key(start.spin("dn")))}
    queue = deque([start])
    while queue:
        cfg = queue.popleft()
        for spin in spins:
            for up_key, dn_key in _successors(cfg, spin):
                if (up_key, dn_key) in seen:
                    continue
                seen.add((up_key, dn_key))
                queue.append(
                    Configuration(E2_BETA, _spin_of_bits(up_key), _spin_of_bits(dn_key))
                )
    return seen


def _spin_of_bits(bits) -> SpinConfig:
    if all(bits):
        return SpinConfig.occupied(E2_BETA)
    starts, ends = ref.segments_of_bits(bits, E2_BETA, E2_N)
    if starts.size == 0:
        return SpinConfig.empty(E2_BETA)
    return SpinConfig(E2_BETA, starts, ends - starts)


def test_e2_no_valid_proposal_is_ever_rejected_with_probability_one():
    """``A > 0`` for every valid proposal -- the premise that makes a *proposal* BFS enough.

    Established on the enumerable ``n_tau = 8`` joint space by evaluating ``log_rho`` on all
    ``65536`` configurations: every one is finite, so ``exp(log R) > 0`` and the acceptance is
    strictly positive.  Without this, a connected proposal graph would not imply an irreducible
    chain.
    """
    worst = np.inf
    for _, bu in ref.all_bits(E2_N):
        for _, bd in ref.all_bits(E2_N):
            lr, sign = E2_MODEL.log_rho(
                Configuration(E2_BETA, _spin_of_bits(bu), _spin_of_bits(bd))
            )
            assert np.isfinite(lr), (bu, bd)
            assert sign > 0.0, (bu, bd)
            worst = min(worst, lr)
    assert np.isfinite(worst)


def test_e2_single_spin_graph_is_irreducible():
    """BFS over the ``256``-state single-spin space, with the partner at both extremes.

    The partner is frozen at the empty and at the fully occupied configuration in turn, because
    the acceptance depends on it through the ``l_up_dn`` coupling term.
    """
    n_states = 1 << E2_N
    for partner_bits in (ref.bits_of(0, E2_N), ref.bits_of(n_states - 1, E2_N)):
        partner = _spin_of_bits(partner_bits)
        for spin, other in (("up", "dn"), ("dn", "up")):
            start = Configuration.empty(E2_BETA).with_spin(other, partner)
            seen = _bfs(start, (spin,))
            assert len(seen) == n_states, (
                f"{spin} with partner {partner_bits}: reached {len(seen)} of {n_states} states"
            )


def test_e2_joint_graph_is_irreducible():
    """BFS over the joint ``4096``-state space (``n_tau = 6``), both spins moving.

    This is the search that would fail if a move were missing from the set: the fully occupied
    sector has no gap and no kink, so under M1 and M2 alone the joint BFS started from it never
    leaves it.  M3 is what connects it back to the empty sector, and the test asserts both that the
    full BFS covers everything *and* that M1+M2 alone do not -- the second assertion is what makes
    the first meaningful rather than incidental.
    """
    beta, n = 6.0, 6
    grid = Grid(beta, n)
    # all four moves, including the both-spin complement of finding F10, because this is the
    # irreducibility check for the move set the sampler actually runs
    moves = (
        InsertRemoveMove(grid, UniformLength(beta, n)),
        ShiftMove(grid, 2.0),
        ComplementMove(),
        PairComplementMove(),
    )

    def _bits6(sp):
        return ref.bits_of_segments(sp.starts, sp.unwrapped_ends(), beta, n, full=sp.is_full)

    def spin_of(bits):
        if all(bits):
            return SpinConfig.occupied(beta)
        s, e = ref.segments_of_bits(bits, beta, n)
        return SpinConfig.empty(beta) if s.size == 0 else SpinConfig(beta, s, e - s)

    def bfs(start, use_m3: bool):
        active = moves if use_m3 else moves[:2]   # M1 + M2 only
        seen = {(_bits6(start.spin("up")), _bits6(start.spin("dn")))}
        queue = deque([start])
        while queue:
            cfg = queue.popleft()
            for spin in ("up", "dn"):
                out = set()
                for move in active:
                    steps, _ = move.transitions(cfg, spin)
                    for step in steps:
                        out.add((_bits6(step.config.spin("up")), _bits6(step.config.spin("dn"))))
                for key in out:
                    if key not in seen:
                        seen.add(key)
                        queue.append(Configuration(beta, spin_of(key[0]), spin_of(key[1])))
        return seen

    full = Configuration(beta, SpinConfig.occupied(beta), SpinConfig.occupied(beta))
    empty = Configuration.empty(beta)
    n_total = (1 << n) ** 2

    without_m3 = bfs(full, use_m3=False)
    assert len(without_m3) == 1, (
        f"the fully occupied sector must be isolated under M1 and M2 alone, but the BFS reached "
        f"{len(without_m3)} states"
    )
    from_full = bfs(full, use_m3=True)
    from_empty = bfs(empty, use_m3=True)
    assert len(from_full) == n_total, f"from full: reached {len(from_full)} of {n_total}"
    assert len(from_empty) == n_total, f"from empty: reached {len(from_empty)} of {n_total}"


def test_e2_constructive_path_at_production_lattice_size():
    """An explicit reassembly at ``n_tau = 40``: empty -> ``k = 5`` up, ``k = 4`` down, and back.

    The BFS above settles irreducibility on a lattice small enough to search; this settles the
    *mechanism* at the size P4 and P5 actually run, by building a target configuration from the
    empty one with insertions whose success is checked at every step, then dismantling it with
    removals, then connecting the full sector with M3.  A path is a stronger statement than a
    connected graph: it is a witness.
    """
    beta = 40.0
    insert = InsertRemoveMove(Grid(beta, 40), UniformLength(beta, 40))
    complement = ComplementMove()

    up_starts = np.array([0.0, 8.0, 17.0, 25.0, 33.0])
    dn_starts = np.array([4.0, 13.0, 21.0, 30.0])
    up_len = np.array([3.0, 4.0, 2.0, 5.0, 3.0])
    dn_len = np.array([4.0, 2.0, 3.0, 4.0])

    # --- assemble, one insertion at a time, checking each step really is the move set's
    cfg = Configuration.empty(beta)
    for sector, starts, lens in (("up", up_starts, up_len), ("dn", dn_starts, dn_len)):
        for s, m in zip(starts, lens):
            before = cfg.spin(sector).k
            new = cfg.spin(sector).with_inserted(float(s), float(m))
            assert new.k == before + 1
            # the same insertion, submitted through the move object, must reach the same state --
            # this is what ties ``SpinConfig.with_inserted`` to the proposal the chain actually
            # makes, and it is the assertion that would fail if the two disagreed about the
            # validity rule (they did: the ``k = 0`` insertion boundary)
            steps, _invalid = insert.transitions(cfg, sector)
            assert new in [st.config.spin(sector) for st in steps], (
                f"inserting ({s}, {m}) into {sector} gives a state the move set does not propose"
            )
            cfg = cfg.with_spin(sector, new)
    assert cfg.orders == (5, 4)
    assert cfg.lengths() == (pytest.approx(17.0), pytest.approx(13.0))
    target = cfg

    # --- dismantle back to empty, removing the segment that starts where it was inserted
    cfg = target
    for sector, starts in (("dn", dn_starts[::-1]), ("up", up_starts[::-1])):
        for s in starts:
            sp = cfg.spin(sector)
            i = int(np.argmin(np.abs(sp.starts - s)))
            assert abs(sp.starts[i] - s) < 1e-12, (s, sp.starts)
            cfg = cfg.with_spin(sector, sp.with_removed(i))
    assert cfg.spin("up").is_empty and cfg.spin("dn").is_empty

    # --- and the sector M1/M2 cannot reach, reached by M3 in two steps
    full = Configuration(beta, SpinConfig.occupied(beta), SpinConfig.occupied(beta))
    comp_up = complement.transitions(full, "up")[0][0].config
    assert comp_up.spin("up").is_empty and comp_up.spin("dn").is_full
    comp_both = complement.transitions(comp_up, "dn")[0][0].config
    assert comp_both.spin("up").is_empty and comp_both.spin("dn").is_empty
    assert comp_both == Configuration.empty(beta)

    # M3 is an involution on a generic state as well, not only on the two k = 0 sectors
    generic = Configuration(beta, SpinConfig(beta, [2.0, 20.0], [3.0, 4.0]),
                            SpinConfig(beta, [7.0, 26.0], [5.0, 2.0]))
    once = complement.transitions(generic, "up")[0][0].config
    assert complement.transitions(once, "up")[0][0].config == generic


# ---------------------------------------------------------------------------- E3, E4

E34_BETA, E34_N, E34_EPS_D, E34_U = 6.0, 6, -1.0, 2.0
E34_EK = np.array([-1.0, 1.0])
E34_VK = np.array([0.5, 0.5])
_E34_HYB = Hybridization(E34_BETA, gamma=1.0, D=10.0)
E34_KERNEL = lambda t: _E34_HYB.tau_discrete(E34_EK, E34_VK, t)  # noqa: E731
E34_MODEL = WeightModel(
    Parameters(eps_d=E34_EPS_D, U=E34_U, beta=E34_BETA, gamma=1.0, D=10.0),
    E34_KERNEL,
    E34_KERNEL,
)

E34_THERM, E34_MEAS, E34_EVERY = 1250, 400, 50


@pytest.fixture(scope="module")
def e34_chain():
    return Sampler(
        E34_MODEL,
        Grid(E34_BETA, E34_N),
        UniformLength(E34_BETA, E34_N),
        2.0,
        seed=20261201,
        p_complement=1.0,
    ).run(n_therm=E34_THERM, n_meas=E34_MEAS, measure_every=E34_EVERY)


@pytest.fixture(scope="module")
def e34_exact():
    pi = ref.normalised_pi(
        ref.joint_log_rho(E34_KERNEL, E34_KERNEL, E34_EPS_D, E34_U, E34_BETA, E34_N)
    )
    full = (1 << E34_N) - 1
    return {
        "marginals": ref.marginals(pi, E34_BETA, E34_N),
        "p_full_up": float(pi[full, :].sum()),
        "p_full_dn": float(pi[:, full].sum()),
    }


def _fraction(series) -> tuple:
    """``(fraction, error)`` of a 0/1 series, with the ``tau_int``-based error."""
    return _indicator_mean(series)


def test_e3_all_four_k_zero_sectors_are_populated(e34_chain, e34_exact):
    """``k = 0`` for either spin, and ``k = 0`` with ``n == 1``, all occur with the right weight.

    The four sectors are the ones O3 is about.  ``n == 1`` with ``k = 0`` is reachable only through
    M3, and at ``eps_d = -U/2`` it is degenerate with the empty sector, so its probability is O(1)
    rather than O(e^{-beta U}) -- which is what makes this a meaningful assertion on a 6-site
    lattice rather than a test of numerical noise.
    """
    ch = e34_chain
    marg = e34_exact["marginals"]
    full_up = (ch.k_up == 0) & (np.rint(ch.l_up) >= E34_N)
    full_dn = (ch.k_dn == 0) & (np.rint(ch.l_dn) >= E34_N)

    cases = {
        "k_up = 0": ((ch.k_up == 0).astype(float), float(marg["k_up"][0])),
        "k_dn = 0": ((ch.k_dn == 0).astype(float), float(marg["k_dn"][0])),
        "k_up = 0, n_up = 1": (full_up.astype(float), e34_exact["p_full_up"]),
        "k_dn = 0, n_dn = 1": (full_dn.astype(float), e34_exact["p_full_dn"]),
    }
    print(f"\n  E3 (n_tau={E34_N}, {ch.n} measurements every {E34_EVERY} sweeps)")
    for name, (series, want) in cases.items():
        got, err = _fraction(series)
        sigma = abs(got - want) / err
        print(f"    P({name:>19s}) = {got:.4f} +- {err:.4f}   exact {want:.4f}   ({sigma:.2f} sigma)")
        assert np.count_nonzero(series) > 0, f"{name} never occurred in {ch.n} measurements"
        assert sigma < 4.0, f"{name}: {got:.4f} +- {err:.4f} vs exact {want:.4f}"


def test_e3_the_full_sector_requires_the_complement_move():
    """With ``p_complement = 0`` the sector ``k = 0, n = 1`` has probability exactly zero.

    This is the O3 finding, asserted as a *property of the move set* rather than as a sampler
    statistic: from any configuration with at least one segment the insertion can never fill the
    last gap (the interval must lie strictly inside a gap), and from the empty sector insertion
    always leaves one, so ``n_sigma == 1`` with ``k_sigma == 0`` is unreachable.  Its weight at
    ``eps_d = -U/2`` is not small -- it is the *degenerate partner* of the empty sector -- so a
    chain without M3 is not sampling ``pi``, it is sampling ``pi`` restricted to the complement of
    that sector.
    """
    ch = Sampler(
        E34_MODEL,
        Grid(E34_BETA, E34_N),
        UniformLength(E34_BETA, E34_N),
        2.0,
        seed=20261202,
        p_complement=0.0,
    ).run(n_therm=E34_THERM, n_meas=400, measure_every=20)
    full_up = int(np.count_nonzero((ch.k_up == 0) & (np.rint(ch.l_up) >= E34_N)))
    full_dn = int(np.count_nonzero((ch.k_dn == 0) & (np.rint(ch.l_dn) >= E34_N)))
    print(f"\n    p_complement=0: {full_up} / {full_dn} fully occupied measurements out of {ch.n}")
    assert full_up == 0 and full_dn == 0


def test_e4_n_at_zero_takes_both_values(e34_chain, e34_exact):
    """``n_sigma(0+)`` is 0 and 1 with the exact probabilities.

    ``n_sigma(0+)`` is the quantity the winding-segment and boundary-crossing geometry acts on, so
    it is the observable that would be wrong if the imaginary-time boundary were handled with an
    off-by-one -- and it is the one the P4 estimator for the local moment will use, which is why it
    is verified here rather than assumed.
    """
    ch = e34_chain
    want = e34_exact["marginals"]["n_up_at_zero"]
    up = ch.occupation_up_zero.astype(float)
    dn = ch.occupation_dn_zero.astype(float)
    print(f"\n  E4 (n_tau={E34_N}, {ch.n} measurements)")
    for name, series in (("up", up), ("dn", dn)):
        got, err = _fraction(series)
        sigma = abs(got - want[1]) / err
        print(
            f"    P(n_{name}(0+) = 1) = {got:.4f} +- {err:.4f}   exact {want[1]:.4f}   "
            f"({sigma:.2f} sigma),  n=0 count {int(series.size - series.sum())}"
        )
        assert 0 < int(series.sum()) < series.size, f"n_{name}(0+) took only one value"
        assert sigma < 4.0, f"n_{name}(0+): {got:.4f} +- {err:.4f} vs exact {want[1]:.4f}"
