"""P3 Tests D1 and D2: detailed balance and stationarity of the proposed move set.

D1 (pairwise identity)
----------------------
For every proposed step the two acceptance probabilities and the two proposal densities must
satisfy ``A(C->C') / A(C'->C) = R`` with

    ``R = rho(C') q(C'->C) / (rho(C) q(C->C'))``,  ``A = min(1, R)``,  ``A' = min(1, 1/R)``.

Three separate things are asserted, because they fail for different reasons:

1. the *sample-space* statement ``A = min(1, R)`` -- this is what an implementation can get
   wrong by omitting a proposal-measure factor.  (Two such factors have been found and fixed:
   finding F9, the interval must lie strictly inside a *gap* or the reverse removal cannot return;
   and F8-B, the target carries no ``1/k!``, so the correct M1 acceptance has one ``(k+1)``, not
   the ``(k+1)^2`` the spec's boxed (5.5) prints.)
2. the *reversibility* statement ``A * A' = min(A, A')``, i.e. ``A/A' = R``;
3. the *mutual consistency of the recorded proposal densities*, ``q(C->C')`` as reported by the
   forward step equals ``q(C->C')`` as reported by the reverse step (and likewise for the other
   direction).  This is the one that catches an asymmetric proposal set, and it is checked
   separately because a wrong-but-symmetric pair of ``q`` values would pass (1) and (2) while
   making the chain sample the wrong distribution.

D2 (transition matrix by enumeration)
-------------------------------------
On a lattice the proposal space is finite, so each move's transition matrix can be *enumerated*
exactly rather than sampled.  The space used is genuinely closed -- ``n_tau = 8`` gives
``2^8 = 256`` single-spin states, and the densest state has no gap of the three slices an
insertion needs, so no move leaves it.  The spec's ``n_tau = 40, k <= 2`` truncation is **not**
closed (an insertion from ``k = 2`` reaches ``k = 3``) and a chain truncated to it would not have
``pi`` stationary for a bookkeeping reason; this substitution is recorded in the stage report.

``pi`` is built from :mod:`p3_reference`, which assembles the determinants with its own loop and
counts the occupation times off the bit strings.  The check is therefore of the *implementation's
proposal geometry and acceptance rule* against an independently computed target -- not of the
implementation against itself.
"""

from __future__ import annotations

import numpy as np
import pytest

import p3_reference as ref
from conftest import assert_close
from hybridization import Hybridization
from local_weight import WeightModel
from model import Parameters
from segments import Configuration, SpinConfig
from updates import (
    ComplementMove,
    Grid,
    InsertRemoveMove,
    PairComplementMove,
    ShiftMove,
    UniformLength,
    log_acceptance,
)

BETA, N_TAU = 6.0, 6
EPS_D, U = -1.0, 2.0
GAMMA, D = 1.0, 10.0

#: Two-level discrete bath.  A discrete bath is used on purpose: ``Delta`` is exactly periodic on
#: any grid, so the antiperiodicity of the kernel cannot mask a geometry error, and the weights
#: are cheap enough that the whole ``4096``-state space can be enumerated.
E_K = np.array([-1.0, 1.0])
V_K = np.array([0.5, 0.5])

_HYB = Hybridization(BETA, gamma=GAMMA, D=D)
KERNEL = lambda t: _HYB.tau_discrete(E_K, V_K, t)  # noqa: E731 - a one-line adapter, not logic

MODEL = WeightModel(Parameters(eps_d=EPS_D, U=U, beta=BETA, gamma=GAMMA, D=D), KERNEL, KERNEL)
GRID = Grid(BETA, N_TAU)
LENGTHS = UniformLength(BETA, N_TAU)
AMPLITUDE = 2.0

MOVES = {
    "M1": InsertRemoveMove(GRID, LENGTHS),
    "M2": ShiftMove(GRID, AMPLITUDE),
    "M3": ComplementMove(),
    "M3p": PairComplementMove(),
}

#: Moves whose proposal depends on which spin is named.  ``M3p`` flips both sectors and ignores
#: its ``spin`` argument, so it is stepped through exactly once instead of twice.
PER_SPIN_MOVES = ("M1", "M2", "M3")

#: The moves D2's per-spin enumeration can host.  ``M3p`` cannot: it moves mass *out of* the frozen
#: sector, so a transition matrix whose state space is one sector's ``2^n`` states has no destination
#: label for its proposals (the ``_state_of(step.config.spin(spin))`` row index would silently
#: describe the wrong sector).  It has its own joint-space test instead --
#: :func:`test_d2_pair_complement_is_stationary_on_the_joint_space`.
SPIN_MOVES = {name: move for name, move in MOVES.items() if name in PER_SPIN_MOVES}


# ---------------------------------------------------------------------------- helpers


def _bits_of(sector: SpinConfig) -> tuple:
    """The reference bit string of a spin sector, including the ``k = 0`` sectors."""
    return ref.bits_of_segments(
        sector.starts, sector.unwrapped_ends(), BETA, N_TAU, full=sector.is_full
    )


def _state_of(sector: SpinConfig) -> int:
    return int("".join(str(b) for b in _bits_of(sector)), 2)


def _key(config: Configuration) -> tuple:
    return (_bits_of(config.spin("up")), _bits_of(config.spin("dn")))


def _bits_to_spin(bits) -> SpinConfig:
    """Reference bit string -> ``SpinConfig``, honouring convention C1 for the full sector."""
    if all(bits):
        return SpinConfig.occupied(BETA)
    starts, ends = ref.segments_of_bits(bits, BETA, N_TAU)
    if starts.size == 0:
        return SpinConfig.empty(BETA)
    return SpinConfig(BETA, starts, ends - starts)


def _all_spins() -> list:
    return [_bits_to_spin(b) for _, b in ref.all_bits(N_TAU)]


class _ReferenceLogRho:
    """``ln rho(C)`` from the independent reference, memoised on the bit-string key.

    The reference assembles each determinant in a Python loop, which is the point (it shares no
    code with ``determinant.py``), but the enumeration revisits the same configurations many times
    across frozen partners, so the values are cached.  ``ref.log_rho`` is a pure function of the
    two bit strings, so caching changes no number.
    """

    def __init__(self):
        self._cache: dict = {}

    def __call__(self, config: Configuration) -> float:
        key = _key(config)
        try:
            return self._cache[key]
        except KeyError:
            pass
        value = ref.log_rho(KERNEL, KERNEL, EPS_D, U, BETA, N_TAU, key[0], key[1])[0]
        self._cache[key] = value
        return value


# ---------------------------------------------------------------------------- D1


def test_d1_weights_match_the_reference_over_the_whole_space():
    """``local_weight`` and the independent assembly agree, ``n == 1`` sectors included.

    The fully occupied spin sector is the one that used to be wrong on the reference side: it has
    ``k = 0`` and determinant ``1`` (convention C1) but ``runs_of_ones`` reports it as a single run
    of length ``beta``, so a reference that simply built ``M[0, 0] = Delta(0 - beta)`` would
    assign it the wrong weight -- and the wrong *sign*, since ``Delta(-beta) = -Delta(0)``.
    """
    spins = _all_spins()
    worst = 0.0
    for a in spins:
        for b in spins:
            cfg = Configuration(BETA, a, b)
            got, got_sign = MODEL.log_rho(cfg)
            want, want_sign = ref.log_rho(
                KERNEL, KERNEL, EPS_D, U, BETA, N_TAU, _bits_of(a), _bits_of(b)
            )
            assert got_sign == want_sign, (a, b)
            worst = max(worst, abs(got - want))
    assert worst < 1e-11, f"max |ln rho difference| = {worst:.3e}"


def test_d1_pairwise_acceptance_identity(rng):
    """``A/A' = R`` and ``A = min(1, R)`` for every proposed step, all three moves.

    A ``k_sigma <= 2`` sample is used as the spec directs, so that insertions are plentiful and
    the removal-choice factor of (5.5) -- ``(k+1)``, one only, after F8-B -- is exercised at
    ``k = 0, 1, 2``.
    """
    pool = [s for s in _all_spins() if ref.order(_bits_of(s)) <= 2]
    assert len(pool) >= 8

    log_rho = _ReferenceLogRho()
    n_checked = 0
    for _ in range(60):
        a = pool[int(rng.integers(len(pool)))]
        b = pool[int(rng.integers(len(pool)))]
        cfg = Configuration(BETA, a, b)
        lr_from = log_rho(cfg)
        for name, move in MOVES.items():
            for spin in ("up", "dn"):
                if name not in PER_SPIN_MOVES and spin == "dn":
                    break
                steps, _invalid = move.transitions(cfg, spin)
                for step in steps:
                    dest = step.config
                    # the reverse proposal must exist in the reverse move set, and must report
                    # the *same* pair of proposal densities (checked below)
                    back, _inv_back = move.transitions(dest, spin)
                    matches = [s for s in back if _key(s.config) == _key(cfg)]
                    assert matches, (
                        f"{name}: step on {spin} from {_key(cfg)} to {_key(dest)} has no reverse "
                        f"proposal in the reverse move set"
                    )
                    rev = matches[0]
                    assert_close(
                        step.log_q_reverse, rev.log_q_forward, 1e-14, 1e-14, f"{name} q(C'->C)"
                    )
                    assert_close(
                        step.log_q_forward, rev.log_q_reverse, 1e-14, 1e-14, f"{name} q(C->C')"
                    )

                    lr_to = log_rho(dest)
                    log_R = lr_to - lr_from + step.log_q_reverse - step.log_q_forward
                    a_fwd = float(np.exp(log_acceptance(step, lr_from, lr_to)))
                    a_rev = float(np.exp(log_acceptance(rev, lr_to, lr_from)))
                    assert_close(a_fwd, min(1.0, np.exp(log_R)), 1e-12, 1e-12, f"{name} A")
                    assert_close(a_rev, min(1.0, np.exp(-log_R)), 1e-12, 1e-12, f"{name} A'")
                    # A/A' = R, the form the spec states; only meaningful where A' > 0
                    if a_rev > 0.0:
                        assert_close(
                            a_fwd / a_rev, np.exp(log_R), 1e-12, 1e-12, f"{name} A/A'"
                        )
                    n_checked += 1
    assert n_checked > 1000, f"only {n_checked} steps exercised; the sample is too thin"


# ---------------------------------------------------------------------------- D2


def _transition_matrix(move, spin: str, frozen: Configuration, log_rho) -> np.ndarray:
    """Enumerate ``P[dest, src]`` for one move acting on ``spin`` with the other sector frozen.

    Rejected proposals and geometrically void proposals both appear on the diagonal, and they are
    different things: a rejected proposal happened and was declined, while a void proposal was
    never a move at all.  Both must be added, or the row sums are the *proposal* mass rather than
    the transition probability.
    """
    n = 1 << N_TAU
    p = np.zeros((n, n))
    for src in range(n):
        cfg = frozen.with_spin(spin, _bits_to_spin(ref.bits_of(src, N_TAU)))
        lr_src = log_rho(cfg)
        steps, invalid = move.transitions(cfg, spin)
        for step in steps:
            dst = _state_of(step.config.spin(spin))
            q = float(np.exp(step.log_q_forward))
            acc = float(np.exp(log_acceptance(step, lr_src, log_rho(step.config))))
            p[dst, src] += q * acc
            p[src, src] += q * (1.0 - acc)
        p[src, src] += invalid
    return p


def _db_and_stationarity(p: np.ndarray, pi: np.ndarray, what: str) -> dict:
    """Stochasticity, ``pi P = pi``, and the pairwise detailed-balance residual (relative).

    ``p`` is laid out as ``p[dest, src]``, so the stochasticity condition is the **column** sum
    ``sum_dest p[dest, src] = 1`` -- the mass leaving ``src`` -- and stationarity is ``p @ pi``.
    Both orientations are easy to get backwards and both were wrong in the first version of this
    helper: it asserted on the row sums (which are *not* 1 in general: for the involution M3, row
    ``i`` collects its own rejection ``1 - A(i -> i-bar)`` plus the accepted arrival
    ``A(i-bar -> i)``, equal only if the move is symmetric) and computed ``pi @ p``, which
    transposes the chain.  The two errors very nearly cancelled, leaving a single visible symptom
    -- a stationarity "violation" of 0.79 in a matrix whose pairwise DB residual was 4e-19, a
    combination that is impossible and was the clue that the measurement, not the move, was wrong.
    """
    column = float(np.max(np.abs(p.sum(axis=0) - 1.0)))
    stat = float(np.max(np.abs(p @ pi - pi)))
    lhs = pi[:, None] * p.T
    rhs = pi[None, :] * p
    scale = np.maximum(np.abs(lhs), np.abs(rhs))
    db = float(np.max(np.where(scale > 0.0, np.abs(lhs - rhs) / np.where(scale > 0.0, scale, 1.0), 0.0)))
    return {"column": column, "stationarity": stat, "db": db, "what": what}


@pytest.mark.parametrize("spin", ["up", "dn"])
def test_d2_single_spin_closed_space(spin):
    """Stationarity and pairwise DB per move on the closed single-spin space (256 states).

    With ``beta = n_tau = 6`` the target is ``pi(C) ∝ w(C)`` exactly (the ``h^2k`` cell volume of
    the lattice measure is ``1`` at ``h = 1``, and F8-B removed the spurious ``1/(k_up! k_dn!)``
    from both this reference and the production ``log_rho``), and the other spin is held at the
    empty and at the fully occupied configuration in turn -- the two extremes, so the coupling
    ``l_up_dn`` is exercised at both ends of its range rather than at one arbitrary value.
    """
    log_joint = ref.joint_log_rho(KERNEL, KERNEL, EPS_D, U, BETA, N_TAU)
    pi_joint = ref.normalised_pi(log_joint)

    n = 1 << N_TAU
    worst = {"column": 0.0, "stationarity": 0.0, "db": 0.0, "what": ""}
    for partner_bits in (ref.bits_of(0, N_TAU), ref.bits_of(n - 1, N_TAU)):
        other = "dn" if spin == "up" else "up"
        frozen = Configuration.empty(BETA).with_spin(other, _bits_to_spin(partner_bits))
        log_rho = _ReferenceLogRho()
        # the conditional target: the move never changes the frozen sector, so the correct
        # stationary distribution is pi restricted to that row (any positive multiple of it)
        idx = int("".join(str(b) for b in partner_bits), 2)
        pi = pi_joint[:, idx] if spin == "up" else pi_joint[idx, :]
        assert pi.sum() > 0.0
        for name, move in SPIN_MOVES.items():
            p = _transition_matrix(move, spin, frozen, log_rho)
            out = _db_and_stationarity(p, pi / pi.sum(), f"{name}/{spin}/{partner_bits}")
            for k in ("column", "stationarity", "db"):
                if out[k] > worst[k]:
                    worst[k], worst["what"] = out[k], out["what"]

    print(
        f"\n  D2 single-spin ({spin}, N={N_TAU}, 256 states): "
        f"max|colsum-1|={worst['column']:.3e}  max|piP-pi|={worst['stationarity']:.3e}  "
        f"max rel DB={worst['db']:.3e}  (worst: {worst['what']})"
    )
    assert worst["column"] < 1e-12, worst
    assert worst["stationarity"] < 1e-14, worst
    assert worst["db"] < 1e-12, worst


def test_d2_joint_space_both_spins_move():
    """The full joint space (``4096`` states) with both sectors coupled through ``l_{up dn}``.

    The single-spin test holds one sector fixed; here every one of the ``64`` configurations of the
    *other* sector is used as the frozen partner in turn, so the coupling term of the weight enters
    the acceptance for every value it can take.  This is the check that would fail if the
    interaction were dropped from the acceptance or applied to the wrong sector.

    Only the per-spin moves appear here (``SPIN_MOVES``); the both-spin complement is still checked
    against ``pi``, in its own test, which is what keeps the set exhaustive.
    """
    log_joint = ref.joint_log_rho(KERNEL, KERNEL, EPS_D, U, BETA, N_TAU)
    pi_joint = ref.normalised_pi(log_joint)
    n = 1 << N_TAU

    worst = {"column": 0.0, "stationarity": 0.0, "db": 0.0, "what": ""}
    log_rho = _ReferenceLogRho()
    for b in range(n):
        frozen = Configuration.empty(BETA).with_spin("dn", _bits_to_spin(ref.bits_of(b, N_TAU)))
        pi = pi_joint[:, b]
        pi = pi / pi.sum()
        for name, move in SPIN_MOVES.items():
            p = _transition_matrix(move, "up", frozen, log_rho)
            out = _db_and_stationarity(p, pi, f"{name}/dn_state={b}")
            for k in ("column", "stationarity", "db"):
                if out[k] > worst[k]:
                    worst[k], worst["what"] = out[k], out["what"]

    print(
        f"\n  D2 joint (N={N_TAU}, {n}x{n} states, {n} frozen partners): "
        f"max|colsum-1|={worst['column']:.3e}  max|piP-pi|={worst['stationarity']:.3e}  "
        f"max rel DB={worst['db']:.3e}  (worst: {worst['what']})"
    )
    assert worst["column"] < 1e-12, worst
    assert worst["stationarity"] < 1e-13, worst
    assert worst["db"] < 1e-12, worst


def test_d2_pair_complement_is_stationary_on_the_joint_space():
    """The both-spin complement (finding F10) has ``pi`` stationary on the joint space.

    The pair move is a fixed-point-free involution, so its transition matrix is
    ``P[C-bar, C] = A(C -> C-bar)`` and ``P[C, C] = 1 - A(...)``: each state has exactly one
    destination and no self-loop except through rejection.  Stationarity therefore reduces to

        ``pi(C') (1 - A(C' -> C'-bar)) + pi(C'-bar) A(C'-bar -> C')  ==  pi(C')``

    for every ``C'``, which is what is checked here -- with ``pi`` from the independent enumeration
    and ``A`` from the implementation's acceptance rule, so the check crosses the two.  Because the
    move changes both sectors it cannot be enumerated in the per-spin framework of D2 above, which
    is why it gets its own test rather than a line in that loop.

    The acceptance is *not* assumed to be ``min(1, exp(log R))`` here: ``exp(log R)`` is formed from
    ``log_joint`` directly (the two proposal densities cancel, both being zero).
    """
    log_joint = ref.joint_log_rho(KERNEL, KERNEL, EPS_D, U, BETA, N_TAU)
    pi = ref.normalised_pi(log_joint)
    n = 1 << N_TAU
    mirror = np.arange(n)[::-1]                      # bitwise complement of a state index
    partner = np.ix_(mirror, mirror)                 # the (n-1-a, n-1-b) of every (a, b)

    log_r = log_joint[partner] - log_joint
    a_fwd = np.minimum(1.0, np.exp(log_r))
    a_back = np.minimum(1.0, np.exp(-log_r))
    pi_partner = pi[partner]

    residual = pi * (1.0 - a_fwd) + pi_partner * a_back - pi
    stat = float(np.max(np.abs(residual)))

    lhs, rhs = pi * a_fwd, pi_partner * a_back
    scale = np.maximum(lhs, rhs)
    db = float(np.max(np.where(scale > 0.0, np.abs(lhs - rhs) / np.where(scale > 0.0, scale, 1.0), 0.0)))

    # the involution must actually be fixed-point-free, or the algebra above is not the move's
    assert not np.any(mirror == np.arange(n))

    print(
        f"\n  D2 pair complement (N={N_TAU}, {n}x{n} states): max|piP-pi|={stat:.3e}  "
        f"max rel DB={db:.3e}"
    )
    assert stat < 1e-13, stat
    assert db < 1e-12, db


def test_d2_sign_is_positive_for_every_configuration():
    """``w(C) >= 0`` on the whole space -- the premise that makes ``<sign> = 1`` and not physics.

    AGENTS.md: ``<sign> < 1`` for this model means a bug, not physics.  Checking the sign of every
    weight directly is stronger than looking at the sampled average, which could be ``1`` because
    negative-weight configurations are rare rather than because they do not exist.
    """
    negatives = []
    for _, bu in ref.all_bits(N_TAU):
        for _, bd in ref.all_bits(N_TAU):
            _, sign = ref.log_rho(KERNEL, KERNEL, EPS_D, U, BETA, N_TAU, bu, bd)
            if sign < 0.0:
                negatives.append((bu, bd))
    assert not negatives, f"{len(negatives)} negative-weight configurations, e.g. {negatives[:3]}"


# ---------------------------------------------------------------------------- F8-B


def test_m1_insertion_acceptance_has_exactly_one_removal_factor():
    """F8-B regression: the M1 insertion ratio is ``(w'/w) * beta / ((k+1) p_l(l))``.

    One ``(k+1)``, not two.  The spec's boxed (5.5) prints ``(w'/w) * beta / ((k+1)^2 p_l(l))``,
    which is the acceptance of the *labelled* measure ``rho = w/(k! k!)``.  F8-B established that
    the canonical target is ``rho = w`` itself (docs/F8B_stage_report.md), so exactly one
    ``(k+1)`` survives -- the uniform choice among the ``k+1`` removable segments of the reverse
    removal.  The spurious second one came from the ``lgamma(k_sigma + 1)`` of ``log_rho``; this
    test fails by ``ln(k+1)`` if it is ever reintroduced (``ln 2`` at ``k = 1 -> 2``).

    The closed form is derived from the *implemented* proposal densities, written out by hand:
    the insertion draws a position with density ``1/beta`` and a length with density ``p_l``, the
    removal branch of the reverse move picks one of the ``k+1`` segments with probability
    ``1/(k+1)``, and the ``BRANCH`` factor is common to both directions.  The weights come from
    ``WeightModel.log_weight``.  The step's own ``log_q_forward`` / ``log_q_reverse`` are
    deliberately **not** used to build it, so this is not the implementation compared with itself.
    """
    pool = [s for s in _all_spins() if ref.order(_bits_of(s)) == 1]
    assert pool, "no single-segment spin sector on this lattice"
    move = MOVES["M1"]
    partners = (SpinConfig(BETA), SpinConfig.occupied(BETA))
    n_checked = 0
    for up in pool:
        for dn in partners:
            cfg = Configuration(BETA, up, dn)
            log_w_from, _ = MODEL.log_weight(cfg)
            k = cfg.spin("up").k
            assert k == 1
            steps, _ = move.transitions(cfg, "up")
            for step in steps:
                if step.kind != "insert":
                    continue
                c_to = step.config
                # the inserted length, read off the occupation-time increase (independent of how
                # the sector stores its segments)
                length = c_to.lengths()[0] - cfg.lengths()[0]
                assert length > 0.0
                log_w_to, _ = MODEL.log_weight(c_to)
                expected = (
                    log_w_to - log_w_from
                    + np.log(BETA)                                  # 1 / q_ins position part
                    - np.log(k + 1)                                 # uniform removal of k+1
                    - LENGTHS.log_pdf(length)
                )
                got = log_acceptance(step, log_w_from, log_w_to)
                assert got == pytest.approx(min(0.0, expected), rel=0, abs=1e-12), (
                    f"insertion from k={k} to k={k + 1}: acceptance {got:.12f} != "
                    f"min(0, {expected:.12f}); a discrepancy of ln(k+1) = "
                    f"{np.log(k + 1):.12f} means the (k+1) factor is duplicated, i.e. the "
                    f"spurious 1/k! is back in log_rho"
                )
                n_checked += 1
    assert n_checked >= 4, n_checked
    print(f"\n  F8-B M1 ratio pinned on {n_checked} insertions; one (k+1) confirmed")
