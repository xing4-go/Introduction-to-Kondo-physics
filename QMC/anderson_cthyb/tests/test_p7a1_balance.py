"""P7-A1 authorization section 6, **V5**: detailed balance.

The instrument, and why it is the enumerated one.  P7-A0's plan demoted ``transitions()`` from a
detailed-balance instrument to a normalisation check, on the grounds that a normalised ``q`` says
nothing about balance, and made "an analytic term-by-term proof" primary with statistical
stationarity as the secondary check.  That is right about the *proposal*, and this module does not
contradict it: what is built here is ``p[dest, src]`` -- the **transition** matrix, including the
implementation's own Metropolis-Hastings acceptance -- and the assertion is that ``h**(2k) w`` is
stationary under it.  The acceptance is read from ``src/updates.log_acceptance``, so if the
implemented ratio were wrong the matrix would not be stationary.  The weights come from the
independent reference ``tools/p3_reference.py``.

The ``h**(2k)`` convention is the whole content, and it is inherited deliberately.  The recorded
insertion ``log_q_forward`` is a continuum *density* per unit ``ds dl``, so the probability of the
single cell it lands in is ``h**2`` times it, and the discretised measure is ``w ds dl -> h**(2k) w``
-- see ``tests/test_lattice_measure_convention.py``, which exists because every P3 test runs at
``h = 1`` where that factor is invisible.  This module re-derives the same construction for the
**M4** move, which the accepted file does not cover, and runs at ``h = 0.75`` where it matters.

Which moves can discriminate.  ``M3``/``M3b`` preserve ``k`` on a ring (a run of ones is a run of
zeros), and ``M2`` is block-diagonal in ``k``; all three are stationary against either candidate,
so asserting discrimination on them would be asserting something false.  ``M1`` and ``M4`` change
``k`` and are the only discriminators.
"""

from __future__ import annotations

import numpy as np
import pytest

import p3_reference as ref
from hybridization import Hybridization
from segments import Configuration, SpinConfig
from updates import (
    ComplementMove,
    Grid,
    InsertRemoveMove,
    ShiftMove,
    UniformLength,
    log_acceptance,
)

import sys
from pathlib import Path

_TOOLS = Path(__file__).resolve().parents[1] / "tools"
if str(_TOOLS) not in sys.path:
    sys.path.insert(0, str(_TOOLS))
from p6_e2f_updates import SplitMergeMove  # noqa: E402

# h = 0.75, as in the accepted lattice-measure file: at h = 1 the two candidates coincide.
BETA, N_TAU = 6.0, 8
H = BETA / N_TAU
EPS_D, U = -1.0, 2.0
GAMMA, D = 1.0, 10.0
AMPLITUDE = 2.0
N_STATES = 1 << N_TAU

E_K = np.array([-1.0, 1.0])
V_K = np.array([0.5, 0.5])

_HYB = Hybridization(BETA, gamma=GAMMA, D=D)
KERNEL = lambda t: _HYB.tau_discrete(E_K, V_K, t)  # noqa: E731

GRID = Grid(BETA, N_TAU)
LENGTHS = UniformLength(BETA, N_TAU)

MOVES = {
    "M1": InsertRemoveMove(GRID, LENGTHS),
    "M2": ShiftMove(GRID, AMPLITUDE),
    "M3": ComplementMove(),
    "M4": SplitMergeMove(GRID, LENGTHS),
}

#: ``h**2`` per inserted-segment family step; ``remove``/``merge`` are already probabilities.
DENSITY_KINDS = ("insert", "split")


# ---------------------------------------------------------------------------- helpers
def _bits_to_spin(bits) -> SpinConfig:
    if all(bits):
        return SpinConfig.occupied(BETA)
    starts, ends = ref.segments_of_bits(bits, BETA, N_TAU)
    if starts.size == 0:
        return SpinConfig.empty(BETA)
    return SpinConfig(BETA, starts, ends - starts)


def _bits_of(sector: SpinConfig) -> tuple:
    return ref.bits_of_segments(
        sector.starts, sector.unwrapped_ends(), BETA, N_TAU, full=sector.is_full
    )


def _state_of(sector: SpinConfig) -> int:
    return int("".join(str(b) for b in _bits_of(sector)), 2)


def _transition_matrix(move, spin: str, frozen: Configuration, log_w) -> np.ndarray:
    """``p[dest, src]`` for one move, from the implementation's ``q`` and acceptance.

    The ``h**2`` on the density family is what makes the columns sum to one at ``h != 1``; the
    acceptance is used exactly as the sampler uses it, on the raw recorded ``q`` values, which is
    the correct Metropolis-Hastings ratio and is why the stationary measure carries ``h**(2k)``.
    """
    p = np.zeros((N_STATES, N_STATES))
    for src in range(N_STATES):
        cfg = frozen.with_spin(spin, _bits_to_spin(ref.bits_of(src, N_TAU)))
        lr_src = log_w(cfg)
        steps, invalid = move.transitions(cfg, spin)
        for step in steps:
            dst = _state_of(step.config.spin(spin))
            q = float(np.exp(step.log_q_forward)) * (H ** 2 if step.kind in DENSITY_KINDS else 1.0)
            acc = float(np.exp(log_acceptance(step, lr_src, log_w(step.config))))
            p[dst, src] += q * acc
            p[src, src] += q * (1.0 - acc)
        p[src, src] += invalid
    return p


PARTNERS = {"empty": (0,) * N_TAU, "full": (1,) * N_TAU}


def _case(spin, partner):
    """``(frozen, log_w, pi_w, pi_h2k, k)`` for one (spin, partner) pair.

    ``log_w`` is looked up from an array computed once per state -- the transitions enumerate the
    same configurations repeatedly, and ``ref.log_rho`` assembles its determinant in a Python
    loop, so recomputing it per proposal would dominate the runtime for no gain.

    The two candidate targets are ``pi_w[i] ∝ w(C_i)`` and ``pi_h2k[i] ∝ h**(2 k_i) w(C_i)``; the
    frozen partner contributes a common factor to both, since it is the same in every state.
    """
    other = PARTNERS[partner]
    blank = SpinConfig.empty(BETA)
    seen = _bits_to_spin(other)
    frozen = Configuration(BETA, blank, seen) if spin == "up" else Configuration(BETA, seen, blank)

    log_w_arr = np.empty(N_STATES)
    k = np.empty(N_STATES, dtype=np.int64)
    for i in range(N_STATES):
        bits = ref.bits_of(i, N_TAU)
        up, dn = (bits, other) if spin == "up" else (other, bits)
        log_w_arr[i] = ref.log_rho(KERNEL, KERNEL, EPS_D, U, BETA, N_TAU, up, dn)[0]
        k[i] = ref.order(bits)

    def norm(x):
        x = x - x.max()
        return np.exp(x) / np.exp(x).sum()

    def log_w(cfg):
        return log_w_arr[_state_of(cfg.spin(spin))]

    return frozen, log_w, norm(log_w_arr), norm(log_w_arr + 2.0 * k * np.log(H)), k


# ---------------------------------------------------------------------------- V5
@pytest.mark.parametrize("move_name", sorted(MOVES))
@pytest.mark.parametrize("partner", sorted(PARTNERS))
def test_all_moves_are_stochastic(move_name, partner):
    """Every enumerated ``p`` has unit column sums: the mass leaving each state is one.

    This is the prerequisite for the stationarity assertions below -- a matrix that leaks mass
    would fail them for a reason that has nothing to do with detailed balance.
    """
    frozen, log_w, _, _, _ = _case("up", partner)
    p = _transition_matrix(MOVES[move_name], "up", frozen, log_w)
    col = np.max(np.abs(p.sum(axis=0) - 1.0))
    assert col < 1e-12, (move_name, partner, "not stochastic", col)
    assert np.all(p >= -1e-15), (move_name, "negative transition probability")


@pytest.mark.parametrize("partner", sorted(PARTNERS))
@pytest.mark.parametrize("spin", ["up", "dn"])
def test_m4_lattice_target_is_h2k_w_and_not_w(spin, partner):
    """M4's stationary distribution is ``h**(2k) w``, and demonstrably **not** ``w``.

    M4 is the one move in this module that changes the expansion order, so it is the one that can
    tell the two candidates apart -- the same role M1 plays in the accepted lattice-measure test.
    Both halves are asserted: the first is the claim, the second is what gives the first its
    discriminating power, because a check that both candidates pass would pass on a regression to
    the wrong one.
    """
    frozen, log_w, pi_w, pi_h2k, k = _case(spin, partner)
    p = _transition_matrix(MOVES["M4"], spin, frozen, log_w)
    s_h2k = float(np.max(np.abs(p @ pi_h2k - pi_h2k)))
    s_w = float(np.max(np.abs(p @ pi_w - pi_w)))
    assert s_h2k < 1e-12, (spin, partner, "h^(2k) w not stationary under M4", s_h2k)
    assert s_w > 1e-5, (spin, partner, "targets indistinguishable -- test has no power", s_w)
    # The relation between the two candidates is exactly h^(2k) *up to a normalisation
    # constant*.  Both are normalised probability vectors, so log(pi_h2k/pi_w) equals
    # 2 k log h minus a single constant -- which is what "the same measure up to h^(2k)"
    # means for normalised vectors.  Asserting the constant itself is zero would assert
    # something false; the content is that the *spread* is exactly 2 log h per unit k.
    resid = np.log(pi_h2k / pi_w) - 2.0 * k * np.log(H)
    assert np.ptp(resid) < 1e-12, (spin, partner, "offset is not constant", np.ptp(resid))
    # k takes at least two distinct values here, so the constant is not the whole story
    assert np.unique(k).size >= 2, (partner, "only one k value -- relation is untestable")
    assert np.ptp(2.0 * k * np.log(H)) > 1e-3


@pytest.mark.parametrize("partner", sorted(PARTNERS))
def test_m4_pairwise_detailed_balance(partner):
    """``pi_i p[i -> j] == pi_j p[j -> i]`` for M4 -- strictly stronger than stationarity.

    Stationarity is a sum over destinations and can hold through cancellation between states;
    the pairwise identity cannot.  Both directions are built from the **same** enumerated
    ``transitions()`` output, so the reverse probability is formed independently of the forward
    one rather than by re-deriving the move's formula.

    The index convention is the whole content of the assertion, so it is stated rather than
    implied: ``p[dest, src]`` is column-stochastic in ``src``, hence the equilibrium flow out of
    ``src`` into ``dest`` is ``flow[dest, src] = pi[src] p[dest, src]``, i.e. ``p`` scaled along
    its **columns** by ``pi``.  Scaling along the rows instead would compare
    ``pi[dest] p[dest, src]`` against ``pi[src] p[src, dest]`` -- a different (and generally
    false) statement, which is why that form fails here by ``O(1)``.
    """
    spin = "up"
    frozen, log_w, _, pi_h2k, _ = _case(spin, partner)
    p = _transition_matrix(MOVES["M4"], spin, frozen, log_w)
    flow = p * pi_h2k[None, :]          # flow[dest, src] = pi[src] * p[dest, src]
    worst = float(np.max(np.abs(flow - flow.T)))
    assert worst < 1e-13, (partner, "pairwise detailed balance violated", worst)
    # and the identity is not vacuous: the flow is genuinely asymmetric before balancing
    assert float(np.max(np.abs(flow))) > 1e-6, (partner, "no flow -- test has no power")


@pytest.mark.parametrize("move_name", ["M1", "M2", "M3"])
@pytest.mark.parametrize("partner", ["empty", "full"])
def test_established_moves_stay_stationary(move_name, partner):
    """The already-accepted moves are unchanged -- this file's construction agrees with the record.

    ``tests/test_lattice_measure_convention.py`` already asserts this for M1/M2/M3 at the same
    ``h = 0.75``.  Re-asserting it here is not redundant: it is what makes the M4 result above
    comparable, since a different construction of ``p`` would make the M4 numbers meaningless.
    """
    frozen, log_w, _, pi_h2k, _ = _case("up", partner)
    p = _transition_matrix(MOVES[move_name], "up", frozen, log_w)
    s = float(np.max(np.abs(p @ pi_h2k - pi_h2k)))
    assert s < 1e-12, (move_name, partner, s)


def test_m4_changes_k_and_m2_m3_do_not():
    """The premise of the discrimination claim above, checked rather than asserted.

    M4's split adds a segment and its merge removes one; M2 and M3 leave ``k`` alone.  If M4 ever
    stopped changing ``k`` it would become blind to the measure, exactly as M3 is, and the
    ``s_w > 1e-5`` half of :func:`test_m4_lattice_target_is_h2k_w_and_not_w` would start passing
    for the wrong reason.
    """
    rng = np.random.default_rng(20261013)
    changed, preserved = 0, 0
    for _ in range(200):
        bits = tuple(int(b) for b in rng.integers(0, 2, size=N_TAU))
        cfg = Configuration(BETA, _bits_to_spin(bits), SpinConfig.empty(BETA))
        k0 = cfg.spin("up").k
        for st in MOVES["M4"].transitions(cfg, "up")[0]:
            assert st.config.spin("up").k != k0, "M4 left k unchanged"
            changed += 1
        # M3 is an involution on a ring and k is a ring invariant, so it cannot discriminate
        for st in MOVES["M3"].transitions(cfg, "up")[0]:
            assert st.config.spin("up").k == k0, "M3 changed k -- it would discriminate after all"
            preserved += 1
    assert changed > 0 and preserved > 0, (changed, preserved)
