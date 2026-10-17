"""The lattice target density carries the cell volume ``h**(2k)`` -- not ``w`` alone.

Why this test exists
--------------------
Every exact test in P3 runs at ``beta = n_tau = 6``, i.e. ``h = 1``.  At ``h = 1`` the recorded
proposal "densities" (which are the true lattice probabilities divided by ``h**2`` for every
insertion, so that ``pi ∝ h**(2k) w``) coincide numerically with the true lattice probabilities,
and the two candidate targets ``pi ∝ w`` and ``pi ∝ h**(2k) w`` are **the same distribution**.
The whole P3 suite is therefore blind to the difference, and that blindness is not a hypothetical:
it produced a wrong BLOCKED verdict in P4, where ``docs/P4_repro_blocked.py`` compared the chain
at ``h = 5/6`` against ``pi ∝ w`` and reported a 37 sigma discrepancy that did not exist
(``docs/_p4r2_diag1.py``: worst |pull| 37.03 against ``pi ∝ w``, 0.74 against ``pi ∝ h**(2k) w``).

This test removes the blindness by leaving ``h = 1``.  It is exact -- an enumerated transition
matrix, no Monte Carlo -- so it pins the convention rather than sampling it.

What is asserted
----------------
For each per-spin move, on a closed single-spin space at ``h = 6/8 = 0.75``:

1. ``p @ pi == pi`` for ``pi ∝ h**(2k) w`` -- the discretised physical measure ``w ds dl``;
2. ``p @ pi_w != pi_w`` for ``pi_w ∝ w``, by a large, quantified margin -- so the check has
   discriminating power and a regression to ``pi ∝ w`` cannot pass silently;
3. ``pi_h2k / pi_w ∝ h**(2k)`` exactly, which is the relation between the two candidates.

The move's ``log_q_forward``/``log_q_reverse`` and the acceptance come from the **implementation**
(``src/updates.py``); the weights come from the **independent reference** (``tools/p3_reference.py``,
which assembles its determinants in its own Python loop).  So this is the implementation's
proposal geometry and acceptance rule checked against an independently computed target, exactly as
Test D2 is -- but at a lattice spacing where the two targets differ.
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

#: ``h = beta / n_tau = 0.75``.  Deliberately not 1: at ``h = 1`` this test cannot discriminate.
BETA, N_TAU = 6.0, 8
H = BETA / N_TAU
EPS_D, U = -1.0, 2.0
GAMMA, D = 1.0, 10.0

#: Two-level discrete bath, as in Test D2: exactly periodic ``Delta``, cheap weights, and the
#: whole 256-state single-spin space can be enumerated.
E_K = np.array([-1.0, 1.0])
V_K = np.array([0.5, 0.5])
AMPLITUDE = 2.0

_HYB = Hybridization(BETA, gamma=GAMMA, D=D)
KERNEL = lambda t: _HYB.tau_discrete(E_K, V_K, t)  # noqa: E731 - a one-line adapter, not logic

GRID = Grid(BETA, N_TAU)
LENGTHS = UniformLength(BETA, N_TAU)

SPIN_MOVES = {
    "M1": InsertRemoveMove(GRID, LENGTHS),
    "M2": ShiftMove(GRID, AMPLITUDE),
    "M3": ComplementMove(),
}

N_STATES = 1 << N_TAU

#: The only move that can distinguish ``pi ∝ h**(2k) w`` from ``pi ∝ w`` is the one that changes
#: the expansion order -- ``M1``.  ``M2`` is block-diagonal in ``k``, and ``M3`` *also* preserves
#: ``k``: on a ring the number of runs of ones equals the number of runs of zeros, so the
#: complement has the same ``k`` and the cell volume ``h**(2k)`` is unchanged.  Both are therefore
#: stationary against either candidate, and asserting discrimination on them would be asserting
#: something false.
CHANGES_K = ("M1",)


# ---------------------------------------------------------------------------- helpers


def _bits_to_spin(bits) -> SpinConfig:
    """Reference bit string -> ``SpinConfig``, honouring convention C1 for the full sector."""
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
    """Enumerate ``p[dest, src]`` for one move on the closed single-spin space.

    ``log_w`` is ``ln w(C)`` with the *joint* weight, so the frozen partner's own segment length
    enters every acceptance exactly as it does in production.  Invalid proposals -- geometries the
    move's own construction forbids -- are self-loops, which is what the implementation does too.

    **The ``h**2`` on the insertion branch is the whole point of this file.**  A recorded insertion
    ``log_q_forward`` is a continuum *density* per unit ``ds dl`` (``log_position_density`` returns
    ``-ln beta`` and ``UniformLength.log_pdf`` returns ``-ln(beta - h)``), so the probability of the
    single lattice cell it lands in is ``h**2`` times it.  A recorded removal ``log_q_forward`` is
    already a probability (one of ``k``, or one of ``k+1`` in the reverse), and ``transitions()``'s
    ``invalid`` mass is built from the lattice cell count ``n_tau (n_tau - 1)`` -- also a
    probability.  Without the ``h**2`` the column sums are not 1 (measured: 0.389 off at
    ``h = 0.75``), which is exactly how the D2 enumeration at ``h = 1``, where the two conventions
    coincide, came to be taken for the general case.
    """
    p = np.zeros((N_STATES, N_STATES))
    for src in range(N_STATES):
        cfg = frozen.with_spin(spin, _bits_to_spin(ref.bits_of(src, N_TAU)))
        lr_src = log_w(cfg)
        steps, invalid = move.transitions(cfg, spin)
        for step in steps:
            dst = _state_of(step.config.spin(spin))
            q = float(np.exp(step.log_q_forward)) * (H ** 2 if step.kind == "insert" else 1.0)
            acc = float(np.exp(log_acceptance(step, lr_src, log_w(step.config))))
            p[dst, src] += q * acc
            p[src, src] += q * (1.0 - acc)
        p[src, src] += invalid
    return p


def _reference_targets(frozen: Configuration, spin: str, other_bits) -> tuple:
    """``(pi_w, pi_h2k)`` on the single-spin space, from the independent reference.

    ``pi_w[i] ∝ w(C_i)`` and ``pi_h2k[i] ∝ h**(2 k_i) w(C_i)``.  The frozen partner contributes a
    common factor to both, since it is the same in every state of the row.  Computed directly
    rather than from ``ref.joint_log_rho``, which would be ``2**8 x 2**8`` reference determinant
    assemblies.
    """
    log_w = np.empty(N_STATES)
    k = np.empty(N_STATES, dtype=np.int64)
    for i in range(N_STATES):
        bits = ref.bits_of(i, N_TAU)
        up, dn = (bits, other_bits) if spin == "up" else (other_bits, bits)
        log_w[i] = ref.log_rho(KERNEL, KERNEL, EPS_D, U, BETA, N_TAU, up, dn)[0]
        k[i] = ref.order(bits)

    def norm(x):
        x = x - x.max()
        return np.exp(x) / np.exp(x).sum()

    return norm(log_w), norm(log_w + 2.0 * k * np.log(H)), k


# ---------------------------------------------------------------------------- tests


@pytest.mark.parametrize("spin", ["up", "dn"])
@pytest.mark.parametrize("partner", ["empty", "full"])
def test_lattice_target_is_h2k_w_and_not_w(spin, partner):
    """``p @ pi == pi`` for ``pi ∝ h**(2k) w``, and demonstrably not for ``pi ∝ w``."""
    other = "dn" if spin == "up" else "up"
    if partner == "empty":
        other_bits = ref.bits_of(0, N_TAU)
        frozen = Configuration.empty(BETA).with_spin(other, _bits_to_spin(other_bits))
    else:
        other_bits = ref.bits_of(N_STATES - 1, N_TAU)
        frozen = Configuration.empty(BETA).with_spin(other, _bits_to_spin(other_bits))

    pi_w, pi_h2k, k = _reference_targets(frozen, spin, other_bits)

    # (3) the two candidates differ by exactly the cell volume: pi_h2k / pi_w ∝ h**(2k)
    ratio = pi_h2k / pi_w
    scaled = ratio / H ** (2 * k)
    assert np.max(np.abs(scaled - scaled[0])) < 1e-12, (
        "pi_h2k / pi_w is not proportional to h**(2k)"
    )

    cache: dict = {}

    def log_w(config: Configuration) -> float:
        key = (_bits_of(config.spin("up")), _bits_of(config.spin("dn")))
        try:
            return cache[key]
        except KeyError:
            value = ref.log_rho(
                KERNEL, KERNEL, EPS_D, U, BETA, N_TAU, key[0], key[1]
            )[0]
            cache[key] = value
            return value

    matrices = {}
    worst = []
    for name, move in SPIN_MOVES.items():
        p = _transition_matrix(move, spin, frozen, log_w)
        matrices[name] = p
        column = float(np.max(np.abs(p.sum(axis=0) - 1.0)))
        s_h2k = float(np.max(np.abs(p @ pi_h2k - pi_h2k)))
        s_w = float(np.max(np.abs(p @ pi_w - pi_w)))
        assert column < 1e-12, (name, spin, partner, "not stochastic", column)
        # (1) the chain is stationary against the discretised physical measure
        assert s_h2k < 1e-12, (name, spin, partner, "h^(2k) w not stationary", s_h2k)
        # (2) discrimination.  Only a move that changes k can tell the two targets apart, so this
        #     is asserted only for M1 (see CHANGES_K).  The threshold is not a tolerance on
        #     physics: the residual of a genuinely stationary pair is at the 1e-13 round-off floor,
        #     while the smallest discrimination measured here is 5.5e-4, so 1e-5 separates "the
        #     test can see the difference" from "it cannot" by eight orders of magnitude either way.
        if name in CHANGES_K:
            assert s_w > 1e-5, (name, spin, partner, "targets indistinguishable", s_w)
        worst.append((name, s_h2k, s_w))

    # the sweep, composed: M1 then M2 then M3, as Sampler.sweep orders them
    total = matrices["M3"] @ matrices["M2"] @ matrices["M1"]
    column = float(np.max(np.abs(total.sum(axis=0) - 1.0)))
    s_h2k = float(np.max(np.abs(total @ pi_h2k - pi_h2k)))
    s_w = float(np.max(np.abs(total @ pi_w - pi_w)))
    assert column < 1e-12, ("sweep", spin, partner, "not stochastic", column)
    assert s_h2k < 1e-12, ("sweep", spin, partner, "h^(2k) w not stationary", s_h2k)
    assert s_w > 1e-5, ("sweep", spin, partner, "targets indistinguishable", s_w)

    print(
        f"\n  lattice target ({spin}, partner={partner}, h={H:g}): "
        + "  ".join(f"{n}: |p.pi_h2k-pi_h2k|={a:.2e} |p.pi_w-pi_w|={b:.2e}" for n, a, b in worst)
        + f"   sweep: {s_h2k:.2e} / {s_w:.2e}"
        + "   (at h=1 the second of each pair is 0: this test is blind there)"
    )


def test_the_two_candidates_are_identical_at_h_equal_one():
    """The reason every P3 exact test is blind to this: at ``h = 1`` the cell volume is 1.

    Stated as a test rather than a comment so that the blindness is a recorded, checkable fact
    instead of a claim in a docstring.
    """
    n_tau = int(BETA)  # h = beta / n_tau = 1
    h = BETA / n_tau
    assert h == 1.0
    for k in range(0, n_tau + 1):
        assert h ** (2 * k) == 1.0
