"""F7 — the CT-HYB expansion measure and its factorial content.

The question this file answers, deterministically and without any Monte Carlo:

    does the ``1/k_sigma!`` carried by ``local_weight.WeightModel.log_rho`` belong in the
    configuration measure of the Anderson hybridisation expansion?

It does not.  Derivation: ``docs/F7_measure_derivation.md``.  Independent finite-bath oracle:
``docs/F7_low_order_oracle.py`` (exact, node-independent, discriminates the two conventions by a
factor of exactly ``2`` at ``k = 2``).  Candidate comparison: ``docs/F7_candidate_comparison.md``.

Three tests here are *pure combinatorics* and must pass on any correct implementation, and one
— :func:`test_target_density_carries_no_residual_factorial` — is the **deliberate, minimal
failing regression test** required by F7 §7 before the responsible production component is
touched.  It fails today, by exactly ``ln 2``, which is the whole of the discrepancy.
"""

from __future__ import annotations

import itertools
import math

import pytest

from hybridization import Hybridization
from local_weight import WeightModel
from model import Parameters
from segments import Configuration, SpinConfig

BETA = 6.0
EPS_D, U = -1.0, 2.0
GAMMA, D = 1.0, 10.0
E_K = [-1.0, 1.0]
V_K = [0.5, 0.5]

_HYB = Hybridization(BETA, gamma=GAMMA, D=D)
KERNEL = lambda t: _HYB.tau_discrete(E_K, V_K, t)  # noqa: E731 - adapter, not logic
MODEL = WeightModel(Parameters(eps_d=EPS_D, U=U, beta=BETA, gamma=GAMMA, D=D), KERNEL, KERNEL)


# ---------------------------------------------------------------------------
# 1. Pure combinatorics: the factorial is consumed by the orbit size
# ---------------------------------------------------------------------------
@pytest.mark.parametrize("k", [0, 1, 2, 3, 4])
def test_dyson_prefactor_equals_inverse_factorial_squared(k: int) -> None:
    """``(1/(2k)!) * C(2k,k) == 1/(k! k!)``.

    The left side is what the Dyson series gives: a Taylor coefficient and a vertex-type
    assignment count.  The right side is what a segment representation needs.  They are equal,
    so *no* residual ``1/k!`` can survive in the configuration sum.
    """
    lhs = (1.0 / math.factorial(2 * k)) * math.comb(2 * k, k)
    rhs = 1.0 / (math.factorial(k) ** 2)
    assert lhs == pytest.approx(rhs, rel=1e-15)


@pytest.mark.parametrize("n_tau", [4, 6, 8, 10])
@pytest.mark.parametrize("k", [1, 2])
def test_cube_cells_per_configuration_equal_k_factorial_squared(n_tau: int, k: int) -> None:
    """``#cells == k!^2 * #configs`` by exact enumeration of both sides.

    A configuration is the occupation function: the *sets* of creation and annihilation kinks,
    with the alternating interleaving they force.  An ordering cell is a labelled tuple
    ``(alpha_1..alpha_k, beta_1..beta_k)`` of lattice sites.  Permuting the alpha labels or the
    beta labels (``k! * k!`` ways) relabels dummy variables and does not change the
    configuration, so the cube covers each configuration exactly ``k!^2`` times.
    """
    if 2 * k > n_tau:
        pytest.skip("cannot fit k pairs on this lattice")

    sites = range(n_tau)

    def alternates(seq) -> bool:
        return all(seq[i] != seq[i + 1] for i in range(len(seq) - 1))

    # A cell is a time-ordering of the 2k labelled times.  Enumerate it as: a set of 2k lattice
    # sites in increasing time order, an alternating type sequence on those sites, and an
    # assignment of the k alpha labels and the k beta labels to the slots of each type.
    n_cells = sum(
        math.factorial(k) ** 2
        for _ in itertools.combinations(sites, 2 * k)
        for types in itertools.product("ab", repeat=2 * k)
        if types.count("a") == k and alternates(types)
    )
    n_configs = 2 * math.comb(n_tau, 2 * k)

    assert n_cells == 2 * math.factorial(k) ** 2 * math.comb(n_tau, 2 * k)
    assert n_cells == math.factorial(k) ** 2 * n_configs


# ---------------------------------------------------------------------------
# 2. The sampler's own state space is the label quotient, not the cube
# ---------------------------------------------------------------------------
def test_segment_state_does_not_remember_label_order() -> None:
    """A ``SpinConfig`` is a *set* of segments: listing them in another order is the same state.

    This is the structural fact behind the counting theorem — the state space is already the
    quotient by the ``k!`` alpha- and ``k!`` beta-label permutations, so a further ``1/k!`` in
    the weight would be a double count.
    """
    a = SpinConfig(BETA, starts=(1.0, 3.0), lengths=(1.0, 1.0))
    b = SpinConfig(BETA, starts=(3.0, 1.0), lengths=(1.0, 1.0))
    assert a == b
    assert a.k == b.k == 2

    c = Configuration(BETA, a, SpinConfig(BETA))
    d = Configuration(BETA, b, SpinConfig(BETA))
    assert c == d
    assert MODEL.log_weight(c) == pytest.approx(MODEL.log_weight(d), rel=0, abs=1e-14)


# ---------------------------------------------------------------------------
# 3. THE FAILING REGRESSION TEST (F7 §7)
# ---------------------------------------------------------------------------
def test_target_density_carries_no_residual_factorial() -> None:
    """The chain's target must be ``pi(C) ∝ w(C)`` — candidate B, no ``1/(k_up! k_dn!)``.

    ``updates.log_acceptance`` is a pure Metropolis-Hastings ratio built from
    ``log_rho``, so the stationary distribution of the chain *is* ``exp(log_rho)``.  The F7
    derivation and the independent oracle both give the target as ``w`` itself, hence
    ``log_rho`` must equal ``log_weight``.  Today it differs by ``lgamma(k_up+1) + lgamma(k_dn+1)``
    — a factor of exactly ``2`` between the ``k_up = 1`` and ``k_up = 2`` configurations below.

    Expected failure (F7 §9, reported BLOCKED): the measure convention is now settled, but the
    correction has not been applied to ``src/local_weight.py``.
    """
    k1 = Configuration(BETA, SpinConfig(BETA, starts=(1.0,), lengths=(1.0,)),
                       SpinConfig(BETA))
    k2 = Configuration(BETA, SpinConfig(BETA, starts=(1.0, 3.0), lengths=(1.0, 1.0)),
                       SpinConfig(BETA))

    log_rho_1, _ = MODEL.log_rho(k1)
    log_rho_2, _ = MODEL.log_rho(k2)
    log_w_1, _ = MODEL.log_weight(k1)
    log_w_2, _ = MODEL.log_weight(k2)

    excess = (log_rho_2 - log_rho_1) - (log_w_2 - log_w_1)
    assert excess == pytest.approx(0.0, rel=0, abs=1e-12), (
        f"target/weight ratio differs by {excess:+.12f} = -lgamma(3) + lgamma(2) = "
        f"{-math.log(2.0):+.12f}; the k_up = 2 sector is down-weighted by exactly 1/2. "
        "F7: the 1/(k_up! k_dn!) in WeightModel.log_rho is spurious."
    )
