"""P7-A1 authorization section 6, **V8** and **V9**.

Authorization numbering: **V8** spin and particle-hole symmetry, **V9** exact ``U = 0`` and
atomic-limit checks where applicable.

What these can and cannot establish.  Section 6 adds, of V9, that "the P7-A0 V9 independent
interacting continuum reference remains unavailable", and instructs that passing ``U = 0`` or
atomic-limit checks must **not** be claimed to resolve that limitation.  This module is written to
that instruction: every assertion here is against an exactly solvable limit (``V = 0``, or
``U = 0`` where the model is a quadratic form), and none of them constrains the interacting
continuum.  The interacting reference gap is restated by
:func:`test_this_module_does_not_claim_an_interacting_reference`.

Three kinds of exact statement are used, and they test different objects:

* **Symmetry of the weight** (V8).  ``log_rho`` is exactly invariant under swapping the two spins
  at ``h = 0``, and under the particle-hole map ``C -> complement(C)`` at ``eps_d = -U/2`` with a
  particle-hole-symmetric bath.  These are properties of ``tools/p3_reference.py`` and of the
  determinant engine underneath it, checked per configuration over a random sample.
* **The atomic limit** (V9a).  At ``V = 0`` the model is four states and the weight is a
  Boltzmann factor.  ``local_weight.log_local_weight`` must reproduce it, and the two independent
  atomic references must agree with each other and with the closed form the specification
  prefers.
* **``U = 0``** (V9b).  With no interaction the model is quadratic, so the two spin sectors
  decouple: ``log_rho(C)`` must equal ``log_rho(C_up, 0) + log_rho(0, C_dn)`` exactly, and the
  impurity occupation is available in closed form.  The chain at the end of the file compares the
  *new solver* against that closed form -- the only assertion here that exercises sampling rather
  than algebra.

  **Corrected by P7-A1R section 2.**  The closed form used there must be the one belonging to the
  bath the chain samples.  Until P7-A1R this module compared the continuous-bath chain against
  ``_free_fermion_reference``, the exact occupation of the ``N_b = 2`` **finite** bath ``E_K``,
  and recorded a 36.5-sigma failure that was a property of the benchmark rather than of the solver.
  The chain is now compared against :func:`_continuous_u_zero_reference`, the continuum's own
  ``U = 0`` occupation; ``_free_fermion_reference`` remains, with its scope stated, as the
  finite-bath reference it always was.  The original file, the failing log and the wrong-model
  assertion are preserved unedited under ``legacy/p7a1/``, and the corrected versioned suite is
  ``tests/test_p7a1r_reference.py``.
"""

from __future__ import annotations

import math
import time

import numpy as np
import pytest

import atomic_exact as ae
import atomic_matrix as am
import p3_reference as ref
from hybridization import Hybridization
from local_weight import log_local_weight

import sys
from pathlib import Path

_TOOLS = Path(__file__).resolve().parents[1] / "tools"
if str(_TOOLS) not in sys.path:
    sys.path.insert(0, str(_TOOLS))

BETA = 10.0
N_TAU = 64
GAMMA, D = 1.0, 10.0
E_K = np.array([-1.0, 1.0])
V_K = np.array([0.5, 0.5])

_HYB = Hybridization(BETA, gamma=GAMMA, D=D)


def _kernel():
    return lambda t: _HYB.tau_discrete(E_K, V_K, t)


K = _kernel()


def _random_bits(rng, n=N_TAU):
    return tuple(int(b) for b in rng.integers(0, 2, size=n))


# ---------------------------------------------------------------------------------------
# V8: spin and particle-hole symmetry
# ---------------------------------------------------------------------------------------
def test_spin_swap_is_an_exact_symmetry_of_the_weight():
    """``rho(up, dn) == rho(dn, up)`` bitwise, at ``h = 0`` and any ``eps_d``, ``U``.

    At ``h = 0`` the two spin species enter the weight only through the two determinants, so
    exchanging the sectors must exchange the two factors and nothing else.  The check is
    per-configuration, so it needs no ensemble and no error bar.  It is asserted at a level the
    two determinants' order of multiplication cannot break: the measured maximum over 200 random
    configurations is exactly ``0.0``.

    The non-triviality guard matters here.  A weight that ignored the up/dn arguments entirely
    would also pass the swap test, so the spread of the values is asserted separately -- the
    sixteen-ish orders of magnitude the segment weights actually span.
    """
    rng = np.random.default_rng(20261013)
    worst, vals = 0.0, []
    for _ in range(200):
        up, dn = _random_bits(rng), _random_bits(rng)
        a = ref.log_rho(K, K, -1.0, 2.0, BETA, N_TAU, up, dn)[0]
        b = ref.log_rho(K, K, -1.0, 2.0, BETA, N_TAU, dn, up)[0]
        worst = max(worst, abs(a - b))
        vals.append(a)
    assert worst == 0.0, f"spin swap changed the weight by {worst:.3e}"
    # non-triviality: the weight is a real function of the configuration
    assert np.ptp(vals) > 1.0, f"weights nearly constant (ptp={np.ptp(vals):.3e}) -- test is vacuous"


@pytest.mark.parametrize("U", [2.0, 4.0])
def test_particle_hole_symmetry_at_half_filling(U):
    """``rho(C) == rho(complement(C))`` at ``eps_d = -U/2`` with a symmetric bath.

    The particle-hole map is ``d -> d^dag`` together with ``eps_k -> -eps_k``; it sends
    ``n -> 1 - n``, i.e. segments to gaps and back, so in the segment representation it is exactly
    ``SpinConfig.complement`` on both sectors.  It is a symmetry of the Hamiltonian when
    ``eps_d = -eps_d - U``, i.e. ``eps_d = -U/2``, and when the bath is particle-hole symmetric
    (``E_K = (-1, +1)`` with equal ``V_K``, and the flat band ``|eps| <= D`` in the continuum).
    The kernel itself is symmetric, ``Delta(tau) = Delta(beta - tau)``, which
    :func:`test_kernel_is_particle_hole_symmetric` asserts directly.

    Measured: max ``|rho(C) - rho(complement C)| = 2.13e-14``.  That is round-off, not a residual
    asymmetry -- the two weights are assembled from determinants of different matrices and only
    agree to the accuracy of the ``logsumexp`` and the LU factorisation.
    """
    rng = np.random.default_rng(20261013)
    eps_d = -U / 2.0
    worst = 0.0
    for _ in range(200):
        up, dn = _random_bits(rng), _random_bits(rng)
        a = ref.log_rho(K, K, eps_d, U, BETA, N_TAU, up, dn)[0]
        cu = tuple(1 - x for x in up)
        cd = tuple(1 - x for x in dn)
        b = ref.log_rho(K, K, eps_d, U, BETA, N_TAU, cu, cd)[0]
        worst = max(worst, abs(a - b))
    assert worst < 1e-12, f"U={U}: particle-hole violation {worst:.3e}"


def test_particle_hole_symmetry_has_power_off_half_filling():
    """The same comparison at ``eps_d != -U/2`` must fail, and by a lot.

    Without this, :func:`test_particle_hole_symmetry_at_half_filling` would still pass on a weight
    that happened to be invariant under complementing for some unrelated reason (for instance one
    that ignored ``eps_d``).  Half filling is the *only* ``eps_d`` at which the map is a symmetry,
    so moving off it is the sharpest available control.
    """
    rng = np.random.default_rng(20261013)
    U = 2.0
    worst = 0.0
    for _ in range(50):
        up, dn = _random_bits(rng), _random_bits(rng)
        a = ref.log_rho(K, K, 0.0, U, BETA, N_TAU, up, dn)[0]
        cu = tuple(1 - x for x in up)
        cd = tuple(1 - x for x in dn)
        b = ref.log_rho(K, K, 0.0, U, BETA, N_TAU, cu, cd)[0]
        worst = max(worst, abs(a - b))
    assert worst > 1e-3, f"off half filling the map changed nothing (max {worst:.3e}) -- no power"


def test_kernel_is_particle_hole_symmetric():
    """``Delta(tau) = Delta(beta - tau)`` on ``(0, beta)`` -- the structural reason for V8 above.

    This is the continuous-bath kernel of authorization section 3, not a finite-bath stand-in, and
    it is the one ingredient the symmetry tests above cannot see (they are handed the kernel).
    Endpoints are excluded deliberately: ``Delta(0) = -D/pi`` and ``Delta(beta) = +D/pi`` are the
    two sides of the jump at the seam, so the identity is a statement about the open interval.
    """
    h = BETA / 97.0
    worst = 0.0
    for i in range(1, 97):
        t = i * h
        worst = max(worst, abs(float(_HYB.tau(t)) - float(_HYB.tau(BETA - t))))
    assert worst < 1e-13, f"kernel PH asymmetry {worst:.3e}"


# ---------------------------------------------------------------------------------------
# V9a: the atomic limit
# ---------------------------------------------------------------------------------------
@pytest.mark.parametrize("eps_d,U", [(-1.0, 2.0), (-2.0, 5.0), (-0.5, 0.5)])
def test_atomic_limit_weight_is_the_four_state_boltzmann_sum(eps_d, U):
    """``log_local_weight`` at the four constant occupations equals ``-beta E`` for the four states.

    At ``V = 0`` the impurity has four states with energies ``0, eps_d, eps_d, 2 eps_d + U`` and
    the configuration weight is a Boltzmann factor.  Writing the occupation times as
    ``l_sigma = beta n_sigma`` and ``l_updn = beta n_up n_dn`` turns ``w_loc`` into exactly that
    Boltzmann factor, so the four constant occupations must return ``0``, ``-beta eps_d`` twice,
    and ``-beta (2 eps_d + U)``.  The middle-two degeneracy is the spin degeneracy and is asserted
    as a degeneracy, not as two separate numbers.
    """
    got = [
        log_local_weight(0.0, 0.0, 0.0, eps_d, U),
        log_local_weight(BETA, 0.0, 0.0, eps_d, U),
        log_local_weight(0.0, BETA, 0.0, eps_d, U),
        log_local_weight(BETA, BETA, BETA, eps_d, U),
    ]
    want = [0.0, -BETA * eps_d, -BETA * eps_d, -BETA * (2.0 * eps_d + U)]
    assert got == pytest.approx(want, rel=1e-15, abs=1e-15), (got, want)
    # the Boltzmann sum over those four weights is the atomic partition function
    z_direct = float(np.sum(np.exp(np.array(want) - max(want)))) * math.exp(max(want))
    assert z_direct == pytest.approx(ae.partition_function(eps_d, U, BETA), rel=1e-12)


@pytest.mark.parametrize("eps_d,U", [(-1.0, 2.0), (-2.0, 5.0), (-0.5, 0.5), (0.0, 3.0)])
@pytest.mark.parametrize("h", [0.0, 0.3])
def test_atomic_references_agree_and_match_the_closed_form(eps_d, U, h):
    """Two independent atomic references, and the closed form the specification prefers.

    ``atomic_exact`` sums the four-state Boltzmann weights; ``atomic_matrix`` builds the 4x4
    matrices and uses matrix exponentials.  They share no code path, so agreement is evidence
    about both.  At ``h = 0`` the closed form ``M_loc^2 = 2 e^{-beta eps_d} / Z_at`` holds and is
    the better-conditioned route for moments, so it is asserted too rather than only compared
    against.

    The ``h = 0`` restriction on the closed form is deliberate and is why the quantity is
    parametrised: the closed form counts the singly-occupied weight, and a Zeeman field splits the
    two singly-occupied states, so it is a ``h = 0`` identity.
    """
    a = ae.local_moment_squared(eps_d, U, BETA, h)
    b = am.local_moment_squared(eps_d, U, BETA, h)
    assert abs(a - b) <= 1e-12 * max(1.0, abs(a)), (eps_d, U, h, a, b)
    assert abs(ae.log_partition_function(eps_d, U, BETA, h)
               - am.log_partition_function(eps_d, U, BETA, h)) < 1e-12
    if h == 0.0:
        z_at = 1.0 + 2.0 * math.exp(-BETA * eps_d) + math.exp(-BETA * (2.0 * eps_d + U))
        closed = 2.0 * math.exp(-BETA * eps_d) / z_at
        assert a == pytest.approx(closed, rel=1e-12, abs=1e-14), (eps_d, U, closed, a)
    else:
        # at h != 0 the closed form is not applicable; assert only that h moves the answer
        assert abs(ae.local_moment_squared(eps_d, U, BETA, h)
                   - ae.local_moment_squared(eps_d, U, BETA, 0.0)) > 1e-12


def test_half_filled_atomic_limit_has_exactly_half_occupation():
    """``eps_d = -U/2`` gives ``<n_up> = <n_dn> = 1/2`` exactly, at any ``U`` and ``beta``.

    The atomic limit's particle-hole point, and the reference the interacting half-filled model is
    usually compared against.  It is exact, so it is asserted to round-off rather than to a band.
    """
    for U in (0.5, 2.0, 5.0):
        for beta in (1.0, 10.0, 100.0):
            n_up, n_dn = ae.occupations(-U / 2.0, U, beta)
            assert n_up == pytest.approx(0.5, abs=1e-13), (U, beta, n_up)
            assert n_dn == pytest.approx(0.5, abs=1e-13), (U, beta, n_dn)


# ---------------------------------------------------------------------------------------
# V9b: U = 0
# ---------------------------------------------------------------------------------------
def test_u_zero_factorises_across_spins():
    """``rho(C)`` at ``U = 0`` is the product of two independent single-spin weights.

    This is the exact content of ``U = 0`` for the weight, and it is per-configuration.  With no
    interaction the two spin sectors are independent quadratic problems with the same kernel, so
    ``log rho(C_up, C_dn) = log rho(C_up, empty) + log rho(empty, C_dn)``.  Measured: exactly
    ``0.0`` over 200 random pairs -- the factorisation is exact in the implementation, not merely
    close, which is the strongest available statement that the interaction term is switched off
    cleanly rather than merely small.

    ``U = 0`` in this module is a *separately computed* slice, as the project rules require; it is
    not reached by setting ``x = 1`` in the ``eps_d = -x U`` parameterisation, which is singular
    there.
    """
    rng = np.random.default_rng(20261013)
    eps_d, U = -1.0, 0.0
    empty = (0,) * N_TAU
    worst = 0.0
    for _ in range(200):
        up, dn = _random_bits(rng), _random_bits(rng)
        full = ref.log_rho(K, K, eps_d, U, BETA, N_TAU, up, dn)[0]
        a = ref.log_rho(K, K, eps_d, U, BETA, N_TAU, up, empty)[0]
        b = ref.log_rho(K, K, eps_d, U, BETA, N_TAU, empty, dn)[0]
        worst = max(worst, abs(full - (a + b)))
    assert worst == 0.0, f"U=0 spin factorisation violated by {worst:.3e}"


def _free_fermion_reference(eps_d, beta=BETA):
    """Exact ``U = 0`` impurity occupation for the **two-level bath** ``E_K``, from the resolvent.

    With no interaction the one-body problem is ``(N_b + 1) x (N_b + 1)``.  Its eigenvalues are the
    resolvent poles and the squared first components of the eigenvectors are the spectral weights
    ``|<j|d>|^2``, so ``n = sum_j |<j|d>|^2 f(lambda_j)``.  No Matsubara sum is used: for a finite
    bath the resolvent is closed form.

    **This is the ``N_b = 2`` finite-bath reference, and it is not the model the continuous chain
    samples.**  Until P7-A1R it was also used as the reference for that chain, which was the
    historical failure this stage was authorized to repair: the chain runs ``eps_k is None`` (a
    continuous flat band) and was compared against this bath's ``0.9404396578996268`` instead of
    the continuum's ``0.76188468...``, a difference of ``0.179`` -- 35 times the chain's error bar.
    Its remaining legitimate use is :func:`test_u_zero_exact_occupation_reference`, which checks
    the reference against itself and against the continuum value; the continuous chain is compared
    against :func:`_continuous_u_zero_reference` below.

    Returns ``(n, m_loc_squared, weight_sum)``; ``weight_sum`` is returned so the caller can assert
    the reference's own sanity condition ``sum_j |<j|d>|^2 = 1``.
    """
    one_body = np.zeros((E_K.size + 1, E_K.size + 1))
    one_body[0, 0] = eps_d
    one_body[0, 1:] = V_K
    one_body[1:, 0] = V_K
    one_body[1:, 1:] = np.diag(E_K)
    lam, vec = np.linalg.eigh(one_body)
    weight = vec[0, :] ** 2
    n = float(np.sum(weight / (1.0 + np.exp(beta * lam))))
    # h = 0, so the two spins are independent and <n_up n_dn> = <n_up><n_dn> = n^2
    return n, 2.0 * n * (1.0 - n), float(np.sum(weight))


def _continuous_u_zero_reference(eps_d, beta=BETA, gamma=GAMMA, D=D, N=20_000):
    """The ``U = 0`` occupation of the **continuous flat band**, from ``G_d(i omega_n)``.

    The model the chain in this module actually samples, and the reference P7-A1R's section 2
    requires.  It is computed by :mod:`p7a1r_reference`, which is validated against three
    independent routes (dense-bath exact diagonalisation, real-axis spectral integration with bound
    states, and the analytic limits ``eps_d = 0`` and ``Gamma -> 0``) and which imports no sampler:
    the benchmark is not calibrated on the quantity it tests.

    ``N`` is the retained Matsubara window; the closed-form tail beyond it is added, so the value
    is ``N``-independent at the 1e-10 level.  Returns ``(n, m_loc_squared)``, the second being
    ``2 n (1 - n)``, exact at ``h = 0`` where the two spins are independent.
    """
    import p7a1r_reference as _ref

    n = _ref.n_matsubara(eps_d, beta, gamma, D, N=N)[0]
    return n, 2.0 * n * (1.0 - n)


def test_u_zero_exact_occupation_reference():
    """The ``U = 0`` reference is self-consistent, and ``M_loc^2 = 2 n (1 - n)`` at ``h = 0``.

    Two conditions on the reference itself.  The spectral weights must sum to one, which fails
    loudly if the one-body matrix is assembled wrongly (a missing ``V_k`` off-diagonal entry, or
    ``E_K`` on the wrong diagonal); and the moment identity must hold, which is the ``h = 0``
    consequence of the two spins being independent.  Without these, the chain test below would be
    comparing against a number of unknown provenance.

    The last assertion pins the *difference between the two models* -- the finite bath's ``0.94044``
    against the continuum's ``0.76188`` -- so that the mis-specification this stage repaired cannot
    silently return: a future edit that swapped the references back would fail here, where the two
    numbers sit next to each other.
    """
    for eps_d in (-2.0, -1.0, -0.5, 0.0, 0.5):
        n, m, wsum = _free_fermion_reference(eps_d)
        assert wsum == pytest.approx(1.0, abs=1e-13), (eps_d, wsum)
        assert 0.0 < n < 1.0, (eps_d, n)
        assert m == pytest.approx(2.0 * n * (1.0 - n), rel=1e-14)
    # and the reference responds to eps_d in the right direction
    assert _free_fermion_reference(-2.0)[0] > _free_fermion_reference(0.5)[0]

    n_bath = _free_fermion_reference(U0_EPS_D)[0]
    n_cont = _continuous_u_zero_reference(U0_EPS_D)[0]
    assert n_bath == pytest.approx(0.9404396578996268, abs=1e-12)
    assert n_cont == pytest.approx(0.7618846834377085, abs=1e-6)
    assert abs(n_bath - n_cont) == pytest.approx(0.17855497446191826, abs=1e-6), (
        "the finite bath and the continuous band must not be interchangeable references"
    )


def test_this_module_does_not_claim_an_interacting_reference():
    """Authorization section 6's caveat, asserted rather than only written down.

    The interacting continuum reference at ``U > 0`` is unavailable in this project (P7-A0 V9 is
    BLOCKED: dense ED is usable to ``N_b ~ 4-6`` while a converged continuous-bath reference needs
    ``N_b ~ 20``).  Nothing in this module closes that gap, and the atomic and ``U = 0`` checks
    above must not be read as doing so.  The check is mechanical: ``U = 0`` is separable and the
    atomic limit is four states, so neither exercises the correlated sector at all -- asserted here
    by showing that the ``U = 0`` weight factorises, which is precisely the property that fails
    for ``U > 0``.
    """
    rng = np.random.default_rng(20261013)
    empty = (0,) * N_TAU
    worst = 0.0
    for _ in range(20):
        up, dn = _random_bits(rng), _random_bits(rng)
        full = ref.log_rho(K, K, -1.0, 2.0, BETA, N_TAU, up, dn)[0]
        a = ref.log_rho(K, K, -1.0, 2.0, BETA, N_TAU, up, empty)[0]
        b = ref.log_rho(K, K, -1.0, 2.0, BETA, N_TAU, empty, dn)[0]
        worst = max(worst, abs(full - (a + b)))
    assert worst > 1e-6, (
        "at U > 0 the weight did not fail to factorise -- the U = 0 checks above would then say "
        "nothing about the interaction being switched off"
    )


# ---------------------------------------------------------------------------------------
# V9b, end to end: the new solver at an exactly solvable point
# ---------------------------------------------------------------------------------------
U0_EPS_D = -1.0


def test_u_zero_continuous_time_chain_matches_the_exact_free_fermion_values():
    """A short continuous-time chain at ``U = 0``, against the closed form.

    The only assertion in this module that runs the **solver** rather than its algebra: a
    continuous bath, continuous imaginary time, at a point where the exact answer is known in
    closed form.  It is the ``U = 0`` half of authorization section 6 V9 taken as far as the
    available reference allows, and it is deliberately small -- section 8 caps aggregate sampler
    wall-clock, and this is not a production run.

    The errors come from :func:`observables.observables_from_chains`, i.e. the project's binned
    estimator, not from a standard error over a handful of chain means: many short chains are not
    independent replicates of a converged estimate, and the hard rule is binning or ``tau_int``.
    The comparison is statistical, and both the value, its error, the ``tau_int`` status and the
    wall-clock are printed so the claim can be audited rather than taken on trust.

    ``M_loc^2`` is compared against ``2 n (1 - n)`` *evaluated at the measured* ``n``.  That
    removes the correlated part of the comparison -- the same segments feed both numbers -- and
    leaves the content that is genuinely independent: ``<n_up n_dn> = <n_up><n_dn>``, the
    statement that the two spin sectors are uncorrelated when ``U = 0``.  A separate, looser bound
    against the closed-form reference ``m_ref`` is kept so the two routes are both visible.

    **P7-A1R section 2:** until this stage the reference was
    :func:`_free_fermion_reference` -- the ``N_b = 2`` finite bath ``E_K = [-1, 1]``,
    ``V_K = [0.5, 0.5]`` -- while the chain below asserts ``eps_k is None`` and therefore samples
    the continuous flat band.  The recorded failure was ``<n> = 0.755910 +- 0.005055`` against
    ``0.940440``: the chain was 1.18 sigma from the continuum's exact ``0.76188468`` and 36.5
    sigma from the other model's.  The reference assertion below now uses
    :func:`_continuous_u_zero_reference`; the original wrong-model reference, the failing log and
    the original file are preserved unedited under ``legacy/p7a1/``, and the corrected suite is
    ``tests/test_p7a1r_reference.py``.  Nothing about the sampling was changed: same seeds, same
    ``n_therm``, ``n_meas`` and measure-every.
    """
    from continuum import ModelSpec, assemble, default_tau_prop
    from observables import observables_from_chains

    from p6_e2f_updates import SplitMergeSampler

    beta = BETA
    tau_prop = default_tau_prop(beta)
    spec = ModelSpec("continuous_flat", "continuous", beta, GAMMA, D, 0.0, U0_EPS_D,
                     tau_prop=tau_prop)
    a = assemble(spec)
    assert a.eps_k is None and a.v_k is None, "U = 0 chain must use the continuous bath"
    # the reference is for the continuous flat band in continuous imaginary time; assert both, so a
    # future edit that quietly moved the chain to a lattice or a finite bath would fail here rather
    # than silently invalidate the comparison below
    assert a.spec.bath_type == "continuous_flat", a.spec.bath_type
    assert a.spec.time_domain == "continuous", a.spec.time_domain

    seeds = (20261013, 20261014)
    n_therm, n_meas, every = 400, 2000, 2
    t0 = time.perf_counter()
    chains = [
        SplitMergeSampler(a.model, a.grid, a.lengths, tau_prop, seed, p_complement=0.25)
        .run(n_therm, n_meas, measure_every=every)
        for seed in seeds
    ]
    wall = time.perf_counter() - t0

    for c in chains:
        assert c.mean_sign == pytest.approx(1.0, abs=1e-12), (
            f"sign problem at U = 0: <sign> = {c.mean_sign!r}"
        )

    obs = observables_from_chains(chains, n_bins=16)
    n_ref, m_ref = _continuous_u_zero_reference(U0_EPS_D, beta)

    n_up, n_dn = obs.n_up, obs.n_dn
    n_bar = 0.5 * (n_up.value + n_dn.value)
    n_err = 0.5 * math.hypot(n_up.error, n_dn.error)
    assert n_err > 0.0, "zero error bar -- observables_from_chains did not bin"
    assert abs(n_bar - n_ref) < 4.0 * n_err, (
        f"<n> = {n_bar:.6f} +- {n_err:.6f} vs exact {n_ref:.6f} "
        f"({abs(n_bar - n_ref) / n_err:.2f} sigma); wall {wall:.1f} s, tau_int {n_up.tau_int:.1f}"
    )
    # spin symmetry of the sampled data, at the level the chains can resolve
    assert abs(n_up.value - n_dn.value) < 4.0 * math.hypot(n_up.error, n_dn.error), (
        n_up, n_dn
    )

    m = obs.local_moment_squared
    m_pred = 2.0 * n_bar * (1.0 - n_bar)
    m_pred_err = 2.0 * abs(1.0 - 2.0 * n_bar) * n_err
    assert abs(m.value - m_pred) < 4.0 * math.hypot(m.error, m_pred_err), (
        f"<M_loc^2> = {m.value:.6f} +- {m.error:.6f} vs 2 n (1 - n) = {m_pred:.6f} "
        f"(+-{m_pred_err:.6f}); wall {wall:.1f} s"
    )
    # The bound below is the historical 0.15, unchanged: only the reference it is measured against
    # was corrected.  Loosening a bound after seeing a failure is what AGENTS.md forbids, and it
    # would not have helped here anyway -- the historical gap was 0.251, i.e. 30 sigma of the
    # chain's own error, whose cause was the model and not the tolerance.
    assert abs(m.value - m_ref) < 0.15, f"<M_loc^2> = {m.value:.6f} vs exact {m_ref:.6f}"
    print(
        f"\n  U=0 chain: <n>={n_bar:.6f}+-{n_err:.6f} (exact {n_ref:.6f}, "
        f"{abs(n_bar - n_ref) / n_err:.2f} sigma); "
        f"<M_loc^2>={m.value:.6f}+-{m.error:.6f} (exact {m_ref:.6f}); "
        f"tau_int(n)={n_up.tau_int:.2f} status={n_up.status}; wall {wall:.1f} s"
    )
