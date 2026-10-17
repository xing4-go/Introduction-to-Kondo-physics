"""P7-A1 authorization section 6, V1 and V2: continuous-bath kernel accuracy.

Numbering.  The authorization's section 6 V-list and the P7-A0 validation plan's section 2
V-list do **not** agree item by item; the reconciliation is recorded in
``docs/P7_A1_kernel_validation.md`` section 1 and asserted in ``tests/test_p7a1_config.py``.
This module covers, in the authorization's numbering,

* **V1** continuous-bath kernel accuracy, and
* **V2** fermionic antiperiodicity and endpoint conventions,

which are plan-V1 and plan-V1-items-1-4 respectively.

Division of labour with ``tools/p7a1_kernel_validation.py``.  That tool runs the full
representative grid (beta 5..1e4, D in {2,10,100}, gamma in {1,0.5,2.5}) against an
arbitrary-precision reference and writes ``results/p7a1_kernel_validation.json``.  These tests
are the fast always-run guard: a representative subset, chosen so the suite stays usable, but
covering every *kind* of check the tool performs.  A failure here is a failure of the same
instrument the tool uses -- the reference implementation is imported, not re-implemented, so
the two cannot drift apart.

The authorization's section 3 requirements are each bound to at least one test:
stable evaluation for beta up to at least 1000 (:func:`test_beta_1000_is_stable`); correct
antiperiodicity (:func:`test_antiperiodicity`); correct endpoint limits
(:func:`test_endpoints_are_bit_exact`, :func:`test_endpoint_limit_is_not_asymptotic`);
correct particle-hole symmetry (:func:`test_particle_hole_symmetry`); correct sign convention
(:func:`test_sign_convention_of_the_kernel`); controlled numerical integration error
(:func:`test_external_reference_agreement`, :func:`test_three_in_repo_quadratures_agree`);
compatibility with the existing determinant engine (:func:`test_kernel_feeds_the_determinant`);
and no finite-bath substitution (:func:`test_no_finite_bath_substitution`).
"""

from __future__ import annotations

import numpy as np
import pytest

from hybridization import Hybridization, TauCache

# Imported from ``tools`` (conftest puts it on sys.path), NOT re-implemented: the tool's
# reference has been validated against a second panelling of the same integral, and duplicating
# it here would let the two drift.
from p7a1_kernel_validation import (
    FLOOR_ABS_PER_D,
    delta_mpmath,
    delta_mpmath_split,
    symmetry_arms,
    tau_points,
)

BETAS = (5.0, 10.0, 100.0, 1000.0, 10000.0)
DS = (2.0, 10.0, 100.0)
GAMMAS = (1.0, 0.5, 2.5)


# ---------------------------------------------------------------------------------------
# V1: endpoints, symmetry, sign
# ---------------------------------------------------------------------------------------
@pytest.mark.parametrize("beta", BETAS)
@pytest.mark.parametrize("D", DS)
def test_endpoints_are_bit_exact(beta, D):
    """``Delta(0+) = -(gamma/pi) D`` and ``Delta(beta-) = +(gamma/pi) D``.

    The plan's criterion is bit-exactness (``<= 1e-15`` relative), and it is deliberately
    checked at ``beta = 5`` as well as at large beta: the endpoint value is an exact
    closed form, not a limit, so a quadrature that is only asymptotically correct fails here.
    """
    for gamma in GAMMAS:
        h = Hybridization(beta, gamma, D)
        want0 = -(gamma / np.pi) * D
        wantb = +(gamma / np.pi) * D
        assert h.tau(0.0) == pytest.approx(want0, rel=1e-15, abs=0.0), (beta, D, gamma)
        assert h.tau(float(beta)) == pytest.approx(wantb, rel=1e-15, abs=0.0), (beta, D, gamma)
        # the jump across the branch cut is the closed form 2 D gamma / pi
        assert h.tau(float(beta)) - h.tau(0.0) == pytest.approx(
            2 * D * gamma / np.pi, rel=1e-15, abs=0.0
        ), (beta, D, gamma)


def test_endpoint_limit_is_not_asymptotic():
    """At ``beta = 5`` the endpoint must already be exact -- the plan's explicit warning.

    A quadrature whose endpoint is right only as ``beta D -> infinity`` would pass a test run
    at ``beta = 1000`` and fail here.  ``beta = 5`` is the smallest production-adjacent value.
    """
    beta, D, gamma = 5.0, 10.0, 1.0
    h = Hybridization(beta, gamma, D)
    want = -(gamma / np.pi) * D
    rel = abs(h.tau(0.0) - want) / abs(want)
    assert rel <= 1e-15, f"beta=5 endpoint rel={rel:.3e}"
    # The *approach* is graded against the arbitrary-precision reference at the same arguments,
    # not against a hand-set epsilon on `Delta(tau) - Delta(0)`.  That difference is a small
    # difference of two O(1) numbers, so its own relative accuracy is limited by
    # ulp(D)/|deviation| -- about 3e-8 at tau = 1e-9 -- and any fixed tolerance on it measures
    # the subtraction rather than the kernel.  Comparing `tau(tau)` at the *actual* argument is
    # well conditioned, and the deviation is checked separately to be the reference's deviation.
    for tau in (1e-12, 1e-9, 1e-6, 1e-3):
        got = float(h.tau(tau))
        ref = float(delta_mpmath(beta, 1.0, D, tau))
        assert got == pytest.approx(ref, rel=1e-13), tau
        assert abs((got - want) - (ref - want)) <= 1e-13 * abs(ref), tau


@pytest.mark.parametrize("beta", BETAS)
@pytest.mark.parametrize("D", DS)
def test_particle_hole_symmetry(beta, D):
    """``Delta(beta - tau) = Delta(tau)``, on the two arms the tool established.

    The naive test -- compare ``tau(t)`` with ``tau(beta - t)`` and demand a small relative
    difference -- is *wrong*, and measurably so: for ``t = 1e-6`` at ``beta = 1e4`` the float
    ``beta - t`` loses six digits, so the two calls evaluate at genuinely different real
    arguments and differ by ~1.7e-12 for reasons that have nothing to do with the kernel.  The
    identity is only well posed when the reflection round-trips exactly, and the two arms below
    are exactly that distinction:

    * reflection exact -> identical operand multiset -> must be **bitwise** equal;
    * reflection inexact -> the residual must equal the exact integral's residual at the two
      actual float arguments (a ratio near 1), which is what
      :data:`p7a1_kernel_validation.FLOOR_ABS_PER_D` bounds from below and above.

    Both arms are asserted, so neither can be satisfied by weakening the other.
    """
    for gamma in GAMMAS:
        h = Hybridization(beta, gamma, D)
        taus = sorted({float(t) for t in tau_points(beta, D, n=9)} | {1e-6, 1e-3, beta * 0.5})
        taus = [t for t in taus if 0.0 < t < beta]
        exact, inexact = symmetry_arms(h, beta, gamma, D, taus)
        assert exact["n"] > 0, "no exactly-reflecting point was probed"
        assert exact["worst_abs_residual"] == 0.0, (
            f"beta={beta} D={D} gamma={gamma}: exact-reflection residual "
            f"{exact['worst_abs_residual']:.3e} at {exact['example']} -- must be bitwise 0"
        )
        assert inexact["worst_violation_over_floor"] <= 0.0, (
            f"beta={beta} D={D} gamma={gamma}: inexact-reflection residual is not explained "
            f"by the argument perturbation (band "
            f"[{inexact['min_ratio_observed_over_exact']}, "
            f"{inexact['worst_ratio_observed_over_exact']}])"
        )


@pytest.mark.parametrize("beta", BETAS)
@pytest.mark.parametrize("D", DS)
def test_sign_convention_of_the_kernel(beta, D):
    """The sign convention, stated over the whole window -- ``Delta(tau) < 0`` for all ``0 < tau < beta``.

    The convention is fixed by the definition ``Delta(tau) = -(gamma/pi) int_{-D}^{D}
    e^{-eps tau}/(1 + e^{-beta eps}) d eps``.  The integrand is strictly positive, so ``Delta`` is
    strictly **negative everywhere inside the window** -- at both endpoints too, since
    ``Delta(0+) = Delta(beta-) = -(gamma/pi) D`` exactly.  It does *not* change sign at ``beta/2``:
    the earlier version of this test asserted it did, and that was simply wrong (measured
    ``Delta(3.75) = -0.2828`` at ``beta = 5``, ``D = 10``).

    The positive branch exists only in the **antiperiodic extension** outside the window, where
    ``Delta(tau - beta) = -Delta(tau)``; that is asserted here too, because "the sign flips at the
    wrap" is the fact a reader is most likely to get backwards from the negative-matrix-element
    convention.
    """
    h = Hybridization(beta, 1.0, D)
    for t in tau_points(beta, D, n=9):
        v = float(h.tau(t))
        assert v < 0.0, f"beta={beta} D={D} tau={t}: Delta={v!r} should be negative"
    want = -(1.0 / np.pi) * D
    assert float(h.tau(0.0)) == pytest.approx(want, rel=1e-14)
    assert float(h.tau(1e-9)) == pytest.approx(want, rel=1e-6)
    assert float(h.tau(beta - 1e-9)) == pytest.approx(want, rel=1e-6), "Delta(beta-) must equal Delta(0+)"
    # The seam argument itself takes the **wrapped** branch: `tau` is the antiperiodic extension,
    # so `x = beta` is `n = 1, x mod beta = 0` and returns `-Delta(0+) = +D/pi`, while `x = 0` is
    # `n = 0` and returns `Delta(0+) = -D/pi`.  The function jumps by `-2 D gamma / pi` there, so
    # the seam has to be pinned by an explicit convention rather than left to the arithmetic --
    # this is the "endpoints are a convention" rule, and the two values are asserted to be exact
    # negatives of each other so that a change in the wrap shows up here.
    assert float(h.tau(beta)) == pytest.approx(-want, rel=1e-14)
    assert float(h.tau(-1e-9)) == pytest.approx(-want, rel=1e-6)
    for t in (0.1 * beta, beta / 3.0, beta / 2.0, 0.9 * beta):
        v = float(h.tau(t))
        for w in (t - beta, t + beta):
            wv = float(h.tau(w))
            assert wv == pytest.approx(-v, rel=1e-9), (t, w, v, wv)
            assert np.sign(wv) == -np.sign(v), "the wrapped branch must carry the opposite sign"


# ---------------------------------------------------------------------------------------
# V1 item 10: the external reference
# ---------------------------------------------------------------------------------------
@pytest.mark.parametrize("beta,D,tau", [
    (10.0, 10.0, 5.0), (10.0, 10.0, 1e-3), (100.0, 10.0, 3.0),
    (1000.0, 10.0, 1.0), (1000.0, 10.0, 500.0), (1000.0, 100.0, 1.0),
    (5.0, 2.0, 1.0), (10000.0, 10.0, 7.0),
])
def test_external_reference_agreement(beta, D, tau):
    """The production kernel against arbitrary-precision quadrature of the defining integral.

    The reference is in a different variable (``eps`` over ``[0, D]`, after an exact reflection
    of the left half) at 50 significant digits, so it shares neither grid, nor splitting, nor
    arithmetic with the production path -- which integrates in ``s = beta u`` after subtracting
    a closed-form ``(1 - e^{-yD})/y``.  This is the only reference in the project that is not
    subject to double-precision overflow: the naive float integrand ``e^{-D tau}`` is 1e2171 at
    ``beta = 1000, D = 10, tau = 500``.

    Criterion: agreement at the production path's own round-off floor.  The number is measured
    and reported, not tuned.
    """
    import mpmath as mp

    h = Hybridization(beta, 1.0, D)
    ref = delta_mpmath(beta, 1.0, D, tau)
    got = mp.mpf(float(h.tau(tau)))
    rel = float(abs(got - ref) / abs(ref))
    assert rel <= 1e-13, f"beta={beta} D={D} tau={tau}: rel={rel:.3e}"


def test_reference_panellings_agree():
    """The reference's own two panellings must agree, or Part B's numbers prove nothing.

    The fast form integrates one smooth panel over ``[0, D]``; the split form integrates two
    halves and hands the adaptive rule explicit boundaries at the Fermi layer.  Agreement to
    the working precision shows the fast form is not under-resolving a feature.
    """
    for beta, D, tau in [(10.0, 10.0, 2.5), (1000.0, 10.0, 250.0), (10000.0, 10.0, 7.0)]:
        a = delta_mpmath(beta, 1.0, D, tau)
        b = delta_mpmath_split(beta, 1.0, D, tau)
        rel = float(abs(a - b) / abs(a))
        assert rel <= 1e-40, f"beta={beta} D={D} tau={tau}: reference panellings differ {rel:.3e}"


@pytest.mark.parametrize("beta", BETAS)
@pytest.mark.parametrize("D", DS)
def test_three_in_repo_quadratures_agree(beta, D):
    """``tau`` vs ``tau_softplus`` vs ``tau_series`` over the representative grid.

    These share the repo's conventions, so this is a consistency check on three algorithms,
    **not** independent evidence -- the independent evidence is
    :func:`test_external_reference_agreement`.  ``tau_uniform`` is deliberately excluded: it is
    the F1 failure demonstration (nodes not graded at ``u ~ 1/tau``) and is not a candidate.
    """
    h = Hybridization(beta, 1.0, D)
    for t in tau_points(beta, D, n=9):
        a = float(h.tau(t))
        b = float(h.tau_softplus(t))
        c = float(h.tau_series(t))
        scale = max(abs(a), 1e-300)
        assert abs(b - a) / scale <= 1e-12, f"softplus beta={beta} D={D} tau={t}"
        assert abs(c - a) / scale <= 1e-12, f"series   beta={beta} D={D} tau={t}"
        assert abs(b - c) / scale <= 1e-12, f"soft/ser  beta={beta} D={D} tau={t}"


@pytest.mark.parametrize("beta", (10.0, 1000.0))
@pytest.mark.parametrize("D", DS)
def test_matsubara_closed_form(beta, D):
    """``Delta(i w_n) = (gamma/pi) ln((i w_n + D)/(i w_n - D))``, evaluated independently here.

    A frequency-space closed form is a genuinely different statement about the same bath: no
    grid, no variable, no quadrature shared with the tau-domain path.  The right-hand side is
    built with complex arithmetic in this file rather than by calling ``matsubara_generic``.
    """
    for gamma in GAMMAS:
        h = Hybridization(beta, gamma, D)
        for n in range(1, 40):
            w = 2.0 * np.pi * n / beta
            z = 1j * w
            want = (gamma / np.pi) * np.log((z + D) / (z - D))
            got = complex(h.matsubara_generic(z))
            scale = max(abs(want), 1e-300)
            assert abs(got - want) / scale <= 1e-13, f"n={n} beta={beta} D={D} gamma={gamma}"


# ---------------------------------------------------------------------------------------
# V1: the two analytic laws
# ---------------------------------------------------------------------------------------
def test_short_time_expansion():
    """``-Delta(tau) pi/gamma = D - (D^2/2) tau + (D^3/6) tau^2 - ...`` near ``tau = 0``.

    Taken in the well-conditioned direction.  The obvious form -- a difference quotient
    ``(Delta(0) - Delta(tau))/tau`` graded against its own leading term ``D^2/2`` -- is
    ill-conditioned: at ``tau = 1e-4`` the numerator is ``2e-4`` built out of two numbers of size
    ``0.64``, so only ~12 digits survive and the ``O(tau^2)`` correction is below the noise of the
    subtraction.  The earlier version of this test did exactly that and reported a spurious 1.2e-3
    deviation from the analytic residual.  So the law is graded in the form it is *stable* in:
    ``-pi Delta(tau)/gamma`` against the exact ``(1 - e^{-D tau})/tau``, evaluated with ``expm1``.
    """
    beta, D, gamma = 1000.0, 2.0, 1.0
    h = Hybridization(beta, gamma, D)
    # (a) the kernel against the exact integral at short tau.  Hand-writing the T = 0 form
    #     `(1 - e^{-D tau})/tau` plus a leading thermal term was tried and is *wrong*: the
    #     thermal corrections form the alternating series sum_j (-1)^{j+1}/(j beta - tau), whose
    #     j = 2 term is 1/(2 beta) = 5e-4 -- four hundred times larger than the 1e-6 the leading
    #     correction suggested.  The arbitrary-precision reference has no such truncation.
    for tau in (0.2, 0.1, 0.05, 1e-3, 1e-4, 1e-6):
        ref = float(delta_mpmath(beta, gamma, D, tau))
        assert float(h.tau(tau)) == pytest.approx(ref, rel=1e-13), tau
    # (b) the expansion's leading coefficient, extracted from the kernel itself.  Formed as
    #     D - (-pi Delta/gamma) rather than as a difference quotient: at tau <= 1e-6 the
    #     numerator is well above the ulp of D, while (Delta(0) - Delta(tau))/tau would divide
    #     by tau again and amplify the subtraction's own noise.
    for tau in (1e-6, 1e-7):
        lhs = -np.pi / gamma * float(h.tau(tau))
        leading = D - lhs                       # = D^2 tau/2 - D^3 tau^2/6 + ...
        assert leading / tau == pytest.approx(D * D / 2.0, rel=1e-5), tau
    # the sign and the constant: Delta is negative near the endpoint and equals -gamma D/pi there
    assert float(h.tau(0.0)) == pytest.approx(-(gamma / np.pi) * D, rel=1e-15)


def test_bulk_closed_form():
    """``-pi Delta(tau) -> (1 - e^{-D tau})/tau`` in the regime ``1/D << tau << beta``.

    The regime is load-bearing and is asserted, not assumed: the neglected partner term is
    ``I(beta - tau) ~ 1/(beta - tau)``, so ``tau`` must be small against ``beta`` as well as
    large against ``1/D``.  A ``D tau >> 1`` filter alone admits ``tau = beta/2``, where the
    law is wrong by ``pi/2``.  The residual is then graded as a rate in ``tau/beta``.
    """
    for beta in (100.0, 1000.0, 10000.0):
        D = 100.0
        h = Hybridization(beta, 1.0, D)
        for tau in (1.0, 2.0, 5.0):
            if not (D * tau >= 100.0 and tau / beta <= 0.05):
                continue
            want = (1.0 - np.exp(-D * tau)) / (np.pi * tau)
            got = -float(h.tau(tau))
            rel = abs(got - want) / want
            assert rel <= 2.0 * (tau / beta), f"beta={beta} tau={tau} rel={rel:.3e}"


def test_beta_1000_is_stable():
    """Section 3 requires stable evaluation for ``beta`` up to at least 1000 (checked to 1e4).

    No overflow, no NaN, finite and of the expected magnitude across the whole interval, and
    the *naive* float integrand is shown to be the thing that would have overflowed -- so this
    test documents why an arbitrary-precision reference was necessary rather than merely
    convenient.
    """
    with np.errstate(over="ignore"):
        naive = np.exp(10.0 * 500.0)  # e^{-eps tau} at eps = -D = -10, tau = 500
    assert np.isinf(naive), "the naive float integrand should overflow here; test premise gone"

    for beta in (1000.0, 10000.0):
        h = Hybridization(beta, 1.0, 10.0)
        vals = np.asarray(h.tau(np.linspace(1e-6, beta - 1e-6, 2001)), dtype=float)
        assert np.all(np.isfinite(vals)), f"beta={beta}: non-finite kernel value"
        assert np.max(np.abs(vals)) <= 10.0 / np.pi + 1e-9, f"beta={beta}: |Delta| too large"


# ---------------------------------------------------------------------------------------
# V2: antiperiodicity and endpoint conventions
# ---------------------------------------------------------------------------------------
@pytest.mark.parametrize("beta", (5.0, 10.0, 1000.0))
@pytest.mark.parametrize("D", DS)
@pytest.mark.parametrize("n_periods", (1, 3, -1, -3))
def test_antiperiodicity(beta, D, n_periods):
    """``Delta(t + n beta) = (-1)^n Delta(t)``, graded on the same two arms as the symmetry.

    The sampler feeds the kernel unwrapped segment--endpoint differences, which routinely leave
    ``[0, beta)``, so this is an operational requirement and not a formality.  ``n = 3`` is
    included because the argument reconstruction is least exact there (``ulp(3 beta)``), which
    is what makes it a stress test rather than a repeat.
    """
    h = Hybridization(beta, 1.0, D)
    sgn = -1.0 if abs(n_periods) % 2 else 1.0
    for t in tau_points(beta, D, n=7):
        t = float(t)
        w = float(t + n_periods * beta)
        x = float(w - n_periods * beta)
        a = sgn * float(h.tau(t))
        b = float(h.tau(w))
        if x == t:
            assert b == a, f"beta={beta} D={D} n={n_periods} t={t}: {b!r} != {a!r} (bitwise)"
        else:
            floor = FLOOR_ABS_PER_D * max(D, 1.0)
            e_obs = abs(b - a)
            e_math = float(abs(delta_mpmath(beta, 1.0, D, x) - sgn * sgn * delta_mpmath(
                beta, 1.0, D, t)))
            assert e_obs <= 1.5 * e_math + floor, (
                f"beta={beta} D={D} n={n_periods} t={t}: residual {e_obs:.3e} not explained by "
                f"the argument perturbation {e_math:.3e}"
            )


@pytest.mark.parametrize("beta", (10.0, 1000.0))
def test_wrap_at_negative_argument(beta):
    """``Delta(-t) = -Delta(beta - t)`` for ``t`` in the window -- the sampler's entry point.

    Segment--endpoint differences are signed and both ends of a kink pair can be either way
    round, so the negative-argument path is exercised on every measurement, not rarely.
    """
    h = Hybridization(beta, 1.0, 10.0)
    floor = FLOOR_ABS_PER_D * 10.0
    for t in tau_points(beta, 10.0, n=7):
        t = float(t)
        a = float(h.tau(-t))
        b = float(h.tau(beta - t))
        assert abs(a + b) <= floor, f"beta={beta} t={t}: Delta(-t)+Delta(beta-t)={a + b:.3e}"


def test_kernel_feeds_the_determinant():
    """The kernel is callable exactly as ``hybridization_matrix`` calls it, on off-lattice times.

    Section 3 requires compatibility with the existing determinant engine.  ``hybridization_matrix``
    builds ``(M)_{ij} = Delta(s_i - e_j)`` from one vectorised call with unwrapped, off-lattice
    arguments; this asserts the kernel handles that call shape and returns finite values.
    """
    from determinant import det_with_sign, hybridization_matrix

    beta, D = 10.0, 10.0
    h = Hybridization(beta, 1.0, D)
    rng = np.random.default_rng(20261013)
    s = rng.uniform(0.0, beta, size=3)
    e = rng.uniform(0.0, beta, size=3)
    m = hybridization_matrix(h.tau, s, e)
    assert m.shape == (3, 3)
    assert np.all(np.isfinite(m))
    # off-lattice differences are the rule, not the exception
    assert np.any(np.abs(np.subtract.outer(s, e)) > 1e-12)
    log_abs, sign = det_with_sign(m)
    assert np.isfinite(log_abs) and sign in (-1.0, 1.0)


# ---------------------------------------------------------------------------------------
# The fast production path
# ---------------------------------------------------------------------------------------
@pytest.mark.parametrize("beta,D", [(10.0, 10.0), (1000.0, 10.0)])
def test_cache_error_is_measured_not_assumed(beta, D):
    """``TauCache``'s interpolation error is measured against the exact kernel and bounded.

    P7-A0 recorded ~1e-10; the bound asserted here is 1e-6, which is loose enough not to be a
    re-statement of the measurement but tight enough to catch a broken interpolant.
    """
    h = Hybridization(beta, 1.0, D)
    cache = TauCache(h, n_tau=4096)
    max_abs, max_rel, at_abs, at_rel = cache.max_interpolation_error(n_probe=5000)
    assert max_rel <= 1e-6, f"beta={beta} D={D}: max_rel={max_rel:.3e} at {at_rel}"
    assert np.isfinite(max_abs)


def test_cache_preserves_antiperiodicity():
    """The cache must not break the antiperiodicity the kernel guarantees.

    ``TauCache.__call__`` routes through ``_wrap`` and applies the sign itself, so this is a
    real check on the cache's own arithmetic rather than on the kernel's.
    """
    beta, D = 10.0, 10.0
    h = Hybridization(beta, 1.0, D)
    cache = TauCache(h, n_tau=4096)
    rng = np.random.default_rng(20261013)
    t = rng.uniform(0.0, beta, size=200)
    assert np.allclose(cache(t + beta), -cache(t), atol=1e-13, rtol=0.0)


def test_no_finite_bath_substitution():
    """Section 3: the continuum must not be replaced by a finite set of physical orbitals.

    The ``continuous_flat`` assembly must carry **no** ``eps_k``/``v_k`` discretisation at all
    (not merely an unused one), and its kernel must be built on ``Hybridization`` -- the closed
    quadrature of the continuum integral -- so no discretisation can enter through the back door.

    "Built on" is graded at the accuracy the production path actually has: ``a.kernel`` is a
    ``TauCache``, an interpolant of ``Hybridization.tau``, so it agrees with it to the measured
    interpolation error (~1e-10 relative) and *not* bitwise.  The finite-bath contrast is asserted
    in the same test, because the requirement is a statement about which of the two branches this
    one is not.
    """
    import continuum as ct

    spec = ct.ModelSpec("continuous_flat", "continuous", 10.0, 1.0, 10.0, 2.0, -1.0,
                        tau_prop=1.25)
    a = ct.assemble(spec)
    assert a.eps_k is None and a.v_k is None, "a continuous bath must carry no orbital set"
    h = Hybridization(10.0, 1.0, 10.0)
    rng = np.random.default_rng(20261013)
    t = rng.uniform(0.0, 10.0, size=50)
    # the assembly's kernel is the interpolated production path over that quadrature
    assert isinstance(a.kernel, TauCache), type(a.kernel)
    got, ref = np.asarray(a.kernel(t)), np.asarray(h.tau(t))
    assert got.shape == ref.shape
    worst = float(np.max(np.abs(got - ref) / np.abs(ref)))
    assert worst <= 1e-6, f"assembly kernel is not Hybridization.tau: worst rel={worst:.3e}"

    # the contrast: the finite-discrete branch *does* carry an orbital set, so `eps_k is None`
    # above is a real distinction between the two bath types and not an artefact of `assemble`
    # never populating them.
    b = ct.assemble(ct.ModelSpec("finite_discrete", "lattice", 10.0, 1.0, 10.0, 2.0, -1.0,
                                 n_bath=4, n_tau=64))
    assert b.eps_k is not None and b.v_k is not None and b.eps_k.size == 4


def test_cache_agrees_with_the_reference_too():
    """The *fast* path, not just the exact one, is validated against the reference.

    Section 3: "The fast path must be validated against the reference over representative
    beta, D, Gamma, and tau values."  Bound is the measured interpolation error, not a claim.
    """
    import mpmath as mp

    h = Hybridization(1000.0, 1.0, 10.0)
    cache = TauCache(h, n_tau=4096)
    worst = 0.0
    for tau in (1e-3, 1.0, 250.0, 999.0):
        ref = delta_mpmath(1000.0, 1.0, 10.0, tau)
        got = mp.mpf(float(cache(tau)))
        worst = max(worst, float(abs(got - ref) / abs(ref)))
    assert worst <= 1e-6, f"cache vs reference worst rel={worst:.3e}"
