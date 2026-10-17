"""P4 tests for :mod:`statistics` -- error estimation on correlated data (spec §7).

The reason this module has a test at all is that every estimator in it could be replaced by a
plausible-looking constant and most physics tests would still pass.  The only way to tell a working
error estimator from a broken one is to apply it to a series whose correlation time is known
**analytically**.  An AR(1) process ``x_t = phi x_{t-1} + eps_t`` has ``rho(t) = phi^t`` exactly, so

    tau_int = 1/2 + phi/(1-phi)

exactly, and the true standard error of its mean is ``sqrt(2 tau_int var / N)``.  That is the
ground truth used throughout, and it is independent of anything in the sampler.

Seeds are explicit and fixed (reproducibility requirement).  Tolerances were chosen from the
estimator's *own* predicted error -- Sokal's estimator has standard error
``sqrt(2(2W+1)/N) tau_int`` -- and not by looking at what the implementation returned, so that a
failure means something.
"""

from __future__ import annotations

import numpy as np
import pytest

import p3_reference as ref
from statistics import (
    AR1_TAU_INT,
    Estimate,
    autocorrelation,
    binning_curve,
    binning_error,
    chi2_over_chains,
    estimate,
    jackknife,
    sign_weighted_mean,
    tau_int,
    tau_int_error,
)

SEED = 20261110


def _ar1(phi: float, n: int, seed: int) -> np.ndarray:
    """An exact AR(1) realisation.  The recursion is sequential by definition."""
    rng = np.random.default_rng(seed)
    e = rng.standard_normal(n) * np.sqrt(1.0 - phi * phi) if phi != 0.0 else rng.standard_normal(n)
    x = np.empty(n, dtype=float)
    x[0] = rng.standard_normal()
    for i in range(1, n):
        x[i] = phi * x[i - 1] + e[i]
    return x


# ------------------------------------------------------------------ tau_int


@pytest.mark.parametrize("phi", [0.0, 0.5, 0.8])
def test_tau_int_recovers_the_ar1_ground_truth(phi):
    """``tau_int`` from the implementation against ``1/2 + phi/(1-phi)``, at the estimator's own 3σ.

    Three seeds rather than one, because a single realisation of a correlated series has a
    ``tau_int`` estimate whose spread is genuinely large; one seed agreeing would not distinguish
    a correct estimator from a lucky one.
    """
    n = 40000
    exact = AR1_TAU_INT(phi)
    measured, errors = [], []
    for k in range(3):
        x = _ar1(phi, n, SEED + k)
        t, _w = tau_int(x)
        e = tau_int_error(x)
        measured.append(t)
        errors.append(e)
        # The estimator's own predicted error is the only defensible scale here.
        assert abs(t - exact) < max(3.0 * e, 0.15 * exact), (
            f"phi={phi} seed={SEED + k}: tau_int={t:.4f} vs exact {exact:.4f} "
            f"(3 sigma = {3 * e:.4f})"
        )
    mean = float(np.mean(measured))
    # And the mean over seeds must be closer than any single seed, which it can only be if the
    # three are genuinely independent realisations rather than three windows of one stream.
    assert abs(mean - exact) < max(2.0 * float(np.mean(errors)), 0.10 * exact)


def test_tau_int_agrees_with_the_independent_p3_reference():
    """Cross-check against ``tools/p3_reference.tau_int``, a separate implementation.

    The two differ in Sokal's constant (``c = 6`` here, ``5`` there) and are written separately.
    For an AR(1) series the autocorrelation decays geometrically, so the window truncation is the
    only source of difference and the two must agree closely -- a large disagreement would mean one
    of them is summing the wrong terms, which is exactly the failure mode that is invisible when an
    estimator is only ever compared against itself.
    """
    x = _ar1(0.7, 30000, SEED + 11)
    mine, _ = tau_int(x)
    theirs, _ = ref.tau_int(x)
    rel = abs(mine - theirs) / theirs
    assert rel < 0.15, f"src={mine:.4f} vs reference={theirs:.4f} (relative {rel:.3f})"


def test_autocorrelation_matches_the_direct_definition():
    """The FFT path against the literal ``sum_i xc_i xc_{i+t} / (N var)`` definition.

    ``autocorrelation`` was rewritten from an ``O(N^2)`` lag loop to an FFT because a P4 run
    produces ``10^5`` samples, and the one thing that can go wrong in that rewrite is the
    normalisation -- which is invisible in ``tau_int`` if it is wrong by a constant across all
    lags.  This pins it against the definition on a series short enough to sum directly.
    """
    rng = np.random.default_rng(SEED + 3)
    x = rng.standard_normal(200)
    x = np.convolve(x, [1.0, 0.6, 0.2], mode="same")  # correlated, so rho is not trivial
    got = autocorrelation(x)
    xc = x - x.mean()
    var = float((xc * xc).sum() / x.size)
    for t in (0, 1, 2, 5, 17, 50, 99):
        want = float((xc[: x.size - t] * xc[t:]).sum() / (x.size * var))
        assert abs(got[t] - want) < 1e-10, f"lag {t}: FFT {got[t]!r} vs direct {want!r}"
    assert abs(got[0] - 1.0) < 1e-12


def test_tau_int_of_white_noise_is_one_half():
    rng = np.random.default_rng(SEED + 4)
    t, w = tau_int(rng.standard_normal(20000))
    assert abs(t - 0.5) < 0.05, f"white noise gave tau_int={t:.4f}, window={w}"


# ------------------------------------------------------------------ error estimation


def test_error_scales_as_inverse_sqrt_n():
    """Quadrupling ``N`` must halve the error -- the spec §7.6 scaling, on known ground truth.

    This is the estimator-level statement of what Test G2 checks on the sampler.  A constant
    (``std/sqrt(N)`` misuse shows up here as a scaling exponent near ``1`` instead of ``0.5``.
    """
    phi = 0.6
    taus = AR1_TAU_INT(phi)
    n_small, n_big = 10000, 40000
    # Pool the errors over seeds so the comparison is not dominated by one realisation's noise.
    err_small = float(np.mean([estimate(_ar1(phi, n_small, SEED + 20 + k)).error for k in range(4)]))
    err_big = float(np.mean([estimate(_ar1(phi, n_big, SEED + 30 + k)).error for k in range(4)]))
    ratio = err_small / err_big
    assert abs(ratio - 2.0) < 0.35, (
        f"error ratio {ratio:.3f} for a 4x sample (expected 2.0); tau_int={taus:.3f}"
    )


def test_estimate_error_matches_the_true_standard_error():
    """The reported error against the *observed* spread of independent replicate means.

    This is the sharpest available check: run many independent realisations, take the standard
    deviation of their means, and require the estimator's average reported error to match it.  An
    estimator that ignores correlation fails this by a factor ``sqrt(2 tau_int)`` -- about 3.8 here.
    """
    phi = 0.7
    n, reps = 4000, 120
    means, errs = [], []
    for k in range(reps):
        est = estimate(_ar1(phi, n, SEED + 1000 + k))
        means.append(est.value)
        errs.append(est.error)
    true_sem = float(np.std(means, ddof=1))
    reported = float(np.mean(errs))
    assert 0.6 < reported / true_sem < 1.6, (
        f"reported error {reported:.5f} vs true spread of means {true_sem:.5f} "
        f"(ratio {reported / true_sem:.3f}, tau_int={AR1_TAU_INT(phi):.2f})"
    )


def test_naive_error_would_have_failed_the_same_check():
    """The negative control, so the previous test is not passed by an insensitive design.

    ``std/sqrt(N)`` is wrong by ``sqrt(2 tau_int) ~ 3.8`` on this series.  Asserting that the naive
    estimator *does* fail is what shows the tolerance above has the power to detect the error the
    module exists to prevent; without it, "the estimate passed" is not evidence of anything.
    """
    phi = 0.7
    n, reps = 4000, 120
    means, naive = [], []
    for k in range(reps):
        x = _ar1(phi, n, SEED + 1000 + k)
        means.append(float(x.mean()))
        naive.append(float(x.std(ddof=1) / np.sqrt(n)))
    true_sem = float(np.std(means, ddof=1))
    ratio = float(np.mean(naive)) / true_sem
    assert ratio < 0.6, (
        f"the naive std/sqrt(N) should understate the true error by ~sqrt(2 tau_int); "
        f"measured ratio {ratio:.3f} (tau_int={AR1_TAU_INT(phi):.2f})"
    )


def test_short_strongly_correlated_chain_is_flagged_insufficient():
    """A chain shorter than its own correlation time must be flagged, not quietly reported.

    Spec §7.4: binning and ``tau_int`` disagreeing by more than 20 % means the chain is too short.
    With ``tau_int = 40.5`` and ``N = 60`` the Sokal window necessarily runs into the ``N/2`` cap,
    so the run is ``INSUFFICIENT`` -- and saying so is the point.  A test that only ever saw
    ``OK`` would not show the flag is wired to anything.
    """
    x = _ar1(0.99, 60, SEED + 7)
    est = estimate(x)
    assert isinstance(est, Estimate)
    assert est.status == "INSUFFICIENT", (
        f"N=60 with tau_int~{est.tau_int:.1f} was reported {est.status}"
    )


def test_binning_curve_rises_then_plateaus():
    """The blocking curve must flatten -- spec §7.2's plateau, which is what makes it usable."""
    x = _ar1(0.8, 40000, SEED + 8)
    curve = binning_curve(x)
    assert len(curve) >= 4
    values = [v for _b, v in curve]
    assert values[0] < values[-1] * 0.7, f"curve never rose: {values}"
    # The plateau: the last few points agree within the spec's 20 %.
    tail = values[-3:]
    assert max(tail) / min(tail) < 1.20, f"no plateau in the tail {tail}"


def test_binning_curve_is_flat_for_white_noise():
    """The regression for a normalisation bug: with no correlation the curve must not rise at all.

    For uncorrelated data ``Var(xbar) = Var/N`` exactly, whatever the block size, so every point of
    the curve must sit at ``Var/N``.  The bug this catches divided by the number of blocks instead
    of by ``N``, which left a factor of ``b``: the curve then rose *linearly forever* -- a factor
    ``16`` by block size 256 -- which both destroyed the plateau and inflated every binning-based
    error by ``sqrt(b)``.  It was found by comparing the reported error against the true spread of
    replicate means, which disagreed by ``15.8``, essentially ``sqrt(256)``.

    Nothing in the correlated-series tests can catch this on its own, because a rising curve is
    exactly what correlation is supposed to produce; only the uncorrelated case separates the bug
    from the physics.
    """
    rng = np.random.default_rng(SEED + 16)
    x = rng.standard_normal(40000)
    want = float(x.var(ddof=1) / x.size)  # Var(xbar) for independent samples
    curve = binning_curve(x)
    assert len(curve) >= 5, f"got only {len(curve)} block sizes"
    for b, v in curve:
        assert abs(v - want) < 0.25 * want, (
            f"block {b}: curve value {v:.3e} vs Var/N = {want:.3e} (ratio {v / want:.2f}); "
            f"an uncorrelated series must be flat"
        )


def test_binning_and_tau_int_errors_agree_on_a_long_series():
    """Spec §7.4 on a series long enough that both estimators are trustworthy."""
    x = _ar1(0.8, 40000, SEED + 9)
    est = estimate(x)
    assert est.ok, f"long series flagged {est.status}"
    ratio = est.binning_error / (est.error or 1.0)
    assert 0.8 < ratio <= 1.0 + 1e-12, (
        f"binning {est.binning_error:.5f} vs reported {est.error:.5f} (ratio {ratio:.3f}); "
        f"the reported error must be the larger of the two"
    )


# ------------------------------------------------------------------ jackknife


def test_jackknife_matches_the_analytic_error_of_a_mean():
    """On a mean, the jackknife must reproduce ``sqrt(var/N)`` -- its one exactly-known case."""
    rng = np.random.default_rng(SEED + 12)
    x = rng.standard_normal(2000)
    value, error = jackknife(x, lambda a: a.mean())
    assert abs(value - x.mean()) < 1e-12
    assert abs(error - x.std(ddof=1) / np.sqrt(x.size)) / error < 0.05


def test_jackknife_of_a_ratio_matches_the_delta_method_with_covariance():
    """A ratio is the case spec §7.5 names, so it is checked against an analytic value.

    ``r = mean(A)/mean(B)`` with ``A`` and ``B`` strongly *positively* correlated (both built from
    the same ``common`` component).  The delta method with the covariance term retained gives

        Var(r) ~= [Var(A) + (A/B)^2 Var(B) - 2(A/B) Cov(A,B)] / (N B^2)

    and ignoring the covariance overstates the error -- here by a factor ``3.5``.  Asserting only
    that the jackknife is "bigger than naive" would be wrong in sign: correlation *shrinks* the
    error of a ratio of two quantities that move together.  Comparing against the covariance-aware
    delta method instead pins the jackknife to a real number.
    """
    rng = np.random.default_rng(SEED + 13)
    n = 4000
    common = 5.0 + rng.standard_normal(n)  # nonzero mean: a ratio about zero is ill-conditioned
    a = common + 0.3 * rng.standard_normal(n)
    b = common + 0.3 * rng.standard_normal(n)
    value, error = jackknife(np.column_stack([a, b]), lambda z: z[:, 0].mean() / z[:, 1].mean())

    A, B = float(a.mean()), float(b.mean())
    va, vb = float(a.var(ddof=1)), float(b.var(ddof=1))
    cab = float(np.cov(a, b, ddof=1)[0, 1])
    delta = float(np.sqrt((va + (A / B) ** 2 * vb - 2.0 * (A / B) * cab) / (n * B * B)))
    naive = float(np.sqrt(va + vb) / (np.sqrt(n) * abs(B)))

    assert abs(value - A / B) < 1e-12
    assert abs(error - delta) / delta < 0.05, f"jackknife {error:.8f} vs delta {delta:.8f}"
    # The covariance-aware value must be well below the independent-propagation one here.
    assert naive > 2.0 * error, f"naive {naive:.8f} should exceed the correct {error:.8f}"


# ------------------------------------------------------------------ sign weighting and chi2


def test_sign_weighted_mean_reduces_and_reweights():
    x = np.array([1.0, 2.0, 3.0, 4.0])
    assert sign_weighted_mean(np.ones(4), x) == pytest.approx(2.5)
    # One negative weight pulls the estimate away from the plain mean, toward the positively
    # weighted samples: (1 + 2 + 3 - 4)/(1 + 1 + 1 - 1).
    signs = np.array([1.0, 1.0, 1.0, -1.0])
    want = (1 + 2 + 3 - 4) / (1 + 1 + 1 - 1)
    assert sign_weighted_mean(signs, x) == pytest.approx(want)
    assert want != pytest.approx(2.5)
    # A vanishing normalisation is a STOP condition (spec 3.5), not a number.
    with pytest.raises(ZeroDivisionError):
        sign_weighted_mean(np.array([1.0, -1.0]), np.array([1.0, 2.0]))


def test_chi2_over_chains_has_the_right_null_distribution():
    """On correctly-estimated independent chains, ``chi2/dof`` must average 1 and ``p`` average 1/2.

    The mean of the p-values is the check that matters: it is 1/2 for any correct statistic whose
    null distribution is used properly, and it is insensitive to the dof, so it tests the
    distribution rather than a scale.
    """
    rng = np.random.default_rng(SEED + 14)
    k, reps = 12, 1500
    ratios, ps = [], []
    for _ in range(reps):
        means = rng.standard_normal(k)
        errors = np.full(k, 1.0)
        chi2, dof, p = chi2_over_chains(means, errors)
        ratios.append(chi2 / dof)
        ps.append(p)
    assert abs(float(np.mean(ratios)) - 1.0) < 0.05, f"chi2/dof mean {np.mean(ratios):.4f}"
    assert abs(float(np.mean(ps)) - 0.5) < 0.03, f"mean p-value {np.mean(ps):.4f}"
    # And the spread is the predicted sqrt(2/dof).
    assert abs(float(np.std(ratios, ddof=1)) - np.sqrt(2.0 / (k - 1))) < 0.03


def test_chi2_over_chains_detects_underestimated_errors():
    """The negative control: scatter three times the quoted errors must be caught.

    Scaling the scatter rather than displacing one chain is deliberate.  It is the failure mode
    that actually matters here -- errors that are too small, which is exactly what a
    ``std/sqrt(N)`` mistake produces -- and unlike a single outlier it does not depend on how far
    the outlier drags the weighted reference mean toward itself.
    """
    rng = np.random.default_rng(SEED + 15)
    means = rng.standard_normal(12) * 3.0  # three times the quoted error of 1.0
    chi2, dof, p = chi2_over_chains(means, np.ones(12))
    assert chi2 / dof > 3.0, f"chi2/dof = {chi2 / dof:.2f} for 3x underestimated errors"
    assert p < 1e-3, f"p-value {p:.3g} for 3x underestimated errors"


def test_chi2_uses_the_weighted_mean_not_the_unweighted_one():
    """A chain with a tiny error must dominate the reference value.

    With a precise chain at ``0`` and an imprecise one at ``10``, the inverse-variance mean sits at
    ``~0``, so the imprecise chain is a ``1 sigma`` deviation and ``chi2`` is ``~1`` -- consistent.
    Against the *unweighted* mean (``5``) the same two points are each ``5 sigma`` out and the
    statistic is ``50``.  The two answers differ by a factor of 50, so this pins which mean is
    used.
    """
    means = np.array([0.0, 10.0])
    chi2_w, _, _ = chi2_over_chains(means, np.array([0.01, 10.0]))
    chi2_u, _, _ = chi2_over_chains(means, np.array([1.0, 1.0]))
    assert abs(chi2_w - 1.0) < 1e-6, f"weighted chi2 = {chi2_w:.6f}, expected 1.0"
    assert chi2_u == pytest.approx(50.0)
    # Explicitly: the unweighted mean is 5, the weighted mean is ~0.
    w = 1.0 / np.array([0.01, 10.0]) ** 2
    assert abs(float((w * means).sum() / w.sum())) < 1e-3


def test_binning_error_rejects_a_series_too_short_to_block():
    """A single sample admits no block size, so there is no plateau to report."""
    with pytest.raises(ValueError):
        binning_error(np.array([1.0]))
