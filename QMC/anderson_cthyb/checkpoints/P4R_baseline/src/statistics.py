"""Error estimation for correlated Monte Carlo data (spec §7).

The hard rule this module exists to enforce: **never** compute an error bar as ``std/sqrt(N)``
over raw samples.  Successive configurations from a Markov chain are correlated, so that number
understates the error by roughly ``sqrt(2 tau_int)`` and is not an error bar at all.  Everything
here works on the *correlation* structure instead:

* :func:`tau_int` -- integrated autocorrelation time by Sokal's automatic window,
  ``tau_int = 1/2 + sum_{t=1..W} rho(t)`` with ``W`` the first window satisfying
  ``W >= c tau_int(W)`` (spec §7.3, ``c ~ 6``).
* :func:`binning_curve` / :func:`binning_error` -- the blocking plateau (spec §7.2).  The variance
  of the *mean* estimated from blocks of size ``b`` rises with ``b`` and saturates once ``b``
  exceeds the correlation length; the plateau value is the honest error.
* :func:`estimate` -- both of the above, cross-checked against each other.  Spec §7.4 requires
  them to agree within 20 % and says disagreement means the chain is too short, so the result
  carries a status rather than silently returning the more flattering of the two.
* :func:`jackknife` -- for **derived** quantities (ratios, ``C_eff``, differences), which must
  never use naive error propagation (spec §7.5).
* :func:`chi2_over_chains` -- the reduced ``chi2`` of a set of independent chain means (Test G1).

Nothing here knows about physics.  The module is deliberately free of any import from the rest of
``src/`` so that it can be tested on synthetic series with a *known* ``tau_int`` -- an
AR(1) process has ``tau_int = 1/2 + phi/(1-phi)`` exactly, which is the only way to tell an error
estimator that works from one that merely returns plausible numbers.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

__all__ = [
    "tau_int",
    "tau_int_error",
    "autocorrelation",
    "binning_curve",
    "binning_error",
    "Estimate",
    "estimate",
    "jackknife",
    "sign_weighted_mean",
    "chi2_over_chains",
    "AR1_TAU_INT",
]

#: Sokal's window constant.  Spec §7.3 says ``c ~ 6``; the P3 reference module used 5.0, and the
#: two are deliberately different implementations of the same estimator so that a test can compare
#: them.  ``c = 6`` is the more conservative of the two.
SOKAL_C = 6.0

#: Spec §7.4: binning and ``tau_int`` must agree within this relative tolerance, else the run is
#: flagged ``INSUFFICIENT`` rather than reported with the smaller error.
AGREEMENT_TOL = 0.20

#: Spec §7.3: the window must satisfy ``W << N/10`` for the estimate to mean anything.
WINDOW_FRACTION = 0.10


def _as_1d(x, name: str = "x") -> np.ndarray:
    a = np.asarray(x, dtype=float).ravel()
    if a.size == 0:
        raise ValueError(f"{name} is empty")
    return a


def autocorrelation(x) -> np.ndarray:
    """``rho(t)`` for ``t = 0 .. N-1``, the *biased* normalised autocorrelation.

    ``rho(t) = (1/(N var)) sum_{i<N-t} (x_i - xbar)(x_{i+t} - xbar)`` -- the same convention the
    P3 reference module uses, so the two implementations are comparable term by term.  The
    normalisation divides by ``N`` rather than ``N - t`` for every lag, which is what keeps
    ``rho`` positive semi-definite and makes the truncated Sokal sum well behaved.

    Computed by FFT: the raw lag sums are the autocorrelation of the mean-centred series, so one
    transform of length ``>= 2N-1`` gets all ``N`` lags in ``O(N log N)``.  The direct
    lag-by-lag loop this replaced was ``O(N^2)``, which is fine for the few hundred samples P3's
    exact tests use and hopeless for the 10^5 a P4 measurement run produces.
    """
    x = _as_1d(x)
    n = x.size
    xc = x - x.mean()
    var = float((xc * xc).sum() / n)
    if var <= 0.0:
        out = np.zeros(n, dtype=float)
        out[0] = 1.0
        return out
    nfft = 1 << (2 * n - 1).bit_length()
    f = np.fft.rfft(xc, nfft)
    ac = np.fft.irfft(f * np.conj(f), nfft)[:n]
    return ac / (n * var)


def tau_int(x, c: float = SOKAL_C) -> tuple:
    """``(tau_int, window)`` by Sokal's automatic-window estimator.

    ``tau_int = 1/2 + sum_{t=1}^{W} rho(t)``, with ``W`` the first window satisfying
    ``W >= c * tau_int(W)``.  The sum stops early at the first non-positive ``rho``: beyond that
    point the series is dominated by noise, and adding those terms would make the estimate depend
    on where the sum happens to be truncated.  ``tau_int`` is floored at ``1/2``.

    The returned window is what the caller must check against :data:`WINDOW_FRACTION`; a window
    that has grown to a large fraction of ``N`` means the series is too short for its own
    correlation time, and that is a statement about the run, not about the estimator.
    """
    x = _as_1d(x)
    n = x.size
    rho = autocorrelation(x)
    if rho[0] <= 0.0:
        # A constant series carries no information; ``1/2`` is the correct value for an
        # uncorrelated one and the honest answer for a degenerate one.
        return 0.5, 0
    max_lag = n // 2
    total, window = 0.5, 0
    for t in range(1, max_lag):
        if rho[t] <= 0.0:
            break
        total += float(rho[t])
        window = t
        if t >= c * total:
            break
    return max(total, 0.5), int(window)



def tau_int_error(x, c: float = SOKAL_C) -> float:
    """Standard error on ``tau_int`` itself (Wolff's formula), for Test G2's stability check.

    ``d(tau_int) ~= sqrt(2(2W+1)/N) * tau_int``.  Test G2 asks whether ``tau_int`` is stable
    within 20 % when the sample is quadrupled; without an error on ``tau_int`` that comparison has
    no scale, and the quantity is itself an average over a noisy autocorrelation function.
    """
    x = _as_1d(x)
    tau, window = tau_int(x, c)
    return float(np.sqrt(2.0 * (2 * window + 1) / x.size) * tau)


def binning_curve(x, blocks=None) -> list:
    """``[(block_size, variance_of_the_mean), ...]`` -- the blocking curve of spec §7.2.

    Each entry estimates ``Var(xbar)`` from ``n_b = N/b`` block means as ``Var(block means)/n_b``.
    It rises while the blocks are shorter than the correlation length -- because within-block
    correlation is not yet captured -- and flattens once ``b`` exceeds it, at the value
    ``2 tau_int Var(x) / N``.

    The division is by ``n_b`` and **not** by ``b * n_b``: writing ``b * Var(block means)/n_b``
    instead leaves a spurious factor of ``b``, which inflates the error by ``sqrt(b)`` (a factor
    ``16`` at the largest block here) and makes the curve rise *linearly forever* instead of
    plateauing -- so the curve's own plateau test is what catches that mistake.  For white noise
    this function must be flat at ``Var/N`` for every ``b``, which is the check applied in the
    tests.
    """
    x = _as_1d(x)
    if blocks is None:
        blocks = [b for b in (1, 2, 4, 8, 16, 32, 64, 128, 256) if b <= x.size // 2]
    out = []
    for b in blocks:
        n_full = (x.size // b) * b
        if n_full < 2 * b:  # fewer than two blocks: nothing to take a variance of
            break
        m = x[:n_full].reshape(-1, b).mean(axis=1)
        out.append((int(b), float(m.var(ddof=1) / m.size)))
    return out


def binning_error(x, blocks=None) -> tuple:
    """``(error, plateau_blocks)`` -- the plateau value of the blocking curve and where it sits.

    The plateau is taken as the largest block size whose curve value is within
    :data:`AGREEMENT_TOL` of the final point.  Returning the range rather than a bare number is
    what makes "the curve has a plateau" checkable by the caller instead of asserted by this
    function.
    """
    curve = binning_curve(x, blocks)
    if not curve:
        raise ValueError("series too short for any block size >= 2")
    plateau = curve[-1][1]
    lo = curve[-1][0]
    if plateau > 0.0:
        for b, v in reversed(curve):
            if abs(v - plateau) > AGREEMENT_TOL * plateau:
                break
            lo = b
    return float(np.sqrt(max(plateau, 0.0))), (int(lo), int(curve[-1][0]))


@dataclass(frozen=True)
class Estimate:
    """One observable's value with its error and the correlation diagnostics behind it.

    ``status`` is ``"OK"`` or ``"INSUFFICIENT"``.  The latter means spec §7.4's cross-check
    failed (binning and ``tau_int`` disagree by more than 20 %) or the Sokal window grew past
    spec §7.3's ``N/10``: the chain is too short for its own correlation time, and ``error``
    should not be quoted as if it were converged.
    """

    value: float
    error: float
    tau_int: float
    window: int
    n_eff: float
    n_samples: int
    binning_error: float
    plateau: tuple
    status: str = "OK"

    @property
    def ok(self) -> bool:
        return self.status == "OK"

    def __str__(self) -> str:  # pragma: no cover - cosmetic
        return (
            f"{self.value:.6g} +- {self.error:.2g} (tau_int={self.tau_int:.3g}, "
            f"n_eff={self.n_eff:.4g}, {self.status})"
        )


def estimate(x, c: float = SOKAL_C) -> Estimate:
    """Value and error of ``x`` with the two spec §7 estimators computed and cross-checked.

    The **larger** of the ``tau_int``-based and binning-based errors is reported.  Taking the
    larger is deliberate: the two are estimates of the same quantity from the same data, and when
    they disagree the disagreement is itself evidence that the series is short, so choosing the
    smaller would be choosing the more confident answer on the strength of an unresolved
    inconsistency.
    """
    x = _as_1d(x)
    n = x.size
    tau, window = tau_int(x, c)
    var = float(x.var(ddof=1)) if n > 1 else 0.0
    err_tau = float(np.sqrt(2.0 * tau * var / n))
    try:
        err_bin, plateau = binning_error(x)
    except ValueError:
        err_bin, plateau = err_tau, (0, 0)
    error = max(err_tau, err_bin)
    status = "OK"
    if n > 0 and window > WINDOW_FRACTION * n:
        status = "INSUFFICIENT"
    if err_bin > 0.0 and abs(err_tau - err_bin) > AGREEMENT_TOL * err_bin:
        status = "INSUFFICIENT"
    return Estimate(
        value=float(x.mean()),
        error=error,
        tau_int=float(tau),
        window=int(window),
        n_eff=float(n / (2.0 * tau)),
        n_samples=int(n),
        binning_error=float(err_bin),
        plateau=(int(plateau[0]), int(plateau[1])),
        status=status,
    )


def jackknife(data, estimator) -> tuple:
    """``(value, error)`` for a **derived** quantity, by deleting one bin at a time (spec §7.5).

    ``data`` is the bin-level sample, shape ``(n_bins,)`` or ``(n_bins, n_columns)``;
    ``estimator`` maps the leave-one-out array to a scalar.  Ratios, ``C_eff`` and differences go
    through here rather than through naive propagation, because the propagated error of a ratio
    of two correlated means is wrong in a way that is invisible in the answer.

    With ``n_bins`` bins the error is ``sqrt((n-1)/n * sum_i (theta_i - theta_bar)^2)``.
    """
    a = np.asarray(data, dtype=float)
    if a.ndim == 1:
        a = a[:, None]
    n = a.shape[0]
    if n < 2:
        raise ValueError("jackknife needs at least 2 bins")
    full = float(estimator(a))
    leave_one_out = np.empty(n, dtype=float)
    for i in range(n):
        mask = np.ones(n, dtype=bool)
        mask[i] = False
        leave_one_out[i] = float(estimator(a[mask]))
    mean = leave_one_out.mean()
    error = float(np.sqrt((n - 1) / n * ((leave_one_out - mean) ** 2).sum()))
    return full, error


def sign_weighted_mean(sign, values) -> float:
    """``sum(sign * values) / sum(sign)`` -- the estimator of spec §6.

    Reduces to the ordinary mean when every sign is ``+1``.  A vanishing denominator raises rather
    than returning an infinity: for this model ``<sign> = 1`` is expected, and a zero denominator
    means the reweighting has failed, which is a STOP condition (spec §3.5), not a number.
    """
    sign = _as_1d(sign, "sign")
    values = _as_1d(values, "values")
    if sign.size != values.size:
        raise ValueError("sign and values must have the same length")
    denom = float(sign.sum())
    if denom == 0.0:
        raise ZeroDivisionError(
            "sum of weights is zero: the sign reweighting has no normalisation (spec 3.5)"
        )
    return float((sign * values).sum() / denom)


def chi2_over_chains(means, errors) -> tuple:
    """``(chi2, dof, p_value)`` of independent chain means against their common weighted mean.

    Test G1 asks for the reduced ``chi2`` over ``>= 10`` chains to be ``~ 1``.  The reference value
    is the inverse-variance weighted mean, so an individual chain with a small error contributes
    proportionally and the statistic does not silently test against the unweighted average.

    ``p_value`` is the upper tail of ``chi2_dof``; with independent, correctly-estimated means it
    is uniform on ``[0, 1]``, which is what makes ``chi2/dof ~ 1`` a real statement rather than a
    coincidence of scale.
    """
    m = _as_1d(means, "means")
    e = _as_1d(errors, "errors")
    if m.size != e.size:
        raise ValueError("means and errors must have the same length")
    if m.size < 2:
        raise ValueError("chi2 over chains needs at least 2 chains")
    if np.any(e <= 0.0):
        raise ValueError("every chain error must be positive")
    w = 1.0 / e**2
    ref = float((w * m).sum() / w.sum())
    chi2 = float((w * (m - ref) ** 2).sum())
    dof = int(m.size - 1)
    # Upper tail without scipy: the survival function of chi2_k is the regularised upper
    # incomplete gamma Q(k/2, x/2).  For the dof this test uses, the closed form for even and odd
    # dof is exact and short, and it keeps this module dependency-free.
    p = _chi2_sf(chi2, dof)
    return chi2, dof, p


def _chi2_sf(x: float, k: int) -> float:
    """``P(chi2_k > x)`` -- the regularised upper incomplete gamma ``Q(k/2, x/2)``.

    Written as ``gammaincc`` rather than as a hand-rolled series because the regime that matters
    for a *failing* test is ``x >> k``, where ``Q`` is tiny and the complementary series
    ``1 - P`` loses all its significant digits to cancellation.  ``gammaincc`` uses the continued
    fraction there and is accurate across the whole range.
    """
    from scipy.special import gammaincc

    if x <= 0.0:
        return 1.0
    return float(gammaincc(0.5 * k, 0.5 * x))


def AR1_TAU_INT(phi: float) -> float:
    """Exact ``tau_int`` of an AR(1) process with lag-1 correlation ``phi``.

    ``x_t = phi x_{t-1} + eps_t`` has ``rho(t) = phi^t``, so
    ``tau_int = 1/2 + sum_{t>=1} phi^t = 1/2 + phi/(1-phi)``.

    This is the test's ground truth and the reason the module can be checked at all: every
    estimator in this file could be made to return a plausible-looking number, and only a series
    whose true correlation time is known analytically can tell a working estimator from a broken
    one.
    """
    if not (-1.0 < phi < 1.0):
        raise ValueError("AR(1) needs |phi| < 1")
    return 0.5 + phi / (1.0 - phi)
