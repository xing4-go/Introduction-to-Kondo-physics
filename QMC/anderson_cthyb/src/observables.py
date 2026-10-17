"""P4 observables: occupation, local moment, spin correlation, local susceptibility (spec §6).

Everything here is a **sign-weighted** average, ``<O> = sum_C w(C) O(C) / sum_C w(C)``, which
reduces to the ordinary mean when ``<sign> = 1``.  The sign is never dropped; the caller gets
``<sign>`` back alongside every result.

The two rules this module exists to enforce, both from the stage requirements:

1. **The local moment is measured, never reconstructed.**  ``M_loc^2 = <(n_up - n_down)^2>`` is
   evaluated per configuration as ``l_single/beta``, where ``l_single`` is the time with exactly
   one spin occupied, obtained from the segment geometry by
   :meth:`~segments.Configuration.single_occupation_length`.  That route sums positive interval
   widths, so it is free of the catastrophic cancellation of the algebraically equal
   ``(l_up + l_down - 2 l_{up dn})/beta``, which is a difference of ``O(beta)`` terms -- a
   P4 requirement, not a tidy-up.  It is *not* formed from single-particle Green's functions, and
   at ``U > 0`` the
   ``tau``-resolved ``C_zz`` is likewise built from the segment occupation functions rather than
   from a product of impurity Green's functions -- that product identity holds only at ``U = 0``
   (finding F5, P1) and using it here would be a silent, plausible-looking error.

2. **``C_zz`` endpoint values are a stated convention.**  The translation-averaged estimator
   naturally returns ``<S_z^2>`` at ``tau = 0``, and periodicity gives the same at ``tau = beta``;
   the values are written in explicitly rather than left to emerge, so that the convention is
   visible in the code and in the results file (finding F2, and the AGENTS.md hard rule).

``C_zz(tau)`` uses translation invariance to average over the origin, as spec §6.3 prescribes:

    C_zz(tau) = (1/4beta) int_0^beta dt < (n_up(t+tau) - n_dn(t+tau))(n_up(t) - n_dn(t)) >,

which is exact rather than an ``O(1/N_tau)`` single-origin estimate.  For one configuration the
integrand is four interval overlaps, ``S_AB(tau) = int dt n_A(t+tau) n_B(t) = overlap(A, B_rot(tau))``
where ``B_rot`` is ``B`` rotated by ``tau`` on the circle, so

    C_zz(tau) = [S_up,up + S_dn,dn - S_up,dn - S_dn,up] / (4 beta).

The cost is ``O(k^2)`` per ``tau`` bin per configuration, and no Matsubara sum is involved -- which
also means the estimator is immune to the Gibbs phenomenon that requires the endpoint override in
the ``U = 0`` reference (finding F2): at ``tau = 0`` the formula returns the exact equal-time value
``<S_z^2>`` with no truncation at all.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

from segments import SpinConfig
from statistics import Estimate, chi2_over_chains, estimate, jackknife

__all__ = [
    "czz_series",
    "Observables",
    "observables_from_chains",
    "czz_from_chains",
    "PER_MEASUREMENT",
    "M_LOC_ENDPOINT_NOTE",
]

#: Stated once, carried into every results file: the ``tau = 0`` and ``tau = beta`` entries of the
#: discrete ``C_zz`` curve are the equal-time value ``<S_z^2>``, written in explicitly.
M_LOC_ENDPOINT_NOTE = (
    "C_zz(0) = C_zz(beta) = <S_z^2> = M_loc^2/4 is set explicitly (finding F2); the interior is "
    "the translation-averaged segment estimator of spec 6.3."
)


# ---------------------------------------------------------------------------- geometry


def _overlap_shifted(a: SpinConfig, b: SpinConfig, tau: float) -> float:
    """``S_ab(tau) = int_0^beta dt n_a(t + tau) n_b(t)`` -- the circular overlap, offset by ``tau``.

    Substituting ``u = t + tau`` gives ``int du n_a(u) n_b(u - tau)``, i.e. the overlap of ``a``
    with ``b`` shifted *forward* by ``tau``.  The shift is applied inside the interval arithmetic
    (``b``'s segments move to ``[s_j + tau, e_j + tau)`` and are unrolled by multiples of ``beta``
    to cover the wrap-around), exactly as :meth:`~segments.SpinConfig.overlap` does for zero shift.

    **Why the shift is not done by building a rotated configuration.**  The obvious implementation
    -- ``SpinConfig(beta, (starts + tau) % beta, lengths)`` -- is wrong in floating point even
    though it is a circle isometry: the modulo re-rounds every start independently, so a gap of
    width ``g`` between two segments can come back as exactly ``0`` (or negative) whenever the
    segment ends land on the lattice.  With ``beta = 6`` and ``N_tau = 40``, ``40 * 0.15 != 6``, and
    the constructor refuses the result because touching segments are one segment, not two.  Keeping
    ``tau`` out of the stored representation removes the failure mode entirely, and the overlap is
    computed from the same unrolled-interval identity the verified P3 code uses.
    """
    if a.k == 0:
        return b.total_length if a.is_full else 0.0
    if b.k == 0:
        return a.total_length if b.is_full else 0.0
    a_s, a_e = a.starts, a.unwrapped_ends()
    b_s = b.starts + float(tau)
    b_e = b.unwrapped_ends() + float(tau)
    shifts = np.arange(-2, 3, dtype=float) * a.beta
    bs = (b_s[None, :] + shifts[:, None]).ravel()
    be = (b_e[None, :] + shifts[:, None]).ravel()
    lo = np.maximum(a_s[:, None], bs[None, :])
    hi = np.minimum(a_e[:, None], be[None, :])
    return float(np.sum(np.maximum(0.0, hi - lo)))



# ---------------------------------------------------------------------------- C_zz


def czz_series(configs, beta: float, n_tau: int) -> np.ndarray:
    """Per-configuration ``C_zz`` on ``tau_m = m beta / N_tau``, shape ``(len(configs), n_tau)``.

    Row ``i`` is configuration ``i``'s translation-averaged correlator; the columns are the
    ``N_tau`` bins.  Keeping the per-configuration values (rather than only their mean) is what
    lets the caller form a jackknife or ``tau_int``-based error, and is the reason this returns an
    array and not a curve.

    The ``tau = 0`` column is the equal-time value ``<S_z^2>`` for that configuration, computed as
    ``l_single/(4 beta)`` from the cancellation-free single-occupancy measurement.  It is written
    in explicitly, although the overlap formula returns the same number, because the convention
    must be visible rather than emergent -- see :data:`M_LOC_ENDPOINT_NOTE`.  Taking it from
    ``l_single`` rather than from the four-overlap expression also makes this column agree with
    ``PER_MEASUREMENT["M_loc^2"]`` exactly, not merely to ``O(round-off)``, which matters as soon
    as the local moment is small.
    """
    configs = list(configs)
    tau = np.arange(int(n_tau), dtype=float) * (beta / int(n_tau))
    out = np.empty((len(configs), tau.size), dtype=float)
    for i, cfg in enumerate(configs):
        up, dn = cfg.spin("up"), cfg.spin("dn")
        for j, t in enumerate(tau):
            if t == 0.0:
                # The endpoint convention, stated explicitly (finding F2).  The overlap expression
                # below returns the same number at tau = 0, but it returns it as a difference of
                # four O(beta) overlaps, so it loses the value once the local moment is small.
                # The endpoint is therefore taken from the cancellation-free single-occupancy
                # measurement, which also makes this column agree *exactly* with
                # ``PER_MEASUREMENT["M_loc^2"]`` rather than only to O(round-off).
                out[i, j] = 0.25 * cfg.single_occupation_length() / beta
                continue
            s_uu = _overlap_shifted(up, up, t)
            s_dd = _overlap_shifted(dn, dn, t)
            s_ud = _overlap_shifted(up, dn, t)
            s_du = _overlap_shifted(dn, up, t)
            out[i, j] = (s_uu + s_dd - s_ud - s_du) / (4.0 * beta)
    return out


def _pooled_czz(chains, n_tau: int) -> tuple:
    """``(signs, per-configuration C_zz matrix)`` pooled over chains."""
    rows, signs = [], []
    for ch in chains:
        if ch.configs is None:
            raise ValueError(
                f"chain with seed {ch.seed} has no retained configurations; "
                "run with keep_configs=True to measure C_zz(tau)"
            )
        rows.append(czz_series(ch.configs, ch.beta, n_tau))
        signs.append(np.asarray(ch.sign, dtype=float))
    return np.concatenate(signs), np.concatenate(rows, axis=0)


def czz_from_chains(chains, n_tau: int) -> tuple:
    """``(tau, value, error, tau_int)`` for the pooled ``C_zz`` curve, sign-weighted.

    The chains must have been run with ``keep_configs=True``.  Per-bin errors are the larger of the
    ``tau_int``-based and binning-based estimates (:func:`~statistics.estimate`), never
    ``std/sqrt(N)``.
    """
    signs, rows = _pooled_czz(chains, n_tau)
    beta = chains[0].beta
    tau = np.arange(int(n_tau), dtype=float) * (beta / int(n_tau))
    denom = float(signs.sum())
    value = (signs @ rows) / denom
    error = np.empty(rows.shape[1])
    t_int = np.empty(rows.shape[1])
    for j in range(rows.shape[1]):
        est = estimate(rows[:, j])
        error[j] = est.error
        t_int[j] = est.tau_int
    return tau, value, error, t_int


# ---------------------------------------------------------------------------- scalar estimators


#: Per-measurement value of each scalar observable, as a function of a chain.  One table, so that
#: the pooled value, the per-chain value and the per-chain error cannot drift apart -- a
#: duplicated formula in three places is how a "measured" quantity quietly becomes a different one.
PER_MEASUREMENT = {
    "n_up": lambda ch: ch.l_up / ch.beta,
    "n_dn": lambda ch: ch.l_dn / ch.beta,
    "D_occ": lambda ch: ch.l_up_dn / ch.beta,
    # The single-occupancy time, recorded per configuration by the sampler from
    # ``Configuration.single_occupation_length`` -- the cancellation-free route.  Writing this as
    # ``(l_up + l_dn - 2 l_up_dn)/beta`` is algebraically identical and numerically catastrophic:
    # it is a difference of O(beta) terms that returns exactly 0.0 once the true value is below
    # their round-off floor (AGENTS.md measures 8.5e-18 lost this way).
    "M_loc^2": lambda ch: ch.l_single / ch.beta,
    # spec (6.1): chi_loc = <(l_up - l_dn)^2> / (4 beta), the zero-cost low-variance estimator
    "chi_loc": lambda ch: (ch.l_up - ch.l_dn) ** 2 / (4.0 * ch.beta),
    "k_up": lambda ch: ch.k_up.astype(float),
    "k_dn": lambda ch: ch.k_dn.astype(float),
}


def _weighted(sign: np.ndarray, values: np.ndarray, n_bins: int = 32) -> Estimate:
    """Sign-weighted mean of ``values`` with the error from a jackknife over bins.

    The estimator is a ratio of two correlated sums, so spec §7.5 applies and the error comes from
    a jackknife over bins rather than from propagating the numerator and denominator separately.
    ``tau_int`` is reported from the per-sample series as the correlation diagnostic.
    """
    values = np.asarray(values, dtype=float).ravel()
    sign = np.asarray(sign, dtype=float).ravel()
    n = values.size
    if n < 4:
        raise ValueError("need at least 4 samples")
    bins = max(2, min(int(n_bins), n // 2))
    while n % bins != 0 and bins > 2:
        bins -= 1
    edges = np.linspace(0, n, bins + 1).astype(int)
    counts = np.diff(edges)
    per_bin = np.empty(bins)
    for i, (a, b) in enumerate(zip(edges[:-1], edges[1:])):
        w = sign[a:b].sum()
        if w == 0.0:
            raise ZeroDivisionError("a bin has zero total weight; the sign reweighting has failed")
        per_bin[i] = float((sign[a:b] * values[a:b]).sum() / w)
    value = float((sign * values).sum() / sign.sum())
    leave_one_out = np.empty(bins)
    for i in range(bins):
        keep = np.ones(bins, dtype=bool)
        keep[i] = False
        leave_one_out[i] = float(np.average(per_bin[keep], weights=counts[keep]))
    error = float(np.sqrt((bins - 1) / bins * ((leave_one_out - leave_one_out.mean()) ** 2).sum()))
    est = estimate(values)
    return Estimate(
        value=value,
        error=error,
        tau_int=est.tau_int,
        window=est.window,
        n_eff=est.n_eff,
        n_samples=n,
        binning_error=est.binning_error,
        plateau=est.plateau,
        status=est.status,
    )


# ---------------------------------------------------------------------------- container


@dataclass
class Observables:
    """The spec §6 observable set for one parameter point, with errors and diagnostics.

    Built from a list of :class:`~sampler.Chain`.  Every scalar is an :class:`~statistics.Estimate`
    (value, error, ``tau_int``, ``n_eff``, status) rather than a bare float, so that a result cannot
    be quoted without its uncertainty and without the convergence flag that says whether the
    uncertainty means anything.
    """

    beta: float
    n_chains: int
    n_samples: int
    n_up: Estimate
    n_dn: Estimate
    double_occupancy: Estimate
    local_moment_squared: Estimate
    chi_loc_segments: Estimate
    mean_sign: Estimate
    n_negative_sign: int
    order_up: Estimate
    order_dn: Estimate
    czz: tuple | None = None
    czz_integral: Estimate | None = None
    chi2_over_chains: dict = field(default_factory=dict)
    acceptance: dict = field(default_factory=dict)
    notes: list = field(default_factory=list)

    # ------------------------------------------------------------------ derived
    @property
    def n_d(self) -> float:
        """Total occupation ``n_up + n_dn``."""
        return self.n_up.value + self.n_dn.value

    @property
    def c_eff(self) -> float:
        """``C_eff = 4 chi_loc / beta`` -- the crossover diagnostic of spec §6.4.

        Goes to ``1`` for a free local moment and to ``0`` for a fully screened one.  **Not an
        order parameter**, and never to be described as one.
        """
        return 4.0 * self.chi_loc_segments.value / self.beta

    @property
    def d_occ_from_moment(self) -> float:
        """``D_occ = (1 - M_loc^2)/2``, which holds only at particle--hole symmetry.

        Provided because spec §6.4 lists it as a primary diagnostic *at* p--h symmetry; using it
        away from ``eps_d = -U/2`` would be an error, so it is named for its condition.
        """
        return 0.5 * (1.0 - self.local_moment_squared.value)

    def summary(self) -> str:  # pragma: no cover - cosmetic
        lines = [
            f"Observables(beta={self.beta:g}, chains={self.n_chains}, samples={self.n_samples})",
            f"  n_up    = {self.n_up}",
            f"  n_dn    = {self.n_dn}",
            f"  D_occ   = {self.double_occupancy}",
            f"  M_loc^2 = {self.local_moment_squared}",
            f"  chi_loc = {self.chi_loc_segments}",
            f"  C_eff   = {self.c_eff:.6g}",
            f"  sign    = {self.mean_sign}",
        ]
        if self.czz_integral is not None:
            lines.append(f"  int C_zz= {self.czz_integral}")
        return "\n".join(lines)


def observables_from_chains(chains, n_tau: int | None = None, n_bins: int = 32) -> Observables:
    """Build the spec §6 observable set from a list of chains.

    ``n_tau`` is only needed for the ``tau``-resolved ``C_zz``, which additionally requires the
    chains to have retained their configurations (``keep_configs=True``).
    """
    if not chains:
        raise ValueError("no chains supplied")
    beta = chains[0].beta
    for ch in chains:
        if ch.beta != beta:
            raise ValueError("all chains must share the same beta")

    sign = np.concatenate([np.asarray(ch.sign, dtype=float) for ch in chains])
    def pooled(name: str) -> np.ndarray:
        return np.concatenate([PER_MEASUREMENT[name](ch) for ch in chains])

    notes = []
    obs = Observables(
        beta=beta,
        n_chains=len(chains),
        n_samples=int(sign.size),
        n_up=_weighted(sign, pooled("n_up"), n_bins),
        n_dn=_weighted(sign, pooled("n_dn"), n_bins),
        double_occupancy=_weighted(sign, pooled("D_occ"), n_bins),
        # The measured local moment: straight off the segment lengths, per configuration.
        local_moment_squared=_weighted(sign, pooled("M_loc^2"), n_bins),
        # Spec (6.1), the zero-cost estimator, independent of the tau-resolved integral.
        chi_loc_segments=_weighted(sign, pooled("chi_loc"), n_bins),
        mean_sign=_weighted(sign, np.ones_like(sign), n_bins),
        n_negative_sign=int(np.count_nonzero(sign < 0.0)),
        order_up=_weighted(sign, pooled("k_up"), n_bins),
        order_dn=_weighted(sign, pooled("k_dn"), n_bins),
    )
    # The sign's own error is the plain standard error about its mean, not a jackknife of a
    # constant: <sign> is an average of +-1, and its fluctuation is the estimator's noise.
    if sign.size > 1:
        obs.mean_sign = Estimate(
            value=float(sign.mean()),
            error=float(sign.std(ddof=1) / np.sqrt(sign.size)),
            tau_int=estimate(sign).tau_int,
            window=estimate(sign).window,
            n_eff=estimate(sign).n_eff,
            n_samples=int(sign.size),
            binning_error=estimate(sign).binning_error,
            plateau=estimate(sign).plateau,
            status=estimate(sign).status,
        )

    # Cross-chain consistency (Test G1's statistic): one entry per scalar observable.
    if len(chains) >= 2:
        for name in ("n_up", "D_occ", "M_loc^2", "chi_loc"):
            means, errs = [], []
            for ch in chains:
                est = _weighted(np.asarray(ch.sign, dtype=float), PER_MEASUREMENT[name](ch), n_bins)
                means.append(est.value)
                errs.append(max(est.error, 1e-300))
            chi2, dof, p = chi2_over_chains(means, errs)
            obs.chi2_over_chains[name] = {
                "chi2": chi2,
                "dof": dof,
                "ratio": chi2 / dof,
                "p": p,
                "means": means,
                "errors": errs,
            }

    obs.acceptance = chains[0].acceptance_rates()

    if n_tau is not None:
        if any(ch.configs is None for ch in chains):
            notes.append("C_zz(tau) skipped: chains were run without keep_configs=True")
        else:
            tau, value, error, t_int = czz_from_chains(chains, n_tau)
            obs.czz = (tau, value, error, t_int)
            # The integral on the periodic grid.  The trapezoid over [0, beta] *including* the
            # wrap-around point collapses to h * sum_m C_zz(tau_m), which is spectrally accurate
            # for a periodic integrand -- no separate endpoint correction is needed, and none is
            # added, because C_zz(0) already carries the exact equal-time value (finding F2).
            h = beta / n_tau
            signs, rows = _pooled_czz(chains, n_tau)
            # Jackknife over blocks of configurations, with the sign travelling alongside the
            # values so the leave-one-out estimator is the *same* sign-weighted functional as the
            # point estimate.  Passing only the values would silently jackknife an unweighted mean
            # and report the error of a different quantity.
            stacked = np.column_stack([signs, rows])

            def _integral(a: np.ndarray) -> float:
                w, v = a[:, 0], a[:, 1:]
                return float(h * (w @ v).sum() / w.sum())

            integral, integral_error = jackknife(stacked, _integral)
            obs.czz_integral = Estimate(
                value=float(integral),
                error=float(integral_error),
                tau_int=float(np.mean(t_int)),
                window=0,
                n_eff=float(rows.shape[0]),
                n_samples=int(rows.shape[0]),
                binning_error=float(integral_error),
                plateau=(0, 0),
                status="OK",
            )
            # Consistency: the jackknife's full-data value and the direct curve sum are two routes
            # to the same number, and they must agree.
            direct = float(h * value.sum())
            if abs(integral - direct) > 1e-10 * max(1.0, abs(direct)):
                notes.append(
                    f"jackknife integral {integral:.12g} and direct curve sum {direct:.12g} "
                    f"disagree by {abs(integral - direct):.3e}"
                )
            obs.notes = notes
    return obs
