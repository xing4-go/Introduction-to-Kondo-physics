"""P3 independent reference: bit-string configurations, exact weights, and statistics.

Kept out of ``src/`` on purpose (the P2 precedent).  ``tests/`` imports this as a separate
top-level module, so "the benchmark shares no code with the implementation" is checkable by
reading the import graph rather than by trusting a comment.

What is independent here, and what is not
-----------------------------------------
* **Independent**: the configuration representation.  P3's ``segments.py`` stores a sector as a
  list of ``(start, length)`` pairs with a canonical positive-gap rule; this module stores it as a
  **bit string** over the ``n_tau`` lattice sites and derives its segments from the runs of ones.
  The two share no code, so a geometry bug in ``segments.py`` (there was one: the ``k = 0``
  insertion boundary, and a name collision between ``occupied(beta)`` and ``occupied(t)``) shows
  up as a disagreement rather than as a shared mistake.
* **Independent**: the occupation times and the weight assembly.  ``l_up``, ``l_dn`` and
  ``l_up_dn`` are counted directly from the two bit strings, and the determinant matrix is built
  by this module's own loop, not by ``determinant.hybridization_matrix``.
* **Not independent**: the hybridization kernel ``Delta`` itself, which is taken from the P2
  implementation.  That is deliberate and is stated wherever it is used: P2 validated ``Delta``
  against ``tools/p2_reference.py`` to ``1e-10``; P3 is validating the *geometry, the measure and
  the sampling*, and re-deriving ``Delta`` here would test P2 again instead.

The measure convention checked by :func:`log_rho`
-------------------------------------------------
**Corrected in F8-B.**  This module previously declared the target to be
``pi(C) ∝ w(C) / (k_up! k_dn!)`` (the *labelled* reading of spec (5.1)) and :func:`log_rho`
subtracted ``lgamma(k_up + 1) + lgamma(k_dn + 1)`` to match.  That convention is **wrong**, and
the correction is *not* driven by the implementation: it is driven by independent evidence that
predates any production edit.

1. **Combinatorics (F7 §1--§2).**  The Dyson coefficient ``(1/(2k)!) C(2k,k) = 1/(k! k!)`` is
   cancelled *exactly* by the ``k! k!`` vertex-type assignments that one unlabelled configuration
   represents, so ``Z/Z_bath = sum_C w(C)`` with no residual ``1/k!``.
2. **Cell volume (F8-A / F8-D).**  Equivalently: the ``h^{2k}`` Jacobian that one lattice
   configuration owns is *the same number* as the ``1/k!`` of the quotient measure, because the
   non-overlapping ordered region is not the full box.
3. **An external exact number (F8-B, ``docs/F8B_measure_discriminator.py``).**  This is the
   decisive check, and it shares no code with this module.  It sums the *production*
   ``WeightModel`` weight over the ``(k_up, 0)`` sectors of a ``n_tau``-site lattice and compares
   ``h^{2k} sum_C w(C) / Z_at`` against the F8-E oracle coefficient ``c_{k_up,k_dn}`` -- an
   independently computed exact Taylor coefficient of ``Z(lam)/Z_0``.  The ``k = 1`` calibration
   extrapolates to ``0.999998`` (it must be ``1`` on the nose) and the ``k = 2`` ratio to
   ``0.997107``; the labelled reading predicts ``2``.  **The measured value is a factor of 350
   closer to ``1`` than to ``2``.**

The ``k <= 1`` coincidence is why this survived every earlier audit: ``1! = 1``, so the two
readings agree on every configuration the D-suite's ``beta = n_tau = 6`` lattice had previously
exercised in a discriminating way.  They first differ by ``2! = 2`` in ``(k_up, k_dn) = (2, 0)``.

On a lattice with ``beta = n_tau`` (``h = 1``) the target is therefore ``pi(C) ∝ w(C)``, and
:func:`log_rho` is a thin alias for :func:`ref_log_weight`.  It is kept as a named entry point so
that Tests D1/D2/D3 continue to state their normalisation against the *target density* rather
than against a raw weight.  **No ``2k ln h`` term appears anywhere**: ``h^{2k}`` is a lattice cell
volume, not a weight.

What this correction does **not** touch: :func:`ref_log_weight` (this module's own determinant
loop and its own occupation-time counting), and the bit-string geometry.  Those remain the
genuinely independent content that P3 is testing against.
"""

from __future__ import annotations

import itertools

import numpy as np

__all__ = [
    "bits_of",
    "runs_of_ones",
    "order",
    "segments_of_bits",
    "bits_of_segments",
    "occupation_times",
    "ref_log_weight",
    "log_rho",
    "all_bits",
    "joint_log_rho",
    "normalised_pi",
    "marginals",
    "tau_int",
    "binning_error",
    "block_means",
    "chi2_histogram",
    "chi2_histogram_merged",
]


# ---------------------------------------------------------------------------- geometry


def bits_of(state: int, n_tau: int) -> tuple:
    """The bit tuple of ``state``, index ``i`` being the site at ``tau = i h``."""
    return tuple(int(b) for b in format(int(state), f"0{n_tau}b"))


def runs_of_ones(bits) -> list:
    """``(start, length)`` for every maximal run of ones, walking the circle.

    The runs are returned with unwrapped lengths, so a run crossing the site ``n_tau - 1 -> 0``
    boundary comes back as a single entry with ``start + length > n_tau`` -- the winding
    segment.  A fully occupied string has no ``0 -> 1`` transition and is reported as the single
    run ``(0, n_tau)``; a fully empty string as ``[]``.
    """
    bits = tuple(int(b) for b in bits)
    n = len(bits)
    if all(bits):
        return [(0, n)]
    if not any(bits):
        return []
    out = []
    for p in range(n):
        if bits[p] == 1 and bits[(p - 1) % n] == 0:
            r = 0
            while bits[(p + r) % n] == 1:
                r += 1
            out.append((p, r))
    return out


def order(bits) -> int:
    """The expansion order ``k`` of a bit string: convention C1, ``n == 1`` throughout is ``k = 0``.

    ``runs_of_ones`` answers a question about the *bit string* and reports the fully occupied
    circle as the single run ``(0, n)``.  ``k`` is a question about the *configuration*, and the
    fully occupied sector has no segments at all: its determinant is ``1`` and it contributes no
    ``lam`` to the expansion.  (There is no ``1/0!`` measure factor to invoke: the target is
    ``rho = w``, F8-B.)  The two differ only for the all-ones string, and the difference is exactly the
    ``k = 0, n == 1`` sector that M3 and Test E3/E4 are about, so it is named here rather than
    left implicit at each call site.
    """
    return 0 if all(bits) else len(runs_of_ones(bits))


def segments_of_bits(bits, beta: float, n_tau: int):
    """``(starts, ends)`` in the convention C2 determinant needs, from a bit string.

    A fully occupied string returns ``([], [])``: it has ``k = 0`` and determinant 1 (convention
    C1) and must not be represented as one segment of length ``beta``.  **This makes the map
    lossy in one direction only**: the empty string also returns ``([], [])``, so a caller that
    wants to round-trip must remember ``full = all(bits)`` and pass it to
    :func:`bits_of_segments`.
    """
    h = beta / n_tau
    if all(int(b) for b in bits):
        return np.zeros(0), np.zeros(0)
    runs = runs_of_ones(bits)
    if not runs:
        return np.zeros(0), np.zeros(0)
    starts = np.array([p * h for p, _ in runs], dtype=float)
    ends = np.array([(p + r) * h for p, r in runs], dtype=float)
    return starts, ends


def bits_of_segments(starts, ends, beta: float, n_tau: int, full: bool = False) -> tuple:
    """The inverse of :func:`segments_of_bits`, by direct occupancy sampling.

    ``full=True`` is the ``k = 0, n == 1`` sector, which carries no segments and therefore cannot
    be recovered from ``starts``/``ends`` alone; the flag has to come from the caller (normally
    ``all(bits)``).  The default ``False`` keeps the argument list of the P2-era call sites.
    """
    h = beta / n_tau
    if full:
        return tuple([1] * n_tau)
    out = []
    for i in range(n_tau):
        t = i * h
        occ = False
        for s, e in zip(starts, ends):
            # unroll so that a winding segment is tested against every representative of t
            if np.any((t + np.arange(-1, 2) * beta >= s) & (t + np.arange(-1, 2) * beta < e)):
                occ = True
                break
        out.append(int(occ))
    return tuple(out)


def occupation_times(bits_up, bits_dn, beta: float, n_tau: int) -> tuple:
    """``(l_up, l_dn, l_up_dn)`` counted straight off the two bit strings."""
    h = beta / n_tau
    up = np.asarray(bits_up, dtype=float)
    dn = np.asarray(bits_dn, dtype=float)
    return float(up.sum() * h), float(dn.sum() * h), float((up * dn).sum() * h)


# ---------------------------------------------------------------------------- weights


def ref_log_weight(
    kern_up,
    kern_dn,
    eps_d: float,
    U: float,
    beta: float,
    n_tau: int,
    bits_up,
    bits_dn,
    h_field: float = 0.0,
) -> tuple:
    """``(ln|w|, sign w)`` computed without touching ``segments.py`` or ``local_weight.py``.

    ``w = exp(-eps_d (l_up + l_dn) - U l_up_dn) det M_up det M_dn`` (spec §3.3), with the
    determinant assembled here as ``M[i, j] = Delta(s_i - e_j)`` (convention C2) and evaluated with
    ``slogdet``.  The empty sector contributes the empty determinant, ``1`` -- which is what makes
    both ``n == 0`` and ``n == 1`` sectors weigh ``1`` and the four constant occupations reproduce
    ``Z_at``.
    """
    l_up, l_dn, l_up_dn = occupation_times(bits_up, bits_dn, beta, n_tau)
    log_abs = -eps_d * (l_up + l_dn) - U * l_up_dn
    if h_field != 0.0:
        log_abs += 0.5 * h_field * (l_up - l_dn)
    sign = 1.0
    for bits, kern in ((bits_up, kern_up), (bits_dn, kern_dn)):
        starts, ends = segments_of_bits(bits, beta, n_tau)
        if starts.size == 0:
            continue
        m = np.empty((starts.size, ends.size))
        for i, s in enumerate(starts):
            for j, e in enumerate(ends):
                m[i, j] = kern(s - e)
        # ``slogdet`` returns ``(sign, logabsdet)`` in that order.  Unpacking it the other way
        # round is silent and catastrophic here: ``log_abs`` then accumulates the *sign* (so every
        # weight becomes exp(1) or exp(-1)) and ``sign`` becomes the log-magnitude, which is
        # negative for every ``|det| < 1`` and made 248 of the 4096 configurations look like they
        # carried a negative weight.  Caught by the weight-equivalence test in
        # ``tests/test_p3_detailed_balance.py``.
        sg, ld = np.linalg.slogdet(m)
        log_abs += float(ld)
        sign *= float(sg)
    return float(log_abs), float(sign)


def log_rho(kern_up, kern_dn, eps_d, U, beta, n_tau, bits_up, bits_dn) -> tuple:
    """``ln rho`` for the canonical target density ``rho(C) = w(C)`` on a lattice with ``h = 1``.

    **F8-B.**  This previously subtracted ``lgamma(k_up + 1) + lgamma(k_dn + 1)``, i.e. it
    encoded ``rho = w / (k_up! k_dn!)``.  That factor is spurious; the module docstring records
    the three independent pieces of evidence and the decisive external measurement.  Kept as a
    named alias so that Tests D1/D2/D3 still state their normalisation in terms of the target
    density.  It deliberately takes the same arguments as before, including the ones it no longer
    needs, so that no call site has to change.
    """
    return ref_log_weight(kern_up, kern_dn, eps_d, U, beta, n_tau, bits_up, bits_dn)


# ---------------------------------------------------------------------------- enumeration


def all_bits(n_tau: int) -> list:
    """Every bit string on ``n_tau`` sites, as ``(state, bits)`` pairs."""
    return [(s, bits_of(s, n_tau)) for s in range(1 << n_tau)]


def joint_log_rho(kern_up, kern_dn, eps_d, U, beta, n_tau) -> np.ndarray:
    """Unnormalised ``ln rho`` on the full joint space, shape ``(2^n, 2^n)``.

    The space is closed under every move of the implemented move set (an insertion from the
    densest configuration on a ring of ``n_tau`` sites has no gap of length ``>= 3`` to use, and
    removal, shift and complement stay inside), so this is a genuine stationary-state check
    rather than a truncated one.
    """
    n = n_tau
    out = np.empty((1 << n, 1 << n))
    for a, ba in all_bits(n):
        for b, bb in all_bits(n):
            out[a, b] = log_rho(kern_up, kern_dn, eps_d, U, beta, n, ba, bb)[0]
    return out


def normalised_pi(log_joint: np.ndarray) -> np.ndarray:
    """``pi = exp(log_joint)`` normalised; returns the array, and the log-normaliser is
    recoverable as ``max(log_joint) + ln(sum)``."""
    p = np.exp(log_joint - log_joint.max())
    return p / p.sum()


def marginals(pi: np.ndarray, beta: float, n_tau: int) -> dict:
    """Exact marginals of ``k_up``, ``l_up``, ``l_up_dn``, ``n_up(0+)`` from the joint ``pi``."""
    n = n_tau
    h = beta / n
    kmax = n
    out = {
        "k_up": np.zeros(kmax + 1),
        "k_dn": np.zeros(kmax + 1),
        "l_up": np.zeros(kmax + 1),
        "l_up_dn": np.zeros(kmax + 1),
        "n_up_at_zero": np.zeros(2),
    }
    for a, ba in all_bits(n):
        for b, bb in all_bits(n):
            p = pi[a, b]
            if p == 0.0:
                continue
            ru, rd = runs_of_ones(ba), runs_of_ones(bb)
            out["k_up"][order(ba)] += p
            out["k_dn"][order(bb)] += p
            # The total occupied time is the sum of the run lengths, which is ``n`` for the fully
            # occupied circle -- correct, and unaffected by the ``k = 0`` convention.
            lu = int(round(sum(r for _, r in ru)))
            out["l_up"][lu] += p
            out["l_up_dn"][int(round(np.dot(np.asarray(ba), np.asarray(bb))))] += p
            # n_up(0+) is the occupation of the first lattice slice, which is exactly what the
            # implementation's ``occupation(0.0)`` reports on a lattice.
            out["n_up_at_zero"][int(bool(ba[0]))] += p
    return out


# ---------------------------------------------------------------------------- statistics


def tau_int(x, c: float = 5.0) -> tuple:
    """``(tau_int, window)`` by the automatic-window estimator, ``tau_int = 1/2 + sum rho(t)``.

    The window is the first ``W`` with ``W >= c * tau_int(W)`` (Sokal).  Correlated Monte Carlo
    data must never be treated as independent (AGENTS.md hard rule), and this is the estimator
    every P3 error bar goes through.  ``tau_int`` is floored at ``1/2``.
    """
    x = np.asarray(x, dtype=float)
    n = x.size
    xc = x - x.mean()
    var = float((xc * xc).sum() / n)
    if var <= 0.0:
        return 0.5, 0
    rho = np.empty(n // 2)
    for t in range(n // 2):
        rho[t] = float((xc[: n - t] * xc[t:]).sum() / (n * var))
    s, window = 0.5, 0
    for t in range(1, n // 2):
        if rho[t] <= 0.0:
            break
        s += rho[t]
        window = t
        if t >= c * s:
            break
    return max(s, 0.5), int(window)


def block_means(x, block: int) -> np.ndarray:
    """Successive non-overlapping block means; the tail shorter than ``block`` is dropped."""
    x = np.asarray(x, dtype=float)
    n = (x.size // block) * block
    if n == 0:
        raise ValueError(f"block size {block} exceeds the series length {x.size}")
    return x[:n].reshape(-1, block).mean(axis=1)


def binning_error(x, n_bins: int = 32) -> float:
    """Standard error from the plateau of the blocking curve -- never ``std/sqrt(N)``.

    The blocked estimate of the variance of the mean rises with block size and saturates once the
    blocks exceed ``tau_int``; the plateau value is the honest error.  Returns the largest
    blocked error over the last half of the curve, which is the conservative reading of the
    plateau (the plateau is flat, so this is not "picking the biggest number").
    """
    x = np.asarray(x, dtype=float)
    n = x.size
    out = []
    b = 1
    while b <= n // 4:
        bm = block_means(x, b)
        se = float(bm.std(ddof=1) / np.sqrt(bm.size)) if bm.size > 1 else float("nan")
        out.append((b, se))
        b *= 2
    if not out:
        return float(x.std(ddof=1) / np.sqrt(n))
    tail = [se for _, se in out[len(out) // 2 :]]
    return float(np.nanmax(tail))


def chi2_histogram(counts, expected) -> tuple:
    """``(chi2, dof)`` for a histogram against exact expected counts, skipping empty bins.

    Bins with zero expectation carry no information and are dropped; the dof is the number of
    surviving bins minus one, which is the correct count when the total is normalised (the
    remaining constraint).  A caller that has *not* normalised the observed counts to the same
    total must not use this dof.

    No merging is done here.  A test whose sample is small relative to the number of bins needs
    :func:`chi2_histogram_merged` instead: the Pearson statistic is only approximately
    ``chi2_dof``-distributed once every expected count is at least a few, and with sparse tail bins
    it is not, which makes a fixed ``chi2/dof`` acceptance band meaningless rather than strict.
    """
    counts = np.asarray(counts, dtype=float)
    expected = np.asarray(expected, dtype=float)
    keep = expected > 0.0
    c, e = counts[keep], expected[keep]
    return float(np.sum((c - e) ** 2 / e)), int(keep.sum()) - 1


def chi2_histogram_merged(counts, expected, min_expected: float = 5.0) -> tuple:
    """``(chi2, dof, n_bins)`` with adjacent bins merged until every expectation is >= 5.

    ``expected`` is first rescaled to the observed total, so that the only remaining constraint is
    the normalisation and ``dof = n_bins - 1``.

    Merging is a validity requirement of the Pearson statistic, not a relaxation of the test.  Where
    an expected count is ``0.3``, a *single* observation contributes ``(1 - 0.3)^2 / 0.3 = 1.6`` to
    ``chi2`` if it lands in that bin and ``0.3`` if it does not: the statistic then has a variance
    far above its mean, its distribution is nothing like ``chi2_dof``, and comparing it against a
    band derived from ``chi2_dof`` tests nothing.  Merging restores that distribution; it does not
    make a wrong sampler look right, because a systematic error moves mass across bins that are
    each still well populated.

    The smallest-expectation bin is merged into its *smaller* neighbour, which is the standard
    rule and keeps the surviving bins as balanced as the tail allows.  Zero-expectation bins are
    dropped first: they carry no information and cannot be merged into a sensible neighbour.
    """
    counts = np.asarray(counts, dtype=float)
    expected = np.asarray(expected, dtype=float)
    c = [float(v) for v in counts[expected > 0.0]]
    e = [float(v) for v in expected[expected > 0.0]]
    if len(c) < 2:
        raise ValueError("fewer than two populated bins: chi2 is not defined")
    total = float(np.sum(c))
    if total <= 0.0:
        raise ValueError("observed counts sum to zero")
    scale = total / float(np.sum(e))
    e = [v * scale for v in e]

    while len(e) > 2 and min(e) < min_expected:
        i = int(np.argmin(e))
        if i == 0:
            j = 1
        elif i == len(e) - 1:
            j = i - 1
        else:
            j = i - 1 if e[i - 1] <= e[i + 1] else i + 1
        c[j] += c[i]
        e[j] += e[i]
        c.pop(i)
        e.pop(i)

    chi2 = float(sum((ci - ei) ** 2 / ei for ci, ei in zip(c, e)))
    return chi2, len(c) - 1, len(c)
