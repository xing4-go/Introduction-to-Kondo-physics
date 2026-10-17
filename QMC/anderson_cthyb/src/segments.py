"""Segment / kink representation of an impurity configuration -- convention C1.

Specification: ``docs/P0_physics_spec.md`` §3.2.  Because the atomic Hamiltonian is diagonal in
the occupation basis and the interaction is density--density, the ``T_tau`` trace in the
expansion (3.1) vanishes unless the operators alternate along the contour, so the surviving
configurations are in one-to-one correspondence with **occupation functions** ``n_sigma :
[0, beta) -> {0,1}`` having finitely many kinks.

Representation actually used here
---------------------------------
For ``k >= 1`` a spin sector is stored as the list of its **segments**: for each of the ``k``
maximal blocks of ``n_sigma = 1`` a start ``s_i in [0, beta)`` and a length ``l_i``, kept sorted
by start.  The annihilation time is *unwrapped*, ``e_i = s_i + l_i``, and may exceed ``beta``
for the last segment only; that single winding segment is what makes ``n_sigma(0+) = 1``
reachable.  ``k = 0`` is the two constant occupations, distinguished by the ``full`` flag:

    ``k = 0, full = False``   ``n_sigma = 0`` everywhere, ``l_sigma = 0``
    ``k = 0, full = True``    ``n_sigma = 1`` everywhere, ``l_sigma = beta``

Convention C1 is explicit that the second of these is **not** a segment of length ``beta``: a
length-``beta`` segment would carry a spurious factor ``Delta(-beta) = Delta(0-) = +(Gamma/pi)D``
(spec §2.4) and would break the atomic-limit sum rule.  Its determinant is the empty ``0 x 0``
determinant, ``1``.

Canonical form
--------------
Every state stored here also requires **every gap to have strictly positive length**.  This
makes the map ``occupation function -> stored state`` a bijection: without it, two segments that
touch are indistinguishable from one segment, and a configuration would have several
representations with different ``k``.  Moves that would produce a zero-length gap are therefore
*rejected* rather than clamped (spec §5.3, M2), which is also what keeps the shift proposal
symmetric.

Nothing in this module knows about the Hamiltonian: it is geometry on the circle ``[0, beta)``.
"""

from __future__ import annotations

import numpy as np

__all__ = ["SpinConfig", "Configuration", "SPINS", "KINK_TOLERANCE"]


#: The spin labels used throughout P3.  ``h = 0`` in every P3 test, so the two kernels coincide,
#: but the labels are carried explicitly because every move acts on one spin at a time.
SPINS = ("up", "dn")


#: Two kinks closer together than ``KINK_TOLERANCE * beta`` are the **same** kink.  Finding F-P4b.
#:
#: The canonical-form rule above ("every gap strictly positive", "every length in ``(0, beta)``")
#: is a statement about exact arithmetic, and on a lattice it is *exactly* decidable: every kink
#: is an integer multiple of ``h`` and every shift is an integer multiple of ``h``, so a kink that
#: lands on its neighbour does so with no remainder.  ``with_shifted`` therefore rejects with a
#: strict ``diff(pos) <= 0.0``, and for ``h = 1.0`` or ``0.5`` that is exactly right -- the check
#: was verified against exhaustive enumeration at those widths and passes.
#:
#: What breaks it is a slice width that is not a binary fraction.  ``5.1`` and ``11.1 - 6`` are
#: the same real number but differ by 8 ulp as floats, so at ``beta = 6, n_tau = 40`` (``h = 0.15``)
#: a collision leaves a residual of ~``1.8e-15``, the strict guard does not fire, and a segment of
#: length ``1.8e-15`` is handed to the weight -- a configuration that is not in the state space
#: and whose determinant element is ``Delta(0-) < 0``.
#:
#: The tolerance is bracketed by five orders of magnitude on each side, which is what makes a
#: single constant safe rather than a tuning knob:
#:
#: * *Above* the noise.  A kink is a sum of at most three terms of size ``O(beta)``, so its
#:   absolute rounding error is at most a few ``eps * beta`` -- measured at ``1.8e-15`` for
#:   ``beta = 6``, i.e. ``3e-16 * beta``.  ``1e-12 * beta`` clears that by ~3000x, and the
#:   residual grows only linearly in ``beta``, so the margin is scale-free.
#: * *Below* any real separation.  Kinks that are genuinely distinct differ by at least ``h =
#:   beta / n_tau``, so the tolerance would have to reach ``beta / n_tau`` before it touched a
#:   legitimate move.  That needs ``n_tau > 1e12``; the production lattices are ``n_tau <= 200``,
#:   leaving the tolerance ~10 orders of magnitude clear.
#:
#: The change is therefore a *classification* fix with no physical content: it re-labels a set of
#: proposals that exact arithmetic already rejects.  On a power-of-two ``h``, where the residual
#: is exactly ``0.0``, it rejects precisely the same proposals as the strict comparison.
KINK_TOLERANCE = 1e-12


def _as_float_array(x, name: str) -> np.ndarray:
    a = np.asarray(x, dtype=float).ravel()
    if not np.all(np.isfinite(a)):
        raise ValueError(f"{name} must be finite, got {x!r}")
    return a


class SpinConfig:
    """One spin sector of a configuration: ``k`` segments on the circle ``[0, beta)``.

    Instances are immutable.  Construct with :meth:`empty`, :meth:`occupied`,
    :meth:`from_segments`, or one of the derived-state helpers (:meth:`with_inserted`,
    :meth:`with_removed`, :meth:`with_shifted`, :meth:`complement`), all of which validate.

    Parameters
    ----------
    beta : float
        Inverse temperature; the circumference of the circle.
    starts, lengths : array_like
        Segment starts in ``[0, beta)`` and lengths in ``(0, beta)``, same length ``k``.  Sorted
        by start on construction.
    full : bool
        Only meaningful for ``k = 0``: ``True`` means ``n_sigma == 1``.
    """

    __slots__ = ("_beta", "_starts", "_lengths", "_full")

    def __init__(self, beta: float, starts=(), lengths=(), full: bool = False):
        beta = float(beta)
        if not beta > 0.0:
            raise ValueError(f"beta must be > 0, got {beta!r}")
        s = _as_float_array(starts, "starts")
        l = _as_float_array(lengths, "lengths")
        if s.shape != l.shape:
            raise ValueError(f"starts and lengths must have equal length, got {s.size} and {l.size}")
        if s.size:
            # Strict comparisons against ``KINK_TOLERANCE * beta`` rather than against zero and
            # ``beta``: the canonical-form invariant is a statement about exact arithmetic, and on
            # a lattice a length or gap that *should* be exactly ``0`` or exactly ``beta`` comes
            # back with a few ulp of floating-point residual whenever ``h`` is not a binary
            # fraction (finding F-P4b).  See the constant for the measured residuals and why the
            # band is safe by five orders of magnitude on each side.  This is the normative site
            # of the invariant -- every construction path goes through it, so ``with_inserted``,
            # ``with_shifted`` and ``complement`` cannot each need their own copy of the rule.
            tol = beta * KINK_TOLERANCE
            if np.any(l <= tol) or np.any(l >= beta - tol):
                raise ValueError(
                    f"segment lengths must lie in (0, beta) up to a tolerance of "
                    f"{tol:.3g}; got {l!r} with beta={beta!r}"
                )
            if np.any(s < 0.0) or np.any(s >= beta):
                raise ValueError(f"segment starts must lie in [0, beta); got {s!r} with beta={beta!r}")
            order = np.argsort(s, kind="stable")
            s, l = s[order], l[order]
            self._check_gaps(beta, s, l, tol)
            full = False
        else:
            full = bool(full)
        self._beta, self._starts, self._lengths, self._full = beta, s, l, full

    # ------------------------------------------------------------------ construction

    @staticmethod
    def _check_gaps(beta: float, s: np.ndarray, l: np.ndarray, tol: float) -> None:
        """Every gap must have strictly positive length (see the module docstring).

        ``tol`` is supplied by :meth:`__init__` rather than recomputed here so that the length,
        start and gap rules are all judged against one number; see :data:`KINK_TOLERANCE`.
        """
        e = s + l
        k = s.size
        nxt = np.concatenate([s[1:], [s[0] + beta]])
        gap = nxt - e
        if np.any(gap <= tol):
            i = int(np.argmin(gap))
            raise ValueError(
                f"segment {i} leaves a gap of length {gap[i]!r} <= {tol:.3g} (segments must be "
                f"separated by a positive gap; touching segments are one segment, not two)"
            )

    @classmethod
    def empty(cls, beta: float) -> "SpinConfig":
        """``n_sigma == 0`` ever: ``k = 0``, ``l_sigma = 0``."""
        return cls(beta)

    @classmethod
    def occupied(cls, beta: float) -> "SpinConfig":
        """``n_sigma == 1`` throughout: ``k = 0``, ``l_sigma = beta``, determinant ``1``."""
        return cls(beta, full=True)

    @classmethod
    def from_segments(cls, beta: float, starts, lengths) -> "SpinConfig":
        """Build from explicit ``(starts, lengths)``; validates the canonical form."""
        return cls(beta, starts, lengths)

    # ------------------------------------------------------------------ basic properties

    @property
    def beta(self) -> float:
        return self._beta

    @property
    def k(self) -> int:
        """Number of kink pairs, i.e. the size of the hybridization determinant."""
        return int(self._starts.size)

    @property
    def is_empty(self) -> bool:
        """``k = 0`` and ``n_sigma == 0``."""
        return self.k == 0 and not self._full

    @property
    def is_full(self) -> bool:
        """``k = 0`` and ``n_sigma == 1``."""
        return self.k == 0 and self._full

    @property
    def starts(self) -> np.ndarray:
        return self._starts.copy()

    @property
    def lengths(self) -> np.ndarray:
        return self._lengths.copy()

    @property
    def total_length(self) -> float:
        """``l_sigma = int_0^beta dtau n_sigma(tau)``, in ``[0, beta]``."""
        if self.k == 0:
            return self._beta if self._full else 0.0
        return float(np.sum(self._lengths))

    @property
    def occupation_at_zero(self) -> bool:
        """``n_sigma(0+)``: whether ``tau = 0`` lies inside a segment.

        Evaluated through :meth:`occupation` rather than by a boundary comparison, because there
        are *two* ways a segment can cover ``0`` and only one of them is a wrap: a segment may
        wind past ``beta``, or it may start exactly at ``0``.  An earlier version tested only
        ``starts[-1] + lengths[-1] > beta`` and therefore reported ``n(0+) = 0`` for the
        configuration ``[(0, 1)]`` -- a segment that plainly contains ``tau = 0``.  Note also that
        a segment *ending* exactly at ``beta`` does not cover ``0+``, which is why this cannot be
        a test on the end time either.
        """
        if self.k == 0:
            return self._full
        return bool(self.occupation(0.0))

    def unwrapped_ends(self) -> np.ndarray:
        """Annihilation times ``e_i = s_i + l_i``, unwrapped so ``e_i - s_i in (0, beta)``.

        Only the last entry may exceed ``beta`` (a segment crossing the imaginary-time
        boundary).  This is the ``e`` array convention C2 feeds to the determinant.
        """
        if self.k == 0:
            return np.zeros(0)
        return self._starts + self._lengths

    def gaps(self) -> np.ndarray:
        """``(start, length)`` pairs for the ``k`` gaps, starts unwrapped and returned mod beta.

        Empty for both ``k = 0`` states, which have no gap (``n == 1``) or one gap covering the
        whole circle (``n == 0``); callers that need the single ``n == 0`` gap use
        :meth:`insertion_intervals`, which handles that case explicitly.
        """
        if self.k == 0:
            return np.zeros((0, 2))
        e = self.unwrapped_ends()
        nxt = np.concatenate([self._starts[1:], [self._starts[0] + self._beta]])
        return np.stack([e % self._beta, nxt - e], axis=1)

    # ------------------------------------------------------------------ geometry

    def occupation(self, t):
        """``n_sigma(t)`` for scalar or array ``t`` (any real; wrapped onto the circle).

        Named ``occupation`` and not ``occupied`` because ``occupied(beta)`` is the *constructor*
        of the ``k = 0, n == 1`` state; the two would collide, and the later definition would
        silently win.  (It did, until this was caught by the D2 probe.)
        """
        t = np.asarray(t, dtype=float)
        if self.k == 0:
            return np.full(t.shape, self._full, dtype=bool)
        rel = np.mod(t[..., None] - self._starts, self._beta)
        return np.any(rel < self._lengths, axis=-1)

    def overlap(self, other: "SpinConfig") -> float:
        """``l_{sigma sigma'} = int_0^beta dtau n_sigma(tau) n_{sigma'}(tau)``.

        Exact interval intersection on the circle: the segments of ``other`` are unrolled by
        shifts ``-2..2`` times ``beta``, which covers every possible overlap because each
        interval is shorter than ``beta``.  ``O(k_sigma k_{sigma'})``, which is the double
        occupancy the interaction ``U n_up n_dn`` needs.
        """
        if self._beta != other._beta:
            raise ValueError("overlap needs both sectors on the same circle (equal beta)")
        if self.k == 0:
            return other.total_length if self._full else 0.0
        if other.k == 0:
            return self.total_length if other._full else 0.0
        a_s, a_e = self._starts, self.unwrapped_ends()
        b_s, b_e = other._starts, other.unwrapped_ends()
        shifts = np.arange(-2, 3, dtype=float) * self._beta
        bs = (b_s[None, :] + shifts[:, None]).ravel()
        be = (b_e[None, :] + shifts[:, None]).ravel()
        lo = np.maximum(a_s[:, None], bs[None, :])
        hi = np.minimum(a_e[:, None], be[None, :])
        return float(np.sum(np.maximum(0.0, hi - lo)))

    # ------------------------------------------------------------------ derived states

    def complement(self) -> "SpinConfig":
        """The state with ``n_sigma -> 1 - n_sigma`` (segments and gaps exchanged).

        An involution that preserves ``k``: a configuration with ``k`` segments has ``k`` gaps
        (spec §5.3, M3).  It is what makes the ``k = 0, n_sigma == 1`` sector reachable -- under
        insertion/removal alone a fully occupied spin has no gap to insert into and no kink pair
        to remove, so it would be an absorbing state.
        """
        if self.k == 0:
            return SpinConfig.occupied(self._beta) if self.is_empty else SpinConfig.empty(self._beta)
        g = self.gaps()
        return SpinConfig(self._beta, g[:, 0], g[:, 1])

    def with_inserted(self, start: float, length: float) -> "SpinConfig":
        """Insert a segment ``[start, start + length)`` lying **strictly inside one gap**.

        Raises ``ValueError`` if the interval is not strictly inside a gap.  Strictness is not
        cosmetic: it is exactly the condition that makes ``k -> k + 1`` and gives the insertion a
        well-defined reverse (remove that segment).  Toggling an interval inside an existing
        *segment* instead creates a new gap and a configuration whose reverse is not "remove a
        uniformly chosen kink pair", so the Metropolis rule of spec §5.2 would not be satisfied.
        See finding F9 in ``docs/P3_stage_report.md``.
        """
        start, length = float(start), float(length)
        if not 0.0 <= start < self._beta:
            raise ValueError(f"insert start {start!r} outside [0, beta)")
        if not 0.0 < length < self._beta:
            raise ValueError(f"insert length {length!r} outside (0, beta)")
        if self.k == 0 and self._full:
            raise ValueError("cannot insert into a fully occupied spin sector (no gap exists)")
        if self.k == 0:
            # The empty circle is ONE gap of length beta whose two ends are *identified*, so the
            # "leave a positive gap on each side" rule collapses to "leave a positive gap": any
            # interval of length < beta is admissible, including one that ends exactly at beta
            # (its complement is then the gap [0, start)).  Demanding a slice of clearance at
            # both ends instead makes P(empty -> C) = 0 for every interval abutting the boundary
            # while P(C -> empty) stays O(1), a one-way flow and a real detailed-balance
            # violation -- caught by the D2 probe, and the reason this branch exists.
            return SpinConfig(self._beta, [start], [length])
        for gs, gl in self.gaps():
            a = float(np.mod(start - gs, self._beta))
            if a > 0.0 and a + length < gl:
                s = np.append(self._starts, start)
                l = np.append(self._lengths, length)
                return SpinConfig(self._beta, s, l)
        raise ValueError(
            f"interval [{start}, {start + length}) is not strictly inside a gap of {self!r}"
        )

    def with_removed(self, index: int) -> "SpinConfig":
        """Remove segment ``index`` (the reverse of inserting exactly that segment)."""
        if not 0 <= index < self.k:
            raise IndexError(f"segment index {index} out of range for k={self.k}")
        keep = np.ones(self.k, dtype=bool)
        keep[index] = False
        return SpinConfig(self._beta, self._starts[keep], self._lengths[keep])

    def kinks(self) -> np.ndarray:
        """The ``2k`` kinks in *unwrapped* order, anchored so ``q[0] = starts[0]``.

        ``q[2i] = start_i`` turns the occupation on, ``q[2i+1] = end_i`` turns it off, and the
        whole list lies in ``[q[0], q[0] + beta)``: ``q[0] in [0, beta)`` and the final wrap gap
        ``q[0] + beta - q[2k-1]`` is the gap that straddles the imaginary-time boundary.  This is
        the representation in which a single-kink move is a single coordinate change, which is
        what :meth:`with_shifted` moves in.
        """
        if self.k == 0:
            return np.zeros(0)
        q = np.empty(2 * self.k)
        q[0::2] = self._starts
        q[1::2] = self.unwrapped_ends()
        return q

    def with_shifted(self, index: int, which: str, delta: float):
        """Shift one kink of segment ``index`` by ``delta``; ``None`` if the result is invalid.

        ``which`` is ``"start"`` or ``"end"``.  The move is performed on the unwrapped kink list
        :meth:`kinks`, which is the only representation in which it is a *single* coordinate
        change: a kink may move across the imaginary-time boundary (the segment it belongs to
        then winds, or stops winding), and re-anchoring by a whole ``beta`` afterwards is a
        relabelling of the same physical configuration, not a translation of it.

        Working on ``(starts, lengths)`` with ``np.mod`` instead is *wrong* and was the first
        version of this method: for ``which == "start"`` the end is supposed to be fixed, so
        wrapping the start by hand silently adds the interval ``[beta + delta, beta)`` to the
        occupation -- a different configuration with a different ``k``.

        Returns ``None`` rather than clamping whenever the move would cross a neighbouring kink,
        empty a segment, or close a gap.  Validity is then a property of the *pair* and is
        symmetric under ``delta -> -delta``, which is exactly what makes the shift acceptance
        (5.6) ``min(1, w'/w)``.
        """
        if not 0 <= index < self.k:
            raise IndexError(f"segment index {index} out of range for k={self.k}")
        if which not in ("start", "end"):
            raise ValueError(f"which must be 'start' or 'end', got {which!r}")
        q = self.kinks().copy()
        turn_on = np.zeros(2 * self.k, dtype=bool)
        turn_on[0::2] = True
        q[2 * index + (0 if which == "start" else 1)] += float(delta)

        # Re-read the kinks in increasing order *on the circle*, carrying each one's turn-on /
        # turn-off label with it.  This is the step that a naive re-anchoring gets wrong: the
        # shifted kink may cross the imaginary-time boundary, which permutes the labels, and
        # validating before the permutation would test the wrong inequality.
        pos = np.mod(q, self._beta)
        order = np.argsort(pos, kind="stable")
        pos, turn_on = pos[order], turn_on[order]
        # The kinks are a *cyclic* sequence, so the separations to test are the 2k consecutive
        # distances around the circle -- which includes the wrap gap ``pos[0] + beta - pos[-1]``
        # that a bare ``np.diff(pos)`` does not see.  Adjacent kinks alternate on/off, so testing
        # all 2k of them covers every segment length and every gap length in one statement: a
        # kink colliding with its neighbour *and* a segment grown across the boundary until its
        # two ends meet are the same condition, caught in the same place.
        #
        # The tolerance is ``KINK_TOLERANCE`` rather than ``0.0`` because on a lattice these
        # collisions are exact only when ``h`` is a binary fraction -- see the constant for the
        # measured residuals.  Omitting the wrap term lets a segment reach length
        # ``beta - 1.8e-15``, which is *not* the ``k = 0, full`` state convention C1 requires and
        # whose determinant is ``Delta(+beta) = -Delta(0+) > 0``: a wrong configuration with a
        # positive weight, hence accepted silently rather than aborting on the sign check.
        separations = np.diff(np.concatenate([pos, [pos[0] + self._beta]]))
        if np.any(separations <= self._beta * KINK_TOLERANCE):
            return None                      # two kinks collided, or a segment was emptied
        if np.any(turn_on[1:] == turn_on[:-1]):
            return None                      # a kink hopped over its neighbour: the labels are no
                                             # longer a cyclic rotation, so this is not a
                                             # single-kink move
        if not turn_on[0]:
            # Sorted from a turn-off kink: the first segment ends there and wraps, so rotate the
            # list by one before pairing.
            pos = np.concatenate([pos[1:], [pos[0] + self._beta]])
        starts, ends = pos[0::2], pos[1::2]
        if np.any(starts >= self._beta) or np.any(starts < 0.0):
            return None
        try:
            return SpinConfig(self._beta, starts, ends - starts)
        except ValueError:
            return None

    # ------------------------------------------------------------------ dunder

    def __eq__(self, other) -> bool:
        if not isinstance(other, SpinConfig):
            return NotImplemented
        if self._beta != other._beta or self._full != other._full or self.k != other.k:
            return False
        return bool(
            np.array_equal(self._starts, other._starts)
            and np.array_equal(self._lengths, other._lengths)
        )

    def __hash__(self) -> int:
        return hash((self._beta, self._full, self._starts.tobytes(), self._lengths.tobytes()))

    def __repr__(self) -> str:
        if self.k == 0:
            return f"SpinConfig(beta={self._beta!r}, n=={1 if self._full else 0})"
        pairs = ", ".join(f"({a:.6g}, {b:.6g})" for a, b in zip(self._starts, self._lengths))
        return f"SpinConfig(beta={self._beta!r}, k={self.k}, [{pairs}])"


class Configuration:
    """A full configuration: one :class:`SpinConfig` per spin, on a common circle.

    The interaction couples the two sectors only through ``l_{up dn}`` (spec §3.3), so the two
    sectors are stored separately and every move touches exactly one of them.
    """

    __slots__ = ("_beta", "_up", "_dn")

    def __init__(self, beta: float, up: SpinConfig, dn: SpinConfig):
        if up.beta != beta or dn.beta != beta:
            raise ValueError("both spin sectors must live on the same circle as the configuration")
        self._beta, self._up, self._dn = float(beta), up, dn

    @classmethod
    def empty(cls, beta: float) -> "Configuration":
        """The cold start: ``n_up = n_dn = 0``, ``k = 0`` both spins."""
        return cls(beta, SpinConfig.empty(beta), SpinConfig.empty(beta))

    @property
    def beta(self) -> float:
        return self._beta

    def spin(self, name: str) -> SpinConfig:
        if name == "up":
            return self._up
        if name == "dn":
            return self._dn
        raise ValueError(f"unknown spin label {name!r}; expected one of {SPINS}")

    def with_spin(self, name: str, value: SpinConfig) -> "Configuration":
        """Replace one spin sector, leaving the other untouched."""
        if name == "up":
            return Configuration(self._beta, value, self._dn)
        if name == "dn":
            return Configuration(self._beta, self._up, value)
        raise ValueError(f"unknown spin label {name!r}; expected one of {SPINS}")

    @property
    def orders(self) -> tuple:
        """``(k_up, k_dn)``."""
        return (self._up.k, self._dn.k)

    def lengths(self) -> tuple:
        """``(l_up, l_dn)``."""
        return (self._up.total_length, self._dn.total_length)

    def double_occupation_length(self) -> float:
        """``l_{up dn} = int_0^beta dtau n_up(tau) n_dn(tau)``."""
        return self._up.overlap(self._dn)

    def single_occupation_length(self) -> float:
        """``l_single = int_0^beta dtau [n_up(tau) XOR n_dn(tau)]`` -- the local-moment time.

        This is what ``M_loc^2 = <l_single>/beta`` is measured from, and it is computed the
        *well-conditioned* way: the circle is cut at every segment end of either spin, so on each
        resulting interval both occupations are constant and the integral is a sum of **positive**
        interval widths.  No quantity of order ``beta`` is ever subtracted from another, so the
        result keeps full relative precision however small it is.

        The algebraically equal alternative, ``l_up + l_dn - 2 l_{up dn}``, is what ``M_loc^2``
        used to be measured as.  It is a difference of ``O(beta)`` terms, so once the true value
        drops below the round-off floor of those terms it returns ``0.0`` outright -- measured in
        ``tests/test_p4_observables.py`` at ``beta * eps_d = 40``, where the difference form gives
        exactly ``0.0`` and the true ``l_single/beta`` is ``8.5e-18``.  Hence this method, and
        hence AGENTS.md's rule that moments are taken from the better-conditioned form.
        """
        up, dn = self._up, self._dn
        if up.k == 0 and dn.k == 0:
            # Both sectors are uniformly empty or uniformly full, so exactly one of them is
            # occupied either everywhere or nowhere -- and there is no interior cut to make.
            return self._beta if up.is_full != dn.is_full else 0.0
        cuts = [0.0]
        for spin in (up, dn):
            if spin.k:
                cuts.extend(np.mod(spin.starts, self._beta).tolist())
                cuts.extend(np.mod(spin.unwrapped_ends(), self._beta).tolist())
        edges = np.unique(np.mod(np.asarray(cuts, dtype=float), self._beta))
        total = 0.0
        n = edges.size
        for i in range(n):
            lo = float(edges[i])
            hi = float(edges[(i + 1) % n]) + (self._beta if i == n - 1 else 0.0)
            if hi <= lo:
                continue
            if bool(up.occupation(0.5 * (lo + hi))) != bool(dn.occupation(0.5 * (lo + hi))):
                total += hi - lo
        return total

    def __eq__(self, other) -> bool:
        if not isinstance(other, Configuration):
            return NotImplemented
        return self._beta == other._beta and self._up == other._up and self._dn == other._dn

    def __hash__(self) -> int:
        return hash((self._beta, self._up, self._dn))

    def __repr__(self) -> str:
        return f"Configuration(beta={self._beta!r}, up={self._up!r}, dn={self._dn!r})"
