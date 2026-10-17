"""P3 geometry: ``segments.py`` against an independent bit-string representation.

``src/segments.py`` stores a spin sector as ``(start, length)`` pairs with a canonical
"every gap strictly positive" rule.  ``tools/p3_reference.py`` stores the same object as a bit
string over the lattice sites and derives its runs directly.  Neither imports the other, so a
disagreement here is a real defect in one of them rather than a shared assumption.

Everything runs on ``beta = n_tau`` (so ``h = 1``), which makes the lattice times exact integers
and lets every comparison be made with ``==`` on integers rather than with a tolerance.  That is
deliberate: ``h = 1`` removes floating-point geometry as an explanation for any failure.
"""

from __future__ import annotations

import itertools

import numpy as np
import pytest

import p3_reference as ref
from segments import KINK_TOLERANCE, Configuration, SpinConfig

BETA = 8.0
N_TAU = 8
ALL = ref.all_bits(N_TAU)


def _round_trip(bits) -> tuple:
    """``bits -> segments -> bits``.

    The ``full`` flag has to be carried by hand: a segment list cannot distinguish the empty
    circle from the fully occupied one (convention C1 gives both ``k = 0`` and no segments), and
    the round trip is otherwise lossy for exactly the all-ones string.
    """
    return ref.bits_of_segments(
        *ref.segments_of_bits(bits, BETA, N_TAU), BETA, N_TAU, full=all(bits)
    )


def _bits(sp: SpinConfig) -> tuple:
    """The reference bit string of a ``SpinConfig``, including the ``k = 0`` sectors."""
    return ref.bits_of_segments(sp.starts, sp.unwrapped_ends(), BETA, N_TAU, full=sp.is_full)


def _spin(state: int) -> SpinConfig:
    bits = ref.bits_of(state, N_TAU)
    # The fully occupied string is the trap: ``runs_of_ones`` reports it as ``[(0, n)]`` (one
    # maximal run, walked once round the circle), *not* as ``[]``, so ``segments_of_bits`` would
    # return a single segment ``[0, beta)``.  Building that raises, because convention C1 forbids
    # length ``beta``: ``n == 1`` throughout is ``k = 0``.
    if all(bits):
        return SpinConfig.occupied(BETA)
    starts, ends = ref.segments_of_bits(bits, BETA, N_TAU)
    if starts.size == 0:
        return SpinConfig.empty(BETA)
    return SpinConfig(BETA, starts, ends - starts)


# ---------------------------------------------------------------------------- representation


def test_bits_round_trip_whole_space():
    """``bits -> SpinConfig -> bits`` is the identity on all ``2^n`` configurations."""
    for state, bits in ALL:
        assert _round_trip(bits) == bits
        sp = _spin(state)
        assert sp.beta == BETA
        assert sp.occupation_at_zero == bool(bits[0]), f"n(0+) wrong at {bits}"
        assert _bits(sp) == bits, (bits, sp)


def test_orders_and_lengths_match_bits():
    """``k_sigma``, ``l_sigma`` and ``l_up_dn`` agree with direct counting on the bit strings."""
    for state, bits in ALL:
        sp = _spin(state)
        assert sp.k == ref.order(bits), (bits, sp)
        assert sp.total_length == pytest.approx(sum(r for _, r in ref.runs_of_ones(bits)))
        assert np.array_equal(sp.occupation(np.arange(N_TAU, dtype=float)), np.array(bits, bool))


def test_overlap_matches_bit_counting():
    """``l_{up dn}`` from the circular interval intersection equals the dot product of bits."""
    for sa, ba in ALL:
        for sb, bb in ALL:
            a, b = _spin(sa), _spin(sb)
            expected = float(np.dot(np.asarray(ba), np.asarray(bb)))
            assert a.overlap(b) == pytest.approx(expected, abs=1e-12), (ba, bb)


def test_empty_and_full_are_k_zero_not_wrapped_segments():
    """Convention C1: ``n == 1`` throughout is ``k = 0``, never a segment of length ``beta``."""
    empty, full = SpinConfig.empty(BETA), SpinConfig.occupied(BETA)
    assert (empty.k, empty.total_length, empty.is_empty) == (0, 0.0, True)
    assert (full.k, full.total_length, full.is_full) == (0, BETA, True)
    assert full.unwrapped_ends().size == 0
    assert not empty.occupation_at_zero and full.occupation_at_zero


def test_touching_segments_are_rejected():
    """The canonical form is a bijection: two touching segments is one segment, not a state."""
    with pytest.raises(ValueError, match="gap"):
        SpinConfig(BETA, [0.0, 2.0], [2.0, 2.0])
    with pytest.raises(ValueError, match="gap"):
        SpinConfig(BETA, [0.0, 5.0], [5.0, 3.0])   # the second winds onto the first


# ---------------------------------------------------------------------------- complement


def test_complement_is_an_involution_that_inverts_the_bits():
    """M3 exchanges segments and gaps; it must invert every bit and preserve ``k``."""
    for state, bits in ALL:
        sp = _spin(state)
        comp = sp.complement()
        assert comp.k == sp.k or (sp.k == 0), (bits, sp, comp)
        inverted = tuple(1 - b for b in bits)
        assert _round_trip(inverted) == _bits(comp), (bits, comp)
        assert comp.complement() == sp, (bits, sp, comp)
    assert SpinConfig.empty(BETA).complement() == SpinConfig.occupied(BETA)
    assert SpinConfig.occupied(BETA).complement() == SpinConfig.empty(BETA)


# ---------------------------------------------------------------------------- insertion


def _interval_bits(start: float, length: float) -> tuple:
    """The lattice sites covered by ``[start, start + length)``, **wrapped onto the circle**.

    The wrap is the whole point of the helper and the first version of it omitted it: with
    ``_interval_bits(2, 7)`` on ``n_tau = 8`` a non-wrapping reading marks only the six sites
    ``2..7``, silently describing a six-site interval while claiming length seven, whereas the
    inserted segment ``[2, 9)`` also covers site ``0``.  An off-by-one at the imaginary-time
    boundary is exactly the kind of error this test exists to catch, so it must not be built into
    the reference.
    """
    return tuple(
        int(any(start <= i + k * N_TAU < start + length for k in (0, 1))) for i in range(N_TAU)
    )


def test_with_inserted_agrees_with_the_bit_string_rule():
    """``with_inserted`` succeeds exactly when the result is the source plus one new run.

    The reference criterion is stated on the bit strings: the new occupancy must be the bitwise OR
    of the source and the proposed interval, and the number of maximal runs -- counted with
    convention C1, so the fully occupied circle has *zero* runs, not one -- must increase by
    exactly one.  This is the check that caught the ``k = 0`` boundary error, where an interval
    abutting the imaginary-time boundary was refused even though its complement is a well-formed
    gap.
    """
    n_ok = n_bad = 0
    for state, bits in ALL:
        sp = _spin(state)
        src = np.asarray(bits)
        for a in range(N_TAU):
            for m in range(1, N_TAU):
                target = tuple(src | np.asarray(_interval_bits(a, m)))
                want = ref.order(target) == ref.order(bits) + 1
                try:
                    got_sp = sp.with_inserted(float(a), float(m))
                except ValueError:
                    got = False
                else:
                    got = True
                    assert _bits(got_sp) == target, (bits, a, m, got_sp)
                assert got == want, (
                    f"insert ({a}, {m}) into {bits}: implementation says {got}, "
                    f"bit-string rule says {want}"
                )
                n_ok += want
                n_bad += not want
    assert n_ok > 0 and n_bad > 0, "the case mix must exercise both outcomes"


def test_with_inserted_is_the_inverse_of_with_removed():
    """The insertion's reverse is exactly the uniform removal of the segment it added."""
    for state, bits in ALL:
        sp = _spin(state)
        for a in range(N_TAU):
            for m in range(1, N_TAU):
                try:
                    new = sp.with_inserted(float(a), float(m))
                except ValueError:
                    continue
                # the added segment is the one starting at `a`
                i = int(np.where(np.isclose(new.starts, float(a)))[0][0])
                assert new.with_removed(i) == sp


# ---------------------------------------------------------------------------- shift


def test_shift_is_exactly_reversible():
    """A valid single-kink shift must be undone by the opposite shift of the same kink.

    The reverse step exists, but **not necessarily at the same index**: shifting a kink can move it
    past a neighbour in the sorted order, and ``SpinConfig`` labels segments by sorted start, so
    the segment that was ``i`` may be ``j != i`` afterwards.  What the Metropolis rule needs is
    only that the reverse is *available*: the proposal density is uniform over ``(i, which,
    delta)`` with ``k`` unchanged by a shift, so ``q(C -> C') = q(C' -> C)`` for the matching pair
    and the acceptance is ``min(1, w'/w)`` (5.6).  Requiring ``-delta`` at the *same* index is a
    stronger statement than detailed balance, and false.
    """
    deltas = np.arange(-4, 5, dtype=float)
    for state, bits in ALL:
        sp = _spin(state)
        if sp.k == 0:
            continue
        for i in range(sp.k):
            for which in ("start", "end"):
                for d in deltas:
                    dest = sp.with_shifted(i, which, d)
                    if dest is None:
                        # an invalid proposal carries no reverse step; nothing to check here
                        continue
                    assert dest.k == sp.k, (bits, i, which, d, dest)
                    revs = [dest.with_shifted(j, which, -d) for j in range(dest.k)]
                    assert sp in revs, (
                        f"shift {(i, which, d)} of {bits} was accepted ({dest}) but no reverse "
                        f"step returns to it: {revs}"
                    )


def test_shift_crosses_the_imaginary_time_boundary_correctly():
    """A kink moved past ``beta`` must move the kink, not add occupation.

    Regression for the first version of ``with_shifted``, which applied ``np.mod`` to the start
    and left the *end* fixed; wrapping the start by hand then silently appended the interval
    ``[beta + delta, beta)`` to the occupation, giving a configuration with a different ``k``.
    """
    beta = 4.0
    sp = SpinConfig(beta, [1.0], [1.0])            # occupies [1, 2)
    moved = sp.with_shifted(0, "start", -1.5)      # start -> -0.5, i.e. 3.5 on the circle
    assert moved is not None
    assert moved.k == 1
    assert moved.total_length == pytest.approx(2.5), "the end must stay put: [3.5, 6) on the circle"
    assert moved.unwrapped_ends()[0] % beta == pytest.approx(2.0), "the end kink must not move"
    assert moved.occupation_at_zero is True
    # On the circle the segment is [3.5, 6): it covers [3.5, 4) and [0, 2), so sampling at the
    # integer sites 0..3 gives 1, 1, 0, 0 -- one run starting at site 0, of length 2.  (An earlier
    # version of this test asserted [(3, 2)] by mis-adding a period to the sampled times.)
    assert ref.runs_of_ones(tuple(int(moved.occupation(float(t))) for t in range(4))) == [(0, 2)]


# -------------------------------------- shift at a slice width that is not binary-exact


#: ``beta = 6`` on 40 slices gives ``h = 0.15``, which is not exactly representable in binary.
#: Every other configuration in this file, and every exact test in the P3 suite, sits on
#: ``h in {1.0, 0.5, 0.25}`` -- powers of two, where the lattice arithmetic in
#: :meth:`SpinConfig.with_shifted` happens to be exact.  That is the whole reason the defect these
#: two tests pin stayed invisible through P3 (finding F-P4b).
AWKWARD_BETA = 6.0
AWKWARD_N_TAU = 40

#: The bound these tests assert against, written out here rather than imported so that the
#: assertions and the implementation cannot be zeroed together.  Setting ``segments.KINK_TOLERANCE``
#: to ``0.0`` restores the pre-fix strict comparisons exactly; with this literal the tests still
#: demand the property, and all three of them fail -- which is what makes them regressions rather
#: than descriptions.  ``test_the_tolerance_the_tests_assume_is_the_one_the_module_uses`` pins the
#: two to the same number.
DEGENERATE = 1e-12


def test_the_tolerance_the_tests_assume_is_the_one_the_module_uses():
    """The bound asserted below is the bound the module enforces; neither may drift alone."""
    assert KINK_TOLERANCE == DEGENERATE


def test_shift_onto_a_neighbour_is_rejected_at_an_awkward_slice_width():
    """A shift that lands a kink *exactly* on its neighbour must be rejected, not accepted.

    Finding F-P4b.  ``with_shifted`` rejects a collision with ``np.diff(pos) <= 0.0``.  That is the
    correct test in exact arithmetic: on a lattice every kink is a multiple of ``h`` and every
    shift is a multiple of ``h``, so a shift that lands on a neighbour lands on it *exactly* and
    the guard fires.  In binary floating point that is true only when ``h`` is a power of two.

    At ``beta = 6``, ``n_tau = 40`` (``h = 0.15``) the segment ``[5.1, 10.8)`` shifted by one
    lattice step runs its end kink into its own start: ``mod(5.1, 6)`` and ``mod(11.1, 6)`` are
    the same real number, but they differ by ``1.78e-15`` (8 ulp) as floats.  The guard does not
    fire, a segment of length ``1.78e-15`` is returned, and that is not a state of the model: its
    determinant element is ``Delta(0-) < 0``, so it reached ``local_weight`` and aborted the
    sampler on a negative weight (seed 909, ``beta = 6``, ``n_tau = 40``).

    Both directions of the collision are pinned.  They are the same physical event -- the two
    kinks of a segment meeting -- but they arrive through different branches of ``with_shifted``
    and, before the fix, produced different residuals (``1.78e-15`` and ``8.88e-16``).
    """
    beta, n_tau = AWKWARD_BETA, AWKWARD_N_TAU
    h = beta / n_tau
    sp = SpinConfig(beta, [34 * h], [38 * h])      # [5.1, 10.8) = [5.1, 6) + [0, 4.8)
    assert sp.total_length == pytest.approx(5.7)

    assert sp.with_shifted(0, "end", 2 * h) is None, (
        "the end kink was shifted onto the start kink and accepted; the floating-point residual "
        f"{np.mod(38 * h + 2 * h, beta) - np.mod(34 * h, beta):.3e} slipped past the <= 0.0 guard"
    )
    assert sp.with_shifted(0, "start", -2 * h) is None, (
        "the start kink was shifted onto the end kink and accepted"
    )

    # The lattice steps either side of the collision must still be accepted, or the tolerance is
    # eating real moves instead of only the degenerate one.
    longer = sp.with_shifted(0, "end", h)
    assert longer is not None and longer.total_length == pytest.approx(5.85)
    shorter = sp.with_shifted(0, "start", h)
    assert shorter is not None and shorter.total_length == pytest.approx(5.55)


def test_shift_growing_a_segment_across_the_wrap_is_rejected():
    """A segment grown until its two ends meet must be rejected, not returned at length ``~beta``.

    The second half of finding F-P4b, and the more dangerous half.  ``with_shifted`` validates with
    ``np.diff(pos)`` over the 2k kinks *inside* ``[0, beta)``, which does not contain the wrap gap
    ``pos[0] + beta - pos[-1]``.  So a segment that grows across the boundary until its ends meet
    is not caught by a kink-collision test at all: its two kinks stay a whole ``beta`` apart.

    What comes out is a ``k = 1`` segment of length ``beta - 1.8e-15``.  Convention C1 requires the
    ``k = 0, full`` state there, with determinant ``1``; this configuration instead carries the
    ``1 x 1`` determinant ``Delta(+beta) = -Delta(0+) > 0``.  The weight is therefore **positive**,
    so unlike the ``Delta(0-) < 0`` case above this one is *accepted silently* -- no sign check
    fires, and the chain samples a state that is not in the model.

    At ``h = 1.0`` the constructor catches it, because the length is exactly ``beta`` and
    ``SpinConfig`` requires ``l < beta``.  At ``h = 0.15`` the length undershoots by 8 ulp and
    slips through, the same floating-point residual as the collision case.
    """
    beta, n_tau = AWKWARD_BETA, AWKWARD_N_TAU
    h = beta / n_tau
    sp = SpinConfig(beta, [0.0], [31 * h])          # [0, 4.65)
    grown = sp.with_shifted(0, "end", 9 * h)        # end kink -> beta, i.e. onto its own start
    assert grown is None, (
        f"a segment grown to the full circle was accepted as {grown!r}; its length "
        f"{float(grown.lengths[0]):.17g} exceeds the C1 bound and its determinant has the wrong "
        f"sign"
    )
    # One lattice step short of the wrap must still be a valid, non-degenerate segment.
    almost = sp.with_shifted(0, "end", 8 * h)
    assert almost is not None and almost.total_length == pytest.approx(5.85)
    assert float(almost.gaps()[:, 1].min()) == pytest.approx(0.15)


def test_length_and_gap_bounds_are_enforced_up_to_the_kink_tolerance():
    """The canonical form is enforced against ``KINK_TOLERANCE``, and nothing wider.

    The third site of finding F-P4b is the constructor itself.  ``with_inserted`` admits an
    interval on the float comparison ``a + length < gl``, which at an awkward slice width is
    satisfied by a residual when the interval in fact abuts the gap boundary -- so insertions can
    produce a *touching* pair, and the chain was observed (seed 909) to accept
    ``dn = [(0.6, 0.45), (3.45, 1.5), (4.95, 0.3)]`` with two segments meeting to within
    ``8.9e-16``.  Fixing that in ``with_inserted`` would leave the same hole open in every other
    construction path, so the bounds live in ``SpinConfig`` where the canonical form is defined.

    The control at the end is what stops this being a test that passes by rejecting everything.
    """
    beta = AWKWARD_BETA
    tol = beta * DEGENERATE

    with pytest.raises(ValueError):
        SpinConfig(beta, [1.0], [0.5 * tol])              # a length indistinguishable from 0
    with pytest.raises(ValueError):
        SpinConfig(beta, [1.0], [beta - 0.5 * tol])       # indistinguishable from beta: C1's k=0
    with pytest.raises(ValueError):
        SpinConfig(beta, [1.0, 2.0 + 0.5 * tol], [1.0, 1.0])   # a gap indistinguishable from 0
    # ... and one tolerance clear of each bound must still construct.
    thin = SpinConfig(beta, [1.0], [10.0 * tol])
    assert thin.k == 1 and thin.gaps()[:, 1].min() == pytest.approx(beta - 10.0 * tol)
    assert SpinConfig(beta, [1.0, 2.0 + 10.0 * tol], [1.0, 1.0]).k == 2


def test_no_insertion_at_an_awkward_slice_width_is_degenerate():
    """``with_inserted`` must not create a segment or gap below the tolerance either.

    Enumerates every ``(position, length)`` pair the production insertion move can draw -- all
    ``n_tau (n_tau - 1)`` of them, on the awkward lattice -- against several sectors, including a
    ``k = 3`` one with the same shape the failing chain reached.  A pair the geometry refuses
    raises ``ValueError`` and is counted as the self-loop the sampler takes; every pair it accepts
    must land on a configuration whose lengths and gaps are all above the tolerance.

    Both counters are asserted non-zero, so neither "reject everything" nor "accept everything"
    can pass.
    """
    beta, n_tau = AWKWARD_BETA, AWKWARD_N_TAU
    h = beta / n_tau
    tol = beta * DEGENERATE
    sectors = [
        SpinConfig(beta, [0.0], [20 * h]),                        # k = 1
        SpinConfig(beta, [4 * h, 20 * h], [3 * h, 5 * h]),       # k = 2
        SpinConfig(beta, [6 * h, 20 * h, 30 * h], [3 * h, 5 * h, 4 * h]),   # k = 3
    ]
    accepted = rejected = 0
    for sector in sectors:
        for a in range(n_tau):
            for m in range(1, n_tau):
                try:
                    dest = sector.with_inserted(a * h, m * h)
                except ValueError:
                    rejected += 1
                    continue
                accepted += 1
                assert float(dest.lengths.min()) > tol, (
                    f"degenerate segment from inserting (a={a}, m={m}) into {sector!r}: {dest!r}"
                )
                assert float(dest.gaps()[:, 1].min()) > tol, (
                    f"degenerate gap from inserting (a={a}, m={m}) into {sector!r}: {dest!r}"
                )
    assert accepted > 0 and rejected > 0, (accepted, rejected)


def test_no_shift_at_an_awkward_slice_width_is_degenerate():
    """The guard must hold for every kink and every shift, not only for the case the sampler hit.

    Sweeps every ``k = 1`` configuration on the awkward lattice against every shift value the
    production move draws, and requires every accepted result to have all of its segment lengths
    and all of its gaps strictly above :data:`segments.KINK_TOLERANCE` (times ``beta``).  A fix
    that special-cased one ``(index, which, delta)`` would pass the test above and fail here.

    Both counters are asserted non-zero so that the test cannot pass by rejecting everything.
    """
    beta, n_tau = AWKWARD_BETA, AWKWARD_N_TAU
    h = beta / n_tau
    tol = beta * DEGENERATE
    amplitude_steps = 13                            # round(2.0 / h), the production amplitude
    accepted = rejected = 0
    for a in range(n_tau):
        for m in range(1, n_tau):
            sp = SpinConfig(beta, [a * h], [m * h])
            for which in ("start", "end"):
                for d in range(-amplitude_steps, amplitude_steps + 1):
                    dest = sp.with_shifted(0, which, d * h)
                    if dest is None:
                        rejected += 1
                        continue
                    accepted += 1
                    assert float(dest.lengths.min()) > tol, (
                        f"degenerate segment: {dest!r} from (a={a}, m={m}, which={which}, "
                        f"d={d})"
                    )
                    gap_lengths = dest.gaps()[:, 1]
                    assert float(gap_lengths.min()) > tol, (
                        f"degenerate gap: {dest!r} from (a={a}, m={m}, which={which}, d={d})"
                    )
    assert accepted > 0 and rejected > 0, (accepted, rejected)


# ---------------------------------------------------------------------------- configuration


def test_configuration_couples_only_through_the_overlap():
    """``Configuration`` stores the sectors separately and the interaction only via ``l_up_dn``."""
    up = _spin(0b10100000)                          # two segments, sites 0 and 2
    dn = _spin(0b10000001)                          # wraps: sites 7 and 0
    cfg = Configuration(BETA, up, dn)
    assert cfg.orders == (up.k, dn.k)
    assert cfg.lengths() == (up.total_length, dn.total_length)
    assert cfg.double_occupation_length() == pytest.approx(up.overlap(dn))
    assert cfg.with_spin("up", SpinConfig.empty(BETA)).spin("dn") == dn
