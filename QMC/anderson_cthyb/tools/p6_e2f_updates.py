"""P6-C / E2-F, Task 2 -- the alternative update strategy: ``SplitMergeMove`` (M4).

Why this move
-------------
Task 1 measured the bottleneck rather than guessing it.  Two facts, both from enumeration and
both reproducible from ``results/p6_e2f_instrument.json``:

1. From the ``full`` sector (``k = 0``, ``n_sigma == 1``) ``InsertRemoveMove`` has **invalid mass
   exactly 1** and ``ShiftMove`` has **invalid mass exactly 1**.  Neither can even propose a
   change: a fully occupied spin has no gap to insert into and no kink to shift.  Measured, they
   waste 100 % of their attempts there.
2. The only moves that act on ``full`` are the complements, and the single-spin complement's
   acceptance out of ``full`` is, from ``w_loc = exp(6 (l_up + l_dn) - 6 l_up_dn)``,

       ``A = exp(-6 (beta - l_other))``  --  ``1`` only when the *other* spin is full.

   At the production point that is ``e^{-32}`` on average.  So the chain enters ``full`` for free
   (the reverse complement is accepted with probability 1) and leaves it essentially only when
   both spins happen to be full at once.

So the move set has **no move that changes the expansion order starting from ``full``**.  M4 is
exactly that move, and it is not an invention: it is ``InsertRemoveMove`` conjugated by the
complement involution.

Construction
------------
``SpinConfig.complement()`` exchanges segments and gaps and preserves ``k``.  Therefore

* inserting a *segment* strictly inside a **gap** of ``complement(C)`` is the same operation as
  inserting a **gap** strictly inside a *segment* of ``C``, and
* removing a *segment* uniformly from ``complement(C)`` is filling one **gap** of ``C``.

So, with ``K`` the complement involution:

    split(C; s, l) = K( K(C).with_inserted(s, l) )      k -> k + 1
    merge(C; j)    = K( K(C).with_removed(j) )          k -> k - 1

``full`` is the case that motivates the move: ``K(full) = empty``, and the empty circle *does*
have an insertion site, so ``full`` gains an ``O(1)`` exit -- carving an interval out of the full
occupation -- where before it had only ``e^{-32}``.  ``empty`` becomes entirely void under M4,
which is harmless because M1 already drains it.

Proposal probabilities
----------------------
The conjugation makes the densities mirror M1's term for term, which is why they are not
re-derived from scratch here:

* **split** -- draw a position with density ``1/beta`` (:meth:`Grid.log_position_density`) and a
  gap length from ``p_l``; the destination has ``k + 1`` segments, so the reverse merge picks one
  of ``k + 1`` gaps uniformly::

      log_q_forward = log(1/2) + log(1/beta) + log p_l(l)
      log_q_reverse = log(1/2) - log(k + 1)

* **merge** -- pick one of the ``k`` gaps uniformly; the reverse split must recreate that gap
  exactly::

      log_q_forward = log(1/2) - log(k)
      log_q_reverse = log(1/2) + log(1/beta) + log p_l(g)

The two branches carry the same ``BRANCH = 1/2`` factor as M1, so it cancels in every acceptance
ratio -- but it is kept explicit because the D2 transition matrix needs it.

This file is new code only.  ``src/`` is frozen by the P6 constraints and is not touched;
``SplitMergeMove`` is a drop-in for the ``Move`` interface (``name``, ``transitions``, ``step``)
and ``SplitMergeSampler`` subclasses ``Sampler`` the same way ``tools/p6_e2_run.py``'s arm C does.
"""

from __future__ import annotations

import numpy as np

from sampler import _STREAMS, M3_CHOICES, Sampler
from segments import SPINS
from updates import InsertRemoveMove, Step

__all__ = ["SplitMergeMove", "SplitMergeSampler"]

#: Substreams M4 adds.  Taken as the *next* children of the same root ``SeedSequence`` that
#: ``Sampler.__init__`` spawned :data:`_STREAMS` from.
_EXTRA_STREAMS = ("m4_up", "m4_dn")


class SplitMergeMove:
    """M4: insert a gap strictly inside a segment, or fill one of the gaps uniformly.

    The segment/gap dual of :class:`~updates.InsertRemoveMove`, obtained by conjugating it with
    :meth:`~segments.SpinConfig.complement`.  Its only hard requirement is that the *interval* be
    strictly inside a segment (leaving at least one lattice slice of segment on each side), which
    is the exact dual of M1's strict-inside-a-gap rule and for the same reason: it is what gives
    the split a well-defined reverse.
    """

    name = "split_merge"

    #: Same convention as ``InsertRemoveMove.BRANCH``; named rather than inlined so the D2
    #: transition-matrix test can see the branch mass it is enumerating.
    BRANCH = 0.5

    def __init__(self, grid, lengths):
        self.grid, self.lengths = grid, lengths
        # The insertion geometry is M1's, applied to the complemented sector.  Reusing the object
        # rather than re-deriving the enumeration keeps the two moves provably in step: if the
        # strict-inside-a-gap rule ever changes, M4 changes with it.
        self._m1 = InsertRemoveMove(grid, lengths)

    def _split_proposals(self, sector):
        """``(start, length)`` pairs for a gap strictly inside one segment of ``sector``.

        Empty for ``empty`` (no segment to carve) and complete for ``full`` (the whole circle is
        one segment, so every lattice interval is admissible).
        """
        return self._m1._insert_proposals(sector.complement())

    def transitions(self, config, spin):
        """``(valid_steps, invalid_mass)`` -- same contract as :class:`~updates.InsertRemoveMove`.

        Exact only on a lattice, where the proposal space is finite, exactly as for M1.
        """
        if not self.grid.is_lattice:
            raise ValueError("exact enumeration of splits requires a lattice grid")
        sector = config.spin(spin)
        k = sector.k
        inner = sector.complement()
        total = self.grid.n_tau * (self.grid.n_tau - 1)
        log_branch = np.log(self.BRANCH)
        valid, invalid = [], 0.0

        # ---- split branch (probability BRANCH): a gap inside a segment
        props = self._split_proposals(sector)
        for s, l in props:
            dest = inner.with_inserted(s, l).complement()
            valid.append(
                Step(
                    spin=spin,
                    kind="split",
                    config=config.with_spin(spin, dest),
                    log_q_forward=log_branch + self.grid.log_position_density()
                    + self.lengths.log_pdf(l),
                    # the destination has k + 1 segments, hence k + 1 gaps, and merge picks one
                    log_q_reverse=log_branch - np.log(k + 1),
                )
            )
        invalid += self.BRANCH * (total - len(props)) / total

        # ---- merge branch (probability BRANCH); void when k = 0 (no gap to fill)
        if k:
            for j in range(k):
                g = float(inner.lengths[j])
                dest = inner.with_removed(j).complement()
                valid.append(
                    Step(
                        spin=spin,
                        kind="merge",
                        config=config.with_spin(spin, dest),
                        log_q_forward=log_branch - np.log(k),
                        log_q_reverse=log_branch + self.grid.log_position_density()
                        + self.lengths.log_pdf(g),
                    )
                )
        else:
            invalid += self.BRANCH
        return valid, invalid

    def step(self, config, spin: str, rng) -> Step:
        """Sample one split-or-merge proposal (the production path)."""
        sector = config.spin(spin)
        k = sector.k
        inner = sector.complement()
        log_branch = np.log(self.BRANCH)
        if float(rng.random()) < self.BRANCH:
            s = self.grid.sample_position(rng)
            l = self.lengths.sample(rng)
            try:
                dest = inner.with_inserted(s, l).complement()
            except ValueError:
                return Step(spin, "split", config, 0.0, 0.0, valid=False)
            return Step(
                spin,
                "split",
                config.with_spin(spin, dest),
                log_q_forward=log_branch + self.grid.log_position_density()
                + self.lengths.log_pdf(l),
                log_q_reverse=log_branch - np.log(k + 1),
            )
        if k == 0:
            return Step(spin, "merge", config, 0.0, 0.0, valid=False)
        j = int(rng.integers(k))
        g = float(inner.lengths[j])
        return Step(
            spin,
            "merge",
            config.with_spin(spin, inner.with_removed(j).complement()),
            log_q_forward=log_branch - np.log(k),
            log_q_reverse=log_branch + self.grid.log_position_density() + self.lengths.log_pdf(g),
        )


class SplitMergeSampler(Sampler):
    """Arm D: arm C's protocol plus one M4 attempt per spin per sweep.

    ``M1_REPEATS = 3`` is carried over from arm C **deliberately**.  The authorization asks for the
    accepted arm C protocol to be compared against an alternative strategy, so the alternative must
    differ from arm C in the move set and in nothing else; if M4 were added to production's single
    M1 instead, any difference would be confounded with the change already measured by E2.  The
    price is that arm D is not on its own a candidate for production -- a protocol of 4 M1-equivalent
    attempts per spin per sweep costs accordingly -- and Task 3 prices it explicitly.

    M4 gets its **own** substreams rather than sharing ``m1_up``/``m1_dn``.  Two reasons: sharing
    would interleave M4's draws into M1's stream, so no two arms would be comparable move for move;
    and it would make M4's proposals depend on how many M1 attempts preceded them, which turns the
    move's proposal density into a function of the sweep structure.  With separate streams arm D's
    M1/M2/M3 draws are the *same* sequence as arm C's for the same seed, so the comparison isolates
    the added move.
    """

    M1_REPEATS = 3

    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        # ``SeedSequence.spawn`` is pure: it does not advance the parent, so re-spawning from the
        # same root reproduces ``Sampler``'s children at indices 0..len(_STREAMS)-1 byte for byte and
        # the extra two are new.  Nothing M1/M2/M3 draws from is perturbed.
        kids = np.random.SeedSequence(self.seed).spawn(len(_STREAMS) + len(_EXTRA_STREAMS))
        for name, ss in zip(_EXTRA_STREAMS, kids[len(_STREAMS):]):
            self._rng[name] = np.random.Generator(np.random.PCG64(ss))
        self.m4 = SplitMergeMove(self.grid, self.lengths)
        self._reset_counters()

    def _reset_counters(self) -> None:
        """``Sampler``'s counters plus M4's.

        ``Sampler.__init__`` calls this before ``self.m4`` exists, so the M4 rows are added only
        once it does.  This cannot be a one-off in ``__init__``: :meth:`Sampler.run` resets the
        counters *after* thermalisation, so the M4 rows have to be re-created on every reset or the
        reported M4 acceptance would be the whole run's including the transient.
        """
        super()._reset_counters()
        m4 = getattr(self, "m4", None)
        if m4 is not None:
            for spin in SPINS:
                self._counters[(m4.name, spin)] = [0, 0, 0]

    def sweep(self) -> None:
        """``Sampler.sweep`` with the M1 loop repeated, then one M4 attempt per spin.

        M4 is placed **last** so that everything before it in the sweep is byte-identical to arm
        C's; its only effect is the configuration it hands to the next sweep.
        """
        for spin in SPINS:
            for _ in range(self.M1_REPEATS):
                self._do(self.m1, spin, self._rng[f"m1_{spin}"])
        for spin in SPINS:
            self._do(self.m2, spin, self._rng[f"m2_{spin}"])
        if self.p_complement > 0.0 and float(self._rng["sweep"].random()) < self.p_complement:
            which = M3_CHOICES[int(self._rng["sweep"].integers(len(M3_CHOICES)))]
            if which == "both":
                self._do(self.m3_pair, "both", self._rng["sweep"])
            else:
                self._do(self.m3, which, self._rng["sweep"])
        for spin in SPINS:
            self._do(self.m4, spin, self._rng[f"m4_{spin}"])
        self.sweeps += 1
