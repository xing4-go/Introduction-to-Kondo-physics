"""Proposals and Metropolis acceptances for the P3 move set -- spec §5.2, §5.3.

Design rule
-----------
Every move is split into three *separately checkable* pieces, because the specification's own
warning calls this "the highest-risk item in the whole project":

1. a **proposal**, which knows only about geometry and returns the destination configuration
   together with the forward and reverse proposal densities ``q(C->C')`` and ``q(C'->C)``;
2. the **target density** ``rho(C) = w(C)``, supplied by
   :meth:`local_weight.WeightModel.log_rho`; there is **no** ``1/(k!)`` factor in it (F8-B —
   the labelled measure's ``1/k!`` is cancelled by the vertex-assignment / cell-volume counting,
   see :mod:`local_weight` and docs/F8B_stage_report.md §2);
3. the **acceptance**, formed once and for all in :func:`log_acceptance` as

       ``ln A(C->C') = min(0, ln rho(C') + ln q(C'->C) - ln rho(C) - ln q(C->C'))``.

With ``rho = w`` and ``q_rem = 1/(k+1)`` this gives the insertion rule

    ``R_ins = (w'/w) beta / ((k+1) p_l(l))``

— **one** factor of ``(k+1)``, and it comes from the uniform choice among the ``k+1`` removable
segments, i.e. from ``log_q_reverse``, not from ``rho``.  (Before F8-B, ``rho`` carried an extra
``1/k!`` which supplied a second ``(k+1)`` and made the code implement ``(w'/w) beta /
((k+1)^2 p_l(l))``, the boxed (5.5) of the spec.  The spec's boxed form is the *labelled* reading
and is superseded; see docs/F8B_stage_report.md.)  Test D1 checks the identity, Test D2 checks
the resulting stationary distribution against exact enumeration.

Finding F9 -- the validity clause of M1
---------------------------------------
Spec §5.3 says the insertion interval must "contain no existing kink", and that toggling
"inside a segment or inside a gap" both give ``k -> k + 1``.  That is not reversible: if the
interval lies inside a *segment* the toggle creates a new gap, and the reverse move -- remove one
of the ``k+1`` segments uniformly -- can never return to ``C``, so the flow balance of (5.4)
fails by ``O(1)``.  Measured on an exact lattice with ``w == 1`` (so that only the measure and
the proposal factors survive): the literal reading violates detailed balance by ``7.5e-1``, while
restricting the interval to the **strict interior of a gap** satisfies it to ``1.2e-16``.

This module implements the reversible reading.  It is the standard CT-HYB segment formulation,
it is what makes the spec's own boxed (5.5) correct, and it changes no physics: both readings
propose *some* interval, and the gap-restricted one is exactly the move whose reverse is the
specified uniform removal.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from segments import Configuration, SpinConfig

__all__ = [
    "Grid",
    "LengthProposal",
    "UniformLength",
    "TruncatedExponential",
    "Step",
    "log_acceptance",
    "InsertRemoveMove",
    "ShiftMove",
    "ComplementMove",
    "PairComplementMove",
]


# ---------------------------------------------------------------------------- grid


class Grid:
    """Where a proposed time is drawn from: the continuum ``[0, beta)``, or a lattice.

    The *position* density is ``1/beta`` in both cases -- a lattice of ``n_tau`` sites of width
    ``h = beta/n_tau`` gives each site probability ``1/n_tau = h/beta``, i.e. the same density --
    so positions need no special handling.  What does differ is the **length** and **shift**
    proposal, which is why they are separate objects (:class:`LengthProposal`, and the
    ``amplitude`` argument of :class:`ShiftMove`).
    """

    __slots__ = ("beta", "n_tau")

    def __init__(self, beta: float, n_tau: int | None = None):
        self.beta = float(beta)
        if n_tau is not None:
            n_tau = int(n_tau)
            if n_tau < 1:
                raise ValueError(f"n_tau must be >= 1, got {n_tau}")
        self.n_tau = n_tau

    @property
    def h(self) -> float:
        """Slice width; raises for the continuum grid, which has no slices."""
        if self.n_tau is None:
            raise ValueError("the continuum grid has no slice width")
        return self.beta / self.n_tau

    @property
    def is_lattice(self) -> bool:
        return self.n_tau is not None

    @property
    def positions(self):
        """The lattice sites, or ``None`` for the continuum."""
        if self.n_tau is None:
            return None
        return np.arange(self.n_tau, dtype=float) * self.h

    def sample_position(self, rng) -> float:
        if self.n_tau is None:
            return float(rng.uniform(0.0, self.beta))
        return float(rng.integers(self.n_tau)) * self.h

    def log_position_density(self) -> float:
        return -np.log(self.beta)

    def sample_shift(self, rng, amplitude: float) -> float:
        """Draw a shift from a set symmetric about zero; ``amplitude`` is in time units."""
        if self.n_tau is None:
            return float(rng.uniform(-amplitude, amplitude))
        m = int(round(amplitude / self.h))
        if m < 1:
            raise ValueError("a lattice shift amplitude must be at least one slice")
        return float(rng.integers(-m, m + 1)) * self.h

    def shift_values(self, amplitude: float) -> np.ndarray:
        """The full shift set (finite only on a lattice) -- what Test D2 enumerates."""
        if self.n_tau is None:
            raise ValueError("the continuum shift set is infinite; use sampling")
        m = int(round(amplitude / self.h))
        if m < 1:
            raise ValueError("a lattice shift amplitude must be at least one slice")
        return np.arange(-m, m + 1, dtype=float) * self.h

    def log_shift_density(self, amplitude: float) -> float:
        """``ln q(delta)`` for one shift value; symmetric, so the shift acceptance is ``w'/w``."""
        if self.n_tau is None:
            return -np.log(2.0 * amplitude)
        m = int(round(amplitude / self.h))
        return -np.log(2 * m + 1)

    def __repr__(self) -> str:  # pragma: no cover - cosmetic
        return f"Grid(beta={self.beta!r}, n_tau={self.n_tau!r})"


# ---------------------------------------------------------------------------- lengths


class LengthProposal:
    """A normalised density ``p_l(l)`` on ``(0, beta)`` for the length of an inserted segment.

    ``pdf`` is a *density*, so on a lattice ``pdf`` must be the density whose value times the
    slice width equals the probability of one lattice length.  It appears in the acceptance
    (5.5) as ``beta / p_l(l)``, and getting its normalisation wrong is a factor-of-``beta``
    error that no observable would flag -- which is why Test D2 exercises it on a lattice where
    the correct normalisation is fixed by the requirement that the probabilities sum to one.
    """

    def pdf(self, length: float) -> float:  # pragma: no cover - interface
        raise NotImplementedError

    def log_pdf(self, length: float) -> float:
        return float(np.log(self.pdf(length)))

    def sample(self, rng) -> float:  # pragma: no cover - interface
        raise NotImplementedError

    def values(self):  # pragma: no cover - interface
        """All support points on a lattice; ``None`` for a continuum density."""
        return None


class UniformLength(LengthProposal):
    """Uniform on the lattice values ``{h, 2h, ..., (n_tau-1)h}``.

    Density ``1/(beta - h)``: each of the ``n_tau - 1`` values carries probability ``1/(n_tau-1)``
    in a cell of width ``h``, so ``pdf = 1/((n_tau-1) h) = 1/(beta - h)``.  With
    ``p_l = 1/(beta - h)`` the M1 acceptance on this lattice is exactly
    ``(w'/w) beta (beta - h)/(k+1)`` -- **one** ``(k+1)`` (F8-B corrected the spec's printed
    ``(k+1)^2``; see the module docstring).  That is what Test D2 verifies.

    A length of exactly ``beta`` is excluded: it would make the new segment wrap the whole
    circle, which is the ``k = 0, n == 1`` state (convention C1), not a ``k = 1`` segment.
    """

    def __init__(self, beta: float, n_tau: int):
        self.beta, self.n_tau = float(beta), int(n_tau)
        self.h = self.beta / self.n_tau
        if self.n_tau < 2:
            raise ValueError("a lattice needs at least 2 slices to have a segment length")

    def pdf(self, length: float) -> float:
        return 1.0 / (self.beta - self.h)

    def sample(self, rng) -> float:
        return float(rng.integers(1, self.n_tau)) * self.h

    def values(self) -> np.ndarray:
        return np.arange(1, self.n_tau, dtype=float) * self.h


class TruncatedExponential(LengthProposal):
    """``p_l(l) = exp(-l/tau_prop) / [tau_prop (1 - exp(-beta/tau_prop))]`` on ``(0, beta)``.

    The specification's recommended continuum proposal (§5.3).  ``tau_prop`` sets the typical
    segment length and is the natural tuning knob for the acceptance rate; it does **not** enter
    any result, because the ``beta/p_l(l)`` factor in (5.5) cancels its normalisation exactly.
    """

    def __init__(self, beta: float, tau_prop: float):
        self.beta, self.tau_prop = float(beta), float(tau_prop)
        if self.tau_prop <= 0.0:
            raise ValueError(f"tau_prop must be > 0, got {tau_prop!r}")
        self._norm = self.tau_prop * (1.0 - np.exp(-self.beta / self.tau_prop))

    def pdf(self, length: float) -> float:
        return float(np.exp(-length / self.tau_prop) / self._norm)

    def log_pdf(self, length: float) -> float:
        return float(-length / self.tau_prop - np.log(self._norm))

    def sample(self, rng) -> float:
        # Inverse CDF on the truncated exponential; exact, no rejection loop.
        u = float(rng.random())
        return float(-self.tau_prop * np.log(1.0 - u * (1.0 - np.exp(-self.beta / self.tau_prop))))


# ---------------------------------------------------------------------------- steps


@dataclass(frozen=True)
class Step:
    """One proposed move, with everything needed to form its acceptance.

    Attributes
    ----------
    spin : str
        Which sector the move acts on.
    kind : str
        ``"insert"``, ``"remove"``, ``"shift"`` or ``"complement"``.
    config : Configuration
        Destination.  Equal to the source when ``valid`` is ``False``.
    log_q_forward, log_q_reverse : float
        ``ln q(C->C')`` and ``ln q(C'->C)`` in the labelled-measure convention of spec §5.2 --
        proposal densities only, with **no** ``1/k!``: that is in ``rho``.
    valid : bool
        ``False`` for a proposal the geometry forbids (an interval not strictly inside a gap, a
        shift that would cross a kink).  Such a proposal leaves the configuration alone with
        acceptance one, which is the "reject, do not clamp" rule of §5.3.
    """

    spin: str
    kind: str
    config: Configuration
    log_q_forward: float
    log_q_reverse: float
    valid: bool = True

    @property
    def is_self_loop(self) -> bool:
        return not self.valid


def log_acceptance(step: Step, log_rho_from: float, log_rho_to: float) -> float:
    """``ln min(1, rho(C') q(C'->C) / (rho(C) q(C->C')))`` -- the Metropolis rule (5.3).

    ``log_rho_*`` must be :meth:`local_weight.WeightModel.log_rho`, which since F8-B is the
    target density ``rho(C) = w(C)`` itself -- it carries no ``1/(k_up! k_dn!)``.  The ``(k+1)``
    of the insertion rule is entirely inside ``q``.  This function is the single place the
    acceptance is formed, so D1 and the production sampler cannot drift apart.
    """
    if not step.valid:
        return 0.0
    ratio = log_rho_to + step.log_q_reverse - log_rho_from - step.log_q_forward
    return float(min(0.0, ratio))


# ---------------------------------------------------------------------------- moves


class InsertRemoveMove:
    """M1: insert a segment strictly inside a gap, or remove one uniformly.

    Insertion draws a position with density ``1/beta`` and a length from ``p_l``; removal picks
    one of the ``k`` segments with probability ``1/k``.  On a lattice both directions enumerate
    finitely, so the *total* probability of an invalid proposal (the self-loop mass) is known
    exactly, which is what Test D2's transition matrix needs.
    """

    name = "insert_remove"

    def __init__(self, grid: Grid, lengths: LengthProposal):
        self.grid, self.lengths = grid, lengths

    #: The move attempts an insertion with this probability and a removal with the complement.
    #: Both directions of any pair therefore carry the same factor, so it cancels in the
    #: acceptance ratio -- but it must be *included* when the transition matrix is built by
    #: enumeration, which is why it is a named constant rather than a literal.
    BRANCH = 0.5

    def _insert_proposals(self, sector: SpinConfig):
        """Every ``(start, length)`` strictly inside a gap, enumerated from the gaps themselves.

        Enumerating the gap structure instead of scanning all ``n_tau (n_tau - 1)`` pairs keeps
        the ``k <= 2`` state spaces of Tests D2/D3 cheap: each gap of ``g`` slices contributes
        ``(g-1)(g-2)/2`` intervals, not ``n_tau^2`` candidates that are then filtered.
        """
        if sector.is_full:
            return []
        beta = sector.beta
        h = self.grid.h
        if sector.k == 0:
            # The empty circle: one gap with its two ends identified, so every (position, length)
            # pair on the lattice is admissible -- see SpinConfig.with_inserted.
            n = self.grid.n_tau
            return [(float(a) * h, float(m) * h) for a in range(n) for m in range(1, n)]
        out = []
        for gs, gl in sector.gaps():
            g = int(round(gl / h))
            for a in range(1, g - 1):          # leave >= 1 slice of gap on each side
                s = (gs + a * h) % beta
                for m in range(1, g - a):
                    out.append((s, m * h))
        return out

    def transitions(self, config: Configuration, spin: str):
        """``(valid_steps, invalid_mass)`` for the insert/remove move on one spin.

        ``invalid_mass`` is the total proposal probability that lands on no valid configuration
        (an interval not strictly inside a gap, plus the whole removal branch when ``k = 0``).
        Test D2 adds it to the diagonal; the sampler simply stays put.  Only exact on a lattice,
        where the proposal space is finite -- the continuum path is sampling-only.
        """
        if not self.grid.is_lattice:
            raise ValueError("exact enumeration of insertions requires a lattice grid")
        sector = config.spin(spin)
        k = sector.k
        total = self.grid.n_tau * (self.grid.n_tau - 1)
        log_branch = np.log(self.BRANCH)
        valid, invalid = [], 0.0
        # ---- insertion branch (probability BRANCH)
        props = self._insert_proposals(sector)
        for s, l in props:
            dest = sector.with_inserted(s, l)
            valid.append(
                Step(
                    spin=spin,
                    kind="insert",
                    config=config.with_spin(spin, dest),
                    log_q_forward=log_branch + self.grid.log_position_density() + self.lengths.log_pdf(l),
                    # C' has k+1 segments and the removal picks one uniformly
                    log_q_reverse=log_branch - np.log(k + 1),
                )
            )
        invalid += self.BRANCH * (total - len(props)) / total
        # ---- removal branch (probability BRANCH); void when k = 0
        if k:
            for i in range(k):
                l = float(sector.lengths[i])
                dest = sector.with_removed(i)
                valid.append(
                    Step(
                        spin=spin,
                        kind="remove",
                        config=config.with_spin(spin, dest),
                        log_q_forward=log_branch - np.log(k),
                        log_q_reverse=log_branch + self.grid.log_position_density() + self.lengths.log_pdf(l),
                    )
                )
        else:
            invalid += self.BRANCH
        return valid, invalid

    def step(self, config: Configuration, spin: str, rng) -> Step:
        """Sample one insert-or-remove proposal (the production path)."""
        sector = config.spin(spin)
        k = sector.k
        log_branch = np.log(self.BRANCH)
        if float(rng.random()) < self.BRANCH:
            s = self.grid.sample_position(rng)
            l = self.lengths.sample(rng)
            try:
                dest = sector.with_inserted(s, l)
            except ValueError:
                return Step(spin, "insert", config, 0.0, 0.0, valid=False)
            return Step(
                spin=spin,
                kind="insert",
                config=config.with_spin(spin, dest),
                log_q_forward=log_branch + self.grid.log_position_density() + self.lengths.log_pdf(l),
                log_q_reverse=log_branch - np.log(k + 1),
            )
        if k == 0:
            return Step(spin, "remove", config, 0.0, 0.0, valid=False)
        i = int(rng.integers(k))
        l = float(sector.lengths[i])
        return Step(
            spin=spin,
            kind="remove",
            config=config.with_spin(spin, sector.with_removed(i)),
            log_q_forward=log_branch - np.log(k),
            log_q_reverse=log_branch + self.grid.log_position_density() + self.lengths.log_pdf(l),
        )


class ShiftMove:
    """M2: shift one kink by ``delta``, drawn from a set symmetric about zero.

    Choosing the segment (``1/k``), which of its two kinks (``1/2``) and the shift itself all
    have the same density in both directions, so the whole acceptance is ``min(1, w'/w)`` --
    provided validity is a *symmetric* property of the pair, which is why
    :meth:`segments.SpinConfig.with_shifted` returns ``None`` instead of clamping.
    """

    name = "shift"

    def __init__(self, grid: Grid, amplitude: float):
        self.grid, self.amplitude = grid, float(amplitude)
        if self.amplitude <= 0.0:
            raise ValueError(f"shift amplitude must be > 0, got {amplitude!r}")
        if grid.is_lattice and int(round(self.amplitude / grid.h)) < 1:
            raise ValueError("a lattice shift amplitude must be at least one slice")

    def _one(self, config, spin, index, which, delta, k, log_delta_density) -> Step:
        sector = config.spin(spin)
        dest = sector.with_shifted(index, which, delta)
        base = -np.log(k) - np.log(2.0) + log_delta_density
        if dest is None:
            return Step(spin, "shift", config, base, base, valid=False)
        return Step(spin, "shift", config.with_spin(spin, dest), base, base)

    def transitions(self, config: Configuration, spin: str):
        """``(valid_steps, invalid_mass)`` -- same contract as :class:`InsertRemoveMove`.

        At ``k = 0`` there is no kink to shift, so the whole move is void and the mass is ``1``:
        the resulting transition is the identity, which preserves ``pi`` trivially.  Every other
        proposal carries probability ``1/(2 k N_delta)``, equal in both directions, which is why
        ``log_q_forward == log_q_reverse`` and the acceptance collapses to ``w'/w``.
        """
        sector = config.spin(spin)
        k = sector.k
        if k == 0:
            return [], 1.0
        deltas = self.grid.shift_values(self.amplitude)
        log_each = -np.log(k * 2 * deltas.size)   # == -ln k - ln 2 + log_shift_density
        valid, n_invalid = [], 0
        for i in range(k):
            for which in ("start", "end"):
                for d in deltas:
                    dest = sector.with_shifted(i, which, float(d))
                    if dest is None:
                        n_invalid += 1
                        continue
                    valid.append(
                        Step(spin, "shift", config.with_spin(spin, dest), log_each, log_each)
                    )
        return valid, n_invalid / (k * 2 * deltas.size)

    def step(self, config: Configuration, spin: str, rng) -> Step:
        sector = config.spin(spin)
        k = sector.k
        if k == 0:
            return Step(spin, "shift", config, 0.0, 0.0, valid=False)
        i = int(rng.integers(k))
        which = "start" if rng.random() < 0.5 else "end"
        delta = self.grid.sample_shift(rng, self.amplitude)
        return self._one(config, spin, i, which, delta, k, self.grid.log_shift_density(self.amplitude))


class ComplementMove:
    """M3: ``n_sigma -> 1 - n_sigma``, an involution with ``q = q' = 1`` hence ``A = w'/w``.

    Ergodicity insurance (spec §5.3): under M1 alone the ``k = 0, n_sigma == 1`` state has no gap
    to insert into and no kink pair to remove, so it would be absorbing.  Test E must show the
    state is both reached and left.
    """

    name = "complement"

    def transitions(self, config: Configuration, spin: str):
        dest = config.with_spin(spin, config.spin(spin).complement())
        return [Step(spin, "complement", dest, 0.0, 0.0)], 0.0

    def step(self, config: Configuration, spin: str, rng=None) -> Step:
        dest = config.with_spin(spin, config.spin(spin).complement())
        return Step(spin, "complement", dest, 0.0, 0.0)


class PairComplementMove:
    """M3b: ``n_sigma -> 1 - n_sigma`` for **both** spins at once -- finding F10.

    This is the move that makes the particle--hole symmetric point ergodic.  The single-spin
    complement is not enough there, and the reason is structural rather than a matter of tuning:

    at ``eps_d = -U/2`` the two singly occupied configurations ``(n_up, n_dn) = (1, 0)`` and
    ``(0, 1)`` are degenerate and together carry the *whole* weight of the model, while every state
    that separates them -- ``(0, 0)`` and ``(1, 1)`` -- costs ``exp(-beta U / 2)``.  From ``(1, 0)``
    neither single-spin complement helps: reaching ``(0, 0)`` means emptying the occupied spin and
    reaching ``(1, 1)`` means filling the empty one, and each is suppressed by exactly
    ``exp(-beta U/2)``.  ``M1`` and ``M2`` cannot move a sector with ``k = 0`` at all, so ``(1, 0)``
    and ``(0, 1)`` are *absorbing in practice* and a chain started in one of them never visits the
    other.

    Measured at ``beta = 20, U = 4, D = 10`` (``beta U / 2 = 40``): from ``(1, 0)`` both single-spin
    complements have ``ln R = -40.000`` exactly, ``A = 4.2e-18``; complementing both spins has
    ``ln R = 0.000``, ``A = 1``, and lands on ``(0, 1)``.  Five chains started from the empty, the
    fully occupied, a winding, a ``k = 2`` and a ``k = 8`` configuration gave
    ``<l_up> = 18.84, 20.00, 0.79, 17.51, 1.15`` without this move and ``9.90, 10.08, 9.69, 10.13,
    9.93`` with it -- all five within one sigma of the exact particle--hole symmetric value
    ``beta/2 = 10``.  At ``beta = 6, U = 2`` (``beta U/2 = 6``) the barrier is ``2.5e-3`` and the
    single-spin chain does mix, which is why the P3 tests at that point passed while the ``beta = 20``
    convergence test (E1) did not.

    The move is a fixed-point-free involution (a bit string never equals its complement), it is
    deterministic, and it is accepted with ``A = min(1, rho(C-bar)/rho(C))`` -- the true
    ``n -> 1 - n`` switch of the whole configuration, which is the reading of spec §5.3 that the
    single-spin version was a special case of.  At particle--hole symmetry it maps a configuration
    to its degenerate partner, so ``A = 1`` between the two dominant basins and the chain mixes in
    a few sweeps instead of ``exp(beta U / 2)`` of them.

    The single-spin ``ComplementMove`` is kept alongside it and both are drawn equiprobably: away
    from particle--hole symmetry a one-spin flip is the natural *charge* move, and dropping it would
    buy ergodicity at the symmetric point at the cost of slower charge equilibration elsewhere.
    The two proposal sets are the same in both directions, so the ``1/3`` is symmetric and cancels
    in the acceptance; ``log_q_forward = log_q_reverse = 0`` is therefore correct for each of them
    individually.
    """

    name = "pair_complement"

    def transitions(self, config: Configuration, spin: str = "both"):
        """The single deterministic destination.  ``spin`` is ignored -- both sectors are flipped.

        The argument is accepted so that the move satisfies the same interface as the per-spin
        moves; the sampler passes ``"both"`` and counts it under that name.
        """
        dest = Configuration(
            config.beta,
            config.spin("up").complement(),
            config.spin("dn").complement(),
        )
        return [Step("both", "pair_complement", dest, 0.0, 0.0)], 0.0

    def step(self, config: Configuration, spin: str = "both", rng=None) -> Step:
        return self.transitions(config, spin)[0][0]
