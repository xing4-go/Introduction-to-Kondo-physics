"""The Metropolis chain over segment configurations -- spec §5.5, §5.7.

Sweep definition (§5.7)
-----------------------
One sweep is **one attempted M1 and one attempted M2 per spin**, followed by one attempted M3
with probability ``p_complement``.  Each individual move satisfies detailed balance with respect
to the *same* target density ``pi(C) ∝ w(C)`` (no ``1/(k_up! k_dn!)`` -- F8-B; see
docs/F8B_stage_report.md), so any composition of them does too; the sweep is therefore only a
bookkeeping unit, never a correctness assumption.

Random numbers (§5.5)
---------------------
``numpy.random.SeedSequence(seed)`` spawns one independent substream per move and one for the
accept/reject draws, so a chain is reproducible from its seed alone and adding a move later
cannot silently shift the stream of an existing one.  ``numpy.random.seed`` and the legacy
``RandomState`` are forbidden by the project rules and do not appear anywhere in ``src/``.

Determinants
------------
Every accepted-or-rejected proposal is scored by **direct recomputation** of both determinants
through :meth:`local_weight.WeightModel.log_rho`.  No Sherman--Morrison, no delayed update: the
direct value is the reference the whole of P3 is validating, and the fast path may only be added
later as a separately validated change with an equivalence test against this one.

Sign
----
``<sign>`` is recorded for every measurement.  Spec §3.5 predicts ``w(C) >= 0`` for every
configuration of this model, so ``<sign> = +1`` exactly; :class:`WeightModel` raises on a
negative sign when ``check_sign`` is on, and :class:`Chain` reports the measured value so that a
threshold-free diagnostic run (``check_sign=False``) can count negative weights independently
rather than trusting the assertion.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

from local_weight import WeightModel
from segments import Configuration, SPINS
from updates import (
    ComplementMove,
    Grid,
    InsertRemoveMove,
    LengthProposal,
    PairComplementMove,
    ShiftMove,
    log_acceptance,
)

__all__ = ["Sampler", "Chain", "Measurement", "MEMO_LIMIT", "memoize_kernel", "lattice_kernel"]


#: RNG substreams.  One per move, one for the sweep-level decisions (whether and where to attempt
#: M3), one for the accept/reject draws.
_STREAMS = ("m1_up", "m1_dn", "m2_up", "m2_dn", "sweep", "accept")

#: The three M3 variants, drawn equiprobably.  ``"both"`` is finding F10's pair complement, without
#: which the particle--hole symmetric point is not ergodic; see
#: :class:`~updates.PairComplementMove`.  The set is the same in both directions of every proposal,
#: so the ``1/3`` cancels and each move's own ``log_q`` remains 0.
M3_CHOICES = ("up", "dn", "both")


MEMO_LIMIT = 1 << 16


def memoize_kernel(fn, limit: int = MEMO_LIMIT):
    """Wrap a **pure** kernel ``fn(t) -> float`` in a bounded cache.

    ``Delta(tau)`` is called ``O(k^2)`` times per weight evaluation with arguments that repeat
    heavily on a lattice, where there are only ``n_tau`` distinct separations; without this the
    sampler spends most of its time re-evaluating the same quadrature.  The cache changes no
    value -- it is a pure function of a float -- and is bounded, with a crude but honest
    eviction: when full, the whole cache is dropped rather than evicting one entry, so the cost
    is bounded and no ``O(n)`` LRU bookkeeping is needed.  Only sound for a pure ``fn``; the
    reference modules never use it.
    """

    cache: dict = {}

    def one(t: float) -> float:
        try:
            return cache[t]
        except KeyError:
            pass
        if len(cache) >= limit:
            cache.clear()
        value = float(fn(t))
        cache[t] = value
        return value

    def wrapped(t):
        arr = np.asarray(t, dtype=float)
        if arr.ndim == 0:
            return one(float(arr))
        flat = arr.ravel()
        out = np.empty(flat.size)
        for i, v in enumerate(flat.tolist()):
            out[i] = one(v)
        return out.reshape(arr.shape)

    wrapped.cache = cache  # exposed so a test can assert the cache is actually used
    wrapped.__wrapped__ = fn
    return wrapped


def lattice_kernel(kern, beta: float, n_tau: int):
    """Exact ``Delta`` on a lattice: precompute one value per separation, then index.

    Every argument the determinant ever forms on a lattice is ``(site_a - site_b) h``, so the set
    of distinct values is exactly the ``2 n_tau`` multiples of ``h`` in ``(-beta, beta)``.  The
    table is therefore **exact**, not an interpolation: it changes no value and only removes the
    repeated quadrature.  This is what makes an E1-style mixing test at ``beta = 20`` affordable
    -- without it, every one of tens of thousands of determinant entries re-evaluates the same
    few hundred numbers.
    """
    h = beta / n_tau
    offsets = np.arange(-n_tau, n_tau + 1, dtype=float) * h
    table = np.asarray(kern(offsets), dtype=float)
    if table.shape != offsets.shape:
        raise ValueError(f"kernel returned shape {table.shape}, expected {offsets.shape}")

    def wrapped(t):
        arr = np.asarray(t, dtype=float)
        idx = np.rint(arr / h).astype(np.int64)
        if np.any(np.abs(arr - idx * h) > 1e-12 * beta):
            raise ValueError("lattice_kernel was called off the lattice")
        if np.any(idx < -n_tau) or np.any(idx > n_tau):
            raise ValueError("lattice_kernel argument outside (-beta, beta)")
        return table[idx + n_tau]

    wrapped.table = table
    wrapped.offsets = offsets
    wrapped.__wrapped__ = kern
    return wrapped


# ---------------------------------------------------------------------------- records


@dataclass(frozen=True)
class Measurement:
    """Everything one sweep-level measurement costs nothing extra to record.

    The scalar fields are exactly the P3 quantities: the two expansion orders, the two
    occupation times, the double-occupation time ``l_up_dn`` (from which the double occupancy is
    ``l_up_dn/beta``), the weight sign, and ``n_sigma(0+)`` for both spins.  ``tau``-resolved
    correlators are P4's business and are computed from retained configurations instead, so they
    are not smuggled in here.

    ``l_single`` is the one P4 addition: the time with *exactly one* spin occupied, recorded from
    :meth:`~segments.Configuration.single_occupation_length` -- the cancellation-free route -- so
    that ``M_loc^2 = l_single/beta`` does not have to be formed as the difference
    ``l_up + l_dn - 2 l_up_dn``, which loses any value below the round-off floor of its terms.
    """

    k_up: int
    k_dn: int
    l_up: float
    l_dn: float
    l_up_dn: float
    l_single: float
    sign: float
    occupation_up_zero: bool
    occupation_dn_zero: bool

    @property
    def order(self) -> int:
        return self.k_up + self.k_dn


@dataclass
class Chain:
    """The output of one chain: measurement records, counters, and the seeds that made them.

    Deliberately *no* error bars.  Errors on correlated Monte Carlo data come from binning,
    ``tau_int`` or jackknife (spec §7, AGENTS.md hard rule); putting a naive standard error here
    would be an invitation to report one.  :attr:`beta` is carried so that derived quantities
    such as the double occupancy can be formed without the caller re-supplying it.
    """

    beta: float
    k_up: np.ndarray
    k_dn: np.ndarray
    l_up: np.ndarray
    l_dn: np.ndarray
    l_up_dn: np.ndarray
    l_single: np.ndarray
    sign: np.ndarray
    occupation_up_zero: np.ndarray
    occupation_dn_zero: np.ndarray
    accept: dict
    n_therm: int
    n_meas: int
    measure_every: int
    sweeps_after_thermalisation: int
    seed: int
    configs: list | None = None

    # ------------------------------------------------------------------ derived
    @property
    def n(self) -> int:
        return int(self.k_up.size)

    @property
    def mean_sign(self) -> float:
        return float(np.mean(self.sign))

    @property
    def n_negative_sign(self) -> int:
        return int(np.count_nonzero(self.sign < 0.0))

    def occupation(self, spin: str) -> np.ndarray:
        """``n_sigma = l_sigma / beta`` per measurement."""
        l = self.l_up if spin == "up" else self.l_dn
        return l / self.beta

    def double_occupancy(self) -> np.ndarray:
        """``D = l_{up dn} / beta`` per measurement (spec §6.2)."""
        return self.l_up_dn / self.beta

    def order_histogram(self, spin: str) -> np.ndarray:
        """Counts of ``k_sigma = 0, 1, 2, ...`` over the measurements."""
        k = self.k_up if spin == "up" else self.k_dn
        return np.bincount(k.astype(np.int64), minlength=1)

    def acceptance_rates(self) -> dict:
        """``accepted / proposed`` per ``(move, spin)``, with the void counts alongside.

        A void proposal (an interval not strictly inside a gap, a shift that would cross a kink)
        is not a rejection: it is a proposal the geometry forbids, and the chain does not move.
        Folding those into the denominator would make the acceptance rate depend on the
        parameter point rather than on the move, so both are reported.
        """
        out = {}
        for (name, spin), (attempted, proposed, accepted) in self.accept.items():
            out[(name, spin)] = {
                "attempted": attempted,
                "proposed": proposed,
                "accepted": accepted,
                "void": attempted - proposed,
                "rate": accepted / proposed if proposed else float("nan"),
                "rate_incl_void": accepted / attempted if attempted else float("nan"),
            }
        return out

    def summary(self) -> str:  # pragma: no cover - cosmetic
        return (
            f"Chain(beta={self.beta:g}, n_meas={self.n_meas}, measure_every={self.measure_every}, "
            f"<k_up>={np.mean(self.k_up):.4f}, <k_dn>={np.mean(self.k_dn):.4f}, "
            f"<sign>={self.mean_sign:.12f}, seed={self.seed})"
        )


# ---------------------------------------------------------------------------- sampler


class Sampler:
    """Metropolis sampler for one parameter point.

    Parameters
    ----------
    model : WeightModel
        Supplies ``log_rho`` -- the target density, which since F8-B is the weight ``w(C)``
        itself (no ``1/(k_up! k_dn!)``; the labelled measure's ``1/k!`` cancels exactly).
    grid : Grid
        Lattice or continuum.  On a lattice every time is an exact multiple of ``h`` and Test D2's
        transition matrix is finite; the continuum is the production setting.
    lengths : LengthProposal
        Proposal density for an inserted segment's length.
    shift_amplitude : float
        Half-width of the symmetric M2 shift set, in imaginary time.
    seed : int
        Root seed.  Substreams are spawned from ``SeedSequence(seed)`` and recorded verbatim in
        every result file (project reproducibility rule).
    p_complement : float
        Probability per sweep of attempting M3 -- the ``n -> 1 - n`` switch, drawn equiprobably
        from the up spin, the down spin, or both.  Zero by default, which is *not* a neutral
        choice: with ``p_complement = 0`` the sector ``k = 0, n == 1`` is unreachable (it is
        absorbing under M1 and M2 and no other move produces it) and the chain samples ``pi``
        restricted to its complement, renormalised.  At particle--hole symmetry that restriction
        is first order -- the empty and fully occupied sectors carry about 36 % of the weight each
        at ``beta = 6, U = 2`` -- so any production run must set it positive.  The default is kept
        at zero only so that the value has to be chosen explicitly.
    initial : Configuration, optional
        Starting configuration; the cold start ``n_up = n_dn = 0`` by default.
    """

    def __init__(
        self,
        model: WeightModel,
        grid: Grid,
        lengths: LengthProposal,
        shift_amplitude: float,
        seed: int,
        p_complement: float = 0.0,
        initial: Configuration | None = None,
    ):
        self.model = model
        self.grid = grid
        self.lengths = lengths
        self.p_complement = float(p_complement)
        if not 0.0 <= self.p_complement <= 1.0:
            raise ValueError(f"p_complement must lie in [0, 1], got {p_complement!r}")
        self.m1 = InsertRemoveMove(grid, lengths)
        self.m2 = ShiftMove(grid, shift_amplitude)
        self.m3 = ComplementMove()
        self.m3_pair = PairComplementMove()

        self.seed = int(seed)
        root = np.random.SeedSequence(self.seed)
        self._rng = {
            name: np.random.Generator(np.random.PCG64(ss))
            for name, ss in zip(_STREAMS, root.spawn(len(_STREAMS)))
        }

        if initial is None:
            initial = Configuration.empty(grid.beta)
        if initial.beta != grid.beta:
            raise ValueError(
                f"initial configuration lives on beta={initial.beta!r} but the grid on "
                f"{grid.beta!r}"
            )
        self.config = initial
        self._log_rho, self._sign = model.log_rho(self.config)
        self.sweeps = 0
        self._counters: dict = {}
        self._reset_counters()

    # ------------------------------------------------------------------ bookkeeping

    def _reset_counters(self) -> None:
        self._counters = {
            (move.name, spin): [0, 0, 0]  # attempted, proposed, accepted
            for move in (self.m1, self.m2, self.m3)
            for spin in SPINS
        }
        self._counters[(self.m3_pair.name, "both")] = [0, 0, 0]

    def _do(self, move, spin: str, rng) -> bool:
        """Attempt one move; return whether the configuration changed."""
        c = self._counters[(move.name, spin)]
        c[0] += 1
        step = move.step(self.config, spin, rng)
        if not step.valid:
            return False
        c[1] += 1
        log_rho_to, sign = self.model.log_rho(step.config)
        if np.log(float(self._rng["accept"].random())) < log_acceptance(
            step, self._log_rho, log_rho_to
        ):
            c[2] += 1
            self.config = step.config
            self._log_rho, self._sign = log_rho_to, sign
            return True
        return False

    def sweep(self) -> None:
        """One sweep: M1 and M2 per spin, then one M3 variant with probability ``p_complement``.

        The M3 variant is drawn equiprobably from ``M3_CHOICES``: complement the up spin, the down
        spin, or both.  The third is not optional -- see :class:`~updates.PairComplementMove` and
        finding F10.
        """
        for spin in SPINS:
            self._do(self.m1, spin, self._rng[f"m1_{spin}"])
        for spin in SPINS:
            self._do(self.m2, spin, self._rng[f"m2_{spin}"])
        if self.p_complement > 0.0 and float(self._rng["sweep"].random()) < self.p_complement:
            which = M3_CHOICES[int(self._rng["sweep"].integers(len(M3_CHOICES)))]
            if which == "both":
                self._do(self.m3_pair, "both", self._rng["sweep"])
            else:
                self._do(self.m3, which, self._rng["sweep"])
        self.sweeps += 1

    def thermalize(self, n_sweeps: int) -> "Sampler":
        for _ in range(int(n_sweeps)):
            self.sweep()
        return self

    # ------------------------------------------------------------------ measurement

    def measure(self) -> Measurement:
        up, dn = self.config.spin("up"), self.config.spin("dn")
        return Measurement(
            k_up=up.k,
            k_dn=dn.k,
            l_up=up.total_length,
            l_dn=dn.total_length,
            l_up_dn=self.config.double_occupation_length(),
            l_single=self.config.single_occupation_length(),
            sign=self._sign,
            occupation_up_zero=up.occupation_at_zero,
            occupation_dn_zero=dn.occupation_at_zero,
        )

    def run(
        self,
        n_therm: int,
        n_meas: int,
        measure_every: int = 1,
        keep_configs: bool = False,
    ) -> Chain:
        """Thermalise, then measure ``n_meas`` times with ``measure_every`` sweeps between.

        The counters are reset *after* thermalisation so that the reported acceptance rates
        describe the sampled distribution, not the transient.  ``keep_configs`` retains the
        configuration at each measurement for ``tau``-resolved observables; it is off by default
        because 50 000 configurations is real memory.
        """
        n_therm, n_meas, measure_every = int(n_therm), int(n_meas), int(measure_every)
        if n_meas < 1:
            raise ValueError("n_meas must be >= 1")
        if measure_every < 1:
            raise ValueError("measure_every must be >= 1")
        self.thermalize(n_therm)
        self._reset_counters()
        recs, cfgs = [], ([] if keep_configs else None)
        for i in range(n_meas):
            recs.append(self.measure())
            if keep_configs:
                cfgs.append(self.config)
            if i + 1 < n_meas:
                for _ in range(measure_every):
                    self.sweep()
        return Chain(
            beta=self.grid.beta,
            k_up=np.array([m.k_up for m in recs], dtype=np.int64),
            k_dn=np.array([m.k_dn for m in recs], dtype=np.int64),
            l_up=np.array([m.l_up for m in recs], dtype=float),
            l_dn=np.array([m.l_dn for m in recs], dtype=float),
            l_up_dn=np.array([m.l_up_dn for m in recs], dtype=float),
            l_single=np.array([m.l_single for m in recs], dtype=float),
            sign=np.array([m.sign for m in recs], dtype=float),
            occupation_up_zero=np.array([m.occupation_up_zero for m in recs], dtype=bool),
            occupation_dn_zero=np.array([m.occupation_dn_zero for m in recs], dtype=bool),
            accept={k: tuple(v) for k, v in self._counters.items()},
            n_therm=n_therm,
            n_meas=n_meas,
            measure_every=measure_every,
            sweeps_after_thermalisation=(n_meas - 1) * measure_every,
            seed=self.seed,
            configs=cfgs,
        )

    # ------------------------------------------------------------------ introspection

    @property
    def log_rho(self) -> float:
        """``ln rho(C)`` of the current configuration (cached, never recomputed on rejection)."""
        return self._log_rho

    def __repr__(self) -> str:  # pragma: no cover - cosmetic
        return (
            f"Sampler(beta={self.grid.beta!r}, n_tau={self.grid.n_tau!r}, seed={self.seed!r}, "
            f"k_up={self.config.spin('up').k}, k_dn={self.config.spin('dn').k})"
        )
