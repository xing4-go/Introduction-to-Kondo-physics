"""P7-A1 -- continuous-bath, continuous-time CT-HYB: the **versioned assembly module**.

What this module is, and what it deliberately is not
----------------------------------------------------
It is the P7-A1 authorization's §2.4 "separate implementation branch or versioned module": one
new file that *assembles* an already-validated solver for the continuous flat band in continuous
imaginary time.  It contains **no new move, no new determinant, no new weight and no new
estimator**.  Its three jobs are

1. :class:`ModelSpec` -- a validated, frozen description of *which physical model* a run is using,
   with cross-field rules that make an incoherent specification unconstructible;
2. :func:`assemble` -- the one place the Hamiltonian and the update coordinates are built, with
   **no default and no fallback**: an unrecognised ``bath_type`` or ``time_domain`` raises;
3. :func:`record_manifest` -- the record schema, whose ``kernel`` and ``bath`` fields are
   **derived from the same fields that built the model** rather than being string literals.

It does **not** modify ``src/phase_scan.py``.  P7-A0's migration plan (document 4 §3) proposed
threading the same dispatch through ``build_model``/``run_point``/``ScanConfig``.  That plan is
superseded here by a *smaller* change: a separate module needs no edit to the frozen finite-bath
path at all, so acceptance gate G6 ("existing finite-bath solver remains unchanged") becomes a
statement that holds by construction rather than one that has to be checked.  The finite-bath
branch is still implemented here, so that the regression test can compare the two assemblies
**bit for bit** (``tests/test_p7a1_regression.py``), which is what V10 requires: the old solver is
a regression reference, never an oracle (P7-A0 validation plan §0).

The four coherent combinations
------------------------------
``bath_type`` and ``time_domain`` are orthogonal axes, and conflating them is exactly the error
the schema exists to prevent (migration plan §4.1):

============================  ===============  ==========================================
``bath_type``                 ``time_domain``  meaning
============================  ===============  ==========================================
``finite_discrete``           ``lattice``      the accepted P5/P6 model -- **frozen baseline**
``finite_discrete``           ``continuous``   finite bath, exact segment lengths (coherent)
``continuous_flat``           ``lattice``      the continuous bath on a grid -- **the control**
``continuous_flat``           ``continuous``   **the P7 target**
============================  ===============  ==========================================

The third row is kept deliberately.  It is the same bath as the target, sampled on a grid, so a
difference between row 1 and row 4 can be attributed to an axis: row 1 vs row 3 isolates the
*bath*, row 3 vs row 4 isolates the *time domain*.

The acceptance ratios, re-derived (authorization §5.1--§5.6)
------------------------------------------------------------
Every move in ``src/updates.py`` and ``tools/p6_e2f_updates.py`` returns a
:class:`~updates.Step` carrying ``log_q_forward`` and ``log_q_reverse``, and the acceptance is
formed in exactly one place, :func:`updates.log_acceptance`::

    ln A(C -> C') = min(0, ln rho(C') + ln q(C' -> C) - ln rho(C) - ln q(C -> C'))

with ``rho(C) = w(C)`` and **no** ``1/k!`` (finding F8-B).  The ``(k+1)`` lives in
``log_q_reverse``.  Two things have to be re-derived for the continuum, and both are recorded
here rather than assumed:

**M1 / M4 -- a density meeting a probability.**  The insertion branch proposes a *pair*
``(s, l)`` with joint density ``q(C -> C') = (1/2) (1/beta) p_l(l)`` with respect to
``ds dl``.  The removal branch picks one of the ``k+1`` segments of the *destination* uniformly,
which is a probability, ``q(C' -> C) = (1/2) (1/(k+1))``.  The asymmetry is intrinsic to a move
that changes the dimension of the state space, and it is exactly why the acceptance is not
``w'/w``.  Composing the two:

    ``A_ins = min(1, (w'/w) * beta / ((k+1) p_l(l)))``

**No Jacobian factor appears**, and this is worth stating because it is the place a continuum
port usually goes wrong.  The move is parametrised by ``(C, s, l)`` on the source side and by
``(C', i)`` on the destination side, where ``i`` is the index of the inserted segment.  The map
``(C, s, l) -> (C', i)`` is the identity on ``(C, i)`` composed with a shear in ``(s, l)`` --
it is triangular with unit diagonal blocks, so ``|det D| = 1``.  There is nothing to correct.

**Where the lattice ``h^{2k}`` went.**  On a lattice the target measure carries a cell volume
``h^{2(k_up+k_dn)}``, and the insertion proposal carries ``h^2`` of it.  In this code the cell
volume appears in *neither* factor, and the two omissions cancel exactly.  Checked in closed
form: the lattice proposal is ``q_ij = (1/2)(1/n_tau)(1/(n_tau-1))`` and the code's density
product is ``(1/2)(1/beta)(1/(beta-h))``; multiplied by ``h^2`` and divided by the lattice
probability ratio the two agree identically, because
``h^2 n_tau (n_tau - 1) / (beta (beta - h)) = beta(n_tau-1)/(beta(n_tau-1)) = 1``
using ``n_tau (beta - h) = beta (n_tau - 1)``.  So ``rho = w`` is correct in **both** domains,
which is the statement in ``local_weight``'s docstring and the reason the same
:class:`~local_weight.WeightModel` serves both.

**M2 shift -- the density is symmetric.**  ``delta`` is drawn from a set symmetric about zero,
and ``log_q_forward == log_q_reverse`` on the lattice because both sides are ``1/(2 N_delta)``;
in the continuum both sides are the *same density* ``1/(2 A)`` on ``[-A, A]``, so the shift
acceptance collapses to ``min(1, w'/w)`` identically.  ``ShiftMove`` already returns that.

**M3 / M3b complements -- deterministic involutions.**  ``q = q' = 1`` and ``A = min(1, w'/w)``.
The pair complement is not optional: at particle--hole symmetry the single-spin complement
cannot separate the two singly-occupied basins (finding F10).

**M4 split_merge -- M1 conjugated, not M1 reused as a density.**  ``M4`` is
``InsertRemoveMove`` conjugated by the complement involution ``K``:
``split(C; s, l) = K(K(C).with_inserted(s, l))``.  ``rho(K(C)) != rho(C)`` (K flips the
occupation, so both the interaction term and the determinant change), so the move must **not** be
justified as "M1 acting on the complement with an invariant weight".  What *is* true and is what
makes the conjugation legitimate is that ``K`` is an involution with ``|det DK| = 1``, so the
*densities* transfer term for term, while the *weight* is recomputed on the destination.  The
densities therefore mirror ``M1``'s::

    log_q_forward = log(1/2) + log(1/beta) + log p_l(l)      (split)
    log_q_reverse = log(1/2) - log(k + 1)

    log_q_forward = log(1/2) - log(k)                        (merge)
    log_q_reverse = log(1/2) + log(1/beta) + log p_l(g)

**The fully occupied sector ``k_sigma = 0, n_sigma = 1``.**  This is the sector the authorization
singles out, and the reason is structural rather than numerical: under ``M1`` it is *absorbing*
(no gap to insert into, no kink pair to remove), and under ``M2`` it is *void* (no kink to
shift).  Only ``M3``/``M3b`` and ``M4`` can move it.  Under ``M4`` it is not merely movable but
*maximally* so: ``K(full) = empty`` and the empty circle is a single gap whose two ends are
identified, so ``M4``'s split branch has **full support** there -- which is the entire point of
adding it (P6-E2F Task 2, finding: bottleneck was 0 of 4032 proposals from ``full`` before M4).
In the continuum the same statement holds with the counting measure replaced by Lebesgue: the
admissible ``(s, l)`` set for ``full`` is ``{0 <= s < beta, 0 < l < beta}`` up to the
measure-zero boundary ``s + l = beta``, so the split branch's total mass is ``1/2`` and the merge
branch contributes the other ``1/2`` to the void mass.  ``tests/test_p7a1_proposals.py``
integrates that mass and checks it against ``1/2``.

Canonical state keys
--------------------
P7-A0 document 3 §3 replaces ``SpinConfig.__eq__``/``__hash__`` as a state key, because they are
**bitwise** while ``K(K(C))`` differs from ``C`` by ``2.7e-04 * KINK_TOLERANCE``.  A bitwise key
therefore reports ``K o K != id`` on a set of measure zero that a cache would eventually hit.
:func:`sector_key` is the replacement: a key quantised at :data:`segments.KINK_TOLERANCE`.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from hybridization import Hybridization, TauCache
from local_weight import WeightModel
from model import Parameters
from sampler import lattice_kernel
from segments import KINK_TOLERANCE, Configuration, SpinConfig
from small_bath_ed import flat_band_discretisation
from updates import Grid, TruncatedExponential, UniformLength

__all__ = [
    "BATH_TYPES",
    "TIME_DOMAINS",
    "TAU_PROP_FRACTION",
    "CACHE_NODES",
    "ModelSpec",
    "Assembled",
    "assemble",
    "record_manifest",
    "sector_key",
    "configuration_key",
    "default_tau_prop",
]


# ---------------------------------------------------------------------------- axes

#: Bath models.  Adding a member is a **new physical model** and requires its own design and
#: validation; the finite-bath and continuous-bath `Delta(tau)` differ by 12 % max / 7.4 % rms at
#: `n_bath = 4` (P7-A §8.C), which is why they may never be pooled.
BATH_TYPES = ("finite_discrete", "continuous_flat")

#: Imaginary-time domains.  ``"continuous"`` means the update coordinates range over R, not h*Z.
TIME_DOMAINS = ("lattice", "continuous")

#: ``tau_prop = TAU_PROP_FRACTION * beta`` -- the default scale of the length proposal in the
#: continuum.  Chosen **a priori**, not tuned after seeing an acceptance rate: the proposal is
#: ``TruncatedExponential``, whose mean length is ``tau_prop``, and an inserted segment must fit
#: strictly inside a gap.  The gap structure at order ``k`` has gaps of typical length
#: ``beta/k``, so a proposal scale of ``beta/8`` matches the expected order of magnitude of the
#: gap it has to fit into.  ``tau_prop`` **cancels from the stationary measure** exactly -- the
#: ``beta / p_l(l)`` factor and the proposal's own normalisation cancel (see the module
#: docstring; the same statement is in ``LengthProposal``'s and ``TruncatedExponential``'s
#: docstrings).  A mis-set value costs acceptance rate and nothing else, which is why it is
#: recorded in the manifest as a *sampler* setting and not as a physics parameter.
TAU_PROP_FRACTION = 0.125

#: Default ``TauCache`` node count.  P2 measured ``~1e-9`` relative interpolation error at 4096
#: across the ``beta Gamma x D/Gamma`` grid of Test B2, against ``1.0e-10`` measured for the
#: production point in P7-A0.  ``None`` selects the exact kernel ``Hybridization.tau``, which is
#: ~190x slower per evaluation (P7-A0, replicated twice) and is reserved for validation runs.
CACHE_NODES = 4096


def default_tau_prop(beta: float) -> float:
    """``TAU_PROP_FRACTION * beta`` -- the a priori length-proposal scale (see the constant)."""
    return float(TAU_PROP_FRACTION) * float(beta)


# ---------------------------------------------------------------------------- the spec


@dataclass(frozen=True)
class ModelSpec:
    """A validated description of *which physical model in which time domain* a run is using.

    The load-bearing part is :meth:`__post_init__`'s cross-field rules.  They make it
    **impossible** to construct a spec that claims a continuous bath while carrying ``n_bath``,
    or a continuous time domain while carrying an ``h``.  That is not tidiness: ``n_bath = None``
    is the field that makes a stray ``flat_band_discretisation(D, gamma, spec.n_bath)`` fail
    loudly instead of quietly discretising the very thing that was supposed to be continuous.

    Parameters
    ----------
    bath_type, time_domain : str
        Members of :data:`BATH_TYPES` and :data:`TIME_DOMAINS`.  No default, no fallback.
    beta, gamma, D, U, eps_d : float
        Physical parameters in units of ``Gamma``.
    n_bath : int or None
        Number of discrete bath levels.  Meaningful **exactly** for
        ``bath_type == "finite_discrete"``.
    n_tau : int or None
        Lattice resolution.  Meaningful **exactly** for ``time_domain == "lattice"``.
    tau_prop : float or None
        Length-proposal scale.  Meaningful **exactly** for ``time_domain == "continuous"``.
    cache_nodes : int or None
        ``TauCache`` node count; ``None`` means the exact kernel.  Recorded because it is a
        *numerical* setting that changes the answer at the ``1e-9`` level, so it must travel with
        the result.
    """

    bath_type: str
    time_domain: str
    beta: float
    gamma: float
    D: float
    U: float
    eps_d: float
    n_bath: int | None = None
    n_tau: int | None = None
    tau_prop: float | None = None
    cache_nodes: int | None = CACHE_NODES

    def __post_init__(self) -> None:
        if self.bath_type not in BATH_TYPES:
            raise ValueError(
                f"bath_type {self.bath_type!r} is not one of {BATH_TYPES}; there is no default "
                f"and no fallback -- a bath model is a physical choice, not a setting"
            )
        if self.time_domain not in TIME_DOMAINS:
            raise ValueError(
                f"time_domain {self.time_domain!r} is not one of {TIME_DOMAINS}; there is no "
                f"default and no fallback"
            )
        if not self.beta > 0.0:
            raise ValueError(f"beta must be > 0, got {self.beta!r}")
        if self.gamma < 0.0:
            raise ValueError(f"gamma must be >= 0, got {self.gamma!r}")
        if self.D <= 0.0:
            raise ValueError(f"D must be > 0, got {self.D!r}")
        if self.U < 0.0:
            raise ValueError(f"U must be >= 0 (attractive case is out of scope), got {self.U!r}")

        # ---- each axis owns its own fields and may not borrow the other's
        if (self.bath_type == "finite_discrete") != (self.n_bath is not None):
            raise ValueError(
                f"n_bath is meaningful exactly for bath_type='finite_discrete'; got "
                f"bath_type={self.bath_type!r} with n_bath={self.n_bath!r}"
            )
        if (self.time_domain == "lattice") != (self.n_tau is not None):
            raise ValueError(
                f"n_tau is meaningful exactly for time_domain='lattice'; got "
                f"time_domain={self.time_domain!r} with n_tau={self.n_tau!r}"
            )
        if (self.time_domain == "continuous") != (self.tau_prop is not None):
            raise ValueError(
                f"tau_prop is meaningful exactly for time_domain='continuous'; got "
                f"time_domain={self.time_domain!r} with tau_prop={self.tau_prop!r}"
            )
        if self.time_domain == "lattice" and int(self.n_tau) < 2:
            raise ValueError(f"n_tau must be >= 2 on a lattice, got {self.n_tau!r}")
        if self.tau_prop is not None and not (
            0.0 < float(self.tau_prop) < self.beta
        ):
            raise ValueError(
                f"tau_prop must lie in (0, beta) = (0, {self.beta!r}), got {self.tau_prop!r}"
            )

    # ------------------------------------------------------------------ derived

    @property
    def h(self) -> float | None:
        """Lattice spacing, or ``None`` in the continuum -- never a fabricated number."""
        return (self.beta / int(self.n_tau)) if self.n_tau is not None else None

    @property
    def is_continuous_bath(self) -> bool:
        return self.bath_type == "continuous_flat"

    @property
    def is_continuous_time(self) -> bool:
        return self.time_domain == "continuous"

    def model_key(self) -> tuple:
        """The tuple embedded in every result record.

        Two records with different keys are **different physical models** and must never be
        pooled.  ``h`` is deliberately absent: it is not a physical parameter, and a lattice and
        a continuum run of the same bath are the same model at the level of this key only if
        they are also the same bath -- which :attr:`bath_type` already says.
        """
        return (
            self.bath_type, self.time_domain, float(self.beta), float(self.gamma),
            float(self.D), float(self.U), float(self.eps_d),
            None if self.n_bath is None else int(self.n_bath),
            None if self.n_tau is None else int(self.n_tau),
        )

    def parameters(self) -> Parameters:
        """The :class:`~model.Parameters` record for this spec (a `src/model.py` object)."""
        return Parameters(eps_d=float(self.eps_d), U=float(self.U), beta=float(self.beta),
                          gamma=float(self.gamma), D=float(self.D))

    def as_dict(self) -> dict:
        """Every field, with the derived ones **computed** rather than written as literals."""
        return {
            "bath_type": self.bath_type,
            "time_domain": self.time_domain,
            "beta": float(self.beta),
            "gamma": float(self.gamma),
            "D": float(self.D),
            "U": float(self.U),
            "eps_d": float(self.eps_d),
            "n_bath": None if self.n_bath is None else int(self.n_bath),
            "n_tau": None if self.n_tau is None else int(self.n_tau),
            "h": self.h,
            "tau_prop": None if self.tau_prop is None else float(self.tau_prop),
            "cache_nodes": None if self.cache_nodes is None else int(self.cache_nodes),
            "model_key": list(self.model_key()),
            "kernel": kernel_description(self),
            "bath": bath_description(self),
        }


def kernel_description(spec: ModelSpec) -> str:
    """The ``Delta(tau)`` evaluation actually used, **derived from the spec's own fields**.

    P7-A0's migration plan §3.3 identified the concrete hazard this replaces: ``ScanConfig``
    writes ``"kernel": "lattice_kernel(...)"`` as a *string literal*, so a continuum run reusing
    that schema would emit a record that *claims* a lattice kernel.  The record would be wrong
    before anyone misread it.  Deriving both descriptive strings from the same fields that built
    the model removes the class of error rather than the instance.
    """
    if spec.bath_type == "continuous_flat":
        base = f"Hybridization(beta={spec.beta:g}, Gamma={spec.gamma:g}, D={spec.D:g}).tau"
        if spec.time_domain == "lattice":
            return f"lattice_kernel({base}, beta={spec.beta:g}, n_tau={int(spec.n_tau)})"
        if spec.cache_nodes is None:
            return base + "  [exact, uncached]"
        return f"TauCache({base}, n_tau={int(spec.cache_nodes)})"
    base = (
        f"Hybridization.tau_discrete(eps_k, V_k) with "
        f"flat_band_discretisation(D={spec.D:g}, Gamma={spec.gamma:g}, "
        f"N_b={int(spec.n_bath)})"
    )
    if spec.time_domain == "lattice":
        return f"lattice_kernel({base}, beta={spec.beta:g}, n_tau={int(spec.n_tau)})"
    return f"memoize_kernel({base})  [continuous time, discrete bath]"


def bath_description(spec: ModelSpec) -> str:
    """How the conduction band is represented -- derived, never a literal (see above)."""
    if spec.bath_type == "continuous_flat":
        return (
            f"continuous flat band, rho(eps) = rho_0 on |eps| <= D, Gamma = pi rho_0 |V|^2 = "
            f"{spec.gamma:g}, D = {spec.D:g}; NO finite orbital set is used"
        )
    return (
        f"finite_discrete: {int(spec.n_bath)} bath orbitals from "
        f"flat_band_discretisation(D={spec.D:g}, Gamma={spec.gamma:g}, N_b={int(spec.n_bath)})"
    )


# ---------------------------------------------------------------------------- assembly


@dataclass(frozen=True)
class Assembled:
    """Everything :func:`assemble` produced, so nothing has to be rebuilt to describe a run.

    Attributes
    ----------
    model : WeightModel
        The target density ``rho(C) = w(C)``.  Identical machinery for both baths; it cannot
        tell which kind of callable it was handed, which is the point (P7-A0 document 2 §2).
    grid : Grid
        Lattice (``n_tau`` set) or continuum (``n_tau is None``).
    lengths : LengthProposal
        ``UniformLength(beta, n_tau)`` or ``TruncatedExponential(beta, tau_prop)``.
    eps_k, v_k : ndarray or None
        The bath orbitals -- **``None``** for the continuous bath, never a stand-in.
    kernel : callable
        The ``Delta(tau)`` the model is actually using, kept for provenance and for tests.
    """

    spec: ModelSpec
    model: WeightModel
    grid: Grid
    lengths: object
    eps_k: np.ndarray | None
    v_k: np.ndarray | None
    kernel: object
    note: str = ""

    @property
    def params(self) -> Parameters:
        return self.model.params


def assemble(spec: ModelSpec) -> Assembled:
    """Build ``(model, grid, length proposal, bath)`` for ``spec`` -- the only assembly point.

    **No ``else`` branch and no default.**  An incoherent spec is rejected by
    :class:`ModelSpec` before it gets here, and every branch below is selected by an explicit
    field.  A reader who wants to reproduce an accepted P5/P6 number constructs
    ``bath_type="finite_discrete", time_domain="lattice"`` and gets the old behaviour exactly,
    because this function then executes the same three lines ``phase_scan.build_model`` executes.
    """
    params = spec.parameters()
    eps_k = v_k = None
    note = ""

    if spec.bath_type == "continuous_flat":
        hyb = Hybridization(spec.beta, gamma=spec.gamma, D=spec.D)
        if spec.time_domain == "lattice":
            # The control run: the *continuous* bath sampled on a lattice.  Same bath as the
            # target, so a comparison against it isolates the time-domain axis alone.
            kernel = lattice_kernel(hyb.tau, spec.beta, int(spec.n_tau))
            note = "continuous_flat x lattice -- the time-domain control"
        elif spec.cache_nodes is None:
            kernel = hyb.tau
            note = "exact kernel, uncached"
        else:
            kernel = TauCache(hyb, n_tau=int(spec.cache_nodes))
            note = "TauCache (interpolated; error is measured, not assumed)"
    elif spec.bath_type == "finite_discrete":
        eps_k, v_k = flat_band_discretisation(spec.D, spec.gamma, int(spec.n_bath))
        hyb = Hybridization(spec.beta, gamma=spec.gamma, D=spec.D)
        raw = (lambda t: hyb.tau_discrete(eps_k, v_k, t))
        if spec.time_domain == "lattice":
            kernel = lattice_kernel(raw, spec.beta, int(spec.n_tau))
        else:
            # `lattice_kernel` snaps to h*Z and raises off-lattice by construction; it is not
            # usable here and is not used.  `memoize_kernel` caches a pure function of a float.
            from sampler import memoize_kernel

            kernel = memoize_kernel(raw)
            note = "discrete bath in continuous time -- coherent, not proposed for production"
    else:  # pragma: no cover - ModelSpec already refuses this
        raise ValueError(f"unhandled bath_type {spec.bath_type!r}")

    model = WeightModel(params, kernel, kernel)

    if spec.time_domain == "continuous":
        grid = Grid(spec.beta)
        lengths = TruncatedExponential(spec.beta, float(spec.tau_prop))
    elif spec.time_domain == "lattice":
        grid = Grid(spec.beta, int(spec.n_tau))
        lengths = UniformLength(spec.beta, int(spec.n_tau))
    else:  # pragma: no cover - ModelSpec already refuses this
        raise ValueError(f"unhandled time_domain {spec.time_domain!r}")

    return Assembled(spec=spec, model=model, grid=grid, lengths=lengths,
                     eps_k=eps_k, v_k=v_k, kernel=kernel, note=note)


# ---------------------------------------------------------------------------- record schema


def record_manifest(spec: ModelSpec, **extra) -> dict:
    """The per-run manifest: the model key **first**, then the derived descriptions.

    P7-A0's migration plan §6.4 states the obligation: *"No result may be written before its
    model key."*  A run whose records cannot state their own model cannot be pooled or audited
    afterwards, so this is a precondition of any sampling, not a follow-up.
    """
    out = dict(spec.as_dict())
    out["record"] = "manifest"
    out["units"] = "all energies in units of Gamma; beta and tau in 1/Gamma"
    out["convention"] = CONVENTION_NOTE
    out.update(extra)
    return out


#: Shipped into every record of this stage.  Two statements, both of which have been wrong in
#: this project's history and so are written down rather than assumed.
CONVENTION_NOTE = (
    "Continuous-bath, continuous-time CT-HYB for the single-orbital Anderson impurity model. "
    "The conduction band is a CONTINUOUS flat band, |eps| <= D, rho(eps) = rho_0, "
    "Gamma = pi rho_0 |V|^2; no finite set of bath orbitals is used anywhere in the production "
    "path. Segment endpoints are real numbers on the imaginary-time circle; nothing is rounded "
    "to a hidden time grid. M_loc^2 = <(n_up - n_dn)^2> = l_single / beta is measured from the "
    "cancellation-free single-occupancy time, never from l_up + l_dn - 2 l_up_dn and never from "
    "a product of impurity Green's functions. <S_z> = 0 identically (h = 0) and is never an "
    "order parameter. Any boundary in the (X, Y) plane is a crossover."
)


# ---------------------------------------------------------------------------- state keys


def sector_key(sector: SpinConfig, quantum: float = KINK_TOLERANCE) -> tuple:
    """A **tolerance-canonicalised** key for one spin sector.

    ``SpinConfig.__eq__``/``__hash__`` are bitwise, and P7-A0 measured that ``K(K(C))`` differs
    from ``C`` by ``2.7e-04 * KINK_TOLERANCE`` -- so a bitwise key reports ``K o K != id`` and a
    cache keyed on it eventually misses on a state it should hit.  This key quantises every
    coordinate at ``quantum * beta`` (the same constant the canonical-form invariant uses, see
    :data:`segments.KINK_TOLERANCE`) and drops coordinates that collapse to the same cell, which
    is the replacement instrument named in P7-A0's validation plan §3.

    ``quantum`` is a *stated* parameter, not a hidden one, so a caller that wants a bitwise key
    can ask for ``quantum=0`` and get the old behaviour explicitly.
    """
    beta = float(sector.beta)
    if quantum <= 0.0:
        return (round(beta, 15), bool(sector.is_full), int(sector.k),
                tuple(np.round(sector.starts, 15)),
                tuple(np.round(sector.lengths, 15)))
    q = quantum * beta
    if sector.k == 0:
        return (round(beta, 15), bool(sector.is_full), 0, (), ())
    starts = np.round(sector.starts / q).astype(np.int64)
    lengths = np.round(sector.lengths / q).astype(np.int64)
    # Two kinks closer than `quantum` are the same kink, so cells can coincide after rounding;
    # collapse them, which is exactly what the canonical-form rule does in exact arithmetic.
    starts, lengths = _collapse(starts, lengths)
    return (round(beta, 15), bool(sector.is_full), int(sector.k),
            tuple(int(v) for v in starts), tuple(int(v) for v in lengths))


def _collapse(starts: np.ndarray, lengths: np.ndarray):
    """Drop zero-length cells and merge touching ones, in the quantised representation."""
    out_s, out_l = [], []
    for s, l in zip(starts.tolist(), lengths.tolist()):
        if l <= 0:
            continue
        if out_s and s <= out_s[-1] + out_l[-1]:
            out_l[-1] = max(out_l[-1], s + l - out_s[-1])
        else:
            out_s.append(s)
            out_l.append(l)
    return np.asarray(out_s, dtype=np.int64), np.asarray(out_l, dtype=np.int64)


def configuration_key(config: Configuration, quantum: float = KINK_TOLERANCE) -> tuple:
    """``(key_up, key_dn)`` -- the full-configuration key built from :func:`sector_key`."""
    return (sector_key(config.spin("up"), quantum), sector_key(config.spin("dn"), quantum))
