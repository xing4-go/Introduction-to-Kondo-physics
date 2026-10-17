"""P5: the ``(x, y)`` local-moment crossover scan driver.

What this module is
-------------------
A *driver*, not a solver.  The physics is entirely in ``local_weight``/``sampler``/``observables``,
all of which P3 and P4 validated.  This module does four things and nothing else:

1. maps the spec's scan coordinates ``(x, y)`` onto Hamiltonian parameters
   (:func:`point_of`), with the map's domain enforced rather than assumed;
2. runs the validated sampler at one point and reduces the chains to the spec §6 observables
   (:func:`run_point`);
3. evaluates the Hartree--Fock reference at the *same* parameters (:func:`hf_comparison`) so the
   comparison in the maps is between identical Hamiltonians and not between two approximations of
   different ones;
4. writes one JSON record per completed point, appended as it finishes (:func:`run_scan`), so an
   interrupted scan resumes without repeating work.

The scan coordinates
--------------------
``x = -eps_d / U`` and ``y = U / Gamma``, with ``Gamma`` held at :data:`GAMMA` as the energy unit
so that ``U = y Gamma`` and ``eps_d = -x U``.  ``x`` runs over ``[0, 1]``, and the three landmarks
on it are *not* where they are often assumed to be:

===========  ==========  ==========================================================
``x``        ``eps_d``   what is there
===========  ==========  ==========================================================
``0``        ``0``       empty/single degeneracy.  ``n_d < 1``: the mixed-valence,
                         ``n < 1`` side, where the Kondo scale is largest.
``1/2``      ``-U/2``    particle--hole symmetric.  ``n_d = 1`` exactly, ``w(C) = w(C_bar)``.
``1``        ``-U``      single/double degeneracy.  ``n_d > 1``.
===========  ==========  ==========================================================

``x = 0`` is **not** the particle--hole symmetric point (that is ``x = 1/2``), and ``x = 1`` is
**not** the empty-orbital limit.  Atomic-limit occupation confirms the table: at ``eps_d = 0`` and
at ``eps_d = -U`` the single and one other charge state are degenerate, giving ``n_d = 2/3`` and
``n_d = 4/3`` respectively in the atomic limit, while ``eps_d = -U/2`` gives ``n_d = 1``.

``y > 0`` is required strictly, not merely preferred.  ``AGENTS.md`` forbids converting
``x -> eps_d = -x U`` at ``U = 0``, where the map degenerates and ``x`` stops carrying information
(the ``U = 0`` slice is a separate calculation, done in ``tests/test_p4_finite_bath_ed.py``).  A
``y = 0`` point is therefore rejected here at construction time rather than silently sampling a
slab of identical Hamiltonians.

What is deliberately *not* here
-------------------------------
No plotting: ``src/`` must never import ``matplotlib``.  The figures live in ``tools/``.  No
``C_zz(tau)``: the scan needs the four scalar maps of spec §8, and ``tau``-resolved correlators
would require ``keep_configs=True`` at every point, which is real memory for no gain here.  No
Kondo spectral function: spec §8 forbids claiming a Kondo resonance without computing one, so this
module computes none and claims none.
"""

from __future__ import annotations

import json
import os
import time
from dataclasses import dataclass

import numpy as np

from hartree_fock import analytic_critical_line
from hartree_fock import solve as hf_solve
from hybridization import Hybridization
from local_weight import WeightModel
from model import Parameters
from observables import Observables, observables_from_chains
from sampler import _STREAMS, Sampler, lattice_kernel
from small_bath_ed import flat_band_discretisation
from updates import Grid, UniformLength

__all__ = [
    "CONVENTION_NOTE",
    "HF_CAVEAT",
    "GAMMA",
    "D_BAND",
    "N_BATH",
    "X_VALUES",
    "Y_VALUES",
    "Point",
    "ScanConfig",
    "coarse_grid",
    "hf_comparison",
    "point_of",
    "read_scan",
    "run_point",
    "run_scan",
    "_check_sign",
]

#: Hybridization strength.  Held fixed as the energy unit so that ``y = U/Gamma`` is a statement
#: about ``U`` alone and the whole scan shares one bath quadrature regime.  Grading the ``Delta``
#: quadrature is a *P2* obligation (finding F1) and is done there at ``D/Gamma = 10``; changing
#: ``Gamma`` across the scan would silently move points in and out of that validated regime.
GAMMA = 1.0

#: Conduction-band half-width.  ``D/Gamma = 10`` is the ratio the P2 quadrature grading and the P4
#: finite-bath ED benchmark both used.
D_BAND = 10.0

#: Number of discrete bath levels from :func:`flat_band_discretisation`.  Four is enough to carry
#: the flat band's weight without making the ``(N_b + k) x (N_b + k)`` determinant the bottleneck;
#: the P4 ED benchmark validated the four observables against the *same* discretisation at
#: ``N_b = 2``, so the discretisation itself is not an unvalidated ingredient.
N_BATH = 4

#: Spec §8: "Start with a coarse grid and increase resolution only when statistical and systematic
#: errors are controlled."  Five values on each axis -- the ends and midpoint of ``x``, and a
#: ladder in ``y`` spanning the mixed-valence to the strong-coupling side of ``U/Gamma ~ 1``.
X_VALUES = (0.0, 0.25, 0.5, 0.75, 1.0)
Y_VALUES = (1.0, 2.0, 3.0, 4.0, 6.0)

#: Shipped verbatim into every result file.  The maps in spec §8 are a *crossover* map; ``x`` is a
#: control parameter, not an order parameter, and nothing here locates a phase boundary.
CONVENTION_NOTE = (
    "Local-moment crossover map. x = -eps_d/U and y = U/Gamma are control parameters, not order "
    "parameters; <S_z> = 0 identically at every point (h = 0, no symmetry breaking) and is never "
    "an order parameter. Any apparent boundary is a crossover, and the Hartree-Fock critical line "
    "reported alongside is a mean-field artefact shown for comparison, not evidence for a "
    "transition. No Kondo spectral resonance is claimed: no dynamical spectral function was "
    "computed."
)


# ---------------------------------------------------------------------------- coordinates


@dataclass(frozen=True)
class Point:
    """One parameter point, with every number the sampler needs already resolved."""

    x: float
    y: float
    eps_d: float
    U: float
    gamma: float
    D: float
    beta: float
    n_tau: float

    @property
    def h(self) -> float:
        """Lattice spacing ``beta / n_tau``."""
        return self.beta / self.n_tau

    @property
    def key(self) -> str:
        """Stable identifier used as the checkpoint key.  Six decimals is far finer than any
        grid this module generates and keeps the file readable."""
        return f"x={self.x:.6f},y={self.y:.6f}"

    def as_dict(self) -> dict:
        d = {
            "x": self.x, "y": self.y, "eps_d": self.eps_d, "U": self.U,
            "gamma": self.gamma, "D": self.D, "beta": self.beta, "n_tau": int(self.n_tau),
        }
        d["h"] = self.h
        d["units"] = "all energies in units of Gamma; beta in 1/Gamma"
        return d


def point_of(x: float, y: float, beta: float, n_tau: int, gamma: float = GAMMA,
             D: float = D_BAND) -> Point:
    """``(x, y, beta, n_tau)`` -> :class:`Point` via ``U = y Gamma``, ``eps_d = -x U``.

    The domain is enforced here.  ``x`` outside ``[0, 1]`` is not a scan coordinate this module
    defines, and ``y <= 0`` is refused because ``x -> eps_d = -x U`` carries no information at
    ``U = 0`` (``AGENTS.md``); both are errors rather than warnings, since a silently clamped scan
    would produce a map with points that do not mean what their axis label says.
    """
    x, y = float(x), float(y)
    if not 0.0 <= x <= 1.0:
        raise ValueError(f"x = -eps_d/U must lie in [0, 1], got {x!r}")
    if not y > 0.0:
        raise ValueError(
            f"y = U/Gamma must be > 0, got {y!r}; the U = 0 slice is a separate calculation and "
            f"the x -> eps_d = -x U map degenerates there (AGENTS.md)"
        )
    U = y * float(gamma)
    return Point(
        x=x, y=y, eps_d=-x * U, U=U, gamma=float(gamma), D=float(D),
        beta=float(beta), n_tau=float(n_tau),
    )


def coarse_grid(x_values=X_VALUES, y_values=Y_VALUES, beta: float = 10.0,
                n_tau: int = 32, gamma: float = GAMMA, D: float = D_BAND) -> list:
    """The coarse spec §8 grid, as a list of :class:`Point`, ``x`` fastest."""
    return [point_of(x, y, beta, n_tau, gamma, D) for y in y_values for x in x_values]


# ---------------------------------------------------------------------------- one point


@dataclass
class ScanConfig:
    """Everything about *how* a scan was run, recorded once and echoed into every record."""

    beta: float = 10.0
    n_tau: int = 32
    gamma: float = GAMMA
    D: float = D_BAND
    n_bath: int = N_BATH
    amplitude: float = 2.0
    p_complement: float = 1.0
    seeds: tuple = (101, 102)
    n_therm: int = 4000
    #: 20 000 per chain, from a stated statistical reason and not chosen to make a discrepancy go
    #: away: the slowest mapped observable is ``chi_loc``, whose measured ``tau_int`` on this grid
    #: runs to ~90 sweeps (corner probe, 2 chains x 3 000 measurements), so 20 000 gives
    #: ``N_eff ~ 110`` per chain and an error of ``~0.1 sigma_chi``.  At 3 000 the same point gave
    #: ``N_eff ~ 20``, where the AR1 ``tau_int`` estimator is itself unreliable.  The per-point
    #: cross-chain ``chi2/dof`` is recorded alongside every result so that this choice is auditable
    #: rather than trusted.
    n_meas: int = 20000
    measure_every: int = 1
    rng: str = "numpy.random.PCG64(SeedSequence(seed).spawn(n))"

    def as_dict(self) -> dict:
        return {
            "rng_streams": list(_STREAMS),
            "beta": self.beta, "n_tau": self.n_tau, "h": self.beta / self.n_tau,
            "gamma": self.gamma, "D": self.D, "n_bath": self.n_bath,
            "amplitude": self.amplitude, "p_complement": self.p_complement,
            "seeds": list(self.seeds), "n_therm": self.n_therm, "n_meas": self.n_meas,
            "measure_every": self.measure_every,
            "sweeps_per_chain": self.n_therm + self.n_meas * self.measure_every,
            "rng": self.rng,
            "kernel": "lattice_kernel(Hybridization.tau_discrete(eps_k, V_k), beta, n_tau)",
            "bath": f"flat_band_discretisation(D={self.D}, Gamma={self.gamma}, N_b={self.n_bath})",
            "convention": CONVENTION_NOTE,
        }


def _estimate_dict(est) -> dict:
    """``Estimate`` -> plain dict, with the fields the project's reproducibility rule names."""
    return {
        "value": float(est.value),
        "error": float(est.error),
        "tau_int": float(getattr(est, "tau_int", float("nan"))),
        "n_eff": float(getattr(est, "n_eff", float("nan"))),
        "n_samples": int(getattr(est, "n_samples", 0)),
        "binning_error": float(getattr(est, "binning_error", float("nan"))),
        "status": str(getattr(est, "status", "")),
    }


def _observables_dict(obs: Observables) -> dict:
    return {
        "n_up": _estimate_dict(obs.n_up),
        "n_dn": _estimate_dict(obs.n_dn),
        "n_d": {"value": float(obs.n_d), "error": float(np.hypot(obs.n_up.error, obs.n_dn.error))},
        "D_occ": _estimate_dict(obs.double_occupancy),
        "M_loc^2": _estimate_dict(obs.local_moment_squared),
        "chi_loc": _estimate_dict(obs.chi_loc_segments),
        "C_eff": float(obs.c_eff),
        "order_up": _estimate_dict(obs.order_up),
        "order_dn": _estimate_dict(obs.order_dn),
    }


def _acceptance_dict(rates: dict) -> dict:
    """``{(move, spin): {...}}`` -> ``{"move/spin": {...}}``, with the tuple key flattened.

    ``void`` is carried through rather than folded into the denominator: a void proposal is a
    geometry the move forbids, not a rejected one, and ``acceptance_rates`` reports both rates for
    that reason.  The key is a string because JSON has no tuple keys and a silently stringified
    ``"('m1', 'up')"`` is worse to read than a deliberate ``"m1/up"``.
    """
    return {
        f"{move}/{spin}": {k: (int(v) if isinstance(v, int) else float(v)) for k, v in d.items()}
        for (move, spin), d in rates.items()
    }


def build_model(point: Point, config: ScanConfig):
    """``(model, eps_k, V_k)`` for one point -- the *only* place the Hamiltonian is assembled.

    ``run_point`` and :func:`hf_comparison` both go through here, so the CT-HYB chain and the
    Hartree--Fock reference are guaranteed to describe the same ``eps_d``, ``U``, ``beta``,
    ``Gamma`` and ``D``.  That is the whole point of putting it in one function: a comparison built
    from two independently assembled parameter sets is a comparison that can silently become two
    different Hamiltonians.
    """
    eps_k, v_k = flat_band_discretisation(point.D, point.gamma, config.n_bath)
    hyb = Hybridization(point.beta, gamma=point.gamma, D=point.D)
    kernel = lattice_kernel(lambda t: hyb.tau_discrete(eps_k, v_k, t), point.beta, int(point.n_tau))
    params = Parameters(eps_d=point.eps_d, U=point.U, beta=point.beta,
                        gamma=point.gamma, D=point.D)
    return WeightModel(params, kernel, kernel), eps_k, v_k


def run_point(point: Point, config: ScanConfig) -> dict:
    """Sample one point and return its record.

    One ``Sampler`` per seed, all seeds sharing the grid, lengths and amplitude so that the chains
    differ only in their RNG stream -- which is what makes ``chi2_over_chains`` a test of
    convergence rather than of a parameter mismatch.  ``p_complement`` is forced positive by the
    default config: at ``p_complement = 0`` the ``k = 0, n = 1`` sector is unreachable and the chain
    samples a restricted measure (``Sampler``'s docstring), which at these ``eps_d`` is not a small
    effect.
    """
    model, _, _ = build_model(point, config)
    grid = Grid(point.beta, int(point.n_tau))
    lengths = UniformLength(point.beta, int(point.n_tau))

    t0 = time.time()
    chains = []
    for seed in config.seeds:
        chains.append(
            Sampler(model, grid, lengths, config.amplitude,
                    seed=int(seed), p_complement=config.p_complement)
            .run(n_therm=config.n_therm, n_meas=config.n_meas,
                 measure_every=config.measure_every)
        )

    n_negative = int(sum(ch.n_negative_sign for ch in chains))
    obs = observables_from_chains(chains)
    # Before any estimator is built on them.  See _check_sign.
    _check_sign(point, n_negative, float(obs.mean_sign.value))

    record = {
        "key": point.key,
        "params": point.as_dict(),
        "config": config.as_dict(),
        "observables": _observables_dict(obs),
        "sign": _estimate_dict(obs.mean_sign),
        "n_negative_sign": n_negative,
        "acceptance": _acceptance_dict(obs.acceptance),
        "order_histogram": {
            spin: [int(v) for v in chains[0].order_histogram(spin)] for spin in ("up", "dn")
        },
        "chi2_over_chains": {
            name: {"chi2": float(d["chi2"]), "dof": int(d["dof"]), "ratio": float(d["ratio"]),
                   "p": float(d["p"])}
            for name, d in obs.chi2_over_chains.items()
        },
        "hf": hf_comparison(point, config),
        "wall_seconds": round(time.time() - t0, 2),
    }
    record["validation"] = _validation(obs, chains, n_negative, config)
    return record


def _check_sign(point: Point, n_negative: int, mean_sign: float) -> None:
    """Stop the scan on a negative weight, rather than recording one and carrying on.

    ``AGENTS.md`` is unambiguous: *"Never silently discard negative weights.  Track ``<sign>``;
    ``<sign> < 1`` for this model means a bug, not physics -- stop."*  Recording the violation in
    the output and continuing would be the silent part of "silently discard": the map would be
    produced, some of its points would be reweighted by a sign that should not exist, and the only
    trace would be a field nobody reads.

    So this raises.  The checkpoint survives -- ``run_scan`` flushes and ``fsync``\\ s each finished
    point before starting the next -- so stopping loses at most the point in flight, and the
    exception names the point so the cause can be found.

    Split out as a function so it can be tested directly: no parameter of this model produces a
    negative weight, so a test that waited for one would never run.
    """
    if n_negative == 0 and mean_sign > 0.0:
        return
    raise AssertionError(
        f"{point.key}: <sign> = {mean_sign!r} with {n_negative} negative-weight "
        f"configuration(s).  At h = 0 the spec §3.5 prediction is w(C) >= 0 for every "
        f"configuration, so a negative weight here is a convention or kernel error, not physics "
        f"(AGENTS.md: '<sign> < 1 for this model means a bug, not physics -- stop').  The scan "
        f"has stopped; completed points are in the checkpoint file."
    )


#: Moves that must propose something at every point for the chain to be ergodic over the sectors
#: that matter.  If any of these has ``proposed == 0`` the point has not sampled what it claims to.
_REQUIRED_MOVES = (
    "insert_remove/up", "insert_remove/dn", "shift/up", "shift/dn",
    "complement/up", "complement/dn", "pair_complement/both",
)


def _validation(obs: Observables, chains: list, n_negative: int, config: ScanConfig) -> dict:
    """What is checkable *at one parameter point*, recorded beside the numbers it qualifies.

    The project's reproducibility rule asks every result file to carry "the validation status of
    every mandatory test at that parameter point".  That phrasing does not survive contact with
    what the tests are: A/B0/B2/D2/E1/F/G1/H validate the *solver* -- the kernel, the detailed
    balance, the statistics machinery -- and their status is a property of the code revision, not
    of whether ``x = 0.25``.  Re-running the suite at each of 25 points would assert the same thing
    25 times and would say nothing about the point.

    So this block records the checks that genuinely are point-specific, and states plainly that the
    suite status is global.  What is point-specific:

    * ``sign_is_exactly_one`` -- ``<sign> = 1`` to the last bit.  A negative weight in this model
      is a bug and never physics (``AGENTS.md``); any departure is a hard failure, not a flag.
    * ``moves_all_proposing`` -- every required move proposed at least once, so the chain actually
      explored the sectors it reports on.  ``p_complement = 0`` makes ``k = 0, n = 1`` unreachable
      (``Sampler``'s docstring); this is the check that catches that class of mistake.
    * ``order_covers_zero`` -- ``k = 0`` occurred for both spins, the same trap from the other side.
    * ``chi2_max_ratio`` -- the worst cross-chain reduced ``chi^2``.  Reported, **not** used as a
      pass/fail gate: two chains at the slowest observable's ``N_eff`` give a noisy statistic, so a
      large value is a prompt to look at ``N_eff`` rather than proof of a bad point.  Every point's
      value is in the file precisely so a reader can judge.
    """
    acceptance = _acceptance_dict(obs.acceptance)
    hist = {spin: [int(v) for v in chains[0].order_histogram(spin)] for spin in ("up", "dn")}
    ratios = {name: float(d["ratio"]) for name, d in obs.chi2_over_chains.items()}
    return {
        "sign_is_exactly_one": bool(n_negative == 0 and obs.mean_sign.value == 1.0),
        "mean_sign": float(obs.mean_sign.value),
        "n_negative_sign": int(n_negative),
        "moves_all_proposing": bool(
            all(acceptance.get(m, {}).get("proposed", 0) > 0 for m in _REQUIRED_MOVES)
        ),
        "order_covers_zero": bool(hist["up"][0] > 0 and hist["dn"][0] > 0),
        "chi2_max_ratio": max(ratios.values()) if ratios else None,
        "chi2_over_chains": ratios,
        "chains": len(chains),
        "samples_per_chain": int(config.n_meas),
        "suite": (
            "The mandatory suite (A, B0-B3, C, D1-D3, E1-E4, F, G1-G4, H) validates the solver and "
            "is a property of the code revision, not of the parameter point; it is not re-run per "
            "point.  See docs/P5_stage_report.md for the run and its result.  The fields above are "
            "the point-specific checks."
        ),
        "note": "negative weights are a bug in this model, never physics (AGENTS.md)",
    }


# ---------------------------------------------------------------------------- HF reference


#: Shipped into every HF block.  The distinction it draws is the one that decides whether the HF
#: panel is a reference or a trap.
HF_CAVEAT = (
    "The HF boundary used in the maps is U_c from linear stability, U N_0(E_d) = 1 (spec eq. 4.4), "
    "and nothing else -- located analytically, never by watching a damped fixed-point iteration "
    "(finding F4). polarised_root_exists is a SEPARATE observation and is NOT a transition: the "
    "polarised seed converges to a self-consistent root at points the linear-stability criterion "
    "calls stable. Measured counterexample: x = 0.25, y = 6 (eps_d = -1.5, U = 6) has no U_c at "
    "any U from eq. 4.4 and a polarised root with m = 0.343. Root existence is not a phase "
    "boundary, and in any case a mean-field boundary is not a boundary of the interacting model."
)


def hf_comparison(point: Point, config: ScanConfig) -> dict:
    """Hartree--Fock at the *same* point, for the spec §8 comparison panels.

    This is a benchmark reference and is evaluated entirely separately from the chain: it never
    touches a ``Sampler``, a ``Chain`` or a determinant, and nothing in the sampling path can reach
    it (``AGENTS.md``: "No Hartree--Fock inside the CT-HYB solver").  Both seeds are solved -- the
    symmetric one and a polarised one -- because running only one seed would make the reported ``m``
    an artefact of the seed rather than a property of the reference.

    **Two different statements live in this dict and the field names keep them apart.**
    ``U_c_linear_stability``/``above_U_c`` are the spec eq. 4.4 criterion; ``polarised_root_exists``
    is whether the polarised seed found *a* self-consistent root.  They disagree: at ``x = 0.25``,
    ``U = 6`` the polarised root exists (``m = 0.343``) while eq. 4.4 excludes an instability at
    any ``U``.  Reporting the second as though it were the first would be exactly the error
    ``AGENTS.md`` names -- treating a criterion as a phase boundary.  The maps use the first.

    ``M_loc^2`` for the reference is ``n_up + n_dn - 2 n_up n_dn``, the same closed form the chain
    measures from segment lengths; at the mean-field level the two spin sectors are independent, so
    this is the reference's own value and not an imported one.
    """
    sym = hf_solve(point.eps_d, point.U, point.beta, gamma=point.gamma, D=point.D)
    pol = hf_solve(point.eps_d, point.U, point.beta, gamma=point.gamma, D=point.D,
                   seed=(0.9, 0.1))
    # ``analytic_critical_line`` returns NaN outside the mean-field wedge: the instability is a
    # band of half-width 1/(2 pi) in x centred on 1/2, not a line, and outside it there is no
    # instability at any U.  NaN is recorded as an explicit ``None`` rather than as a missing key,
    # so a consumer cannot mistake "undefined" for "not yet computed".
    u_c = analytic_critical_line(point.x, gamma=point.gamma)
    u_c = None if (u_c is None or not np.isfinite(u_c)) else float(u_c)
    return {
        "symmetric": _hf_dict(sym),
        "polarised_seed": _hf_dict(pol),
        "U_c_linear_stability": u_c,
        "above_U_c": bool(u_c is not None and point.U > u_c),
        "polarised_root_exists": bool(abs(pol.m) > 1e-6),
        "caveat": HF_CAVEAT,
    }


def _hf_dict(res) -> dict:
    n_up, n_dn = float(res.n_up), float(res.n_dn)
    return {
        "n_up": n_up, "n_dn": n_dn, "n_d": n_up + n_dn,
        "D_occ": n_up * n_dn,
        "M_loc^2": n_up + n_dn - 2.0 * n_up * n_dn,
        "m": float(res.m),
        "converged": bool(res.converged),
        "residual": float(res.residual),
        "n_iter": int(res.n_iter),
    }


# ---------------------------------------------------------------------------- scan + checkpoint


def _shard(points: list, index: int, count: int) -> list:
    """``count`` interleaved shards, so any shard's points span the whole grid.

    Interleaved rather than contiguous on purpose: a contiguous split would give one worker an
    entire ``y`` band, and if the workers were ever unevenly loaded the completed map would be
    ragged in a correlated way rather than uniformly partial.
    """
    if count < 1:
        raise ValueError("shard count must be >= 1")
    if not 0 <= index < count:
        raise ValueError(f"shard index {index} outside [0, {count})")
    return points[index::count]


def read_scan(path: str) -> dict:
    """Read a checkpoint file into ``{"manifest": {...}, "points": {key: record}}``.

    Tolerates a truncated final line -- a scan killed mid-write must not be unreadable, which is
    the entire reason the file is line-delimited rather than one JSON document.
    """
    manifest, points = None, {}
    if not os.path.exists(path):
        return {"manifest": manifest, "points": points}
    with open(path, "r", encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            try:
                obj = json.loads(line)
            except json.JSONDecodeError:
                continue  # a partially written trailing line
            if obj.get("record") == "manifest":
                manifest = obj
            elif "key" in obj:
                points[obj["key"]] = obj
    return {"manifest": manifest, "points": points}


def run_scan(points: list, config: ScanConfig, path: str, *, shard: tuple = (0, 1),
             limit: int | None = None, progress: bool = True) -> dict:
    """Run every point whose key is not already in ``path``, appending records as they finish.

    ``shard = (index, count)`` runs an interleaved subset, which is how the scan is split across
    the two concurrent workers the resource rules allow; each shard writes its own file, and the
    two are merged by reading both.  ``limit`` caps the number of *new* points, so a long scan can
    be advanced in bounded increments rather than in one unbounded loop.
    """
    existing = read_scan(path)
    todo = [p for p in _shard(list(points), shard[0], shard[1]) if p.key not in existing["points"]]
    if limit is not None:
        todo = todo[: int(limit)]

    done = 0
    mode = "a" if (existing["manifest"] is not None or os.path.exists(path)) else "w"
    with open(path, mode, encoding="utf-8") as fh:
        if existing["manifest"] is None:
            fh.write(json.dumps({"record": "manifest", "config": config.as_dict()},
                                sort_keys=True) + "\n")
            fh.flush()
        for point in todo:
            record = run_point(point, config)
            fh.write(json.dumps(record, sort_keys=True) + "\n")
            fh.flush()
            os.fsync(fh.fileno())
            done += 1
            if progress:  # pragma: no cover - console only
                o = record["observables"]
                print(
                    f"  [{done}/{len(todo)}] {point.key}  h={point.h:.4f}  "
                    f"n_d={o['n_d']['value']:.4f}  D_occ={o['D_occ']['value']:.4f} "
                    f"+- {o['D_occ']['error']:.4f}  M_loc^2={o['M_loc^2']['value']:.4f} "
                    f"+- {o['M_loc^2']['error']:.4f}  chi_loc={o['chi_loc']['value']:.4f}  "
                    f"<sign>={record['sign']['value']:.6f}  "
                    f"({record['wall_seconds']:.0f}s)",
                    flush=True,
                )
    return {"completed": done, "remaining": len(todo) - done, "path": path,
            "total_in_file": len(read_scan(path)["points"])}
