"""P7-A0 -- architecture audit for a continuous bath and continuous imaginary time.

This tool produces the *evidence* behind ``docs/P7_A0_*.md``.  It implements no new solver and
runs no Markov chain: every block below either inspects existing code statically or evaluates
existing functions on explicit inputs.  That is what an architecture audit can honestly produce
before P7-A1 is authorized.

Blocks
------
A. ``static_audit``    -- for each component the authorization names (Grid, UniformLength,
                          lattice_kernel, insert_remove, shift, complement, pair_complement,
                          split_merge) and for the determinant/weight/measurement chain, list the
                          lattice tokens actually present, so "which components assume discrete
                          imaginary-time coordinates" is answered by line numbers and not by
                          impression.
B. ``kernel``          -- the continuous hybridization kernel against every limit section 2 names
                          (endpoint, antiperiodicity, symmetry, high-frequency asymptotics, the
                          ``1/tau`` bulk), the mutual agreement of its three independent
                          quadratures, the measured interpolation error of ``TauCache`` at the
                          production parameters, and the cost per evaluation of every available
                          kernel route.
C. ``proposals``       -- the proposal densities: that ``Grid.log_position_density`` and the two
                          ``LengthProposal.pdf`` are the *same object* on a lattice as in the
                          continuum, and the measured invalid-proposal mass of M1 and M4 on a
                          lattice versus in the continuum.
D. ``complement``      -- that the complement involution ``K`` is exactly measure-preserving, which
                          is what makes M4's acceptance identical to M1's and is the Jacobian
                          question section 3 raises.
E. ``estimator``       -- that ``l_single`` is the exact interval measure (no imaginary-time grid)
                          and satisfies ``l_single = l_up + l_dn - 2 l_up_dn``.

Usage
-----
    python -u tools/p7a0_audit.py [--out results/p7a0_audit.json]
"""

from __future__ import annotations

import argparse
import inspect
import json
import os
import re
import sys
import time
from datetime import datetime, timezone

import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))
_ROOT = os.path.dirname(_HERE)
sys.path.insert(0, os.path.join(_ROOT, "src"))
sys.path.insert(0, _HERE)

from hybridization import Hybridization, TauCache  # noqa: E402
from segments import Configuration, SpinConfig  # noqa: E402
from updates import (  # noqa: E402
    ComplementMove,
    Grid,
    InsertRemoveMove,
    LengthProposal,
    PairComplementMove,
    ShiftMove,
    TruncatedExponential,
    UniformLength,
)
from determinant import hybridization_matrix  # noqa: E402

from p6_e2f_updates import SplitMergeMove  # noqa: E402

__all__ = ["main"]

OUT = os.path.join(_ROOT, "results", "p7a0_audit.json")

BETA, GAMMA, D = 10.0, 1.0, 10.0

#: The tokens that mark a *lattice* assumption.  Each is a positive signal, not a verdict: a hit
#: inside ``transitions()`` is a test-only enumeration, while a hit inside ``step()`` would be a
#: production assumption.  The classification is recorded alongside the hits.
LATTICE_TOKENS = (
    r"\bn_tau\b", r"\bis_lattice\b", r"\bUniformLength\b", r"\blattice_kernel\b",
    r"\bshift_values\b", r"\bself\.grid\.h\b", r"\brint\(", r"\bround\(.*?/\s*h\b",
    r"_insert_proposals", r"\bmemoize", r"\bGrid\(",
)

#: Components the authorization names, with the object to inspect.
COMPONENTS = (
    ("Grid (src/updates.py)", Grid),
    ("UniformLength (src/updates.py)", UniformLength),
    ("TruncatedExponential (src/updates.py)", TruncatedExponential),
    ("lattice_kernel (src/sampler.py)", None),      # module-level function, resolved by name
    ("insert_remove (src/updates.py)", InsertRemoveMove),
    ("shift (src/updates.py)", ShiftMove),
    ("complement (src/updates.py)", ComplementMove),
    ("pair_complement (src/updates.py)", PairComplementMove),
    ("split_merge (tools/p6_e2f_updates.py)", SplitMergeMove),
)


def _src_of(obj, name: str) -> str:
    """Source text of a class, or of a named module-level function."""
    if obj is not None:
        return inspect.getsource(obj)
    import sampler
    return inspect.getsource(getattr(sampler, name.split(" ")[0]))


# ---------------------------------------------------------------- A. static audit


def static_audit() -> dict:
    out = {}
    for label, obj in COMPONENTS:
        text = _src_of(obj, label)
        lines = text.splitlines()
        hits = []
        for i, line in enumerate(lines, start=1):
            for tok in LATTICE_TOKENS:
                if re.search(tok, line):
                    hits.append({"line": i, "token": tok.strip("\\b"), "text": line.strip()[:110]})
                    break
        out[label] = {
            "n_lines": len(lines),
            "n_lattice_hits": len(hits),
            "lattice_hits": hits,
            # A component is "time-domain agnostic" when it names no lattice token at all.
            "names_no_lattice_token": not hits,
        }
    return out


# ---------------------------------------------------------------- B. kernel


def _kernel_checks() -> dict:
    hyb = Hybridization(BETA, gamma=GAMMA, D=D)
    out = {}

    # -- exact limits (section 2: "correct endpoint limits")
    out["endpoint"] = {
        "Delta(0+)": float(hyb.tau(0.0)),
        "Delta(beta-)": float(hyb.tau(BETA)),
        "expected_0+": float(hyb.endpoint),
        "expected_beta-": float(-hyb.endpoint),
        "abs_err_0": abs(float(hyb.tau(0.0)) - hyb.endpoint),
        "abs_err_beta": abs(float(hyb.tau(BETA)) + hyb.endpoint),
        "jump": float(hyb.jump),
    }

    # -- antiperiodicity Delta(t + beta) = -Delta(t) and symmetry Delta(t) = Delta(beta - t)
    rng = np.random.default_rng(20261013)
    t = rng.uniform(1e-6, BETA - 1e-6, size=4000)
    anti = np.max(np.abs(np.asarray(hyb.tau(t + BETA)) + np.asarray(hyb.tau(t))))
    sym = np.max(np.abs(np.asarray(hyb.tau(t)) - np.asarray(hyb.tau(BETA - t))))
    out["antiperiodicity"] = {"n_points": int(t.size), "max_abs_residual": float(anti)}
    out["tau_symmetry"] = {"n_points": int(t.size), "max_abs_residual": float(sym)}

    # -- sign: Delta < 0 on the open interval
    out["sign"] = {"max_value_on_interior": float(np.max(np.asarray(hyb.tau(t)))),
                   "negative_everywhere_interior": bool(np.all(np.asarray(hyb.tau(t)) < 0.0))}

    # -- high-frequency asymptotics: Delta(iw) -> -2 i D Gamma / (pi w)
    w = np.array([1e3, 1e5, 1e7, 1e9])
    exact = hyb.matsubara(w)
    asym = -2j * D * GAMMA / (np.pi * w)
    out["high_frequency"] = {
        "omega": w.tolist(),
        "Delta_matsubara_imag": [float(v.imag) for v in exact],
        "asymptote_imag": [float(v.imag) for v in asym],
        "relative_error": [float(abs(v - a) / abs(a)) for v, a in zip(exact, asym)],
        "note": "Delta(iw) = -i Gamma sgn(w)[1 - (2/pi) arctan(|w|/D)] -> -2 i D Gamma/(pi w)",
    }
    # Re part must vanish identically on the imaginary axis (symmetric flat band)
    wn = np.arange(1, 401) * 2 * np.pi / BETA
    out["matsubara_real_part_max"] = float(np.max(np.abs(np.real(hyb.matsubara(np.concatenate([-wn, wn]))))))

    # -- the endpoint is an identity at EVERY beta, not only in the beta -> infinity limit:
    #    int_{-D}^{D} de/(1 + e^{-beta e}) = D exactly, because the two half-lines cancel by
    #    e -> -e.  So Delta(0+) = -Gamma D / pi to the last bit, at any temperature.
    exact_endpoint = -GAMMA * D / np.pi
    out["endpoint_ladder"] = {
        "exact_value": float(exact_endpoint),
        "by_beta": {str(b): float(Hybridization(b, gamma=GAMMA, D=D).tau(0.0))
                    for b in (5, 10, 20, 50, 100, 1000, 10000)},
        "max_abs_deviation": float(max(abs(Hybridization(b, gamma=GAMMA, D=D).tau(0.0) - exact_endpoint)
                                       for b in (5, 10, 20, 50, 100, 1000, 10000))),
    }

    # -- bulk 1/tau: Delta(tau) -> -Gamma/(pi tau) for 1/D << tau << beta.  At beta = 10 (the
    #    production value) tau << beta is false at every interesting tau, so the law is verified
    #    at beta = 1000 where it is clean; the beta = 10 numbers are kept to show the finite-beta
    #    correction rather than to claim agreement.
    #
    #    The closed form is checked against a route that shares NO code with the module: direct
    #    Gauss-Legendre quadrature of (2.2), split at the Fermi edge.  AGENTS.md: two independent
    #    forms of Delta that disagree are a quadrature bug, and the resolution is to grade the grid,
    #    never to keep the form that looks better.
    cold = Hybridization(1000.0, gamma=GAMMA, D=D)
    tb = np.array([0.5, 1.0, 2.0, 5.0, 10.0])

    def _direct_quadrature(tau, beta, n=4000):
        x, w = np.polynomial.legendre.leggauss(n)
        total = 0.0
        for a, b in ((-D, 0.0), (0.0, D)):
            nodes = 0.5 * (b - a) * x + 0.5 * (a + b)
            weights = w * 0.5 * (b - a)
            with np.errstate(over="ignore"):
                total += float(np.sum(weights * np.exp(-nodes * tau)
                                      / (1.0 + np.exp(-beta * nodes))))
        return -(GAMMA / np.pi) * total

    direct = np.array([_direct_quadrature(t, 1000.0) for t in tb])

    out["bulk_one_over_tau"] = {
        "beta": 1000.0,
        "tau": tb.tolist(),
        "Delta_tau": [float(v) for v in np.asarray(cold.tau(tb))],
        "Delta_tau_direct_quadrature": direct.tolist(),
        "max_abs_deviation_vs_direct_quadrature": float(np.max(np.abs(np.asarray(cold.tau(tb)) - direct))),
        "minus_Gamma_over_pi_tau": [float(-GAMMA / (np.pi * x)) for x in tb],
        "ratio": [float(v / (-GAMMA / (np.pi * x))) for v, x in zip(cold.tau(tb), tb)],
        # (2.6): the beta -> infinity limit is the OCCUPIED half of the band only, so the closed
        # form carries a single D in the exponent.  `residual` is what is left after dividing it
        # out -- the finite-beta correction, which must fall with D and grow with tau.
        "one_minus_exp_minus_Dtau": [float(1.0 - np.exp(-D * x)) for x in tb],
        "closed_form": [float(-(GAMMA / np.pi) * (1.0 - np.exp(-D * x)) / x) for x in tb],
        "residual_above_closed_form": [
            float(v / (-(GAMMA / np.pi) * (1.0 - np.exp(-D * x)) / x) - 1.0)
            for v, x in zip(cold.tau(tb), tb)],
        "production_beta_10": {
            "tau": tb.tolist(),
            "Delta_tau": [float(v) for v in np.asarray(hyb.tau(tb))],
            "ratio_to_asymptote": [float(v / (-GAMMA / (np.pi * x))) for v, x in zip(hyb.tau(tb), tb)],
        },
    }

    # -- short-time expansion: Delta(tau) = -Gamma D/pi + (Gamma/pi)(D^2/2) tau + O(tau^2),
    #    the second term coming from int_{-D}^{D} e tanh(beta e /2) de -> D^2/2.  At beta = 1000
    #    and tau = 1e-9 the correction is 1.59e-8, and it is PHYSICS, not quadrature error.
    slope = (GAMMA / np.pi) * (D ** 2 / 2.0)
    t_short = 1e-9
    out["short_time_expansion"] = {
        "tau": t_short,
        "Delta_tau_beta1000": float(cold.tau(t_short)),
        "endpoint_plus_slope_tau": float(exact_endpoint + slope * t_short),
        "predicted_correction": float(slope * t_short),
        "abs_deviation": float(abs(cold.tau(t_short) - (exact_endpoint + slope * t_short))),
    }

    # -- low-temperature stability: the kernel must stay finite and bounded by -Gamma D / pi
    limited = {}
    for b in (100.0, 1000.0, 10000.0):
        h = Hybridization(b, gamma=GAMMA, D=D)
        v = np.asarray(h.tau(np.array([0.0, 1e-9, 0.5 * b, b - 1e-9])), dtype=float)
        lim = -GAMMA * D / np.pi
        limited[str(b)] = {
            "finite": bool(np.all(np.isfinite(v))),
            "Delta(0+)": float(v[0]), "Delta(1e-9)": float(v[1]),
            "Delta(beta/2)": float(v[2]), "Delta(beta-)": float(v[3]),
            "within_endpoint_band": bool(np.all(np.abs(v) <= abs(lim) * (1.0 + 1e-6))),
            "half_beta_over_minus_Gamma_over_beta": float(v[2] / (-GAMMA / b)),
            "endpoint_left": float(h.endpoint_left),
        }
    out["low_temperature"] = limited

    # -- three independent quadratures must agree (AGENTS.md: a disagreement is a quadrature bug)
    tp = np.array([0.25, 1.0, 2.5, 5.0, 7.5, 9.75])
    ref = np.asarray(hyb.tau(tp), dtype=float)
    soft = np.asarray(hyb.tau_softplus(tp), dtype=float)
    ser = np.asarray(hyb.tau_series(tp), dtype=float)
    scale = np.max(np.abs(ref))
    out["quadrature_agreement"] = {
        "tau": [float(v) for v in ref],
        "max_rel_tau_vs_softplus": float(np.max(np.abs(soft - ref) / scale)),
        "max_rel_tau_vs_series": float(np.max(np.abs(ser - ref) / scale)),
        "n_points": int(tp.size),
    }

    # -- D -> infinity route must approach the finite-D value as D grows
    inf_val = float(hyb.tau_infinite_band(2.0))
    finite = {str(Dx): float(Hybridization(BETA, gamma=GAMMA, D=Dx).tau(2.0))
              for Dx in (10.0, 50.0, 200.0, 1000.0)}
    out["D_to_infinity"] = {"Delta_infinite_band(tau=2)": inf_val, "finite_D": finite}

    return out


def _kernel_cost() -> dict:
    """Cost per evaluation of each available kernel route.

    Interleaved round-robin with the per-round ratio to the exact kernel as the quoted statistic,
    for the reason given in :func:`_weight_cost`: this is a shared machine, a background load moves
    the absolute microsecond by several times, and a contiguous block of evaluations per route
    charges the whole spike to whichever route happened to be running.  The ratio to a route timed
    in the *same* round is what survives.
    """
    hyb = Hybridization(BETA, gamma=GAMMA, D=D)
    rng = np.random.default_rng(7)
    n = 20000
    reps, rounds = 3, 7
    t = rng.uniform(0.0, BETA, size=n)

    from sampler import lattice_kernel
    n_tau = 128
    eps_k = np.array([-8.611363116, -3.399810436, 3.399810436, 8.611363116])
    v_k = np.sqrt(np.array([1.107256362, 2.075842500, 2.075842500, 1.107256362]))
    lat = lattice_kernel(lambda x: hyb.tau_discrete(eps_k, v_k, x), BETA, n_tau)
    cache = TauCache(hyb, n_tau=4096)
    t_lat = (np.rint(t / (BETA / n_tau)).astype(np.int64) * (BETA / n_tau))

    exact_name = "Hybridization.tau (exact, production continuum form (2.4))"
    rows = {
        exact_name: lambda: hyb.tau(t),
        "TauCache(4096) cubic spline (measured-error interpolant)": lambda: cache(t),
        "lattice_kernel table lookup (discrete bath, lattice-only)": lambda: lat(t_lat),
        "Hybridization.tau_discrete (4-level sum, no table)": lambda: hyb.tau_discrete(eps_k, v_k, t),
    }
    for fn in rows.values():
        fn()

    def one(fn):
        best = float("inf")
        for _ in range(reps):
            t0 = time.perf_counter()
            fn()
            best = min(best, time.perf_counter() - t0)
        return best

    samples = {name: [] for name in rows}
    for _ in range(rounds):
        for name, fn in rows.items():
            samples[name].append(one(fn))

    out = {}
    exact = np.array(samples[exact_name])
    for name, s in samples.items():
        s = np.array(s)
        out[name] = {"seconds_for_n": n,
                     "per_eval_us_min": 1e6 * float(np.min(s)) / n,
                     "speedup_vs_exact_min": float(np.min(exact) / np.min(s)),
                     "speedup_vs_exact_median_of_ratios": float(np.median(exact / s)),
                     "speedup_vs_exact_iqr": [float(np.percentile(exact / s, 25)),
                                              float(np.percentile(exact / s, 75))]}
    out["n"] = n
    out["rounds"] = rounds
    out["exact_us_max_over_min"] = float(np.max(exact) / np.min(exact))
    return out


def _cache_error() -> dict:
    hyb = Hybridization(BETA, gamma=GAMMA, D=D)
    out = {}
    for n_tau in (1024, 4096, 16384):
        c = TauCache(hyb, n_tau=n_tau)
        mx, mr, at_abs, at_rel = c.max_interpolation_error(n_probe=20000)
        out[str(n_tau)] = {"max_abs": float(mx), "max_rel": float(mr),
                           "at_abs": float(at_abs), "at_rel": float(at_rel)}
    return out


# ---------------------------------------------------------------- C. proposals


def _density_checks() -> dict:
    """The lattice and continuum proposal densities are the same object."""
    beta, n_tau = BETA, 128
    h = beta / n_tau
    g_lat = Grid(beta, n_tau)
    g_cont = Grid(beta)
    out = {
        "position_density_lattice": g_lat.log_position_density(),
        "position_density_continuum": g_cont.log_position_density(),
        "position_density_identical": bool(g_lat.log_position_density() == g_cont.log_position_density()),
        "lattice_site_probability": 1.0 / n_tau,
        "h_times_continuum_density": h * np.exp(g_cont.log_position_density()),
        "note_position": ("1/n_tau = h/beta exactly, so the lattice site probability IS the "
                          "continuum density times the cell width -- positions need no special "
                          "handling, and log_position_density() is -log(beta) in both cases."),
    }
    ul = UniformLength(beta, n_tau)
    te = TruncatedExponential(beta, tau_prop=1.0)
    vals = ul.values()
    out["length_uniform"] = {
        "lattice_values": int(vals.size),
        "lattice_probability_each": 1.0 / (n_tau - 1),
        "h_times_pdf": h * ul.pdf(float(vals[0])),
        "sum_h_times_pdf": float(np.sum([h * ul.pdf(float(v)) for v in vals])),
        "matches": bool(abs(h * ul.pdf(float(vals[0])) - 1.0 / (n_tau - 1)) < 1e-12),
    }
    # continuum density must integrate to 1
    xs = np.linspace(1e-9, beta - 1e-9, 20001)
    ys = np.array([te.pdf(float(x)) for x in xs])
    trapz = float(np.sum(0.5 * (ys[1:] + ys[:-1]) * np.diff(xs)))
    m_rng = np.random.default_rng(1000)
    out["length_truncated_exponential"] = {
        "trapz_integral": trapz,
        # analytic mean of a truncated exponential on (0, beta)
        "analytic_mean": float(te.tau_prop - beta / (np.exp(beta / te.tau_prop) - 1.0)),
        "sample_mean": float(np.mean([te.sample(m_rng) for _ in range(20000)])),
        "max_length_sampled": float(max(te.sample(m_rng) for _ in range(2000))),
    }
    # M2 shift densities
    out["shift"] = {
        "lattice_log_density": g_lat.log_shift_density(2.0),
        "continuum_log_density": g_cont.log_shift_density(2.0),
        "continuum_uniform_pdf": 1.0 / (2.0 * 2.0),
        "matches": bool(abs(g_cont.log_shift_density(2.0) - np.log(0.25)) < 1e-15),
    }
    return out


class _LatticeTruncExp(LengthProposal):
    """The ``h``-discretisation of :class:`TruncatedExponential`: ``p(m) prop exp(-m h / tau_prop)``.

    Deliberately *not* in ``src/``.  It exists so the lattice and continuum invalid-mass numbers use
    the **same length law**; comparing ``UniformLength`` against ``TruncatedExponential`` would
    conflate the length proposal with the time discretisation and would be worthless.  As ``h -> 0``
    this converges to ``TruncatedExponential``, exactly as ``UniformLength.pdf = 1/(beta - h)``
    converges to the uniform density on ``(0, beta)``.
    """

    def __init__(self, beta: float, n_tau: int, tau_prop: float):
        self.beta, self.n_tau = float(beta), int(n_tau)
        self.h = self.beta / self.n_tau
        self.tau_prop = float(tau_prop)
        m = np.arange(1, self.n_tau, dtype=float)
        w = np.exp(-m * self.h / self.tau_prop)
        self._p = w / np.sum(w)

    def pdf(self, length: float) -> float:
        return float(self._p[int(round(length / self.h)) - 1] / self.h)

    def log_pdf(self, length: float) -> float:
        return float(np.log(self.pdf(length)))

    def sample(self, rng) -> float:
        return float((int(rng.choice(self.n_tau - 1, p=self._p)) + 1) * self.h)

    def values(self) -> np.ndarray:
        return np.arange(1, self.n_tau, dtype=float) * self.h

    def pmf(self) -> np.ndarray:
        return self._p


#: The two cells the invalid-mass measurement uses.  Up-sector-full is included because it is the
#: sector the whole M4 mechanism exists for: under M1 alone it is absorbing.
MASS_CELLS = {
    "two_short_segments": dict(up=([0.5], [2.5]), dn=([2.0], [2.0])),
    "up_sector_full": dict(up=None, dn=([2.0], [2.0])),
}


def _cell(name: str, beta: float) -> Configuration:
    spec = MASS_CELLS[name]
    up = SpinConfig.occupied(beta) if spec["up"] is None else SpinConfig.from_segments(beta, *spec["up"])
    return Configuration(beta, up, SpinConfig.from_segments(beta, *spec["dn"]))


def _insertion_target(move, sector):
    """Where an insertion has to land, for the move being priced.

    Returns ``("all", None)`` for the empty circle -- every ``(position, length)`` pair is
    admissible there because the single gap's two ends are identified (``_insert_proposals``' own
    ``k == 0`` branch) -- or ``("gaps", [(start, length), ...])`` otherwise.  M1 inserts into the
    sector's own gaps; M4's split inserts into the *complement's* gaps, i.e. into the sector's own
    segments.  Reading this off ``_insert_proposals``' operand rather than restating it is what
    keeps the measurement honest about which move is being priced.
    """
    inner = sector.complement() if isinstance(move, SplitMergeMove) else sector
    if inner.k == 0:
        return ("none", []) if inner.is_full else ("all", [])
    return ("gaps", [(float(a), float(b)) for a, b in inner.gaps()])


def _lattice_valid_mass(kind, gaps, beta: float, n_tau: int, pmf: np.ndarray) -> float:
    """``sum over valid (position, length) of q`` on a lattice, using M1's strict-interior rule.

    A gap of ``g`` slices admits exactly the pairs ``a in 1..g-2``, ``m in 1..g-a-1``, so the valid
    mass is ``(1/n_tau) sum_gaps sum_{m=1}^{g-2} (g - m - 1) p_m``; the empty circle admits every
    pair, ``sum_m p_m = 1``.  This reproduces ``InsertRemoveMove.transitions``' enumeration term for
    term -- cross-checked below by running that enumeration on the same cell.
    """
    if kind == "none":
        return 0.0
    if kind == "all":
        return 1.0
    h = beta / n_tau
    total = 0.0
    for _, gl in gaps:
        g = int(round(gl / h))
        for m in range(1, max(g - 1, 1)):
            total += (g - m - 1) * pmf[m - 1]
    return total / n_tau


def _continuum_valid_mass(kind, gaps, beta: float, cdf) -> float:
    """``int ds dl q`` over the strictly-inside region, in closed form.

    A point at distance ``r`` from the end of its gap admits every length below ``r``, so each gap
    contributes ``int_0^gl CDF_l(r) dr`` and the whole thing is divided by ``beta``.  The upper
    limit is the gap length itself, so the ``a + l < gl`` strictness is exactly built in -- there is
    no slack to lose and no ``h`` anywhere.
    """
    if kind == "none":
        return 0.0
    if kind == "all":
        return 1.0
    total = 0.0
    for _, gl in gaps:
        xs = np.linspace(0.0, gl, 2001)
        ys = np.array([float(cdf(x)) for x in xs])
        total += float(np.sum(0.5 * (ys[1:] + ys[:-1]) * np.diff(xs)))
    return total / beta


def _te_cdf(tau_prop: float, beta: float):
    norm = 1.0 - np.exp(-beta / tau_prop)
    return lambda r: (1.0 - np.exp(-min(r, beta) / tau_prop)) / norm


def _invalid_mass() -> dict:
    """Invalid-proposal mass of M1 and M4, on a lattice and in the continuum, exactly.

    This is the quantitative case for continuous time.  M1/M4 waste proposal mass in two ways:
    (a) the drawn interval lands on the occupied part of the circle -- present in *both* regimes
    and irreducible; (b) the strict-interior rule on a lattice discards a further slab of width
    ``O(h)`` at each gap edge, because a lattice interval that touches a kink exactly cannot be
    inserted, while a continuous one of measure zero can.  (b) vanishes as ``h -> 0``; in the
    continuum it is not merely small, it is absent.
    """
    beta = BETA
    tau_prop = 1.0
    cdf = _te_cdf(tau_prop, beta)
    out = {"beta": beta, "tau_prop": tau_prop, "cells": {},
           "note": ("beta = %g, tau_prop = %g.  'lattice n' uses the h-discretisation of the SAME "
                    "truncated-exponential length law the continuum uses, so the difference "
                    "between the columns is the time discretisation and nothing else."
                    % (beta, tau_prop))}
    n_ref = 48
    for cname in MASS_CELLS:
        c = _cell(cname, beta)
        rec = {}
        for spin in ("up", "dn"):
            sector = c.spin(spin)
            void = 0.0 if sector.k else 0.5
            row = {"void_branch_mass": void, "k": int(sector.k)}
            for n_tau in (48, 128, 256, 512, 4096):
                lat = _LatticeTruncExp(beta, n_tau, tau_prop)
                for nm, mv_cls in (("m1", InsertRemoveMove), ("m4", SplitMergeMove)):
                    mv = mv_cls(Grid(beta, n_tau), lat)
                    kind, gaps = _insertion_target(mv, sector)
                    pv = _lattice_valid_mass(kind, gaps, beta, n_tau, lat.pmf())
                    row[f"{nm}_n{n_tau}"] = float(mv.BRANCH * (1.0 - pv) + void)
            for nm, mv_cls in (("m1", InsertRemoveMove), ("m4", SplitMergeMove)):
                mv = mv_cls(Grid(beta), TruncatedExponential(beta, tau_prop))
                kind, gaps = _insertion_target(mv, sector)
                pv = _continuum_valid_mass(kind, gaps, beta, cdf)
                row[f"{nm}_continuum"] = float(mv.BRANCH * (1.0 - pv) + void)
            # cross-check: the audited enumeration with UniformLength vs the same rule restated
            for nm, mv_cls in (("m1", InsertRemoveMove), ("m4", SplitMergeMove)):
                ul = UniformLength(beta, n_ref)
                mv = mv_cls(Grid(beta, n_ref), ul)
                kind, gaps = _insertion_target(mv, sector)
                pv = _lattice_valid_mass(kind, gaps, beta, n_ref, np.full(n_ref - 1, 1.0 / (n_ref - 1)))
                restated = float(mv.BRANCH * (1.0 - pv) + void)
                enumerated = float(mv.transitions(c, spin)[1])
                row[f"{nm}_n{n_ref}_enumerated_vs_restated"] = [enumerated, restated,
                                                                abs(enumerated - restated)]
            rec[spin] = row
        out["cells"][cname] = rec
    return out


# ---------------------------------------------------------------- D. complement


def _random_spin(rng, beta: float, kmax: int = 4) -> SpinConfig:
    """A canonical spin sector, built the only way that cannot fail: insert into gaps."""
    sec = SpinConfig.empty(beta)
    for _ in range(int(rng.integers(1, kmax + 1))):
        if sec.is_full:
            break
        if sec.k == 0:
            gs, gl = 0.0, beta
        else:
            gaps = sec.gaps()
            gs, gl = (float(v) for v in gaps[int(rng.integers(len(gaps)))])
        ls = float(rng.uniform(0.12, 0.35) * gl)
        lo, hi = 0.10 * gl, max(0.10 * gl + 1e-9, gl - ls - 0.10 * gl)
        a = float(rng.uniform(lo, hi))
        try:
            sec = sec.with_inserted((gs + a) % beta, ls)
        except ValueError:
            break
    return sec


def _aligned_index(base: SpinConfig, other: SpinConfig):
    """Cyclic rotation aligning ``other`` with ``base``: the gap after segment 0 comes first."""
    if base.k == 0 or other.k != base.k:
        return None
    target = (base.starts[0] + base.lengths[0]) % base.beta
    d = np.abs((other.starts - target + 0.5 * base.beta) % base.beta - 0.5 * base.beta)
    return int(np.argmin(d))


def _complement_checks(n_config: int = 400) -> dict:
    """K is an involution, and it is exactly measure-preserving (|det DK| = 1).

    Why this is the Jacobian answer of section 3: M4 is ``K . M1 . K``.  If ``K`` preserves the
    reference measure then M4 inherits M1's detailed balance *term for term*, in the continuum
    exactly as on a lattice -- which is why its ``log_q`` mirror M1's.  ``K . K = id`` alone forces
    ``(DK)^2 = I``, hence ``det DK = +-1``; the numerical Jacobian below checks the magnitude
    independently of that argument.

    The finite-difference Jacobian needs the complement's segment order to be tracked back to the
    base's cyclic order, because ``SpinConfig.__init__`` sorts by start: the complement's segment 0
    is the gap *after* the base's segment 0, not the one at the smallest time.  ``_aligned_index``
    does that bookkeeping, and the count of skipped configurations is reported rather than hidden.
    """
    rng = np.random.default_rng(99)
    beta = BETA
    tested = bitwise_fail = tol_fail = 0
    dropped = 0
    dets = []
    worst_res = 0.0
    step = 1e-6
    for _ in range(n_config):
        c = _random_spin(rng, beta)
        kk = c.complement().complement()
        tested += 1
        if kk != c:
            bitwise_fail += 1
        if kk.beta != c.beta or kk.is_full != c.is_full or kk.k != c.k:
            tol_fail += 1
            continue
        if c.k:
            worst_res = max(worst_res,
                            float(np.max(np.abs(kk.starts - c.starts))),
                            float(np.max(np.abs(kk.lengths - c.lengths))))
        else:
            continue
        k = c.k
        x0 = np.concatenate([c.starts, c.lengths])
        jac = np.zeros((2 * k, 2 * k))
        ok = True
        for j in range(2 * k):
            cols = []
            for sign in (+1.0, -1.0):
                x = x0.copy()
                x[j] += sign * step
                try:
                    cc = SpinConfig(beta, x[:k], x[k:]).complement()
                except ValueError:
                    ok = False
                    break
                r = _aligned_index(c, cc)
                if r is None:
                    ok = False
                    break
                cols.append(np.concatenate([np.roll(cc.starts, -r), np.roll(cc.lengths, -r)]))
            if not ok:
                break
            jac[:, j] = (cols[0] - cols[1]) / (2 * step)
        if not ok:
            dropped += 1
            continue
        dets.append(abs(float(np.linalg.det(jac))))
    return {"n_configurations_tested": tested,
            # K.K = id in real arithmetic.  In floating point it holds to ~1 ulp: the identity is
            # NOT bitwise, and SpinConfig.__eq__ is bitwise, so C == K(K(C)) is essentially never
            # True even though nothing physical differs.
            "K_circ_K_bitwise_exact_on_all": bitwise_fail == 0,
            "n_bitwise_failures_vs_exact_eq": bitwise_fail,
            "n_structural_failures": tol_fail,
            "K_circ_K_matches_in_k_and_full_on_all": tol_fail == 0,
            "max_coordinate_residual_abs": float(worst_res),
            "max_coordinate_residual_rel": float(worst_res / beta),
            "KINK_TOLERANCE": 1e-12,
            "residual_over_kink_tolerance": float(worst_res / beta / 1e-12),
            "n_jacobian_configs": len(dets),
            "n_jacobian_dropped": dropped,
            "min_absdet": float(min(dets)) if dets else None,
            "max_absdet": float(max(dets)) if dets else None,
            "max_abs_absdet_minus_1": float(max(abs(d - 1.0) for d in dets)) if dets else None,
            "note": ("|det DK| = 1 to finite-difference accuracy, and the identity K.K = id makes "
                     "it exactly +-1 in real arithmetic.  So no Jacobian factor is required in M4's "
                     "acceptance beyond the (k+1) already present in log_q_reverse.  The Jacobian is "
                     "computed on the h-free chart (starts, lengths) in time units: it contains no "
                     "h, which is the point -- there is nothing lattice-specific to cancel.  The "
                     "one caveat this block establishes is that K.K = id is a *round-off* identity, "
                     "not a bitwise one, while __eq__/__hash__ on SpinConfig are bitwise.")}


# ---------------------------------------------------------------- E. estimator


def _estimator_checks(n_config: int = 300) -> dict:
    """section 4: the estimator uses exact interval lengths and needs no measurement grid."""
    rng = np.random.default_rng(31337)
    beta = BETA
    worst_id = 0.0
    n = 0
    k_seen = set()
    for _ in range(n_config):
        cfg = Configuration(beta, _random_spin(rng, beta), _random_spin(rng, beta))
        l_single = cfg.single_occupation_length()
        l_up, l_dn = cfg.lengths()
        l_dd = cfg.double_occupation_length()
        ident = l_up + l_dn - 2.0 * l_dd
        n += 1
        k_seen.add((cfg.spin("up").k, cfg.spin("dn").k))
        worst_id = max(worst_id, abs(l_single - ident))
        # the pairwise-overlap route must agree with the interval route too
        assert abs(l_dd - cfg.spin("up").overlap(cfg.spin("dn"))) < 1e-12
    return {"n_configurations": n,
            "k_pairs_covered": sorted(k_seen),
            "max_abs_l_single_minus_identity": float(worst_id),
            "uses_measurement_grid": False,
            "note": ("Configuration.single_occupation_length cuts the circle at every segment end "
                     "of EITHER spin and sums positive interval widths; no tau grid and no O(beta) "
                     "subtraction enters.  The identity l_single = l_up + l_dn - 2 l_up_dn holds to "
                     "round-off, but is NOT the route used.")}


def _determinant_interface() -> dict:
    """The determinant engine's interface: does it know about time or the bath at all?"""
    from determinant import det_with_sign
    src = inspect.getsource(hybridization_matrix)
    sig = str(inspect.signature(hybridization_matrix))
    # label -> regex, explicitly.  ``\bbeta\b`` is retained as the control: ``beta`` is a PHYSICAL
    # parameter and must be present, so a scan that reported it absent would be broken.
    tokens = {
        "n_tau": r"\bn_tau\b", "is_lattice": r"\bis_lattice\b", "eps_k": r"\beps_k\b",
        "V_k": r"\bV_k\b", "h": r"\bh\b", "Grid": r"\bGrid\b",
        "beta (physical, control)": r"\bbeta\b",
    }
    toks = {name: bool(re.search(rx, src)) for name, rx in tokens.items()}
    # the example evaluation points are generic reals, not multiples of any h: beta/h = 128/1.664
    kern = Hybridization(BETA, gamma=GAMMA, D=D).tau
    s = np.array([0.13, 2.71, 5.55])
    e = np.array([1.02, 3.33, 9.87])
    m = hybridization_matrix(kern, s, e)
    return {"signature": sig, "template_tokens_present": toks,
            "example_matrix": m.tolist(),
            "example_is_off_lattice": bool(np.any(np.abs(s / (BETA / 128.0) - np.rint(s / (BETA / 128.0))) > 1e-9)),
            "example_all_finite": bool(np.all(np.isfinite(m))),
            "logabsdet_sign": [float(x) for x in det_with_sign(m)],
            "note": ("hybridization_matrix(delta, s, e) takes the kernel as an opaque callable and "
                     "the times as plain floats; it references no lattice, no n_tau, no bath "
                     "orbitals, and the docstring already requires only that delta wrap "
                     "antiperiodically.")}


# ------------------------------------------------- G. weight-evaluation cost, lattice vs continuum


def _spin_with_k(rng, beta: float, k: int, n_tau: int = 128,
                 jitter: float = 0.0) -> SpinConfig:
    """A sector with exactly ``k`` segments, evenly spaced, with strictly positive gaps.

    ``n_tau`` sets the slice count used to place the segments, so the result is exactly on the
    lattice when ``jitter = 0``.  A small ``jitter`` (in units of ``h``) makes the coordinates
    generic reals -- what the continuum actually produces -- without closing a gap.
    """
    if k == 0:
        return SpinConfig.empty(beta)
    h = beta / n_tau
    cell = n_tau // k
    off = rng.integers(1, max(2, cell // 5), size=k).astype(float)
    ln = rng.integers(max(1, cell // 3), max(2, (3 * cell) // 5), size=k).astype(float)
    if jitter:
        off = off + rng.uniform(-jitter, jitter, size=k)
        ln = ln + rng.uniform(-jitter, jitter, size=k)
    starts = (np.arange(k, dtype=float) * cell + off) * h
    lengths = ln * h
    return SpinConfig.from_segments(beta, starts, lengths)


def _weight_cost(k_up: int = 8, k_dn: int = 8, reps: int = 100, rounds: int = 9) -> dict:
    """Seconds per full ``WeightModel.log_weight`` evaluation, per kernel route.

    This is the number the cost estimate of document 5 actually needs: a sweep is a handful of these.
    It is measured, not extrapolated, because the kernel is not the only cost -- the ``O(k^2)``
    assembly, the ``slogdet`` and the memo-cache lookups all sit in the same call.

    Every route is timed on the **same** configuration.  ``lattice_kernel`` raises off the lattice,
    so the common configuration is the on-lattice one (``jitter = 0``); the continuum routes accept
    it unchanged, because ``TauCache`` and ``Hybridization.tau`` take arbitrary reals.  This matters:
    comparing a lattice route on a lattice config against a continuum route on a *different* config
    would confound the kernel with the order statistics, which is exactly the mistake the P6-E2F
    calibration made (P6-H).  The jittered configuration is used only for the memo-hit-rate
    measurement, where the coordinates are the variable under test.

    **The routes are interleaved and timed round-robin, and only the per-route minimum over rounds
    is reported.**  A single-machine background load changes the *absolute* cost by a large factor
    -- the accepted record already carries a ``5.85x`` session factor, replicated twice, and a run of
    this tool during a load spike measured 4.4x inflation -- so a contiguous block of ``reps``
    evaluations per route charges the whole spike to whichever route happened to be running.  Taking
    the minimum over interleaved rounds is the standard defence: a transient can only ever *raise* a
    timing, so the smallest observed value is the best estimate of the unloaded cost, and
    interleaving gives every route the same chance at a quiet round.
    """
    from local_weight import WeightModel
    from model import Parameters
    from sampler import lattice_kernel, memoize_kernel

    beta, n_tau = BETA, 128
    rng = np.random.default_rng(5)
    cfg_lat = Configuration(beta, _spin_with_k(rng, beta, k_up),
                            _spin_with_k(rng, beta, k_dn))
    cfg_con = Configuration(beta, _spin_with_k(rng, beta, k_up, jitter=0.3),
                            _spin_with_k(rng, beta, k_dn, jitter=0.3))
    hyb = Hybridization(beta, gamma=GAMMA, D=D)
    params = Parameters(eps_d=-3.0, U=6.0, beta=beta, gamma=GAMMA, D=D)
    eps_k, v_k = (-8.611363116, -3.399810436, 3.399810436, 8.611363116), (1.0524, 1.4407, 1.4407, 1.0524)
    lat_raw = lambda t: hyb.tau_discrete(eps_k, v_k, t)                       # noqa: E731

    def _one_round(make, models, cfg):
        model = models[id(make)]
        t0 = time.perf_counter()
        for _ in range(reps):
            model.log_weight(cfg)
        return (time.perf_counter() - t0) / reps

    rows = {
        "lattice_kernel + memoize (accepted production route)":
            lambda: WeightModel(params, memoize_kernel(lattice_kernel(lat_raw, beta, n_tau), 1 << 16),
                                memoize_kernel(lattice_kernel(lat_raw, beta, n_tau), 1 << 16)),
        "lattice_kernel, no memoize":
            lambda: WeightModel(params, lattice_kernel(lat_raw, beta, n_tau),
                                lattice_kernel(lat_raw, beta, n_tau)),
        "TauCache(4096) + memoize":
            lambda: WeightModel(params, memoize_kernel(TauCache(hyb, 4096), 1 << 16),
                                memoize_kernel(TauCache(hyb, 4096), 1 << 16)),
        "TauCache(4096), no memoize (the honest continuum route)":
            lambda: WeightModel(params, TauCache(hyb, 4096), TauCache(hyb, 4096)),
        "Hybridization.tau exact, no memoize":
            lambda: WeightModel(params, hyb.tau, hyb.tau),
    }
    models = {id(make): make() for make in rows.values()}
    for m in models.values():
        m.log_weight(cfg_lat)                       # warm up every route before any timing

    samples = {name: [] for name in rows}
    for _ in range(rounds):
        for name, make in rows.items():
            samples[name].append(_one_round(make, models, cfg_lat))

    base_name = "lattice_kernel + memoize (accepted production route)"
    out = {"beta": beta, "n_tau_placement": n_tau, "k_up": k_up, "k_dn": k_dn,
           "reps_per_round": reps, "rounds": rounds, "interleaved": True,
           "common_config": "on-lattice (jitter=0)", "rows": {}, "median_us": {},
           "ratio_vs_accepted_production": {}, "ratio_vs_accepted_production_median": {},
           "ratio_vs_accepted_production_iqr": {}}
    for name, s in samples.items():
        out["rows"][name] = float(min(s))           # min over interleaved rounds: load can only raise
        out["median_us"][name] = float(1e6 * float(np.median(s)))
    base = out["rows"][base_name]
    out["ratio_vs_accepted_production"] = {n: v / base for n, v in out["rows"].items()}

    # The quoteable statistic is the MEDIAN OF PER-ROUND RATIOS, not a ratio of minima: the rounds
    # are interleaved, so a round's ratio pairs a route with the load level the baseline saw at the
    # same moment.  A ratio of minima instead charges the baseline's unluckiest round against the
    # other route's luckiest, which on a loaded machine is wrong by an unbounded factor.
    nb = np.array(samples[base_name])
    for name, s in samples.items():
        r = np.array(s) / nb
        out["ratio_vs_accepted_production_median"][name] = float(np.median(r))
        out["ratio_vs_accepted_production_iqr"][name] = [float(np.percentile(r, 25)),
                                                         float(np.percentile(r, 75))]
    out["load_check"] = {"per_round_baseline_us": [float(1e6 * v) for v in nb],
                         "baseline_max_over_min": float(np.max(nb) / np.min(nb))}

    # cost is a property of the route, not of where the coordinates happen to sit
    con = rows["TauCache(4096), no memoize (the honest continuum route)"]
    out["continuum_route_on_jittered_config_s"] = float(min(_one_round(con, models, cfg_con)
                                                             for _ in range(2)))
    out["continuum_route_on_lattice_config_s"] = out["rows"][
        "TauCache(4096), no memoize (the honest continuum route)"]

    # ---- the memoisation claim, measured rather than asserted
    #
    # The hit rate cannot be measured on ``lattice_kernel``, which by construction *refuses* the
    # jittered coordinates -- there is no continuous-time lattice kernel to memoise.  The question
    # is a property of the coordinates, so it is asked of a kernel that is legal in both regimes:
    # ``Hybridization.tau``, wrapped in the same bounded dict.  On the lattice the separations
    # ``s_i - e_j`` take at most ``n_tau`` distinct values and the cache saturates; in the continuum
    # they are generic reals and the cache is pure overhead.
    #
    # The measurement must use *distinct* configurations, one weight evaluation each, because that
    # is what a sweep does.  Evaluating one fixed configuration ``reps`` times measures nothing but
    # the trivial fact that a constant argument hits its own cache entry.
    def _counter():
        n = [0]

        def counted(t):
            n[0] += 1
            return hyb.tau(t)

        return n, counted

    # ``delta`` is called once per spin with the whole matrix at once; the element-wise loop lives
    # inside ``memoize_kernel``, so the memo's unit of work is one matrix entry.
    n_arr, c_arr = _counter()
    WeightModel(params, c_arr, c_arr).log_weight(cfg_lat)
    entries = k_up ** 2 + k_dn ** 2

    def miss_rate(jitter):
        n, counted = _counter()
        mk = memoize_kernel(counted, 1 << 16)
        model = WeightModel(params, mk, mk)
        seen = [Configuration(beta, _spin_with_k(rng, beta, k_up, jitter=jitter),
                              _spin_with_k(rng, beta, k_dn, jitter=jitter)) for _ in range(reps)]
        model.log_weight(seen[0])                   # fill, then discard the count
        n[0] = 0
        for c in seen:
            model.log_weight(c)
        return n[0] / (reps * entries)

    out["memo"] = {
        "delta_calls_per_weight_eval": n_arr[0],
        "matrix_entries_per_weight_eval": entries,
        "miss_fraction": {"on_lattice": miss_rate(0.0), "continuous": miss_rate(0.3)},
        "note": ("measured on Hybridization.tau over distinct configurations, one weight each; "
                 "lattice_kernel cannot be evaluated off the lattice at all, and on the lattice "
                 "the coordinates repeat so heavily that this route is nearly free"),
    }

    # a sweep is one proposal per move attempt, and each attempt costs one weight evaluation
    out["sweep_cost_estimate_s"] = {
        "accepted_production_landscape": base,
        "continuum_TauCache": out["rows"]["TauCache(4096), no memoize (the honest continuum route)"],
    }
    return out


# ------------------------------------------------- F. what the accepted M4 evidence is keyed on


def _verification_instrument() -> dict:
    """Which lattice-only instruments the accepted M4 and D2 evidence is built on.

    Read as source, not executed: the question is what the *instruments* can address, and a test
    that cannot be written in the continuum is exactly as important as one that can.
    """
    def span(path, name):
        """Source text of a top-level function, read from the file (no import side effects)."""
        with open(path, encoding="utf-8") as fh:
            text = fh.read()
        m = re.search(rf"^def {re.escape(name)}\(.*?(?=^def |^class |\Z)", text, re.S | re.M)
        return m.group(0) if m else ""

    d2_path = os.path.join(_ROOT, "tests", "test_p3_detailed_balance.py")
    e2f_path = os.path.join(_ROOT, "tools", "p6_e2f_verify.py")
    d2_key = span(d2_path, "_key")
    d2_state = span(d2_path, "_state_of")
    d2_bits = span(d2_path, "_bits_of")
    e2f_conj = span(e2f_path, "conjugation_identity")
    return {
        "D2_state_label": {"source": d2_state.strip(),
                           "uses_bit_string": "bits_of" in d2_state,
                           "delegates_to": "_bits_of"},
        "D2_bits_of": {"source": d2_bits.strip(),
                       "uses_N_TAU": "N_TAU" in d2_bits,
                       "uses_lattice_grid": "N_TAU" in d2_bits},
        "D2_config_key": {
            "source": d2_key.strip(),
            "uses_N_TAU": ("N_TAU" in d2_key) or ("N_TAU" in d2_bits),
                          "note": ("D2 compares configurations by LATTICE BIT STRING, never by "
                                   "SpinConfig.__eq__.  That is why the K.K round-off (block D) "
                                   "cannot show up in D2 -- and why D2 has no continuum analogue: "
                                   "a bit string presupposes that every segment endpoint is a "
                                   "multiple of h.")},
        "E2F_conjugation_identity_uses": {
            "references_bit_strings": bool(re.search(r"_bits_of|_prod_bits|db\._key|N_TAU", e2f_conj)),
            "references_n_tau": bool(re.search(r"N_TAU|is_lattice|GRID\.n_tau", e2f_conj)),
            "n_lines": len(e2f_conj.splitlines()),
        },
        "consequence": ("The accepted M4 conjugation evidence (P6-E2F) is keyed on lattice bit "
                        "strings.  In continuous time the state space is uncountable, the "
                        "transition matrix of Test D2 does not exist, and the continuum "
                        "detailed-balance test must be a different instrument -- a "
                        "tolerance-canonicalised state key plus a statistical stationarity test, "
                        "not an exact enumeration.  This is a P7-A1 obligation, not a P7-A0 one."),
    }


# ---------------------------------------------------------------- main


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", default=OUT)
    ap.add_argument("--quick", action="store_true", help="skip the invalid-mass sampling block")
    ap.add_argument("--n-draw", type=int, default=400000)
    args = ap.parse_args(argv)

    print("A. static audit of the named components")
    A = static_audit()
    for label, rec in A.items():
        flag = "NAME-AGNOSTIC" if rec["names_no_lattice_token"] else f"{rec['n_lattice_hits']} lattice token(s)"
        print(f"   {label:42s} {rec['n_lines']:4d} lines  {flag}")

    print("B. continuous hybridization kernel")
    B = {"limits_and_identities": _kernel_checks(), "cost": _kernel_cost(),
         "tacache_interpolation_error": _cache_error()}
    print(f"   endpoint |Delta(0+) - exact| = {B['limits_and_identities']['endpoint']['abs_err_0']:.3e}")
    print(f"   antiperiodicity max residual = {B['limits_and_identities']['antiperiodicity']['max_abs_residual']:.3e}")
    print(f"   symmetry max residual        = {B['limits_and_identities']['tau_symmetry']['max_abs_residual']:.3e}")
    qa = B["limits_and_identities"]["quadrature_agreement"]
    print(f"   quadrature spread (3 routes) = {max(qa['max_rel_tau_vs_softplus'], qa['max_rel_tau_vs_series']):.3e}")
    print(f"   endpoint identity max dev over beta ladder = "
          f"{B['limits_and_identities']['endpoint_ladder']['max_abs_deviation']:.3e}")
    bl = B["limits_and_identities"]["bulk_one_over_tau"]
    print(f"   bulk 1/tau ratio at beta=1000: "
          f"{' '.join('%.4f' % r for r in bl['ratio'])}")
    print(f"   bulk vs direct quadrature max abs dev = "
          f"{bl['max_abs_deviation_vs_direct_quadrature']:.3e}; "
          f"residual above (1-e^-Dtau)/tau form: "
          f"{' '.join('%.1e' % r for r in bl['residual_above_closed_form'])}")
    st = B["limits_and_identities"]["short_time_expansion"]
    print(f"   short-time O(tau) law residual = {st['abs_deviation']:.3e} "
          f"(predicted correction {st['predicted_correction']:.3e})")
    for k, v in B["cost"].items():
        if isinstance(v, dict):
            lo, hi = v["speedup_vs_exact_iqr"]
            print(f"   cost {k[:52]:54s} {v['per_eval_us_min']:8.3f} us/eval  "
                  f"speedup {v['speedup_vs_exact_median_of_ratios']:7.1f} [{lo:.1f},{hi:.1f}]")
    for k, v in B["tacache_interpolation_error"].items():
        print(f"   TauCache({k:>5s}) max rel interpolation error {v['max_rel']:.3e}")

    print("C. proposal densities and invalid mass")
    C = {"densities": _density_checks()}
    C["probe_configuration"] = {"beta": BETA,
                                "up": "one segment (start 0.5, length 2.5)",
                                "dn": "one segment (start 2.0, length 2.0)"}
    if not args.quick:
        C["invalid_mass"] = _invalid_mass()
        for cell, rec in C["invalid_mass"]["cells"].items():
            print(f"   {cell}:")
            for spin in ("up", "dn"):
                e = rec[spin]
                for nm in ("m1", "m4"):
                    cells = "  ".join(f"n{n}={e[f'{nm}_n{n}']:.5f}"
                                      for n in (48, 128, 256, 512, 4096))
                    print(f"      {nm} {spin}  {cells}  continuum={e[f'{nm}_continuum']:.5f}"
                          f"  (void={e['void_branch_mass']:.1f}, k={e['k']})")
                for nm in ("m1", "m4"):
                    en, rs, df = e[f"{nm}_n48_enumerated_vs_restated"]
                    print(f"      crosscheck {nm} {spin}: enumerated={en:.6f} "
                          f"restated={rs:.6f} diff={df:.2e}")

    print("D. complement involution and its Jacobian")
    Drec = _complement_checks()
    print(f"   K.K = id: structurally on all {Drec['n_configurations_tested']} "
          f"({Drec['n_structural_failures']} failures); bitwise-exact "
          f"{Drec['K_circ_K_bitwise_exact_on_all']} "
          f"({Drec['n_bitwise_failures_vs_exact_eq']} fail exact __eq__)")
    print(f"   max coordinate residual {Drec['max_coordinate_residual_abs']:.3e} = "
          f"{Drec['residual_over_kink_tolerance']:.2e} x KINK_TOLERANCE*beta")
    print(f"   |det DK| range over {Drec['n_jacobian_configs']} configs "
          f"({Drec['n_jacobian_dropped']} dropped): [{Drec['min_absdet']:.9f}, {Drec['max_absdet']:.9f}]")

    print("F. what the accepted M4 / D2 evidence is keyed on")
    F = _verification_instrument()
    print(f"   D2 keys on lattice bit strings via N_TAU: {F['D2_config_key']['uses_N_TAU']}")
    print(f"   E2F conjugation identity: {F['E2F_conjugation_identity_uses']}")

    print("G. full weight-evaluation cost, k_up = k_dn = 8")
    G = _weight_cost()
    for name, secs in G["rows"].items():
        rm = G["ratio_vs_accepted_production_median"][name]
        lo, hi = G["ratio_vs_accepted_production_iqr"][name]
        print(f"   {name[:56]:58s} min {1e6 * secs:9.2f} us  x{rm:5.2f} [{lo:.2f},{hi:.2f}]")
    print(f"   ratio statistic = median of per-round ratios over {G['rounds']} interleaved rounds; "
          f"baseline load drift {G['load_check']['baseline_max_over_min']:.2f}x")
    print(f"   same config for every route ({G['common_config']}); "
          f"continuum route on jittered config {1e6 * G['continuum_route_on_jittered_config_s']:.2f} us")
    print(f"   kernel delta() calls per weight eval = {G['memo']['delta_calls_per_weight_eval']} "
          f"({G['memo']['matrix_entries_per_weight_eval']} matrix entries), "
          f"memo miss fraction: lattice {G['memo']['miss_fraction']['on_lattice']:.4f}  "
          f"continuum {G['memo']['miss_fraction']['continuous']:.4f}")

    print("E. estimator and determinant interface")
    E = {"estimator": _estimator_checks(), "determinant": _determinant_interface()}
    print(f"   l_single vs identity max abs residual = {E['estimator']['max_abs_l_single_minus_identity']:.3e}")
    print(f"   determinant signature = {E['determinant']['signature']}")
    print(f"   determinant template lattice tokens = {E['determinant']['template_tokens_present']}")

    payload = {
        "stage": "P7-A0",
        "section": "architecture audit for a continuous bath and continuous imaginary time",
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "sampling_performed": False,
        "note": ("No Markov chain is run by this tool.  Every number below is either a static "
                 "inspection of existing source or the evaluation of an existing function on "
                 "explicit inputs."),
        "reference_parameters": {"beta": BETA, "gamma": GAMMA, "D": D, "n_tau_reference": 128},
        "A_static_audit": A,
        "B_kernel": B,
        "C_proposals": C,
        "D_complement": Drec,
        "E_estimator_and_determinant": E,
        "F_verification_instrument": F,
        "G_weight_cost": G,
    }
    with open(args.out, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(payload, fh, indent=2, sort_keys=False)
        fh.write("\n")
    print(f"\nwrote {os.path.relpath(args.out, _ROOT)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
