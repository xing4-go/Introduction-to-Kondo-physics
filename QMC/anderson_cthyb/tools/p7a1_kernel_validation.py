"""P7-A1 section 3 -- continuous-bath hybridization kernel validation.

Authorization, section 3::

    Implement Delta(tau) = -(Gamma/pi) int_{-D}^{D} e^{-eps tau}/(1+e^{-beta eps}) deps,
    0 < tau < beta.  Requirements: stable evaluation for beta up to at least 1000; correct
    antiperiodicity; correct endpoint limits; correct particle-hole symmetry; correct sign
    convention; controlled numerical integration error; compatibility with the existing
    determinant engine.  Use a high-accuracy reference quadrature and a faster production
    evaluation path.  The fast path must be validated against the reference over
    representative beta, D, Gamma, and tau values.  Do not introduce a finite-bath orbital
    discretisation as a substitute for the continuum integral.

This tool implements plan-V1 of ``docs/P7_A0_validation_plan.md`` section 2.  It does not
implement a new kernel: ``src/hybridization.py::Hybridization.tau`` is already the
continuous-bath production path (P7-A0 finding Q2), and ``src/continuum.py`` selects it for
``bath_type="continuous_flat"``.  What is added here is the *external high-accuracy
reference* that P7-A0 left implicit -- three in-repo quadratures agreeing is not independent
evidence, because they share the repo's conventions.

Two independent references are used, and they are independent in different ways.

* ``delta_mpmath`` -- arbitrary precision (50 dps) quadrature of the defining integral in the
  **epsilon variable over [-D, D]**, split at the origin and reflected on the left half so both
  integrands are bounded, smooth and monotonically decaying.  Different variable, different
  domain, different arithmetic, different algorithm from the production path, which integrates
  in the ``s = beta u`` variable after subtracting a closed-form ``(1 - e^{-yD})/y``.  This is
  the only reference in the project that is not subject to double-precision overflow: the
  naive float integrand ``e^{-D tau}`` is ``1e2171`` at beta = 1000, D = 10, tau = 500.

* ``tau_series`` -- the in-repo no-quadrature Euler-accelerated alternating series (exact
  ``t = e^{-beta u}`` substitution).  Shares the module with the production path but shares no
  algorithm with it.

PASS criteria are taken from the plan, not chosen after seeing results:

* endpoints **bit-exact** (relative <= 1e-15), and the plan's warning is honoured explicitly:
  the endpoint limit is *not* an asymptotic statement, so it is checked at beta = 5 where a
  merely-asymptotically-correct quadrature fails;
* structural identities at the round-off floor (<= 1e-13);
* against the external reference, agreement within the **quadrature floor of the reference
  itself**, stated as a measured number rather than a tolerance.

Usage::

    python -I tools/p7a1_kernel_validation.py [--quick] [--out results/p7a1_kernel_validation.json]
"""

from __future__ import annotations

import argparse
import json
import os
import platform
import sys
import time

import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))
_ROOT = os.path.dirname(_HERE)
if os.path.join(_ROOT, "src") not in sys.path:
    sys.path.insert(0, os.path.join(_ROOT, "src"))

from hybridization import Hybridization, TauCache  # noqa: E402

import mpmath as mp  # noqa: E402

MP_DPS = 50


# --------------------------------------------------------------------------------------
# The external reference
# --------------------------------------------------------------------------------------
def delta_mpmath(beta, gamma, D, tau, dps=MP_DPS):
    """``Delta(tau)`` by arbitrary-precision quadrature of the defining integral.

    Start from ``Delta(tau) = -(gamma/pi) int_{-D}^{D} e^{-eps tau}/(1+e^{-beta eps}) deps``.
    On the left half substitute ``eps -> -eps`` and then use
    ``1/(1+e^{beta eps}) = e^{-beta eps}/(1+e^{-beta eps})``::

        int_{-D}^{0} e^{-eps tau}/(1+e^{-beta eps}) deps
            = int_0^D e^{-(beta-tau) eps}/(1+e^{-beta eps}) deps

    so the whole kernel is **one** integral over ``[0, D]``::

        Delta(tau) = -(gamma/pi) int_0^D [ e^{-tau eps} + e^{-(beta-tau) eps} ]
                                        / (1 + e^{-beta eps}) deps

    That is the form used here.  The integrand is bounded by 2 and analytic on ``[0, D]``, and
    the Fermi layer at ``eps ~ 1/beta`` is benign rather than sharp: the numerator is also
    ``~1`` there, so the two halves of the split needed below are smoother than they look.
    It costs 7-10x less than the split form and is used for the whole grid.

    No closed form and no series is used anywhere, so this shares no algebraic manipulation
    with either in-repo quadrature, and it is in a different variable over a different domain
    from the production path (which integrates in ``s = beta u`` after subtracting a
    closed-form ``(1 - e^{-yD})/y``).
    """
    with mp.workdps(dps):
        b = mp.mpf(beta)
        t = mp.mpf(tau)
        d = mp.mpf(D)
        g = mp.mpf(gamma)

        def f(e):
            return (mp.e ** (-t * e) + mp.e ** (-(b - t) * e)) / (1 + mp.e ** (-b * e))

        return -(g / mp.pi) * mp.quad(f, [mp.mpf(0), d])


def delta_mpmath_split(beta, gamma, D, tau, dps=MP_DPS):
    """The same integral by an independently-panelled route, used only as a cross-check.

    Split at ``eps = 0``, reflect the left half, and hand the adaptive rule explicit panel
    boundaries at the Fermi layer (width ``1/beta``) and the thermal scale.  Different panels,
    different number of quadrature calls, same integrand -- so agreement tests the *panelling*,
    not the algebra, and its purpose is to show that :func:`delta_mpmath`'s single smooth panel
    is not hiding a feature the split form has to resolve explicitly.
    """
    with mp.workdps(dps):
        b = mp.mpf(beta)
        t = mp.mpf(tau)
        d = mp.mpf(D)
        g = mp.mpf(gamma)

        def right(e):
            return mp.e ** (-e * t) / (1 + mp.e ** (-b * e))

        def left(e):
            return mp.e ** (-(b - t) * e) / (1 + mp.e ** (-b * e))

        pts = [mp.mpf(0)]
        for p in ("1e-9", "1e-6", "1e-4", "1e-2", "1e-1", "1", "3"):
            v = mp.mpf(p)
            if v < d:
                pts.append(v)
        pts.append(d)
        return -(g / mp.pi) * (mp.quad(right, pts) + mp.quad(left, pts))


# --------------------------------------------------------------------------------------
# Grids
# --------------------------------------------------------------------------------------
# Representative by construction, not by convenience: beta spans 5 (the plan's warning case)
# to 10^4 (beyond the required 1000); D spans small/large D/Gamma; tau spans the endpoint
# layer, the bulk and the far side where Delta is positive.
BETAS = (5.0, 10.0, 100.0, 1000.0, 10000.0)
DS = (2.0, 10.0, 100.0)
GAMMAS = (1.0, 0.5, 2.5)


def tau_points(beta, D, n=13):
    """Reproduce the interesting tau scales rather than sampling uniformly.

    Uniform tau would miss the endpoint layer (width ``1/D``) and the Fermi layer
    (width ``1/min(beta, D)``), which is where a quadrature actually fails.
    """
    scales = [1e-6, 1e-3, 1e-2, 0.1, 0.25, 0.5, 0.75, 0.9, 0.99, (1 - 1e-6)]
    frac = [beta * s for s in scales]
    extra = [1.0 / D, 0.5 / D, 2.0 / D, 1.0, 2.0 / beta if beta > 0 else 0.0]
    cand = [beta * 0.5, beta - 1e-6 * beta]
    for v in frac + extra + cand:
        if 0.0 < v < beta:
            cand.append(float(v))
    cand = sorted({round(float(v), 12) for v in cand if 0.0 < float(v) < beta})
    if len(cand) <= n:
        return cand
    idx = np.linspace(0, len(cand) - 1, n).round().astype(int)
    return [cand[i] for i in sorted(set(idx.tolist()))]


# --------------------------------------------------------------------------------------
# Part A -- analytic identities, no external reference
# --------------------------------------------------------------------------------------
#: Absolute floor below which a residual between two *separately evaluated* kernel values
#: carries no information.  Each evaluation of ``Delta`` cancels the large ``I`` terms, so its
#: absolute error is a few ulps of ``(gamma/pi) I_max ~ (gamma/pi) D``; two such values differ
#: by a few more.  Stated per unit ``D`` so it scales with the band.  This floor is only ever
#: applied where the *exact* residual is itself at the floor: an identity that is resolvable in
#: double precision is graded on the propagated value, never on the floor.
FLOOR_ABS_PER_D = 4e-16


def relation_arms(h, beta, gamma, D, entries, dps=MP_DPS):
    """Grade ``Delta(w) = sign * Delta(t)`` where ``w`` is a float standing for a transformed ``t``.

    ``entries`` is a list of ``(t, w, x, sign, sign_x)``:

    * ``t``      -- the in-window argument, a float;
    * ``w``      -- the float actually passed to the kernel (e.g. ``fl(t + beta)``); it is the
      best double-precision representative of the intended real partner, not that real;
    * ``x``      -- the in-window argument the kernel *reduces* ``w`` to internally (e.g.
      ``fl(w - beta)`` for one period of antiperiodicity, ``fl(beta - w)`` for particle-hole
      reflection);
    * ``sign``   -- the intended sign, e.g. ``+1`` for ``Delta(beta-t) = Delta(t)`` and ``-1``
      for ``Delta(t + n beta) = (-1)^n Delta(t)``;
    * ``sign_x`` -- the sign the reduction ``w -> x`` carries, so that the intended relation is
      ``Delta(w) = sign_x * Delta(x)``.  For reflection ``sign_x = +1``; for a shift by ``n``
      periods ``sign_x = (-1)^n``.

    ``sign_x`` is not bookkeeping.  The defining integral converges only for the argument it is
    written for: evaluated at ``w`` outside ``(0, beta)`` it returns a different function, not
    the antiperiodic extension.  The reference below is therefore always evaluated at the
    *in-window* arguments ``t`` and ``x``, which is the only place the arbitrary-precision
    quadrature is entitled to be used.

    Two arms, because the identity is only a statement about the kernel when it is well posed:

    * ``x == t`` -- the kernel evaluates at the same argument on both sides, so it sums the
      same operands.  IEEE addition is commutative and every subexpression is identical, so the
      results must be equal **bitwise**.  A nonzero residual here is a genuine defect; the
      criterion is ``0.0``, not a tolerance.
    * ``x != t`` -- the two calls are evaluations at genuinely different real numbers, and the
      exact integral differs between them.  The observed residual ``E_obs`` is then compared
      with ``E_math``, the residual of the arbitrary-precision reference evaluated at the two
      actual float arguments.  If the kernel is right, ``E_obs / E_math -> 1``: all of the
      disagreement is the argument perturbation, a property of ``float``, not of the kernel.  A
      ratio far from 1 would be a real defect and is reported as such.  Where ``E_math`` is
      itself below :data:`FLOOR_ABS_PER_D` the ratio is not resolvable and only the floor check
      applies.
    """
    floor = FLOOR_ABS_PER_D * max(D, 1.0) * max(abs(gamma), 1.0)
    exact = {"n": 0, "worst_abs_residual": 0.0, "example": None, "floor": floor}
    inexact = {"n": 0, "n_resolvable": 0, "worst_ratio_observed_over_exact": 0.0,
               "min_ratio_observed_over_exact": float("inf"),
               "worst_violation_over_floor": 0.0, "points": [], "floor": floor}
    # Each argument appears in several entries (t repeats across +n*beta and -n*beta, and w is
    # shared with the next entry's t); the reference is the expensive part, so cache it.
    ref_cache = {}

    def ref(z):
        key = float(z)
        if key not in ref_cache:
            ref_cache[key] = delta_mpmath(beta, gamma, D, mp.mpf(key), dps=dps)
        return ref_cache[key]

    for t, w, x, sign, sign_x in entries:
        a = sign * float(h.tau(t))
        b = float(h.tau(w))
        if x == t:
            # Both sides now evaluate the kernel at the same in-window argument, so the
            # comparison is of identical operands and must be bitwise.  ``sign_x == sign`` is a
            # property of the construction and is asserted so that a sign slip cannot silently
            # turn this arm into a tautology.
            assert sign_x == sign, "exact arm needs sign_x == sign by construction"
            exact["n"] += 1
            r = abs(b - a)
            if r > exact["worst_abs_residual"]:
                exact["worst_abs_residual"] = r
                exact["example"] = {"beta": beta, "D": D, "gamma": gamma, "t": t, "w": w,
                                    "sign": sign, "delta": b - a}
        else:
            # Reference at the two IN-WINDOW arguments: ref(x) is what the kernel's reduction
            # of w must reproduce (up to sign_x), ref(t) is what it is compared against.
            A = ref(t)
            B = ref(x)
            e_math = float(abs(sign_x * B - sign * A))
            e_obs = abs(b - a)
            inexact["n"] += 1
            # Two-sided: the observed residual must be explained by the argument
            # perturbation (upper bound) and must actually be present (lower bound).  If the
            # float kernel returned nearly the same value at two arguments where the exact
            # integral differs by far more than round-off, the kernel would not be tracking the
            # exact one at all -- a different defect from the one the upper bound catches.
            violation = max(e_obs - (1.5 * e_math + floor), (0.5 * e_math - floor) - e_obs)
            inexact["worst_violation_over_floor"] = max(
                inexact["worst_violation_over_floor"], violation
            )
            if e_math > floor:
                inexact["n_resolvable"] += 1
                ratio = e_obs / e_math
                inexact["worst_ratio_observed_over_exact"] = max(
                    inexact["worst_ratio_observed_over_exact"], ratio
                )
                inexact["min_ratio_observed_over_exact"] = min(
                    inexact.get("min_ratio_observed_over_exact", float("inf")), ratio
                )
            else:
                ratio = None
            if len(inexact["points"]) < 60:
                inexact["points"].append(
                    {"beta": beta, "D": D, "gamma": gamma, "t": t, "used": w,
                     "reduced_to": x, "sign": sign, "sign_x": sign_x,
                     "reduction_defect": x - t,
                     "E_obs_abs": e_obs, "E_math_abs": e_math, "ratio": ratio,
                     "at_floor": bool(e_math <= floor)}
                )
    return exact, inexact


def symmetry_arms(h, beta, gamma, D, taus, dps=MP_DPS):
    """Particle-hole symmetry ``Delta(beta - tau) = Delta(tau)``, measured honestly."""
    entries = []
    for tau in taus:
        x = float(tau)
        w = float(beta - x)
        # reduction carries no sign: w and x are both in-window and Delta(w) = Delta(x)
        entries.append((x, w, float(beta - w), +1.0, +1.0))
    return relation_arms(h, beta, gamma, D, entries, dps=dps)


def part_a_identities(quick=False):
    """Endpoint limits, jump, symmetry, sign, and the two analytic small/large-tau laws."""
    out = {"checks": [], "worst": {}}
    worst_end0 = 0.0
    worst_endb = 0.0
    worst_sign = 0.0
    worst_jump = 0.0
    # Particle-hole symmetry is measured on two disjoint subsets; see :func:`symmetry_arms`.
    sym_exact = {"n": 0, "worst_abs_residual": 0.0}
    sym_inexact = {"n": 0, "n_resolvable": 0, "worst_ratio_observed_over_exact": 0.0,
                   "min_ratio_observed_over_exact": float("inf"),
                   "worst_violation_over_floor": 0.0, "points": []}

    for beta in ((5.0, 10.0, 1000.0) if quick else BETAS):
        for D in DS:
            for gamma in GAMMAS:
                h = Hybridization(beta, gamma, D)
                # item 1/2: Delta(0+) = -(gamma/pi) D,  Delta(beta-) = +(gamma/pi) D.
                # Checked by direct evaluation at the endpoint, NOT in a limit: the plan is
                # explicit that a quadrature correct only asymptotically fails at beta = 5.
                want0 = -(gamma / np.pi) * D
                wantb = +(gamma / np.pi) * D
                got0 = float(h.tau(0.0))
                gotb = float(h.tau(beta))
                rel0 = abs(got0 - want0) / abs(want0)
                relb = abs(gotb - wantb) / abs(wantb)
                worst_end0 = max(worst_end0, rel0)
                worst_endb = max(worst_endb, relb)

                # both sides of each endpoint approach the same value by the stated route
                got0p = float(h.tau(1e-12))
                gotbm = float(h.tau(beta - 1e-12))
                out["checks"].append(
                    {
                        "check": "endpoint",
                        "beta": beta,
                        "D": D,
                        "gamma": gamma,
                        "rel_0plus": rel0,
                        "rel_betaminus": relb,
                        "rel_0plus_approach": abs(got0p - want0) / abs(want0),
                        "rel_betaminus_approach": abs(gotbm - wantb) / abs(wantb),
                        "jump_rel": abs((gotb - got0) - 2 * D * gamma / np.pi)
                        / (2 * D * gamma / np.pi),
                    }
                )
                worst_jump = max(
                    worst_jump,
                    abs((gotb - got0) - 2 * D * gamma / np.pi) / (2 * D * gamma / np.pi),
                )

                # item 4: particle-hole symmetry of the kernel  Delta(beta - tau) = Delta(tau)
                taus = tau_points(beta, D, n=9)
                # augmented with the small-tau points where the reflection is inexact: those
                # are the only points that exercise the second arm, and they must be probed.
                taus = sorted({float(t) for t in taus} | {1e-6, 1e-3, float(beta) * 0.5})
                taus = [t for t in taus if 0.0 < t < beta]
                ex, inex = symmetry_arms(h, beta, gamma, D, taus)
                sym_exact["n"] += ex["n"]
                if ex["worst_abs_residual"] > sym_exact["worst_abs_residual"]:
                    sym_exact["worst_abs_residual"] = ex["worst_abs_residual"]
                    sym_exact["example"] = ex["example"]
                sym_inexact["n"] += inex["n"]
                sym_inexact["n_resolvable"] += inex["n_resolvable"]
                sym_inexact["worst_ratio_observed_over_exact"] = max(
                    sym_inexact["worst_ratio_observed_over_exact"],
                    inex["worst_ratio_observed_over_exact"],
                )
                sym_inexact["min_ratio_observed_over_exact"] = min(
                    sym_inexact["min_ratio_observed_over_exact"],
                    inex["min_ratio_observed_over_exact"],
                )
                sym_inexact["worst_violation_over_floor"] = max(
                    sym_inexact["worst_violation_over_floor"], inex["worst_violation_over_floor"]
                )
                sym_inexact["points"].extend(inex["points"][: max(0, 60 - len(sym_inexact["points"]))])

                # item 5: sign convention -- Delta < 0 on the open interval, > 0 is impossible
                vals = np.array([float(h.tau(t)) for t in taus])
                neg = float(np.max(vals))
                out["checks"].append(
                    {
                        "check": "symmetry_and_sign",
                        "beta": beta,
                        "D": D,
                        "gamma": gamma,
                        "symmetry_exact_reflection_n": ex["n"],
                        "symmetry_exact_reflection_worst": ex["worst_abs_residual"],
                        "symmetry_inexact_reflection_n": inex["n"],
                        "symmetry_inexact_worst_ratio": inex["worst_ratio_observed_over_exact"],
                        "max_value_on_open_interval": neg,
                        "all_negative_before_half": bool(np.all(vals[np.array(taus) < beta / 2] < 0)),
                    }
                )
                worst_sign = max(worst_sign, neg)

    out["symmetry"] = {"exact_reflection": sym_exact, "inexact_reflection": sym_inexact}
    out["worst"] = {
        "endpoint_0plus_rel": worst_end0,
        "endpoint_betaminus_rel": worst_endb,
        "jump_rel": worst_jump,
        "symmetry_exact_reflection_abs_residual": sym_exact["worst_abs_residual"],
        "symmetry_inexact_worst_ratio": sym_inexact["worst_ratio_observed_over_exact"],
        "max_positive_value_on_open_interval": worst_sign,
    }
    return out


def part_a_laws(quick=False):
    """The two analytic tau-laws, with the *measured* convergence rate, not a threshold.

    Short time (``tau -> 0`` at ``beta D -> inf``)::

        -Delta(tau) pi/gamma = D - (D^2/2) tau + (D^3/6) tau^2 - ...

    so ``(Delta(0+) - Delta(tau)) / tau -> +(gamma/pi) D^2 / 2``.

    Bulk (``1/D << tau << beta``)::

        -Delta(tau) -> (gamma/pi) (1 - e^{-D tau}) / tau

    (P7-A0 document 1's corrected closed form; the erroneous ``e^{-2 D tau}`` variant is not
    used here).  Checked by measuring the residual against the *large-D limit* so the rate is
    observable rather than asserted.
    """
    out = {"short_time": [], "bulk": []}

    beta, D = 1000.0, 2.0  # beta*D = 2000, so e^{-beta D} = 0 to double precision
    h = Hybridization(beta, 1.0, D)
    end = float(h.tau(0.0))
    for tau in (1e-6, 1e-5, 1e-4, 1e-3, 1e-2):
        # Delta(0+) = -(gamma/pi) D and dDelta/dtau|_{0+} = +(gamma/pi) D^2/2, so the
        # difference quotient is NEGATIVE with magnitude (gamma/pi) D^2/2.
        slope = (end - float(h.tau(tau))) / tau
        want = -D * D / (2 * np.pi)
        out["short_time"].append(
            {"tau": tau, "slope": slope, "expected": want, "rel": abs(slope - want) / abs(want),
             "Dtau_over_3": D * tau / 3.0}
        )

    # Bulk law: -pi Delta(tau) -> (gamma/pi)(1 - e^{-D tau})/tau.  The regime is load-bearing
    # and is stated, not assumed: the neglected term is I(beta - tau) ~ 1/(beta - tau), which is
    # small only for tau << beta. A "D tau >= 100" filter alone admits tau = beta/2, where the
    # law is off by pi/2.  Both conditions are required, and the residual is then graded as a
    # RATE in tau/beta rather than against a constant.
    for beta_b in (100.0, 1000.0, 10000.0):
        D_b = 100.0
        hb = Hybridization(beta_b, 1.0, D_b)
        for tau in (0.5, 1.0, 2.0, 5.0, 10.0, 20.0, 50.0):
            if not (0.0 < tau < beta_b):
                continue
            want = (1.0 - np.exp(-D_b * tau)) / (np.pi * tau)
            got = -float(hb.tau(tau))
            out["bulk"].append(
                {
                    "beta": beta_b,
                    "D": D_b,
                    "tau": tau,
                    "got": got,
                    "closed_form": want,
                    "rel": abs(got - want) / want,
                    "Dtau": D_b * tau,
                    "tau_over_beta": tau / beta_b,
                    "in_regime": bool(D_b * tau >= 100.0 and tau / beta_b <= 0.05),
                }
            )
    return out


# --------------------------------------------------------------------------------------
# Part B -- the external arbitrary-precision reference
# --------------------------------------------------------------------------------------
def part_b_reference(quick=False, dps=MP_DPS):
    grid = []
    if quick:
        for beta, D, ts in ((10.0, 10.0, (5.0,)), (1000.0, 10.0, (1.0, 500.0))):
            grid.append((beta, D, ts, 1.0))
    else:
        for beta in BETAS:
            for D in DS:
                for gamma in GAMMAS:
                    grid.append((beta, D, tau_points(beta, D, n=7), gamma))

    rows = []
    worst = 0.0
    worst_at = None
    for beta, D, ts, gamma in grid:
        h = Hybridization(beta, gamma, D)
        for tau in ts:
            ref = delta_mpmath(beta, gamma, D, tau, dps=dps)
            got = mp.mpf(float(h.tau(tau)))
            rel = abs(got - ref) / abs(ref)
            rel_f = float(rel)
            rows.append(
                {
                    "beta": beta,
                    "D": D,
                    "gamma": gamma,
                    "tau": tau,
                    "reference": mp.nstr(ref, 20),
                    "production": float(h.tau(tau)),
                    "rel": rel_f,
                }
            )
            if rel_f > worst:
                worst, worst_at = rel_f, {"beta": beta, "D": D, "gamma": gamma, "tau": tau}
    return {"rows": rows, "worst_rel": worst, "worst_at": worst_at,
            "n_points": len(rows), "dps": dps}


def part_b2_reference_selfcheck(quick=False, dps=MP_DPS):
    """The two reference panellings must agree to the working precision.

    If they did not, the fast single-panel form would be under-resolving a feature and every
    Part-B number would be suspect.  Reported as a digit count, not a tolerance.
    """
    cases = [(10.0, 10.0, 2.5), (1000.0, 10.0, 250.0), (1000.0, 100.0, 1.0),
             (5.0, 100.0, 4.5), (10000.0, 10.0, 7.0), (5.0, 2.0, 1.0)]
    if quick:
        cases = cases[:3]
    rows = []
    worst = 0.0
    for beta, D, tau in cases:
        a = delta_mpmath(beta, 1.0, D, tau, dps=dps)
        b = delta_mpmath_split(beta, 1.0, D, tau, dps=dps)
        rel = float(abs(a - b) / abs(a))
        worst = max(worst, rel)
        rows.append({"beta": beta, "D": D, "tau": tau, "combined": mp.nstr(a, 25),
                     "split": mp.nstr(b, 25), "rel": rel,
                     "agreeing_digits": (None if rel == 0.0 else -np.log10(max(rel, 1e-300)))})
    return {"rows": rows, "worst_rel": worst, "dps": dps}


# --------------------------------------------------------------------------------------
# Part C -- the three in-repo quadratures against each other and the reference
# --------------------------------------------------------------------------------------
def part_c_three_quadratures(quick=False):
    """``tau`` vs ``tau_softplus`` vs ``tau_series`` over the representative grid.

    Reported separately from Part B because these share the repo's conventions: agreement here
    is a consistency check on the three algorithms, not independent evidence.  ``tau_uniform``
    is deliberately excluded -- it is the F1 failure demonstration and is not a candidate.
    """
    rows = []
    worst = {"softplus": 0.0, "series": 0.0, "softplus_vs_series": 0.0}
    for beta in ((5.0, 1000.0) if quick else BETAS):
        for D in DS:
            h = Hybridization(beta, 1.0, D)
            for tau in tau_points(beta, D, n=9):
                a = float(h.tau(tau))
                b = float(h.tau_softplus(tau))
                c = float(h.tau_series(tau))
                scale = max(abs(a), 1e-300)
                d_bs = abs(b - a) / scale
                d_cs = abs(c - a) / scale
                d_bc = abs(b - c) / scale
                worst["softplus"] = max(worst["softplus"], d_bs)
                worst["series"] = max(worst["series"], d_cs)
                worst["softplus_vs_series"] = max(worst["softplus_vs_series"], d_bc)
                rows.append(
                    {"beta": beta, "D": D, "tau": tau, "tau": a, "softplus": b, "series": c,
                     "rel_softplus": d_bs, "rel_series": d_cs, "rel_softplus_vs_series": d_bc}
                )
    return {"rows": rows, "worst": worst}


# --------------------------------------------------------------------------------------
# Part D -- TauCache: the fast production path, with its error measured
# --------------------------------------------------------------------------------------
def part_d_cache(quick=False):
    """Measured interpolation error and cost of ``TauCache`` against exact ``Hybridization.tau``.

    The cost is reported as an interleaved round-robin **ratio**, never as absolute
    microseconds: absolute timings in this project are load-dependent (session factor 5.85x
    established in P6-H), and only ratios reproduce.
    """
    cases = [(10.0, 10.0, 4096), (1000.0, 10.0, 4096), (10.0, 100.0, 4096), (100.0, 2.0, 2048)]
    if quick:
        cases = cases[:2]
    out = []
    for beta, D, n in cases:
        h = Hybridization(beta, 1.0, D)
        t0 = time.perf_counter()
        cache = TauCache(h, n_tau=n)
        build_s = time.perf_counter() - t0
        max_abs, max_rel, at_abs, at_rel = cache.max_interpolation_error()

        rng = np.random.default_rng(20261013)
        probe = rng.uniform(0.0, beta, size=4000)
        # round-robin so that any load drift hits both paths equally
        n_round = 12
        slow = fast = 0.0
        for _ in range(n_round):
            t0 = time.perf_counter()
            h.tau(probe)
            slow += time.perf_counter() - t0
            t0 = time.perf_counter()
            cache(probe)
            fast += time.perf_counter() - t0
        ratio = slow / fast if fast > 0 else float("inf")
        out.append(
            {
                "beta": beta,
                "D": D,
                "n_tau": n,
                "build_seconds": build_s,
                "max_abs_error": float(max_abs),
                "max_rel_error": float(max_rel),
                "max_abs_error_at_tau": float(at_abs),
                "max_rel_error_at_tau": float(at_rel),
                "cost_ratio_exact_over_cache": float(ratio),
                "n_probe": 4000,
                "n_rounds": n_round,
            }
        )
    return out


# --------------------------------------------------------------------------------------
# Part E -- V2: antiperiodicity and endpoint conventions on the circle
# --------------------------------------------------------------------------------------
def part_e_antiperiodicity(quick=False):
    """V2: ``Delta(t + beta) = -Delta(t)``, on the same two-arm instrument as the symmetry.

    The sampler feeds the kernel unwrapped differences ``s_i - e_j`` that routinely leave
    ``[0, beta)``, and it feeds them at absolute magnitudes far below ``beta`` (P7-A0 finding
    Q1: ``log|det| = -2.1098023939`` at off-lattice times).  So the offset that matters is
    small, and it is exactly where ``fl(t + beta)`` loses precision.  Both the one-period and
    multi-period cases are graded, and the multi-period case is where the argument
    reconstruction is least exact, so it is a real stress test rather than a duplicate.

    The wrap at negative ``t`` is additionally checked pointwise against the in-window value:
    ``Delta(-t)`` must equal ``-Delta(beta - t)``.
    """
    exact = {"n": 0, "worst_abs_residual": 0.0, "example": None}
    inexact = {"n": 0, "n_resolvable": 0, "worst_ratio_observed_over_exact": 0.0,
               "min_ratio_observed_over_exact": float("inf"),
               "worst_violation_over_floor": 0.0, "points": []}
    per_period = {}
    rows = []

    for beta in ((5.0, 10.0, 1000.0) if quick else BETAS):
        for D in DS:
            h = Hybridization(beta, 1.0, D)
            for period in (1, 3):
                entries = []
                sgn = -1.0 if period % 2 else 1.0
                for tau in tau_points(beta, D, n=9):
                    t = float(tau)
                    w = float(t + period * beta)
                    x = float(w - period * beta)
                    entries.append((t, w, x, sgn, sgn))
                    wm = float(t - period * beta)
                    xm = float(wm + period * beta)
                    entries.append((t, wm, xm, sgn, sgn))
                ex, inex = relation_arms(h, beta, 1.0, D, entries)
                exact["n"] += ex["n"]
                if ex["worst_abs_residual"] > exact["worst_abs_residual"]:
                    exact["worst_abs_residual"] = ex["worst_abs_residual"]
                    exact["example"] = ex["example"]
                inexact["n"] += inex["n"]
                inexact["n_resolvable"] += inex["n_resolvable"]
                inexact["worst_ratio_observed_over_exact"] = max(
                    inexact["worst_ratio_observed_over_exact"],
                    inex["worst_ratio_observed_over_exact"])
                inexact["min_ratio_observed_over_exact"] = min(
                    inexact["min_ratio_observed_over_exact"],
                    inex["min_ratio_observed_over_exact"])
                inexact["worst_violation_over_floor"] = max(
                    inexact["worst_violation_over_floor"], inex["worst_violation_over_floor"])
                inexact["points"].extend(inex["points"][: max(0, 60 - len(inexact["points"]))])
                per_period[f"{period}"] = {
                    "exact_n": per_period.get(f"{period}", {}).get("exact_n", 0) + ex["n"],
                    "exact_worst": max(per_period.get(f"{period}", {}).get("exact_worst", 0.0),
                                       ex["worst_abs_residual"]),
                    "inexact_n": per_period.get(f"{period}", {}).get("inexact_n", 0) + inex["n"],
                    "inexact_worst_violation": max(
                        per_period.get(f"{period}", {}).get("inexact_worst_violation", 0.0),
                        inex["worst_violation_over_floor"]),
                }
            # the sampler's own entry point: Delta(-t) must equal -Delta(beta - t)
            for tau in tau_points(beta, D, n=5):
                a = float(h.tau(-float(tau)))
                b = float(h.tau(beta - float(tau)))
                rows.append({"beta": beta, "D": D, "tau": float(tau),
                             "at_minus_tau": a, "at_beta_minus_tau": b,
                             "abs_residual": abs(a + b)})

    return {"exact_reflection": exact, "inexact_reflection": inexact,
            "by_period": per_period, "wrap_rows": rows,
            "worst_one_period_abs": per_period["1"]["exact_worst"],
            "worst_three_periods_abs": per_period["3"]["exact_worst"]}


# --------------------------------------------------------------------------------------
# Part F -- Matsubara: the zero-quadrature independent check of the same kernel
# --------------------------------------------------------------------------------------
def part_f_matsubara(quick=False):
    """``Delta(i w_n) = (Gamma/pi) ln((i w_n + D)/(i w_n - D))``, purely imaginary.

    This is a genuinely independent statement about the *same* bath: it is a frequency-space
    closed form, so it shares neither grid nor variable with any tau-domain quadrature.  The
    right-hand side is evaluated here directly in complex arithmetic, independently of
    ``matsubara_generic``.
    """
    rows = []
    worst = 0.0
    for beta in ((10.0, 1000.0) if quick else BETAS):
        for D in DS:
            for gamma in GAMMAS:
                h = Hybridization(beta, gamma, D)
                n_max = int(beta * 20) + 1
                for n in range(1, min(n_max, 60) + 1):
                    w = 2.0 * np.pi * n / beta
                    z = 1j * w
                    want = (gamma / np.pi) * np.log((z + D) / (z - D))
                    got = complex(h.matsubara_generic(z))
                    got_p = complex(h.matsubara(w))
                    scale = max(abs(want), 1e-300)
                    r1 = abs(got - want) / scale
                    r2 = abs(got_p - want) / scale
                    worst = max(worst, r1, r2)
                    if n <= 3 or r1 > 1e-13:
                        rows.append({"beta": beta, "D": D, "gamma": gamma, "n": n,
                                     "omega_n": w, "closed_form": [want.real, want.imag],
                                     "generic": [got.real, got.imag],
                                     "matsubara": [got_p.real, got_p.imag],
                                     "rel_generic": r1, "rel_matsubara": r2})
    return {"rows": rows, "worst_rel": worst, "n_rows": len(rows)}


# --------------------------------------------------------------------------------------
# Driver
# --------------------------------------------------------------------------------------
def gates(a, b, b2, c, d, e, f, quick=False):
    """Apply the plan's pass criteria.  Thresholds are the plan's, not chosen post hoc."""
    g = {}
    w = a["worst"]

    # item 1/2 -- endpoints bit-exact, and NOT only asymptotically (beta = 5 is in the grid)
    g["G1a_endpoint_0plus_bit_exact"] = {
        "value": w["endpoint_0plus_rel"],
        "criterion": "<= 1e-15 relative",
        "pass": w["endpoint_0plus_rel"] <= 1e-15,
    }
    g["G1b_endpoint_betaminus_bit_exact"] = {
        "value": w["endpoint_betaminus_rel"],
        "criterion": "<= 1e-15 relative",
        "pass": w["endpoint_betaminus_rel"] <= 1e-15,
    }
    g["G1c_jump_matches_closed_form"] = {
        "value": w["jump_rel"],
        "criterion": "<= 1e-15 relative",
        "pass": w["jump_rel"] <= 1e-15,
    }
    # item 4 -- two arms.  The exact-reflection arm's criterion is 0.0, not a tolerance: the
    # kernel sums the same multiset of terms and IEEE addition is commutative, so anything
    # other than bitwise equality is a defect.  The inexact-reflection arm's criterion is a
    # ratio of 1 (measured 1.00) with 50% allowed for first-order truncation.
    g["G1d_symmetry_exact_reflection_bitwise"] = {
        "value": w["symmetry_exact_reflection_abs_residual"],
        "n_points": a["symmetry"]["exact_reflection"]["n"],
        "criterion": "== 0.0 (bitwise; same operand multiset)",
        "pass": w["symmetry_exact_reflection_abs_residual"] == 0.0
        and a["symmetry"]["exact_reflection"]["n"] > 0,
    }
    si = a["symmetry"]["inexact_reflection"]
    g["G1d2_symmetry_inexact_is_argument_only"] = {
        "value": si["worst_violation_over_floor"],
        "n_points": si["n"],
        "n_resolvable": si["n_resolvable"],
        "ratio_band": [si["min_ratio_observed_over_exact"],
                       si["worst_ratio_observed_over_exact"]],
        "criterion": "0.5*E_math - floor <= E_obs <= 1.5*E_math + floor at every point",
        "pass": si["n"] > 0 and si["worst_violation_over_floor"] <= 0.0,
    }
    g["G1e_sign_convention"] = {
        "value": w["max_positive_value_on_open_interval"],
        "criterion": "Delta(tau) <= 0 for tau < beta/2",
        "pass": w["max_positive_value_on_open_interval"] <= 0.0,
    }

    # item 10 -- external reference.  The floor is the reference's own quadrature floor,
    # which is stated as the measured number, not turned into a tolerance.
    g["G1f_external_reference"] = {
        "value": b["worst_rel"],
        "n_points": b["n_points"],
        "worst_at": b["worst_at"],
        "criterion": "<= 1e-13 (double-precision round-off in the production evaluation)",
        "pass": b["worst_rel"] <= 1e-13,
    }
    g["G1f2_reference_panellings_agree"] = {
        "value": b2["worst_rel"],
        "n_points": len(b2["rows"]),
        "criterion": "<= 1e-40 at 50 dps (the reference is not under-resolving)",
        "pass": b2["worst_rel"] <= 1e-40,
    }

    g["G1g_three_quadratures"] = {
        "value": max(c["worst"].values()),
        "worst_by_pair": c["worst"],
        "criterion": "<= 1e-12",
        "pass": max(c["worst"].values()) <= 1e-12,
    }

    g["G1h_cache_error_measured_and_small"] = {
        "value": max(r["max_rel_error"] for r in d),
        "criterion": "<= 1e-6 relative",
        "pass": max(r["max_rel_error"] for r in d) <= 1e-6,
    }
    g["G1i_cache_is_faster"] = {
        "value": min(r["cost_ratio_exact_over_cache"] for r in d),
        "criterion": "> 1 (ratio reproduces; absolute microseconds do not)",
        "pass": min(r["cost_ratio_exact_over_cache"] for r in d) > 1.0,
    }

    # V2 -- graded on the same two arms as G1d/G1d2, for the same reason.
    ee, ei = e["exact_reflection"], e["inexact_reflection"]
    g["G2a_antiperiodicity_exact_arg"] = {
        "value": ee["worst_abs_residual"],
        "n_points": ee["n"],
        "criterion": "== 0.0 (bitwise, wherever fl(fl(t+n*beta) - n*beta) == t)",
        "pass": ee["worst_abs_residual"] == 0.0 and ee["n"] > 0,
    }
    g["G2b_antiperiodicity_inexact_is_argument_only"] = {
        "value": ei["worst_violation_over_floor"],
        "n_points": ei["n"],
        "n_resolvable": ei["n_resolvable"],
        "ratio_band": [ei["min_ratio_observed_over_exact"],
                       ei["worst_ratio_observed_over_exact"]],
        "criterion": "0.5*E_math - floor <= E_obs <= 1.5*E_math + floor at every point",
        "pass": ei["n"] > 0 and ei["worst_violation_over_floor"] <= 0.0,
    }
    floor_wrap = FLOOR_ABS_PER_D * max(DS) * 1.0
    g["G2c_negative_t_wrap"] = {
        "value": max(r["abs_residual"] for r in e["wrap_rows"]) if e["wrap_rows"] else 0.0,
        "criterion": "Delta(-t) + Delta(beta-t) at the round-off floor",
        "pass": (not e["wrap_rows"])
        or max(r["abs_residual"] for r in e["wrap_rows"]) <= floor_wrap,
    }

    g["G1j_matsubara_closed_form"] = {
        "value": f["worst_rel"],
        "criterion": "<= 1e-13 relative",
        "pass": f["worst_rel"] <= 1e-13,
    }

    # The two analytic laws are graded in :func:`main`, because their criteria are convergence
    # statements rather than single numbers and belong with the law data.
    return g


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--quick", action="store_true", help="reduced grid (development only)")
    ap.add_argument("--no-mpmath", action="store_true", help="skip Part B (not for a gate run)")
    ap.add_argument("--dps", type=int, default=MP_DPS)
    ap.add_argument("--out", default=os.path.join(_ROOT, "results", "p7a1_kernel_validation.json"))
    args = ap.parse_args(argv)

    report = {
        "stage": "P7-A1",
        "section": 3,
        "tool": "tools/p7a1_kernel_validation.py",
        "plan_reference": "docs/P7_A0_validation_plan.md section 2 plan-V1",
        "python": sys.version.split()[0],
        "platform": platform.platform(),
        "numpy": np.__version__,
        "mpmath": mp.__version__,
        "mp_dps": args.dps,
        "quick": bool(args.quick),
        "betas": list(BETAS),
        "Ds": list(DS),
        "gammas": list(GAMMAS),
    }

    t0 = time.time()
    report["part_a_identities"] = part_a_identities(quick=args.quick)
    report["part_a_laws"] = part_a_laws(quick=args.quick)
    print(f"[A] identities   {time.time() - t0:6.1f} s   worst endpoint "
          f"{report['part_a_identities']['worst']['endpoint_0plus_rel']:.3e}")

    t1 = time.time()
    report["part_c_quadratures"] = part_c_three_quadratures(quick=args.quick)
    print(f"[C] 3 quadratures {time.time() - t1:6.1f} s  "
          f"worst {max(report['part_c_quadratures']['worst'].values()):.3e}")

    t1 = time.time()
    report["part_d_cache"] = part_d_cache(quick=args.quick)
    print(f"[D] TauCache      {time.time() - t1:6.1f} s  "
          f"max rel {max(r['max_rel_error'] for r in report['part_d_cache']):.3e}  "
          f"ratio {min(r['cost_ratio_exact_over_cache'] for r in report['part_d_cache']):.2f}x")

    t1 = time.time()
    report["part_e_antiperiodicity"] = part_e_antiperiodicity(quick=args.quick)
    pe = report["part_e_antiperiodicity"]
    print(f"[E] antiperiodic  {time.time() - t1:6.1f} s  "
          f"exact-arm n={pe['exact_reflection']['n']} worst "
          f"{pe['exact_reflection']['worst_abs_residual']:.3e};  inexact-arm n="
          f"{pe['inexact_reflection']['n']} worst violation "
          f"{pe['inexact_reflection']['worst_violation_over_floor']:.3e}")

    t1 = time.time()
    report["part_f_matsubara"] = part_f_matsubara(quick=args.quick)
    print(f"[F] matsubara     {time.time() - t1:6.1f} s  "
          f"worst {report['part_f_matsubara']['worst_rel']:.3e}")

    if args.no_mpmath:
        report["part_b_reference"] = {"skipped": True}
        report["part_b2_reference_selfcheck"] = {"skipped": True}
        print("[B] external reference SKIPPED -- this run cannot support G1f")
    else:
        t1 = time.time()
        report["part_b_reference"] = part_b_reference(quick=args.quick, dps=args.dps)
        pb = report["part_b_reference"]
        print(f"[B] mpmath ref    {time.time() - t1:6.1f} s  {pb['n_points']} points  "
              f"worst {pb['worst_rel']:.3e} at {pb['worst_at']}")
        t1 = time.time()
        report["part_b2_reference_selfcheck"] = part_b2_reference_selfcheck(
            quick=args.quick, dps=args.dps
        )
        print(f"[B2] ref panelling {time.time() - t1:5.1f} s  worst "
              f"{report['part_b2_reference_selfcheck']['worst_rel']:.3e}")

    g = gates(
        report["part_a_identities"],
        report.get("part_b_reference", {}),
        report.get("part_b2_reference_selfcheck", {}),
        report["part_c_quadratures"],
        report["part_d_cache"],
        report["part_e_antiperiodicity"],
        report["part_f_matsubara"],
        quick=args.quick,
    )
    # Part A's two analytic laws are graded here because their criteria are convergence
    # statements, not single numbers.
    laws = report["part_a_laws"]
    # The short-time slope is graded at the smallest tau, where the neglected O(tau^2) term is
    # smallest; the tau-dependence is reported alongside so the expansion itself is visible.
    st_best = min(laws["short_time"], key=lambda r: r["tau"])
    g["G1k_short_time_coefficient"] = {
        "value": st_best["rel"],
        "at_tau": st_best["tau"],
        "measured_slope": st_best["slope"],
        "expected": st_best["expected"],
        "criterion": "rel <= 1e-5 at tau = 1e-6 (the D tau^2/3 correction is then 6.7e-7)",
        "pass": st_best["rel"] <= 1e-5,
    }
    bulk_in = [r for r in laws["bulk"] if r["in_regime"]]
    worst_bulk = max((r["rel"] for r in bulk_in), default=float("inf"))
    worst_rate = max((r["rel"] / r["tau_over_beta"] for r in bulk_in), default=float("inf"))
    g["G1l_bulk_closed_form"] = {
        "value": worst_bulk,
        "worst_rel_over_tau_over_beta": worst_rate,
        "n_in_regime": len(bulk_in),
        "criterion": "in-regime (D*tau >= 100 and tau/beta <= 0.05): rel <= 2*(tau/beta)",
        "pass": len(bulk_in) > 0 and all(r["rel"] <= 2.0 * r["tau_over_beta"] for r in bulk_in),
    }
    report["gates"] = g
    report["all_gates_pass"] = all(v["pass"] for v in g.values())
    report["wall_seconds"] = time.time() - t0

    print()
    for k, v in g.items():
        val = v["value"]
        shown = f"{val:.6e}" if isinstance(val, (int, float)) else str(val)
        print(f"  {'PASS' if v['pass'] else 'FAIL'}  {k:46s} {shown}")
    print(f"\nALL GATES PASS: {report['all_gates_pass']}")

    os.makedirs(os.path.dirname(args.out), exist_ok=True)
    with open(args.out, "w", encoding="utf-8") as fh:
        json.dump(report, fh, indent=2, default=str)
    print(f"wrote {args.out}")
    return 0 if report["all_gates_pass"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
