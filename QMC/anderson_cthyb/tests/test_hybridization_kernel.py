"""Tests B2, B2b, B3 and the F1 regression -- the hybridization kernel ``Delta``.

What is being tested
--------------------
``docs/P0_test_matrix.md`` asks for:

* **B2** -- the numeric Fourier transform of the ``tau``-space kernel against the closed form
  (2.1): ``int_0^beta dtau exp(i w_n tau) Delta_num(tau)`` vs
  ``-i Gamma sgn(w_n)[1 - (2/pi) arctan(|w_n|/D)]``, for ``beta Gamma in {5, 20, 100}``,
  ``D/Gamma in {2, 10, 1000}``, ``n = -50 .. 50``, absolute error ``< 1e-10``; the
  ``D/Gamma = 1000`` column is mandatory.  Plus the two independent ``tau``-space forms (2.3)
  and (2.4) agreeing to ``< 1e-10``.
* **B2b** -- the *grading* requirement of spec section 2.5 / finding F1: the ``tau`` quadrature
  must be graded at ``u ~ 1/tau``, and an ungraded rule must be *shown* to fail rather than
  merely asserted to be worse.
* **B3** -- the structural limits: ``Delta(tau) = Delta(beta - tau)``,
  ``Delta(tau + beta) = -Delta(tau)``, the endpoint values ``Delta(0+) = Delta(beta-) =
  -(Gamma/pi) D`` and ``Delta(0-) = +(Gamma/pi) D``, the ``D -> infinity`` closed form, and the
  discrete-bath construction ``sum_k |V_k|^2 G_k(tau)``.
* the **F1 regression** -- the uniform-GL failure threshold as a function of ``(beta, D, tau)``.

The quadrature, and two traps that produce wrong answers rather than visible error
------------------------------------------------------------------------------------
The Fourier test needs an independent quadrature accurate to better than the ``1e-10`` it is
checking.  Two traps were hit, and both are worth recording because neither shows up as a
degrading quadrature:

1. **The frequency.**  Integrating ``exp(i n tau)`` (integer ``n``) instead of
   ``exp(i w_n tau)`` with ``w_n = (2n+1) pi / beta`` gives an ``O(1)`` error that is
   *identical on every mesh*, so refining the grid never exposes it.  That is exactly what the
   first version of this diagnostic did, and it cost a detour: the ``O(1)`` errors were
   initially attributed to a mesh that failed to cover ``[0, beta]``, which was wrong.
2. **Panels wider than a few oscillation periods.**  With the frequency fixed, the error tracked
   the widest panel against the period of the fastest mode: widest panel ``1.25`` (about ten
   periods at ``n = 50``) gave ``2.2e-1``; ``1.03`` gave ``1.0e-7``.  ``p2_reference.fourier_mesh``
   therefore grows a geometric head up to a panel width of one sixteenth of a period.  It needs
   no knowledge of ``D``: the head spans every decade between ``1e-13 beta`` and that width, so
   the ``1/D`` boundary layer always lands inside the graded region.

Measured over all nine ``(beta, D)`` combinations (``ppq`` = panels per period):

    ppq = 16 : worst absolute error 6.3e-13   (target 1e-10)
    ppq = 32 : worst absolute error 7.1e-13

Refining *increases* the error, so both sit at the round-off floor of a 300k-point sum rather
than at a quadrature limit.

Finding F1, re-measured: the uniform-rule threshold
---------------------------------------------------
The note carried over from P1 recorded the threshold as "*n\\* ~ 2 sqrt(beta D), tau-independent*".
A *bisected* scan gives a sharper and partly different law.  (Bisection, not a node scan: a scan
over powers of two is what produced the wrong P1 characterisation -- near an exponentially-onset
threshold a coarse node sequence cannot locate the crossing at all.)  The bisection was run as a
one-off diagnostic and its result is tabulated here; the tests assert the law by *evaluation*
rather than by re-inverting it, because inverting is ``O(n^3)`` per step and answers a question
two evaluations already settle.  Writing ``n*(tau) = C(tau) sqrt(beta D)`` for the node count at
which the *ungraded* rule first reaches ``1e-8`` relative error:

    beta   D      beta*D    sqrt(beta*D)   n*(beta/2)   n*/sqrt(beta*D)
       5   2          10          3.16           12            3.79
       5  10          50          7.07           27            3.82
       5 100         500         22.36           91            4.07
       5 1000       5000         70.71          289            4.09
      20  20         400         20.00           82            4.10
      20 200        4000         63.25          258            4.08
     100 100       10000        100.00          409            4.09
     100 1000     100000        316.23         1294            4.09

So at ``tau = beta/2`` the prefactor is ``4.08``, constant to ``+/-0.02`` over four decades of
``beta D`` -- not ``2``.  And ``n*`` is *not* ``tau``-independent, though only mildly so; for
``beta = 5``, ``D = 100``:

    tau/beta :  0.001  0.010  0.050  0.100  0.200  0.300  0.400  0.500
    n*/sqrt  :   1.79   2.46   3.09   3.58   3.67   3.71   4.07   4.07

``C(tau)`` rises from ``1.8`` and saturates at ``4.1``: a factor ``2.3`` over the whole range,
and the bound is attained at ``tau = beta/2``.  Physically this is the right shape -- as
``tau -> 0`` the ``u``-integrand tends to a constant across the band and converges immediately,
so only the mid-interval points feel the full conditioning problem.

What the ``sqrt(beta D)`` scaling is *not* is a fit.  Gauss-Legendre on ``[0, D]`` has node
density ``rho(u) = n / (pi sqrt(u (D - u)))``, and the Fermi crossover sits at ``u ~ 1/beta``;
resolving it needs spacing ``pi sqrt(D/beta)/n <~ 1/beta``, i.e. ``n >~ pi sqrt(beta D)`` -- the
measured ``4.08`` is ``1.3 pi``, with the excess coming from the criterion being stricter than
bare resolution.  That derivation is ``tau``-independent, which is why the *scaling* holds
everywhere even though the prefactor does not.

The two alternatives that the band below rules out are the ones that would matter: a threshold
independent of ``beta D`` (the ratio would fall as ``1/sqrt(beta D)``, and it does not) and a
threshold linear in ``beta D`` -- which is what naive node-spacing reasoning gives if the
crossover is placed at ``u ~ 1/D`` instead of ``u ~ 1/beta``, and which would make the ungraded
rule unusable rather than merely expensive.

Tolerances (fixed before the first run)
---------------------------------------
``TOL_FOURIER = 1e-10`` from the spec.  ``TOL_FORM_ABS = 1e-12`` for (2.3) vs (2.4) (spec asks
``1e-10``; measured worst ``1.137e-13`` absolute / ``2.4e-15`` relative).  ``TOL_SYMMETRY`` and
``TOL_ANTIPERIODIC`` are stated per region -- see :func:`test_b3_symmetry_and_antiperiodicity`
for why an unconditional ``1e-12`` is not achievable in double precision.
"""

from __future__ import annotations

import numpy as np
import pytest
from scipy.special import roots_legendre

import p2_reference as R
from hybridization import Hybridization
from small_bath_ed import flat_band_discretisation

GAMMA = 1.0
BETAS = (5.0, 20.0, 100.0)
D_RATIOS = (2.0, 10.0, 1000.0)
N_HALF = 50

TOL_FOURIER = 1e-10                      # spec B2
TOL_FORM_ABS = 1e-12                     # (2.3) vs (2.4); spec asks 1e-10
TOL_SYMMETRY = 1e-12                     # |Delta(t) - Delta(beta - t)| away from the layer
TOL_ANTIPERIODIC = 1e-12
TOL_DINFINITY = 1e-8                     # spec B3, D = 2000 Gamma
TOL_DISCRETE = 1e-12                     # spec B3, discrete bath at Nb = 64
CONDITIONING_SLACK = 4.0                 # multiplier on the one-ulp propagation bound

# Node count for the ungraded-rule demonstrations.  Fixed across cases so the *comparison*
# between cases is meaningful; it is deliberately far below the F1 threshold of the last case.
B2B_NODES = 32

# The band that the measured law n* = C sqrt(beta D) is asserted to satisfy at tau = beta/2.
# Measured C = 4.08 +/- 0.02 over beta*D from 10 to 1e5 (table in the module docstring), so the
# band is wide enough not to be a fit to the criterion yet narrow enough to exclude the two
# wrong laws the derivation distinguishes: a threshold independent of beta*D would give a ratio
# falling as 1/sqrt(beta*D) (0.32 at the top of the range), and a threshold linear in beta*D --
# what comes from placing the crossover at u ~ 1/D instead of u ~ 1/beta -- a ratio rising as
# sqrt(beta*D) (316).  Both are far outside.
F1_BAND_LO = 3.0
F1_BAND_HI = 6.0

# tau/beta grid for the B3 structural tests.  The lower end is just outside the boundary layer
# at the largest D/Gamma used below (1/D = 1e-3 beta at beta = 100, D = 1000), so the symmetry
# assertion there is not fighting the conditioning documented in the module docstring.
TAU_FRACS = np.array([1e-3, 2e-3, 5e-3, 1e-2, 0.05, 0.1, 0.25, 0.4, 0.5])
# tau/beta grid reaching into the boundary layer, used only for the conditioning-bound check.
TAU_FRACS_DEEP = np.array([1e-7, 1e-6, 1e-5, 1e-4, 3e-4])
#: The two grids above are used jointly by the B3 symmetry test; the name records that the
#: residual is bounded by |Delta'| * ulp(beta) / 2 across the *whole* range, not in two regimes.
SYM_FRACS = np.unique(np.concatenate([TAU_FRACS_DEEP, TAU_FRACS]))

# (beta, D) pairs spanning beta*D = 10 ... 1e5, shared by B2b and the F1 regression.  This is
# deliberately the *same* grid as the measured F1 threshold table in the module docstring --
# the tabulated evidence and the tested grid being the same eight cases is what lets the
# docstring numbers be read as predictions that the tests then confirm.
GRADING_CASES = ((5.0, 2.0), (5.0, 10.0), (5.0, 100.0), (5.0, 1000.0),
                 (20.0, 20.0), (20.0, 200.0), (100.0, 100.0), (100.0, 1000.0))


def _mesh(beta, ppq):
    return R.fourier_mesh(beta, N_HALF, panels_per_period=ppq)


def _composite_discretisation(D, gamma, panels, nodes):
    """``(eps_k, V_k)`` for a flat band from a **composite** GL rule on ``[-D, D]``.

    Same convention as :func:`small_bath_ed.flat_band_discretisation` -- ``|V_k|^2 =
    (Gamma/pi) w_k`` -- but with the band split into ``panels`` equal intervals each carrying an
    ``nodes``-point rule instead of one ``panels * nodes``-point rule.  Finding F8: that is the
    difference between a ``~1e-12`` accuracy floor and round-off.
    """
    x, w = np.polynomial.legendre.leggauss(nodes)
    edges = np.linspace(-D, D, panels + 1)
    half = 0.5 * (edges[1:] - edges[:-1])
    mid = 0.5 * (edges[1:] + edges[:-1])
    eps_k = (half[:, None] * x[None, :] + mid[:, None]).ravel()
    w_k = (half[:, None] * w[None, :]).ravel()
    return eps_k, np.sqrt(gamma / np.pi * w_k)


# ----------------------------------------------------------------------------------------------
# B2 -- the tau <-> Matsubara Fourier pair
# ----------------------------------------------------------------------------------------------
@pytest.mark.parametrize("beta", BETAS)
@pytest.mark.parametrize("d_ratio", D_RATIOS)
def test_b2_numeric_fourier_matches_the_closed_form(beta, d_ratio):
    """B2: the quadrature of the *sampled* kernel reproduces (2.1) to ``< 1e-10``.

    Three comparisons are made at once, and they are not the same statement:

    * the quadrature against the implemented ``matsubara`` -- the Fourier pair actually used by
      the solver, which is what the test is for;
    * the quadrature against ``p2_reference.delta_matsubara_continuum`` -- the spec's printed
      (2.1), evaluated in the reference module, so a wrong *formula* in ``matsubara`` cannot hide
      behind a matching quadrature;
    * two independent meshes against each other -- a quadrature wrong in the same way on both
      would otherwise pass silently, so the agreement of the two is what makes the first
      comparison credible.
    """
    h = Hybridization(beta=beta, gamma=GAMMA, D=d_ratio * GAMMA)
    n = np.arange(-N_HALF, N_HALF + 1)
    wn = (2.0 * n + 1.0) * np.pi / beta
    ref = np.asarray(h.matsubara(wn), dtype=complex)

    coarse = R.fourier_from_tau(h, n, _mesh(beta, 16))
    fine = R.fourier_from_tau(h, n, _mesh(beta, 32))
    spec = R.delta_matsubara_continuum(wn, GAMMA, d_ratio * GAMMA)

    e_coarse = float(np.max(np.abs(coarse - ref)))
    e_fine = float(np.max(np.abs(fine - ref)))
    e_mesh = float(np.max(np.abs(coarse - fine)))
    e_spec = float(np.max(np.abs(spec - ref)))
    print(f"\n  beta={beta} D/G={d_ratio}: ppq16 {e_coarse:.3e} ppq32 {e_fine:.3e} "
          f"mesh-diff {e_mesh:.3e} (2.1)-vs-matsubara {e_spec:.3e}")

    assert e_coarse <= TOL_FOURIER, f"quadrature vs matsubara: {e_coarse:.3e}"
    assert e_fine <= TOL_FOURIER, f"finer mesh vs matsubara: {e_fine:.3e}"
    assert e_mesh <= TOL_FOURIER, f"the two meshes disagree: {e_mesh:.3e}"
    assert e_spec <= TOL_FOURIER, f"implemented matsubara deviates from (2.1): {e_spec:.3e}"


@pytest.mark.parametrize("beta", BETAS)
@pytest.mark.parametrize("d_ratio", D_RATIOS)
def test_b2_the_hybridization_is_purely_imaginary(beta, d_ratio):
    """``Re Delta(i w_n) = 0`` for the symmetric flat band.

    Two assertions, because the two paths have different floors.  (2.1) is
    ``-i Gamma sgn(w_n)[1 - (2/pi) arctan(|w_n|/D)]``, so ``matsubara`` returns a real part of
    *exactly* zero and is checked as an exact equality -- a nonzero value there means the
    formula or the ``D -> infinity`` branch is wrong, not that a tolerance is tight.  The
    quadrature has no reason to be exactly imaginary, so it is checked against a *relative*
    floor; measured ``6.3e-13`` at ``beta = 100``, ``D = 1000``, which is the quadrature's own
    error, not a real part.
    """
    h = Hybridization(beta=beta, gamma=GAMMA, D=d_ratio * GAMMA)
    n = np.arange(-N_HALF, N_HALF + 1)
    wn = (2.0 * n + 1.0) * np.pi / beta

    analytic = np.asarray(h.matsubara(wn), dtype=complex)
    assert float(np.max(np.abs(analytic.real))) == 0.0, "closed form is not purely imaginary"

    got = R.fourier_from_tau(h, n, _mesh(beta, 16))
    scale = float(np.max(np.abs(got)))
    rel = float(np.max(np.abs(got.real))) / scale
    print(f"\n  beta={beta} D/G={d_ratio}: max|Re Delta|/scale from the quadrature = {rel:.3e}")
    assert rel <= 1e-11


@pytest.mark.parametrize("beta", BETAS)
@pytest.mark.parametrize("d_ratio", D_RATIOS)
def test_b2_two_independent_tau_space_forms_agree(beta, d_ratio):
    """B2: forms (2.3) and (2.4) of ``Delta(tau)`` agree to ``< 1e-10`` (measured ``1.1e-13``).

    ``tau_softplus`` keeps the ``eps`` variable of (2.3) with a per-half substitution
    ``z = eps y``; ``tau`` is (2.4) with the split ``u = s/beta``.  Different variable,
    different split, different panel structure -- two independent evaluations of the same
    integral, checked against the spec's ``1e-10`` with two orders of margin.

    The grid includes both ends of the interval, since that is where the two routes differ most
    (the left endpoint is the antiperiodic jump, ``-(Gamma/pi) D``).
    """
    h = Hybridization(beta=beta, gamma=GAMMA, D=d_ratio * GAMMA)
    fr = np.array([1e-6, 1e-4, 1e-3, 1e-2, 0.05, 0.1, 0.25, 0.5])
    t = np.concatenate([beta * fr, beta - beta * fr])
    a = np.asarray(h.tau(t), dtype=float)
    b = np.asarray(h.tau_softplus(t), dtype=float)
    err = float(np.max(np.abs(a - b)))
    print(f"\n  beta={beta} D/G={d_ratio}: |(2.3)-(2.4)|max = {err:.3e}")
    assert err <= TOL_FORM_ABS, f"the two tau-space forms disagree by {err:.3e}"


# ----------------------------------------------------------------------------------------------
# B2b / F1 -- the grading requirement
# ----------------------------------------------------------------------------------------------
def _uniform_rel_err(beta, D, taus, n_nodes):
    """Relative error of the ungraded rule against the production (graded) rule."""
    h = Hybridization(beta=beta, gamma=GAMMA, D=D)
    ref = np.asarray(h.tau(taus), dtype=float)
    got = np.array([h.tau_uniform(t, n_nodes) for t in taus], dtype=float)
    return np.abs(got - ref) / np.abs(ref)


@pytest.mark.parametrize("beta,D", GRADING_CASES)
def test_b2b_ungraded_rule_is_exact_where_the_layer_is_resolved(beta, D):
    """B2b, first half: the *absence* of a problem where the layer does not matter.

    At ``tau = 1e-6 beta`` the integrand is nearly constant across the band, so the ungraded
    rule at ``B2B_NODES = 32`` is already at ``1e-8`` relative error or better -- measured worst
    ``2.8e-10`` over the eight cases in :data:`GRADING_CASES`.  This is what makes the failure in
    the companion test a statement about the *layer* rather than about the step structure of
    (2.4) being wrong.

    The guard below is a precondition on the case, not a result: at ``tau = 1e-6 beta`` the
    layer half-width in scaled units is ``D min(tau, beta - tau)``, and the case is only
    meaningful while that is at most a few.  Measured range across the grid: ``1e-5`` to
    ``1e-1``.  (An earlier version guarded at ``0.01``; the ``(100, 1000)`` case has ``0.1``
    and was failing its own precondition, which is a bug in the guard, not in the kernel.)
    """
    t = np.array([1e-6]) * beta
    assert np.all(D * np.minimum(t, beta - t) <= 1.0)
    err = _uniform_rel_err(beta, D, t, B2B_NODES)
    print(f"\n  beta={beta} D={D}: rel err at tau=1e-6 beta, n={B2B_NODES}: {float(err[0]):.3e}")
    assert float(np.max(err)) <= 1e-8


def test_b2b_ungraded_error_grows_with_the_unresolved_layer():
    """B2b, second half: the ungraded rule fails *macroscopically* once the layer is unresolved.

    ``D`` is raised at fixed ``beta = 5`` and fixed node count, at ``tau = 0.45 beta``.  The
    relative error rises monotonically and by many orders of magnitude, and is ``O(1)`` -- a
    wrong answer, not a tolerance shortfall -- by the time ``D min(tau, beta - tau)`` is a few
    thousand:

        D   =    2 : 5.5e-16   (D*min = 4)
        D   =   20 : 2.8e-07   (45)
        D   =  100 : 4.2e-03   (225)
        D   = 1000 : 1.0e+00   (45000, from the (100, 1000) case below)

    This is the demonstration the spec's section 2.5 asks for, and it is why the graded
    production path is a requirement rather than a refinement.
    """
    beta = 5.0
    t = np.array([0.45 * beta])
    errs = [_uniform_rel_err(beta, D, t, B2B_NODES)[0] for D in (2.0, 20.0, 100.0)]
    print(f"\n  beta={beta}: ungraded rel err at D=2,20,100 -> {errs}")
    assert errs[0] < errs[1] < errs[2], f"error is not monotone in D: {errs}"
    assert errs[0] <= 1e-8, "the small-D case was supposed to be resolved"

    e_bad = _uniform_rel_err(100.0, 1000.0, np.array([0.45 * 100.0]), B2B_NODES)[0]
    print(f"  beta=100 D=1000: {e_bad:.3e}")
    assert e_bad > 1e-1, (
        "the ungraded rule was supposed to fail macroscopically here; a pass means the "
        "demonstration demonstrates nothing and the case must be re-chosen"
    )


@pytest.mark.parametrize("beta,D", GRADING_CASES)
def test_b2b_grading_changes_conditioning_not_the_answer(beta, D):
    """The graded and ungraded rules converge to the *same* ``Delta`` as ``n -> infinity``.

    F1 is a statement about conditioning, so refining the ungraded rule must recover the
    production value.  Without this, "the uniform rule fails" would be indistinguishable from
    "the two rules disagree about the physics".

    The node count is scaled to the case, ``n = ceil(6 sqrt(beta D))``, i.e. the top of the F1
    band -- so the assertion is that *just past the threshold the two rules agree*, which is a
    statement about the law rather than about one case.  A fixed 4096 was tried first and
    dropped for two measured reasons: it costs an ``O(n^3)`` decomposition per case for no
    extra information, and it is not actually more accurate.  At ``beta = 100``, ``D = 1000``
    the error is flat beyond ``n ~ 1536`` and *wobbles* rather than falling::

        n = 1024  3.4e-07      n = 2048  2.0e-09      n = 4096  4.0e-09
        n = 1294  8.6e-09      n = 2560  3.0e-09      n = 6144  2.9e-09
        n = 1536  1.8e-09      n = 3072  3.1e-09      n = 8192  5.0e-09

    so that case sits at the *round-off floor* of the ``w . f`` sum, which is why the worst
    measured value below (``3.0e-09``) is three times the ``1e-8`` assertion rather than orders
    of magnitude under it.  Claiming a bigger margin there would be claiming accuracy the
    arithmetic does not have.
    """
    t = 0.45 * beta
    h = Hybridization(beta=beta, gamma=GAMMA, D=D)
    ref = float(h.tau(t))
    n = max(4, int(np.ceil(F1_BAND_HI * np.sqrt(beta * D))))
    rel = abs(h.tau_uniform(t, n) - ref) / abs(ref)
    print(f"\n  beta={beta} D={D}: ungraded at n={n} = {F1_BAND_HI} sqrt(beta D) "
          f"-> rel err {rel:.3e}")
    assert rel <= 1e-8


def _uniform_ok(beta, D, n_nodes, frac=0.5, tol=1e-8):
    """``True`` if the ungraded rule reaches ``tol`` relative error at ``tau = frac * beta``."""
    h = Hybridization(beta=beta, gamma=GAMMA, D=D)
    t = frac * beta
    ref = float(h.tau(t))
    return abs(h.tau_uniform(t, n_nodes) - ref) / abs(ref) < tol


@pytest.mark.parametrize("beta,D", GRADING_CASES)
def test_f1_uniform_gauss_legendre_threshold(beta, D):
    """F1 regression: at ``tau = beta/2``, ``n* = C sqrt(beta D)`` with ``C = 4.08 +/- 0.02``.

    The band is asserted by **evaluation, not by inversion**: the ungraded rule must *fail* at
    ``F1_BAND_LO sqrt(beta D)`` nodes and *succeed* at ``F1_BAND_HI sqrt(beta D)`` nodes.  That
    is exactly the statement ``C in [3, 6]`` -- ``n* > 3 sqrt(beta D)`` and ``n* <= 6 sqrt(beta
    D)`` -- and it costs two ``leggauss`` calls per case instead of the dozen a bisection needs.

    The bisection form was tried first and abandoned: inverting the threshold at ``beta D = 1e5``
    (``n* = 1294``) needs roughly a dozen ``leggauss`` calls per case and six cases to learn what
    two evaluations already determine.  The cost is real but modest -- measured ``leggauss(4096)``
    is ``2.5 s``, so the bisection was a minute-scale diagnostic, not a pathological one -- and the
    redesign is justified by the redundancy, not by a claim that the old form was unusably slow.
    The *measured* threshold table is in the module docstring; it came from that bisection run as
    a one-off diagnostic, which is the right place for its cost.
    """
    scale = float(np.sqrt(beta * D))
    n_fail = max(2, int(np.floor(F1_BAND_LO * scale)))
    n_pass = max(4, int(np.ceil(F1_BAND_HI * scale)))
    ok_fail = _uniform_ok(beta, D, n_fail)
    ok_pass = _uniform_ok(beta, D, n_pass)
    print(f"\n  beta={beta} D={D}: sqrt(beta D)={scale:.2f} | "
          f"n={n_fail} converges={ok_fail} | n={n_pass} converges={ok_pass}")

    assert not ok_fail, (
        f"{n_fail} = {F1_BAND_LO} sqrt(beta D) nodes already reach 1e-8 at beta={beta}, "
        f"D={D}: the prefactor is below the measured band"
    )
    assert ok_pass, (
        f"{n_pass} = {F1_BAND_HI} sqrt(beta D) nodes still fail to reach 1e-8 at beta={beta}, "
        f"D={D}: the prefactor is above the measured band"
    )


def test_f1_threshold_grows_with_beta_D():
    """The threshold grows with ``beta D`` -- the qualitative content of F1, at *fixed* ``n``.

    The band test above already pins ``C`` for eight cases; what it does not state directly is
    that the *absolute* node count needed is unbounded in ``beta D``.  That is worth stating on
    its own, because the cheapest way to be wrong about F1 is to believe the ungraded rule can
    be rescued by "enough nodes", and the answer has to be "enough nodes *as a function of*
    ``beta D``", not a constant.

    Two evaluations make the point: at ``n = 50`` nodes the ungraded rule is at round-off for
    ``beta D = 10`` (measured ``1.8e-15``) and returns *exactly zero accuracy* -- relative error
    ``1.0`` -- for ``beta D = 10^5``.
    """
    n = 50
    small = _uniform_rel_err(5.0, 2.0, np.array([2.5]), n)[0]
    large = _uniform_rel_err(100.0, 1000.0, np.array([50.0]), n)[0]
    print(f"\n  ungraded at n={n}: beta*D=10 -> {small:.3e}; beta*D=1e5 -> {large:.3e}")
    assert small <= 1e-8, "the small beta*D case should be resolved at 50 nodes"
    assert large > 1e-1, (
        "the large beta*D case converged at 50 nodes; the threshold does not grow with beta*D"
    )


def test_f1_threshold_rises_towards_the_midpoint():
    """``n*(tau)`` is ``tau``-dependent, but bounded by its value at ``tau = beta/2``.

    Measured for ``beta = 5``, ``D = 100``: ``n*/sqrt(beta D)`` is ``1.79`` at ``tau = 0.001
    beta``, rising to ``3.09`` at ``0.05 beta``, ``3.67`` at ``0.25 beta`` and ``4.07`` at
    ``beta/2`` -- and saturating there.  So the *scaling* is ``tau``-independent while the
    prefactor is not, and a solver sizing a uniform rule must use the ``tau = beta/2`` value.

    Asserted by evaluation again, at a fixed multiple of ``sqrt(beta D)``: a node count that
    resolves the small-``tau`` end must still fail at ``beta/2``.
    """
    beta, D = 5.0, 100.0
    n = max(2, int(np.floor(2.5 * np.sqrt(beta * D))))     # 2.5 sqrt(beta D) = 55 nodes
    ok_small = _uniform_ok(beta, D, n, frac=0.001)
    ok_mid = _uniform_ok(beta, D, n, frac=0.5)
    print(f"\n  beta={beta} D={D} at n={n}: converges at tau=0.001 beta: {ok_small}; "
          f"at tau=beta/2: {ok_mid}")
    assert ok_small, "the small-tau end was expected to be resolved at 2.5 sqrt(beta D) nodes"
    assert not ok_mid, (
        "tau = beta/2 converged at the same node count as tau -> 0; the measured rise of "
        "C(tau) from 1.79 to 4.07 is not reproduced"
    )


# ----------------------------------------------------------------------------------------------
# B3 -- structural limits
# ----------------------------------------------------------------------------------------------
@pytest.mark.parametrize("beta", BETAS)
@pytest.mark.parametrize("d_ratio", D_RATIOS)
def test_b3_symmetry_and_antiperiodicity(beta, d_ratio):
    """B3: ``Delta(tau) = Delta(beta - tau)`` and ``Delta(tau + beta) = -Delta(tau)``.

    **Neither relation is a numerical statement at all; both are exact, and what is measured is
    purely the rounding of the argument.**  This is worth spelling out because the naive reading
    ("the kernel is not symmetric to ``1e-12``") is wrong and led to a mis-specified test.

    For ``tau in (0, beta)``, ``_wrap`` sends both ``tau`` and ``beta - tau`` to the *same* pair
    of quadrature arguments in the *same* form: ``_tau_on(x) = -(Gamma/pi)[I(x) + I(beta - x)]``.
    So ``Delta(tau)`` and ``Delta(beta - tau)`` are the identical sum with its two terms swapped,
    and in exact arithmetic the difference is zero.  Likewise ``tau + beta`` wraps to
    ``x = (tau + beta) - beta`` with ``sign = -1``, giving ``-(Delta(tau))`` up to the same
    question.  The only nonzero contribution is therefore that ``fl(beta - fl(beta - tau))`` and
    ``fl(fl(tau + beta) - beta)`` are each *not bit-exactly* ``tau``; the induced value error is

        |Delta(x_1) - Delta(x_2)| <= |Delta'(tau)| * ulp(beta) / 2

    with ``ulp(beta) = spacing(beta)`` -- the step is set by ``beta``, not by ``tau``, because
    ``beta`` is the larger operand in the subtraction.

    **Verified, not assumed.**  Over the eight ``(beta, D)`` combinations of Test B3 and the
    fourteen ``tau/beta`` values in :data:`SYM_FRACS` (112 points), the measured residual is at
    most ``0.84`` of that propagated bound -- so the ``CONDITIONING_SLACK = 4`` allowance holds
    with at least a factor ``4.7`` to spare -- and it is *exactly* ``0.0`` at every point with
    ``tau D >= 500``, i.e. everywhere the ``1/D`` boundary layer is resolved.  Measured
    ``|Delta'|`` in the layer reaches ``1.2e4`` (``beta = 5``, ``D = 1000``, ``tau = 0.005``),
    which is what makes a bound of ``1e-12`` unachievable *there* and nowhere else.

    That the bulk values are *bit-exactly* zero is the real regression content: a genuine
    asymmetry introduced into the kernel would have to show up there, where no argument rounding
    can hide it.  The bound is asserted alongside so that the layer values are not simply
    unconstrained.

    The two residuals are asserted **bit-identical** -- measured so in every combination -- which
    is a structural check that both relations are produced by the one ``_wrap`` and not by two
    independent code paths that happen to agree.
    """
    h = Hybridization(beta=beta, gamma=GAMMA, D=d_ratio * GAMMA)
    t = SYM_FRACS * beta

    sym = np.abs(h.tau(t) - h.tau(beta - t))
    ap = np.abs(h.tau(t + beta) + h.tau(t))
    deriv = np.abs(h.tau(t + 1e-9 * beta) - h.tau(t - 1e-9 * beta)) / (2e-9 * beta)
    bound = CONDITIONING_SLACK * deriv * np.spacing(beta) / 2.0
    allowed = np.maximum(TOL_SYMMETRY, bound)
    over = sym > allowed
    print(f"\n  beta={beta} D/G={d_ratio}: |sym|max {float(np.max(sym)):.3e}  "
          f"|antiperiodic|max {float(np.max(ap)):.3e}  "
          f"worst sym/bound {float(np.max(sym / np.maximum(bound, 1e-300))):.2f}")
    assert not np.any(over), (
        f"symmetry residual {float(np.max(sym)):.3e} exceeds max(1e-12, propagated bound) at "
        f"tau/beta = {list(t[over] / beta)}; no longer explainable as argument rounding"
    )
    assert np.array_equal(sym, ap), (
        "the symmetry and antiperiodic residuals are not bit-identical; measured identical in "
        "every combination, so a divergence means the two relations no longer share one wrap"
    )

    # Where the layer is resolved there is no argument rounding left to hide behind.
    bulk = t * (d_ratio * GAMMA) >= 500.0
    if np.any(bulk):
        print(f"  beta={beta} D/G={d_ratio}: bulk (tau*D >= 500) worst residual "
              f"{float(np.max(sym[bulk])):.3e} over {int(np.sum(bulk))} points")
        assert float(np.max(sym[bulk])) <= 1e-14
        assert float(np.max(ap[bulk])) <= TOL_ANTIPERIODIC


@pytest.mark.parametrize("d_ratio", D_RATIOS)
def test_b3_endpoint_limits(d_ratio):
    """B3: the limits table of spec section 2.4.

    ``Delta(0+) = Delta(beta-) = -(Gamma/pi) D``; ``Delta(0-) = +(Gamma/pi) D``; jump
    ``Delta(0+) - Delta(0-) = -2 D Gamma / pi``.

    ``endpoint`` / ``endpoint_left`` / ``jump`` are the analytic expressions and are asserted as
    *exact* equalities.  ``tau(0)`` and ``tau(beta)`` go through the quadrature and are asserted
    at ``1e-14`` relative instead -- close enough that only a real error can move them, loose
    enough not to depend on the last-bit behaviour of ``I(0) + I(beta)``.  ``_wrap`` sends
    ``tau = n beta`` to ``x = 0`` with ``sign = (-1)^n``, so ``tau(beta)`` returns
    ``-Delta(0+)``: the *left* limit of ``Delta`` at ``beta``, which is the convention the
    docstring of ``_wrap`` states.  Checking both sides is what makes a sign slip visible.
    """
    h = Hybridization(beta=5.0, gamma=GAMMA, D=d_ratio * GAMMA)
    want = -(GAMMA / np.pi) * d_ratio * GAMMA
    assert h.tau(0.0) == pytest.approx(want, rel=1e-14)
    assert h.tau(5.0) == pytest.approx(-want, rel=1e-14)
    assert h.endpoint == want
    assert h.endpoint_left == -want
    assert h.jump == pytest.approx(-2.0 * d_ratio * GAMMA / np.pi, rel=1e-15)

    assert h.tau(-1e-300) == pytest.approx(-want, rel=1e-12)

    # Both one-sided limits at the jump, approached from within the interval.
    eps = 1e-9
    assert h.tau(eps) == pytest.approx(want, rel=1e-3)
    assert h.tau(5.0 - eps) == pytest.approx(want, rel=1e-3)
    assert h.tau(-eps) == pytest.approx(-want, rel=1e-3)


@pytest.mark.parametrize("beta", (5.0, 20.0))
def test_b3_infinite_band_limit(beta):
    """B3: at ``D = 2000 Gamma`` the ``D -> infinity`` kernel equals the finite-``D`` one.

    Two independent evaluations of the ``D = infinity`` limit are compared against the production
    finite-``D`` value: the digamma closed form and the Euler-accelerated alternating series.
    They share no code with each other or with the production quadrature, and they check each
    other as well as the production path -- spec B3 asks for ``< 1e-8``, measured ``3.6e-13``.
    """
    D = 2000.0 * GAMMA
    h = Hybridization(beta=beta, gamma=GAMMA, D=D)
    t = np.linspace(0.02, beta - 0.02, 2001)
    ref = np.asarray(h.tau(t), dtype=float)
    e_dig = float(np.max(np.abs(np.asarray(h.tau_infinite_band(t)) - ref)))
    e_ser = float(np.max(np.abs(np.asarray(h.tau_infinite_band_series(t)) - ref)))
    print(f"\n  beta={beta}: |digamma-(2.4)|max {e_dig:.3e}  |series-(2.4)|max {e_ser:.3e}")
    assert e_dig <= TOL_DINFINITY, f"digamma form off by {e_dig:.3e}"
    assert e_ser <= TOL_DINFINITY, f"series form off by {e_ser:.3e}"


@pytest.mark.parametrize("beta,D", ((5.0, 2.0), (5.0, 100.0)))
def test_b3_discrete_bath_construction(beta, D):
    """B3: ``sum_k |V_k|^2 G_k(tau)`` over a discretised bath reproduces the continuum kernel.

    ``flat_band_discretisation`` returns Gauss-Legendre nodes and weights of the continuum
    ``Delta``, so this is a quadrature-convergence statement about the band integral, *not* an
    independent physics check -- and it is worth being explicit that
    ``small_bath_ed.Hamiltonian.delta_tau`` states the same formula, so those two are not
    independent of each other either.  What it does establish is that the discrete-bath
    representation used later for exact diagonalisation is consistent with the continuum kernel.

    Convergence is geometric in ``N_b`` and *slow at low temperature* -- the integrand's nearest
    complex singularity is at ``eps = i pi / beta``, so the effective ratio degrades as
    ``beta D`` grows.

    **The rate is ``exp(-2 N_b pi / (beta D))``, not merely "geometric".**  The ``eps``-integrand
    ``1/(1 + e^{-beta eps})`` has its nearest complex singularities at ``eps = +/- i pi / beta``,
    so Gauss--Legendre on ``[-D, D]`` converges with Bernstein ratio
    ``rho = |z/D + sqrt((z/D)^2 - 1)|`` at ``z = i pi / beta``, which for ``pi/beta << D`` is
    ``rho -> 1 + pi/(beta D)`` and hence error ``~ rho^{-2 N_b} = e^{-2 N_b pi/(beta D)}``.  That
    is the whole ``beta D`` dependence, and it was verified as a *rate* rather than assumed --
    measured ``err / e^{-2 N_b pi/(beta D)}`` is ``0.46 ... 0.90`` over ``N_b = 4 ... 256`` at
    ``beta D = 10, 50, 500`` and ``beta D = 400``, i.e. just below one in every regime where the
    error is still above the round-off floor.  (Below the floor the ratio is meaningless and is
    not asserted; at ``beta = 5``, ``D = 2`` the floor is ``~4e-16`` and is first reached at
    ``N_b = 64``.)

    **Consequence, and why the spec's ``N_b = 64`` is not loosened.**  Reaching ``1e-12`` needs

        N_b >~ (beta D / 2 pi) ln(1e12) = 4.40 beta D

    so ``N_b = 64`` is adequate at ``beta D = 10`` (needs ``44``) and *four hundred times* too
    small at ``beta D = 500`` (needs ``2200``).  The spec's ``1e-12`` is therefore asserted at
    the ``N_b`` the law predicts, not relaxed to fit ``64``: measured ``7.9e-13`` at
    ``N_b = 2200``, ``beta = 5``, ``D = 100``, in ``0.6 s``.  ``N_b = 64`` is kept in the ladder
    as the case that *fails*, so the test records both halves.

    **F8: the single high-order rule is the limit, and it has a remedy.**  Pushing ``N_b`` past
    the point where the exponential law would predict ``1e-12`` does *not* reach it: the error
    stops falling at ``~2e-12`` and then rises again (measured ``7.9e-13`` at ``N_b = 2200``,
    ``1.9e-12`` at ``4398``, ``3.4e-12`` at ``6000``, at ``beta = 5``, ``D = 100``).  Three checks
    locate the cause, and it is neither the physics nor the summation:

    * the production kernel is not the limit -- ``tau``, ``tau_softplus`` and ``tau_series``
      agree on this grid to ``1.1e-14`` absolute (``4.8e-16`` relative), and they are three
      independent quadratures;
    * exact summation is not the limit -- recomputing the *same* terms with ``math.fsum`` and in
      extended precision reproduces the double-precision sum to ``4.4e-16``;
    * the *rule* is the limit -- replacing the single ``N_b``-node rule by a **composite** rule
      with the same total node count drops the error to ``1.1e-14``::

          total nodes   single rule     100-panel composite
                 2200    7.9e-13              1.1e-14
                 4400    1.5e-12              1.4e-14
                 6000    3.4e-12              1.1e-14

    so what saturates is the accuracy of one high-order Gauss--Legendre rule on ``[-D, D]``, which
    is why :func:`test_f8_high_order_gauss_legendre_rule_accuracy` measures it directly.  The
    production kernel is unaffected because it is *already* composite (``_S_PANELS x _S_NODES``);
    the single-rule path exists only in ``tau_uniform`` (deliberately, as the F1 demonstration)
    and in ``flat_band_discretisation``.

    **Consequence: the spec's ``1e-12`` is met, not relaxed.**  At ``beta*D = 500`` the law needs
    ``N_b ~ 4400``, and a composite rule at that size delivers ``1.4e-14``.  The case that
    *fails* is asserted too, so the test records both halves rather than only the pass.

    ``tau_discrete`` and ``Hamiltonian.delta_tau`` in ``small_bath_ed`` state the same formula,
    so this is a quadrature-convergence statement about the band integral and **not** an
    independent physics check of the continuum kernel; the reference here is ``Hybridization.tau``
    itself.  What it establishes is that the discrete-bath representation used later for exact
    diagonalisation is consistent with the continuum kernel, and at what cost.
    """
    h = Hybridization(beta=beta, gamma=GAMMA, D=D)
    t = np.linspace(1e-6, beta - 1e-6, 2001)
    ref = np.asarray(h.tau(t), dtype=float)
    scale = beta * D

    ladder = (4, 16, 64, 256)
    errs = []
    for nb in ladder:
        eps_k, v_k = flat_band_discretisation(D, GAMMA, nb)
        errs.append(float(np.max(np.abs(np.asarray(h.tau_discrete(eps_k, v_k, t)) - ref))))
    pred = np.exp(-2.0 * np.array(ladder, dtype=float) * np.pi / scale)
    print(f"\n  beta={beta} D={D} (beta*D={scale:.0f}): err vs Nb={ladder} -> {errs}")
    print(f"  predicted exp(-2 Nb pi/beta D) -> {list(pred)}")

    assert errs[1] < errs[0] and errs[2] < errs[1], "discrete-bath error is not falling with Nb"
    assert errs[0] > 1e-3, "the N_b = 4 discretisation is not coarse enough to be a test"

    # The rate, asserted only where it is meaningful: above the rule's accuracy floor, and beyond
    # the small-N_b pre-asymptotic region (at N_b = 4 the ratio is 2.7 at beta*D = 500 -- the
    # asymptotics have not set in yet, and asserting the rate there would be asserting it where
    # the expansion parameter is not small).
    above = (np.array(errs) > 1e-11) & (np.array(ladder) >= 16)
    assert above.any(), "no ladder point is in the asymptotic regime; the rate is untestable here"
    ratio = np.array(errs)[above] / pred[above]
    print(f"  err/predicted at the asymptotic, above-floor points: {list(ratio)}")
    assert np.all(ratio <= 1.2), (
        f"measured error exceeds 1.2 x exp(-2 Nb pi/beta D) at {list(ratio)}; the rate law is "
        f"not reproduced"
    )

    # The spec's 1e-12, at the N_b the law predicts (factor-2 headroom for the measured ratio
    # being below rather than at 1), with the composite rule that F8 shows is required.
    nb_need = int(np.ceil(2.0 * scale * np.log(1e12) / (2.0 * np.pi)))
    eps_k, v_k = _composite_discretisation(D, GAMMA, 100, max(4, nb_need // 100))
    err_comp = float(np.max(np.abs(np.asarray(h.tau_discrete(eps_k, v_k, t)) - ref)))
    eps_s, v_s = flat_band_discretisation(D, GAMMA, nb_need)
    err_single = float(np.max(np.abs(np.asarray(h.tau_discrete(eps_s, v_s, t)) - ref)))
    print(f"  N_b~{nb_need}: composite 100 x {max(4, nb_need // 100)} -> {err_comp:.3e}; "
          f"single rule -> {err_single:.3e}  (spec {TOL_DISCRETE:.0e})")
    assert err_comp <= TOL_DISCRETE, f"composite N_b~{nb_need} error {err_comp:.3e}"

    if scale <= 64.0:
        assert errs[2] <= TOL_DISCRETE, (
            f"at beta*D={scale:.0f} the spec's N_b=64 should already suffice, but gives "
            f"{errs[2]:.3e}"
        )
    else:
        # The documented F8 failure: at this scale the single rule cannot reach the spec's
        # tolerance at any N_b, so asserting it here would be asserting something false.  The
        # assertion is instead that the failure is *present* -- if a future change made the
        # single rule good enough, this test would say so rather than silently passing.
        assert err_single > TOL_DISCRETE, (
            f"the single rule at N_b={nb_need} reached {err_single:.3e}, below the spec's "
            f"tolerance; F8 no longer holds and the composite-rule requirement should be "
            f"re-derived rather than left in place"
        )


# ----------------------------------------------------------------------------------------------
# F8 -- the accuracy of one high-order Gauss-Legendre rule
# ----------------------------------------------------------------------------------------------
def test_f8_high_order_gauss_legendre_rule_accuracy():
    """F8: a single high-order GL rule's accuracy **degrades as n grows**, ~linearly.

    ``numpy.polynomial.legendre.leggauss`` is used by ``tau_uniform`` (the F1 demonstration) and
    by ``flat_band_discretisation`` (the discrete bath).  It is *not* used in composite form by
    the production kernel, which is why the production kernel is unaffected -- and this test is
    what makes that distinction evidence rather than assertion.

    Measured relative error of ``int_{-1}^{1} x^40 dx = 2/41``, an exact moment any ``n >= 21``
    rule integrates exactly in exact arithmetic::

        n =  256  6.9e-14     n = 2200  1.8e-12
        n = 4398  8.0e-12     n = 6000  1.4e-11

    The total weight ``sum w_k = 2`` stays exact to one ulp throughout, so the loss is
    distributed across the weights rather than a normalisation slip; the largest weight's
    *relative* error reaches ``3.2e-7`` at ``n = 6000``.  ``sum w_k x_k^2 = 2/3`` is off by
    ``7.2e-13`` there, i.e. the rule's error is already above ``1e-12`` at the second moment.

    The composite comparison in the same run establishes the mechanism: splitting the *same*
    total node count into panels restores round-off accuracy, so what fails is the single
    high-order rule, not Gauss--Legendre quadrature, and not this integrand.

    This is a **finding, not a bug to be fixed in a third-party library**: it is recorded because
    two of this project's own code paths depend on the distinction, and because P4's
    exact-diagonalisation benchmark must not use a single high-order rule at large ``N_b``.
    """
    exact = 2.0 / 41.0
    ns = (256, 2200, 4398, 6000)
    errs = []
    for n in ns:
        x, w = np.polynomial.legendre.leggauss(n)
        w_sci = roots_legendre(n)[1]
        errs.append(abs(float(np.sum(w * x**40)) - exact) / exact)
        print(f"\n  n={n:5d}: sum w - 2 = {float(np.sum(w)) - 2.0:+.1e}, "
              f"|int x^40 - 2/41|/exact = {errs[-1]:.3e}, "
              f"max|w - w_scipy|/w = {float(np.max(np.abs(w - w_sci) / w_sci)):.2e}")

    assert errs[0] <= 1e-13, "the small-n rule should be at round-off; if not, F8's baseline is wrong"
    assert errs[-1] > 1e-12, "the large-n rule is accurate; F8 does not hold and must be re-derived"
    assert all(b > a for a, b in zip(errs, errs[1:])), (
        f"the rule's error is not monotone in n: {errs}; F8's 'degrades with n' claim is "
        f"not reproduced"
    )

    # Composite rule, same integrand, same total node count.
    panels, nodes = 100, 60
    edges = np.linspace(-1.0, 1.0, panels + 1)
    half = 0.5 * (edges[1:] - edges[:-1])
    mid = 0.5 * (edges[1:] + edges[:-1])
    xg, wg = np.polynomial.legendre.leggauss(nodes)
    xs = (half[:, None] * xg[None, :] + mid[:, None]).ravel()
    ws = (half[:, None] * wg[None, :]).ravel()
    e_comp = abs(float(np.sum(ws * xs**40)) - exact) / exact
    print(f"\n  composite {panels} x {nodes} = {panels * nodes} nodes: "
          f"|int x^40 - 2/41|/exact = {e_comp:.3e}")
    assert e_comp <= 1e-13, (
        f"the composite rule gives {e_comp:.3e}, not round-off; the F8 mechanism (a single "
        f"high-order rule is the limit) is not reproduced"
    )
