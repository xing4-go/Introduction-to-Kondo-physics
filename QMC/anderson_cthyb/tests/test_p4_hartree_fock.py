"""Hartree--Fock benchmark (spec §4.4): the critical coupling, and the boundary with the solver.

Three things are checked here, in decreasing order of how much they prove.

**The physical content.**  ``U_c`` must come from the linear-stability condition ``U N_0 = 1``
(eq. 4.4) and must reproduce ``pi Gamma`` at particle--hole symmetry in the wide-band, zero-
temperature limit.  The strongest check is *not* the closed-form critical line: that line is derived
from the same condition this module solves, so agreement between them shows the quadrature is
right, not that the physics is.  The independent check is
:func:`test_the_polarised_root_appears_exactly_at_the_linear_stability_coupling`, which never
mentions ``N_0`` -- it solves the self-consistency with a polarised seed and asks where a
symmetry-broken root starts to exist.  If the linear-stability ``U_c`` were wrong, the two would
disagree.

**The numerical content.**  ``A(w) >= 0`` and ``int A dw = 1`` are properties, not conventions, and
they are what make ``n_{d sigma}`` an occupation.  Checking them catches a wrong self-energy sign
immediately, which is otherwise invisible because a negative spectral function still produces
plausible-looking occupations.

**The architectural boundary.**  Spec §4.4 and AGENTS.md forbid Hartree--Fock inside the CT-HYB
solver.  That is a statement about imports, so it is tested by inspecting imports rather than
trusted to review.

The finite-``beta`` and finite-``D`` shift of ``U_c`` is open item O5.  It is *measured* and
compared against the predicted coefficient rather than absorbed: a comparison of CT-HYB against a
mean-field ``U_c`` is only meaningful if the mean-field number's own systematic is on the table.
"""

from __future__ import annotations

import re
from pathlib import Path

import numpy as np
import pytest

import hartree_fock as hf

GAMMA = 1.0

#: ``-A''(0)/A(0) = 2/Gamma^2`` for the Lorentzian, so the spec's ``U_c ~ pi Gamma [1 + (pi^2/6)
#: T^2 (-A''(0)/A(0))]`` becomes ``pi Gamma [1 + (pi^2/3)(T/Gamma)^2]``.  Written out here rather
#: than imported, so the test asserts against the specification and not against the module.
T_SHIFT_COEFFICIENT = np.pi ** 2 / 3.0


# ---------------------------------------------------------------- the spectral function


def test_spectral_function_is_non_negative_and_normalised():
    """``A(w) >= 0`` and ``int A dw = 1`` on the band.

    A wrong imaginary-part sign in the self-energy flips ``A`` negative while leaving the
    occupations looking reasonable -- a sign error that would survive every downstream comparison.

    The weight tolerance is ``1e-7`` rather than machine precision on purpose, and it is set from a
    measurement rather than a guess.  ``R(w)`` diverges logarithmically at the band edges, and the
    quadrature's accuracy there varies by six orders of magnitude across the grid (measured
    ``|int A dw - 1|``):

        D = 10:   1.5e-10  1.7e-10  1.2e-09  1.7e-08     (E_d = 0, 0.5, 2, -3)
        D = 50:   2.3e-13  2.3e-13  2.3e-13  2.3e-13
        D = 200:  1.0e-14  9.8e-15  9.9e-15  1.0e-14

    It is *not* monotone in ``D``: the worst case is the smallest band.  At ``D = 10, E_d = 2`` the
    error runs ``-1.63e-9, -1.30e-9, -1.07e-9, -9.09e-10`` for ``48, 96, 192, 384`` panels --
    converging, but far more slowly than the ``1/n**p`` a smooth integrand would give, which is what
    identifies it as the endpoint log and not a coding error.  Tightening the tolerance would assert
    an accuracy the endpoint quadrature does not have; the quantity is a normalisation that is
    physically exact, and 1e-8 is immaterial beside the occupations it normalises.
    """
    for D in (10.0, 50.0, 200.0):
        for E_d in (0.0, 0.5, 2.0, -3.0):
            w = np.linspace(-D, D, 20001)
            a = hf.spectral(w, E_d, GAMMA, D)
            assert np.all(a >= 0.0), (D, E_d, float(a.min()))
            weight = hf.spectral_weight(E_d, GAMMA, D)
            assert weight == pytest.approx(1.0, abs=1e-7), (D, E_d, weight)


def test_spectral_function_reduces_to_the_lorentzian_in_the_wide_band_limit():
    """``A`` becomes ``(1/pi) Gamma/((w-E_d)^2 + Gamma^2)`` as ``D -> inf``.

    Two statements of different strength, kept apart because only the first is exact.

    At ``w = E_d = 0`` the self-energy's real part vanishes *identically* for every ``D`` --
    ``R(0) = (Gamma/pi) ln|D/(-D)| = ln 1 = 0`` -- so ``A(0; 0) = 1/(pi Gamma)`` exactly, not in a
    limit.  Off centre, ``A(E_d) = Gamma/(pi (R(E_d)^2 + Gamma^2))`` approaches the same value only
    because ``R(E_d)`` falls off like ``ln(D)/D``; the peak value's error is then ``O(1/D**2)``, and
    asserting machine precision there would be asserting the wrong thing.
    """
    for D in (10.0, 100.0, 1000.0):
        got = float(hf.spectral(0.0, 0.0, GAMMA, D))
        assert got == pytest.approx(1.0 / (np.pi * GAMMA), rel=1e-15), (D, got)

    for E_d in (0.5, -1.5):
        peaks = [float(hf.spectral(E_d, E_d, GAMMA, D)) for D in (10.0, 100.0, 1000.0)]
        errors = [abs(p - 1.0 / (np.pi * GAMMA)) for p in peaks]
        print(f"\n    E_d={E_d:+.2f}  |A(E_d) - 1/pi| at D=10,100,1000: "
              + ", ".join(f"{e:.3e}" for e in errors))
        assert errors[0] > errors[1] > errors[2], errors
        assert errors[2] < 1e-6, errors


# ---------------------------------------------------------------- N_0 and its limits


def test_n0_tends_to_a_zero_as_beta_grows_at_particle_hole_symmetry():
    """``N_0 -> A(0) = 1/(pi Gamma)``, with the deficit falling as ``1/beta**2``.

    The rate is the substance.  ``-f'(w)`` is a peak of width ``1/beta``, so the deficit from
    replacing it by a delta is ``O(T^2)`` -- and measuring that rate is what shows the residual is
    the finite-temperature physics and not quadrature error, which would not scale with ``beta``
    at all.  (An earlier version of the quadrature graded panels only at the peak and gave
    ``N_0 = 3e-8`` at ``beta = 1000``: a deficit that did *not* shrink with ``beta``, which is how
    the bug announced itself.)
    """
    deficits = {}
    for beta in (100.0, 1000.0, 10000.0):
        deficits[beta] = abs(hf.n0_linear_stability(0.0, beta, GAMMA, 10.0) - 1.0 / np.pi)
    print("\n    |N_0 - 1/pi|: " + ", ".join(f"beta={k:g}: {v:.3e}" for k, v in deficits.items()))
    assert deficits[10000.0] < 1e-8
    for coarse, fine in ((100.0, 1000.0), (1000.0, 10000.0)):
        ratio = deficits[coarse] / deficits[fine]
        assert 95.0 < ratio < 105.0, f"deficit did not fall as 1/beta**2: ratio {ratio:.2f}"


def test_critical_coupling_at_particle_hole_symmetry_tends_to_pi_gamma():
    """The spec's boxed result ``U_c = pi Gamma`` at ``eps_d = -U/2``.

    At particle--hole symmetry ``E_d = 0`` for every ``U``, so ``U_c = 1/N_0(0)`` exactly and the
    whole content is the ``T -> 0`` limit of ``N_0``.
    """
    values = {beta: hf.symmetric_critical_coupling(beta, GAMMA, 10.0)
              for beta in (100.0, 1000.0, 10000.0)}
    print("\n    U_c: " + ", ".join(f"beta={k:g}: {v:.10f}" for k, v in values.items()))
    assert values[10000.0] == pytest.approx(np.pi * GAMMA, rel=1e-7)
    for beta, uc in values.items():
        assert uc > np.pi * GAMMA, "finite T must shift U_c upward, never down"


def test_the_finite_temperature_shift_has_the_predicted_coefficient():
    """``U_c - pi Gamma ~ pi Gamma (pi^2/3) T^2`` (open item O5), with the residual shrinking.

    The shift is a systematic that must be reported alongside any comparison, so its coefficient is
    checked rather than left as "some upward shift".  A wide band isolates it from finite-``D``
    effects.  The ratio approaches 1 from below, and the approach is itself ``O(T^2)`` -- asserted
    as monotone improvement rather than a fixed tolerance, because the leading-order formula has no
    reason to be exact at ``T = 1/20``.
    """
    deviations = {}
    for beta in (20.0, 50.0, 100.0):
        T = 1.0 / beta
        uc = hf.symmetric_critical_coupling(beta, GAMMA, 1.0e4)
        predicted = np.pi * GAMMA * (1.0 + T_SHIFT_COEFFICIENT * T ** 2)
        deviations[beta] = uc / predicted
    print("\n    U_c / [pi Gamma (1 + (pi^2/3) T^2)]: "
          + ", ".join(f"beta={k:g}: {v:.8f}" for k, v in deviations.items()))
    assert deviations[100.0] == pytest.approx(1.0, abs=1e-4)
    assert abs(deviations[100.0] - 1.0) < abs(deviations[20.0] - 1.0)


# ---------------------------------------------------------------- the critical line


def test_numeric_critical_coupling_matches_the_closed_form_critical_line():
    """The wedge ``U_c(x)`` from ``U N_0(eps_d + U/2) = 1``, against the closed form.

    A cross-check between two evaluations of the *same* condition -- one the wide-band closed form
    ``U = pi (E_d^2 + Gamma^2)/Gamma``, the other the numerical ``N_0`` on a flat band of finite
    ``D`` -- so it verifies the quadrature and the finite-``D`` correction, not the physics.  The
    physics is checked by the root-coexistence test below.
    """
    D, beta = 400.0, 4000.0
    for x in (0.5, 0.52, 0.55, 0.58, 0.60, 0.63, 0.65):
        expected = float(hf.analytic_critical_line(x, GAMMA))
        assert np.isfinite(expected)
        got = hf.critical_coupling(-x * expected, beta, GAMMA, D)
        print(f"\n    x={x:.2f}  U_c(numeric)={got:.9f}  U_c(closed form)={expected:.9f}  "
              f"rel={got / expected - 1:+.3e}")
        assert got == pytest.approx(expected, rel=1e-5)


def test_the_mean_field_instability_is_a_wedge_of_half_width_one_over_two_pi():
    """``U_c(x)`` is real only for ``|x - 1/2| <= 1/(2 pi)``, and diverges at the edge.

    The instability is a wedge, not a line -- recording it as a line would misrepresent the
    mean-field prediction in exactly the region a crossover map is drawn.
    """
    edge = 0.5 + 1.0 / (2.0 * np.pi)
    assert np.isfinite(hf.analytic_critical_line(edge - 1e-9))
    assert np.isnan(hf.analytic_critical_line(edge + 1e-9))
    assert hf.analytic_critical_line(0.5) == pytest.approx(np.pi * GAMMA, rel=1e-15)
    # and it really does diverge rather than merely saturate
    values = [float(hf.analytic_critical_line(0.5 + frac / (2 * np.pi)))
              for frac in (0.9, 0.99, 0.999, 0.9999)]
    assert np.all(np.diff(values) > 0.0)


# ---------------------------------------------------------------- the independent check


def test_the_polarised_root_appears_exactly_at_the_linear_stability_coupling():
    """**The independent confirmation of eq. (4.4).**  ``N_0`` is never used here.

    ``solve`` is given a polarised seed and asked whether a symmetry-broken root exists.  Below
    ``U_c`` the seed relaxes back to ``m = 0``; above it a root with ``m > 0`` appears.  That
    crossing is a property of the self-consistency alone, computed by a different route from the
    linear-stability condition, so the two agreeing is evidence and not a tautology.

    This is also the check a damped fixed-point iteration cannot perform: starting from the
    symmetric solution it would report a threshold that moves with the iteration cap, and the
    polarised seed here is what makes the broken-symmetry branch reachable at all.
    """
    beta, D = 200.0, 400.0
    uc = hf.symmetric_critical_coupling(beta, GAMMA, D)
    below = hf.solve(-0.5 * (uc - 0.05), uc - 0.05, beta, GAMMA, D, seed=(0.9, 0.1))
    above = hf.solve(-0.5 * (uc + 0.05), uc + 0.05, beta, GAMMA, D, seed=(0.9, 0.1))
    print(f"\n    U_c = {uc:.6f};  m(U_c - 0.05) = {below.m:+.3e};  m(U_c + 0.05) = {above.m:+.5f}")
    assert above.converged and below.converged
    assert below.m == pytest.approx(0.0, abs=1e-6), "no broken-symmetry root below U_c"
    assert above.m > 0.01, "a broken-symmetry root must exist above U_c"


def test_symmetric_and_polarised_roots_coexist_above_the_critical_coupling():
    """Above ``U_c`` the symmetric point is *still* a root -- which is why ``U_c`` is a stability
    statement rather than the location of a unique solution."""
    beta, D, U = 200.0, 400.0, 4.0
    assert U > hf.symmetric_critical_coupling(beta, GAMMA, D)
    symmetric = hf.solve(-0.5 * U, U, beta, GAMMA, D)
    polarised = hf.solve(-0.5 * U, U, beta, GAMMA, D, seed=(0.9, 0.1))
    print(f"\n    symmetric m={symmetric.m:+.3e}, polarised m={polarised.m:+.5f}")
    assert symmetric.converged and polarised.converged
    assert symmetric.m == pytest.approx(0.0, abs=1e-6)
    assert polarised.m > 0.1


def test_particle_hole_symmetry_gives_unit_occupation():
    """``n_up + n_dn = 1`` at ``eps_d = -U/2``, for either branch.

    A property of the model, independent of the decoupling: it holds because ``A(w; E)`` maps to
    ``A(-w; -E)``, so the two spins' occupations sum to the band weight.
    """
    for U in (2.0, 4.0, 8.0):
        r = hf.solve(-0.5 * U, U, 100.0, GAMMA, 10.0)
        assert r.converged
        assert r.n_d == pytest.approx(1.0, abs=1e-8), (U, r.n_d)


# ---------------------------------------------------------------- architectural boundary


def test_the_ct_hyb_solver_does_not_import_hartree_fock():
    """Spec §4.4 / AGENTS.md: no Hartree--Fock inside the CT-HYB solver.

    Tested by reading the imports, not by trusting that nobody would.  ``hartree_fock`` is a
    benchmark; the moment a solver module imports it, the exact solution and the mean-field
    approximation stop being separable and every P5 comparison built on them becomes circular.
    """
    src = Path(hf.__file__).parent
    offenders = []
    for path in sorted(src.glob("*.py")):
        if path.name == "hartree_fock.py":
            continue
        text = path.read_text(encoding="utf-8")
        if re.search(r"^\s*(?:from|import)\s+hartree_fock\b", text, re.MULTILINE):
            offenders.append(path.name)
    assert not offenders, f"the solver imports the HF benchmark: {offenders}"


def test_src_does_not_import_matplotlib():
    """AGENTS.md: ``src/`` must never import matplotlib -- the solver is independent of plotting."""
    src = Path(hf.__file__).parent
    offenders = [p.name for p in sorted(src.glob("*.py"))
                 if re.search(r"^\s*(?:from|import)\s+matplotlib\b",
                              p.read_text(encoding="utf-8"), re.MULTILINE)]
    assert not offenders, offenders
