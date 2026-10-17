"""P7-A1R authorization section 2 -- the corrected continuous-bath ``U = 0`` reference.

Versioned suite.  It exists because ``tests/test_p7a1_limits.py``'s V9b chain test asserted against
``E_K = [-1, 1]``, ``V_K = [0.5, 0.5]`` -- an ``N_b = 2`` **finite** bath -- while the chain it
tested ran the **continuous** flat band.  Section 2 asks for the active assertion to be replaced by
"a correctly specified continuous-bath test in a versioned validation suite", and for the original
to be retained as a historical regression artifact.  Both are here:

* the corrected reference is :mod:`p7a1r_reference` in ``tools/``, whose own independent routes are
  exercised by the tests below at a cost small enough for the regression suite;
* the original wrong-model test and its recorded output are preserved byte-for-byte under
  ``legacy/p7a1/`` and re-hashed by :func:`test_the_wrong_model_reference_is_preserved_verbatim`.

The reference is **not** calibrated on the sampler, and the tests below enforce that rather than
assert it: :func:`test_the_reference_imports_no_sampler_module` scans the reference's source, and
none of the other tests in this file construct a chain.  The chain comparison lives in
``test_p7a1_limits.py``, where the sampler's own budget already was.

Every tolerance here is the one recorded in ``results/p7a1r_reference.json`` at full accuracy; the
tests run the same checks at a reduced ``N`` and assert both the agreement and its rate, so a
tolerance that happened to fit one grid is not what is being tested.
"""

from __future__ import annotations

import io
import json
import math
import os
import sys
from pathlib import Path

import numpy as np
import pytest

_ROOT = Path(__file__).resolve().parents[1]
_TOOLS = _ROOT / "tools"
for _p in (str(_TOOLS), str(_ROOT / "src")):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import p7a1r_reference as R  # noqa: E402

#: The registered point.  Read from the reference module, which reads it from the smoke config's
#: own record, so a re-typed constant cannot drift away from the point the sampler runs at.
BETA = R.U0_POINT["beta"]
EPS_D = R.U0_POINT["eps_d"]
GAMMA = R.U0_POINT["gamma"]
D = R.U0_POINT["D"]

#: Reduced ``N`` for suite use.  The full-accuracy record uses 200 000; the physics does not
#: change, only the tail's last digits, and :func:`test_the_tail_correction_converges` measures
#: that difference instead of hiding it behind a loose tolerance.
N_TEST = 20_000

RECORD = _ROOT / "results" / "p7a1r_reference.json"
LEGACY = _ROOT / "legacy" / "p7a1"

#: The reference's full-accuracy value, as recorded.  Pinned so that a silent change to
#: ``n_matsubara`` cannot pass this suite by moving both sides of the comparison.
N_REFERENCE_RECORDED = 0.7618846834377085

#: The wrong model's exact value, as the historical test recorded it.
N_WRONG_MODEL_RECORDED = 0.9404396578996268


# ---------------------------------------------------------------------------------------
# The kernel the reference sums with
# ---------------------------------------------------------------------------------------
def test_the_two_closed_forms_of_delta_agree_across_the_D_ladder():
    """``(Gamma/pi) ln((z+D)/(z-D))`` and ``-i (2 Gamma/pi) arctan(D/omega)`` must agree.

    AGENTS.md: two independent forms of ``Delta`` that disagree are a quadrature bug, and the grid
    must be graded rather than the better-looking form picked.  The ladder is the grading.  It is
    deliberately not monotone in quality -- at moderate ``D`` the agreement sits at the log's own
    round-off floor, and it improves as ``D`` grows.
    """
    w = R._omega(np.arange(0, 40), BETA)
    z = 1j * w
    worst = {}
    for Dx in (1e2, 1e4, 1e8, 1e10, 1e12, 1e15, 1e18):
        worst[Dx] = float(np.max(np.abs(R.delta_closed_form(z, GAMMA, Dx)
                                        - R.delta_stable(z, GAMMA, Dx))))
    assert max(worst.values()) < 1e-15, worst
    # the reference's form is the one with a real part that is zero by construction
    assert np.all(R.delta_stable(z, GAMMA, D).real == 0.0)


def test_the_midpoint_transform_reproduces_the_closed_form_and_its_order():
    """``int_0^beta e^{i omega tau} Delta(tau) d tau`` must equal the closed form, second order.

    The midpoint rule's nodes avoid ``tau = 0`` and ``tau = beta``; the kernel's antiperiodic seam
    is at ``tau = beta`` (see :func:`test_the_endpoint_convention_is_the_antiperiodic_seam`), so a
    rule that samples the endpoints sees a jump and degrades to first order.  Both facts are
    measured here: the agreement, and the improvement per refinement.
    """
    z = 1j * R._omega(np.arange(0, 8), BETA)
    ref = R.delta_closed_form(z, GAMMA, D)
    lo = R.delta_from_tau_kernel(z, GAMMA, D, BETA, n_tau=2_000, rule="midpoint")
    hi = R.delta_from_tau_kernel(z, GAMMA, D, BETA, n_tau=20_000, rule="midpoint")
    e_lo = float(np.max(np.abs(lo - ref)))
    e_hi = float(np.max(np.abs(hi - ref)))
    assert e_hi < 1e-6, (e_lo, e_hi)
    assert 50.0 < e_lo / e_hi < 200.0, (e_lo, e_hi)   # O(h^2): 100x per 10x refinement
    sp = R.delta_from_tau_kernel(z, GAMMA, D, BETA, n_tau=20_000, rule="simpson")
    assert float(np.max(np.abs(sp - ref))) > 10.0 * e_hi, "the seam did not degrade Simpson"


def test_the_endpoint_convention_is_the_antiperiodic_seam():
    """``Delta(0+) = -(Gamma/pi) D`` and ``Delta(beta) = +(Gamma/pi) D``, as the kernel documents.

    ``src/hybridization.py``'s docstring records both values and the authorization's G1 verified
    them; they are re-measured here because the P7-A1R transform above depends on them, and because
    a reader who finds a 1e-2 discrepancy in a naive transform of this kernel should learn from the
    record that the cause is this seam rather than a defect in the kernel.
    """
    from hybridization import Hybridization

    h = Hybridization(BETA, gamma=GAMMA, D=D)
    endpoint = GAMMA * D / math.pi
    assert float(h.tau(0.0)) == pytest.approx(-endpoint, rel=1e-14)
    assert float(h.tau(BETA)) == pytest.approx(+endpoint, rel=1e-14)
    # the two one-sided limits at the seam differ by the documented jump
    assert float(h.tau(BETA - 1e-9)) == pytest.approx(-endpoint, rel=1e-5)
    assert float(h.tau(BETA)) - float(h.tau(BETA - 1e-9)) == pytest.approx(2.0 * endpoint, rel=1e-5)


# ---------------------------------------------------------------------------------------
# The reference against limits whose values are known independently
# ---------------------------------------------------------------------------------------
def test_particle_hole_point_is_exactly_one_half():
    """At ``eps_d = 0`` the occupation is ``1/2`` exactly -- at any ``beta``, any ``Gamma``.

    Not an asymptotic statement: with ``eps_d = 0`` the self-energy is purely imaginary and odd in
    ``omega_n``, so ``Re G(i omega_n) = 0`` term by term.  What the identity therefore tests is the
    *prescription*: the symmetric summation over ``n`` and the ``1/2``.  Both are load-bearing, and
    both are the parts a wrong convergence prescription gets wrong.
    """
    for beta in (10.0, 1.0, 0.05):
        for gamma in (1.0, 0.3):
            n, _ = R.n_matsubara(0.0, beta, gamma, D, N=N_TEST)
            assert abs(n - 0.5) < 1e-12, (beta, gamma, n)


def test_free_impurity_limit_reproduces_the_fermi_function():
    """``Gamma -> 0`` must return ``1/(1 + e^{beta eps_d})``, at two temperatures.

    At ``Gamma = 0`` the sum has a closed form, so this pins the whole prescription against an
    analytic result that does not come from the model under test.
    """
    for beta in (10.0, 0.05):
        exact = 1.0 / (1.0 + math.exp(beta * EPS_D))
        n, _ = R.n_matsubara(EPS_D, beta, 1e-9, D, N=N_TEST)
        assert n == pytest.approx(exact, abs=1e-5), (beta, n, exact)


def test_the_tail_correction_converges_at_machine_precision():
    """The raw sum is truncated; the closed-form tail is what makes the reference a reference.

    The correction is measured, not asserted: at ``N_test`` it is larger than the value it will be
    compared at, so a reference built on the raw sum would be wrong at the 1e-6 level -- which
    matters, because the chain comparison is at the 1e-3 level and must not be fed an instrument
    that is itself drifting.
    """
    raw, i_raw = R.n_matsubara(EPS_D, BETA, GAMMA, D, N=N_TEST, tail=False)
    cor, i_cor = R.n_matsubara(EPS_D, BETA, GAMMA, D, N=N_TEST, tail=True, N_tail=20 * N_TEST)
    big, _ = R.n_matsubara(EPS_D, BETA, GAMMA, D, N=8 * N_TEST, tail=True, N_tail=20 * N_TEST)
    assert abs(i_cor["tail"]) > 1e-5, i_cor["tail"]          # the correction is not decoration
    assert raw != cor
    assert abs(cor - big) < 1e-10, (cor, big)
    assert i_raw["raw"] == pytest.approx(raw, rel=1e-15)


def test_dense_bath_route_agrees_and_converges():
    """Route 2: exact diagonalisation of the star bath, and its ``N_b`` ladder.

    No Matsubara sum and no closed form: one dense ``eigh`` of the ``(N_b+1)``-level one-body
    problem, with ``V_k^2`` fixed by the requirement that the discrete hybridization converge to
    ``(Gamma/pi) int d eps/(z - eps)``.  The ladder shows that requirement being met -- the
    deviation must fall as ``N_b`` grows, in the direction of route 1.
    """
    n_m, _ = R.n_matsubara(EPS_D, BETA, GAMMA, D, N=N_TEST)
    vals = {}
    for Nb in (200, 400, 800, 1600):
        v, info = R.n_dense_bath(EPS_D, BETA, GAMMA, D, Nb)
        assert info["weight_sum"] == pytest.approx(1.0, abs=1e-12), Nb
        vals[Nb] = v
    ladder = [abs(vals[Nb] - n_m) for Nb in (200, 400, 800, 1600)]
    assert all(b < a for a, b in zip(ladder, ladder[1:])), ladder    # monotone approach
    assert ladder[-1] < 1e-3, ladder


def test_real_axis_spectral_route_agrees():
    """Route 3: integrate ``A(omega) f(omega)`` over the band, plus the bound states.

    A third, algebraically unrelated route: no Matsubara sum, no diagonalisation of a finite bath.
    The bound-state branch is exercised even though its weight is small at this point, because
    omitting it is the classic way to get this integral wrong by a few percent.
    """
    n_m, _ = R.n_matsubara(EPS_D, BETA, GAMMA, D, N=N_TEST)
    n_s, info = R.n_spectral(EPS_D, BETA, GAMMA, D, n_grid=200_000)
    assert abs(n_s - n_m) < 5e-5, (n_s, n_m)
    assert info["n_band"] > 0.0
    assert np.isfinite(info["n_bound"])


def test_the_reference_imports_no_sampler_module():
    """Section 2: "Do not use the Monte Carlo result to calibrate the benchmark."

    Enforced against the reference's source rather than asserted in prose.  ``sys.modules`` is not
    used as the gate because it is process-global: under pytest the sampler is imported by other
    modules, so an in-session module check would report a dependency that does not exist.
    """
    deps = R.sampler_dependencies()
    assert deps["source"] == [], deps["source"]


# ---------------------------------------------------------------------------------------
# The record, and the historical artifact it replaces
# ---------------------------------------------------------------------------------------
def test_the_validated_record_exists_and_passes_every_gate():
    """The full-accuracy run's own record must be present and green, and must match this suite.

    A suite that recomputed the reference at a reduced ``N`` and never checked the recorded
    full-accuracy value would pass if ``n_matsubara`` changed and the record were stale.
    """
    assert RECORD.is_file(), f"missing {RECORD}"
    rec = json.load(io.open(RECORD, encoding="utf-8"))
    failed = [k for k, g in rec["gates"].items() if not g["pass"]]
    assert not failed, failed
    assert rec["all_gates_pass"] is True
    assert rec["n_reference"] == pytest.approx(N_REFERENCE_RECORDED, abs=1e-15)
    assert rec["point"] == R.U0_POINT

    n_test, _ = R.n_matsubara(EPS_D, BETA, GAMMA, D, N=N_TEST)
    assert abs(n_test - rec["n_reference"]) < 1e-6, (n_test, rec["n_reference"])

    # the three routes in the record must agree with each other, not only with themselves
    routes = rec["routes"]
    dense = routes["dense_bath_ladder"]
    assert abs(dense["3000"] - routes["matsubara_with_exact_tail"]) < 1e-5
    assert abs(routes["real_axis_spectral"] - routes["matsubara_with_exact_tail"]) < 1e-6


def test_the_wrong_model_reference_is_preserved_verbatim():
    """The original failing test and its output survive this stage unedited.

    Section 1 requires the historical artifact to be preserved and the P7-A1 FAIL verdict not to be
    overwritten.  A preservation claim is a claim about bytes, so it is a hash comparison here: the
    legacy copy of ``tests/test_p7a1_limits.py`` must hash to the value recorded in the P7-A1
    freeze file, and the legacy log must still contain the failing line.
    """
    import hashlib

    frozen = {}
    freeze_txt = LEGACY / "P7_A1_frozen_hashes.txt"
    assert freeze_txt.is_file(), "the P7-A1 hash freeze is missing"
    for line in io.open(freeze_txt, encoding="utf-8"):
        if line.startswith("#") or not line.strip():
            continue
        digest, rel = line.split(None, 1)
        frozen[rel.strip()] = digest

    key = "tests/test_p7a1_limits.py"
    assert key in frozen, sorted(frozen)
    legacy_copy = LEGACY / "original_tests" / "test_p7a1_limits.py"
    got = hashlib.sha256(legacy_copy.read_bytes()).hexdigest()
    assert got == frozen[key], "the preserved copy of the failing test has been modified"

    # the corrected working-tree file must now differ from it -- that is the correction
    live = hashlib.sha256((_ROOT / "tests" / "test_p7a1_limits.py").read_bytes()).hexdigest()
    assert live != frozen[key], "the wrong-model assertion was not replaced"

    log = io.open(LEGACY / "u0_failure_output.txt", encoding="utf-8").read()
    assert "0.940440" in log and "36.51 sigma" in log

    ident = json.load(io.open(LEGACY / "FAILED_TEST_IDENTITY.json", encoding="utf-8"))
    assert ident["first_divergent_quantity"]["value_as_recorded"] == N_WRONG_MODEL_RECORDED
    assert ident["the_two_models_are_different"] is True


def test_the_two_references_are_different_models_and_the_gap_is_recorded():
    """The size of the error the correction removes, and why it was not a threshold problem.

    ``0.9404396578996268`` is the exact ``U = 0`` occupation of the two-level bath
    ``E_K = [-1, 1]``, ``V_K = [0.5, 0.5]``; the continuous flat band's is ``0.76188468...``.  The
    gap is ``0.179`` -- 35 times the chain's own error bar -- so the historical failure was a model
    mismatch of the benchmark, not a statistical shortfall of the chain, and no loosening of a
    tolerance could have repaired it without making the test meaningless.
    """
    n_cont, _ = R.n_matsubara(EPS_D, BETA, GAMMA, D, N=N_TEST)
    gap = abs(n_cont - N_WRONG_MODEL_RECORDED)
    assert gap == pytest.approx(0.17855497446191826, abs=1e-6)
    assert gap > 30.0 * 0.005055, "the gap must exceed the chain's error bar by a wide margin"
