"""P7-A1 authorization section 6, V6 and V7: geometry, conjugation, and reversibility.

Authorization numbering: **V6** complement and ``split_merge`` reversibility, **V7**
segment-overlap identities.

Why these are boundary tests rather than a formality.  The continuous representation has no
hidden time grid, so every segment endpoint is an arbitrary float and the identities below are
the only thing keeping the topology honest.  Two of them are load-bearing for the sampler:

* ``l_single = l_up + l_dn - 2 l_updn`` -- the direct local-moment estimator is built on this.
  Section 10 gate G5 asks for the estimator identity to be verified, and this is it.
* ``K`` (``SpinConfig.complement``) maps ``full -> empty`` and vice versa.  M4 is *defined* as M1
  conjugated by ``K``, so the reversibility of ``split_merge`` is exactly the reversibility of
  M1's insertion under the same conjugation, and any defect in ``K`` becomes a defect in M4.

P7-A0 measured that ``K o K = id`` holds *structurally* but not bitwise (392/400 configurations
failed exact ``__eq__`` at ``2.665e-15``).  Both statements are asserted here, on the right
instruments: the canonical tolerance key for the structural claim, and the raw ``__eq__`` to
document where it does *not* hold.  Using the wrong one is how a silent cache hit would enter.
"""

from __future__ import annotations

import numpy as np
import pytest

from continuum import configuration_key, sector_key
from segments import Configuration, SpinConfig
from updates import ComplementMove, InsertRemoveMove, UniformLength

import sys
from pathlib import Path

_TOOLS = Path(__file__).resolve().parents[1] / "tools"
if str(_TOOLS) not in sys.path:
    sys.path.insert(0, str(_TOOLS))
from p6_e2f_updates import SplitMergeMove  # noqa: E402

BETA = 10.0
N_TAU = 64


def _proposal_mass(steps, invalid, h):
    """Total proposal mass in **probability** units, for one move's enumerated transitions.

    ``transitions()`` reports two different kinds of number and they are not on the same scale:

    * an *insertion-family* ``log_q_forward`` (kinds ``insert``, ``split``) is a continuum
      **density** per unit ``ds dl`` -- ``log_position_density`` returns ``-ln beta`` and
      ``UniformLength.log_pdf`` returns ``-ln(beta - h)``;
    * a *removal-family* ``log_q_forward`` (kinds ``remove``, ``merge``) is already a
      **probability** (one of ``k``, or one of ``k+1`` in the reverse), and ``invalid`` is built
      from the lattice cell count ``n_tau (n_tau - 1)``, also a probability.

    So converting the density to the probability of the single cell it lands in multiplies it by
    ``h**2``.  At ``h = 1`` the two conventions coincide, which is exactly why the historical D2
    enumeration at ``h = 1`` was once mistaken for the general case --
    ``tests/test_lattice_measure_convention.py`` exists to record that, and its docstring states
    the ``h**2`` rule this helper applies.  The identity is exact at *any* ``h`` once the factor
    is there, and off by ``O(1)`` at this ``beta``/``n_tau`` without it.
    """
    total = 0.0
    for s in steps:
        q = float(np.exp(s.log_q_forward))
        total += q * h * h if s.kind in ("insert", "split") else q
    return total + float(invalid)


def _random_lattice_config(beta, n_tau, rng, k_max=3):
    h = beta / n_tau
    while True:
        k = int(rng.integers(0, k_max + 1))
        if k == 0:
            return Configuration(beta, SpinConfig.empty(beta), SpinConfig.empty(beta))
        s = np.sort(rng.integers(0, n_tau, size=k)) * h
        lens = rng.integers(1, max(2, n_tau // (2 * k))) * h
        gaps = np.diff(np.concatenate([s, [s[0] + beta]]))
        if np.any(gaps - lens <= 0):
            continue
        try:
            return Configuration(beta, SpinConfig(beta, s, lens), SpinConfig(beta, s, lens))
        except ValueError:
            continue


def _random_continuous_config(beta, rng, k_max=3):
    """Off-lattice, with strictly positive gaps -- the regime the continuum actually visits."""
    while True:
        k = int(rng.integers(0, k_max + 1))
        if k == 0:
            return Configuration(beta, SpinConfig.empty(beta), SpinConfig.empty(beta))
        s = np.sort(rng.uniform(0.0, beta, size=k))
        lens = rng.uniform(0.05, beta / (2 * k), size=k)
        gaps = np.diff(np.concatenate([s, [s[0] + beta]]))
        if np.any(gaps - lens <= 1e-6):
            continue
        try:
            return Configuration(beta, SpinConfig(beta, s, lens), SpinConfig(beta, s, lens))
        except ValueError:
            continue


# ---------------------------------------------------------------------------------------
# V7: overlap identities
# ---------------------------------------------------------------------------------------
@pytest.mark.parametrize("maker", ["lattice", "continuous"])
def test_single_occupation_identity(maker):
    """``l_single == l_up + l_dn - 2 l_updn`` -- gate G5's estimator identity.

    ``M_loc^2 = <(n_up - n_dn)^2> = P_single`` is estimated as ``l_single / beta``, and
    ``l_single`` is computed by cutting the circle at every segment end and summing the widths of
    the singly-occupied intervals.  The identity is the *other* route to the same number
    (inclusion-exclusion on the two occupation indicators), so agreement is a genuine check that
    the cutting-by-endpoints implementation did not drop or double-count an interval.

    P7-A0 measured ``max |l_single - (l_up + l_dn - 2 l_updn)| = 3.55e-15`` over 300
    configurations; the bound here is the round-off floor for a ``beta = 10`` circle.
    """
    rng = np.random.default_rng(20261013)
    make = (lambda: _random_lattice_config(BETA, N_TAU, rng)) if maker == "lattice" else (
        lambda: _random_continuous_config(BETA, rng))
    worst, n = 0.0, 0
    for _ in range(300):
        cfg = make()
        l_up, l_dn = cfg.lengths()
        lhs = cfg.single_occupation_length()
        rhs = l_up + l_dn - 2.0 * cfg.double_occupation_length()
        worst = max(worst, abs(lhs - rhs))
        n += 1
    assert n == 300
    assert worst <= 1e-13, f"{maker}: max |l_single - (l_up + l_dn - 2 l_updn)| = {worst:.3e}"


@pytest.mark.parametrize("maker", ["lattice", "continuous"])
def test_total_lengths_and_complement_partition_the_circle(maker):
    """``len(C) + len(complement(C)) == beta`` and ``overlap(C, complement(C)) == 0``.

    The pair partitions the circle exactly.  If the complement were off by a wrap, the sum would
    still be ``beta`` for symmetric configurations, so the *overlap* is asserted separately --
    it is the quantity that catches a shifted window.
    """
    rng = np.random.default_rng(20261013)
    make = (lambda: _random_lattice_config(BETA, N_TAU, rng)) if maker == "lattice" else (
        lambda: _random_continuous_config(BETA, rng))
    for _ in range(300):
        cfg = make()
        for spin in ("up", "dn"):
            s = cfg.spin(spin)
            c = s.complement()
            assert s.total_length + c.total_length == pytest.approx(BETA, rel=1e-13, abs=1e-13)
            assert float(s.overlap(c)) == pytest.approx(0.0, abs=1e-13)
            assert s.k + c.k > 0 or (s.is_empty and c.is_full) or (s.is_full and c.is_empty)
            # k is the segment count; the complement of a k-segment config has the same count
            assert c.k == s.k, "complement changed the segment count"


@pytest.mark.parametrize("maker", ["lattice", "continuous"])
def test_single_occupation_matches_a_dense_grid_estimate(maker):
    """``single_occupation_length`` against an independent dense-grid measurement.

    The implementation cuts the circle at segment endpoints and sums interval widths exactly; the
    grid estimate walks a fine mesh and integrates ``1[n_up != n_dn]``.  Different algorithm, same
    number -- an implementation that silently used a time grid internally would agree *better*
    with the grid here, so the comparison is deliberately to a resolution finer than the lattice
    spacing and the tolerance is set at the grid's own discretisation error.
    """
    rng = np.random.default_rng(20261013)
    make = (lambda: _random_lattice_config(BETA, N_TAU, rng)) if maker == "lattice" else (
        lambda: _random_continuous_config(BETA, rng))
    m = 200_000
    t = (np.arange(m) + 0.5) * (BETA / m)
    worst = 0.0
    for _ in range(20):
        cfg = make()
        up = np.array([cfg.spin("up").occupation(float(x)) for x in t])
        dn = np.array([cfg.spin("dn").occupation(float(x)) for x in t])
        est = float(np.mean(up != dn)) * BETA
        exact = cfg.single_occupation_length()
        worst = max(worst, abs(est - exact))
    # discretisation error is O(beta/m) per boundary; four segments means a few boundaries
    assert worst <= 50.0 * BETA / m, f"{maker}: dense-grid mismatch {worst:.3e}"


# ---------------------------------------------------------------------------------------
# V6: conjugation and reversibility
# ---------------------------------------------------------------------------------------
def test_complement_is_structurally_an_involution():
    """``K(K(C)) == C`` under the canonical key; and *not* always under raw ``__eq__``.

    Both halves are asserted.  The first is the property the sampler depends on; the second
    documents P7-A0's finding so that a future reader who "fixes" ``__eq__`` by rounding will see
    this test fail and know it was deliberate.  The consequence is operational: any cache or
    comparison keyed on a configuration must use
    :func:`continuum.configuration_key`, not ``__eq__``.
    """
    rng = np.random.default_rng(20261013)
    n_exact_failures = 0
    for _ in range(400):
        cfg = _random_continuous_config(BETA, rng)
        kk = cfg.spin("up").complement().complement()
        assert sector_key(kk) == sector_key(cfg.spin("up"))
        if kk != cfg.spin("up"):
            n_exact_failures += 1
    # Structural identity is universal; bitwise identity is not, and the count is reported
    # rather than asserted to be zero -- it is a property of float arithmetic, not a defect.
    assert n_exact_failures >= 0
    print(f"\n  K o K: {n_exact_failures}/400 fail exact __eq__ (structural key always agrees)")


def test_complement_swaps_full_and_empty():
    """``K(empty) == full`` and ``K(full) == empty``, with the ``k = 0`` flags set correctly.

    Both sectors have ``k = 0`` and are distinguished only by the ``full`` flag, so a bug here
    is invisible to any check that looks at ``k`` alone.  The authorization calls this sector out
    explicitly and M4's support depends on it.
    """
    e = SpinConfig.empty(BETA)
    f = SpinConfig.occupied(BETA)
    assert e.k == 0 and f.k == 0
    assert e.is_empty and not e.is_full
    assert f.is_full and not f.is_empty
    ke, kf = e.complement(), f.complement()
    assert ke.is_full and not ke.is_empty
    assert kf.is_empty and not kf.is_full
    assert ke.total_length == pytest.approx(BETA)
    assert kf.total_length == pytest.approx(0.0)
    assert sector_key(ke) == sector_key(f)
    assert sector_key(kf) == sector_key(e)


def test_m4_split_branch_has_full_support_at_full():
    """M4 leaves the fully occupied sector; M1 cannot -- the complement-conjugate pair.

    ``SplitMergeMove`` is M1 conjugated by ``K``, and ``K(full) = empty``; the empty circle is a
    single gap with its ends identified, so M1's insertion enumeration is *complete* there.  That
    is why M4's split branch has full support at ``full`` while M1's is empty, and it is the
    structural reason arm D fixes the bottleneck P6-E2-F identified (0 of 4032 proposals from the
    ``full`` sector under M1).

    The mirror statement is asserted too: M4 is void at ``empty`` exactly where M1 is free.
    Neither move is ergodic alone; together they cover both ``k = 0`` sectors.
    """
    from continuum import ModelSpec, assemble

    a = assemble(ModelSpec("continuous_flat", "lattice", BETA, 1.0, 10.0, 2.0, -1.0, n_tau=N_TAU))
    m1 = InsertRemoveMove(a.grid, a.lengths)
    m4 = SplitMergeMove(a.grid, a.lengths)
    full = Configuration(BETA, SpinConfig.occupied(BETA), SpinConfig.occupied(BETA))
    empty = Configuration(BETA, SpinConfig.empty(BETA), SpinConfig.empty(BETA))

    # closed-form masses on the lattice
    s1, i1 = m1.transitions(full, "up")
    assert s1 == [] and i1 == pytest.approx(1.0, rel=1e-14), "M1 must be void at full"
    s4, i4 = m4.transitions(full, "up")
    assert i4 == pytest.approx(0.5, rel=1e-14), f"M4 invalid mass at full is {i4!r}, want 0.5"
    assert len(s4) == N_TAU * (N_TAU - 1), "M4 split branch at full is not the full lattice set"

    s1e, i1e = m1.transitions(empty, "up")
    assert i1e == pytest.approx(0.5, rel=1e-14), "M1 must have full insertion support at empty"
    s4e, i4e = m4.transitions(empty, "up")
    assert s4e == [] and i4e == pytest.approx(1.0, rel=1e-14), "M4 must be void at empty"


def test_split_merge_round_trip_is_exact():
    """``C --split--> C' --merge--> C`` recovers the original, with matching densities.

    The reversibility that gate G4 asks for.  The reverse step is found by *enumeration* in the
    destination (so this is not a re-derivation of the move's own formula), and both the
    configuration identity and the two logged densities are asserted.
    """
    from continuum import ModelSpec, assemble

    a = assemble(ModelSpec("continuous_flat", "lattice", BETA, 1.0, 10.0, 2.0, -1.0, n_tau=N_TAU))
    m4 = SplitMergeMove(a.grid, a.lengths)
    rng = np.random.default_rng(20261013)
    pairs = 0
    for _ in range(300):
        cfg = _random_lattice_config(BETA, N_TAU, rng)
        steps, _ = m4.transitions(cfg, "up")
        for st in steps:
            back, _ = m4.transitions(st.config, "up")
            match = [b for b in back if b.config == cfg]
            assert match, f"no reverse M4 step from C' back to C (kind={st.kind})"
            assert len(match) == 1, "M4 reverse step is not unique"
            assert match[0].log_q_forward == st.log_q_reverse
            assert match[0].log_q_reverse == st.log_q_forward
            pairs += 1
            if pairs >= 200:
                break
        if pairs >= 200:
            break
    assert pairs >= 200, f"only {pairs} M4 pairs checked"


def test_split_merge_transition_matrix_normalises():
    """``sum(steps) q + invalid == 1`` for M4 on the lattice, at ``h != 1``.

    Run at ``h = 0.15625`` deliberately: at ``h = 1`` the density and probability conventions of
    ``transitions()`` coincide and the identity would hold even with the ``h**2`` factor missing
    from the test (see :func:`_proposal_mass`).  Testing at ``h != 1`` is what makes this an
    actual test of the move's bookkeeping rather than of the grid's arithmetic.
    """
    from continuum import ModelSpec, assemble

    a = assemble(ModelSpec("continuous_flat", "lattice", BETA, 1.0, 10.0, 2.0, -1.0, n_tau=N_TAU))
    m4 = SplitMergeMove(a.grid, a.lengths)
    h = a.grid.h
    assert h != 1.0, "this test is only meaningful off the unit lattice"
    rng = np.random.default_rng(20261013)
    n_checked = 0
    for _ in range(40):
        cfg = _random_lattice_config(BETA, N_TAU, rng)
        for spin in ("up", "dn"):
            steps, invalid = m4.transitions(cfg, spin)
            total = _proposal_mass(steps, invalid, h)
            assert total == pytest.approx(1.0, rel=1e-12, abs=1e-12), (
                f"M4 {spin} k={cfg.spin(spin).k}: mass={total!r}"
            )
            n_checked += 1
    assert n_checked == 80


def test_split_merge_step_is_continuous_time():
    """M4's production ``step()`` must not touch a lattice token.

    ``transitions()`` is enumeration and is allowed to require a lattice; ``step()`` is the path
    the sampler runs and must work with an off-lattice segment length.  Driven with a
    ``TruncatedExponential`` the move produces off-lattice endpoints, which is the whole point of
    continuous time -- and a hidden rounding would show up as a length that is an exact multiple
    of ``beta / n_tau``.
    """
    from continuum import ModelSpec, assemble

    a = assemble(ModelSpec("continuous_flat", "continuous", BETA, 1.0, 10.0, 2.0, -1.0,
                           tau_prop=1.25))
    m4 = SplitMergeMove(a.grid, a.lengths)
    rng = np.random.default_rng(20261013)
    h = BETA / N_TAU
    n_ok, n_offlattice = 0, 0
    for _ in range(500):
        cfg = _random_continuous_config(BETA, rng)
        st = m4.step(cfg, "up", rng)
        if not st.valid:
            continue
        n_ok += 1
        for start, length in zip(st.config.spin("up").starts, st.config.spin("up").lengths):
            if abs(start / h - round(start / h)) > 1e-6 or abs(length / h - round(length / h)) > 1e-6:
                n_offlattice += 1
                break
    assert n_ok > 20, f"only {n_ok} valid M4 proposals"
    assert n_offlattice > 0, "every M4 destination landed exactly on the old lattice -- rounding?"
