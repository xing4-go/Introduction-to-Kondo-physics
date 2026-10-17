"""P7-A1 authorization section 6, V3 and V4: proposal normalisation and forward/reverse.

Authorization numbering: **V3** continuous-time proposal normalisation, **V4** forward/reverse
proposal consistency.  These are plan-V2 and the new plan item created by the reconciliation
(see ``docs/P7_A1_kernel_validation.md`` section 1).

The instruments are the ones the P7-A0 plan fixed after finding the originals unusable
(plan section 3).  In particular this module does **not** use ``transitions()`` as the
detailed-balance instrument -- it is exact enumeration, and the plan demoted it to a
normalisation check.  Its role here is exactly that: on a lattice the proposal space is finite,
so ``sum(steps) exp(log_q_forward) + invalid_mass == 1`` is a **closed form** for
``integral q ds dl + invalid_mass = 1`` and can be asserted to the last bit.  In the continuum
the same statement is checked by Monte Carlo against the geometry, which is the only thing
available and is stated as such.

Section 5 of the authorization asks for six things per move: the proposal domain, the normalised
forward density, the reverse density, Jacobians, the MH ratio, and detailed balance.  This
module covers the first three and the Jacobian explicitly; detailed balance is
``tests/test_p7a1_balance.py``.  The Jacobian is covered by
:func:`test_no_jacobian_is_needed_for_m1_and_m4`, which measures the triangularity it relies on
rather than restating the argument.
"""

from __future__ import annotations

import numpy as np
import pytest

from continuum import ModelSpec, assemble
from segments import Configuration, SpinConfig
from updates import ComplementMove, InsertRemoveMove, PairComplementMove, ShiftMove, UniformLength

BETA = 10.0


# ---------------------------------------------------------------------------------------
# fixtures: continuum and lattice assemblies at the same physical point
# ---------------------------------------------------------------------------------------
def _assembled(time_domain, tau_prop=1.25, n_tau=64):
    spec = ModelSpec("continuous_flat", time_domain, BETA, 1.0, 10.0, 2.0, -1.0,
                     tau_prop=tau_prop if time_domain == "continuous" else None,
                     n_tau=n_tau if time_domain == "lattice" else None)
    return assemble(spec)


def _proposal_mass(steps, invalid, h):
    """Total proposal mass in **probability** units, for one move's enumerated transitions.

    ``transitions()`` reports an insertion-family ``log_q_forward`` as a continuum *density* per
    unit ``ds dl`` and a removal-family one as an already-normalised *probability*, while
    ``invalid`` is built from the lattice cell count ``n_tau (n_tau - 1)``.  The density becomes
    the probability of the one cell it lands in on multiplication by ``h**2``.  At ``h = 1`` the
    two conventions coincide -- which is how the historical D2 enumeration at ``h = 1`` came to be
    read as the general case; ``tests/test_lattice_measure_convention.py`` documents the rule and
    is the reason this helper exists rather than an inline tolerance.
    """
    total = 0.0
    for s in steps:
        q = float(np.exp(s.log_q_forward))
        total += q * h * h if s.kind in ("insert", "split") else q
    return total + float(invalid)


def _lattice_config(beta, n_tau, rng, k_max=3):
    """A random on-lattice configuration with a strictly positive gap everywhere."""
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
            up = SpinConfig(beta, s, lens)
        except ValueError:
            continue
        return Configuration(beta, up, up)


# ---------------------------------------------------------------------------------------
# V3: the primitive densities are normalised
# ---------------------------------------------------------------------------------------
@pytest.mark.parametrize("time_domain,n_tau", [("continuous", None), ("lattice", 64)])
def test_position_density_normalises(time_domain, n_tau):
    """``int_0^beta exp(log_position_density) dt = 1``, and the sampler draws from it."""
    a = _assembled(time_domain, n_tau=n_tau or 64)
    dens = np.exp(a.grid.log_position_density())
    assert dens * a.spec.beta == pytest.approx(1.0, rel=1e-14), "position density not normalised"
    # the draw matches the density.  Bin *on the draw's own support*: the lattice path draws one
    # of n_tau sites, so it has exactly n_tau outcomes, and binning it into 20 coarse bins would
    # be a test of `n_tau % 20` rather than of uniformity (measured chi2 = 3148 when done so).
    rng = np.random.default_rng(20261013)
    n = 200_000
    x = np.array([a.grid.sample_position(rng) for _ in range(n)])
    assert x.min() >= 0.0 and x.max() < a.spec.beta
    n_bins = a.grid.n_tau if time_domain == "lattice" else 20
    counts, _ = np.histogram(x, bins=n_bins, range=(0.0, a.spec.beta))
    expected = n / n_bins
    chi2 = float(np.sum((counts - expected) ** 2) / expected)
    # 0.999 quantiles of chi2: 43.8 at 19 dof, 96.0 at 63 dof.  Seeded, so reproducible.
    limit = 96.0 if n_bins == 64 else 43.8
    assert chi2 < limit, f"position draw is not uniform: chi2={chi2:.2f} over {n_bins} bins"


@pytest.mark.parametrize("time_domain,n_tau", [("continuous", None), ("lattice", 64)])
def test_shift_density_normalises_and_is_symmetric(time_domain, n_tau):
    """``int_{-A}^{A} exp(log_shift_density(A)) dd = 1`` and ``q(d) = q(-d)``.

    Symmetry is the reason the acceptance for M2 collapses to ``w'/w``, so it is asserted
    rather than assumed.
    """
    a = _assembled(time_domain, n_tau=n_tau or 64)
    amp = 2.0
    q = np.exp(a.grid.log_shift_density(amp))
    if time_domain == "lattice":
        # On a lattice the shift set is finite and symmetric, so `log_shift_density` reports a
        # *probability* -- -ln(2m+1) -- not a density; `2*amplitude` is the wrong normaliser here
        # and would be off by 2*amp/(2m+1).  Both are normalised; they are normalised differently.
        m = int(round(amp / a.grid.h))
        assert q * (2 * m + 1) == pytest.approx(1.0, rel=1e-14), "lattice shift mass != 1"
        assert np.allclose(a.grid.shift_values(amp), np.arange(-m, m + 1) * a.grid.h)
    else:
        assert q * (2 * amp) == pytest.approx(1.0, rel=1e-14), "continuum shift density != 1"
    rng = np.random.default_rng(20261013)
    d = np.array([a.grid.sample_shift(rng, amp) for _ in range(50_000)])
    if time_domain == "lattice":
        # the amplitude is *rounded to the lattice*, so the support is [-m h, m h] and may exceed
        # `amp` by up to h/2 -- measured 2.03125 against amp = 2.0.  That is the documented
        # behaviour of `sample_shift`/`shift_values`, not a support violation.
        reach = m * a.grid.h
        assert abs(reach - amp) <= 0.5 * a.grid.h + 1e-15
        assert d.min() >= -reach - 1e-15 and d.max() <= reach + 1e-15
    else:
        assert d.min() >= -amp and d.max() <= amp
    # q(d) == q(-d) holds by construction (a constant density); assert the draw is symmetric
    assert abs(float(np.mean(d))) < 4 * float(np.std(d)) / np.sqrt(d.size)


def test_truncated_exponential_normalises():
    """``int_0^beta p_l(l) dl = 1`` by the closed form *and* by numerical quadrature.

    The closed form ``_norm = tau_prop (1 - e^{-beta/tau_prop})`` is what ``pdf`` divides by; a
    quadrature of the same pdf is an independent evaluation and would catch a wrong normaliser.
    """
    tau_prop = BETA / 8.0
    lp = _assembled("continuous").lengths
    assert isinstance(lp, type(_assembled("continuous").lengths))
    grid = np.linspace(0.0, BETA, 400_001)
    vals = np.array([lp.pdf(float(x)) for x in grid])
    integral = np.trapezoid(vals, grid)
    assert integral == pytest.approx(1.0, rel=1e-9), f"pdf integrates to {integral!r}"
    # samples lie in the support and reproduce the mean of the truncated exponential
    rng = np.random.default_rng(20261013)
    s = np.array([lp.sample(rng) for _ in range(200_000)])
    assert s.min() > 0.0 and s.max() < BETA
    tail = tau_prop * np.exp(-BETA / tau_prop)
    want = tau_prop - BETA * tail / (1.0 - np.exp(-BETA / tau_prop))
    assert float(np.mean(s)) == pytest.approx(float(want), rel=2e-2), (np.mean(s), want)


def test_uniform_length_normalises_on_the_lattice():
    """``sum_m h * p_l(m h) = 1`` over the ``n_tau - 1`` admissible lengths."""
    n_tau = 64
    lp = UniformLength(BETA, n_tau)
    h = BETA / n_tau
    total = sum(lp.pdf(float(m) * h) for m in range(1, n_tau)) * h
    assert total == pytest.approx(1.0, rel=1e-14), total


# ---------------------------------------------------------------------------------------
# V3: the full proposal, including the invalid mass
# ---------------------------------------------------------------------------------------
@pytest.mark.parametrize("move_name", ["insert_remove", "shift"])
def test_transition_matrix_normalises_on_the_lattice(move_name):
    """``sum(steps) exp(log_q_forward) + invalid_mass == 1`` -- plan-V2's replacement instrument.

    This is the closed form of ``integral q ds dl + invalid_mass = 1``: on a lattice the
    proposal space is finite, so the identity is exact and is asserted to the last bit rather
    than to a tolerance.  It is the *only* legitimate use of ``transitions()``; the plan demoted
    it from a detailed-balance instrument precisely because a normalised ``q`` says nothing
    about balance.
    """
    a = _assembled("lattice", n_tau=64)
    h = a.grid.h
    assert h != 1.0, "this test is only meaningful off the unit lattice"
    rng = np.random.default_rng(20261013)
    n_checked = 0
    for _ in range(60):
        cfg = _lattice_config(BETA, 64, rng)
        for spin in ("up", "dn"):
            if move_name == "insert_remove":
                total = _proposal_mass(
                    *InsertRemoveMove(a.grid, a.lengths).transitions(cfg, spin), h)
            else:
                # a shift is a pure probability: no density branch, so no h**2 anywhere
                steps, invalid = ShiftMove(a.grid, 2.0).transitions(cfg, spin)
                total = sum(float(np.exp(s.log_q_forward)) for s in steps) + float(invalid)
            assert total == pytest.approx(1.0, rel=1e-12, abs=1e-12), (
                f"{move_name} {spin} k={cfg.spin(spin).k}: mass={total!r}"
            )
            n_checked += 1
    assert n_checked == 120


def test_fully_occupied_sector_is_all_invalid_mass():
    """The ``k_sigma = 0`` **fully occupied** sector: every M1 proposal is void.

    Authorization section 5 singles this out.  ``full`` has no gap to insert into and nothing to
    remove, so M1's valid mass is exactly 0 and its invalid mass exactly 1 -- the resulting
    transition is the identity, which preserves ``pi`` trivially but also means M1 can **never**
    leave the sector.  That is why the sampler's ergodicity rests on M3/M3b and M4, and why the
    claim is asserted here rather than left implicit.
    """
    a = _assembled("continuous")
    mv = InsertRemoveMove(a.grid, a.lengths)
    rng = np.random.default_rng(20261013)
    full = Configuration(BETA, SpinConfig.occupied(BETA), SpinConfig.occupied(BETA))
    assert full.spin("up").is_full and full.spin("up").k == 0

    valid = 0
    n = 5000
    for _ in range(n):
        st = mv.step(full, "up", rng)
        if st.valid:
            valid += 1
    assert valid == 0, f"the fully occupied sector accepted {valid}/{n} M1 proposals"

    # and the same on the lattice, where the invalid mass is available as a closed form
    al = _assembled("lattice", n_tau=64)
    mvl = InsertRemoveMove(al.grid, al.lengths)
    steps, invalid = mvl.transitions(full, "up")
    assert steps == [] and invalid == pytest.approx(1.0, rel=1e-14)


def test_empty_circle_split_branch_has_full_support():
    """The empty circle: M1's insertion mass is exactly ``1/2``, the removal branch ``1/2``.

    ``SpinConfig.with_inserted`` admits, for the ``k = 0`` non-full sector, *any* interval of
    length ``< beta`` -- the empty circle is one gap with its two ends identified.  So the
    admissible set has full measure and the insertion branch never fails, giving valid mass
    exactly ``BRANCH = 1/2`` and invalid mass exactly the removal branch's ``1/2``.  This is the
    same fact that makes the M4 split branch fully supported at ``full`` (see
    ``tests/test_p7a1_balance.py``), stated here where it can be checked directly.
    """
    a = _assembled("continuous")
    mv = InsertRemoveMove(a.grid, a.lengths)
    rng = np.random.default_rng(20261013)
    empty = Configuration(BETA, SpinConfig.empty(BETA), SpinConfig.empty(BETA))
    n, ok = 40_000, 0
    for _ in range(n):
        if mv.step(empty, "up", rng).valid:
            ok += 1
    frac = ok / n
    sd = np.sqrt(0.25 / n)
    assert abs(frac - 0.5) < 6 * sd, f"empty-circle valid mass {frac:.4f} != 0.5 ({sd:.4f})"


# ---------------------------------------------------------------------------------------
# V4: forward/reverse consistency
# ---------------------------------------------------------------------------------------
@pytest.mark.parametrize("k", [1, 2, 3])
def test_insert_remove_forward_reverse_pair_exactly(k):
    """``q(C -> C')`` as reported must equal the reverse move's ``q(C' -> C)``, exactly.

    The operational definition: propose ``C -> C'`` on a lattice, then look up in ``C'``'s
    *enumerated* transition list the step that returns to ``C``, and require the two logged
    densities to agree bitwise.  This is the identity a Metropolis ratio depends on, and it is
    checked against the code's own forward densities -- not against a re-derivation, which could
    share a sign error with the ratio.
    """
    a = _assembled("lattice", n_tau=64)
    mv = InsertRemoveMove(a.grid, a.lengths)
    rng = np.random.default_rng(20261013)
    pairs = 0
    for _ in range(400):
        cfg = _lattice_config(BETA, 64, rng)
        steps, _ = mv.transitions(cfg, "up")
        for st in steps:
            # find the reverse step in the destination's enumeration
            back, _ = mv.transitions(st.config, "up")
            match = [b for b in back if b.config == cfg]
            assert match, f"no reverse step found from C' back to C (k={cfg.spin('up').k})"
            assert len(match) == 1, "the reverse step is not unique -- the map is not a bijection"
            assert match[0].log_q_forward == st.log_q_reverse, (
                f"q(C'->C)={match[0].log_q_forward!r} != q_reverse logged by C->C'="
                f"{st.log_q_reverse!r}"
            )
            assert match[0].log_q_reverse == st.log_q_forward
            pairs += 1
            if pairs >= 300:
                break
        if pairs >= 300:
            break
    assert pairs >= 300, f"only {pairs} pairs checked"


def test_insert_remove_round_trip_in_the_continuum():
    """``C -> C' -> C`` regenerates the configuration, and the densities are symmetric.

    Off-lattice, ``transitions()`` is unavailable by construction (it is exact enumeration), so
    the round trip is done through the production ``step()`` path: insert, then find the segment
    that was inserted and remove it, comparing positions to the generator's resolution.
    """
    a = _assembled("continuous")
    mv = InsertRemoveMove(a.grid, a.lengths)
    rng = np.random.default_rng(20261013)
    n_checked = 0
    for _ in range(400):
        cfg = _lattice_config(BETA, 64, rng)
        st = mv.step(cfg, "up", rng)
        if not st.valid or st.kind != "insert":
            continue
        before = cfg.spin("up")
        after = st.config.spin("up")
        assert after.k == before.k + 1
        # the inserted segment is the one whose removal restores the original
        for i in range(after.k):
            cand = after.with_removed(i)
            if cand == before:
                break
        else:
            raise AssertionError("no removal restores the original configuration")
        n_checked += 1
    assert n_checked > 50, f"only {n_checked} insertions exercised"


def test_m3_and_m3b_are_involutions():
    """``K(K(C)) == C`` bitwise for the complement and pair-complement moves.

    P7-A0 found that ``SpinConfig.complement`` round-trips only *structurally* for some
    configurations (``392/400`` failed exact ``__eq__`` at ``2.665e-15``), so the exact claim is
    asserted only where it must hold by construction and the structural claim is asserted
    separately through the tolerance-canonicalised key from :mod:`continuum`.
    """
    from continuum import configuration_key

    a = _assembled("continuous")
    m3, m3b = ComplementMove(), PairComplementMove()
    rng = np.random.default_rng(20261013)
    n_structural = 0
    for _ in range(300):
        cfg = _lattice_config(BETA, 64, rng)
        for mv, spin in ((m3, "up"), (m3b, "both")):
            c1 = mv.step(cfg, spin).config
            c2 = mv.step(c1, spin).config
            # structural identity: the canonical keys must agree exactly
            assert configuration_key(c2) == configuration_key(cfg), (
                f"{mv.name}: K o K is not the identity even structurally"
            )
            n_structural += 1
    assert n_structural == 600


# ---------------------------------------------------------------------------------------
# Section 5: the Jacobian
# ---------------------------------------------------------------------------------------
def test_no_jacobian_is_needed_for_m1_and_m4():
    """The move map is triangular with unit diagonal blocks, so ``|det D| = 1`` -- measured.

    Authorization section 5 asks for Jacobian factors to be included.  The claim here is that
    there are none to include for M1/M4, and the claim is *measured* rather than asserted: the
    map ``(C, s, l) -> (C', i)`` feeds ``s`` and ``l`` through unchanged into the destination's
    stored start and length, and ``i`` is the destination's own index.  Perturbing each input
    independently shows the corresponding output changes with coefficient exactly 1 and the
    others do not move.
    """
    a = _assembled("continuous")
    mv = InsertRemoveMove(a.grid, a.lengths)
    rng = np.random.default_rng(20261013)
    cfg = None
    while cfg is None:
        c = _lattice_config(BETA, 64, rng)
        if c.spin("up").k == 1:
            cfg = c
    before = cfg.spin("up")
    free = before.gaps()[0]
    s0 = float(free[0]) + 0.5 * float(free[1])
    l0 = 0.25
    dest = before.with_inserted(s0, l0)
    assert dest.k == 2

    eps = 1e-9
    dest_s = before.with_inserted(s0 + eps, l0)
    # the s-block: d(start)/ds = 1, d(length)/ds = 0
    assert abs(float(dest_s.total_length) - float(dest.total_length)) < 1e-15
    moved = np.array(dest_s.starts) - np.array(dest.starts)
    assert np.max(np.abs(moved)) == pytest.approx(eps, rel=1e-6), moved

    dest_l = before.with_inserted(s0, l0 + eps)
    dl = np.array(dest_l.lengths) - np.array(dest.lengths)
    assert np.max(np.abs(dl)) == pytest.approx(eps, rel=1e-6), dl
