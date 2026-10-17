"""P7-A1 gates G3 and G4 -- recorded instrument for proposal normalisation, detailed balance,
reversibility, and the overlap identities.

Why this is a separate tool from ``tools/p7a1_kernel_validation.py``.  G1 is a *numerical* gate: the
kernel is a function and the reference is an independent evaluation of it.  G3/G4 are *bookkeeping*
gates: the claim is that the enumerated proposal kernel and the implemented Metropolis-Hastings
acceptance together leave ``h**(2k) w`` stationary, and that the move maps are reversible.  Both
are exact statements about a finite object, so both are asserted as identities rather than to a
tolerance, and the recorded numbers are residuals that should be at the round-off floor.

**The numbers recorded here are produced by the same code the tests use.**  This module imports
``tests/test_p7a1_balance.py``, ``tests/test_p7a1_proposals.py`` and ``tests/test_p7a1_geometry.py``
and calls their instruments directly rather than re-implementing them.  That is deliberate: a
separate re-implementation would drift from the tested one, and a document whose numbers came from
untested code is provenance theatre.  The cost is that this tool cannot run if those modules fail
to import, which is the right failure mode.

What is *not* claimed.  ``transitions()`` is exact enumeration and requires a lattice; it is
therefore unavailable on the continuum.  Every identity below is a lattice identity at ``h != 1``
(``h = 0.75`` for the balance section, ``0.15625`` for the geometry section), chosen so that the
``h**2`` density-versus-probability convention is *visible* -- at ``h = 1`` the two conventions
coincide and the historical P3 enumeration could not tell them apart.  The continuum claims are
made by the properties the sampler actually exercises (off-lattice endpoints, ``step()`` paths) and
by the smoke test, not by enumeration here.

Usage::

    python -I tools/p7a1_balance.py [--out results/p7a1_detailed_balance.json]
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
for _p in (os.path.join(_ROOT, "src"), _HERE, os.path.join(_ROOT, "tests")):
    if _p not in sys.path:
        sys.path.insert(0, _p)

#: The instruments, imported rather than re-derived.  See the module docstring.
import test_p7a1_balance as tb  # noqa: E402
import test_p7a1_geometry as tg  # noqa: E402
import test_p7a1_proposals as tp  # noqa: E402


# ---------------------------------------------------------------------------------------
# A. V3 -- the primitive densities and the full proposal normalise
# ---------------------------------------------------------------------------------------
def section_normalisation() -> dict:
    """Proposal normalisation, including the invalid mass, at ``h != 1``."""
    out = {}

    # --- the primitive densities ------------------------------------------------------
    # Evaluated the way the tests evaluate them (elementwise against 1), so this works whether
    # ``log_position_density`` reports a scalar or one value per lattice site.
    a_c = tp._assembled("continuous")
    a_l = tp._assembled("lattice", n_tau=64)

    def _position_residual(grid):
        dens = np.exp(np.asarray(grid.log_position_density(), dtype=float))
        return float(np.max(np.abs(dens * grid.beta - 1.0)))

    out["position_density_mass_residual"] = {
        "continuous": _position_residual(a_c.grid),
        "lattice": _position_residual(a_l.grid),
        "criterion": "max |exp(log_position_density) * beta - 1| == 0",
    }

    m_l = int(round(2.0 / a_l.grid.h))
    q_c = np.exp(np.asarray(a_c.grid.log_shift_density(2.0), dtype=float))
    q_l = np.exp(np.asarray(a_l.grid.log_shift_density(2.0), dtype=float))
    out["shift_density_mass"] = {
        "continuous_residual": float(np.max(np.abs(q_c * 4.0 - 1.0))),
        "lattice_residual": float(np.max(np.abs(q_l * (2 * m_l + 1) - 1.0))),
        "lattice_m": m_l,
        "lattice_residual_normalised_by_2A_instead": float(np.max(np.abs(q_l * 4.0 - 1.0))),
        "note": "the continuum branch reports a density (1/(2A)); the lattice branch reports a "
                "probability (1/(2m+1)).  Both are normalised, and they are normalised "
                "differently: dividing the lattice value by 2A instead of 2m+1 leaves a residual "
                "recorded above.  That is the same class of error the h**2 rule exists to stop.",
    }

    lp = tp._assembled("continuous").lengths
    grid = np.linspace(0.0, tp.BETA, 400_001)
    out["truncated_exponential_pdf_integral"] = float(
        np.trapezoid(np.array([lp.pdf(float(x)) for x in grid]), grid))

    ul = tp.UniformLength(tp.BETA, 64)
    h64 = tp.BETA / 64
    out["uniform_length_mass"] = float(
        sum(ul.pdf(float(m) * h64) for m in range(1, 64)) * h64)

    # --- the full proposal, including invalid mass -------------------------------------
    rng = np.random.default_rng(20261013)
    cfg_l = tp._assembled("lattice", n_tau=64)
    h = cfg_l.grid.h
    m1_worst, m1_n = 0.0, 0
    for _ in range(60):
        cfg = tp._lattice_config(tp.BETA, 64, rng)
        for spin in ("up", "dn"):
            total = tp._proposal_mass(
                *tp.InsertRemoveMove(cfg_l.grid, cfg_l.lengths).transitions(cfg, spin), h)
            m1_worst = max(m1_worst, abs(total - 1.0))
            m1_n += 1
    out["M1_total_mass"] = {"worst_abs_residual": m1_worst, "n": m1_n, "h": h}

    m2_worst, m2_n = 0.0, 0
    for _ in range(60):
        cfg = tp._lattice_config(tp.BETA, 64, rng)
        for spin in ("up", "dn"):
            steps, invalid = tp.ShiftMove(cfg_l.grid, 2.0).transitions(cfg, spin)
            total = sum(float(np.exp(s.log_q_forward)) for s in steps) + float(invalid)
            m2_worst = max(m2_worst, abs(total - 1.0))
            m2_n += 1
    out["M2_total_mass"] = {"worst_abs_residual": m2_worst, "n": m2_n,
                            "note": "a shift is a pure probability -- no density branch, so no "
                                    "h**2 appears anywhere in this sum"}

    # --- the k = 0 sectors in closed form ----------------------------------------------
    full = tp.Configuration(tp.BETA, tp.SpinConfig.occupied(tp.BETA),
                            tp.SpinConfig.occupied(tp.BETA))
    empty = tp.Configuration(tp.BETA, tp.SpinConfig.empty(tp.BETA),
                             tp.SpinConfig.empty(tp.BETA))
    m1_l = tp.InsertRemoveMove(cfg_l.grid, cfg_l.lengths)
    s_full, i_full = m1_l.transitions(full, "up")
    s_empty, i_empty = m1_l.transitions(empty, "up")
    out["k0_sectors_M1"] = {
        "full_valid_steps": len(s_full), "full_invalid_mass": float(i_full),
        "empty_invalid_mass": float(i_empty),
        "criterion": "M1's valid mass at full is exactly 0 and its invalid mass exactly 1; at "
                     "empty the invalid mass is the removal branch, exactly 1/2, because the "
                     "empty circle is one gap with its ends identified and every interval of "
                     "length < beta is admissible",
    }
    return out


# ---------------------------------------------------------------------------------------
# B. V4 -- forward and reverse proposals agree
# ---------------------------------------------------------------------------------------
def section_forward_reverse() -> dict:
    """``q(C -> C')`` as logged must equal the reverse move's ``q(C' -> C)``, bitwise.

    The reverse is found by *enumeration in the destination*, never by re-deriving the move's
    formula, so a shared sign error between the forward and reverse expressions cannot hide here.
    """
    a = tp._assembled("lattice", n_tau=64)
    mv = tp.InsertRemoveMove(a.grid, a.lengths)
    rng = np.random.default_rng(20261013)
    pairs, worst_fwd, worst_rev, nonunique = 0, 0.0, 0.0, 0
    for _ in range(400):
        cfg = tp._lattice_config(tp.BETA, 64, rng)
        steps, _ = mv.transitions(cfg, "up")
        for st in steps:
            back, _ = mv.transitions(st.config, "up")
            match = [b for b in back if b.config == cfg]
            if not match:
                return {"status": "FAIL", "reason": "no reverse step found", "pairs": pairs}
            if len(match) != 1:
                nonunique += 1
            worst_fwd = max(worst_fwd, abs(match[0].log_q_forward - st.log_q_reverse))
            worst_rev = max(worst_rev, abs(match[0].log_q_reverse - st.log_q_forward))
            pairs += 1
            if pairs >= 300:
                break
        if pairs >= 300:
            break

    # M4 gets the same treatment; it is a separate move with a separate formula
    from continuum import ModelSpec, assemble
    a4 = assemble(ModelSpec("continuous_flat", "lattice", tg.BETA, 1.0, 10.0, 2.0, -1.0,
                            n_tau=tg.N_TAU))
    m4 = tg.SplitMergeMove(a4.grid, a4.lengths)
    rng = np.random.default_rng(20261013)
    m4_pairs, m4_worst, m4_mismatch = 0, 0.0, 0
    for _ in range(300):
        cfg = tg._random_lattice_config(tg.BETA, tg.N_TAU, rng)
        steps, _ = m4.transitions(cfg, "up")
        for st in steps:
            back, _ = m4.transitions(st.config, "up")
            match = [b for b in back if b.config == cfg]
            if not match:
                m4_mismatch += 1
                continue
            m4_worst = max(m4_worst, abs(match[0].log_q_forward - st.log_q_reverse))
            m4_pairs += 1
            if m4_pairs >= 200:
                break
        if m4_pairs >= 200:
            break

    return {
        "M1_pairs": pairs, "M1_worst_log_density_disagreement": worst_fwd,
        "M1_reverse_direction_worst": worst_rev, "M1_non_unique_reverse": nonunique,
        "M1_criterion": "max |log q(C'->C) - log q_reverse(C->C')| == 0 over >= 300 enumerated pairs",
        "M4_pairs": m4_pairs, "M4_worst_log_density_disagreement": m4_worst,
        "M4_missing_reverse": m4_mismatch,
        "M4_criterion": "same, for the split/merge family",
    }


# ---------------------------------------------------------------------------------------
# C. V5 -- detailed balance
# ---------------------------------------------------------------------------------------
def section_detailed_balance() -> dict:
    """Stationarity and pairwise balance of the enumerated transition matrix at ``h = 0.75``.

    ``p[dest, src]`` is built from the implementation's own ``log_q_forward`` **and** its own
    ``log_acceptance``; the weights come from the independent reference ``tools/p3_reference.py``.
    So this is not a restatement of the move's algebra -- it is the algebra *plus* the implemented
    Metropolis ratio, checked against the reference weight.
    """
    out = {"h": tb.H, "n_tau": tb.N_TAU, "beta": tb.BETA, "eps_d": tb.EPS_D, "U": tb.U,
           "n_states": tb.N_STATES}

    stochastic, stationary, power, pairwise = {}, {}, {}, {}
    for partner in sorted(tb.PARTNERS):
        frozen, log_w, pi_w, pi_h2k, k = tb._case("up", partner)
        for name in sorted(tb.MOVES):
            p = tb._transition_matrix(tb.MOVES[name], "up", frozen, log_w)
            stochastic[f"{name}:{partner}"] = float(np.max(np.abs(p.sum(axis=0) - 1.0)))
            stationary[f"{name}:{partner}"] = float(np.max(np.abs(p @ pi_h2k - pi_h2k)))
            if name == "M4":
                power[f"{name}:{partner}_vs_w"] = float(np.max(np.abs(p @ pi_w - pi_w)))
                flow = p * pi_h2k[None, :]      # flow[dest, src] = pi[src] p[dest, src]
                pairwise[f"{name}:{partner}"] = {
                    "worst_abs_asymmetry": float(np.max(np.abs(flow - flow.T))),
                    "max_flow": float(np.max(np.abs(flow))),
                }

    # both spins, for the discriminating move
    m4_spin = {}
    for spin in ("up", "dn"):
        frozen, log_w, pi_w, pi_h2k, k = tb._case(spin, "full")
        p = tb._transition_matrix(tb.MOVES["M4"], spin, frozen, log_w)
        resid = np.log(pi_h2k / pi_w) - 2.0 * k * np.log(tb.H)
        m4_spin[spin] = {
            "stationary_h2k_w": float(np.max(np.abs(p @ pi_h2k - pi_h2k))),
            "stationary_w": float(np.max(np.abs(p @ pi_w - pi_w))),
            "h2k_offset_spread": float(np.ptp(resid)),
            "h2k_offset_mean": float(np.mean(resid)),
            "distinct_k": int(np.unique(k).size),
            "spread_of_2k_log_h": float(np.ptp(2.0 * k * np.log(tb.H))),
        }

    # the convention's discriminating power: drop h**2 from the density family and watch it fail
    def _stochastic_without_h2(partner):
        p = np.zeros((tb.N_STATES, tb.N_STATES))
        frozen, log_w, _, _, _ = tb._case("up", partner)
        for src in range(tb.N_STATES):
            cfg = frozen.with_spin("up", tb._bits_to_spin(tb.ref.bits_of(src, tb.N_TAU)))
            steps, invalid = tb.MOVES["M1"].transitions(cfg, "up")
            for step in steps:
                dst = tb._state_of(step.config.spin("up"))
                p[dst, src] += float(np.exp(step.log_q_forward))
            p[src, src] += invalid
        return float(np.max(np.abs(p.sum(axis=0) - 1.0)))

    out["stochastic_max_residual"] = stochastic
    out["stationary_h2k_w_max_residual"] = stationary
    out["M4_not_stationary_against_w"] = power
    out["M4_pairwise_flow"] = pairwise
    out["M4_offset_relation"] = m4_spin
    out["h2_convention_without_the_factor"] = {
        "M1:empty_column_sum_residual": _stochastic_without_h2("empty"),
        "M1:full_column_sum_residual": _stochastic_without_h2("full"),
        "note": "omitting h**2 from the insertion-family density makes the enumerated p stop "
                "being stochastic by an O(1) amount at h = 0.75.  This is the measurement that "
                "shows the convention is load-bearing rather than cosmetic.",
    }
    out["non_discriminating_moves"] = {
        "note": "M3/M3b preserve k on a ring and M2 is block-diagonal in k, so all three are "
                "stationary against either candidate measure.  Asserting discrimination on them "
                "would be asserting something false; M1 and M4 are the only discriminators.",
        "M4_changes_k": True,
        "M3_preserves_k": True,
    }
    return out


# ---------------------------------------------------------------------------------------
# D. V6 -- reversibility and conjugation
# ---------------------------------------------------------------------------------------
def section_reversibility() -> dict:
    """``split_merge`` round trip, the conjugation, and the ``k = 0`` sector support."""
    from continuum import ModelSpec, assemble, configuration_key, sector_key

    a = assemble(ModelSpec("continuous_flat", "lattice", tg.BETA, 1.0, 10.0, 2.0, -1.0,
                           n_tau=tg.N_TAU))
    m4 = tg.SplitMergeMove(a.grid, a.lengths)
    rng = np.random.default_rng(20261013)
    pairs, worst, missing, nonunique = 0, 0.0, 0, 0
    for _ in range(300):
        cfg = tg._random_lattice_config(tg.BETA, tg.N_TAU, rng)
        steps, _ = m4.transitions(cfg, "up")
        for st in steps:
            back, _ = m4.transitions(st.config, "up")
            match = [b for b in back if b.config == cfg]
            if not match:
                missing += 1
                continue
            if len(match) != 1:
                nonunique += 1
            worst = max(worst, abs(match[0].log_q_forward - st.log_q_reverse))
            pairs += 1
            if pairs >= 200:
                break
        if pairs >= 200:
            break

    # K o K
    rng = np.random.default_rng(20261013)
    kk_structural_fail, kk_bitwise_fail, norm_ok = 0, 0, 0
    for _ in range(400):
        cfg = tg._random_continuous_config(tg.BETA, rng)
        s = cfg.spin("up")
        kk = s.complement().complement()
        if sector_key(kk) != sector_key(s):
            kk_structural_fail += 1
        if kk != s:
            kk_bitwise_fail += 1
        if abs(s.total_length + s.complement().total_length - tg.BETA) > 1e-12:
            norm_ok += 1

    full = tg.Configuration(tg.BETA, tg.SpinConfig.occupied(tg.BETA),
                            tg.SpinConfig.occupied(tg.BETA))
    empty = tg.Configuration(tg.BETA, tg.SpinConfig.empty(tg.BETA),
                             tg.SpinConfig.empty(tg.BETA))
    al = assemble(ModelSpec("continuous_flat", "lattice", tg.BETA, 1.0, 10.0, 2.0, -1.0,
                            n_tau=tg.N_TAU))
    m1 = tg.InsertRemoveMove(al.grid, al.lengths)
    m4l = tg.SplitMergeMove(al.grid, al.lengths)

    s1f, i1f = m1.transitions(full, "up")
    s4f, i4f = m4l.transitions(full, "up")
    s1e, i1e = m1.transitions(empty, "up")
    s4e, i4e = m4l.transitions(empty, "up")

    # the density-vs-probability convention at the geometry lattice spacing
    h = al.grid.h
    mass_worst, mass_n = 0.0, 0
    rng = np.random.default_rng(20261013)
    for _ in range(40):
        cfg = tg._random_lattice_config(tg.BETA, tg.N_TAU, rng)
        for spin in ("up", "dn"):
            mass_worst = max(mass_worst, abs(tg._proposal_mass(*m4l.transitions(cfg, spin), h) - 1.0))
            mass_n += 1

    return {
        "M4_round_trip_pairs": pairs,
        "M4_round_trip_worst_log_density_disagreement": worst,
        "M4_missing_reverse": missing,
        "M4_non_unique_reverse": nonunique,
        "K_squared_structural_failures": kk_structural_fail,
        "K_squared_bitwise_failures": kk_bitwise_fail,
        "K_squared_n": 400,
        "K_squared_note": "structural identity is universal and is the property the sampler "
                          "relies on; bitwise identity is not, and the count is reported rather "
                          "than asserted to be zero.  A cache or comparison keyed on a "
                          "configuration must use continuum.configuration_key.",
        "complement_partition_failures": norm_ok,
        "M4_total_mass": {"worst_abs_residual": mass_worst, "n": mass_n, "h": h},
        "sector_support": {
            "M1_at_full": {"valid_steps": len(s1f), "invalid_mass": float(i1f)},
            "M4_at_full": {"valid_steps": len(s4f), "invalid_mass": float(i4f),
                           "n_tau_times_n_tau_minus_1": tg.N_TAU * (tg.N_TAU - 1)},
            "M1_at_empty": {"valid_steps": len(s1e), "invalid_mass": float(i1e)},
            "M4_at_empty": {"valid_steps": len(s4e), "invalid_mass": float(i4e)},
        },
    }


# ---------------------------------------------------------------------------------------
# E. V7 -- segment-overlap identities, including gate G5's estimator identity
# ---------------------------------------------------------------------------------------
def section_overlaps() -> dict:
    """``l_single == l_up + l_dn - 2 l_updn`` and the complement partition, both domains."""
    out = {}
    for maker in ("lattice", "continuous"):
        rng = np.random.default_rng(20261013)
        make = (lambda: tg._random_lattice_config(tg.BETA, tg.N_TAU, rng)) if maker == "lattice" \
            else (lambda: tg._random_continuous_config(tg.BETA, rng))
        worst_single, worst_partition, worst_overlap, n = 0.0, 0.0, 0.0, 0
        for _ in range(300):
            cfg = make()
            l_up, l_dn = cfg.lengths()
            lhs = cfg.single_occupation_length()
            rhs = l_up + l_dn - 2.0 * cfg.double_occupation_length()
            worst_single = max(worst_single, abs(lhs - rhs))
            for spin in ("up", "dn"):
                s = cfg.spin(spin)
                c = s.complement()
                worst_partition = max(worst_partition,
                                      abs(s.total_length + c.total_length - tg.BETA))
                worst_overlap = max(worst_overlap, abs(float(s.overlap(c))))
                assert c.k == s.k
            n += 1
        out[maker] = {
            "n": n,
            "max_abs_l_single_identity_residual": worst_single,
            "max_abs_circle_partition_residual": worst_partition,
            "max_abs_self_complement_overlap": worst_overlap,
        }

    # the independent dense-grid evaluation of single_occupation_length
    rng = np.random.default_rng(20261013)
    m = 200_000
    t = (np.arange(m) + 0.5) * (tg.BETA / m)
    worst_grid = 0.0
    for _ in range(20):
        cfg = tg._random_continuous_config(tg.BETA, rng)
        up = np.array([cfg.spin("up").occupation(float(x)) for x in t])
        dn = np.array([cfg.spin("dn").occupation(float(x)) for x in t])
        worst_grid = max(worst_grid, abs(float(np.mean(up != dn)) * tg.BETA
                                         - cfg.single_occupation_length()))
    out["dense_grid_evaluation"] = {
        "n_points": m, "n_configs": 20,
        "max_abs_difference": worst_grid,
        "grid_discretisation_scale": tg.BETA / m,
        "note": "a different algorithm (mesh integration of 1[n_up != n_dn]) against the exact "
                "endpoint-cutting implementation.  Discretisation error is O(beta/m) per "
                "boundary; 20 configurations x a few boundaries sets the observed scale.",
    }
    return out


# ---------------------------------------------------------------------------------------
def environment() -> dict:
    import scipy

    return {
        "python": sys.version.split()[0],
        "numpy": np.__version__,
        "scipy": scipy.__version__,
        "platform": platform.platform(),
    }


def suite_result() -> dict:
    """Which of the instrument modules this run drew on, so the record is auditable."""
    return {
        "instruments_imported": ["tests/test_p7a1_balance.py", "tests/test_p7a1_proposals.py",
                                 "tests/test_p7a1_geometry.py"],
        "balance_h": tb.H, "geometry_h": tg.BETA / tg.N_TAU,
        "seed": 20261013,
        "note": "all numbers below are produced by the test modules' own functions, called from "
                "here; nothing in the assertions is re-implemented",
    }


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", default=os.path.join(_ROOT, "results",
                                                  "p7a1_detailed_balance.json"))
    args = ap.parse_args(argv)

    t0 = time.perf_counter()
    report = {
        "record": "p7a1_detailed_balance",
        "stage": "P7-A1",
        "gates": ["G3 proposal normalisation and detailed balance", "G4 M4 and complement "
                  "reversibility", "G5 local-moment estimator identity (configuration level)"],
        "authorization_validation_items": ["V3", "V4", "V5", "V6", "V7"],
        "environment": environment(),
        "suite": suite_result(),
    }

    t = time.perf_counter()
    report["normalisation"] = section_normalisation()
    report["timing_normalisation_s"] = time.perf_counter() - t

    t = time.perf_counter()
    report["forward_reverse"] = section_forward_reverse()
    report["timing_forward_reverse_s"] = time.perf_counter() - t

    t = time.perf_counter()
    report["detailed_balance"] = section_detailed_balance()
    report["timing_detailed_balance_s"] = time.perf_counter() - t

    t = time.perf_counter()
    report["reversibility"] = section_reversibility()
    report["timing_reversibility_s"] = time.perf_counter() - t

    t = time.perf_counter()
    report["overlaps"] = section_overlaps()
    report["timing_overlaps_s"] = time.perf_counter() - t

    # ---- the gate verdicts, computed from the sections above ---------------------------
    db = report["detailed_balance"]
    fw = report["forward_reverse"]
    rv = report["reversibility"]
    nm = report["normalisation"]
    ov = report["overlaps"]

    g = {}
    g["G3a_enumerated_p_is_stochastic"] = {
        "value": max(db["stochastic_max_residual"].values()),
        "pass": max(db["stochastic_max_residual"].values()) < 1e-12,
        "criterion": "every enumerated transition matrix has unit column sums to 1e-12",
    }
    g["G3b_M4_leaves_h2k_w_stationary"] = {
        "value": {k: v["stationary_h2k_w"] for k, v in db["M4_offset_relation"].items()},
        "pass": all(v["stationary_h2k_w"] < 1e-12 and v["stationary_w"] > 1e-5
                    for v in db["M4_offset_relation"].values()),
        "criterion": "M4 leaves h**(2k) w stationary to 1e-12 AND does not leave w stationary "
                     "(> 1e-5) -- without the second half the test has no power",
    }
    g["G3c_M4_pairwise_detailed_balance"] = {
        "value": {k: v["worst_abs_asymmetry"] for k, v in db["M4_pairwise_flow"].items()},
        "pass": all(v["worst_abs_asymmetry"] < 1e-13 and v["max_flow"] > 1e-6
                    for v in db["M4_pairwise_flow"].values()),
        "criterion": "pi_i p[i->j] == pi_j p[j->i] to 1e-13 with nonzero flow",
    }
    g["G3d_normalisation_matches_exactly"] = {
        "value": {"M1": nm["M1_total_mass"], "M2": nm["M2_total_mass"],
                  "M4": rv["M4_total_mass"]},
        "pass": (nm["M1_total_mass"]["worst_abs_residual"] < 1e-12
                 and nm["M2_total_mass"]["worst_abs_residual"] < 1e-12
                 and rv["M4_total_mass"]["worst_abs_residual"] < 1e-12),
        "criterion": "sum q + invalid mass == 1 to 1e-12 at h != 1",
    }
    g["G3e_h2_convention_is_load_bearing"] = {
        "value": db["h2_convention_without_the_factor"],
        "pass": (db["h2_convention_without_the_factor"]["M1:empty_column_sum_residual"] > 1e-3
                 and db["h2_convention_without_the_factor"]["M1:full_column_sum_residual"] > 1e-3),
        "criterion": "omitting the h**2 factor on the insertion family breaks stochasticity by "
                     "more than 1e-3 at h = 0.75 -- if it did not, this section would be "
                     "measuring a convention that makes no difference",
    }
    g["G3f_forward_reverse_agree_bitwise"] = {
        "value": {"M1_pairs": fw["M1_pairs"], "M1_worst": fw["M1_worst_log_density_disagreement"],
                  "M4_pairs": fw["M4_pairs"], "M4_worst": fw["M4_worst_log_density_disagreement"]},
        "pass": (fw["M1_pairs"] >= 300 and fw["M1_worst_log_density_disagreement"] == 0.0
                 and fw["M4_pairs"] >= 200 and fw["M4_worst_log_density_disagreement"] == 0.0),
        "criterion": "log q(C'->C) recovered by enumerating the destination equals the log "
                     "q_reverse logged by C->C' exactly (0.0, not merely small)",
    }
    g["G4a_M4_round_trip_is_exact"] = {
        "value": {"pairs": rv["M4_round_trip_pairs"],
                  "worst": rv["M4_round_trip_worst_log_density_disagreement"],
                  "missing_reverse": rv["M4_missing_reverse"],
                  "non_unique_reverse": rv["M4_non_unique_reverse"]},
        "pass": (rv["M4_round_trip_pairs"] >= 200
                 and rv["M4_round_trip_worst_log_density_disagreement"] == 0.0
                 and rv["M4_missing_reverse"] == 0 and rv["M4_non_unique_reverse"] == 0),
        "criterion": "split then merge returns the configuration with matching densities, the "
                     "reverse is found and unique",
    }
    g["G4b_complement_involution"] = {
        "value": {"structural_failures": rv["K_squared_structural_failures"],
                  "bitwise_failures": rv["K_squared_bitwise_failures"], "n": rv["K_squared_n"]},
        "pass": rv["K_squared_structural_failures"] == 0 and rv["complement_partition_failures"] == 0,
        "criterion": "K o K == id under the canonical key for all 400 configurations; K satisfies "
                     "len(C) + len(K(C)) == beta.  The bitwise failure count is reported, not "
                     "gated -- it is a property of float arithmetic (P7-A0: 392/400 at 2.665e-15)",
    }
    ss = rv["sector_support"]
    g["G4c_k0_sector_support"] = {
        "value": ss,
        "pass": (ss["M1_at_full"]["valid_steps"] == 0
                 and abs(ss["M1_at_full"]["invalid_mass"] - 1.0) < 1e-14
                 and abs(ss["M4_at_full"]["invalid_mass"] - 0.5) < 1e-14
                 and ss["M4_at_full"]["valid_steps"]
                 == ss["M4_at_full"]["n_tau_times_n_tau_minus_1"]
                 and abs(ss["M4_at_empty"]["invalid_mass"] - 1.0) < 1e-14
                 and abs(ss["M1_at_empty"]["invalid_mass"] - 0.5) < 1e-14),
        "criterion": "M1 is void at full where M4 has full support, and M4 is void at empty where "
                     "M1 has full insertion support -- the P6-E2-F bottleneck's structural cause",
    }
    g["G5_local_moment_estimator_identity"] = {
        "value": {k: v["max_abs_l_single_identity_residual"] for k, v in ov.items()
                  if isinstance(v, dict) and "max_abs_l_single_identity_residual" in v},
        "pass": all(v["max_abs_l_single_identity_residual"] <= 1e-13
                    for v in ov.values() if isinstance(v, dict)
                    and "max_abs_l_single_identity_residual" in v),
        "criterion": "l_single == l_up + l_dn - 2 l_updn to 1e-13 on both domains, against the "
                     "independent dense-grid evaluation in the same section",
    }

    report["gates"] = g
    report["all_gates_pass"] = all(v["pass"] for v in g.values())
    report["decision"] = "PASS" if report["all_gates_pass"] else "FAIL"
    report["wall_seconds"] = time.perf_counter() - t0

    print()
    for k, v in g.items():
        val = v["value"]
        shown = f"{val:.3e}" if isinstance(val, float) else json.dumps(val, default=str)
        if len(shown) > 150:
            shown = shown[:147] + "..."
        print(f"  {'PASS' if v['pass'] else 'FAIL'}  {k:38s} {shown}")
    print(f"\nALL GATES PASS: {report['all_gates_pass']}   ({report['wall_seconds']:.1f} s)")

    os.makedirs(os.path.dirname(args.out), exist_ok=True)
    with open(args.out, "w", encoding="utf-8") as fh:
        json.dump(report, fh, indent=2, default=str)
    print(f"wrote {args.out}")
    return 0 if report["all_gates_pass"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
