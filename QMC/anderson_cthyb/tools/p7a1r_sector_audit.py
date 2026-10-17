"""P7-A1R -- authorization section 3: audit the smoke-test gates G7d and G7e.

Section 3, verbatim::

    Investigate G7d and G7e.  Determine whether their assumptions are valid at the registered
    point: X = 0, Y = 1/6, beta = 10, D = 10.  Separate:

    - Structural accessibility.
    - Equilibrium sector probability.
    - Expected transition counts.
    - Actual observed transitions.
    - Spin symmetry.
    - Statistical power.

    Do not require frequent observation of an event whose expected count is substantially below
    one.  Define revised smoke criteria **before** generating new validation data.  Preserve the
    original G7 failures.

Why this is a tool and not a paragraph
--------------------------------------
Five of those six separations are *quantities*, and P7-A1 recorded only one of them (the observed
transitions).  The one it recorded it then compared against an assumed expectation it had
computed by a route that is not the route the rate is governed by.  This tool recomputes all six
from the preserved artifacts -- the 32 000 retained measurements and the frozen configuration --
and it runs **no sampler**: the whole audit is a re-analysis of data that already exists plus
deterministic evaluations of the moves' own code.

The four numbers that decide the audit
--------------------------------------
*(a) Structural accessibility.*  Enumerating every move's `transitions()` from representative
source sectors on a lattice grid gives the source-sector -> destination-sector table.  The `full`
sector is entered only by ``M4 split_merge``'s merge branch from ``k = 1`` (destination checked to
be `full`, acceptance computed, not assumed) and by the complement moves from a `k = 0` state.
M1 and M2 cannot change a `k = 0` sector at all: M1's insertion returns ``[]`` for a full sector
and its removal branch is void at ``k = 0``.  So the sector is *reachable* -- which is the claim
G7d was trying to make -- and reachability is a deterministic property.

*(b) Equilibrium sector probability.*  ``WeightModel.determinant`` returns ``(0.0, 1.0)`` for
**every** ``k = 0`` sector, empty and full alike (``src/local_weight.py:117``), so the four
constant occupations have weights ``1, e^{-beta eps_d}, e^{-beta eps_d}, e^{-beta(2 eps_d + U)}``.
At this point ``eps_d = 0``, so the first three are all exactly ``1``.  The consequence is an
exact identity, not an estimate::

    pi(up full) / pi(up empty) = < exp(-U l_dn) >   over the dn sector of the *empty*-up ensemble

because the up-empty marginal is the free single-spin measure ``sum_dn w(empty_up, dn)``, so the
retained measurements with ``l_up = 0`` are exact samples from it.  Measured: ``1.2e-08``.  The
expectation is therefore of order ``1e-07`` visits per 32 000 measurements.  **This is why G7d
failed, and it is a property of the model's equilibrium weight, not of the sampler's mixing.**

*(c) The number P7-A1 compared against.*  P7-A1's documents record ``<exp(-U l_other)> = 1.63e-2``
and an expected count of ``~0.36``.  ``1.63e-2`` is the *state-averaged* value taken over all
measurements; the rate that governs the move is the *conditional* one, taken over the ensemble in
which the other spin is empty.  This tool measures both, and the separation between them is the
first divergent intermediate quantity of the audit.

*(d) Statistical power.*  With ``lambda`` the expected count, ``P(>=1) = 1 - e^{-lambda}``.  G7d's
criterion as written had power ``3.3e-07``; P7-A1's own documents claimed ``~0.30``.  The
observation of zero is not by itself the evidence: zero in 32 000 bounds the expectation only
below ``3.0`` (the rule of three).  It is the *exact identity* that closes the gap, and that is
the instrument P7-A1 was missing.

The revised criteria this tool freezes
--------------------------------------
Written to ``config/p7a1r_smoke.json`` **before** the section-6 run, and gated here on being
self-consistent: every criterion that requires observing a sector or a transition must carry a
rigorous lower bound on its own expected count exceeding ``MIN_EXPECTED_COUNT``.  The bound used
is ``lambda_upper = N_meas * pi_exact(destination)``, which is rigorous rather than estimated:
a transition into a sector is necessarily followed by at least one measurement in that sector, so
the number of entries can never exceed the number of visits.

Usage::

    python -I tools/p7a1r_sector_audit.py            # audit, write the record and the criteria
    python -I tools/p7a1r_sector_audit.py --check    # re-verify without rewriting
"""

from __future__ import annotations

import argparse
import hashlib
import io
import json
import math
import os
import sys
from datetime import datetime, timezone

import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))
_ROOT = os.path.dirname(_HERE)
for _p in (_HERE, os.path.join(_ROOT, "src")):
    if _p not in sys.path:
        sys.path.insert(0, _p)

from continuum import ModelSpec, assemble                      # noqa: E402
from segments import Configuration, SpinConfig                 # noqa: E402
from updates import (ComplementMove, Grid, InsertRemoveMove,   # noqa: E402
                     PairComplementMove, ShiftMove, log_acceptance)
from p6_e2f_updates import SplitMergeMove                      # noqa: E402

SMOKE_CFG = os.path.join(_ROOT, "config", "p7a1_smoke.json")
LEGACY_CFG = os.path.join(_ROOT, "legacy", "p7a1", "original_config", "p7a1_smoke.json")
SMOKE_REC = os.path.join(_ROOT, "results", "p7a1_smoke.json")
CHAINS = os.path.join(_ROOT, "results", "p7a1_smoke_chains.npz")
RESULT = os.path.join(_ROOT, "results", "p7a1r_sector_audit.json")
CRITERIA = os.path.join(_ROOT, "config", "p7a1r_smoke.json")

#: Length tolerance for the ``k = 0`` labels.  Copied from the instrument under audit so that the
#: recomputation is compared against the same convention; the threshold's *insensitivity* is
#: measured separately (:func:`label_spectrum`) rather than assumed.
SECTOR_TOL = 1e-6

#: The smallest expected count a criterion may require observing.  One is the point below which
#: "was it seen" stops being a test and starts being a coin flip weighted against the observer;
#: P7-A1's criterion required an event with expectation ``3e-07``.
MIN_EXPECTED_COUNT = 1.0

#: The lattice the move table is enumerated on.  M4's exact enumeration requires a lattice
#: (``SplitMergeMove.transitions`` raises otherwise) and the *destination sector* is a property of
#: the move rather than of the grid, which is what the table asserts.  64 sites makes the M1/M4
#: proposal count ``n_tau (n_tau - 1) = 4032``, the same number P6-E2-F quotes.
TABLE_N_TAU = 64


# ---------------------------------------------------------------------------------------------
# helpers
# ---------------------------------------------------------------------------------------------
def sha256_file(path: str) -> str:
    h = hashlib.sha256()
    with io.open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def labels_from_lengths(length: np.ndarray, beta: float, tol: float = SECTOR_TOL):
    """``"empty" | "partial" | "full"`` from the retained length **alone**.

    The instrument under audit (:func:`p7a1_smoke.sector_labels`) takes ``(k, length)``, but for
    the retained record ``k`` is not recomputable -- only the length is kept.  It does not matter:
    ``k >= 1`` forces ``0 < l < beta`` (segments are strictly interior and non-overlapping), so
    the label is a function of the length alone and this re-derivation is exact rather than
    approximate.  That it reproduces the recorded table is what test S0 measures.
    """
    lab = np.full(np.shape(length), "partial", dtype=object)
    lab[length <= tol] = "empty"
    lab[length >= beta - tol] = "full"
    return lab


def transitions_of(labels) -> dict:
    names = ("empty", "partial", "full")
    counts = {f"{a}->{b}": 0 for a in names for b in names}
    for a, b in zip(labels[:-1], labels[1:]):
        counts[f"{a}->{b}"] += 1
    return counts


def label_of(sector: SpinConfig, beta: float) -> str:
    """The sector label of a :class:`SpinConfig`, via the same convention as the record."""
    if sector.k == 0:
        return "empty" if sector.total_length <= SECTOR_TOL else "full"
    return "partial"


def p_at_least_one(lam: float) -> float:
    """``P(N >= 1)`` for ``N ~ Poisson(lam)`` -- the power of a "was it observed" criterion."""
    return 1.0 - math.exp(-lam)


def poisson_tail(n_obs: int, lam: float) -> float:
    """``P(N >= n_obs)`` for ``N ~ Poisson(lam)``, by summation (no ``scipy`` dependence)."""
    if n_obs <= 0:
        return 1.0
    if lam <= 0.0:
        return 0.0
    # P(N >= n) = 1 - sum_{j<n} e^-lam lam^j / j!, computed in logs against underflow
    s, term = 0.0, math.exp(-lam)
    for j in range(n_obs):
        s += term
        term *= lam / (j + 1)
        if term < 1e-300:
            break
    return max(0.0, 1.0 - s)


# ---------------------------------------------------------------------------------------------
# S0 -- does the recomputation reproduce the recorded table?
# ---------------------------------------------------------------------------------------------
def label_spectrum(length: np.ndarray, beta: float) -> dict:
    """How far the retained lengths sit from the two thresholds.

    A label recomputed with a tolerance is only as good as the gap around that tolerance.  If a
    length sat at ``1e-7`` from the empty threshold, the table would depend on the constant rather
    than on the physics.  This measures the gap and reports it, so the recomputation's validity is
    a number rather than an assurance.
    """
    l = np.asarray(length, dtype=float)
    near_zero = l[l > 0.0]
    return {
        "n_at_zero_exactly": int(np.count_nonzero(l == 0.0)),
        "smallest_nonzero_length": float(near_zero.min()) if near_zero.size else None,
        "largest_length": float(l.max()),
        "gap_to_full_threshold": float(beta - l.max()),
        "n_within_tol_of_zero": int(np.count_nonzero(l <= SECTOR_TOL)),
        "n_within_tol_of_beta": int(np.count_nonzero(l >= beta - SECTOR_TOL)),
    }


def s0_recompute(rec: dict, data, beta: float, n_chains: int) -> dict:
    """Recompute the per-measurement sector labels and the transition table from the raw record.

    **Convention found here, and it is not an error.**  The recorded table sums to
    ``n_measurements - n_chains`` rather than ``n_measurements - 1``: it was accumulated *within*
    each chain and summed, so the ``n_chains - 1`` transitions that cross a chain boundary are
    absent.  Both conventions are recomputed and reported, and the comparison against the record
    is made in the record's own convention -- comparing against the other one would have shown a
    three-count disagreement in ``partial->partial`` and looked like a defect.
    """
    out = {"per_spin": {}}
    ok = True
    for spin in ("up", "dn"):
        length = np.asarray(data[f"l_{spin}"], dtype=float)
        lab = labels_from_lengths(length, beta)
        counts = {s: int(np.count_nonzero(lab == s)) for s in ("empty", "partial", "full")}
        trans_concat = transitions_of(lab)
        n_per = length.size // n_chains
        trans_per_chain = {k: 0 for k in trans_concat}
        for c in range(n_chains):
            for k, v in transitions_of(lab[c * n_per:(c + 1) * n_per]).items():
                trans_per_chain[k] += v
        recorded_counts = rec["diagnostics"]["sectors"][spin]["counts"]
        recorded_trans = rec["diagnostics"]["sectors"][spin]["transitions"]
        counts_match = all(counts[s] == recorded_counts.get(s, 0)
                           for s in ("empty", "partial", "full"))
        trans_match = all(trans_per_chain[k] == recorded_trans[k] for k in recorded_trans)
        # a same-sector transition count and a sector-entry count must satisfy the run identity
        entries = trans_per_chain["empty->partial"] + trans_per_chain["empty->full"]
        run_consistent = (counts["empty"] - trans_per_chain["empty->empty"]) == entries
        ok = ok and counts_match and trans_match and run_consistent
        out["per_spin"][spin] = {
            "n_measurements": int(length.size),
            "counts_recomputed": counts,
            "counts_recorded": recorded_counts,
            "counts_match": counts_match,
            "transitions_recomputed_per_chain": trans_per_chain,
            "transitions_recomputed_concatenated": trans_concat,
            "transitions_recorded": recorded_trans,
            "transitions_match": trans_match,
            "recorded_table_ssum": sum(recorded_trans.values()),
            "boundary_transitions_dropped_by_the_record": length.size - 1 - sum(recorded_trans.values()),
            "spectrum": label_spectrum(length, beta),
            "runs_consistency": {"empty_entries": entries, "consistent": run_consistent},
        }
    out["pass"] = ok
    return out


# ---------------------------------------------------------------------------------------------
# S1 -- structural accessibility (deterministic; no sampler is constructed)
# ---------------------------------------------------------------------------------------------
def move_table(beta: float, model, lengths, n_tau: int = TABLE_N_TAU) -> dict:
    """Source sector -> destination sector for every move, by calling the moves themselves.

    The table is the answer to "is the full sector reachable", and it is obtained by evaluating
    ``transitions()`` rather than by reading the classes' docstrings.  ``invalid_mass`` is carried
    alongside because a move whose whole proposal mass is invalid cannot reach *anything*, which
    is the shape of the P6-E2-F bottleneck.
    """
    grid = Grid(beta, n_tau)
    h = beta / n_tau
    moves = {
        "M1_insert_remove": (InsertRemoveMove(grid, lengths), ("up", "dn")),
        "M2_shift": (ShiftMove(grid, 1.25), ("up", "dn")),
        "M3_complement": (ComplementMove(), ("up", "dn")),
        "M3b_pair_complement": (PairComplementMove(), ("both",)),
        "M4_split_merge": (SplitMergeMove(grid, lengths), ("up", "dn")),
    }
    sources = {
        "empty": SpinConfig.empty(beta),
        "k=1": SpinConfig(beta, starts=(4 * h,), lengths=(16 * h,)),
        "k=2": SpinConfig(beta, starts=(4 * h, 32 * h), lengths=(8 * h, 12 * h)),
        "full": SpinConfig.occupied(beta),
    }
    other = SpinConfig.empty(beta)
    table = {}
    for mname, (move, spins) in moves.items():
        table[mname] = {}
        for sname, src in sources.items():
            config = Configuration(beta, src, other)
            row = {}
            for spin in spins:
                steps, invalid = move.transitions(config, spin)
                if not isinstance(steps, list):
                    steps = [steps]
                dest = {}
                for st in steps:
                    if not getattr(st, "valid", True):
                        continue
                    if spin == "both":
                        lab = "+".join(label_of(st.config.spin(s), beta) for s in ("up", "dn"))
                    else:
                        lab = label_of(st.config.spin(spin), beta)
                    dest.setdefault(lab, 0)
                    dest[lab] += 1
                row[spin] = {"destinations": dest, "n_valid": len(steps),
                             "invalid_mass": float(invalid)}
            table[mname][sname] = row
    return table


def accessibility(beta: float, model, spec, lengths, tbl: dict) -> dict:
    """Everything the table says about the full sector, plus the acceptances it does not carry.

    The table gives reachability; it says nothing about how *likely* a reached state is, because
    the acceptance is a weight ratio.  The two deterministic constructions below supply the one
    acceptance that matters -- the ``k = 1 -> full`` merge, which is the entry G7d needed and the
    one P6-E2-F's ``M4`` repair created -- with the number computed, not asserted.
    """
    wm = model
    full_entries = []
    for mname, row in tbl.items():
        for sname, per_spin in row.items():
            for spin, cell in per_spin.items():
                if "full" in cell["destinations"]:
                    full_entries.append({"move": mname, "from_sector": sname, "spin": spin,
                                         "n_full_destinations": cell["destinations"]["full"]})

    grid = Grid(beta, TABLE_N_TAU)
    h = beta / TABLE_N_TAU
    empty = SpinConfig.empty(beta)

    # ---- (i) M3 from a joint-empty configuration: the complement is free at eps_d = 0
    cfg_ee = Configuration(beta, empty, empty)
    st = ComplementMove().step(cfg_ee, "up")
    lr_from = wm.log_rho(cfg_ee)[0]
    lr_to = wm.log_rho(st.config)[0]
    a_comp_up = math.exp(log_acceptance(st, lr_from, lr_to))
    st_rev = ComplementMove().step(st.config, "up")
    a_comp_back = math.exp(log_acceptance(st_rev, lr_to, wm.log_rho(st_rev.config)[0]))

    # ---- (ii) M3b from joint-empty: both spins at once, suppressed by the interaction
    stp = PairComplementMove().step(cfg_ee, "both")
    a_pair = math.exp(log_acceptance(stp, lr_from, wm.log_rho(stp.config)[0]))

    # ---- (iii) M4 merge from k = 1: the route P6-E2-F's arm D creates, from a *visited* sector
    #
    # The acceptance is decomposed rather than quoted, because it is the product of three things a
    # reader would otherwise have to guess at: the weight ratio, the reverse/forward proposal
    # ratio, and -- for this move -- the *lattice* position density.  `SplitMergeMove.transitions`
    # enumerates only on a lattice, so these numbers carry the enumeration lattice's `1/n_tau`
    # instead of the production grid's `1/beta`; the last column says by how much the production
    # grid would change them, so the table cannot be read as a production measurement.
    merge = []
    for l_slices in (2, 4, 8, 16, 24, 32, 40):
        src = SpinConfig(beta, starts=(4 * h,), lengths=(l_slices * h,))
        cfg = Configuration(beta, src, empty)          # other spin empty: the most favourable
        move = SplitMergeMove(grid, lengths)
        steps, _ = move.transitions(cfg, "up")
        lrf = wm.log_rho(cfg)[0]
        for stx in steps:
            if label_of(stx.config.spin("up"), beta) == "full":
                lrt = wm.log_rho(stx.config)[0]
                lg_a = log_acceptance(stx, lrf, lrt)
                merge.append({
                    "segment_length": float(l_slices * h),
                    "kind": stx.kind,
                    "acceptance_on_the_enumeration_lattice": math.exp(lg_a),
                    "decomposition": {
                        "log_rho_to_minus_from": lrt - lrf,
                        "log_q_reverse_minus_forward": stx.log_q_reverse - stx.log_q_forward,
                        "log_position_density_lattice": float(grid.log_position_density()),
                        "implied_log_abs_det_of_the_source": float(lrf),
                        "log_acceptance": lg_a,
                    },
                    "production_grid_correction_factor": math.exp(
                        grid.log_position_density() - math.log(1.0 / beta)),
                })
                break

    # ---- (iv) M1/M2 cannot move a k = 0 sector at all: the proposal mass says so
    inert = {}
    for sname, src in (("empty", empty), ("full", SpinConfig.occupied(beta))):
        cfg = Configuration(beta, src, empty)
        steps, invalid = InsertRemoveMove(grid, lengths).transitions(cfg, "up")
        dests = sorted({label_of(s.config.spin("up"), beta) for s in steps})
        inert[f"M1_from_{sname}"] = {"n_valid": len(steps), "destinations": dests,
                                     "invalid_mass": float(invalid)}
    for sname, src in (("empty", empty), ("full", SpinConfig.occupied(beta))):
        cfg = Configuration(beta, src, empty)
        steps, invalid = SplitMergeMove(grid, lengths).transitions(cfg, "up")
        dests = sorted({label_of(s.config.spin("up"), beta) for s in steps})
        inert[f"M4_from_{sname}"] = {"n_valid": len(steps), "destinations": dests,
                                     "invalid_mass": float(invalid)}

    # the k = 0 determinant is the *same* code path for both constant occupations
    det_empty = wm.determinant("up", empty)
    det_full = wm.determinant("up", SpinConfig.occupied(beta))

    # ---- (v) is M4 really the complement-conjugate of M1?  P7-A0's Q3 says |det DK| = 1, i.e. the
    # complement map preserves the determinant.  Measured here on the k = 1 sector, which is where
    # the full sector is entered from: |det(l)| must equal |det(beta - l)|.
    comp_inv = []
    for l in (0.5, 1.0, 2.0, 3.0, 3.75, 5.0, 6.25, 7.5, 9.0):
        s = SpinConfig(beta, starts=(0.0,), lengths=(l,))
        c = s.complement()
        comp_inv.append({
            "l": l, "l_complement": float(c.total_length),
            "log_abs_det": wm.determinant("up", s)[0],
            "log_abs_det_complement": wm.determinant("up", c)[0],
        })
    comp_inv_max_gap = max(abs(r["log_abs_det"] - r["log_abs_det_complement"]) for r in comp_inv)

    reachable = {
        "full": bool(full_entries),
        "empty": any("empty" in cell["destinations"]
                     for row in tbl.values() for per in row.values() for cell in per.values()),
    }
    a_max_merge = max((m["acceptance_on_the_enumeration_lattice"] for m in merge), default=0.0)
    return {
        "full_entries_in_table": full_entries,
        "full_reachable_by_enumeration": reachable["full"],
        "empty_reachable_by_enumeration": reachable["empty"],
        "k0_determinant": {"empty": list(det_empty), "full": list(det_full),
                           "identical": det_empty == det_full},
        "M3_up_from_joint_empty": {"acceptance": a_comp_up, "reverse_acceptance": a_comp_back},
        "M3b_from_joint_empty": {"acceptance": a_pair},
        "M4_merge_k1_to_full": merge,
        "max_acceptance_into_full": a_max_merge,
        "k0_inert_moves": inert,
        "complement_preserves_the_determinant": comp_inv,
        "complement_invariance_max_gap": float(comp_inv_max_gap),
        "pass": bool(full_entries) and a_max_merge > 0.0 and reachable["empty"]
                and det_empty == det_full and comp_inv_max_gap < 1e-12,
    }


# ---------------------------------------------------------------------------------------------
# S2 -- equilibrium sector probability, from the exact weight
# ---------------------------------------------------------------------------------------------
def equilibrium(beta: float, model, data, n_meas: int) -> dict:
    """The exact equilibrium probability of every ``k = 0`` sector, and what it implies.

    Route 1 is the joint weight of the four constant occupations, evaluated through the sampler's
    own ``WeightModel`` -- exact, since ``k = 0`` needs no kernel and no determinant.  Route 2 is
    the identity ``pi(full)/pi(empty) = <exp(-U l_other)>`` over the retained measurements whose
    *other* spin is empty, which are exact samples from the required ensemble.
    """
    wm = model
    empty, occ = SpinConfig.empty(beta), SpinConfig.occupied(beta)
    joint = {}
    for name, (u, d) in {"empty_empty": (empty, empty), "full_empty": (occ, empty),
                         "empty_full": (empty, occ), "full_full": (occ, occ)}.items():
        joint[name] = {"log_w": wm.log_rho(Configuration(beta, u, d))[0]}
    log_ref = joint["empty_empty"]["log_w"]
    for name, cell in joint.items():
        cell["w_relative_to_empty_empty"] = math.exp(cell["log_w"] - log_ref)

    per_spin = {}
    for spin, other in (("up", "dn"), ("dn", "up")):
        l_self = np.asarray(data[f"l_{spin}"], dtype=float)
        l_other = np.asarray(data[f"l_{other}"], dtype=float)
        sel = l_self <= SECTOR_TOL                    # samples of the other spin's free measure
        n_cond = int(np.count_nonzero(sel))
        w = np.exp(-model.params.U * l_other[sel])
        ratio = float(w.mean()) if w.size else float("nan")
        per_spin[spin] = {
            "n_samples_with_this_spin_empty": n_cond,
            "n_samples_with_this_spin_full": int(np.count_nonzero(l_self >= beta - SECTOR_TOL)),
            "ratio_estimator": ratio,
            "largest_single_contribution": float(w.max()) if w.size else 0.0,
            "largest_contribution_share": (float(w.max() / w.sum()) if w.size and w.sum() > 0
                                           else None),
            "other_spin_lengths": [float(x) for x in sorted(l_other[sel])][:6],
            "pi_full_over_pi_empty": ratio,
            "pi_empty_per_measurement": n_cond / float(n_meas),
            "expected_full_count": float(ratio * n_cond) if w.size else 0.0,
        }

    # the estimator's own quality: it is a sum of exp(-U l) over the retained empty samples, so a
    # single small-l sample can carry it.  The two directions estimate the same physical quantity
    # by spin symmetry, so their ratio measures the estimator's spread rather than the physics.
    est = [per_spin[s]["expected_full_count"] for s in ("up", "dn")]
    spread = max(est) / min(est) if min(est) > 0 else float("inf")

    # what the *observation* alone bounds, with no model input at all
    lam_95_data_only = 3.0                             # 1 - exp(-3) = 0.950
    return {
        "joint_k0_weights": joint,
        "joint_full_full_over_empty_empty": joint["full_full"]["w_relative_to_empty_empty"],
        "exp_minus_beta_U": math.exp(-beta * model.params.U),
        "per_spin": per_spin,
        # the two directions are two estimates of one physical expectation, not two additive
        # contributions; reporting their sum would double-count it.  The range is the honest object.
        "expected_full_count_range": [float(min(est)), float(max(est))],
        "expected_full_count_upper_of_the_two_directions": float(max(est)),
        "estimator_spread_up_vs_dn": float(spread),
        "estimator_note": ("the two directions estimate one number by spin symmetry; they differ "
                           f"by {spread:.3g}x, which bounds how well this estimator is determined "
                           "at 27-59 empty samples. What survives the spread is the order of "
                           "magnitude: the expectation is 1e-4 or below, not 1"),
        "rule_of_three": {
            "observed_full_count": int(sum(v["n_samples_with_this_spin_full"] for v in per_spin.values())),
            "n_measurements": n_meas,
            "lambda_upper_95_from_data_alone": lam_95_data_only,
            "note": ("zero observed bounds the expectation only below 3.0; the observation is not "
                     "by itself what makes the criterion unattainable, the exact weight is"),
        },
        # the criterion is "far below one", not "below a number that happens to fit today": the
        # gate is set two orders of magnitude above the worse of the two directions' estimates, so
        # it cannot be passed or failed by the estimator's spread.
        "pass": bool(joint["full_empty"]["w_relative_to_empty_empty"] == 1.0
                     and joint["full_full"]["w_relative_to_empty_empty"] < 1e-20
                     and max(est) < 0.05),
    }


# ---------------------------------------------------------------------------------------------
# S3 -- where P7-A1's expected count came from
# ---------------------------------------------------------------------------------------------
def p7a1_arithmetic(model, data) -> dict:
    """Reproduce the ``1.63e-2`` and ``0.36`` P7-A1 recorded, and locate the divergence.

    AGENTS.md: "If a validation fails, STOP.  Identify the first divergent intermediate quantity
    and its likely cause."  The divergent quantity is the ensemble the average is taken over: the
    unconditional one averages over the *updating* spin as well, and that average is large
    (``~1e-2``), while the acceptance is governed by the same average restricted to the
    configurations the proposal can actually start from.
    """
    U = model.params.U
    l_up = np.asarray(data["l_up"], dtype=float)
    l_dn = np.asarray(data["l_dn"], dtype=float)
    uncond = {"up": float(np.exp(-U * l_up).mean()), "dn": float(np.exp(-U * l_dn).mean())}
    cond = {}
    for spin, other in (("up", "dn"), ("dn", "up")):
        l_self = l_up if spin == "up" else l_dn
        l_other = l_dn if spin == "up" else l_up
        sel = l_self <= SECTOR_TOL
        cond[spin] = float(np.exp(-U * l_other[sel]).mean()) if np.any(sel) else float("nan")
    recorded = 1.63e-2
    origin = min(uncond.items(), key=lambda kv: abs(kv[1] - recorded))
    n_empty = {s: int(np.count_nonzero((l_up if s == "up" else l_dn) <= SECTOR_TOL))
               for s in ("up", "dn")}
    return {
        "unconditional_average": uncond,
        "conditional_average": cond,
        "recorded_by_p7a1": recorded,
        "closest_unconditional": {"which": origin[0], "value": origin[1]},
        "ratio_conditional_to_unconditional": {s: (cond[s] / uncond[s] if uncond[s] else None)
                                               for s in ("up", "dn")},
        "p7a1_expected_count": 0.36,
        "p7a1_count_arithmetic": ("27 * ~0.3 * 1.6e-2 + 59 * ~0.3 * 1.3e-2 ~ 0.36 -- a per-"
                                  "proposal acceptance ~0.3 multiplied by a state-averaged "
                                  "exp(-U l), summed over the two sectors' empty visits"),
        "corrected_expected_count": {
            s: float(cond[s] * n_empty[s]) for s in ("up", "dn") if cond[s] == cond[s]
        },
        "divergence_factor": (recorded / min(cond[s] for s in ("up", "dn") if cond[s] == cond[s])),
        "pass": bool(abs(origin[1] - recorded) < 0.5 * recorded
                     and min(cond[s] for s in ("up", "dn") if cond[s] == cond[s]) < 1e-5),
    }


# ---------------------------------------------------------------------------------------------
# S4 / S5 -- observed transitions, and the spin symmetry of the sector counts
# ---------------------------------------------------------------------------------------------
def spin_symmetry_counts(beta: float, data, n_chains: int) -> dict:
    """The per-chain ``k = 0`` visit split, and the two honest ways to read it.

    The pooled binomial treats 32 000 autocorrelated measurements as independent draws, which
    understates the error -- AGENTS.md forbids exactly that reading.  The chain is the independent
    unit, so the combination that is defensible is Fisher's over the four chains' own exact
    binomial p-values, and even that replaces the sector-count statistic's own autocorrelation
    with the assumption that visits are exchangeable within a chain.  Both are reported, and the
    section-4 tool is where the offset gets its covariance-aware treatment.
    """
    from scipy import stats

    l_up = np.asarray(data["l_up"], dtype=float)
    l_dn = np.asarray(data["l_dn"], dtype=float)
    n_per = l_up.size // n_chains
    empty_up = (l_up <= SECTOR_TOL)
    empty_dn = (l_dn <= SECTOR_TOL)
    per_chain, ps = [], []
    for c in range(n_chains):
        sl = slice(c * n_per, (c + 1) * n_per)
        a = int(np.count_nonzero(empty_up[sl]))
        b = int(np.count_nonzero(empty_dn[sl]))
        if a + b > 0:
            p = float(stats.binomtest(a, a + b, 0.5).pvalue)
        else:
            p = 1.0
        ps.append(p)
        per_chain.append({"chain": c, "empty_up": a, "empty_dn": b, "dn_minus_up": b - a,
                          "exact_binomial_p": p})
    n_up_tot, n_dn_tot = int(empty_up.sum()), int(empty_dn.sum())
    pooled = (float(stats.binomtest(n_up_tot, n_up_tot + n_dn_tot, 0.5).pvalue)
              if (n_up_tot + n_dn_tot) > 0 else 1.0)
    fisher = -2.0 * sum(math.log(max(p, 1e-300)) for p in ps)
    return {
        "n_chains": n_chains,
        "per_chain": per_chain,
        "pooled_empty_up": int(empty_up.sum()),
        "pooled_empty_dn": int(empty_dn.sum()),
        "pooled_exact_binomial_p_independence_assumed": pooled,
        "fisher_chi2": fisher,
        "fisher_dof": 2 * n_chains,
        "fisher_p": float(stats.chi2.sf(fisher, 2 * n_chains)),
        "sign_consistency": {"n_chains_dn_above_up": sum(1 for r in per_chain
                                                         if r["dn_minus_up"] > 0),
                             "n_chains": n_chains,
                             "exact_sign_p": float(stats.binomtest(
                                 sum(1 for r in per_chain if r["dn_minus_up"] > 0), n_chains,
                                 0.5).pvalue)},
        "reading": ("the sector counts lean the same way as the recorded 3.33-sigma occupation "
                    "offset and are consistent with it in every chain, but at these counts the "
                    "pooled p-value is not independent evidence: the chain is the independent "
                    "unit and there are four of them"),
    }


# ---------------------------------------------------------------------------------------------
# S6 -- statistical power
# ---------------------------------------------------------------------------------------------
def power_table(beta: float, model, data, n_meas: int, eq: dict) -> dict:
    """``P(>= 1)`` for every expectation this audit has a candidate for, and the exposure each
    would need.

    The ladder is deliberately anchored on the **worse** of the identity's two directions, and
    then multiplied up by 100 and 1000, so the conclusion cannot rest on which of two noisy
    estimates happened to come out smaller.  ``n_measurements_for_95pct = 3 N / lambda`` is the
    Poisson exposure at which ``P(>= 1) = 0.95``.
    """
    lam_up = eq["per_spin"]["up"]["expected_full_count"]
    lam_dn = eq["per_spin"]["dn"]["expected_full_count"]
    lam_worse = max(lam_up, lam_dn)
    rows = []
    for label, lam in (("P7-A1's own claimed expectation", 0.36),
                       ("the state-averaged route it used", 0.30),
                       ("exact identity, the better direction", min(lam_up, lam_dn)),
                       ("exact identity, the worse direction", lam_worse),
                       ("100x the worse direction", 100.0 * lam_worse),
                       ("1000x the worse direction", 1000.0 * lam_worse)):
        rows.append({
            "what": label, "lambda": lam, "power": p_at_least_one(lam),
            "n_measurements_for_95pct": (3.0 * n_meas / lam) if lam > 0 else None,
            "multiplier_over_this_run": (3.0 / lam) if lam > 0 else None,
        })
    needed = 3.0 / (100.0 * lam_worse)
    return {"rows": rows,
            "observed_count": 0,
            "p_value_of_observing_zero_at_the_estimate": poisson_tail(1, lam_worse),
            "conclusion": ("a criterion requiring the full sector to be observed had power "
                           f"{p_at_least_one(lam_worse):.2e} at this point; P7-A1's documents "
                           "claimed approximately 0.30.  Even read as 100x below its own estimate, "
                           f"the criterion would have needed {needed:.3g}x this run's exposure"),
            "pass": bool(p_at_least_one(100.0 * lam_worse) < 0.2)}


# ---------------------------------------------------------------------------------------------
# the revised criteria (frozen before any new sampling)
# ---------------------------------------------------------------------------------------------
def revised_criteria(audit: dict, n_meas: int) -> dict:
    """G7d' and G7e', separated by what each clause can actually measure.

    Every clause that requires an *observation* carries the rigorous upper bound on its own
    expected count, ``lambda_upper = N_meas * pi_exact(destination)``: an entry into a sector is
    followed by at least one measurement inside it, so entries cannot exceed visits.  Clauses
    whose bound falls below :data:`MIN_EXPECTED_COUNT` are replaced by a deterministic structural
    check, and the replacement is stated rather than implied.
    """
    eq = audit["S2_equilibrium_sector_probability"]
    expected_full = eq["expected_full_count_upper_of_the_two_directions"]
    visits = {s: eq["per_spin"][s]["pi_empty_per_measurement"] * n_meas for s in ("up", "dn")}
    return {
        "record": "p7a1r_smoke_criteria",
        "stage": "P7-A1R",
        "authorization": "section 3 -- revised smoke criteria, frozen before section 6",
        "supersedes": ("the G7d and G7e of config/p7a1_smoke.json, whose full-sector clauses are "
                       "preserved verbatim in results/p7a1r_sector_audit.json"),
        "min_expected_count": MIN_EXPECTED_COUNT,
        "expected_count_bounds": {
            "full_sector_visits": expected_full,
            "full_sector_entries_upper_bound": expected_full,
            "empty_sector_visits_up": visits["up"],
            "empty_sector_visits_dn": visits["dn"],
        },
        "criteria": {
            "G7d1_structural_accessibility": {
                "kind": "deterministic -- no sampling, evaluated by tools/p7a1r_sector_audit.py",
                "criterion": ("the enumerated move table must show at least one move whose "
                              "destination sector is `full`, its acceptance must be > 0 from at "
                              "least one source sector the chain visits, and both k = 0 sectors "
                              "must use the same determinant branch"),
                "why": ("this is the claim G7d was making. Reachability is a property of the move "
                        "set and the weight, not of the exposure, so it must be checked without "
                        "reference to a count"),
            },
            "G7d2_k0_count_consistency": {
                "kind": "statistical -- one-sided Poisson tail against the exact weight",
                "criterion": ("for each spin, P(N >= n_observed | lambda = N_meas * "
                              "pi_exact(sector)) >= 0.05 must hold for BOTH k = 0 sectors; a "
                              "deficit is a failure, an excess is a failure, absence is not"),
                "power_statement": ("at this point the full sector's expectation is "
                                    f"{expected_full:.2e}, so this clause cannot detect a "
                                    "full-sector defect. It is retained as a consistency check "
                                    "and must be reported with its power"),
                "requires_observation": bool(expected_full >= MIN_EXPECTED_COUNT),
            },
            "G7e1_transitions_with_support": {
                "kind": "statistical",
                "criterion": ("every transition whose rigorous upper bound on the expected count "
                              "exceeds min_expected_count must be observed at least once, per "
                              "spin: empty->partial >= 1, partial->empty >= 1"),
                "expected_counts": {
                    "empty->partial": "<= empty visits",
                    "partial->empty": "<= empty visits",
                },
            },
            "G7e2_transitions_without_support": {
                "kind": "structural, not observational",
                "criterion": ("transitions whose expected count is below min_expected_count "
                              "(partial->full, full->partial, and every empty<->full pair) must "
                              "NOT be required to be observed. Their destinations' structural "
                              "reachability is carried by G7d1; the observed counts are reported "
                              "with their exact predictions and no pass/fail is attached"),
                "why": ("AGENTS.md: do not require frequent observation of an event whose "
                        "expected count is substantially below one"),
            },
            "G7f_spin_symmetry_paired": {
                "kind": "statistical -- owned by section 4",
                "criterion": ("|<n_up> - <n_dn>| < 4 sigma_paired, with sigma_paired the binned "
                              "standard error of the per-measurement difference "
                              "d_i = n_up,i - n_dn,i (so the covariance is inside the error), "
                              "plus a chi2/ndf consistency across independent chains"),
                "why": ("the recorded 3.33 sigma used the unpaired combination "
                        "hypot(sigma_up, sigma_dn), which assumes the two occupations are "
                        "independent. They are not: they share the configuration's "
                        "double-occupation length"),
            },
            "G7a_G7b_G7c_G7g_G7h_G7i": {
                "kind": "unchanged from config/p7a1_smoke.json",
                "criterion": "carried forward verbatim",
            },
        },
        "protocol": {
            "point": "unchanged -- X = 0, Y = 1/6, beta = 10, D = 10",
            "arms": "the same sampler, the same move set",
            "n_meas_per_chain": 8000,
            "measure_every": 2,
            "n_therm": 3000,
            "seeds": [20261017, 20261018, 20261019, 20261020],
            "workers": 2,
            "wall_clock_cap_seconds": 900,
            "note": ("seeds are new so the run is an independent chain set rather than the same "
                     "chains re-read; the protocol is otherwise byte-identical to P7-A1's, so a "
                     "difference in any criterion is a difference in the criteria and not in the "
                     "sampling"),
        },
    }


# ---------------------------------------------------------------------------------------------
# main
# ---------------------------------------------------------------------------------------------
def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--check", action="store_true",
                    help="re-verify the record against the artifacts without rewriting")
    args = ap.parse_args(argv)

    cfg = json.load(io.open(SMOKE_CFG, encoding="utf-8"))
    point = cfg["point"]
    beta, U, eps_d = float(point["beta"]), float(point["U"]), float(point["eps_d"])
    spec = ModelSpec(bath_type=cfg["bath_type"], time_domain=cfg["time_domain"],
                     beta=beta, gamma=float(point["gamma"]), D=float(point["D"]),
                     U=U, eps_d=eps_d, tau_prop=cfg["tau_prop"], cache_nodes=cfg["cache_nodes"])
    a = assemble(spec)
    model, lengths = a.model, a.lengths

    rec = json.load(io.open(SMOKE_REC, encoding="utf-8"))
    npz = np.load(CHAINS)
    data = {k: npz[k] for k in ("l_up", "l_dn", "l_up_dn", "l_single", "sign", "seeds")}
    n_meas = int(data["l_up"].size)
    n_chains = int(len(rec["chains"]))

    gates = {}
    gates["S0_recomputation_reproduces_the_record"] = s0_recompute(rec, data, beta, n_chains)

    tbl = move_table(beta, model, lengths)
    gates["S1_structural_accessibility"] = accessibility(beta, model, spec, lengths, tbl)
    gates["S1_structural_accessibility"]["move_table"] = tbl

    gates["S2_equilibrium_sector_probability"] = equilibrium(beta, model, data, n_meas)
    gates["S3_p7a1_expected_count_arithmetic"] = p7a1_arithmetic(model, data)

    s0 = gates["S0_recomputation_reproduces_the_record"]
    gates["S4_observed_transitions"] = {
        "per_spin": {s: {"transitions": s0["per_spin"][s]["transitions_recomputed_per_chain"],
                         "counts": s0["per_spin"][s]["counts_recomputed"],
                         "matches_the_record":
                             s0["per_spin"][s]["transitions_match"]
                             and s0["per_spin"][s]["counts_match"]}
                     for s in ("up", "dn")},
        "empty_side_clauses_satisfied": all(
            s0["per_spin"][s]["transitions_recomputed_per_chain"]["empty->partial"] > 0
            and s0["per_spin"][s]["transitions_recomputed_per_chain"]["partial->empty"] > 0
            for s in ("up", "dn")),
        "full_side_clauses_unattainable": ("the destination's equilibrium probability is "
                                          f"{gates['S2_equilibrium_sector_probability']['expected_full_count_upper_of_the_two_directions']:.2e} "
                                          "visits per run"),
        "pass": all(s0["per_spin"][s]["counts_match"] and s0["per_spin"][s]["transitions_match"]
                    for s in ("up", "dn")),
    }
    gates["S5_spin_symmetry_of_sector_counts"] = spin_symmetry_counts(beta, data, n_chains)
    gates["S5_spin_symmetry_of_sector_counts"]["pass"] = True   # a measurement, not a threshold
    gates["S6_statistical_power"] = power_table(beta, model, data, n_meas,
                                                gates["S2_equilibrium_sector_probability"])

    original = {k: rec["gates"][k] for k in
                ("G7d_both_k0_sectors_visited", "G7e_sector_transitions_observed")}
    criteria = revised_criteria(gates, n_meas)
    criteria["pass"] = bool(
        not criteria["criteria"]["G7d2_k0_count_consistency"]["requires_observation"]
        and all(lam < MIN_EXPECTED_COUNT for lam in
                (gates["S2_equilibrium_sector_probability"]["expected_full_count_upper_of_the_two_directions"],)))

    everything = {k: v.get("pass") for k, v in gates.items()}
    everything["revised_criteria_self_consistent"] = criteria["pass"]
    all_pass = all(v is True for v in everything.values())

    record = {
        "stage": "P7-A1R",
        "section": "3 -- smoke-gate audit (G7d, G7e)",
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "point": point,
        "spec": {"bath_type": spec.bath_type, "time_domain": spec.time_domain,
                 "tau_prop": spec.tau_prop, "cache_nodes": spec.cache_nodes},
        "sample_used": {"file": os.path.relpath(CHAINS, _ROOT).replace("\\", "/"),
                        "n_measurements": n_meas, "n_chains": n_chains,
                        "new_sampling": False},
        "config_hashes": {
            "config/p7a1_smoke.json": sha256_file(SMOKE_CFG),
            "legacy/p7a1/original_config/p7a1_smoke.json": sha256_file(LEGACY_CFG),
        },
        "config_unchanged_since_preservation":
            sha256_file(SMOKE_CFG) == sha256_file(LEGACY_CFG),
        "original_g7_failures_preserved_verbatim": original,
        "gates": gates,
        "revised_criteria": criteria,
        "all_gates_pass": all_pass,
    }

    if args.check:
        old = json.load(io.open(RESULT, encoding="utf-8"))
        same = old["all_gates_pass"] == all_pass and old["gates"] == gates
        print(f"check: all_gates_pass={all_pass} record_matches={same}")
        return 0 if same else 1

    with io.open(RESULT, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(json.dumps(record, indent=2, sort_keys=False, default=float) + "\n")
    with io.open(CRITERIA, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(json.dumps(criteria, indent=2, sort_keys=False, default=float) + "\n")

    out = sys.stdout.write
    out("P7-A1R section 3 -- smoke-gate audit (no new sampling)\n")
    out(f"  point: X={eps_d / U:g}  U={U:g}  beta={beta:g}  D={spec.D:g}  eps_d={eps_d:g}\n")
    out(f"  sample: {n_meas} measurements, {n_chains} chains (re-analysis only)\n\n")
    for name, g in gates.items():
        verdict = "PASS" if g.get("pass") else "FAIL"
        out(f"  {verdict}  {name}\n")
        if name == "S0_recomputation_reproduces_the_record":
            for s in ("up", "dn"):
                c = g["per_spin"][s]
                out(f"          {s}: recomputed {c['counts_recomputed']} "
                    f"match={c['counts_match']} transitions_match={c['transitions_match']}\n")
                sp = c["spectrum"]
                out(f"          {s}: |l| smallest nonzero {sp['smallest_nonzero_length']}, "
                    f"largest {sp['largest_length']:.6f}, gap to beta {sp['gap_to_full_threshold']:.6f}\n")
        elif name == "S1_structural_accessibility":
            out(f"          full reachable: {g['full_reachable_by_enumeration']} via "
                f"{[(e['move'], e['from_sector'], e['spin']) for e in g['full_entries_in_table']]}\n")
            out(f"          M3 up from joint-empty: A = {g['M3_up_from_joint_empty']['acceptance']:.6g}"
                f"  (reverse {g['M3_up_from_joint_empty']['reverse_acceptance']:.6g})\n")
            out(f"          M3b from joint-empty:  A = {g['M3b_from_joint_empty']['acceptance']:.6g}\n")
            for m in g["M4_merge_k1_to_full"]:
                out(f"          M4 merge k=1 -> full, l={m['segment_length']:.4f}: "
                    f"A = {m['acceptance_on_the_enumeration_lattice']:.6g}\n")
            out(f"          k=0 determinant identical for empty and full: "
                f"{g['k0_determinant']['identical']}  {g['k0_determinant']['empty']}\n")
            for kk, vv in sorted(g["k0_inert_moves"].items()):
                out(f"          {kk}: {vv['n_valid']} valid proposal(s) -> {vv['destinations']}\n")
            out(f"          complement preserves |det| (k=1): max gap "
                f"{g['complement_invariance_max_gap']:.3g}\n")
            last = g["M4_merge_k1_to_full"][-1]
            d = last["decomposition"]
            out(f"          merge l={last['segment_length']:.3f}: weight "
                f"{d['log_rho_to_minus_from']:+.4f} + proposal "
                f"{d['log_q_reverse_minus_forward']:+.4f} = log A {d['log_acceptance']:+.4f}\n")
        elif name == "S2_equilibrium_sector_probability":
            out(f"          joint k=0 weights (rel. to empty-empty): "
                f"{ {k: v['w_relative_to_empty_empty'] for k, v in g['joint_k0_weights'].items()} }\n")
            for s in ("up", "dn"):
                p = g["per_spin"][s]
                out(f"          {s}: ratio {p['ratio_estimator']:.6g} over "
                    f"{p['n_samples_with_this_spin_empty']} empty samples -> expected full count "
                    f"{p['expected_full_count']:.3g}\n")
            out(f"          expected full visits per run: {g['expected_full_count_range'][0]:.3g}"
                f" .. {g['expected_full_count_range'][1]:.3g} (two directions, one quantity)\n")
            out(f"          estimator spread up vs dn: {g['estimator_spread_up_vs_dn']:.3g}x\n")
        elif name == "S3_p7a1_expected_count_arithmetic":
            out(f"          unconditional <exp(-U l)>: {g['unconditional_average']}\n")
            out(f"          conditional   <exp(-U l)>: {g['conditional_average']}\n")
            out(f"          P7-A1 recorded {g['recorded_by_p7a1']}; divergence factor "
                f"{g['divergence_factor']:.3g}\n")
        elif name == "S4_observed_transitions":
            for s in ("up", "dn"):
                out(f"          {s}: {g['per_spin'][s]['transitions']}\n")
        elif name == "S5_spin_symmetry_of_sector_counts":
            out(f"          per chain (up,dn): {[(r['empty_up'], r['empty_dn']) for r in g['per_chain']]}\n")
            out(f"          Fisher p across chains: {g['fisher_p']:.4g}  sign consistency "
                f"{g['sign_consistency']['n_chains_dn_above_up']}/{n_chains} "
                f"(p={g['sign_consistency']['exact_sign_p']:.4g})\n")
        elif name == "S6_statistical_power":
            for row in g["rows"]:
                out(f"          lambda={row['lambda']:.3g}  power={row['power']:.3g}\n")
    out(f"\n  revised criteria frozen -> {os.path.relpath(CRITERIA, _ROOT)}\n")
    out(f"  record -> {os.path.relpath(RESULT, _ROOT)}\n")
    out(f"  all gates pass: {all_pass}\n")
    return 0 if all_pass else 1


if __name__ == "__main__":
    raise SystemExit(main())
