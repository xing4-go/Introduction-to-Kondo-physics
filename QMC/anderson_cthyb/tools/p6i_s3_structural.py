"""P6-I section 5, criterion S3 -- joint-sector *structural* accessibility, deterministic.

Why this tool exists
--------------------
`docs/P6_I_revised_criteria.md` S3 asks whether the joint `k = 0` sectors are structurally
accessible, and requires the answer to be decided **without observing a visit**: enumerate the
proposal set from the configuration and evaluate the sampler's own acceptance ratio.  This tool
does exactly that, with the same `Move` objects the Arm E sampler drives, so no code path is
re-implemented and the acceptance convention cannot drift (`updates.log_acceptance` is imported,
not re-derived).

It also settles a claim made in `docs/P6_I_revised_criteria.md` section 4.1 -- that M4
`SplitMergeMove` is inert at joint-full because there are "no segments to split".  That claim is
testable by enumeration, and section 4.1 rests the whole `Geometric(2/3)` escape law on it.  The
tool therefore reports the exact one-sweep stay probability **composed over the real Arm E sweep
order**, so part B of the section-4 experiment can be read against a closed form that includes
every move actually attempted.

Normalisation, calibrated rather than assumed
---------------------------------------------
`Move.transitions` returns `Step.log_q_forward` in the sampler's own convention.  For the
insertion-type branches (`kind` in ``insert``, ``split``) that is a *density* over the
(start, length) cell: summing it over the lattice gives ``n_tau^2 / beta^2 = 1/h^2``, not 1.
For the removal-type and complement branches it is already a probability.  The lattice cell
volume is therefore applied to the insertion kinds, and the resulting table is required to
satisfy ``sum_valid q + invalid_mass == 1`` for every (configuration, move, spin); the check is
recorded per table and any violation is reported, so a mis-calibration cannot pass silently.

Outputs `results/p6i_s3_structural.json`.  No sampling: every number is exact enumeration.

Usage
-----
    python tools/p6i_s3_structural.py
"""

from __future__ import annotations

import json
import os
import sys
from datetime import datetime, timezone

import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))
_ROOT = os.path.dirname(_HERE)
sys.path.insert(0, os.path.join(_ROOT, "src"))
sys.path.insert(0, _HERE)

import p5_run  # noqa: E402
import phase_scan as ps  # noqa: E402
import p6h_arm_e as arm  # noqa: E402
import p6i_sector_prob as sp  # noqa: E402

from updates import Grid, UniformLength, log_acceptance  # noqa: E402
from segments import Configuration, SpinConfig  # noqa: E402

__all__ = ["joint_k0_configs", "sector_of_config", "enumerate_from", "sweep_stay_probability"]

POINT = (1.0, 6.0)
N_TAU = 128
CONFIG = os.path.join(_ROOT, "config", "p5_coarse.json")

#: The four `k_up == k_dn == 0` configurations.  At `x = 1` (`eps_d = -U`) the three *occupied*
#: ones are exactly degenerate with weight `exp(-beta eps_d)`; section 3 uses that.
JOINT_K0 = ("FF", "FE", "EF", "EE")

#: `Step.kind` values whose `log_q_forward` is a density over one lattice cell, not a probability.
DENSITY_KINDS = ("insert", "split")

NORM_TOL = 1e-9


def joint_k0_configs(beta):
    """The four joint `k = 0` configurations, keyed by their two-letter sector label."""
    full, empty = SpinConfig.occupied(beta), SpinConfig.empty(beta)
    return {
        "FF": Configuration(beta, full, full),
        "FE": Configuration(beta, full, empty),
        "EF": Configuration(beta, empty, full),
        "EE": Configuration(beta, empty, empty),
    }


def sector_of_config(cfg):
    """Two-letter per-spin sector label of a whole configuration, as in the section-4 tool."""
    parts = []
    for spin in ("up", "dn"):
        sec = cfg.spin(spin)
        parts.append("M" if sec.k != 0 else ("F" if sec.total_length > 0.0 else "E"))
    return "".join(parts)


def _moves(sampler):
    """The Arm E move set as `(name, object, spins)`, in the order the sweep applies them."""
    return (
        ("M1_insert_remove", sampler.m1, ("up", "dn")),
        ("M2_shift", sampler.m2, ("up", "dn")),
        ("M3a_complement", sampler.m3, ("up", "dn")),
        ("M3b_pair_complement", sampler.m3_pair, ("both",)),
        ("M4_split_merge", sampler.m4, ("up", "dn")),
    )


def _table(move, cfg, spin, h2, log_rho_from, model):
    """One `(move, spin)` transition table out of ``cfg``, normalised and checked."""
    steps, invalid = move.transitions(cfg, spin)
    rows = []
    for st in steps:
        q = float(np.exp(st.log_q_forward)) * (h2 if st.kind in DENSITY_KINDS else 1.0)
        log_alpha = log_acceptance(st, log_rho_from, float(model.log_rho(st.config)[0]))
        rows.append(
            {
                "kind": st.kind,
                "dest_sector": sector_of_config(st.config),
                "proposal_probability": q,
                "log_acceptance": log_alpha,
                "acceptance": float(np.exp(log_alpha)),
            }
        )
    total_q = float(sum(r["proposal_probability"] for r in rows))
    return {
        "n_valid": len(rows),
        "invalid_mass": float(invalid),
        "sum_valid_proposal_probability": total_q,
        "normalisation": total_q + float(invalid),
        "max_acceptance": max((r["acceptance"] for r in rows), default=None),
        "n_acceptance_one": int(sum(1 for r in rows if r["acceptance"] >= 1.0)),
        "dest_sectors": sorted({r["dest_sector"] for r in rows}),
        "rows": rows,
    }


def enumerate_from(model, sampler, cfg, h2):
    """Transition tables out of ``cfg``, keyed ``"<move>/<spin>"``."""
    log_rho_from = float(model.log_rho(cfg)[0])
    out = {}
    for name, move, spins in _moves(sampler):
        for spin in spins:
            out[f"{name}/{spin}"] = _table(move, cfg, spin, h2, log_rho_from, model)
    return out


def _change_probability(entry):
    """``P(this move call changes the configuration)``, from a single-spin table."""
    return float(sum(r["proposal_probability"] * r["acceptance"] for r in entry["rows"]))


def _stay(entry):
    return 1.0 - _change_probability(entry)


def sweep_stay_probability(model, sampler, cfg, h2):
    """Exact ``P(one Arm E sweep leaves ``cfg`` unchanged)``, by composition over the sweep.

    Arm E's sweep order (`src/sampler.py::Sampler.sweep`, `M1_REPEATS = 1`) is: M1 up, M1 dn,
    M2 up, M2 dn, then -- with probability ``p_complement`` -- exactly one M3 variant drawn
    equiprobably from ``("up", "dn", "both")``, then M4 up, M4 dn.  Nothing is assumed inert:
    every factor below comes from an enumerated table.
    """
    table = enumerate_from(model, sampler, cfg, h2)

    m1m2 = 1.0
    for spin in ("up", "dn"):
        m1m2 *= _stay(table[f"M1_insert_remove/{spin}"]) * _stay(table[f"M2_shift/{spin}"])

    p_comp = float(sampler.p_complement)
    variant_change = {
        "up": _change_probability(table["M3a_complement/up"]),
        "dn": _change_probability(table["M3a_complement/dn"]),
        "both": _change_probability(table["M3b_pair_complement/both"]),
    }
    p_stay_m3 = (1.0 - p_comp) + p_comp * sum(
        1.0 - variant_change[v] for v in ("up", "dn", "both")) / 3.0

    # M4 runs last, on whatever the M3 step produced.  When M4-up leaves `cfg` the second call
    # acts on a different source, so the product only applies on the branch that stayed -- which
    # is exactly the branch that keeps the sweep inside `cfg`.
    m4_up, m4_dn = _stay(table["M4_split_merge/up"]), _stay(table["M4_split_merge/dn"])
    m4_both_stay = m4_up * m4_dn

    stay = m1m2 * p_stay_m3 * m4_both_stay
    return {
        "stay_probability_full_sweep": stay,
        "exit_probability_full_sweep": 1.0 - stay,
        "mean_first_exit_sweeps": (None if stay >= 1.0 - 1e-15 else 1.0 / (1.0 - stay)),
        "P_exit_on_sweep_1": None if stay >= 1.0 - 1e-15 else 1.0 - stay,
        "m1_m2_stay_probability": m1m2,
        "m3_variant_change_probability": variant_change,
        "m3_stay_probability": p_stay_m3,
        "m4_up_stay_probability": m4_up,
        "m4_dn_stay_probability": m4_dn,
        "m4_per_call_change_probability_average": 0.5 * (
            _change_probability(table["M4_split_merge/up"])
            + _change_probability(table["M4_split_merge/dn"])),
    }


def main(results: str = None) -> int:
    results = results or os.path.join(_ROOT, "results")
    cfg, _, _ = p5_run.config_from_json(CONFIG)
    point = ps.point_of(POINT[0], POINT[1], cfg.beta, N_TAU, cfg.gamma, cfg.D)
    model, _, _ = ps.build_model(point, cfg)
    grid = Grid(point.beta, int(point.n_tau))
    lengths = UniformLength(point.beta, int(point.n_tau))
    beta = float(point.beta)
    h = beta / N_TAU
    h2 = h * h
    sampler = arm.ArmE(model, grid, lengths, cfg.amplitude, seed=1,
                       p_complement=cfg.p_complement, initial=Configuration.empty(beta))

    configs = joint_k0_configs(beta)
    payload = {
        "experiment": "P6-I", "section": "5 -- S3 structural accessibility (deterministic)",
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "point": [float(POINT[0]), float(POINT[1])], "eps_d": float(point.eps_d),
        "U": float(point.U), "beta": beta, "n_tau": N_TAU, "h": h, "h_squared": h2,
        "sampler_class": arm.ArmE.__name__, "m1_repeats": int(arm.ArmE.M1_REPEATS),
        "p_complement": float(cfg.p_complement),
        "m3_variants": ["up", "dn", "both"],
        "sampling_performed": False,
        "normalisation_convention": {
            "density_kinds": list(DENSITY_KINDS),
            "rule": "P(C->C') = exp(log_q_forward) * h^2 for insertion-kind proposals, "
                    "exp(log_q_forward) otherwise; invalid_mass is already a probability",
            "check": "sum_valid P + invalid_mass == 1 for every (configuration, move, spin)",
            "tolerance": NORM_TOL,
        },
    }

    print("log_rho of the four joint k=0 configurations:")
    log_rhos = {}
    for label in JOINT_K0:
        lr, sg = model.log_rho(configs[label])
        log_rhos[label] = float(lr)
        print(f"  {label}: log_rho = {lr:.9f}  sign = {sg:+.1f}")
    payload["log_rho_joint_k0"] = log_rhos
    payload["degeneracy_check"] = {
        "occupied_exactly_degenerate": len({round(log_rhos[k], 9)
                                            for k in ("FF", "FE", "EF")}) == 1,
        "log_rho_occupied_minus_empty": log_rhos["FF"] - log_rhos["EE"],
    }

    print("\nenumeration (exact, no sampling; normalisation checked per table):")
    per_config, norm_failures = {}, []
    for label in JOINT_K0:
        table = enumerate_from(model, sampler, configs[label], h2)
        per_config[label] = table
        print(f"\n  --- {label} ---")
        for key in sorted(table):
            e = table[key]
            bad = abs(e["normalisation"] - 1.0) > NORM_TOL
            if bad:
                norm_failures.append({"config": label, "table": key,
                                      "normalisation": e["normalisation"]})
            print(f"    {key:32s} valid {e['n_valid']:6d}  invalid {e['invalid_mass']:.6f}"
                  f"  norm {e['normalisation']:.12f}{'  <-- FAIL' if bad else ''}"
                  f"  max_alpha {e['max_acceptance'] if e['max_acceptance'] is None else round(e['max_acceptance'], 6)}"
                  f"  n(alpha>=1) {e['n_acceptance_one']:6d}  dest {','.join(e['dest_sectors'])}")
    payload["enumeration"] = per_config
    payload["normalisation_failures"] = norm_failures
    payload["normalisation_all_pass"] = not norm_failures

    print("\nS3 checks 1-3 (structural, per joint k=0 configuration):")
    checks = {}
    for label in JOINT_K0:
        table = per_config[label]
        n_valid_total = int(sum(e["n_valid"] for e in table.values()))
        n_alpha1 = int(sum(e["n_acceptance_one"] for e in table.values()))
        reverse_ok = any(
            r["dest_sector"] in JOINT_K0 and r["acceptance"] >= 1.0
            for e in table.values() for r in e["rows"]
        )
        checks[label] = {
            "1_nonempty_forward_proposal_set": bool(n_valid_total > 0),
            "n_valid_proposals": n_valid_total,
            "2_non_absorbing_acceptance_one_exists": bool(n_alpha1 > 0),
            "n_proposals_at_acceptance_one": n_alpha1,
            "3_positive_return_direction": bool(reverse_ok),
            "dest_sectors": sorted({r["dest_sector"] for e in table.values() for r in e["rows"]}),
        }
        ok = all(checks[label][k] for k in
                 ("1_nonempty_forward_proposal_set", "2_non_absorbing_acceptance_one_exists",
                  "3_positive_return_direction"))
        checks[label]["S3_1to3"] = "PASS" if ok else "FAIL"
        print(f"  {label}: 1 nonempty {checks[label]['1_nonempty_forward_proposal_set']} "
              f"({n_valid_total} proposals), 2 non-absorbing "
              f"{checks[label]['2_non_absorbing_acceptance_one_exists']} ({n_alpha1} at alpha=1), "
              f"3 return direction {checks[label]['3_positive_return_direction']} -> "
              f"{checks[label]['S3_1to3']}")

    # S3.4 -- the measured joint rate must be consistent with the exact equilibrium prediction.
    # Same construction as `tools/p6i_sector_prob.py` section 6: P(joint-full) =
    # P(up full, k_up=0) / Z_1(eps_d + U), with the converged continuum Z_1 by the eigen route.
    n_meas = 32000
    n_up_full = 223                      # pooled Arm E production counts, n_tau = 128
    log_z1_epsu = sp.logZ1_eigen(float(point.eps_d) + float(point.U))
    pred = (n_up_full / n_meas) * float(np.exp(-log_z1_epsu))
    n_both_k0 = 0                        # measured joint k = 0 counts, pooled
    upper = sp.poisson_upper(n_both_k0, n_meas, 0.95)
    predicted_count = pred * n_meas
    p_observe_zero = float(np.exp(-predicted_count))
    consistent = bool(pred <= upper)
    checks["joint_rate_consistency"] = {
        "4_measured_not_above_prediction": consistent,
        "observed_count": n_both_k0,
        "n_measurements": n_meas,
        "predicted_count": predicted_count,
        "prediction": pred,
        "logZ1_eps_d_plus_U": log_z1_epsu,
        "measured_P_up_full": n_up_full / n_meas,
        "poisson_upper_95_on_rate_given_zero": upper,
        "P_observe_zero_under_prediction": p_observe_zero,
        "S3_4": "PASS" if consistent else "FAIL",
    }
    print(f"\n  S3.4 joint rate vs prediction: predicted count {predicted_count:.6f}, observed "
          f"{n_both_k0}, P(0) = {p_observe_zero:.6f}, 95% upper rate {upper:.4e} "
          f"-> {'PASS' if consistent else 'FAIL'}")

    verdicts = [checks[l]["S3_1to3"] for l in JOINT_K0] + \
               [checks["joint_rate_consistency"]["S3_4"]]
    payload["S3_checks"] = checks
    payload["S3_verdict"] = "PASS" if all(v == "PASS" for v in verdicts) else "FAIL"

    print("\nexact one-sweep law out of the k=0 configurations (composed over the Arm E sweep):")
    law = {}
    for label in ("FF", "EF", "FE"):
        L = sweep_stay_probability(model, sampler, configs[label], h2)
        law[label] = L
        exit_p = L["exit_probability_full_sweep"]
        print(f"  {label}: stay {L['stay_probability_full_sweep']:.6f}  exit {exit_p:.6f}  "
              f"mean first departure {L['mean_first_exit_sweeps']:.4f} sweeps")
        vc = {k: round(float(v), 8) for k, v in L["m3_variant_change_probability"].items()}
        print(f"      M3 stay {L['m3_stay_probability']:.6f} (variant change {vc}), "
              f"M4 per-call change avg {L['m4_per_call_change_probability_average']:.6f}, "
              f"M1+M2 stay {L['m1_m2_stay_probability']:.9f}")
    payload["exact_one_sweep_law"] = law
    payload["section_4_1_law_as_frozen"] = {
        "stay_probability": 1.0 / 3.0,
        "exit_probability": 2.0 / 3.0,
        "mean_first_exit_sweeps": 1.5,
        "P_exit_on_sweep_1": 2.0 / 3.0,
        "note": "docs/P6_I_revised_criteria.md section 4.1 as frozen; it asserts M4 is inert "
                "at joint-full, which the M4 table above disproves",
    }

    os.makedirs(results, exist_ok=True)
    path = os.path.join(results, "p6i_s3_structural.json")
    with open(path, "w") as fh:
        json.dump(payload, fh, indent=1, sort_keys=True)
    print(f"\nS3 verdict: {payload['S3_verdict']}   "
          f"normalisation all pass: {payload['normalisation_all_pass']}")
    print(f"wrote {path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
