"""P6-H Task 3/4 -- evaluate the frozen criteria C1..C7 for Arm E.

What this file is for
---------------------
`docs/P6_H_criteria.md` was written and hashed **before** Arm E was sampled.  This tool applies it
as written: no threshold is adjusted because a particular arm landed near it, and no criterion is
re-worded because the obvious reading turns out to be unflattering to an arm.

Two of the criteria turn out to be *non-discriminating at this physical point* -- the accepted Arm D
reference fails them exactly as Arm E does.  That is reported, with both arms' numbers in the same
table, rather than resolved by re-reading the criterion in whichever way makes the reference pass.

The frozen estimator is reused, not re-derived
----------------------------------------------
Every estimate here comes from `observables.observables_from_chains` / `e1.full_estimate` /
`e1.bin_jackknife` -- the same functions that produced the Arm D reference's stored numbers.  Before
any comparison is drawn, `validate_pipeline` recomputes the reference's pooled estimates from its
raw npz and requires them to match the stored values to round-off.  If that fails, nothing else is
reported: a comparison built on a mis-wired pipeline is worse than no comparison.

Sector definitions are read off the frozen criteria table, **jointly over both spins**
----------------------------------------------------------------------------------------
`docs/P6_H_criteria.md` C2 defines ``full`` as ``k_up == 0 and l_up == beta`` **and**
``k_dn == 0 and l_dn == beta`` -- the both-spins state, which is the E2-F absorbing state
``(1,1,1,1,1,1)``.  That reading is used for A1/A2/A3/A4.  The per-spin sector record
(`p6g_ladder._sector_mixture`, the convention already published in `docs/P6_E2F_transition_analysis.md`)
is computed too and reported alongside, labelled as the per-spin reading, because the two give
different answers and the difference is the finding.

Output: `results/p6h_comparison.json` only.  Nothing frozen is written.

Usage
-----
    python tools/p6h_compare.py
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

import p6_e1_run as e1  # noqa: E402
import p6g_ladder as p6g  # noqa: E402
import p6h_arm_e as ae  # noqa: E402
from observables import observables_from_chains, _weighted  # noqa: E402

__all__ = ["main", "evaluate", "joint_sectors", "N_MEAS", "A4_FRACTION"]

#: Per-chain measurement count -- the frozen A4 threshold is ``0.05 * N_MEAS``.
N_MEAS = 16000
A4_FRACTION = 0.05

#: The four observables C3/C5/C6 name, mapped to their `Observables` attribute.
OBS = {"n_up": "n_up", "n_dn": "n_dn", "D_occ": "double_occupancy",
       "M_loc^2": "local_moment_squared"}

ARM_E_NPZ = "results/p6h_arm_e_ntau128.npz"
ARM_E_JSON = "results/p6h_arm_e.json"
REF_NPZ = "results/p6g_ladder_armD_ntau128.npz"
REF_JSON = "results/p6g_ladder_armD.json"
REF_RUNG = 128
ORACLE_JSON = "docs/P6_E2_ed_oracle.json"
KERNEL_JSON = "results/p6h_kernel_verification.json"
CALIB_JSON = "results/p6h_calibration.json"
REPLAY_D_JSON = "results/p6h_replay_armD.json"

#: C6 floors, from the frozen criteria.
C6_FLOOR = {"M_loc^2": 500.0, "n_up": 100.0, "n_dn": 100.0, "D_occ": 100.0}


# ---------------------------------------------------------------------------- sector bookkeeping


def _runs(mask: np.ndarray) -> list:
    """Lengths of the maximal ``True`` runs of a boolean series."""
    ends = np.flatnonzero(np.diff(mask.astype(np.int8)) != 0) + 1
    starts = np.concatenate([[0], ends])
    stops = np.concatenate([ends, [mask.size]])
    return [int(b - a) for a, b in zip(starts, stops) if mask[a]]


def _residence_hist(runs: list) -> dict:
    """Run-length histogram as ``{length: count}``, plus the summary the C2 tests read.

    Reported because A4 is a statement about the *distribution* of residence times, not only its
    maximum: a chain that visits ``full`` once for 700 sweeps and one that makes 40 visits of ~15
    sweeps have the same occupancy fraction and completely different mixing behaviour.
    """
    if not runs:
        return {"histogram": {}, "n_runs": 0, "mean": None, "max": None, "total_occupancy": 0}
    hist = {}
    for r in runs:
        hist[int(r)] = hist.get(int(r), 0) + 1
    return {"histogram": hist, "n_runs": len(runs), "mean": float(np.mean(runs)),
            "max": int(max(runs)), "total_occupancy": int(sum(runs))}


def joint_sectors(arrays: dict, beta: float) -> dict:
    """The C2 sector table, applied to the **joint** (both-spin) configuration.

    ``total_length`` returns exactly ``beta`` or ``0.0`` when ``k = 0``, so the identification needs
    no tolerance; that identity is asserted here rather than assumed, because a tolerance would hide
    a third case if one ever appeared.
    """
    out = {}
    for i in (0, 1):
        ku = np.asarray(arrays[f"ch{i}_k_up"], dtype=np.int64)
        lu = np.asarray(arrays[f"ch{i}_l_up"], dtype=float)
        kd = np.asarray(arrays[f"ch{i}_k_dn"], dtype=np.int64)
        ld = np.asarray(arrays[f"ch{i}_l_dn"], dtype=float)

        up_full, up_empty = (ku == 0) & (lu == beta), (ku == 0) & (lu == 0.0)
        dn_full, dn_empty = (kd == 0) & (ld == beta), (kd == 0) & (ld == 0.0)
        # Every k = 0 spin is exactly full or exactly empty -- asserted, not assumed.
        assert int(((ku == 0) & ~up_full & ~up_empty).sum()) == 0, "up: k=0 is neither full nor empty"
        assert int(((kd == 0) & ~dn_full & ~dn_empty).sum()) == 0, "dn: k=0 is neither full nor empty"

        zero_both = (ku == 0) & (kd == 0)
        full = zero_both & up_full & dn_full
        empty = zero_both & up_empty & dn_empty
        single = zero_both & ((up_full & dn_empty) | (up_empty & dn_full))
        mixed = ~zero_both
        other_k0 = zero_both & ~full & ~empty & ~single

        typ = np.full(ku.size, "mixed", dtype=object)
        for name, mask in (("full", full), ("empty", empty), ("single", single),
                           ("other_k0", other_k0)):
            typ[mask] = name

        rf, re_ = _runs(full), _runs(empty)
        out[f"chain{i}"] = {
            "n": int(ku.size),
            "counts": {t: int(np.count_nonzero(typ == t))
                       for t in ("full", "empty", "single", "mixed", "other_k0")},
            "types_present": sorted(t for t in ("full", "empty", "single", "mixed", "other_k0")
                                    if int(np.count_nonzero(typ == t)) > 0),
            "enter_full": int(np.count_nonzero(~full[:-1] & full[1:])),
            "n_runs_full": len(rf),
            "max_residence_full": int(max(rf)) if rf else None,
            "mean_residence_full": float(np.mean(rf)) if rf else None,
            "enter_empty": int(np.count_nonzero(~empty[:-1] & empty[1:])),
            "n_runs_empty": len(re_),
            "max_residence_empty": int(max(re_)) if re_ else None,
            "residence_full": _residence_hist(rf),
            "residence_empty": _residence_hist(re_),
            # Per-spin k = 0 events, and the conditional mean order of the *other* spin given them.
            # These carry the mechanism behind a zero in `counts`: if the two spins' k = 0 events
            # were independent the joint count would be P_up * P_dn * n, and the conditional mean
            # says which way the correlation goes.
            "up_k0": int((ku == 0).sum()),
            "dn_k0": int((kd == 0).sum()),
            "both_k0": int(zero_both.sum()),
            "both_k0_expected_if_independent": float((ku == 0).sum() * (kd == 0).sum() / ku.size),
            "mean_k_dn_given_up_k0": (float(kd[ku == 0].mean()) if (ku == 0).any() else None),
            "mean_k_dn_given_up_not_k0": float(kd[ku != 0].mean()),
            "mean_k_up_given_dn_k0": (float(ku[kd == 0].mean()) if (kd == 0).any() else None),
            "mean_k_up_given_dn_not_k0": float(ku[kd != 0].mean()),
        }
    return out


def _pooled_joint(joint: dict) -> dict:
    """Pooled joint-sector record: type set union, summed counts, summed k = 0 events."""
    keys = ("full", "empty", "single", "mixed", "other_k0")
    n = sum(joint[k]["n"] for k in joint)
    counts = {t: sum(joint[k]["counts"][t] for k in joint) for t in keys}
    both = sum(joint[k]["both_k0"] for k in joint)
    exp = sum(joint[k]["both_k0_expected_if_independent"] for k in joint)
    return {"n": n, "counts": counts,
            "types_present": sorted(t for t in keys if counts[t] > 0),
            "enter_full": sum(joint[k]["enter_full"] for k in joint),
            "enter_empty": sum(joint[k]["enter_empty"] for k in joint),
            "max_residence_full": max((joint[k]["max_residence_full"] or 0) for k in joint) or None,
            "both_k0": both, "both_k0_expected_if_independent": exp,
            "up_k0": sum(joint[k]["up_k0"] for k in joint),
            "dn_k0": sum(joint[k]["dn_k0"] for k in joint)}


def _occupied_range(hist: np.ndarray) -> list:
    """``[min k : hist[k] > 0, max k : hist[k] > 0]`` -- the A5 quantity."""
    nz = np.nonzero(np.asarray(hist) > 0)[0]
    return [int(nz[0]), int(nz[-1])] if nz.size else [None, None]


# ---------------------------------------------------------------------------- one arm


def analyse_arm(name: str, npz_path: str, meta: dict, beta: float) -> dict:
    """Everything the criteria read, from the raw channels plus the arm's metadata block."""
    z = np.load(npz_path, allow_pickle=True)
    arrays = {k: z[k] for k in z.files}
    # The acquisition record has two shapes on disk: P6-H's arm payload carries `per_chain` at the
    # top level, the P6-G ladder nests it under `acquisition`.  Normalised here so that the two arms
    # are read by one code path -- a comparison whose two sides are parsed differently is not one.
    per_chain = meta.get("per_chain") or meta["acquisition"]["per_chain"]
    chains = p6g.chains_from_arrays(beta, arrays, per_chain)

    pooled = observables_from_chains(chains)
    series = {n: np.concatenate([np.asarray(e1.series_of(c, n), dtype=float) for c in chains])
              for n in OBS}
    estimates = {n: e1.full_estimate(getattr(pooled, OBS[n]), series[n]) for n in OBS}
    estimates["chi_loc"] = e1.full_estimate(pooled.chi_loc_segments,
                                            np.concatenate([np.asarray(e1.series_of(c, "chi_loc"),
                                                                       dtype=float)
                                                            for c in chains]))

    # Per-chain estimates and per-chain series, by the same estimator.
    per = {}
    for i, ch in enumerate(chains):
        o = observables_from_chains([ch])
        per[f"chain{i}"] = {
            n: {**e1.full_estimate(getattr(o, OBS[n]), np.asarray(e1.series_of(ch, n), dtype=float))}
            for n in OBS}
        per[f"chain{i}"]["n_negative_sign"] = int(ch.n_negative_sign)
        per[f"chain{i}"]["mean_sign"] = float(np.asarray(ch.sign, dtype=float).mean())
        per[f"chain{i}"]["series"] = {n: np.asarray(e1.series_of(ch, n), dtype=float) for n in OBS}
        per[f"chain{i}"]["sign"] = np.asarray(ch.sign, dtype=float)

    # Acceptance counters: `attempted`, `proposed` (== scored, one log_rho call each), `accepted`.
    acc = {}
    for i, ch in enumerate(chains):
        rows = {}
        for (move, spin), d in ch.acceptance_rates().items():
            rows[f"{move}/{spin}"] = {k: (int(v) if isinstance(v, (int, np.integer)) else float(v))
                                      for k, v in d.items()}
        acc[f"chain{i}"] = rows

    def _totals(rows):
        att = sum(v["attempted"] for v in rows.values())
        pro = sum(v["proposed"] for v in rows.values())
        acp = sum(v["accepted"] for v in rows.values())
        return {"attempted": att, "proposed": pro, "accepted": acp}

    scored = {f"chain{i}": _totals(acc[f"chain{i}"]) for i in range(len(chains))}
    scored["both_chains"] = {k: sum(scored[f"chain{i}"][k] for i in range(len(chains)))
                             for k in ("attempted", "proposed", "accepted")}

    # Order histograms, pooled over the chains and computed here for *both* arms the same way, so
    # A5 does not compare an arm's pooled histogram with the other arm's chain-0-only record.
    # The two chains can reach different maximum orders, so the histograms are padded to a common
    # length before summing rather than relying on their coincidence.
    k_arr = {s: [np.asarray(arrays[f"ch{i}_k_{s}"], dtype=np.int64)
                 for i in range(len(chains))] for s in ("up", "dn")}
    hist = {}
    for s in ("up", "dn"):
        width = int(max(int(a.max()) for a in k_arr[s])) + 1
        hist[s] = np.sum([np.bincount(a, minlength=width) for a in k_arr[s]], axis=0)
    order = {s: {"histogram": [int(v) for v in hist[s]],
                 "occupied_range": _occupied_range(hist[s]),
                 "min_order": int(min(int(a.min()) for a in k_arr[s])),
                 "max_order": int(max(int(a.max()) for a in k_arr[s]))}
             for s in ("up", "dn")}
    # The mean order is a *cost* variable, not a physics one: per-move cost is O(k), so an arm
    # sampling a different order distribution is not comparable per sweep.  It doubles as an
    # equilibration check, and that is the use made of it here: the two spins are symmetric under
    # the Hamiltonian at mu = 0, so at equilibrium their mean orders must agree.  A short run that
    # has not equilibrated does *not* satisfy this, which is what invalidates the 1000-sweep
    # calibration as an instrument (measured there: up/dn ratios of 0.56, 2.70, 1.66 against
    # 1.04 here) -- so recording the ratio distinguishes "this arm is more expensive" from "this
    # run had not converged".
    for s in ("up", "dn"):
        n = float(hist[s].sum())
        order[s]["mean_order"] = float(hist[s].dot(np.arange(hist[s].size)) / n)
    order["up_over_dn_mean_order"] = (order["up"]["mean_order"] / order["dn"]["mean_order"]
                                      if order["dn"]["mean_order"] else None)

    raw4 = {k: np.concatenate([np.asarray(arrays[f"ch{i}_{k}"], dtype=float)
                               for i in range(len(chains))])
            for k in ("k_up", "k_dn", "l_up", "l_dn")}
    joint = joint_sectors(arrays, beta)

    # Residence-time distributions for the *per-spin* sectors, pooled and per chain.  The per-spin
    # convention is `full = (k == 0) & (l > 0)`, the one `docs/P6_E2F_transition_analysis.md`
    # published; it is a different quantity from the joint table above and is labelled as such.
    residence = {}
    for scope, idx in [("pooled", list(range(len(chains))))] + \
            [(f"chain{i}", [i]) for i in range(len(chains))]:
        for spin in ("up", "dn"):
            k = np.concatenate([np.asarray(arrays[f"ch{i}_k_{spin}"], dtype=np.int64)
                                for i in idx])
            l = np.concatenate([np.asarray(arrays[f"ch{i}_l_{spin}"], dtype=float) for i in idx])
            zero = k == 0
            residence.setdefault(scope, {})[spin] = {
                "full": _residence_hist(_runs(zero & (l > 0.0))),
                "empty": _residence_hist(_runs(zero & (l <= 0.0)))}

    return {
        "arm": name, "sampler_class": meta.get("sampler_class"),
        "m1_repeats": meta.get("m1_repeats"), "n_chains": len(chains),
        # Timing has three shapes on disk: P6-H's arm payload carries `wall_seconds` at the top
        # level, the P6-G rung nests the acquisition record under `acquisition`, and the rung also
        # carries a `cumulative_wall_seconds` that is the ladder's running total over all rungs.
        # The cumulative figure is the wrong number and is used only as a last resort: for arm D the
        # rung's `cumulative_wall_seconds` is 115.0 s (three rungs) while the acquisition is 59.0 s.
        "wall_seconds": (meta.get("wall_seconds")
                         or (meta.get("acquisition") or {}).get("wall_seconds")
                         or meta.get("cumulative_wall_seconds")),
        "cpu_seconds": (meta.get("cpu_seconds")
                        or (meta.get("acquisition") or {}).get("cpu_seconds")),
        "estimates": estimates,
        "per_chain": {k: {**{n: per[k][n] for n in OBS},
                          "mean_sign": per[k]["mean_sign"],
                          "n_negative_sign": per[k]["n_negative_sign"]} for k in per},
        "chi2_over_chains": {n: {"ratio": float(d["ratio"]), "p": float(d["p"]),
                                 "dof": int(d["dof"]), "means": [float(x) for x in d["means"]],
                                 "errors": [float(x) for x in d["errors"]]}
                             for n, d in pooled.chi2_over_chains.items()},
        "mean_sign": float(pooled.mean_sign.value),
        "n_negative_sign": int(pooled.n_negative_sign),
        "acceptance": acc, "scored": scored,
        "order": order,
        "sectors_joint": joint, "sectors_joint_pooled": _pooled_joint(joint),
        "sectors_per_spin": p6g._sector_mixture(raw4, beta),
        "residence_per_spin": residence,
        "_series": {k: per[k]["series"] for k in per}, "_sign": {k: per[k]["sign"] for k in per},
    }


# ---------------------------------------------------------------------------- criteria


def _diff_test(arm: dict, n_bins: int = 32) -> dict:
    """C3's statistic: difference series between the chains, 32-bin jackknifed error.

    Reported next to the `hypot` form -- the form the *stored* `chi2_over_chains` uses -- so that
    the size of the difference is a measurement rather than a claim.  The frozen criterion selects
    the jackknife form; the verdict uses it.
    """
    out = {}
    keys = sorted(arm["_series"])
    s0, s1 = arm["_series"][keys[0]], arm["_series"][keys[1]]
    sg0, sg1 = arm["_sign"][keys[0]], arm["_sign"][keys[1]]
    for n in OBS:
        d = s0[n] - s1[n]
        value, err_jack = e1.bin_jackknife([d], np.ones_like(d), lambda v: v[0], n_bins=n_bins)
        e0 = _weighted(sg0, s0[n], n_bins)
        e1_ = _weighted(sg1, s1[n], n_bins)
        err_hypot = float(np.hypot(e0.error, e1_.error))
        out[n] = {
            "delta": float(value), "sigma_jackknife": float(err_jack),
            "sigma_hypot": err_hypot,
            "chi2_jackknife": float(value ** 2 / err_jack ** 2),
            "chi2_hypot": float(value ** 2 / err_hypot ** 2),
            "pull_sigma_jackknife": float(abs(value) / err_jack),
            "pull_sigma_hypot": float(abs(value) / err_hypot),
            "error_inflation_hypot_vs_jackknife": float(err_hypot / err_jack - 1.0),
            "pass": bool(abs(value) < 2.0 * err_jack),
        }
    return out


def _spin_test(arm: dict, n_bins: int = 32) -> dict:
    """C4: ``n_up - n_dn`` on the difference series, per chain and pooled."""
    out = {}
    for key in sorted(arm["_series"]):
        s = arm["_series"][key]
        sg = arm["_sign"][key]
        d = s["n_up"] - s["n_dn"]
        value, err = e1.bin_jackknife([d], np.ones_like(d), lambda v: v[0], n_bins=n_bins)
        out[key] = {"asymmetry": float(value), "sigma": float(err),
                    "pull": float(abs(value) / err), "pass": bool(abs(value) < 2.0 * err)}
    su = np.concatenate([arm["_series"][k]["n_up"] for k in sorted(arm["_series"])])
    sd = np.concatenate([arm["_series"][k]["n_dn"] for k in sorted(arm["_series"])])
    d = su - sd
    value, err = e1.bin_jackknife([d], np.ones_like(d), lambda v: v[0], n_bins=n_bins)
    out["pooled"] = {"asymmetry": float(value), "sigma": float(err),
                     "pull": float(abs(value) / err), "pass": bool(abs(value) < 2.0 * err)}
    return out


def _eta(arm: dict, convention: str = "repository") -> dict:
    """C7's session-independent efficiency ``eta = N_eff(M_loc^2) / scored proposals``.

    ``convention`` selects the ``N_eff``: the repository's estimator field ``n / (2 tau_int)``, or
    the frozen criteria's literal ``n / tau_int``.  Both are reported, because the two differ by a
    factor of two and a reader should not have to guess which one produced the verdict.
    """
    factor = 2.0 if convention == "repository" else 1.0
    n_pool = arm["estimates"]["M_loc^2"]["n_samples"]
    tau_pool = arm["estimates"]["M_loc^2"]["tau_int"]
    n_eff_pool = n_pool / (factor * tau_pool)
    scored_pool = arm["scored"]["both_chains"]["proposed"]
    per_chain = {}
    for i in range(arm["n_chains"]):
        e = arm["per_chain"][f"chain{i}"]["M_loc^2"]
        per_chain[f"chain{i}"] = {
            "n_eff_M_loc2": e["n_samples"] / (factor * e["tau_int"]),
            "scored_proposals": arm["scored"][f"chain{i}"]["proposed"],
            "eta": (e["n_samples"] / (factor * e["tau_int"]))
            / arm["scored"][f"chain{i}"]["proposed"]}
    return {"convention": convention, "n_eff_M_loc2_pooled": n_eff_pool,
            "scored_proposals_pooled": scored_pool,
            "eta_pooled": n_eff_pool / scored_pool, "per_chain": per_chain,
            "eta_mean_of_chains": float(np.mean([v["eta"] for v in per_chain.values()]))}


def evaluate(arms: dict, oracle: dict, kernel: dict, calib: dict, replay_d: dict) -> dict:
    """Apply `docs/P6_H_criteria.md` C1..C7 as written.  No threshold is adjusted here."""
    D, E = arms["D"], arms["E"]
    out = {}

    # ---- C1 -----------------------------------------------------------------
    c1c = {f"chain{i}": {"mean_sign": E["per_chain"][f"chain{i}"]["mean_sign"],
                         "n_negative_sign": E["per_chain"][f"chain{i}"]["n_negative_sign"]}
           for i in range(E["n_chains"])}
    c1 = {"a_source_diff_exactly_m1_repeats": kernel["arm_e_source_diff"],
          "b_kernel_verification_all_pass": bool(kernel["all_pass"]),
          "b_checks": kernel["checks"],
          "c_sign": c1c,
          "c_pass": all(v["n_negative_sign"] == 0 and v["mean_sign"] == 1.0 for v in c1c.values()),
          "pooled_mean_sign": E["mean_sign"], "pooled_n_negative": E["n_negative_sign"]}
    c1["pass"] = (c1["a_source_diff_exactly_m1_repeats"]["verdict"]
                  == "Arm E differs from arm D by M1_REPEATS alone"
                  and c1["b_kernel_verification_all_pass"] and c1["c_pass"])
    out["C1"] = c1

    # ---- C2 -----------------------------------------------------------------
    ref_types = set(D["sectors_joint_pooled"]["types_present"])
    a4_limit = A4_FRACTION * N_MEAS
    rows = {}
    for i in range(E["n_chains"]):
        j = E["sectors_joint"][f"chain{i}"]
        ef, ee = j["enter_full"], j["enter_empty"]
        mr = j["max_residence_full"]
        rows[f"chain{i}"] = {
            "A1_enters_full": bool(j["counts"]["full"] > 0),
            "A1_strict_transition_count": ef,
            "A1_visits_full_measurements": j["counts"]["full"],
            "A2_enters_empty": bool(j["counts"]["empty"] > 0),
            "A2_strict_transition_count": ee,
            "A3_types_present": j["types_present"],
            "A3_superset_of_reference": bool(ref_types.issubset(set(j["types_present"]))),
            "A4_max_residence_full": mr,
            "A4_limit": a4_limit,
            "A4_pass": bool(mr is None or mr < a4_limit),
            "A5_up_range": E["order"]["up"]["occupied_range"],
            "A5_dn_range": E["order"]["dn"]["occupied_range"],
        }
    a5 = {}
    for s in ("up", "dn"):
        e_rng, d_rng = E["order"][s]["occupied_range"], D["order"][s]["occupied_range"]
        a5[s] = {"arm_e": e_rng, "arm_d": d_rng,
                 "pass": bool(e_rng[0] <= d_rng[0] and e_rng[1] >= d_rng[1])}
    for key, row in rows.items():
        row["A5_pass"] = bool(a5["up"]["pass"] and a5["dn"]["pass"])
        row["pass"] = bool(row["A1_enters_full"] and row["A2_enters_empty"]
                           and row["A3_superset_of_reference"] and row["A4_pass"]
                           and row["A5_pass"])
    c2 = {"reference_types_pooled": sorted(ref_types),
          "arm_d_joint_pooled": D["sectors_joint_pooled"],
          "arm_e_joint_pooled": E["sectors_joint_pooled"],
          "arm_d_per_spin": D["sectors_per_spin"], "arm_e_per_spin": E["sectors_per_spin"],
          "a5_order_coverage": a5, "per_chain": rows,
          "pass": all(r["pass"] for r in rows.values())}
    c2["first_failure"] = next(
        (f"{k}:{c}" for k, r in sorted(rows.items())
         for c in ("A1_enters_full", "A2_enters_empty", "A3_superset_of_reference",
                   "A4_pass", "A5_pass") if not r[c]), None)
    out["C2"] = c2

    # ---- C3 -----------------------------------------------------------------
    c3 = {"arm_e": _diff_test(E), "arm_d_reference_same_statistic": _diff_test(D),
          "threshold": "|delta| < 2 * sigma_jackknife"}
    for arm_key in ("arm_e", "arm_d_reference_same_statistic"):
        c3[f"{arm_key}_failing"] = sorted(n for n, r in c3[arm_key].items() if not r["pass"])
    c3["pass"] = not c3["arm_e_failing"]
    out["C3"] = c3

    # ---- C4 -----------------------------------------------------------------
    c4 = {"arm_e": _spin_test(E), "arm_d_reference_same_statistic": _spin_test(D)}
    c4["pass"] = all(v["pass"] for v in c4["arm_e"].values())
    out["C4"] = c4

    # ---- C5 -----------------------------------------------------------------
    c5 = {}
    for n in OBS:
        ed = oracle[n]
        v = E["estimates"][n]["value"]
        s = E["estimates"][n]["error"]
        c5[n] = {"arm_e": v, "sigma": s, "ed": ed, "delta": v - ed,
                 "z": (v - ed) / s, "pass": bool(abs((v - ed) / s) < 2.0)}
    c5["pass"] = all(v["pass"] for k, v in c5.items() if k in OBS)
    out["C5"] = c5

    # ---- C6 -----------------------------------------------------------------
    c6 = {}
    for i in range(E["n_chains"]):
        c6[f"chain{i}"] = {n: {"n_eff": E["per_chain"][f"chain{i}"][n]["n_eff"],
                               "tau_int": E["per_chain"][f"chain{i}"][n]["tau_int"],
                               "floor": C6_FLOOR[n],
                               "pass": bool(E["per_chain"][f"chain{i}"][n]["n_eff"] >= C6_FLOOR[n])}
                           for n in OBS}
    c6["pass"] = all(v["pass"] for k, row in c6.items() if k.startswith("chain")
                     for v in row.values())
    out["C6"] = c6

    # ---- C7 -----------------------------------------------------------------
    eta_e = _eta(E, "repository")
    eta_d = _eta(D, "repository")
    eta_e_lit = _eta(E, "criteria_literal")
    eta_d_lit = _eta(D, "criteria_literal")
    c7 = {"eta_arm_e": eta_e, "eta_arm_d_reference": eta_d,
          "eta_arm_e_criteria_literal": eta_e_lit, "eta_arm_d_reference_criteria_literal": eta_d_lit,
          "ratio_eta_E_over_D": eta_e["eta_pooled"] / eta_d["eta_pooled"],
          "ratio_eta_E_over_D_literal": eta_e_lit["eta_pooled"] / eta_d_lit["eta_pooled"],
          "ratio_eta_E_over_D_mean_of_chains":
              eta_e["eta_mean_of_chains"] / eta_d["eta_mean_of_chains"],
          "pass": bool(eta_e["eta_pooled"] >= eta_d["eta_pooled"]),
          "pass_mean_of_chains": bool(eta_e["eta_mean_of_chains"] >= eta_d["eta_mean_of_chains"]),
          "acceptance_rates_arm_e": E["acceptance"], "acceptance_rates_arm_d": D["acceptance"],
          "wall_seconds_arm_e": E["wall_seconds"], "wall_seconds_arm_d": D["wall_seconds"],
          "same_session_calibration": calib,
          "same_session_replay_arm_d": replay_d}
    c7["pass"] = bool(c7["pass"] and c7["pass_mean_of_chains"])
    out["C7"] = c7

    out["verdict"] = _verdict(out)
    return out


def _verdict(criteria: dict) -> dict:
    """The frozen overall rule.  The first failing criterion is named, in order C1..C7."""
    order = ("C1", "C2", "C3", "C4", "C5", "C6", "C7")
    failing = [c for c in order if not criteria[c]["pass"]]
    names = {"C1": "detailed balance and reversibility", "C2": "sector accessibility",
             "C3": "independent-chain consistency", "C4": "spin symmetry",
             "C5": "local-moment accuracy against ED", "C6": "effective sample size",
             "C7": "computational efficiency"}
    if not failing:
        return {"verdict": "PASS", "failing": [],
                "reason": "C1-C7 all pass."}
    return {"verdict": "FAIL", "failing": failing,
            "first_failing_criterion": failing[0],
            "first_failing_name": names[failing[0]],
            "reason": f"{failing[0]} ({names[failing[0]]}) fails; C3/C7's per-arm tables and C2's "
                      "joint-sector counts show whether the accepted Arm D reference fails the same "
                      "criterion, which is a property of the criterion rather than of Arm E."}


# ---------------------------------------------------------------------------- pipeline check


def validate_pipeline(ref_meta: dict, recomputed: dict) -> dict:
    """Recompute the Arm D reference from its raw npz; require the stored numbers back.

    The stored `estimates` come from `observables._weighted` (value, bin-jackknife error, tau_int,
    n_eff).  Reproducing them proves the array -> chain -> observable wiring is the reference's own,
    which is what licenses every Arm E number below.
    """
    rows, worst_v, worst_e = {}, 0.0, 0.0
    for n in OBS:
        stored, got = ref_meta["estimates"][n], recomputed["estimates"][n]
        dv = abs(got["value"] - stored["value"])
        de = abs(got["error"] - stored["error"])
        dn = abs(got["n_eff"] - stored["n_eff"])
        dt = abs(got["tau_int"] - stored["tau_int"])
        worst_v, worst_e = max(worst_v, dv), max(worst_e, de)
        rows[n] = {"stored_value": stored["value"], "recomputed_value": got["value"],
                   "abs_value_difference": dv, "abs_error_difference": de,
                   "abs_n_eff_difference": dn, "abs_tau_int_difference": dt}
    ok = worst_v < 1e-12 and worst_e < 1e-12
    return {"per_observable": rows, "worst_value_difference": worst_v,
            "worst_error_difference": worst_e, "pass": bool(ok)}


# ---------------------------------------------------------------------------- driver


def main(argv=None) -> int:
    results = os.path.join(_ROOT, "results")
    ref_all = json.load(open(os.path.join(_ROOT, REF_JSON), encoding="utf-8"))
    ref_meta = [r for r in ref_all["rungs"] if r["n_tau"] == REF_RUNG][0]
    arm_e_meta = json.load(open(os.path.join(_ROOT, ARM_E_JSON), encoding="utf-8"))
    kernel = json.load(open(os.path.join(_ROOT, KERNEL_JSON), encoding="utf-8"))
    calib = json.load(open(os.path.join(_ROOT, CALIB_JSON), encoding="utf-8"))
    replay_d = json.load(open(os.path.join(_ROOT, REPLAY_D_JSON), encoding="utf-8"))
    oracle_doc = json.load(open(os.path.join(_ROOT, ORACLE_JSON), encoding="utf-8"))
    oracle = oracle_doc["ed_observables"]
    beta = float(arm_e_meta["beta"])

    print("P6-H Task 3/4 -- criteria C1..C7 against the Arm D reference and the ED oracle\n")
    arms = {"D": analyse_arm("D", os.path.join(_ROOT, REF_NPZ), ref_meta, beta),
            "E": analyse_arm("E", os.path.join(_ROOT, ARM_E_NPZ), arm_e_meta, beta)}

    val = validate_pipeline(ref_meta, arms["D"])
    print(f"pipeline validation (Arm D recomputed from raw npz vs stored): "
          f"worst |dvalue| = {val['worst_value_difference']:.3e}, "
          f"worst |derror| = {val['worst_error_difference']:.3e}  -> "
          f"{'PASS' if val['pass'] else 'FAIL'}")
    if not val["pass"]:
        print("REFUSING to compare: the pipeline does not reproduce the reference.")
        return 1

    print(f"\n{'obs':8} {'arm E':>20} {'arm D':>20} {'ED oracle':>12}")
    for n in OBS:
        e, d = arms["E"]["estimates"][n], arms["D"]["estimates"][n]
        print(f"{n:8} {e['value']:12.6f}+-{e['error']:.6f} {d['value']:12.6f}+-{d['error']:.6f} "
              f"{oracle[n]:12.6f}")
    print(f"{'chi_loc':8} {arms['E']['estimates']['chi_loc']['value']:12.6f}"
          f"+-{arms['E']['estimates']['chi_loc']['error']:.6f} "
          f"{arms['D']['estimates']['chi_loc']['value']:12.6f}"
          f"+-{arms['D']['estimates']['chi_loc']['error']:.6f} {oracle['chi_loc']:12.6f}")

    crit = evaluate(arms, oracle, kernel, calib, replay_d)
    for name in ("C1", "C2", "C3", "C4", "C5", "C6", "C7"):
        print(f"  {name}: {'PASS' if crit[name]['pass'] else 'FAIL'}")
    v = crit["verdict"]
    print(f"\nVERDICT: {v['verdict']}"
          + (f"  first failing: {v['first_failing_criterion']} ({v['first_failing_name']})"
             if v["failing"] else ""))

    payload = {
        "experiment": "P6-H", "task": "Task 3/4 -- comparison and statistical decision",
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "point": [float(arm_e_meta["point"][0]), float(arm_e_meta["point"][1])],
        "n_tau": int(arm_e_meta["n_tau"]), "beta": beta,
        "inputs": {k: e1.sha256_file(os.path.join(_ROOT, k))
                   for k in (ARM_E_NPZ, ARM_E_JSON, REF_NPZ, REF_JSON, ORACLE_JSON, KERNEL_JSON,
                             CALIB_JSON, REPLAY_D_JSON, "docs/P6_H_criteria.md")},
        "ed_oracle": {k: oracle[k] for k in ("M_loc^2", "n_up", "n_dn", "D_occ", "chi_loc")},
        "pipeline_validation": val,
        "arms": {k: {kk: vv for kk, vv in v.items() if not kk.startswith("_")}
                 for k, v in arms.items()},
        "criteria": crit,
        "verdict": v,
    }
    path = os.path.join(results, "p6h_comparison.json")
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(e1.plain(payload), fh, indent=2, sort_keys=True)
        fh.flush()
        os.fsync(fh.fileno())
    print(f"\nwrote {e1.rel_to_root(path)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
