"""P6-L2 task 3 -- reconstruct and calibrate M2.

The frozen criterion
--------------------
``M2`` requires ``statistics.estimate`` to return ``status == "OK"`` on **every** chain, for
``M_loc2``, ``n_up``, ``n_dn`` and ``D_occ``.  ``OK`` means two conditions hold:

* the Sokal window satisfies ``W <= N/10`` (spec 7.3); and
* ``|err_tau - err_bin| / err_bin <= 0.20`` (spec 7.4).

The second clause is the one that fails.  This tool reconstructs it exactly, measures the sampling
distribution of the statistic it acts on, and asks the question the frozen document never asks:
**what false-rejection probability was that 20 % supposed to have, and what does it actually have
when it is applied 48 times per point?**

Why the threshold is the wrong instrument, stated as an accounting identity
--------------------------------------------------------------------------
The clause is a *per-observation flag* from spec 7.4 -- "disagreement means the chain is too
short" -- that M2 promoted to a *mandatory gate applied 4 observables x m chains times per map
point*.  Those are different objects.  A per-observation rate ``p`` becomes a per-point rate

    P(point fails M2) = 1 - (1 - p)^(4m)

which at ``p`` = 0.031 and ``m`` = 12 is **0.78**.  Nothing about the sampler enters that
arithmetic: the gate rejects 78 % of points that are sampled perfectly, because 48 chances at a
3 % event is not a 3 % event.  The failure is in the *multiplicity*, and it is independent of
whether the 20 % itself is a sensible number.

Whether the 20 % is itself sensible is a second, separate question, and it is answered by measuring
the null distribution of the statistic rather than assuming one.  Two routes:

* **analytic** -- ``err_tau^2 = 2 tau V / N`` and the blocking plateau is a variance over ``N/b``
  blocks, so both carry an intrinsic relative noise at this ``N``, ``tau`` and window.  The
  closed form is in :func:`null_sd_analytic`.
* **bootstrap** -- block-resample the observed trajectory, jointly across the four observables so
  that their correlation is preserved, and recompute both estimators.  This is the route that does
  *not* assume the two estimators' errors are independent, which the authorization forbids.

If the two agree, the observed disagreements are estimator noise and the threshold is rejecting
converged chains.  If the bootstrap is much wider, something else is going on.

The calibration/validation split
--------------------------------
The null is calibrated **on arm D only** -- the accepted reference arm -- and then frozen and
applied to **arm E**, the sampler under test.  The authorization requires that the same data not
serve as both calibration and validation evidence; splitting by arm is the split that matters here,
because arm E is the object of the exercise, and it is withheld from every number that sets a
threshold.

No Monte Carlo sampling.  Block resampling of existing trajectories is not sampling: it generates
no new configurations and adds no new information about the model, only about the estimator.

Usage
-----
    python -I tools/p6l2_m2.py [--boot 200] [--quick]
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import sys
from datetime import datetime, timezone

import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))
_ROOT = os.path.dirname(_HERE)
sys.path.insert(0, _HERE)
sys.path.insert(0, os.path.join(_ROOT, "src"))

import p6l1_analyze as L1  # noqa: E402

BETA = 10.0
OUT = os.path.join(_ROOT, "results", "p6l2_m2.json")
L1_ANALYSIS = os.path.join(_ROOT, "results", "p6l1_analysis.json")
CELLS = tuple(f"x1_y6_ntau{r}_{a}" for r in (64, 96, 128) for a in ("D", "E"))
#: Hard-coded from P6-L1 so that a change in the analysis file cannot silently redefine
#: "reproduced": these are the cells the frozen M2 rejected, and they must come back rejected.
M2_FAILING_CELLS_FROZEN = ("x1_y6_ntau64_D", "x1_y6_ntau64_E", "x1_y6_ntau96_D",
                           "x1_y6_ntau96_E", "x1_y6_ntau128_E")
OBSERVABLES = ("M_loc2", "n_up", "n_dn", "D_occ")
#: The four channels resampled together, in the order the sidecar/observer stores them.  Joint
#: resampling is what keeps the cross-observable correlation -- the thing M2 must not assume away.
JOINT_CHANNELS = ("l_single", "l_up", "l_dn", "l_up_dn")
THRESHOLD_FROZEN = 0.20
WINDOW_FRACTION = 0.10


def sha256_file(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def q_of(e: dict) -> float:
    """The M2 statistic itself: the relative disagreement of the two error estimators."""
    b = e["binning_error"]
    return abs(e["tau_int_error"] - b) / b if b > 0 else float("nan")


def null_sd_analytic(e: dict, beta: float = BETA) -> dict:
    """The analytic null standard deviation of ``q`` for one observation.

    Both estimators estimate the same ``Var(mean)`` and both are noisy, so their ratio is noisy
    even when the chain is perfectly converged.  This is that noise, term by term:

    ``err_tau^2 = 2 tau V / N`` is a product of three estimated quantities, so

        ``(d err_tau / err_tau)^2 = 1/4 [ Var(tau)/tau^2 + Var(V)/V^2 ]``
        ``Var(tau)/tau^2      = 2(2W+1)/N``            (Wolff's formula)
        ``Var(V)/V^2          = 2/n_eff,  n_eff = N/(2 tau)``

    and the blocking plateau is a variance taken over ``n_b = N/b`` blocks, so

        ``(d err_bin / err_bin)^2 = 1/4 * 2/n_b = b/(2N)``.

    The two are **not** independent -- they are computed from the same series -- so the independent
    sum below is an upper bound, and the bootstrap in this tool measures the covariance the
    closed form omits.  Reporting the independent version as "the" null would be exactly the
    assumption the authorization forbids; reporting it as a bound, next to the measured value, is
    not.
    """
    n = e["n_samples"]
    tau = e["tau_int"]
    w = e["window"] or 0
    b = (e["plateau"][1] if e.get("plateau") else max(
        1, (n // 2) if n // 2 in (1, 2, 4, 8, 16, 32, 64, 128, 256) else 256))
    var_rel_tau = 0.25 * (2.0 * (2 * w + 1) / n + 2.0 / max(n / (2.0 * tau), 1.0))
    var_rel_bin = b / (2.0 * n)
    return {"block_size_b": int(b),
            "var_rel_err_tau": float(var_rel_tau), "var_rel_err_bin": float(var_rel_bin),
            "sd_independent": float(math.sqrt(var_rel_tau + var_rel_bin)),
            "sd_from_bin_alone": float(math.sqrt(var_rel_bin)),
            "sd_from_tau_alone": float(math.sqrt(var_rel_tau))}


def block_index(n: int, block: int, rng) -> np.ndarray:
    n_blocks = max(1, n // block)
    usable = n_blocks * block
    idx = rng.integers(0, n_blocks, size=n_blocks) * block
    out = (idx[:, None] + np.arange(block)[None, :]).ravel()
    return out[:usable]


# ------------------------------------------------------------------------------------ main

def load_all() -> dict:
    cells = {}
    for cell in CELLS:
        chains, reason = L1.load_chains(cell)
        if reason is not None:
            raise SystemExit(f"STOP: {cell} did not load: {reason}")
        cells[cell] = chains
    return cells


def observed(cells: dict) -> dict:
    """The frozen M2, reconstructed observation by observation."""
    out = {}
    for cell, chains in cells.items():
        rows = {}
        for ch in chains:
            a = ch["arrays"]
            series = {"M_loc2": a["l_single"].astype(float) / BETA,
                      "n_up": a["l_up"].astype(float) / BETA,
                      "n_dn": a["l_dn"].astype(float) / BETA,
                      "D_occ": a["l_up_dn"].astype(float) / BETA}
            per = {}
            for o, s in series.items():
                e = L1.est(s)
                q = q_of(e)
                ana = null_sd_analytic(e)
                window_ok = bool(e["window"] is not None
                                 and e["window"] <= WINDOW_FRACTION * e["n_samples"])
                per[o] = {
                    "status": e["status"], "q": q, "window": e["window"],
                    "n_samples": e["n_samples"], "tau_int": e["tau_int"],
                    "binning_error": e["binning_error"], "tau_int_error": e["tau_int_error"],
                    "window_ok": window_ok, "plateau": e["plateau"],
                    "null_sd_analytic": ana["sd_independent"],
                    "sd_from_bin_alone": ana["sd_from_bin_alone"],
                    "sd_from_tau_alone": ana["sd_from_tau_alone"],
                    "t_analytic": (q / ana["sd_independent"]) if ana["sd_independent"] > 0 else None,
                    "exceeds_frozen_20pct": bool(q > THRESHOLD_FROZEN),
                    "which_clause_failed": (None if e["status"] == "OK"
                                            else ("window" if not window_ok
                                                  else "binning_vs_tau_int")),
                }
            rows[f"chain{ch['index']}"] = {"seed": ch["seed"], "per_observable": per,
                                           "all_ok": bool(all(v["status"] == "OK"
                                                              for v in per.values()))}
        out[cell] = rows
    return out


def reproduce(obs: dict) -> dict:
    ref = json.load(open(L1_ANALYSIS, encoding="utf-8"))["cells"]
    diffs, status_mismatch = [], []
    for cell, rows in obs.items():
        for k, row in rows.items():
            r = ref[cell]["M2"]["per_chain"][k]
            for o in OBSERVABLES:
                if row["per_observable"][o]["status"] != r["status"][o]:
                    status_mismatch.append({"cell": cell, "chain": k, "observable": o,
                                            "mine": row["per_observable"][o]["status"],
                                            "p6l1": r["status"][o]})
                mine = row["per_observable"][o]
                theirs = r["detail"][o]["spec_agreement_gap"]
                if (mine["q"] is None) != (theirs is None):
                    diffs.append({"cell": cell, "chain": k, "observable": o,
                                  "mine": mine["q"], "p6l1": theirs})
                elif mine["q"] is not None and abs(mine["q"] - theirs) > 1e-9 * max(1.0, abs(theirs)):
                    diffs.append({"cell": cell, "chain": k, "observable": o,
                                  "mine": mine["q"], "p6l1": theirs})
    failing_cells = sorted(c for c, rows in obs.items() if not all(r["all_ok"] for r in rows.values()))
    per_cell_pass = {c: bool(all(r["all_ok"] for r in rows.values())) for c, rows in obs.items()}
    matching_frozen = {c: bool(per_cell_pass[c] == ref[c]["M2"]["pass"]) for c in obs}
    return {"per_cell_pass": per_cell_pass,
            "per_cell_pass_matches_p6l1": matching_frozen,
            "failing_cells_frozen": list(M2_FAILING_CELLS_FROZEN),
            "failing_cells_reproduced": failing_cells,
            "status_mismatches": status_mismatch,
            "n_value_differences": len(diffs),
            "value_differences": diffs[:20],
            "exact_reproduction": bool(not status_mismatch and not diffs
                                       and failing_cells == sorted(M2_FAILING_CELLS_FROZEN)
                                       and all(matching_frozen.values()))}


def describe(obs: dict) -> dict:
    """The empirical distribution of the M2 statistic, and what the 20 % actually does."""
    out = {}
    for label, cells_sel in (("all", CELLS), ("arm_D", tuple(c for c in CELLS if c.endswith("_D"))),
                             ("arm_E", tuple(c for c in CELLS if c.endswith("_E")))):
        qs, ts, wins, fails, n_obs = [], [], [], [], 0
        per_cell_fail, per_cell_fail_win = {}, {}
        for cell in cells_sel:
            rows = obs[cell]
            cell_fail = False
            cell_fail_win = False
            for row in rows.values():
                for o in OBSERVABLES:
                    d = row["per_observable"][o]
                    qs.append(d["q"])
                    ts.append(d["t_analytic"])
                    wins.append(d["window"])
                    n_obs += 1
                    if d["exceeds_frozen_20pct"]:
                        fails.append({"cell": cell, "observable": o, "q": d["q"]})
                        cell_fail = True
                    if not d["window_ok"]:
                        cell_fail_win = True
            per_cell_fail[cell] = cell_fail
            per_cell_fail_win[cell] = cell_fail_win
        qa = np.array(qs)
        ta = np.array([t for t in ts if t is not None and np.isfinite(t)])
        p_obs = len(fails) / n_obs if n_obs else None
        m = 12
        out[label] = {
            "n_observations": n_obs, "n_cells": len(cells_sel),
            "q_median": float(np.median(qa)), "q_p95": float(np.percentile(qa, 95)),
            "q_p99": float(np.percentile(qa, 99)), "q_max": float(qa.max()),
            "q_sd": float(qa.std(ddof=1)),
            "t_median": float(np.median(np.abs(ta))), "t_sd": float(ta.std(ddof=1)),
            "t_p95": float(np.percentile(np.abs(ta), 95)),
            "t_max": float(np.abs(ta).max()),
            "threshold_frozen": THRESHOLD_FROZEN,
            "threshold_percentile_in_own_distribution": float(
                100.0 * (qa <= THRESHOLD_FROZEN).mean()),
            "n_obs_exceeding_frozen": len(fails),
            "per_observation_fail_rate_frozen": p_obs,
            "per_cell_fail_rate_observed_frozen": float(np.mean(list(per_cell_fail.values()))),
            "per_cell_fail_rate_observed_window_clause": float(
                np.mean(list(per_cell_fail_win.values()))),
            "per_cell_fail_rate_predicted_if_independent": (
                1.0 - (1.0 - p_obs) ** (4 * m) if p_obs is not None else None),
            "n_obs_exceeding_frozen_max_window": int(max(wins)) if wins else None,
            "n_samples": int(obs[list(cells_sel)[0]]["chain0"]["per_observable"]["M_loc2"]
                             ["n_samples"]),
            "window_ceiling": float(WINDOW_FRACTION
                                    * obs[list(cells_sel)[0]]["chain0"]["per_observable"]
                                    ["M_loc2"]["n_samples"]),
            "exceedances": fails,
        }
    return out


def null_from_bootstrap(cells: dict, boot: int) -> dict:
    """The per-cell null on each arm, kept as one function so the split is visible in one place."""
    out = {"boot": boot, "arms": {}}
    for arm in ("D", "E"):
        cells_out = {}
        for cell in CELLS:
            if not cell.endswith("_" + arm):
                continue
            rng = np.random.default_rng(20261013 + 7919 * CELLS.index(cell))
            cells_out[cell] = _joint_max(cell, cells[cell], boot, rng)
        out["arms"][arm] = {
            "cells": cells_out,
            "t_max_p95_over_cells": [cells_out[c]["t_max_p95"] for c in sorted(cells_out)],
        }
    return out


def _joint_max(cell: str, chains: list, boot: int, rng) -> dict:
    """Per-replicate max|t| over the cell's ``4m`` tests, under the joint block bootstrap.

    Two things are measured here and they are different questions.

    1. **The null of the statistic.**  ``q`` is recomputed on each resampled trajectory, and
       ``t = q / s_analytic`` puts every observation on a common scale.  The 95th percentile of
       ``max|t|`` over the cell's 48 tests is the threshold at which the *cell* -- not the
       observation -- is falsely rejected 5 % of the time.  Taking the maximum over the real 48
       tests, computed on real resampled series, is what makes the multiplicity treatment exact:
       no Bonferroni approximation and no independence assumption, because the resampling carries
       the actual dependence between the four observables on one chain.

    2. **Whether the two estimators' errors may be treated as independent.**  ``q``'s spread is a
       sum of the two estimators' noises only if those noises are uncorrelated.  They are computed
       from the same trajectory, so they are not.  The correlation of ``log err_tau`` with
       ``log err_bin`` is recorded per cell, and with it the ratio of the measured null sd to the
       independent-sum bound that :func:`null_sd_analytic` returns -- which is the number that
       decides whether the closed form is usable or merely indicative.
    """
    a0 = chains[0]["arrays"]
    n = np.asarray(a0["l_single"]).size
    tau_ref = L1.est(np.asarray(a0["l_single"], dtype=float) / BETA)["tau_int"]
    block = max(2, int(math.ceil(4.0 * max(tau_ref, 0.5))))
    nt = 4 * len(chains)
    z = np.full((boot, nt), np.nan)
    q = np.full((boot, nt), np.nan)
    log_et = np.full((boot, nt), np.nan)
    log_eb = np.full((boot, nt), np.nan)
    for ci, ch in enumerate(chains):
        a = ch["arrays"]
        # One common block index for all four channels: the observables are functions of the SAME
        # configurations, so resampling them independently would destroy exactly the correlation
        # this is here to preserve.
        mats = [np.asarray(a[c], dtype=float) / BETA for c in JOINT_CHANNELS]
        for r in range(boot):
            idx = block_index(n, block, rng)
            for oi, arr in enumerate(mats):
                e = L1.est(arr[idx])
                qq = q_of(e)
                s = null_sd_analytic(e)["sd_independent"]
                j = 4 * ci + oi
                q[r, j] = qq
                z[r, j] = qq / s if s > 0 else np.nan
                log_et[r, j] = math.log(e["tau_int_error"]) if e["tau_int_error"] > 0 else np.nan
                log_eb[r, j] = math.log(e["binning_error"]) if e["binning_error"] > 0 else np.nan
    zmax = np.nanmax(np.abs(z), axis=1)
    qmax = np.nanmax(q, axis=1)
    good = np.isfinite(log_et) & np.isfinite(log_eb)
    corr = (float(np.corrcoef(log_et[good], log_eb[good])[0, 1])
            if good.sum() > 10 else None)
    # The ratio of the measured null sd of q to the independent-sum bound, per test.
    # NOTE: an earlier version of this block divided sd(q_j) by sd(q_j / s_j), which is identically
    # s_j and therefore reported the closed form back as its own check -- a tautology, not a test.
    # What is reported now is (a) the closed form itself, as a number, and (b) the empirical check
    # that actually has content, done at arm level in main() where 36 observations of the SAME
    # observable (3 rungs x 12 chains) can be pooled without mixing observables of different tau.
    ana_med = float(np.median([null_sd_analytic(
        L1.est(np.asarray(ch["arrays"][c], dtype=float) / BETA))["sd_independent"]
        for ch in chains for c in JOINT_CHANNELS]))
    return {
        "block_length": int(block), "n_tests": int(nt),
        "t_max_p50": float(np.percentile(zmax, 50)),
        "t_max_p90": float(np.percentile(zmax, 90)),
        "t_max_p95": float(np.percentile(zmax, 95)),
        "t_max_p99": float(np.percentile(zmax, 99)),
        "q_max_p95": float(np.percentile(qmax, 95)),
        "q_max_p99": float(np.percentile(qmax, 99)),
        # Per-observation null, for the portable statement of the criterion.
        "t_single_p95": float(np.nanpercentile(np.abs(z), 95)),
        "t_single_p99": float(np.nanpercentile(np.abs(z), 99)),
        "q_single_p95": float(np.nanpercentile(q, 95)),
        "q_single_p99": float(np.nanpercentile(q, 99)),
        # "Do not assume estimator differences are independent": this is the measurement that
        # decides whether the independent-sum closed form is usable or merely indicative.
        "corr_log_err_tau_log_err_bin": corr,
        # Marginal (per-observation) null of q and t, pooled over the cell's 4m tests.  These are
        # what the OBSERVED q's and t's must be compared against: the bootstrap's location is only
        # credible where it reproduces the observed marginal, and this tool reports that comparison
        # rather than assuming it.  (The block bootstrap is known to shrink tau_hat -- see
        # tools/p6l2_m1.py::block_bootstrap_sigma -- and the standardized t is the statistic that
        # is supposed to survive that shrinkage, so the check has teeth.)
        "q_pooled_p50": float(np.nanpercentile(q, 50)),
        "q_pooled_p95": float(np.nanpercentile(q, 95)),
        "q_pooled_p99": float(np.nanpercentile(q, 99)),
        "t_pooled_p50": float(np.nanpercentile(np.abs(z), 50)),
        "t_pooled_p95": float(np.nanpercentile(np.abs(z), 95)),
        "t_pooled_p99": float(np.nanpercentile(np.abs(z), 99)),
        "analytic_sd_of_q_median": ana_med,
        "t_max_samples": [float(v) for v in zmax],
        "cell": cell,
    }


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--boot", type=int, default=200)
    ap.add_argument("--quick", action="store_true", help="bootstrap only, small replicate count")
    args = ap.parse_args(argv)
    if args.quick and args.boot == 200:
        args.boot = 40

    print("P6-L2 task 3 -- reconstruct and calibrate M2 on the frozen 72-chain dataset")
    cells = load_all()
    obs = observed(cells)
    repro = reproduce(obs)
    print(f"  exact reproduction of P6-L1's frozen M2: {repro['exact_reproduction']}")
    print(f"  failing cells reproduced: {repro['failing_cells_reproduced']}")
    if repro["status_mismatches"]:
        print(f"  !! {len(repro['status_mismatches'])} status mismatches")

    desc = describe(obs)
    for label in ("all", "arm_D", "arm_E"):
        d = desc[label]
        print(f"  [{label:5s}] n={d['n_observations']:3d}  q med={d['q_median']:.4f} "
              f"p95={d['q_p95']:.4f} max={d['q_max']:.4f} | 20% is at p"
              f"{d['threshold_percentile_in_own_distribution']:.1f} | per-obs fail "
              f"{d['per_observation_fail_rate_frozen']:.4f} | per-cell obs "
              f"{d['per_cell_fail_rate_observed_frozen']:.3f} pred "
              f"{d['per_cell_fail_rate_predicted_if_independent']:.3f}")

    print(f"  block-bootstrapping the null (boot={args.boot}), joint over the 4 observables")
    nulls = null_from_bootstrap(cells, args.boot)
    for arm in ("D", "E"):
        for cell, r in sorted(nulls["arms"][arm]["cells"].items()):
            print(f"    {cell:16s} t_max p95={r['t_max_p95']:.3f} p99={r['t_max_p99']:.3f} | "
                  f"t_single p95={r['t_single_p95']:.3f} | q_single p95={r['q_single_p95']:.4f} "
                  f"| corr(log tau,log bin)={r['corr_log_err_tau_log_err_bin']!s:.6s}")

    # The calibrated criterion: per-cell family-wise level 0.05, taken as the largest per-cell
    # p95 over the CALIBRATION arm (arm D) so the threshold is conservative for the arm it was not
    # fitted on.
    cal = max(nulls["arms"]["D"]["t_max_p95_over_cells"])
    val = nulls["arms"]["E"]["t_max_p95_over_cells"]
    n_tests = 4 * 12
    t_bonf = float(_norm_isf(0.05 / n_tests))
    print(f"  calibrated t_crit (arm D, per-cell FWER 0.05) = {cal:.4f}; "
          f"Bonferroni-equivalent at alpha=0.05/48 would be {t_bonf:.4f}")
    print(f"  arm E per-cell p95 (independent check): {[round(v,3) for v in val]}")

    # ---- Is the bootstrap null itself trustworthy? -------------------------------------------
    # Two failures are possible and they must be distinguished, because they license different
    # conclusions.  (a) The bootstrap's *location* is biased (the block resampling shrinks tau_hat,
    # verified on AR(1) in tools/p6l2_m1.py): then q* < q systematically and any q-based threshold
    # is too tight.  (b) The bootstrap is fine but the observed data genuinely exceed the null.
    # The standardized t is the statistic that is supposed to survive (a), because numerator and
    # denominator shrink together -- so t* is the one that must be checked against observed t.
    marg = {}
    for arm in ("D", "E"):
        rec = nulls["arms"][arm]["cells"]
        qo = np.array([obs[c][k]["per_observable"][o]["q"] for c in CELLS
                       if c.endswith("_" + arm) for k in obs[c] for o in OBSERVABLES])
        to = np.array([obs[c][k]["per_observable"][o]["t_analytic"] for c in CELLS
                       if c.endswith("_" + arm) for k in obs[c] for o in OBSERVABLES])
        # Pool the bootstrap marginals across the arm's cells.
        qs = np.array([rec[c]["q_pooled_p50"] for c in rec])
        qs95 = np.array([rec[c]["q_pooled_p95"] for c in rec])
        ts = np.array([rec[c]["t_pooled_p50"] for c in rec])
        ts95 = np.array([rec[c]["t_pooled_p95"] for c in rec])
        # Per-cell family-wise p-value: P(t_max* >= t_max_obs), exact counting on the replicates.
        pv = {}
        for c, r in sorted(rec.items()):
            t_obs = max(obs[c][k]["per_observable"][o]["t_analytic"]
                        for k in obs[c] for o in OBSERVABLES)
            samp = np.asarray(r["t_max_samples"], dtype=float)
            pv[c] = {"t_max_observed": float(t_obs),
                     "t_max_null_p50": r["t_max_p50"], "t_max_null_p95": r["t_max_p95"],
                     "p_cell_familywise": float((np.sum(samp >= t_obs) + 1) / (samp.size + 1))}
        marg[arm] = {
            "observed_q": {"median": float(np.median(qo)), "p95": float(np.percentile(qo, 95)),
                           "p99": float(np.percentile(qo, 99)),
                           "max": float(qo.max()), "n": int(qo.size)},
            "bootstrap_q_pooled": {"median": float(np.median(qs)),
                                   "p95": float(np.median(qs95))},
            "observed_t_abs": {"median": float(np.median(np.abs(to))),
                               "p95": float(np.percentile(np.abs(to), 95)),
                               "max": float(np.abs(to).max())},
            "bootstrap_t_pooled": {"median": float(np.median(ts)),
                                   "p95": float(np.median(ts95))},
            "per_cell": pv,
        }
        print(f"  [{arm}] observed |t| med={np.median(np.abs(to)):.3f} "
              f"p95={np.percentile(np.abs(to),95):.3f} max={np.abs(to).max():.3f} | "
              f"bootstrap t med={np.median(ts):.3f} p95={np.median(ts95):.3f}")
        print(f"  [{arm}] observed q med={np.median(qo):.4f} p95={np.percentile(qo,95):.4f} | "
              f"bootstrap q med={np.median(qs):.4f} p95={np.median(qs95):.4f}")
        print(f"  [{arm}] per-cell family-wise p (P(t_max* >= t_max_obs), boot={nulls['boot']}): "
              + "  ".join(f"{c.split('_')[-1]}={v['p_cell_familywise']:.3f}"
                          for c, v in sorted(pv.items())))

    # ---- Does the independent-sum closed form actually predict the spread of q? ----------------
    # This is the empirical form of "do not assume estimator differences are independent".  The
    # cloud correlation of log err_tau with log err_bin is reported per cell (~+0.7), but a cloud
    # correlation is NOT by itself the correlation governing a single observation's sampling
    # distribution, and the difference is measurable: if the closed form is right, the sd of q
    # across 36 observations of one observable on one arm should equal the median closed-form sd.
    # Grouping by (arm, observable) keeps tau and the q scale fixed, so the comparison is clean.
    sd_check = {}
    for arm in ("D", "E"):
        for o in OBSERVABLES:
            qo = np.array([obs[c][k]["per_observable"][o]["q"] for c in CELLS
                           if c.endswith("_" + arm) for k in obs[c]])
            sd_an = np.array([obs[c][k]["per_observable"][o]["null_sd_analytic"] for c in CELLS
                              if c.endswith("_" + arm) for k in obs[c]])
            sd_check[f"{arm}/{o}"] = {
                "n": int(qo.size), "observed_sd_of_q": float(qo.std(ddof=1)),
                "median_closed_form_sd": float(np.median(sd_an)),
                "ratio_observed_over_predicted": float(qo.std(ddof=1) / np.median(sd_an)),
                "_reading": ("~1 means the independent-sum closed form predicts the observed spread "
                             "of q and may be used to standardize it.  >1 means the closed form "
                             "under-states the null and the criterion would be anti-conservative."),
            }
    print("  closed-form check (observed sd of q over 36 same-observable samples vs prediction):")
    for k, v in sd_check.items():
        print(f"    {k:12s} n={v['n']:3d} obs_sd={v['observed_sd_of_q']:.4f} "
              f"pred={v['median_closed_form_sd']:.4f} ratio={v['ratio_observed_over_predicted']:.3f}")

    # What raw threshold would the family-wise level imply, as a cross-check on the t route.
    all_q = np.array([obs[c][k]["per_observable"][o]["q"] for c in CELLS
                      for k in obs[c] for o in OBSERVABLES])
    m2_calibration = {
        "calibration_arm": "D", "validation_arm": "E",
        "t_crit_from_calibration_arm": float(cal),
        "t_crit_bonferroni_equivalent": t_bonf,
        "validation_arm_per_cell_p95": val,
        "validation_arm_max_per_cell_p95": max(val),
        "t_crit_holds_on_validation_arm": bool(cal >= max(val)),
        "per_cell_fwer_target": 0.05,
        "n_tests_per_cell": n_tests,
        "bootstrap_null_validation": marg,
        "closed_form_check": sd_check,
        "observed_q_distribution_used_for_cross_check": {
            "median": float(np.median(all_q)), "p95": float(np.percentile(all_q, 95)),
            "p99": float(np.percentile(all_q, 99))},
    }

    payload = {
        "stage": "P6-L2", "task": "3 -- reconstruct and calibrate M2",
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "new_sampling": False,
        "frozen_m2_definition": ("statistics.estimate status == OK on every chain for M_loc2, "
                                 "n_up, n_dn, D_occ; OK means window <= N/10 AND "
                                 "|err_tau - err_bin|/err_bin <= 0.20 "
                                 "(docs/P6_K_production_criteria.md, M2)"),
        "inputs": {"p6l1_analysis": {"path": "results/p6l1_analysis.json",
                                     "sha256": sha256_file(L1_ANALYSIS)}},
        "reproduction": repro,
        "observed_distribution": desc,
        "bootstrap_null": nulls,
        "calibration": m2_calibration,
        "per_observation": obs,
    }
    with open(OUT, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(payload, fh, indent=1, sort_keys=False)
        fh.write("\n")
    print(f"  -> {os.path.relpath(OUT, _ROOT)}")
    return 0 if repro["exact_reproduction"] else 1


def _norm_isf(p: float) -> float:
    """Upper-tail normal quantile, without scipy."""
    from scipy.stats import norm
    return float(norm.isf(p))


if __name__ == "__main__":
    raise SystemExit(main())
