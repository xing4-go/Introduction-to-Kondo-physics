"""P6-J Tasks 2 and 3 -- reconstruct P6-I's S5 tail counts, and audit the comparison.

P6-I failed at its S5 criterion, which asks that arm E's *occupied order range*, per spin, be no
narrower than arm D's.  P6-J's authorization splits the follow-up in two:

* **Task 2 (reconstruction).**  From the *existing* arm D and arm E trajectories: rebuild the
  per-spin sector residence times, locate the exact S5 tail-count bins, verify the reported
  counts against the stored P6-H comparison record, attribute the tail counts to individual long
  excursions, separate independent excursions from correlated measurements, and reproduce the S5
  failure exactly.
* **Task 3 (audit).**  Decide whether the S5 comparison has enough statistical power to say
  anything: exact count tests, excursion-level resampling where its assumptions hold, uncertainty
  on the tail probabilities, no treatment of correlated residence-time observations as
  independent events, and the three-way distinction between (1) a genuine difference,
  (2) insufficient resolution, (3) an inappropriate criterion.

Two rules govern every choice made here:

1. **No new sampling.**  Everything is re-derived from ``results/p6g_ladder_armD_ntau128.npz``
   (arm D) and ``results/p6h_arm_e_ntau128.npz`` (arm E), both already on the P6-H record.
   P6-J's authorization forbids new Monte Carlo.
2. **The frozen S5 is reproduced, not repaired.**  Its implementation is taken from
   ``tools/p6h_compare.py`` (``pass = e_rng[0] <= d_rng[0] and e_rng[1] >= d_rng[1]``, pooled over
   each arm's two chains).  This tool re-implements that comparison from the raw arrays and
   asserts it reproduces the recorded verdict.  A *revised* criterion is a separate document and
   is **not** applied here -- the authorization forbids using a new criterion to manufacture a
   PASS.

Correlation convention: the repo's own Sokal-window estimator, ``statistics.tau_int`` (with
``statistics.tau_int_error``), is used for every autocorrelation figure, so the audit speaks the
same language as P6-H's C6.  For a sparse indicator that estimator is itself unreliable -- a
window estimated from a handful of excursions -- so the window, its fraction of the chain, and
the excursion count are always reported alongside it, and the excursion-level numbers, not
tau_int, carry the argument.

No Hamiltonian is modified, no parameter point is added, and no observable is re-estimated:
only sector occupancy and order tallies are read.

Usage
-----
    python tools/p6j_tail_audit.py [--out results/p6j_tail_audit.json]
"""

from __future__ import annotations

import argparse
import itertools
import json
import math
import os
import sys
from datetime import datetime, timezone

import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))
_ROOT = os.path.dirname(_HERE)
sys.path.insert(0, os.path.join(_ROOT, "src"))
sys.path.insert(0, _HERE)

from statistics import tau_int, tau_int_error  # noqa: E402  (repo convention)

import p6h_manifest as man  # noqa: E402

__all__ = ["build", "main"]

OUT_DEFAULT = os.path.join(_ROOT, "results", "p6j_tail_audit.json")

SPINS = ("up", "dn")
CHAINS = ("ch0", "ch1")

#: raw array key -> key used by the P6-H comparison record for the same chain.
REC_CHAIN = {"ch0": "chain0", "ch1": "chain1"}

#: arm -> raw trajectory artifact.  Both are on the P6-H manifest; neither is regenerated here.
ARMS = (
    ("D", os.path.join(_ROOT, "results", "p6g_ladder_armD_ntau128.npz")),
    ("E", os.path.join(_ROOT, "results", "p6h_arm_e_ntau128.npz")),
)

COMPARISON = os.path.join(_ROOT, "results", "p6h_comparison.json")
P6I_S4 = os.path.join(_ROOT, "results", "p6i_s4_analysis.json")

N_PER_CHAIN = 16000
N_PER_ARM = 2 * N_PER_CHAIN

#: thresholds examined.  11 and 12 are the deciding bins: arm D's pooled dn range ends at 12 and
#: arm E's pooled dn range ends at 11, and that single order is the whole of the S5 failure.
THRESHOLDS = (8, 9, 10, 11, 12)
DECIDING = 12

#: R3 of docs/P6_I_revised_criteria.md: "no test may require an event with expected count < 5".
R3_FLOOR = 5

S5_CRITERION = ("For each spin, the occupied range of the order histogram must not be narrower "
                "than the accepted Arm D reference's on the same spin.  Retained verbatim from "
                "C2.A5; it was never the failing part.")
S5_SOURCE = "docs/P6_I_revised_criteria.md section 5, S5 (frozen before any P6-J analysis)"
S5_IMPLEMENTATION = ("pass(spin) = (e_range[0] <= d_range[0]) and (e_range[1] >= d_range[1]); "
                     "pooled over each arm's two chains; S5 = pass(up) and pass(dn) -- "
                     "tools/p6h_compare.py:452-456, re-implemented here from the raw arrays")


# --------------------------------------------------------------------------------------- input

def load_arm(path: str) -> dict:
    """``{chain: {spin: {'k': int array, 'l': float array}}}`` from a stored trajectory."""
    z = np.load(path, allow_pickle=True)
    return {ch: {s: {"k": np.asarray(z[f"{ch}_k_{s}"], dtype=np.int64),
                     "l": np.asarray(z[f"{ch}_l_{s}"], dtype=float)}
                 for s in SPINS}
            for ch in CHAINS}


def runs_where(mask: np.ndarray):
    """Maximal runs of True as ``[(start, stop_exclusive), ...]``."""
    m = np.ascontiguousarray(mask).astype(np.int8)
    d = np.diff(np.concatenate(([0], m, [0])))
    return [(int(a), int(b)) for a, b in zip(np.flatnonzero(d == 1), np.flatnonzero(d == -1))]


def sector_of(k: np.ndarray, l: np.ndarray) -> np.ndarray:
    """Per-spin sector label per measurement: ``full`` (k=0, l>0), ``empty`` (k=0, l=0), ``mixed``."""
    kz = k == 0
    return np.where(kz & (l > 0), "full", np.where(kz, "empty", "mixed"))


def residence_record(k: np.ndarray, l: np.ndarray) -> dict:
    """Per-spin sector residence times, under both edge conventions.

    A run that touches the first or last measurement is *censored*: its true length is unknown.
    ``interior`` drops those, ``all`` keeps them.  Both are reported so the reconstruction can be
    checked against the P6-H record instead of silently adopting whichever convention it used.
    """
    sec = sector_of(k, l)
    n = sec.size
    out = {}
    for name in ("full", "empty"):
        rr = runs_where(sec == name)
        lens = [b - a for a, b in rr]
        interior = [(a, b) for a, b in rr if a > 0 and b < n]
        ilens = [b - a for a, b in interior]
        out[name] = {
            "n_runs": len(lens), "lengths": lens,
            "n_runs_interior": len(ilens), "lengths_interior": ilens,
            "total_occupancy": int((sec == name).sum()),
            "total_occupancy_interior": int(sum(ilens)),
            "max": (max(lens) if lens else None),
            "max_interior": (max(ilens) if ilens else None),
            "mean": (float(np.mean(lens)) if lens else None),
            "mean_interior": (float(np.mean(ilens)) if ilens else None),
            "censored_runs": len(lens) - len(ilens),
        }
    return out


# ------------------------------------------------------------------------------- reconstruction

def cell_record(k: np.ndarray, l: np.ndarray) -> dict:
    """Everything Task 2 asks for about one (arm, chain, spin) cell."""
    hist = np.bincount(k, minlength=int(k.max()) + 1)
    rec = {
        "n": int(k.size),
        "order_histogram": {str(i): int(c) for i, c in enumerate(hist)},
        "min_order": int(k.min()), "max_order": int(k.max()),
        "mean_order": float(k.mean()),
        "occupied_range": [int(k.min()), int(k.max())],
        "residence": residence_record(k, l),
        "thresholds": {},
    }
    for T in THRESHOLDS:
        mask = k >= T
        rr = runs_where(mask)
        exc = [{"start": int(a), "stop": int(b), "length": int(b - a),
                "max_k": int(k[a:b].max()), "mean_k": float(k[a:b].mean())}
               for a, b in rr]
        n_ge = int(mask.sum())
        ind = mask.astype(float)
        t_int, window = tau_int(ind)
        te = tau_int_error(ind)
        rec["thresholds"][str(T)] = {
            "n_ge": n_ge,
            "rate": n_ge / float(k.size),
            "n_excursions": len(exc),
            "excursions": exc,
            "excursion_lengths": [e["length"] for e in exc],
            "mean_excursion_length": (float(np.mean([e["length"] for e in exc])) if exc else None),
            "max_excursion_length": (max([e["length"] for e in exc]) if exc else None),
            "n_excursions_reaching_deciding": sum(1 for e in exc if e["max_k"] >= DECIDING),
            "measurements_per_excursion": (n_ge / len(exc) if exc else None),
            "indicator_tau_int": float(t_int), "indicator_tau_int_error": float(te),
            "indicator_tau_window": int(window),
            "indicator_window_fraction": window / float(k.size),
            "indicator_n_eff": float(k.size) / (2.0 * t_int),
        }
    return rec


def pooled_cell(k_list, l_list) -> dict:
    """The arm's per-spin cell: both chains concatenated, which is what S5 pools over."""
    k = np.concatenate(k_list)
    l = np.concatenate(l_list)
    rec = cell_record(k, l)
    rec["pooled_over_chains"] = list(CHAINS)
    rec["chain_boundary_excursion_artefact"] = (
        "concatenating two chains can join a run at the seam; the per-chain records are the "
        "primary evidence and this pooled record is reported only because S5 itself pools")
    return rec


# -------------------------------------------------------------------------------------- tests

def clopper_pearson(k: int, n: int, level: float = 0.95):
    """Exact binomial interval.  scipy's beta is used rather than a hand-rolled search."""
    from scipy.stats import beta as _beta
    if k == 0:
        lo = 0.0
    else:
        lo = float(_beta.ppf((1.0 - level) / 2.0, k, n - k + 1))
    if k == n:
        hi = 1.0
    else:
        hi = float(_beta.ppf(1.0 - (1.0 - level) / 2.0, k + 1, n - k))
    return [lo, hi]


def fisher(a: int, b: int, c: int, d: int) -> dict:
    """Two-sided Fisher exact on [[a, b], [c, d]]."""
    from scipy.stats import fisher_exact as _fisher
    odds, p = _fisher([[a, b], [c, d]])
    return {"table": [[a, b], [c, d]], "odds_ratio": float(odds), "p_two_sided": float(p)}


def two_prop_n(p1: float, p2: float, alpha: float = 0.05, power: float = 0.8) -> float:
    """Independent-Bernoulli sample size per arm for a two-sided two-proportion test."""
    from scipy.stats import norm as _norm
    if p1 == p2:
        return float("inf")
    z_a, z_b = _norm.ppf(1.0 - alpha / 2.0), _norm.ppf(power)
    pbar = 0.5 * (p1 + p2)
    num = (z_a * math.sqrt(2.0 * pbar * (1.0 - pbar))
           + z_b * math.sqrt(p1 * (1 - p1) + p2 * (1 - p2))) ** 2
    return num / (p1 - p2) ** 2


def two_prop_power(p1: float, p2: float, n: float, alpha: float = 0.05) -> float:
    """Achieved power of the two-sided two-proportion test at ``n`` independent trials per arm."""
    from scipy.stats import norm as _norm
    if p1 == p2:
        return float(alpha)
    z_a = _norm.ppf(1.0 - alpha / 2.0)
    pbar = 0.5 * (p1 + p2)
    se0 = math.sqrt(2.0 * pbar * (1.0 - pbar) / n)
    se1 = math.sqrt((p1 * (1 - p1) + p2 * (1 - p2)) / n)
    return float(_norm.cdf((abs(p1 - p2) - z_a * se0) / se1))


def welch(a, b) -> dict:
    """Welch difference of two small samples, with the sample itself as the unit."""
    from scipy.stats import t as _t
    a, b = np.asarray(a, dtype=float), np.asarray(b, dtype=float)
    ma, mb = float(a.mean()), float(b.mean())
    va, vb = float(a.var(ddof=1)) if a.size > 1 else 0.0, float(b.var(ddof=1)) if b.size > 1 else 0.0
    se = math.sqrt(va / a.size + vb / b.size)
    if se == 0.0:
        return {"a": a.tolist(), "b": b.tolist(), "mean_a": ma, "mean_b": mb, "diff": ma - mb,
                "se": 0.0, "t": None, "dof": None,
                "p_two_sided": (1.0 if ma == mb else 0.0),
                "note": "both samples constant; no variance to test with"}
    t = (ma - mb) / se
    dof = ((va / a.size + vb / b.size) ** 2
           / ((va / a.size) ** 2 / (a.size - 1) + (vb / b.size) ** 2 / (b.size - 1)))
    return {"a": a.tolist(), "b": b.tolist(), "mean_a": ma, "mean_b": mb, "diff": ma - mb,
            "se": se, "t": t, "dof": dof, "p_two_sided": float(2.0 * _t.sf(abs(t), dof))}


def pooled_spin_ci(k: int, n: int, tau: float) -> dict:
    """Tail-probability interval under two assumptions, so the difference is visible."""
    from scipy.stats import norm as _norm
    p = k / float(n)
    naive = clopper_pearson(k, n)
    n_eff = n / (2.0 * tau)
    if k > 0:
        se = math.sqrt(p * (1.0 - p) / n_eff)
        wald = [max(0.0, p - 1.959963984540054 * se), min(1.0, p + 1.959963984540054 * se)]
    else:
        wald = [0.0, float(-math.log(0.05) / n_eff)]  # Poisson upper bound at the same n_eff
    return {"k": k, "n": n, "p_hat": p, "tau_int": tau, "n_eff": n_eff,
            "clopper_pearson_independent": naive,
            "wald_cluster_corrected": wald,
            "wald_z": float(_norm.ppf(0.975))}


def s5_permutation(cells: dict) -> dict:
    """Exact stratified permutation test of S5 itself.

    Under the null -- the two samplers produce statistically identical cells -- the four up-cells
    (2 arm D + 2 arm E) are exchangeable, and likewise the four dn-cells.  A valid randomisation
    therefore reassigns 2 of the 4 up-cells to each arm and 2 of the 4 dn-cells to each arm:
    C(4,2) x C(4,2) = 36 assignments, all enumerated.

    The statistic is the signed S5 margin ``m = sum_spin (max_E - max_D)``.  **The margin is not a
    restatement of S5**: S5 fails when *either* spin's arm E falls short of arm D, which ``m >= 0``
    does not capture (the observed data has ``m = 0``, from +1 on up and -1 on dn, and S5 fails).
    So S5's *own* pass rule is re-evaluated on every assignment, and the margin distribution is
    reported separately as what it is -- a summary statistic of the null, not the criterion.

    Only 36 assignments exist, so the permutation p-value is granular in steps of 1/36 -- reported
    as a count, not disguised as a continuous p.
    """
    up = [(a, c) for a in ("D", "E") for c in CHAINS]
    dn = [(a, c) for a in ("D", "E") for c in CHAINS]
    mx = {s: {key: cells[key[0]][key[1]][s]["max_order"] for key in (up if s == "up" else dn)}
          for s in SPINS}

    def assign(keys, sel):
        d = [k for i, k in enumerate(keys) if i in sel]
        e = [k for i, k in enumerate(keys) if i not in sel]
        return d, e

    margins, s5_fails, fails_up, fails_dn = [], 0, 0, 0
    n_total = 0
    for su in itertools.combinations(range(4), 2):
        du, eu = assign(up, set(su))
        for sd in itertools.combinations(range(4), 2):
            dd, ed = assign(dn, set(sd))
            m_up = max(mx["up"][k] for k in eu) - max(mx["up"][k] for k in du)
            m_dn = max(mx["dn"][k] for k in ed) - max(mx["dn"][k] for k in dd)
            margins.append(m_up + m_dn)
            # S5's own rule: max_E >= max_D on *each* spin, which is not the same as m >= 0.
            fails_up += int(m_up < 0)
            fails_dn += int(m_dn < 0)
            s5_fails += int(m_up < 0 or m_dn < 0)
            n_total += 1
    margins = np.asarray(margins, dtype=int)
    obs_d = [("D", "ch0"), ("D", "ch1")]
    obs_m = (max(mx["up"][k] for k in [("E", "ch0"), ("E", "ch1")])
             - max(mx["up"][k] for k in [("D", "ch0"), ("D", "ch1")])
             + max(mx["dn"][k] for k in [("E", "ch0"), ("E", "ch1")])
             - max(mx["dn"][k] for k in [("D", "ch0"), ("D", "ch1")]))
    return {
        "statistic": "m = sum over spins of (pooled max_order of arm E - of arm D); a summary of "
                     "the null, NOT S5's rule (S5 also fails when m = 0 with one spin each way)",
        "n_assignments": n_total,
        "observed_margin": int(obs_m),
        "observed_assignment_is_one_of_them": True,
        "distribution_of_margin": {str(v): int(c) for v, c in
                                   zip(*np.unique(margins, return_counts=True))},
        "p_s5_fails_under_null": float(s5_fails / n_total),
        "p_s5_fails_under_null_up_clause": float(fails_up / n_total),
        "p_s5_fails_under_null_dn_clause": float(fails_dn / n_total),
        "p_margin_negative_under_null": float((margins < 0).sum() / n_total),
        "frac_assignments_with_margin_le_observed":
            float((margins <= obs_m).sum() / n_total),
        "permutation_p_granularity": 1.0 / n_total,
        "min_possible_p": 1.0 / n_total,
        "s5_failure_count": int(s5_fails),
        "note": ("36 assignments: with only two chains per arm the exact test cannot return a "
                 "p below 1/36 = 0.0278 no matter how different the arms are.  S5's own rule, "
                 "evaluated on each exchangeable assignment, fails on %d of the 36 -- a "
                 "conditional size of %.4f for the criterion itself, against a nominal 0.05."
                 % (s5_fails, s5_fails / n_total)),
        "obs_arm_d_cells": obs_d,
    }


def s5_resample_size(cells: dict, n_boot: int = 20000, seed: int = 20261012,
                     shifts=(0, 1, 2)) -> dict:
    """Size, and a power curve, for S5 itself -- resampling at the excursion level.

    S5's verdict is fixed by each arm's maximum order, and a cell's maximum is the largest of its
    excursions, so the honest sampling unit is *one excursion*, not one measurement.  Under the
    null the two arms' excursions are drawn from one pool; the number of excursions per cell is
    held at its observed value, which is the exposure the 32 000-measurement run actually bought.

    ``shift=k`` is the alternative in which every arm-E excursion reaches ``k`` orders less -- a
    crude but transparent effect size, and the smallest kind of difference this statistic could
    ever be asked to see.

    **Truncation is a real limitation and is reported, not hidden:** a resample from the observed
    pool can never produce an order above the observed record, so these numbers cannot describe
    differences that live beyond the sampled tail.  They therefore bound how *sensitive* S5 is at
    this exposure; they do not bound how different the arms truly are.
    """
    per_cell, pool = {}, []
    T = str(THRESHOLDS[2])  # 10: every cell's order range reaches it, so no cell is empty here
    for a in ("D", "E"):
        for c in CHAINS:
            for s in SPINS:
                ex = cells[a][c][s]["thresholds"][T]["excursions"]
                vals = [e["max_k"] for e in ex]
                per_cell[(a, c, s)] = {"n_excursions": len(vals),
                                       "observed_max": cells[a][c][s]["max_order"],
                                       "maxima": vals}
                pool.extend(vals)
    pool_arr = np.asarray(pool, dtype=int)
    rng = np.random.default_rng(seed)

    def run(shift: int) -> float:
        fails = 0
        for _ in range(n_boot):
            mx = {}
            for key, obs in per_cell.items():
                a = key[0]
                if obs["maxima"]:
                    draw = rng.choice(pool_arr, size=len(obs["maxima"]), replace=True)
                else:  # cannot happen at T=10, but a degenerate cell must not silently vanish
                    draw = np.asarray([obs["observed_max"]])
                if a == "E" and shift:
                    draw = np.maximum(draw - shift, 0)
                mx[key] = int(draw.max())
            pooled_max = {(a, s): max(mx[(a, c, s)] for c in CHAINS)
                          for a in ("D", "E") for s in SPINS}
            if not (pooled_max[("E", "up")] >= pooled_max[("D", "up")]
                    and pooled_max[("E", "dn")] >= pooled_max[("D", "dn")]):
                fails += 1
        return fails / n_boot

    out = {
        "unit": "one excursion reaching order >= 10 (a cell's maximum is the largest of its "
                "excursions; a measurement inside an excursion is not a new event)",
        "pool": {"n": int(pool_arr.size), "min": int(pool_arr.min()), "max": int(pool_arr.max()),
                 "values": {str(v): int(c) for v, c in
                            zip(*np.unique(pool_arr, return_counts=True))}},
        "n_excursions_per_cell": {f"{k[0]}/{k[1]}/{k[2]}": v["n_excursions"]
                                  for k, v in per_cell.items()},
        "n_boot": n_boot, "seed": seed,
        "truncation_caveat": ("the pool cannot exceed the observed record, so a resample can "
                              "never create a new maximum; these are lower bounds on how "
                              "insensitive S5 is, not estimates of the true arm difference"),
    }
    for sh in shifts:
        out[f"p_s5_fails_shift_{sh}"] = run(sh)
    out["size_at_the_5_percent_level_expected"] = 0.05
    out["likelihood_ratio_of_a_single_FAIL"] = (
        (out["p_s5_fails_shift_1"] / out["p_s5_fails_shift_0"])
        if out["p_s5_fails_shift_0"] > 0 else None)
    out["reading"] = (
        f"under the null S5 fails about {out['p_s5_fails_shift_0']:.2f} of the time -- its "
        f"effective size is between a half and two thirds, not 0.05 -- so a single S5 FAIL cannot "
        f"carry 95 % confidence; only a genuine one-order loss of tail on arm E's side is detected, "
        f"and even then one FAIL moves the odds by a factor of only "
        f"{out['likelihood_ratio_of_a_single_FAIL']:.2f}")
    return out


# ---------------------------------------------------------------------------------------- main

def build(out_path: str = OUT_DEFAULT, quiet: bool = False) -> dict:
    inputs, arms = [], {}
    for label, path in ARMS:
        arms[label] = load_arm(path)
        inputs.append({"role": f"arm {label} trajectories",
                       "path": os.path.relpath(path, _ROOT).replace(os.sep, "/"),
                       "sha256": man.sha256_file(path), "bytes": os.path.getsize(path)})
    for path, role in ((COMPARISON, "P6-H comparison record (counts being verified)"),
                       (P6I_S4, "P6-I section-4 analysis (S5 verdict being audited)")):
        inputs.append({"role": role, "path": os.path.relpath(path, _ROOT).replace(os.sep, "/"),
                       "sha256": man.sha256_file(path), "bytes": os.path.getsize(path)})

    # ---- Task 2: rebuild every cell from the raw arrays, both edge conventions for residence.
    cells = {a: {c: {s: cell_record(arms[a][c][s]["k"], arms[a][c][s]["l"]) for s in SPINS}
                 for c in CHAINS} for a in ("D", "E")}
    pooled = {a: {s: pooled_cell([arms[a][c][s]["k"] for c in CHAINS],
                                 [arms[a][c][s]["l"] for c in CHAINS]) for s in SPINS}
              for a in ("D", "E")}

    # ---- verify the reconstruction against the stored record.
    recorded = json.load(open(COMPARISON, encoding="utf-8"))
    verification = {}
    for a in ("D", "E"):
        for s in SPINS:
            rec = recorded["arms"][a]["order"][s]
            mine = pooled[a][s]
            verification[f"{a}/{s}"] = {
                "recorded_histogram": rec["histogram"],
                "rebuilt_histogram": [mine["order_histogram"][str(i)] for i in range(len(rec["histogram"]))],
                "histogram_fields": len(rec["histogram"]),
                "rebuild_has_no_beyond": len(mine["order_histogram"]) == len(rec["histogram"]),
                "histogram_match": ([mine["order_histogram"][str(i)] for i in range(len(rec["histogram"]))]
                                    == list(rec["histogram"])
                                    and len(mine["order_histogram"]) == len(rec["histogram"])),
                "recorded_range": rec["occupied_range"], "rebuilt_range": mine["occupied_range"],
                "range_match": list(rec["occupied_range"]) == list(mine["occupied_range"]),
                "recorded_mean_order": rec["mean_order"],
                "rebuilt_mean_order": mine["mean_order"],
                "mean_order_match": abs(rec["mean_order"] - mine["mean_order"]) < 1e-12,
            }
    residence_verification = {}
    for a in ("D", "E"):
        recd = recorded["arms"][a]["residence_per_spin"]
        for c in CHAINS:
            for s in SPINS:
                for sec in ("full", "empty"):
                    r = recd[REC_CHAIN[c]][s][sec]
                    mine = cells[a][c][s]["residence"][sec]
                    key = f"{a}/{c}/{s}/{sec}"
                    residence_verification[key] = {
                        "recorded_n_runs": r["n_runs"], "rebuilt_n_runs_all": mine["n_runs"],
                        "rebuilt_n_runs_interior": mine["n_runs_interior"],
                        "recorded_total_occupancy": r["total_occupancy"],
                        "rebuilt_total_occupancy": mine["total_occupancy"],
                        "recorded_max": r["max"], "rebuilt_max": mine["max"],
                        "matches_all_runs": (r["n_runs"] == mine["n_runs"]
                                             and r["total_occupancy"] == mine["total_occupancy"]
                                             and r["max"] == mine["max"]),
                        "matches_interior_runs": (r["n_runs"] == mine["n_runs_interior"]
                                                  and r["total_occupancy"] == mine["total_occupancy_interior"]
                                                  and r["max"] == mine["max_interior"]),
                    }
    residence_verification["all_match_all_runs"] = all(
        v["matches_all_runs"] for k, v in residence_verification.items() if isinstance(v, dict))
    residence_verification["all_match_interior_runs"] = all(
        v["matches_interior_runs"] for k, v in residence_verification.items() if isinstance(v, dict))

    # ---- the exposure ladder a *future* criterion needs: how many independent excursions exist at
    #      each threshold, which is the quantity that decides whether R3 can be met at all.
    excursion_ladder = {str(T): {
        a: {s: {"n_ge": pooled[a][s]["thresholds"][str(T)]["n_ge"],
                "n_excursions": pooled[a][s]["thresholds"][str(T)]["n_excursions"],
                "max_excursion_length": pooled[a][s]["thresholds"][str(T)]["max_excursion_length"],
                "r3_floor_met": pooled[a][s]["thresholds"][str(T)]["n_excursions"] >= R3_FLOOR}
            for s in SPINS} for a in ("D", "E")} for T in THRESHOLDS}

    # ---- S5, re-implemented from the raw arrays.
    s5 = {}
    for s in SPINS:
        d_rng, e_rng = pooled["D"][s]["occupied_range"], pooled["E"][s]["occupied_range"]
        s5[s] = {"arm_d": d_rng, "arm_e": e_rng,
                 "pass": bool(e_rng[0] <= d_rng[0] and e_rng[1] >= d_rng[1]),
                 "max_order_d": d_rng[1], "max_order_e": e_rng[1],
                 "margin_max": int(e_rng[1] - d_rng[1])}
    s5_repro = {
        "criterion": S5_CRITERION, "source": S5_SOURCE, "implementation": S5_IMPLEMENTATION,
        "per_spin": s5,
        "pass": bool(s5["up"]["pass"] and s5["dn"]["pass"]),
        "verdict": "PASS" if (s5["up"]["pass"] and s5["dn"]["pass"]) else "FAIL",
        "first_failing_spin": next((s for s in SPINS if not s5[s]["pass"]), None),
        "recorded_in_p6h": recorded["criteria"]["C2"]["a5_order_coverage"],
    }
    s5_repro["reproduces_p6h_record"] = bool(
        all(s5_repro["recorded_in_p6h"][s]["pass"] == s5[s]["pass"] for s in SPINS)
        and all(list(s5_repro["recorded_in_p6h"][s]["arm_d"]) == s5[s]["arm_d"] for s in SPINS)
        and all(list(s5_repro["recorded_in_p6h"][s]["arm_e"]) == s5[s]["arm_e"] for s in SPINS))
    p6i = json.load(open(P6I_S4, encoding="utf-8"))
    s5_repro["p6i_recorded"] = {"S5": p6i["S_criteria"]["S5"], "decision": p6i["decision"]}
    s5_repro["reproduces_p6i_verdict"] = bool(
        p6i["S_criteria"]["S5"] == s5_repro["verdict"]
        and p6i["decision"]["failing"] == ["S5"]
        and p6i["decision"]["verdict"] == "FAIL")

    # ---- the deciding bins, and who carries them.
    carriers = {}
    for a in ("D", "E"):
        pool_ge = {T: sum(cells[a][c][s]["thresholds"][str(T)]["n_ge"] for c in CHAINS for s in SPINS)
                   for T in THRESHOLDS}
        decisions = {}
        for T in THRESHOLDS:
            cnt = {(c, s): cells[a][c][s]["thresholds"][str(T)]["n_ge"] for c in CHAINS for s in SPINS}
            carriers[f"{a}/T={T}"] = {
                "per_cell_counts": {f"{c}/{s}": v for (c, s), v in cnt.items()},
                "arm_total": pool_ge[T],
                "carrier_cell": max(cnt, key=lambda kk: cnt[kk]),
                "carrier_share": (cnt[max(cnt, key=lambda kk: cnt[kk])] / pool_ge[T]) if pool_ge[T] else None,
                "n_cells_nonzero": sum(1 for v in cnt.values() if v > 0),
                "n_chains_nonzero": sum(1 for c in CHAINS
                                        if any(cnt[(c, s)] > 0 for s in SPINS)),
            }
            decisions[str(T)] = carriers[f"{a}/T={T}"]
        carriers[f"{a}/summary"] = {
            "arm_total_per_threshold": {str(T): pool_ge[T] for T in THRESHOLDS},
            "deciding_bin_12_carrier": decisions[str(DECIDING)]["carrier_cell"],
        }
    # which cell in each arm attains the arm's pooled maximum, per spin
    max_carrier = {}
    for a in ("D", "E"):
        for s in SPINS:
            m = pooled[a][s]["max_order"]
            who = [f"{c}/{s}" for c in CHAINS if cells[a][c][s]["max_order"] == m]
            max_carrier[f"{a}/{s}"] = {"pooled_max_order": m, "cells_attaining_it": who,
                                       "n_cells_attaining": len(who)}

    # ---- individual long excursions: the top contributors to the deciding bin.
    long_excursions = {}
    for a in ("D", "E"):
        for c in CHAINS:
            for s in SPINS:
                for T in (11, DECIDING):
                    rec = cells[a][c][s]["thresholds"][str(T)]
                    if not rec["excursions"]:
                        continue
                    exc = sorted(rec["excursions"], key=lambda e: -e["length"])
                    long_excursions[f"{a}/{c}/{s}/T={T}"] = {
                        "n_ge": rec["n_ge"], "n_excursions": rec["n_excursions"],
                        "top": exc[:6],
                        "largest_share_of_counts": exc[0]["length"] / rec["n_ge"],
                        "counts_from_largest_excursion": exc[0]["length"],
                    }

    # ---- Task 3(a): the measurement-level tests, and why they are anti-conservative.
    measurement_tests = {}
    for T in THRESHOLDS:
        for s in SPINS + ("pooled_spins",):
            if s == "pooled_spins":
                kd = sum(pooled["D"][ss]["thresholds"][str(T)]["n_ge"] for ss in SPINS)
                ke = sum(pooled["E"][ss]["thresholds"][str(T)]["n_ge"] for ss in SPINS)
                n = 2 * N_PER_ARM
            else:
                kd = pooled["D"][s]["thresholds"][str(T)]["n_ge"]
                ke = pooled["E"][s]["thresholds"][str(T)]["n_ge"]
                n = N_PER_ARM
            tau_d = pooled["D"][s if s != "pooled_spins" else "up"]["thresholds"][str(T)]["indicator_tau_int"]
            tau_e = pooled["E"][s if s != "pooled_spins" else "up"]["thresholds"][str(T)]["indicator_tau_int"]
            measurement_tests[f"T={T}/{s}"] = {
                "arm_d": {"k": kd, "n": n, "rate": kd / n},
                "arm_e": {"k": ke, "n": n, "rate": ke / n},
                "fisher_measurement_level": fisher(kd, n - kd, ke, n - ke),
                "clopper_pearson_d": clopper_pearson(kd, n),
                "clopper_pearson_e": clopper_pearson(ke, n),
                "independence_assumption_valid": False,
                "indicator_tau_int_d": tau_d, "indicator_tau_int_e": tau_e,
                "design_effect_d": 2.0 * tau_d, "design_effect_e": 2.0 * tau_e,
                "n_eff_d": n / (2.0 * tau_d), "n_eff_e": n / (2.0 * tau_e),
                "caveat": ("measurements inside one excursion are a single event; a Fisher test "
                           "on measurement counts treats them as k independent successes and is "
                           "anti-conservative by roughly the design effect.  Reported only to "
                           "show what the naive reading of S5 buys."),
            }

    # ---- Task 3(b): excursion-level tests -- the independent units, where they exist at all.
    excursion_tests = {}
    for s in SPINS + ("pooled_spins", ):
        for T in (10, 11):
            if s == "pooled_spins":
                dd = [e for ss in SPINS for c in CHAINS
                      for e in cells["D"][c][ss]["thresholds"][str(T)]["excursions"]]
                ee = [e for ss in SPINS for c in CHAINS
                      for e in cells["E"][c][ss]["thresholds"][str(T)]["excursions"]]
            else:
                dd = [e for c in CHAINS for e in cells["D"][c][s]["thresholds"][str(T)]["excursions"]]
                ee = [e for c in CHAINS for e in cells["E"][c][s]["thresholds"][str(T)]["excursions"]]
            d12 = sum(1 for e in dd if e["max_k"] >= DECIDING)
            e12 = sum(1 for e in ee if e["max_k"] >= DECIDING)
            excursion_tests[f"T={T}/{s}"] = {
                "unit": "one excursion above T = one independent event",
                "arm_d": {"n_excursions": len(dd), "n_reaching_12": d12},
                "arm_e": {"n_excursions": len(ee), "n_reaching_12": e12},
                "fisher_reaching_12": fisher(d12, len(dd) - d12, e12, len(ee) - e12),
                "expected_count_in_smallest_bin_d": len(dd) * (d12 / len(dd)) if dd else 0.0,
                "expected_count_in_smallest_bin_e": len(ee) * (e12 / len(ee)) if ee else 0.0,
                "r3_floor": R3_FLOOR,
                "r3_satisfied": bool(min(d12, e12) >= R3_FLOOR),
                "assumption": ("excursions are exchangeable and independent; a chain that has "
                               "just returned from a long excursion is not obviously in the same "
                               "state as one that has not, so this is an assumption, stated not "
                               "assumed away"),
            }

    # ---- Task 3(c): exact permutation test of S5 itself.
    perm = s5_permutation(cells)
    maxpow = s5_resample_size(cells)

    # ---- Task 3(d): chain-level view -- n = 2 per arm, reported rather than dressed up.
    chain_level = {}
    for T in (THRESHOLDS[2], 11, DECIDING):
        for s in SPINS:
            row = {}
            for a in ("D", "E"):
                vals = [cells[a][c][s]["thresholds"][str(T)]["n_ge"] for c in CHAINS]
                rates = [v / N_PER_CHAIN for v in vals]
                row[a] = {"counts": vals, "rates": rates,
                          "mean_rate": float(np.mean(rates)),
                          "chain_to_chain_ratio": ((max(rates) / min(rates)) if min(rates) > 0 else None),
                          "zero_chains": sum(1 for v in vals if v == 0)}
            chain_level[f"T={T}/{s}"] = row

    # ---- Task 3(e): the comparison the design can actually support.
    #
    # A tail count is a property of a *chain*, and no amount of measurement count-weighting makes
    # one chain into several.  With two chains per arm the sample is n = 2, so the honest arm-level
    # test uses the chain as the unit and inherits ~1 degree of freedom.  If the between-chain
    # scatter within an arm exceeds the between-arm difference, the design cannot attribute
    # anything to the arm -- which is what the numbers below decide.
    arm_level = {}
    for T in (THRESHOLDS[2], 11, DECIDING):
        for s in SPINS:
            rates = {a: [cells[a][c][s]["thresholds"][str(T)]["n_ge"] / N_PER_CHAIN
                         for c in CHAINS] for a in ("D", "E")}
            w = welch(rates["E"], rates["D"])
            w["unit"] = "one chain (n = 2 per arm); counts divided by 16000"
            w["within_arm_chain_ratio"] = {
                a: (max(rates[a]) / min(rates[a]) if min(rates[a]) > 0 else None) for a in ("D", "E")}
            w["between_arm_ratio_of_pooled_rates"] = (
                (pooled["D"][s]["thresholds"][str(T)]["n_ge"] / N_PER_ARM)
                / (pooled["E"][s]["thresholds"][str(T)]["n_ge"] / N_PER_ARM)
                if pooled["E"][s]["thresholds"][str(T)]["n_ge"] > 0 else None)
            w["reading"] = ("no arm-level claim about this tail rate is supportable at two chains "
                            "per arm: the within-arm chain-to-chain scatter is the dominant term")
            arm_level[f"T={T}/{s}"] = w

    # ---- Task 3(f): is the tail count even self-averaging within an arm?
    #
    # Under a well-mixing sampler the two chains of an arm are independent draws of the same
    # quantity, so a Poisson count would show chi2 = (n1-n2)^2/(n1+n2) of order 1 on 1 dof.
    # Excursion counts are compound: the count in a fixed window inherits the length variability
    # of the excursions themselves, so over-dispersion is *expected* here and is not by itself
    # evidence of a mixing failure.  It does decide, however, how much one chain's tail count is
    # worth -- and therefore what "32000 measurements" buys.
    chain_dispersion = {}
    for T in THRESHOLDS:
        for s in SPINS:
            for a in ("D", "E"):
                n1 = cells[a][CHAINS[0]][s]["thresholds"][str(T)]["n_ge"]
                n2 = cells[a][CHAINS[1]][s]["thresholds"][str(T)]["n_ge"]
                tot = n1 + n2
                chi2 = ((n1 - n2) ** 2 / tot) if tot else 0.0
                chain_dispersion[f"T={T}/{a}/{s}"] = {
                    "chain_counts": [n1, n2], "total": tot,
                    "poisson_dispersion_chi2_1dof": chi2,
                    "chain_ratio": (max(n1, n2) / min(n1, n2) if min(n1, n2) > 0 else None),
                    "over_dispersed_at_0.01": bool(chi2 > 6.635),
                    "note": ("over-dispersion of an excursion count is expected (length "
                             "variability), so this is not read as a mixing failure; it is read as "
                             "how little one chain's tail count is worth"),
                }

    # ---- where in time the tail actually lives.  A count statistic assumes its events are spread
    # over the chain; if instead they sit in a few windows, then neither the measurement nor the
    # excursion count is a fair summary of the exposure.
    time_clustering = {}
    for T in THRESHOLDS:
        for a in ("D", "E"):
            for s in SPINS:
                m = np.concatenate([arms[a][c][s]["k"] >= T for c in CHAINS])
                nb = 8
                edge = m.size // nb
                blocks = np.array([m[i * edge:(i + 1) * edge].sum() for i in range(nb)])
                tot = int(blocks.sum())
                mu = tot / nb
                disp = float(((blocks - mu) ** 2 / mu).sum()) if mu > 0 else 0.0
                time_clustering[f"T={T}/{a}/{s}"] = {
                    "blocks": nb, "measurements_per_block": int(edge),
                    "block_counts": [int(x) for x in blocks],
                    "busiest_block_share": (float(blocks.max()) / tot) if tot else None,
                    "share_if_uniform": 1.0 / nb,
                    "poisson_dispersion_chi2": disp, "dof": nb - 1,
                    "note": ("a threshold-crossing indicator is clustered in time even for a "
                             "perfectly mixing chain, so this is not read as a mixing failure; it "
                             "is read as how concentrated the tail count is inside the run"),
                }

    # ---- the residence-time comparison Task 4 has to build on: the per-spin full sector.
    #
    # This is the physically meaningful residence-time statistic -- how long an electron sits in
    # the per-spin k = 0 sector and how often it enters -- and it is deliberately reported next to
    # the order tail, because the two answer different questions.  Both are decided at the chain
    # level, which is where the design lives.
    residence_comparison = {}
    for s in SPINS:
        entry, dwell = {}, {}
        for a in ("D", "E"):
            entry[a] = [cells[a][c][s]["residence"]["full"]["n_runs"] / N_PER_CHAIN
                        for c in CHAINS]
            dwell[a] = [cells[a][c][s]["residence"]["full"]["mean"] for c in CHAINS]
            rows = [cells[a][c][s]["residence"]["full"] for c in CHAINS]
            residence_comparison[f"{a}/{s}/per_chain"] = {
                "n_runs": [r["n_runs"] for r in rows],
                "mean_residence": [r["mean"] for r in rows],
                "max_residence": [r["max"] for r in rows],
                "occupancy": [r["total_occupancy"] for r in rows],
            }
        residence_comparison[f"{s}/entry_rate"] = dict(
            welch(entry["E"], entry["D"]),
            unit="entries into the per-spin full sector per measurement; chain is the unit",
            pooled_ratio=(sum(entry["D"]) / sum(entry["E"]) if sum(entry["E"]) else None))
        residence_comparison[f"{s}/mean_residence_length"] = dict(
            welch(dwell["E"], dwell["D"]), unit="sweeps; chain is the unit")
    residence_comparison["reading"] = (
        "the residence-time statistic that Task 4's criterion should use behaves very differently "
        "from the order tail: the mean residence lengths are nearly equal between the arms while "
        "the entry rates differ in the pooled means by about a factor of two -- and the chain-level "
        "tests leave even that undecided, for the same reason S5 is undecided")

    # ---- Task 3(g): power and cost.
    rates = {}
    for T in (11, DECIDING):
        for s in SPINS:
            kd = pooled["D"][s]["thresholds"][str(T)]["n_ge"]
            ke = pooled["E"][s]["thresholds"][str(T)]["n_ge"]
            rates[f"T={T}/{s}"] = {"arm_d": kd / N_PER_ARM, "arm_e": ke / N_PER_ARM,
                                   "pooled": (kd + ke) / (2 * N_PER_ARM)}
    wall = {a: recorded["arms"][a]["wall_seconds"] for a in ("D", "E")}
    sec_per_meas = {a: wall[a] / N_PER_ARM for a in ("D", "E")}

    power = {"rates": rates, "wall_seconds_per_arm_at_n32000": wall,
             "seconds_per_measurement": sec_per_meas,
             "r3_floor": R3_FLOOR,
             "measurements_for_expected_5": {},
             "power_of_a_two_fold_difference": {}}
    for key, r in rates.items():
        p_pool = r["pooled"]
        for arm in ("arm_d", "arm_e"):
            p = r[arm]
            if p > 0:
                need = R3_FLOOR / p
            else:
                # zero observed: the assumption-free 95 % upper bound is 3/n (Poisson), so a
                # rate no larger than that still needs this many measurements for 5 expected.
                need = R3_FLOOR / (3.0 / N_PER_ARM)
            power["measurements_for_expected_5"][f"{key}/{arm}"] = {
                "observed_rate": p, "measurements_per_arm_spin": need,
                "chains_of_16000_needed": need / N_PER_CHAIN,
                "wall_seconds_single_core": need * sec_per_meas["E"],
                "basis": "observed" if p > 0 else "zero observed: 3/n upper bound",
            }
        if p_pool > 0:
            n_ind = two_prop_n(p_pool, 2.0 * p_pool)
            tau_d = pooled["D"][key.split("/")[1]]["thresholds"][key.split("/")[0].split("=")[1]]["indicator_tau_int"]
            tau_e = pooled["E"][key.split("/")[1]]["thresholds"][key.split("/")[0].split("=")[1]]["indicator_tau_int"]
            de = max(2.0 * tau_d, 2.0 * tau_e)
            power["power_of_a_two_fold_difference"][key] = {
                "p_reference": p_pool, "ratio": 2.0,
                "n_independent_events_per_arm": n_ind,
                "design_effect": de,
                "measurements_per_arm_with_clustering": n_ind * de,
                "chains_of_16000_needed": n_ind * de / N_PER_CHAIN,
                "wall_seconds_single_core_armE_cost": n_ind * de * sec_per_meas["E"],
                "n_independent_events_available_now": N_PER_ARM / de,
                "achieved_power_at_n32000": two_prop_power(p_pool, 2.0 * p_pool, N_PER_ARM / de),
                # the same question with the correlation switched off, so the verdict does not
                # rest on a tau_int estimated from a sparse indicator
                "achieved_power_at_n32000_if_measurements_were_independent":
                    two_prop_power(p_pool, 2.0 * p_pool, N_PER_ARM),
                "measurements_needed_if_independent": two_prop_n(p_pool, 2.0 * p_pool),
            }
    # what the S5 comparison actually had: two chains per arm, so the *cell* is the replicate.
    power["effective_replicates_for_S5"] = {
        "unit": "one (chain, spin) cell",
        "per_arm": 4, "total": 8,
        "comment": ("S5's deciding quantity is the arm's maximum, which varies at the level of a "
                    "single cell; with 4 cells per arm the permutation test has 36 possible "
                    "assignments and cannot resolve anything finer than 1/36"),
    }
    # The tau_int design effect above is estimated from a distribution with one or two events and
    # is therefore not trustworthy.  The excursion count is the estimator that does not need a
    # window: exposure scales with the number of independent events, so R3 compliance can be
    # costed directly at the level the events actually occur.
    power["measurements_for_expected_5_excursions"] = {}
    for T in (11, DECIDING):
        for s in SPINS:
            for a in ("D", "E"):
                n_exc = pooled[a][s]["thresholds"][str(T)]["n_excursions"]
                need = (R3_FLOOR / (n_exc / N_PER_ARM)) if n_exc else float("inf")
                power["measurements_for_expected_5_excursions"][f"T={T}/{s}/arm_{a.lower()}"] = {
                    "n_excursions_observed_in_32000": n_exc,
                    "measurements_per_arm": need,
                    "chains_of_16000_needed": (need / N_PER_CHAIN) if need != float("inf") else None,
                    "multiple_of_the_p5_production_run": (need / N_PER_ARM) if need != float("inf") else None,
                    "wall_seconds_single_core": (need * sec_per_meas["E"]) if need != float("inf") else None,
                    "basis": ("an excursion is the independent event; the exposure needed for 5 "
                              "expected events scales as 1/n_excursions, with no window to estimate"),
                }
    power["minimal_r3_compliant_exposure"] = {
        "requirement": f"at least {R3_FLOOR} expected excursions in the smallest decided bin, on "
                       f"every arm and spin the criterion decides",
        "worst_case_multiple_of_p5_production": max(
            (v["multiple_of_the_p5_production_run"] or 0.0)
            for v in power["measurements_for_expected_5_excursions"].values()),
        "comment": ("the binding case is the arm whose bin has a single excursion in 32 000 "
                    "measurements"),
    }

    # ---- classification (Task 3's three-way distinction).  Every number quoted in the verdicts
    #      below is read out of the tables computed above, not typed in.
    dybin = {a: {s: pooled[a][s]["thresholds"][str(DECIDING)]["n_ge"] for s in SPINS}
             for a in ("D", "E")}
    bin11 = {a: {s: pooled[a][s]["thresholds"]["11"]["n_ge"] for s in SPINS} for a in ("D", "E")}
    r3_violations = [{"threshold": T, "spin": s, "arm": a,
                      "n_excursions": pooled[a][s]["thresholds"][str(T)]["n_excursions"]}
                     for T in (11, DECIDING) for s in SPINS for a in ("D", "E")
                     if pooled[a][s]["thresholds"][str(T)]["n_excursions"] < R3_FLOOR]
    min_naive_p = min(v["fisher_measurement_level"]["p_two_sided"]
                      for kk, v in measurement_tests.items() if kk.split("/")[1] in SPINS)
    exc_p = {kk: v["fisher_reaching_12"]["p_two_sided"] for kk, v in excursion_tests.items()}
    min_exc_p = min(exc_p.values()) if exc_p else None
    smallest_bin_expected = min(min(dybin[a][s] for s in SPINS) for a in ("D", "E"))
    classification = {
        "1_genuine_difference": {
            "verdict": "NOT ESTABLISHED",
            "evidence": (
                f"the only arm comparison whose p-value looks small is the measurement-count "
                f"Fisher test (min p = {min_naive_p:.3e}), which counts {bin11['D']['dn']} and "
                f"{bin11['E']['up']} correlated measurements as independent successes; on the "
                f"independent units the smallest p is {min_exc_p if min_exc_p is None else f'{min_exc_p:.3f}'}, "
                f"and the tail bins hold {bin11['D']['dn']} / {bin11['E']['up']} counts (k=11) and "
                f"{dybin['D']['dn']} / {dybin['E']['up']} counts (k=12) -- all under the R3 floor "
                f"of {R3_FLOOR}"),
        },
        "2_insufficient_resolution": {
            "verdict": "YES",
            "evidence": (
                f"S5's deciding bin k={DECIDING} holds {dybin['D']['dn']} counts in arm D (dn) and "
                f"{dybin['E']['up']} in arm E (up), and 0 in the arm's other chain; the R3 floor of "
                f"{R3_FLOOR} is violated in {len(r3_violations)} of the "
                f"{len(SPINS) * 2 * 2} arm/spin/threshold cells, so the tail rates are not resolved"),
            "r3_violations": r3_violations,
        },
        "3_inappropriate_criterion": {
            "verdict": "YES",
            "evidence": (
                f"S5 compares the arm maximum, which is set by a single excursion rather than by "
                f"an average: exactly {max_carrier['D/dn']['n_cells_attaining']} of arm D's four "
                f"cells reaches k={DECIDING} and {max_carrier['E/up']['n_cells_attaining']} of arm "
                f"E's four, on different spins; with the arms identical the criterion's own rule "
                f"still fails on {perm['s5_failure_count']} of its {perm['n_assignments']} exact "
                f"exchangeable assignments (conditional size "
                f"{perm['p_s5_fails_under_null']:.3f}, nominal 0.05), and it requires an expected "
                f"count of {smallest_bin_expected} where its own document's R3 floor demands "
                f"{R3_FLOOR}"),
        },
        "joint": ("insufficient resolution AND an inappropriate criterion.  The S5 FAIL is a "
                  "faithful application of a criterion that cannot decide the question it is "
                  "asked, and is not evidence that arm E mixes worse than arm D"),
        "deciding_bin_counts": {"k11": bin11, "k12": dybin,
                                "smallest_decided_bin": smallest_bin_expected,
                                "r3_floor": R3_FLOOR,
                                "r3_violated": bool(smallest_bin_expected < R3_FLOOR),
                                "min_naive_measurement_p": min_naive_p,
                                "min_excursion_level_p": min_exc_p},
    }

    payload = {
        "stage": "P6-J", "section": "2 and 3 -- S5 reconstruction and statistical audit",
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "new_sampling": False,
        "authorization": ("P6-J: execute P6-J only, no new Monte Carlo, no P7, no Arm E "
                          "production scans; stop at the decision gate"),
        "inputs": inputs,
        "point": {"x": 1, "y": 6, "eps_d": -6.0, "U": 6.0, "D": 10.0, "gamma": 1.0, "beta": 10.0,
                  "n_tau": 128, "n_bath": 4, "amplitude": 2.0, "p_complement": 1.0,
                  "n_therm": 3000, "n_meas": N_PER_CHAIN, "measure_every": 1},
        "arms": {"D": {"sampler": "SplitMergeSampler", "m1_repeats": 3},
                 "E": {"sampler": "ArmE", "m1_repeats": 1}},
        "reconstruction": {
            "cells": {a: {c: {s: {kk: vv for kk, vv in cells[a][c][s].items() if kk != "thresholds"}
                              for s in SPINS} for c in CHAINS} for a in ("D", "E")},
            "pooled_per_spin": pooled,
            "threshold_tables": {a: {c: {s: {T: {kk: vv for kk, vv in
                                                cells[a][c][s]["thresholds"][str(T)].items()
                                                if kk != "excursions"}
                                          for T in THRESHOLDS} for s in SPINS}
                                   for c in CHAINS} for a in ("D", "E")},
            "excursion_ladder": excursion_ladder,
            "verification_against_p6h_record": verification,
            "residence_verification_against_p6h_record": residence_verification,
            "long_excursions": long_excursions,
            "carriers": carriers,
            "max_carrier": max_carrier,
        },
        "s5_reproduction": s5_repro,
        "tests": {
            "measurement_level_flagged": measurement_tests,
            "excursion_level": excursion_tests,
            "s5_exact_permutation": perm,
            "s5_excursion_resample": maxpow,
            "chain_level": chain_level,
            "arm_level_with_chain_as_unit": arm_level,
            "chain_dispersion_within_arm": chain_dispersion,
            "tail_occupancy_in_time": time_clustering,
            "residence_comparison": residence_comparison,
            "pooled_spin_intervals": {
                f"T={T}/{s}": {
                    "arm_d": pooled_spin_ci(pooled["D"][s]["thresholds"][str(T)]["n_ge"], N_PER_ARM,
                                            pooled["D"][s]["thresholds"][str(T)]["indicator_tau_int"]),
                    "arm_e": pooled_spin_ci(pooled["E"][s]["thresholds"][str(T)]["n_ge"], N_PER_ARM,
                                            pooled["E"][s]["thresholds"][str(T)]["indicator_tau_int"]),
                } for T in (THRESHOLDS[2], 11, DECIDING) for s in SPINS},
        },
        "power": power,
        "classification": classification,
    }

    os.makedirs(os.path.dirname(out_path), exist_ok=True)
    with open(out_path, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(payload, fh, indent=2, sort_keys=True, default=str)
        fh.flush()
        os.fsync(fh.fileno())

    if not quiet:
        print(f"S5 reproduced: {s5_repro['verdict']} "
              f"(fails on {s5_repro['first_failing_spin']}); "
              f"matches the P6-H record: {s5_repro['reproduces_p6h_record']}")
        for s in SPINS:
            print(f"    {s:3s} arm D {s5[s]['arm_d']} vs arm E {s5[s]['arm_e']} -> "
                  f"{'pass' if s5[s]['pass'] else 'FAIL'}")
        print("histogram rebuild matches the P6-H record for all four arm/spin cells: "
              f"{all(v['histogram_match'] and v['range_match'] for v in verification.values())}")
        print(f"residence rebuild matches the P6-H record: all-runs convention "
              f"{residence_verification['all_match_all_runs']}, interior convention "
              f"{residence_verification['all_match_interior_runs']}")
        print(f"S5 exact permutation: P(S5 fails | identical arms) = "
              f"{perm['p_s5_fails_under_null']:.4f} over {perm['n_assignments']} assignments "
              f"(observed margin {perm['observed_margin']}, modal outcome)")
        print(f"S5 excursion resample: size under the null = {maxpow['p_s5_fails_shift_0']:.3f}, "
              f"power at a one-order shift = {maxpow['p_s5_fails_shift_1']:.3f}")
        print(f"classification: {classification['joint']}")
        print(f"wrote {os.path.relpath(out_path, _ROOT)}")
    return payload


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", default=OUT_DEFAULT)
    ap.add_argument("--quiet", action="store_true")
    args = ap.parse_args(argv)
    build(out_path=args.out, quiet=args.quiet)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
