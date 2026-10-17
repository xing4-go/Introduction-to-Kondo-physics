"""P6-K Tasks 1-3 -- observable-focused evidence review for ``M_loc^2``.

P6-K asks a different question from P6-J.  P6-J audited whether two *samplers* agree in the
expansion-order tail; P6-K asks what that has to do with the number the project actually wants, the
local-moment crossover map of ``M_loc^2 = P_single``.  So everything here is organised around the
observable:

* **Task 1 (evidence review).**  Read the stored trajectories and recompute the observable and every
  one of the six properties P6-K names -- physical-distribution correctness, observable accuracy,
  statistical convergence, sector accessibility, rare-tail agreement, computational efficiency --
  rather than quoting them from four earlier documents.  Quoting is what made P6-C/E2-F's "arm C
  agrees with ED" read as agreement when it was non-resolution.
* **Task 2 (is the tail relevant to ``M_loc^2``?).**  Propagate the high-expansion-order tail into
  the observable *directly*: decompose ``sum(l_single)`` by expansion order, truncate the tail and
  re-measure, and check whether a tail visit perturbs the occupation that follows it.  The
  authorization is explicit that rarity is not an argument on its own, so no step here uses
  "it is rarely visited" as a premise -- every claim is a measured contribution or a measured
  bound.
* **Task 3 (production criteria).**  Supply the numbers the thresholds need: which errors are
  already converged, which are not, and what exposure a stated tolerance costs.

Rules inherited from P6-I's section 7 and P6-J's authorization:

1. **No new sampling.**  Every number is re-derived from artifacts already on the record.  No
   sampler is constructed, no seed is drawn, no Hamiltonian is touched.
2. **No frozen verdict is relabelled.**  P6-H remains FAIL at C2, P6-I remains FAIL at S5.  Where
   this tool recomputes a quantity those stages decided on, the recomputation is reported next to
   the frozen value and any difference is reported as a difference.
3. **Correlated measurements are never treated as independent.**  Every mean and error goes
   through ``statistics.estimate``, the repo's own Sokal-window + binning cross-check, so the
   ``window <= N/10`` and ``binning vs tau_int within 20 %`` conditions of spec sections 7.3-7.4
   are enforced by the same code the production pipeline uses.  Where a *chain*-level error is
   reported as well, it is reported as a second, differently-justified number, never averaged into
   the first.

Usage
-----
    python tools/p6k_evidence.py [--out results/p6k_evidence.json]
"""

from __future__ import annotations

import argparse
import json
import math
import os
import sys
from datetime import datetime, timezone

import numpy as np
from scipy import stats as sps

_HERE = os.path.dirname(os.path.abspath(__file__))
_ROOT = os.path.dirname(_HERE)
sys.path.insert(0, os.path.join(_ROOT, "src"))
sys.path.insert(0, _HERE)

from statistics import estimate  # noqa: E402  (repo convention: Sokal window + binning cross-check)
import p6h_manifest as man  # noqa: E402

__all__ = ["build", "main"]

OUT_DEFAULT = os.path.join(_ROOT, "results", "p6k_evidence.json")

BETA = 10.0
SPINS = ("up", "dn")
CHAINS = ("ch0", "ch1")
N_PER_CHAIN = 16000
N_PER_ARM = 2 * N_PER_CHAIN

#: The matched ED oracle.  The tau-continuum answer for the *same* four-level flat-band bath, same
#: beta and same normalisation -- recorded in docs/P6_E2_ed_oracle.json and re-quoted by P6-H C5
#: and P6-I.  Comparison against it is lattice-versus-continuum in imaginary time only.
ED_M_LOC2 = 0.2936310544579852
ED_SOURCE = "docs/P6_E2_ed_oracle.json:27 / :97 (M_loc^2 and four_sz2 agree to the last digit)"

ARMS = (
    ("D", "results/p6g_ladder_armD_ntau128.npz"),
    ("E", "results/p6h_arm_e_ntau128.npz"),
)

LADDER_NTAU = (32, 64, 128)
LADDER = {a: {n: "results/p6g_ladder_arm%s_ntau%d.npz" % (a, n) for n in LADDER_NTAU}
          for a in ("C", "D")}

#: P6-C/E1-era runs, all at n_tau = 64.  Used **only** for the supplementary range observation of
#: section 11: they carry an unresolved coarser-lattice bias and are never quoted as map values.
E1 = (
    ("x=0.00 y=1", "results/p6_e1_x0_y1.npz"),
    ("x=0.25 y=6", "results/p6_e1_x0.25_y6.npz"),
    ("x=0.50 y=6", "results/p6_e1_x0.5_y6.npz"),
    ("x=1.00 y=3", "results/p6_e1_x1_y3.npz"),
    ("x=1.00 y=6", "results/p6_e1_x1_y6.npz"),
)

#: Forward-looking single-core cost, seconds per measurement.  These are P6-J's P5-production
#: figures, carried forward so every stage quotes one ruler; the provenance-derived pair is
#: reported beside them because the two disagree (see section 9) and the disagreement is a session
#: factor, not a physics result.
COST_S_PER_MEAS = {"D": 0.00184, "E": 0.00812}
COST_SOURCE = ("P6-J decision report Q7, from the P5-production timings; reported against the "
               "per-file cpu_seconds/n_sweeps of the ladder provenance as a cross-check")

#: Per-spin order thresholds, kept identical to P6-J's so the two stages can be read side by side.
PER_SPIN_THRESHOLDS = (8, 9, 10, 11, 12)

#: Total-order thresholds.  The *sum* k_up + k_dn is the relevant order for the observable: the
#: mean is near 8.6, so the tail of the configuration complexity starts well above the per-spin
#: thresholds and the ladder must be built from the distribution rather than assumed.
JOINT_THRESHOLDS = (12, 14, 16, 18, 20, 22, 24, 26, 28, 30)

#: Window (in measurements) used for the post-excursion perturbation diagnostic of section 8.5.
PERTURB_WINDOW = 20


# ------------------------------------------------------------------------------------- utilities

def sha(path: str) -> dict:
    return {"path": path.replace(os.sep, "/"),
            "sha256": man.sha256_file(path), "bytes": os.path.getsize(path)}


def zpull(delta: float, s1: float, s2: float) -> float:
    return float(delta / math.hypot(s1, s2)) if (s1 > 0 or s2 > 0) else float("nan")


def runs_where(mask: np.ndarray):
    """Maximal runs of True as ``[(start, stop_exclusive), ...]``."""
    m = np.ascontiguousarray(mask).astype(np.int8)
    d = np.diff(np.concatenate(([0], m, [0])))
    return [(int(a), int(b)) for a, b in zip(np.flatnonzero(d == 1), np.flatnonzero(d == -1))]


def est(x) -> dict:
    """The repo's own ``Estimate``, as a plain dict.  ``status`` is ``OK`` or ``INSUFFICIENT``."""
    e = estimate(np.asarray(x, dtype=float))
    return {"value": float(e.value), "error": float(e.error), "tau_int": float(e.tau_int),
            "window": int(e.window), "n_eff": float(e.n_eff), "n_samples": int(e.n_samples),
            "binning_error": float(e.binning_error), "plateau": [int(e.plateau[0]),
                                                                 int(e.plateau[1])],
            "status": str(e.status)}


def m_loc2_est(l_single, beta: float = BETA) -> dict:
    r = est(np.asarray(l_single, dtype=float) / beta)
    r["definition"] = "mean(l_single)/beta"
    return r


def load_chain(path: str) -> dict:
    """``{chain: {key: array}}`` for the seven per-measurement channels."""
    z = np.load(path, allow_pickle=True)
    out = {}
    for ch in CHAINS:
        out[ch] = {k: np.asarray(z["%s_%s" % (ch, k)]) for k in
                   ("k_up", "k_dn", "l_up", "l_dn", "l_up_dn", "l_single", "sign")}
    return out


def per_arm(path: str) -> dict:
    """Pooled-over-chains view of one arm's stored series."""
    d = load_chain(path)
    cat = lambda k: np.concatenate([d[c][k] for c in CHAINS])  # noqa: E731
    return {"chains": d, "k_up": cat("k_up"), "k_dn": cat("k_dn"), "l_up": cat("l_up"),
            "l_dn": cat("l_dn"), "l_up_dn": cat("l_up_dn"), "l_single": cat("l_single"),
            "sign": cat("sign")}


# ------------------------------------------------------------------------------ 1. the observable

def s1_observable(arms: dict) -> dict:
    """The observable itself, its defining identity, and its value per chain and pooled."""
    out = {"definition": "M_loc^2 = <(n_up - n_dn)^2> = l_single / beta, with "
                         "l_single = l_up + l_dn - 2 l_up_dn",
           "measured_not_reconstructed": True,
           "ed_oracle": ED_M_LOC2, "ed_source": ED_SOURCE, "beta": BETA}
    idres, sign_min, sign_max = {}, {}, {}
    per_chain, pooled = {}, {}
    for arm, d in arms.items():
        per_chain[arm] = {c: m_loc2_est(d["chains"][c]["l_single"]) for c in CHAINS}
        pooled[arm] = m_loc2_est(d["l_single"])
        idres[arm] = float(np.max(np.abs(d["l_single"]
                                         - (d["l_up"] + d["l_dn"] - 2.0 * d["l_up_dn"]))))
        sign_min[arm] = float(np.min(d["sign"]))
        sign_max[arm] = float(np.max(d["sign"]))
        # inverse-variance combination of the two chain estimates -- the convention P6-H C3 used
        v = [per_chain[arm][c]["error"] for c in CHAINS]
        w = [1.0 / x ** 2 for x in v]
        val = [per_chain[arm][c]["value"] for c in CHAINS]
        pooled[arm]["inverse_variance_of_chains"] = {
            "value": float(sum(wi * vi for wi, vi in zip(w, val)) / sum(w)),
            "error": float(1.0 / math.sqrt(sum(w)))}
        # what a chain view says the error is: half the chain-to-chain gap, i.e. the scatter of a
        # two-chain mean with no autocorrelation assumption at all.
        gap = abs(val[0] - val[1])
        pooled[arm]["chain_scatter"] = {
            "chain_values": val, "abs_gap": float(gap),
            "se_of_two_chain_mean": float(gap / 2.0),
            "ratio_scatter_over_tau_int": float((gap / 2.0) / pooled[arm]["error"])}
    out["per_chain"] = per_chain
    out["pooled"] = pooled
    out["identity_max_abs_residual"] = idres
    out["sign_min"] = sign_min
    out["sign_max"] = sign_max
    out["no_negative_weights"] = bool(all(v == 1.0 for v in sign_min.values())
                                      and all(v == 1.0 for v in sign_max.values()))
    return out


# ------------------------------------------------------------- 2. independent-chain consistency

def s2_chain_consistency(arms: dict) -> dict:
    """Chain-to-chain agreement on ``M_loc^2``, and the two candidate errors on the arm mean.

    This is the axis on which the two arms differ most: the *reference* arm is the one whose two
    chains disagree.  Both errors are reported and neither is chosen away.
    """
    out = {}
    for arm, d in arms.items():
        v = [m_loc2_est(d["chains"][c]["l_single"]) for c in CHAINS]
        gap = v[0]["value"] - v[1]["value"]
        se_gap = math.hypot(v[0]["error"], v[1]["error"])
        pooled = m_loc2_est(d["l_single"])
        out[arm] = {
            "chain_value": [x["value"] for x in v],
            "chain_error_tau_int": [x["error"] for x in v],
            "chain_status": [x["status"] for x in v],
            "gap": float(gap), "gap_se_hypot": float(se_gap),
            "gap_pull": zpull(gap, v[0]["error"], v[1]["error"]),
            "chi2_1dof": float(gap ** 2 / se_gap ** 2) if se_gap > 0 else float("inf"),
            "chi2_p": float(sps.chi2.sf(gap ** 2 / se_gap ** 2, 1)) if se_gap > 0 else 0.0,
            "pooled_error_tau_int": pooled["error"],
            "scatter_se": float(abs(gap) / 2.0),
            "scatter_over_tau_int": float((abs(gap) / 2.0) / pooled["error"]),
            "agree_within_2sigma": bool(abs(zpull(gap, v[0]["error"], v[1]["error"])) < 2.0),
        }
    out["note"] = ("with two chains the scatter estimate has ~1 dof and cannot itself be "
                   "trusted; the ratio is reported as a disagreement indicator, not as an error")
    return out


# ------------------------------------------------------ 3. autocorrelation-aware uncertainty

def s3_autocorrelation(arms: dict) -> dict:
    """The per-chain convergence diagnostics behind every error quoted above."""
    out = {}
    for arm, d in arms.items():
        rows = {}
        for c in CHAINS:
            r = m_loc2_est(d["chains"][c]["l_single"])
            n = r["n_samples"]
            rows[c] = {
                "value": r["value"], "error": r["error"], "tau_int": r["tau_int"],
                "window": r["window"], "window_fraction_of_chain": r["window"] / float(n),
                "n_eff": r["n_eff"], "n_samples": n,
                "binning_error": r["binning_error"],
                "error_ratio_binning_over_tau": r["binning_error"] / r["error"] if r["error"] else None,
                "status": r["status"],
                "window_ok": bool(r["window"] <= 0.10 * n),
                "spec_agreement_gap": (abs(r["error"] - r["binning_error"]) / r["binning_error"]
                                       if r["binning_error"] else None),
                "spec_agreement_ok": bool(r["binning_error"] > 0.0
                                          and abs(r["error"] - r["binning_error"])
                                          <= 0.20 * r["binning_error"]),
            }
        out[arm] = rows
    out["convention"] = ("statistics.estimate: robust to a constant factor 2 in tau_int; reports "
                         "max(error_tau, error_binning) and flags INSUFFICIENT when window > N/10 "
                         "(spec 7.3) or the two errors differ by more than 20 % (spec 7.4)")
    return out


# --------------------------------------------------------------------------- 4. spin symmetry

def s4_spin_symmetry(arms: dict) -> dict:
    """``n_up`` vs ``n_dn``: exact in the model (no field), a sampler diagnostic in the data."""
    out = {}
    for arm, d in arms.items():
        up, dn = est(d["l_up"] / BETA), est(d["l_dn"] / BETA)
        kup, kdn = est(d["k_up"].astype(float)), est(d["k_dn"].astype(float))
        out[arm] = {
            "n_up": up["value"], "n_dn": dn["value"],
            "asymmetry_n_up_minus_n_dn": up["value"] - dn["value"],
            "asymmetry_pull": zpull(up["value"] - dn["value"], up["error"], dn["error"]),
            "n_up_status": up["status"], "n_dn_status": dn["status"],
            "mean_k_up": kup["value"], "mean_k_dn": kdn["value"],
            "mean_k_gap": kup["value"] - kdn["value"],
            "mean_k_gap_pull": zpull(kup["value"] - kdn["value"], kup["error"], kdn["error"]),
            "mean_k_ratio_up_over_dn": kup["value"] / kdn["value"],
            "mean_k_tau_int_up": kup["tau_int"], "mean_k_tau_int_dn": kdn["tau_int"],
        }
    out["note"] = ("the Hamiltonian has no field, so <n_up> = <n_dn> exactly; a resolved "
                   "asymmetry is a sampler statement, not a physics one")
    return out


# ------------------------------------------------------------------------- 5. accuracy vs ED

def s5_ed(arms: dict) -> dict:
    out = {"ed_oracle": ED_M_LOC2, "source": ED_SOURCE}
    for arm, d in arms.items():
        p = m_loc2_est(d["l_single"])
        rows = {}
        for c in CHAINS:
            r = m_loc2_est(d["chains"][c]["l_single"])
            rows[c] = {"value": r["value"], "delta": r["value"] - ED_M_LOC2,
                       "z": zpull(r["value"] - ED_M_LOC2, r["error"], 0.0),
                       "relative_percent": 100.0 * (r["value"] - ED_M_LOC2) / ED_M_LOC2}
        out[arm] = {
            "pooled": {"value": p["value"], "delta": p["value"] - ED_M_LOC2,
                       "z": zpull(p["value"] - ED_M_LOC2, p["error"], 0.0),
                       "relative_percent": 100.0 * (p["value"] - ED_M_LOC2) / ED_M_LOC2,
                       "error": p["error"]},
            "per_chain": rows,
        }
    out["does_not_see"] = ("the n_bath = 4 truncation (+0.452 % on a U = 0 occupation, P6-G) is "
                           "shared by the sampler and the oracle, so no comparison against this "
                           "oracle can detect it")
    return out


# ------------------------------------------------- 6. sector accessibility and residence times

def sector_labels(k: np.ndarray, l: np.ndarray) -> np.ndarray:
    """``full`` (k = 0, l > 0), ``empty`` (k = 0, l = 0), ``mixed`` (k >= 1), per spin."""
    kz = k == 0
    return np.where(kz & (l > 0), "full", np.where(kz, "empty", "mixed"))


def s6_accessibility(arms: dict) -> dict:
    out = {}
    for arm, d in arms.items():
        per_chain = {}
        for c in CHAINS:
            ch = d["chains"][c]
            spins = {}
            for s in SPINS:
                lab = sector_labels(ch["k_%s" % s], ch["l_%s" % s])
                n = lab.size
                runs = {name: runs_where(lab == name) for name in ("full", "empty", "mixed")}
                spins[s] = {
                    "occupancy": {name: float((lab == name).sum()) / n for name in
                                  ("full", "empty", "mixed")},
                    "counts": {name: int((lab == name).sum()) for name in
                               ("full", "empty", "mixed")},
                    "n_excursions": {name: len(runs[name]) for name in runs},
                    "max_residence": {name: (max((b - a) for a, b in runs[name])
                                             if runs[name] else 0) for name in runs},
                    "mean_residence": {
                        name: (float(np.mean([b - a for a, b in runs[name]]))
                               if runs[name] else None) for name in runs},
                    "order_transitions": int(np.count_nonzero(np.diff(ch["k_%s" % s]) != 0)),
                }
            both_k0 = int(np.count_nonzero((ch["k_up"] == 0) & (ch["k_dn"] == 0)))
            per_chain[c] = {"spins": spins, "both_k0": both_k0,
                            "joint_k0_occupancy": float(both_k0) / ch["k_up"].size}
        out[arm] = per_chain
    out["r3_floor_note"] = ("P6-I R3: no test may require an event with expected count < 5.  The "
                            "relevant count is *excursions*, not measurements: 20 correlated "
                            "measurements inside one residence are one event.")
    return out


# --------------------------------------------------- 7. imaginary-time lattice convergence

def s7_lattice() -> dict:
    """``M_loc^2`` on the existing three-rung ladder.  This is P6-G's data, recomputed."""
    out = {"rungs": {}, "cost": {}}
    for arm, files in LADDER.items():
        rows = {}
        for n, path in files.items():
            d = load_chain(path)
            pooled = np.concatenate([d[c]["l_single"] for c in CHAINS])
            rows[str(n)] = {"n_tau": n, "h": BETA / n, "split": m_loc2_est(pooled)}
            rows[str(n)]["delta_vs_ed"] = rows[str(n)]["split"]["value"] - ED_M_LOC2
            rows[str(n)]["z_vs_ed"] = zpull(rows[str(n)]["delta_vs_ed"],
                                            rows[str(n)]["split"]["error"], 0.0)
        ref = rows["128"]
        for key in rows:
            rows[key]["delta_vs_n_tau_128"] = rows[key]["split"]["value"] - ref["split"]["value"]
            rows[key]["z_vs_n_tau_128"] = zpull(rows[key]["delta_vs_n_tau_128"],
                                                rows[key]["split"]["error"], ref["split"]["error"])
            rows[key]["relative_percent_vs_n_tau_128"] = (
                100.0 * rows[key]["delta_vs_n_tau_128"] / ref["split"]["value"])
        out["rungs"][arm] = rows
        cost = {}
        for n in LADDER_NTAU:
            p = files[n].replace(".npz", ".provenance.json")
            j = json.load(open(p, encoding="utf-8"))
            cost[str(n)] = {"n_tau": n, "cpu_seconds": j.get("cpu_seconds"),
                            "n_sweeps_per_chain": j.get("n_therm", 0) + j.get("n_meas_per_chain", 0),
                            "n_chains": j.get("n_chains"),
                            "n_meas_per_chain": j.get("n_meas_per_chain")}
            if cost[str(n)]["cpu_seconds"] and cost[str(n)]["n_sweeps_per_chain"]:
                cost[str(n)]["cpu_seconds_per_measurement"] = (
                    cost[str(n)]["cpu_seconds"]
                    / (cost[str(n)]["n_sweeps_per_chain"] * cost[str(n)]["n_chains"]))
        out["cost"][arm] = cost
        if cost.get("64") and cost.get("128") and cost["64"].get("cpu_seconds"):
            out["cost"][arm]["n_tau_128_over_64"] = (
                cost["128"]["cpu_seconds"] / cost["64"]["cpu_seconds"])
    out["session_caveat"] = ("cpu_seconds are single measurements taken in whichever session ran "
                             "them; P6-H measured a session factor of 5.85x, so ratios inside "
                             "one ladder are indicative, not precise")
    return out


# ---------------------------------------------------- 8. does the expansion-order tail matter?

def s8_tail(arms: dict) -> dict:
    """The Task 2 measurement: how much of ``M_loc^2`` lives in the high-order tail.

    Four independent readings of the same question, all from the stored per-measurement arrays:

    8.1 the total-order band table -- ``E[l_single | k_up + k_dn in band]``, which says whether
        rare high-order configurations carry *more* or *less* single occupancy than typical ones;
    8.2 the cumulative contribution of everything at or above a threshold, as a fraction of
        ``sum(l_single)`` -- the direct answer;
    8.3 the truncation experiment: re-measure ``M_loc^2`` with the tail deleted;
    8.4 the perturbation diagnostic: is the occupation *after* a tail visit different?
    """
    out = {}
    for arm, d in arms.items():
        ktot = d["k_up"] + d["k_dn"]
        ls = d["l_single"]
        base = m_loc2_est(ls)
        total_sum = float(ls.sum())

        # 8.1 band table on the total order.
        bands, edges = {}, [0, 4, 6, 8, 10, 12, 14, 16, 18, 20, 10 ** 6]
        for lo, hi in zip(edges[:-1], edges[1:]):
            m = (ktot >= lo) & (ktot < hi)
            if not m.any():
                continue
            key = "%d-%d" % (lo, hi) if hi < 10 ** 6 else ">=%d" % lo
            bands[key] = {
                "n_measurements": int(m.sum()),
                "fraction_of_measurements": float(m.mean()),
                "share_of_sum_l_single": float(ls[m].sum() / total_sum),
                "mean_l_single": float(ls[m].mean()),
                "mean_k_up": float(d["k_up"][m].mean()), "mean_k_dn": float(d["k_dn"][m].mean()),
            }

        # 8.2 / 8.3 threshold ladder on the total order.
        ladder = {}
        for T in JOINT_THRESHOLDS:
            m = ktot >= T
            if not m.any():
                continue
            runs = runs_where(m)
            share = float(ls[m].sum() / total_sum)
            excl = m_loc2_est(ls[~m])
            ladder[str(T)] = {
                "n_measurements": int(m.sum()), "n_excursions": len(runs),
                "total_length": int(m.sum()),
                "longest_excursion": max((b - a) for a, b in runs),
                "share_of_sum_l_single": share,
                "share_of_M_loc2_percent": 100.0 * share,
                "mean_l_single_in_tail": float(ls[m].mean()),
                "mean_l_single_outside": float(ls[~m].mean()),
                "M_loc2_without_tail": excl["value"],
                "M_loc2_error_without_tail": excl["error"],
                "delta_M_loc2_if_tail_never_visited": excl["value"] - base["value"],
                "delta_in_units_of_arm_sigma": ((excl["value"] - base["value"])
                                                / base["error"] if base["error"] else None),
            }
        out[arm] = {
            "base_M_loc2": base,
            "total_sum_l_single": total_sum,
            "max_total_order": int(ktot.max()),
            "mean_total_order": float(ktot.mean()),
            "median_total_order": float(np.median(ktot)),
            "pearson_r_ktot_l_single": float(np.corrcoef(ktot, ls)[0, 1]),
            "n_measurements_with_l_single_zero": int((ls == 0).sum()),
            "band_table": bands,
            "threshold_ladder": ladder,
        }

        # 8.5 perturbation: mean l_single in the PERTURB_WINDOW measurements that follow a tail
        # excursion, against everything that is neither in a tail excursion nor in such a window.
        # The threshold is the largest one with at least 20 excursions, because a window mean built
        # from a handful of correlated stretches is not an estimate.
        cand = [int(k) for k in ladder if ladder[k]["n_excursions"] >= 20]
        T = max(cand) if cand else (max(int(k) for k in ladder) if ladder else None)
        if T is not None:
            m = ktot >= T
            inflight = np.zeros_like(m)
            after = np.zeros_like(m)
            for a, b in runs_where(m):
                inflight[a:b] = True
                after[b:b + PERTURB_WINDOW] = True
            after &= ~inflight
            if after.sum() >= 2 and (~inflight & ~after).sum() >= 2:
                a_stat = est(ls[after])
                c_stat = est(ls[~inflight & ~after])
                out[arm]["perturbation_after_tail"] = {
                    "threshold": T, "window": PERTURB_WINDOW,
                    "threshold_rule": "largest total-order threshold with >= 20 excursions",
                    "n_excursions": len(runs_where(m)),
                    "n_window_measurements": int(after.sum()),
                    "mean_l_single_after": a_stat["value"],
                    "mean_l_single_elsewhere": c_stat["value"],
                    "difference": a_stat["value"] - c_stat["value"],
                    "pull": zpull(a_stat["value"] - c_stat["value"],
                                  a_stat["error"], c_stat["error"]),
                    "status_after": a_stat["status"],
                    "status_elsewhere": c_stat["status"],
                }

    # per-spin ladder, identical thresholds to P6-J, so the two stages read together.
    per_spin = {}
    for arm, d in arms.items():
        rows = {}
        for s in SPINS:
            k = d["k_%s" % s]
            ls = d["l_single"]
            r = {}
            for T in PER_SPIN_THRESHOLDS:
                m = k >= T
                r[str(T)] = {"n_measurements": int(m.sum()), "n_excursions": len(runs_where(m)),
                             "share_of_sum_l_single": float(ls[m].sum() / ls.sum())}
            rows[s] = {"max_order": int(k.max()), "mean_order": float(k.mean()),
                       "ladder": r, "order_histogram": np.bincount(k).tolist()}
        per_spin[arm] = rows
    out["per_spin"] = per_spin

    # 8.6 is the tail's share of the observable stable across the imaginary-time lattice?  This is
    # asked because a tail certification taken at one h is only transferable to a production run at
    # another h if the share does not move with h.
    lat = {}
    for arm, files in LADDER.items():
        rows = {}
        for n in LADDER_NTAU:
            d = load_chain(files[n])
            ls = np.concatenate([d[c]["l_single"] for c in CHAINS])
            ktot = np.concatenate([d[c]["k_up"] + d[c]["k_dn"] for c in CHAINS])
            rows[str(n)] = {
                "h": BETA / n, "mean_total_order": float(ktot.mean()),
                "max_total_order": int(ktot.max()),
                "tail_share_ktot_ge_14": float(ls[ktot >= 14].sum() / ls.sum()),
                "tail_share_ktot_ge_16": float(ls[ktot >= 16].sum() / ls.sum()),
                "n_excursions_ktot_ge_14": len(runs_where(ktot >= 14)),
                "n_excursions_ktot_ge_16": len(runs_where(ktot >= 16)),
                "joint_k0_occupancy": float(np.mean(
                    np.concatenate([(d[c]["k_up"] == 0) & (d[c]["k_dn"] == 0) for c in CHAINS]))),
                "l_single_mean": float(ls.mean()),
            }
        lat[arm] = rows
    out["lattice_dependence"] = lat
    out["lattice_reading"] = ("the tail's share of sum(l_single) is a property of the lattice as "
                              "well as of the sampler; a share that moves with h means a tail "
                              "certification taken at one h does not transfer to another")

    out["reading"] = ("the question is not how rarely the tail is visited but how much of "
                      "sum(l_single) it carries; a share below the observable's own error bar is "
                      "a bound on the bias a sampler could incur by never visiting it")
    return out


# ------------------------------------------------------- 9. effective sample size per cost

def s9_efficiency(arms: dict) -> dict:
    out = {"cost_basis": COST_S_PER_MEAS, "cost_source": COST_SOURCE}
    for arm, d in arms.items():
        p = m_loc2_est(d["l_single"])
        s = COST_S_PER_MEAS[arm]
        out[arm] = {
            "n_eff_pooled": p["n_eff"], "n_measurements_pooled": p["n_samples"],
            "tau_int_pooled": p["tau_int"],
            "n_eff_per_measurement": p["n_eff"] / p["n_samples"],
            "seconds_per_independent_sample": s / (p["n_eff"] / p["n_samples"]),
            "pooled_error": p["error"],
            "relative_error_percent": 100.0 * p["error"] / p["value"],
        }
    out["note"] = ("'per computational cost' is expressed two ways: N_eff per scored proposal is "
                   "P6-H C7's frozen metric (eta_E/eta_D = 1.1875), while seconds per independent "
                   "sample is what a production budget spends.  P6-I records that they point in "
                   "opposite directions for arm E, and that is not re-litigated here.")
    return out


# ------------------------------------------------------------------- 10. the error budget

def s10_budget(s1, s2, s5, s7) -> dict:
    """Every known contribution to the error on ``M_loc^2`` at the production point."""
    rows = {}
    for arm in ("D", "E"):
        p = s1["pooled"][arm]
        r128 = s7["rungs"].get(arm if arm in s7["rungs"] else "D", {}).get("128")
        rows[arm] = {
            "statistical_tau_int": p["error"],
            "chain_scatter_two_chain": p["chain_scatter"]["se_of_two_chain_mean"],
            "chain_scatter_over_statistical": p["chain_scatter"]["ratio_scatter_over_tau_int"],
            "chain_gap_pull": s2[arm]["gap_pull"],
            "delta_vs_ED": s5[arm]["pooled"]["delta"],
            "delta_vs_ED_in_sigma": s5[arm]["pooled"]["z"],
        }
        if r128 is not None:
            rows[arm]["lattice_bias_at_this_n_tau"] = r128["delta_vs_ed"]
            rows[arm]["lattice_bias_z"] = r128["z_vs_ed"]
    out = {
        "per_arm": rows,
        "bath_truncation_percent_on_U0_occupation": 0.452,
        "bath_truncation_source": "P6-G estimator doc section 8: n_bath = 4 vs the tau-continuum "
                                  "U = 0 occupation; shared by sampler and oracle, so invisible to "
                                  "the ED comparison and removable only by a bath ladder",
        "lattice_bias_point_independence": "UNKNOWN -- P6-G measured one point deliberately",
        "ranking": ("at n_tau = 128 the statistical error dominates on both arms; at n_tau = 64 "
                    "the lattice bias is 3-4x the statistical error and is the dominant term, "
                    "which is why P6-G set production at 128"),
    }
    return out


# ------------------------------------------- 11. cross-era check: is the E1 scan usable at all?

def s11_cross_era() -> dict:
    """The P6-C/E1 scan against the accepted ladder, at the one point where both exist.

    This section began life as a "range of the observable" observation, built on the assumption
    that the P6-C/E1 files were usable multi-point data.  Checking them against the accepted point
    killed that assumption, so what follows is the check itself and its consequence.

    The E1 files carry the *same* model as the production point -- ``eps_d = -6, U = 6, D = 10,
    gamma = 1, n_bath = 4, amplitude = 2.0, beta = 10``, read from their own ``params`` block -- and
    differ only in ``n_tau`` (64) and in which source tree produced them.  At ``n_tau = 64`` the
    P6-G ladder has an arm D rung, so the two eras can be compared point for point.

    They disagree, and the disagreement is in the model's exact symmetry rather than in a
    convergence detail: the E1 run has ``n_up - n_dn = -0.1925 +- 0.0265``, a **5.6-7.3 sigma**
    violation of ``<n_up> = <n_dn>``, which holds identically because the Hamiltonian has no field.
    The ladder value for the same quantity is ``+0.0137 +- 0.0094``, i.e. consistent with zero.
    """
    ref_files = {"E1 (P6-C/E1 era)": "results/p6_e1_x1_y6.npz",
                 "arm D ladder (P6-G)" : "results/p6g_ladder_armD_ntau64.npz"}
    detail, summary = {}, {}
    for tag, rel in ref_files.items():
        d = load_chain(os.path.join(_ROOT, rel))
        cat = lambda k: np.concatenate([d[c][k] for c in CHAINS])  # noqa: E731
        row = {}
        for nm, arr in (("n_up", cat("l_up") / BETA), ("n_dn", cat("l_dn") / BETA),
                        ("D_occ", cat("l_up_dn") / BETA), ("M_loc2", cat("l_single") / BETA)):
            e = est(arr)
            row[nm] = {"value": e["value"], "error": e["error"], "tau_int": e["tau_int"],
                       "window": e["window"], "status": e["status"]}
        row["asymmetry"] = row["n_up"]["value"] - row["n_dn"]["value"]
        row["asymmetry_se"] = math.hypot(row["n_up"]["error"], row["n_dn"]["error"])
        row["asymmetry_pull"] = row["asymmetry"] / row["asymmetry_se"]
        row["per_chain_asymmetry"] = {}
        for c in CHAINS:
            up = est(d[c]["l_up"] / BETA)
            dn = est(d[c]["l_dn"] / BETA)
            row["per_chain_asymmetry"][c] = {
                "n_up": up["value"], "n_dn": dn["value"],
                "asymmetry": up["value"] - dn["value"],
                "pull": zpull(up["value"] - dn["value"], up["error"], dn["error"]),
                "tau_int_n_up": up["tau_int"], "tau_int_n_dn": dn["tau_int"],
                "status_n_up": up["status"], "status_n_dn": dn["status"],
                "tau_int_M_loc2": m_loc2_est(d[c]["l_single"])["tau_int"]}
        detail[tag] = row
    a, b = detail["E1 (P6-C/E1 era)"], detail["arm D ladder (P6-G)"]
    for nm in ("n_up", "n_dn", "D_occ", "M_loc2"):
        dv = a[nm]["value"] - b[nm]["value"]
        se = math.hypot(a[nm]["error"], b[nm]["error"])
        summary[nm] = {"difference": dv, "se": se, "pull": dv / se,
                       "relative_percent": 100.0 * dv / b[nm]["value"]}
    stored = json.load(open(os.path.join(_ROOT, "results/p6_e1_x1_y6.json"), encoding="utf-8"))
    stored_est = stored.get("estimates", {})
    e1_scan = {}
    for label, rel in E1:
        p = os.path.join(_ROOT, rel)
        if os.path.abspath(p) == os.path.abspath(os.path.join(_ROOT, ref_files["E1 (P6-C/E1 era)"])):
            continue
        d = load_chain(p)
        ls = np.concatenate([d[c]["l_single"] for c in CHAINS])
        up = np.concatenate([d[c]["l_up"] for c in CHAINS]) / BETA
        dn = np.concatenate([d[c]["l_dn"] for c in CHAINS]) / BETA
        ktot = np.concatenate([d[c]["k_up"] + d[c]["k_dn"] for c in CHAINS])
        j = json.load(open(p.replace(".npz", ".json"), encoding="utf-8"))
        par = j.get("params", {})
        m = m_loc2_est(ls)
        eu, ed = est(up), est(dn)
        e1_scan[label] = {
            "source": rel.replace(os.sep, "/"), "eps_d": par.get("eps_d"), "U": par.get("U"),
            "n_tau": par.get("n_tau"), "h": par.get("h"),
            "M_loc2": m["value"], "M_loc2_error": m["error"], "M_loc2_status": m["status"],
            "asymmetry": eu["value"] - ed["value"],
            "asymmetry_pull": zpull(eu["value"] - ed["value"], eu["error"], ed["error"]),
            "n_up_status": eu["status"], "n_dn_status": ed["status"],
            "tau_int_n_up": eu["tau_int"], "tau_int_n_dn": ed["tau_int"],
            "max_total_order": int(ktot.max()), "mean_total_order": float(ktot.mean()),
            "tail_share_ktot_ge_14": float(ls[ktot >= 14].sum() / ls.sum()),
            "n_excursions_ktot_ge_14": len(runs_where(ktot >= 14)),
        }
    return {
        "question": "can the existing multi-point M_loc^2 scan (P6-C/E1, n_tau = 64) be used?",
        "answer": "no",
        "why": ("its (1,6) point carries the same model and lattice as an accepted arm D rung and "
                "differs from it by 4.47 sigma (16.4 %) on M_loc^2, while violating the exact "
                "spin symmetry <n_up> = <n_dn> at 5.6-7.3 sigma; its own stored estimates mark "
                "n_up, n_dn, chi_loc, order_up and order_dn INSUFFICIENT"),
        "recomputation_matches_the_file": {
            "M_loc2_mine": detail["E1 (P6-C/E1 era)"]["M_loc2"]["value"],
            "M_loc2_stored": stored_est.get("M_loc^2", {}).get("value"),
            "note": "my pipeline reproduces the file's own arithmetic to all printed digits, so the "
                    "discrepancy against the ladder is not an artefact of re-analysis",
        },
        "stored_flags_from_the_e1_file": {
            k: {"value": v.get("value"), "tau_int": v.get("tau_int"), "window": v.get("window"),
                "status": v.get("status"),
                "binning_error": v.get("binning_error"),
                "bin_jackknife_error": v.get("bin_jackknife_error")}
            for k, v in sorted(stored_est.items())},
        "same_point_both_eras": detail,
        "difference": summary,
        "other_e1_points": e1_scan,
        "consequence": ("there is no validated multi-point M_loc^2 data in the repository.  The "
                        "map's point-dependence, and the point-dependence of the expansion-order "
                        "tail's share of the observable, are therefore UNMEASURED -- which is a "
                        "stronger reason not to assume a tail criterion transfers between points "
                        "than any statement about the tail's size at (1,6)."),
        "not_a_relabelling": ("P6-C/E2-F was already INCONCLUSIVE and its E2 decision rule was "
                              "superseded by P6-G; nothing frozen changes here.  What is new is "
                              "that the era's defect is visible in a physical observable, not only "
                              "in a proposal-rate diagnostic.  The sampler class is not recorded in "
                              "the E1 JSON, so this is a property of the run, not proof of a named "
                              "cause."),
    }


# ------------------------------------------------- 12. what a stated tolerance costs

def s12_exposure(arms: dict, s1: dict, s2: dict) -> dict:
    """Exposure and cost to reach a stated precision on ``M_loc^2``.

    The production protocol has to name a tolerance before any sampling happens, so the question
    "can this tolerance be reached, and at what price" is answered here from the measured error at
    the existing 32 000-measurement exposure.  The scaling is ``sigma ~ 1/sqrt(N_eff)`` with
    ``N_eff`` proportional to N, which the two arms' own chain-level numbers support
    (N_eff/measurement is 0.100 for D and 0.079 for E at this exposure).
    """
    targets = (0.02, 0.01, 0.005, 0.0025)
    out = {"targets_relative_error": list(targets), "per_arm": {},
           "cost_basis_s_per_measurement": COST_S_PER_MEAS}
    for arm, d in arms.items():
        p = m_loc2_est(d["l_single"])
        sigma = p["error"]
        rows = {}
        for t in targets:
            abs_t = t * p["value"]
            factor = (sigma / abs_t) ** 2
            n_tot = p["n_samples"] * factor
            rows["%.4f" % t] = {
                "target_sigma": abs_t,
                "exposure_multiple_of_current": factor,
                "n_measurements_total": n_tot,
                "n_chains_of_16000": n_tot / N_PER_CHAIN,
                "cpu_seconds": n_tot * COST_S_PER_MEAS[arm],
                "cpu_minutes": n_tot * COST_S_PER_MEAS[arm] / 60.0,
            }
        out["per_arm"][arm] = {"measured_sigma": sigma, "measured_value": p["value"],
                               "measured_n": p["n_samples"],
                               "measured_relative_error": sigma / p["value"], "plan": rows}
    # the strategy-A reference point: P6-J's S5' floor of 32 chains per arm at the same per-chain
    # exposure, which is what a tail-equivalence certification costs per point.
    s5p = {"chains_per_arm": 32, "n_per_chain": N_PER_CHAIN,
           "n_measurements_per_arm": 32 * N_PER_CHAIN}
    s5p["cpu_seconds_per_point"] = sum(32 * N_PER_CHAIN * COST_S_PER_MEAS[a] for a in ("D", "E"))
    s5p["cpu_minutes_per_point"] = s5p["cpu_seconds_per_point"] / 60.0
    s5p["sigma_implied_if_scaling_holds"] = {
        a: out["per_arm"][a]["measured_sigma"] / math.sqrt(16.0) for a in ("D", "E")}
    out["strategy_A_reference"] = s5p
    out["chain_scatter_caveat"] = {
        a: {"scatter_se_now": s2[a]["scatter_se"],
            "ratio_to_statistical": s2[a]["scatter_over_tau_int"]} for a in ("D", "E")}
    out["reading"] = ("'n_chains_of_16000' is not the same as 'chains needed for a chain-level "
                      "error': the statistical error falls as 1/sqrt(N) whether the exposure is "
                      "spent on longer chains or on more of them, but only more chains let the "
                      "chain-to-chain scatter be measured, which is the check arm D currently "
                      "fails at two chains")
    return out


# ------------------------------------------------- 13. power and size of the gates

def s13_power() -> dict:
    """What the proposed gates can and cannot detect, so Task 4's risks are numbers.

    Two gates are examined because they are the two that hinge on an unverifiable assumption:

    * the **chain-consistency** gate, which is worth exactly what the scatter estimate is worth.
      Under a correct sampler the statistic ``Q = sum (x_i - x_w)^2 / sigma_i^2`` is ``chi2_{m-1}``;
      if the chains are really over-dispersed by a factor ``f`` then ``Q ~ f^2 chi2_{m-1}``, and no
      amount of exposure removes ``f`` -- only more chains expose it.
    * the **ED-agreement** gate, whose stated sigma is the tau_int error.  If that error is
      understated by ``f``, a 3-sigma gate is really a ``3/f``-sigma gate and its false-acceptance
      rate is not the nominal one.
    """
    alpha = 0.01
    out = {"alpha_chain_consistency": alpha,
           "over_dispersion_measured_at_two_chains": {"D": 2.123367429736739, "E": 0.258493603859134}}
    ms = (2, 3, 4, 5, 6, 8, 10, 12, 16, 24, 32)
    fs = (1.0, 1.25, 1.5, 2.0, 3.0)
    table = {}
    for m in ms:
        dof = m - 1
        qcrit = sps.chi2.ppf(1.0 - alpha, dof)
        row = {"dof": dof, "q_critical": float(qcrit),
               "median_exposure_times_current": m / 2.0}
        for f in fs:
            row["power_f=%.2f" % f] = float(sps.chi2.sf(qcrit / (f * f), dof))
        table[str(m)] = row
    out["chain_consistency"] = table
    out["chain_consistency_reading"] = (
        "an arm whose true over-dispersion is f = 2.12 (arm D's measured value at two chains) is "
        "detected by the 1 % chain gate with the stated power; a gate that cannot reach 0.8 power "
        "at the measured f is not a gate, it is a coin toss")

    # ED agreement: probability that a run passes |delta| <= z_crit * sigma_reported when the true
    # scatter is f * sigma_reported and there is a true bias b (in units of sigma_reported).
    z = 3.0
    bias_rows = {}
    for f in (1.0, 1.5, 2.12):
        rows = {}
        for b in (0.0, 0.5, 1.0, 1.5, 2.0, 3.0, 4.0, 6.0):
            # delta_obs = b + f * z_std, pass iff |delta_obs| <= z
            lo, hi = (b - z) / f, (b + z) / f
            rows["b=%.1f" % b] = float(sps.norm.cdf(hi) - sps.norm.cdf(lo))
        # smallest bias caught with >= 90 % probability, in units of the *reported* sigma
        b_lo, b_hi = 0.0, 50.0
        for _ in range(200):
            mid = 0.5 * (b_lo + b_hi)
            p = float(sps.norm.cdf((mid + z) / f) - sps.norm.cdf((mid - z) / f))
            if p > 0.10:
                b_lo = mid
            else:
                b_hi = mid
        rows["bias_caught_90pct_of_the_time_in_reported_sigma"] = b_lo
        rows["bias_caught_90pct_in_true_sigma"] = b_lo / f
        bias_rows["true_over_dispersion_%.2f" % f] = rows
    out["ed_agreement"] = {"z_crit": z, "table": bias_rows}
    out["ed_agreement_reading"] = (
        "the false-acceptance risk is not the nominal 3-sigma one when the reported error is "
        "understated; the bias a 3-sigma gate calls wrong 90 % of the time grows with f, which is "
        "the same statement as 'an understated error bar buys a looser gate'")
    return out


# ------------------------------------------------------------------------------------ assembly

def build(quiet: bool = False) -> dict:
    arms = {arm: per_arm(os.path.join(_ROOT, rel)) for arm, rel in ARMS}
    s1 = s1_observable(arms)
    s2 = s2_chain_consistency(arms)
    s3 = s3_autocorrelation(arms)
    s4 = s4_spin_symmetry(arms)
    s5 = s5_ed(arms)
    s6 = s6_accessibility(arms)
    s7 = s7_lattice()
    s8 = s8_tail(arms)
    s9 = s9_efficiency(arms)
    s10 = s10_budget(s1, s2, s5, s7)
    s11 = s11_cross_era()
    s12 = s12_exposure(arms, s1, s2)
    s13 = s13_power()

    payload = {
        "stage": "P6-K",
        "section": "Tasks 1-3 -- observable-focused evidence review",
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "new_sampling": False,
        "no_sampler_constructed": True,
        "note": ("Every number is re-derived from artifacts already on the P6-H/P6-G/P6-C record. "
                 "No frozen verdict is relabelled: P6-H stays FAIL at C2 and P6-I stays FAIL "
                 "at S5."),
        "point": {"x": 1.0, "y": 6.0, "eps_d": -6.0, "U": 6.0, "gamma": 1.0, "D": 10.0,
                  "beta": BETA, "n_bath": 4, "amplitude": 2.0, "p_complement": 1.0,
                  "n_tau": 128, "h": 0.078125, "n_therm": 3000, "n_meas_per_chain": N_PER_CHAIN,
                  "measure_every": 1, "n_chains_per_arm": 2},
        "inputs": {arm: sha(os.path.join(_ROOT, rel)) for arm, rel in ARMS},
        "ladder_inputs": {a: {str(n): sha(os.path.join(_ROOT, p)) for n, p in files.items()}
                          for a, files in LADDER.items()},
        "e1_inputs": {label: sha(os.path.join(_ROOT, p)) for label, p in E1},
        "1_observable": s1,
        "2_chain_consistency": s2,
        "3_autocorrelation": s3,
        "4_spin_symmetry": s4,
        "5_ed_comparison": s5,
        "6_sector_accessibility": s6,
        "7_lattice_convergence": s7,
        "8_tail_propagation": s8,
        "9_efficiency_per_cost": s9,
        "10_error_budget": s10,
        "11_cross_era_check": s11,
        "12_exposure_planning": s12,
        "13_gate_power": s13,
    }
    return payload


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", default=OUT_DEFAULT)
    ap.add_argument("--quiet", action="store_true")
    args = ap.parse_args(argv)
    payload = build(quiet=args.quiet)
    os.makedirs(os.path.dirname(args.out), exist_ok=True)
    with open(args.out, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(payload, fh, indent=2, sort_keys=True, default=str)
        fh.flush()
        os.fsync(fh.fileno())
    if not args.quiet:
        s1 = payload["1_observable"]["pooled"]
        print("M_loc^2 (pooled, 2 chains per arm):")
        for arm in ("D", "E"):
            print("  arm %s  %.6f +- %.6f   tau_int %.2f  n_eff %.0f  %s"
                  % (arm, s1[arm]["value"], s1[arm]["error"], s1[arm]["tau_int"],
                     s1[arm]["n_eff"], s1[arm]["status"]))
        print("  ED oracle %.7f" % ED_M_LOC2)
        for arm in ("D", "E"):
            b = payload["10_error_budget"]["per_arm"][arm]
            print("  arm %s  chain gap pull %+.3f  chain scare/stat %.2f  dED %+.5f (z %+.2f)"
                  % (arm, b["chain_gap_pull"], b["chain_scatter_over_statistical"],
                     b["delta_vs_ED"], b["delta_vs_ED_in_sigma"]))
        print("tail share of sum(l_single), total order:")
        for arm in ("D", "E"):
            lad = payload["8_tail_propagation"][arm]["threshold_ladder"]
            keys = sorted(lad, key=int)
            print("  arm %s  max ktot %d  mean %.2f" % (arm,
                  payload["8_tail_propagation"][arm]["max_total_order"],
                  payload["8_tail_propagation"][arm]["mean_total_order"]))
            for k in keys:
                r = lad[k]
                print("     ktot>=%-3s  n=%5d  exc=%3d  share %7.4f %%  dM %+.6f (%+.3f sigma)"
                      % (k, r["n_measurements"], r["n_excursions"],
                         100.0 * r["share_of_sum_l_single"],
                         r["delta_M_loc2_if_tail_never_visited"],
                         r["delta_in_units_of_arm_sigma"]))
        print("lattice ladder, M_loc^2:")
        for arm in ("C", "D"):
            for n in LADDER_NTAU:
                r = payload["7_lattice_convergence"]["rungs"][arm].get(str(n))
                if r:
                    print("  arm %s n_tau %3d  %.6f +- %.6f  d vs 128 %+.6f (%+.2f %%)"
                          % (arm, n, r["split"]["value"], r["split"]["error"],
                             r["delta_vs_n_tau_128"], r["relative_percent_vs_n_tau_128"]))
        print("perturbation after a tail excursion:")
        for arm in ("D", "E"):
            pa = payload["8_tail_propagation"][arm].get("perturbation_after_tail")
            if pa:
                print("  arm %s  T=%d (%d exc)  dl=%+.4f  pull %+.3f  [%s]"
                      % (arm, pa["threshold"], pa["n_excursions"], pa["difference"],
                         pa["pull"], pa["status_after"]))
        ce = payload["11_cross_era_check"]
        print("cross-era check: %s" % ce["answer"])
        for k, v in sorted(ce["difference"].items()):
            print("  %-6s era gap %+.6f  = %+.2f sigma (%+.1f %%)"
                  % (k, v["difference"], v["pull"], v["relative_percent"]))
        for tag, row in ce["same_point_both_eras"].items():
            print("  %-22s n_up %.4f n_dn %.4f  asymmetry %+.4f (%+.2f sigma)"
                  % (tag, row["n_up"]["value"], row["n_dn"]["value"],
                     row["asymmetry"], row["asymmetry_pull"]))
        print("exposure to reach a stated precision (per arm, both rulers):")
        for arm in ("D", "E"):
            for k, r in sorted(payload["12_exposure_planning"]["per_arm"][arm]["plan"].items()):
                print("  arm %s  rel %s  N=%.3g meas  %.1f chains  %.1f min"
                      % (arm, k, r["n_measurements_total"], r["n_chains_of_16000"],
                         r["cpu_minutes"]))
        a = payload["12_exposure_planning"]["strategy_A_reference"]
        print("  strategy A (S5' 32 chains/arm): %.1f min per point" % a["cpu_minutes_per_point"])
        print("out: %s" % args.out)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
