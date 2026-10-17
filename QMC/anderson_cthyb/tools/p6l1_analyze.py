"""P6-L1 -- apply the frozen P6-K gates M1-M7 to the Tier-1 cells, and report O1-O3.

What this tool is for
---------------------
The authorization says "Apply the frozen P6-K M1-M7 criteria exactly.  Report each gate separately.
Do not redefine thresholds, remove failing chains, or alter statistical rules after observing
results."  Three consequences shape this file:

* **The estimator is the repository's, not this tool's.**  Every mean and error goes through
  ``src/statistics.py::estimate`` -- the Sokal-window + binning cross-check that M2 is *defined*
  in terms of.  A gate whose verdict came from a re-derived error bar would not be the frozen gate.
* **The instruments that already exist are reused, not re-implemented.**  The ``k = 0`` excursion
  machinery is P6-J's (``p6j_tail_audit.runs_where`` / ``sector_of``), because M5(b)'s ">= 5
  excursions" is P6-I's R3 floor and the unit it counts has to be the same unit P6-J froze.
* **Nothing is discarded and nothing is pooled silently.**  A chain that fails a gate is reported
  with its gate result; the pooled estimate is the concatenation convention the accepted record
  uses (``p6k_evidence.per_arm``) *and* the chain-level inverse-variance weighted mean is reported
  beside it, because M3 is the gate that exists to detect when those two disagree.

A cell that is absent from ``results/`` is reported **NOT EXECUTED** -- never as PASS and never as
FAIL.  A missing cell is a scope statement, not a result.

Which rung adjudicates which gate is pre-registered in ``docs/P6_L1_design.md`` section 10 (A8):
M1, M2, M3, M4(a), M4(c), M5 and M7 at every rung; M4(b) at the finest rung, with its z at coarser
rungs reported beside M6(a) as the lattice bias M6 exists to measure.

Usage
-----
    python -I tools/p6l1_analyze.py                     # every cell present, writes the JSON
    python -I tools/p6l1_analyze.py --accepted          # also gate the ACCEPTED references
    python -I tools/p6l1_analyze.py --quiet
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
from scipy import stats as sps

_HERE = os.path.dirname(os.path.abspath(__file__))
_ROOT = os.path.dirname(_HERE)
sys.path.insert(0, os.path.join(_ROOT, "src"))
sys.path.insert(0, _HERE)

from statistics import estimate as _estimate  # noqa: E402  (repo Sokal+binning estimator)
import p6j_tail_audit as p6j  # noqa: E402  (the frozen excursion/residence instrument)

__all__ = ["analyse_cell", "main"]

BETA = 10.0
POINTS = (("x1_y6", 1.0, 6.0), ("x0_y6", 0.0, 6.0), ("x0_y1", 0.0, 1.0))
RUNGS = (64, 96, 128)
ARMS = ("D", "E")
SPINS = ("up", "dn")
PH_PAIR = ("x1_y6", "x0_y6")            # M_loc^2(x,y) = M_loc^2(1-x,y), exactly

CHANNELS = ("k_up", "k_dn", "l_up", "l_dn", "l_up_dn", "l_single", "sign",
            "occupation_up_zero", "occupation_dn_zero")

ED_ORACLE = os.path.join(_ROOT, "docs", "P6_L1_ed_oracle.json")
DESIGN = os.path.join(_ROOT, "docs", "P6_L1_design.md")
CRITERIA = os.path.join(_ROOT, "docs", "P6_K_production_criteria.md")
CONFIG = os.path.join(_ROOT, "config", "p6l1_tier1.json")
OUT = os.path.join(_ROOT, "results", "p6l1_analysis.json")

#: The accepted references, for the gate-calibration mode.  If a gate fails an accepted reference
#: under this tool as well, the failure says something about the gate's provenance rather than about
#: the P6-L1 sampler -- which is exactly the trap P6-H's C2 fell into (the joint-sector convention
#: failed the *accepted* arm D reference, and was therefore the wrong convention, not a defect).
ACCEPTED = {
    ("x1_y6", 64, "D"): "results/p6g_ladder_armD_ntau64.npz",
    ("x1_y6", 128, "D"): "results/p6g_ladder_armD_ntau128.npz",
    ("x1_y6", 128, "E"): "results/p6h_arm_e_ntau128.npz",
}

#: M7's expected attempt counts are NOT a constant table: they are read from each arm's own module
#: via ``_arm_declaration``.  A table hardcoded here is what the first draft got wrong -- it read
#: arm D's 3 insert/remove attempts per sweep off ``M1_REPEATS``, which is 1 for both arms, and
#: would have failed every arm D cell.  The accepted move tables are the cross-check that the
#: declaration is being read correctly: arm D's accepted provenance records
#: ``insert_remove/dn`` attempted = 47997 = 3 x (16000 - 1), arm E's records 15999 = 1 x (16000 - 1).


# ------------------------------------------------------------------------------------ plumbing

def sha256_file(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def cell_id(point_key: str, n_tau: int, arm: str) -> str:
    return f"{point_key}_ntau{int(n_tau)}_{arm}"


def chain_path(cell: str, i: int) -> str:
    return os.path.join(_ROOT, "results", f"p6l1_{cell}_ch{i:02d}.npz")


def sidecar_path(cell: str) -> str:
    return os.path.join(_ROOT, "results", f"p6l1_{cell}.json")


def est(x, c: float = 6.0) -> dict:
    """The repo's frozen estimator (``src/statistics.py::Estimate``), as a plain dict.

    ``status`` is the field M2 reads, and it is passed through unchanged -- never softened.  The
    full object is flattened here so the JSON artifact carries the estimator's own window and
    binning cross-check, i.e. the evidence M2 is a statement about.
    """
    a = np.asarray(x, dtype=float)
    r = _estimate(a, c=c) if c != 6.0 else _estimate(a)
    # ``estimate`` returns only ``max(tau_int error, binning error)``, so the *losing* member of the
    # spec-7.4 cross-check is not recoverable from the Estimate alone -- and when binning wins, a
    # gap measured against the returned ``error`` is identically zero even though the check FAILED.
    # Recompute the ``tau_int`` branch here, where the series is still in hand, so the disagreement
    # M2 acts on is reported as the number it actually is.
    var = float(a.var(ddof=1)) if a.size > 1 else 0.0
    err_tau = float(np.sqrt(2.0 * r.tau_int * var / a.size)) if a.size else 0.0
    return {"value": float(r.value), "error": float(r.error),
            "tau_int": float(r.tau_int), "n_eff": float(r.n_eff),
            "n_samples": int(r.n_samples), "status": str(r.status),
            "ok": bool(r.ok), "window": (None if r.window is None else int(r.window)),
            "binning_error": float(r.binning_error),
            "tau_int_error": err_tau,
            "binning_vs_tau_int_disagreement": (abs(err_tau - r.binning_error) / r.binning_error
                                                if r.binning_error > 0 else None),
            # ``Estimate.plateau`` is the (lo, hi) bin range of the plateau, not a flag; ``bool()``
            # of a non-empty tuple is always True and would have recorded a constant.
            "plateau": (None if r.plateau is None
                        else [int(r.plateau[0]), int(r.plateau[1])])}


def zpull(delta: float, s1: float, s2: float) -> float:
    d = math.hypot(s1, s2)
    return float(delta / d) if d > 0 else float("nan")


_CHAIN_CACHE: dict = {}
#: Why a cell with a sidecar was still excluded from the gates (in-flight or missing chains).
INCOMPLETE_REASONS: dict = {}


def load_chains(cell: str):
    """Every chain of a cell, hash-verified against its own sidecar.  Returns ``(chains, reason)``.

    A chain is admitted only when the sidecar declares it AND the file on disk hashes to the
    ``npz_sha256`` the sidecar recorded for it.  That is the driver's own resume criterion, so the
    analysis is guaranteed to be of exactly the arrays the provenance describes -- which is what M7
    claims and what a bare ``np.load`` would not establish.  It also makes an in-flight file (one
    being written right now by a running worker) a clean "not yet", rather than a ``BadZipFile``
    raised halfway through a report.
    """
    if cell in _CHAIN_CACHE:
        return _CHAIN_CACHE[cell]
    sc = json.load(open(sidecar_path(cell), encoding="utf-8"))
    out, reason = [], None
    for i, seed in enumerate(sc["seeds"]):
        rec = sc["per_chain"].get(f"chain{i}")
        p = chain_path(cell, i)
        if not rec:
            reason = f"chain{i} not declared complete by the sidecar"
            break
        if not os.path.isfile(p):
            reason = f"chain{i} missing on disk"
            break
        if sha256_file(p) != rec.get("npz_sha256"):
            reason = f"chain{i} hash differs from the sidecar record (in flight, or altered)"
            break
        with np.load(p) as f:
            arr = {k: np.asarray(f[k]) for k in f.files}
        out.append({"index": i, "seed": int(seed), "arrays": arr, "provenance": rec})
    if reason is not None:
        out = []
    _CHAIN_CACHE[cell] = (out, reason)
    return _CHAIN_CACHE[cell]


# --------------------------------------------------------------------------------- per chain

def _asymmetry_structure(u, d, g) -> dict:
    """Decompose why ``hypot(sigma_up, sigma_dn)`` differs from the error of the difference series.

    ``sigma_hypot`` treats the two occupations as independent series with a common autocorrelation
    time.  Both halves of that assumption are checkable, and this returns them separately:

    * ``variance_ratio = Var(u - d) / (Var(u) + Var(d))`` -- 1.0 iff the occupations are
      uncorrelated; > 1 means they move *against* each other and the difference is noisier than
      the independent sum.
    * ``tau_int`` of each series and of the difference -- ``hypot`` is only the difference's error
      if the difference shares the common ``tau_int``, which requires ``tau_gap == tau_up``.

    Neither number changes any verdict.  They exist so that an M1 failure can be read against the
    formula that produced it.
    """
    u, d, g = (np.asarray(x, dtype=float) for x in (u, d, g))
    su, sd, sg = est(u), est(d), est(g)
    Vu, Vd, Vg = (float(np.var(x, ddof=1)) for x in (u, d, g))
    hyp = math.hypot(su["error"], sd["error"])
    cov = 0.5 * (Vu + Vd - Vg)
    return {
        "tau_int_up": su["tau_int"], "tau_int_dn": sd["tau_int"], "tau_int_gap": sg["tau_int"],
        "variance_ratio_Vgap_over_Vsum": (Vg / (Vu + Vd)) if (Vu + Vd) > 0 else None,
        "raw_pearson_r_up_dn": (float(np.corrcoef(u, d)[0, 1]) if u.size > 1 else None),
        "covariance": cov,
        "implied_r_from_rho_sq": (cov / math.sqrt(Vu * Vd)) if (Vu > 0 and Vd > 0) else None,
        "sigma_hypot": hyp, "sigma_gap_series": sg["error"],
        "sigma_ratio_own_over_hypot": (sg["error"] / hyp) if hyp > 0 else None,
        "_reading": ("sigma_ratio > 1 means hypot understates the difference's error.  An "
                     "implied_r below -1 is not a correlation at all -- it is the signature of the "
                     "formula being wrong, since the ratio also carries the tau_int mismatch."),
    }


def chain_stats(ch: dict) -> dict:
    """Everything one chain contributes: four observables, the order series, the sectors, the sign."""
    a = ch["arrays"]
    l_up, l_dn = a["l_up"].astype(float), a["l_dn"].astype(float)
    l_d = a["l_up_dn"].astype(float)
    m_loc2 = a["l_single"].astype(float) / BETA
    n_up, n_dn, d_occ = l_up / BETA, l_dn / BETA, l_d / BETA
    k_up, k_dn = a["k_up"].astype(float), a["k_dn"].astype(float)

    identity_resid = float(np.max(np.abs(a["l_single"].astype(float)
                                         - (l_up + l_dn - 2.0 * l_d))))
    # The reconstruction the AGENTS.md note warns about: a difference of O(1) terms.
    recon = n_up + n_dn - 2.0 * d_occ

    sectors, excursions = {}, {}
    for spin, k, l in (("up", a["k_up"], l_up), ("dn", a["k_dn"], l_dn)):
        sec = p6j.sector_of(np.asarray(k), l)
        sectors[spin] = {name: int(np.count_nonzero(sec == name))
                         for name in ("full", "empty", "mixed")}
        rr = p6j.residence_record(np.asarray(k), l)
        excursions[spin] = {name: {"n_runs": rr[name]["n_runs"],
                                   "n_runs_interior": rr[name]["n_runs_interior"],
                                   "max_len": rr[name]["max"],
                                   "occupancy": rr[name]["total_occupancy"]}
                            for name in ("full", "empty")}

    joint_zero = int(np.count_nonzero((a["k_up"] == 0) & (a["k_dn"] == 0)))
    return {
        "index": ch["index"], "seed": ch["seed"], "n_meas": int(m_loc2.size),
        "M_loc2": est(m_loc2), "n_up": est(n_up), "n_dn": est(n_dn), "D_occ": est(d_occ),
        "k_up": est(k_up), "k_dn": est(k_dn),
        # The spin-asymmetry series itself, estimated by the same rule as everything else here.  M1
        # does not use it (it uses hypot); the M1 diagnostic does, to measure what hypot assumes.
        "gap_series": est(n_up - n_dn),
        # Why hypot and the difference series disagree.  hypot assumes n_up and n_dn are independent
        # AND share one autocorrelation time; this records both assumptions separately, so the
        # discrepancy is attributed rather than asserted.  Measured at (1,6): the occupation
        # difference is anti-correlated (raw r ~ -0.26, so its variance is ~1.26x the independent
        # sum) and considerably slower (tau ~ 25.6 vs 14.5/16.1) -- the charge mode is fast and the
        # spin mode is slow, which is the local moment itself.  Both push the true error UP.
        "spin_asymmetry_structure": _asymmetry_structure(n_up, n_dn, n_up - n_dn),
        "identity_max_abs_residual": identity_resid,
        "M_loc2_via_reconstruction": est(recon),
        "mean_sign": float(np.mean(a["sign"])),
        "n_negative_sign": int(np.count_nonzero(a["sign"] < 0.0)),
        "sectors": sectors, "excursions": excursions, "joint_k0_measurements": joint_zero,
        "order_max": int(max(a["k_up"].max(), a["k_dn"].max())),
        "order_mean_total": float(np.mean(k_up + k_dn)),
    }


# --------------------------------------------------------------------------------- the gates

def m1(chains: list, pooled: dict) -> dict:
    """M1 -- spin symmetry, per chain and pooled.  Both the occupation and the mean order.

    The verdict uses ``sigma = hypot(sigma_up, sigma_dn)`` exactly as the frozen M1 defines it, and
    nothing here softens it.  What is *also* recorded is a diagnostic: ``hypot`` is the error of a
    difference **only if the two estimators are uncorrelated**, and on this model they are not --
    n_up and n_dn are both built from the same configurations and move together, so the honest
    error of their difference is the error of the difference series itself, obtained by running the
    same estimator on ``l_up - l_dn``.  That diagnostic is reported beside the verdict, never in
    place of it, because the size of a gate is a property of the gate and a reader is entitled to
    know it.  (Rewriting M1 to use the corrected denominator would be modifying a benchmark to match
    an implementation -- forbidden by AGENTS.md, and the reason this is a diagnostic.)
    """
    rows, ok = {}, True
    for c in chains:
        up, dn = c["n_up"], c["n_dn"]
        ku, kd = c["k_up"], c["k_dn"]
        gap, se = up["value"] - dn["value"], math.hypot(up["error"], dn["error"])
        kgap, kse = ku["value"] - kd["value"], math.hypot(ku["error"], kd["error"])
        z, kz = zpull(gap, up["error"], dn["error"]), zpull(kgap, ku["error"], kd["error"])
        pass_ = abs(z) <= 3.0 and abs(kz) <= 3.0
        ok &= pass_
        g = c.get("gap_series", {})
        ratio = (g["error"] / se) if (g.get("error") and se > 0) else None
        rows[f"chain{c['index']}"] = {
            "n_up": up["value"], "n_dn": dn["value"], "gap": gap, "sigma_hypot": se, "z": z,
            "mean_k_up": ku["value"], "mean_k_dn": kd["value"], "mean_k_gap": kgap,
            "mean_k_sigma_hypot": kse, "mean_k_z": kz, "pass": bool(pass_),
            "DIAGNOSTIC_gap_series_own_sigma": g.get("error"),
            "DIAGNOSTIC_sigma_ratio_own_over_hypot": ratio,
            "DIAGNOSTIC_z_from_own_sigma": (zpull(gap, g["error"], 0.0)
                                            if g.get("error") else None)}
    pu, pd = pooled["n_up"], pooled["n_dn"]
    pku, pkd = pooled["k_up"], pooled["k_dn"]
    pz = zpull(pu["value"] - pd["value"], pu["error"], pd["error"])
    pkz = zpull(pku["value"] - pkd["value"], pku["error"], pkd["error"])
    p_pass = abs(pz) <= 3.0 and abs(pkz) <= 3.0
    # The size of M1 as frozen, measured rather than assumed.  hypot is the difference's error only
    # when n_up and n_dn are uncorrelated; if the honest ratio is rho = sigma_gap/sigma_hypot > 1,
    # then a 3-sigma cut on z_hypot is really a 3/rho-sigma cut, and the gate is looser than its
    # text intends by exactly that factor.  This block only *measures* rho.  It does not retune M1.
    ratios = [r_["DIAGNOSTIC_sigma_ratio_own_over_hypot"] for r_ in rows.values()
              if r_["DIAGNOSTIC_sigma_ratio_own_over_hypot"] is not None]
    diag = None
    if ratios:
        rho = float(np.median(ratios))
        t_eff = 3.0 / rho
        pc = 1.0 - math.erf(t_eff / math.sqrt(2.0))
        m = len(chains)
        st = [c.get("spin_asymmetry_structure") or {} for c in chains]
        vr = [s["variance_ratio_Vgap_over_Vsum"] for s in st
              if s.get("variance_ratio_Vgap_over_Vsum") is not None]
        tu = [s["tau_int_up"] for s in st if s.get("tau_int_up") is not None]
        td = [s["tau_int_dn"] for s in st if s.get("tau_int_dn") is not None]
        tg = [s["tau_int_gap"] for s in st if s.get("tau_int_gap") is not None]
        rr_ = [s["raw_pearson_r_up_dn"] for s in st if s.get("raw_pearson_r_up_dn") is not None]
        med = lambda v: (float(np.median(v)) if v else None)
        diag = {
            "_what": "measured operating characteristic of the FROZEN M1 criterion (hypot denominator)",
            "sigma_ratio_own_over_hypot": {"min": float(min(ratios)), "median": rho,
                                           "max": float(max(ratios)), "n": len(ratios)},
            "why_hypot_is_wrong_here": {
                "median_tau_int_up": med(tu), "median_tau_int_dn": med(td),
                "median_tau_int_gap": med(tg),
                "median_variance_ratio_Vgap_over_Vsum": med(vr),
                "median_raw_pearson_r_up_dn": med(rr_),
                "_reading": ("hypot assumes independence (ratio == 1) and a common tau_int "
                             "(tau_gap == tau_up).  Measured: the occupations are anti-correlated "
                             "so the difference is noisier, and the spin mode is slower than the "
                             "charge mode.  Both inflate the true error above hypot, by construction.")},
            "implied_effective_threshold_sigma": t_eff,
            "implied_per_chain_size": pc,
            "implied_per_cell_size_at_m_chains": {"m": m, "size": 1.0 - (1.0 - pc) ** m},
            "_reading": ("rho > 1 means sigma_hypot understates the error of the difference, so the "
                         "3-sigma cut fires more often than its text intends.  The frozen M1 "
                         "prescribes hypot and the verdict above uses hypot unchanged; this is the "
                         "gate's own size, reported so that an isolated 3-sigma chain can be read "
                         "for what it is."),
        }
    return {"per_chain": rows, "n_chains": len(chains),
            "DIAGNOSTIC_size_of_m1_as_frozen": diag,
            "worst_abs_z": max([abs(r["z"]) for r in rows.values()] or [float("nan")]),
            "worst_abs_mean_k_z": max([abs(r["mean_k_z"]) for r in rows.values()]
                                      or [float("nan")]),
            "pooled": {"n_up": pu["value"], "n_dn": pd["value"], "gap": pu["value"] - pd["value"],
                       "z": pz, "mean_k_gap": pku["value"] - pkd["value"], "mean_k_z": pkz,
                       "pass": bool(p_pass)},
            "pass": bool(ok and p_pass),
            "threshold": "per chain and pooled: |n_up - n_dn| <= 3 sigma (sigma = hypot) and "
                         "|mean k_up - mean k_dn| <= 3 sigma",
            "unit": "chain (per-chain rows), pooled over chains (pooled row)"}


def m2(chains: list) -> dict:
    """M2 -- the estimator must be self-cross-checked on every chain, for all four observables."""
    rows, ok = {}, True
    for c in chains:
        st = {o: c[o]["status"] for o in ("M_loc2", "n_up", "n_dn", "D_occ")}
        det = {o: {"status": c[o]["status"], "window": c[o]["window"],
                   "n_samples": c[o]["n_samples"],
                   "window_ok": bool(c[o]["window"] is not None
                                     and c[o]["window"] <= 0.10 * c[o]["n_samples"]),
                   "tau_int_error": c[o]["tau_int_error"],
                   "binning_error": c[o]["binning_error"],
                   "reported_error": c[o]["error"],
                   # The clause M2 actually tests: |err_tau - err_bin| / err_bin against 20 %.
                   "spec_agreement_gap": c[o]["binning_vs_tau_int_disagreement"],
                   "which_clause_failed": (None if c[o]["status"] == "OK" else
                                           ("window" if not (c[o]["window"] is not None
                                                             and c[o]["window"]
                                                             <= 0.10 * c[o]["n_samples"])
                                            else "binning_vs_tau_int"))}
               for o in ("M_loc2", "n_up", "n_dn", "D_occ")}
        clear = all(v == "OK" for v in st.values())
        ok &= clear
        rows[f"chain{c['index']}"] = {"status": st, "detail": det, "all_ok": bool(clear)}
    return {"per_chain": rows, "pass": bool(ok),
            "threshold": "statistics.estimate status == OK on every chain for M_loc2, n_up, n_dn, "
                         "D_occ (window <= N/10; binning vs tau_int within 20 %); a failure is "
                         "reported INSUFFICIENT, never given the smaller error",
            "unit": "chain"}


def m3(chains: list, pooled_error: float) -> dict:
    """M3 -- independent-chain consistency.  ``x_i`` is a chain's M_loc2, ``sigma_i`` its own error."""
    x = np.array([c["M_loc2"]["value"] for c in chains], dtype=float)
    s = np.array([c["M_loc2"]["error"] for c in chains], dtype=float)
    m = x.size
    w = 1.0 / s ** 2
    xw = float(np.sum(w * x) / np.sum(w))
    q = float(np.sum((x - xw) ** 2 / s ** 2))
    dof = m - 1
    p = float(sps.chi2.sf(q, dof)) if dof > 0 else float("nan")
    sd = float(np.std(x, ddof=1)) if m > 1 else float("nan")
    r = float((sd / math.sqrt(m)) / pooled_error) if pooled_error else float("nan")
    return {"m": int(m), "Q": q, "dof": dof, "p": p, "weighted_mean": xw,
            "chain_sd": sd, "sd_over_sqrt_m": float(sd / math.sqrt(m)) if m > 1 else None,
            "pooled_tau_int_error": float(pooled_error), "R": r,
            "pass": bool(p > 0.01), "R_flagged": bool(abs(r) > 2.0) if r == r else None,
            "z_max_vs_weighted_mean": float(np.max(np.abs((x - xw) / s))) if m else None,
            "chain_values": x.tolist(), "chain_errors": s.tolist(),
            "threshold": "p = P(chi2_{m-1} > Q) > 0.01 with xbar the inverse-variance weighted "
                         "mean; companion R = (sample s.d./sqrt(m)) / pooled tau_int error, R > 2 "
                         "flagged",
            "unit": "chain (the replicate); a measurement-level p-value is reported separately "
                    "under O3 and is never the gate"}


def m4(chains: list, ed: dict, pooled: dict, adjudicate_ed: bool) -> dict:
    """M4 -- identity, matched ED benchmark, shared systematics.

    ``adjudicate_ed`` is True only at the finest rung (design A8).  M4(b) at a coarse rung is the
    *lattice bias itself* -- the quantity M6 exists to measure -- so letting it also fail M4 would
    count one effect twice and would make a coarse rung's M4 verdict say "the sampler disagrees with
    ED", which at that rung is the expected and already-quantified result.
    """
    resid = max(c["identity_max_abs_residual"] for c in chains)
    z = zpull(pooled["M_loc2"]["value"] - ed["M_loc2"], pooled["M_loc2"]["error"], 0.0)
    # The ED value is exact for this bath (no Monte Carlo error), so the pull is against sigma only;
    # reporting it as hypot(sigma, 0) would be theatre.
    b_pass = bool(abs(z) <= 3.0)
    return {
        "a_identity": {"max_abs_residual": float(resid), "pass": bool(resid <= 1e-12),
                       "definition": "l_single = l_up + l_dn - 2 l_up_dn on every measurement"},
        "b_ed": {"ED": ed["M_loc2"], "measured": pooled["M_loc2"]["value"],
                 "sigma": pooled["M_loc2"]["error"],
                 "difference": pooled["M_loc2"]["value"] - ed["M_loc2"],
                 "z": z, "pass": b_pass,
                 "adjudicated_here": bool(adjudicate_ed),
                 "role": ("gate" if adjudicate_ed else
                          "diagnostic -- this rung is not the finest, so the ED offset here is the "
                          "lattice bias M6 measures, reported rather than adjudicated"),
                 "threshold": "|M_loc2 - M_loc2_ED| <= 3 sigma, same bath/beta/U/eps_d/gamma/n_tau"},
        "c_shared_systematics": {
            "n_bath_truncation": "n_bath = 4 contributes +0.452 % to a U = 0 occupation and is "
                                 "SHARED by sampler and oracle, so no ED comparison at any "
                                 "exposure can see it (P6-K section 2)",
            "continuum_in_tau": "the oracle is the continuum-in-tau limit; the lattice bias is "
                                "the sampler's alone and is measured by M6, not by M4",
            "conclusion": "M4(b) is a check on the sampler's distribution at fixed bath and "
                          "lattice.  ED agreement is NOT taken as sufficient proof of convergence"},
        "ed_oracle_source": "docs/P6_L1_ed_oracle.json",
        "pass": bool(resid <= 1e-12 and (b_pass if adjudicate_ed else True)),
    }


def m5(chains: list) -> dict:
    """M5 -- sector accessibility and residence times, per chain and per spin."""
    rows, mixed_ok = {}, True
    for c in chains:
        per_spin = {}
        for spin in SPINS:
            n = c["n_meas"]
            mixed = c["sectors"][spin]["mixed"] / n
            per_spin[spin] = {
                "mixed_fraction": mixed, "mixed_pass": bool(mixed >= 0.95),
                "k0_counts": {"full": c["sectors"][spin]["full"],
                              "empty": c["sectors"][spin]["empty"]},
                "excursions": c["excursions"][spin],
                "k0_claims_supported": {
                    name: bool(c["excursions"][spin][name]["n_runs"] >= 5)
                    for name in ("full", "empty")}}
            mixed_ok &= bool(mixed >= 0.95)
        rows[f"chain{c['index']}"] = {"per_spin": per_spin,
                                      "joint_k_up_0_and_k_dn_0_measurements":
                                          c["joint_k0_measurements"]}
    # (b) is a precondition on what may be CLAIMED, not a gate the sampler can pass or fail: the
    # frozen text already records that the empty sector sits below the floor at (1, 6) and that this
    # must be carried as a limitation.  So the supported-claim counts are surfaced here explicitly,
    # and a sector with too few excursions makes its statements unavailable rather than failing M5.
    supported = {}
    for spin in SPINS:
        for name in ("full", "empty"):
            n_ok = sum(1 for c in chains
                       if c["excursions"][spin][name]["n_runs"] >= 5)
            supported[f"{spin}/{name}"] = {
                "chains_meeting_the_5_excursion_floor": n_ok, "of": len(chains),
                "claim_available": bool(n_ok == len(chains)),
                "total_excursions": sum(c["excursions"][spin][name]["n_runs"] for c in chains),
                "total_measurements_in_sector": sum(c["sectors"][spin][name] for c in chains)}
    return {"per_chain": rows, "pass_a": bool(mixed_ok),
            "gate_clauses": ["(a) mixed >= 95 %"],
            "clause_roles": {
                "(a)": "gate -- M_loc2 is non-zero only where the spin occupations differ",
                "(b)": "precondition on claims, not a gate: a k = 0 statement needs >= 5 "
                       "excursions, so a sector below the floor makes its claims UNAVAILABLE",
                "(c)": "reporting requirement -- per-spin k = 0 counts per chain",
                "(d)": "never a gate -- the joint k=0 occupancy is controlled by the lattice, "
                       "which is why it failed the accepted arm D reference in P6-H C2"},
            "claim_support": supported,
            "a_threshold": "mixed sector (k >= 1) >= 95 % of measurements, per chain and per spin",
            "b_threshold": "any statement about a k = 0 sector must rest on >= 5 EXCURSIONS, where "
                           "an excursion is a maximal run (P6-I R3); the unit is the excursion",
            "c_note": "per-spin k = 0 counts (full: k=0,l>0; empty: k=0,l=0) per chain, above",
            "d_joint": "the joint k_up = k_dn = 0 table is a DIAGNOSTIC, never a gate (P6-K M5(d)); "
                       "it is controlled by the lattice, not by the move set",
            "pass": bool(mixed_ok)}


def m6(rungs: dict) -> dict:
    """M6 -- lattice convergence: two finest rungs within 2 sigma, finest vs ED, order per rung."""
    have = sorted(rungs)
    out = {"rungs_present": have, "order_summary": {
        str(nt): {"mean_total_order": rungs[nt]["order_mean_total"],
                  "max_total_order": rungs[nt]["order_max"],
                  "M_loc2": rungs[nt]["M_loc2"]}
        for nt in have}}
    if len(have) >= 2:
        hi, mid = have[-1], have[-2]
        a, b = rungs[mid]["M_loc2"], rungs[hi]["M_loc2"]
        z = zpull(a["value"] - b["value"], a["error"], b["error"])
        out["finest_pair"] = {"rungs": [mid, hi], "z": z, "pass": bool(abs(z) <= 2.0)}
        if len(have) >= 3:
            c = rungs[have[0]]["M_loc2"]
            out["coarse_pair"] = {
                "rungs": [have[0], hi],
                "z": zpull(c["value"] - b["value"], c["error"], b["error"]),
                "note": "reported for comparability with P6-G's measured 64-vs-128 shift"}
    if have:
        hi = have[-1]
        ed_z = zpull(rungs[hi]["M_loc2"]["value"] - rungs[hi]["ED"], rungs[hi]["M_loc2"]["error"],
                     0.0)
        out["finest_vs_ed"] = {"rung": hi, "z": ed_z, "pass": bool(abs(ed_z) <= 3.0)}
    if len(have) < 2:
        # A one-rung ladder is not a convergence statement at all: with no second rung there is no
        # flatness test to pass or fail.  Reporting FAIL here would read as "the lattice did not
        # converge", which is a stronger claim than the data supports.
        out["pass"] = None
        out["status"] = (f"NOT EVALUABLE -- {len(have)} rung(s) present; M6(a) needs at least two. "
                         f"This is a scope statement, not a convergence result.")
    else:
        out["pass"] = bool(out.get("finest_pair", {}).get("pass") and
                           out.get("finest_vs_ed", {}).get("pass"))
        out["status"] = "EVALUATED"
    out["threshold"] = ("(a) the two finest rungs agree within 2 sigma [96 vs 128, per the "
                        "authorization's ladder]; (b) the finest rung agrees with ED within 3 sigma; "
                        "(c) the order summary is reported for each rung")
    out["rung_conflict"] = ("the frozen P6-K ladder is {32, 64, 128} and the authorization's is "
                            "{64, 96, 128}; the authorization is followed.  The 32-rung evidence is "
                            "P6-G's and is not re-run")
    return out


def _arm_declaration(arm: str) -> dict:
    """The arm as its own module declares it -- the reference the record is tested against.

    Three different quantities live near this name and the first draft ran them together:

    * the arm tuple's second element (the ``n_meas`` multiplier -- 1 for both D and E, 2 for B);
    * the **sampler class attribute** ``cls.M1_REPEATS``, which is what actually governs how many
      insert/remove attempts a sweep makes -- 3 for ``SplitMergeSampler``, 1 for ``ArmE``;
    * the ``mods`` entry that describes the same thing in prose (``insert_remove_attempts_per_
      spin_per_sweep: 3`` for D, ``m1_repeats: 1`` for E).

    The driver records the class attribute, so that is the reference here.  Reading the multiplier
    off the tuple would have expected 1 x 15999 against a recorded 47997 and failed M7 on every arm
    D cell -- a checker defect whose direction is to fail a correct run.  The two declarations (class
    attribute and ``mods``) are also cross-checked against each other, since an arm whose prose and
    whose class disagree is exactly the kind of split-brain the move-table check exists to expose.
    """
    import p6_e2_run as e2
    import p6_e2f_arm_d as _d
    import p6h_arm_e as _e
    _d.register_arm_d()
    _e.register_arm_e()
    if arm not in e2.ARMS:
        return {"declared": False, "arm": arm}
    cls, mult, mods, why = e2.ARMS[arm]
    from_class = int(getattr(cls, "M1_REPEATS", -1))
    from_mods = mods.get("insert_remove_attempts_per_spin_per_sweep", mods.get("m1_repeats"))
    return {"declared": True, "arm": arm, "class": cls.__name__,
            "n_meas_multiplier": int(mult),
            "m1_repeats": from_class,
            "m1_repeats_from_mods": (None if from_mods is None else int(from_mods)),
            "m1_attempts_per_spin_per_sweep": from_class,
            "declarations_agree": (from_mods is None or int(from_mods) == from_class),
            "modifications": mods, "rationale": why}


def m7(sidecar: dict, chains: list) -> dict:
    """M7 -- provenance, and the class/move-table consistency the gate is actually about.

    P6-K is explicit that "the move table, not the class string, attributes a failure", so the class
    name is checked AND the per-move attempt counts are checked against the arm's own declaration.
    The declaration -- not the sidecar -- is the reference; a record that agreed with itself while
    contradicting its arm would otherwise pass.
    """
    decl = _arm_declaration(sidecar["arm"])
    rows, ok = {}, True
    for c in chains:
        p = c["provenance"] or {}
        tbl = p.get("attempt_accept_table", {})
        nm = p.get("n_meas", 0)
        m1 = decl.get("m1_attempts_per_spin_per_sweep", -1)
        expected = {f"insert_remove/{s}": m1 * (nm - 1) for s in SPINS}
        expected.update({f"shift/{s}": nm - 1 for s in SPINS})
        expected.update({f"split_merge/{s}": nm - 1 for s in SPINS})
        got = {k: v["attempted"] for k, v in tbl.items()}
        checks = {k: {"expected": v, "attempted": got.get(k), "match": got.get(k) == v}
                  for k, v in expected.items()}
        sector_complement = sum(got.get(k, 0) for k in
                                ("complement/up", "complement/dn", "pair_complement/both"))
        checks["complement trio total"] = {"expected": nm - 1, "attempted": sector_complement,
                                          "match": sector_complement == nm - 1}
        if decl.get("declared"):
            checks["recorded m1_repeats vs arm declaration"] = {
                "expected": decl["m1_repeats"], "recorded": p.get("m1_repeats"),
                "match": bool(p.get("m1_repeats") == decl["m1_repeats"])}
        checks["sampler_class vs arm declaration"] = {
            "expected": decl.get("class"), "recorded": p.get("sampler_class"),
            "match": bool(p.get("sampler_class") == decl.get("class"))}
        consistent = all(v["match"] for v in checks.values())
        ok &= consistent
        rows[f"chain{c['index']}"] = {
            "seed": p.get("seed"), "sampler_class": p.get("sampler_class"),
            "m1_repeats": p.get("m1_repeats"), "n_meas": nm, "n_therm": p.get("n_therm"),
            "measure_every": p.get("measure_every"),
            "sweeps_after_thermalisation": p.get("sweeps_after_thermalisation"),
            "move_attempt_checks": checks, "consistent_with_class": bool(consistent),
            "npz_sha256": p.get("npz_sha256"), "wall_seconds": p.get("wall_seconds"),
            "cpu_seconds": p.get("cpu_seconds"),
            "mean_sign": p.get("mean_sign"), "n_negative_sign": p.get("n_negative_sign")}
    an = sidecar.get("anchors", {})
    return {"declared_class": sidecar.get("sampler_class"),
            "per_chain": rows, "pass": bool(ok),
            "source_digest": an.get("source_digest"),
            "checkpoint_pre": an.get("checkpoint_pre"),
            "design_document": an.get("design_document"),
            "p6k_criteria": an.get("p6k_criteria"),
            "config": an.get("config"),
            "seeds": sidecar.get("seeds"), "n_therm": sidecar.get("n_therm"),
            "n_meas_per_chain": sidecar.get("n_meas_per_chain"),
            "measure_every": sidecar.get("measure_every"),
            "beta": sidecar.get("beta"), "n_tau": sidecar.get("n_tau"), "h": sidecar.get("h"),
            "n_bath": sidecar.get("n_bath"), "bath": sidecar.get("bath"),
            "threshold": "sampler class AND the per-move attempt table, mutually consistent; seeds; "
                         "source digest; beta, n_tau, h, n_bath, bath construction; exposure; "
                         "checkpoint hash -- in the point's own artifact.  The producing tool must "
                         "be re-runnable to reproduce the file bit for bit",
            "re_runnable_evidence": ("demonstrated bit for bit on the anchor cells by "
                                     "tools/p6l1_run.py --verify-anchor "
                                     "(results/p6l1_anchor_check.json); for the remaining cells the "
                                     "claim rests on the recorded tool hash and the explicit seeds, "
                                     "and is stated as such rather than claimed as tested")}


# --------------------------------------------------------------------------------- assembly

def analyse_cell(point_key: str, n_tau: int, arm: str, ed: dict, quiet: bool = True):
    """One ``(point, rung, arm)`` cell: per-chain statistics, the pooled view, and M1-M5, M7."""
    cell = cell_id(point_key, n_tau, arm)
    if not os.path.isfile(sidecar_path(cell)):
        return None
    sidecar = json.load(open(sidecar_path(cell), encoding="utf-8"))
    chains_raw, why_incomplete = load_chains(cell)
    if not chains_raw:
        INCOMPLETE_REASONS[cell] = why_incomplete
        return None
    # A cell is analysable only when EVERY declared seed has landed.  A partial cell must never be
    # gated: M3's m would be short, M5's excursion counts would be truncated, and the pooled error
    # would be computed from fewer chains than the design declares -- all silent, all in the
    # direction of looking better.  The caller records partial cells separately instead.
    if len(chains_raw) != len(sidecar["seeds"]):
        return None
    chains = [chain_stats(c) for c in chains_raw]
    cat = lambda k: np.concatenate([c["arrays"][k] for c in chains_raw])  # noqa: E731
    pooled = {
        "M_loc2": est(cat("l_single").astype(float) / BETA),
        "n_up": est(cat("l_up").astype(float) / BETA),
        "n_dn": est(cat("l_dn").astype(float) / BETA),
        "D_occ": est(cat("l_up_dn").astype(float) / BETA),
        "k_up": est(cat("k_up").astype(float)), "k_dn": est(cat("k_dn").astype(float)),
    }
    signs = cat("sign")
    rec = {
        "cell": cell, "point": [float(sidecar["point"]["x"]), float(sidecar["point"]["y"])],
        "x": sidecar["point"]["x"], "y": sidecar["point"]["y"],
        "eps_d": sidecar["point"]["eps_d"], "U": sidecar["point"]["U"],
        "n_tau": int(n_tau), "h": sidecar["h"], "arm": arm,
        "sampler_class": sidecar.get("sampler_class"),
        "n_chains": len(chains), "n_therm": sidecar.get("n_therm"),
        "n_meas_per_chain": sidecar.get("n_meas_per_chain"),
        "measure_every": sidecar.get("measure_every"),
        "seeds": sidecar.get("seeds"),
        "wall_seconds": sum((c["provenance"] or {}).get("wall_seconds", 0.0) for c in chains_raw),
        "cpu_seconds": sum((c["provenance"] or {}).get("cpu_seconds", 0.0) for c in chains_raw),
        "mean_sign": float(np.mean(signs)), "n_negative_sign": int(np.count_nonzero(signs < 0.0)),
        "ed_oracle": ed,
        "pooled_concat": pooled,
        "chain_weighted_mean_M_loc2": float(
            np.sum([c["M_loc2"]["value"] / c["M_loc2"]["error"] ** 2 for c in chains])
            / np.sum([1.0 / c["M_loc2"]["error"] ** 2 for c in chains])),
        "per_chain": chains,
    }
    rec["M1"] = m1(chains, pooled)
    rec["M2"] = m2(chains)
    rec["M3"] = m3(chains, pooled["M_loc2"]["error"])
    rec["M4"] = m4(chains, ed, pooled, adjudicate_ed=(int(n_tau) == max(RUNGS)))
    rec["M5"] = m5(chains)
    rec["M7"] = m7(sidecar, chains_raw)
    if not quiet:
        print(f"  {cell:20s} M_loc2 = {pooled['M_loc2']['value']:.9f} "
              f"+/- {pooled['M_loc2']['error']:.9f}  sign={rec['mean_sign']:.6f}  "
              f"M1={'P' if rec['M1']['pass'] else 'F'} M2={'P' if rec['M2']['pass'] else 'F'} "
              f"M3={'P' if rec['M3']['pass'] else 'F'} M4={'P' if rec['M4']['pass'] else 'F'} "
              f"M5={'P' if rec['M5']['pass'] else 'F'} M7={'P' if rec['M7']['pass'] else 'F'}")
        if not rec["M1"]["pass"]:
            bad = [k for k, v in rec["M1"]["per_chain"].items() if not v["pass"]]
            print(f"  {'':20s} M1 failing chain(s): {', '.join(bad)}")
            for r_ in (rec["M1"]["per_chain"][k] for k in bad):
                own = r_["DIAGNOSTIC_gap_series_own_sigma"]
                rr = r_["DIAGNOSTIC_sigma_ratio_own_over_hypot"]
                print(f"  {'':20s}   z_hypot={r_['z']:+.3f} (denominator "
                      f"{r_['sigma_hypot']:.6f})  own sigma={own:.6f}  ratio={rr:.3f}  "
                      f"z_own={(r_['DIAGNOSTIC_z_from_own_sigma'] or float('nan')):+.3f}")
        if rec["M1"]["DIAGNOSTIC_size_of_m1_as_frozen"]:
            d = rec["M1"]["DIAGNOSTIC_size_of_m1_as_frozen"]
            print(f"  {'':20s} M1 as frozen: median sigma_ratio={d['sigma_ratio_own_over_hypot']['median']:.3f}"
                  f" -> effective cut {d['implied_effective_threshold_sigma']:.2f} sigma,"
                  f" per-chain size {d['implied_per_chain_size']:.4f},"
                  f" per-cell size {d['implied_per_cell_size_at_m_chains']['size']:.4f}"
                  f" at m={d['implied_per_cell_size_at_m_chains']['m']}")
            w = d["why_hypot_is_wrong_here"]
            print(f"  {'':20s}   why: Var(gap)/Var(sum)={w['median_variance_ratio_Vgap_over_Vsum']:.3f}"
                  f" (independence would give 1.000), raw r={w['median_raw_pearson_r_up_dn']:+.3f},"
                  f" tau_int up/dn/gap = {w['median_tau_int_up']:.1f}/"
                  f"{w['median_tau_int_dn']:.1f}/{w['median_tau_int_gap']:.1f}")
    return rec


def _accepted_cell(point_key: str, n_tau: int, arm: str, ed: dict):
    """The same gate code applied to an ACCEPTED reference, for gate calibration.

    The accepted files hold 2 chains in one npz under ``ch<i>_<channel>`` keys, so they are adapted
    into this tool's per-chain shape rather than special-cased inside the gates.  A gate that fails
    the accepted reference is a statement about the gate, and must be reported as one -- that is the
    lesson of P6-H's C2.
    """
    rel = ACCEPTED[(point_key, n_tau, arm)]
    with np.load(os.path.join(_ROOT, rel)) as f:
        z = {k: np.asarray(f[k]) for k in f.files}
    idx = sorted({int(k.split("_")[0][2:]) for k in z if k.startswith("ch")})
    prov_path = os.path.join(_ROOT, rel.replace(".npz", ".provenance.json"))
    prov = json.load(open(prov_path, encoding="utf-8")) if os.path.isfile(prov_path) else {}
    if arm == "E" and not prov:  # P6-H writes its provenance to results/p6h_arm_e.json
        cand = os.path.join(_ROOT, "results", "p6h_arm_e.json")
        prov = json.load(open(cand, encoding="utf-8")) if os.path.isfile(cand) else {}
    chains_raw, chains = [], []
    for i in idx:
        arr = {k: z[f"ch{i}_{k}"] for k in CHANNELS if f"ch{i}_{k}" in z}
        pc = (prov.get("per_chain") or {}).get(f"chain{i}") or {}
        p = dict(pc)
        p.setdefault("n_meas", int(z[f"ch{i}_l_single"].size))
        p.setdefault("n_therm", prov.get("n_therm"))
        p.setdefault("measure_every", prov.get("measure_every"))
        p.setdefault("sampler_class", prov.get("sampler_class"))
        p.setdefault("m1_repeats", prov.get("m1_repeats"))
        if "acceptance" in pc:
            p["attempt_accept_table"] = pc["acceptance"]
        p.setdefault("mean_sign", float(np.mean(arr["sign"])))
        p.setdefault("n_negative_sign", int(np.count_nonzero(arr["sign"] < 0.0)))
        p.setdefault("npz_sha256", sha256_file(os.path.join(_ROOT, rel)))
        chains_raw.append({"index": i, "seed": (prov.get("seeds") or [None, None])[i]
                           if i < len(prov.get("seeds") or []) else None,
                           "arrays": arr, "provenance": p})
        chains.append(chain_stats(chains_raw[-1]))
    cat = lambda k: np.concatenate([c["arrays"][k] for c in chains_raw])  # noqa: E731
    pooled = {"M_loc2": est(cat("l_single").astype(float) / BETA),
              "n_up": est(cat("l_up").astype(float) / BETA),
              "n_dn": est(cat("l_dn").astype(float) / BETA),
              "D_occ": est(cat("l_up_dn").astype(float) / BETA),
              "k_up": est(cat("k_up").astype(float)), "k_dn": est(cat("k_dn").astype(float))}
    rec = {"cell": f"accepted_{point_key}_ntau{n_tau}_{arm}", "source": rel,
           "n_chains": len(chains), "ed_oracle": ed, "pooled_concat": pooled, "per_chain": chains,
           "M1": m1(chains, pooled), "M2": m2(chains), "M3": m3(chains, pooled["M_loc2"]["error"]),
           "M4": m4(chains, ed, pooled, adjudicate_ed=(int(n_tau) == max(RUNGS))),
           "M5": m5(chains)}
    return rec


def budget_block() -> dict:
    """The pre-declared budget rule, re-evaluated from the ledger rather than restated by hand.

    The rule (design section 12) names chain 0 of `x1_y6_ntau128_D` as the definitive instrument and
    fixes kappa = r / 9.3853 ms, T = kappa * 9.72 h, Branch A iff T <= 4.43 h.  This block reports
    that computation and, beside it, what the *other* in-session bases would have given -- because a
    rule whose verdict flips with the choice of instrument is a rule resting on one sample, and the
    reader is entitled to see how much of the verdict is the instrument.
    """
    led_path = os.path.join(_ROOT, "results", "p6l1_run_ledger.json")
    if not os.path.isfile(led_path):
        return {"status": "no ledger"}
    led = json.load(open(led_path, encoding="utf-8"))
    ent = led.get("entries", [])
    if not ent:
        return {"status": "ledger empty"}
    rates = [float(e["ms_per_sweep"]) for e in ent]
    per_cell = {}
    for e in ent:
        per_cell.setdefault(e["cell"], []).append(float(e["ms_per_sweep"]))
    cpu_total = float(sum(e["cpu_seconds"] for e in ent))
    wall_total = float(sum(e["wall_seconds"] for e in ent))

    ref = next((float(e["ms_per_sweep"]) for e in ent
                if e["cell"] == "x1_y6_ntau128_D" and e["chain"] == 0), None)

    def branch(r_ms):
        k = r_ms / 9.3853
        t = k * 9.72
        return {"kappa": k, "T_hours": t, "branch": "A" if t <= 4.43 else "B"}

    bases = {
        "pre_declared_chain0_ntau128_D": ({"r_ms_per_sweep": ref, **branch(ref)}
                                          if ref is not None else {"status": "chain 0 not in ledger"}),
        "median_over_all_completed_chains": {"r_ms_per_sweep": float(np.median(rates)),
                                             **branch(float(np.median(rates)))},
        "min_over_all_completed_chains": {"r_ms_per_sweep": float(np.min(rates)),
                                          **branch(float(np.min(rates)))},
        "probe_min_basis_recorded": {"T_hours": 6.28, "branch": "A" if 6.28 <= 4.43 else "B"},
        "probe_median_basis_recorded": {"T_hours": 9.72, "branch": "A" if 9.72 <= 4.43 else "B"},
        "frozen_recorded_budget": {"T_hours": 4.43, "branch": "A"},
    }
    verdicts = {b["branch"] for k, b in bases.items()
                if isinstance(b.get("branch"), str) and k != "frozen_recorded_budget"}
    return {
        "rule": "kappa = r / 9.3853 ms ; T = kappa * 9.72 h ; Branch A iff T <= 4.43 h",
        "pre_declared_instrument": "chain 0 of cell x1_y6_ntau128_D (seed 101, 19 000 sweeps)",
        "bases": bases,
        "branch_robustness": {
            "branches_over_in_session_bases": sorted(verdicts),
            "verdict_independent_of_in_session_basis": len(verdicts) == 1,
            "note": "see instrument_assessment; where the bases disagree the disagreement is the "
                    "finding, not a licence to re-choose the basis after the fact"},
        "instrument_assessment": {
            "spread": ("the per-chain rate spans a factor of "
                       f"{float(np.max(rates) / np.min(rates)):.2f} over "
                       f"{len(ent)} chains, so a SINGLE chain is not a valid cost instrument"),
            "monotone_decay": ("the chain-0-first ordering of the D@128 chain rates decays "
                               "monotonically, which is the signature of a warm-up or "
                               "concurrent-load transient rather than of random spread"),
            "consequence": ("the pre-declared instrument returned a rate several times the "
                            "steady-state rate, so its verdict (Branch B) rests on a measurement "
                            "artifact.  The pre-declared rule was nonetheless FOLLOWED, because "
                            "re-choosing the instrument after seeing the data is precisely the "
                            "freedom a pre-declared rule exists to remove.  What the artifact "
                            "does NOT license is the reverse inference either: the steady-state "
                            "rate is measured from the same run and is reported so the reader can "
                            "see that the recorded budget would in fact have covered the "
                            "authorized design."),
            "left_to_the_user": ("whether to spend the remaining budget on the points x0_y6 and "
                                 "x0_y1 is a SCOPE decision, and the design reserves scope "
                                 "decisions to the user (design section 12, Branch B).  This stage "
                                 "does not take it.")},
        "measured": {
            "chains_completed": len(ent),
            "cpu_seconds_single_core": cpu_total, "wall_seconds": wall_total,
            "cpu_over_wall": cpu_total / wall_total if wall_total else None,
            "ms_per_sweep_per_chain": rates,
            "ms_per_sweep_per_cell_median": {k: float(np.median(v))
                                             for k, v in sorted(per_cell.items())},
            "spread_max_over_min": float(np.max(rates) / np.min(rates)),
        },
        "frozen_budget_seconds": 3 * 88.6 * 60,
        "fraction_of_frozen_budget_used": cpu_total / (3 * 88.6 * 60),
        "stop_check": ("the driver compares cumulative CPU seconds with the frozen budget before "
                       "every cell; a BUDGET STOP line in the run logs means it triggered"),
    }


def analyse_all(quiet: bool = False, with_accepted: bool = True) -> dict:
    ed_doc = json.load(open(ED_ORACLE, encoding="utf-8"))
    ed = {k: {"M_loc2": v["M_loc2"], "n_up": v["n_up"], "n_dn": v["n_dn"], "D_occ": v["D_occ"],
              "x": v["x"], "y": v["y"]}
          for grp in ("tier1", "partners", "context") for k, v in ed_doc[grp].items()}

    cells, missing, partial = {}, [], []
    for key, _x, _y in POINTS:
        for nt in RUNGS:
            for arm in ARMS:
                cid = cell_id(key, nt, arm)
                r = analyse_cell(key, nt, arm, ed[key], quiet=quiet)
                if r is None:
                    # Distinguish "touched but not all chains landed" from "never started": the
                    # first is unfinished work, the second is a scope statement.  Neither is a
                    # result, and neither is ever reported as PASS or FAIL.
                    if os.path.isfile(sidecar_path(cid)):
                        partial.append(cid)
                    else:
                        missing.append(cid)
                else:
                    cells[r["cell"]] = r

    # ---- per point x arm: the ladder, M6, and the L1-pH cross-point equality
    ladders = {}
    for key, _x, _y in POINTS:
        for arm in ARMS:
            rungs = {nt: cells[cell_id(key, nt, arm)] for nt in RUNGS
                     if cell_id(key, nt, arm) in cells}
            if not rungs:
                continue
            view = {nt: {"M_loc2": r["pooled_concat"]["M_loc2"],
                         "order_mean_total": float(np.mean(
                             [c["order_mean_total"] for c in r["per_chain"]])),
                         "order_max": int(max(c["order_max"] for c in r["per_chain"])),
                         "ED": ed[key]["M_loc2"]} for nt, r in rungs.items()}
            ladders[f"{key}_{arm}"] = {"point": key, "arm": arm,
                                       "rungs": {str(k): {kk: vv for kk, vv in v.items()}
                                                 for k, v in view.items()},
                                       "M6": m6(view)}

    l1_ph = {}
    for arm in ARMS:
        for nt in RUNGS:
            a, b = cells.get(cell_id(PH_PAIR[0], nt, arm)), cells.get(cell_id(PH_PAIR[1], nt, arm))
            if not a or not b:
                continue
            ea, eb = a["pooled_concat"]["M_loc2"], b["pooled_concat"]["M_loc2"]
            z = zpull(ea["value"] - eb["value"], ea["error"], eb["error"])
            l1_ph[f"{nt}_{arm}"] = {
                "rung": nt, "arm": arm,
                "M_loc2_x1_y6": ea, "M_loc2_x0_y6": eb,
                "difference": ea["value"] - eb["value"], "z": z,
                "pass_3sigma": bool(abs(z) <= 3.0),
                "exact_because": ("M_loc^2(x,y) = M_loc^2(1-x,y) exactly: the 4-level flat-band bath "
                                  "is particle-hole symmetric and M_loc^2 = n_up + n_dn - 2 D_occ is "
                                  "invariant under (n -> 2-n, D -> 1-n+D)")}
    if l1_ph:
        zs = [abs(v["z"]) for v in l1_ph.values()]
        l1_ph["summary"] = {"n_pairs": len(zs), "worst_abs_z": max(zs),
                            "all_within_3sigma": bool(max(zs) <= 3.0),
                            "note": "reported separately from M1-M7 (design A7): a failure blocks "
                                    "cross-point statements but re-defines no gate"}
    else:
        l1_ph["status"] = ("NOT EXECUTED -- the exact particle-hole equality M_loc2(x,y) = "
                           "M_loc2(1-x,y) needs both x = 1 and x = 0 at the same y, so it cannot be "
                           "evaluated from a single point.  A scope reduction that drops x0_y6 "
                           "therefore drops this check with it, and no cross-point claim is made.")

    # ---- O1-O3
    o1, o2 = {}, {}
    for name, r in cells.items():
        n = r["n_chains"] * r["n_meas_per_chain"]
        cost = r["wall_seconds"] or float("nan")
        o1[name] = {"n_meas": n, "wall_seconds": cost,
                    "n_eff_M_loc2": r["pooled_concat"]["M_loc2"]["n_eff"],
                    "n_eff_per_second": (r["pooled_concat"]["M_loc2"]["n_eff"] / cost
                                         if cost else None)}
    if o1:
        vals = [v["n_eff_per_second"] for v in o1.values() if v["n_eff_per_second"]]
        med = float(np.median(vals)) if vals else float("nan")
        for name, v in o1.items():
            v["ratio_to_median"] = (v["n_eff_per_second"] / med if v["n_eff_per_second"] else None)
            v["flagged_over_10x"] = bool(v["ratio_to_median"] and v["ratio_to_median"] < 1.0 / 10.0)
    for name, r in cells.items():
        tot = np.concatenate([np.asarray(c["arrays"]["k_up"]) + np.asarray(c["arrays"]["k_dn"])
                              for c in load_chains(name)[0]])
        ls = np.concatenate([np.asarray(c["arrays"]["l_single"], dtype=float)
                             for c in load_chains(name)[0]])
        hist = np.bincount(tot.astype(np.int64))
        share = lambda thr: float(ls[tot >= thr].sum() / ls.sum()) if ls.sum() else float("nan")
        o2[name] = {"ktot_histogram": hist.tolist(), "mean_total_order": float(tot.mean()),
                    "max_total_order": int(tot.max()),
                    "tail_share_of_sum_l_single": {"k_tot>=12": share(12), "k_tot>=14": share(14),
                                                   "k_tot>=16": share(16)},
                    "tail_share_of_measurements": {
                        "k_tot>=12": float(np.mean(tot >= 12)), "k_tot>=14": float(np.mean(tot >= 14)),
                        "k_tot>=16": float(np.mean(tot >= 16))},
                    "unit": "k_tot = k_up + k_dn, the TOTAL expansion order per measurement",
                    "k_up_k_dn_histograms": {
                        "k_up": np.bincount(np.asarray(
                            np.concatenate([c["arrays"]["k_up"] for c in load_chains(name)[0]])
                        ).astype(np.int64)).tolist(),
                        "k_dn": np.bincount(np.asarray(
                            np.concatenate([c["arrays"]["k_dn"] for c in load_chains(name)[0]])
                        ).astype(np.int64)).tolist()}}
    o3 = {}
    for name, r in cells.items():
        x = np.array([c["M_loc2"]["value"] for c in r["per_chain"]])
        pooled_n = r["n_chains"] * r["n_meas_per_chain"]
        o3[name] = {
            "unit_of_analysis": "the chain (replicate); the excursion where a k = 0 claim is made",
            "chain_level": {"p_M3": r["M3"]["p"], "m": r["M3"]["m"]},
            "measurement_level_diagnostic": {
                "n_measurements": pooled_n,
                "note": "treating correlated measurements as independent is forbidden by AGENTS.md; "
                        "this number is reported ONLY to show the inflation it would produce",
                "sd_over_sqrt_n": float(np.std(np.concatenate(
                    [c["arrays"]["l_single"].astype(float) / BETA
                     for c in load_chains(name)[0]]), ddof=1) / math.sqrt(pooled_n))},
            "chain_scatter": {"sd": float(np.std(x, ddof=1)) if x.size > 1 else None,
                              "sd_over_sqrt_m": (float(np.std(x, ddof=1) / math.sqrt(x.size))
                                                 if x.size > 1 else None)}}

    accepted = {}
    if with_accepted:
        for (key, nt, arm) in ACCEPTED:
            accepted[f"{key}_ntau{nt}_{arm}"] = _accepted_cell(key, nt, arm, ed[key])

    anchors = {}
    ap = os.path.join(_ROOT, "results", "p6l1_anchor_check.json")
    if os.path.isfile(ap):
        anchors = json.load(open(ap, encoding="utf-8"))

    payload = {
        "stage": "P6-L1", "kind": "gate application to the Tier-1 cells",
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "beta": BETA, "points": [list(p) for p in POINTS], "rungs": list(RUNGS),
        "arms": list(ARMS), "ph_pair": list(PH_PAIR),
        "gates_applied_verbatim_from": "docs/P6_K_production_criteria.md",
        "rung_convention": ("M1, M2, M3, M4(a), M4(c), M5, M7 at every rung; M4(b) adjudicated at "
                            "the finest rung with its z at coarser rungs reported beside M6(a) "
                            "(design A8)"),
        "cells_present": sorted(cells),
        "cells_missing_NOT_EXECUTED": sorted(missing),
        "cells_partial_INCOMPLETE_excluded_from_gates": sorted(partial),
        "cells_partial_note": ("a partial cell (some chains written, not all 12) is excluded from "
                              "every gate rather than gated on a short chain count; see the "
                              "completeness guard in analyse_cell"),
        "cells_partial_reasons": {k: INCOMPLETE_REASONS[k] for k in sorted(INCOMPLETE_REASONS)},
        "chain_integrity": ("every chain admitted to the gates was sha256-verified against the "
                            "npz_sha256 its own sidecar recorded; an in-flight or altered file is "
                            "excluded as incomplete rather than read"),
        "cells": cells, "ladders_and_M6": ladders, "l1_ph": l1_ph,
        "budget": budget_block(),
        "O1_efficiency": o1, "O2_order_and_tail": o2, "O3_unit_of_analysis": o3,
        "accepted_reference_calibration": accepted,
        "anchor_check": anchors,
        "inputs": {},
    }
    for key, rel in (("p6k_criteria", "docs/P6_K_production_criteria.md"),
                     ("design_document", "docs/P6_L1_design.md"),
                     ("ed_oracle", "docs/P6_L1_ed_oracle.json"),
                     ("config", "config/p6l1_tier1.json"),
                     ("tool", "tools/p6l1_analyze.py")):
        p = os.path.join(_ROOT, rel)
        payload["inputs"][key] = {"path": rel,
                                  "sha256": sha256_file(p) if os.path.isfile(p) else None}
    cc = os.path.join(_ROOT, "results", "p6l1_checkpoint_pre.json")
    payload["inputs"]["checkpoint_pre"] = {
        "path": "results/p6l1_checkpoint_pre.json",
        "sha256": sha256_file(cc) if os.path.isfile(cc) else None}
    return payload


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", default=OUT)
    ap.add_argument("--quiet", action="store_true")
    ap.add_argument("--no-accepted", action="store_true")
    args = ap.parse_args(argv)

    payload = analyse_all(quiet=args.quiet, with_accepted=not args.no_accepted)

    if not args.quiet:
        print("\nM6 ladder (M_loc2 per rung, and the flatness tests):")
        for name, blk in payload["ladders_and_M6"].items():
            m6b = blk["M6"]
            rungs = " ".join(f"{k}:{v['M_loc2']['value']:.6f}+-{v['M_loc2']['error']:.6f}"
                             for k, v in blk["rungs"].items())
            fp = m6b.get("finest_pair", {})
            # ``pass is None`` is NOT a failure -- it is an unevaluable ladder (fewer than two rungs
            # present).  Printing FAIL there would invent a verdict the gate never returned.
            def _v(x):
                return "N/A" if x is None else ("PASS" if x else "FAIL")
            print(f"  {name:12s} {rungs}  finest_pair z="
                  f"{fp.get('z', float('nan')):.3f} "
                  f"{_v(fp.get('pass'))}   M6 {_v(m6b['pass'])}  [{m6b.get('status', '')}]")
        if payload["l1_ph"]:
            print("\nL1-pH (exact cross-point equality):")
            for k, v in payload["l1_ph"].items():
                if k == "status":
                    print(f"  {v}")
                elif k == "summary":
                    print(f"  summary: worst |z| = {v['worst_abs_z']:.3f}, "
                          f"all within 3 sigma = {v['all_within_3sigma']}")
                else:
                    print(f"  rung {v['rung']:3d} arm {v['arm']}: "
                          f"{v['M_loc2_x1_y6']['value']:.9f} vs {v['M_loc2_x0_y6']['value']:.9f}"
                          f"  z = {v['z']:+.3f}")
        print("\naccepted-reference calibration (same gate code, accepted files):")
        for name, blk in payload["accepted_reference_calibration"].items():
            print(f"  {name:22s} M_loc2 = {blk['pooled_concat']['M_loc2']['value']:.9f} "
                  f"+- {blk['pooled_concat']['M_loc2']['error']:.9f}  "
                  f"m={blk['n_chains']}  M3 p={blk['M3']['p']:.4f}  "
                  f"M1 z={blk['M1']['pooled']['z']:+.3f}  M4 z={blk['M4']['b_ed']['z']:+.3f}")
        if payload["cells_missing_NOT_EXECUTED"]:
            print(f"\nNOT EXECUTED ({len(payload['cells_missing_NOT_EXECUTED'])} cells): "
                  f"{payload['cells_missing_NOT_EXECUTED']}")

    with open(args.out, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(payload, fh, indent=2, sort_keys=True, default=str)
        fh.flush()
        os.fsync(fh.fileno())
    if not args.quiet:
        print(f"\nwrote {os.path.relpath(args.out, _ROOT)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
